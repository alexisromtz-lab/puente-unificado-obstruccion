#!/usr/bin/env python3
"""Auditor estático determinista de retículos para criptografía post-cuántica.

Prototipo comercial ``v1.2.0`` sobre el corpus ``puente-unificado-obstruccion``.
Cero dependencias externas: solo biblioteca estándar y los ayudantes exactos del
paquete local (``json_canonico``/``sellar``), que tampoco usan ``float``.

Uso::

    python3 auditar_reticulo_pqc.py                     # presets NIST
    python3 auditar_reticulo_pqc.py --entrada m.json    # manifiesto propio
    python3 auditar_reticulo_pqc.py --salida r.json     # ruta del recibo
    python3 auditar_reticulo_pqc.py --strict            # fallo => INDETERMINADO
    python3 auditar_reticulo_pqc.py --verificar r.json  # re-sella y recomputa
    python3 auditar_reticulo_pqc.py --informe-md        # Markdown del recibo ya
                                                        # emitido (solo lectura)
    python3 auditar_reticulo_pqc.py --paquete-b2b DIR   # paquete determinista
    python3 auditar_reticulo_pqc.py --verificar-paquete DIR

Códigos de salida::

    0  VERIFICADO
    1  RECHAZADO (hay comprobaciones que no se cumplen)
    2  INDETERMINADO (faltan parámetros, tipos inválidos o ``--strict`` violado)

Diseño del recibo (JSON canónico, claves ordenadas, ASCII puro)::

    {
      "esquema": "AUDITORIA_RETICULO_PQC",
      "version": "1.2.0",
      "aritmetica": "int exacta; sin float, red ni reloj",
      "entrada": {"fuente": "presets-nist", "esquemas": [ {...}, ... ]},
      "hallazgos": [
        {"id": "...", "esquema": "...", "familia": "...",
         "categoria": "entrada|parametros|desbordamiento|norma|hint|anillo",
         "comprobacion": "...", "esperado": ..., "medido": ...,
         "se_cumple": true, "modelo": "..."}
      ],
      "resumen": {"esquemas": 9, "comprobaciones": N, "fallidas": 0,
                  "indeterminadas": 0, "por_categoria": {...},
                  "estado": "VERIFICADO"},
      "sha256": "<huella del cuerpo sin el propio campo sha256>"
    }

Las comprobaciones son exactas y reproducibles:

* ``parametros``: presencia, tipo entero y relaciones internas del conjunto
  (``beta = tau*eta``, ``(q-1) % (2*gamma2) = 0``, ``q = 1 (mod 2n)``).
* ``desbordamiento``: con ``b = (q-1)//2`` se acota ``producto = b*b`` y
  ``acumulacion = n*producto``; los márgenes se miden en bits como
  ``ancho - bit_length(cota)`` (sin signo) y ``(ancho-1) - bit_length(cota)``
  (con signo), de modo que ``margen_con_signo = margen_sin_signo - 1``.
* ``norma``: cotas ``L_inf``/``L_2`` declaradas (``gamma1``, ``gamma2``,
  ``beta``, ``beta2``) y su margen entero frente al ancho del tipo.
* ``hint``: no-solapamiento ``gamma1 - beta > gamma2`` en ML-DSA.
* ``anillo``: factorización exacta de ``X^n+1`` sobre ``F_q`` para ``n = 2^k``
  y ``q`` primo.  Con ``Phi_{2n} = X^n + 1``, el orden multiplicativo
  ``ord_{2n}(q)`` fija el número ``phi(2n)/ord`` y el grado ``ord`` de los
  irreducibles; se certifica con ``deg mcd(X^n+1, X^q-X)`` y
  ``deg mcd(X^n+1, X^(q^2)-X)``, calculados por aritmética polinomial exacta
  mod ``q``.  ML-KEM (``ord = 2``) usa ``128`` basecases cuadráticos; ML-DSA y
  Falcon (``ord = 1``) admiten NTT completa de ``n`` raíces.
* ``entrada.margenes[*].cadena`` (diagnóstico ``H_UNI_179``): acumulación de
  ``k`` productos NTT sin reducción intermedia.  Se mide ``k_max`` exacto por
  ancho y el ``desfase(k) = bits(k*C) - bits(C) - floor(log2 k)``, que por
  construcción vale ``0`` en potencias de dos: el coste es multiplicativo y
  no se amplifica con ``log2(k)``.  No es una comprobación que falle (una
  implementación conforme reduce entre términos); se publica como presupuesto.
* ``entrada.margenes[*].presupuesto`` (diagnóstico ``H_UNI_180``): el mismo
  presupuesto desglosado en los cuatro cuadrantes ``dominio x residuo``.  La
  cota es ``C = m*b^2`` con ``m = n`` (dominio de coeficientes) o ``m = 3``
  (basecase de grado 2: ``a0*b0 + a1*b1*zeta``) y ``b = (q-1)//2`` (residuo
  centrado) o ``b = q`` (residuo perezoso, sin resta condicional).  Se
  distingue el cuadrante que usan las implementaciones de referencia y se
  publica ``m_max = floor((2^(w-1)-1)/q^2)``: el número máximo de términos
  acumulables en el dominio de coeficientes con residuo perezoso.

El contrato es *fail-closed*: un parámetro ausente o de tipo inválido produce
``INDETERMINADO`` y RC 2; bajo ``--strict`` cualquier comprobación fallida
también produce ``INDETERMINADO`` y RC 2.  Sin ``--strict`` las violaciones
producen ``RECHAZADO`` y RC 1.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

RAIZ = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado.exacto import (  # noqa: E402
    json_canonico,
    sellar,
    sha256_texto,
    verificar_sello,
)

ESQUEMA = "AUDITORIA_RETICULO_PQC"
VERSION = "1.2.0"
SALIDA_POR_DEFECTO = "AUDITORIA_PQC.json"
INFORME_POR_DEFECTO = "INFORME_AUDITORIA_PQC.md"
MANIFIESTO_POR_DEFECTO = "MANIFIESTO_B2B.json"
ESQUEMA_MANIFIESTO = "MANIFIESTO_B2B"
ANCHOS = ("int16", "int32", "int64")

#: Dominios de acumulación y número de productos que se suman antes de reducir.
#: ``coeficientes`` multiplica dos polinomios de grado ``n`` (``m = n``);
#: ``ntt_basecase`` es el basecase de grado 2 de ML-KEM
#: (``a0*b0 + a1*b1*zeta``: dos productos y una multiplicación por ``zeta``,
#: luego ``m = 3`` es la cota exacta de la suma).
DOMINIOS = (("coeficientes", "n"), ("ntt_basecase", 3))

#: Regiones de residuo: ``centrado`` (``b = (q-1)//2``, tras resta
#: condicional) frente a ``perezoso`` (``b = q``, sin resta condicional: así
#: entra un coeficiente ``int16`` acotado por ``q`` en la NTT de referencia).
RESIDUOS = ("centrado", "perezoso")

#: Cuadrante que usan las implementaciones de referencia NIST: basecase sobre
#: coeficientes ``int16`` acotados por ``q`` y reducción Montgomery/Barrett solo
#: al final.  El resto de cuadrantes se publican como presupuesto contrario
#: (*qué pasaría si*), no como acusación a ningún proveedor concreto.
CUADRANTE_REFERENCIA = ("ntt_basecase", "perezoso")

#: Aviso obligatorio en todo paquete emitido.  El sello detecta corrupción y
#: edición accidental, no falsificación deliberada: quien pueda reescribir el
#: recibo puede re-sellarlo.  La garantía fuerte es publicar el ``sha256`` del
#: recibo fuera de banda (commit, tag anotado, CI).
LIMITE_DEL_SELLO = (
    "el sello sha256 detecta corrupcion y edicion accidental, no "
    "falsificacion deliberada: quien pueda reescribir el recibo puede "
    "re-sellarlo. La garantia fuerte es publicar fuera de banda el "
    "sha256_recibo del manifiesto (commit, tag anotado o CI) y comparar.")

#: Profundidades de encadenamiento sin reducción intermedia que se auditan.
#: Son potencias de dos porque así el coste en bits es exactamente ``log2(k)``
#: (ver ``_cadena``), sin desfase.
PROFUNDIDADES = (1, 2, 4, 8, 16)

#: Parámetros publicados por FIPS 203 (ML-KEM), FIPS 204 (ML-DSA) y la
#: implementación de referencia de Falcon.  Todos los valores son enteros; en
#: Falcon ``beta2`` es la cota publicada de ``||s||^2``.
PRESETS = [
    {"nombre": "ML-KEM-512", "familia": "ML-KEM", "q": 3329, "n": 256,
     "k": 2, "eta1": 3, "eta2": 2, "du": 10, "dv": 4, "ancho": "int32"},
    {"nombre": "ML-KEM-768", "familia": "ML-KEM", "q": 3329, "n": 256,
     "k": 3, "eta1": 2, "eta2": 2, "du": 10, "dv": 4, "ancho": "int32"},
    {"nombre": "ML-KEM-1024", "familia": "ML-KEM", "q": 3329, "n": 256,
     "k": 4, "eta1": 2, "eta2": 2, "du": 11, "dv": 5, "ancho": "int32"},
    {"nombre": "ML-DSA-44", "familia": "ML-DSA", "q": 8380417, "n": 256,
     "k": 4, "l": 4, "eta": 2, "tau": 39, "gamma1": 131072,
     "gamma2": 95232, "beta": 78, "ancho": "int64"},
    {"nombre": "ML-DSA-65", "familia": "ML-DSA", "q": 8380417, "n": 256,
     "k": 6, "l": 5, "eta": 4, "tau": 49, "gamma1": 524288,
     "gamma2": 261888, "beta": 196, "ancho": "int64"},
    {"nombre": "ML-DSA-87", "familia": "ML-DSA", "q": 8380417, "n": 256,
     "k": 8, "l": 7, "eta": 2, "tau": 60, "gamma1": 524288,
     "gamma2": 261888, "beta": 120, "ancho": "int64"},
    {"nombre": "Falcon-512", "familia": "Falcon", "q": 12289, "n": 512,
     "beta2": 34034726, "ancho": "int32"},
    {"nombre": "Falcon-1024", "familia": "Falcon", "q": 12289, "n": 1024,
     "beta2": 70265242, "ancho": "int32"},
]

REQUERIDOS = {
    "ML-KEM": ("q", "n", "k", "eta1", "eta2", "du", "dv", "ancho"),
    "ML-DSA": ("q", "n", "k", "l", "eta", "tau", "gamma1", "gamma2",
               "beta", "ancho"),
    "Falcon": ("q", "n", "beta2", "ancho"),
}


# --------------------------------------------------------------------------
# utilidades exactas
# --------------------------------------------------------------------------

def _es_entero(valor):
    return isinstance(valor, int) and not isinstance(valor, bool)


def _ancho_bits(ancho):
    if ancho not in ANCHOS:
        return None
    return int(ancho[3:])


def _margenes(cota, ancho):
    """Márgenes exactos en bits para una cota de magnitud no negativa."""
    bits = cota.bit_length()
    bits_ancho = _ancho_bits(ancho)
    return {
        "bits_cota": bits,
        "margen_sin_signo": bits_ancho - bits,
        "margen_con_signo": (bits_ancho - 1) - bits,
    }


def _hallazgo(esquema, familia, categoria, comprobacion, esperado, medido,
              se_cumple, modelo):
    return {
        "id": "%s/%s" % (esquema, comprobacion),
        "esquema": esquema,
        "familia": familia,
        "categoria": categoria,
        "comprobacion": comprobacion,
        "esperado": esperado,
        "medido": medido,
        "se_cumple": bool(se_cumple),
        "modelo": modelo,
    }


def _faltante(esquema, familia, clave):
    return _hallazgo(
        esquema, familia, "entrada", "parametro_%s" % clave,
        "entero presente", None, False,
        "fail-closed: sin el parámetro no se puede decidir")


def _parametros(esquema):
    """Valida presencia y tipo; devuelve (normalizado, hallazgos)."""
    nombre = esquema.get("nombre", "<sin-nombre>")
    familia = esquema.get("familia", "")
    hallazgos = []
    if familia not in REQUERIDOS:
        hallazgos.append(_hallazgo(
            nombre, familia or "?", "entrada", "familia",
            sorted(REQUERIDOS), familia, False,
            "solo ML-KEM, ML-DSA y Falcon"))
        return None, hallazgos
    normalizado = {"nombre": nombre, "familia": familia}
    for clave in REQUERIDOS[familia]:
        valor = esquema.get(clave)
        if clave == "ancho":
            if valor not in ANCHOS:
                hallazgos.append(_hallazgo(
                    nombre, familia, "entrada", "ancho",
                    list(ANCHOS), valor, False,
                    "ancho de operación declarado"))
                continue
            normalizado[clave] = valor
            continue
        if not _es_entero(valor):
            hallazgos.append(_faltante(nombre, familia, clave))
            continue
        normalizado[clave] = valor
    if len(normalizado) != len(REQUERIDOS[familia]) + 2:
        return None, hallazgos
    return normalizado, hallazgos


# --------------------------------------------------------------------------
# comprobaciones por familia
# --------------------------------------------------------------------------

def _auditar_parametros(p, nombre, familia, hallazgos):
    q, n = p["q"], p["n"]
    hallazgos.append(_hallazgo(
        nombre, familia, "parametros", "q_primo_positivo_impar",
        "q > 2, q impar", q, q > 2 and q % 2 == 1,
        "módulo del anillo Z_q[X]/(X^n+1)"))
    hallazgos.append(_hallazgo(
        nombre, familia, "parametros", "n_potencia_de_dos",
        "n >= 2, n = 2^k", n, n >= 2 and n & (n - 1) == 0,
        "grado del anillo negacíclico"))
    if familia == "ML-KEM":
        # Kyber no usa una NTT completa: solo necesita una raíz n-ésima
        # (q - 1 = 13 * 256 para q = 3329).
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "ntt_congruencia",
            "q = 1 (mod n)", (q - 1) % n, (q - 1) % n == 0,
            "Kyber: raíz n-ésima para la NTT incompleta y la base "
            "multiplicativa"))
    else:
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "ntt_congruencia",
            "q = 1 (mod 2n)", (q - 1) % (2 * n),
            (q - 1) % (2 * n) == 0,
            "existencia de raíz 2n-ésima primitiva para la NTT "
            "negacíclica completa"))
    if familia == "ML-KEM":
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "q_fips203", 3329, q, q == 3329,
            "FIPS 203: q = 3329"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "k_valido", [2, 3, 4], p["k"],
            p["k"] in (2, 3, 4), "FIPS 203: k en {2,3,4}"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "eta1_valido", [2, 3], p["eta1"],
            p["eta1"] in (2, 3), "FIPS 203: eta1 en {2,3}"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "eta2_valido", 2, p["eta2"],
            p["eta2"] == 2, "FIPS 203: eta2 = 2"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "du_valido", [10, 11],
            p["du"], p["du"] in (10, 11), "FIPS 203: du en {10,11}"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "dv_valido", [4, 5],
            p["dv"], p["dv"] in (4, 5), "FIPS 203: dv en {4,5}"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "compresion_cabe_en_q",
            "2^d < q para d en {du,dv}", [2 ** p["du"] < q,
                                          2 ** p["dv"] < q],
            (2 ** p["du"] < q) and (2 ** p["dv"] < q),
            "Compress_d necesita 2^d < q para no colapsar clases"))
    elif familia == "ML-DSA":
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "q_fips204", 8380417, q,
            q == 8380417, "FIPS 204: q = 8380417"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "k_l_positivos",
            "k > 0 y l > 0", [p["k"], p["l"]], p["k"] > 0 and p["l"] > 0,
            "dimensiones de la matriz A"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "beta_es_tau_eta",
            p["tau"] * p["eta"], p["beta"],
            p["beta"] == p["tau"] * p["eta"],
            "FIPS 204: beta = tau * eta"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "gamma2_divide_q_menos_1",
            "2*gamma2 divide q-1", (q - 1) % (2 * p["gamma2"]),
            (q - 1) % (2 * p["gamma2"]) == 0,
            "HighBits/LowBits requiere gamma2 divisor de (q-1)/2"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "gamma1_potencia_de_dos",
            "gamma1 = 2^17 o 2^19", p["gamma1"],
            p["gamma1"] in (2 ** 17, 2 ** 19),
            "FIPS 204: gamma1 en {2^17, 2^19}"))
        hallazgos.append(_hallazgo(
            nombre, familia, "norma", "cota_linf_firma",
            "gamma1 > beta", p["gamma1"] - p["beta"],
            p["gamma1"] > p["beta"],
            "||z||_inf < gamma1 - beta en la firma"))
        margen_hint = p["gamma1"] - p["beta"] - p["gamma2"]
        hallazgos.append(_hallazgo(
            nombre, familia, "hint", "no_solapamiento_hint",
            "gamma1 - beta - gamma2 > 0", margen_hint, margen_hint > 0,
            "separación exacta entre la región de z y el borde de r0 en "
            "MakeHint/UseHint"))
        hallazgos.append(_hallazgo(
            nombre, familia, "norma", "cota_l2_beta",
            "beta < q/2", p["beta"], 2 * p["beta"] < q,
            "L_2/L_inf de la respuesta de desafío"))
    else:  # Falcon
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "q_falcon", 12289, q,
            q == 12289, "Falcon: q = 12289"))
        hallazgos.append(_hallazgo(
            nombre, familia, "parametros", "n_falcon", [512, 1024], n,
            n in (512, 1024), "Falcon: n en {512,1024}"))
        margen = _margenes(p["beta2"], "int64")
        hallazgos.append(_hallazgo(
            nombre, familia, "norma", "beta2_cabe_en_int64",
            "margen_con_signo >= 0", margen["margen_con_signo"],
            margen["margen_con_signo"] >= 0,
            "cota entera ||s||^2 = beta2 de la firma Falcon"))
        hallazgos.append(_hallazgo(
            nombre, familia, "norma", "beta2_positivo",
            "beta2 > n", [p["beta2"], n], p["beta2"] > n,
            "la firma tiene 2n coeficientes; la cota debe exceder n"))
        # Cota L2 exacta: la verificación de Falcon compara el cuadrado de la
        # norma con el entero floor(beta^2); nunca extrae la raíz, de modo que
        # el umbral es exacto y el presupuesto que importa es el del acumulador
        # de esa comparación.
        b_falcon = (q - 1) // 2
        cuadrados = b_falcon * b_falcon
        caja = n * cuadrados
        hallazgos.append(_hallazgo(
            nombre, familia, "norma", "beta2_bajo_caja_centrada",
            "beta2 < n*b^2 con b=(q-1)/2", caja, p["beta2"] < caja,
            "la cota L2 declarada queda por debajo del peor caso de la caja "
            "de coeficientes (n*b^2 = %d)" % caja))
        hallazgos.append(_hallazgo(
            nombre, familia, "norma", "cuadrado_cabe_en_int32",
            "b^2 < 2^31", cuadrados, cuadrados < (1 << 31),
            "la verificación acumula cuadrados de coeficientes acotados por "
            "b=(q-1)/2; b^2 = %d debe caber en el acumulador" % cuadrados))
        hallazgos.append(_hallazgo(
            nombre, familia, "norma", "suma_cabe_en_int64",
            "n*b^2 < 2^63", caja, caja < (1 << 63),
            "||s||^2 es una suma entera de n*b^2 en el peor caso: con 64 bits "
            "la comparación con floor(beta^2) es exacta y sin raíz ni float"))


def _kmax(cota, ancho, con_signo=True):
    """Profundidad máxima ``k`` con ``k*cota`` representable en ``ancho``.

    Exacto: ``floor(tope / cota)`` con ``tope = 2^(w-1)-1`` (con signo) o
    ``2^w-1`` (sin signo).  ``k = 0`` significa que ni una sola operación
    cabe, es decir que el acumulador ya desborda en ``k = 1``.
    """
    bits = _ancho_bits(ancho)
    if bits is None or cota <= 0:
        return 0
    tope = (1 << (bits - 1)) - 1 if con_signo else (1 << bits) - 1
    return tope // cota


def _cadena(p, familia, cota_base):
    """Diagnóstico de acumulación encadenada sin reducción intermedia.

    Hipótesis ``H_UNI_179``.  Para un entero positivo ``C`` y una profundidad
    ``k``, como ``bit_length(y) = floor(log2 y) + 1``:

        bit_length(k*C) - bit_length(C) = floor(log2(k*C)) - floor(log2 C)
            en {floor(log2 k), floor(log2 k) + 1}

    luego el ``desfase(k) := bits(k*C) - bits(C) - floor(log2 k)`` está siempre
    en ``{0, 1}`` y vale exactamente ``0`` cuando ``k`` es potencia de dos.  El
    error **no** se amplifica con ``log2(k)``: no aparece un segundo acarreo
    ``t2``; el coste en bits es puramente multiplicativo y exacto.

    Consecuencia cuantificable: ``k_max = floor((2^(w-1)-1)/C)`` con signo y el
    ahorro relativo de llamadas a ``carry_mod`` frente a ``k = 1`` es
    ``(k-1)/k``, que se reporta como par exacto ``[numerador, denominador]``.
    """
    if familia == "Falcon":
        return {"aplica": False,
                "motivo": "Falcon no acumula productos NTT en "
                          "Z_q[X]/(X^n+1); su cota de firma es L2 global "
                          "(beta2), sin cadena de acarreos"}
    bits_base = cota_base.bit_length()
    por_profundidad = {}
    for k in PROFUNDIDADES:
        cota = k * cota_base
        bits = cota.bit_length()
        por_profundidad[str(k)] = {
            "cota": cota,
            "bits": bits,
            "desfase": bits - bits_base - (k.bit_length() - 1),
            "margen_con_signo": {a: (_ancho_bits(a) - 1) - bits
                                 for a in ANCHOS},
            "margen_sin_signo": {a: _ancho_bits(a) - bits for a in ANCHOS},
        }
    kmax_con_signo = {a: _kmax(cota_base, a, True) for a in ANCHOS}
    kmax_sin_signo = {a: _kmax(cota_base, a, False) for a in ANCHOS}
    propia = kmax_con_signo.get(p["ancho"], 0)
    requerida = p.get("k", 1)
    return {
        "aplica": True,
        "ancho": p["ancho"],
        "cota_base": cota_base,
        "bits_base": bits_base,
        "profundidades": list(PROFUNDIDADES),
        "por_profundidad": por_profundidad,
        "k_max_con_signo": kmax_con_signo,
        "k_max_sin_signo": kmax_sin_signo,
        "profundidad_requerida": requerida,
        "profundidad_disponible": propia,
        "ahorro_maximo": [propia - 1, propia] if propia else [0, 1],
        "suficiente_sin_reducir": requerida <= propia,
    }


def _b_residuo(q, residuo):
    """Magnitud máxima del coeficiente en cada región de residuo."""
    return (q - 1) // 2 if residuo == "centrado" else q


def _terminos(p, dominio):
    """Número de productos que se acumulan antes de reducir en cada dominio."""
    return p["n"] if dominio == "coeficientes" else 3


def _reducciones(k, kmax):
    """Reducciones necesarias para acumular ``k`` productos con ``k_max``."""
    if kmax <= 0:
        return None
    return -(-k // kmax)


def _envolver(valor, ancho):
    """Envuelve ``valor`` en complemento a dos de ``ancho`` (desbordamiento)."""
    bits = _ancho_bits(ancho)
    modulo = 1 << bits
    medio = 1 << (bits - 1)
    return ((valor + medio) % modulo) - medio


def _cuadrante(p, dominio, residuo):
    """Presupuesto exacto de un cuadrante ``dominio x residuo``.

    ``C = m*b^2`` es la cota de magnitud del acumulador tras ``m`` productos,
    de modo que ``k_max = floor((2^(w-1)-1)/C)`` es el número de multiplicaciones
    encadenables sin reducción intermedia.  ``k_max = 0`` significa que **ni un
    solo producto** cabe en ese ancho: el cuadrante es inviable, no lento.

    ``ahorro_una_multiplicacion`` es el par exacto
    ``[m - ceil(m/k_max), m]``: fracción de llamadas a reducción que se evita
    al acumular los ``m`` productos de una multiplicación de una sola vez.
    """
    q = p["q"]
    m = _terminos(p, dominio)
    b = _b_residuo(q, residuo)
    cota = m * b * b
    bits = cota.bit_length()
    con_signo = {a: _kmax(cota, a, True) for a in ANCHOS}
    sin_signo = {a: _kmax(cota, a, False) for a in ANCHOS}
    kmax = con_signo.get(p["ancho"], 0)
    reducciones = _reducciones(m, kmax)
    frontera = {}
    for ancho in ANCHOS:
        k = con_signo[ancho]
        tope = (1 << (_ancho_bits(ancho) - 1)) - 1
        frontera[ancho] = {
            "k_max": k,
            "cabe_en_k_max": k >= 1 and k * cota <= tope,
            "envolvente_en_k_max_mas_1": _envolver((k + 1) * cota, ancho),
            "exacta": (k * cota <= tope)
                       and _envolver((k + 1) * cota, ancho) == (k + 1) * cota
                       - (1 << _ancho_bits(ancho)),
        }
    return {
        "dominio": dominio,
        "residuo": residuo,
        "terminos": m,
        "b": b,
        "cota": cota,
        "bits": bits,
        "k_max_con_signo": con_signo,
        "k_max_sin_signo": sin_signo,
        "k_max_en_ancho_declarado": kmax,
        "acumulable": kmax >= 1,
        "reducciones_una_multiplicacion": reducciones,
        "ahorro_una_multiplicacion": (
            [m - reducciones, m] if reducciones is not None else None),
        "ahorro_maximo": ([kmax - 1, kmax] if kmax >= 1 else None),
        "frontera": frontera,
        "es_cuadrante_de_referencia": (dominio, residuo) == CUADRANTE_REFERENCIA,
    }


def _presupuesto(p, familia):
    """Matriz completa ``dominio x residuo`` (diagnóstico ``H_UNI_180``).

    Hallazgo estructural que motiva la matriz: como ``q = 2b+1``, se cumple
    ``q^2 < 4.01*b^2``, de modo que el residuo perezoso cuesta exactamente
    ``2`` bits de presupuesto en los tres ``q`` auditados y divide ``k_max``
    por ``~4``.  En ``int32`` y dominio de coeficientes eso basta para pasar
    de ``k_max = 3`` (centrado, ``q = 3329``) a ``k_max = 0`` (perezoso):
    ``q^2*n`` supera ``2^31-1`` y el cuadrante no admite **ni un** producto.
    Por eso el basecase de grado 2 no es una comodidad sino una condición de
    representabilidad: con residuo perezoso hacen falta ``m <= m_max``
    términos y ``m_max = floor((2^31-1)/q^2) = 193 < n = 256`` para ML-KEM.
    """
    if familia == "Falcon":
        return {"aplica": False,
                "motivo": "Falcon no multiplica en Z_q[X]/(X^n+1) con "
                          "acumulador entero: usa FFT compleja y su cota es "
                          "L2 global (beta2), auditada en 'norma'"}
    q = p["q"]
    cuadrantes = {}
    for dominio, _ in DOMINIOS:
        for residuo in RESIDUOS:
            cuadrantes["%s/%s" % (dominio, residuo)] = _cuadrante(
                p, dominio, residuo)
    centrado = cuadrantes["coeficientes/centrado"]
    perezoso = cuadrantes["coeficientes/perezoso"]
    return {
        "aplica": True,
        "dominios": {d: _terminos(p, d) for d, _ in DOMINIOS},
        "residuos": {r: _b_residuo(q, r) for r in RESIDUOS},
        "cuadrantes": cuadrantes,
        "cuadrante_de_referencia": "%s/%s" % CUADRANTE_REFERENCIA,
        "coste_perezoso_bits": (perezoso["bits"] - centrado["bits"]),
        "m_maximo_int32_perezoso": _kmax(q * q, "int32", True),
        "m_maximo_int64_perezoso": _kmax(q * q, "int64", True),
        "nota": "el residuo perezoso no lo usa ninguna implementacion "
                "conforme en el dominio de coeficientes; se publica como "
                "presupuesto contrario, no como defecto de un proveedor",
    }


def _auditar_desbordamiento(p, nombre, familia, hallazgos):
    q, n = p["q"], p["n"]
    b = (q - 1) // 2
    producto = b * b
    acumulacion = n * producto
    m = _margenes(producto, p["ancho"])
    hallazgos.append(_hallazgo(
        nombre, familia, "desbordamiento", "producto_ntt",
        "margen_con_signo >= 0", m["margen_con_signo"],
        m["margen_con_signo"] >= 0,
        "b=(q-1)/2, producto=%d, %s con signo: %d - 1 - bits(%d) = %d"
        % (producto, p["ancho"], _ancho_bits(p["ancho"]), producto,
           m["margen_con_signo"])))
    return {
        "coef_max": b,
        "producto": producto,
        "acumulacion": acumulacion,
        "por_ancho": {a: _margenes(producto, a) for a in ANCHOS},
        "cadena": _cadena(p, familia, acumulacion),
        "presupuesto": _presupuesto(p, familia),
    }


# --------------------------------------------------------------------------
# anillo negacíclico: X^n+1 sobre F_q (diagnóstico H_UNI_181)
# --------------------------------------------------------------------------

def _es_primo(n):
    """Primalidad exacta por división de prueba (``q`` acotado por preset)."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def _phi(n):
    """Totiente de Euler exacto por factorización de prueba."""
    resultado = n
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            resultado -= resultado // p
        p += 1
    if m > 1:
        resultado -= resultado // m
    return resultado


def _orden_mod(a, m):
    """Orden multiplicativo exacto de ``a`` módulo ``m`` (o ``None``)."""
    a %= m
    if a == 0:
        return None
    k = 1
    x = a
    while x != 1:
        x = x * a % m
        k += 1
        if k > m:
            return None
    return k


def _pnorm(a, q):
    a = [c % q for c in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def _pmod(a, b, q):
    """Resto de ``a`` entre ``b`` en ``F_q[X]`` (división exacta)."""
    a = _pnorm(a, q)
    b = _pnorm(b, q)
    inv = pow(b[-1], -1, q)
    while len(a) >= len(b) and a:
        c = a[-1] * inv % q
        d = len(a) - len(b)
        for i, coef in enumerate(b):
            a[i + d] = (a[i + d] - c * coef) % q
        a = _pnorm(a, q)
    return a


def _pgcd(a, b, q):
    """``mcd`` exacto en ``F_q[X]`` por Euclides."""
    a = _pnorm(a, q)
    b = _pnorm(b, q)
    while b:
        a, b = b, _pmod(a, b, q)
    return a


def _grado_gcd_ciclotomico(q, n, d):
    """``deg mcd(X^n+1, X^(q^d)-X)`` sobre ``F_q``, sin exponentes gigantes.

    ``X^n ≡ -1``, luego ``X^(q^d) ≡ (-1)^(m//n) X^(m mod n)`` con
    ``m = q^d mod 2n``.  El ``mcd`` se calcula por Euclides sobre ``F_q[X]``.
    """
    m = pow(q % (2 * n), d, 2 * n)
    signo = -1 if m >= n else 1
    r = m % n
    f = [0] * (n + 1)
    f[0] = 1
    f[n] = 1
    g = [0] * (max(r, 1) + 1)
    g[r] = (g[r] + signo) % q
    g[1] = (g[1] - 1) % q
    if not any(g):
        return n
    gg = _pgcd(f, g, q)
    return len(gg) - 1 if gg else 0


def _auditar_anillo(p, nombre, familia, hallazgos):
    """Factorización de ``X^n+1`` sobre ``F_q`` y completitud de la NTT.

    Hipótesis ``H_UNI_181``: con ``n = 2^k`` y ``q`` primo, ``X^n+1 = Phi_{2n}``
    se parte en ``phi(2n)/ord`` irreducibles de grado ``ord = ord_{2n}(q)``.  El
    caso ``ord = 2`` (ML-KEM) da ``n/2`` factores cuadráticos y ninguna raíz
    ``2n``-ésima primitiva: es la NTT incompleta que documentan FIPS 203.  El
    caso ``ord = 1`` (ML-DSA, Falcon) da ``n`` factores lineales: NTT completa.
    """
    q, n = p["q"], p["n"]
    if n < 2 or n & (n - 1):
        hallazgos.append(_hallazgo(
            nombre, familia, "entrada", "anillo_n_potencia_de_dos",
            "n = 2^k", n, False,
            "X^n+1 = Phi_{2n} solo para n potencia de dos; sin eso el "
            "diagnóstico de anillo queda indeterminado"))
        return {"aplica": False, "motivo": "n no es potencia de dos"}
    if not _es_primo(q):
        hallazgos.append(_hallazgo(
            nombre, familia, "entrada", "anillo_q_primo",
            "q primo", q, False,
            "la factorización de Phi_{2n} sobre F_q supone q primo; sin "
            "cuerpo finito el diagnóstico queda indeterminado"))
        return {"aplica": False, "motivo": "q no es primo"}
    dos_n = 2 * n
    orden = _orden_mod(q, dos_n)
    if orden is None:
        hallazgos.append(_hallazgo(
            nombre, familia, "entrada", "anillo_orden_ciclotomico",
            "q invertible mod 2n", q % dos_n, False,
            "sin orden multiplicativo no se puede factorizar Phi_{2n}"))
        return {"aplica": False, "motivo": "q no invertible mod 2n"}

    phi = _phi(dos_n)
    grado = orden
    factores = phi // grado
    primitiva = (q - 1) % dos_n == 0
    g1 = _grado_gcd_ciclotomico(q, n, 1)
    g2 = _grado_gcd_ciclotomico(q, n, 2)
    esperado_g1 = n if orden == 1 else 0
    esperado_g2 = n if orden in (1, 2) else 0

    hallazgos.append(_hallazgo(
        nombre, familia, "anillo", "anillo_orden_ciclotomico",
        "ord_{2n}(q) divide phi(2n)", orden, phi % orden == 0,
        "en F_q, Phi_{2n} = X^n+1 se parte en phi(2n)/ord irreducibles de "
        "grado ord; phi(%d) = %d" % (dos_n, phi)))
    hallazgos.append(_hallazgo(
        nombre, familia, "anillo", "anillo_factorizacion",
        "[factores, grado] con factores*grado = phi(2n)",
        [factores, grado], factores * grado == phi,
        "número y grado de los factores irreducibles de X^n+1 sobre F_q"))
    hallazgos.append(_hallazgo(
        nombre, familia, "anillo", "anillo_raiz_primitiva",
        "(2n | q-1) <=> ord=1", [(q - 1) % dos_n, orden],
        ((q - 1) % dos_n == 0) == (orden == 1),
        "hay raíz 2n-ésima primitiva en F_q si y solo si 2n | q-1, "
        "equivalente a ord_{2n}(q)=1 y a NTT completa"))
    hallazgos.append(_hallazgo(
        nombre, familia, "anillo", "anillo_gcd_xq",
        "n si ord=1, 0 si ord>1", g1, g1 == esperado_g1,
        "deg mcd(X^n+1, X^q-X): recoge los factores de grado 1, medido por "
        "aritmética polinomial exacta mod q"))
    hallazgos.append(_hallazgo(
        nombre, familia, "anillo", "anillo_gcd_xq2",
        "n si ord<=2, 0 si ord>2", g2, g2 == esperado_g2,
        "deg mcd(X^n+1, X^(q^2)-X): recoge los factores de grado 1 o 2"))
    hallazgos.append(_hallazgo(
        nombre, familia, "anillo", "anillo_ntt_completa",
        "(grado=1) <=> (2n | q-1)", [grado, primitiva],
        (grado == 1) == primitiva,
        "NTT completa (n raíces) exactamente cuando el grado irreducible es "
        "1; si no, basecases de grado 2 (ML-KEM)"))
    return {
        "aplica": True,
        "q": q,
        "n": n,
        "orden_2n": orden,
        "phi_2n": phi,
        "factores": factores,
        "grado": grado,
        "raiz_primitiva_2n": primitiva,
        "gcd_xq": g1,
        "gcd_xq2": g2,
        "ntt_completa": grado == 1,
    }


def auditar(esquemas):
    """Audita una lista de conjuntos de parámetros y devuelve sus hallazgos."""
    hallazgos = []
    margenes = {}
    for esquema in esquemas:
        p, faltan = _parametros(esquema)
        hallazgos.extend(faltan)
        if p is None:
            continue
        nombre, familia = p["nombre"], p["familia"]
        _auditar_parametros(p, nombre, familia, hallazgos)
        margenes[nombre] = _auditar_desbordamiento(
            p, nombre, familia, hallazgos)
        margenes[nombre]["anillo"] = _auditar_anillo(
            p, nombre, familia, hallazgos)
    return hallazgos, margenes


def _resumen(esquemas, hallazgos):
    fallidas = [h for h in hallazgos if not h["se_cumple"]]
    indeterminadas = [h for h in fallidas if h["categoria"] == "entrada"]
    por_categoria = {}
    for h in hallazgos:
        entrada = por_categoria.setdefault(
            h["categoria"], {"comprobaciones": 0, "fallidas": 0})
        entrada["comprobaciones"] += 1
        if not h["se_cumple"]:
            entrada["fallidas"] += 1
    if indeterminadas:
        estado = "INDETERMINADO"
    elif fallidas:
        estado = "RECHAZADO"
    else:
        estado = "VERIFICADO"
    return {
        "esquemas": len(esquemas),
        "comprobaciones": len(hallazgos),
        "fallidas": len(fallidas),
        "indeterminadas": len(indeterminadas),
        "por_categoria": por_categoria,
        "estado": estado,
    }


def construir_recibo(esquemas, fuente):
    hallazgos, margenes = auditar(esquemas)
    resumen = _resumen(esquemas, hallazgos)
    entrada = {"fuente": fuente,
               "esquemas": [dict(e) for e in esquemas],
               "margenes": margenes}
    return sellar({
        "esquema": ESQUEMA,
        "version": VERSION,
        "aritmetica": "int exacta; sin float, red ni reloj",
        "entrada": entrada,
        "hallazgos": hallazgos,
        "resumen": resumen,
    })


def verificar_recibo(recibo):
    """Re-sella y recomputa un recibo; devuelve (ok, motivos)."""
    motivos = []
    if not isinstance(recibo, dict) or recibo.get("esquema") != ESQUEMA:
        return False, ["esquema distinto de %s" % ESQUEMA]
    if not verificar_sello(recibo):
        motivos.append("sello sha256 invalido")
    entrada = recibo.get("entrada")
    if not isinstance(entrada, dict) or not isinstance(
            entrada.get("esquemas"), list):
        return False, motivos + ["entrada.esquemas ausente o invalida"]
    recomputado = construir_recibo(entrada["esquemas"],
                                   entrada.get("fuente", "desconocida"))
    if recomputado["hallazgos"] != recibo.get("hallazgos"):
        motivos.append("hallazgos no reproducen")
    if recomputado["resumen"] != recibo.get("resumen"):
        motivos.append("resumen no reproduce")
    if recomputado["sha256"] != recibo.get("sha256"):
        motivos.append("sha256 recomputado distinto")
    return not motivos, motivos


# --------------------------------------------------------------------------
# informe Markdown y paquete B2B deterministas
# --------------------------------------------------------------------------

def informe_markdown(recibo):
    """Render determinista del recibo: función pura, sin reloj ni rutas."""
    r = recibo["resumen"]
    entrada = recibo.get("entrada", {})
    lineas = []
    a = lineas.append
    a("# Auditoría de parámetros PQC sobre retículos ciclotómicos")
    a("")
    a("Recibo determinista `%s` emitido por `auditar_reticulo_pqc.py`."
      % recibo["version"])
    a("Aritmética: %s." % recibo["aritmetica"])
    a("Fuente de los parámetros: `%s`." % entrada.get("fuente", "?"))
    a("")
    a("| campo | valor |")
    a("| --- | --- |")
    a("| estado | **%s** |" % r["estado"])
    a("| esquemas | %d |" % r["esquemas"])
    a("| comprobaciones | %d |" % r["comprobaciones"])
    a("| fallidas | %d |" % r["fallidas"])
    a("| indeterminadas | %d |" % r["indeterminadas"])
    a("| sha256 del recibo | `%s` |" % recibo["sha256"])
    a("")
    a("## 1. Parámetros auditados")
    a("")
    a("| esquema | familia | q | n | ancho |")
    a("| --- | --- | --- | --- | --- |")
    for esquema in entrada.get("esquemas", []):
        a("| %s | %s | %s | %s | %s |"
          % (esquema.get("nombre", "?"), esquema.get("familia", "?"),
             esquema.get("q", "-"), esquema.get("n", "-"),
             esquema.get("ancho", "-")))
    a("")
    a("## 2. Comprobaciones")
    a("")
    fallidas = [h for h in recibo.get("hallazgos", []) if not h["se_cumple"]]
    if not fallidas:
        a("Las %d comprobaciones se cumplen; ninguna falla."
          % r["comprobaciones"])
    else:
        a("| id | comprobación | esperado | medido |")
        a("| --- | --- | --- | --- |")
        for h in fallidas:
            a("| `%s` | %s | `%r` | `%r` |"
              % (h["id"], h["comprobacion"], h["esperado"], h["medido"]))
    a("")
    a("## 3. Presupuesto de acarreos (H_UNI_179)")
    a("")
    a("Acumulación de `k` productos sin reducción intermedia. El desfase")
    a("`bits(k*C) - bits(C) - floor(log2 k)` está siempre en `{0, 1}` y vale 0")
    a("en potencias de dos: el coste es multiplicativo y exacto.")
    a("")
    a("| esquema | ancho | k_max int16 | k_max int32 | k_max int64 | requerido |")
    a("| --- | --- | --- | --- | --- | --- |")
    for nombre, margen in sorted(entrada.get("margenes", {}).items()):
        cadena = margen.get("cadena", {})
        if not cadena.get("aplica"):
            continue
        a("| %s | %s | %d | %d | %d | %d |"
          % (nombre, cadena.get("ancho", "-"),
             cadena["k_max_con_signo"]["int16"],
             cadena["k_max_con_signo"]["int32"],
             cadena["k_max_con_signo"]["int64"],
             cadena["profundidad_requerida"]))
    a("")
    a("## 4. Dominio y residuo (H_UNI_180)")
    a("")
    a("Cota `C = m*b^2` con `m` términos acumulados y `b` la magnitud máxima")
    a("del coeficiente. `k_max = 0` significa que ni un solo producto cabe en")
    a("ese ancho: el cuadrante es inviable, no lento. `*` marca el cuadrante")
    a("que usan las implementaciones de referencia (basecase con coeficientes")
    a("acotados por `q` y reducción Montgomery/Barrett al final).")
    a("")
    a("| esquema | dominio | residuo | m | b | bits | k_max int16 | k_max int32 | k_max int64 | ref |")
    a("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for nombre, margen in sorted(entrada.get("margenes", {}).items()):
        presupuesto = margen.get("presupuesto", {})
        if not presupuesto.get("aplica"):
            continue
        for clave in sorted(presupuesto["cuadrantes"]):
            c = presupuesto["cuadrantes"][clave]
            a("| %s | %s | %s | %d | %d | %d | %d | %d | %d | %s |"
              % (nombre, c["dominio"], c["residuo"], c["terminos"],
                 c["b"], c["bits"], c["k_max_con_signo"]["int16"],
                 c["k_max_con_signo"]["int32"],
                 c["k_max_con_signo"]["int64"],
                 "*" if c["es_cuadrante_de_referencia"] else ""))
    a("")
    for nombre, margen in sorted(entrada.get("margenes", {}).items()):
        presupuesto = margen.get("presupuesto", {})
        if not presupuesto.get("aplica"):
            continue
        a("- `%s`: el residuo perezoso cuesta %d bits y deja"
          " `m_max(int32, perezoso) = %d` términos (frente a `n = %d`)"
          % (nombre, presupuesto["coste_perezoso_bits"],
             presupuesto["m_maximo_int32_perezoso"],
             presupuesto["dominios"]["coeficientes"]))
    a("")
    a("## 5. Anillo negacíclico (H_UNI_181)")
    a("")
    a("`X^n+1 = Phi_{2n}` sobre `F_q`. El orden `ord_{2n}(q)` fija el número")
    a("`phi(2n)/ord` y el grado `ord` de los irreducibles. Se certifica con")
    a("`deg mcd(X^n+1, X^q-X)` y `deg mcd(X^n+1, X^(q^2)-X)` en `F_q[X]`.")
    a("")
    a("| esquema | q | n | ord_2n | phi_2n | factores | grado | raiz 2n | NTT |")
    a("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for nombre, margen in sorted(entrada.get("margenes", {}).items()):
        anillo = margen.get("anillo", {})
        if not anillo.get("aplica"):
            continue
        a("| %s | %d | %d | %d | %d | %d | %d | %s | %s |"
          % (nombre, anillo["q"], anillo["n"], anillo["orden_2n"],
             anillo["phi_2n"], anillo["factores"], anillo["grado"],
             "sí" if anillo["raiz_primitiva_2n"] else "no",
             "completa" if anillo["ntt_completa"] else "incompleta"))
    a("")
    a("## 6. Cota L_2 de Falcon")
    a("")
    falcon = [h for h in recibo.get("hallazgos", [])
              if h["familia"] == "Falcon" and h["categoria"] == "norma"]
    if falcon:
        a("La verificación compara `||s||^2` con el entero `floor(beta^2)`:")
        a("no se extrae ninguna raíz y no interviene ningún `float`.")
        a("")
        a("| esquema | comprobación | esperado | medido | se cumple |")
        a("| --- | --- | --- | --- | --- |")
        for h in falcon:
            a("| %s | `%s` | `%r` | `%r` | %s |"
              % (h["esquema"], h["comprobacion"], h["esperado"],
                 h["medido"], "sí" if h["se_cumple"] else "no"))
        a("")
    a("## 7. Reproducción")
    a("")
    a("```")
    a("python3 -B auditar_reticulo_pqc.py --verificar AUDITORIA_PQC.json")
    a("python3 -B auditar_reticulo_pqc.py --verificar-paquete .")
    a("```")
    a("")
    a("## 8. Límite del sello")
    a("")
    a(LIMITE_DEL_SELLO)
    a("")
    return "\n".join(lineas)


def textos_paquete(recibo):
    """Contenido exacto de los ficheros del paquete (sin reloj ni rutas)."""
    return {
        SALIDA_POR_DEFECTO: json_canonico(recibo) + "\n",
        INFORME_POR_DEFECTO: informe_markdown(recibo),
    }


def construir_manifiesto(recibo, textos):
    """Manifiesto sellado con el sha256 y el tamaño de cada fichero."""
    archivos = [{"ruta": ruta,
                 "bytes": len(textos[ruta].encode("utf-8")),
                 "sha256": sha256_texto(textos[ruta])}
                for ruta in sorted(textos)]
    return sellar({
        "esquema": ESQUEMA_MANIFIESTO,
        "version": VERSION,
        "sha256_recibo": recibo["sha256"],
        "estado": recibo["resumen"]["estado"],
        "comprobaciones": recibo["resumen"]["comprobaciones"],
        "archivos": archivos,
        "limite_del_sello": LIMITE_DEL_SELLO,
    })


def _escribir(ruta, texto):
    with open(ruta, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(texto)


def emitir_paquete(directorio, recibo):
    """Escribe el paquete B2B determinista; devuelve el manifiesto."""
    textos = textos_paquete(recibo)
    manifiesto = construir_manifiesto(recibo, textos)
    os.makedirs(directorio, exist_ok=True)
    for ruta in sorted(textos):
        _escribir(os.path.join(directorio, ruta), textos[ruta])
    _escribir(os.path.join(directorio, MANIFIESTO_POR_DEFECTO),
              json_canonico(manifiesto) + "\n")
    return manifiesto


def verificar_paquete(directorio):
    """Comprueba el paquete byte a byte; devuelve ``(ok, motivos)``."""
    motivos = []
    try:
        manifiesto = _leer(os.path.join(directorio, MANIFIESTO_POR_DEFECTO))
    except (OSError, ValueError) as exc:
        return False, ["no se pudo leer %s (%s)"
                       % (MANIFIESTO_POR_DEFECTO, exc)]
    if not isinstance(manifiesto, dict):
        return False, ["manifiesto invalido"]
    if manifiesto.get("esquema") != ESQUEMA_MANIFIESTO:
        motivos.append("esquema distinto de %s" % ESQUEMA_MANIFIESTO)
    if not verificar_sello(manifiesto):
        motivos.append("sello del manifiesto invalido")
    archivos = manifiesto.get("archivos")
    if not isinstance(archivos, list) or not archivos:
        return False, motivos + ["manifiesto sin archivos"]
    textos = {}
    for entrada in archivos:
        ruta = entrada.get("ruta") if isinstance(entrada, dict) else None
        if not isinstance(ruta, str) or os.path.basename(ruta) != ruta:
            motivos.append("ruta no relativa en el manifiesto: %r" % (ruta,))
            continue
        try:
            with open(os.path.join(directorio, ruta), "r", encoding="utf-8",
                      newline="") as fh:
                texto = fh.read()
        except OSError as exc:
            motivos.append("no se pudo leer %s (%s)" % (ruta, exc))
            continue
        textos[ruta] = texto
        if sha256_texto(texto) != entrada.get("sha256"):
            motivos.append("sha256 distinto en %s" % ruta)
        if len(texto.encode("utf-8")) != entrada.get("bytes"):
            motivos.append("tamano distinto en %s" % ruta)
    texto_recibo = textos.get(SALIDA_POR_DEFECTO)
    if texto_recibo is None:
        return False, motivos + ["falta %s" % SALIDA_POR_DEFECTO]
    try:
        recibo = json.loads(texto_recibo)
    except ValueError as exc:
        return False, motivos + ["recibo ilegible (%s)" % exc]
    ok, motivos_recibo = verificar_recibo(recibo)
    motivos.extend(motivos_recibo)
    if recibo.get("sha256") != manifiesto.get("sha256_recibo"):
        motivos.append("sha256_recibo del manifiesto no coincide")
    texto_informe = textos.get(INFORME_POR_DEFECTO)
    if texto_informe is not None and texto_informe != informe_markdown(recibo):
        motivos.append("el informe no reproduce desde el recibo")
    return not motivos, motivos


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def _leer(ruta):
    with open(ruta, "r", encoding="utf-8") as fh:
        return json.load(fh)


def _codigo(resumen, strict):
    if resumen["indeterminadas"]:
        return 2
    if resumen["fallidas"]:
        return 2 if strict else 1
    return 0


def _imprimir(recibo):
    r = recibo["resumen"]
    print("auditoria PQC: %s" % r["estado"])
    print("esquemas: %d | comprobaciones: %d | fallidas: %d | "
          "indeterminadas: %d" % (r["esquemas"], r["comprobaciones"],
                                  r["fallidas"], r["indeterminadas"]))
    for h in recibo["hallazgos"]:
        if not h["se_cumple"]:
            print("  FALLA: %s (%s: esperado %r, medido %r)"
                  % (h["id"], h["comprobacion"], h["esperado"],
                     h["medido"]))
    _imprimir_cadena(recibo)
    _imprimir_presupuesto(recibo)
    _imprimir_anillo(recibo)
    print("sha256: %s" % recibo["sha256"])


def _imprimir_cadena(recibo):
    margenes = recibo.get("entrada", {}).get("margenes", {})
    filas = [(n, m["cadena"]) for n, m in margenes.items()
             if m.get("cadena", {}).get("aplica")]
    if not filas:
        return
    print("cadena (H_UNI_179): k_max con signo y desfase(k)")
    print("  %-13s %-7s %6s %6s %6s  %s"
          % ("esquema", "ancho", "int16", "int32", "int64",
             "desfase k=1,2,4,8,16"))
    for nombre, c in filas:
        desfases = ",".join(str(c["por_profundidad"][str(k)]["desfase"])
                            for k in c["profundidades"])
        print("  %-13s %-7s %6d %6d %6d  %s"
              % (nombre, c.get("ancho", "int32"),
                 c["k_max_con_signo"]["int16"],
                 c["k_max_con_signo"]["int32"],
                 c["k_max_con_signo"]["int64"], desfases))


def _imprimir_presupuesto(recibo):
    margenes = recibo.get("entrada", {}).get("margenes", {})
    filas = [(n, m["presupuesto"]) for n, m in margenes.items()
             if m.get("presupuesto", {}).get("aplica")]
    if not filas:
        return
    print("presupuesto (H_UNI_180): C = m*b^2 y k_max con signo")
    print("  %-13s %-13s %-9s %4s %6s %5s %7s %7s %7s %s"
          % ("esquema", "dominio", "residuo", "m", "b", "bits",
             "int16", "int32", "int64", "ref"))
    for nombre, pr in filas:
        for clave, c in pr["cuadrantes"].items():
            print("  %-13s %-13s %-9s %4d %6d %5d %7d %7d %7d %s"
                  % (nombre, c["dominio"], c["residuo"], c["terminos"],
                     c["b"], c["bits"], c["k_max_con_signo"]["int16"],
                     c["k_max_con_signo"]["int32"],
                     c["k_max_con_signo"]["int64"],
                     "*" if c["es_cuadrante_de_referencia"] else ""))
    for nombre, pr in filas:
        print("  %s: perezoso cuesta %d bits; m_max(int32, perezoso) = %d "
              "(n = %d)"
              % (nombre, pr["coste_perezoso_bits"],
                 pr["m_maximo_int32_perezoso"], pr["dominios"]["coeficientes"]))


def _imprimir_anillo(recibo):
    margenes = recibo.get("entrada", {}).get("margenes", {})
    filas = [(n, m["anillo"]) for n, m in margenes.items()
             if m.get("anillo", {}).get("aplica")]
    if not filas:
        return
    print("anillo (H_UNI_181): X^n+1 sobre F_q, orden y factorizacion")
    print("  %-13s %6s %6s %7s %7s %6s %6s %7s %s"
          % ("esquema", "q", "n", "ord_2n", "phi_2n", "fact", "grado",
             "gcd_xq", "ntt"))
    for nombre, a in filas:
        print("  %-13s %6d %6d %7d %7d %6d %6d %7d %s"
              % (nombre, a["q"], a["n"], a["orden_2n"], a["phi_2n"],
                 a["factores"], a["grado"], a["gcd_xq"],
                 "completa" if a["ntt_completa"] else "incompleta"))


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Auditor determinista de parámetros PQC sobre retículos.")
    parser.add_argument("--entrada", metavar="JSON",
                        help="manifiesto {'esquemas': [...]}")
    parser.add_argument("--salida", metavar="JSON", default=SALIDA_POR_DEFECTO,
                        help="ruta del recibo (por defecto %s)"
                        % SALIDA_POR_DEFECTO)
    parser.add_argument("--strict", action="store_true",
                        help="cualquier violacion => INDETERMINADO y RC 2")
    parser.add_argument("--verificar", metavar="JSON",
                        help="verifica y recomputa un recibo existente")
    parser.add_argument("--informe-md", metavar="MD", nargs="?",
                        const=INFORME_POR_DEFECTO,
                        help="renderiza el informe Markdown del recibo ya "
                             "emitido en --salida, sin regenerarlo (por "
                             "defecto %s); aborta con RC 1 si el recibo "
                             "fue alterado" % INFORME_POR_DEFECTO)
    parser.add_argument("--paquete-b2b", metavar="DIR",
                        help="emite el paquete B2B determinista en DIR")
    parser.add_argument("--verificar-paquete", metavar="DIR",
                        help="verifica un paquete B2B byte a byte")
    args = parser.parse_args(argv)

    if args.verificar_paquete:
        ok, motivos = verificar_paquete(args.verificar_paquete)
        print("verificacion del paquete: %s" % ("OK" if ok else "FALLO"))
        for motivo in motivos:
            print("  FALLA: %s" % motivo)
        return 0 if ok else 1

    if args.informe_md:
        # Modo de solo lectura: el informe se renderiza desde el recibo que ya
        # esta en disco y solo si su sello se reproduce.  No se regenera nada.
        try:
            recibo_md = _leer(args.salida)
        except (OSError, ValueError) as exc:
            print("INDETERMINADO: no se pudo leer %s (%s)"
                  % (args.salida, exc))
            return 2
        ok, motivos = verificar_recibo(recibo_md)
        if not ok:
            print("RECHAZADO: recibo alterado o no reproducible")
            for motivo in motivos:
                print("  FALLA: %s" % motivo)
            return 1
        _escribir(args.informe_md, informe_markdown(recibo_md))
        print("informe Markdown: %s" % args.informe_md)
        return 0

    if args.verificar:
        try:
            recibo = _leer(args.verificar)
        except (OSError, ValueError) as exc:
            print("INDETERMINADO: no se pudo leer %s (%s)"
                  % (args.verificar, exc))
            return 2
        ok, motivos = verificar_recibo(recibo)
        print("verificacion: %s" % ("OK" if ok else "FALLO"))
        for motivo in motivos:
            print("  FALLA: %s" % motivo)
        return 0 if ok else 1

    if args.entrada:
        try:
            manifiesto = _leer(args.entrada)
        except (OSError, ValueError) as exc:
            print("INDETERMINADO: no se pudo leer %s (%s)"
                  % (args.entrada, exc))
            return 2
        esquemas = manifiesto.get("esquemas") if isinstance(
            manifiesto, dict) else None
        if not isinstance(esquemas, list) or not esquemas:
            print("INDETERMINADO: el manifiesto no declara 'esquemas'")
            return 2
        fuente = "archivo:%s" % os.path.basename(args.entrada)
    else:
        esquemas = [dict(p) for p in PRESETS]
        fuente = "presets-nist"

    recibo = construir_recibo(esquemas, fuente)
    _escribir(args.salida, json_canonico(recibo) + "\n")
    _imprimir(recibo)
    codigo = _codigo(recibo["resumen"], args.strict)

    if codigo == 2 and args.paquete_b2b:
        print("INDETERMINADO: no se emite el paquete B2B "
              "(faltan parametros o se violo --strict)")
        return 2

    if args.paquete_b2b:
        manifiesto = emitir_paquete(args.paquete_b2b, recibo)
        print("paquete B2B: %s (estado %s, sha256_recibo %s)"
              % (args.paquete_b2b, manifiesto["estado"],
                 manifiesto["sha256_recibo"]))

    return codigo


if __name__ == "__main__":
    sys.exit(main())
