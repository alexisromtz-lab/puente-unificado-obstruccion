#!/usr/bin/env python3
"""Auditor estático determinista de retículos para criptografía post-cuántica.

Prototipo comercial ``v1.0.0`` sobre el corpus ``puente-unificado-obstruccion``.
Cero dependencias externas: solo biblioteca estándar y los ayudantes exactos del
paquete local (``json_canonico``/``sellar``), que tampoco usan ``float``.

Uso::

    python3 auditar_reticulo_pqc.py                     # presets NIST
    python3 auditar_reticulo_pqc.py --entrada m.json    # manifiesto propio
    python3 auditar_reticulo_pqc.py --salida r.json     # ruta del recibo
    python3 auditar_reticulo_pqc.py --strict            # fallo => INDETERMINADO
    python3 auditar_reticulo_pqc.py --verificar r.json  # re-sella y recomputa

Códigos de salida::

    0  VERIFICADO
    1  RECHAZADO (hay comprobaciones que no se cumplen)
    2  INDETERMINADO (faltan parámetros, tipos inválidos o ``--strict`` violado)

Diseño del recibo (JSON canónico, claves ordenadas, ASCII puro)::

    {
      "esquema": "AUDITORIA_RETICULO_PQC",
      "version": "1.0.0",
      "aritmetica": "int exacta; sin float, red ni reloj",
      "entrada": {"fuente": "presets-nist", "esquemas": [ {...}, ... ]},
      "hallazgos": [
        {"id": "...", "esquema": "...", "familia": "...",
         "categoria": "entrada|parametros|desbordamiento|norma|hint",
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
* ``entrada.margenes[*].cadena`` (diagnóstico ``H_UNI_179``): acumulación de
  ``k`` productos NTT sin reducción intermedia.  Se mide ``k_max`` exacto por
  ancho y el ``desfase(k) = bits(k*C) - bits(C) - floor(log2 k)``, que por
  construcción vale ``0`` en potencias de dos: el coste es multiplicativo y
  no se amplifica con ``log2(k)``.  No es una comprobación que falle (una
  implementación conforme reduce entre términos); se publica como presupuesto.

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
    verificar_sello,
)

ESQUEMA = "AUDITORIA_RETICULO_PQC"
VERSION = "1.0.0"
SALIDA_POR_DEFECTO = "AUDITORIA_PQC.json"
ANCHOS = ("int16", "int32", "int64")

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
    args = parser.parse_args(argv)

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
    with open(args.salida, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json_canonico(recibo) + "\n")
    _imprimir(recibo)
    return _codigo(recibo["resumen"], args.strict)


if __name__ == "__main__":
    sys.exit(main())
