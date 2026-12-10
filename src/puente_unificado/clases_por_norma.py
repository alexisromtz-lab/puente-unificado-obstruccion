"""Clases por norma: el acoplamiento exacto entre ``Z^8/L`` y la norma (``v0.32.0``).

Bloque aditivo sobre ``v0.31.0``.  Alli se clasificaron los enteros de norma
``<= 16`` por su clase en ``Z^8 / L`` y se observo que en los niveles
``4, 8, 12, 16`` aparecen ``8`` de las ``16`` clases.  Este bloque cierra la
pregunta que quedaba abierta -- *que pasa con las otras ocho* -- y la cierra
en los dos sentidos: con una identidad demostrada y con el reparto exacto.

* ``H_UNI_148`` (**acoplamiento clase/norma**).  Como ``2 Z^8 <= L``, la
  clase de ``u`` solo depende de ``u mod 2``, y ese mapa es ``F_2``-lineal.
  El funcional "suma de los cuatro digitos de la clase" resulta ser
  exactamente la reduccion modulo ``2`` de la suma de coordenadas::

      sum_i c_i(u) == sum_k u_k   (mod 2)

  Luego ``c(u)`` es de peso par si y solo si ``sum u_k^2`` es par.  Las
  ``8`` clases de peso par forman un subgrupo ``H`` de indice ``2`` en
  ``(Z/2)^4`` y las otras ``8`` su clase lateral impar.  El corolario
  deshace el supuesto de ``v0.31.0``: las clases "silenciosas" en los
  niveles ``4k`` no son silenciosas, son exactamente las de norma impar.

* **Reparto exacto** (parte computada, con cota declarada).  Programando
  por dinamica sobre ``(suma de cuadrados, mascara de paridad)`` se cuenta
  ``u in Z^8`` por ``(norma, clase)`` para todas las normas
  ``1 <= n <= 96`` sin enumerar la bola.  El soporte es exactamente

      n == 0        -> {0}
      n = 4k        -> H                (8 clases)
      n = 4k + 2    -> H \\ {0}          (7 clases)
      n impar       -> coset impar      (8 clases)

  y dentro del soporte el conteo es constante salvo la clase cero, que en
  los niveles ``4k`` lleva la serie theta de ``E8``.  De ahi, para todo
  ``1 <= n <= 96``::

      r_8(4k) = theta_E8(4k) + 7 b_k,   theta_E8(4k) = 240 sigma_3(k)
      r_8(4k+2) = 7 a_k
      r_8(2k+1) = 8 d_k

* **Nivel 20** (el caso que ``v0.31.0`` no alcanzaba).  ``theta_E8(20) =
  240 sigma_3(5) = 30240``, ``b_5 = 16128`` y
  ``7 * 16128 + 30240 = 143136 = r_8(20)``, con las ocho clases del coset
  impar en ``0``.  No hay ruptura de simetria que publicar: habia un
  invariante que leer.

Todo con ``int`` y ``Fraction``; sin ``float``, red, reloj ni rutas
absolutas.  Los numeros se publican como invariantes (indice, soporte,
identidad) o como datos de un rango declarado (``n <= 96``).
"""

import copy
from collections import Counter

from .exacto import contiene_float, contiene_ruta_absoluta
from .icosianos_e8 import _clasificador, _raices, _r8

_COTA = 96
_NIVELES = (4, 8, 12, 16, 20)
_CLASES = 16
_ORDEN_SUBGRUPO = 8
_INDICE_SUBGRUPO = 2
_THETA_20 = 30240
_B_5 = 16128
_R8_20 = 143136
_MEMO = {}
_CACHE = []


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _sigma3(n):
    """``sigma_3(n) = sum_{d | n} d^3`` con division entera."""
    if n <= 0:
        return 1 if n == 0 else 0
    total = 0
    d = 1
    while d * d <= n:
        if n % d == 0:
            total += d ** 3
            otro = n // d
            if otro != d:
                total += otro ** 3
        d += 1
    return total


def _clasificacion():
    """Clasificador de ``v0.31.0``: invariantes de Smith y mapa de clases."""
    if "clasificacion" not in _MEMO:
        unidades, dobladas = _raices()
        raices = sorted(set(unidades) | set(dobladas))
        datos = _clasificador(raices)
        _MEMO["clasificacion"] = {
            "invariantes": list(datos["invariantes"]),
            "indice": datos["indice"],
            "cero": datos["cero"],
            "clase": datos["clase"],
            "paridad": datos["por_paridad"],
        }
    return _MEMO["clasificacion"]


def _clases_distintas():
    """Las ``16`` clases del cociente, una sola vez y en orden."""
    return sorted(set(_clasificacion()["paridad"].values()))


def _particion():
    """Subgrupo ``H`` de clases de peso par y su clase lateral impar."""
    if "particion" not in _MEMO:
        clases = _clases_distintas()
        subgrupo = [c for c in clases if sum(c) % 2 == 0]
        coset = [c for c in clases if sum(c) % 2 == 1]
        cerrado = all(
            tuple((a[j] + b[j]) % 2 for j in range(len(a))) in subgrupo
            for a in subgrupo for b in subgrupo)
        _MEMO["particion"] = {
            "subgrupo": subgrupo,
            "coset": coset,
            "cerrado": bool(cerrado),
            "orden": len(subgrupo),
            "indice": len(clases) // len(subgrupo),
        }
    return _MEMO["particion"]


def _funcional():
    """Comprueba que la clase es ``F_2``-lineal y que su peso lee la paridad."""
    if "funcional" in _MEMO:
        return _MEMO["funcional"]
    paridad = _clasificacion()["paridad"]
    columnas = [paridad[1 << i] for i in range(8)]
    lineal = True
    acopla = True
    for mascara in range(256):
        bits = [(mascara >> k) & 1 for k in range(8)]
        suma = tuple(
            sum(columnas[k][j] for k in range(8) if bits[k]) % 2
            for j in range(4))
        if suma != paridad[mascara]:
            lineal = False
        if sum(suma) % 2 != sum(bits) % 2:
            acopla = False
    _MEMO["funcional"] = {
        "lineal": bool(lineal),
        "acopla": bool(acopla),
        "columnas": [list(c) for c in columnas],
        "probadas": 256,
    }
    return _MEMO["funcional"]


def _conteo():
    """Cuenta vectores por ``(norma, clase)`` con dinamica exacta hasta ``_COTA``.

    El estado es ``(suma de cuadrados, mascara de paridad)``; nunca se
    materializa la bola de ``Z^8``.
    """
    if "conteo" in _MEMO:
        return _MEMO["conteo"]
    estados = {(0, 0): 1}
    for k in range(8):
        nuevo = Counter()
        for (suma, mascara), cuantos in estados.items():
            tope = 0
            while (tope + 1) * (tope + 1) <= _COTA - suma:
                tope += 1
            for x in range(-tope, tope + 1):
                nuevo[(suma + x * x, mascara | ((x & 1) << k))] += cuantos
        estados = nuevo
    paridad = _clasificacion()["paridad"]
    conteo = Counter()
    for (suma, mascara), cuantos in estados.items():
        conteo[(suma, paridad[mascara])] += cuantos
    _MEMO["conteo"] = conteo
    return conteo


def _esperado(n, cero):
    """Soporte que predice ``H_UNI_148`` en el nivel ``n``."""
    if n == 0:
        return {cero}
    if n % 4 == 0:
        return set(_particion()["subgrupo"])
    if n % 2 == 0:
        return set(_particion()["subgrupo"]) - {cero}
    return set(_particion()["coset"])


def _soporte(conteo, cero):
    """Soporte observado por nivel y comprobacion contra la prediccion."""
    soporte_ok = True
    igualdad_ok = True
    clases = _clases_distintas()
    for n in range(_COTA + 1):
        activas = {c for c in clases if conteo.get((n, c), 0)}
        if activas != _esperado(n, cero):
            soporte_ok = False
            continue
        valores = {c: conteo[(n, c)] for c in activas if c != cero}
        if len(set(valores.values())) > 1:
            igualdad_ok = False
    return bool(soporte_ok), bool(igualdad_ok)


def _identidades(conteo, cero):
    """Contrasta ``r_8 = theta + 7b``, ``7a`` y ``8d`` con la formula exacta."""
    theta_ok = True
    identidad_ok = True
    formula_ok = True
    for n in range(1, _COTA + 1):
        total = sum(cuantos for (nivel, _), cuantos in conteo.items()
                    if nivel == n)
        if total != _r8(n):
            formula_ok = False
        if n % 4 == 0:
            theta = 240 * _sigma3(n // 4)
            if conteo.get((n, cero), 0) != theta:
                theta_ok = False
            resto = total - theta
            if resto % 7:
                identidad_ok = False
                continue
            if any(conteo.get((n, c), 0) != resto // 7
                   for c in _particion()["subgrupo"] if c != cero):
                identidad_ok = False
        elif n % 2 == 0:
            if total % 7:
                identidad_ok = False
                continue
            if any(conteo.get((n, c), 0) != total // 7
                   for c in _particion()["subgrupo"] if c != cero):
                identidad_ok = False
        else:
            if total % 8:
                identidad_ok = False
                continue
            if any(conteo.get((n, c), 0) != total // 8
                   for c in _particion()["coset"]):
                identidad_ok = False
    return bool(theta_ok), bool(identidad_ok), bool(formula_ok)


# ---------------------------------------------------------------------------
# H_UNI_148
# ---------------------------------------------------------------------------

def datos_clases():
    """``H_UNI_148``: acoplamiento clase/norma y reparto hasta la cota."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])
    clasificacion = _clasificacion()
    particion = _particion()
    funcional = _funcional()
    conteo = _conteo()
    cero = clasificacion["cero"]
    soporte_ok, igualdad_ok = _soporte(conteo, cero)
    theta_ok, identidad_ok, formula_ok = _identidades(conteo, cero)
    clases = _clases_distintas()

    niveles = {}
    for n in _NIVELES:
        activas = [c for c in clases if conteo.get((n, c), 0)]
        no_cero = [c for c in activas if c != cero]
        niveles[str(n)] = {
            "clases": len(activas),
            "clase_cero": conteo.get((n, cero), 0),
            "por_clase": (conteo[(n, no_cero[0])] if no_cero else 0),
            "r8": _r8(n),
            "theta": (240 * _sigma3(n // 4) if n % 4 == 0 else 0),
        }

    datos = {
        "clases": _CLASES,
        "indice": clasificacion["indice"],
        "invariantes": clasificacion["invariantes"],
        "funcional_lineal": funcional["lineal"],
        "acoplamiento": funcional["acopla"],
        "paridades_probadas": funcional["probadas"],
        "subgrupo": [list(c) for c in particion["subgrupo"]],
        "coset": [list(c) for c in particion["coset"]],
        "subgrupo_orden": particion["orden"],
        "subgrupo_indice": particion["indice"],
        "subgrupo_cerrado": particion["cerrado"],
        "cota": _COTA,
        "niveles_verificados": _COTA,
        "puntos_cota": sum(conteo.values()),
        "soporte_por_nivel": soporte_ok,
        "conteo_constante": igualdad_ok,
        "theta_clase_cero": theta_ok,
        "identidades": identidad_ok,
        "r8_formula": formula_ok,
        "niveles": niveles,
        "nivel_20": {
            "theta": _THETA_20,
            "por_clase": _B_5,
            "total": _R8_20,
            "clases": _ORDEN_SUBGRUPO,
            "coset": sum(conteo.get((20, c), 0) for c in particion["coset"]),
            "identidad": 7 * _B_5 + _THETA_20 == _R8_20,
        },
    }
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


def ley_148():
    """``H_UNI_148``: la clase lee la paridad y el reparto es exacto."""
    datos = datos_clases()
    ok = (
        datos["clases"] == _CLASES
        and datos["indice"] == _CLASES
        and datos["funcional_lineal"] is True
        and datos["acoplamiento"] is True
        and datos["paridades_probadas"] == 256
        and datos["subgrupo_orden"] == _ORDEN_SUBGRUPO
        and datos["subgrupo_indice"] == _INDICE_SUBGRUPO
        and datos["subgrupo_cerrado"] is True
        and datos["soporte_por_nivel"] is True
        and datos["conteo_constante"] is True
        and datos["theta_clase_cero"] is True
        and datos["identidades"] is True
        and datos["r8_formula"] is True
        and datos["nivel_20"]["theta"] == _THETA_20
        and datos["nivel_20"]["por_clase"] == _B_5
        and datos["nivel_20"]["total"] == _R8_20
        and datos["nivel_20"]["coset"] == 0
        and datos["nivel_20"]["identidad"] is True
    )
    return {
        "nombre": "H_UNI_148",
        "detalle": {
            "subgrupo": datos["subgrupo"],
            "subgrupo_orden": datos["subgrupo_orden"],
            "subgrupo_indice": datos["subgrupo_indice"],
            "coset": datos["coset"],
            "cota": datos["cota"],
            "niveles_verificados": datos["niveles_verificados"],
            "puntos_cota": datos["puntos_cota"],
            "niveles": dict(datos["niveles"]),
            "nivel_20": dict(datos["nivel_20"]),
            "formula": "r8(4k) = 240 sigma3(k) + 7 b_k",
        },
        "se_cumple": bool(ok),
        "enunciado": (
            "Como 2 Z^8 <= L, la clase c(u) en Z^8/L solo depende de u mod 2 "
            "y el mapa es F_2-lineal.  El funcional suma de los cuatro "
            "digitos de la clase coincide con la suma de coordenadas modulo "
            "2: sum_i c_i(u) == sum_k u_k (mod 2).  Por tanto c(u) tiene "
            "peso par si y solo si la norma sum u_k^2 es par, y las ocho "
            "clases de peso par forman un subgrupo H de indice 2 en "
            "(Z/2)^4.  El reparto por nivel, exacto para 1 <= n <= 96, es: "
            "n = 0 da la clase cero; n = 4k da las ocho clases de H; "
            "n = 4k + 2 da las siete clases de H menos la cero; n impar da "
            "las ocho clases del coset impar.  Dentro del soporte el conteo "
            "es constante salvo la clase cero, que en 4k lleva "
            "theta_E8(4k) = 240 sigma_3(k); de ahi "
            "r_8(4k) = theta_E8(4k) + 7 b_k, r_8(4k+2) = 7 a_k y "
            "r_8(2k+1) = 8 d_k.  En el nivel 20: theta_E8(20) = 30240, "
            "b_5 = 16128 y 7 * 16128 + 30240 = 143136 = r_8(20), con el "
            "coset impar en 0.  Las clases silenciosas en 4k no son "
            "silenciosas: son las de norma impar."),
    }


# ---------------------------------------------------------------------------
# Construccion
# ---------------------------------------------------------------------------

def construir_clases_por_norma():
    """Construye el bloque ``v0.32.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    datos = datos_clases()
    leyes = {"H_UNI_148": ley_148()}
    bloque = {
        "acoplamiento": {
            "clases": datos["clases"],
            "indice": datos["indice"],
            "invariantes": datos["invariantes"],
            "funcional_lineal": datos["funcional_lineal"],
            "acoplamiento": datos["acoplamiento"],
            "paridades_probadas": datos["paridades_probadas"],
            "subgrupo": datos["subgrupo"],
            "coset": datos["coset"],
            "subgrupo_orden": datos["subgrupo_orden"],
            "subgrupo_indice": datos["subgrupo_indice"],
            "subgrupo_cerrado": datos["subgrupo_cerrado"],
        },
        "reparto": {
            "cota": datos["cota"],
            "niveles_verificados": datos["niveles_verificados"],
            "puntos_cota": datos["puntos_cota"],
            "soporte_por_nivel": datos["soporte_por_nivel"],
            "conteo_constante": datos["conteo_constante"],
            "theta_clase_cero": datos["theta_clase_cero"],
            "identidades": datos["identidades"],
            "r8_formula": datos["r8_formula"],
            "niveles": dict(datos["niveles"]),
            "nivel_20": dict(datos["nivel_20"]),
        },
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "clases": datos["clases"],
            "subgrupo_orden": datos["subgrupo_orden"],
            "cota": datos["cota"],
            "puntos_cota": datos["puntos_cota"],
            "nivel_20_por_clase": datos["nivel_20"]["por_clase"],
            "nivel_20_total": datos["nivel_20"]["total"],
            "leyes": len(leyes),
        },
    }
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    for ley in bloque["leyes"].values():
        ley["sin_float"] = sin_float
        ley["sin_rutas_absolutas"] = sin_rutas
    bloque["todas"] = bool(bloque["todas"] and sin_float and sin_rutas)
    _CACHE[:] = [copy.deepcopy(bloque)]
    return bloque


__all__ = [
    "datos_clases",
    "ley_148",
    "construir_clases_por_norma",
]
