"""``H_UNI_181`` — certificado positivo de Leech y extracción de ``C``.

Módulo aditivo de ``v0.45.0``.  No modifica bloques sellados.

La construcción positiva vive en ``sonda_turyn_positivo``: el giro ``phi`` de
orden ``3`` sobre ``L/2L`` da el subcódigo diagonal ``D`` de dimensión ``8``
(pesos ``16`` y ``24``), y una extensión explícita ``E`` de dimensión ``4``
en ``D^perp / D`` produce

    C = D + E,   dim C = 12,   q|C = 0,   min w(c) = 16.

El retículo ``Gamma = L^3 + (1/2) C`` es entero, par, de covolumen ``1`` y
mínimo ``4``.  Su capa mínima es

    195 840 vectores de pegamento de norma 4
    +   720 raíces de L^3
    = 196 560 vectores de norma 4.

El certificado de Gram se calcula sobre ``2 Gamma``: ``det(2 Gamma) = 2^24``
y la Gram de ``Gamma`` es entera, par, de determinante ``1`` y diagonal
mínima ``4``.  Por unicidad del retículo de Leech, ``Gamma`` es ``Lambda_24``.

Además se registra la obstrucción de ``golay.py``: el código binario
``G_24`` no puede ser ``C`` con los bloques alineados a un trio de octads,
porque cada octad cae en un solo bloque con peso ``4`` u ``8``.  El desglose
``1 104 + 97 152 + 98 304`` es el reparto estándar de las tres formas de la
capa mínima de Leech; se incluye como comprobación aritmética del total.
"""

from . import densidad_reticulo as _dr
from . import golay as _golay
from . import sonda_turyn_positivo as _stp
from .exacto import contiene_float, contiene_ruta_absoluta

_DIM = 24
_MIN = 4
_COVOL = 1
_VECTORES = 196560


def desglose_estandar():
    """Las tres formas estándar de la capa mínima de Leech.

    ``1 104 = C(24,2)*4`` (forma ``(4^2, 0^22)``), ``97 152 = 759*2^7``
    (octads con signo par) y ``98 304 = 4096*24`` (forma ``(3,1^23)``).
    Es el reparto de la normalización estándar; el certificado de ``Gamma``
    usa su propio conteo ``195 840 + 720``.
    """
    forma_4_4 = (24 * 23 // 2) * 4
    forma_octad = 759 * (2 ** 7)
    forma_3_1 = 4096 * 24
    return {
        "forma_4_4": forma_4_4,
        "forma_octad": forma_octad,
        "forma_3_1": forma_3_1,
        "total": forma_4_4 + forma_octad + forma_3_1,
        "coincide": (forma_4_4 + forma_octad + forma_3_1) == _VECTORES,
    }


def certificado():
    """Certificado exacto de la construcción positiva y del cociente ``C``."""
    positivo = _stp.resumen()
    obstruccion = _golay.resumen()
    densidad = _dr.evaluar_densidad(_DIM, _MIN, _COVOL)
    formas = desglose_estandar()
    capa = {
        "pegamento": positivo["vectores_norma4_pegamento"],
        "raices_l3": positivo["raices_l3"],
        "total": positivo["vectores_norma4"],
        "desglose_estandar": formas,
    }
    se_cumple = bool(
        positivo["dim_c"] == 12
        and positivo["clases"] == 4096
        and positivo["q_cero"] is True
        and positivo["min_peso"] == 16
        and positivo["pesos"] == {16: 2925, 24: 1170}
        and positivo["vectores_norma4"] == _VECTORES
        and positivo["vectores_norma4_pegamento"] == 195840
        and positivo["raices_l3"] == 720
        and positivo["covol"] == _COVOL
        and positivo["minimo"] == _MIN
        and positivo["norma2"] == 0
        and positivo["gram"]["det_gamma"] == 1
        and positivo["gram"]["det_2gamma"] == 2 ** 24
        and positivo["gram"]["diagonal_par"] is True
        and positivo["gram"]["min_diagonal"] == 4
        and densidad["rc"] == 0
        and densidad["delta2"] == 1
        and densidad["cumple"] is True
        and formas["coincide"] is True
        and obstruccion["se_cumple"] is True
    )
    return {
        "codigo": {
            "dim_d": positivo["dim_d"],
            "dim_e": positivo["dim_e"],
            "dim_c": positivo["dim_c"],
            "clases": positivo["clases"],
            "q_cero": positivo["q_cero"],
            "pesos": positivo["pesos"],
            "min_peso": positivo["min_peso"],
            "generadores": _stp.generadores(),
        },
        "gram": positivo["gram"],
        "capa_minima": capa,
        "densidad": densidad,
        "golay": obstruccion,
        "se_cumple": se_cumple,
    }


def construir_leech():
    """Bloque aditivo ``v0.45.0`` con la ley ``H_UNI_181``."""
    detalle = certificado()
    ley = {
        "nombre": "H_UNI_181",
        "identificacion": (
            "C = D + E de dimensión 12, q|C = 0 y min w = 16; "
            "Gamma = L^3 + (1/2)C es par unimodular de mínimo 4 con "
            "195840 + 720 = 196560 vectores de norma 4; G_24 no puede ser C "
            "alineado con un trio de octads"),
        "detalle": detalle,
        "se_cumple": bool(detalle["se_cumple"]),
    }
    leyes = {"H_UNI_181": ley}
    todas = all(ley["se_cumple"] for ley in leyes.values())
    bloque = {
        "codigo": dict(detalle["codigo"]),
        "gram": dict(detalle["gram"]),
        "capa_minima": dict(detalle["capa_minima"]),
        "densidad": dict(detalle["densidad"]),
        "golay": dict(detalle["golay"]),
        "leyes": leyes,
        "todas": bool(todas),
        "limites": {
            "dimension": _DIM,
            "minimo": _MIN,
            "covol": _COVOL,
            "clases": 4096,
            "vectores_minimos": _VECTORES,
            "leyes": 1,
        },
    }
    bloque["sin_float"] = not contiene_float(bloque)
    bloque["sin_rutas_absolutas"] = not contiene_ruta_absoluta(bloque)
    return bloque


__all__ = [
    "certificado",
    "construir_leech",
    "desglose_estandar",
]
