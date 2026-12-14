"""Densidad exacta de retículos y dirección del pegado de Turyn.

Módulo aditivo de preparación para ``v0.45.0``.  No modifica ningún bloque
sellado ni entra todavía en el recibo; fija la métrica correcta antes de
intentar la construcción positiva de Leech.

Convención del corpus: el ``det`` que publican los bloques (``tl_det_l``,
``tl_turyn_det``) es el **covolumen** ``V``, el determinante de una base, con
``V**2 == det(Gram)``.  Para ``L`` (``v0.44.0``) es ``16``; su Gram tiene
determinante ``256``.  Confundir ambos es el error que produce valores como
``4`` para ``Lambda``.

Con norma mínima al cuadrado ``m`` y covolumen ``V``, el radio de
empaquetamiento es ``rho = sqrt(m)/2`` y la densidad de centro (adimensional,
no invariante de escala) es

    delta_c = rho**n / V = m**(n/2) / (2**n * V)        (n par, m entero).

Su cuadrado es la forma que se compara con las cotas de este módulo:

    delta_c**2 = m**n / (4**n * V**2).

La densidad de empaquetamiento es ``Delta = V_n * delta_c``, donde ``V_n`` es
el volumen de la bola unitaria; ``Delta`` sí es invariante de escala.  Por eso
no se puede comparar ``delta_c**2`` con una cota de ``Delta`` sin el factor
``V_n**2`` que usa :func:`cota_blichfeldt_cuadrado`.

Cotas óptimas exactas de ``delta_c**2`` que se citan aquí (no universales):
``A1 = 1/4``, ``A2 = 1/12``, ``FCC = 1/32``, ``D4 = 1/64``, ``E8 = 1/256`` y
Leech ``= 1``.  En dimensiones sin cota exacta se usa la cota de Blichfeldt
sobre la densidad de empaquetamiento,

    Delta <= (n+2)/2 * 2**(-n/2),

convertida a ``delta_c**2`` con ``pi > 157/50`` (racional exacto).  La cota de
Blichfeldt es válida en toda dimensión pero no es óptima; por eso las
dimensiones conocidas usan siempre su cota exacta.

Consecuencia exacta para ``v0.44.0``: ``Lambda`` tiene
``delta_c**2 = 8**24 / (4**24 * (2**22)**2) = 2**-20 <= 1``: es un retículo
válido y **disperso**, no un imposible.  La razón por la que no es Leech es
direccional: ``Lambda`` es un **subretículo** de ``L**3`` de índice ``2**10``
(``V`` pasa de ``2**12`` a ``2**22``), mientras que Leech tendría que ser un
**superretículo** de ``L**3`` de índice ``2**12`` (``V`` baja de ``2**12`` a
``1``).  El pegado correcto añade clases, no las restringe.
"""

from fractions import Fraction
from math import factorial as _factorial

from .exacto import contiene_float, contiene_ruta_absoluta

#: Covolúmenes exactos del bloque ``turyn_leech`` (determinante de la base).
COVOL_L = 16
COVOL_L3 = COVOL_L ** 3          # 4096 = 2**12
COVOL_LAMBDA = 2 ** 22
COVOL_LEECH = 1

#: Determinante de la matriz de Gram de ``L``: ``covol**2``.
DET_GRAM_L = COVOL_L ** 2        # 256

#: Normas mínimas al cuadrado.
MIN_L = 4
MIN_L3 = 4
MIN_LAMBDA = 8
MIN_LEECH = 4

#: Cotas óptimas de densidad de centro (teoremas citados en el docstring).
COTAS_OPTIMAS = {8: Fraction(1, 16), 24: Fraction(1, 1)}

#: Cotas óptimas exactas de ``delta**2`` para retículos en dimensiones
#: conocidas.  ``delta**2`` es el cuadrado de la densidad de centro.
COTAS_OPTIMAS_CUADRADO = {
    1: Fraction(1, 4),      # A1
    2: Fraction(1, 12),     # A2 hexagonal
    3: Fraction(1, 32),     # FCC/D3 (Gauss; Hales entre todos los empaquetados)
    4: Fraction(1, 64),     # D4 (Korkine-Zolotareff, retículos)
    8: Fraction(1, 256),    # E8 (Viazovska)
    24: Fraction(1, 1),     # Leech (Cohn-Kumar)
}


def delta_cuadrado(n, min_sq, covol):
    """``delta^2 = min^n / (4^n * covol^2)`` en aritmética exacta.

    ``min_sq`` es la **norma mínima al cuadrado** (convención del corpus:
    ``turyn.minimo = 8``).  ``covol`` es el determinante de una base, no el
    determinante de la matriz de Gram: ``det(Gram) = covol**2``.  La fórmula
    vale para cualquier ``n`` entero positivo; para ``n`` impar no se extrae
    ninguna raíz.
    """
    if not isinstance(n, int) or isinstance(n, bool) or n <= 0:
        raise ValueError("n debe ser un entero positivo")
    if not isinstance(min_sq, int) or isinstance(min_sq, bool) or min_sq <= 0:
        raise ValueError("min_sq debe ser un entero positivo")
    if not isinstance(covol, int) or isinstance(covol, bool) or covol <= 0:
        raise ValueError("covol debe ser un entero positivo")
    return Fraction(min_sq ** n, (4 ** n) * covol ** 2)


def delta_cuadrado_gram(n, min_sq, det_gram):
    """``delta^2`` desde ``det(Gram) = covol**2``.

    Útil cuando el covolumen no es entero (por ejemplo ``A2``, con
    ``det(Gram) = 3`` y ``min_sq = 2``): no se aproxima ninguna raíz.
    """
    if not isinstance(n, int) or isinstance(n, bool) or n <= 0:
        raise ValueError("n debe ser un entero positivo")
    if not isinstance(min_sq, int) or isinstance(min_sq, bool) or min_sq <= 0:
        raise ValueError("min_sq debe ser un entero positivo")
    if (not isinstance(det_gram, int) or isinstance(det_gram, bool)
            or det_gram <= 0):
        raise ValueError("det_gram debe ser un entero positivo")
    return Fraction(min_sq ** n, (4 ** n) * det_gram)


def cota_optima_cuadrado(n):
    """Cota exacta de ``delta**2`` si se conoce la dimensión; si no, ``None``."""
    if not isinstance(n, int) or isinstance(n, bool) or n <= 0:
        raise ValueError("n debe ser un entero positivo")
    return COTAS_OPTIMAS_CUADRADO.get(n)


def _volumen_bola_cuadrado(n):
    """``V_n**2 = C_n * pi**(2*floor(n/2))`` con ``C_n`` racional.

    Para ``n = 2k``: ``V_n = pi^k / k!``.
    Para ``n = 2k+1``: ``V_n = pi^k * 2^(2k+2) (k+1)! / (2k+2)!``.
    """
    k = n // 2
    if n % 2 == 0:
        return Fraction(1, _factorial(k) ** 2), 2 * k
    numerador = (2 ** (2 * k + 2)) * _factorial(k + 1)
    denominador = _factorial(2 * k + 2)
    return Fraction(numerador ** 2, denominador ** 2), 2 * k


def cota_blichfeldt_cuadrado(n):
    """Cota superior racional de ``delta**2`` por Blichfeldt (1929).

    Blichfeldt prueba, para la densidad de empaquetamiento ``Delta``,

        ``Delta <= (n+2)/2 * 2**(-n/2)``.

    Como ``Delta = delta * V_n`` y ``delta**2`` es lo que se compara aquí,

        ``delta**2 <= ((n+2)**2/4) * 2**(-n) / V_n**2``.

    ``V_n**2`` es un múltiplo racional de una potencia par de ``pi``; se usa
    ``pi > 157/50`` para convertirlo en una cota racional exacta.  La cota es
    válida en toda dimensión, pero no es óptima: en ``n = 1, 2, 3, 4, 8, 24``
    se prefiere la cota exacta de :data:`COTAS_OPTIMAS_CUADRADO`.
    """
    if not isinstance(n, int) or isinstance(n, bool) or n <= 0:
        raise ValueError("n debe ser un entero positivo")
    c_n, potencia = _volumen_bola_cuadrado(n)
    inv_volumen2 = Fraction(1, 1) / (
        c_n * Fraction(157, 50) ** potencia)
    b2 = Fraction((n + 2) ** 2, 4) * Fraction(1, 2 ** n)
    return b2 * inv_volumen2


def cota_densidad_cuadrado(n):
    """Devuelve ``(cota, tipo)``: exacta si se conoce; si no, Blichfeldt."""
    exacta = cota_optima_cuadrado(n)
    if exacta is not None:
        return exacta, "exacta"
    return cota_blichfeldt_cuadrado(n), "blichfeldt"


def _ficha_densidad(nombre, n, min_sq, delta2, covol=None, det_gram=None,
                    motivo=None):
    cota, tipo = cota_densidad_cuadrado(n)
    cumple = delta2 <= cota
    return {
        "nombre": nombre,
        "n": n,
        "min_sq": min_sq,
        "covol": covol,
        "det_gram": det_gram,
        "delta2": delta2,
        "cota": cota,
        "tipo": tipo,
        "rc": 0 if cumple else 2,
        "cumple": cumple,
        "motivo": motivo,
    }


def evaluar_densidad(n, min_sq, covol):
    """Falsificador fail-closed desde ``(n, min_sq, covol)``.

    ``rc = 0`` si ``delta**2 <= cota``; ``rc = 2`` si la viola o si la entrada
    no es válida.  No hay un estado intermedio: la comprobación es cerrada.
    """
    try:
        delta2 = delta_cuadrado(n, min_sq, covol)
    except (TypeError, ValueError) as exc:
        return {"nombre": None, "n": n, "min_sq": min_sq, "covol": covol,
                "det_gram": None, "delta2": None, "cota": None,
                "tipo": None, "rc": 2, "cumple": False,
                "motivo": str(exc)}
    return _ficha_densidad(None, n, min_sq, delta2, covol=covol)


def evaluar_densidad_gram(n, min_sq, det_gram):
    """Falsificador fail-closed desde ``(n, min_sq, det(Gram))``."""
    try:
        delta2 = delta_cuadrado_gram(n, min_sq, det_gram)
    except (TypeError, ValueError) as exc:
        return {"nombre": None, "n": n, "min_sq": min_sq, "covol": None,
                "det_gram": det_gram, "delta2": None, "cota": None,
                "tipo": None, "rc": 2, "cumple": False,
                "motivo": str(exc)}
    return _ficha_densidad(None, n, min_sq, delta2, det_gram=det_gram)


def tabla_densidades():
    """Tabla determinista de densidades verificadas y un imposible.

    Los casos válidos deben dar ``rc = 0``; ``(24, 8, 2**11)`` da
    ``delta**2 = 4 > 1`` y debe dar ``rc = 2``.
    """
    casos = (
        ("A1", 1, 1, 1, None),
        ("A2", 2, 2, None, 3),
        ("FCC_D3", 3, 2, 2, None),
        ("D4", 4, 2, 2, None),
        ("E8", 8, 2, 1, None),
        ("L_sqrt2_E8", 8, 4, 16, None),
        ("L3", 24, 4, COVOL_L3, None),
        ("Lambda_Turyn", 24, MIN_LAMBDA, COVOL_LAMBDA, None),
        ("Leech", 24, MIN_LEECH, COVOL_LEECH, None),
        ("imposible_24_8_2_11", 24, 8, 2 ** 11, None),
    )
    tabla = []
    for nombre, n, min_sq, covol, det_gram in casos:
        if covol is not None:
            ficha = evaluar_densidad(n, min_sq, covol)
        else:
            ficha = evaluar_densidad_gram(n, min_sq, det_gram)
        ficha["nombre"] = nombre
        tabla.append(ficha)
    return tabla



def centro_densidad(n, min_sq, covol):
    """Densidad de centro exacta ``m**(n/2) / (2**n * V)``.

    ``n`` debe ser par para que ``m**(n/2)`` sea entero y no aparezca ninguna
    raíz.  Lanza ``ValueError`` fuera de ese dominio en vez de aproximar.
    """
    if not isinstance(n, int) or isinstance(n, bool) or n <= 0 or n % 2:
        raise ValueError("n debe ser un entero positivo y par")
    if not isinstance(min_sq, int) or not isinstance(covol, int):
        raise ValueError("min_sq y covol deben ser enteros")
    if min_sq <= 0 or covol <= 0:
        raise ValueError("min_sq y covol deben ser positivos")
    return Fraction(min_sq ** (n // 2), (1 << n) * covol)


def cota_optima(n):
    """Cota óptima exacta de ``delta_c`` si está citada; si no, ``None``."""
    return COTAS_OPTIMAS.get(n)


def dentro_de_cota(n, min_sq, covol):
    """``delta_c <= cota`` si hay cota citada; ``None`` si no la hay.

    Es un falsificador **solo** en ``n = 8`` y ``n = 24`` (E8 y Leech).  Para
    otras dimensiones no se dispone de ``delta_max`` exacto y no se opina.
    """
    cota = cota_optima(n)
    if cota is None:
        return None
    return centro_densidad(n, min_sq, covol) <= cota


def indice(covol_fino, covol_grueso):
    """Índice ``[grueso : fino]`` cuando ``fino`` está contenido en ``grueso``.

    ``covol(fino) = indice * covol(grueso)``.  En el corpus ``Lambda`` es el
    fino y ``L**3`` el grueso: ``2**22 / 2**12 = 2**10``.
    """
    if covol_fino <= 0 or covol_grueso <= 0:
        raise ValueError("los covolúmenes deben ser positivos")
    if covol_fino % covol_grueso:
        raise ValueError("el índice no es entero")
    return covol_fino // covol_grueso


def metrica_gram_ingenua(n, min_sq, covol_como_det):
    """Valor de la métrica errónea ``m**n / (4**n * V)``, solo como diagnóstico.

    Usa el covolumen en el denominador de un ``det(Gram)`` y omite ``2**n``.
    Con los números de ``Lambda`` devuelve ``4``; no es una densidad ni una
    cota: es el artefacto que hay que evitar.
    """
    if not isinstance(n, int) or n <= 0:
        raise ValueError("n debe ser un entero positivo")
    if min_sq <= 0 or covol_como_det <= 0:
        raise ValueError("min_sq y covol_como_det deben ser positivos")
    return Fraction(min_sq ** n, (4 ** n) * covol_como_det)


def _ficha(n, min_sq, covol):
    delta = centro_densidad(n, min_sq, covol)
    cota = cota_optima(n)
    return {
        "n": n,
        "min_sq": min_sq,
        "covol": covol,
        "delta_c": delta,
        "cota": cota,
        "dentro": (delta <= cota) if cota is not None else None,
        "optimo": (delta == cota) if cota is not None else None,
    }


def diagnostico_turyn():
    """Números exactos de ``L``, ``L**3``, ``Lambda`` y Leech."""
    return {
        "L": _ficha(8, MIN_L, COVOL_L),
        "L3": _ficha(24, MIN_L3, COVOL_L3),
        "Lambda": _ficha(24, MIN_LAMBDA, COVOL_LAMBDA),
        "Leech": _ficha(24, MIN_LEECH, COVOL_LEECH),
        "det_gram_L": DET_GRAM_L,
        "indices": {
            "L3_en_Lambda": indice(COVOL_LAMBDA, COVOL_L3),
            "L3_en_Leech": indice(COVOL_L3, COVOL_LEECH),
        },
        "direccion": (
            "Lambda es subretículo de L**3 (índice 2**10); Leech requiere "
            "un superretículo de L**3 (índice 2**12): el pegado correcto "
            "añade clases, no las restringe"),
        "metrica_ingenua_Lambda": metrica_gram_ingenua(
            24, MIN_LAMBDA, COVOL_LAMBDA),
    }


def construir_densidad_reticulo():
    """Bloque aditivo ``v0.45.0`` con la ley ``H_UNI_179``.

    Recoge la tabla exacta de ``delta**2`` por covolumen y el falsificador
    fail-closed.  El caso imposible ``(24, 8, 2**11)`` debe devolver ``RC 2``.
    """
    tabla = tabla_densidades()
    aceptados = [f for f in tabla if f["rc"] == 0]
    rechazados = [f for f in tabla if f["rc"] == 2]
    ley = {
        "nombre": "H_UNI_179",
        "identificacion": (
            "delta**2 = m**n / (4**n V**2) con m norma mínima al cuadrado y "
            "V covolumen; cotas exactas en n=1,2,3,4,8,24 y Blichfeldt fuera "
            "de ellas; RC 2 si delta**2 > cota"),
        "detalle": {
            "tabla": tabla,
            "casos": len(tabla),
            "aceptados": len(aceptados),
            "rechazados": len(rechazados),
            "covol_L": COVOL_L,
            "det_gram_L": DET_GRAM_L,
            "covol_L3": COVOL_L3,
            "covol_lambda": COVOL_LAMBDA,
            "covol_leech": COVOL_LEECH,
        },
        "se_cumple": bool(
            len(tabla) == 10
            and len(aceptados) == 9
            and len(rechazados) == 1
            and all(f["rc"] == 0 and f["cumple"] is True
                    for f in aceptados)
            and rechazados[0]["nombre"] == "imposible_24_8_2_11"
            and rechazados[0]["delta2"] == Fraction(4)
            and rechazados[0]["cota"] == Fraction(1)
        ),
    }
    leyes = {"H_UNI_179": ley}
    bloque = {
        "tabla": tabla,
        "leyes": leyes,
        "todas": all(x["se_cumple"] for x in leyes.values()),
        "limites": {
            "casos": len(tabla),
            "dimensiones_exactas": sorted(COTAS_OPTIMAS_CUADRADO),
            "leyes": 1,
        },
    }
    bloque["sin_float"] = not contiene_float(bloque)
    bloque["sin_rutas_absolutas"] = not contiene_ruta_absoluta(bloque)
    return bloque


__all__ = [
    "construir_densidad_reticulo",
    "COVOL_L",
    "COVOL_L3",
    "COVOL_LAMBDA",
    "COVOL_LEECH",
    "DET_GRAM_L",
    "COTAS_OPTIMAS",
    "COTAS_OPTIMAS_CUADRADO",
    "centro_densidad",
    "cota_optima",
    "dentro_de_cota",
    "delta_cuadrado",
    "delta_cuadrado_gram",
    "cota_optima_cuadrado",
    "cota_blichfeldt_cuadrado",
    "cota_densidad_cuadrado",
    "evaluar_densidad",
    "evaluar_densidad_gram",
    "tabla_densidades",
    "indice",
    "metrica_gram_ingenua",
    "diagnostico_turyn",
]
