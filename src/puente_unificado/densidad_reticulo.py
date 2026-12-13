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

La densidad de empaquetamiento es ``delta = V_n * delta_c``, donde ``V_n`` es
el volumen de la bola unitaria; ``delta`` sí es invariante de escala.  Por eso
no se puede comparar ``delta_c`` con ``delta_max`` sin el factor ``V_n``.

Cotas óptimas exactas que se citan aquí (no universales):

* ``n = 8``: ``E8`` es el empaquetamiento de retículos más denso (Viazovska,
  2016), luego ``delta_c <= 1/16``.
* ``n = 24``: el retículo de Leech es el más denso (Cohn & Kumar, 2009), luego
  ``delta_c <= 1``.

Para otras dimensiones no se aplica ninguna cota exacta en este módulo y
``dentro_de_cota`` devuelve ``None`` (no se inventa un ``delta_max``).

Consecuencia exacta para ``v0.44.0``: ``Lambda`` tiene
``delta_c = 8**12 / (2**24 * 2**22) = 2**-10 = 1/1024 <= 1``: es un retículo
válido y **disperso**, no un imposible.  La razón por la que no es Leech es
direccional: ``Lambda`` es un **subretículo** de ``L**3`` de índice ``2**10``
(``V`` pasa de ``2**12`` a ``2**22``), mientras que Leech tendría que ser un
**superretículo** de ``L**3`` de índice ``2**12`` (``V`` baja de ``2**12`` a
``1``).  El pegado correcto añade clases, no las restringe.
"""

from fractions import Fraction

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


__all__ = [
    "COVOL_L",
    "COVOL_L3",
    "COVOL_LAMBDA",
    "COVOL_LEECH",
    "DET_GRAM_L",
    "COTAS_OPTIMAS",
    "centro_densidad",
    "cota_optima",
    "dentro_de_cota",
    "indice",
    "metrica_gram_ingenua",
    "diagnostico_turyn",
]
