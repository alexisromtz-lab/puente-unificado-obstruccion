"""Lente 2: defecto de frontera entero y torsion de la matriz de paridad.

La relajacion racional ``A x = b`` y el problema entero ``A x = b`` no son
lo mismo.  Para el ciclo impar ``C_3`` hay solucion racional unica
``x = (1/2,1/2,1/2)``, pero **no** hay solucion entera: el cokernel
``Z^m / A Z^n`` tiene torsion ``Z/2``.  Ese ``2`` es el defecto de frontera.

Tres certificados independientes, todos exactos:

1. **Smith.** Los factores invariantes de ``A`` son ``(1,1,2)`` para ``C_3``;
   el orden de torsion es ``2``.  Para ``C_4`` y el arbol no hay torsion.
2. **Multiplo minimo.** ``b`` no esta en la imagen, pero ``2 b`` si:
   ``A (1,1,1) = (2,2,2)``.  El orden de ``[b]`` en el cokernel es ``2``.
3. **Certificado de paridad.** Un vector ``y`` con ``y^T A = 0 (mod 2)`` y
   ``y^T b = 1 (mod 2)`` prueba que no hay solucion entera: reduciendo
   cualquier solucion modulo 2 se tendria ``0 = 1``.  Para ``C_3`` vale
   ``y = (1,1,1)``; para ``C_4`` el unico ``y`` del nucleo da ``y^T b = 0``.

El defecto es **global**: cualquier par de aristas es localmente
consistente (torsion trivial), y solo el ciclo completo produce torsion.
"""

from fractions import Fraction
from itertools import combinations

from .exacto import (
    invariantes_smith,
    rango_mod_p,
    rref_fracciones,
    resolver_entero,
    resolver_fracciones,
    torsion_de_smith,
)


def _rango_racional(A):
    if not A:
        return 0
    return rref_fracciones(A)[2]


def _solucion_racional(A, b):
    sol, info = resolver_fracciones(A, b)
    return sol, info


def _multiplo_minimo(A, b, limite):
    for p in range(1, limite + 1):
        x = resolver_entero(A, [p * v for v in b])
        if x is not None:
            return p, x
    return None, None


def _certificado_paridad(A, b):
    """Busca ``y`` con ``y^T A = 0 (mod 2)`` y ``y^T b = 1 (mod 2)``.

    El nucleo izquierdo de ``A`` sobre ``F_2`` es el nucleo de ``A^T``; se
    calcula con la RREF modular del paquete exacto.
    """
    from .exacto import resolver_mod_p

    m = len(A)
    n = len(A[0]) if m else 0
    AT = [[A[i][j] for i in range(m)] for j in range(n)]
    sol = resolver_mod_p(AT, [0] * n, 2)
    if not sol["consistente"] or not sol["nulidad"]:
        return None
    for y in sol["nulidad"]:
        y = [int(v) % 2 for v in y]
        yA = [sum(y[i] * A[i][j] for i in range(m)) % 2 for j in range(n)]
        yb = sum(y[i] * int(b[i]) for i in range(m)) % 2
        if all(v == 0 for v in yA) and yb == 1:
            return {
                "y": y,
                "yA_mod2": yA,
                "y_dot_b_mod2": yb,
                "verificado": True,
            }
    return None


def _defecto_de_matriz(A):
    """``L_Z - 1`` para una matriz entera (orden de torsion menos uno)."""
    smith = torsion_de_smith(A)
    return {
        "factores": smith["factores"],
        "L_Z": smith["orden"],
        "L_Q": 1,
        "delta": smith["orden"] - 1,
    }


def _defecto_por_pares(instancia, maximo=12):
    """Torsion de cada par de aristas: debe ser trivial (defecto local 0)."""
    A = instancia.matriz_paridad()
    salida = []
    for e1, e2 in list(combinations(range(instancia.m), 2))[:maximo]:
        sub = [A[e1], A[e2]]
        bloque = _defecto_de_matriz(sub)
        salida.append({
            "aristas": [e1, e2],
            "L_Z": bloque["L_Z"],
            "delta": bloque["delta"],
        })
    return salida


def analizar(instancia):
    A = instancia.matriz_paridad()
    b = instancia.vector_b()
    n = instancia.vertices
    m = instancia.m

    smith = invariantes_smith(A)
    torsion = torsion_de_smith(A)
    L_Z = torsion["orden"]
    delta_global = L_Z - 1

    sol_q, info_q = _solucion_racional(A, b)
    x_entera = resolver_entero(A, b)
    existe_entera = x_entera is not None

    limite = max(2, L_Z + 1)
    multiplo, x_multiplo = _multiplo_minimo(A, b, limite)
    dos_b = resolver_entero(A, [2 * v for v in b])

    certificado = _certificado_paridad(A, b)
    pares = _defecto_por_pares(instancia)
    local_consistente = all(p["delta"] == 0 for p in pares)

    return {
        "filas": m,
        "columnas": n,
        "rango_racional": _rango_racional(A),
        "rango_mod2": rango_mod_p(A, 2),
        "invariantes_smith": smith["factores"],
        "divisores_determinantes": smith["divisores"],
        "factores_torsion": torsion["factores"],
        "orden_torsion": L_Z,
        "L_Z": L_Z,
        "L_Q": 1,
        "delta_global": delta_global,
        "defecto_global": delta_global,
        "tiene_solucion_racional": sol_q is not None,
        "solucion_racional": sol_q,
        "tiene_solucion_entera": existe_entera,
        "solucion_entera": x_entera,
        "multiplo_minimo_de_b": multiplo,
        "multiplo_solucion": x_multiplo,
        "dos_b_en_imagen_entera": dos_b is not None,
        "certificado_paridad": certificado,
        "certificado_no_entero": certificado is not None,
        "defecto_por_pares": pares,
        "local_todo_consistente": local_consistente,
        "lectura": (
            "El ciclo es localmente consistente en cada par de aristas, "
            "pero el cokernel entero tiene torsion Z/%d: b no es imagen, "
            "2b si lo es." % L_Z
            if delta_global > 0
            else "Sin torsion: el sistema entero es consistente y b esta "
                 "en la imagen de A sobre Z."
        ),
    }
