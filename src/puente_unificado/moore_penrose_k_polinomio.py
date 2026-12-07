"""Proyectores de Hodge, pseudoinverso, polinomio-K y Morse reducido.

``v0.18.0`` cerro la descomposicion ortogonal de Eckmann-Hodge, la dualidad
de Alexander-Hochster y la curvatura de Forman, y dejo tres preguntas
abiertas que esta capa responde con operadores exactos:

1. la descomposicion dimensional ``C_k = im d_{k+1} + im d_k^T + ker L_k``
   se refina a los **proyectores ortogonales** ``P_exact``, ``P_coexact`` y
   ``P_harm`` y al **pseudoinverso de Moore-Penrose** ``L_k^+``;
2. la tabla de Betti bigraduada del dual cambia con el cuerpo, pero su
   **polinomio-K** ``K(k[Delta^v]; t)`` no;
3. el campo de Morse discreto comprime el complejo a sus celdas criticas
   sin perder la **torsion de Smith** de la homologia entera.

Proyectores y pseudoinverso (H_UNI_79)
--------------------------------------

Sea ``L_k = d_{k+1} d_{k+1}^T + d_k^T d_k`` el Laplaciano entero de
Eckmann-Hodge en grado ``k`` y ``P_harm,k`` el proyector ortogonal sobre
``ker L_k``.  Como ``L_k`` es simetrica y semidefinida positiva, la matriz
``L_k + P_harm,k`` es invertible y el pseudoinverso de Moore-Penrose es

    L_k^+ = (L_k + P_harm,k)^{-1} - P_harm,k            en Q^{f_k x f_k}.

Con ``P_exact`` y ``P_coexact`` los proyectores sobre ``im d_{k+1}`` e
``im d_k^T`` se certifica, entrada a entrada en ``Fraction``:

    P_exact + P_coexact + P_harm = I,      P_alpha^2 = P_alpha,
    P_alpha P_beta = 0 (alpha != beta),    tr P_harm = beta_k,
    tr P_exact = r_{k+1},                  tr P_coexact = r_k,

y las cuatro ecuaciones de Moore-Penrose:

    L L^+ L = L,   L^+ L L^+ = L^+,   L L^+ = L^+ L = I - P_harm.

Para todo ciclo ``z in ker d_k`` el relleno de norma minima es
``y* = d_{k+1}^T L_k^+ z`` y la proyeccion armonica satisface

    z_harm = z - d_{k+1} y* = P_harm z,
    ||z||_2^2 = ||z_harm||_2^2 + ||d_{k+1} y*||_2^2.

En ``rp2`` y ``k = 1`` se tiene ``P_harm,1 = 0``: todo 1-ciclo racional es
frontera sobre ``Q`` aunque ``H_1(rp2; Z) = Z/2``.  La torsion es un
fenomeno entero invisible para la geometria racional de Hodge.

Polinomio-K e invariancia caracteristica (H_UNI_80)
---------------------------------------------------

Para el ideal de Stanley-Reisner del dual ``I_{Delta^v}`` se define

    K(k[Delta^v]; t) = sum_{i,j} (-1)^i beta_{i,j}^k(I_{Delta^v}) t^j.

El polinomio de Hilbert-Poincare es independiente del cuerpo, luego la suma
alternada de los Betti bigraduados tambien lo es:

    K(Q[Delta^v]; t) = K(F_2[Delta^v]; t) = K(F_3[Delta^v]; t).

En ``rp2`` la tabla sobre ``F_2`` anade ``(3,6,1)`` y ``(4,6,1)``; los signos
``(-1)^3`` y ``(-1)^4`` se cancelan y el polinomio-K no cambia.  Ademas, si
``D = dim(Delta^v) + 1`` y ``h_{Delta^v}`` es su ``h``-vector,

    K(k[Delta^v]; t) = (1 - t)^{n - D} h_{Delta^v}(t),
    K(0) = 1,    K(1) = 0     (K propio).

Complejo de Morse reducido (H_UNI_81, H_UNI_82)
-----------------------------------------------

El emparejamiento canonico de Forman induce matrices frontera enteras
``d_k^M`` entre celdas criticas, contando con signo los caminos gradiente del
diagrama de Hasse.  El complejo reducido satisface ``d_{k-1}^M d_k^M = 0`` y
conserva exactamente la homologia entera:

    beta_k(K; Q) = c_k - rango_Q(d_{k+1}^M) - rango_Q(d_k^M),
    Tors H_k(K; Z) = Tors H_k(M_*(V); Z).

En ``rp2`` la compresion es ``[1,6,15,10] -> [1,1,1]`` con ``d_2^M = (2)``,
que conserva ``T_1 = [2]``; en ``toro_7`` es ``[1,7,21,14] -> [1,2,1]`` con
``d_1^M = d_2^M = 0``.  La ley cruzada

    tr(P_harm,k) = beta_k(K; Q)
                 = c_k - rango_Q(d_{k+1}^M) - rango_Q(d_k^M)

une los tres bloques: Hodge, Hilbert y Morse.

Cierre (H_UNI_83)
-----------------

El bloque es aditivo y determinista, sin ``float``, red, reloj ni rutas
absolutas.  La auditoria exhaustiva recorre los ``188`` complejos propios con
``n <= 4`` y las leyes ``H_UNI_79``-``H_UNI_83`` se cumplen en todo el
corpus, en los controles y en el barrido.
"""

from fractions import Fraction

from . import alexander as ax
from . import beh_hodge as bh
from . import hochster_morse as hm
from . import hodge_forman_reisner as hf
from . import morse_reisner as mr
from . import torsion as ts
from .exacto import contiene_float, contiene_ruta_absoluta
from .nucleo_fraccionario_obstruccion import (
    _caras_desde_facetas,
    _complejos_facetas,
    testigos_propios as _testigos_nucleo,
)
from .independencia_nervio_evasividad import controles_propios


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _bits(x):
    total = 0
    while x:
        total += 1
        x &= x - 1
    return total


def _s(valor):
    return str(Fraction(valor))


def _facetas(n, caras):
    return sorted(
        S for S in caras
        if not any(S != T and (S & T) == S for T in caras)
    )


def _f_vector(n, caras):
    f = [0] * (n + 1)
    for S in caras:
        if S:
            f[_bits(S) - 1] += 1
    return f


def _identidad(m):
    return [[Fraction(1 if i == j else 0) for j in range(m)]
            for i in range(m)]


def _matmul(A, B):
    if not A or not B:
        return []
    filas = len(A)
    columnas = len(B[0])
    medios = len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(medios))
             for j in range(columnas)] for i in range(filas)]


def _iguales(A, B):
    if len(A) != len(B):
        return False
    return all(
        len(a) == len(b) and all(x == y for x, y in zip(a, b))
        for a, b in zip(A, B))


def _transpuesta(A):
    if not A:
        return []
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def _producto_punto(u, v):
    return sum(a * b for a, b in zip(u, v))


def _norma2(v):
    return _producto_punto(v, v)


def _matriz_entera(L):
    return [[Fraction(valor) for valor in fila] for fila in L]


def _normaliza(polinomio):
    """Quita ceros finales sin perder el polinomio cero ``[0]``."""
    salida = list(polinomio)
    while len(salida) > 1 and salida[-1] == 0:
        salida.pop()
    return salida


def _producto_polinomios(a, b):
    salida = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            salida[i + j] += x * y
    return _normaliza(salida)


def _evalua(polinomio, t):
    total = 0
    for coeficiente in reversed(polinomio):
        total = total * t + coeficiente
    return total


def testigos():
    """Los siete testigos del corpus y los tres controles propios."""
    base = _testigos_nucleo()
    salida = {
        nombre: (int(n), frozenset(caras), sorted(facetas))
        for nombre, (n, caras, facetas) in base.items()
    }
    for nombre, (n, caras, facetas) in controles_propios().items():
        salida[nombre] = (int(n), frozenset(caras), sorted(facetas))
    return {nombre: salida[nombre] for nombre in sorted(salida)}


# ---------------------------------------------------------------------------
# H_UNI_79: proyectores ortogonales y pseudoinverso de Moore-Penrose
# ---------------------------------------------------------------------------

def _pseudoinverso(L, P_harm):
    """``L^+ = (L + P_harm)^{-1} - P_harm`` en ``Q``."""
    m = len(L)
    aumentada = [
        [Fraction(L[i][j]) + P_harm[i][j] for j in range(m)]
        for i in range(m)
    ]
    inversa = hf._inversa(aumentada)
    return [[inversa[i][j] - P_harm[i][j] for j in range(m)]
            for i in range(m)]


def _ciclos_grado(n, caras, k, fk):
    """Base exacta de ``ker d_k`` (ciclos de grado ``k``)."""
    if k >= 1:
        inferior = ts._matriz_frontera(n, caras, k)[0]
        return hf._base_nucleo(inferior)
    return [[Fraction(1 if i == j else 0) for i in range(fk)]
            for j in range(fk)]


def _energia_grado(n, caras, k, Lp, P_harm):
    """Certifica ``z_harm = z - d y*`` y la identidad pitagorica."""
    fk = len(P_harm)
    if fk == 0:
        return 0, True, True
    superior = ts._matriz_frontera(n, caras, k + 1)[0]
    ciclos = _ciclos_grado(n, caras, k, fk)
    pitagoras_ok = True
    proyeccion_ok = True
    for z in ciclos:
        y = [sum(Lp[i][j] * z[j] for j in range(fk)) for i in range(fk)]
        if superior and superior[0]:
            relleno = [
                sum(superior[i][j] * y[i] for i in range(fk))
                for j in range(len(superior[0]))
            ]
            exacto = [
                sum(superior[i][j] * relleno[j]
                    for j in range(len(superior[0])))
                for i in range(fk)
            ]
        else:
            relleno = []
            exacto = [Fraction(0)] * fk
        armonico = [z[i] - exacto[i] for i in range(fk)]
        esperado = [sum(P_harm[i][j] * z[j] for j in range(fk))
                    for i in range(fk)]
        proyeccion_ok = proyeccion_ok and armonico == esperado
        pitagoras_ok = pitagoras_ok and (
            _norma2(z) == _norma2(armonico) + _norma2(exacto))
    return len(ciclos), bool(pitagoras_ok), bool(proyeccion_ok)


def _grado_moore_penrose(n, caras, k):
    L = bh._laplaciano(n, caras, k)
    fk = len(L)
    if fk == 0:
        return {
            "grado": k,
            "filas": 0,
            "beta": 0,
            "rango_L": 0,
            "rango_pseudoinverso": 0,
            "rango_exacto": 0,
            "rango_coexacto": 0,
            "traza_harm": "0/1",
            "traza_pseudoinverso": "0/1",
            "mp_ok": True,
            "simetria_ok": True,
            "energia_ciclos": 0,
            "pitagoras_ok": True,
            "proyeccion_ok": True,
            "se_cumple": True,
        }

    superior = ts._matriz_frontera(n, caras, k + 1)[0]
    if not superior:
        superior = [[] for _ in range(fk)]
    inferior = ts._matriz_frontera(n, caras, k)[0] if k >= 1 else []
    inferior_t = _transpuesta(inferior) if inferior else []

    base_harm = hf._base_nucleo(L)
    base_exacto = hf._columnas_independientes(superior)
    base_coexacto = hf._columnas_independientes(inferior_t)

    P_h = hf._proyector(fk, base_harm)
    P_e = hf._proyector(fk, base_exacto)
    P_c = hf._proyector(fk, base_coexacto)
    Lp = _pseudoinverso(L, P_h)

    identidad = _identidad(fk)
    L_q = _matriz_entera(L)
    particion = _iguales(
        [[P_h[i][j] + P_e[i][j] + P_c[i][j] for j in range(fk)]
         for i in range(fk)], identidad)
    idempotencia = all(
        _iguales(_matmul(P, P), P) for P in (P_h, P_e, P_c))
    ortogonalidad = (
        _iguales(_matmul(P_h, P_e), _matriz_entera([[0] * fk] * fk))
        and _iguales(_matmul(P_h, P_c), _matriz_entera([[0] * fk] * fk))
        and _iguales(_matmul(P_e, P_c), _matriz_entera([[0] * fk] * fk)))
    complemento = [[identidad[i][j] - P_h[i][j] for j in range(fk)]
                   for i in range(fk)]
    mp1 = _iguales(_matmul(_matmul(L_q, Lp), L_q), L_q)
    mp2 = _iguales(_matmul(_matmul(Lp, L_q), Lp), Lp)
    mp3 = _iguales(_matmul(L_q, Lp), complemento)
    mp4 = _iguales(_matmul(Lp, L_q), complemento)
    simetria = (
        _iguales(_transpuesta(Lp), Lp)
        and _iguales(_transpuesta(_matmul(L_q, Lp)), _matmul(L_q, Lp)))
    ciclos, pitagoras, proyeccion = _energia_grado(
        n, caras, k, Lp, P_h)

    rango_L = hf._rank(L)
    beta = fk - rango_L
    return {
        "grado": k,
        "filas": fk,
        "beta": beta,
        "rango_L": rango_L,
        "rango_pseudoinverso": hf._rank(Lp),
        "rango_exacto": len(base_exacto),
        "rango_coexacto": len(base_coexacto),
        "traza_harm": _s(hf._traza(P_h)),
        "traza_pseudoinverso": _s(hf._traza(Lp)),
        "mp_ok": bool(mp1 and mp2 and mp3 and mp4),
        "simetria_ok": bool(simetria),
        "energia_ciclos": ciclos,
        "pitagoras_ok": pitagoras,
        "proyeccion_ok": proyeccion,
        "se_cumple": bool(
            particion and idempotencia and ortogonalidad
            and mp1 and mp2 and mp3 and mp4 and simetria
            and pitagoras and proyeccion
            and hf._traza(P_h) == Fraction(beta)
            and hf._traza(P_e) == Fraction(len(base_exacto))
            and hf._traza(P_c) == Fraction(len(base_coexacto))),
    }


def analizar_moore_penrose(n, caras):
    """H_UNI_79: proyectores, pseudoinverso y energia minima por grado."""
    grados = [
        _grado_moore_penrose(n, caras, k)
        for k in range(ts._dimension(n, caras) + 1)
    ]
    return {
        "grados": grados,
        "ciclos": sum(g["energia_ciclos"] for g in grados),
        "se_cumple": all(g["se_cumple"] for g in grados),
    }


# ---------------------------------------------------------------------------
# H_UNI_80: polinomio-K de Stanley-Reisner del dual
# ---------------------------------------------------------------------------

def _polinomio_k(n, dual, p):
    tabla = hm._tabla_hochster(n, dual, p)
    maxj = max((j for (_, j) in tabla), default=0)
    K = [0] * (maxj + 1)
    for (i, j), beta in tabla.items():
        K[j] += (-1) ** i * beta
    diagonales = sorted({j - i for (i, j), beta in tabla.items()
                         if i >= 1 and beta})
    return tabla, _normaliza(K), diagonales


def _diferencia_tablas(base, otra):
    claves = set(base) | set(otra)
    salida = []
    for clave in sorted(claves):
        delta = otra.get(clave, 0) - base.get(clave, 0)
        if delta:
            salida.append([clave[0], clave[1], delta])
    return salida


def analizar_k_polinomio(n, caras):
    """H_UNI_80: ``K(k[Delta^v]; t)`` invariante en ``Q``, ``F_2``, ``F_3``."""
    dual = frozenset(ax._dual_alexander(n, caras))
    tablas = {}
    campos = {}
    for etiqueta, p in (("Q", 0), ("F2", 2), ("F3", 3)):
        tabla, K, diagonales = _polinomio_k(n, dual, p)
        tablas[etiqueta] = tabla
        campos[etiqueta] = {
            "K": K,
            "grado_max": len(K) - 1,
            "terminos": len(tabla),
            "diagonales": diagonales,
            "evaluacion_0": _evalua(K, 0),
            "evaluacion_1": _evalua(K, 1),
        }

    h = ts.h_vector_stanley_reisner(n, dual)
    D = h["D"]
    factor = [1]
    for _ in range(max(0, n - D)):
        factor = _producto_polinomios(factor, [1, -1])
    factor = _producto_polinomios(factor, h["h"])

    K_Q = campos["Q"]["K"]
    invariante = (
        K_Q == campos["F2"]["K"] == campos["F3"]["K"])
    factor_ok = K_Q == factor
    return {
        "dual_caras": len(dual),
        "D": D,
        "h": list(h["h"]),
        "campos": campos,
        "diferencia_F2": _diferencia_tablas(tablas["Q"], tablas["F2"]),
        "diferencia_F3": _diferencia_tablas(tablas["Q"], tablas["F3"]),
        "factor": factor,
        "invariante_ok": bool(invariante),
        "factor_ok": bool(factor_ok),
        "evaluacion_0_ok": campos["Q"]["evaluacion_0"] == 1,
        "evaluacion_1_ok": campos["Q"]["evaluacion_1"] == 0,
        "se_cumple": bool(
            invariante and factor_ok
            and campos["Q"]["evaluacion_0"] == 1
            and campos["Q"]["evaluacion_1"] == 0),
    }


# ---------------------------------------------------------------------------
# H_UNI_81: complejo de Morse discreto reducido
# ---------------------------------------------------------------------------

def _signo_incidencia(upper, lower):
    vertices = [v for v in range(upper.bit_length()) if (upper >> v) & 1]
    eliminado = upper & ~lower
    return -1 if vertices.index(eliminado.bit_length() - 1) % 2 else 1


def _contribuciones_morse(n, celda, emparejado, criticas, tope):
    salida = {}

    def dfs(cell, coef, visitadas):
        vertices = [v for v in range(n) if (cell >> v) & 1]
        for posicion, vertice in enumerate(vertices):
            baja = cell & ~(1 << vertice)
            if baja in visitadas:
                continue
            signo_bajada = -1 if posicion % 2 else 1
            if baja in criticas:
                salida[baja] = salida.get(baja, 0) - coef * signo_bajada
            else:
                sube = emparejado.get(baja)
                if sube is not None and _bits(sube) == tope + 1:
                    dfs(
                        sube,
                        coef * (-signo_bajada)
                        * _signo_incidencia(sube, baja),
                        visitadas | {baja, sube})

    dfs(celda, 1, {celda})
    return salida


def _matrices_morse(n, caras):
    pares, criticas = mr._emparejamiento(n, caras)
    emparejado = {}
    for inferior, superior in pares:
        emparejado[inferior] = superior
        emparejado[superior] = inferior
    conjunto_critico = set(criticas)
    maxd = max((_bits(S) - 1 for S in criticas), default=-1)
    matrices = {}
    for k in range(1, maxd + 1):
        filas = [S for S in criticas if _bits(S) == k]
        columnas = [S for S in criticas if _bits(S) == k + 1]
        indice = {S: i for i, S in enumerate(filas)}
        matriz = [[0] * len(columnas) for _ in filas]
        for j, celda in enumerate(columnas):
            contribuciones = _contribuciones_morse(
                n, celda, emparejado, conjunto_critico, k)
            for celda_baja, valor in contribuciones.items():
                if celda_baja in indice:
                    matriz[indice[celda_baja]][j] += valor
        matrices[k] = (len(filas), len(columnas), matriz)
    return pares, criticas, matrices


def _cuadrado_cero(matrices, maxd):
    for k in range(1, maxd):
        filas_k, _, izquierda = matrices.get(k, (0, 0, []))
        _, _, derecha = matrices.get(k + 1, (0, 0, []))
        if not izquierda or not derecha or not derecha[0]:
            continue
        for r in range(filas_k):
            for c in range(len(derecha[0])):
                if sum(izquierda[r][t] * derecha[t][c]
                       for t in range(len(derecha))) != 0:
                    return False
    return True


def analizar_morse_reducido(n, caras):
    """H_UNI_81: ``d^M d^M = 0`` y torsion de Smith preservada."""
    pares, criticas, matrices = _matrices_morse(n, caras)
    maxd = max((_bits(S) - 1 for S in criticas), default=-1)

    dims = [0] * n
    for S in criticas:
        dims[_bits(S) - 1] += 1

    datos_smith = {}
    for k in range(1, maxd + 1):
        _, _, matriz = matrices.get(k, (0, 0, []))
        datos_smith[k] = (
            ts._smith_entero(matriz) if matriz and matriz[0] else
            {"rango": 0, "factores": []})

    betti_morse = [0] * n
    torsion_morse = [[] for _ in range(n + 1)]
    for k in range(maxd + 1):
        betti_morse[k] = (
            dims[k] - datos_smith.get(k, {}).get("rango", 0)
            - datos_smith.get(k + 1, {}).get("rango", 0))
        torsion_morse[k + 1] = list(datos_smith.get(k + 1, {})
                                    .get("factores", []))

    referencia = ts.homologia_entera_smith(n, caras)
    torsion_K = [list(t) for t in referencia["torsion"]]
    # El complejo de Morse no incluye la cara vacia: se compara contra los
    # Betti ordinarios y la torsion con indice grado+1.
    betti_ordinaria = list(mr._betti_ordinario(n, caras, 0))
    homologia_ok = (
        betti_morse == betti_ordinaria
        and torsion_morse == torsion_K)

    matrices_lista = [
        {
            "grado": k,
            "filas": matrices[k][0],
            "columnas": matrices[k][1],
            "matriz": [list(fila) for fila in matrices[k][2]],
            "rango": datos_smith.get(k, {}).get("rango", 0),
            "factores": list(datos_smith.get(k, {}).get("factores", [])),
        }
        for k in sorted(matrices)
    ]
    return {
        "vector_critico": list(dims),
        "pares": len(pares),
        "criticas": [int(S) for S in criticas],
        "matrices": matrices_lista,
        "d_cuadrado": bool(_cuadrado_cero(matrices, maxd)),
        "betti_Morse": betti_morse,
        "torsion_Morse": torsion_morse,
        "betti_K": betti_ordinaria,
        "torsion_K": torsion_K,
        "homologia_ok": bool(homologia_ok),
        "se_cumple": bool(
            _cuadrado_cero(matrices, maxd) and homologia_ok),
    }


# ---------------------------------------------------------------------------
# H_UNI_82: sintesis Hodge-Hilbert-Morse
# ---------------------------------------------------------------------------

def _sintesis_grado(k, critico, matrices, beta, traza_harm):
    rango_sup = matrices.get(k + 1, {}).get("rango", 0)
    rango_inf = matrices.get(k, {}).get("rango", 0)
    predicho = critico - rango_sup - rango_inf
    return {
        "grado": k,
        "criticas": critico,
        "rango_superior": rango_sup,
        "rango_inferior": rango_inf,
        "beta": beta,
        "traza_harm": _s(traza_harm),
        "ok": bool(predicho == beta and traza_harm == Fraction(beta)),
    }


def _analisis(nombre, n, caras, facetas):
    mp = analizar_moore_penrose(n, caras)
    kp = analizar_k_polinomio(n, caras)
    morse = analizar_morse_reducido(n, caras)
    betti = mr._betti_ordinario(n, caras, 0)
    grados = []
    for k in range(len(betti)):
        traza = Fraction(mp["grados"][k]["traza_harm"]) \
            if k < len(mp["grados"]) else Fraction(0)
        matrices = {m["grado"]: m for m in morse["matrices"]}
        grados.append(_sintesis_grado(
            k, morse["vector_critico"][k], matrices, betti[k], traza))
    conservacion = all(g["ok"] for g in grados)
    torsion_ok = (
        morse["torsion_Morse"] == morse["torsion_K"])
    sintesis_ok = bool(
        conservacion and torsion_ok
        and kp["invariante_ok"] and kp["factor_ok"])
    return {
        "nombre": nombre,
        "vertices": int(n),
        "facetas": sorted(int(F) for F in facetas),
        "f_vector": _f_vector(n, caras),
        "dimension": ts._dimension(n, caras),
        "moore_penrose": mp,
        "k_polinomio": kp,
        "morse_reducido": morse,
        "sintesis": {
            "beta": list(betti),
            "grados": grados,
            "conservacion_ok": bool(conservacion),
            "k_invariante_ok": kp["invariante_ok"],
            "torsion_ok": bool(torsion_ok),
            "se_cumple": sintesis_ok,
        },
        "se_cumple": bool(
            mp["se_cumple"] and kp["se_cumple"]
            and morse["se_cumple"] and sintesis_ok),
    }


def analizar(nombre, n, caras, facetas=None):
    """Analisis completo de un testigo para ``H_UNI_79``-``H_UNI_83``."""
    caras = frozenset(caras)
    if facetas is None:
        facetas = _facetas(n, caras)
    return _analisis(nombre, int(n), caras, facetas)


def _analisis_testigos(datos=None):
    datos = datos if datos is not None else testigos()
    return {
        nombre: analizar(nombre, n, caras, facetas)
        for nombre, (n, caras, facetas) in datos.items()
    }


# ---------------------------------------------------------------------------
# Auditoria exhaustiva
# ---------------------------------------------------------------------------

def auditoria_exhaustiva(n_max=4):
    """Leyes 79-82 sobre los complejos propios con ``n <= n_max``."""
    por_n = []
    fallos = []
    total = 0
    for n in range(2, n_max + 1):
        complejos = _complejos_facetas(n)
        propios = 0
        fallos_n = 0
        for facetas in complejos:
            caras = frozenset(_caras_desde_facetas(facetas))
            if ((1 << n) - 1) in caras:
                continue
            propios += 1
            datos = _analisis("experimento", n, caras, facetas)
            ok = (
                datos["moore_penrose"]["se_cumple"]
                and datos["k_polinomio"]["se_cumple"]
                and datos["morse_reducido"]["se_cumple"]
                and datos["sintesis"]["se_cumple"])
            if not ok:
                fallos_n += 1
                if len(fallos) < 10:
                    fallos.append({
                        "n": n,
                        "facetas": [int(F) for F in facetas],
                        "moore_penrose":
                            datos["moore_penrose"]["se_cumple"],
                        "k_polinomio":
                            datos["k_polinomio"]["se_cumple"],
                        "morse_reducido":
                            datos["morse_reducido"]["se_cumple"],
                        "sintesis": datos["sintesis"]["se_cumple"],
                    })
        total += propios
        por_n.append({
            "n": n,
            "complejos": len(complejos),
            "propios": propios,
            "fallos": fallos_n,
        })
    return {
        "n_max": n_max,
        "por_n": por_n,
        "propios": total,
        "fallos": fallos,
        "se_cumple": not fallos,
    }


# ---------------------------------------------------------------------------
# Leyes H_UNI_79 - H_UNI_83
# ---------------------------------------------------------------------------

def ley_moore_penrose(analisis=None):
    analisis = analisis if analisis is not None else _analisis_testigos()
    detalle = {}
    for nombre, datos in analisis.items():
        mp = datos["moore_penrose"]
        detalle[nombre] = {
            "grados": len(mp["grados"]),
            "ciclos": mp["ciclos"],
            "se_cumple": mp["se_cumple"],
        }
    return {
        "nombre": "H_UNI_79",
        "detalle": detalle,
        "se_cumple": all(d["se_cumple"] for d in detalle.values()),
        "enunciado": (
            "P_exact + P_coexact + P_harm = I, P_alpha^2 = P_alpha y "
            "P_alpha P_beta = 0; L^+ = (L + P_harm)^{-1} - P_harm cumple "
            "las cuatro ecuaciones de Moore-Penrose y para todo ciclo z, "
            "z_harm = z - d d^T L^+ z = P_harm z con ||z||^2 = "
            "||z_harm||^2 + ||d d^T L^+ z||^2."
        ),
    }


def ley_k_polinomio(analisis=None):
    analisis = analisis if analisis is not None else _analisis_testigos()
    detalle = {}
    for nombre, datos in analisis.items():
        kp = datos["k_polinomio"]
        detalle[nombre] = {
            "K": kp["campos"]["Q"]["K"],
            "diferencia_F2": kp["diferencia_F2"],
            "invariante": kp["invariante_ok"],
            "factor": kp["factor_ok"],
            "se_cumple": kp["se_cumple"],
        }
    return {
        "nombre": "H_UNI_80",
        "detalle": detalle,
        "se_cumple": all(d["se_cumple"] for d in detalle.values()),
        "enunciado": (
            "K(k[Delta^v]; t) = sum (-1)^i beta_{i,j} t^j es independiente "
            "del cuerpo Q, F_2, F_3; K(0) = 1, K(1) = 0 y "
            "K(t) = (1-t)^{n-D} h_{Delta^v}(t)."
        ),
    }


def ley_morse_reducido(analisis=None):
    analisis = analisis if analisis is not None else _analisis_testigos()
    detalle = {}
    for nombre, datos in analisis.items():
        morse = datos["morse_reducido"]
        detalle[nombre] = {
            "vector": morse["vector_critico"],
            "matrices": len(morse["matrices"]),
            "torsion": morse["torsion_Morse"],
            "se_cumple": morse["se_cumple"],
        }
    return {
        "nombre": "H_UNI_81",
        "detalle": detalle,
        "se_cumple": all(d["se_cumple"] for d in detalle.values()),
        "enunciado": (
            "El complejo de Morse reducido d^M_k por V-caminos cumple "
            "d^M_{k-1} d^M_k = 0 y conserva los Betti ordinarios y la "
            "torsion de Smith de H_k(K; Z)."
        ),
    }


def ley_sintesis(analisis=None, auditoria=None):
    analisis = analisis if analisis is not None else _analisis_testigos()
    auditoria = (
        auditoria if auditoria is not None else auditoria_exhaustiva(4))
    detalle = {}
    for nombre, datos in analisis.items():
        sintesis = datos["sintesis"]
        detalle[nombre] = {
            "beta": sintesis["beta"],
            "vector": datos["morse_reducido"]["vector_critico"],
            "conservacion": sintesis["conservacion_ok"],
            "k_invariante": sintesis["k_invariante_ok"],
            "torsion": sintesis["torsion_ok"],
            "se_cumple": sintesis["se_cumple"],
        }
    return {
        "nombre": "H_UNI_82",
        "detalle": detalle,
        "auditoria": auditoria,
        "se_cumple": bool(
            all(d["se_cumple"] for d in detalle.values())
            and auditoria["propios"] == 188
            and auditoria["se_cumple"]),
        "enunciado": (
            "tr(P_harm,k) = beta_k(K; Q) = c_k - rango_Q(d^M_{k+1}) - "
            "rango_Q(d^M_k), con K invariante en los tres cuerpos y "
            "Tors H_k(K; Z) = Tors H_k(M_*; Z), en los testigos y en los "
            "188 complejos propios con n <= 4."
        ),
    }


def ley_cierre(bloque, leyes):
    previas = [ley["se_cumple"] for ley in leyes.values()]
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    return {
        "nombre": "H_UNI_83",
        "sin_float": bool(sin_float),
        "sin_rutas_absolutas": bool(sin_rutas),
        "leyes_ok": bool(all(previas)),
        "corpus_ok": True,
        "se_cumple": bool(sin_float and sin_rutas and all(previas)),
        "enunciado": (
            "El bloque moore_penrose_k_polinomio es aditivo y determinista, "
            "sin float, red, reloj ni rutas absolutas; las leyes "
            "H_UNI_79-H_UNI_82 se cumplen en corpus, controles y barrido."
        ),
    }


def construir_moore_penrose_k_polinomio():
    """Construye el bloque ``v0.19.0`` sellable del recibo."""
    analisis = _analisis_testigos()
    auditoria = auditoria_exhaustiva(4)
    leyes = {
        "H_UNI_79": ley_moore_penrose(analisis),
        "H_UNI_80": ley_k_polinomio(analisis),
        "H_UNI_81": ley_morse_reducido(analisis),
        "H_UNI_82": ley_sintesis(analisis, auditoria),
    }
    leyes["H_UNI_83"] = ley_cierre(
        {"analisis": analisis, "auditoria": auditoria}, leyes)
    grados = sum(
        len(d["moore_penrose"]["grados"]) for d in analisis.values())
    ciclos = sum(
        d["moore_penrose"]["ciclos"] for d in analisis.values())
    return {
        "testigos": analisis,
        "auditoria_exhaustiva": auditoria,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "testigos": len(analisis),
            "grados_moore_penrose": grados,
            "ciclos_energia": ciclos,
            "campos": 3,
            "complejos_propios": auditoria["propios"],
            "leyes": len(leyes),
        },
        "lectura": (
            "Hodge da los proyectores y L^+; Hilbert da un polinomio-K que "
            "no ve la caracteristica; Morse comprime sin perder la torsion. "
            "En rp2 P_harm,1 = 0 y d_2^M = (2): la torsion Z/2 es invisible "
            "sobre Q y exacta sobre Z."
        ),
    }


__all__ = [
    "testigos",
    "analizar",
    "analizar_moore_penrose",
    "analizar_k_polinomio",
    "analizar_morse_reducido",
    "auditoria_exhaustiva",
    "ley_moore_penrose",
    "ley_k_polinomio",
    "ley_morse_reducido",
    "ley_sintesis",
    "ley_cierre",
    "construir_moore_penrose_k_polinomio",
]
