"""Kirchhoff-Cheeger, Froberg y cotas de Macaulay.

Esta capa une la **geometria espectral entera** del Laplaciano de
Eckmann-Hodge con el **algebra conmutativa graduada** del ideal de aristas y
con la **combinatoria de las secuencias de Hilbert**.  Trabaja sobre los
cinco testigos propios de ``v0.11.0`` y anade la bola solida ``Delta^3`` para
el espectro y para Macaulay.  Todo es ``int`` / ``Fraction`` puro: cero
``float``, cero red, cero reloj.

1. **Polinomio caracteristico y pseudo-determinante** (``H_UNI_49``).  Con
   el Laplaciano entero ``L_k`` de ``H_UNI_47`` se calcula

       P_{L_k}(t) = det(t I - L_k) = suma_{m=0}^{f_k} c_{k,m} t^m

   por el algoritmo entero de Faddeev-LeVerrier.  Si ``beta_k = f_k -
   rango(L_k)`` es la nulidad, se certifica

       c_{k,m} = 0  para todo m < beta_k,
       det*(L_k) = |c_{k,beta_k}| > 0,
       Tr(L_k^+) = -c_{k,beta_k+1} / c_{k,beta_k},

   donde ``L_k^+`` es la inversa de ``L_k`` restringida a su imagen.  En grado
   cero se certifica la **identidad Matriz-Arbol**

       det*(L_0) = |V| * tau(K^{(1)}),

   con ``tau`` el numero de arboles generadores del 1-esqueleto, y se define
   la **torsion combinatoria de Kirchhoff-Cheeger**

       tau_comb(K) = producto_k det*(L_k)^{(-1)^{k+1} k}.

2. **Froberg sobre el dual de Alexander** (``H_UNI_50``).  Sea ``G`` el
   1-esqueleto del complejo dual de Alexander ``K*`` y ``I(G)`` su ideal de
   aristas.  Se certifica la equivalencia

       I(G) tiene resolucion lineal  <=>  el complemento de G es cordal,

   que es la forma dual del teorema de Froberg, junto con
   ``reg(I(G)) <= 2`` en ``Q``, ``F_2`` y ``F_3``.  La cordalidad se decide
   de forma determinista por busqueda de maxima cardinalidad (MCS).

3. **Representacion binomial y cotas de Macaulay** (``H_UNI_51``).  Para el
   ``h``-vector de Stanley-Reisner ``(h_0, ..., h_D)`` se usa la
   representacion binomial de Macaulay: si
   ``h_i = suma_j binom(a_j, j)`` con ``a_j`` estrictamente decrecientes,
   entonces ``h_i^{<i>} = suma_j binom(a_j + 1, j + 1)``.  Se certifica

       0 <= h_{i+1} <= h_i^{<i>},   1 <= i <= D - 1.

   La cota se cumple en ``C_3``, la esfera, el join, ``RP^2`` y ``Delta^3``;
   se rompe en el toro no-CM, donde ``h = [1, 4, 10, -1]`` y ``h_3 < 0``.

4. **Cierre aditivo** (``H_UNI_52``): el bloque
   ``kirchhoff_froberg_y_macaulay`` solo anade claves al recibo, sus
   secciones cubren los testigos declarados, no contiene ``float`` ni rutas
   absolutas y las tres leyes anteriores se cumplen.
"""

import math
from fractions import Fraction

from . import alexander as ax
from . import auslander_terai as at
from . import beh_hodge as bh
from . import hochster_morse as hm
from . import torsion as ts
from .exacto import (
    contiene_float,
    contiene_ruta_absoluta,
    determinante_entero,
    fstr,
    rref_fracciones,
)


_CAMPOS = (("Q", 0), ("F_2", 2), ("F_3", 3))
_ETIQUETAS = tuple(etiqueta for etiqueta, _ in _CAMPOS)


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def testigos():
    """Los cinco testigos propios: ``nombre -> (n, caras, facetas)``."""
    return at.testigos()


def testigos_espectro():
    """Los cinco testigos propios mas la bola ``Delta^3``."""
    return at.testigos_colapso()


def _binomio(a, b):
    if b < 0 or a < b:
        return 0
    return math.comb(a, b)


def _identidad(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def _multiplicar(A, B):
    if not A or not B:
        return []
    filas = len(A)
    columnas = len(B[0])
    comun = len(B)
    return [
        [sum(A[i][t] * B[t][j] for t in range(comun))
         for j in range(columnas)]
        for i in range(filas)
    ]


def _sumar(A, B):
    return [
        [A[i][j] + B[i][j] for j in range(len(A[0]))]
        for i in range(len(A))
    ]


def _escalar(A, c):
    return [[valor * c for valor in fila] for fila in A]


def _inversa_fracciones(M):
    """Inversa exacta de una matriz cuadrada no singular sobre ``Q``."""
    n = len(M)
    if n == 0:
        return []
    A = [
        [Fraction(M[i][j]) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for c in range(n):
        pivote = None
        for i in range(c, n):
            if A[i][c] != 0:
                pivote = i
                break
        if pivote is None:
            raise ArithmeticError("matriz singular")
        A[c], A[pivote] = A[pivote], A[c]
        valor = A[c][c]
        A[c] = [x / valor for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                factor = A[i][c]
                A[i] = [a - factor * b for a, b in zip(A[i], A[c])]
    return [[A[i][n + j] for j in range(n)] for i in range(n)]


def _columnas_independientes(A, rango):
    """Columnas de ``A`` que forman una base de su imagen."""
    n = len(A)
    columnas = []
    for j in range(n):
        if len(columnas) == rango:
            break
        prueba = columnas + [j]
        submatriz = [[A[i][c] for c in prueba] for i in range(n)]
        if rref_fracciones(submatriz)[2] == len(prueba):
            columnas.append(j)
    return columnas


# ---------------------------------------------------------------------------
# H_UNI_49: polinomio caracteristico, pseudo-determinante y Kirchhoff-Cheeger
# ---------------------------------------------------------------------------

def _polinomio_caracteristico(A):
    """``det(t I - A)`` por Faddeev-LeVerrier entero.

    Devuelve ``[c_0, ..., c_n]`` con ``P(t) = suma_m c_m t^m``.  El algoritmo
    usa solo operaciones enteras; la division por ``k`` es exacta y se
    comprueba en cada paso.
    """
    n = len(A)
    if n == 0:
        return [1]
    B = _identidad(n)
    c = [0] * (n + 1)
    c[n] = 1
    for k in range(1, n + 1):
        AB = _multiplicar(A, B)
        traza = sum(AB[i][i] for i in range(n))
        if (-traza) % k != 0:
            raise ArithmeticError("Faddeev-LeVerrier no exacto")
        coeficiente = (-traza) // k
        c[n - k] = coeficiente
        B = _sumar(AB, _escalar(_identidad(n), coeficiente))
    return c


def _traza_pseudoinversa(L):
    """``Tr(L^+)`` calculada como traza de la inversa de ``L`` en su imagen."""
    n = len(L)
    if n == 0:
        return Fraction(0)
    rango = rref_fracciones(L)[2]
    if rango == 0:
        return Fraction(0)
    columnas = _columnas_independientes(L, rango)
    P = [[L[i][c] for c in columnas] for i in range(n)]
    gram = [
        [sum(P[i][a] * P[i][b] for i in range(n)) for b in range(rango)]
        for a in range(rango)
    ]
    AP = [
        [sum(L[i][j] * P[j][b] for j in range(n)) for b in range(rango)]
        for i in range(n)
    ]
    ptap = [
        [sum(P[i][a] * AP[i][b] for i in range(n)) for b in range(rango)]
        for a in range(rango)
    ]
    gram_inversa = _inversa_fracciones(gram)
    M = [
        [sum(gram_inversa[i][k] * ptap[k][j] for k in range(rango))
         for j in range(rango)]
        for i in range(rango)
    ]
    M_inversa = _inversa_fracciones(M)
    return sum(M_inversa[i][i] for i in range(rango))


def _matriz_arbol(n, caras):
    """Numero de arboles generadores del 1-esqueleto, por Matriz-Arbol."""
    if n <= 1:
        return 1
    L = [[0] * n for _ in range(n)]
    for S in caras:
        if bin(S).count("1") == 2:
            vertices = [v for v in range(n) if (S >> v) & 1]
            a, b = vertices
            L[a][a] += 1
            L[b][b] += 1
            L[a][b] -= 1
            L[b][a] -= 1

    # Determinante del menor principal de tamano n - 1.
    reducida = [fila[:-1] for fila in L[:-1]]
    return determinante_entero(reducida)


def auditar_espectro_kirchhoff_cheeger(caras_max, n):
    """Polinomio caracteristico exacto, pseudo-determinantes y ``tau_comb``."""
    caras = hm._cerrar(caras_max)
    dimension = ts._dimension(n, caras)
    grados = []
    tau_comb = Fraction(1)
    dets = []
    for k in range(dimension + 1):
        L = bh._laplaciano(n, caras, k)
        fk = len(L)
        coeficientes = _polinomio_caracteristico(L)
        rango = rref_fracciones(L)[2] if fk else 0
        beta = fk - rango
        pseudo = abs(coeficientes[beta]) if fk else 1
        dets.append(pseudo)
        ceros_ok = all(coeficientes[m] == 0 for m in range(beta))
        monico_ok = (
            len(coeficientes) == fk + 1
            and coeficientes[fk] == 1)
        if beta < fk:
            traza = Fraction(
                -coeficientes[beta + 1], coeficientes[beta])
        else:
            traza = Fraction(0)
        traza_independiente = _traza_pseudoinversa(L)
        traza_ok = (
            traza == traza_independiente
            and fstr(traza) == fstr(traza_independiente))
        tau_comb *= Fraction(pseudo) ** (((-1) ** (k + 1)) * k)
        grados.append({
            "grado": k,
            "filas": fk,
            "coeficientes": coeficientes,
            "rango": rango,
            "beta": beta,
            "pseudo_determinante": pseudo,
            "traza_inversa": fstr(traza),
            "traza_independiente": fstr(traza_independiente),
            "ceros_ok": ceros_ok,
            "monico_ok": monico_ok,
            "traza_ok": traza_ok,
            "se_cumple": (
                beta >= 0
                and pseudo > 0
                and ceros_ok
                and monico_ok
                and traza_ok),
        })

    tau_grafo = _matriz_arbol(n, caras)
    det0 = dets[0] if dets else 1
    matriz_arbol_ok = det0 == n * tau_grafo
    return {
        "vertices": n,
        "dimension": dimension,
        "grados": grados,
        "pseudo_determinantes": dets,
        "det_l0": det0,
        "tau_grafo": tau_grafo,
        "matriz_arbol_esperado": n * tau_grafo,
        "matriz_arbol_ok": matriz_arbol_ok,
        "tau_comb": fstr(tau_comb),
        "se_cumple": (
            all(g["se_cumple"] for g in grados)
            and matriz_arbol_ok),
    }


# ---------------------------------------------------------------------------
# H_UNI_50: Froberg sobre el 1-esqueleto del dual de Alexander
# ---------------------------------------------------------------------------

def _aristas(n, caras):
    aristas = set()
    for S in caras:
        if bin(S).count("1") == 2:
            vertices = [v for v in range(n) if (S >> v) & 1]
            aristas.add(tuple(sorted(vertices)))
    return sorted(aristas)


def _mcs_chordal(n, aristas):
    """Orden de maxima cardinalidad y bandera de cordalidad."""
    adyacencia = [set() for _ in range(n)]
    for a, b in aristas:
        adyacencia[a].add(b)
        adyacencia[b].add(a)
    peso = [0] * n
    usados = [False] * n
    orden = []
    for _ in range(n):
        elegido = None
        mejor = -1
        for v in range(n):
            if not usados[v] and peso[v] > mejor:
                mejor = peso[v]
                elegido = v
        usados[elegido] = True
        orden.append(elegido)
        for w in adyacencia[elegido]:
            if not usados[w]:
                peso[w] += 1

    posicion = {v: i for i, v in enumerate(orden)}
    cordal = True
    for v in range(n):
        posteriores = [
            w for w in adyacencia[v] if posicion[w] < posicion[v]]
        for i in range(len(posteriores)):
            for j in range(i + 1, len(posteriores)):
                if posteriores[j] not in adyacencia[posteriores[i]]:
                    cordal = False
    return orden, cordal


def _complejo_independencia(n, aristas):
    conjunto = {frozenset(arista) for arista in aristas}
    caras = set()
    for S in range(1 << n):
        vertices = [v for v in range(n) if (S >> v) & 1]
        independiente = True
        for i in range(len(vertices)):
            for j in range(i + 1, len(vertices)):
                if frozenset((vertices[i], vertices[j])) in conjunto:
                    independiente = False
        if independiente:
            caras.add(S)
    return frozenset(caras)


def _regularidad_ideal_aristas(n, aristas):
    """``reg(I(G))`` por la complejo de independencia, en tres cuerpos."""
    if not aristas:
        return {
            etiqueta: {
                "campo": etiqueta,
                "pdim": 0,
                "reg_k": 0,
                "reg": 0,
                "se_cumple": True,
            }
            for etiqueta in _ETIQUETAS
        }, True
    independencia = _complejo_independencia(n, aristas)
    hoc = hm._betti_hochster(n, independencia)
    campos = {}
    for etiqueta, _ in _CAMPOS:
        campo = hoc["campos"][etiqueta]
        reg_k = at._regularidad(campo["tabla"])
        reg = 0 if reg_k is None else reg_k + 1
        campos[etiqueta] = {
            "campo": etiqueta,
            "pdim": campo["pdim"],
            "reg_k": reg_k,
            "reg": reg,
            "se_cumple": campo["identidad_ok"] and reg_k is not None,
        }
    return campos, all(c["se_cumple"] for c in campos.values())


def _auditar_froberg(n, caras):
    aplica = ax._es_propio(n, caras)
    if not aplica:
        return {
            "aplica": False,
            "dual_facetas": 0,
            "aristas": 0,
            "grafo_cordal": None,
            "mcs_orden": [],
            "complemento_cordal": None,
            "campos": {},
            "resolucion_lineal": None,
            "equivalencia_ok": True,
            "se_cumple": True,
        }

    dual = ax._dual_alexander(n, caras)
    facetas = ax._facetas(n, dual)
    aristas = _aristas(n, dual)
    orden, cordal = _mcs_chordal(n, aristas)
    conjunto = set(aristas)
    complemento = [
        (a, b)
        for a in range(n)
        for b in range(a + 1, n)
        if (a, b) not in conjunto
    ]
    _, complemento_cordal = _mcs_chordal(n, complemento)
    campos, regularidad_ok = _regularidad_ideal_aristas(n, aristas)
    lineal = all(campo["reg"] <= 2 for campo in campos.values())
    equivalencia_ok = all(
        (campo["reg"] <= 2) == complemento_cordal
        for campo in campos.values())
    return {
        "aplica": True,
        "dual_facetas": len(facetas),
        "aristas": len(aristas),
        "grafo_cordal": cordal,
        "mcs_orden": orden,
        "complemento_cordal": complemento_cordal,
        "campos": campos,
        "resolucion_lineal": lineal,
        "equivalencia_ok": equivalencia_ok,
        "se_cumple": (
            cordal
            and regularidad_ok
            and equivalencia_ok
            and lineal == complemento_cordal),
    }


# ---------------------------------------------------------------------------
# H_UNI_51: representacion binomial y cotas de Macaulay
# ---------------------------------------------------------------------------

def _macaulay_repr(n, i):
    """Pares ``(a_j, j)`` de la representacion binomial de ``n`` de orden i."""
    if n <= 0:
        return []
    pares = []
    resto = n
    for k in range(i, 0, -1):
        if resto <= 0:
            break
        a = k
        while _binomio(a + 1, k) <= resto:
            a += 1
        if _binomio(a, k) <= resto:
            pares.append((a, k))
            resto -= _binomio(a, k)
    return pares


def _macaulay_transform(n, i):
    """``n^{<i>}``: sube un grado cada termino de la representacion."""
    return sum(
        _binomio(a + 1, k + 1) for a, k in _macaulay_repr(n, i))


def _auditar_macaulay(n, caras):
    hv = ts.h_vector_stanley_reisner(n, caras)
    h = list(hv["h"])
    D = hv["D"]
    cotas = []
    for i in range(1, D):
        transformada = _macaulay_transform(h[i], i)
        ok = 0 <= h[i + 1] <= transformada
        cotas.append({
            "i": i,
            "h_i": h[i],
            "h_siguiente": h[i + 1],
            "transformada": transformada,
            "se_cumple": ok,
        })
    macaulay_ok = (
        h[0] == 1
        and len(h) == D + 1
        and all(cota["se_cumple"] for cota in cotas))
    return {
        "h": h,
        "D": D,
        "cotas": cotas,
        "h_0_uno": h[0] == 1,
        "macaulay_ok": macaulay_ok,
        "se_cumple": macaulay_ok,
    }


def auditar_froberg_y_macaulay(caras_max, n):
    """Froberg sobre el dual de Alexander y cotas de Macaulay del ``h``."""
    caras = hm._cerrar(caras_max)
    froberg = _auditar_froberg(n, caras)
    macaulay = _auditar_macaulay(n, caras)
    return {
        "vertices": n,
        "dimension": ts._dimension(n, caras),
        "froberg": froberg,
        "macaulay": macaulay,
        "se_cumple": froberg["se_cumple"] and macaulay["se_cumple"],
    }


# ---------------------------------------------------------------------------
# Patrones exactos de los testigos
# ---------------------------------------------------------------------------

# (filas, beta, pseudo_determinante, traza_inversa) por grado k.
_ESPECTRO_ESPERADO = {
    "ciclo_3_frustrado": [
        (3, 1, 9, "2/3"),
        (3, 1, 9, "2/3"),
    ],
    "esfera_2": [
        (4, 1, 64, "3/4"),
        (6, 0, 4096, "3/2"),
        (4, 1, 64, "3/4"),
    ],
    "c3_join_c3": [
        (6, 1, 7776, "5/6"),
        (15, 0, 117546246144, "17/6"),
        (18, 0, 1586874322944, "4/1"),
        (9, 1, 104976, "2/1"),
    ],
    "rp2": [
        (6, 1, 7776, "5/6"),
        (15, 0, 40310784, "20/3"),
        (10, 0, 5184, "35/6"),
    ],
    "toro_7": [
        (7, 1, 117649, "6/7"),
        (21, 2, 83047723206, "37/6"),
        (14, 1, 705894, "223/42"),
    ],
    "disco_3": [
        (4, 1, 64, "3/4"),
        (6, 0, 4096, "3/2"),
        (4, 0, 256, "1/1"),
        (1, 0, 4, "1/4"),
    ],
}

_TAU_COMB_ESPERADO = {
    "ciclo_3_frustrado": "9/1",
    "esfera_2": "1/1",
    "c3_join_c3": "54/1",
    "rp2": "3/2",
    "toro_7": "1/6",
    "disco_3": "4/1",
}

_TAU_GRAFO_ESPERADO = {
    "ciclo_3_frustrado": 3,
    "esfera_2": 16,
    "c3_join_c3": 1296,
    "rp2": 1296,
    "toro_7": 16807,
    "disco_3": 16,
}

_DET_L0_ESPERADO = {
    "ciclo_3_frustrado": 9,
    "esfera_2": 64,
    "c3_join_c3": 7776,
    "rp2": 7776,
    "toro_7": 117649,
    "disco_3": 64,
}

_FROBERG_ESPERADO = {
    "ciclo_3_frustrado": {
        "dual_facetas": 1, "aristas": 0,
        "grafo_cordal": True, "complemento_cordal": True,
        "reg": 0, "lineal": True,
    },
    "esfera_2": {
        "dual_facetas": 1, "aristas": 0,
        "grafo_cordal": True, "complemento_cordal": True,
        "reg": 0, "lineal": True,
    },
    "c3_join_c3": {
        "dual_facetas": 2, "aristas": 6,
        "grafo_cordal": True, "complemento_cordal": False,
        "reg": 3, "lineal": False,
    },
    "rp2": {
        "dual_facetas": 10, "aristas": 15,
        "grafo_cordal": True, "complemento_cordal": True,
        "reg": 2, "lineal": True,
    },
    "toro_7": {
        "dual_facetas": 21, "aristas": 21,
        "grafo_cordal": True, "complemento_cordal": True,
        "reg": 2, "lineal": True,
    },
}

_MACAULAY_ESPERADO = {
    "ciclo_3_frustrado": {"h": [1, 1, 1], "D": 2, "ok": True},
    "esfera_2": {"h": [1, 1, 1, 1], "D": 3, "ok": True},
    "c3_join_c3": {"h": [1, 2, 3, 2, 1], "D": 4, "ok": True},
    "rp2": {"h": [1, 3, 6, 0], "D": 3, "ok": True},
    "toro_7": {"h": [1, 4, 10, -1], "D": 3, "ok": False},
    "disco_3": {"h": [1, 0, 0, 0, 0], "D": 4, "ok": True},
}


# ---------------------------------------------------------------------------
# Leyes H_UNI_49 - H_UNI_52
# ---------------------------------------------------------------------------

def ley_espectro_kirchhoff(espectro=None):
    """H_UNI_49: caracteristico exacto, pseudo-determinantes y Kirchhoff."""
    if espectro is None:
        espectro = {
            nombre: auditar_espectro_kirchhoff_cheeger(facetas, n)
            for nombre, (n, _, facetas) in testigos_espectro().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in espectro.items():
        esperado = _ESPECTRO_ESPERADO.get(nombre, [])
        grados = datos["grados"]
        patron = (
            bool(esperado)
            and len(grados) == len(esperado)
            and all(
                grado["filas"] == fila
                and grado["beta"] == beta
                and grado["pseudo_determinante"] == pseudo
                and grado["traza_inversa"] == traza
                and grado["ceros_ok"] is True
                and grado["monico_ok"] is True
                and grado["traza_ok"] is True
                and grado["se_cumple"] is True
                for grado, (fila, beta, pseudo, traza)
                in zip(grados, esperado))
            and datos["tau_comb"] == _TAU_COMB_ESPERADO.get(nombre)
            and datos["tau_grafo"] == _TAU_GRAFO_ESPERADO.get(nombre)
            and datos["det_l0"] == _DET_L0_ESPERADO.get(nombre)
            and datos["matriz_arbol_ok"] is True)
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "grados": gradient_resumen(grados),
            "pseudo_determinantes": datos["pseudo_determinantes"],
            "det_l0": datos["det_l0"],
            "tau_grafo": datos["tau_grafo"],
            "matriz_arbol_ok": datos["matriz_arbol_ok"],
            "tau_comb": datos["tau_comb"],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    return {
        "nombre": "H_UNI_49",
        "ley": (
            "Polinomio caracteristico exacto P_{L_k}(t) = det(tI - L_k) por "
            "Faddeev-LeVerrier entero: c_{k,m} = 0 para m < beta_k, "
            "det*(L_k) = |c_{k,beta_k}| > 0 y Tr(L_k^+) = "
            "-c_{k,beta_k+1}/c_{k,beta_k}.  En grado 0 se certifica "
            "det*(L_0) = |V| * tau(K^(1)) (Matriz-Arbol) y la torsion "
            "combinatoria tau_comb(K) = producto_k det*(L_k)^{(-1)^{k+1} k}."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global),
    }


def gradient_resumen(grados):
    """Proyeccion compacta de los grados espectrales para el recibo."""
    return [
        {
            "grado": grado["grado"],
            "filas": grado["filas"],
            "rango": grado["rango"],
            "beta": grado["beta"],
            "pseudo_determinante": grado["pseudo_determinante"],
            "traza_inversa": grado["traza_inversa"],
            "ceros_ok": grado["ceros_ok"],
            "traza_ok": grado["traza_ok"],
            "se_cumple": grado["se_cumple"],
        }
        for grado in grados
    ]


def ley_froberg(froberg=None):
    """H_UNI_50: Froberg sobre el 1-esqueleto del dual de Alexander."""
    if froberg is None:
        froberg = {
            nombre: auditar_froberg_y_macaulay(facetas, n)["froberg"]
            for nombre, (n, _, facetas) in testigos().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in froberg.items():
        esperado = _FROBERG_ESPERADO.get(nombre, {})
        campos = datos["campos"]
        patron = bool(esperado) and (
            datos["aplica"] is True
            and datos["dual_facetas"] == esperado["dual_facetas"]
            and datos["aristas"] == esperado["aristas"]
            and datos["grafo_cordal"] is esperado["grafo_cordal"]
            and datos["complemento_cordal"]
            is esperado["complemento_cordal"]
            and all(
                campos[etiqueta]["reg"] == esperado["reg"]
                and campos[etiqueta]["se_cumple"] is True
                for etiqueta in _ETIQUETAS)
            and datos["resolucion_lineal"] is esperado["lineal"]
            and datos["equivalencia_ok"] is True)
        resumen[nombre] = {
            "aplica": datos["aplica"],
            "dual_facetas": datos["dual_facetas"],
            "aristas": datos["aristas"],
            "grafo_cordal": datos["grafo_cordal"],
            "complemento_cordal": datos["complemento_cordal"],
            "campos": {
                etiqueta: {
                    "pdim": campos[etiqueta]["pdim"],
                    "reg_k": campos[etiqueta]["reg_k"],
                    "reg": campos[etiqueta]["reg"],
                }
                for etiqueta in _ETIQUETAS
            },
            "resolucion_lineal": datos["resolucion_lineal"],
            "equivalencia_ok": datos["equivalencia_ok"],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    return {
        "nombre": "H_UNI_50",
        "ley": (
            "Froberg sobre el 1-esqueleto G del dual de Alexander: G es "
            "cordal por maxima cardinalidad (MCS) en los cinco testigos "
            "propios y el ideal de aristas I(G) tiene resolucion lineal si y "
            "solo si el complemento de G es cordal.  Equivalentemente, "
            "reg(I(G)) <= 2 en Q, F_2 y F_3; la regularidad se calcula por "
            "el complejo de independencia (reg(0) = 0).  El unico testigo no "
            "lineal es C_3 * C_3, cuyo complemento K_{3,3} no es cordal."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global),
    }


def ley_macaulay(macaulay=None):
    """H_UNI_51: representacion binomial y cotas de Macaulay."""
    if macaulay is None:
        macaulay = {
            nombre: auditar_froberg_y_macaulay(facetas, n)["macaulay"]
            for nombre, (n, _, facetas) in testigos_espectro().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in macaulay.items():
        esperado = _MACAULAY_ESPERADO.get(nombre, {})
        patron = bool(esperado) and (
            datos["h"] == esperado["h"]
            and datos["D"] == esperado["D"]
            and datos["h_0_uno"] is True
            and datos["macaulay_ok"] is esperado["ok"]
            and all(
                cota["transformada"] == _macaulay_transform(
                    cota["h_i"], cota["i"])
                for cota in datos["cotas"]))
        resumen[nombre] = {
            "h": datos["h"],
            "D": datos["D"],
            "cotas": datos["cotas"],
            "h_0_uno": datos["h_0_uno"],
            "macaulay_ok": datos["macaulay_ok"],
            "patron_ok": patron,
            "se_cumple": patron,
        }
        patron_global = patron_global and patron
    return {
        "nombre": "H_UNI_51",
        "ley": (
            "Representacion binomial de Macaulay para el h-vector: si "
            "h_i = suma_j binom(a_j, j) con a_j estrictamente decrecientes, "
            "entonces h_i^{<i>} = suma_j binom(a_j + 1, j + 1) y se exige "
            "0 <= h_{i+1} <= h_i^{<i>} para 1 <= i <= D - 1.  La cota se "
            "cumple en C_3, la esfera, C_3 * C_3, RP^2 y Delta^3, y se rompe "
            "en el toro no-CM, donde h = [1,4,10,-1] y h_3 = -1 < 0."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global),
    }


def ley_cierre_kirchhoff_froberg(secciones, leyes_previas):
    """H_UNI_52: bloque aditivo, exacto y con testigos coherentes."""
    propios = set(testigos())
    espectro_esperado = set(testigos_espectro())
    conjuntos_ok = (
        set(secciones["espectro"]) == espectro_esperado
        and set(secciones["froberg"]) == propios
        and set(secciones["macaulay"]) == espectro_esperado)
    leyes_ok = all(
        leyes_previas[nombre]["se_cumple"]
        for nombre in ("H_UNI_49", "H_UNI_50", "H_UNI_51"))
    sin_float = not contiene_float(secciones)
    sin_rutas = not contiene_ruta_absoluta(secciones)
    return {
        "nombre": "H_UNI_52",
        "ley": (
            "Cierre aditivo: el bloque kirchhoff_froberg_y_macaulay solo "
            "anade claves al recibo; el espectro y Macaulay cubren los cinco "
            "testigos propios mas Delta^3, Froberg cubre los cinco propios, "
            "no contiene float ni rutas absolutas y las leyes H_UNI_49, "
            "H_UNI_50 y H_UNI_51 se cumplen.  La verificacion es estructural "
            "y exacta."
        ),
        "testigos_propios": sorted(propios),
        "testigos_espectro": sorted(espectro_esperado),
        "conjuntos_ok": conjuntos_ok,
        "sin_float": sin_float,
        "sin_rutas_absolutas": sin_rutas,
        "leyes_ok": leyes_ok,
        "se_cumple": (
            conjuntos_ok and sin_float and sin_rutas and leyes_ok),
    }


# ---------------------------------------------------------------------------
# Bloque del recibo
# ---------------------------------------------------------------------------

def construir_kirchhoff_froberg():
    """Bloque ``kirchhoff_froberg_y_macaulay``, determinista."""
    espectro = {
        nombre: auditar_espectro_kirchhoff_cheeger(facetas, n)
        for nombre, (n, _, facetas) in testigos_espectro().items()
    }
    froberg = {}
    macaulay = {}
    for nombre, (n, _, facetas) in testigos_espectro().items():
        datos = auditar_froberg_y_macaulay(facetas, n)
        macaulay[nombre] = datos["macaulay"]
        if datos["froberg"]["aplica"]:
            froberg[nombre] = datos["froberg"]
    leyes = {
        "H_UNI_49": ley_espectro_kirchhoff(espectro),
        "H_UNI_50": ley_froberg(froberg),
        "H_UNI_51": ley_macaulay(macaulay),
    }
    leyes["H_UNI_52"] = ley_cierre_kirchhoff_froberg(
        {"espectro": espectro, "froberg": froberg, "macaulay": macaulay},
        leyes)
    nombres = ("H_UNI_49", "H_UNI_50", "H_UNI_51", "H_UNI_52")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)

    return {
        "espectro": espectro,
        "froberg": froberg,
        "macaulay": macaulay,
        "leyes": leyes,
        "todas": leyes["todas"],
        "limites": {
            "aritmetica_entera": (
                "el polinomio caracteristico y el pseudo-determinante se "
                "calculan sobre Z; el rango de L_k y la traza pseudoinversa "
                "se deciden sobre Q con Fraction."
            ),
            "kirchhoff_cheeger": (
                "tau_comb usa la formula productoria de pseudo-determinantes; "
                "no se construye el complejo celular de Cheeger ni se "
                "identifica tau_comb con la torsion de Reidemeister completa."
            ),
            "froberg_dual": (
                "la equivalencia de Froberg se audita sobre el 1-esqueleto "
                "del dual de Alexander de los cinco testigos propios; la "
                "regularidad se obtiene del complejo de independencia, no de "
                "una resolucion libre construida."
            ),
            "macaulay_h_vector": (
                "las cotas de Macaulay se comprueban sobre el h-vector de "
                "Stanley-Reisner; la ruptura en el toro muestra que la cota "
                "no es universal para h-vectores arbitrarios."
            ),
            "testigos_finitos": (
                "las leyes se verifican en cinco testigos propios y en la "
                "bola Delta^3 para el espectro y Macaulay; no son teoremas "
                "universales computados sobre familias infinitas."
            ),
        },
        "lectura": (
            "El polinomio caracteristico convierte el Laplaciano en un "
            "invariante entero: sus primeros coeficientes miden la nulidad y "
            "el pseudo-determinante, y la traza pseudoinversa coincide con "
            "el cociente de coeficientes.  En grado cero, Matriz-Arbol "
            "identifica el pseudo-determinante con el numero de arboles "
            "generadores, y el producto alternado de pseudo-determinantes da "
            "la torsion combinatoria de Kirchhoff-Cheeger.  El 1-esqueleto "
            "del dual de Alexander traduce Froberg en cordalidad del "
            "complemento: solo C_3 * C_3 pierde la resolucion lineal.  Las "
            "cotas de Macaulay separan el toro no-CM del resto: su "
            "h-vector [1,4,10,-1] viola la no negatividad antes de violar la "
            "cota binomial."
        ),
    }
