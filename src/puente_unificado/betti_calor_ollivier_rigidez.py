"""Betti graduados por cuerpo, calor de McKean-Singer, Ricci de Ollivier y
rigidez de Cauchy-Dehn-Gluck (``v0.15.0``).

Esta capa anade el paso que faltaba entre el algebra conmutativa graduada y
la geometria metrica de los mismos testigos: los **numeros de Betti
bigraduados** dejan de ser una tabla y pasan a leerse como la homologia de un
complejo de cadenas con Laplaciano; el **calor** de ese Laplaciano produce
invariantes espectrales exactos; la **curvatura de Ollivier-Ricci** se calcula
como un problema de transporte con certificado primal-dual exacto; y la
**rigidez infinitesimal** cierra el circulo con la geometria de barras en
``Q^3``.  Todo es ``int`` / ``Fraction`` puro: cero ``float``, cero red, cero
reloj.

1. **Betti graduados, Hilbert y Auslander-Buchsbaum** (``H_UNI_58``).  Para
   cada testigo y cada cuerpo ``K`` en ``{Q, F_2, F_3}`` se recalcula la tabla
   de Betti bigraduada ``beta_{i,j}^{K}`` por la formula de Hochster y se
   certifica, entrada por entrada::

       suma_{i,j} (-1)^i beta_{i,j} t^j  =  (1 - t)^{n - D} h(t),

   con ``D = dim(Delta) + 1`` y ``h`` el ``h``-vector de Stanley-Reisner; el
   teorema de Auslander-Buchsbaum ``depth(S/I) = n - pdim`` y la desigualdad
   ``depth <= D`` (igualdad si y solo si ``Delta`` es Cohen-Macaulay sobre
   ``K``); y la euleridad graduada ``suma_{i,j} (-1)^i beta_{i,j} = 1`` si
   ``D = n`` y ``0`` en otro caso.  ``RP^2`` exhibe el salto mod 2:
   ``beta_{4,6}^{F_2} = 1`` y ``beta_{4,6}^{Q} = beta_{4,6}^{F_3} = 0``, con
   ``depth_{F_2} = 2 < 3 = D``.

2. **Calor, McKean-Singer y funcion de Green** (``H_UNI_59``).  Con el
   Laplaciano entero ``L_k`` y su descomposicion ``L_k = L_k^- + L_k^+``
   (``L_k^- = d_k^T d_k``, ``L_k^+ = d_{k+1} d_{k+1}^T``) se calculan los
   momentos ``M_m(k) = Tr(L_k^m)`` para ``m = 1,2,3``, se certifica
   ``L_k^- L_k^+ = 0`` y la aditividad ``M_m = Tr((L_k^-)^m) + Tr((L_k^+)^m)``,
   la traza cerrada ``M_1(k) = (k+2) f_{k+1}`` para ``k = 0`` y
   ``(k+1) f_k + (k+2) f_{k+1}`` para ``k >= 1``, la **cancelacion de
   McKean-Singer** ``suma_k (-1)^k M_m(k) = 0``, la **euleridad de Hodge**
   ``suma_k (-1)^k dim ker L_k = chi`` y la traza de Green
   ``Tr((I + L_k)^{-1})`` por Faddeev-LeVerrier, contrastada contra el
   determinante entero y contra la inversa directa en los grados pequenos.

3. **Curvatura de Ollivier-Ricci primal-dual** (``H_UNI_60``).  Para cada
   arista ``(u,v)`` del 1-esqueleto y cada ``alfa`` en ``{0, 1/2}`` se toma la
   marginal perezosa ``m_u = alfa delta_u + (1-alfa) uniforme(N(u))`` y se
   resuelve el transporte con dos certificados independientes: el **dual**
   ``max suma_i phi_i (m_u - m_v)_i`` con ``phi_i - phi_j <= 1`` en las aristas
   (Kantorovich-Rubinstein) y el **primal** explicito, un plan de masa entera
   sobre pares tensos ``d(i,j) = phi_i - phi_j``.  Se certifica
   ``dual = coste`` (dualidad fuerte) y ``curvatura = 1 - W_1``.  La ley de
   Lichnerowicz discreta se verifica de forma exacta: ``L_0 - kappa D`` es
   semidefinida positiva sobre ``1^perp`` (test de LDL^T racional), es decir
   ``lambda_1(L_0, D) >= kappa_min``.  Las familias dan
   ``kappa(C_n) = 0`` para ``n >= 4`` y ``kappa(Delta^{n-1}) = (n-2)/(n-1)``.

4. **Rigidez infinitesimal de Cauchy-Dehn-Gluck** (``H_UNI_61``).  Se realiza
   cada grafo en ``Q^3`` sobre la curva de momentos ``t -> (t, t^2, t^3)``
   (posicion generica racional) y se construye la **matriz de rigidez**
   ``R(p)`` de tamano ``|E| x 3|V|``.  Entonces
   ``dof_flex = (3V - 6) - rk R`` y ``autotension = |E| - rk R``.  Las tres
   esferas trianguladas ``dDelta^3``, octaedro e icosaedro son **isostaticas**
   (``|E| = 3V - 6``, ``rk R = 3V - 6``, ``dof_flex = 0``, ``autotension = 0``)
   como predice Cauchy-Dehn-Gluck; el toro de 7 vertices tiene
   ``autotension = 6 = |E| - (3V - 6) > 0``; y los ciclos ``C_n`` tienen
   ``dof_flex = 2n - 6 > 0`` con ``autotension = 0``.

5. **Cierre aditivo** (``H_UNI_62``): el bloque
   ``betti_graduados_calor_ollivier_y_rigidez`` solo anade claves al recibo,
   sus secciones cubren los testigos declarados, no contiene ``float`` ni
   rutas absolutas y las cuatro leyes anteriores se cumplen.
"""

from fractions import Fraction

from . import auslander_terai as at
from . import beh_hodge as bh
from . import hochster_morse as hm
from . import morse_reisner as mr
from . import torsion as ts
from .exacto import (
    contiene_float,
    contiene_ruta_absoluta,
    determinante_entero,
    fstr,
    lp_max,
    rref_fracciones,
)


_CAMPOS = (("Q", 0), ("F_2", 2), ("F_3", 3))
_ETIQUETAS = tuple(etiqueta for etiqueta, _ in _CAMPOS)

#: ``alfa`` de pereza de la marginal de Ollivier:
#: ``m_u = alfa delta_u + (1 - alfa) uniforme(N(u))``.
_ALFAS = (("alfa_0", Fraction(0)), ("alfa_1_2", Fraction(1, 2)))

#: Grados de libertad de un cuerpo rigido en ``R^3``.
_GRADOS_CUERPO = 6


# ---------------------------------------------------------------------------
# Utilidades exactas de algebra lineal
# ---------------------------------------------------------------------------

def _bits(mascara):
    return bin(mascara).count("1")


def _cero(n, m=None):
    m = n if m is None else m
    return [[Fraction(0) for _ in range(m)] for _ in range(n)]


def _identidad(n):
    return [[Fraction(1 if i == j else 0) for j in range(n)]
            for i in range(n)]


def _transpuesta(A):
    if not A:
        return []
    return [list(fila) for fila in zip(*A)]


def _matmul(A, B):
    if not A or not B or not A[0] or not B[0]:
        return []
    filas = len(A)
    columnas = len(B[0])
    comun = len(B)
    return [
        [sum(A[i][t] * B[t][j] for t in range(comun))
         for j in range(columnas)]
        for i in range(filas)
    ]


def _potencia(A, m):
    """``A^m`` para ``m >= 1`` (matriz cuadrada)."""
    resultado = [[Fraction(A[i][j]) for j in range(len(A))]
                 for i in range(len(A))]
    for _ in range(m - 1):
        resultado = _matmul(resultado, A)
    return resultado


def _traza(A):
    return sum((A[i][i] for i in range(len(A))), Fraction(0))


def _rango(A):
    if not A:
        return 0
    return rref_fracciones([list(fila) for fila in A])[2]


def _base_nucleo(A):
    """Base exacta de ``ker(A)`` (columnas), una por variable libre."""
    if not A:
        return []
    n = len(A[0])
    R, pivotes, _ = rref_fracciones([list(fila) for fila in A])
    base = []
    for libre in range(n):
        if libre in pivotes:
            continue
        vector = [Fraction(0)] * n
        vector[libre] = Fraction(1)
        for fila, pivote in enumerate(pivotes):
            vector[pivote] = -R[fila][libre]
        base.append(vector)
    return base


def _inversa(M):
    """Inversa exacta de una matriz cuadrada sobre ``Q``."""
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


def _entero_primitivo(vector):
    """Escala un vector racional a enteros coprimos con primer signo ``>= 0``."""
    denominadores = [x.denominator for x in vector]
    comun = 1
    for d in denominadores:
        comun = comun * d // _mcd(comun, d)
    enteros = [int(x * comun) for x in vector]
    divisor = 0
    for valor in enteros:
        divisor = _mcd(divisor, abs(valor))
    if divisor:
        enteros = [valor // divisor for valor in enteros]
    for valor in enteros:
        if valor != 0:
            if valor < 0:
                enteros = [-x for x in enteros]
            break
    return enteros


def _mcd(a, b):
    while b:
        a, b = b, a % b
    return a


# ---------------------------------------------------------------------------
# Testigos
# ---------------------------------------------------------------------------

def testigos():
    """Los cinco testigos propios: ``nombre -> (n, caras, facetas)``."""
    return hm.testigos()


def testigos_hodge():
    """Los cinco testigos propios mas la bola ``Delta^3``."""
    return at.testigos_colapso()


# ---------------------------------------------------------------------------
# Tablas esperadas (certificado de auditoria, no fuente de computo)
# ---------------------------------------------------------------------------

#: Tabla de Betti bigraduada esperada: ``(i, j, beta)`` por cuerpo.
_TABLA_BETTI = {
    "c3_join_c3": {
        etiqueta: [(0, 0, 1), (1, 3, 2), (2, 6, 1)]
        for etiqueta in _ETIQUETAS
    },
    "ciclo_3_frustrado": {
        etiqueta: [(0, 0, 1), (1, 3, 1)]
        for etiqueta in _ETIQUETAS
    },
    "disco_3": {
        etiqueta: [(0, 0, 1)]
        for etiqueta in _ETIQUETAS
    },
    "esfera_2": {
        etiqueta: [(0, 0, 1), (1, 4, 1)]
        for etiqueta in _ETIQUETAS
    },
    "rp2": {
        "Q": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6)],
        "F_2": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6),
                (3, 6, 1), (4, 6, 1)],
        "F_3": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6)],
    },
    "toro_7": {
        etiqueta: [(0, 0, 1), (1, 3, 21), (2, 4, 49), (3, 5, 42),
                   (4, 6, 14), (4, 7, 1), (5, 7, 2)]
        for etiqueta in _ETIQUETAS
    },
}

#: ``pdim`` y ``profundidad`` esperadas por cuerpo.
_PDIM = {
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "disco_3": {"Q": 0, "F_2": 0, "F_3": 0},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

#: Cohen-Macaulay esperado por cuerpo.
_CM = {
    "c3_join_c3": {"Q": True, "F_2": True, "F_3": True},
    "ciclo_3_frustrado": {"Q": True, "F_2": True, "F_3": True},
    "disco_3": {"Q": True, "F_2": True, "F_3": True},
    "esfera_2": {"Q": True, "F_2": True, "F_3": True},
    "rp2": {"Q": True, "F_2": False, "F_3": True},
    "toro_7": {"Q": False, "F_2": False, "F_3": False},
}

#: Momentos ``(M_1, M_2, M_3)`` y su reparto ``(bajada, subida)`` por grado.
_MOMENTOS = {
    "c3_join_c3": [
        (0, 6, ((30, 0, 30), (180, 0, 180), (1080, 0, 1080))),
        (1, 15, ((84, 30, 54), (486, 180, 306), (2862, 1080, 1782))),
        (2, 18, ((90, 54, 36), (486, 306, 180), (2754, 1782, 972))),
        (3, 9, ((36, 36, 0), (180, 180, 0), (972, 972, 0))),
    ],
    "ciclo_3_frustrado": [
        (0, 3, ((6, 0, 6), (18, 0, 18), (54, 0, 54))),
        (1, 3, ((6, 6, 0), (18, 18, 0), (54, 54, 0))),
    ],
    "disco_3": [
        (0, 4, ((12, 0, 12), (48, 0, 48), (192, 0, 192))),
        (1, 6, ((24, 12, 12), (96, 48, 48), (384, 192, 192))),
        (2, 4, ((16, 12, 4), (64, 48, 16), (256, 192, 64))),
        (3, 1, ((4, 4, 0), (16, 16, 0), (64, 64, 0))),
    ],
    "esfera_2": [
        (0, 4, ((12, 0, 12), (48, 0, 48), (192, 0, 192))),
        (1, 6, ((24, 12, 12), (96, 48, 48), (384, 192, 192))),
        (2, 4, ((12, 12, 0), (48, 48, 0), (192, 192, 0))),
    ],
    "rp2": [
        (0, 6, ((30, 0, 30), (180, 0, 180), (1080, 0, 1080))),
        (1, 15, ((60, 30, 30), (300, 180, 120), (1620, 1080, 540))),
        (2, 10, ((30, 30, 0), (120, 120, 0), (540, 540, 0))),
    ],
    "toro_7": [
        (0, 7, ((42, 0, 42), (294, 0, 294), (2058, 0, 2058))),
        (1, 21, ((84, 42, 42), (462, 294, 168), (2814, 2058, 756))),
        (2, 14, ((42, 42, 0), (168, 168, 0), (756, 756, 0))),
    ],
}

#: Traza de Green esperada ``Tr((I + L_k)^{-1})`` por grado.
_GREEN = {
    "c3_join_c3": ["12/7", "33/14", "45/14", "18/7"],
    "ciclo_3_frustrado": ["3/2", "3/2"],
    "disco_3": ["8/5", "6/5", "4/5", "1/5"],
    "esfera_2": ["8/5", "6/5", "8/5"],
    "rp2": ["12/7", "300/77", "35/11"],
    "toro_7": ["7/4", "177/28", "32/7"],
}

#: Curvatura de Ollivier-Ricci esperada: ``(alfa_0 min, alfa_1_2 min)``.
_OLIVIER = {
    "c3_join_c3": ("4/5", "3/5"),
    "ciclo_3_frustrado": ("1/2", "3/4"),
    "disco_3": ("2/3", "2/3"),
    "esfera_2": ("2/3", "2/3"),
    "rp2": ("4/5", "3/5"),
    "toro_7": ("5/6", "7/12"),
}

#: Rigidez esperada: ``(V, E, rango, dof_flex, autotension)``.
_RIGIDEZ = {
    "esfera_2": (4, 6, 6, 0, 0),
    "octaedro": (6, 12, 12, 0, 0),
    "icosaedro": (12, 30, 30, 0, 0),
    "toro_7": (7, 21, 15, 0, 6),
}


# ---------------------------------------------------------------------------
# H_UNI_58: Betti graduados, Hilbert y Auslander-Buchsbaum
# ---------------------------------------------------------------------------

def _grados_betti(n, facetas):
    return hm.betti_hochster_stanley_reisner(facetas, n)


def auditar_betti(n, facetas):
    """Betti bigraduados, identidad de Hilbert y Auslander-Buchsbaum."""
    caras = hm._cerrar(facetas)
    dimension = ts._dimension(n, caras)
    krull = dimension + 1
    h_vector = list(ts.h_vector_stanley_reisner(n, caras)["h"])
    datos = _grados_betti(n, facetas)
    nombre = _nombre_de(n, facetas)
    esperado = _TABLA_BETTI[nombre]
    campos = {}
    for etiqueta in _ETIQUETAS:
        campo = datos["campos"][etiqueta]
        filas = [
            (int(fila["i"]), int(fila["j"]), int(fila["betti"]))
            for fila in campo["tabla"]
        ]
        pdim = int(campo["pdim"])
        profundidad = n - pdim
        total = sum(beta for _, _, beta in filas)
        alternada = sum(
            (-1) ** i * beta for i, _, beta in filas)
        campos[etiqueta] = {
            "campo": etiqueta,
            "filas": len(filas),
            "tabla": [[i, j, beta] for i, j, beta in filas],
            "pdim": pdim,
            "profundidad": profundidad,
            "cohen_macaulay": profundidad == krull,
            "total_betti": total,
            "euler_graduada": alternada,
            "identidad_hilbert_ok": campo["identidad_ok"] is True,
            "auslander_buchsbaum_ok": profundidad <= krull,
            "euler_graduada_ok": alternada == (
                1 if krull == n else 0),
            "tabla_esperada_ok": filas == esperado[etiqueta],
        }
    profundidades = [campos[etiqueta]["profundidad"]
                     for etiqueta in _ETIQUETAS]
    return {
        "nombre": nombre,
        "vertices": n,
        "dimension": dimension,
        "krull": krull,
        "h_vector": h_vector,
        "campos": campos,
        "profundidad_minima": min(profundidades),
        "profundidad_maxima": max(profundidades),
        "dependiente_del_cuerpo": (
            len({campos[etiqueta]["profundidad"]
                 for etiqueta in _ETIQUETAS}) > 1),
        "se_cumple": all(
            campos[etiqueta]["identidad_hilbert_ok"]
            and campos[etiqueta]["auslander_buchsbaum_ok"]
            and campos[etiqueta]["euler_graduada_ok"]
            and campos[etiqueta]["tabla_esperada_ok"]
            and campos[etiqueta]["total_betti"] > 0
            and campo_positivo(campos[etiqueta]["tabla"])
            for etiqueta in _ETIQUETAS),
    }


def campo_positivo(tabla):
    """True si todos los Betti declarados son estrictamente positivos."""
    return all(beta > 0 for _, _, beta in tabla)


def _nombre_de(n, facetas):
    """Nombre canonico del testigo a partir de ``(n, facetas)``."""
    clave = frozenset(int(F) for F in facetas)
    for nombre, (vertices, _, facetas_testigo) in testigos_hodge().items():
        if vertices == n and frozenset(facetas_testigo) == clave:
            return nombre
    return None


def ley_betti_graduados(betti=None):
    """``H_UNI_58``: Betti por cuerpo, Hilbert, Auslander-Buchsbaum y RP^2."""
    if betti is None:
        betti = {
            nombre: auditar_betti(n, facetas)
            for nombre, (n, _, facetas) in testigos_hodge().items()
        }
    resumen = {}
    for nombre in sorted(betti):
        datos = betti[nombre]
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "krull": datos["krull"],
            "h_vector": datos["h_vector"],
            "profundidad": {
                etiqueta: datos["campos"][etiqueta]["profundidad"]
                for etiqueta in _ETIQUETAS
            },
            "pdim": {
                etiqueta: datos["campos"][etiqueta]["pdim"]
                for etiqueta in _ETIQUETAS
            },
            "cohen_macaulay": {
                etiqueta: datos["campos"][etiqueta]["cohen_macaulay"]
                for etiqueta in _ETIQUETAS
            },
            "total_betti": {
                etiqueta: datos["campos"][etiqueta]["total_betti"]
                for etiqueta in _ETIQUETAS
            },
            "tablas_ok": all(
                datos["campos"][etiqueta]["tabla_esperada_ok"]
                for etiqueta in _ETIQUETAS),
            "se_cumple": datos["se_cumple"],
        }

    rp2 = betti["rp2"]
    beta_4_6 = {}
    beta_3_6 = {}
    for etiqueta in _ETIQUETAS:
        tabla = rp2["campos"][etiqueta]["tabla"]
        beta_4_6[etiqueta] = sum(
            beta for i, j, beta in tabla if (i, j) == (4, 6))
        beta_3_6[etiqueta] = sum(
            beta for i, j, beta in tabla if (i, j) == (3, 6))
    profundidades_rp2 = {
        etiqueta: rp2["campos"][etiqueta]["profundidad"]
        for etiqueta in _ETIQUETAS
    }
    cm_rp2 = {
        etiqueta: rp2["campos"][etiqueta]["cohen_macaulay"]
        for etiqueta in _ETIQUETAS
    }
    salto = {
        "beta_3_6": beta_3_6,
        "beta_4_6": beta_4_6,
        "profundidad": profundidades_rp2,
        "cohen_macaulay": cm_rp2,
        "krull": rp2["krull"],
        "salto_ok": (
            beta_4_6["F_2"] == 1
            and beta_4_6["Q"] == 0
            and beta_4_6["F_3"] == 0
            and beta_3_6["F_2"] == 1
            and beta_3_6["Q"] == 0
            and beta_3_6["F_3"] == 0
            and profundidades_rp2["F_2"] < rp2["krull"]
            and profundidades_rp2["Q"] == rp2["krull"]
            and profundidades_rp2["F_3"] == rp2["krull"]
            and cm_rp2["F_2"] is False
            and cm_rp2["Q"] is True
            and cm_rp2["F_3"] is True),
    }

    toro = betti["toro_7"]
    toro_cm = all(
        toro["campos"][etiqueta]["cohen_macaulay"] is False
        for etiqueta in _ETIQUETAS)
    return {
        "nombre": "H_UNI_58",
        "ley": (
            "Betti bigraduados de Hochster sobre Q, F_2 y F_3 con "
            "suma_{i,j} (-1)^i beta_{i,j} t^j = (1-t)^{n-D} h(t) entrada "
            "por entrada; Auslander-Buchsbaum depth = n - pdim <= D con "
            "igualdad si y solo si Cohen-Macaulay; euleridad graduada.  "
            "RP^2 rompe la Cohen-Macaulayidad solo en F_2: "
            "beta_{4,6}^{F_2} = 1, beta_{4,6}^{Q} = beta_{4,6}^{F_3} = 0 y "
            "depth_{F_2} = 2 < 3 = D."
        ),
        "testigos": resumen,
        "rp2": salto,
        "toro_no_cohen_macaulay_ok": toro_cm,
        "se_cumple": (
            all(datos["se_cumple"] for datos in betti.values())
            and salto["salto_ok"]
            and toro_cm),
    }


# ---------------------------------------------------------------------------
# H_UNI_59: calor, McKean-Singer y funcion de Green
# ---------------------------------------------------------------------------

def _f_vector(n, caras):
    return list(ts._f_vector(n, caras))


def _bajada(n, caras, k):
    """``L_k^- = d_k^T d_k`` (cero en ``k = 0``)."""
    f = _f_vector(n, caras)
    fk = f[k]
    if k < 1:
        return _cero(fk)
    frontera = ts._matriz_frontera(n, caras, k)[0]
    if not frontera:
        return _cero(fk)
    return _matmul(_transpuesta(frontera), frontera)


def _subida(n, caras, k):
    """``L_k^+ = d_{k+1} d_{k+1}^T`` (cero en el grado superior)."""
    f = _f_vector(n, caras)
    fk = f[k]
    superior = f[k + 1] if k + 1 < len(f) else 0
    if superior == 0:
        return _cero(fk)
    frontera = ts._matriz_frontera(n, caras, k + 1)[0]
    if not frontera or not frontera[0]:
        return _cero(fk)
    return _matmul(frontera, _transpuesta(frontera))


def _traza_green(L):
    """``Tr((I + L)^{-1})`` y ``det(I + L)`` por Faddeev-LeVerrier."""
    n = len(L)
    if n == 0:
        return Fraction(0), Fraction(1)
    M = [[Fraction(L[i][j]) + (1 if i == j else 0) for j in range(n)]
         for i in range(n)]
    acumulada = _identidad(n)
    coeficientes = []
    for k in range(1, n + 1):
        producto = _matmul(M, acumulada)
        coeficiente = -_traza(producto) / k
        coeficientes.append(coeficiente)
        acumulada = [
            [producto[i][j] + (coeficiente if i == j else 0)
             for j in range(n)]
            for i in range(n)
        ]
    determinante = (-1) ** n * coeficientes[-1]
    penultimo = Fraction(1) if n == 1 else coeficientes[n - 2]
    return (-1) ** (n - 1) * penultimo / determinante, determinante


def auditar_calor(n, caras):
    """Momentos, McKean-Singer, euleridad de Hodge y Green por grado."""
    dimension = ts._dimension(n, caras)
    f = _f_vector(n, caras)
    betti_topologico = list(mr._betti_ordinario(n, caras, 0))
    grados = []
    for k in range(dimension + 1):
        L = bh._laplaciano(n, caras, k)
        fk = len(L)
        bajada = _bajada(n, caras, k)
        subida = _subida(n, caras, k)
        suma = [[bajada[i][j] + subida[i][j] for j in range(fk)]
                for i in range(fk)]
        producto = _matmul(bajada, subida)
        producto_inverso = _matmul(subida, bajada)
        momentos = []
        for m in (1, 2, 3):
            total = _traza(_potencia(L, m))
            abajo = _traza(_potencia(bajada, m))
            arriba = _traza(_potencia(subida, m))
            momentos.append((total, abajo, arriba))
        rango = _rango(L)
        nulidad = fk - rango
        traza_green, determinante = _traza_green(L)
        determinante_directo = determinante_entero([
            [int(L[i][j]) + (1 if i == j else 0) for j in range(fk)]
            for i in range(fk)
        ])
        inversa_ok = None
        if 0 < fk <= 4:
            directa = _inversa([
                [Fraction(L[i][j]) + (1 if i == j else 0)
                 for j in range(fk)]
                for i in range(fk)
            ])
            inversa_ok = _traza(directa) == traza_green
        superior = f[k + 1] if k + 1 < len(f) else 0
        traza_bajada_esperada = (k + 1) * f[k] if k >= 1 else 0
        grados.append({
            "grado": k,
            "filas": fk,
            "betti": nulidad,
            "betti_topologico": (
                betti_topologico[k]
                if k < len(betti_topologico) else 0),
            "descomposicion_ok": suma == [
                [Fraction(x) for x in fila] for fila in L],
            "producto_cero_ok": (
                all(x == 0 for fila in producto for x in fila)
                and all(x == 0 for fila in producto_inverso for x in fila)),
            "momentos": [[total, abajo, arriba]
                         for total, abajo, arriba in momentos],
            "aditividad_ok": all(
                total == abajo + arriba
                for total, abajo, arriba in momentos),
            "traza_cerrada_ok": (
                momentos[0][0] == traza_bajada_esperada
                + (k + 2) * superior
                and momentos[0][1] == traza_bajada_esperada
                and momentos[0][2] == (k + 2) * superior),
            "traza_green": traza_green,
            "determinante": determinante,
            "determinante_ok": determinante == determinante_directo,
            "inversa_directa_ok": inversa_ok,
            "hodge_ok": nulidad == (
                betti_topologico[k]
                if k < len(betti_topologico) else 0),
        })
    mckean = []
    for m in (1, 2, 3):
        mckean.append(sum(
            (-1) ** grado["grado"] * grado["momentos"][m - 1][0]
            for grado in grados))
    euler_hodge = sum(
        (-1) ** grado["grado"] * grado["betti"] for grado in grados)
    euler_combinatoria = sum(
        (-1) ** k * f[k] for k in range(dimension + 1))
    return {
        "vertices": n,
        "dimension": dimension,
        "krull": dimension + 1,
        "f_vector": f,
        "grados": grados,
        "mckean_singer": mckean,
        "mckean_singer_ok": all(valor == 0 for valor in mckean),
        "euler_hodge": euler_hodge,
        "euler_combinatoria": euler_combinatoria,
        "euler_ok": euler_hodge == euler_combinatoria,
        "se_cumple": all(
            grado["descomposicion_ok"]
            and grado["producto_cero_ok"]
            and grado["aditividad_ok"]
            and grado["traza_cerrada_ok"]
            and grado["determinante_ok"]
            and grado["hodge_ok"]
            and (grado["inversa_directa_ok"] is not False)
            for grado in grados)
        and all(valor == 0 for valor in mckean)
        and euler_hodge == euler_combinatoria,
    }


def ley_calor_mckean_singer(calor=None):
    """``H_UNI_59``: momentos, McKean-Singer, euleridad y Green."""
    if calor is None:
        calor = {
            nombre: auditar_calor(n, caras)
            for nombre, (n, caras, _) in testigos_hodge().items()
        }
    resumen = {}
    for nombre in sorted(calor):
        datos = calor[nombre]
        esperado = _MOMENTOS[nombre]
        green = _GREEN[nombre]
        estructura_ok = (
            [(grado["grado"], grado["filas"]) for grado in datos["grados"]]
            == [(k, filas) for k, filas, _ in esperado])
        momentos_ok = all(
            [list(momento) for momento in grado["momentos"]]
            == [list(triple) for triple in triples]
            for grado, (_, _, triples) in zip(datos["grados"], esperado))
        green_ok = [
            fstr(grado["traza_green"]) for grado in datos["grados"]
        ] == green
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "f_vector": datos["f_vector"],
            "grados": [
                {
                    "grado": grado["grado"],
                    "filas": grado["filas"],
                    "betti": grado["betti"],
                    "momentos": [[fstr(x) for x in momento]
                                 for momento in grado["momentos"]],
                    "traza_green": fstr(grado["traza_green"]),
                    "determinante": int(grado["determinante"]),
                    "traza_cerrada_ok": grado["traza_cerrada_ok"],
                    "descomposicion_ok": grado["descomposicion_ok"],
                    "aditividad_ok": grado["aditividad_ok"],
                    "determinante_ok": grado["determinante_ok"],
                    "hodge_ok": grado["hodge_ok"],
                }
                for grado in datos["grados"]
            ],
            "mckean_singer": [fstr(x) for x in datos["mckean_singer"]],
            "euler_hodge": datos["euler_hodge"],
            "euler_combinatoria": datos["euler_combinatoria"],
            "estructura_ok": estructura_ok,
            "momentos_ok": momentos_ok,
            "green_ok": green_ok,
            "se_cumple": (
                datos["se_cumple"] and estructura_ok
                and momentos_ok and green_ok),
        }
    return {
        "nombre": "H_UNI_59",
        "ley": (
            "Calor exacto: L_k = L_k^- + L_k^+, L_k^- L_k^+ = 0, "
            "M_m(k) = Tr(L_k^m) = Tr((L_k^-)^m) + Tr((L_k^+)^m) para "
            "m = 1,2,3; traza cerrada M_1(k) = (k+2) f_{k+1} + "
            "[k >= 1](k+1) f_k; cancelacion de McKean-Singer "
            "suma_k (-1)^k M_m(k) = 0; euleridad de Hodge "
            "suma_k (-1)^k dim ker L_k = chi y traza de Green "
            "Tr((I+L_k)^{-1}) por Faddeev-LeVerrier contrastada con el "
            "determinante entero y con la inversa directa."
        ),
        "testigos": resumen,
        "se_cumple": all(datos["se_cumple"]
                         for datos in resumen.values()),
    }


# ---------------------------------------------------------------------------
# H_UNI_60: curvatura de Ollivier-Ricci primal-dual
# ---------------------------------------------------------------------------

def aristas_de_caras(n, caras):
    """Aristas ``(u, v)`` con ``u < v`` del 1-esqueleto."""
    salida = []
    for cara in caras:
        if _bits(cara) != 2:
            continue
        vertices = [v for v in range(n) if (cara >> v) & 1]
        salida.append((vertices[0], vertices[1]))
    return sorted(salida)


def _adyacencia(n, aristas):
    adyacencia = [set() for _ in range(n)]
    for u, v in aristas:
        adyacencia[u].add(v)
        adyacencia[v].add(u)
    return [sorted(vecinos) for vecinos in adyacencia]


def _distancias(n, adyacencia):
    """Matriz de distancias del 1-esqueleto (conexo por hipotesis)."""
    distancias = []
    for origen in range(n):
        fila = [None] * n
        fila[origen] = 0
        cola = [origen]
        while cola:
            u = cola.pop(0)
            for v in adyacencia[u]:
                if fila[v] is None:
                    fila[v] = fila[u] + 1
                    cola.append(v)
        distancias.append(fila)
    return distancias


def _marginal(n, adyacencia, u, alfa):
    """``m_u = alfa delta_u + (1 - alfa) uniforme(N(u))``."""
    marginal = [Fraction(0)] * n
    marginal[u] = Fraction(alfa)
    vecinos = adyacencia[u]
    if vecinos:
        cuota = (1 - Fraction(alfa)) / len(vecinos)
        for v in vecinos:
            marginal[v] += cuota
    return marginal


def _w1_primal_dual(n, aristas, distancias, marginal_u, marginal_v):
    """Transporte optimo exacto con certificado dual y plan primal."""
    exceso = [marginal_u[i] - marginal_v[i] for i in range(n)]
    filas = []
    cotas = []
    for u, v in aristas:
        fila = [0] * n
        fila[u] = 1
        fila[v] = -1
        filas.append(fila)
        cotas.append(1)
        fila = [0] * n
        fila[v] = 1
        fila[u] = -1
        filas.append(fila)
        cotas.append(1)
    dual, potencial = lp_max(list(exceso), filas, cotas)
    if dual is None:
        raise ArithmeticError("dual de Ollivier no acotado")
    masa_total = sum(valor for valor in exceso if valor > 0)
    capacidad = [[Fraction(0)] * (n + 2) for _ in range(n + 2)]
    fuente = n
    sumidero = n + 1
    for i in range(n):
        if exceso[i] > 0:
            capacidad[fuente][i] = exceso[i]
        elif exceso[i] < 0:
            capacidad[i][sumidero] = -exceso[i]
    tensos = []
    for i in range(n):
        if exceso[i] <= 0:
            continue
        for j in range(n):
            if exceso[j] >= 0:
                continue
            if distancias[i][j] == potencial[i] - potencial[j]:
                capacidad[i][j] = exceso[i]
                tensos.append((i, j))
    caudal = Fraction(0)
    nodos = n + 2
    while True:
        previo = [-1] * nodos
        previo[fuente] = fuente
        cola = [fuente]
        while cola and previo[sumidero] == -1:
            u = cola.pop(0)
            for v in range(nodos):
                if previo[v] == -1 and capacidad[u][v] > 0:
                    previo[v] = u
                    cola.append(v)
        if previo[sumidero] == -1:
            break
        flujo = None
        v = sumidero
        while v != fuente:
            u = previo[v]
            flujo = capacidad[u][v] if flujo is None else min(
                flujo, capacidad[u][v])
            v = u
        v = sumidero
        while v != fuente:
            u = previo[v]
            capacidad[u][v] -= flujo
            capacidad[v][u] += flujo
            v = u
        caudal += flujo
    plan = []
    coste = Fraction(0)
    for i, j in tensos:
        flujo = capacidad[j][i]
        if flujo > 0:
            plan.append((i, j, flujo))
            coste += distancias[i][j] * flujo
    return {
        "dual": dual,
        "potencial": potencial,
        "plan": plan,
        "coste": coste,
        "caudal": caudal,
        "masa": masa_total,
        "dualidad_ok": dual == coste,
        "transbordo_ok": caudal == masa_total,
    }


def _ldl_semidefinida_positiva(S):
    """Test exacto de semidefinido positive via ``LDL^T`` racional."""
    n = len(S)
    M = [[Fraction(S[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        pivote = M[i][i]
        if pivote < 0:
            return False
        if pivote == 0:
            if any(M[i][j] != 0 for j in range(i, n)):
                return False
            continue
        for j in range(i + 1, n):
            if M[j][i] == 0:
                continue
            factor = M[j][i] / pivote
            for k in range(i, n):
                M[j][k] -= factor * M[i][k]
    return True


def _lichnerowicz(n, caras, kappa):
    """``L_0 - kappa D`` semidefinida positiva en ``1^perp`` (``lambda_1 >= kappa``)."""
    L = [[Fraction(x) for x in fila] for fila in bh._laplaciano(n, caras, 0)]
    grados = [L[i][i] for i in range(n)]
    if grados[0] == 0:
        return n == 1
    M = [[L[i][j] - (kappa * grados[i] if i == j else 0)
          for j in range(n)] for i in range(n)]
    base = []
    for j in range(1, n):
        vector = [Fraction(0)] * n
        vector[j] = Fraction(1)
        vector[0] = -grados[j] / grados[0]
        base.append(vector)
    tamano = len(base)
    aplicado = [[sum(M[a][b] * base[j][b] for b in range(n))
                 for a in range(n)] for j in range(tamano)]
    restringida = [[sum(base[i][a] * aplicado[j][a] for a in range(n))
                    for j in range(tamano)] for i in range(tamano)]
    return _ldl_semidefinida_positiva(restringida)


def auditar_ollivier(n, caras):
    """Curvatura de Ollivier-Ricci por arista para ``alfa = 0`` y ``1/2``."""
    aristas = aristas_de_caras(n, caras)
    adyacencia = _adyacencia(n, aristas)
    distancias = _distancias(n, adyacencia)
    alfas = {}
    for etiqueta, alfa in _ALFAS:
        curvas = []
        dualidad_ok = True
        transbordo_ok = True
        for u, v in aristas:
            datos = _w1_primal_dual(
                n, aristas, distancias,
                _marginal(n, adyacencia, u, alfa),
                _marginal(n, adyacencia, v, alfa))
            dualidad_ok = dualidad_ok and datos["dualidad_ok"]
            transbordo_ok = transbordo_ok and datos["transbordo_ok"]
            curvas.append(1 - datos["dual"])
        alfas[etiqueta] = {
            "alfa": fstr(alfa),
            "curvaturas": [fstr(valor) for valor in curvas],
            "min": curvas[0] if curvas else Fraction(0),
            "max": max(curvas) if curvas else Fraction(0),
            "dualidad_ok": dualidad_ok,
            "transbordo_ok": transbordo_ok,
            "lichnerowicz_ok": _lichnerowicz(
                n, caras, min(curvas) if curvas else Fraction(0)),
        }
    # Testigo completo primal-dual de la primera arista con alfa = 0.
    testigo = None
    if aristas:
        u, v = aristas[0]
        datos = _w1_primal_dual(
            n, aristas, distancias,
            _marginal(n, adyacencia, u, Fraction(0)),
            _marginal(n, adyacencia, v, Fraction(0)))
        testigo = {
            "arista": [u, v],
            "alfa": "0/1",
            "potencial": [fstr(x) for x in datos["potencial"]],
            "plan": [[i, j, fstr(flujo)] for i, j, flujo in datos["plan"]],
            "dual": fstr(datos["dual"]),
            "coste": fstr(datos["coste"]),
            "caudal": fstr(datos["caudal"]),
            "masa": fstr(datos["masa"]),
            "curvatura": fstr(1 - datos["dual"]),
        }
    return {
        "vertices": n,
        "aristas": len(aristas),
        "diametro": max(max(fila) for fila in distancias),
        "alfa_0": alfas["alfa_0"],
        "alfa_1_2": alfas["alfa_1_2"],
        "testigo_primal_dual": testigo,
        "se_cumple": all(
            alfas[etiqueta]["dualidad_ok"]
            and alfas[etiqueta]["transbordo_ok"]
            and alfas[etiqueta]["lichnerowicz_ok"]
            and alfas[etiqueta]["min"] <= alfas[etiqueta]["max"]
            for etiqueta in ("alfa_0", "alfa_1_2")),
    }


def _familia_ollivier(constructor, rango):
    """Curvatura minima de ``C_n`` o ``Delta^{n-1}`` para ``n`` en ``rango``."""
    salida = {}
    for n in rango:
        _, caras, _ = constructor(n)
        aristas = aristas_de_caras(n, caras)
        adyacencia = _adyacencia(n, aristas)
        distancias = _distancias(n, adyacencia)
        curvas = []
        dualidad_ok = True
        for u, v in aristas:
            datos = _w1_primal_dual(
                n, aristas, distancias,
                _marginal(n, adyacencia, u, Fraction(0)),
                _marginal(n, adyacencia, v, Fraction(0)))
            dualidad_ok = dualidad_ok and datos["dualidad_ok"]
            curvas.append(1 - datos["dual"])
        minimo = min(curvas) if curvas else Fraction(0)
        salida[str(n)] = {
            "vertices": n,
            "aristas": len(aristas),
            "kappa_min": fstr(minimo),
            "kappa_max": fstr(max(curvas) if curvas else Fraction(0)),
            "dualidad_ok": dualidad_ok,
            "lichnerowicz_ok": _lichnerowicz(n, caras, minimo),
        }
    return salida


def ley_ollivier_ricci(ollivier=None, familias=None):
    """``H_UNI_60``: Ollivier-Ricci primal-dual y Lichnerowicz."""
    if ollivier is None:
        ollivier = {
            nombre: auditar_ollivier(n, caras)
            for nombre, (n, caras, _) in testigos_hodge().items()
        }
    if familias is None:
        familias = {
            "ciclos": _familia_ollivier(
                _grafo_ciclo, range(3, 9)),
            "simplices": _familia_ollivier(
                _simplex, range(3, 9)),
        }
    resumen = {}
    for nombre in sorted(ollivier):
        datos = ollivier[nombre]
        esperado = _OLIVIER[nombre]
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "aristas": datos["aristas"],
            "diametro": datos["diametro"],
            "alfa_0": {
                "min": fstr(datos["alfa_0"]["min"]),
                "max": fstr(datos["alfa_0"]["max"]),
                "curvaturas": datos["alfa_0"]["curvaturas"],
                "lichnerowicz_ok": datos["alfa_0"]["lichnerowicz_ok"],
            },
            "alfa_1_2": {
                "min": fstr(datos["alfa_1_2"]["min"]),
                "max": fstr(datos["alfa_1_2"]["max"]),
                "curvaturas": datos["alfa_1_2"]["curvaturas"],
                "lichnerowicz_ok": datos["alfa_1_2"]["lichnerowicz_ok"],
            },
            "testigo_primal_dual": datos["testigo_primal_dual"],
            "esperado_ok": (
                fstr(datos["alfa_0"]["min"]) == esperado[0]
                and fstr(datos["alfa_1_2"]["min"]) == esperado[1]),
            "se_cumple": datos["se_cumple"],
        }
    ciclos = familias["ciclos"]
    simplices = familias["simplices"]
    ciclos_ok = all(
        (ciclos[str(n)]["kappa_min"] == "0/1" if n >= 4
         else ciclos[str(n)]["kappa_min"] == "1/2")
        and ciclos[str(n)]["kappa_min"] == ciclos[str(n)]["kappa_max"]
        for n in range(3, 9))
    simplices_ok = all(
        simplices[str(n)]["kappa_min"]
        == fstr(Fraction(n - 2, n - 1))
        and simplices[str(n)]["kappa_min"]
        == simplices[str(n)]["kappa_max"]
        for n in range(3, 9))
    familias_ok = (
        ciclos_ok and simplices_ok
        and all(datos["dualidad_ok"] and datos["lichnerowicz_ok"]
                for familia in familias.values()
                for datos in familia.values()))
    return {
        "nombre": "H_UNI_60",
        "ley": (
            "Ollivier-Ricci exacto por arista con dos certificados: el dual "
            "max suma phi_i (m_u - m_v)_i con phi 1-Lipschitz "
            "(Kantorovich-Rubinstein) y un plan primal sobre pares tensos "
            "d(i,j) = phi_i - phi_j; se certifica dual = coste.  Con "
            "alfa = 0 y 1/2 se contrasta la ley de Lichnerowicz discreta "
            "lambda_1(L_0, D) >= kappa_min mediante el test exacto de "
            "semidefinicion positiva de L_0 - kappa D en 1^perp.  Familias: "
            "kappa(C_n) = 0 para n >= 4 (C_3 = K_3 da 1/2) y "
            "kappa(Delta^{n-1}) = (n-2)/(n-1)."
        ),
        "testigos": resumen,
        "familias": familias,
        "ciclos_ok": ciclos_ok,
        "simplices_ok": simplices_ok,
        "familias_ok": familias_ok,
        "se_cumple": (
            all(datos["se_cumple"] for datos in resumen.values())
            and all(datos["esperado_ok"] for datos in resumen.values())
            and familias_ok),
    }


def _grafo_ciclo(n):
    """``C_n`` como complejo de 1 dimension (misma convencion que v0.14.0)."""
    facetas = frozenset(
        (1 << i) | (1 << ((i + 1) % n)) for i in range(n))
    return n, hm._cerrar(facetas), facetas


def _simplex(n):
    """``Delta^{n-1}``: el simplejo completo sobre ``n`` vertices."""
    facetas = frozenset([(1 << n) - 1])
    return n, hm._cerrar(facetas), facetas


# ---------------------------------------------------------------------------
# H_UNI_61: rigidez infinitesimal de Cauchy-Dehn-Gluck
# ---------------------------------------------------------------------------

def puntos_momento(n):
    """Realizacion racional generica ``t -> (t, t^2, t^3)`` en ``Q^3``."""
    return [(Fraction(t), Fraction(t * t), Fraction(t * t * t))
            for t in range(1, n + 1)]


def matriz_rigidez(n, aristas, puntos):
    """``R(p)`` de tamano ``|E| x 3|V|`` con filas ``(p_u - p_v)``."""
    filas = []
    for u, v in aristas:
        fila = [Fraction(0)] * (3 * n)
        for coordenada in range(3):
            diferencia = puntos[u][coordenada] - puntos[v][coordenada]
            fila[3 * u + coordenada] = diferencia
            fila[3 * v + coordenada] = -diferencia
        filas.append(fila)
    return filas


def octaedro():
    """``(n, aristas)`` del octaedro regular con vertices ``+-e_i``."""
    puntos = [
        (1, 0, 0), (-1, 0, 0),
        (0, 1, 0), (0, -1, 0),
        (0, 0, 1), (0, 0, -1),
    ]
    aristas = []
    for i in range(6):
        for j in range(i + 1, 6):
            producto = sum(a * b for a, b in zip(puntos[i], puntos[j]))
            if producto == 0:
                aristas.append((i, j))
    return 6, sorted(aristas)


def icosaedro():
    """``(n, aristas)`` del icosaedro combinatorio (12 vertices, 30 aristas)."""
    aristas = set()
    for i in range(5):
        siguiente = (i + 1) % 5
        anterior = (i - 1) % 5
        aristas.add((0, 2 + i))
        aristas.add((1, 7 + i))
        aristas.add((2 + i, 2 + siguiente))
        aristas.add((7 + i, 7 + siguiente))
        aristas.add((2 + i, 7 + i))
        aristas.add((2 + i, 7 + anterior))
    return 12, sorted(aristas)


def auditar_rigidez(n, aristas, puntos):
    """Rango, grados de libertad y autotensiones de un marco de barras."""
    R = matriz_rigidez(n, aristas, puntos)
    rango = _rango(R)
    cuerpo_libre = 3 * n - _GRADOS_CUERPO
    dof_flex = cuerpo_libre - rango
    autotension = len(aristas) - rango
    base = _base_nucleo(_transpuesta(R))
    testigo = None
    if base:
        testigo = _entero_primitivo(base[0])
    return {
        "vertices": n,
        "aristas": len(aristas),
        "filas_rigidez": len(R),
        "columnas_rigidez": 3 * n,
        "rango": rango,
        "cuerpo_libre": cuerpo_libre,
        "dof_flex": dof_flex,
        "autotension": autotension,
        "isostatico": (
            len(aristas) == cuerpo_libre and rango == cuerpo_libre),
        "base_autotension_ok": len(base) == autotension,
        "testigo_autotension": testigo,
        "se_cumple": (
            rango <= min(len(R), 3 * n)
            and dof_flex >= 0
            and autotension >= 0
            and len(base) == autotension
            and (testigo is None or any(valor != 0 for valor in testigo))),
    }


def _vigas_de_testigo(nombre):
    """``(n, aristas)`` de los marcos declarados en la ley de rigidez."""
    if nombre == "esfera_2":
        n, caras, _ = testigos()["esfera_2"]
        return n, aristas_de_caras(n, caras)
    if nombre == "toro_7":
        n, caras, _ = testigos()["toro_7"]
        return n, aristas_de_caras(n, caras)
    if nombre == "octaedro":
        return octaedro()
    if nombre == "icosaedro":
        return icosaedro()
    raise KeyError(nombre)


def ley_rigidez(rigidez=None, ciclos=None):
    """``H_UNI_61``: rigidez infinitesimal exacta y autotensiones."""
    if rigidez is None:
        rigidez = {}
        for nombre in sorted(_RIGIDEZ):
            n, aristas = _vigas_de_testigo(nombre)
            rigidez[nombre] = auditar_rigidez(
                n, aristas, puntos_momento(n))
    if ciclos is None:
        ciclos = {}
        for n in range(4, 9):
            aristas = [(i, (i + 1) % n) for i in range(n)]
            ciclos[str(n)] = auditar_rigidez(
                n, sorted(aristas), puntos_momento(n))
    resumen = {}
    for nombre in sorted(rigidez):
        datos = rigidez[nombre]
        esperado = _RIGIDEZ[nombre]
        actual = (datos["vertices"], datos["aristas"], datos["rango"],
                  datos["dof_flex"], datos["autotension"])
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "aristas": datos["aristas"],
            "filas_rigidez": datos["filas_rigidez"],
            "columnas_rigidez": datos["columnas_rigidez"],
            "rango": datos["rango"],
            "cuerpo_libre": datos["cuerpo_libre"],
            "dof_flex": datos["dof_flex"],
            "autotension": datos["autotension"],
            "isostatico": datos["isostatico"],
            "testigo_autotension": datos["testigo_autotension"],
            "esperado_ok": actual == esperado,
            "se_cumple": datos["se_cumple"] and actual == esperado,
        }
    resumen_ciclos = {}
    ciclos_ok = True
    for n in range(4, 9):
        datos = ciclos[str(n)]
        esp = (n, n, n, 2 * n - 6, 0)
        actual = (datos["vertices"], datos["aristas"], datos["rango"],
                  datos["dof_flex"], datos["autotension"])
        resumen_ciclos[str(n)] = {
            "vertices": datos["vertices"],
            "aristas": datos["aristas"],
            "rango": datos["rango"],
            "dof_flex": datos["dof_flex"],
            "autotension": datos["autotension"],
            "esperado_ok": actual == esp,
            "se_cumple": datos["se_cumple"] and actual == esp,
        }
        ciclos_ok = ciclos_ok and actual == esp
    esferas_ok = all(
        resumen[nombre]["isostatico"] is True
        for nombre in ("esfera_2", "octaedro", "icosaedro"))
    toro_ok = (
        resumen["toro_7"]["autotension"] >= 6
        and resumen["toro_7"]["autotension"]
        == resumen["toro_7"]["aristas"]
        - resumen["toro_7"]["cuerpo_libre"])
    return {
        "nombre": "H_UNI_61",
        "ley": (
            "Rigidez infinitesimal exacta sobre Q: con la realizacion "
            "generica t -> (t,t^2,t^3) se construye la matriz de rigidez "
            "R(p) de tamano |E| x 3|V|; dof_flex = (3V-6) - rk R y "
            "autotension = |E| - rk R.  Las tres esferas trianguladas "
            "dDelta^3, octaedro e icosaedro son isostaticas (rk R = 3V-6, "
            "dof_flex = 0, autotension = 0), como predice "
            "Cauchy-Dehn-Gluck; el toro de 7 vertices tiene autotension "
            "= |E| - (3V-6) = 6 > 0; y los ciclos C_n tienen "
            "dof_flex = 2n - 6 > 0 y autotension = 0."
        ),
        "marcos": resumen,
        "ciclos": resumen_ciclos,
        "esferas_isostaticas_ok": esferas_ok,
        "toro_autotension_ok": toro_ok,
        "ciclos_ok": ciclos_ok,
        "se_cumple": (
            all(datos["se_cumple"] for datos in resumen.values())
            and all(datos["se_cumple"] for datos in resumen_ciclos.values())
            and esferas_ok and toro_ok and ciclos_ok),
    }


# ---------------------------------------------------------------------------
# H_UNI_62: cierre aditivo
# ---------------------------------------------------------------------------

def ley_cierre_betti_calor(secciones, leyes_previas):
    """``H_UNI_62``: bloque aditivo, exacto y con testigos coherentes."""
    conjuntos_ok = (
        set(secciones["betti"]) == set(testigos_hodge())
        and set(secciones["calor"]) == set(testigos_hodge())
        and set(secciones["ollivier"]) == set(testigos_hodge())
        and set(secciones["rigidez"]) == set(_RIGIDEZ)
        and set(secciones["ciclos"]) == {str(n) for n in range(4, 9)})
    leyes_ok = all(
        leyes_previas[nombre]["se_cumple"]
        for nombre in ("H_UNI_58", "H_UNI_59", "H_UNI_60", "H_UNI_61"))
    sin_float = not contiene_float(secciones)
    sin_rutas = not contiene_ruta_absoluta(secciones)
    return {
        "nombre": "H_UNI_62",
        "ley": (
            "Cierre aditivo: el bloque betti_graduados_calor_ollivier_y_"
            "rigidez solo anade claves al recibo; Betti, calor y Ollivier "
            "cubren los cinco testigos propios mas Delta^3, la rigidez "
            "cubre tres esferas y el toro, los ciclos van de C_4 a C_8, no "
            "contiene float ni rutas absolutas y las leyes H_UNI_58 a "
            "H_UNI_61 se cumplen."
        ),
        "testigos_hodge": sorted(testigos_hodge()),
        "testigos_rigidez": sorted(_RIGIDEZ),
        "ciclos": sorted(str(n) for n in range(4, 9)),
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

def construir_betti_calor_ollivier_rigidez():
    """Bloque ``betti_graduados_calor_ollivier_y_rigidez``, determinista."""
    betti = {
        nombre: auditar_betti(n, facetas)
        for nombre, (n, _, facetas) in testigos_hodge().items()
    }
    calor = {
        nombre: auditar_calor(n, caras)
        for nombre, (n, caras, _) in testigos_hodge().items()
    }
    ollivier = {
        nombre: auditar_ollivier(n, caras)
        for nombre, (n, caras, _) in testigos_hodge().items()
    }
    rigidez = {}
    for nombre in sorted(_RIGIDEZ):
        n, aristas = _vigas_de_testigo(nombre)
        rigidez[nombre] = auditar_rigidez(n, aristas, puntos_momento(n))
    ciclos = {}
    for n in range(4, 9):
        aristas = [(i, (i + 1) % n) for i in range(n)]
        ciclos[str(n)] = auditar_rigidez(
            n, sorted(aristas), puntos_momento(n))

    leyes = {
        "H_UNI_58": ley_betti_graduados(betti),
        "H_UNI_59": ley_calor_mckean_singer(calor),
        "H_UNI_60": ley_ollivier_ricci(ollivier),
        "H_UNI_61": ley_rigidez(rigidez, ciclos),
    }
    leyes["H_UNI_62"] = ley_cierre_betti_calor(
        {"betti": betti, "calor": calor, "ollivier": ollivier,
         "rigidez": rigidez, "ciclos": ciclos},
        leyes)
    nombres = ("H_UNI_58", "H_UNI_59", "H_UNI_60", "H_UNI_61",
               "H_UNI_62")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)

    return {
        "betti": leyes["H_UNI_58"],
        "calor": leyes["H_UNI_59"],
        "ollivier": leyes["H_UNI_60"],
        "rigidez": leyes["H_UNI_61"],
        "leyes": leyes,
        "todas": leyes["todas"],
        "limites": {
            "betti_cuerpos": (
                "los Betti se calculan por la formula de Hochster en Q, "
                "F_2 y F_3; no se construye la resolucion libre minimal, "
                "de modo que la tabla es un certificado de los numeros, no "
                "de los morfismos diferenciales."
            ),
            "calor_momentos": (
                "los momentos se limitan a m = 1,2,3 y se calculan sobre el "
                "Laplaciano no normalizado; la traza de Green usa "
                "(I + L_k) y no el seudoinverso en los grados con "
                "beta_k > 0, por lo que no se interpreta como "
                "regularizacion de la funcion de Green armonica."
            ),
            "ollivier_esqueleto": (
                "Ollivier-Ricci solo ve el 1-esqueleto: c3_join_c3 y rp2 "
                "comparten K_6 y por tanto la misma curvatura, de modo que "
                "el invariante es unidimensional y no distingue complejos "
                "con el mismo grafo."
            ),
            "lichnerowicz_alcance": (
                "la desigualdad de Lichnerowicz se certifica para "
                "L_0 - kappa D sobre 1^perp, es decir para "
                "lambda_1(L_0, D) >= kappa_min; no se afirma nada sobre "
                "los demas grados ni se compara con una cota de Bonnet-Myers."
            ),
            "rigidez_alcance": (
                "la rigidez se certifica sobre una realizacion racional "
                "generica en Q^3 (curva de momentos), no sobre toda "
                "realizacion: el enunciado es infinitesimal y de rango, no "
                "la rigidez global de Cauchy para poliedros convexos "
                "encajados."
            ),
        },
        "lectura": (
            "Los Betti bigraduados ensenan que la homologia de un complejo "
            "es un objeto graduado y que el cuerpo de coeficientes es parte "
            "del dato: RP^2 es Cohen-Macaulay sobre Q y F_3 y deja de serlo "
            "sobre F_2, donde aparece una clase de grado 6 con i = 4.  El "
            "calor convierte el Laplaciano en un invariante espectral: los "
            "momentos se reparten entre la parte que baja y la que sube, la "
            "suma alternada se cancela (McKean-Singer) y solo sobrevive la "
            "euleridad.  Ollivier-Ricci traduce la geometria metrica en un "
            "problema de transporte con precio exacto, y la desigualdad de "
            "Lichnerowicz ata esa curvatura al primer valor propio.  La "
            "rigidez cierra el circulo fisico: las tres esferas "
            "trianguladas son isostaticas, el toro paga su genero con seis "
            "autotensiones y los ciclos se doblan con 2n - 6 grados de "
            "libertad.  Algebra, espectro, metrico y mecanico dicen lo "
            "mismo sobre los mismos cinco testigos."
        ),
    }
