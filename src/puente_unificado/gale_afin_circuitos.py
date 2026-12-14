"""Capa afin, Gale y circuitos (``v0.27.0``, ``H_UNI_125``-``H_UNI_134``).

Bloque aditivo sobre el puente unificado.  El bloque ``v0.26.0`` fijo la
forma de Gale ``Omega = G M G^T``, el recuento de Veronese y el puente
con la rigidez.  Este bloque baja a la capa **afin** y añade la
**dualidad de pares**: el mismo objeto ``Psi`` visto como forma en
``Sym^2 W`` y como matriz ``Phi`` sobre los pares de vertices.

* ``H_UNI_125`` (factorizacion de Gale): ``Omega = G Psi G^T`` con ``G``
  base racional de ``ker(A^T)``; ``Psi`` es unica,
  ``Psi = (G^T G)^-1 G^T Omega G (G^T G)^-1``, y
  ``Omega >= 0 <=> Psi >= 0``, ``rango Omega = rango Psi``,
  ``inercia Omega = inercia Psi + (n-k, 0, 0)``.  Censos ``27`` y ``729``.
* ``H_UNI_126`` (rango uno): ``rango Omega = 1`` implica soporte clique
  y ``|supp| >= dim_afin(supp) + 2``.  El reciproco es **falso**: seis
  puntos genericos de ``R^3`` con ``Psi = [[2,1],[1,1]] > 0`` dan
  ``Omega >= 0`` de rango ``2`` y los ``15`` pares no nulos.
* ``H_UNI_127`` (circuitos): la cota correcta es
  ``|supp| = dim_afin(supp) + 2``, no ``d + 2``.  En el octaedro los
  circuitos son los tres cuadrados coplanares; el censo de soportes es
  ``{"4": 3, "6": 1}`` y no hay soportes de tamaño ``5``.
* ``H_UNI_128`` (invariancia diagonal): ``Omega' = D Omega D`` para el
  subgrupo de escalados diagonales de los vertices, ``D = diag(alpha_i)``;
  una proyectividad general anade ``G' = D G M`` y
  ``Psi' = M^-1 Psi M^-T``.  Solo en el caso afin (``c = 0``) se tiene
  ``M = I`` y ``Psi' = Psi`` exactamente.
* ``H_UNI_129`` (limite de Colin de Verdiere): ``Omega - eps 11^T`` no es
  matriz de CdV; la inercia pasa de ``(2,0,4)`` a ``(2,1,3)`` y, si el
  soporte no es completo, aparecen entradas ``-eps`` fuera de las aristas.
* ``H_UNI_130`` (cables): no hay tension superestable de solo cables en
  ``K6/R3``; el censo de ``Psi > 0`` da ``10`` matrices y ninguna con los
  ``15`` pares negativos.  La bisagra ``K6 - e`` separa las ``4``
  configuraciones en clases afines distintas (``6/6`` pares).
* ``H_UNI_131`` (dualidad de pares): ``s = M - rango Phi_Ebar`` y
  ``dof_Phi = |Ebar| - rango Phi_Ebar``, con ``s = E - rango R`` siempre;
  el defecto de ambiente es ``dof_R - dof_Phi = C(n-r,2) - C(n-d,2)``.
* ``H_UNI_132`` (diamante de Gale): cinco identidades exactas y el
  defecto ``delta = C(n-r,2) - C(n-d,2)``, con
  ``dof_Phi + rango R = N - delta`` y ``M + N = C(n,2) + delta``.
* ``H_UNI_133`` (invariancia proyectiva): las proyectividades
  invertibles conservan ``(s, dof, rangoPhi, rangoR)``; una matriz
  singular lo rompe y el contraejemplo ``K3,3`` queda certificado.
* ``H_UNI_134`` (pegado por simplex): ``s`` y ``dof_R`` son aditivos,
  el segundo con el termino ``C(d-k,2)`` (vertice ``k=0``, arista
  ``k=1``); los casos degenerados exigen el defecto de ``H_UNI_131``.

Todo se calcula con ``int`` y ``Fraction``; sin ``float``, red, reloj ni
rutas absolutas dentro del bloque construido.
"""

import copy
import itertools
from fractions import Fraction

from .exacto import (combinar, contiene_float, contiene_ruta_absoluta,
                     rref_fracciones)

_CERO = Fraction(0)
_UNO = Fraction(1)
_CACHE = {}


# ---------------------------------------------------------------------------
# Algebra exacta sobre Q
# ---------------------------------------------------------------------------

def _traspuesta(matriz):
    return [list(fila) for fila in zip(*matriz)]


def _producto(a, b):
    if not a or not b:
        return []
    columnas = _traspuesta(b)
    return [[sum((x * y for x, y in zip(fila, columna)), _CERO)
             for columna in columnas] for fila in a]


def _rango(filas):
    if not filas:
        return 0
    return rref_fracciones(filas)[2]


def _nucleo(filas, n_columnas):
    matriz, pivotes, _ = rref_fracciones(filas)
    base = []
    for libre in range(n_columnas):
        if libre in pivotes:
            continue
        vector = [_CERO] * n_columnas
        vector[libre] = _UNO
        for fila, columna in enumerate(pivotes):
            vector[columna] = -matriz[fila][libre]
        base.append(vector)
    return base


def _inversa(matriz):
    n = len(matriz)
    aumentada = [[Fraction(matriz[i][j]) for j in range(n)]
                 + [Fraction(1) if i == j else Fraction(0) for j in range(n)]
                 for i in range(n)]
    reducida, pivotes, _ = rref_fracciones(aumentada)
    if pivotes[:n] != list(range(n)):
        raise ValueError("matriz singular")
    return [fila[n:] for fila in reducida]


def _determinante(matriz):
    n = len(matriz)
    m = [[Fraction(x) for x in fila] for fila in matriz]
    det = _UNO
    for columna in range(n):
        pivote = None
        for i in range(columna, n):
            if m[i][columna] != 0:
                pivote = i
                break
        if pivote is None:
            return _CERO
        if pivote != columna:
            m[columna], m[pivote] = m[pivote], m[columna]
            det = -det
        det *= m[columna][columna]
        inverso = m[columna][columna]
        for i in range(columna + 1, n):
            if m[i][columna] != 0:
                factor = m[i][columna] / inverso
                m[i] = [x - factor * y for x, y in zip(m[i], m[columna])]
    return det


def _inercia(matriz):
    """``(positivos, negativos, ceros)`` por congruencias de Sylvester."""
    n = len(matriz)
    m = [[Fraction(matriz[i][j]) for j in range(n)] for i in range(n)]
    positivos = negativos = ceros = 0
    i = 0
    while i < n:
        pivote = None
        for r in range(i, n):
            if m[r][r] != 0:
                pivote = r
                break
        if pivote is None:
            pareja = None
            for r in range(i, n):
                for c in range(r + 1, n):
                    if m[r][c] != 0:
                        pareja = (r, c)
                        break
                if pareja:
                    break
            if pareja is None:
                ceros += n - i
                break
            r, c = pareja
            m[c] = [a + b for a, b in zip(m[c], m[r])]
            for k in range(n):
                m[k][c] = m[k][c] + m[k][r]
            pivote = c
        if pivote != i:
            m[i], m[pivote] = m[pivote], m[i]
            for k in range(n):
                m[k][i], m[k][pivote] = m[k][pivote], m[k][i]
        d = m[i][i]
        for r in range(i + 1, n):
            if m[r][i] != 0:
                f = m[r][i] / d
                m[r] = [a - f * b for a, b in zip(m[r], m[i])]
                for k in range(n):
                    m[k][r] = m[k][r] - f * m[k][i]
        if d > 0:
            positivos += 1
        else:
            negativos += 1
        i += 1
    return positivos, negativos, ceros


# ---------------------------------------------------------------------------
# Configuraciones del banco
# ---------------------------------------------------------------------------

def _octaedro(d):
    return [tuple(Fraction(1) if t == i else Fraction(0) for t in range(d))
            for i in range(d)] + \
           [tuple(Fraction(-1) if t == i else Fraction(0) for t in range(d))
            for i in range(d)]


def _cubo(d):
    return [tuple(Fraction(1 if (mascara >> t) & 1 else -1)
                  for t in range(d)) for mascara in range(1 << d)]


def _celda24():
    vistos = set()
    salida = []
    for a in range(4):
        for b in range(4):
            if a == b:
                continue
            for sa in (-1, 1):
                for sb in (-1, 1):
                    vector = [0, 0, 0, 0]
                    vector[a] = sa
                    vector[b] = sb
                    clave = tuple(vector)
                    if clave not in vistos:
                        vistos.add(clave)
                        salida.append(tuple(Fraction(x) for x in clave))
    return salida


def _rejilla():
    return [tuple(Fraction(x) for x in p)
            for p in ((0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (3, 2))]


def _aristas_por_distancia(puntos, cuadrado):
    salida = []
    for i in range(len(puntos)):
        for j in range(i + 1, len(puntos)):
            distancia = sum((puntos[i][t] - puntos[j][t]) ** 2
                            for t in range(len(puntos[i])))
            if distancia == cuadrado:
                salida.append((i, j))
    return salida


def _aristas_hipercubo(firmas):
    salida = []
    for i in range(len(firmas)):
        for j in range(i + 1, len(firmas)):
            if sum(1 for a, b in zip(firmas[i], firmas[j])
                   if a != b) == 1:
                salida.append((i, j))
    return salida


def _homogeneas(puntos):
    return [list(p) + [_UNO] for p in puntos]


def _gale(puntos):
    """``A`` homogenea, base canonica ``G`` de ``ker(A^T)`` y rango afin."""
    n = len(puntos)
    d = len(puntos[0])
    a = _homogeneas(puntos)
    base = _nucleo(_traspuesta(a), n)
    g = [[base[j][i] for j in range(len(base))] for i in range(n)]
    return a, g, len(base), _rango(a) - 1


def _omega(g, psi):
    return _producto(_producto(g, psi), _traspuesta(g))


def _psi(g, omega):
    gt = _traspuesta(g)
    gt_g = _producto(gt, g)
    inversa = _inversa(gt_g)
    return _producto(_producto(_producto(_producto(inversa, gt), omega), g),
                     inversa)


def _aplicar(puntos, matriz):
    """Imagen homogenea; ``None`` si algun punto cae en el infinito."""
    salida = []
    for punto in puntos:
        p = list(punto) + [_UNO]
        q = [sum((Fraction(matriz[i][j]) * p[j] for j in range(len(p))),
                 _CERO) for i in range(len(p))]
        if q[-1] == 0:
            return None
        salida.append(tuple(x / q[-1] for x in q[:-1]))
    return salida


def _proyectiva(puntos, matriz):
    """Imagen por una proyectividad **invertible** (``det != 0``)."""
    if _determinante(matriz) == 0:
        return None
    return _aplicar(puntos, matriz)


# Matrices proyectivas deterministas (det != 0).  La ultima fila lleva una
# traslacion grande para que ningun punto del banco caiga en el infinito.
_TRANSFORMADAS = {
    2: (
        ((1, 0, 1), (0, 1, 2), (1, 1, 10)),
        ((2, -1, 1), (1, 1, 0), (1, 2, 12)),
        ((1, 2, 0), (0, 1, 1), (2, -1, 15)),
    ),
    3: (
        ((1, 2, 0, 1), (0, 1, 0, 2), (1, 1, 1, 0), (1, 1, 1, 20)),
        ((2, -1, 1, 0), (1, 1, 0, 1), (0, 1, 1, 0), (1, 2, 1, 25)),
        ((0, 1, 0, 1), (2, 0, -1, 0), (1, 2, 1, 1), (1, 0, 1, 30)),
    ),
}

# Certificado singular: colapsa K3,3 a la recta y = 1 sin identificar puntos.
_SINGULAR_K33 = ((2, -1, 0), (0, 0, 1), (0, 0, 1))


# ---------------------------------------------------------------------------
# Datos de un marco: las dos vias (Phi y R)
# ---------------------------------------------------------------------------

def _clave(puntos, aristas, dim):
    return (tuple(tuple(Fraction(x) for x in p) for p in puntos),
            tuple(sorted(set((min(i, j), max(i, j)) for i, j in aristas))),
            dim)


def _datos(puntos, aristas, dim):
    """``s``, ``dof``, ``M``, ``|Ebar|`` y rangos por ``Phi`` y por ``R``."""
    clave = _clave(puntos, aristas, dim)
    if clave in _CACHE:
        return copy.deepcopy(_CACHE[clave])
    n = len(puntos)
    a = _homogeneas(puntos)
    todos = [(i, j) for i in range(n) for j in range(i + 1, n)]
    e = sorted(set((min(i, j), max(i, j)) for i, j in aristas))
    conjunto = set(e)
    ebar = [par for par in todos if par not in conjunto]

    base = _nucleo(_traspuesta(a), n)
    k = len(base)
    g = [[base[j][i] for j in range(k)] for i in range(n)]
    pares = [(x, y) for x in range(k) for y in range(x, k)]
    indice = {par: pos for pos, par in enumerate(pares)}
    m = len(pares)

    filas = []
    for (i, j) in ebar:
        fila = [_CERO] * m
        for (x, y) in pares:
            if x == y:
                fila[indice[(x, y)]] = g[i][x] * g[j][x]
            else:
                fila[indice[(x, y)]] = (g[i][x] * g[j][y]
                                        + g[i][y] * g[j][x])
        filas.append(fila)
    rango_phi = _rango(filas)

    rigidez = []
    for (i, j) in e:
        fila = [_CERO] * (dim * n)
        for t in range(dim):
            fila[dim * i + t] = puntos[i][t] - puntos[j][t]
            fila[dim * j + t] = puntos[j][t] - puntos[i][t]
        rigidez.append(fila)
    rango_r = _rango(rigidez)

    big_n = dim * n - dim * (dim + 1) // 2
    r_afin = _rango(a) - 1
    return {
        "n": n, "d": dim, "E": len(e), "Ebar": len(ebar), "k": k, "M": m,
        "rankPhi": rango_phi, "rankR": rango_r,
        "s": m - rango_phi, "dof": len(ebar) - rango_phi, "N": big_n,
        "dof_R": big_n - rango_r, "r": r_afin,
    }


def _defecto(datos):
    return (combinar(datos["n"] - datos["r"], 2)
            - combinar(datos["n"] - datos["d"], 2))


# ---------------------------------------------------------------------------
# Banco de configuraciones
# ---------------------------------------------------------------------------

def _casos_duales():
    o3 = _octaedro(3)
    ae3 = _aristas_por_distancia(o3, 2)
    c3 = _cubo(3)
    c4 = _cubo(4)
    x4 = _octaedro(4)
    k24 = _celda24()
    s5 = [tuple(Fraction(1) if t == i else Fraction(0) for t in range(4))
          for i in range(4)] + [tuple(Fraction(0) for _ in range(4))]
    k4 = [tuple(Fraction(x) for x in p)
          for p in ((0, 0), (1, 0), (0, 1), (1, 1))]
    t4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    k5 = [tuple(Fraction(x) for x in p)
          for p in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 3))]
    t5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    rejilla = [tuple(Fraction(x) for x in p)
               for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0),
                         (0, 0, 1), (1, 0, 1), (0, 1, 1), (1, 1, 1),
                         (2, 3, 5))]
    todos9 = [(i, j) for i in range(9) for j in range(i + 1, 9)]
    return (
        ("octaedro", o3, ae3, 3),
        ("octaedro_menos_arista", o3,
         [arista for arista in ae3 if arista != (0, 2)], 3),
        ("octaedro_menos_arista_mas_cuerda", o3,
         [arista for arista in ae3 if arista != (0, 2)] + [(0, 3)], 3),
        ("cubo", c3, _aristas_hipercubo(c3), 3),
        ("tesseract", c4, _aristas_hipercubo(c4), 4),
        ("celda16", x4, _aristas_por_distancia(x4, 2), 4),
        ("celda24", k24, _aristas_por_distancia(k24, 2), 4),
        ("simplex4", s5, t5, 4),
        ("k4_plano", k4, t4, 2),
        ("k4_menos_arista", k4, t4[:-1], 2),
        ("k5_plano", k5, t5, 2),
        ("k5_menos_arista", k5, t5[:-1], 2),
        ("rejilla3x3", rejilla, todos9, 3),
        ("k5_mas_pendiente", k5 + [tuple(Fraction(x) for x in (3, 1))],
         t5 + [(0, 5)], 2),
    )


def _casos_defecto():
    o3 = _octaedro(3)
    c3 = _cubo(3)
    c4 = _cubo(4)
    x4 = _octaedro(4)
    k24 = _celda24()
    k4 = [tuple(Fraction(x) for x in p)
          for p in ((0, 0), (1, 0), (0, 1), (1, 1))]
    t4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    k5 = [tuple(Fraction(x) for x in p)
          for p in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 3))]
    t5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    col5 = [tuple(Fraction(t) for t in (x, 0, 0)) for x in (1, 2, 3, 4, 5)]
    col4 = [tuple(Fraction(t) for t in (x, 0, 0)) for x in (1, 2, 3, 4)]
    col3 = [tuple(Fraction(t) for t in (x, 0, 0)) for x in (1, 2, 3)]
    t3 = [(i, j) for i in range(3) for j in range(i + 1, 3)]
    plano4 = [tuple(Fraction(x) for x in p)
              for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0))]
    plano8 = [tuple(Fraction(x) for x in p) for p in
              [(a, b, 0) for a in (0, 1) for b in (0, 1)]
              + [(a, b, 0) for a in (2, 3) for b in (0, 1)]]
    t8 = [(i, j) for i in range(8) for j in range(i + 1, 8)]
    hiper8 = [tuple(Fraction(x) for x in p) for p in
              [(a, b, c, 0) for a in (0, 1) for b in (0, 1)
               for c in (0, 1)]]
    t2 = [tuple(Fraction(x) for x in p) for p in ((0, 0), (1, 0), (0, 1))]
    et2 = [(0, 1), (0, 2), (1, 2)]
    t2deg = [tuple(Fraction(x) for x in p) for p in ((0, 0), (1, 1), (2, 2))]
    t2col = [tuple(Fraction(x) for x in p) for p in ((0, 0), (0, 1), (0, 2))]
    pg, eg = _pegar(t2, et2, t2deg, et2)
    pg2, eg2 = _pegar(t2col, et2, t2deg, et2)
    t3d = [tuple(Fraction(1) if i == j else Fraction(0) for j in range(3))
           for i in range(4)]
    e3 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    t3pl = [tuple(Fraction(x) for x in p)
            for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0))]
    pg3, eg3 = _pegar(t3d, e3, t3pl, e3)
    k4p = [tuple(Fraction(x) for x in p)
           for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0))]
    k4p2 = [tuple(Fraction(x) for x in p)
            for p in ((0, 0, 0), (2, 0, 0), (0, 2, 0), (2, 2, 0))]
    pg4, eg4 = _pegar(k4p, e3, k4p2, e3)
    return (
        ("octaedro_r3", o3, _aristas_por_distancia(o3, 2), 3),
        ("cubo_r3", c3, _aristas_hipercubo(c3), 3),
        ("tesseract_r4", c4, _aristas_hipercubo(c4), 4),
        ("celda16_r4", x4, _aristas_por_distancia(x4, 2), 4),
        ("celda24_r4", k24, _aristas_por_distancia(k24, 2), 4),
        ("k4_plano_r2", k4, t4, 2),
        ("k5_plano_r2", k5, t5, 2),
        ("colineales5_r3", col5, t5, 3),
        ("colineales4_r3", col4, t4, 3),
        ("colineales3_r3", col3, t3, 3),
        ("coplanares4_r3", plano4, t4, 3),
        ("coplanares8_r3", plano8, t8, 3),
        ("hiperplano8_r4", hiper8, t8, 4),
        ("triangulo_mas_colineal", pg, eg, 2),
        ("dos_triangulos_colineales", pg2, eg2, 2),
        ("tetra_mas_tetra_plano", pg3, eg3, 3),
        ("k4plano_mas_k4plano", pg4, eg4, 3),
    )


def _casos_pegado():
    t3 = [tuple(Fraction(1) if i == j else Fraction(0) for j in range(3))
          for i in range(4)]
    e3 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    k4 = [tuple(Fraction(x) for x in p)
          for p in ((0, 0), (1, 0), (0, 1), (1, 1))]
    t4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    c3 = _cubo(3)
    c4 = _cubo(4)
    x4 = _octaedro(4)
    t2 = [tuple(Fraction(x) for x in p) for p in ((0, 0), (1, 0), (0, 1))]
    et2 = [(0, 1), (0, 2), (1, 2)]
    t2deg = [tuple(Fraction(x) for x in p) for p in ((0, 0), (1, 1), (2, 2))]
    t2col = [tuple(Fraction(x) for x in p) for p in ((0, 0), (0, 1), (0, 2))]
    t3pl = [tuple(Fraction(x) for x in p)
            for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0))]
    k4p = [tuple(Fraction(x) for x in p)
           for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0))]
    k4p2 = [tuple(Fraction(x) for x in p)
            for p in ((0, 0, 0), (2, 0, 0), (0, 2, 0), (2, 2, 0))]
    return (
        ("tetra_tetra", t3, e3, t3, e3, 3),
        ("k4_k4_plano", k4, t4, k4, t4, 2),
        ("cubo_cubo", c3, _aristas_hipercubo(c3), c3,
         _aristas_hipercubo(c3), 3),
        ("tesseract_celda16", c4, _aristas_hipercubo(c4), x4,
         _aristas_por_distancia(x4, 2), 4),
        ("triangulo_colineal", t2, et2, t2deg, et2, 2),
        ("dos_colineales", t2col, et2, t2deg, et2, 2),
        ("tetra_tetra_plano", t3, e3, t3pl, e3, 3),
        ("k4plano_k4plano", k4p, e3, k4p2, e3, 3),
        ("dos_tetraedros_arista", None, None, None, None, 3),
    )


def _pegar(pa, ea, pb, eb, ia=0, ib=0):
    delta = [pa[ia][t] - pb[ib][t] for t in range(len(pa[ia]))]
    puntos = list(pa) + [tuple(pb[j][t] + delta[t]
                              for t in range(len(delta)))
                         for j in range(len(pb)) if j != ib]
    indice = {}
    contador = len(pa)
    for j in range(len(pb)):
        if j == ib:
            indice[j] = ia
        else:
            indice[j] = contador
            contador += 1
    aristas = list(ea) + [(indice[i], indice[j]) for i, j in eb]
    return puntos, sorted(set((min(i, j), max(i, j))
                              for i, j in aristas if i != j))


# ---------------------------------------------------------------------------
# H_UNI_125: factorizacion de Gale
# ---------------------------------------------------------------------------

def forma_gale():
    """Censo de ``Psi`` en ``{-1,0,1}``: unicidad, rango, inercia y psd."""
    casos = {}
    ok = True
    for nombre, puntos in (("octaedro_r3", _octaedro(3)),
                           ("rejilla_r2", _rejilla())):
        n = len(puntos)
        _, g, k, d = _gale(puntos)
        pares = [(x, y) for x in range(k) for y in range(x, k)]
        censo = 0
        inercia_ok = psd_ok = rango_ok = unicidad_ok = anula_ok = 0
        for valores in itertools.product((-1, 0, 1), repeat=len(pares)):
            psi = [[_CERO] * k for _ in range(k)]
            for (x, y), valor in zip(pares, valores):
                psi[x][y] = Fraction(valor)
                psi[y][x] = Fraction(valor)
            omega = _omega(g, psi)
            censo += 1
            inercia_ok += int((_inercia(omega)
                               == (_inercia(psi)[0], _inercia(psi)[1],
                                   _inercia(psi)[2] + (n - k))))
            psd_ok += int((_inercia(psi)[0] == 0) == (_inercia(omega)[0] == 0))
            rango_ok += int((_inercia(psi)[0] + _inercia(psi)[1])
                            == (_inercia(omega)[0] + _inercia(omega)[1]))
            unicidad_ok += int(_psi(g, omega) == psi)
            anula_ok += int(all(x == 0 for fila in _producto(omega, _homogeneas(puntos))
                                for x in fila))
        bien = (inercia_ok == psd_ok == rango_ok == unicidad_ok
                == anula_ok == censo)
        ok = ok and bien
        casos[nombre] = {
            "n": n, "d": d, "k": k, "censo": censo,
            "inercia": inercia_ok, "psd": psd_ok, "rango": rango_ok,
            "unicidad": unicidad_ok, "anula_coordenadas": anula_ok,
            "se_cumple": bool(bien),
        }
    return {
        "configuraciones": casos,
        "censo_total": sum(c["censo"] for c in casos.values()),
        "se_cumple": bool(ok),
        "enunciado": (
            "Con k = n-d-1, todo Omega = G Psi G^T es tension; Psi es unica "
            "por (G^T G)^-1 G^T Omega G (G^T G)^-1; Omega >= 0 sii Psi >= 0; "
            "rango Omega = rango Psi e inercia Omega = inercia Psi + "
            "(n-k, 0, 0). Censos 27 y 729."),
    }


# ---------------------------------------------------------------------------
# H_UNI_126 / H_UNI_127: rango uno y circuitos
# ---------------------------------------------------------------------------

def rango_uno():
    """Rango uno implica soporte clique; el reciproco es falso."""
    puntos = _octaedro(3)
    n = len(puntos)
    _, g, k, _ = _gale(puntos)
    casos = []
    ok = True
    for direccion in ((1, 0), (1, 1), (2, -1), (0, 1)):
        psi = [[Fraction(direccion[x] * direccion[y])
                for y in range(k)] for x in range(k)]
        omega = _omega(g, psi)
        vector = [sum((g[i][j] * Fraction(direccion[j])
                       for j in range(k)), _CERO) for i in range(n)]
        factoriza = all(omega[i][j] == vector[i] * vector[j]
                        for i in range(n) for j in range(n))
        soporte = [i for i in range(n) if vector[i] != 0]
        dim_afin = _rango([list(puntos[i]) + [_UNO]
                           for i in soporte]) - 1
        dentro = all(omega[i][j] != 0 for i in soporte
                     for j in soporte if i < j)
        fuera = all(omega[i][j] == 0 for i in range(n)
                    for j in range(i + 1, n)
                    if (i in soporte) != (j in soporte))
        bien = (factoriza and dentro and fuera
                and len(soporte) >= dim_afin + 2)
        ok = ok and bien
        casos.append({
            "direccion": [int(x) for x in direccion],
            "soporte": soporte, "tamano": len(soporte),
            "dim_afin": dim_afin, "cota": dim_afin + 2,
            "factoriza": bool(factoriza), "clique": bool(dentro),
            "cero_fuera": bool(fuera), "se_cumple": bool(bien),
        })

    # Reciproco falso: seis puntos genericos de R^3, Psi > 0 de rango 2.
    puntos6 = [tuple(Fraction(x) for x in p) for p in
               ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1),
                (2, 3, 5))]
    _, g6, k6, _ = _gale(puntos6)
    psi6 = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(1)]]
    omega6 = _omega(g6, psi6)
    pares_no_nulos = sum(1 for i in range(6) for j in range(i + 1, 6)
                         if omega6[i][j] != 0)
    reciproco = {
        "puntos": 6, "k": k6, "rango": _rango(omega6),
        "pares_no_nulos": pares_no_nulos, "pares_totales": combinar(6, 2),
        "psd": bool(_inercia(psi6)[0] == k6),
        "se_cumple": bool(pares_no_nulos == combinar(6, 2)
                          and _rango(omega6) >= 2
                          and _inercia(psi6)[0] == k6),
    }
    return {
        "direcciones": casos,
        "reciproco_falso": reciproco,
        "se_cumple": bool(ok and reciproco["se_cumple"]),
        "enunciado": (
            "rango Omega = 1 implica Omega = g g^T, soporte clique y "
            "|supp| >= dim_afin(supp) + 2. El reciproco es falso: seis "
            "puntos genericos de R^3 con Psi = [[2,1],[1,1]] > 0 dan Omega "
            "PSD de rango 2 con los 15 pares no nulos."),
    }


def circuitos():
    """Censo de soportes minimos del octaedro en ``R^3``."""
    puntos = _octaedro(3)
    n = len(puntos)
    _, g, k, _ = _gale(puntos)
    distintos = set()
    for a in range(-2, 3):
        for b in range(-2, 3):
            if a == 0 and b == 0:
                continue
            vector = [a * g[i][0] + b * g[i][1] for i in range(n)]
            distintos.add(tuple(i for i in range(n) if vector[i] != 0))
    censo = {}
    for soporte in distintos:
        censo[len(soporte)] = censo.get(len(soporte), 0) + 1
    detalles = []
    ok = True
    for soporte in sorted(distintos):
        dim_afin = _rango([list(puntos[i]) + [_UNO]
                           for i in soporte]) - 1
        minimo = len(soporte) == dim_afin + 2
        detalles.append({
            "soporte": list(soporte), "tamano": len(soporte),
            "dim_afin": dim_afin, "minimo": bool(minimo),
        })
        if minimo:
            ok = ok and len(soporte) == 4
    bien = bool(ok and 5 not in censo
                and censo.get(4) == 3 and censo.get(6) == 1
                and all(d["minimo"] == (d["tamano"] == 4)
                        for d in detalles))
    return {
        "censo": {str(tamano): total for tamano, total in sorted(censo.items())},
        "detalles": detalles,
        "sin_soporte_d_mas_2": 5 not in censo,
        "se_cumple": bien,
        "enunciado": (
            "La cota del soporte minimo es |supp| = dim_afin(supp) + 2, no "
            "d + 2. En el octaedro los circuitos son los tres cuadrados "
            "coplanares: censo {4: 3, 6: 1}, sin soportes de tamano 5."),
    }


# ---------------------------------------------------------------------------
# H_UNI_128: invariancia proyectiva de la forma
# ---------------------------------------------------------------------------

def invariancia():
    """Congruencia diagonal ``Omega' = D Omega D`` y ``Psi' = M^-1 Psi M^-T``."""
    puntos = _octaedro(3)
    n = len(puntos)
    _, g, k, _ = _gale(puntos)
    psi = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(3)]]
    omega = _omega(g, psi)
    casos = {}
    ok = True
    transformadas = (
        ("proyectiva", ((1, 1, 0, 1), (0, 1, 0, 0), (1, 0, 0, -1),
                        (1, 0, 1, 3))),
        ("afin", ((2, 0, 0, 1), (0, 2, 0, 0), (0, 0, 2, -1),
                  (0, 0, 0, 1))),
    )
    for etiqueta, matriz in transformadas:
        imagen = _aplicar(puntos, matriz)
        determinante = _determinante(matriz)
        if imagen is None:
            casos[etiqueta] = {"imagen": "infinito", "se_cumple": False}
            ok = False
            continue
        _, gq, kq, _ = _gale(imagen)
        alfa = []
        for punto in puntos:
            p = list(punto) + [_UNO]
            alfa.append(sum((Fraction(matriz[-1][j]) * p[j]
                             for j in range(len(p))), _CERO))
        d = [[Fraction(1) if i == j else Fraction(0) for j in range(n)]
             for i in range(n)]
        for i in range(n):
            d[i] = [x * alfa[i] for x in d[i]]
        h = _producto(d, g)
        cambio = _producto(_inversa(_producto(_traspuesta(h), h)),
                           _producto(_traspuesta(h), gq))
        identidad = all(cambio[i][j] == (Fraction(1) if i == j else Fraction(0))
                        for i in range(k) for j in range(k))
        psi_q = _producto(_producto(_inversa(cambio), psi),
                          _traspuesta(_inversa(cambio)))
        omega_q = _omega(gq, psi_q)
        omega_esperada = _producto(_producto(d, omega), d)
        bien = (kq == k and _producto(h, cambio) == gq
                and omega_q == omega_esperada
                and (not identidad or psi_q == psi))
        ok = ok and bien
        casos[etiqueta] = {
            "determinante": int(determinante),
            "k": kq, "cambio_identidad": bool(identidad),
            "omega_igual": bool(omega_q == omega_esperada),
            "psi_igual": bool(psi_q == psi),
            "se_cumple": bool(bien),
        }
    return {
        "casos": casos,
        "se_cumple": bool(ok),
        "enunciado": (
            "La congruencia Omega' = D Omega D es la accion del subgrupo de "
            "escalados diagonales de los vertices, D = diag(alpha_i); no es "
            "una invariancia de Omega bajo todo el grupo proyectivo. Una "
            "proyectividad general anade G' = D G M y Psi' = M^-1 Psi M^-T; "
            "solo en el caso afin (c = 0) es M = I y Psi' = Psi exactamente."),
    }


# ---------------------------------------------------------------------------
# H_UNI_129: limite del puente Colin de Verdiere
# ---------------------------------------------------------------------------

def limite_cdv():
    """``Omega - eps 11^T`` no es matriz de Colin de Verdiere."""
    puntos = _octaedro(3)
    n = len(puntos)
    _, g, _, _ = _gale(puntos)
    eps = Fraction(1, 100)
    casos = {}
    ok = True
    for nombre, psi in (
            ("psi_identidad", [[Fraction(1), Fraction(0)],
                               [Fraction(0), Fraction(1)]]),
            ("psi_2_1_1_1", [[Fraction(2), Fraction(1)],
                             [Fraction(1), Fraction(1)]])):
        omega = _omega(g, psi)
        perturbada = [[omega[i][j] - eps for j in range(n)]
                      for i in range(n)]
        antes = _inercia(omega)
        despues = _inercia(perturbada)
        nulos = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if omega[i][j] == 0]
        patron_roto = bool(nulos) and all(
            perturbada[i][j] == -eps for i, j in nulos)
        bien = (antes == (2, 0, 4) and despues == (2, 1, 3))
        ok = ok and bien
        casos[nombre] = {
            "inercia_antes": list(antes), "inercia_despues": list(despues),
            "pares_nulos": len(nulos), "patron_roto": patron_roto,
            "se_cumple": bool(bien),
        }
    return {
        "casos": casos,
        "eps": "1/100",
        "se_cumple": bool(ok),
        "enunciado": (
            "La perturbacion Omega - eps 11^T deja de ser PSD (inercia "
            "(2,0,4) -> (2,1,3)) y, si el soporte no es completo, rompe el "
            "patron de ceros con entradas -eps fuera de las aristas: no es "
            "matriz de Colin de Verdiere."),
    }


# ---------------------------------------------------------------------------
# H_UNI_130: cables, dimension y bisagra afin
# ---------------------------------------------------------------------------

def _rigidez(puntos, aristas, dim):
    n = len(puntos)
    filas = []
    for (i, j) in aristas:
        fila = [_CERO] * (dim * n)
        for t in range(dim):
            fila[dim * i + t] = puntos[i][t] - puntos[j][t]
            fila[dim * j + t] = puntos[j][t] - puntos[i][t]
        filas.append(fila)
    return filas


def _volumenes(puntos):
    determinantes = {}
    for subconjunto in itertools.combinations(range(len(puntos)), 4):
        matriz = [[puntos[i][t] for t in range(3)] + [_UNO]
                  for i in subconjunto]
        determinantes[subconjunto] = _determinante(matriz)
    return determinantes


def _invariante_afin(puntos):
    determinantes = _volumenes(puntos)
    referencia = None
    for subconjunto in sorted(determinantes):
        if determinantes[subconjunto] != 0:
            referencia = determinantes[subconjunto]
            break
    if referencia is None:
        return None
    return sorted((determinantes[subconjunto] / referencia
                   for subconjunto in sorted(determinantes)),
                  key=lambda x: (x.numerator, x.denominator))


def cables():
    """Censo de ``Psi > 0``, teorema de dimension y bisagra afin."""
    puntos = _octaedro(3)
    n = len(puntos)
    _, g, k, _ = _gale(puntos)
    pares = [(x, y) for x in range(k) for y in range(x, k)]
    definidas_positivas = 0
    todas_negativas = 0
    for valores in itertools.product(range(-2, 3), repeat=len(pares)):
        psi = [[_CERO] * k for _ in range(k)]
        for (x, y), valor in zip(pares, valores):
            psi[x][y] = Fraction(valor)
            psi[y][x] = Fraction(valor)
        if _inercia(psi)[0] != k:
            continue
        definidas_positivas += 1
        omega = _omega(g, psi)
        if all(omega[i][j] < 0 for i in range(n)
               for j in range(i + 1, n)):
            todas_negativas += 1

    # Certificado exacto del teorema de dimension en R^2: tres vectores
    # con productos internos dos a dos negativos dependen positivamente,
    # de modo que un cuarto vector tendria productos todos negativos y la
    # combinacion positiva daria 0 < 0.
    triple = ((1, 0), (-1, 2), (-1, -2))
    coeficientes = (2, 1, 1)
    productos = [sum(a * b for a, b in zip(triple[i], triple[j]))
                 for i in range(3) for j in range(i + 1, 3)]
    combinacion = [sum(coeficientes[i] * triple[i][t] for i in range(3))
                   for t in range(2)]
    dimension_ok = (all(p < 0 for p in productos)
                    and all(c > 0 for c in coeficientes)
                    and combinacion == [0, 0])

    # Bisagra: octaedro sin una arista; 4 configuraciones afines distintas.
    base = _octaedro(3)
    antipodales = {(0, 1), (2, 3), (4, 5)}
    aristas = [(i, j) for i in range(6) for j in range(i + 1, 6)
               if (i, j) not in antipodales and (i, j) != (0, 2)]
    bisagra = {}
    rangos_ok = True
    for etiqueta, epsilon in (("0", Fraction(0)), ("1/7", Fraction(1, 7)),
                              ("1/3", Fraction(1, 3)),
                              ("2/5", Fraction(2, 5))):
        configuracion = [list(p) for p in base]
        configuracion[0][0] = configuracion[0][0] + epsilon
        rango = _rango(_rigidez(configuracion, aristas, 3))
        dof = 3 * 6 - 6 - rango
        tension = len(aristas) - rango
        bisagra[etiqueta] = {
            "rango": rango, "dof": dof, "s": tension,
            "invariante": _invariante_afin(configuracion),
        }
        rangos_ok = rangos_ok and rango == 11 and dof == 1 and tension == 0
    etiquetas = sorted(bisagra)
    pares_separados = 0
    for i in range(len(etiquetas)):
        for j in range(i + 1, len(etiquetas)):
            if bisagra[etiquetas[i]]["invariante"] != \
                    bisagra[etiquetas[j]]["invariante"]:
                pares_separados += 1
    total_pares = combinar(len(etiquetas), 2)
    bisagra_ok = (rangos_ok and pares_separados == total_pares
                  and len(etiquetas) == 4)

    bien = bool(definidas_positivas == 10 and todas_negativas == 0
                and dimension_ok and bisagra_ok)
    return {
        "psi_definidas_positivas": definidas_positivas,
        "psi_todas_negativas": todas_negativas,
        "teorema_dimension": {
            "vectores_maximos_r2": 3,
            "triple": [list(v) for v in triple],
            "coeficientes": list(coeficientes),
            "productos": productos,
            "se_cumple": bool(dimension_ok),
        },
        "bisagra": bisagra,
        "clases_afines": len(etiquetas),
        "pares_separados": pares_separados,
        "pares_totales": total_pares,
        "se_cumple": bien,
        "enunciado": (
            "En K6/R3 el censo de Psi > 0 da 10 matrices y ninguna con los "
            "15 pares negativos: no hay tension superestable de solo cables. "
            "En R^2 tres vectores con productos dos a dos negativos ya "
            "dependen positivamente, luego no cabe un cuarto. La bisagra "
            "K6 - e conserva (rango, dof, s) pero separa 4 clases afines."),
    }


# ---------------------------------------------------------------------------
# H_UNI_131: dualidad de pares y defecto afin
# ---------------------------------------------------------------------------

def dualidad():
    """``s = M - rangoPhi``, ``dof = |Ebar| - rangoPhi`` y el defecto."""
    casos = {}
    ok = True
    for nombre, puntos, aristas, dim in _casos_duales():
        datos = _datos(puntos, aristas, dim)
        defecto = _defecto(datos)
        bien = (datos["s"] == datos["M"] - datos["rankPhi"]
                and datos["dof"] == datos["Ebar"] - datos["rankPhi"]
                and datos["s"] == datos["E"] - datos["rankR"]
                and datos["dof_R"] - datos["dof"] == defecto)
        ok = ok and bien
        casos[nombre] = {
            "s": datos["s"], "dof": datos["dof"],
            "rankPhi": datos["rankPhi"], "rankR": datos["rankR"],
            "M": datos["M"], "Ebar": datos["Ebar"],
            "rango_afin": datos["r"], "dof_R": datos["dof_R"],
            "defecto": defecto, "se_cumple": bool(bien),
        }
    defecto_casos = {}
    for nombre, puntos, aristas, dim in _casos_defecto():
        datos = _datos(puntos, aristas, dim)
        defecto = _defecto(datos)
        bien = (datos["s"] == datos["M"] - datos["rankPhi"]
                and datos["dof"] == datos["Ebar"] - datos["rankPhi"]
                and datos["s"] == datos["E"] - datos["rankR"]
                and datos["dof_R"] - datos["dof"] == defecto)
        ok = ok and bien
        defecto_casos[nombre] = {
            "n": datos["n"], "d": dim, "rango_afin": datos["r"],
            "dof_phi": datos["dof"], "dof_R": datos["dof_R"],
            "defecto": defecto, "se_cumple": bool(bien),
        }
    col5 = [tuple(Fraction(t) for t in (x, 0, 0)) for x in (1, 2, 3, 4, 5)]
    t5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    plano = _datos(col5, t5, 3)
    defecto_plano = _defecto(plano)
    plano_ok = (plano["s"] == 6 and plano["dof"] == 0
                and plano["dof_R"] == 5 and plano["r"] == 1
                and plano["dof_R"] - plano["dof"] == defecto_plano)
    ok = ok and plano_ok
    return {
        "casos": casos,
        "defecto_casos": defecto_casos,
        "colineales_r3": {
            "s": plano["s"], "dof_phi": plano["dof"],
            "dof_rigidez": plano["dof_R"], "rango_afin": plano["r"],
            "defecto": defecto_plano, "se_cumple": bool(plano_ok),
        },
        "se_cumple": bool(ok),
        "enunciado": (
            "Para los 14 casos de dualidad y los 17 del banco de defecto, "
            "s = M - rango Phi_Ebar y dof_Phi = |Ebar| - rango Phi_Ebar, con "
            "s = E - rango R siempre. El dof de Phi es el del marco en su "
            "propio espacio afin: el ambiente difiere exactamente en "
            "C(n-r,2) - C(n-d,2), nulo sii r = d."),
    }


# ---------------------------------------------------------------------------
# H_UNI_132: diamante de Gale
# ---------------------------------------------------------------------------

def diamante():
    """Las identidades del diamante y el defecto ``delta``."""
    casos = {}
    ok = True
    for nombre, puntos, aristas, dim in _casos_duales():
        datos = _datos(puntos, aristas, dim)
        defecto = _defecto(datos)
        bien = (datos["s"] + datos["rankPhi"] == datos["M"]
                and datos["dof"] + datos["rankPhi"] == datos["Ebar"]
                and datos["dof_R"] + datos["rankR"] == datos["N"]
                and datos["dof"] + datos["rankR"] == datos["N"] - defecto
                and datos["s"] + datos["rankR"] == datos["E"]
                and datos["rankR"] - datos["rankPhi"]
                == datos["E"] - datos["M"]
                and datos["E"] + datos["Ebar"] == combinar(datos["n"], 2)
                and datos["M"] + datos["N"]
                == combinar(datos["n"], 2) + defecto)
        ok = ok and bien
        casos[nombre] = {
            "E": datos["E"], "Ebar": datos["Ebar"], "M": datos["M"],
            "N": datos["N"], "rango_afin": datos["r"],
            "s": datos["s"], "rankPhi": datos["rankPhi"],
            "rankR": datos["rankR"], "defecto": defecto,
            "dof_phi": datos["dof"], "dof_R": datos["dof_R"],
            "se_cumple": bool(bien),
        }
    for nombre, pa, ea, pb, eb, dim in _casos_pegado():
        if pa is None:
            continue
        puntos, aristas = _pegar(pa, ea, pb, eb)
        datos = _datos(puntos, aristas, dim)
        defecto = _defecto(datos)
        bien = (datos["s"] + datos["rankPhi"] == datos["M"]
                and datos["dof"] + datos["rankPhi"] == datos["Ebar"]
                and datos["dof_R"] + datos["rankR"] == datos["N"]
                and datos["dof"] + datos["rankR"] == datos["N"] - defecto
                and datos["s"] + datos["rankR"] == datos["E"]
                and datos["M"] + datos["N"]
                == combinar(datos["n"], 2) + defecto)
        ok = ok and bien
        casos["pegado_" + nombre] = {
            "E": datos["E"], "Ebar": datos["Ebar"], "M": datos["M"],
            "N": datos["N"], "rango_afin": datos["r"],
            "s": datos["s"], "rankPhi": datos["rankPhi"],
            "rankR": datos["rankR"], "defecto": defecto,
            "dof_phi": datos["dof"], "dof_R": datos["dof_R"],
            "se_cumple": bool(bien),
        }
    return {
        "casos": casos,
        "total_casos": len(casos),
        "fallos": sum(1 for caso in casos.values()
                      if not caso["se_cumple"]),
        "se_cumple": bool(ok),
        "enunciado": (
            "s + rangoPhi = M, dof_Phi + rangoPhi = |Ebar|, "
            "dof_R + rangoR = N, s + rangoR = E y "
            "rangoR - rangoPhi = E - M. El defecto "
            "delta = C(n-r,2) - C(n-d,2) = dof_R - dof_Phi enlaza las dos "
            "vias: dof_Phi + rangoR = N - delta y "
            "M + N = C(n,2) + delta, que se reduce a "
            "M + N = E + |Ebar| = C(n,2) sii r = d."),
    }


# ---------------------------------------------------------------------------
# H_UNI_133: invariancia proyectiva de los conteos
# ---------------------------------------------------------------------------

def invar_proy():
    """``(s, dof, rangoPhi, rangoR)`` bajo proyectividades invertibles."""
    objetivos = (
        ("octaedro", _octaedro(3),
         _aristas_por_distancia(_octaedro(3), 2), 3),
        ("cubo", _cubo(3), _aristas_hipercubo(_cubo(3)), 3),
        ("k4_plano", [tuple(Fraction(x) for x in p)
                      for p in ((0, 0), (1, 0), (0, 1), (1, 1))],
         [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], 2),
        ("k33_plano", [tuple(Fraction(x) for x in p)
                       for p in ((0, 0), (1, 0), (2, 0),
                                 (0, 1), (1, 1), (2, 1))],
         [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5),
          (2, 3), (2, 4), (2, 5)], 2),
    )
    casos = {}
    ok = True
    for nombre, puntos, aristas, dim in objetivos:
        base = _datos(puntos, aristas, dim)
        transformadas = []
        for matriz in _TRANSFORMADAS[dim]:
            imagen = _proyectiva(puntos, matriz)
            if imagen is None:
                transformadas.append({"determinante": int(
                    _determinante(matriz)), "imagen": "infinito",
                    "se_cumple": False})
                ok = False
                continue
            datos = _datos(imagen, aristas, dim)
            bien = (datos["s"] == base["s"]
                    and datos["dof"] == base["dof"]
                    and datos["rankPhi"] == base["rankPhi"]
                    and datos["rankR"] == base["rankR"])
            ok = ok and bien
            transformadas.append({
                "determinante": int(_determinante(matriz)),
                "s": datos["s"], "dof": datos["dof"],
                "rankPhi": datos["rankPhi"], "rankR": datos["rankR"],
                "se_cumple": bool(bien),
            })
        casos[nombre] = {
            "base": {"s": base["s"], "dof": base["dof"],
                     "rankPhi": base["rankPhi"], "rankR": base["rankR"]},
            "transformadas": transformadas,
            "se_cumple": bool(all(t["se_cumple"] for t in transformadas)),
        }

    puntos = [tuple(Fraction(x) for x in p)
              for p in ((0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1))]
    aristas = [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5),
               (2, 3), (2, 4), (2, 5)]
    base = _datos(puntos, aristas, 2)
    imagen = _aplicar(puntos, _SINGULAR_K33)
    singular = {"determinante": int(_determinante(_SINGULAR_K33))}
    if imagen is None:
        singular["imagen"] = None
        singular["cambia"] = False
        singular["se_cumple"] = False
    else:
        datos = _datos(imagen, aristas, 2)
        singular["imagen"] = [list(p) for p in imagen]
        singular["s"] = datos["s"]
        singular["dof"] = datos["dof"]
        singular["rankPhi"] = datos["rankPhi"]
        singular["cambia"] = bool(datos["s"] != base["s"]
                                  or datos["dof"] != base["dof"]
                                  or datos["rankPhi"] != base["rankPhi"])
        singular["se_cumple"] = bool(singular["cambia"])
    ok = ok and singular["se_cumple"]
    return {
        "casos": casos,
        "singular_k33": singular,
        "se_cumple": bool(ok),
        "enunciado": (
            "Toda proyectividad invertible conserva (s, dof, rangoPhi, "
            "rangoR): las conicas por los puntos van a conicas por las "
            "imagenes. Con matriz singular el enunciado es falso: K3,3 "
            "colapsa sobre la recta y = 1 y cambia (s, dof, rangoPhi)."),
    }


# ---------------------------------------------------------------------------
# H_UNI_134: pegado por simplex (vertice k=0, arista k=1)
# ---------------------------------------------------------------------------

def pegado():
    """``s`` y ``dof_R`` aditivos al pegar dos marcos a lo largo de un k-simplex."""
    casos = {}
    ok = True
    for nombre, pa, ea, pb, eb, dim in _casos_pegado():
        if pa is None:
            a = [tuple(Fraction(x) for x in p)
                 for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))]
            b = [tuple(Fraction(x) for x in p)
                 for p in ((0, 0, 0), (1, 0, 0), (0, -1, 0), (0, 0, -1))]
            e3 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
            puntos = list(a) + b[2:]
            indice = {0: 0, 1: 1, 2: 4, 3: 5}
            aristas = sorted(set(e3) | set(
                (min(indice[i], indice[j]), max(indice[i], indice[j]))
                for i, j in e3))
            datos = _datos(puntos, aristas, 3)
            datos_a = _datos(a, e3, 3)
            datos_b = _datos(b, e3, 3)
            s_esperado = datos_a["s"] + datos_b["s"]
            dof_esperado = (datos_a["dof_R"] + datos_b["dof_R"]
                            + combinar(3 - 1, 2))
            bien = (datos["s"] == s_esperado
                    and datos["dof_R"] == dof_esperado)
            ok = ok and bien
            casos[nombre] = {
                "k": 1, "s": datos["s"], "s_esperado": s_esperado,
                "dof_R": datos["dof_R"], "dof_esperado": dof_esperado,
                "rango_afin": datos["r"], "se_cumple": bool(bien),
                "nota": "pegado por arista (k=1): dof_R suma C(d-1,2)=1",
            }
            continue
        datos_a = _datos(pa, ea, dim)
        datos_b = _datos(pb, eb, dim)
        puntos, aristas = _pegar(pa, ea, pb, eb)
        datos = _datos(puntos, aristas, dim)
        s_esperado = datos_a["s"] + datos_b["s"]
        dof_esperado = (datos_a["dof_R"] + datos_b["dof_R"]
                        + combinar(dim, 2))
        bien = (datos["s"] == s_esperado
                and datos["dof_R"] == dof_esperado)
        ok = ok and bien
        casos[nombre] = {
            "k": 0, "s": datos["s"], "s_esperado": s_esperado,
            "dof_R": datos["dof_R"], "dof_esperado": dof_esperado,
            "rango_afin": datos["r"], "se_cumple": bool(bien),
        }
    return {
        "casos": casos,
        "se_cumple": bool(ok),
        "enunciado": (
            "Pegando dos marcos a lo largo de un k-simplex: "
            "s(A v B) = s(A) + s(B) y dof_R(A v B) = dof_R(A) + dof_R(B) "
            "+ C(d-k,2).  El vertice es k=0 (C(d,2) rotaciones relativas) "
            "y la arista k=1 (C(d-1,2)=1).  La suma de tensiones es "
            "inyectiva; con dof_Phi hay que sumar el defecto de H_UNI_131 "
            "cuando alguna parte es plana."),
    }


# ---------------------------------------------------------------------------
# Construccion del bloque
# ---------------------------------------------------------------------------

def construir_gale_afin_circuitos():
    """Construye el bloque ``v0.27.0`` del recibo."""
    if "bloque" in _CACHE:
        return copy.deepcopy(_CACHE["bloque"])
    datos_forma = forma_gale()
    datos_rango_uno = rango_uno()
    datos_circuitos = circuitos()
    datos_invariancia = invariancia()
    datos_cdv = limite_cdv()
    datos_cables = cables()
    datos_dualidad = dualidad()
    datos_diamante = diamante()
    datos_invar_proy = invar_proy()
    datos_pegado = pegado()

    leyes = {
        "H_UNI_125": {
            "nombre": "H_UNI_125",
            "censo_total": datos_forma["censo_total"],
            "se_cumple": datos_forma["se_cumple"],
            "enunciado": datos_forma["enunciado"],
        },
        "H_UNI_126": {
            "nombre": "H_UNI_126",
            "reciproco_falso": datos_rango_uno["reciproco_falso"],
            "se_cumple": datos_rango_uno["se_cumple"],
            "enunciado": datos_rango_uno["enunciado"],
        },
        "H_UNI_127": {
            "nombre": "H_UNI_127",
            "censo": datos_circuitos["censo"],
            "se_cumple": datos_circuitos["se_cumple"],
            "enunciado": datos_circuitos["enunciado"],
        },
        "H_UNI_128": {
            "nombre": "H_UNI_128",
            "se_cumple": datos_invariancia["se_cumple"],
            "enunciado": datos_invariancia["enunciado"],
        },
        "H_UNI_129": {
            "nombre": "H_UNI_129",
            "se_cumple": datos_cdv["se_cumple"],
            "enunciado": datos_cdv["enunciado"],
        },
        "H_UNI_130": {
            "nombre": "H_UNI_130",
            "psi_definidas_positivas": datos_cables["psi_definidas_positivas"],
            "psi_todas_negativas": datos_cables["psi_todas_negativas"],
            "clases_afines": datos_cables["clases_afines"],
            "se_cumple": datos_cables["se_cumple"],
            "enunciado": datos_cables["enunciado"],
        },
        "H_UNI_131": {
            "nombre": "H_UNI_131",
            "casos": len(datos_dualidad["casos"]),
            "defecto_casos": len(datos_dualidad["defecto_casos"]),
            "se_cumple": datos_dualidad["se_cumple"],
            "enunciado": datos_dualidad["enunciado"],
        },
        "H_UNI_132": {
            "nombre": "H_UNI_132",
            "total_casos": datos_diamante["total_casos"],
            "fallos": datos_diamante["fallos"],
            "se_cumple": datos_diamante["se_cumple"],
            "enunciado": datos_diamante["enunciado"],
        },
        "H_UNI_133": {
            "nombre": "H_UNI_133",
            "casos": len(datos_invar_proy["casos"]),
            "singular_cambia": datos_invar_proy["singular_k33"].get(
                "cambia", False),
            "se_cumple": datos_invar_proy["se_cumple"],
            "enunciado": datos_invar_proy["enunciado"],
        },
        "H_UNI_134": {
            "nombre": "H_UNI_134",
            "casos": len(datos_pegado["casos"]),
            "se_cumple": datos_pegado["se_cumple"],
            "enunciado": datos_pegado["enunciado"],
        },
    }

    bloque = {
        "forma_gale": datos_forma,
        "rango_uno": datos_rango_uno,
        "circuitos": datos_circuitos,
        "invariancia": datos_invariancia,
        "limite_cdv": datos_cdv,
        "cables": datos_cables,
        "dualidad": datos_dualidad,
        "diamante": datos_diamante,
        "invar_proy": datos_invar_proy,
        "pegado": datos_pegado,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "censo_psi": datos_forma["censo_total"],
            "casos_dualidad": len(datos_dualidad["casos"]),
            "casos_diamante": datos_diamante["total_casos"],
            "casos_pegado": len(datos_pegado["casos"]),
            "transformadas": sum(len(c["transformadas"])
                                 for c in datos_invar_proy["casos"].values()),
            "leyes": len(leyes),
        },
    }
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    for ley in bloque["leyes"].values():
        ley["sin_float"] = sin_float
        ley["sin_rutas_absolutas"] = sin_rutas
    bloque["todas"] = bool(bloque["todas"] and sin_float and sin_rutas)
    _CACHE["bloque"] = bloque
    return copy.deepcopy(bloque)


__all__ = [
    "forma_gale",
    "rango_uno",
    "circuitos",
    "invariancia",
    "limite_cdv",
    "cables",
    "dualidad",
    "diamante",
    "invar_proy",
    "pegado",
    "construir_gale_afin_circuitos",
]
