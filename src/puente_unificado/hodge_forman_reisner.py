"""Eckmann-Hodge racional, curvatura de Forman-Ricci, Reisner y Eagon-Reiner.

Esta capa cierra el puente entre la **geometria diferencial discreta**, la
**topologia algebraica** y el **algebra conmutativa graduada** que ya
habitaban las capas anteriores.  Trabaja sobre los cinco testigos propios de
``v0.11.0`` y anade la bola solida ``Delta^3`` para los proyectores, la
curvatura y el shelling.  Todo es ``int`` / ``Fraction`` puro: cero
``float``, cero red, cero reloj.

1. **Proyectores ortogonales racionales de Eckmann-Hodge** (``H_UNI_53``).
   Con el Laplaciano entero ``L_k`` de ``H_UNI_47`` y las fronteras
   ``d_k``, el espacio ``Q^{f_k}`` se descompone ortogonalmente::

       Q^{f_k} = ker(L_k)  +  im(d_{k+1})  +  im(d_k^T),

   con ``Pi_harm``, ``Pi_exact`` y ``Pi_coexact`` construidos como
   ``P = B (B^T B)^{-1} B^T`` a partir de bases exactas de cada subespacio.
   Se certifica idempotencia, simetria, ortogonalidad mutua, particion de la
   unidad, ``Tr(Pi_harm) = beta_k`` y la **descomposicion pitagorica exacta**
   de la energia de una cocadena canonica ``omega``.  Para el representante
   armonico ``omega_harm = Pi_harm omega`` se certifica el **principio de
   Dirichlet**: ``omega - omega_harm`` es imagen exacta de ``L_k`` y por
   tanto ortogonal al nucleo, de donde ``omega_harm`` es el unico
   minimizador global de norma en su clase de cohomologia.

2. **Curvatura de Forman-Ricci y Bochner discreto** (``H_UNI_54``).  Para
   cada ``k``-simplice ``sigma`` se calcula la curvatura combinatoria
   entera

       Ric_F(sigma) = (k + 1) + #cofac_{k+1}(sigma)
                      - suma_{rho < sigma, dim rho = k-1}
                        (#cofac_k(rho) - 1 - #cofac_{k+1}(sigma)).

   En aristas se contrasta la identidad cerrada
   ``Ric_F(e) = 4 + 3 t(e) - deg(u) - deg(v)``.  Se certifica la ley de
   obstruccion de Bochner-Forman: si ``min Ric_F >= 1`` en ``Delta_k``
   (``k >= 1``) entonces ``beta_k(Q) = 0``; reciprocamente, todo ciclo
   armonico (``beta_k > 0``) obliga a ``min Ric_F <= 0``.  Se anaden las
   familias completas ``C_n`` (``min Ric_F = 0``, ``beta_1 = 1``) y los
   simplejos ``Delta^{n-1}`` (``min Ric_F = n > 0``, ``beta_1 = 0``) para
   ``3 <= n <= 8``.

3. **Criterio de Reisner y shellability** (``H_UNI_55``).  Se evalua el
   teorema de Reisner en ``Q``, ``F_2`` y ``F_3`` sobre todos los enlaces
   ``lk(F)``, incluido ``F = vacio``.  La triangulacion minimal de ``RP^2``
   (6 vertices, 15 aristas, 10 triangulos) es Cohen-Macaulay sobre ``Q`` y
   ``F_3`` pero no sobre ``F_2``, porque
   ``H~_1(RP^2; F_2) = F_2``.  Para los complejos puros que admiten un
   orden de *shelling* se construye una ordenacion explicita y se certifica
   que los tamanos de las caras de restriccion reproducen el ``h``-vector.

4. **Dualidad de Eagon-Reiner** (``H_UNI_56``).  Con los Betti bigraduados
   de Hochster (``H_UNI_37``) y el dual de Alexander (``H_UNI_17``) se
   certifica, sobre los tres cuerpos::

       Delta es Cohen-Macaulay sobre K
         <=>  I_{Delta^dual} tiene resolucion lineal sobre K,

   es decir ``reg(I_{Delta^dual}) = n - dim(Delta) - 1``.  ``RP^2``
   preserva la linealidad en ``Q`` y ``F_3`` y la rompe en ``F_2``, en
   sincronia exacta con la ruptura de Reisner.

5. **Cierre aditivo** (``H_UNI_57``): el bloque
   ``hodge_forman_reisner`` solo anade claves al recibo, sus secciones
   cubren los testigos declarados, no contiene ``float`` ni rutas absolutas
   y las cuatro leyes anteriores se cumplen.
"""

import math
from fractions import Fraction

from . import auslander_terai as at
from . import beh_hodge as bh
from . import hochster_morse as hm
from . import morse_reisner as mr
from . import torsion as ts
from .exacto import (
    contiene_float,
    contiene_ruta_absoluta,
    fstr,
    rref_fracciones,
)


_CAMPOS = (("Q", 0), ("F_2", 2), ("F_3", 3))
_ETIQUETAS = tuple(etiqueta for etiqueta, _ in _CAMPOS)


# ---------------------------------------------------------------------------
# Utilidades exactas de algebra lineal
# ---------------------------------------------------------------------------

def _bits(mascara):
    return bin(mascara).count("1")


def _identidad(n):
    return [[Fraction(1 if i == j else 0) for j in range(n)]
            for i in range(n)]


def _cero(n, m=None):
    m = n if m is None else m
    return [[Fraction(0) for _ in range(m)] for _ in range(n)]


def _transpuesta(A):
    if not A:
        return []
    return [list(fila) for fila in zip(*A)]


def _matmul(A, B):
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


def _suma(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))]
            for i in range(len(A))]


def _traza(A):
    return sum((A[i][i] for i in range(len(A))), Fraction(0))


def _producto_punto(u, v):
    return sum((a * b for a, b in zip(u, v)), Fraction(0))


def _norma2(v):
    return sum((x * x for x in v), Fraction(0))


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


def _columnas_independientes(A):
    """Columnas de ``A`` que forman una base de su espacio columna."""
    if not A:
        return []
    m = len(A)
    n = len(A[0]) if m else 0
    if n == 0:
        return []
    _, pivotes, _ = rref_fracciones(A)
    return [[Fraction(A[i][j]) for i in range(m)] for j in pivotes]


def _base_nucleo(A):
    """Base exacta de ``ker(A)`` a partir de la RREF."""
    if not A:
        return []
    n = len(A[0])
    R, pivotes, _ = rref_fracciones(A)
    libres = [j for j in range(n) if j not in pivotes]
    base = []
    for libre in libres:
        vector = [Fraction(0)] * n
        vector[libre] = Fraction(1)
        for fila, pivote in enumerate(pivotes):
            vector[pivote] = -R[fila][libre]
        base.append(vector)
    return base


def _proyector(m, base):
    """Proyector ortogonal sobre ``span(base)`` en ``Q^{m x m}``."""
    r = len(base)
    if r == 0:
        return _cero(m)
    gram = [
        [_producto_punto(base[a], base[b]) for b in range(r)]
        for a in range(r)
    ]
    gram_inversa = _inversa(gram)
    P = [[Fraction(0) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(m):
            total = Fraction(0)
            for a in range(r):
                if base[a][i] == 0:
                    continue
                for b in range(r):
                    total += base[a][i] * gram_inversa[a][b] * base[b][j]
            P[i][j] = total
    return P


def _preimagen(A, v):
    """Solucion exacta de ``A x = v``, o ``None`` si es incompatible."""
    if not A:
        if all(x == 0 for x in v):
            return []
        return None
    m = len(A)
    n = len(A[0])
    aumentada = [list(A[i]) + [v[i]] for i in range(m)]
    R, pivotes, _ = rref_fracciones(aumentada)
    if n in pivotes:
        return None
    x = [Fraction(0)] * n
    for fila, pivote in enumerate(pivotes):
        if pivote < n:
            x[pivote] = R[fila][n]
    return x


def _pertenece(A, v):
    """True si ``v`` esta en el espacio columna de ``A``."""
    return _preimagen(A, v) is not None


def _rank(A):
    if not A:
        return 0
    if not A[0]:
        return 0
    return rref_fracciones(A)[2]


def _matriz_frac_cadena(M):
    return [[fstr(valor) for valor in fila] for fila in M]


def _iguales(A, B):
    if len(A) != len(B):
        return False
    for fila_a, fila_b in zip(A, B):
        if len(fila_a) != len(fila_b):
            return False
        if any(a != b for a, b in zip(fila_a, fila_b)):
            return False
    return True


def _es_cero(A):
    return all(valor == 0 for fila in A for valor in fila)


def _producto_cero(A, B):
    if not A or not B:
        return True
    return _es_cero(_matmul(A, B))


# ---------------------------------------------------------------------------
# Testigos
# ---------------------------------------------------------------------------

def testigos():
    """Los cinco testigos propios: ``nombre -> (n, caras, facetas)``."""
    return hm.testigos()


def testigos_hodge():
    """Los cinco testigos propios mas la bola ``Delta^3``."""
    return at.testigos_colapso()


def _grafo_ciclo(n):
    """``C_n``: n vertices y n aristas del ciclo, como complejo de 1 dimension."""
    facetas = frozenset(
        (1 << i) | (1 << ((i + 1) % n)) for i in range(n))
    return n, hm._cerrar(facetas), facetas


def _simplex(n):
    """``Delta^{n-1}``: el simplejo completo sobre ``n`` vertices."""
    facetas = frozenset([(1 << n) - 1])
    return n, hm._cerrar(facetas), facetas


# ---------------------------------------------------------------------------
# H_UNI_53: proyectores de Eckmann-Hodge y principio de Dirichlet
# ---------------------------------------------------------------------------

def _auditar_proyectores_grado(n, caras, k):
    L = bh._laplaciano(n, caras, k)
    fk = len(L)
    if fk == 0:
        return {
            "grado": k,
            "filas": 0,
            "rango_L": 0,
            "beta": 0,
            "rango_exacto": 0,
            "rango_coexacto": 0,
            "traza_harm": "0/1",
            "traza_exacto": "0/1",
            "traza_coexacto": "0/1",
            "idempotencia_ok": True,
            "simetria_ok": True,
            "ortogonalidad_ok": True,
            "particion_ok": True,
            "traza_ok": True,
            "pertenencia_ok": True,
            "pitagoras_ok": True,
            "minimalidad_ok": True,
            "energia_total": "0/1",
            "energia_harm": "0/1",
            "energia_exacto": "0/1",
            "energia_coexacto": "0/1",
            "se_cumple": True,
        }

    superior = ts._matriz_frontera(n, caras, k + 1)[0]
    if not superior:
        superior = [[] for _ in range(fk)]
    if k >= 1:
        inferior = ts._matriz_frontera(n, caras, k)[0]
    else:
        inferior = []
    inferior_t = _transpuesta(inferior) if inferior else []

    base_harm = _base_nucleo(L)
    base_exacto = _columnas_independientes(superior)
    base_coexacto = _columnas_independientes(inferior_t)

    P_h = _proyector(fk, base_harm)
    P_e = _proyector(fk, base_exacto)
    P_c = _proyector(fk, base_coexacto)

    identidad = _identidad(fk)
    idempotencia = (
        _iguales(_matmul(P_h, P_h), P_h)
        and _iguales(_matmul(P_e, P_e), P_e)
        and _iguales(_matmul(P_c, P_c), P_c))
    simetria = (
        _iguales(_transpuesta(P_h), P_h)
        and _iguales(_transpuesta(P_e), P_e)
        and _iguales(_transpuesta(P_c), P_c))
    ortogonalidad = (
        _producto_cero(P_h, P_e)
        and _producto_cero(P_h, P_c)
        and _producto_cero(P_e, P_c))
    particion = _iguales(_suma(_suma(P_h, P_e), P_c), identidad)

    rango_L = _rank(L)
    beta = fk - rango_L
    rango_exacto = len(base_exacto)
    rango_coexacto = len(base_coexacto)
    traza_h = _traza(P_h)
    traza_e = _traza(P_e)
    traza_c = _traza(P_c)
    traza_ok = (
        traza_h == Fraction(beta)
        and traza_e == Fraction(rango_exacto)
        and traza_c == Fraction(rango_coexacto))

    # Cocadena canonica: la funcion constante 1 sobre las f_k caras.
    omega = [Fraction(1)] * fk
    omega_h = [sum(P_h[i][j] * omega[j] for j in range(fk))
               for i in range(fk)]
    omega_e = [sum(P_e[i][j] * omega[j] for j in range(fk))
               for i in range(fk)]
    omega_c = [sum(P_c[i][j] * omega[j] for j in range(fk))
               for i in range(fk)]

    reconstruccion = all(
        omega_h[i] + omega_e[i] + omega_c[i] == omega[i]
        for i in range(fk))
    L_omega_h = [sum(L[i][j] * omega_h[j] for j in range(fk))
                 for i in range(fk)]
    pertenencia = (
        reconstruccion
        and all(valor == 0 for valor in L_omega_h)
        and _pertenece(superior, omega_e)
        and (not inferior_t or _pertenece(inferior_t, omega_c)))

    energia_total = _norma2(omega)
    energia_h = _norma2(omega_h)
    energia_e = _norma2(omega_e)
    energia_c = _norma2(omega_c)
    pitagoras = (
        energia_h + energia_e + energia_c == energia_total)

    residuo = [omega[i] - omega_h[i] for i in range(fk)]
    preimagen = _preimagen(L, residuo)
    ortogonal_nucleo = all(
        _producto_punto(residuo, eta) == 0 for eta in base_harm)
    # Principio de Dirichlet: omega - omega_h esta en im(L) y es ortogonal a
    # ker(L).  Por tanto omega_h es el unico minimizador de norma en su
    # clase de cohomologia y ||omega||^2 = ||omega_h||^2 + ||residuo||^2.
    minimalidad = (
        preimagen is not None
        and ortogonal_nucleo
        and _norma2(omega)
        == _norma2(omega_h) + _norma2(residuo))

    return {
        "grado": k,
        "filas": fk,
        "rango_L": rango_L,
        "beta": beta,
        "rango_exacto": rango_exacto,
        "rango_coexacto": rango_coexacto,
        "traza_harm": fstr(traza_h),
        "traza_exacto": fstr(traza_e),
        "traza_coexacto": fstr(traza_c),
        "idempotencia_ok": idempotencia,
        "simetria_ok": simetria,
        "ortogonalidad_ok": ortogonalidad,
        "particion_ok": particion,
        "traza_ok": traza_ok,
        "pertenencia_ok": pertenencia,
        "pitagoras_ok": pitagoras,
        "minimalidad_ok": minimalidad,
        "energia_total": fstr(energia_total),
        "energia_harm": fstr(energia_h),
        "energia_exacto": fstr(energia_e),
        "energia_coexacto": fstr(energia_c),
        "se_cumple": (
            idempotencia and simetria and ortogonalidad and particion
            and traza_ok and pertenencia and pitagoras and minimalidad),
    }


def auditar_proyectores_hodge(caras_max, n, matrices=False):
    """Proyectores ``Pi_harm``, ``Pi_exact`` y ``Pi_coexact`` por grado."""
    caras = hm._cerrar(caras_max)
    dimension = ts._dimension(n, caras)
    grados = []
    for k in range(dimension + 1):
        datos = _auditar_proyectores_grado(n, caras, k)
        if matrices:
            L = bh._laplaciano(n, caras, k)
            fk = len(L)
            superior = ts._matriz_frontera(n, caras, k + 1)[0]
            if not superior:
                superior = [[] for _ in range(fk)]
            inferior = (
                ts._matriz_frontera(n, caras, k)[0] if k >= 1 else [])
            inferior_t = _transpuesta(inferior) if inferior else []
            datos["proyectores"] = {
                "harm": _matriz_frac_cadena(
                    _proyector(fk, _base_nucleo(L))),
                "exacto": _matriz_frac_cadena(
                    _proyector(fk, _columnas_independientes(superior))),
                "coexacto": _matriz_frac_cadena(
                    _proyector(fk, _columnas_independientes(inferior_t))),
            }
        grados.append(datos)
    return {
        "vertices": n,
        "dimension": dimension,
        "f_vector": list(ts._f_vector(n, caras)),
        "grados": grados,
        "beta": [grado["beta"] for grado in grados],
        "se_cumple": all(grado["se_cumple"] for grado in grados),
    }


# ---------------------------------------------------------------------------
# H_UNI_54: curvatura de Forman-Ricci y Bochner discreto
# ---------------------------------------------------------------------------

def _caras_por_dimension(n, caras, k):
    return sorted(S for S in caras if _bits(S) == k + 1)


def _cofaces(n, caras, k):
    """``{sigma: numero de (k+1)-caras que lo contienen}`` para ``Delta_k``."""
    salida = {S: 0 for S in _caras_por_dimension(n, caras, k)}
    for T in _caras_por_dimension(n, caras, k + 1):
        for v in range(n):
            if (T >> v) & 1:
                S = T & ~(1 << v)
                if S in salida:
                    salida[S] += 1
    return salida


def _grados_vertices(n, caras):
    grados = [0] * n
    for S in caras:
        if _bits(S) == 2:
            for v in range(n):
                if (S >> v) & 1:
                    grados[v] += 1
    return grados


def _ricci_forman(n, caras, k):
    """Curvatura entera ``Ric_F(sigma)`` de cada ``k``-simplice."""
    inferiores = _caras_por_dimension(n, caras, k - 1)
    medios = _caras_por_dimension(n, caras, k)
    superiores = _cofaces(n, caras, k)
    cofaces_inferiores = {}
    for rho in inferiores:
        cofaces_inferiores[rho] = sum(
            1 for sigma in medios if (rho & ~sigma) == 0)
    resultado = []
    for sigma in medios:
        sup = superiores.get(sigma, 0)
        valor = (k + 1) + sup
        for rho in inferiores:
            if (rho & ~sigma) == 0:
                valor -= cofaces_inferiores[rho] - 1 - sup
        resultado.append((sigma, valor))
    return resultado


def _ricci_forman_arista(n, caras, grados):
    """Formula cerrada ``4 + 3 t(e) - deg(u) - deg(v)`` para aristas."""
    triangulos = _caras_por_dimension(n, caras, 2)
    salida = []
    for S in _caras_por_dimension(n, caras, 1):
        vertices = [v for v in range(n) if (S >> v) & 1]
        u, v = vertices
        t = sum(1 for T in triangulos if (S & ~T) == 0)
        salida.append((S, 4 + 3 * t - grados[u] - grados[v]))
    return salida


def auditar_forman_ricci(caras_max, n):
    """Curvatura de Forman-Ricci, identidad de aristas y Bochner discreto."""
    caras = hm._cerrar(caras_max)
    dimension = ts._dimension(n, caras)
    betti = mr._betti_ordinario(n, caras, 0)
    grados_vertices = _grados_vertices(n, caras)
    grados = []
    for k in range(dimension + 1):
        ric = _ricci_forman(n, caras, k)
        valores = [valor for _, valor in ric]
        beta = betti[k] if k < len(betti) else 0
        minimo = min(valores) if valores else 0
        aristas_ok = True
        aristas = []
        if k == 1:
            cerrada = _ricci_forman_arista(n, caras, grados_vertices)
            aristas = [
                {"arista": S, "ric": valor} for S, valor in cerrada]
            aristas_ok = all(
                valor == dict(ric)[S] for S, valor in cerrada)
        # La ley de Bochner es una afirmacion sobre grados positivos: en
        # grado 0, H_0 = Q para todo complejo conexo y min Ric_F > 0 no
        # obstruye nada.  Se certifica solo para k >= 1.
        aplica_bochner = k >= 1
        bochner = True
        obstruccion = True
        if aplica_bochner and valores:
            if minimo >= 1:
                bochner = beta == 0
            if beta > 0:
                obstruccion = minimo <= 0
        grados.append({
            "grado": k,
            "simplices": len(valores),
            "min": minimo,
            "max": max(valores) if valores else 0,
            "positivos": sum(1 for valor in valores if valor > 0),
            "ceros": sum(1 for valor in valores if valor == 0),
            "negativos": sum(1 for valor in valores if valor < 0),
            "beta": beta,
            "aplica_bochner": aplica_bochner,
            "aristas_formula_ok": aristas_ok,
            "aristas": aristas if k == 1 else [],
            "bochner_ok": bochner,
            "obstruccion_ok": obstruccion,
            "se_cumple": bochner and obstruccion and aristas_ok,
        })
    return {
        "vertices": n,
        "dimension": dimension,
        "grados": grados,
        "se_cumple": all(grado["se_cumple"] for grado in grados),
    }


def _auditar_familia_grafos(constructor, rango):
    """Bochner sobre ``C_n`` o ``K_n`` para ``n`` en ``rango``."""
    salida = {}
    for n in rango:
        _, caras, _ = constructor(n)
        dimension = ts._dimension(n, caras)
        betti = mr._betti_ordinario(n, caras, 0)
        ric = _ricci_forman(n, caras, 1)
        valores = [valor for _, valor in ric]
        minimo = min(valores) if valores else 0
        beta1 = betti[1] if len(betti) > 1 else 0
        salida[str(n)] = {
            "vertices": n,
            "min_ric": minimo,
            "max_ric": max(valores) if valores else 0,
            "beta1": beta1,
            "bochner_ok": (minimo < 1) or beta1 == 0,
            "obstruccion_ok": (beta1 == 0) or minimo <= 0,
        }
        salida[str(n)]["se_cumple"] = (
            salida[str(n)]["bochner_ok"]
            and salida[str(n)]["obstruccion_ok"])
    return salida


# ---------------------------------------------------------------------------
# H_UNI_55: criterio de Reisner y shellability
# ---------------------------------------------------------------------------

def _maximales(n, complejo):
    return [
        S for S in complejo
        if not any(S != T and (S & ~T) == 0 for T in complejo)
    ]


def _facetas(n, caras):
    return sorted(hm._facetas(n, caras))


def _es_puro(facetas):
    return len({_bits(F) for F in facetas}) <= 1


def _restriccion(F, previo):
    """Cara de restriccion ``{x in F : F - x in previo}``."""
    mascara = 0
    for v in range(F.bit_length()):
        if (F >> v) & 1 and (F & ~(1 << v)) in previo:
            mascara |= 1 << v
    return mascara


def _interseccion_pura(F, previo, d):
    """``(ok, R)``: la interseccion del borde de ``F`` con ``previo`` es pura."""
    borde = [
        S for S in hm._cerrar(frozenset([F])) if S != F]
    inter = [S for S in borde if S in previo]
    if not inter:
        return False, 0
    maximales = [
        S for S in inter
        if not any(S != T and (S & ~T) == 0 for T in inter)]
    if any(_bits(S) - 1 != d - 1 for S in maximales):
        return False, 0
    R = _restriccion(F, previo)
    if R == 0:
        return False, 0
    return True, R


def _buscar_shelling(n, facetas, limite=20000):
    """Orden de shelling determinista por busqueda con retroceso."""
    if not facetas or not _es_puro(facetas):
        return None
    d = _bits(facetas[0]) - 1
    orden = []
    usados = set()
    nodos = [0]

    def paso(previo):
        nodos[0] += 1
        if nodos[0] > limite:
            return False
        if len(orden) == len(facetas):
            return True
        for indice, F in enumerate(facetas):
            if indice in usados:
                continue
            if not orden:
                R = 0
            else:
                ok, R = _interseccion_pura(F, previo, d)
                if not ok:
                    continue
            usados.add(indice)
            orden.append(indice)
            if paso(previo | hm._cerrar(frozenset([F]))):
                return True
            orden.pop()
            usados.remove(indice)
        return False

    if not paso(frozenset([0])):
        return None
    restricciones = []
    previo = frozenset([0])
    for posicion, indice in enumerate(orden):
        F = facetas[indice]
        if posicion == 0:
            R = 0
        else:
            _, R = _interseccion_pura(F, previo, d)
        restricciones.append(_bits(R))
        previo = previo | hm._cerrar(frozenset([F]))
    return {
        "orden": [facetas[indice] for indice in orden],
        "restricciones": restricciones,
        "nodos": nodos[0],
    }


def _h_shelling(restricciones, D):
    h = [0] * (D + 1)
    for tamano in restricciones:
        if tamano < len(h):
            h[tamano] += 1
    return h


def auditar_reisner_shelling(caras_max, n):
    """Reisner en tres cuerpos, enlace vacio y shelling explicito."""
    caras = hm._cerrar(caras_max)
    dimension = ts._dimension(n, caras)
    reisner = mr.auditar_reisner(n, caras)
    hv = ts.h_vector_stanley_reisner(n, caras)
    h = list(hv["h"])
    D = hv["D"]

    enlace_vacio = {}
    for etiqueta, p in _CAMPOS:
        reducida = mr._betti_reducida(n, caras, p)
        bajo = [
            reducida[grado + 1] for grado in range(0, max(0, dimension))]
        enlace_vacio[etiqueta] = {
            "betti_reducida": list(reducida),
            "bajo_dimension": bajo,
            "cero_bajo_dimension": all(valor == 0 for valor in bajo),
        }

    facetas = _facetas(n, caras)
    puro = _es_puro(facetas)
    cm_todos = all(reisner["campos"][etiqueta]["cm"]
                   for etiqueta in _ETIQUETAS)
    h_no_negativo = all(valor >= 0 for valor in h)
    shelling = {
        "puro": puro,
        "intentado": False,
        "shellable": False,
        "motivo": None,
        "orden": [],
        "restricciones": [],
        "h_shelling": [],
        "h": h,
        "coincide_h": False,
    }
    if not puro:
        shelling["motivo"] = "no_puro"
    elif not cm_todos:
        shelling["motivo"] = "no_cohen_macaulay"
    elif not h_no_negativo:
        shelling["motivo"] = "h_negativo"
    else:
        shelling["intentado"] = True
        busqueda = _buscar_shelling(n, facetas)
        if busqueda is None:
            shelling["motivo"] = "sin_orden_en_limite"
        else:
            h_shell = _h_shelling(busqueda["restricciones"], D)
            shelling.update({
                "shellable": True,
                "motivo": "orden_explicito",
                "orden": busqueda["orden"],
                "restricciones": busqueda["restricciones"],
                "h_shelling": h_shell,
                "coincide_h": h_shell == h,
            })
    shelling_ok = (
        (not shelling["shellable"] and shelling["motivo"] in {
            "no_puro", "no_cohen_macaulay", "h_negativo"})
        or (shelling["shellable"] and shelling["coincide_h"]))
    return {
        "vertices": n,
        "dimension": dimension,
        "caras": len(caras),
        "facetas": facetas,
        "puro": puro,
        "h": h,
        "D": D,
        "reisner": reisner,
        "enlace_vacio": enlace_vacio,
        "shelling": shelling,
        "se_cumple": reisner["se_cumple"] and shelling_ok,
    }


# ---------------------------------------------------------------------------
# H_UNI_56: dualidad de Eagon-Reiner
# ---------------------------------------------------------------------------

def auditar_eagon_reiner(caras_max, n, reisner=None):
    """``Delta`` CM sobre K ``<=>`` ``I_{Delta^dual}`` lineal sobre K."""
    caras = hm._cerrar(caras_max)
    if reisner is None:
        reisner = mr.auditar_reisner(n, caras)
    dualidad = at.auditar_auslander_terai_duality(caras_max, n)
    campos = {}
    for etiqueta, _ in _CAMPOS:
        campo = dualidad["campos"][etiqueta]
        cm = campo["delta_cm"] == 0
        reg = campo["reg_ideal_dual"]
        objetivo = campo["objetivo_regularidad"]
        lineal = reg == objetivo
        campos[etiqueta] = {
            "campo": etiqueta,
            "cm": cm,
            "pdim_dual": campo["pdim_dual"],
            "reg_ideal_dual": reg,
            "objetivo": objetivo,
            "lineal": lineal,
            "eagon_reiner": cm == lineal,
        }
    return {
        "vertices": n,
        "dimension": dualidad["dimension"],
        "aplica": dualidad["aplica_dual"],
        "campos": campos,
        "ruptura_dependiente_del_cuerpo": len({
            campos[etiqueta]["lineal"] for etiqueta in _ETIQUETAS}) > 1,
        "se_cumple": (
            dualidad["aplica_dual"]
            and all(campos[etiqueta]["eagon_reiner"]
                    for etiqueta in _ETIQUETAS)),
    }


# ---------------------------------------------------------------------------
# Patrones exactos de los testigos
# ---------------------------------------------------------------------------

_PROYECTORES_CICLO3 = {
    0: {
        "harm": [["1/3", "1/3", "1/3"],
                 ["1/3", "1/3", "1/3"],
                 ["1/3", "1/3", "1/3"]],
        "exacto": [["2/3", "-1/3", "-1/3"],
                   ["-1/3", "2/3", "-1/3"],
                   ["-1/3", "-1/3", "2/3"]],
        "coexacto": [["0/1", "0/1", "0/1"],
                     ["0/1", "0/1", "0/1"],
                     ["0/1", "0/1", "0/1"]],
    },
    1: {
        "harm": [["1/3", "-1/3", "1/3"],
                 ["-1/3", "1/3", "-1/3"],
                 ["1/3", "-1/3", "1/3"]],
        "exacto": [["0/1", "0/1", "0/1"],
                   ["0/1", "0/1", "0/1"],
                   ["0/1", "0/1", "0/1"]],
        "coexacto": [["2/3", "1/3", "-1/3"],
                     ["1/3", "2/3", "1/3"],
                     ["-1/3", "1/3", "2/3"]],
    },
}

_RICCI_ESPERADO = {
    # Para cada testigo, el minimo de Ric_F por grado y los Betti
    # ordinarios por grado.  El primer minimo es el de los vertices (fuera
    # del alcance de Bochner); el interes esta en k >= 1.
    "ciclo_3_frustrado": {"min": [3, 0], "betti": [1, 1]},
    "esfera_2": {"min": [4, 4, 0], "betti": [1, 0, 1]},
    "c3_join_c3": {"min": [6, 3, 3, 0], "betti": [1, 0, 0, 1]},
    "rp2": {"min": [6, 0, 0], "betti": [1, 0, 0]},
    "toro_7": {"min": [7, -2, 0], "betti": [1, 2, 1]},
    "disco_3": {"min": [4, 4, 4, 4], "betti": [1, 0, 0, 0]},
}

_REISNER_ESPERADO = {
    "ciclo_3_frustrado": {"Q": True, "F_2": True, "F_3": True,
                          "shellable": True},
    "esfera_2": {"Q": True, "F_2": True, "F_3": True,
                 "shellable": True},
    "c3_join_c3": {"Q": True, "F_2": True, "F_3": True,
                   "shellable": True},
    "rp2": {"Q": True, "F_2": False, "F_3": True,
            "shellable": False},
    "toro_7": {"Q": False, "F_2": False, "F_3": False,
               "shellable": False},
    "disco_3": {"Q": True, "F_2": True, "F_3": True,
                "shellable": True},
}

_EAGON_ESPERADO = {
    "ciclo_3_frustrado": {"Q": (True, 1, 1),
                          "F_2": (True, 1, 1),
                          "F_3": (True, 1, 1)},
    "esfera_2": {"Q": (True, 1, 1),
                 "F_2": (True, 1, 1),
                 "F_3": (True, 1, 1)},
    "c3_join_c3": {"Q": (True, 2, 2),
                   "F_2": (True, 2, 2),
                   "F_3": (True, 2, 2)},
    "rp2": {"Q": (True, 3, 3),
            "F_2": (False, 4, 3),
            "F_3": (True, 3, 3)},
    "toro_7": {"Q": (False, 5, 4),
               "F_2": (False, 5, 4),
               "F_3": (False, 5, 4)},
}


# ---------------------------------------------------------------------------
# Leyes H_UNI_53 - H_UNI_57
# ---------------------------------------------------------------------------

def ley_proyectores_hodge(hodge=None):
    """H_UNI_53: proyectores exactos, traza y principio de Dirichlet."""
    if hodge is None:
        hodge = {
            nombre: auditar_proyectores_hodge(
                facetas, n, matrices=(nombre == "ciclo_3_frustrado"))
            for nombre, (n, _, facetas) in testigos_hodge().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in hodge.items():
        grados = datos["grados"]
        patron = (
            all(grado["se_cumple"] for grado in grados)
            and datos["beta"] == [grado["beta"] for grado in grados])
        if nombre == "ciclo_3_frustrado":
            patron = patron and all(
                grado["proyectores"] == _PROYECTORES_CICLO3[grado["grado"]]
                for grado in grados
                if grado["grado"] in _PROYECTORES_CICLO3)
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "f_vector": datos["f_vector"],
            "grados": [
                {
                    "grado": grado["grado"],
                    "filas": grado["filas"],
                    "beta": grado["beta"],
                    "traza_harm": grado["traza_harm"],
                    "rango_exacto": grado["rango_exacto"],
                    "rango_coexacto": grado["rango_coexacto"],
                    "idempotencia_ok": grado["idempotencia_ok"],
                    "simetria_ok": grado["simetria_ok"],
                    "ortogonalidad_ok": grado["ortogonalidad_ok"],
                    "particion_ok": grado["particion_ok"],
                    "traza_ok": grado["traza_ok"],
                    "pitagoras_ok": grado["pitagoras_ok"],
                    "minimalidad_ok": grado["minimalidad_ok"],
                    "energia_total": grado["energia_total"],
                    "energia_harm": grado["energia_harm"],
                    "se_cumple": grado["se_cumple"],
                }
                for grado in grados
            ],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    return {
        "nombre": "H_UNI_53",
        "ley": (
            "Descomposicion ortogonal exacta Q^{f_k} = ker(L_k) + "
            "im(d_{k+1}) + im(d_k^T) con proyectores racionales "
            "Pi = B(B^T B)^{-1}B^T: idempotencia, simetria, ortogonalidad "
            "mutua, particion de la unidad, Tr(Pi_harm) = beta_k y "
            "descomposicion pitagorica exacta de la energia de la cocadena "
            "constante.  El residuo omega - omega_harm es imagen exacta de "
            "L_k y ortogonal al nucleo, luego omega_harm es el unico "
            "minimizador de norma en su clase de cohomologia."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global),
    }


def ley_forman_bochner(forman=None, familias=None):
    """H_UNI_54: Forman-Ricci, identidad de aristas y Bochner discreto."""
    if forman is None:
        forman = {
            nombre: auditar_forman_ricci(facetas, n)
            for nombre, (n, _, facetas) in testigos_hodge().items()
        }
    if familias is None:
        familias = {
            "ciclos": _auditar_familia_grafos(_grafo_ciclo, range(3, 9)),
            "simplices": _auditar_familia_grafos(_simplex, range(3, 9)),
        }
    resumen = {}
    patron_global = True
    for nombre, datos in forman.items():
        grados = datos["grados"]
        esperado = _RICCI_ESPERADO.get(nombre)
        observado = {
            "min": [grado["min"] for grado in grados],
            "betti": [grado["beta"] for grado in grados],
        }
        patron = (
            bool(esperado)
            and all(grado["se_cumple"] for grado in grados)
            and observado == esperado)
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "grados": [
                {
                    "grado": grado["grado"],
                    "simplices": grado["simplices"],
                    "min": grado["min"],
                    "max": grado["max"],
                    "positivos": grado["positivos"],
                    "ceros": grado["ceros"],
                    "negativos": grado["negativos"],
                    "beta": grado["beta"],
                    "aplica_bochner": grado["aplica_bochner"],
                    "aristas_formula_ok": grado["aristas_formula_ok"],
                    "bochner_ok": grado["bochner_ok"],
                    "obstruccion_ok": grado["obstruccion_ok"],
                    "se_cumple": grado["se_cumple"],
                }
                for grado in grados
            ],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    familias_ok = all(
        all(datos["se_cumple"] for datos in familia.values())
        for familia in familias.values())
    return {
        "nombre": "H_UNI_54",
        "ley": (
            "Curvatura combinatoria entera Ric_F(sigma) = (k+1) + "
            "cofac_{k+1}(sigma) - suma_{rho} (cofac_k(rho) - 1 - "
            "cofac_{k+1}(sigma)).  En aristas, Ric_F(e) = 4 + 3t(e) - "
            "deg(u) - deg(v).  Bochner-Forman: min Ric_F >= 1 en Delta_k "
            "(k >= 1) implica beta_k = 0; todo ciclo armonico obliga a "
            "min Ric_F <= 0.  Se contrastan la esfera dDelta^3 (Ric = 4 en "
            "aristas, beta_1 = 0), el ciclo C_3 (Ric = 0, beta_1 = 1) y el "
            "toro minimal (min Ric <= 0, beta_1 = 2); las familias C_n "
            "(curvatura 0, beta_1 = 1) y los simplejos Delta^{n-1} "
            "(Ric = n en aristas, beta_1 = 0) cierran el patron."
        ),
        "testigos": resumen,
        "familias": familias,
        "familias_ok": familias_ok,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global and familias_ok),
    }


def ley_reisner_shelling(reisner=None):
    """H_UNI_55: Reisner en tres cuerpos, enlace vacio y shelling."""
    if reisner is None:
        reisner = {
            nombre: auditar_reisner_shelling(facetas, n)
            for nombre, (n, _, facetas) in testigos_hodge().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in reisner.items():
        esperado = _REISNER_ESPERADO.get(nombre, {})
        campos = datos["reisner"]["campos"]
        patron = bool(esperado) and (
            all(campos[etiqueta]["cm"] is esperado[etiqueta]
                for etiqueta in _ETIQUETAS)
            and datos["shelling"]["shellable"] is esperado["shellable"]
            and datos["se_cumple"] is True)
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "caras": datos["caras"],
            "cm": {
                etiqueta: campos[etiqueta]["cm"]
                for etiqueta in _ETIQUETAS
            },
            "num_fallos": {
                etiqueta: campos[etiqueta]["num_fallos"]
                for etiqueta in _ETIQUETAS
            },
            "primer_fallo": datos["reisner"]["primer_fallo"],
            "enlace_vacio": datos["enlace_vacio"],
            "h": datos["h"],
            "shelling": {
                "puro": datos["shelling"]["puro"],
                "intentado": datos["shelling"]["intentado"],
                "shellable": datos["shelling"]["shellable"],
                "motivo": datos["shelling"]["motivo"],
                "restricciones": datos["shelling"]["restricciones"],
                "h_shelling": datos["shelling"]["h_shelling"],
                "coincide_h": datos["shelling"]["coincide_h"],
            },
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    return {
        "nombre": "H_UNI_55",
        "ley": (
            "Criterio de Reisner en Q, F_2 y F_3 sobre todos los enlaces, "
            "incluido el enlace vacio: H~_i(lk(F); K) = 0 para i < dim "
            "lk(F).  La triangulacion minimal de RP^2 (6, 15, 10) es CM "
            "sobre Q y F_3 pero no sobre F_2 por H~_1(RP^2; F_2) = F_2.  En "
            "los complejos puros shellable se construye un orden explicito "
            "y los tamanos de las caras de restriccion reproducen el "
            "h-vector; RP^2 y el toro quedan excluidos por obstruccion "
            "(no CM sobre F_2 / h negativo)."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global),
    }


def ley_eagon_reiner(eagon=None):
    """H_UNI_56: equivalencia de Eagon-Reiner en tres cuerpos."""
    if eagon is None:
        reisner = {
            nombre: mr.auditar_reisner(n, hm._cerrar(facetas))
            for nombre, (n, _, facetas) in testigos().items()
        }
        eagon = {
            nombre: auditar_eagon_reiner(
                facetas, n, reisner=reisner[nombre])
            for nombre, (n, _, facetas) in testigos().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in eagon.items():
        esperado = _EAGON_ESPERADO.get(nombre, {})
        campos = datos["campos"]
        patron = bool(esperado) and all(
            campos[etiqueta]["cm"] is esperado[etiqueta][0]
            and campos[etiqueta]["reg_ideal_dual"] == esperado[etiqueta][1]
            and campos[etiqueta]["objetivo"] == esperado[etiqueta][2]
            and campos[etiqueta]["lineal"] is esperado[etiqueta][0]
            for etiqueta in _ETIQUETAS)
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "campos": {
                etiqueta: campos[etiqueta] for etiqueta in _ETIQUETAS
            },
            "dependiente_del_cuerpo":
                datos["ruptura_dependiente_del_cuerpo"],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    ruptura = (
        resumen.get("rp2", {}).get("campos", {}).get("F_2", {}).get(
            "lineal") is False
        and resumen.get("rp2", {}).get("campos", {}).get("Q", {}).get(
            "lineal") is True
        and resumen.get("rp2", {}).get("campos", {}).get("F_3", {}).get(
            "lineal") is True)
    return {
        "nombre": "H_UNI_56",
        "ley": (
            "Eagon-Reiner sobre Q, F_2 y F_3: Delta es Cohen-Macaulay sobre "
            "K si y solo si I_{Delta^dual} tiene resolucion lineal sobre K, "
            "es decir reg(I_{Delta^dual}) = n - dim(Delta) - 1.  La "
            "regularidad y pdim se leen de los Betti bigraduados de "
            "Hochster del dual de Alexander.  RP^2 es lineal sobre Q y F_3 "
            "y rompe la linealidad en F_2 (reg = 4 frente al objetivo 3), "
            "en sincronia con la ruptura de Reisner."
        ),
        "testigos": resumen,
        "ruptura_F2_rp2": ruptura,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global and ruptura),
    }


def ley_cierre_hodge_forman(secciones, leyes_previas):
    """H_UNI_57: bloque aditivo, exacto y con testigos coherentes."""
    propios = set(testigos())
    hodge_esperado = set(testigos_hodge())
    conjuntos_ok = (
        set(secciones["hodge"]) == hodge_esperado
        and set(secciones["forman"]) == hodge_esperado
        and set(secciones["reisner"]) == hodge_esperado
        and set(secciones["eagon_reiner"]) == propios)
    leyes_ok = all(
        leyes_previas[nombre]["se_cumple"]
        for nombre in ("H_UNI_53", "H_UNI_54", "H_UNI_55", "H_UNI_56"))
    sin_float = not contiene_float(secciones)
    sin_rutas = not contiene_ruta_absoluta(secciones)
    return {
        "nombre": "H_UNI_57",
        "ley": (
            "Cierre aditivo: el bloque hodge_forman_reisner solo anade "
            "claves al recibo; proyectores, Forman y Reisner cubren los "
            "cinco testigos propios mas Delta^3, Eagon-Reiner cubre los "
            "cinco propios, no contiene float ni rutas absolutas y las "
            "leyes H_UNI_53 a H_UNI_56 se cumplen."
        ),
        "testigos_propios": sorted(propios),
        "testigos_hodge": sorted(hodge_esperado),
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

def construir_hodge_forman_reisner():
    """Bloque ``hodge_forman_reisner``, determinista."""
    hodge = {
        nombre: auditar_proyectores_hodge(
            facetas, n, matrices=(nombre == "ciclo_3_frustrado"))
        for nombre, (n, _, facetas) in testigos_hodge().items()
    }
    forman = {
        nombre: auditar_forman_ricci(facetas, n)
        for nombre, (n, _, facetas) in testigos_hodge().items()
    }
    reisner = {
        nombre: auditar_reisner_shelling(facetas, n)
        for nombre, (n, _, facetas) in testigos_hodge().items()
    }
    eagon = {
        nombre: auditar_eagon_reiner(
            facetas, n, reisner=reisner[nombre]["reisner"])
        for nombre, (n, _, facetas) in testigos().items()
    }
    leyes = {
        "H_UNI_53": ley_proyectores_hodge(hodge),
        "H_UNI_54": ley_forman_bochner(forman),
        "H_UNI_55": ley_reisner_shelling(reisner),
        "H_UNI_56": ley_eagon_reiner(eagon),
    }
    leyes["H_UNI_57"] = ley_cierre_hodge_forman(
        {"hodge": hodge, "forman": forman, "reisner": reisner,
         "eagon_reiner": eagon},
        leyes)
    nombres = ("H_UNI_53", "H_UNI_54", "H_UNI_55", "H_UNI_56",
               "H_UNI_57")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)

    return {
        "hodge": hodge,
        "forman": forman,
        "reisner": reisner,
        "eagon_reiner": eagon,
        "leyes": leyes,
        "todas": leyes["todas"],
        "limites": {
            "proyectores_racionales": (
                "los proyectores se construyen sobre Q con Fraction; no se "
                "ortogonaliza en coma flotante ni se diagonaliza L_k."
            ),
            "bochner_grado": (
                "la ley de Bochner se certifica para k >= 1 y sobre Q; en "
                "grado 0 la homologa reducida del complejo conexo es nula "
                "pero H_0 = Q, de modo que el enunciado se restringe a "
                "grados positivos."
            ),
            "forman_aristas": (
                "la identidad cerrada Ric_F(e) = 4 + 3t(e) - deg(u) - "
                "deg(v) se contrasta en los testigos de 1-esqueleto; no se "
                "identifica Ric_F con la curvatura de Ollivier ni con una "
                "curvatura de Ricci Riemanniana."
            ),
            "reisner_shelling": (
                "Reisner se evalua en Q, F_2 y F_3; la no shellability de "
                "RP^2 y del toro se certifica por obstruccion necesaria "
                "(fallo de CM o h negativo), no por agotamiento de todos "
                "los ordenes."
            ),
            "eagon_reiner": (
                "la regularidad se obtiene de los Betti bigraduados de "
                "Hochster del dual de Alexander; no se construye la "
                "resolucion libre minimal completa.  La dualidad se aplica "
                "solo a complejos propios."
            ),
        },
        "lectura": (
            "Los tres proyectores hacen visible la geometria de Hodge: la "
            "energia de una cocadena se separa en tres sumandos ortogonales "
            "y el representante armonico minimiza la norma en su clase.  "
            "La curvatura de Forman-Ricci convierte esa armonicidad en una "
            "obstruccion local: positividad estricta en grado k mata a "
            "H^k, y todo ciclo armonico fuerza curvatura no positiva.  "
            "Reisner traduce la homologia de los enlaces en "
            "Cohen-Macaulay, con RP^2 como testigo de la torsion mod 2: CM "
            "sobre Q y F_3, no sobre F_2.  Eagon-Reiner cierra el circulo "
            "con la regularidad: la linealidad de I_{Delta^dual} se rompe "
            "exactamente donde Reisner detecta la torsion, de modo que "
            "geometria, topologia y algebra conmutativa dicen lo mismo en "
            "tres idiomas exactos."
        ),
    }
