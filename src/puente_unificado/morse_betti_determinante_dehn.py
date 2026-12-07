"""Polinomios de Morse-Betti, determinante entero y Dehn-Sommerville.

Bloque aditivo ``v0.20.0`` (``H_UNI_84``-``H_UNI_88``) sobre el puente
unificado.  Tres invariantes exactos que no necesitan ningun solver
numerico:

* el polinomio de Morse-Betti y la identidad
  ``P_M(t) - P_Delta^k(t) = (1 + t) Q^k(t)`` sobre ``Q``, ``F_2`` y ``F_3``;
* el pseudo-determinante entero ``det^*(L_k)`` del Laplaciano, leido del
  polinomio caracteristico y contrastado con ``tr(L_k^+)``;
* el ``h``-vector de Stanley-Reisner, la simetria de Dehn-Sommerville y el
  defecto exacto ``h_D = (-1)^D chi(Delta)``.

Todo se calcula con ``int`` y ``Fraction``, sin ``float``, red, reloj ni
rutas absolutas.
"""

from fractions import Fraction
from math import comb

from . import moore_penrose_k_polinomio as mpk
from . import torsion as ts
from .exacto import contiene_float, contiene_ruta_absoluta
from .independencia_nervio_evasividad import controles_propios
from .nucleo_fraccionario_obstruccion import (
    _caras_desde_facetas,
    _complejos_facetas,
    testigos_propios as _testigos_nucleo,
)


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


def _dimension(n, caras):
    return max((_bits(S) - 1 for S in caras if S), default=-1)


def _matriz_frontera(n, caras, i):
    """Matriz entera de ``d_i``: filas ``(i-1)``-caras, columnas ``i``-caras."""
    superiores = sorted(S for S in caras if _bits(S) == i + 1)
    inferiores = sorted(S for S in caras if _bits(S) == i)
    indice = {S: j for j, S in enumerate(inferiores)}
    A = [[0] * len(superiores) for _ in inferiores]
    for j, S in enumerate(superiores):
        vertices = [v for v in range(n) if (S >> v) & 1]
        for pos, v in enumerate(vertices):
            T = S & ~(1 << v)
            if T in indice:
                A[indice[T]][j] = 1 if pos % 2 == 0 else -1
    return A


def _laplaciano(n, caras, k):
    """``L_k = d_{k+1} d_{k+1}^T + d_k^T d_k`` sobre los enteros."""
    fk = _f_vector(n, caras)[k] if k < n + 1 else 0
    L = [[0] * fk for _ in range(fk)]
    if fk == 0:
        return L
    superior = _matriz_frontera(n, caras, k + 1)
    if superior and superior[0]:
        filas = len(superior)
        columnas = len(superior[0])
        for a in range(filas):
            for b in range(filas):
                L[a][b] += sum(
                    superior[a][c] * superior[b][c]
                    for c in range(columnas))
    if k >= 1:
        inferior = _matriz_frontera(n, caras, k)
        if inferior and inferior[0]:
            filas = len(inferior)
            for a in range(fk):
                for b in range(fk):
                    L[a][b] += sum(
                        inferior[r][a] * inferior[r][b]
                        for r in range(filas))
    return L


def _rango_q(A):
    """Rango sobre ``Q`` por eliminacion de Gauss con ``Fraction``."""
    m = len(A)
    n = len(A[0]) if m else 0
    if m == 0 or n == 0:
        return 0
    M = [[Fraction(v) for v in fila] for fila in A]
    r = 0
    for c in range(n):
        pivote = None
        for i in range(r, m):
            if M[i][c]:
                pivote = i
                break
        if pivote is None:
            continue
        M[r], M[pivote] = M[pivote], M[r]
        inv = M[r][c]
        M[r] = [v / inv for v in M[r]]
        for i in range(m):
            if i != r and M[i][c]:
                factor = M[i][c]
                M[i] = [a - factor * b for a, b in zip(M[i], M[r])]
        r += 1
        if r == m:
            break
    return r


def _rango_p(A, p):
    """Rango sobre ``F_p`` por eliminacion de Gauss modular."""
    m = len(A)
    n = len(A[0]) if m else 0
    if m == 0 or n == 0:
        return 0
    M = [[int(v) % p for v in fila] for fila in A]
    r = 0
    for c in range(n):
        pivote = None
        for i in range(r, m):
            if M[i][c] % p:
                pivote = i
                break
        if pivote is None:
            continue
        M[r], M[pivote] = M[pivote], M[r]
        inv = pow(M[r][c], -1, p)
        M[r] = [(v * inv) % p for v in M[r]]
        for i in range(m):
            if i != r and M[i][c] % p:
                factor = M[i][c]
                M[i] = [(a - factor * b) % p for a, b in zip(M[i], M[r])]
        r += 1
        if r == m:
            break
    return r


def _nucleo(A):
    """Base racional de ``ker A`` (``A`` con ``m`` filas y ``n`` columnas)."""
    m = len(A)
    n = len(A[0]) if m else 0
    if n == 0:
        return []
    M = [[Fraction(v) for v in fila] for fila in A]
    pivotes = []
    r = 0
    for c in range(n):
        pivote = None
        for i in range(r, m):
            if M[i][c]:
                pivote = i
                break
        if pivote is None:
            continue
        M[r], M[pivote] = M[pivote], M[r]
        inv = M[r][c]
        M[r] = [v / inv for v in M[r]]
        for i in range(m):
            if i != r and M[i][c]:
                factor = M[i][c]
                M[i] = [a - factor * b for a, b in zip(M[i], M[r])]
        pivotes.append(c)
        r += 1
        if r == m:
            break
    libres = [c for c in range(n) if c not in pivotes]
    base = []
    for libre in libres:
        v = [Fraction(0)] * n
        v[libre] = Fraction(1)
        for fila, pivote in enumerate(pivotes):
            v[pivote] = -M[fila][libre]
        base.append(v)
    return base


def _inversa(M):
    """Inversa exacta por Gauss-Jordan; lanza ``ValueError`` si es singular."""
    m = len(M)
    A = [[Fraction(v) for v in fila] for fila in M]
    I = [[Fraction(1 if i == j else 0) for j in range(m)] for i in range(m)]
    for c in range(m):
        pivote = None
        for i in range(c, m):
            if A[i][c]:
                pivote = i
                break
        if pivote is None:
            raise ValueError("matriz singular")
        A[c], A[pivote] = A[pivote], A[c]
        I[c], I[pivote] = I[pivote], I[c]
        inv = A[c][c]
        A[c] = [v / inv for v in A[c]]
        I[c] = [v / inv for v in I[c]]
        for i in range(m):
            if i != c and A[i][c]:
                factor = A[i][c]
                A[i] = [a - factor * b for a, b in zip(A[i], A[c])]
                I[i] = [a - factor * b for a, b in zip(I[i], I[c])]
    return I


def _proyector(m, base):
    """Proyector ortogonal sobre ``span(base)`` en ``Q^m``."""
    r = len(base)
    if r == 0:
        return [[Fraction(0)] * m for _ in range(m)]
    gram = [[sum(base[a][i] * base[b][i] for i in range(m))
             for b in range(r)] for a in range(r)]
    gram_inversa = _inversa(gram)
    P = [[Fraction(0)] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            P[i][j] = sum(
                base[a][i] * gram_inversa[a][b] * base[b][j]
                for a in range(r) for b in range(r))
    return P


def _traza_pseudoinverso(L):
    """``tr(L^+)`` con ``L^+ = (L + P_harm)^{-1} - P_harm``."""
    m = len(L)
    if m == 0:
        return Fraction(0)
    P = _proyector(m, _nucleo(L))
    aumentada = [[Fraction(L[i][j]) + P[i][j] for j in range(m)]
                 for i in range(m)]
    inversa = _inversa(aumentada)
    return sum(inversa[i][i] - P[i][i] for i in range(m))


def _charpoly(A):
    """``det(t I - A) = t^n + c_1 t^{n-1} + ... + c_n`` con enteros."""
    n = len(A)
    if n == 0:
        return [1]
    potencia = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    trazas = []
    for _ in range(n):
        potencia = [[sum(potencia[i][t] * A[t][j] for t in range(n))
                     for j in range(n)] for i in range(n)]
        trazas.append(sum(potencia[i][i] for i in range(n)))
    c = [1]
    for k in range(1, n + 1):
        s = sum(c[k - i] * trazas[i - 1] for i in range(1, k + 1))
        if (-s) % k:
            raise ValueError("coeficiente no entero en el polinomio")
        c.append(-s // k)
    return c


def _pseudo_datos(A):
    """Coeficientes ``a_j`` del pseudo-determinante y rango de ``A``."""
    n = len(A)
    c = _charpoly(A)
    r = _rango_q(A)
    if r > n:
        raise ValueError("rango imposible")
    a = [((-1) ** j) * c[j] for j in range(r + 1)]
    return {
        "charpoly": [int(v) for v in c],
        "a": [int(v) for v in a],
        "rango": r,
        "beta": n - r,
    }


def _producto(factores):
    total = 1
    for factor in factores:
        total *= factor
    return total


def _homologia(n, caras):
    """Rangos y torsion de Smith de cada frontera entera."""
    rangos = {}
    torsion = [[] for _ in range(n + 1)]
    for i in range(1, n + 1):
        datos = ts._smith_entero(_matriz_frontera(n, caras, i))
        rangos[i] = datos["rango"]
        torsion[i] = list(datos["factores"])
    return {"rangos": rangos, "torsion": torsion}


def _betti_campo(n, caras, p):
    """Betti ordinarios de ``K`` sobre ``Q`` (``p = None``) o ``F_p``."""
    dim = _dimension(n, caras)
    f = _f_vector(n, caras)
    rango = _rango_q if p is None else (lambda A: _rango_p(A, p))
    salida = []
    for k in range(dim + 1):
        superior = _matriz_frontera(n, caras, k + 1)
        inferior = _matriz_frontera(n, caras, k) if k >= 1 else []
        r_sup = rango(superior) if superior and superior[0] else 0
        r_inf = rango(inferior) if inferior and inferior[0] else 0
        salida.append(f[k] - r_sup - r_inf)
    return salida


# ---------------------------------------------------------------------------
# H_UNI_84: polinomios de Morse-Betti
# ---------------------------------------------------------------------------

def _morse_polinomios(n, caras):
    """``P_M - P_Delta = (1 + t) Q`` en ``Q``, ``F_2`` y ``F_3``."""
    _, criticas, matrices = mpk._matrices_morse(n, caras)
    maxd = max((_bits(S) - 1 for S in criticas), default=-1)
    dims = [0] * (maxd + 1)
    for S in criticas:
        dims[_bits(S) - 1] += 1

    campos = {}
    for etiqueta, p in (("Q", None), ("F2", 2), ("F3", 3)):
        rango = _rango_q if p is None else (lambda A: _rango_p(A, p))
        rangos = {}
        for k in sorted(matrices):
            _, _, matriz = matrices[k]
            rangos[k] = rango(matriz) if matriz and matriz[0] else 0
        beta = _betti_campo(n, caras, p)
        largo = max(len(dims), len(beta))
        P_M = dims + [0] * (largo - len(dims))
        P_beta = beta + [0] * (largo - len(beta))
        Q = [rangos.get(k + 1, 0) for k in range(largo)]
        diferencia = [P_M[i] - P_beta[i] for i in range(largo)]
        producto = [0] * (largo + 1)
        for i, q in enumerate(Q):
            producto[i] += q
            producto[i + 1] += q
        identidad_ok = (
            diferencia == producto[:largo]
            and all(v == 0 for v in producto[largo:]))
        grados_ok = all(
            P_M[k] - rangos.get(k + 1, 0) - rangos.get(k, 0)
            == (P_beta[k] if k < len(P_beta) else 0)
            for k in range(largo))
        campos[etiqueta] = {
            "betti": list(beta),
            "rangos": [rangos.get(k, 0) for k in range(1, largo)],
            "P_Morse": P_M,
            "P_betti": P_beta,
            "Q": Q,
            "identidad": diferencia,
            "identidad_ok": bool(identidad_ok),
            "grados_ok": bool(grados_ok),
            "q_no_negativos": bool(all(q >= 0 for q in Q)),
        }

    perfecto_F2 = all(q == 0 for q in campos["F2"]["Q"])
    bifurcacion = bool(
        perfecto_F2 and any(q != 0 for q in campos["Q"]["Q"]))
    homologia = _homologia(n, caras)
    return {
        "vector_critico": list(dims),
        "campos": campos,
        "bifurcacion_perfecta_F2": bifurcacion,
        "torsion": [list(t) for t in homologia["torsion"]],
        "se_cumple": bool(all(
            c["identidad_ok"] and c["grados_ok"] and c["q_no_negativos"]
            for c in campos.values())),
    }


# ---------------------------------------------------------------------------
# H_UNI_85: pseudo-determinante entero
# ---------------------------------------------------------------------------

def _pseudo_grados(n, caras, trazas_mp=None):
    """``det^*(L_k)`` y su enlace con ``tr(L_k^+)`` y la torsion."""
    homologia = _homologia(n, caras)
    torsion = homologia["torsion"]
    dim = _dimension(n, caras)
    beta_ordinario = _betti_campo(n, caras, None)
    grados = []
    for k in range(dim + 1):
        L = _laplaciano(n, caras, k)
        fk = len(L)
        if fk == 0:
            grados.append({
                "grado": k,
                "filas": 0,
                "rango": 0,
                "beta": 0,
                "charpoly": [1],
                "a": [1],
                "det_estrella": "1",
                "traza_pseudoinverso": "0/1",
                "traza_mp": None,
                "consistencia_ok": True,
                "consistencia_mp_ok": None,
                "torsion_superior": [],
                "torsion_inferior": [],
                "cuadrado_torsion": "1",
                "divisibilidad_ok": True,
                "beta_ok": True,
                "se_cumple": True,
            })
            continue
        datos = _pseudo_datos(L)
        a = datos["a"]
        r = datos["rango"]
        det = a[r]
        traza = Fraction(a[r - 1], a[r]) if r >= 1 else Fraction(0)
        traza_local = _traza_pseudoinverso(L)
        superior = torsion[k + 1] if k + 1 < len(torsion) else []
        inferior = torsion[k] if k >= 1 else []
        cuadrado = _producto(superior) ** 2 * _producto(inferior) ** 2
        divisibilidad = (det % cuadrado == 0) if cuadrado else True
        beta = fk - r
        beta_ok = beta == (beta_ordinario[k]
                           if k < len(beta_ordinario) else 0)
        consistencia_mp = None
        if trazas_mp is not None and k < len(trazas_mp):
            consistencia_mp = traza == Fraction(trazas_mp[k])
        grados.append({
            "grado": k,
            "filas": fk,
            "rango": r,
            "beta": beta,
            "charpoly": datos["charpoly"],
            "a": a,
            "det_estrella": str(det),
            "traza_pseudoinverso": _s(traza),
            "traza_mp": None if trazas_mp is None else str(trazas_mp[k])
            if k < len(trazas_mp) else None,
            "consistencia_ok": bool(traza == traza_local),
            "consistencia_mp_ok": (None if consistencia_mp is None
                                   else bool(consistencia_mp)),
            "torsion_superior": list(superior),
            "torsion_inferior": list(inferior),
            "cuadrado_torsion": str(cuadrado),
            "divisibilidad_ok": bool(divisibilidad),
            "beta_ok": bool(beta_ok),
            "se_cumple": bool(
                a[0] == 1
                and all(v >= 0 for v in a)
                and det > 0
                and traza == traza_local
                and (consistencia_mp is None or consistencia_mp)
                and divisibilidad and beta_ok),
        })
    return {
        "grados": grados,
        "se_cumple": bool(all(g["se_cumple"] for g in grados)),
    }


# ---------------------------------------------------------------------------
# H_UNI_86: h-vector, Dehn-Sommerville y defecto exacto
# ---------------------------------------------------------------------------

def _dehn(n, caras):
    """``h``-vector exacto, simetria y defecto ``h_D = (-1)^D chi``."""
    f = _f_vector(n, caras)
    dim = _dimension(n, caras)
    D = dim + 1
    extendida = [1] + [f[j] for j in range(min(D, len(f)))]
    h = []
    for i in range(D + 1):
        total = 0
        for j in range(i + 1):
            if j < len(extendida):
                total += ((-1) ** (i - j)
                          * comb(D - j, i - j) * extendida[j])
        h.append(total)
    euler = sum((-1) ** j * extendida[j]
                for j in range(len(extendida)))
    defecto_ok = h[D] == ((-1) ** D) * euler
    facetas = f[D - 1] if 0 <= D - 1 < len(f) else 0
    suma_ok = (sum(h) == facetas) if dim >= 0 else True
    evaluacion = sum((-1) ** i * h[i] for i in range(len(h)))
    evaluacion_esperada = sum(
        (-1) ** j * (1 << (D - j)) * extendida[j]
        for j in range(len(extendida)))
    evaluacion_ok = evaluacion == evaluacion_esperada

    beta = _betti_campo(n, caras, None)
    homologia = _homologia(n, caras)
    torsion = homologia["torsion"]
    beta_reducida = list(beta)
    if beta_reducida:
        beta_reducida[0] -= 1
    sin_torsion = all(not t for t in torsion)
    if dim >= 0:
        esperado = [0] * dim + [1]
        esfera = beta_reducida == esperado and sin_torsion
    else:
        esfera = sin_torsion
    simetria = h == list(reversed(h))
    defectos = [h[i] - h[D - i] for i in range(D + 1)]
    return {
        "f_vector": f,
        "D": D,
        "h": h,
        "euler": euler,
        "h_0": h[0] if h else 0,
        "h_D": h[D] if h else 0,
        "defecto_ok": bool(defecto_ok),
        "facets": facetas,
        "suma_h": sum(h),
        "suma_ok": bool(suma_ok),
        "evaluacion_menos_uno": evaluacion,
        "evaluacion_esperada": evaluacion_esperada,
        "evaluacion_ok": bool(evaluacion_ok),
        "esfera": bool(esfera),
        "simetria": bool(simetria),
        "simetria_ok": bool((not esfera) or simetria),
        "defectos": defectos,
        "beta": list(beta),
        "torsion": [list(t) for t in torsion],
        "se_cumple": bool(
            defecto_ok and suma_ok and evaluacion_ok
            and h[0] == 1
            and ((not esfera) or simetria)),
    }


# ---------------------------------------------------------------------------
# H_UNI_82/H_UNI_87: sintesis y auditoria
# ---------------------------------------------------------------------------

def _sintesis(morse, pseudo, dehn):
    grados = []
    for k, c in enumerate(morse["vector_critico"]):
        rangos = morse["campos"]["Q"]["rangos"]
        r_sup = rangos[k] if k < len(rangos) else 0
        r_inf = (rangos[k - 1] if 0 <= k - 1 < len(rangos) else 0)
        beta = (morse["campos"]["Q"]["betti"][k]
                if k < len(morse["campos"]["Q"]["betti"]) else 0)
        grados.append({
            "grado": k,
            "criticas": c,
            "rango_superior": r_sup,
            "rango_inferior": r_inf,
            "beta": beta,
            "ok": bool(c - r_sup - r_inf == beta),
        })
    hodge_morse_ok = all(g["ok"] for g in grados)
    det_traza_ok = all(g["consistencia_ok"] for g in pseudo["grados"])
    dehn_ok = dehn["se_cumple"]
    morse_perfecto = all(
        q == 0 for q in morse["campos"]["Q"]["Q"])
    return {
        "grados": grados,
        "hodge_morse_ok": bool(hodge_morse_ok),
        "det_traza_ok": bool(det_traza_ok),
        "dehn_ok": bool(dehn_ok),
        "morse_perfecto": bool(morse_perfecto),
        "se_cumple": bool(hodge_morse_ok and det_traza_ok and dehn_ok),
    }


def _analisis(nombre, n, caras, facetas=None, trazas_mp=None):
    if facetas is None:
        facetas = _facetas(n, caras)
    morse = _morse_polinomios(n, caras)
    pseudo = _pseudo_grados(n, caras, trazas_mp)
    dehn = _dehn(n, caras)
    sintesis = _sintesis(morse, pseudo, dehn)
    return {
        "nombre": nombre,
        "vertices": int(n),
        "facetas": sorted(int(F) for F in facetas),
        "f_vector": _f_vector(n, caras),
        "dimension": _dimension(n, caras),
        "morse_betti": morse,
        "pseudo_determinante": pseudo,
        "dehn_sommerville": dehn,
        "sintesis": sintesis,
        "se_cumple": bool(
            morse["se_cumple"] and pseudo["se_cumple"]
            and dehn["se_cumple"] and sintesis["se_cumple"]),
    }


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


def analizar(nombre, n, caras, facetas=None):
    """Analisis completo de un testigo para ``H_UNI_84``-``H_UNI_86``."""
    caras = frozenset(caras)
    if facetas is None:
        facetas = _facetas(n, caras)
    trazas = [
        grado["traza_pseudoinverso"]
        for grado in mpk.analizar_moore_penrose(n, caras)["grados"]
    ]
    return _analisis(nombre, n, caras, facetas, trazas)


def _analisis_testigos(datos=None):
    datos = datos if datos is not None else testigos()
    return {
        nombre: analizar(nombre, n, caras, facetas)
        for nombre, (n, caras, facetas) in datos.items()
    }


def auditoria_exhaustiva(n_max=4):
    """Leyes 84-86 sobre los complejos propios con ``n <= n_max``."""
    por_n = []
    fallos = []
    total = 0
    for n in range(2, n_max + 1):
        propios = 0
        fallos_n = 0
        for facetas in _complejos_facetas(n):
            caras = frozenset(_caras_desde_facetas(facetas))
            if ((1 << n) - 1) in caras:
                continue
            propios += 1
            datos = _analisis("experimento", n, caras, facetas)
            ok = (
                datos["morse_betti"]["se_cumple"]
                and datos["pseudo_determinante"]["se_cumple"]
                and datos["dehn_sommerville"]["se_cumple"]
                and datos["sintesis"]["se_cumple"])
            if not ok:
                fallos_n += 1
                if len(fallos) < 10:
                    fallos.append({
                        "n": n,
                        "facetas": [int(F) for F in facetas],
                        "morse_betti": datos["morse_betti"]["se_cumple"],
                        "pseudo_determinante":
                            datos["pseudo_determinante"]["se_cumple"],
                        "dehn_sommerville":
                            datos["dehn_sommerville"]["se_cumple"],
                        "sintesis": datos["sintesis"]["se_cumple"],
                    })
        total += propios
        por_n.append({
            "n": n,
            "complejos": len(_complejos_facetas(n)),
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
# Leyes H_UNI_84 - H_UNI_88
# ---------------------------------------------------------------------------

def ley_morse_betti(analisis=None):
    """``H_UNI_84``: identidad polinomial en los tres cuerpos."""
    analisis = analisis if analisis is not None else _analisis_testigos()
    detalle = {}
    for nombre, datos in analisis.items():
        morse = datos["morse_betti"]
        detalle[nombre] = {
            "identidad_ok": all(
                c["identidad_ok"] for c in morse["campos"].values()),
            "q_no_negativos": all(
                c["q_no_negativos"] for c in morse["campos"].values()),
            "bifurcacion": morse["bifurcacion_perfecta_F2"],
        }
    identidad = all(d["identidad_ok"] for d in detalle.values())
    no_negativos = all(d["q_no_negativos"] for d in detalle.values())
    bifurcaciones = [
        nombre for nombre, d in detalle.items() if d["bifurcacion"]]
    rp2_ok = (
        "rp2" not in detalle
        or (
            detalle["rp2"]["bifurcacion"]
            and all(q == 0 for q in
                    analisis["rp2"]["morse_betti"]["campos"]["F2"]["Q"])
            and analisis["rp2"]["morse_betti"]["campos"]["Q"]["Q"]
            == [0] + [1] + [0] * (len(analisis["rp2"]["morse_betti"]
                                     ["campos"]["Q"]["Q"]) - 2)))
    se_cumple = bool(
        identidad and no_negativos and rp2_ok
        and bifurcaciones == (["rp2"] if "rp2" in detalle else []))
    return {
        "nombre": "H_UNI_84",
        "detalle": detalle,
        "identidad_ok": bool(identidad),
        "q_no_negativos": bool(no_negativos),
        "bifurcaciones": bifurcaciones,
        "rp2_ok": bool(rp2_ok),
        "se_cumple": se_cumple,
        "enunciado": (
            "P_M(t) - P_Delta^k(t) = (1 + t) Q^k(t) con Q^k de coeficientes "
            "no negativos sobre Q, F_2 y F_3; en rp2 el complejo de Morse es "
            "perfecto sobre F_2 (Q = 0) y absorbe la 2-torsion sobre Q y F_3 "
            "(Q = t)."
        ),
    }


def ley_pseudo_determinante(analisis=None):
    """``H_UNI_85``: ``det^*(L_k)``, ``tr(L_k^+)`` y divisibilidad."""
    analisis = analisis if analisis is not None else _analisis_testigos()
    detalle = {}
    for nombre, datos in analisis.items():
        grados = datos["pseudo_determinante"]["grados"]
        detalle[nombre] = {
            "consistencia": all(g["consistencia_ok"] for g in grados),
            "consistencia_mp": all(
                g["consistencia_mp_ok"] is not False for g in grados),
            "divisibilidad": all(g["divisibilidad_ok"] for g in grados),
            "determinantes": {
                str(g["grado"]): g["det_estrella"] for g in grados},
        }
    consistencia = all(d["consistencia"] for d in detalle.values())
    consistencia_mp = all(d["consistencia_mp"] for d in detalle.values())
    divisibilidad = all(d["divisibilidad"] for d in detalle.values())
    rp2_ok = True
    if "rp2" in analisis:
        grados = analisis["rp2"]["pseudo_determinante"]["grados"]
        rp2_ok = any(
            g["cuadrado_torsion"] == "4"
            and int(g["det_estrella"]) % 4 == 0
            for g in grados)
    return {
        "nombre": "H_UNI_85",
        "detalle": detalle,
        "consistencia_ok": bool(consistencia),
        "consistencia_mp_ok": bool(consistencia_mp),
        "divisibilidad_ok": bool(divisibilidad),
        "rp2_ok": bool(rp2_ok),
        "se_cumple": bool(
            consistencia and consistencia_mp and divisibilidad and rp2_ok),
        "enunciado": (
            "det(tI - L_k) = t^beta sum (-1)^j a_j t^{r-j} con "
            "det^*(L_k) = a_r > 0; a_{r-1}/a_r = tr(L_k^+) y el cuadrado de "
            "la torsion de Smith de grados k y k-1 divide a det^*(L_k)."
        ),
    }


def ley_dehn_sommerville(analisis=None):
    """``H_UNI_86``: simetria de esferas y defecto ``h_D``."""
    analisis = analisis if analisis is not None else _analisis_testigos()
    detalle = {}
    for nombre, datos in analisis.items():
        dehn = datos["dehn_sommerville"]
        detalle[nombre] = {
            "defecto_ok": dehn["defecto_ok"],
            "simetria": dehn["simetria"],
            "esfera": dehn["esfera"],
            "simetria_ok": dehn["simetria_ok"],
            "h": list(dehn["h"]),
        }
    defecto = all(d["defecto_ok"] for d in detalle.values())
    simetria = all(d["simetria_ok"] for d in detalle.values())
    esferas = [n for n, d in detalle.items() if d["esfera"]]
    no_esferas_simetricas = [
        n for n, d in detalle.items()
        if (not d["esfera"]) and d["simetria"]]
    return {
        "nombre": "H_UNI_86",
        "detalle": detalle,
        "defecto_ok": bool(defecto),
        "simetria_ok": bool(simetria),
        "esferas": esferas,
        "no_esferas_simetricas": no_esferas_simetricas,
        "se_cumple": bool(
            defecto and simetria and not no_esferas_simetricas),
        "enunciado": (
            "h_D = (-1)^D chi(Delta), h_0 = 1 y sum h_i = f_{D-1}; toda "
            "esfera de homologia tiene h_i = h_{D-i}, y en los testigos la "
            "simetria caracteriza a las esferas."
        ),
    }


def ley_sintesis(analisis=None, auditoria=None):
    """``H_UNI_87``: sintesis y barrido exhaustivo ``n <= 4``."""
    analisis = analisis if analisis is not None else _analisis_testigos()
    auditoria = auditoria if auditoria is not None else auditoria_exhaustiva(4)
    sintesis = all(
        datos["sintesis"]["se_cumple"] for datos in analisis.values())
    det_traza = all(
        datos["sintesis"]["det_traza_ok"] for datos in analisis.values())
    return {
        "nombre": "H_UNI_87",
        "sintesis_ok": bool(sintesis),
        "det_traza_ok": bool(det_traza),
        "auditoria": {
            "propios": auditoria["propios"],
            "fallos": len(auditoria["fallos"]),
            "se_cumple": auditoria["se_cumple"],
        },
        "se_cumple": bool(sintesis and det_traza and auditoria["se_cumple"]),
        "enunciado": (
            "La identidad de Morse-Betti, la consistencia "
            "det^*(L_k) <-> tr(L_k^+) y el defecto de Dehn-Sommerville se "
            "cumplen en los diez testigos y en los 188 complejos propios con "
            "n <= 4."
        ),
    }


def ley_cierre(bloque, leyes):
    """``H_UNI_88``: cierre aditivo, determinista y sin ``float``."""
    previas = [ley["se_cumple"] for ley in leyes.values()]
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    return {
        "nombre": "H_UNI_88",
        "sin_float": bool(sin_float),
        "sin_rutas_absolutas": bool(sin_rutas),
        "leyes_ok": bool(all(previas)),
        "se_cumple": bool(sin_float and sin_rutas and all(previas)),
        "enunciado": (
            "El bloque morse_betti_determinante_dehn es aditivo y "
            "determinista, sin float, red, reloj ni rutas absolutas; las "
            "leyes H_UNI_84-H_UNI_87 se cumplen en corpus, controles y "
            "barrido."
        ),
    }


def construir_morse_betti_determinante_dehn():
    """Construye el bloque ``v0.20.0`` sellable del recibo."""
    analisis = _analisis_testigos()
    auditoria = auditoria_exhaustiva(4)
    leyes = {
        "H_UNI_84": ley_morse_betti(analisis),
        "H_UNI_85": ley_pseudo_determinante(analisis),
        "H_UNI_86": ley_dehn_sommerville(analisis),
        "H_UNI_87": ley_sintesis(analisis, auditoria),
    }
    leyes["H_UNI_88"] = ley_cierre(
        {"analisis": analisis, "auditoria": auditoria}, leyes)
    grados_morse = sum(
        len(d["morse_betti"]["vector_critico"]) * 3
        for d in analisis.values())
    pseudo = sum(
        len(d["pseudo_determinante"]["grados"]) for d in analisis.values())
    return {
        "testigos": analisis,
        "auditoria_exhaustiva": auditoria,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "testigos": len(analisis),
            "campos": 3,
            "grados_morse_betti": grados_morse,
            "pseudo_determinantes": pseudo,
            "h_vectores": len(analisis),
            "complejos_propios": auditoria["propios"],
            "leyes": len(leyes),
        },
        "lectura": (
            "El polinomio de Morse-Betti separa la parte perfecta de cada "
            "cuerpo de la torsion entera; el pseudo-determinante mide el "
            "volumen del Laplaciano y su traza recupera L^+; el h-vector "
            "cierra Dehn-Sommerville salvo el defecto exacto h_D = "
            "(-1)^D chi. En rp2 Q^F2 = 0, Q^Q = t y 4 divide a det^*(L_1)."
        ),
    }


__all__ = [
    "testigos",
    "analizar",
    "auditoria_exhaustiva",
    "ley_morse_betti",
    "ley_pseudo_determinante",
    "ley_dehn_sommerville",
    "ley_sintesis",
    "ley_cierre",
    "construir_morse_betti_determinante_dehn",
]
