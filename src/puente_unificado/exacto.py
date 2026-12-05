"""Aritmetica exacta y utilidades deterministas del Puente Unificado.

Regla de la casa: aqui no existe ``float``.  Todo numero es ``int`` o
``fractions.Fraction``; toda huella es SHA-256 sobre JSON canonico; ningun
recibo contiene reloj, red ni rutas absolutas.
"""

from fractions import Fraction
from itertools import combinations
import hashlib
import json
import math


# ---------------------------------------------------------------------------
# Fracciones y serializacion canonica
# ---------------------------------------------------------------------------

def fr(valor):
    """Convierte un entero o una cadena ``p/q`` en ``Fraction`` exacta."""
    if isinstance(valor, Fraction):
        return valor
    if isinstance(valor, int):
        return Fraction(valor, 1)
    if isinstance(valor, str):
        return Fraction(valor)
    raise TypeError("solo int, str p/q o Fraction: %r" % (valor,))


def fstr(valor):
    """Serializa una fraccion como ``numerador/denominador`` (siempre)."""
    f = fr(valor)
    return "%d/%d" % (f.numerator, f.denominator)


def a_jsonable(obj):
    """Convierte recursivamente Fraction -> ``p/q`` y tuplas -> listas."""
    if isinstance(obj, Fraction):
        return fstr(obj)
    if isinstance(obj, dict):
        return {str(k): a_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [a_jsonable(v) for v in obj]
    if isinstance(obj, bool):
        return obj
    if isinstance(obj, int):
        return obj
    if isinstance(obj, str):
        return obj
    if obj is None:
        return None
    raise TypeError("tipo no serializable: %r" % (type(obj),))


def json_canonico(obj):
    """JSON determinista: claves ordenadas, sin espacios, ASCII puro."""
    return json.dumps(
        a_jsonable(obj),
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
    )


def sha256_texto(texto):
    if not isinstance(texto, str):
        raise TypeError("sha256_texto exige str")
    return hashlib.sha256(texto.encode("utf-8")).hexdigest()


def sellar(cuerpo):
    """Devuelve una copia del diccionario con ``sha256`` autorreferente.

    La huella se calcula sobre el cuerpo *sin* el campo ``sha256``.  Es la
    convencion habitual de recibo autorreferente: el sello no se incluye a si
    mismo, pero cualquier mutacion de un byte del cuerpo cambia la huella.
    """
    if not isinstance(cuerpo, dict):
        raise TypeError("sellar exige dict")
    base = {k: v for k, v in cuerpo.items() if k != "sha256"}
    sello = sha256_texto(json_canonico(base))
    salida = dict(base)
    salida["sha256"] = sello
    return salida


def verificar_sello(cuerpo):
    """Recompone el sello y lo compara con el declarado."""
    if not isinstance(cuerpo, dict) or "sha256" not in cuerpo:
        return False
    declarado = cuerpo["sha256"]
    base = {k: v for k, v in cuerpo.items() if k != "sha256"}
    return sha256_texto(json_canonico(base)) == declarado


def contiene_float(obj):
    """True si en el arbol aparece un ``float`` (incluido ``bool`` falso)."""
    if isinstance(obj, bool):
        return False
    if isinstance(obj, float):
        return True
    if isinstance(obj, dict):
        return any(contiene_float(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return any(contiene_float(v) for v in obj)
    return False


def _texto_tiene_ruta_absoluta(texto):
    marcas = (
        "/" + "Users/",
        "/" + "home/",
        "$" + "HOME",
        "\\" + "Users\\",
        "file" + "://",
    )
    return any(m in texto for m in marcas)


def contiene_ruta_absoluta(obj):
    """True si algun texto del arbol contiene una ruta local prohibida."""
    if isinstance(obj, str):
        return _texto_tiene_ruta_absoluta(obj)
    if isinstance(obj, dict):
        return any(contiene_ruta_absoluta(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return any(contiene_ruta_absoluta(v) for v in obj)
    return False


# ---------------------------------------------------------------------------
# Aritmetica modular y algebra lineal exacta sobre F_p
# ---------------------------------------------------------------------------

def inverso_mod_p(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError("0 no es invertible modulo %d" % p)
    return pow(a, p - 2, p)


def rref_mod_p(matriz, p):
    """Forma escalonada reducida por filas sobre F_p.

    Devuelve ``(A, pivotes, rango)``.  ``A`` es una copia reducida.
    """
    A = [[int(v) % p for v in fila] for fila in matriz]
    m = len(A)
    n = len(A[0]) if m else 0
    pivotes = []
    r = 0
    for c in range(n):
        fila_piv = None
        for i in range(r, m):
            if A[i][c] % p:
                fila_piv = i
                break
        if fila_piv is None:
            continue
        A[r], A[fila_piv] = A[fila_piv], A[r]
        inv = inverso_mod_p(A[r][c], p)
        A[r] = [(v * inv) % p for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] % p:
                factor = A[i][c]
                A[i] = [(a - factor * b) % p for a, b in zip(A[i], A[r])]
        pivotes.append(c)
        r += 1
        if r == m:
            break
    return A, pivotes, r


def rango_mod_p(matriz, p):
    return rref_mod_p(matriz, p)[2]


def determinante_mod_p(matriz, p):
    """Determinante de una matriz cuadrada sobre F_p."""
    n = len(matriz)
    if n == 0:
        return 1 % p
    A = [[int(v) % p for v in fila] for fila in matriz]
    det = 1
    for c in range(n):
        piv = None
        for i in range(c, n):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            return 0
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            det = (-det) % p
        inv = inverso_mod_p(A[c][c], p)
        det = (det * A[c][c]) % p
        for i in range(c + 1, n):
            if A[i][c] % p:
                factor = (A[i][c] * inv) % p
                A[i] = [(a - factor * b) % p for a, b in zip(A[i], A[c])]
    return det % p


def resolver_mod_p(A, b, p):
    """Resuelve ``A x = b`` sobre F_p.

    Devuelve un diccionario con ``consistente``, ``rango``, ``particular``
    (solucion con variables libres a cero) y ``nulidad`` (base del nucleo).
    """
    m = len(A)
    n = len(A[0]) if m else 0
    aumentada = [[int(A[i][j]) % p for j in range(n)] + [int(b[i]) % p]
                 for i in range(m)]
    R, pivotes, rango = rref_mod_p(aumentada, p)
    # Un pivote en la columna aumentada (indice ``n``) delata inconsistencia.
    if n in pivotes:
        return {
            "consistente": False,
            "rango": rango - 1,
            "particular": None,
            "nulidad": [],
            "n": n,
        }
    particular = [0] * n
    for fila, col in enumerate(pivotes):
        particular[col] = R[fila][n] % p
    libres = [j for j in range(n) if j not in pivotes]
    nulidad = []
    for libre in libres:
        v = [0] * n
        v[libre] = 1
        for fila, col in enumerate(pivotes):
            v[col] = (-R[fila][libre]) % p
        nulidad.append(v)
    return {
        "consistente": True,
        "rango": rango,
        "particular": particular,
        "nulidad": nulidad,
        "n": n,
    }


# ---------------------------------------------------------------------------
# Algebra lineal exacta sobre Q (Fractions)
# ---------------------------------------------------------------------------

def rref_fracciones(matriz):
    """RREF exacta sobre Q; devuelve (A, pivotes, rango)."""
    A = [[fr(v) for v in fila] for fila in matriz]
    m = len(A)
    n = len(A[0]) if m else 0
    pivotes = []
    r = 0
    for c in range(n):
        fila_piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                fila_piv = i
                break
        if fila_piv is None:
            continue
        A[r], A[fila_piv] = A[fila_piv], A[r]
        piv = A[r][c]
        A[r] = [v / piv for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                factor = A[i][c]
                A[i] = [a - factor * b for a, b in zip(A[i], A[r])]
        pivotes.append(c)
        r += 1
        if r == m:
            break
    return A, pivotes, r


def resolver_fracciones(A, b):
    """Resuelve ``A x = b`` sobre Q; devuelve (solucion|None, info)."""
    m = len(A)
    n = len(A[0]) if m else 0
    aumentada = [[fr(A[i][j]) for j in range(n)] + [fr(b[i])]
                 for i in range(m)]
    R, pivotes, rango = rref_fracciones(aumentada)
    if n in pivotes:
        return None, {"consistente": False, "rango": rango - 1, "n": n}
    particular = [Fraction(0) for _ in range(n)]
    for fila, col in enumerate(pivotes):
        particular[col] = R[fila][n]
    libres = [j for j in range(n) if j not in pivotes]
    nulidad = []
    for libre in libres:
        v = [Fraction(0) for _ in range(n)]
        v[libre] = Fraction(1)
        for fila, col in enumerate(pivotes):
            v[col] = -R[fila][libre]
        nulidad.append(v)
    return particular, {
        "consistente": True,
        "rango": rango,
        "n": n,
        "nulidad": nulidad,
    }


def resolver_cuadrado(A, b):
    """Resuelve un sistema cuadrado exacto; ``None`` si es singular."""
    n = len(A)
    if n == 0:
        return []
    aumentada = [[fr(A[i][j]) for j in range(n)] + [fr(b[i])]
                 for i in range(n)]
    R, pivotes, rango = rref_fracciones(aumentada)
    if rango < n:
        return None
    return [R[i][n] for i in range(n)]


def determinante_entero(A):
    """Determinante exacto por eliminacion con Fractions (entrada int)."""
    n = len(A)
    if n == 0:
        return 1
    M = [[fr(v) for v in fila] for fila in A]
    det = Fraction(1)
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        det *= M[c][c]
        inv = M[c][c]
        for i in range(c + 1, n):
            if M[i][c] != 0:
                factor = M[i][c] / inv
                M[i] = [a - factor * b for a, b in zip(M[i], M[c])]
    if det.denominator != 1:
        raise ArithmeticError("determinante no entero")
    return det.numerator


# ---------------------------------------------------------------------------
# Programacion lineal exacta por enumeracion de vertices
# ---------------------------------------------------------------------------

def lp_min_vertices(c, A_ub, b_ub):
    """Minimiza ``c . x`` sobre ``A_ub x <= b_ub``.

    Enumera las intersecciones de ``d`` hiperplanos (d = numero de variables),
    se queda con las factibles y devuelve el minimo.  Es exacto y adecuado
    para los poliedros pequenos de este puente (d <= 6).  Devuelve
    ``(optimo, argmin)`` o ``(None, None)`` si no encuentra ningun vertice.
    """
    d = len(c)
    m = len(A_ub)
    if m < d:
        return None, None
    mejor = None
    mejor_x = None
    for indice in combinations(range(m), d):
        Asub = [A_ub[i] for i in indice]
        bsub = [b_ub[i] for i in indice]
        x = resolver_cuadrado(Asub, bsub)
        if x is None:
            continue
        factible = True
        for i in range(m):
            total = sum(fr(A_ub[i][j]) * x[j] for j in range(d))
            if total > fr(b_ub[i]):
                factible = False
                break
        if not factible:
            continue
        valor = sum(fr(c[j]) * x[j] for j in range(d))
        if mejor is None or valor < mejor:
            mejor = valor
            mejor_x = x
    return mejor, mejor_x


def lp_factible(A_ub, b_ub):
    """Devuelve un punto factible o ``None`` (via un objetivo nulo)."""
    d = len(A_ub[0]) if A_ub else 0
    if d == 0:
        return []
    valor, x = lp_min_vertices([0] * d, A_ub, b_ub)
    return x


# ---------------------------------------------------------------------------
# Invariantes de Smith por divisores determinantes
# ---------------------------------------------------------------------------

def _menores(A, k):
    m = len(A)
    n = len(A[0]) if m else 0
    for filas in combinations(range(m), k):
        for cols in combinations(range(n), k):
            yield [[A[i][j] for j in cols] for i in filas]


def invariantes_smith(A):
    """Factores invariantes de Smith via divisores determinantes.

    ``Delta_k`` es el maximo comun divisor de los menores de orden k.
    ``d_k = Delta_k / Delta_{k-1}``.  Se devuelve la lista de factores con
    ceros de rango al final, hasta ``min(m, n)``.
    """
    m = len(A)
    n = len(A[0]) if m else 0
    s = min(m, n)
    delta = [1]
    for k in range(1, s + 1):
        g = 0
        for menor in _menores(A, k):
            g = math.gcd(g, abs(determinante_entero(menor)))
        delta.append(g)
    factores = []
    for k in range(1, s + 1):
        if delta[k - 1] == 0:
            factores.append(0)
        else:
            factores.append(delta[k] // delta[k - 1])
    return {
        "factores": factores,
        "divisores": delta[1:],
        "rango": sum(1 for d in factores if d != 0),
        "torsion": [d for d in factores if d > 1],
    }


def combinar(n, k):
    """Numero de subconjuntos, sin importar ``math.comb`` (3.8+ ok)."""
    if k < 0 or k > n:
        return 0
    return math.comb(n, k)


# ---------------------------------------------------------------------------
# Forma normal de Smith con transformaciones unimodulares
# ---------------------------------------------------------------------------

def _identidad(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def _intercambiar_filas(M, U, i, j):
    if i == j:
        return
    M[i], M[j] = M[j], M[i]
    U[i], U[j] = U[j], U[i]


def _intercambiar_columnas(M, V, i, j):
    if i == j:
        return
    for fila in M:
        fila[i], fila[j] = fila[j], fila[i]
    for fila in V:
        fila[i], fila[j] = fila[j], fila[i]


def _restar_fila(M, U, destino, fuente, q):
    """``fila_destino -= q * fila_fuente``."""
    if q == 0:
        return
    M[destino] = [a - q * b for a, b in zip(M[destino], M[fuente])]
    U[destino] = [a - q * b for a, b in zip(U[destino], U[fuente])]


def _restar_columna(M, V, destino, fuente, q):
    """``col_destino -= q * col_fuente`` (V <- V E)."""
    if q == 0:
        return
    for fila in M:
        fila[destino] -= q * fila[fuente]
    for fila in V:
        fila[destino] -= q * fila[fuente]


def smith_con_transformaciones(A):
    """Calcula ``D = U A V`` con ``U`` y ``V`` unimodulares.

    ``D`` es diagonal con los factores invariantes en la diagonal (los
    ceros al final).  Las transformaciones son operaciones enteras
    elementales, de modo que ``U`` y ``V`` son invertibles sobre ``Z``.
    """
    m = len(A)
    n = len(A[0]) if m else 0
    M = [[int(A[i][j]) for j in range(n)] for i in range(m)]
    U = _identidad(m)
    V = _identidad(n)
    t = 0
    while t < min(m, n):
        # localizar un pivote no nulo en el bloque t..
        pivote = None
        for i in range(t, m):
            for j in range(t, n):
                if M[i][j] != 0:
                    pivote = (i, j)
                    break
            if pivote is not None:
                break
        if pivote is None:
            break
        _intercambiar_filas(M, U, t, pivote[0])
        _intercambiar_columnas(M, V, t, pivote[1])
        while True:
            # limpiar la columna t por debajo
            limpio = True
            for i in range(t + 1, m):
                if M[i][t] != 0:
                    q = M[i][t] // M[t][t]
                    _restar_fila(M, U, i, t, q)
                    if M[i][t] != 0:
                        _intercambiar_filas(M, U, i, t)
                    limpio = False
                    break
            if not limpio:
                continue
            # limpiar la fila t a la derecha
            for j in range(t + 1, n):
                if M[t][j] != 0:
                    q = M[t][j] // M[t][t]
                    _restar_columna(M, V, j, t, q)
                    if M[t][j] != 0:
                        _intercambiar_columnas(M, V, j, t)
                    limpio = False
                    break
            if not limpio:
                continue
            # el pivote debe dividir a todo el bloque restante
            p = abs(M[t][t])
            malo = None
            for i in range(t + 1, m):
                for j in range(t + 1, n):
                    if M[i][j] % p != 0:
                        malo = (i, j)
                        break
                if malo is not None:
                    break
            if malo is None:
                break
            _restar_fila(M, U, t, malo[0], 1)
        if M[t][t] < 0:
            _restar_fila(M, U, t, t, 2)  # multiplica la fila t por -1
        t += 1
    return M, U, V


def multiplicar_matriz(A, B):
    """Producto exacto de matrices de enteros."""
    if not A:
        return []
    n = len(B)
    p = len(B[0]) if n else 0
    m = len(A)
    q = len(A[0])
    if q != n:
        raise ValueError("dimensiones incompatibles")
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(p)]
            for i in range(m)]


def multiplicar_matriz_vector(A, v):
    return [sum(a * b for a, b in zip(fila, v)) for fila in A]


def resolver_entero(A, b):
    """Resuelve ``A x = b`` sobre ``Z``.

    Devuelve una solucion entera ``x`` o ``None`` si no existe.  Usa la
    forma normal de Smith con transformaciones: ``U A V = D``; entonces
    ``A x = b`` equivale a ``D y = U b`` con ``x = V y``.
    """
    m = len(A)
    n = len(A[0]) if m else 0
    if len(b) != m:
        raise ValueError("b tiene longitud incorrecta")
    D, U, V = smith_con_transformaciones(A)
    Ub = multiplicar_matriz_vector(U, b)
    rango = sum(1 for i in range(min(m, n)) if D[i][i] != 0)
    for i in range(rango, m):
        if Ub[i] != 0:
            return None
    y = [0] * n
    for i in range(rango):
        d = D[i][i]
        if Ub[i] % d != 0:
            return None
        y[i] = Ub[i] // d
    x = multiplicar_matriz_vector(V, y)
    # comprobacion final: nunca devolver una solucion falsa
    if multiplicar_matriz_vector(A, x) != list(b):
        return None
    return x


def torsion_de_smith(A):
    """Orden del subgrupo de torsion de ``coker(A)`` via SNF."""
    D, _, _ = smith_con_transformaciones(A)
    factores = []
    for i in range(min(len(A), len(A[0]) if A else 0)):
        d = abs(D[i][i])
        if d > 1:
            factores.append(d)
    orden = 1
    for d in factores:
        orden *= d
    return {"factores": factores, "orden": orden}


# ---------------------------------------------------------------------------
# Simplex exacto con regla de Bland (para LP con variables libres)
# ---------------------------------------------------------------------------

def _reducir(coefs, den):
    """Divide una fila entera por el mcd comun (denominador incluido).

    Mantiene los enteros del tableau tan pequenos como sea posible sin tocar
    su valor racional; devuelve ``(coefs, den)``.
    """
    g = den
    for v in coefs:
        if v:
            g = math.gcd(g, v if v >= 0 else -v)
            if g == 1:
                return coefs, den
    if g > 1:
        return [v // g for v in coefs], den // g
    return coefs, den


def _normalizar_pivote(coefs, den, col):
    """Escala una fila para que la columna ``col`` valga ``1``."""
    p = coefs[col]
    if p < 0:
        coefs = [-v for v in coefs]
        p = -p
        # el denominador tambien cambia de signo: den > 0 siempre
    return _reducir(coefs, p)


def _restar_fila_lp(fila, den, fuente, den_fuente, col):
    """``fila/den -= (fila[col]/den) * fuente/den_fuente``."""
    factor = fila[col]
    if factor == 0:
        return fila, den
    nuevos = [a * den_fuente - factor * b
              for a, b in zip(fila, fuente)]
    return _reducir(nuevos, den * den_fuente)


def _simplex(C, D, basis, cost, permitidas):
    """Maximiza ``cost . x`` sobre el tableau entero ``C, D``.

    ``C[i][j] / D[i]`` es la entrada ``(i, j)`` del tableau (``D[i] > 0``).
    Se trabaja con enteros y un denominador comun por fila: cada pivote es
    una combinacion entera seguida de una sola reduccion por mcd.  La regla
    de Bland garantiza terminacion incluso con degeneracion.
    """
    m = len(C)
    N = len(C[0]) - 1
    costos = [fr(cost[j]) for j in range(N)] + [Fraction(0)]
    dO = 1
    for v in costos:
        dO = dO * v.denominator // math.gcd(dO, v.denominator)
    O = [v.numerator * (dO // v.denominator) for v in costos]
    for i in range(m):
        if O[basis[i]] != 0:
            O, dO = _restar_fila_lp(O, dO, C[i], D[i], basis[i])
    while True:
        entra = None
        for j in range(N):
            if j in permitidas and O[j] > 0:
                entra = j
                break
        if entra is None:
            break
        sale = None
        mnum = mden = None
        for i in range(m):
            ci = C[i]
            if ci[entra] > 0:
                num = ci[N]
                den = ci[entra]
                if sale is None:
                    sale, mnum, mden = i, num, den
                else:
                    izq = num * mden
                    der = mnum * den
                    if izq < der or (izq == der and basis[i] < basis[sale]):
                        sale, mnum, mden = i, num, den
        if sale is None:
            return None  # no acotado
        C[sale], D[sale] = _normalizar_pivote(C[sale], D[sale], entra)
        basis[sale] = entra
        fuente, den_fuente = C[sale], D[sale]
        for i in range(m):
            if i != sale and C[i][entra] != 0:
                C[i], D[i] = _restar_fila_lp(C[i], D[i], fuente, den_fuente,
                                          entra)
        if O[entra] != 0:
            O, dO = _restar_fila_lp(O, dO, fuente, den_fuente, entra)
    return -Fraction(O[N], dO)


def _purgar_artificiales(C, D, basis, n, m):
    """Saca de la base las artificiales (valor 0) y elimina sus columnas.

    Si una fila solo conserva la artificial, es redundante y se elimina.
    Devuelve ``(C, D, basis)`` con ``N = 2n + m`` columnas.
    """
    N_real = 2 * n + m
    basicas = set(basis)
    eliminar = []
    for i in range(m):
        if basis[i] >= N_real:
            entra = None
            for j in range(N_real):
                if C[i][j] != 0 and j not in basicas:
                    entra = j
                    break
            if entra is None:
                eliminar.append(i)
                continue
            basicas.discard(basis[i])
            C[i], D[i] = _normalizar_pivote(C[i], D[i], entra)
            basis[i] = entra
            basicas.add(entra)
            fuente, den_fuente = C[i], D[i]
            for k in range(m):
                if k != i and C[k][entra] != 0:
                    C[k], D[k] = _restar_fila_lp(C[k], D[k], fuente,
                                              den_fuente, entra)
    C_new = []
    D_new = []
    basis_new = []
    for i in range(m):
        if i in eliminar:
            continue
        fila = C[i][:N_real] + [C[i][-1]]
        coefs, den = _reducir(fila, D[i])
        C_new.append(coefs)
        D_new.append(den)
        basis_new.append(basis[i])
    return C_new, D_new, basis_new


def lp_max(c, A, b):
    """Maximiza ``c . x`` con ``A x <= b`` y ``x`` libre.

    Devuelve ``(optimo, x)`` o ``(None, None)`` si es infactible o no
    acotado.  Variables libres via ``x = u - v``; fase I con artificiales
    y purga exacta antes de la fase II.  El tableau es entero (un
    denominador comun por fila), de modo que ningun pivote usa ``float``.
    """
    n = len(c)
    m = len(A)
    if m == 0:
        if all(fr(v) <= 0 for v in c):
            return Fraction(0), [Fraction(0)] * n
        return None, None
    N = 2 * n + m + m
    C = []
    D = []
    for i in range(m):
        fila = [fr(A[i][j]) for j in range(n)] + [fr(b[i])]
        den = 1
        for v in fila:
            den = den * v.denominator // math.gcd(den, v.denominator)
        entera = [v.numerator * (den // v.denominator) for v in fila]
        base = entera[:n]
        rhs = entera[n]
        fila = base + [-v for v in base] + [0] * m + [0] * m + [rhs]
        if rhs >= 0:
            fila[2 * n + i] = 1
            fila[2 * n + m + i] = 1
        else:
            fila = [-v for v in fila]
            fila[2 * n + i] = -1
            fila[2 * n + m + i] = 1
        C.append(fila)
        D.append(1)
    basis = [2 * n + m + i for i in range(m)]

    cost1 = [Fraction(0)] * (2 * n + m) + [Fraction(-1)] * m
    # las artificiales no pueden volver a entrar: suma artificial estricta
    valor1 = _simplex(C, D, basis, cost1, set(range(2 * n + m)))
    if valor1 is None or valor1 != 0:
        return None, None

    C, D, basis = _purgar_artificiales(C, D, basis, n, m)
    cost2 = [fr(v) for v in c] + [-fr(v) for v in c] + \
            [Fraction(0)] * m
    valor2 = _simplex(C, D, basis, cost2, set(range(2 * n + m)))
    if valor2 is None:
        return None, None
    x = [Fraction(0)] * n
    for i in range(len(basis)):
        col = basis[i]
        valor = Fraction(C[i][-1], D[i])
        if col < n:
            x[col] += valor
        elif col < 2 * n:
            x[col - n] -= valor
    return valor2, x


def lp_min(c, A, b):
    """Minimiza ``c . x`` con ``A x <= b`` y ``x`` libre."""
    valor, x = lp_max([-fr(v) for v in c], A, b)
    if valor is None:
        return None, None
    return -valor, x
