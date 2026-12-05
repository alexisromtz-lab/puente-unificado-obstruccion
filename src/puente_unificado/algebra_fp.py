"""Lente 3: algebra sobre F_p y certificado efectivo de Nullstellensatz.

El sistema de paridad ``x_i + x_{i+1} = 1`` se estudia en dos anillos:

* el anillo lineal ``F_p[x_0..x_{n-1}] / (f_1..f_m)``, que mide los grados de
  libertad de la relajacion (dimension = n - rango);
* el anillo booleano ``F_p[x] / (f_1..f_m, x_i^2 - x_i)``, que solo ve las
  asignaciones binarias.  Si no hay ninguna, ``1`` pertenece al ideal y se
  emite un certificado explicito ``sum_j h_j f_j + sum_i q_i (x_i^2-x_i) = 1``.

El certificado se construye con los idempotentes ``delta_a`` de cada punto
binario ``a``: ``delta_a f_j = f_j(a) delta_a``.  Si ``f_j(a) != 0`` se elige
ese ``j`` y se divide por el escalar.  Es exacto, sin busqueda ni suerte.
"""

from itertools import combinations

from .exacto import (
    determinante_mod_p,
    inverso_mod_p,
    rango_mod_p,
    resolver_mod_p,
)
from .sistema import lista_de_mascara

P_BN254 = 21888242871839275222246405745257275088548364400416034343698204186575808495617
P_PEQUENO = 101


# ---------------------------------------------------------------------------
# Polinomios en el anillo booleano (base: mascaras de variables)
# ---------------------------------------------------------------------------

def _norm_bool(poli, p):
    salida = {}
    for mascara, coef in poli.items():
        c = int(coef) % p
        if c:
            salida[int(mascara)] = c
    return salida


def sumar_bool(a, b, p):
    salida = dict(a)
    for mascara, coef in b.items():
        salida[mascara] = (salida.get(mascara, 0) + coef) % p
    return _norm_bool(salida, p)


def escalar_bool(a, c, p):
    c %= p
    if c == 0:
        return {}
    return _norm_bool({m: (v * c) % p for m, v in a.items()}, p)


def multiplicar_bool(a, b, p):
    salida = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = ma | mb
            salida[m] = (salida.get(m, 0) + ca * cb) % p
    return _norm_bool(salida, p)


def evaluar_bool(poli, punto, p):
    """Evalua en un punto binario dado como mascara."""
    total = 0
    for mascara, coef in poli.items():
        if mascara & ~punto == 0:
            total = (total + coef) % p
    return total % p


def _delta_punto(punto, n, p):
    """Idempotente ``prod_{i:a_i=0}(1-x_i) prod_{i:a_i=1} x_i``."""
    ceros = [i for i in range(n) if not ((punto >> i) & 1)]
    poli = {punto: 1}
    for i in ceros:
        # multiplicar por (1 - x_i)
        nuevo = dict(poli)
        for mascara, coef in poli.items():
            m = mascara | (1 << i)
            nuevo[m] = (nuevo.get(m, 0) - coef) % p
        poli = _norm_bool(nuevo, p)
    return poli


def _poli_lineal(instancia, e, p):
    """``f_e = sum_{i in arista} x_i - 1`` en el anillo booleano.

    La arista puede ser un par (C_k, arbol) o una hiperarista ternaria
    (sistema de orden superior): el mismo constructor sirve para ambos.
    """
    terminos = {0: p - 1}
    for i in instancia.aristas[e]:
        terminos[1 << i] = (terminos.get(1 << i, 0) + 1) % p
    return _norm_bool(terminos, p)


# ---------------------------------------------------------------------------
# Polinomios completos (exponentes) y reduccion con cofactores
# ---------------------------------------------------------------------------

def _norm_full(poli, p):
    salida = {}
    for exp, coef in poli.items():
        c = int(coef) % p
        if c:
            exp = tuple(exp)
            salida[exp] = (salida.get(exp, 0) + c) % p
    return {e: c for e, c in salida.items() if c}


def _sumar_full(a, b, p):
    salida = dict(a)
    for exp, coef in b.items():
        salida[exp] = (salida.get(exp, 0) + coef) % p
    return _norm_full(salida, p)


def _escalar_full(a, c, p):
    c %= p
    if c == 0:
        return {}
    return _norm_full({e: (v * c) % p for e, v in a.items()}, p)


def _multiplicar_full(a, b, p):
    salida = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb))
            salida[e] = (salida.get(e, 0) + ca * cb) % p
    return _norm_full(salida, p)


def _bool_a_full(poli, n):
    salida = {}
    for mascara, coef in poli.items():
        exp = tuple(1 if (mascara >> i) & 1 else 0 for i in range(n))
        salida[exp] = coef
    return salida


def reducir_booleano(poli, n, p):
    """Reduce ``poli`` modulo ``x_i^2 - x_i``.

    Devuelve ``(reducido_bool, cofactores)`` tales que

        poli = reducido + sum_i cofactor_i * (x_i^2 - x_i)

    exactamente en ``F_p[x]``.  El algoritmo usa
    ``x_i^e = x_i^(e-1) + x_i^(e-2) (x_i^2 - x_i)``.
    """
    resto = _norm_full(poli, p)
    cofactores = [dict() for _ in range(n)]
    pendientes = [dict(resto)]
    reducido = {}
    while pendientes:
        actual = pendientes.pop()
        for exp, coef in list(actual.items()):
            exp = list(exp)
            i = next((j for j in range(n) if exp[j] >= 2), None)
            if i is None:
                mascara = 0
                for j, e in enumerate(exp):
                    if e:
                        mascara |= 1 << j
                reducido[mascara] = (reducido.get(mascara, 0) + coef) % p
                continue
            e_i = exp[i]
            exp_menos_1 = list(exp)
            exp_menos_1[i] = e_i - 1
            exp_menos_2 = list(exp)
            exp_menos_2[i] = e_i - 2
            termino = {tuple(exp_menos_1): coef}
            pendientes.append(termino)
            cof = cofactores[i]
            clave = tuple(exp_menos_2)
            cof[clave] = (cof.get(clave, 0) + coef) % p
    cofactores = [_norm_full(c, p) for c in cofactores]
    return _norm_bool(reducido, p), cofactores


def _g_i(n, i, p):
    exp2 = tuple(2 if j == i else 0 for j in range(n))
    exp1 = tuple(1 if j == i else 0 for j in range(n))
    return {exp2: 1, exp1: p - 1}


# ---------------------------------------------------------------------------
# Certificado y dimensiones
# ---------------------------------------------------------------------------

def certificado_nullstellensatz(instancia, p):
    """Construye el certificado efectivo o un testigo booleano.

    Devuelve ``{"existe": bool, ...}``.  Cuando existe, incluye ``h`` (los
    coeficientes polinomiales), los cofactores de ``x_i^2-x_i`` y la
    verificacion completa en el anillo de polinomios.
    """
    n = instancia.vertices
    fs = [_poli_lineal(instancia, e, p) for e in range(instancia.m)]
    puntos = list(range(1 << n))
    asignacion = []
    testigo = None
    for punto in puntos:
        elegido = None
        for j, f in enumerate(fs):
            if evaluar_bool(f, punto, p) != 0:
                elegido = j
                break
        if elegido is None:
            testigo = punto
            break
        asignacion.append((punto, elegido))
    if testigo is not None:
        return {
            "existe": False,
            "testigo_mascara": testigo,
            "testigo": [1 if (testigo >> i) & 1 else 0 for i in range(n)],
            "puntos": len(puntos),
            "h": None,
            "cofactores_g": None,
            "identidad_completa": False,
            "verificado": True,
        }
    h = [{} for _ in range(len(fs))]
    for punto, elegido in asignacion:
        delta = _delta_punto(punto, n, p)
        valor = evaluar_bool(fs[elegido], punto, p)
        escala = inverso_mod_p(valor, p)
        h[elegido] = sumar_bool(h[elegido], escalar_bool(delta, escala, p), p)
    # verificacion en el anillo booleano
    s = {}
    for hj, fj in zip(h, fs):
        s = sumar_bool(s, multiplicar_bool(hj, fj, p), p)
    if s != {0: 1}:
        raise ArithmeticError("el certificado booleano no suma 1")
    # verificacion en el anillo completo, con cofactores de x_i^2-x_i
    s_full = {}
    for hj, fj in zip(h, fs):
        s_full = _sumar_full(
            s_full,
            _multiplicar_full(_bool_a_full(hj, n), _bool_a_full(fj, n), p),
            p,
        )
    reducido, cof = reducir_booleano(s_full, n, p)
    if reducido != {0: 1}:
        raise ArithmeticError("la reduccion del certificado no es 1")
    # s_full = 1 + sum cof_i g_i  =>  q_i = -cof_i y
    # sum h_j f_j + sum q_i g_i = 1 exactamente.
    q = [_escalar_full(cof[i], p - 1, p) for i in range(n)]
    correccion = {}
    for i in range(n):
        correccion = _sumar_full(
            correccion,
            _multiplicar_full(q[i], _g_i(n, i, p), p),
            p,
        )
    identidad_completa = _sumar_full(s_full, correccion, p) == {(0,) * n: 1}

    def _empaquetar(poli):
        return [
            {"mascara": m, "coef": c}
            for m, c in sorted(poli.items())
        ]

    def _empaquetar_full(poli):
        terminos = []
        for exp, c in sorted(poli.items()):
            if any(e != 0 for e in exp):
                terminos.append({"exp": list(exp), "coef": c})
        return terminos

    return {
        "existe": True,
        "testigo_mascara": None,
        "testigo": None,
        "puntos": len(puntos),
        "h": [_empaquetar(hj) for hj in h],
        "h_terminos": sum(len(hj) for hj in h),
        "cofactores_g": [_empaquetar_full(c) for c in q],
        "identidad_completa": identidad_completa,
        "verificado": identidad_completa,
        "puntos_por_restriccion": [
            sum(1 for _, j in asignacion if j == k) for k in range(len(fs))
        ],
    }


def dimension_booleana(instancia, p):
    """``dim_Fp F_p[x] / (f_1..f_m, x_i^2-x_i)``."""
    n = instancia.vertices
    fs = [_poli_lineal(instancia, e, p) for e in range(instancia.m)]
    tam = 1 << n
    filas = []
    for f in fs:
        for m in range(tam):
            monomio = {m: 1}
            producto = multiplicar_bool(f, monomio, p)
            fila = [0] * tam
            for mascara, coef in producto.items():
                fila[mascara] = coef
            filas.append(fila)
    rango = rango_mod_p(filas, p) if filas else 0
    return {
        "dim": tam - rango,
        "rango_ideal": rango,
        "dim_anillo": tam,
    }


def _solucion_racional(instancia):
    """Solucion particular exacta sobre Q de A x = 1 (si existe)."""
    from fractions import Fraction

    from .exacto import resolver_fracciones

    sol, info = resolver_fracciones(instancia.matriz_paridad(), instancia.vector_b())
    if sol is None:
        return None, info
    return sol, info


def _bloque_aritmetica(instancia, p):
    A = instancia.matriz_paridad()
    b = instancia.vector_b()
    sol = resolver_mod_p(A, b, p)
    n = instancia.vertices
    dim_lineal = n - sol["rango"] if sol["consistente"] else None
    cert = certificado_nullstellensatz(instancia, p)
    dim_bool = dimension_booleana(instancia, p)
    sol_q, info_q = _solucion_racional(instancia)
    return {
        "p": p,
        "primo": True,
        "rango_lineal": sol["rango"],
        "dim_lineal": dim_lineal,
        "consistente_lineal": sol["consistente"],
        "particular_mod_p": sol["particular"],
        "nulidad_mod_p": sol["nulidad"],
        "solucion_racional": sol_q,
        "rango_racional": info_q.get("rango"),
        "booleano": {
            "satisfacible": not cert["existe"],
            "dim_cociente": dim_bool["dim"],
            "rango_ideal": dim_bool["rango_ideal"],
            "dim_anillo": dim_bool["dim_anillo"],
            "certificado": cert,
        },
    }


def analizar(instancia):
    """Analiza la instancia sobre F_101 y sobre el primo escalar de BN254."""
    pequeno = _bloque_aritmetica(instancia, P_PEQUENO)
    grande = _bloque_aritmetica(instancia, P_BN254)
    # contraste: la relajacion puede ser unica y aun asi no booleana
    relajacion_unica = (
        pequeno["consistente_lineal"]
        and pequeno["dim_lineal"] == 0
        and not pequeno["booleano"]["satisfacible"]
    )
    return {
        "P_PEQUENO": pequeno,
        "P_BN254": grande,
        "relajacion_unica_no_booleana": bool(relajacion_unica),
        "lectura": (
            "La relajacion lineal tiene solucion unica 1/2 en F_p, pero el "
            "sistema booleano es insatisfacible: 1 pertenece al ideal."
            if relajacion_unica
            else "Sin brecha de relajacion: hay asignacion booleana."
        ),
    }
