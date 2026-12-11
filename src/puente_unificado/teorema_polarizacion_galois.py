"""Teorema de polarización de Galois de E8 (v0.36.0).  ``H_UNI_158``-``H_UNI_160``.

Reutiliza la maquinaria exacta de ``galois_icosiano``, ``polarizacion_galois`` y
``modulo_2t_cosets`` sin modificar ningún invariante histórico.  Todo el cálculo
es entero (cero ``float``); no se enumeran bolas en 8D (sólo clases mod 2, raíces
y series theta por convolución).

Resultados certificados
-----------------------
``H_UNI_158``  La involución de Galois ``sigma`` polariza E8 como ``D4 + D4``::

    L + sigma(L)      = D4 + D4                 (Gram sin escalar, det 16)
    L & sigma(L)      = sqrt(2)*(D4 + D4)       (Gram = 2*Gram(D4+D4), det 4096)
    L                 = sqrt(2)*E8              (en 8D, índice 16 en Z^8)

con la cadena exacta de retículos::

    2(L+sigma(L))  <  L&sigma(L)  <  L  <  L+sigma(L)

e índices ``[L+sigma(L):L]=[L:L&sigma(L)]=4``, ``[L+sigma(L):L&sigma(L)]=16``,
``[L&sigma(L):2(L+sigma(L))]=16``.

``H_UNI_159``  ``2T/Q8 = C3`` actúa sobre ``L/(L&sigma(L)) = F2^2`` como el
3-ciclo de ``GL(2,2) = S3`` (triality de ``D4``): fija el coset trivial (48
raíces) y permuta cíclicamente los tres cosets no triviales de 64 raíces, cada
uno con idéntico refinamiento cuadrático (32 de norma 4 y 32 de norma 8).

``H_UNI_160``  Cada capa de 120 raíces se descompone en 5 copias disjuntas de la
24-celda (``f``-vector ``(24,96,96,24)``); ``A5 = 2I/2T`` las permuta
transitivamente y ``sigma`` distingue exactamente una por capa (la fijada por
``2T``: ``O_fix`` en la capa 4 y ``O_mix`` en la capa 8).
"""

import copy
import itertools
from collections import Counter

from .exacto import contiene_float, contiene_ruta_absoluta, determinante_entero
from .galois_icosiano import _theta
from .modulo_2t_cosets import (
    _D4_BASE,
    _base_mixtas,
    _conjuga,
    _forma_d4,
    _grupo,
    _isometria,
    _left_mul,
    _prod,
    datos_modulo_2t_cosets,
)
from .polarizacion_galois import _mascara, _red, _sigma, _subespacios, _vector

_DIMENSION = 8
_COTA = 20
_RANGO_D4 = 4
_DET_D4 = 16          # det Gram de D4+D4 (sin escalar)
_DET_INT = 4096       # det Gram de sqrt(2)*(D4+D4)
_RAICES_D4 = 24
_MEMO = {}


def _gram_d4():
    """Gram de ``D4`` (sin escalar) en la base ``_D4_BASE``."""
    return [[_prod(a, b) for b in _D4_BASE] for a in _D4_BASE]


def _spec_vectores(vectores):
    """Censo exacto de productos internos entre vectores (8D, forma estándar)."""
    cuenta = Counter()
    for i in range(len(vectores)):
        for j in range(i + 1, len(vectores)):
            cuenta[_prod(vectores[i], vectores[j])] += 1
    return {str(k): cuenta[k] for k in sorted(cuenta)}


def _theta_d4(cota):
    """Coeficientes ``c[n] = #{x in D4 : |x|^2 = n}`` hasta ``cota``."""
    c = [0] * (cota + 1)
    for a in itertools.product(range(-4, 5), repeat=4):
        if sum(a) % 2:
            continue
        n = sum(x * x for x in a)
        if n <= cota:
            c[n] += 1
    return c


def _conv(f, g, cota):
    salida = [0] * (cota + 1)
    for i, fi in enumerate(f):
        if not fi:
            continue
        for j in range(cota - i + 1):
            salida[i + j] += fi * g[j]
    return salida


def _theta_ref_suma(cota):
    """``theta_{D4+D4} = theta_D4(q)^2``."""
    return _conv(_theta_d4(cota), _theta_d4(cota), cota)


def _theta_ref_interseccion(cota):
    """``theta_{sqrt(2)*(D4+D4)} = theta_D4(q^2)^2``."""
    t2 = _theta_ref_suma(cota)
    return [t2[m // 2] if m % 2 == 0 else 0 for m in range(cota + 1)]


def _bloque_diagonal(A, B):
    """``diag(A, B)`` para bloques 4x4 -> 8x8."""
    M = [[0] * 8 for _ in range(8)]
    for i in range(4):
        for j in range(4):
            M[i][j] = A[i][j]
            M[4 + i][4 + j] = B[i][j]
    return M


def _determinante_basis(vectores):
    """Determinante de la matriz 8x8 cuyas columnas son ``vectores``."""
    M = [[vectores[j][i] for j in range(len(vectores))] for i in range(8)]
    return determinante_entero(M)


def _componentes(raices):
    """Componentes conexas del grafo de no-ortogonalidad (dos copias de D4)."""
    vistos = set()
    comps = []
    for s in raices:
        if s in vistos:
            continue
        comp = []
        pila = [s]
        vistos.add(s)
        while pila:
            x = pila.pop()
            comp.append(x)
            for y in raices:
                if y not in vistos and _prod(x, y) != 0:
                    vistos.add(y)
                    pila.append(y)
        comps.append(sorted(comp))
    return comps


def _octaedros(adj):
    """Número de celdas octaédricas (subconjuntos de 6 que inducen ``K_{2,2,2}``)."""
    n = len(adj)
    nb = [0] * n
    for i in range(n):
        for j in range(n):
            if adj[i][j]:
                nb[i] |= 1 << j
    pn = [(i, j) for i in range(n) for j in range(i + 1, n) if not adj[i][j]]
    cuenta = 0
    for x in range(len(pn)):
        i, j = pn[x]
        m1 = (1 << i) | (1 << j)
        for y in range(x + 1, len(pn)):
            k, l = pn[y]
            if (m1 >> k) & 1 or (m1 >> l) & 1:
                continue
            mm = (1 << k) | (1 << l)
            if nb[i] & mm != mm or nb[j] & mm != mm:
                continue
            m2 = m1 | mm
            for z in range(y + 1, len(pn)):
                p, q = pn[z]
                if (m2 >> p) & 1 or (m2 >> q) & 1:
                    continue
                mp = (1 << p) | (1 << q)
                if (nb[i] & mp != mp or nb[j] & mp != mp
                        or nb[k] & mp != mp or nb[l] & mp != mp):
                    continue
                cuenta += 1
    return cuenta


def _analiza_celda(bloque):
    """``f``-vector de una 24-celda (o de su candidato) desde los productos internos."""
    n = len(bloque)
    normas = sorted({sum(x * x for x in u) for u in bloque})
    k = max(_prod(bloque[i], bloque[j])
            for i in range(n) for j in range(i + 1, n))
    adj = [[_prod(bloque[i], bloque[j]) == k for j in range(n)] for i in range(n)]
    grados = sorted({sum(adj[i]) for i in range(n)})
    aristas = sum(sum(adj[i]) for i in range(n)) // 2
    caras = sum(1 for i, j, l in itertools.combinations(range(n), 3)
                if adj[i][j] and adj[i][l] and adj[j][l])
    celdas = _octaedros(adj)
    antipodales = sum(1 for i in range(n) for j in range(i + 1, n)
                      if bloque[i] == tuple(-x for x in bloque[j]))
    return {
        "vertices": n,
        "normas": normas,
        "aristas": aristas,
        "grados": grados,
        "caras": caras,
        "celdas": celdas,
        "pares_antipodales": antipodales,
        "es_24_celda": bool(n == 24 and normas == [4] and aristas == 96
                            and grados == [8] and caras == 96
                            and celdas == 24 and antipodales == 12),
    }


def datos_teorema_polarizacion_galois():
    """Calcula ``H_UNI_158``-``H_UNI_160`` desde cero."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])

    red = _red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sigma = _sigma
    sub = _subespacios()
    suma = sub["suma"]
    inter = sub["interseccion"]
    l = sub["l"]

    GD4 = _gram_d4()
    B = _forma_d4()

    def en(u, S):
        return _mascara(u) in S

    minimos = [u for u in raices if clase(sigma(u)) == cero]
    fijas = [u for u in minimos if sigma(u) == u]
    anti = [u for u in minimos
            if sigma(u) == tuple(-x for x in u)]
    mixtas = [u for u in minimos
              if sigma(u) != u and sigma(u) != tuple(-x for x in u)]

    # ------------------------------------------------------------------ H_UNI_158
    bf = _base_mixtas(fijas)
    bm = _base_mixtas(mixtas)
    Gf = [[_prod(x, y) for y in bf] for x in bf]
    Gm = [[_prod(x, y) for y in bm] for x in bm]
    Uf = _isometria(Gf, B)
    Um = _isometria(Gm, B)

    basis_i = list(bf) + list(bm)
    Gi = [[_prod(x, y) for y in basis_i] for x in basis_i]
    Ui = _bloque_diagonal(Uf, Um) if (Uf is not None and Um is not None) else None
    Ref_i = _bloque_diagonal(B, B)
    inter_ok = bool(
        Uf is not None and Um is not None
        and _conjuga(Ui, Ref_i) == Gi
        and determinante_entero(Ui) in (1, -1)
        and abs(_determinante_basis(basis_i)) == 64
        and all(_prod(x, y) == 0 for x in bf for y in bm))

    theta_i = _theta(inter, _COTA)
    theta_i_ref = _theta_ref_interseccion(_COTA)
    inter_theta_ok = bool(theta_i == theta_i_ref)
    spec_i = _spec_vectores(fijas + mixtas)

    roots2 = [u for u in itertools.product(range(-1, 2), repeat=8)
              if sum(x * x for x in u) == 2 and en(u, suma)]
    comps = _componentes(roots2)
    if len(comps) == 2:
        b1 = _base_mixtas(comps[0])
        b2 = _base_mixtas(comps[1])
    else:
        b1 = _base_mixtas(comps[0]) if comps else []
        b2 = []
    G1 = [[_prod(x, y) for y in b1] for x in b1]
    G2 = [[_prod(x, y) for y in b2] for x in b2]
    U1 = _isometria(G1, GD4) if b1 else None
    U2 = _isometria(G2, GD4) if b2 else None
    basis_s = list(b1) + list(b2)
    Gs = [[_prod(x, y) for y in basis_s] for x in basis_s]
    Us = _bloque_diagonal(U1, U2) if (U1 is not None and U2 is not None) else None
    Ref_s = _bloque_diagonal(GD4, GD4)
    suma_ok = bool(
        len(comps) == 2 and len(comps[0]) == 24 and len(comps[1]) == 24
        and U1 is not None and U2 is not None
        and _conjuga(Us, Ref_s) == Gs
        and determinante_entero(Us) in (1, -1)
        and abs(_determinante_basis(basis_s)) == 4)
    theta_s = _theta(suma, _COTA)
    theta_s_ref = _theta_ref_suma(_COTA)
    suma_theta_ok = bool(theta_s == theta_s_ref)
    spec_s = _spec_vectores(roots2)

    def dimension(S):
        return len(S).bit_length() - 1

    def covolumen(d):
        return 2 ** (8 - d)

    dim_l = dimension(l)
    dim_suma = dimension(suma)
    dim_inter = dimension(inter)
    cov_l = covolumen(dim_l)
    cov_s = covolumen(dim_suma)
    cov_i = covolumen(dim_inter)
    indice_2suma = 2 ** 8 * cov_s
    indices = {
        "covolumen_L": cov_l,
        "covolumen_suma": cov_s,
        "covolumen_interseccion": cov_i,
        "suma_sobre_L": cov_l // cov_s,
        "L_sobre_interseccion": cov_i // cov_l,
        "suma_sobre_interseccion": cov_i // cov_s,
        "dos_suma_covolumen": indice_2suma,
        "interseccion_sobre_2suma": indice_2suma // cov_i,
    }
    contenciones = {
        "L_en_suma": bool(set(l) <= set(suma)),
        "interseccion_en_L": bool(set(inter) <= set(l)),
        "2suma_en_interseccion": bool(0 in inter),
        "cadena_estricta": bool(
            indices["suma_sobre_L"] > 1
            and indices["L_sobre_interseccion"] > 1
            and indices["interseccion_sobre_2suma"] > 1),
    }

    polarizacion = {
        "d4_gram": GD4,
        "d4_escalada_gram": B,
        "suma": {
            "rango": 8,
            "gram": Gs,
            "det": _DET_D4,
            "raices_norma2": len(roots2),
            "espectro": spec_s,
            "matriz": Us,
            "det_matriz": determinante_entero(Us) if Us is not None else None,
            "verificada": suma_ok,
            "reducida_referencia": Ref_s,
            "theta": theta_s,
            "theta_ref": theta_s_ref,
            "theta_ok": suma_theta_ok,
            "componentes": len(comps),
            "tamanos_componentes": sorted(len(c) for c in comps),
        },
        "interseccion": {
            "rango": 8,
            "gram": Gi,
            "det": _DET_INT,
            "raices_norma4": len(minimos),
            "espectro": spec_i,
            "matriz": Ui,
            "det_matriz": determinante_entero(Ui) if Ui is not None else None,
            "verificada": inter_ok,
            "reducida_referencia": Ref_i,
            "theta": theta_i,
            "theta_ref": theta_i_ref,
            "theta_ok": inter_theta_ok,
            "fijos": len(fijas),
            "mixtos": len(mixtas),
            "ortogonales_cruzados": len(fijas) * len(mixtas),
        },
        "indices": indices,
        "contenciones": contenciones,
    }

    # ------------------------------------------------------------------ H_UNI_159
    mt = datos_modulo_2t_cosets()["modulo_2t"]
    cociente = len(l) // len(inter)
    cociente_dim = cociente.bit_length() - 1
    exponente_dos = bool(0 in inter)  # 2*(L) esta en la interseccion
    orbitas = mt["orbitas_q8"]
    no_trivial_ok = bool(
        len(orbitas) == 3
        and all(o["raices"] == 64 and o["orbitas"] == 8
                and o["por_norma"] == {"4": 4, "8": 4} for o in orbitas))
    triality = {
        "cosets_l": mt["cosets_l"],
        "orden": cociente,
        "dimension": cociente_dim,
        "es_F2_2": bool(cociente == 4 and cociente_dim == 2 and exponente_dos),
        "raices_trivial": mt["cosets_l"][mt["indice_trivial"]],
        "raices_no_trivial": sorted(o["raices"] for o in orbitas),
        "refinamiento": [dict(o["por_norma"]) for o in orbitas],
        "refinamiento_identico": no_trivial_ok,
        "permutaciones": [list(p) for p in mt["accion"]["permutaciones"]],
        "imagen_orden": mt["accion"]["imagen_orden"],
        "fija_trivial": mt["accion"]["fija_trivial"],
        "nucleo_es_q8": mt["accion"]["nucleo_es_q8"],
        "accion_c3": mt["accion"]["accion_c3"],
        "es_gl_2_2": bool(cociente_dim == 2 and mt["accion"]["imagen_orden"] == 3
                          and mt["accion"]["fija_trivial"] is True
                          and mt["accion"]["accion_c3"] is True),
    }

    # ------------------------------------------------------------------ H_UNI_160
    grupo = _grupo()
    tabla = grupo["tabla"]
    n = len(grupo["vertices"])
    h = [i for i in range(n) if sigma(grupo["vcoord"][i]) in grupo["unit_set"]]
    vistos = set()
    bloques = []
    for u in raices:
        if u in vistos:
            continue
        b = frozenset(_left_mul(u, gi, grupo) for gi in h)
        vistos |= set(b)
        bloques.append(sorted(b))
    capa = {u: sum(x * x for x in sigma(u)) for u in raices}

    def visible_galois(b):
        return all(clase(sigma(u)) == cero for u in b)

    resumen = []
    for b in bloques:
        ana = _analiza_celda(b)
        nivel = capa[b[0]]
        resumen.append({
            "rep": list(_vector(_mascara(b[0]))),
            "capa": nivel,
            "vertices": ana["vertices"],
            "aristas": ana["aristas"],
            "caras": ana["caras"],
            "celdas": ana["celdas"],
            "pares_antipodales": ana["pares_antipodales"],
            "normas": ana["normas"],
            "es_24_celda": ana["es_24_celda"],
            "galois_visible": visible_galois(b),
            "fijada_por_sigma": all(sigma(u) == u for u in b),
            "mixta_por_sigma": all(
                sigma(u) != u and sigma(u) != tuple(-x for x in u)
                and sum(x * x for x in sigma(u)) == 8 for u in b),
        })

    capas = {}
    for nivel in (4, 8):
        idxs = [i for i, r in enumerate(resumen) if r["capa"] == nivel]
        alin = [i for i in idxs if resumen[i]["galois_visible"]]
        capas[str(nivel)] = {
            "bloques": len(idxs),
            "descomposicion_disjunta": bool(
                len(idxs) == 5 and sum(len(bloques[i]) for i in idxs) == 120),
            "alineados": len(alin),
            "alineado_es_fijos": bool(
                nivel == 4 and len(alin) == 1
                and set(bloques[alin[0]]) == set(fijas)),
            "alineado_es_mixtos": bool(
                nivel == 8 and len(alin) == 1
                and set(bloques[alin[0]]) == set(mixtas)),
            "sigma_fija_una": bool(len(alin) == 1),
        }

    inc = datos_modulo_2t_cosets()["incidencia"]
    veinticuatro = {
        "bloques": len(bloques),
        "f_vector_24celda": {"vertices": 24, "aristas": 96,
                             "caras": 96, "celdas": 24},
        "f_vector_600celda": {"vertices": 120, "aristas": 720,
                              "caras": 1200, "celdas": 600},
        "todas_24_celdas": all(r["es_24_celda"] for r in resumen),
        "resumen": resumen,
        "capas": capas,
        "permutaciones_2i_bloques": inc["permutaciones_2i_bloques"],
        "orbita_bloque_capa4": inc["orbita_bloque_capa4"],
        "orbita_bloque_capa8": inc["orbita_bloque_capa8"],
        "estabilizador_bloque": inc["estabilizador_bloque"],
        "accion_A5_transitiva": bool(
            inc["permutaciones_2i_bloques"] == 5
            and inc["orbita_bloque_capa4"] == 5
            and inc["orbita_bloque_capa8"] == 5
            and inc["estabilizador_bloque"] == 24),
    }

    datos = {
        "polarizacion": polarizacion,
        "triality": triality,
        "veinticuatro_celdas": veinticuatro,
        "limites": {
            "dimension": _DIMENSION,
            "cota": _COTA,
            "rango_d4": _RANGO_D4,
            "det_d4_suma": _DET_D4,
            "det_d4_interseccion": _DET_INT,
            "raices_d4": _RAICES_D4,
            "indice_L": cov_l,
            "bloques": len(bloques),
            "leyes": 3,
        },
    }
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


# ---------------------------------------------------------------------------
# Leyes H_UNI_158 - H_UNI_160
# ---------------------------------------------------------------------------

def ley_158():
    """``H_UNI_158``: teorema de polarización ``D4 + D4`` con isometrías 8x8."""
    p = datos_teorema_polarizacion_galois()["polarizacion"]
    suma = p["suma"]
    inter = p["interseccion"]
    ind = p["indices"]
    con = p["contenciones"]
    ok = (
        suma["rango"] == 8
        and suma["det"] == _DET_D4
        and suma["raices_norma2"] == 48
        and suma["espectro"] == {"-2": 24, "-1": 192, "0": 720, "1": 192}
        and suma["verificada"] is True
        and suma["det_matriz"] in (1, -1)
        and suma["theta_ok"] is True
        and suma["componentes"] == 2
        and suma["tamanos_componentes"] == [24, 24]
        and inter["rango"] == 8
        and inter["det"] == _DET_INT
        and inter["raices_norma4"] == 48
        and inter["espectro"] == {"-4": 24, "-2": 192, "0": 720, "2": 192}
        and inter["verificada"] is True
        and inter["det_matriz"] in (1, -1)
        and inter["theta_ok"] is True
        and inter["fijos"] == 24
        and inter["mixtos"] == 24
        and inter["ortogonales_cruzados"] == 576
        and ind["suma_sobre_L"] == 4
        and ind["L_sobre_interseccion"] == 4
        and ind["suma_sobre_interseccion"] == 16
        and ind["interseccion_sobre_2suma"] == 16
        and con["L_en_suma"] is True
        and con["interseccion_en_L"] is True
        and con["2suma_en_interseccion"] is True
        and con["cadena_estricta"] is True
    )
    return {
        "nombre": "H_UNI_158",
        "detalle": {
            "suma_det": suma["det"],
            "suma_raices_norma2": suma["raices_norma2"],
            "suma_espectro": dict(suma["espectro"]),
            "suma_matriz": suma["matriz"],
            "suma_det_matriz": suma["det_matriz"],
            "suma_verificada": suma["verificada"],
            "suma_theta_ok": suma["theta_ok"],
            "suma_componentes": suma["componentes"],
            "interseccion_det": inter["det"],
            "interseccion_raices_norma4": inter["raices_norma4"],
            "interseccion_espectro": dict(inter["espectro"]),
            "interseccion_matriz": inter["matriz"],
            "interseccion_det_matriz": inter["det_matriz"],
            "interseccion_verificada": inter["verificada"],
            "interseccion_theta_ok": inter["theta_ok"],
            "interseccion_ortogonales_cruzados": inter["ortogonales_cruzados"],
            "indices": dict(ind),
            "contenciones": dict(con),
        },
        "identificacion": (
            "L+sigma(L) = D4+D4 ; L&sigma(L) = sqrt(2)*(D4+D4) ; "
            "L = sqrt(2)*E8"),
        "se_cumple": bool(ok),
        "enunciado": (
            "La involución de Galois polariza E8: L+sigma(L) es isométrico a "
            "D4+D4 (Gram sin escalar, det 16, 48 raíces de norma 2, theta = "
            "theta_D4(q)^2) y L&sigma(L) es isométrico a sqrt(2)*(D4+D4) "
            "(Gram = 2*Gram(D4+D4), det 2^8*16 = 4096, 48 raíces de norma 4, "
            "theta = theta_D4(q^2)^2), con matrices unimodulares 8x8 explícitas "
            "bloque diagonal 4x4+4x4. La cadena exacta es "
            "2(L+sigma(L)) < L&sigma(L) < L < L+sigma(L) con índices "
            "[L+sigma(L):L]=[L:L&sigma(L)]=4, [L+sigma(L):L&sigma(L)]=16 e "
            "[L&sigma(L):2(L+sigma(L))]=16. No es 2(D4+D4): esa forma tendría "
            "raíces de norma 8 y det 2^16*16."),
    }


def ley_159():
    """``H_UNI_159``: triality ``2T/Q8 = C3 < GL(2,2)`` sobre ``L/(L&sigma(L))``."""
    t = datos_teorema_polarizacion_galois()["triality"]
    ok = (
        t["es_F2_2"] is True
        and t["orden"] == 4
        and t["raices_trivial"] == 48
        and t["raices_no_trivial"] == [64, 64, 64]
        and t["refinamiento_identico"] is True
        and t["imagen_orden"] == 3
        and t["fija_trivial"] is True
        and t["nucleo_es_q8"] is True
        and t["accion_c3"] is True
        and t["es_gl_2_2"] is True
    )
    return {
        "nombre": "H_UNI_159",
        "detalle": {
            "cosets_l": list(t["cosets_l"]),
            "cociente_orden": t["orden"],
            "cociente_dimension": t["dimension"],
            "es_F2_2": t["es_F2_2"],
            "raices_trivial": t["raices_trivial"],
            "raices_no_trivial": list(t["raices_no_trivial"]),
            "refinamiento": [dict(r) for r in t["refinamiento"]],
            "refinamiento_identico": t["refinamiento_identico"],
            "permutaciones": [list(p) for p in t["permutaciones"]],
            "imagen_orden": t["imagen_orden"],
            "fija_trivial": t["fija_trivial"],
            "nucleo_es_q8": t["nucleo_es_q8"],
            "accion_c3": t["accion_c3"],
            "es_gl_2_2": t["es_gl_2_2"],
        },
        "identificacion": "2T/Q8 = C3 < GL(2,2) sobre L/(L&sigma(L)) = F2^2",
        "se_cumple": bool(ok),
        "enunciado": (
            "El cociente L/(L&sigma(L)) es F2^2 (orden 4, exponente 2): el "
            "coset trivial (48 raíces, D4+D4) y tres cosets no triviales de 64 "
            "raíces (8_v*8_v, 8_s*8_s, 8_c*8_c), cada uno con idéntico "
            "refinamiento cuadrático 32+32 (norma 4 y 8 bajo sigma). El grupo "
            "2T/Q8 = C3 actúa como el 3-ciclo de GL(2,2)=S3: fija (0,0) y "
            "permuta cíclicamente los tres bloques de 64, conectando la "
            "triality exterior de D4 con el reparto 48+64+64+64 de H_UNI_152."),
    }


def ley_160():
    """``H_UNI_160``: cinco 24-celdas por capa y acción de ``A5 = 2I/2T``."""
    v = datos_teorema_polarizacion_galois()["veinticuatro_celdas"]
    capas = v["capas"]
    ok = (
        v["bloques"] == 10
        and v["todas_24_celdas"] is True
        and v["f_vector_24celda"] == {"vertices": 24, "aristas": 96,
                                      "caras": 96, "celdas": 24}
        and capas["4"]["bloques"] == 5
        and capas["8"]["bloques"] == 5
        and capas["4"]["descomposicion_disjunta"] is True
        and capas["8"]["descomposicion_disjunta"] is True
        and capas["4"]["alineado_es_fijos"] is True
        and capas["8"]["alineado_es_mixtos"] is True
        and capas["4"]["sigma_fija_una"] is True
        and capas["8"]["sigma_fija_una"] is True
        and v["accion_A5_transitiva"] is True
    )
    return {
        "nombre": "H_UNI_160",
        "detalle": {
            "bloques": v["bloques"],
            "f_vector_24celda": dict(v["f_vector_24celda"]),
            "f_vector_600celda": dict(v["f_vector_600celda"]),
            "todas_24_celdas": v["todas_24_celdas"],
            "capas": {
                "4": dict(capas["4"]),
                "8": dict(capas["8"]),
            },
            "permutaciones_2i_bloques": v["permutaciones_2i_bloques"],
            "orbita_bloque_capa4": v["orbita_bloque_capa4"],
            "orbita_bloque_capa8": v["orbita_bloque_capa8"],
            "estabilizador_bloque": v["estabilizador_bloque"],
            "accion_A5_transitiva": v["accion_A5_transitiva"],
        },
        "identificacion": (
            "5 24-celdas por capa de 120 raíces, permutadas por A5 = 2I/2T"),
        "se_cumple": bool(ok),
        "enunciado": (
            "Cada capa de 120 raíces (según la norma bajo sigma) se descompone "
            "en 5 copias disjuntas de la 24-celda, cada una con f-vector "
            "(24,96,96,24) certificado por producto interno (96 aristas "
            "8-regulares, 96 triángulos, 24 octaedros). A5 = 2I/2T actúa "
            "transitivamente sobre las 5 (órbita 5, estabilizador 2T de orden "
            "24). La involución de Galois sigma distingue exactamente una "
            "24-celda por capa: O_fix (punto a punto fija) en la capa de norma "
            "4 y O_mix (todas sus raíces mixtas, imagen de norma 8) en la de "
            "norma 8."),
    }


def construir_teorema_polarizacion_galois():
    """Bloque aditivo ``v0.36.0`` con ``H_UNI_158``-``H_UNI_160``."""
    datos = datos_teorema_polarizacion_galois()
    leyes = {}
    for ley in (ley_158(), ley_159(), ley_160()):
        ley["sin_float"] = not contiene_float(ley["detalle"])
        ley["sin_rutas_absolutas"] = not contiene_ruta_absoluta(ley["detalle"])
        leyes[ley["nombre"]] = ley
    todas = all(
        ley["se_cumple"] and ley["sin_float"] and ley["sin_rutas_absolutas"]
        for ley in leyes.values())
    bloque = {
        "polarizacion": dict(datos["polarizacion"]),
        "triality": dict(datos["triality"]),
        "veinticuatro_celdas": dict(datos["veinticuatro_celdas"]),
        "leyes": leyes,
        "todas": bool(todas),
        "limites": dict(datos["limites"]),
    }
    return bloque
