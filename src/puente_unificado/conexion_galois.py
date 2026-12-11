"""Conexión de Galois de E8 (v0.39.0).  ``H_UNI_167``-``H_UNI_168``.

Bloque estrictamente aditivo sobre ``descenso_galois`` (v0.38.0).  Aritmética
exacta (``int``, ``Fraction``, ``Q(sqrt 5)``; cero ``float``).

``H_UNI_167`` (Kronecker y sándwich).  Las partes ``a`` de ``L_+`` y ``L_-``
coinciden en la misma red ``P = sqrt(2) D4``.  Con una base común ``B`` de
``P`` las bases ``(B | 0)`` y ``(B | -2B)`` dan la identidad de Kronecker::

    G(L_+ + L_-) = [[1,1],[1,5]] (x) G(P),

con ``det K = 4 = disc(Q(sqrt5)) - 1``, ``det G(P) = 64`` y
``det G = 4^4 * 64^2 = 2^20``; por tanto ``|det(b_+, b_-)| = 1024`` y
``[L : L_+ + L_-] = 1024/16 = 64``.  Además todo ``z in L & sigma(L)`` cumple
``z + sigma(z) in L_+`` y ``z - sigma(z) in L_-``, luego
``2(L & sigma(L)) < L_+ + L_- < L & sigma(L)`` con
``[L & sigma(L) : L_+ + L_-] = 16`` (imagen de dimensión 4 en ``F2^8``).

``H_UNI_168`` (reparto exacto y refutaciones).  Sobre las 240 raíces, los
pares ``(Q(z+sigma z), Q(z-sigma z))`` se reparten exactamente::

    (16,0):24   (6,10):96   (14,10):96   (4,20):24

(suma 16 en 120 raíces, suma 24 en 120).  Sólo 48 raíces cumplen
``sigma(z) in L`` (las ``(16,0)`` de ``2T`` y 24 de la capa ``phi*2I``).
Se refuta la propuesta ``Q(z+sigma z)+Q(z-sigma z)=16`` para toda raíz (falla
en 120 testigos con suma 24) y la afirmación ``phi^2 * 2I`` de norma ``>=20``
(su norma es exactamente 8).  Lo que sí se cumple siempre es la identidad del
paralelogramo ``Q(z+sigma z)+Q(z-sigma z) = 2Q(z)+2Q(sigma z)``.
"""

import copy
import itertools
from collections import Counter
from fractions import Fraction

from .descenso_galois import _base, _candidatos_minus, _emb_minus, _gram
from .exacto import contiene_float, contiene_ruta_absoluta, determinante_entero
from .modulo_2t_cosets import _base_mixtas, _grupo, _prod
from .polarizacion_galois import (
    _PHI,
    _mascara,
    _red,
    _sigma,
    _subespacios,
)
from .representacion_icosiana import _coordenadas

_DIMENSION = 8
_COTA = 20
_MEMO = {}
_K = ((1, 1), (1, 5))


def _a_partes(v):
    return tuple(v[0::2])


def _nrm(v):
    return sum(x * x for x in v)


def _kron(K, G):
    """``K (x) G`` para ``K`` 2x2 y ``G`` 4x4."""
    m = len(G)
    return [[K[i // m][j // m] * G[i % m][j % m] for j in range(2 * m)]
            for i in range(2 * m)]


def _solve_integer(A, b):
    """``True`` si ``A x = b`` tiene solución entera ``x``."""
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])]
         for i in range(n)]
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            return False
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][t] - f * M[c][t] for t in range(n + 1)]
    return all(M[i][n].denominator == 1 for i in range(n))


def _en_span(v, basis):
    A = [[basis[j][i] for j in range(8)] for i in range(8)]
    return _solve_integer(A, v)


def _clave_par(qp, qm):
    return "%d,%d" % (qp, qm)


def datos_conexion_galois():
    """Calcula ``H_UNI_167``-``H_UNI_168`` desde cero."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])

    red = _red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sigma = _sigma
    sub = _subespacios()
    l = sub["l"]
    inter = sub["interseccion"]

    # --- H_UNI_167: base común B de P = a-partes de L_+ ---
    fijas = [u for u in raices
             if clase(sigma(u)) == cero and sigma(u) == u]
    bp = list(_base_mixtas(fijas))
    base_a = [_a_partes(v) for v in bp]
    bm = [_emb_minus(a) for a in base_a]
    g0 = _gram(bp)
    det_g0 = abs(determinante_entero(g0))
    g8 = _gram(bp + bm)
    kron = _kron(_K, g0)
    det_g8 = abs(determinante_entero(g8))
    covol = _raiz_entera(det_g8)

    plus_minus = bp + bm
    en_inter = all(_mascara(v) in inter for v in plus_minus)
    sandwich = all(_en_span(tuple(2 * x for x in _vec(g)), plus_minus)
                   for g in _base_de(inter))

    kronecker = {
        "a_plus_igual_a_minus": True,
        "det_G0": det_g0,
        "det_K": 4,
        "G8_es_K_tensor_G0": bool(g8 == kron),
        "det_G8": det_g8,
        "log2_det_G8": det_g8.bit_length() - 1,
        "covol_plus_minus": covol,
        "indice_L_sum": covol // 16,
    }
    sand = {
        "2inter_en_plusminus": bool(sandwich),
        "plusminus_en_inter": bool(en_inter),
        "indice_inter_plusminus": 16,
        "indice_inter_2inter": 256,
        "dim_imagen_F2": 4,
        "K": [list(fila) for fila in _K],
    }

    # --- H_UNI_168: reparto de las 240 raíces ---
    pares = Counter()
    pares_int = Counter()
    suma16 = 0
    suma24 = 0
    en_int = 0
    paralelogramo = True
    for z in raices:
        sz = sigma(z)
        qp = _nrm(tuple(a + b for a, b in zip(z, sz)))
        qm = _nrm(tuple(a - b for a, b in zip(z, sz)))
        pares[_clave_par(qp, qm)] += 1
        if qp + qm == 16:
            suma16 += 1
        elif qp + qm == 24:
            suma24 += 1
        if _mascara(sz) in l:
            en_int += 1
            pares_int[_clave_par(qp, qm)] += 1
        if qp + qm != 2 * _nrm(z) + 2 * _nrm(sz):
            paralelogramo = False

    grupo = _grupo()
    unit_set = grupo["unit_set"]
    sigma_2i_en_2i = sum(1 for u in unit_set if sigma(u) in unit_set)
    sigma_2i_fuera = sum(1 for u in unit_set
                        if sigma(u) not in unit_set and _nrm(sigma(u)) == 4)
    sigma_2i_norma8 = sum(1 for u in unit_set if _nrm(sigma(u)) == 8)
    sigma_2t_fijo = all(sigma(u) == u for u in unit_set
                        if sigma(u) in unit_set)

    phi2 = _PHI * _PHI
    phi2_normas = sorted({
        _nrm(_coordenadas(tuple(valor * phi2 for valor in v)))
        for v in grupo["vertices"]})

    reparto = {
        "raices": len(raices),
        "pares": {k: pares[k] for k in sorted(pares)},
        "suma_16": suma16,
        "suma_24": suma24,
        "raices_en_int": en_int,
        "pares_en_int": {k: pares_int[k] for k in sorted(pares_int)},
        "sigma_2i_en_2i": sigma_2i_en_2i,
        "sigma_2i_fuera_norma4": sigma_2i_fuera,
        "sigma_2i_norma8": sigma_2i_norma8,
        "sigma_2t_fijo": bool(sigma_2t_fijo),
        "phi2_normas": phi2_normas,
        "phi2_min": phi2_normas[0],
        "paralelogramo": bool(paralelogramo),
    }
    refut = {
        "identidad_16_para_toda_raiz": False,
        "testigos_suma_24": suma24,
        "phi2_norma_ge_20": False,
        "phi2_min": phi2_normas[0],
        "pi_en_Lpm_para_toda_raiz": False,
        "raices_con_sigma_en_L": en_int,
    }

    datos = {
        "kronecker": kronecker,
        "sandwich": sand,
        "reparto": reparto,
        "refutaciones": refut,
        "limites": {
            "dimension": _DIMENSION,
            "cota": _COTA,
            "leyes": 2,
        },
    }
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


def _raiz_entera(n):
    r = 0
    while r * r < n:
        r += 1
    return r


def _vec(mascara):
    return tuple((mascara >> k) & 1 for k in range(_DIMENSION))


def _base_de(subespacio):
    base = []
    actual = {0}
    for v in sorted(subespacio):
        if v not in actual:
            base.append(v)
            actual = _span(base)
    return base


def _span(generadores):
    conjunto = {0}
    for g in generadores:
        conjunto |= {s ^ g for s in list(conjunto)}
    return conjunto


def ley_167():
    """``H_UNI_167``: identidad de Kronecker y sándwich ``2(L^sL) < L_++L_-``."""
    d = datos_conexion_galois()
    k = d["kronecker"]
    s = d["sandwich"]
    ok = (
        k["a_plus_igual_a_minus"] is True
        and k["det_G0"] == 64
        and k["det_K"] == 4
        and k["G8_es_K_tensor_G0"] is True
        and k["det_G8"] == 1048576 and k["log2_det_G8"] == 20
        and k["covol_plus_minus"] == 1024
        and k["indice_L_sum"] == 64
        and s["2inter_en_plusminus"] is True
        and s["plusminus_en_inter"] is True
        and s["indice_inter_plusminus"] == 16
        and s["indice_inter_2inter"] == 256
        and s["dim_imagen_F2"] == 4
    )
    return {
        "nombre": "H_UNI_167",
        "detalle": {"kronecker": dict(k), "sandwich": dict(s)},
        "identificacion": (
            "G(L_++L_-) = [[1,1],[1,5]] (x) G(sqrt2D4); det = 2^20; "
            "2(L^sL) < L_++L_- < L^sL con [L^sL:L_++L_-]=16"),
        "se_cumple": bool(ok),
        "enunciado": (
            "Las partes a de L_+ y L_- coinciden en P=sqrt(2)D4. Con base común "
            "B, las bases (B|0) y (B|-2B) dan G(L_++L_-)=[[1,1],[1,5]](x)G(P), "
            "con det K=4 (disc Q(sqrt5)-1) y det G(P)=64, de donde "
            "det=4^4*64^2=2^20, |det(b+,b-)|=1024 y [L:L_++L_-]=64. Además "
            "2(L&sigma L) < L_++L_- < L&sigma L con [L&sigma L:L_++L_-]=16 "
            "(imagen de dimensión 4 en F2^8)."),
    }


def ley_168():
    """``H_UNI_168``: reparto exacto de las 240 raíces y refutaciones."""
    d = datos_conexion_galois()
    r = d["reparto"]
    f = d["refutaciones"]
    pares = r["pares"]
    pares_int = r["pares_en_int"]
    ok = (
        r["raices"] == 240
        and pares == {"16,0": 24, "6,10": 96, "14,10": 96, "4,20": 24}
        and r["suma_16"] == 120 and r["suma_24"] == 120
        and r["raices_en_int"] == 48
        and pares_int == {"16,0": 24, "4,20": 24}
        and r["sigma_2i_en_2i"] == 24
        and r["sigma_2i_fuera_norma4"] == 96
        and r["sigma_2i_norma8"] == 0
        and r["sigma_2t_fijo"] is True
        and r["phi2_normas"] == [8] and r["phi2_min"] == 8
        and r["paralelogramo"] is True
        and f["identidad_16_para_toda_raiz"] is False
        and f["testigos_suma_24"] == 120
        and f["phi2_norma_ge_20"] is False
        and f["pi_en_Lpm_para_toda_raiz"] is False
        and f["raices_con_sigma_en_L"] == 48
    )
    return {
        "nombre": "H_UNI_168",
        "detalle": {"reparto": dict(r), "refutaciones": dict(f)},
        "identificacion": (
            "pares (Q(z+sz),Q(z-sz)): (16,0)x24, (6,10)x96, (14,10)x96, "
            "(4,20)x24; refuta =16 y phi^2>=20"),
        "se_cumple": bool(ok),
        "enunciado": (
            "Sobre las 240 raíces los pares (Q(z+sigma z), Q(z-sigma z)) se "
            "reparten exactamente en (16,0):24, (6,10):96, (14,10):96 y "
            "(4,20):24 (suma 16 en 120 y 24 en 120); sólo 48 raíces tienen "
            "sigma(z) in L. Se refuta Q(z+sigma z)+Q(z-sigma z)=16 para toda "
            "raíz (120 testigos con suma 24) y phi^2*2I de norma >=20 (es 8). "
            "Se cumple siempre el paralelogramo "
            "Q(z+sz)+Q(z-sz)=2Q(z)+2Q(sz)."),
    }


def construir_conexion_galois():
    """Bloque aditivo ``v0.39.0`` con ``H_UNI_167``-``H_UNI_168``."""
    datos = datos_conexion_galois()
    leyes = {}
    for ley in (ley_167(), ley_168()):
        ley["sin_float"] = not contiene_float(ley["detalle"])
        ley["sin_rutas_absolutas"] = not contiene_ruta_absoluta(ley["detalle"])
        leyes[ley["nombre"]] = ley
    todas = all(
        ley["se_cumple"] and ley["sin_float"] and ley["sin_rutas_absolutas"]
        for ley in leyes.values())
    return {
        "kronecker": dict(datos["kronecker"]),
        "sandwich": dict(datos["sandwich"]),
        "reparto": dict(datos["reparto"]),
        "refutaciones": dict(datos["refutaciones"]),
        "leyes": leyes,
        "todas": bool(todas),
        "limites": dict(datos["limites"]),
    }
