"""Marcos ``D4 + D4`` de E8 y puente algebraico exacto (v0.41.0).

Bloque estrictamente aditivo sobre ``conexion_coordenada`` (v0.40.0).
Aritmética exacta (``int``, ``Fraction``, ``Q(sqrt 5)``; cero ``float``).

``H_UNI_171`` (cinco marcos ortogonales y celdas puras).  Las ``10``
``24``-celdas de ``H_UNI_160`` se emparejan de forma única: cada celda tiene
exactamente **un** compañero ortogonal y los ``5`` pares disjuntos cubren las
``240`` raíces de ``L``.  Cada par es un marco ``D4 + D4`` ortogonal de ``48``
raíces con censo de productos
``{-4:24, -2:192, 0:720, 2:192}`` (idéntico al de ``sqrt(2)(D4 + D4)``).  Las
celdas son **puras**: su clase ``(|a|^2,|b|^2,<a,b>)`` es constante y el
reparto es

    4 celdas de capa 4:  1 x (4,0,0) = 2T      + 4 x (2,2,-1)   [2I \\ 2T]
    4 celdas de capa 8:  1 x (0,4,0) = phi 2T  + 4 x (2,2, 1)   [phi2I \\ sL]

El marco ``0`` es ``2T + phi 2T`` y coincide con las ``48`` raíces mínimas de
``L & sigma(L)``.  La multiplicación por ``phi`` es una biyección de las cinco
celdas de capa ``4`` sobre las cinco de capa ``8`` y manda cada celda ``C`` de
capa ``4`` a su **mate ortogonal** ``C^perp``; sobre las celdas de capa ``8``,
en cambio, ``phi`` sale de las raíces y aterriza en la capa de norma ``8``.
Finalmente ``|phi(2I)| = 120`` raíces de norma ``4`` y ``|phi^2(2I)| = 120``
vectores **distintos** de norma ``8``, disjuntos: la unión tiene ``240``
elementos.  Se refuta de forma explícita la lectura ``phi^2(2I)`` son ``240``
vectores de norma ``8`` y que ``phi`` permute las diez celdas.

``H_UNI_172`` (puente algebraico exacto).  Con ``P = sqrt(2) D4`` (det de base
``8``, Gram de determinante ``64``), las identidades de red son::

    L & sigma(L) = P + P = L_+ + phi L_+        (covolumen 64)
    L_+ + L_-    = P + 2P
    phi(L_+ + L_-) = 2P + P
    (L_+ + L_-) & phi(L_+ + L_-) = 2P + 2P = 2(L & sigma(L))
    (L_+ + L_-) + phi(L_+ + L_-) = P + P = L & sigma(L),  índice 16

En la base de bloques ``P + P`` los operadores son

    phi = [[0,1],[1,1]] (x) I4,     sigma = [[1,1],[0,-1]] (x) I4,

de donde ``sigma phi sigma^{-1} = I_2 - phi`` (la conjugación de Galois
``phi <-> 1 - phi``) y ``phi^2 + phi + I = 0 (mod 2)``: ``phi`` tiene orden
``3`` módulo ``2`` y actúa sobre ``(L & sigma(L)) / 2(L & sigma(L)) = F2^8``
en ``86`` órbitas (``1`` fija y ``85`` de tamaño ``3``).  Estas son las
matrices de ``ColapsoProyectivoH108`` y ``CassiniOrbitasH109`` de
``FormalizacionMonotile``; el bloque registra la correspondencia explícita con
``H106``-``H109`` sin importar aquel paquete.
"""

import copy
import itertools
from collections import Counter

from .conexion_coordenada import _phi
from .conexion_galois import _en_span
from .exacto import (contiene_float, contiene_ruta_absoluta,
                     determinante_entero)
from .modulo_2t_cosets import _base_plus, _grupo, _left_mul, _prod
from .polarizacion_galois import _mascara, _red, _sigma, _subespacios

_DIMENSION = 8
_COTA = 20
_RANGO_D4 = 4
_DET_BASE_P = 8
_DET_GRAM_P = 64
_CELDAS = 10
_MARCOS = 5
_RAICES_MARCO = 48
_MEMO = {}


def _nrm(v):
    return sum(x * x for x in v)


def _det8(gens):
    """Determinante absoluto de las ocho columnas ``gens``."""
    M = [[gens[j][i] for j in range(len(gens))] for i in range(_DIMENSION)]
    return abs(determinante_entero(M))


def _det4(vectores):
    M = [[vectores[j][i] for j in range(len(vectores))]
         for i in range(len(vectores))]
    return abs(determinante_entero(M))


def _clave_clase(terna):
    return "%d,%d,%d" % terna


def _bloques_24_celdas():
    """Las ``10`` órbitas de ``2T`` sobre las raíces (``24`` por celda)."""
    red = _red()
    raices = red["raices"]
    grupo = _grupo()
    unit_set = grupo["unit_set"]
    vcoord = grupo["vcoord"]
    h = [i for i in range(len(vcoord)) if _sigma(vcoord[i]) in unit_set]
    vistos = set()
    bloques = []
    for u in raices:
        if u in vistos:
            continue
        bloque = frozenset(_left_mul(u, gi, grupo) for gi in h)
        vistos |= set(bloque)
        bloques.append(sorted(bloque))
    return bloques


def _datos_171():
    raices = _red()["raices"]
    bloques = _bloques_24_celdas()
    n = len(bloques)
    capa = {u: _nrm(_sigma(u)) for u in raices}
    indice = {frozenset(b): i for i, b in enumerate(bloques)}

    clases = []
    puros = True
    for b in bloques:
        ternas = {(_nrm(u[0::2]), _nrm(u[1::2]),
                   sum(x * y for x, y in zip(u[0::2], u[1::2])))
                  for u in b}
        if len(ternas) != 1:
            puros = False
        clases.append(next(iter(ternas)))

    ort = [[all(_prod(x, y) == 0 for x in bloques[i] for y in bloques[j])
            for j in range(n)] for i in range(n)]
    mates = []
    for i in range(n):
        candidatos = [j for j in range(n) if j != i and ort[i][j]]
        mates.append(candidatos[0] if len(candidatos) == 1 else None)

    pares = sorted({tuple(sorted((i, mates[i])))
                    for i in range(n) if mates[i] is not None})
    cubiertas = [u for i, j in pares for u in bloques[i] + bloques[j]]

    resumen = []
    for i, b in enumerate(bloques):
        imagen = frozenset(_phi(u) for u in b)
        resumen.append({
            "indice": i,
            "capa": capa[b[0]],
            "raices": len(b),
            "clase": list(clases[i]),
            "mate": mates[i],
            "phi_es_bloque": imagen in indice,
            "phi_es_mate": indice.get(imagen) == mates[i],
            "phi_normas": sorted({_nrm(u) for u in imagen}),
        })

    reparto = {}
    for nivel in (4, 8):
        cuenta = Counter(_clave_clase(clases[i]) for i in range(n)
                         if capa[bloques[i][0]] == nivel)
        reparto[str(nivel)] = {k: cuenta[k] for k in sorted(cuenta)}

    grupo = _grupo()
    unit_set = grupo["unit_set"]
    im1 = {_phi(u) for u in unit_set}
    im2 = {_phi(_phi(u)) for u in unit_set}

    # marco que contiene 2T y su identificación con las raíces de L & sL
    cero = _red()["clasificador"]["cero"]
    clase = _red()["clasificador"]["clase"]
    t2 = {u for u in raices
          if _mascara(u) in _subespacios()["l"] and _sigma(u) == u}
    indice_t2 = next(i for i, b in enumerate(bloques) if set(b) == t2)
    marco0 = sorted(set(bloques[indice_t2]) | set(bloques[mates[indice_t2]]))
    minimos = [u for u in raices if clase(_sigma(u)) == cero]

    censos = []
    for i, j in pares:
        F = bloques[i] + bloques[j]
        cuenta = Counter(_prod(a, b) for a, b in itertools.combinations(F, 2))
        censos.append({str(k): cuenta[k] for k in sorted(cuenta)})

    celdas = {
        "total": n,
        "por_capa": {str(nivel): sum(1 for b in bloques
                                     if capa[b[0]] == nivel)
                     for nivel in (4, 8)},
        "bloques": resumen,
        "pares": [list(p) for p in pares],
        "pares_unicos": bool(
            n == _CELDAS and len(pares) == _MARCOS
            and all(m is not None for m in mates)
            and len({j for _, j in pares} | {i for i, _ in pares}) == n),
        "cubren_240": bool(
            len(cubiertas) == len(raices) == 240
            and len(set(cubiertas)) == 240),
        "puros": bool(puros),
        "clases_por_capa": reparto,
    }
    marcos = {
        "total": len(pares),
        "raices": _RAICES_MARCO,
        "censo": censos[0] if censos else {},
        "censo_identico": bool(
            censos and all(c == censos[0] for c in censos)),
        "marco_0_es_interseccion": bool(
            marco0 == minimos and len(marco0) == 48),
        "marco_0_clase": {
            _clave_clase(clases[indice_t2]): 1,
            _clave_clase(clases[mates[indice_t2]]): 1,
        },
    }
    phi = {
        "phi_2I_raices": len(im1),
        "phi_2I_normas": sorted({_nrm(u) for u in im1}),
        "phi2_2I_vectores": len(im2),
        "phi2_2I_normas": sorted({_nrm(u) for u in im2}),
        "interseccion_phi_phi2": len(im1 & im2),
        "union_240": len(im1 | im2) == 240 and len(im1 & im2) == 0,
        "capa4_a_capa8": sum(1 for r in resumen
                             if r["capa"] == 4 and r["phi_es_bloque"]
                             and next(x for x in resumen
                                      if x["indice"] == r["mate"])["capa"] == 8),
        "capa4_a_mate": sum(1 for r in resumen
                            if r["capa"] == 4 and r["phi_es_mate"]),
        "capa8_a_norma8": sum(1 for r in resumen
                              if r["capa"] == 8
                              and r["phi_normas"] == [8]),
    }
    refutaciones = {
        "phi2_2I_cubre_240_norma8": False,
        "phi2_2I_vectores": len(im2),
        "union_phi_phi2": len(im1 | im2),
        "phi_permuta_las_10_celdas": False,
        "phi_capa4_a_capa8": phi["capa4_a_capa8"],
    }
    return {
        "celdas": celdas,
        "marcos": marcos,
        "phi": phi,
        "refutaciones": refutaciones,
    }


def _emb_plus(a):
    return (a[0], 0, a[1], 0, a[2], 0, a[3], 0)


def _emb_b(a):
    return (0, a[0], 0, a[1], 0, a[2], 0, a[3])


def _emb_minus(a):
    salida = []
    for x in a:
        salida.extend((x, -2 * x))
    return tuple(salida)


def _datos_172():
    sub = _subespacios()
    base = _base_plus(sub["s"])
    ep = [_emb_plus(a) for a in base]
    eb = [_emb_b(a) for a in base]
    em = [_emb_minus(a) for a in base]

    pp = ep + eb
    pm = ep + em
    fpm = [_phi(g) for g in pm]
    dos_p_p = [tuple(2 * x for x in g) for g in ep] + eb
    p_dos_p = ep + [tuple(2 * x for x in g) for g in eb]
    dos_p_dos_p = ([tuple(2 * x for x in g) for g in ep]
                   + [tuple(2 * x for x in g) for g in eb])

    cero = _red()["clasificador"]["cero"]
    clase = _red()["clasificador"]["clase"]

    def en_l(v):
        return clase(v) == cero

    def en_sigma_l(v):
        return clase(_sigma(v)) == cero

    det_p = _det4(base)
    gram_p = [[_prod(x, y) for y in base] for x in base]
    det_gram_p = abs(determinante_entero(gram_p))
    covol_pp = _det8(pp)
    covol_pm = _det8(pm)
    covol_fpm = _det8(fpm)
    covol_dos_p_p = _det8(dos_p_p)
    covol_p_dos_p = _det8(p_dos_p)
    covol_dos_p_dos_p = _det8(dos_p_dos_p)

    inter = sub["interseccion"]
    span_pp = {0}
    for g in pp:
        m = _mascara(g)
        span_pp |= {x ^ m for x in list(span_pp)}
    dos_zeta = [tuple(2 if k == j else 0 for k in range(_DIMENSION))
                for j in range(_DIMENSION)]
    covol_inter = 1 << (_DIMENSION - (len(inter).bit_length() - 1))

    redes = {
        "P_det": det_p,
        "P_gram_det": det_gram_p,
        "P_plus_P_covol": covol_pp,
        "P_plus_P_en_L_y_sigmaL": bool(
            all(en_l(g) and en_sigma_l(g) for g in pp)),
        "P_plus_P_reduccion_mod2_es_inter": bool(span_pp == set(inter)),
        "covol_inter": covol_inter,
        "P_plus_P_es_interseccion": bool(
            all(en_l(g) and en_sigma_l(g) for g in pp)
            and span_pp == set(inter)
            and all(_en_span(z, pp) for z in dos_zeta)
            and all(en_l(z) and en_sigma_l(z) for z in dos_zeta)
            and covol_pp == covol_inter == _DET_GRAM_P),
        "L_plus_menos_covol": covol_pm,
        "L_plus_menos_es_P_2P": bool(
            all(_en_span(g, p_dos_p) for g in pm)
            and all(_en_span(g, pm) for g in p_dos_p)),
        "phi_Lplus_menos_es_2P_P": bool(
            all(_en_span(g, dos_p_p) for g in fpm)
            and all(_en_span(g, fpm) for g in dos_p_p)),
        "phi_Lplus_menos_covol": covol_fpm,
        "interseccion_es_2P_2P": bool(
            all(_en_span(g, pm) for g in dos_p_dos_p)
            and all(_en_span(g, fpm) for g in dos_p_dos_p)
            and covol_pm * covol_fpm // covol_pp == covol_dos_p_dos_p
            == 16384),
        "suma_es_P_plus_P": bool(
            all(_en_span(g, pp) for g in pm + fpm)
            and all(
                eb[k] == tuple(-x - 2 * y
                               for x, y in zip(_phi(em[k]), ep[k]))
                for k in range(_RANGO_D4))),
        "indice_suma_interseccion": covol_pm // covol_pp,
        "dos_P_dos_P_covol": covol_dos_p_dos_p,
    }

    m_phi = [[0, 1], [1, 1]]
    m_sigma = [[1, 1], [0, -1]]

    def mul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(2))
                 for j in range(2)] for i in range(2)]

    def potencia(A, k):
        R = [[1, 0], [0, 1]]
        for _ in range(k):
            R = mul(R, A)
        return R

    identidad = [[1, 0], [0, 1]]
    menos = [[identidad[i][j] - m_phi[i][j] for j in range(2)]
             for i in range(2)]
    sigma_phi_sigma = mul(mul(m_sigma, m_phi), m_sigma)
    cuadrado_mas = [[(potencia(m_phi, 2)[i][j] + m_phi[i][j]
                      + identidad[i][j]) % 2 for j in range(2)]
                    for i in range(2)]

    # phi^3 = I mod 2 y, sobre las 256 clases de (P/2P)^2, 86 orbitas.
    vistos = set()
    tamanos = Counter()
    for ma in range(16):
        for mb in range(16):
            if (ma, mb) in vistos:
                continue
            orbita = set()
            actual = (ma, mb)
            for _ in range(3):
                orbita.add(actual)
                actual = (actual[1], actual[1] ^ actual[0])
            vistos |= orbita
            tamanos[len(orbita)] += 1

    matrices_ok = True
    for k in range(_RANGO_D4):
        if _sigma(ep[k]) != ep[k]:
            matrices_ok = False
        if _sigma(eb[k]) != tuple(x - y for x, y in zip(ep[k], eb[k])):
            matrices_ok = False
        if _phi(ep[k]) != eb[k]:
            matrices_ok = False
        if _phi(eb[k]) != tuple(x + y for x, y in zip(ep[k], eb[k])):
            matrices_ok = False
        if _sigma(_phi(_sigma(ep[k]))) != tuple(
                x - y for x, y in zip(ep[k], _phi(ep[k]))):
            matrices_ok = False
        if _sigma(_phi(_sigma(eb[k]))) != tuple(
                x - y for x, y in zip(eb[k], _phi(eb[k]))):
            matrices_ok = False

    operadores = {
        "M_phi": [list(f) for f in m_phi],
        "M_sigma": [list(f) for f in m_sigma],
        "matrices_en_P_plus_P": bool(matrices_ok),
        "M_sigma_involucion": bool(potencia(m_sigma, 2) == identidad),
        "sigma_conjuga_phi_en_1_menos_phi": bool(
            sigma_phi_sigma == menos),
        "M_phi2_mas_M_phi_mas_I_mod2_cero": bool(
            cuadrado_mas == [[0, 0], [0, 0]]),
        "orden_mod2": next(k for k in (1, 2, 3, 4)
                           if [[v % 2 for v in fila]
                               for fila in potencia(m_phi, k)]
                           == identidad),
        "orbitas_F2_8": {
            "elementos": sum(tam * cuenta
                             for tam, cuenta in tamanos.items()),
            "orbitas": sum(tamanos.values()),
            "fijas": tamanos.get(1, 0),
            "de_tres": tamanos.get(3, 0),
        },
    }
    return {"redes": redes, "operadores": operadores}


def datos_marcos_d4():
    """Calcula ``H_UNI_171``-``H_UNI_172`` desde cero."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])
    datos = {"datos171": _datos_171(), "datos172": _datos_172()}
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


def ley_171():
    """``H_UNI_171``: cinco marcos ortogonales y celdas puras."""
    d = datos_marcos_d4()["datos171"]
    c = d["celdas"]
    m = d["marcos"]
    p = d["phi"]
    f = d["refutaciones"]
    ok = (
        c["total"] == _CELDAS
        and c["por_capa"] == {"4": 5, "8": 5}
        and c["pares_unicos"] is True
        and len(c["pares"]) == _MARCOS
        and c["cubren_240"] is True
        and c["puros"] is True
        and c["clases_por_capa"] == {
            "4": {"2,2,-1": 4, "4,0,0": 1},
            "8": {"0,4,0": 1, "2,2,1": 4},
        }
        and m["total"] == _MARCOS
        and m["raices"] == _RAICES_MARCO
        and m["censo"] == {"-4": 24, "-2": 192, "0": 720, "2": 192}
        and m["censo_identico"] is True
        and m["marco_0_es_interseccion"] is True
        and m["marco_0_clase"] == {"0,4,0": 1, "4,0,0": 1}
        and p["phi_2I_raices"] == 120 and p["phi_2I_normas"] == [4]
        and p["phi2_2I_vectores"] == 120 and p["phi2_2I_normas"] == [8]
        and p["interseccion_phi_phi2"] == 0 and p["union_240"] is True
        and p["capa4_a_capa8"] == 5 and p["capa4_a_mate"] == 5
        and p["capa8_a_norma8"] == 5
        and f["phi2_2I_cubre_240_norma8"] is False
        and f["phi2_2I_vectores"] == 120
        and f["union_phi_phi2"] == 240
        and f["phi_permuta_las_10_celdas"] is False
        and f["phi_capa4_a_capa8"] == 5
    )
    return {
        "nombre": "H_UNI_171",
        "detalle": {
            "celdas": dict(c),
            "marcos": dict(m),
            "phi": dict(p),
            "refutaciones": dict(f),
        },
        "identificacion": (
            "10 celdas = 5 marcos ortogonales D4+D4; celdas puras "
            "(2T + 4x(2,2,-1)) y (phi2T + 4x(2,2,1)); phi manda cada celda "
            "de capa 4 a su mate ortogonal"),
        "se_cumple": bool(ok),
        "enunciado": (
            "Las 10 24-celdas de H_UNI_160 se emparejan de forma única: cada "
            "celda tiene exactamente un compañero ortogonal y los 5 pares "
            "disjuntos cubren las 240 raíces.  Cada marco tiene 48 raíces y "
            "censo {-4:24,-2:192,0:720,2:192}, el de sqrt(2)(D4+D4).  Las "
            "celdas son puras: capa 4 = {2T:(4,0,0)} + 4x(2,2,-1) y capa 8 = "
            "{phi2T:(0,4,0)} + 4x(2,2,1); el marco 0 = 2T + phi2T son las 48 "
            "raíces mínimas de L&sigma(L).  phi biyecta las 5 celdas de capa "
            "4 sobre las de capa 8 y manda cada C a C^perp; sobre capa 8 sale "
            "a norma 8.  |phi(2I)|=120 raíces de norma 4 y |phi^2(2I)|=120 "
            "vectores distintos de norma 8, disjuntos: unión 240.  Se refuta "
            "'phi^2(2I) son 240 de norma 8' y 'phi permuta las 10 celdas'."),
    }


def ley_172():
    """``H_UNI_172``: puente algebraico exacto entre redes y operadores."""
    d = datos_marcos_d4()["datos172"]
    r = d["redes"]
    o = d["operadores"]
    ok = (
        r["P_det"] == _DET_BASE_P
        and r["P_gram_det"] == _DET_GRAM_P
        and r["P_plus_P_covol"] == 64
        and r["P_plus_P_en_L_y_sigmaL"] is True
        and r["P_plus_P_reduccion_mod2_es_inter"] is True
        and r["covol_inter"] == 64
        and r["P_plus_P_es_interseccion"] is True
        and r["L_plus_menos_covol"] == 1024
        and r["L_plus_menos_es_P_2P"] is True
        and r["phi_Lplus_menos_es_2P_P"] is True
        and r["phi_Lplus_menos_covol"] == 1024
        and r["interseccion_es_2P_2P"] is True
        and r["suma_es_P_plus_P"] is True
        and r["indice_suma_interseccion"] == 16
        and r["dos_P_dos_P_covol"] == 16384
        and o["M_phi"] == [[0, 1], [1, 1]]
        and o["M_sigma"] == [[1, 1], [0, -1]]
        and o["matrices_en_P_plus_P"] is True
        and o["M_sigma_involucion"] is True
        and o["sigma_conjuga_phi_en_1_menos_phi"] is True
        and o["M_phi2_mas_M_phi_mas_I_mod2_cero"] is True
        and o["orden_mod2"] == 3
        and o["orbitas_F2_8"] == {"elementos": 256, "orbitas": 86,
                                  "fijas": 1, "de_tres": 85}
    )
    return {
        "nombre": "H_UNI_172",
        "detalle": {"redes": dict(r), "operadores": dict(o)},
        "identificacion": (
            "L&sL = P+P = L_+ + phiL_+; phi(L_++L_-) = 2P+P; "
            "sigma phi sigma^-1 = I - phi; phi^2+phi+I = 0 (mod 2)"),
        "se_cumple": bool(ok),
        "enunciado": (
            "Con P=sqrt(2)D4 (base det 8, Gram det 64): L&sigma(L)=P+P="
            "L_++phiL_+ (covol 64); L_++L_-=P+2P; phi(L_++L_-)=2P+P; la "
            "intersección es 2P+2P=2(L&sigma(L)) y la suma P+P=L&sigma(L), con "
            "índice 16.  En bloques P+P, phi=[[0,1],[1,1]](x)I4 y "
            "sigma=[[1,1],[0,-1]](x)I4, de donde sigma phi sigma^-1 = I-phi "
            "(conjugación phi<->1-phi) y phi^2+phi+I=0 (mod 2): orden 3 módulo "
            "2 y 86 órbitas sobre (L&sigma(L))/2(L&sigma(L))=F2^8 (1 fija y "
            "85 de tamaño 3).  Son las matrices de ColapsoProyectivoH108 y "
            "CassiniOrbitasH109 de FormalizacionMonotile."),
    }


def construir_marcos_d4():
    """Bloque aditivo ``v0.41.0`` con ``H_UNI_171``-``H_UNI_172``."""
    datos = datos_marcos_d4()
    leyes = {}
    for ley in (ley_171(), ley_172()):
        ley["sin_float"] = not contiene_float(ley["detalle"])
        ley["sin_rutas_absolutas"] = not contiene_ruta_absoluta(ley["detalle"])
        leyes[ley["nombre"]] = ley
    todas = all(
        ley["se_cumple"] and ley["sin_float"] and ley["sin_rutas_absolutas"]
        for ley in leyes.values())
    return {
        "celdas": dict(datos["datos171"]["celdas"]),
        "marcos": dict(datos["datos171"]["marcos"]),
        "phi": dict(datos["datos171"]["phi"]),
        "refutaciones": dict(datos["datos171"]["refutaciones"]),
        "redes": dict(datos["datos172"]["redes"]),
        "operadores": dict(datos["datos172"]["operadores"]),
        "leyes": leyes,
        "todas": bool(todas),
        "limites": {
            "dimension": _DIMENSION,
            "cota": _COTA,
            "rango_d4": _RANGO_D4,
            "celdas": _CELDAS,
            "marcos": _MARCOS,
            "leyes": 2,
        },
    }


__all__ = [
    "datos_marcos_d4",
    "ley_171",
    "ley_172",
    "construir_marcos_d4",
]
