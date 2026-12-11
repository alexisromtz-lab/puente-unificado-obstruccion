"""Capas de Galois y 600-celdas (v0.37.0).  ``H_UNI_161``-``H_UNI_164``.

Continúa la torre de forma estrictamente aditiva: reutiliza ``galois_icosiano``,
``polarizacion_galois``, ``modulo_2t_cosets`` y ``teorema_polarizacion_galois``
sin tocar ningún invariante histórico.  Aritmética exacta (``int``, cero
``float``).

Resultados
----------
``H_UNI_161`` (teorema, verificado).  La estratificación de ``E8`` por la norma
de ``sigma`` **es** la construcción icosiana ``E8 = 2I ⊔ phi*2I``: la capa de
norma ``4`` es exactamente ``2I`` (120 raíces) y la de norma ``8`` exactamente
``phi*2I`` (120 raíces); cada capa se parte en ``5`` copias de la 24-celda, y la
24-celda alineada es ``O_fix = 2T`` en la capa ``2I`` y ``O_mix = phi*2T`` en la
capa ``phi*2I``.

``H_UNI_162`` (hechos verificados; refuta una hipótesis).  ``sigma`` fija ``2T``
punto a punto y ``sigma(2T) = 2T``, pero **no** preserva ``2I``: de las 120
imágenes ``sigma(u)``, sólo ``24`` caen en ``2I`` (los de ``2T``) y ``0`` en
``phi*2I``.  Luego ``sigma`` no induce ningún automorfismo de ``A5 = 2I/{+-1}``;
la conjetura del automorfismo exterior es falsa.

``H_UNI_163`` (teorema corregido).  La autodualidad interna de cada 24-celda es
``2 a 1``: cada raíz ``r`` y su antípoda ``-r`` dan el mismo octaedro ecuatorial
``{w : <r,w>=0}`` de 6 raíces, así que las 240 raíces dan ``120`` octaedros
(``12`` por 24-celda), no 240.  Cruce verificado: cada raíz de ``O_fix`` es
ortogonal a las ``24`` de ``O_mix`` y tiene ``24`` vecinos con producto ``+2``
en ``phi*2I``, repartidos ``6+6+6+6`` entre las cuatro 24-celdas no alineadas
(``0 + 6 + 6 + 6 + 6 = 24``), y la relación es simétrica.

``H_UNI_164`` (refutación exacta).  Las identidades propuestas
``5 theta_{L+s(L)} = theta_L + 4 theta_L(q^2)`` y
``5 theta_{L&s(L)} = theta_L(q^2) + 4 theta_L(q^4)`` son **falsas**.  Testigo
exacto: con ``theta_A``, ``theta_B``, ``theta_L`` las series de ``L+sigma(L)``,
``L&sigma(L)`` y ``L``, el residuo ``5 theta_A - theta_L - 4 theta_L(q^2)`` vale
``240`` en ``q^2`` y el residuo ``5 theta_B - theta_L(q^2) - 4 theta_L(q^4)``
vale ``240`` en ``q^4``.
"""

import copy
import itertools
from collections import Counter

from .exacto import contiene_float, contiene_ruta_absoluta
from .galois_icosiano import _theta
from .modulo_2t_cosets import _grupo, _left_mul, _prod
from .polarizacion_galois import _mascara, _red, _sigma, _subespacios, _vector

_DIMENSION = 8
_COTA = 20
_MEMO = {}


def _capas(raices):
    """Separa las 240 raíces por la norma de su imagen de Galois."""
    capa4 = [u for u in raices if sum(x * x for x in _sigma(u)) == 4]
    capa8 = [u for u in raices if sum(x * x for x in _sigma(u)) == 8]
    return capa4, capa8


def _bloques_2t(raices):
    """Diez bloques (24-celdas) como orbitas de ``2T``."""
    grupo = _grupo()
    vcoord = grupo["vcoord"]
    h = [i for i in range(len(vcoord)) if _sigma(vcoord[i]) in grupo["unit_set"]]
    vistos = set()
    bloques = []
    for u in raices:
        if u in vistos:
            continue
        b = frozenset(_left_mul(u, gi, grupo) for gi in h)
        vistos |= set(b)
        bloques.append(sorted(b))
    return bloques, h


def _octaedros_ecuatoriales(bloque):
    """Octaedros ecuatoriales ``{w : <r,w>=0}`` de una 24-celda.

    Devuelve el número de conjuntos distintos (12), el tamaño común (6) y si
    el mapa ``r -> octaedro`` es ``2 a 1`` (``r`` y ``-r`` coinciden).
    """
    n = len(bloque)
    ort = {}
    for i in range(n):
        ort[i] = frozenset(j for j in range(n)
                           if j != i and _prod(bloque[i], bloque[j]) == 0)
    distintos = set(ort.values())
    anti = {}
    for i in range(n):
        objetivo = tuple(-x for x in bloque[i])
        anti[i] = next(j for j in range(n) if bloque[j] == objetivo)
    dos_a_uno = all(ort[i] == ort[anti[i]] for i in range(n))
    return {
        "octaedros": len(distintos),
        "vertices": sorted({len(s) for s in distintos}),
        "es_2_a_1": bool(dos_a_uno),
    }


def _theta_sub2(serie, cota):
    salida = [0] * (cota + 1)
    for n in range(0, cota + 1, 2):
        salida[n] = serie[n // 2]
    return salida


def _theta_sub4(serie, cota):
    salida = [0] * (cota + 1)
    for n in range(0, cota + 1, 4):
        salida[n] = serie[n // 4]
    return salida


def datos_capas_galois_600():
    """Calcula ``H_UNI_161``-``H_UNI_164`` desde cero."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])

    red = _red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sigma = _sigma
    sub = _subespacios()
    l = sub["l"]
    suma = sub["suma"]
    inter = sub["interseccion"]

    grupo = _grupo()
    unit_set = grupo["unit_set"]
    phi_set = grupo["phi_set"]
    vcoord = grupo["vcoord"]
    phicoord = grupo["phicoord"]

    bloques, h = _bloques_2t(raices)
    capa4, capa8 = _capas(raices)

    fijas = [u for u in raices
             if clase(sigma(u)) == cero and sigma(u) == u]
    mixtas = [u for u in raices
              if clase(sigma(u)) == cero and sigma(u) != u
              and sigma(u) != tuple(-x for x in u)]

    # ------------------------------------------------------------------ H_UNI_161
    bloques_2i = [b for b in bloques if all(u in unit_set for u in b)]
    bloques_phi = [b for b in bloques if all(u in phi_set for u in b)]
    conjunto_2t = set(vcoord[i] for i in h)
    conjunto_phi2t = set(phicoord[i] for i in h)
    capas_600 = {
        "capa4": len(capa4),
        "capa8": len(capa8),
        "capa4_es_2I": bool(set(capa4) == unit_set),
        "capa8_es_phi2I": bool(set(capa8) == phi_set),
        "bloques_2I": len(bloques_2i),
        "bloques_phi2I": len(bloques_phi),
        "o_fix": len(fijas),
        "o_mix": len(mixtas),
        "o_fix_es_2T": bool(set(fijas) == conjunto_2t),
        "o_mix_es_phi2T": bool(set(mixtas) == conjunto_phi2t),
        "todos_bloques_homogeneos": bool(
            len(bloques_2i) + len(bloques_phi) == len(bloques)),
    }

    # ------------------------------------------------------------------ H_UNI_162
    imagenes_2i = [sigma(v) for v in vcoord]
    en_2i = sum(1 for s in imagenes_2i if s in unit_set)
    en_phi = sum(1 for s in imagenes_2i if s in phi_set)
    imagenes_phi = [sigma(v) for v in phicoord]
    en_phi_phi = sum(1 for s in imagenes_phi if s in phi_set)
    galois_2i = {
        "sigma_fija_2T": bool(all(sigma(vcoord[i]) == vcoord[i] for i in h)),
        "sigma_2T_estable": bool(
            set(sigma(vcoord[i]) for i in h) == conjunto_2t),
        "imagenes_2I_en_2I": en_2i,
        "imagenes_2I_en_phi2I": en_phi,
        "imagenes_phi2I_en_phi2I": en_phi_phi,
        "sigma_preserva_2I": bool(set(imagenes_2i) == unit_set),
        "sigma_preserva_phi2I": bool(set(imagenes_phi) == phi_set),
        "automorfismo_A5": False,
    }

    # ------------------------------------------------------------------ H_UNI_163
    internos = [_octaedros_ecuatoriales(b) for b in bloques]
    octaedros = {
        "por_bloque": sorted({r["octaedros"] for r in internos}),
        "vertices": sorted({v for r in internos for v in r["vertices"]}),
        "total": sum(r["octaedros"] for r in internos),
        "es_2_a_1": bool(all(r["es_2_a_1"] for r in internos)),
        "bloques": len(bloques),
    }
    bloque_mix = next(b for b in bloques_phi if set(b) == set(mixtas))
    no_alineados_phi = [b for b in bloques_phi if set(b) != set(mixtas)]
    bloque_fix = next(b for b in bloques_2i if set(b) == set(fijas))
    no_alineados_2i = [b for b in bloques_2i if set(b) != set(fijas)]

    def cruce(origen, destino_total, destino_alineado, no_alineados):
        totales = set()
        repartos = set()
        ort_alineado = set()
        for r in origen:
            total = sum(1 for v in destino_total if _prod(r, v) == 2)
            dist = tuple(sorted(sum(1 for v in b if _prod(r, v) == 2)
                                for b in no_alineados))
            ort = sum(1 for v in destino_alineado if _prod(r, v) == 0)
            totales.add(total)
            repartos.add(dist)
            ort_alineado.add(ort)
        return {
            "total": sorted(totales),
            "reparto": [list(x) for x in sorted(repartos)],
            "ortogonal_alineado": sorted(ort_alineado),
        }

    cruce_fix = cruce(fijas, phi_set, mixtas, no_alineados_phi)
    cruce_mix = cruce(mixtas, unit_set, fijas, no_alineados_2i)
    octaedros["cruce_fix"] = cruce_fix
    octaedros["cruce_mix"] = cruce_mix
    octaedros["cruce_simetrico"] = bool(
        cruce_fix["total"] == cruce_mix["total"]
        and cruce_fix["reparto"] == cruce_mix["reparto"])

    # ------------------------------------------------------------------ H_UNI_164
    theta_a = _theta(suma, _COTA)
    theta_b = _theta(inter, _COTA)
    theta_l = _theta(l, _COTA)
    theta_l2 = _theta_sub2(theta_l, _COTA)
    theta_l4 = _theta_sub4(theta_l, _COTA)
    residuo1 = [5 * theta_a[n] - theta_l[n] - 4 * theta_l2[n]
                for n in range(_COTA + 1)]
    residuo2 = [5 * theta_b[n] - theta_l2[n] - 4 * theta_l4[n]
                for n in range(_COTA + 1)]
    theta_datos = {
        "theta_L_mas_sigma": theta_a,
        "theta_L_menos_sigma": theta_b,
        "theta_L": theta_l,
        "residuo_identidad_1": residuo1,
        "residuo_identidad_2": residuo2,
        "identidad_1": False,
        "identidad_2": False,
        "testigo_1_nivel": 2,
        "testigo_1_valor": residuo1[2],
        "testigo_2_nivel": 4,
        "testigo_2_valor": residuo2[4],
    }

    datos = {
        "capas_600": capas_600,
        "galois_2I": galois_2i,
        "octaedros": octaedros,
        "theta": theta_datos,
        "limites": {
            "dimension": _DIMENSION,
            "cota": _COTA,
            "capa4": len(capa4),
            "capa8": len(capa8),
            "bloques": len(bloques),
            "leyes": 4,
        },
    }
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


def ley_161():
    """``H_UNI_161``: las dos capas de norma son ``2I`` y ``phi*2I``."""
    b = datos_capas_galois_600()["capas_600"]
    ok = (
        b["capa4"] == 120 and b["capa8"] == 120
        and b["capa4_es_2I"] is True
        and b["capa8_es_phi2I"] is True
        and b["bloques_2I"] == 5 and b["bloques_phi2I"] == 5
        and b["o_fix"] == 24 and b["o_mix"] == 24
        and b["o_fix_es_2T"] is True
        and b["o_mix_es_phi2T"] is True
        and b["todos_bloques_homogeneos"] is True
    )
    return {
        "nombre": "H_UNI_161",
        "detalle": dict(b),
        "identificacion": "E8 = 2I (norma 4) ⊔ phi*2I (norma 8); O_fix=2T, O_mix=phi*2T",
        "se_cumple": bool(ok),
        "enunciado": (
            "La estratificación de E8 por la norma de sigma es la construcción "
            "icosiana E8 = 2I ⊔ phi*2I: la capa de norma 4 es exactamente 2I "
            "(120 raíces) y la de norma 8 exactamente phi*2I (120 raíces); "
            "cada capa se parte en 5 copias de la 24-celda.  La 24-celda "
            "alineada es O_fix = 2T en la capa 2I y O_mix = phi*2T en phi*2I."),
    }


def ley_162():
    """``H_UNI_162``: ``sigma`` fija ``2T`` pero no preserva ``2I``."""
    g = datos_capas_galois_600()["galois_2I"]
    ok = (
        g["sigma_fija_2T"] is True
        and g["sigma_2T_estable"] is True
        and g["imagenes_2I_en_2I"] == 24
        and g["imagenes_2I_en_phi2I"] == 0
        and g["sigma_preserva_2I"] is False
        and g["automorfismo_A5"] is False
    )
    return {
        "nombre": "H_UNI_162",
        "detalle": dict(g),
        "identificacion": "sigma|2T = id, sigma(2T)=2T, pero sigma(2I) ⊄ 2I",
        "se_cumple": bool(ok),
        "enunciado": (
            "sigma fija 2T punto a punto y sigma(2T)=2T, pero no preserva 2I: "
            "de las 120 imágenes sigma(u) con u en 2I, sólo 24 caen en 2I (los "
            "de 2T) y 0 en phi*2I.  Por tanto sigma no induce ningún "
            "automorfismo de A5 = 2I/{±1}; la conjetura del automorfismo "
            "exterior de A5 es falsa."),
    }


def ley_163():
    """``H_UNI_163``: autodualidad interna ``2 a 1`` e incidencia cruzada."""
    o = datos_capas_galois_600()["octaedros"]
    ok = (
        o["por_bloque"] == [12]
        and o["vertices"] == [6]
        and o["total"] == 120
        and o["es_2_a_1"] is True
        and o["cruce_fix"]["total"] == [24]
        and o["cruce_fix"]["reparto"] == [[6, 6, 6, 6]]
        and o["cruce_fix"]["ortogonal_alineado"] == [24]
        and o["cruce_mix"]["total"] == [24]
        and o["cruce_mix"]["reparto"] == [[6, 6, 6, 6]]
        and o["cruce_simetrico"] is True
    )
    return {
        "nombre": "H_UNI_163",
        "detalle": dict(o),
        "identificacion": "240 raíces -> 120 octaedros ecuatoriales (2 a 1); cruce 0+6+6+6+6",
        "se_cumple": bool(ok),
        "enunciado": (
            "La autodualidad interna de cada 24-celda es 2 a 1: cada raíz r y "
            "su antípoda -r dan el mismo octaedro ecuatorial {w:<r,w>=0} de 6 "
            "raíces; las 240 raíces dan 120 octaedros (12 por 24-celda).  Cada "
            "raíz de O_fix es ortogonal a las 24 de O_mix y tiene 24 vecinos "
            "con producto +2 en phi*2I, repartidos 6+6+6+6 entre las cuatro "
            "24-celdas no alineadas (0+6+6+6+6=24); idéntico al revés."),
    }


def ley_164():
    """``H_UNI_164``: refutación exacta de las identidades modulares."""
    t = datos_capas_galois_600()["theta"]
    ok = (
        t["identidad_1"] is False
        and t["identidad_2"] is False
        and t["testigo_1_valor"] == 240
        and t["testigo_2_valor"] == 240
        and t["residuo_identidad_1"][2] == 240
        and t["residuo_identidad_2"][4] == 240
    )
    return {
        "nombre": "H_UNI_164",
        "detalle": dict(t),
        "identificacion": "refutadas: 5 θ_{L+σL}=θ_L+4θ_L(q²) y 5 θ_{L∩σL}=θ_L(q²)+4θ_L(q⁴)",
        "se_cumple": bool(ok),
        "enunciado": (
            "Las identidades 5 theta_{L+sigma(L)} = theta_L + 4 theta_L(q^2) "
            "y 5 theta_{L&sigma(L)} = theta_L(q^2) + 4 theta_L(q^4) son "
            "falsas.  Con theta_A, theta_B, theta_L las series de L+sigma(L), "
            "L&sigma(L) y L, el residuo 5 theta_A - theta_L - 4 theta_L(q^2) "
            "vale 240 en q^2 y el residuo 5 theta_B - theta_L(q^2) - 4 "
            "theta_L(q^4) vale 240 en q^4."),
    }


def construir_capas_galois_600():
    """Bloque aditivo ``v0.37.0`` con ``H_UNI_161``-``H_UNI_164``."""
    datos = datos_capas_galois_600()
    leyes = {}
    for ley in (ley_161(), ley_162(), ley_163(), ley_164()):
        ley["sin_float"] = not contiene_float(ley["detalle"])
        ley["sin_rutas_absolutas"] = not contiene_ruta_absoluta(ley["detalle"])
        leyes[ley["nombre"]] = ley
    todas = all(
        ley["se_cumple"] and ley["sin_float"] and ley["sin_rutas_absolutas"]
        for ley in leyes.values())
    return {
        "capas_600": dict(datos["capas_600"]),
        "galois_2I": dict(datos["galois_2I"]),
        "octaedros": dict(datos["octaedros"]),
        "theta": dict(datos["theta"]),
        "leyes": leyes,
        "todas": bool(todas),
        "limites": dict(datos["limites"]),
    }
