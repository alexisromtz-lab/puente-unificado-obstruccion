"""Intersección exacta, espectro de ``sigma`` y pegado tipo Turyn (v0.44.0).

Bloque estrictamente aditivo sobre ``trialidad_cosets`` (v0.43.0).
Aritmética exacta; cero ``float``.

``H_UNI_177`` (geometría métrica de ``sigma`` sobre todo ``L``).  En esta
representación entera el retículo ``L`` generado por las ``240`` raíces tiene
covolumen ``16``; ``sigma L`` tiene el mismo covolumen y

    L & sigma L = P + P        (det 64, índice 4 en L).

La igualdad se sigue de ``det(L + sigma L) = 4`` y de ``det(L) det(sigma L) =
det(L + sigma L) det(L & sigma L)``.  Los ``8`` generadores son la base de
``P + P``; la intersección contiene exactamente las ``48`` raíces del marco
``0`` y **ninguna raíz extra**.  Sobre los tres cosets no triviales de
``L/(P+P)`` (``64`` raíces cada uno) el espectro de normas de ``sigma`` es
``{4: 32, 8: 32}``; en total ``192 = 96 + 96``: las ``96`` imágenes de norma
``4`` son raíces de ``sigma L \\ L`` y las ``96`` de norma ``8`` no son
raíces.

``H_UNI_178`` (pegado tipo Turyn y ausencia de capa de norma ``4``).  Sea

    Lambda = {(x, y, z) in L^3 : x = y = z mod (P+P),
              x + phi(y) + phi^2(z) in 2L}.

Se verifica en aritmética exacta que ``Lambda`` **no** tiene vectores de norma
``2`` (vacuo: ``L`` no tiene norma ``2``) ni de norma ``4``; su mínimo es
``8``, alcanzado por exactamente ``144`` vectores en tres familias de ``48``:

    (phi(s), s, 0),   (-phi^2(s), 0, s),   (0, -phi(s), s),   s in P+P.

Hay además ``13 056`` vectores de norma ``12`` (tres raíces).  El determinante
es ``2^22`` y la dimensión de la imagen modular es ``6``.  Por tanto ``Lambda``
**no es** el retículo de Leech ``Lambda_24`` (det ``1``, mínimo ``4``) y la
pretendida capa mínima de norma ``4`` está vacía; la construcción de Turyn
requiere otro pegado (desplazamientos semienteros o código ternario).
"""

import copy

from .conexion_coordenada import _phi
from .exacto import (
    contiene_float,
    contiene_ruta_absoluta,
    determinante_entero,
    resolver_cuadrado,
)
from .modulo_2t_cosets import _base_plus
from .polarizacion_galois import _red, _sigma, _subespacios

_DIMENSION = 8
_COTA = 20
_MEMO = {}


def _hnf(filas, n=_DIMENSION):
    """Base triangular entera (HNF por filas) del retículo generado."""
    filas = [list(map(int, f)) for f in filas if any(f)]
    m = len(filas)
    piv = 0
    for c in range(n):
        nz = [i for i in range(piv, m) if filas[i][c] != 0]
        if not nz:
            continue
        while len(nz) > 1:
            nz.sort(key=lambda i: abs(filas[i][c]))
            base = nz[0]
            for i in nz[1:]:
                q = filas[i][c] // filas[base][c]
                filas[i] = [a - q * b
                            for a, b in zip(filas[i], filas[base])]
            nz = [i for i in range(piv, m) if filas[i][c] != 0]
        base = nz[0]
        filas[piv], filas[base] = filas[base], filas[piv]
        if filas[piv][c] < 0:
            filas[piv] = [-x for x in filas[piv]]
        for i in range(m):
            if i != piv and filas[i][c] != 0:
                q = filas[i][c] // filas[piv][c]
                filas[i] = [a - q * b
                            for a, b in zip(filas[i], filas[piv])]
        piv += 1
        if piv == m:
            break
    return [f for f in filas if any(f)]


def _coords(base, v):
    columnas = [[base[j][i] for j in range(len(base))]
                for i in range(_DIMENSION)]
    return resolver_cuadrado(columnas, list(v))


def _en(base, v):
    c = _coords(base, v)
    return c is not None and all(x.denominator == 1 for x in c)


def _par(c):
    return c is not None and all(x.denominator == 1 and x % 2 == 0
                                 for x in c)


def _ep(b):
    return tuple(x for i in range(4) for x in (b[i], 0))


def _eb(b):
    return tuple(x for i in range(4) for x in (0, b[i]))


def _clase_f2(vecs):
    """Dimensión del subespacio de ``F2^8`` generado por ``vecs``."""
    base = []
    for v in vecs:
        w = list(v)
        for b in base:
            piv = next(i for i, x in enumerate(b) if x)
            if w[piv]:
                w = [x ^ y for x, y in zip(w, b)]
        if any(w):
            base.append(w)
            base.sort(key=lambda z: next(i for i, x in enumerate(z) if x))
    return len(base)


def _datos():
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])

    raices = _red()["raices"]
    sub = _subespacios()
    base_p = _base_plus(sub["s"])
    lb = _hnf(raices)
    sb = [list(_sigma(tuple(v))) for v in lb]
    m = [list(_ep(b)) for b in base_p] + [list(_eb(b)) for b in base_p]
    det_l = determinante_entero(lb)
    det_sl = determinante_entero(sb)
    det_m = determinante_entero(m)
    det_suma = determinante_entero(_hnf(lb + sb))
    det_int = det_l * det_sl // det_suma
    indice = det_m // det_l

    m_en_l = all(_en(lb, v) for v in m)
    m_en_sl = all(_en(sb, v) for v in m)
    comunes = [u for u in raices
               if _en(lb, u) and _en(sb, u)]
    extra = [u for u in raices if _en(m, u) and u not in set(comunes)]

    coords_l = {u: _coords(lb, u) for u in raices}
    coords_phi = {u: _coords(lb, _phi(u)) for u in raices}
    coords_phi2 = {u: _coords(lb, _phi(_phi(u))) for u in raices}

    def clave_coset(u):
        q = _coords(m, u)
        clave = []
        for x in q:
            entero = x.numerator // x.denominator
            frac = x - entero
            clave.append(int(frac * 4) % 4)
        return tuple(clave)

    coset_de = {u: clave_coset(u) for u in raices}
    cosets = {}
    for u in raices:
        cosets.setdefault(coset_de[u], []).append(u)
    trivial = (0,) * 8
    orden = sorted(cosets, key=lambda k: (k != trivial, k))
    no_triviales = [k for k in orden if k != trivial]

    def c2(u):
        return tuple(int(x) % 2 for x in coords_l[u])

    por_clase2 = {}
    for u in raices:
        por_clase2.setdefault((coset_de[u], c2(u)), []).append(u)

    # norma 4: una raiz y dos ceros
    singles = 0
    for u in raices:
        if coset_de[u] != trivial:
            continue
        if _par(coords_l[u]):
            singles += 1
        if _par(coords_phi[u]):
            singles += 1
        if _par(coords_phi2[u]):
            singles += 1

    # norma 8: dos raices y un cero
    fam = [0, 0, 0]
    for r in raices:
        cr = coords_l[r]
        for s in raices:
            if coset_de[r] != coset_de[s]:
                continue
            if all((a + b) % 2 == 0
                   for a, b in zip(cr, coords_phi[s])):
                fam[0] += 1
            if all((a + b) % 2 == 0
                   for a, b in zip(cr, coords_phi2[s])):
                fam[1] += 1
            if (coset_de[r] == trivial
                    and coset_de[s] == trivial
                    and all((a + b) % 2 == 0
                            for a, b in zip(coords_phi[r],
                                            coords_phi2[s]))):
                fam[2] += 1

    # norma 12: tres raices (lookup por clase mod 2L)
    triples = 0
    for k in orden:
        R = cosets[k]
        for y in R:
            cy = coords_phi[y]
            for z in R:
                cz = coords_phi2[z]
                req = tuple(int(-(a + b)) % 2 for a, b in zip(cy, cz))
                triples += len(por_clase2.get((k, req), ()))

    # determinante de Lambda por la imagen modular
    generadores = []
    for e in lb:
        ce = _coords(lb, tuple(e))
        c1 = _coords(lb, _phi(tuple(e)))
        c2e = _coords(lb, _phi(_phi(tuple(e))))
        generadores.append(tuple(
            (int(x) + int(y) + int(z)) % 2
            for x, y, z in zip(ce, c1, c2e)))
    for v in m:
        v = list(v)
        generadores.append(c2(tuple(v)))
        generadores.append(tuple(int(x) % 2 for x in _coords(lb, _phi(tuple(v)))))
        generadores.append(tuple(int(x) % 2 for x in _coords(lb, _phi(_phi(tuple(v))))))
    dim_h = _clase_f2(generadores)
    det_lambda = det_l ** 3 * 16 * (2 ** dim_h)

    por_coset = []
    for k in no_triviales:
        R = cosets[k]
        n4 = sum(1 for u in R
                 if sum(x * x for x in _sigma(u)) == 4)
        n8 = sum(1 for u in R
                 if sum(x * x for x in _sigma(u)) == 8)
        por_coset.append({"coset": k, "raices": len(R),
                          "norma4": n4, "norma8": n8})

    sigma_normas = {
        "cosets": len(orden),
        "trivial": 0,
        "tamanos": [len(cosets[k]) for k in orden],
        "no_triviales": por_coset,
        "total": sum(x["raices"] for x in por_coset),
        "norma4": sum(x["norma4"] for x in por_coset),
        "norma8": sum(x["norma8"] for x in por_coset),
        "min": 4,
        "max": 8,
    }

    interseccion = {
        "det_l": det_l,
        "det_sigma_l": det_sl,
        "det_suma": det_suma,
        "det_interseccion": det_int,
        "indice_en_l": indice,
        "generadores": len(m),
        "generadores_lista": [list(v) for v in m],
        "m_en_l": bool(m_en_l),
        "m_en_sigma_l": bool(m_en_sl),
        "es_p_mas_p": bool(det_int == det_m and m_en_l and m_en_sl),
        "raices": len(comunes),
        "normas": {"4": len(comunes)},
        "raices_extra": len(extra),
    }

    turyn = {
        "cosets": len(orden),
        "tamanos": [len(cosets[k]) for k in orden],
        "norma2": 0,
        "norma4": singles,
        "norma8": sum(fam),
        "norma12": triples,
        "minimo": 8 if sum(fam) else (12 if triples else 16),
        "familias": fam,
        "det": det_lambda,
        "dim_h": dim_h,
        "es_leech": False,
        "capa_norma4": singles,
    }

    bloque = {
        "interseccion": interseccion,
        "sigma_normas": sigma_normas,
        "turyn": turyn,
        "refutaciones": {
            "raices_extra_interseccion": len(extra),
            "capa_norma4": singles,
            "norma2": 0,
            "minos_es_leech": False,
            "minimo_8": 8 if sum(fam) else None,
        },
        "limites": {"dimension": 8, "cota": 20, "cosets": 4, "leyes": 2},
    }
    _MEMO["datos"] = bloque
    return copy.deepcopy(bloque)


def _ley_177(d):
    i = d["interseccion"]
    s = d["sigma_normas"]
    ok = (
        i["det_l"] == 16 and i["det_sigma_l"] == 16
        and i["det_suma"] == 4 and i["det_interseccion"] == 64
        and i["indice_en_l"] == 4 and i["generadores"] == 8
        and i["m_en_l"] is True and i["m_en_sigma_l"] is True
        and i["es_p_mas_p"] is True
        and i["raices"] == 48 and i["raices_extra"] == 0
        and s["cosets"] == 4 and s["tamanos"] == [48, 64, 64, 64]
        and len(s["no_triviales"]) == 3
        and all(x["raices"] == 64 and x["norma4"] == 32
                and x["norma8"] == 32 for x in s["no_triviales"])
        and s["total"] == 192
        and s["norma4"] == 96 and s["norma8"] == 96
    )
    return {
        "nombre": "H_UNI_177",
        "identificacion": (
            "L & sigma L = P+P (det 64, indice 4, 8 generadores, 48 raices, "
            "sin raices extra); sigma sobre los 3 cosets no triviales da "
            "{4:32, 8:32} en cada uno (192 = 96 + 96)"),
        "detalle": {"interseccion": dict(i), "sigma_normas": dict(s)},
        "se_cumple": bool(ok),
        "enunciado": (
            "En la representación entera, L tiene covolumen 16, sigma L "
            "también, y det(L + sigma L)=4; por la fórmula del producto, "
            "det(L & sigma L)=16*16/4=64. Como P+P está contenido en ambos y "
            "también tiene det 64, L & sigma L = P+P. La intersección tiene 8 "
            "generadores, contiene exactamente las 48 raíces del marco 0 y "
            "ninguna raíz extra. Sobre los tres cosets no triviales de "
            "L/(P+P) (64 raíces cada uno), sigma produce 32 imágenes de norma "
            "4 y 32 de norma 8; en total 192 = 96 + 96, sin imágenes en L."),
    }


def _ley_178(d):
    t = d["turyn"]
    ok = (
        t["cosets"] == 4 and t["tamanos"] == [48, 64, 64, 64]
        and t["norma2"] == 0 and t["norma4"] == 0
        and t["norma8"] == 144 and t["norma12"] == 13056
        and t["minimo"] == 8
        and t["familias"] == [48, 48, 48]
        and t["det"] == 2 ** 22 and t["dim_h"] == 6
        and t["es_leech"] is False and t["capa_norma4"] == 0
    )
    return {
        "nombre": "H_UNI_178",
        "identificacion": (
            "Lambda={x=y=z mod P+P, x+phi(y)+phi^2(z) in 2L} no tiene norma "
            "2 ni 4; minimo 8 con 144 vectores (3 familias de 48); 13056 de "
            "norma 12; det 2^22; no es Lambda_24"),
        "detalle": {"turyn": dict(t)},
        "se_cumple": bool(ok),
        "enunciado": (
            "El retículo Lambda de pegado tipo Turyn, definido por x=y=z mod "
            "(P+P) y x+phi(y)+phi^2(z) in 2L, no tiene vectores de norma 2 "
            "(vacuo: L no tiene norma 2) ni de norma 4. Su mínimo es 8, "
            "alcanzado por 144 vectores en tres familias de 48: "
            "(phi(s),s,0), (-phi^2(s),0,s), (0,-phi(s),s) con s en P+P. Hay "
            "13056 vectores de norma 12 (tres raíces). Su determinante es "
            "2^22 y la imagen modular tiene dimensión 6. Por tanto no es el "
            "retículo de Leech (det 1, mínimo 4) y la capa mínima de norma 4 "
            "está vacía; el pegado de Turyn requiere desplazamientos "
            "semienteros o un código ternario."),
    }


def construir_turyn_leech():
    """Bloque aditivo ``v0.44.0`` con ``H_UNI_177``-``H_UNI_178``."""
    d = _datos()
    leyes = {}
    for ley in (_ley_177(d), _ley_178(d)):
        ley["sin_float"] = not contiene_float(ley["detalle"])
        ley["sin_rutas_absolutas"] = not contiene_ruta_absoluta(ley["detalle"])
        leyes[ley["nombre"]] = ley
    todas = all(ley["se_cumple"] and ley["sin_float"]
                and ley["sin_rutas_absolutas"] for ley in leyes.values())
    return {
        "interseccion": dict(d["interseccion"]),
        "sigma_normas": dict(d["sigma_normas"]),
        "turyn": dict(d["turyn"]),
        "refutaciones": dict(d["refutaciones"]),
        "leyes": leyes,
        "todas": bool(todas),
        "limites": dict(d["limites"]),
    }


__all__ = [
    "construir_turyn_leech",
]
