"""Modulo ``2T`` y cosets de ``L`` en aritmetica exacta (``v0.35.0``).

Bloque aditivo sobre ``v0.34.0``.  Alli se certifico que ``2T = 2I ^ sigma(2I)``
tiene orden ``24`` y actua sobre las ``240`` raices de ``L`` en ``10`` orbitas de
tamano ``24``; que ``L_+ = L ^ ker(sigma - I)`` aporta ``24`` raices de norma
``4`` con Gram de determinante ``64``; y que las ``48`` raices minimas de
``L ^ sigma(L)`` son ``24`` fijas y ``24`` mixtas.  Este bloque lee la
estructura algebraica que esos numeros dejaron a la vista.

* ``H_UNI_155`` (**isometria exacta ``sqrt 2 * D4``**).  La matriz de Gram de
  ``L_+`` es integral equivalente a ``2 * Gram(D4)`` mediante una matriz
  unimodular explicita ``U`` (``det U = -1``, ``U^T (2 Gram D4) U = Gram L_+``).
  El subretículo ``M`` generado por la segunda orbita ``O_mix`` de las ``24``
  raices mixtas tiene rango ``4``, lo genera integramente y es tambien
  isometrico a ``sqrt 2 * D4`` con otro certificado unimodular explicito
  (``det U = 1``).  Las tres formas comparten exactamente el censo de pares del
  sistema de raices ``D4``: ``96`` pares con producto ``2`` (adyacentes), ``72``
  ortogonales, ``96`` con producto ``-2`` y ``12`` antipodales (producto
  ``-4``), ``276`` pares en total, y ``24`` raices de norma ``4``.
* ``H_UNI_156`` (**accion de ``2T / Q8 = C3`` y descomposicion en ``Q8``**).
  El subgrupo ``Q8 < 2T`` formado por los elementos de orden ``1, 2, 4`` tiene
  orden ``8``, es normal y ``2T / Q8`` es ciclico de orden ``3``.  ``2T`` fija
  el coset trivial ``C_0 = L ^ sigma(L)`` de ``L / (L ^ sigma(L))`` y permuta
  ciclicamente ``{C_1, C_2, C_3}``; el nucleo de esa accion es exactamente
  ``Q8``.  ``Q8`` estabiliza cada ``C_i`` (``i = 1, 2, 3``) y parte sus ``64``
  raices en ``8`` orbitas de tamano ``8`` (``4`` de norma ``4`` y ``4`` de
  norma ``8`` bajo ``sigma``).  Sobre ``C_0`` da ``6`` orbitas de tamano ``8``
  (``3 + 3``).
* ``H_UNI_157`` (**incidencia ``5 x 4`` entre ``2I / 2T`` y ``L / (L ^
  sigma(L))``**).  Las ``120`` raices de cada capa (norma ``4`` y norma ``8``
  bajo ``sigma``) se parten en las ``5`` orbitas de ``2T`` de tamano ``24``;
  ``2I`` permuta esas ``5`` orbitas transitivamente con estabilizador ``24``,
  de modo que son los ``5`` cosets de ``2I / 2T``.  En cada capa una orbita cae
  integramente en ``C_0`` (``(24, 0, 0, 0)``; es ``O_fix`` en la capa de norma
  ``4`` y ``O_mix`` en la de norma ``8``) y las otras cuatro se reparten
  ``(0, 8, 8, 8)`` sobre ``C_1, C_2, C_3``, es decir ``32 + 32 + 32``.  La
  matriz ``5 x 4`` de interseccion tiene columnas ``(24, 32, 32, 32)``.

Todo con ``int``, ``Fraction`` y ``Q(sqrt 5)``; sin ``float``, red, reloj ni
rutas absolutas.  No se enumeran bolas en 8D: solo se usan las ``240`` raices,
las mascaras de paridad (``2^8``) y la tabla de ``2I``.  Los conteos de raices,
orbitas y pares son invariantes exactos.
"""

import copy
import itertools
from collections import Counter
from fractions import Fraction

from .exacto import (contiene_float, contiene_ruta_absoluta,
                     determinante_entero)
from .polarizacion_galois import (_PHI, _mascara, _red, _sigma, _subespacios,
                                  _vector)
from .representacion_icosiana import _coordenadas, datos_grupo

_DIMENSION = 8
_COTA = 20
_RANGO_D4 = 4
_DET_D4 = 64
_RAICES_D4 = 24
_ORDEN_2T = 24
_ORDEN_Q8 = 8
_ORDEN_C3 = 3
_BLOQUES = 10
_CAPAS = (4, 8)
_D4_BASE = ((1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1))
_MEMO = {}
_CACHE = []


# ---------------------------------------------------------------------------
# Utilidades aritmeticas exactas
# ---------------------------------------------------------------------------

def _prod(x, y):
    return sum(a * b for a, b in zip(x, y))


def _forma_d4():
    """``2 * Gram(D4)`` en la base estandar de ``D4``."""
    return [[2 * _prod(a, b) for b in _D4_BASE] for a in _D4_BASE]


def _bnorm(x, G):
    n = len(G)
    return sum(x[i] * G[i][j] * x[j] for i in range(n) for j in range(n))


def _bpair(x, y, G):
    n = len(G)
    return sum(x[i] * G[i][j] * y[j] for i in range(n) for j in range(n))


def _raices_forma(G, radio=3):
    """Vectores enteros de norma ``4`` para la forma ``G``."""
    salida = []
    for x in itertools.product(range(-radio, radio + 1), repeat=len(G)):
        if _bnorm(x, G) == 4:
            salida.append(tuple(x))
    return salida


def _espectro(raices, G):
    """Censo ``producto interno -> numero de pares`` del sistema de raices."""
    cuenta = Counter()
    for i in range(len(raices)):
        for j in range(i + 1, len(raices)):
            cuenta[_bpair(raices[i], raices[j], G)] += 1
    return {str(k): cuenta[k] for k in sorted(cuenta)}


def _det_entero(M):
    return determinante_entero([list(fila) for fila in M])


def _transpuesta(M):
    return [[M[j][i] for j in range(len(M))] for i in range(len(M[0]))]


def _mm(P, Q):
    return [[sum(P[i][k] * Q[k][j] for k in range(len(Q)))
             for j in range(len(Q[0]))] for i in range(len(P))]


def _conjuga(U, G):
    """``U^T G U``."""
    return _mm(_mm(_transpuesta(U), G), U)


def _isometria(A, B):
    """Matriz unimodular ``U`` con ``U^T B U = A`` (o ``None``)."""
    por_norma = {}
    for v in itertools.product(range(-3, 4), repeat=len(B)):
        por_norma.setdefault(_bnorm(v, B), []).append(v)
    columnas = [por_norma.get(A[i][i], []) for i in range(len(A))]
    if any(not col for col in columnas):
        return None
    for u0 in columnas[0]:
        for u1 in columnas[1]:
            if _bpair(u0, u1, B) != A[0][1]:
                continue
            for u2 in columnas[2]:
                if (_bpair(u0, u2, B) != A[0][2]
                        or _bpair(u1, u2, B) != A[1][2]):
                    continue
                for u3 in columnas[3]:
                    if not (_bpair(u0, u3, B) == A[0][3]
                            and _bpair(u1, u3, B) == A[1][3]
                            and _bpair(u2, u3, B) == A[2][3]
                            and _bpair(u3, u3, B) == A[3][3]):
                        continue
                    U = [[u0[i], u1[i], u2[i], u3[i]]
                         for i in range(len(A))]
                    if abs(_det_entero(U)) == 1:
                        return U
    return None


def _rango_racional(vectores):
    """Rango exacto sobre ``Q`` por eliminacion de fracciones."""
    if not vectores:
        return 0
    filas = [[Fraction(x) for x in v] for v in vectores]
    n = len(filas[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, len(filas)):
            if filas[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        filas[r], filas[piv] = filas[piv], filas[r]
        pv = filas[r][c]
        filas[r] = [x / pv for x in filas[r]]
        for i in range(len(filas)):
            if i != r and filas[i][c] != 0:
                f = filas[i][c]
                filas[i] = [a - f * b for a, b in zip(filas[i], filas[r])]
        r += 1
        if r == len(filas):
            break
    return r


def _coords_enteras(v, base):
    """Coordenadas enteras de ``v`` en la base ``base`` (o ``None``)."""
    n = len(base)
    filas = [[Fraction(base[j][i]) for j in range(n)] + [Fraction(v[i])]
             for i in range(len(v))]
    r = 0
    pivotes = []
    for c in range(n):
        piv = None
        for i in range(r, len(filas)):
            if filas[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        filas[r], filas[piv] = filas[piv], filas[r]
        pv = filas[r][c]
        filas[r] = [x / pv for x in filas[r]]
        for i in range(len(filas)):
            if i != r and filas[i][c] != 0:
                f = filas[i][c]
                filas[i] = [a - f * b for a, b in zip(filas[i], filas[r])]
        pivotes.append(c)
        r += 1
        if r == len(filas):
            break
    for i in range(r, len(filas)):
        if filas[i][n] != 0:
            return None
    solucion = [Fraction(0)] * n
    for k, c in enumerate(pivotes):
        solucion[c] = filas[k][n]
    if all(s.denominator == 1 for s in solucion):
        return tuple(int(s) for s in solucion)
    return None


# ---------------------------------------------------------------------------
# Base de L_+ y subretículo de O_mix
# ---------------------------------------------------------------------------

def _generadores_4d(subespacio_s):
    generadores = []
    for i in range(4):
        a = [0, 0, 0, 0]
        a[i] = 2
        generadores.append(tuple(a))
    for s in sorted(subespacio_s):
        if s:
            generadores.append(tuple((s >> j) & 1 for j in range(4)))
    return generadores


def _base_plus(subespacio_s):
    """Base de ``L_+`` (``det`` absoluto ``8``, indice ``8`` en ``Z^4``)."""
    generadores = _generadores_4d(subespacio_s)
    for combo in itertools.combinations(generadores, _RANGO_D4):
        M = [[combo[j][i] for j in range(_RANGO_D4)]
             for i in range(_RANGO_D4)]
        if abs(_det_entero(M)) == 8:
            return combo
    raise ArithmeticError("sin base para L_+")


def _base_mixtas(mixtas):
    """Base integral del subretículo generado por ``O_mix``."""
    base = []
    for m in mixtas:
        if _rango_racional(base + [m]) > len(base):
            base.append(m)
        if len(base) == _RANGO_D4:
            break
    return tuple(base)


# ---------------------------------------------------------------------------
# Grupo 2I, 2T, Q8
# ---------------------------------------------------------------------------

def _grupo():
    if "grupo" in _MEMO:
        return _MEMO["grupo"]
    g = datos_grupo()
    vcoord = [_coordenadas(v) for v in g["vertices"]]
    phicoord = [_coordenadas(tuple(valor * _PHI for valor in v))
                for v in g["vertices"]]
    datos = {
        "vertices": g["vertices"],
        "tabla": g["tabla"],
        "ordenes": g["ordenes"],
        "inversos": g["inversos"],
        "identidad": g["identidad"],
        "vcoord": vcoord,
        "phicoord": phicoord,
        "unit_set": set(vcoord),
        "phi_set": set(phicoord),
        "vindex": {c: i for i, c in enumerate(vcoord)},
        "pindex": {c: i for i, c in enumerate(phicoord)},
    }
    _MEMO["grupo"] = datos
    return datos


def _left_mul(u, gi, grupo):
    if u in grupo["vindex"]:
        return grupo["vcoord"][grupo["tabla"][gi][grupo["vindex"][u]]]
    return grupo["phicoord"][grupo["tabla"][gi][grupo["pindex"][u]]]


def _clave_coset(u, interseccion):
    m = _mascara(u)
    return min(frozenset(m ^ i for i in interseccion))


def _cosets_izquierdos(subgrupo, universo, tabla):
    vistos = set()
    salida = []
    for x in universo:
        if x in vistos:
            continue
        coset = frozenset(tabla[x][q] for q in subgrupo)
        vistos |= set(coset)
        salida.append(sorted(coset))
    return salida


# ---------------------------------------------------------------------------
# Datos de H_UNI_155 - H_UNI_157
# ---------------------------------------------------------------------------

def datos_modulo_2t_cosets():
    """Calcula ``H_UNI_155``-``H_UNI_157`` desde cero."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])
    red = _red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sub = _subespacios()
    interseccion = sub["interseccion"]
    s = sub["s"]

    def en_l(u):
        return clase(u) == cero

    # -- H_UNI_155: isometrias sqrt 2 * D4 -------------------------------
    ref = _forma_d4()
    raices_ref = _raices_forma(ref)
    espectro_ref = _espectro(raices_ref, ref)

    base_plus = _base_plus(s)
    gram_plus = [[_prod(x, y) for y in base_plus] for x in base_plus]
    raices_plus = _raices_forma(gram_plus)
    espectro_plus = _espectro(raices_plus, gram_plus)
    U_plus = _isometria(gram_plus, ref)
    plus_verificada = bool(
        U_plus is not None and _conjuga(U_plus, ref) == gram_plus)

    minimos = [u for u in raices if en_l(_sigma(u))]
    fijas = [u for u in minimos if _sigma(u) == u]
    anti = [u for u in minimos
            if _sigma(u) == tuple(-x for x in u)]
    mixtas = [u for u in minimos
              if _sigma(u) != u and _sigma(u) != tuple(-x for x in u)]
    base_mix = _base_mixtas(mixtas)
    gram_mix = [[_prod(x, y) for y in base_mix] for x in base_mix]
    genera_orbita = bool(
        len(base_mix) == _RANGO_D4
        and all(_coords_enteras(m, base_mix) is not None for m in mixtas))
    raices_mix = _raices_forma(gram_mix)
    espectro_mix = _espectro(raices_mix, gram_mix)
    U_mix = _isometria(gram_mix, ref)
    mix_verificada = bool(
        U_mix is not None and _conjuga(U_mix, ref) == gram_mix)

    # -- H_UNI_156: 2T, Q8 y accion sobre los cosets de L ----------------
    grupo = _grupo()
    tabla = grupo["tabla"]
    ordenes = grupo["ordenes"]
    inversos = grupo["inversos"]
    n = len(grupo["vertices"])
    h = [i for i in range(n) if _sigma(grupo["vcoord"][i]) in grupo["unit_set"]]
    hset = set(h)
    q8 = [i for i in h if ordenes[i] in (1, 2, 4)]
    qset = set(q8)
    q8_cerrado = all(tabla[a][b] in qset for a in q8 for b in q8)
    q8_normal = all(tabla[tabla[t][q]][inversos[t]] in qset
                    for t in h for q in q8)
    perfil_q8 = Counter(ordenes[i] for i in q8)
    cosets_q8 = _cosets_izquierdos(q8, h, tabla)

    claves = sorted({_clave_coset(u, interseccion) for u in raices})
    indice = {k: i for i, k in enumerate(claves)}
    cero_key = _clave_coset((0,) * _DIMENSION, interseccion)
    indice_cero = indice[cero_key]
    reps = {}
    for u in raices:
        reps.setdefault(_clave_coset(u, interseccion), u)
    cuentas = Counter(_clave_coset(u, interseccion) for u in raices)
    cosets_l = [cuentas[k] for k in claves]

    def perm(gi):
        return tuple(
            indice[_clave_coset(_left_mul(reps[k], gi, grupo), interseccion)]
            for k in claves)

    identidad_perm = tuple(range(len(claves)))
    perms = sorted({perm(i) for i in h})
    nucleo = [i for i in h if perm(i) == identidad_perm]
    nucleo_es_q8 = bool(set(nucleo) == qset)
    fija_trivial = all(p[indice_cero] == indice_cero for p in perms)
    no_trivial = [i for i in range(len(claves)) if i != indice_cero]

    def restriccion(p):
        pos = {idx: k for k, idx in enumerate(no_trivial)}
        return tuple(pos[p[idx]] for idx in no_trivial)

    restricciones = {restriccion(p) for p in perms}
    esperado_c3 = {(0, 1, 2), (1, 2, 0), (2, 0, 1)}
    accion_c3 = bool(
        restricciones == esperado_c3 and len(perms) == _ORDEN_C3)

    def orbitas_q8(cosas):
        vistos = set()
        salida = []
        for u in cosas:
            if u in vistos:
                continue
            orb = frozenset(_left_mul(u, q, grupo) for q in q8)
            vistos |= set(orb)
            salida.append(orb)
        return salida

    def datos_coset(k):
        raices_coset = [u for u in raices if _clave_coset(u, interseccion) == k]
        orbitas = orbitas_q8(raices_coset)
        tam = sorted(len(o) for o in orbitas)
        por_norma = Counter()
        for o in orbitas:
            norma = next(iter({sum(x * x for x in _sigma(u)) for u in o}))
            por_norma[norma] += 1
        return {
            "rep": list(_vector(k)),
            "raices": len(raices_coset),
            "orbitas": len(orbitas),
            "tamanos": tam,
            "por_norma": {str(kk): por_norma[kk] for kk in sorted(por_norma)},
        }

    orbitas_c0 = datos_coset(cero_key)
    orbitas_no_triviales = [datos_coset(k) for k in claves
                            if k != cero_key]

    # -- H_UNI_157: incidencia 5 x 4 ------------------------------------
    capa = {u: sum(x * x for x in _sigma(u)) for u in raices}
    vistos = set()
    bloques = []
    for u in raices:
        if u in vistos:
            continue
        b = frozenset(_left_mul(u, gi, grupo) for gi in h)
        vistos |= set(b)
        bloques.append(b)

    raiz_bloque = {}
    for bi, b in enumerate(bloques):
        for u in b:
            raiz_bloque[u] = bi
    bloque_reps = [min(b) for b in bloques]

    capas = {}
    filas_todas = {}
    alineadas = {}
    for nivel in _CAPAS:
        bs = [b for b in bloques if all(capa[u] == nivel for u in b)]
        filas = []
        for b in bs:
            fila = [0] * len(claves)
            for u in b:
                fila[indice[_clave_coset(u, interseccion)]] += 1
            filas.append(fila)
        columnas = [sum(fila[j] for fila in filas) for j in range(len(claves))]
        alineada = [i for i, fila in enumerate(filas)
                    if fila[indice_cero] == len(b)]
        no_alineadas = [fila for fila in filas
                        if fila[indice_cero] == 0]
        capas[str(nivel)] = {
            "filas": filas,
            "columnas": columnas,
            "bloques": len(bs),
            "filas_alineadas": len(alineada),
            "reparto_no_alineado": bool(
                no_alineadas and all(
                    all(fila[j] == 8 for j in no_trivial)
                    for fila in no_alineadas)),
        }
        if alineada:
            idx = alineada[0]
            conjunto = set(bs[idx])
            alineadas[str(nivel)] = {
                "es_fijos": bool(conjunto == set(fijas)),
                "es_mixtos": bool(conjunto == set(mixtas)),
            }
        else:
            alineadas[str(nivel)] = {"es_fijos": False, "es_mixtos": False}

    def bloque_de(u):
        return raiz_bloque[u]

    perms_bloques = set()
    for gi in range(n):
        perms_bloques.add(tuple(
            bloque_de(_left_mul(bloque_reps[k], gi, grupo))
            for k in range(len(bloques))))
    perms_bloques = sorted(perms_bloques)

    def orbita_bloque(semilla):
        visto = {semilla}
        frontera = [semilla]
        while frontera:
            nueva = []
            for x in frontera:
                for p in perms_bloques:
                    y = p[x]
                    if y not in visto:
                        visto.add(y)
                        nueva.append(y)
            frontera = nueva
        return len(visto)

    semilla_capa = {}
    for nivel in _CAPAS:
        for bi, b in enumerate(bloques):
            if capa[next(iter(b))] == nivel:
                semilla_capa[nivel] = bi
                break
    estabilizador = sum(
        1 for gi in range(n)
        if bloque_de(_left_mul(bloque_reps[semilla_capa[_CAPAS[0]]], gi,
                               grupo)) == semilla_capa[_CAPAS[0]])

    datos = {
        "isometria": {
            "d4": {
                "gram": [list(fila) for fila in ref],
                "det": _det_entero(ref),
                "raices": len(raices_ref),
                "espectro": dict(espectro_ref),
            },
            "l_plus": {
                "rango": _rango_racional(list(base_plus)),
                "gram": [list(fila) for fila in gram_plus],
                "det": _det_entero(gram_plus),
                "raices": len(raices_plus),
                "espectro": dict(espectro_plus),
                "matriz": None if U_plus is None else [list(f) for f in U_plus],
                "det_matriz": None if U_plus is None else _det_entero(U_plus),
                "verificada": plus_verificada,
                "es_d4": bool(espectro_plus == espectro_ref),
            },
            "o_mix": {
                "rango": _rango_racional(list(base_mix)),
                "gram": [list(fila) for fila in gram_mix],
                "det": _det_entero(gram_mix),
                "raices": len(raices_mix),
                "espectro": dict(espectro_mix),
                "matriz": None if U_mix is None else [list(f) for f in U_mix],
                "det_matriz": None if U_mix is None else _det_entero(U_mix),
                "verificada": mix_verificada,
                "es_d4": bool(espectro_mix == espectro_ref),
                "genera_la_orbita": genera_orbita,
            },
            "minimos": len(minimos),
            "fijos": len(fijas),
            "mixtos": len(mixtas),
            "anti": len(anti),
        },
        "modulo_2t": {
            "orden_2t": len(h),
            "orden_q8": len(q8),
            "perfil_q8": {str(k): v for k, v in sorted(perfil_q8.items())},
            "q8_cerrado": bool(q8_cerrado),
            "q8_normal": bool(q8_normal),
            "cosets_q8": len(cosets_q8),
            "cosets_l": cosets_l,
            "claves": [list(_vector(k)) for k in claves],
            "indice_trivial": indice_cero,
            "accion": {
                "permutaciones": [list(p) for p in perms],
                "imagen_orden": len(perms),
                "nucleo_es_q8": nucleo_es_q8,
                "fija_trivial": bool(fija_trivial),
                "accion_c3": accion_c3,
            },
            "orbitas_q8_c0": orbitas_c0,
            "orbitas_q8": orbitas_no_triviales,
        },
        "incidencia": {
            "bloques": len(bloques),
            "capas": capas,
            "alineadas": alineadas,
            "permutaciones_2i_bloques": len(perms_bloques),
            "orbita_bloque_capa4": orbita_bloque(semilla_capa[4]),
            "orbita_bloque_capa8": orbita_bloque(semilla_capa[8]),
            "estabilizador_bloque": estabilizador,
        },
    }
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


# ---------------------------------------------------------------------------
# Leyes
# ---------------------------------------------------------------------------

def ley_155():
    """``H_UNI_155``: isometria ``sqrt 2 * D4`` en ``L_+`` y en ``O_mix``."""
    datos = datos_modulo_2t_cosets()["isometria"]
    ref = datos["d4"]
    plus = datos["l_plus"]
    mix = datos["o_mix"]
    mismo_espectro = bool(
        plus["espectro"] == mix["espectro"] == ref["espectro"])
    ok = (
        ref["det"] == _DET_D4
        and ref["raices"] == _RAICES_D4
        and plus["rango"] == _RANGO_D4
        and plus["det"] == _DET_D4
        and plus["raices"] == _RAICES_D4
        and plus["es_d4"] is True
        and plus["verificada"] is True
        and plus["det_matriz"] in (1, -1)
        and mix["rango"] == _RANGO_D4
        and mix["det"] == _DET_D4
        and mix["raices"] == _RAICES_D4
        and mix["es_d4"] is True
        and mix["verificada"] is True
        and mix["det_matriz"] in (1, -1)
        and mix["genera_la_orbita"] is True
        and mismo_espectro
        and datos["minimos"] == 48
        and datos["fijos"] == 24
        and datos["mixtos"] == 24
        and datos["anti"] == 0
    )
    return {
        "nombre": "H_UNI_155",
        "detalle": {
            "d4_det": ref["det"],
            "d4_raices": ref["raices"],
            "d4_espectro": dict(ref["espectro"]),
            "l_plus_rango": plus["rango"],
            "l_plus_det": plus["det"],
            "l_plus_raices": plus["raices"],
            "l_plus_espectro": dict(plus["espectro"]),
            "l_plus_matriz": plus["matriz"],
            "l_plus_det_matriz": plus["det_matriz"],
            "l_plus_verificada": plus["verificada"],
            "o_mix_rango": mix["rango"],
            "o_mix_det": mix["det"],
            "o_mix_raices": mix["raices"],
            "o_mix_espectro": dict(mix["espectro"]),
            "o_mix_matriz": mix["matriz"],
            "o_mix_det_matriz": mix["det_matriz"],
            "o_mix_verificada": mix["verificada"],
            "o_mix_genera_la_orbita": mix["genera_la_orbita"],
            "minimos": datos["minimos"],
            "fijos": datos["fijos"],
            "mixtos": datos["mixtos"],
            "anti": datos["anti"],
        },
        "identificacion": "L_+ = O_mix = sqrt(2)*D4",
        "se_cumple": bool(ok),
        "enunciado": (
            "La forma de L_+ es integral equivalente a 2*Gram(D4): existe una "
            "matriz unimodular explicita U (det U = -1) con "
            "U^T (2 Gram D4) U = Gram L_+.  El subretículo M generado por las "
            "24 raices mixtas O_mix tiene rango 4, lo generan integramente y "
            "es tambien isometrico a sqrt(2)*D4 con otra matriz unimodular "
            "(det U = 1).  Las tres formas comparten el censo exacto de pares "
            "del sistema D4: 96 pares con producto 2 (adyacentes), 72 "
            "ortogonales, 96 con producto -2, 12 antipodales (producto -4), "
            "276 pares en total, y 24 raices de norma 4.  El dato '240 pares' "
            "de la perspectiva inicial corresponde al numero de raices de E8, "
            "no al censo de pares de D4; el certificado exacto es 96+72+96+12."),
    }


def ley_156():
    """``H_UNI_156``: accion de ``2T / Q8 = C3`` y orbitas de ``Q8``."""
    datos = datos_modulo_2t_cosets()["modulo_2t"]
    accion = datos["accion"]
    no_triviales = datos["orbitas_q8"]
    c0 = datos["orbitas_q8_c0"]
    no_trivial_ok = bool(
        no_triviales
        and all(
            fila["raices"] == 64
            and fila["orbitas"] == 8
            and fila["tamanos"] == [8] * 8
            and fila["por_norma"] == {"4": 4, "8": 4}
            for fila in no_triviales))
    ok = (
        datos["orden_2t"] == _ORDEN_2T
        and datos["orden_q8"] == _ORDEN_Q8
        and datos["perfil_q8"] == {"1": 1, "2": 1, "4": 6}
        and datos["q8_cerrado"] is True
        and datos["q8_normal"] is True
        and datos["cosets_q8"] == _ORDEN_C3
        and datos["cosets_l"] == [48, 64, 64, 64]
        and accion["imagen_orden"] == _ORDEN_C3
        and accion["nucleo_es_q8"] is True
        and accion["fija_trivial"] is True
        and accion["accion_c3"] is True
        and no_trivial_ok
        and c0["raices"] == 48
        and c0["orbitas"] == 6
        and c0["tamanos"] == [8] * 6
        and c0["por_norma"] == {"4": 3, "8": 3}
    )
    return {
        "nombre": "H_UNI_156",
        "detalle": {
            "orden_2t": datos["orden_2t"],
            "orden_q8": datos["orden_q8"],
            "perfil_q8": dict(datos["perfil_q8"]),
            "q8_cerrado": datos["q8_cerrado"],
            "q8_normal": datos["q8_normal"],
            "cosets_q8": datos["cosets_q8"],
            "cosets_l": list(datos["cosets_l"]),
            "imagen_orden": accion["imagen_orden"],
            "nucleo_es_q8": accion["nucleo_es_q8"],
            "fija_trivial": accion["fija_trivial"],
            "accion_c3": accion["accion_c3"],
            "orbitas_q8": [dict(fila) for fila in no_triviales],
            "orbitas_q8_c0": dict(c0),
        },
        "identificacion": "2T / Q8 = C3 actua sobre L / (L ^ sigma(L))",
        "se_cumple": bool(ok),
        "enunciado": (
            "Q8, el subgrupo de 2T formado por los elementos de orden 1, 2 o "
            "4, tiene orden 8 (perfil 1,1,6), es cerrado y normal en 2T; el "
            "cociente 2T/Q8 es ciclico de orden 3.  La accion de 2T sobre los "
            "cuatro cosets de L/(L ^ sigma(L)) (tamanos 48, 64, 64, 64) fija "
            "el coset trivial C_0 y permuta {C_1, C_2, C_3} como un 3-ciclo; "
            "su nucleo es exactamente Q8.  Q8 estabiliza cada C_i y parte sus "
            "64 raices en 8 orbitas de tamano 8, cuatro de norma 4 y cuatro "
            "de norma 8 bajo sigma.  Sobre C_0 (48 raices) da 6 orbitas de "
            "tamano 8, tres de cada norma."),
    }


def ley_157():
    """``H_UNI_157``: incidencia ``5 x 4`` entre ``2I/2T`` y los cosets."""
    datos = datos_modulo_2t_cosets()["incidencia"]
    capa4 = datos["capas"]["4"]
    capa8 = datos["capas"]["8"]
    al4 = datos["alineadas"]["4"]
    al8 = datos["alineadas"]["8"]
    columnas_ok = bool(
        capa4["columnas"] == [24, 32, 32, 32]
        and capa8["columnas"] == [24, 32, 32, 32])
    incidencia_ok = bool(
        capa4["bloques"] == 5
        and capa8["bloques"] == 5
        and capa4["filas_alineadas"] == 1
        and capa8["filas_alineadas"] == 1
        and capa4["reparto_no_alineado"] is True
        and capa8["reparto_no_alineado"] is True
        and al4["es_fijos"] is True
        and al8["es_mixtos"] is True)
    ok = (
        datos["bloques"] == _BLOQUES
        and incidencia_ok
        and columnas_ok
        and datos["permutaciones_2i_bloques"] == 5
        and datos["orbita_bloque_capa4"] == 5
        and datos["orbita_bloque_capa8"] == 5
        and datos["estabilizador_bloque"] == _ORDEN_2T
    )
    return {
        "nombre": "H_UNI_157",
        "detalle": {
            "bloques": datos["bloques"],
            "capas": {nivel: {
                "filas": [list(f) for f in capa["filas"]],
                "columnas": list(capa["columnas"]),
                "bloques": capa["bloques"],
                "filas_alineadas": capa["filas_alineadas"],
                "reparto_no_alineado": capa["reparto_no_alineado"],
            } for nivel, capa in datos["capas"].items()},
            "alineadas": {nivel: dict(al) for nivel, al in
                          datos["alineadas"].items()},
            "permutaciones_2i_bloques": datos["permutaciones_2i_bloques"],
            "orbita_bloque_capa4": datos["orbita_bloque_capa4"],
            "orbita_bloque_capa8": datos["orbita_bloque_capa8"],
            "estabilizador_bloque": datos["estabilizador_bloque"],
        },
        "identificacion": "incidencia 5 x 4: 2I/2T contra L/(L ^ sigma(L))",
        "se_cumple": bool(ok),
        "enunciado": (
            "Las 120 raices de cada capa (norma 4 y norma 8 bajo sigma) se "
            "parten en las 5 orbitas de 2T de tamano 24; 2I las permuta "
            "transitivamente con estabilizador 24, luego son los 5 cosets de "
            "2I/2T.  En cada capa una orbita cae integramente en C_0: "
            "(24,0,0,0), y es O_fix en la capa de norma 4 y O_mix en la de "
            "norma 8.  Las otras cuatro se reparten (0,8,8,8) sobre "
            "C_1,C_2,C_3, es decir 32+32+32.  La matriz 5x4 de interseccion "
            "tiene columnas (24,32,32,32)."),
    }


# ---------------------------------------------------------------------------
# Construccion
# ---------------------------------------------------------------------------

def construir_modulo_2t_cosets():
    """Construye el bloque ``v0.35.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    datos = datos_modulo_2t_cosets()
    leyes = {
        "H_UNI_155": ley_155(),
        "H_UNI_156": ley_156(),
        "H_UNI_157": ley_157(),
    }
    iso = datos["isometria"]
    mod = datos["modulo_2t"]
    inc = datos["incidencia"]
    bloque = {
        "isometria": {
            "d4": dict(iso["d4"]),
            "l_plus": dict(iso["l_plus"]),
            "o_mix": dict(iso["o_mix"]),
            "minimos": iso["minimos"],
            "fijos": iso["fijos"],
            "mixtos": iso["mixtos"],
            "anti": iso["anti"],
        },
        "modulo_2t": dict(mod),
        "incidencia": dict(inc),
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "dimension": _DIMENSION,
            "cota": _COTA,
            "rango_d4": _RANGO_D4,
            "det_d4": _DET_D4,
            "raices_d4": _RAICES_D4,
            "orden_2t": mod["orden_2t"],
            "orden_q8": mod["orden_q8"],
            "bloques": inc["bloques"],
            "leyes": len(leyes),
        },
    }
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    for ley in bloque["leyes"].values():
        ley["sin_float"] = sin_float
        ley["sin_rutas_absolutas"] = sin_rutas
    bloque["todas"] = bool(bloque["todas"] and sin_float and sin_rutas)
    _CACHE[:] = [copy.deepcopy(bloque)]
    return bloque


__all__ = [
    "datos_modulo_2t_cosets",
    "ley_155",
    "ley_156",
    "ley_157",
    "construir_modulo_2t_cosets",
]
