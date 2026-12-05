"""Buchsbaum-Eisenbud-Horrocks, Dehn-Sommerville y Hodge combinatorio.

Esta capa cierra el triangulo entre el **algebra conmutativa graduada**, la
**combinatoria poliédrica** y la **geometria espectral entera**.  Trabaja
sobre los cinco testigos de ``v0.11.0`` y anade la bola solida ``Delta^3``
para el Laplaciano.  Todo es ``int`` puro: cero ``float``, cero red, cero
reloj.

1. **Numeros de Betti totales y cota de Buchsbaum-Eisenbud-Horrocks**
   (``H_UNI_45``).  A partir de la tabla bigraduada de Hochster
   (``H_UNI_37``) se define

       B_i(k[K]) = suma_j beta_{i,j}(k[K]),   0 <= i <= p = pdim_k(k[K]).

   Se certifica la **identidad alternada**

       suma_{i=0}^{p} (-1)^i B_i = 0        si n - dim K - 1 >= 1,

   que es el valor en ``t = 1`` de ``(1-t)^{n-d-1} h(t)`` (para el simplex
   completo, ``n - d - 1 = 0``, el valor es ``f_d``).  Se certifica tambien
   la **cota de Buchsbaum-Eisenbud-Horrocks**

       B_i(k[K]) >= binom(p, i),   suma_i B_i >= 2^p.

   La igualdad ``B_i = binom(p, i)`` para todo ``i`` caracteriza los testigos
   con resolucion de interseccion completa: ``C_3``, ``dDelta^3`` y
   ``C_3 * C_3``.  ``RP^2`` y el toro minimal tienen exceso proyectivo.

2. **Simetria de Dehn-Sommerville, vector ``g`` y Gorenstein**
   (``H_UNI_46``).  Del ``h``-vector ``(h_0, ..., h_{d+1})`` se extrae el
   vector ``g`` de McMullen

       g_0 = 1,   g_i = h_i - h_{i-1},   1 <= i <= floor((d+1)/2).

   Se certifica la **simetria de Dehn-Sommerville**

       h_i = h_{d+1-i}   para todo 0 <= i <= d+1,

   que junto con ``g_i >= 0`` y ``h_{d+1} = 1`` da el criterio de Gorenstein
   sobre el ``h``-vector.  Las esferas ``C_3``, ``dDelta^3`` y
   ``C_3 * C_3`` lo cumplen; ``RP^2`` (``h = [1,3,6,0]``) y el toro minimal
   (``h = [1,4,10,-1]``) lo rompen.

3. **Laplaciano combinatorio de Eckmann-Hodge** (``H_UNI_47``).  Con las
   matrices enteras de frontera ``d_k`` se construye

       L_k = d_{k+1} d_{k+1}^T + d_k^T d_k  en  Z^{f_k x f_k},

   con ``d_0 = 0`` y ``d_{d+1} = 0``.  Se certifica el **teorema
   combinatorio de Hodge**

       dim ker(L_k) = beta_k(K; Q)

   mediante rango exacto sobre ``Q`` (``Fraction``), la **identidad de
   McKean-Singer combinatoria** (telescopaje de trazas)

       suma_{k=0}^{d} (-1)^k Tr(L_k) = 0,

   y la compatibilidad de Euler ``suma_k (-1)^k Tr(L_k)`` con la
   caracteristica de Euler.  La energia espectral total
   ``suma_k Tr(L_k)`` es un entero no negativo.

4. **Cierre aditivo** (``H_UNI_48``): el bloque
   ``beh_gorenstein_y_hodge_combinatorio`` solo anade claves al recibo, sus
   secciones cubren los testigos declarados, no contiene ``float`` ni rutas
   absolutas y las tres leyes anteriores se cumplen.
"""

import math

from . import auslander_terai as at
from . import hochster_morse as hm
from . import morse_reisner as mr
from . import torsion as ts
from .exacto import contiene_float, contiene_ruta_absoluta, rref_fracciones


_CAMPOS = (("Q", 0), ("F_2", 2), ("F_3", 3))
_ETIQUETAS = tuple(etiqueta for etiqueta, _ in _CAMPOS)


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def testigos():
    """Los cinco testigos propios: ``nombre -> (n, caras, facetas)``."""
    return at.testigos()


def testigos_hodge():
    """Los cinco testigos propios mas la bola ``Delta^3``."""
    return at.testigos_colapso()


def _f_vector(n, caras):
    return list(ts._f_vector(n, caras))


def _betti_totales(tabla, pdim):
    """``B_i = suma_j beta_{i,j}`` para ``0 <= i <= pdim``."""
    totales = [0] * (pdim + 1)
    for fila in tabla:
        if 0 <= fila["i"] <= pdim:
            totales[fila["i"]] += fila["betti"]
    return totales


def _binomios(p):
    return [math.comb(p, i) for i in range(p + 1)]


def _rango_entero(matriz):
    if not matriz or not matriz[0]:
        return 0
    return rref_fracciones(matriz)[2]


# ---------------------------------------------------------------------------
# H_UNI_45: Betti totales y cota de Buchsbaum-Eisenbud-Horrocks
# ---------------------------------------------------------------------------

def _auditar_beh(n, caras):
    dimension = ts._dimension(n, caras)
    f = _f_vector(n, caras)
    codimension = n - dimension - 1
    hoc = hm._betti_hochster(n, caras)

    campos = {}
    for etiqueta, _ in _CAMPOS:
        campo = hoc["campos"][etiqueta]
        pdim = campo["pdim"]
        totales = _betti_totales(campo["tabla"], pdim)
        binomio = _binomios(pdim)
        cota_ok = all(
            totales[i] >= binomio[i] for i in range(pdim + 1))
        suma = sum(totales)
        suma_minima = 1 << pdim
        suma_ok = suma >= suma_minima
        alternada = sum(
            (-1) ** i * totales[i] for i in range(pdim + 1))
        esperada = 0
        if codimension <= 0:
            esperada = f[dimension] if dimension < len(f) else 0
        alternada_ok = alternada == esperada
        interseccion = totales == binomio
        campos[etiqueta] = {
            "campo": etiqueta,
            "pdim": pdim,
            "betti_totales": totales,
            "binomio": binomio,
            "cota_ok": cota_ok,
            "suma": suma,
            "suma_minima": suma_minima,
            "suma_ok": suma_ok,
            "alternada": alternada,
            "alternada_esperada": esperada,
            "alternada_ok": alternada_ok,
            "interseccion_completa": interseccion,
            "se_cumple": cota_ok and suma_ok and alternada_ok,
        }
    return {
        "campos": campos,
        "codimension": codimension,
        "se_cumple": all(c["se_cumple"] for c in campos.values()),
    }


# ---------------------------------------------------------------------------
# H_UNI_46: Dehn-Sommerville, vector g y Gorenstein
# ---------------------------------------------------------------------------

def _auditar_gorenstein(n, caras):
    hv = ts.h_vector_stanley_reisner(n, caras)
    h = list(hv["h"])
    D = hv["D"]
    simetria = all(h[i] == h[D - i] for i in range(D + 1))
    mitad = D // 2
    g = [1] + [h[i] - h[i - 1] for i in range(1, mitad + 1)]
    g_no_negativo = all(valor >= 0 for valor in g)
    gorenstein = (
        simetria and g_no_negativo and h[0] == 1 and h[D] == 1)
    estructura_ok = D == hv["dimension"] + 1 and len(h) == D + 1
    return {
        "h": h,
        "D": D,
        "g": g,
        "h_0": h[0],
        "h_D": h[D],
        "simetria_dehn_sommerville": simetria,
        "g_no_negativo": g_no_negativo,
        "gorenstein": gorenstein,
        "se_cumple": estructura_ok,
    }


def auditar_beh_y_gorenstein(caras_max, n):
    """Betti totales, cota BEH y simetria de Dehn-Sommerville/Gorenstein."""
    caras = hm._cerrar(caras_max)
    beh = _auditar_beh(n, caras)
    gorenstein = _auditar_gorenstein(n, caras)
    return {
        "vertices": n,
        "dimension": ts._dimension(n, caras),
        "beh": beh,
        "gorenstein": gorenstein,
        "se_cumple": beh["se_cumple"] and gorenstein["se_cumple"],
    }


# ---------------------------------------------------------------------------
# H_UNI_47: Laplaciano combinatorio de Eckmann-Hodge
# ---------------------------------------------------------------------------

def _laplaciano(n, caras, k):
    """Matriz entera ``L_k = d_{k+1} d_{k+1}^T + d_k^T d_k``."""
    f = _f_vector(n, caras)
    fk = f[k] if k < len(f) else 0
    L = [[0] * fk for _ in range(fk)]
    if fk == 0:
        return L

    # Contribucion superior: d_{k+1} d_{k+1}^T (filas = f_k).
    superior = ts._matriz_frontera(n, caras, k + 1)[0]
    if superior and superior[0]:
        filas = len(superior)
        columnas = len(superior[0])
        for a in range(filas):
            for b in range(filas):
                L[a][b] += sum(
                    superior[a][c] * superior[b][c]
                    for c in range(columnas))

    # Contribucion inferior: d_k^T d_k (filas = f_{k-1}); d_0 = 0.
    if k >= 1:
        inferior = ts._matriz_frontera(n, caras, k)[0]
        if inferior and inferior[0]:
            filas = len(inferior)
            for a in range(fk):
                for b in range(fk):
                    L[a][b] += sum(
                        inferior[r][a] * inferior[r][b]
                        for r in range(filas))
    return L


def _auditar_hodge(n, caras):
    dimension = ts._dimension(n, caras)
    f = _f_vector(n, caras)
    betti = mr._betti_ordinario(n, caras, 0)
    grados = []
    suma_trazas = 0
    suma_alternada = 0
    for k in range(dimension + 1):
        L = _laplaciano(n, caras, k)
        fk = len(L)
        traza = sum(L[i][i] for i in range(fk))
        rango = _rango_entero(L)
        nulidad = fk - rango
        beta = betti[k] if k < len(betti) else 0
        suma_trazas += traza
        suma_alternada += (-1) ** k * traza
        grados.append({
            "grado": k,
            "filas": fk,
            "traza": traza,
            "rango": rango,
            "nulidad": nulidad,
            "betti_Q": beta,
            "hodge_ok": nulidad == beta,
        })
    euler_f = sum(
        (-1) ** k * f[k] for k in range(len(f)))
    euler_betti = sum(
        (-1) ** k * betti[k] for k in range(len(betti)))
    return {
        "vertices": n,
        "dimension": dimension,
        "grados": grados,
        "suma_trazas": suma_trazas,
        "suma_trazas_alternada": suma_alternada,
        "trazas_ok": suma_alternada == 0,
        "energia_total": suma_trazas,
        "energia_no_negativa": suma_trazas >= 0,
        "euler_f": euler_f,
        "euler_betti": euler_betti,
        "euler_ok": euler_f == euler_betti,
        "hodge_global": all(g["hodge_ok"] for g in grados),
        "se_cumple": (
            all(g["hodge_ok"] for g in grados)
            and suma_alternada == 0
            and suma_trazas >= 0
            and euler_f == euler_betti),
    }


def auditar_laplaciano_eckmann_hodge(caras_max, n):
    """Laplaciano entero ``L_k``, Hodge combinatorio y trazas telescopicas."""
    caras = hm._cerrar(caras_max)
    return _auditar_hodge(n, caras)


# ---------------------------------------------------------------------------
# Patrones exactos de los testigos
# ---------------------------------------------------------------------------

_BEH_ESPERADO = {
    "ciclo_3_frustrado": {
        "Q": {"pdim": 1, "betti": [1, 1], "interseccion": True},
        "F_2": {"pdim": 1, "betti": [1, 1], "interseccion": True},
        "F_3": {"pdim": 1, "betti": [1, 1], "interseccion": True},
    },
    "esfera_2": {
        "Q": {"pdim": 1, "betti": [1, 1], "interseccion": True},
        "F_2": {"pdim": 1, "betti": [1, 1], "interseccion": True},
        "F_3": {"pdim": 1, "betti": [1, 1], "interseccion": True},
    },
    "c3_join_c3": {
        "Q": {"pdim": 2, "betti": [1, 2, 1], "interseccion": True},
        "F_2": {"pdim": 2, "betti": [1, 2, 1], "interseccion": True},
        "F_3": {"pdim": 2, "betti": [1, 2, 1], "interseccion": True},
    },
    "rp2": {
        "Q": {"pdim": 3, "betti": [1, 10, 15, 6], "interseccion": False},
        "F_2": {"pdim": 4, "betti": [1, 10, 15, 7, 1],
                "interseccion": False},
        "F_3": {"pdim": 3, "betti": [1, 10, 15, 6], "interseccion": False},
    },
    "toro_7": {
        "Q": {"pdim": 5, "betti": [1, 21, 49, 42, 15, 2],
              "interseccion": False},
        "F_2": {"pdim": 5, "betti": [1, 21, 49, 42, 15, 2],
                "interseccion": False},
        "F_3": {"pdim": 5, "betti": [1, 21, 49, 42, 15, 2],
                "interseccion": False},
    },
}

_GORENSTEIN_ESPERADO = {
    "ciclo_3_frustrado": {
        "h": [1, 1, 1], "g": [1, 0],
        "simetria": True, "gorenstein": True,
    },
    "esfera_2": {
        "h": [1, 1, 1, 1], "g": [1, 0],
        "simetria": True, "gorenstein": True,
    },
    "c3_join_c3": {
        "h": [1, 2, 3, 2, 1], "g": [1, 1, 1],
        "simetria": True, "gorenstein": True,
    },
    "rp2": {
        "h": [1, 3, 6, 0], "g": [1, 2],
        "simetria": False, "gorenstein": False,
    },
    "toro_7": {
        "h": [1, 4, 10, -1], "g": [1, 3],
        "simetria": False, "gorenstein": False,
    },
}

_HODGE_ESPERADO = {
    "ciclo_3_frustrado": {
        "dimension": 1, "f": [3, 3], "trazas": [6, 6],
        "nulidades": [1, 1], "betti": [1, 1], "energia": 12,
    },
    "esfera_2": {
        "dimension": 2, "f": [4, 6, 4], "trazas": [12, 24, 12],
        "nulidades": [1, 0, 1], "betti": [1, 0, 1], "energia": 48,
    },
    "c3_join_c3": {
        "dimension": 3, "f": [6, 15, 18, 9],
        "trazas": [30, 84, 90, 36],
        "nulidades": [1, 0, 0, 1], "betti": [1, 0, 0, 1],
        "energia": 240,
    },
    "rp2": {
        "dimension": 2, "f": [6, 15, 10], "trazas": [30, 60, 30],
        "nulidades": [1, 0, 0], "betti": [1, 0, 0], "energia": 120,
    },
    "toro_7": {
        "dimension": 2, "f": [7, 21, 14], "trazas": [42, 84, 42],
        "nulidades": [1, 2, 1], "betti": [1, 2, 1], "energia": 168,
    },
    "disco_3": {
        "dimension": 3, "f": [4, 6, 4, 1],
        "trazas": [12, 24, 16, 4],
        "nulidades": [1, 0, 0, 0], "betti": [1, 0, 0, 0],
        "energia": 56,
    },
}


# ---------------------------------------------------------------------------
# Leyes H_UNI_45 - H_UNI_48
# ---------------------------------------------------------------------------

def ley_beh(beh=None):
    """H_UNI_45: Betti totales y cota de Buchsbaum-Eisenbud-Horrocks."""
    if beh is None:
        beh = {
            nombre: auditar_beh_y_gorenstein(facetas, n)["beh"]
            for nombre, (n, _, facetas) in testigos().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in beh.items():
        esperado = _BEH_ESPERADO.get(nombre, {})
        campos = datos["campos"]
        patron = bool(esperado) and all(
            campos[etiqueta]["pdim"] == esperado[etiqueta]["pdim"]
            and campos[etiqueta]["betti_totales"]
            == esperado[etiqueta]["betti"]
            and campos[etiqueta]["interseccion_completa"]
            == esperado[etiqueta]["interseccion"]
            and campos[etiqueta]["cota_ok"] is True
            and campos[etiqueta]["suma_ok"] is True
            and campos[etiqueta]["alternada_ok"] is True
            for etiqueta in _ETIQUETAS)
        resumen[nombre] = {
            "campos": {
                etiqueta: {
                    "pdim": campos[etiqueta]["pdim"],
                    "betti_totales": campos[etiqueta]["betti_totales"],
                    "binomio": campos[etiqueta]["binomio"],
                    "cota_ok": campos[etiqueta]["cota_ok"],
                    "suma": campos[etiqueta]["suma"],
                    "suma_minima": campos[etiqueta]["suma_minima"],
                    "alternada": campos[etiqueta]["alternada"],
                    "alternada_ok": campos[etiqueta]["alternada_ok"],
                    "interseccion_completa":
                        campos[etiqueta]["interseccion_completa"],
                }
                for etiqueta in _ETIQUETAS
            },
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    return {
        "nombre": "H_UNI_45",
        "ley": (
            "Betti totales B_i = suma_j beta_{i,j} y cota de "
            "Buchsbaum-Eisenbud-Horrocks: con p = pdim, B_i >= binom(p,i) y "
            "suma_i B_i >= 2^p.  La identidad alternada suma_i (-1)^i B_i = 0 "
            "se cumple cuando n - dim K - 1 >= 1 (en el simplex completo vale "
            "f_d).  La igualdad B_i = binom(p,i) caracteriza C_3, dDelta^3 y "
            "C_3*C_3; RP^2 y el toro tienen exceso proyectivo."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global),
    }


def ley_gorenstein(gorenstein=None):
    """H_UNI_46: Dehn-Sommerville, vector g y criterio de Gorenstein."""
    if gorenstein is None:
        gorenstein = {
            nombre: auditar_beh_y_gorenstein(facetas, n)["gorenstein"]
            for nombre, (n, _, facetas) in testigos().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in gorenstein.items():
        esperado = _GORENSTEIN_ESPERADO.get(nombre, {})
        patron = bool(esperado) and (
            datos["h"] == esperado["h"]
            and datos["g"] == esperado["g"]
            and datos["simetria_dehn_sommerville"] == esperado["simetria"]
            and datos["gorenstein"] == esperado["gorenstein"]
            and datos["g_no_negativo"] is True)
        resumen[nombre] = {
            "h": datos["h"],
            "D": datos["D"],
            "g": datos["g"],
            "simetria_dehn_sommerville":
                datos["simetria_dehn_sommerville"],
            "g_no_negativo": datos["g_no_negativo"],
            "gorenstein": datos["gorenstein"],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    return {
        "nombre": "H_UNI_46",
        "ley": (
            "Simetria de Dehn-Sommerville y vector g de McMullen: con "
            "g_0 = 1 y g_i = h_i - h_{i-1}, K es Gorenstein sobre el "
            "h-vector si h_i = h_{d+1-i} para todo i, g_i >= 0 y "
            "h_{d+1} = 1.  Las esferas C_3, dDelta^3 y C_3*C_3 cumplen la "
            "simetria; RP^2 (h = [1,3,6,0]) y el toro minimal "
            "(h = [1,4,10,-1]) la rompen."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global),
    }


def ley_hodge(hodge=None):
    """H_UNI_47: Laplaciano de Eckmann-Hodge y trazas telescopicas."""
    if hodge is None:
        hodge = {
            nombre: auditar_laplaciano_eckmann_hodge(facetas, n)
            for nombre, (n, _, facetas) in testigos_hodge().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in hodge.items():
        esperado = _HODGE_ESPERADO.get(nombre, {})
        trazas = [g["traza"] for g in datos["grados"]]
        nulidades = [g["nulidad"] for g in datos["grados"]]
        betti = [g["betti_Q"] for g in datos["grados"]]
        patron = bool(esperado) and (
            datos["dimension"] == esperado["dimension"]
            and trazas == esperado["trazas"]
            and nulidades == esperado["nulidades"]
            and betti == esperado["betti"]
            and datos["energia_total"] == esperado["energia"]
            and datos["hodge_global"] is True
            and datos["trazas_ok"] is True
            and datos["euler_ok"] is True)
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "grados": datos["grados"],
            "suma_trazas": datos["suma_trazas"],
            "suma_trazas_alternada": datos["suma_trazas_alternada"],
            "trazas_ok": datos["trazas_ok"],
            "energia_total": datos["energia_total"],
            "energia_no_negativa": datos["energia_no_negativa"],
            "euler_f": datos["euler_f"],
            "euler_betti": datos["euler_betti"],
            "euler_ok": datos["euler_ok"],
            "hodge_global": datos["hodge_global"],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    return {
        "nombre": "H_UNI_47",
        "ley": (
            "Laplaciano combinatorio L_k = d_{k+1} d_{k+1}^T + d_k^T d_k sobre "
            "Z: el teorema de Hodge combinatorio afirma "
            "dim ker(L_k) = beta_k(K; Q); la identidad de McKean-Singer "
            "combinatoria suma_k (-1)^k Tr(L_k) = 0 se cumple por "
            "telescopaje, y la energia total suma_k Tr(L_k) es un entero no "
            "negativo.  Se certifica en los cinco testigos y en Delta^3."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global),
    }


def ley_cierre_beh_hodge(secciones, leyes_previas):
    """H_UNI_48: bloque aditivo, exacto y con testigos coherentes."""
    propios = set(testigos())
    hodge_esperado = set(testigos_hodge())
    conjuntos_ok = (
        set(secciones["beh"]) == propios
        and set(secciones["gorenstein"]) == propios
        and set(secciones["hodge"]) == hodge_esperado)
    leyes_ok = all(
        leyes_previas[nombre]["se_cumple"]
        for nombre in ("H_UNI_45", "H_UNI_46", "H_UNI_47"))
    sin_float = not contiene_float(secciones)
    sin_rutas = not contiene_ruta_absoluta(secciones)
    return {
        "nombre": "H_UNI_48",
        "ley": (
            "Cierre aditivo: el bloque beh_gorenstein_y_hodge_combinatorio "
            "solo anade claves al recibo; beh y gorenstein cubren los cinco "
            "testigos propios, hodge cubre esos cinco mas la bola Delta^3, no "
            "contiene float ni rutas absolutas y las leyes H_UNI_45, H_UNI_46 "
            "y H_UNI_47 se cumplen.  La verificacion es estructural y exacta."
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

def construir_beh_hodge():
    """Bloque ``beh_gorenstein_y_hodge_combinatorio``, determinista."""
    beh = {}
    gorenstein = {}
    for nombre, (n, _, facetas) in testigos().items():
        datos = auditar_beh_y_gorenstein(facetas, n)
        beh[nombre] = datos["beh"]
        gorenstein[nombre] = datos["gorenstein"]
    hodge = {
        nombre: auditar_laplaciano_eckmann_hodge(facetas, n)
        for nombre, (n, _, facetas) in testigos_hodge().items()
    }
    leyes = {
        "H_UNI_45": ley_beh(beh),
        "H_UNI_46": ley_gorenstein(gorenstein),
        "H_UNI_47": ley_hodge(hodge),
    }
    leyes["H_UNI_48"] = ley_cierre_beh_hodge(
        {"beh": beh, "gorenstein": gorenstein, "hodge": hodge}, leyes)
    nombres = ("H_UNI_45", "H_UNI_46", "H_UNI_47", "H_UNI_48")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)

    return {
        "beh": beh,
        "gorenstein": gorenstein,
        "hodge": hodge,
        "leyes": leyes,
        "todas": leyes["todas"],
        "limites": {
            "cuerpos": (
                "los Betti totales y la cota BEH se evaluan sobre Q, F_2 y "
                "F_3; no se afirma para cuerpos de caracteristica arbitraria."
            ),
            "gorenstein_h_vector": (
                "la simetria de Dehn-Sommerville se audita sobre el h-vector "
                "de Stanley-Reisner; es condicion necesaria y suficiente de "
                "Gorenstein en el caso Cohen-Macaulay auditado, no un "
                "criterio general para cualquier complejo."
            ),
            "laplaciano_racional": (
                "el rango del Laplaciano se calcula sobre Q con Fraction; la "
                "dependencia modular de la torsion no se reconstruye con L_k."
            ),
            "resolucion_no_construida": (
                "los Betti totales se agregan de la tabla bigraduada de "
                "Hochster; no se construye la resolucion libre minimal."
            ),
            "testigos_finitos": (
                "las leyes se verifican en cinco testigos propios y en la "
                "bola Delta^3 para el Laplaciano; no son teoremas universales "
                "computados sobre familias infinitas."
            ),
        },
        "lectura": (
            "Los Betti totales convierten la resolucion libre en una sucesion "
            "de enteros acotada por los coeficientes binomiales de la "
            "profundidad proyectiva: C_3, la esfera y el join son "
            "intersecciones completas en el sentido de Betti, mientras RP^2 y "
            "el toro tienen exceso.  El h-vector separa las esferas de "
            "Gorenstein de las variedades proyectivas: la simetria de "
            "Dehn-Sommerville se rompe en RP^2 y en el toro.  El Laplaciano "
            "de Eckmann-Hodge traduce la homologia racional a modos "
            "armonicos exactos: dim ker(L_k) = beta_k, la energia total es un "
            "entero no negativo y las trazas se cancelan alternadamente."
        ),
    }
