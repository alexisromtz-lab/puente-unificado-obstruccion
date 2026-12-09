"""Atlas estructural del prestress ``v0.24.0`` (``H_UNI_108``-``H_UNI_113``).

El bloque ``v0.23.0`` cerro la tabla de ``17`` casos del atlas
Maxwell-Calladine.  Este bloque no anade geometrias nuevas: demuestra la
*estructura* de los certificados que esa tabla ya contenia, y convierte en
teoremas exactos las hipotesis ``H1``, ``H3`` y ``H4`` del informe de
cierre.

* ``H_UNI_108`` (``A1`` / ``H1``): para ``K_{d+2}`` en dimension ``d`` la
  unica autotension es la dependencia afin ``g`` y su matriz de tensiones
  es ``Omega = g g^T = ||g||^2 P``, un proyector ortogonal de rango ``1``
  escalado.  Se certifica en ``d = 2, 3, 4`` con ``int`` y ``Fraction``.
* ``H_UNI_109`` (``A7`` / ``H3``): en ``K4`` menos la arista ``(0,1)`` el
  mecanismo interno es dim ``1``; anclar el par ``(2,3)`` (la arista
  opuesta) lo elimina y anclar cualquier otro par lo conserva.  Es una
  bisagra alrededor de la arista opuesta.
* ``H_UNI_110`` (``A2`` / ``H4``): en el octaedro ``K6`` la
  descomposicion espectral exacta es
  ``Omega = 4 (I + P_antip) - 2 A_oct``; ``Omega^2 = 12 Omega``, traza
  ``24``, rango ``2`` e inercia ``(2,0,4)``, y ``Omega/12`` es proyector.
* ``H_UNI_111`` (``A3``-``A5``): la conica ``K3,3`` satura la cota de
  rango afin (``3 = 6-2-1``) pero es indefinida; el reetiquetado escala
  ``Omega`` por una constante (signo incluido), de modo que el invariante
  es "definida/indefinida"; de las ``10`` biparticiones sobre los ``6``
  puntos, exactamente la alterna ``{0,2,4}|{1,3,5}`` es PSD.
* ``H_UNI_112`` (``A6``-``A7``): la escalera de degeneracion de ``K3,3``
  en 3D da ``s = 0, 1, 4`` y ``dof = 3, 4, 7`` con ``dof - s = 3``
  invariante; los cinco casos con una arista suprimida tienen mecanismo
  interno de dimension ``1`` y el representante canonico (ortogonal a
  los movimientos triviales) mueve mas de la mitad de los vertices.
* ``H_UNI_113``: cierre aditivo, sin ``float`` ni rutas absolutas.

Todo con ``int``, ``Fraction`` y ``Q(sqrt 5)``; sin ``float``, red, reloj
ni rutas absolutas.
"""

import copy

from .exacto import contiene_float, contiene_ruta_absoluta
from .laplaciano_rigidez_cauchy_dualidad import (
    _CERO, _F5, _UNO, _rango5, _texto5, nucleo5,
)
from .maxwell_calladine_prestress import (
    _multiplica,
    _producto_matrices,
    _punto,
    _texto_vector,
    _traza,
    autotensiones,
    casos_nuevos,
    casos_suprimidos,
    dimension_afin,
    equilibrio_autotension,
    es_semidefinida_positiva,
    inercia,
    matriz_rigidez_dim,
    matriz_tensiones,
    subespacio_trivial_dim,
    tension_uniforme_k6,
)

_CACHE = []


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _completa(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def _identidad(n):
    return [[_UNO if i == j else _CERO for j in range(n)] for i in range(n)]


def _pines(puntos, dimension, u, v):
    """Filas que fijan los vertices distintos de ``u`` y ``v``."""
    filas = []
    for k in range(len(puntos)):
        if k in (u, v):
            continue
        for c in range(dimension):
            fila = [_CERO] * (dimension * len(puntos))
            fila[dimension * k + c] = _UNO
            filas.append(fila)
    return filas


def _trivialidad_permitida(triviales, pines):
    """Dimension de las traslaciones/giros compatibles con los anclajes."""
    if not pines:
        return len(triviales)
    # Columnas ``p . t_k`` para cada base trivial ``t_k``; su rango resta.
    columnas = []
    for t in triviales:
        columnas.append([sum((p[a] * t[a] for a in range(len(t))), _CERO)
                         for p in pines])
    filas = [[columnas[k][r] for k in range(len(triviales))]
             for r in range(len(pines))]
    rango = int(_rango5(filas, len(triviales)))
    return len(triviales) - rango


def _ratio_constante(numerador, denominador):
    """Factor ``lambda`` si ``numerador = lambda * denominador``; si no, ``None``."""
    factor = None
    for i in range(len(numerador)):
        for j in range(len(numerador)):
            b = denominador[i][j]
            a = numerador[i][j]
            if b == _CERO:
                if a != _CERO:
                    return None
                continue
            valor = a / b
            if factor is None:
                factor = valor
            elif valor != factor:
                return None
    return factor


# ---------------------------------------------------------------------------
# H_UNI_108 / A1 / H1: proyector de rango 1 para K_{d+2}
# ---------------------------------------------------------------------------

_DATOS_CODIM2 = {
    2: ([(0, 0), (1, 0), (0, 1), (1, 1)], [1, -1, -1, 1]),
    3: ([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)],
        [2, -1, -1, -1, 1]),
    4: ([(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
         (0, 0, 0, 1), (1, 1, 1, 1)], [3, -1, -1, -1, -1, 1]),
}


def codim2():
    """``Omega = g g^T = ||g||^2 P`` para ``K_{d+2}`` en ``d = 2, 3, 4``."""
    detalle = {}
    for d in sorted(_DATOS_CODIM2):
        coordenadas, g = _DATOS_CODIM2[d]
        puntos = [_punto(p) for p in coordenadas]
        n = d + 2
        aristas = _completa(n)
        vector = [_F5(v) for v in g]
        omega = [-vector[i] * vector[j] for (i, j) in aristas]
        matriz = matriz_tensiones(n, aristas, omega)
        ggt = [[vector[i] * vector[j] for j in range(n)] for i in range(n)]
        norma = sum((x * x for x in vector), _CERO)
        cuadrado = _producto_matrices(matriz, matriz)
        proyector = [[matriz[i][j] / norma for j in range(n)] for i in range(n)]
        proyector2 = _producto_matrices(proyector, proyector)
        detalle["d%d" % d] = {
            "dimension": d,
            "vertices": n,
            "aristas": len(aristas),
            "g": _texto_vector(vector),
            "suma_cero": bool(sum(vector, _CERO) == _CERO),
            "norma_cuadrado": _texto5(norma),
            "dim_afin": int(dimension_afin(puntos)),
            "equilibrio": bool(equilibrio_autotension(
                puntos, aristas, omega, d)),
            "autotensiones": len(autotensiones(puntos, aristas, d)),
            "omega_igual_ggt": bool(all(
                matriz[i][j] == ggt[i][j]
                for i in range(n) for j in range(n))),
            "cuadrado_identidad": bool(all(
                cuadrado[i][j] == norma * matriz[i][j]
                for i in range(n) for j in range(n))),
            "proyector_idempotente": bool(all(
                proyector2[i][j] == proyector[i][j]
                for i in range(n) for j in range(n))),
            "rango": int(_rango5(matriz, n)),
            "inercia": list(inercia(matriz)),
            "semidefinida": bool(es_semidefinida_positiva(matriz)),
        }
    return detalle


def ley_codim2():
    """``H_UNI_108``: el proyector de rango 1 en codimension dos."""
    detalle = codim2()
    ok = all(
        c["suma_cero"] and c["dim_afin"] == c["dimension"]
        and c["equilibrio"] and c["autotensiones"] == 1
        and c["omega_igual_ggt"] and c["cuadrado_identidad"]
        and c["proyector_idempotente"] and c["rango"] == 1
        and c["semidefinida"]
        for c in detalle.values())
    return {
        "nombre": "H_UNI_108",
        "detalle": detalle,
        "dimensiones": sorted(c["dimension"] for c in detalle.values()),
        "se_cumple": bool(ok),
        "enunciado": (
            "Para K_{d+2} sobre d+2 puntos afinmente independientes, la "
            "unica autotension es la dependencia afin g (suma cero) con "
            "pesos omega_ij = -g_i g_j, y su matriz de tensiones es "
            "Omega = g g^T = ||g||^2 P, proyector ortogonal de rango 1. "
            "Certificado en d = 2, 3, 4."),
    }


# ---------------------------------------------------------------------------
# H_UNI_109 / A7 / H3: bisagra de la arista opuesta en K4 menos una arista
# ---------------------------------------------------------------------------

def bisagra_k4():
    """Anclar cada par de ``K4 - (0,1)`` y medir los grados internos."""
    caso = casos_suprimidos()["tetraedro_sin_arista"]
    puntos, aristas = caso["puntos"], caso["aristas"]
    n = len(puntos)
    total = 3 * n
    rigidez = matriz_rigidez_dim(puntos, aristas, 3)
    triviales = subespacio_trivial_dim(puntos, 3)
    rango_base = int(_rango5(rigidez, total))
    base_internos = total - rango_base - len(triviales)
    pares = {}
    for (u, v) in _completa(n):
        pines = _pines(puntos, 3, u, v)
        nucleo = total - int(_rango5(rigidez + pines, total))
        permitida = _trivialidad_permitida(triviales, pines)
        internos = nucleo - permitida
        pares["%d,%d" % (u, v)] = {
            "nucleo": nucleo,
            "trivial_permitida": permitida,
            "grados_internos": internos,
            "elimina_mecanismo": bool(internos == 0),
        }
    opuesta = "2,3"
    ok = bool(
        base_internos == 1
        and pares[opuesta]["grados_internos"] == 0
        and all(p["grados_internos"] == 1 for clave, p in pares.items()
                if clave != opuesta))
    return {
        "caso": "tetraedro_sin_arista",
        "arista_suprimida": "0,1",
        "arista_opuesta": opuesta,
        "grados_internos_base": base_internos,
        "pares": pares,
        "se_cumple": ok,
    }


def ley_bisagra():
    """``H_UNI_109``: la bisagra de la arista opuesta."""
    detalle = bisagra_k4()
    return {
        "nombre": "H_UNI_109",
        "detalle": detalle,
        "se_cumple": bool(detalle["se_cumple"]),
        "enunciado": (
            "En K4 menos la arista (0,1) el mecanismo interno tiene "
            "dimension 1. Anclar la arista opuesta (2,3) lo elimina "
            "(grados internos 0) y anclar cualquiera de los otros cinco "
            "pares lo conserva (grados internos 1): es una bisagra "
            "alrededor de la arista opuesta."),
    }


# ---------------------------------------------------------------------------
# H_UNI_110 / A2 / H4: descomposicion espectral de K6
# ---------------------------------------------------------------------------

def k6_espectro():
    """``Omega = 4 (I + P_antip) - 2 A_oct`` y ``Omega^2 = 12 Omega``."""
    caso = casos_nuevos()["k6"]
    puntos, aristas = caso["puntos"], caso["aristas"]
    omega = tension_uniforme_k6()
    matriz = matriz_tensiones(6, aristas, omega)
    largas = {(0, 1), (2, 3), (4, 5)}
    identidad = _identidad(6)
    adyacencia = [[_CERO] * 6 for _ in range(6)]
    antipoda = [[_CERO] * 6 for _ in range(6)]
    for (i, j) in aristas:
        if (i, j) in largas:
            antipoda[i][j] = _UNO
            antipoda[j][i] = _UNO
        else:
            adyacencia[i][j] = _UNO
            adyacencia[j][i] = _UNO
    combinacion = [[
        4 * (identidad[i][j] + antipoda[i][j]) - 2 * adyacencia[i][j]
        for j in range(6)] for i in range(6)]
    cuadrado = _producto_matrices(matriz, matriz)
    proyector = [[matriz[i][j] / 12 for j in range(6)] for i in range(6)]
    proyector2 = _producto_matrices(proyector, proyector)
    afin = [[_UNO] * 6] + [[p[k] for p in puntos] for k in range(3)]
    return {
        "vertices": 6,
        "aristas": len(aristas),
        "omega_arista": "2",
        "omega_diagonal": "-4",
        "descomposicion": bool(all(
            matriz[i][j] == combinacion[i][j]
            for i in range(6) for j in range(6))),
        "cuadrado_12": bool(all(
            cuadrado[i][j] == 12 * matriz[i][j]
            for i in range(6) for j in range(6))),
        "traza": _texto5(_traza(matriz)),
        "rango": int(_rango5(matriz, 6)),
        "inercia": list(inercia(matriz)),
        "semidefinida": bool(es_semidefinida_positiva(matriz)),
        "anula_afin": bool(all(
            all(x == _CERO for x in _multiplica(matriz, v)) for v in afin)),
        "rango_afin": int(_rango5(afin, 6)),
        "proyector_doceavos": bool(all(
            proyector2[i][j] == proyector[i][j]
            for i in range(6) for j in range(6))),
    }


def ley_k6_espectro():
    """``H_UNI_110``: la identidad espectral cerrada del octaedro."""
    detalle = k6_espectro()
    ok = bool(
        detalle["descomposicion"] and detalle["cuadrado_12"]
        and detalle["traza"] == "24" and detalle["rango"] == 2
        and detalle["inercia"] == [2, 0, 4] and detalle["semidefinida"]
        and detalle["anula_afin"] and detalle["rango_afin"] == 4
        and detalle["proyector_doceavos"])
    return {
        "nombre": "H_UNI_110",
        "detalle": detalle,
        "se_cumple": ok,
        "enunciado": (
            "En el octaedro K6 con omega = 2 en las 12 aristas y "
            "omega = -4 en las 3 diagonales, Omega = 4 (I + P_antip) "
            "- 2 A_oct, Omega^2 = 12 Omega, traza 24, rango 2 e inercia "
            "(2,0,4). Sobre span{1,x,y,z} actua como 0 y sobre el "
            "complemento de dimension 2 como 12 I; Omega/12 es proyector."),
    }


# ---------------------------------------------------------------------------
# H_UNI_111 / A3-A5: estructura de la conica K3,3
# ---------------------------------------------------------------------------

def conica_saturacion():
    """``A3``: rango de la conica igual a la cota afin y signo indefinido."""
    caso = casos_nuevos()["k33_conica"]
    puntos, aristas = caso["puntos"], caso["aristas"]
    base = autotensiones(puntos, aristas, 3)
    omega = base[0]
    matriz = matriz_tensiones(6, aristas, omega)
    afin = int(dimension_afin(puntos))
    cota = 6 - (afin + 1)
    rango = int(_rango5(matriz, 6))
    positivos, negativos, ceros = inercia(matriz)
    cuadrado = _producto_matrices(matriz, matriz)
    ratios = set()
    for i in range(6):
        for j in range(6):
            if matriz[i][j] != _CERO:
                ratios.add(cuadrado[i][j] / matriz[i][j])
    return {
        "autotensiones": len(base),
        "dim_afin": afin,
        "cota_rango": cota,
        "rango": rango,
        "satura_cota": bool(rango == cota),
        "inercia": [positivos, negativos, ceros],
        "indefinida": bool(negativos > 0),
        "menores_negativos": sum(
            1 for x in _menores(matriz) if x < _CERO),
        "proyector_escalar": bool(len(ratios) == 1),
        "razones_cuadrado": len(ratios),
        "omega": _texto_vector(omega),
    }


def _menores(matriz):
    from .maxwell_calladine_prestress import menores_principales
    return menores_principales(matriz)


def conica_reetiquetado():
    """``A4``: reetiquetar dentro de una biparticion escala ``Omega``."""
    caso = casos_nuevos()["k33_conica"]
    puntos, aristas = caso["puntos"], caso["aristas"]
    base = autotensiones(puntos, aristas, 3)
    matriz = matriz_tensiones(6, aristas, base[0])
    orden = [0, 2, 1, 3, 4, 5]
    permutados = [puntos[i] for i in orden]
    base2 = autotensiones(permutados, aristas, 3)
    matriz2 = matriz_tensiones(6, aristas, base2[0])
    conjugada = [[matriz[orden[i]][orden[j]] for j in range(6)]
                 for i in range(6)]
    factor = _ratio_constante(matriz2, conjugada)
    p1, n1, c1 = inercia(matriz)
    p2, n2, c2 = inercia(matriz2)
    return {
        "orden": orden,
        "factor": None if factor is None else _texto5(factor),
        "factor_constante": bool(factor is not None),
        "inercia_original": [p1, n1, c1],
        "inercia_reetiquetada": [p2, n2, c2],
        "definida_estable": bool((n1 == 0) == (n2 == 0)),
    }


def conica_biparticiones():
    """``A5``: de las 10 biparticiones, exactamente la alterna es PSD."""
    caso = casos_nuevos()["k33_conica"]
    puntos = caso["puntos"]
    detalle = {}
    psd = []
    for combinacion in _combinaciones(range(6), 3):
        A = tuple(combinacion)
        if 0 not in A:
            continue
        B = tuple(i for i in range(6) if i not in A)
        aristas = [(a, b) for a in A for b in B]
        base = autotensiones(puntos, aristas, 3)
        etiqueta = "".join("A" if i in A else "B" for i in range(6))
        if not base:
            detalle[etiqueta] = {"autotensiones": 0, "psd": False}
            continue
        matriz = matriz_tensiones(6, aristas, base[0])
        positiva = bool(es_semidefinida_positiva(matriz))
        positivos, negativos, ceros = inercia(matriz)
        detalle[etiqueta] = {
            "autotensiones": len(base),
            "inercia": [positivos, negativos, ceros],
            "rango": int(_rango5(matriz, 6)),
            "psd": positiva,
        }
        if positiva:
            psd.append(etiqueta)
    alterna = "ABABAB"
    return {
        "total": len(detalle),
        "psd": len(psd),
        "etiquetas_psd": sorted(psd),
        "alterna": alterna,
        "alterna_es_psd": bool(psd == [alterna]),
        "detalle": detalle,
    }


def _combinaciones(universo, tam):
    universo = list(universo)
    if tam == 0:
        return [()]
    if len(universo) < tam:
        return []
    primero = universo[0]
    sin = _combinaciones(universo[1:], tam - 1)
    con = [(primero,) + resto for resto in sin]
    sin_primero = _combinaciones(universo[1:], tam)
    return con + sin_primero


def conica():
    """``A3``-``A5`` reunidas."""
    saturacion = conica_saturacion()
    reetiquetado = conica_reetiquetado()
    biparticiones = conica_biparticiones()
    return {
        "saturacion": saturacion,
        "reetiquetado": reetiquetado,
        "biparticiones": biparticiones,
    }


def ley_conica():
    """``H_UNI_111``: saturacion afin, reetiquetado y biparticiones."""
    detalle = conica()
    ok = bool(
        detalle["saturacion"]["satura_cota"]
        and detalle["saturacion"]["indefinida"]
        and detalle["saturacion"]["autotensiones"] == 1
        and not detalle["saturacion"]["proyector_escalar"]
        and detalle["reetiquetado"]["factor_constante"]
        and detalle["reetiquetado"]["definida_estable"]
        and detalle["biparticiones"]["total"] == 10
        and detalle["biparticiones"]["alterna_es_psd"])
    return {
        "nombre": "H_UNI_111",
        "detalle": detalle,
        "se_cumple": ok,
        "enunciado": (
            "La conica K3,3 tiene una autotension que satura la cota de "
            "rango afin (rango 3 = 6-2-1) pero es indefinida (2,1,3) y no "
            "es proyector escalar. Reetiquetar dentro de la biparticion "
            "escala Omega por una constante (signo incluido), luego el "
            "invariante es definida/indefinida. De las 10 biparticiones "
            "sobre los 6 puntos de la conica, exactamente la alterna "
            "{0,2,4}|{1,3,5} tiene prestress PSD."),
    }


# ---------------------------------------------------------------------------
# H_UNI_112 / A6-A7: escalera de degeneracion y soporte de mecanismos
# ---------------------------------------------------------------------------

def escalera():
    """``A6``: ``s = 0, 1, 4`` y ``dof = 3, 4, 7`` con ``dof - s = 3``."""
    k33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    realizaciones = {
        "generico": casos_nuevos()["k33_generico"]["puntos"],
        "conica": casos_nuevos()["k33_conica"]["puntos"],
        "colineal": [_punto((t, 0, 0)) for t in range(6)],
    }
    detalle = {}
    for nombre, puntos in realizaciones.items():
        rigidez = matriz_rigidez_dim(puntos, k33, 3)
        rango = int(_rango5(rigidez, 18))
        grados = 18 - 6 - rango
        autos = len(k33) - rango
        detalle[nombre] = {
            "rango": rango,
            "grados_internos": grados,
            "autotensiones": autos,
            "dof_menos_s": grados - autos,
            "dim_afin": int(dimension_afin(puntos)),
        }
    valores = [[d["grados_internos"], d["autotensiones"]]
               for d in detalle.values()]
    return {
        "detalle": detalle,
        "grados_internos": [d["grados_internos"] for d in detalle.values()],
        "autotensiones": [d["autotensiones"] for d in detalle.values()],
        "invariante_dof_menos_s": bool(
            all(d["dof_menos_s"] == 3 for d in detalle.values())),
        "escalera_3_4_7": bool(
            [d["grados_internos"] for d in detalle.values()] == [3, 4, 7]),
        "es_0_1_4": bool(
            [d["autotensiones"] for d in detalle.values()] == [0, 1, 4]),
        "valores": valores,
    }


def mecanismos_suprimidos():
    """``A7``: soporte canonico del mecanismo interno de ``3|V| - 7``.

    El espacio de mecanismos es ``ker R``; contiene los seis movimientos
    triviales.  Su complemento ortogonal ``ker R  cap  T^perp`` es
    canonico (el producto escalar sobre velocidades es canonico y ``T``
    no depende del centro de giro), de dimension ``1`` en los cinco
    casos.  El soporte de ese representante es por tanto un invariante
    de la realizacion, no una eleccion de base.
    """
    detalle = {}
    for nombre, caso in casos_suprimidos().items():
        puntos, aristas = caso["puntos"], caso["aristas"]
        n = len(puntos)
        rigidez = matriz_rigidez_dim(puntos, aristas, 3)
        triviales = subespacio_trivial_dim(puntos, 3)
        internos = nucleo5(rigidez + triviales, 3 * n)
        soporte = []
        for i in range(n):
            if any(internos[0][3 * i + c] != _CERO for c in range(3)):
                soporte.append(i)
        fijos = [i for i in range(n) if i not in soporte]
        detalle[nombre] = {
            "vertices": n,
            "aristas": len(aristas),
            "dimension_interna": len(internos),
            "soporte_canonico": soporte,
            "vertices_moviles": len(soporte),
            "vertices_fijos": fijos,
            "global": bool(2 * len(soporte) > n),
        }
    return detalle


def ley_escalera_mecanismos():
    """``H_UNI_112``: escalera y soporte global de los mecanismos."""
    detalle_escalera = escalera()
    detalle_mecanismos = mecanismos_suprimidos()
    ok = bool(
        detalle_escalera["invariante_dof_menos_s"]
        and detalle_escalera["escalera_3_4_7"]
        and detalle_escalera["es_0_1_4"]
        and all(d["dimension_interna"] == 1 and d["global"]
                for d in detalle_mecanismos.values()))
    return {
        "nombre": "H_UNI_112",
        "escalera": detalle_escalera,
        "mecanismos": detalle_mecanismos,
        "se_cumple": ok,
        "enunciado": (
            "La escalera K3,3 en 3D pasa de (s,dof) = (0,3) generica a "
            "(1,4) coplanar en conica y a (4,7) colineal, con dof-s = 3 "
            "invariante. Los cinco casos m = 3|V|-7 tienen mecanismo "
            "interno de dimension 1; el representante canonico (unico "
            "elemento de ker R ortogonal a los 6 movimientos triviales) "
            "mueve mas de la mitad de los vertices en todos ellos: 4/4, "
            "6/6, 12/12, 8/8 y 19/20, luego no esta confinado a un bloque "
            "rigido pequeno."),
    }


# ---------------------------------------------------------------------------
# Cierre y construccion
# ---------------------------------------------------------------------------

def ley_cierre(leyes):
    """``H_UNI_113``: cierre aditivo del bloque."""
    bloque = {"leyes": leyes}
    previas = [ley["se_cumple"] for ley in leyes.values()]
    return {
        "nombre": "H_UNI_113",
        "sin_float": not contiene_float(bloque),
        "sin_rutas_absolutas": not contiene_ruta_absoluta(bloque),
        "leyes_ok": bool(all(previas)),
        "se_cumple": bool(all(previas)),
        "enunciado": (
            "El bloque atlas_prestress_estructural es aditivo y "
            "determinista: cierra H1, H3 y H4 como teoremas exactos y "
            "fija la estructura A1-A7 del atlas de 17 casos."),
    }


def construir_atlas_prestress_estructural():
    """Construye el bloque ``v0.24.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    codim = codim2()
    bisagra = bisagra_k4()
    k6 = k6_espectro()
    conica_datos = conica()
    escalera_datos = escalera()
    mecanismos = mecanismos_suprimidos()
    leyes = {
        "H_UNI_108": ley_codim2(),
        "H_UNI_109": ley_bisagra(),
        "H_UNI_110": ley_k6_espectro(),
        "H_UNI_111": ley_conica(),
        "H_UNI_112": ley_escalera_mecanismos(),
    }
    leyes["H_UNI_113"] = ley_cierre(leyes)
    bloque = {
        "codim2": codim,
        "bisagra": bisagra,
        "k6_espectral": k6,
        "conica": conica_datos,
        "escalera": escalera_datos,
        "mecanismos": mecanismos,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "dimensiones_codim2": len(codim),
            "biparticiones": conica_datos["biparticiones"]["total"],
            "casos_suprimidos": len(mecanismos),
            "leyes": len(leyes),
        },
    }
    _CACHE.append(bloque)
    return copy.deepcopy(bloque)


__all__ = [
    "codim2",
    "bisagra_k4",
    "k6_espectro",
    "conica",
    "escalera",
    "mecanismos_suprimidos",
    "ley_codim2",
    "ley_bisagra",
    "ley_k6_espectro",
    "ley_conica",
    "ley_escalera_mecanismos",
    "ley_cierre",
    "construir_atlas_prestress_estructural",
]
