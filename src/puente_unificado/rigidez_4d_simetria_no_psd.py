"""Rigidez en 4D, representacion de tensiones y teorema sin-PSD.

Bloque aditivo ``v0.24.0`` (``H_UNI_103``-``H_UNI_107``) sobre el puente
unificado.  El bloque ``v0.23.0`` cerro el lado dual de la rigidez en 3D;
este sube un piso sin un solo ``float``:

* la identidad de Maxwell-Calladine en cuatro dimensiones para el
  teseracto, el ``16``-celdas y el ``24``-celdas (``H_UNI_103``);
* la matriz de tensiones ``Omega`` de una base de autotensiones en 4D, con
  ``Omega 1 = 0``, ``Omega p_k = 0`` y la cota de rango afin
  ``rango Omega <= n - (dim_aff + 1)`` (``H_UNI_104``);
* la descomposicion exacta de la representacion de tensiones bajo el
  grupo de simetria: ``B4`` para el ``16``-celdas y ``W(D4)`` para el
  ``24``-celdas, con caracteres enteros, multiplicidades por productos
  internos sobre el grupo y un testigo explicito del promedio de
  Reynolds (``H_UNI_105``);
* el **teorema sin-PSD**: si la representacion de tensiones no contiene la
  representacion trivial, entonces no existe una autotension semidefinida
  positiva no nula; el certificado es ``<chi_S, 1> = 0`` (``H_UNI_106``);
* el cierre aditivo con los limites y el contraste con el prestress de
  ``K6`` de ``v0.23.0`` (``H_UNI_107``).

Todo se calcula con ``int``, ``Fraction`` y ``Q(sqrt 5)``; sin ``float``,
red, reloj ni rutas absolutas.  Los ``600``-celdas y ``120``-celdas quedan
explicitamente fuera de alcance: no se afirma ninguna cuenta sobre ellos.
"""

import copy

from .exacto import contiene_float, contiene_ruta_absoluta
from .laplaciano_rigidez_cauchy_dualidad import _CERO, _F5, _UNO, _rango5
from .maxwell_calladine_prestress import (
    autotensiones,
    casos_nuevos,
    dimension_afin,
    es_semidefinida_positiva,
    inercia,
    matriz_rigidez_dim,
    matriz_tensiones,
    subespacio_trivial_dim,
    tension_uniforme_k6,
)

_DIM = 4

# Memoria por proceso del analisis exacto (funcion pura sin argumentos).
_CACHE_ANALISIS = []


def _punto(t):
    return tuple(_F5(v) for v in t)


# ---------------------------------------------------------------------------
# Geometria exacta de los tres politopos de cuatro dimensiones
# ---------------------------------------------------------------------------

def _teseracto():
    """Vertices ``(+-1)^4`` y aristas de distancia de Hamming uno."""
    vertices = []
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for d in range(2):
                    vertices.append(_punto((2 * a - 1, 2 * b - 1,
                                            2 * c - 1, 2 * d - 1)))
    aristas = []
    for i in range(len(vertices)):
        for j in range(i + 1, len(vertices)):
            distintos = sum(1 for k in range(_DIM)
                            if vertices[i][k] != vertices[j][k])
            if distintos == 1:
                aristas.append((i, j))
    return vertices, aristas


def _dieciseis_celdas():
    """Vertices ``+-e_i`` y aristas entre no antipodales (norma ``2``)."""
    vertices = []
    for k in range(_DIM):
        for signo in (1, -1):
            coordenadas = [0] * _DIM
            coordenadas[k] = signo
            vertices.append(_punto(tuple(coordenadas)))
    aristas = []
    for i in range(len(vertices)):
        for j in range(i + 1, len(vertices)):
            distancia = sum((vertices[i][k] - vertices[j][k])
                            * (vertices[i][k] - vertices[j][k])
                            for k in range(_DIM))
            if distancia == 2:
                aristas.append((i, j))
    return vertices, aristas


def _veinticuatro_celdas():
    """Vertices ``(+-1,+-1,0,0)`` por permutaciones; aristas de norma ``2``."""
    vertices = []
    for a in range(_DIM):
        for b in range(a + 1, _DIM):
            for sa in (1, -1):
                for sb in (1, -1):
                    coordenadas = [0] * _DIM
                    coordenadas[a] = sa
                    coordenadas[b] = sb
                    vertices.append(_punto(tuple(coordenadas)))
    aristas = []
    for i in range(len(vertices)):
        for j in range(i + 1, len(vertices)):
            distancia = sum((vertices[i][k] - vertices[j][k])
                            * (vertices[i][k] - vertices[j][k])
                            for k in range(_DIM))
            if distancia == 2:
                aristas.append((i, j))
    return vertices, aristas


def realizaciones_4d():
    """Los tres politopos con sus vertices exactos y su grafo de aristas."""
    tabla = {}
    for nombre, constructor in (("teseracto", _teseracto),
                                ("dieciseis_celdas", _dieciseis_celdas),
                                ("veinticuatro_celdas", _veinticuatro_celdas)):
        vertices, aristas = constructor()
        tabla[nombre] = {
            "puntos": vertices,
            "aristas": aristas,
            "dimension": _DIM,
        }
    return tabla


# ---------------------------------------------------------------------------
# H_UNI_103: identidad de Maxwell-Calladine en 4D
# ---------------------------------------------------------------------------

def _analisis_4d(puntos, aristas):
    n = len(puntos)
    m = len(aristas)
    dimension = _DIM
    rigidez = matriz_rigidez_dim(puntos, aristas, dimension)
    rango = int(_rango5(rigidez, dimension * n))
    trivial = subespacio_trivial_dim(puntos, dimension)
    rango_trivial = int(_rango5(trivial, dimension * n))
    grados_libres = int(dimension * n - rango)
    dof = int(dimension * n - dimension * (dimension + 1) // 2 - rango)
    s = int(m - rango)
    return {
        "vertices": n,
        "aristas": m,
        "dimension": dimension,
        "dimension_afin": int(dimension_afin(puntos)),
        "rango": rango,
        "trivial": rango_trivial,
        "grados_libres": grados_libres,
        "grados_internos": dof,
        "autotensiones": s,
        "maxwell": bool(dof - s
                        == dimension * n - dimension * (dimension + 1) // 2
                        - m),
        "trivial_independiente":
            rango_trivial == dimension * (dimension + 1) // 2,
    }


# ---------------------------------------------------------------------------
# H_UNI_104: matrices de tensiones en 4D
# ---------------------------------------------------------------------------

def _aplica(matriz, vector):
    salida = []
    for fila in matriz:
        total = _CERO
        for a, b in zip(fila, vector):
            if a != _CERO and b != _CERO:
                total = total + a * b
        salida.append(total)
    return salida


def _analisis_tensiones_4d(puntos, aristas, base):
    n = len(puntos)
    cota = int(n - (dimension_afin(puntos) + 1))
    rangos = []
    inercias = []
    anula_uno = []
    anula_puntos = []
    simetrias = []
    for omega in base:
        matriz = matriz_tensiones(n, aristas, omega)
        rangos.append(int(_rango5(matriz, n)))
        inercias.append(list(inercia(matriz)))
        anula_uno.append(all(x == _CERO
                             for x in _aplica(matriz, [_UNO] * n)))
        anula_puntos.append(all(
            all(x == _CERO for x in _aplica(matriz, [p[k] for p in puntos]))
            for k in range(_DIM)))
        simetrias.append(all(matriz[i][j] == matriz[j][i]
                             for i in range(n) for j in range(n)))
    return {
        "vertices": n,
        "aristas": len(aristas),
        "autotensiones": len(base),
        "dimension_afin": int(dimension_afin(puntos)),
        "cota_rango": cota,
        "rangos": rangos,
        "inercias": inercias,
        "anula_uno": bool(all(anula_uno)),
        "anula_puntos": bool(all(anula_puntos)),
        "cota_respetada": bool(all(r <= cota for r in rangos)),
        "simetria": bool(all(simetrias)),
    }


# ---------------------------------------------------------------------------
# H_UNI_105: caracteres del grupo de simetria
# ---------------------------------------------------------------------------

def _matrices_firmadas():
    """Todas las matrices de permutacion con signo ``4 x 4``."""
    salida = []
    for sigma in _permutaciones(4):
        for signos in _signos(4):
            matriz = [[0] * 4 for _ in range(4)]
            for i in range(4):
                matriz[sigma[i]][i] = signos[i]
            salida.append((tuple(tuple(fila) for fila in matriz),
                           tuple(signos)))
    return salida


def _permutaciones(n):
    if n == 0:
        return [()]
    salida = []
    for resto in _permutaciones(n - 1):
        for posicion in range(n):
            salida.append(resto[:posicion] + (n - 1,) + resto[posicion:])
    return salida


def _signos(n):
    if n == 0:
        return [()]
    salida = []
    for resto in _signos(n - 1):
        salida.append(resto + (1,))
        salida.append(resto + (-1,))
    return salida


def _producto(signos):
    total = 1
    for s in signos:
        total *= s
    return total


def _grupo(nombre):
    """``B4`` completa o ``W(D4)`` (signos de producto par)."""
    matrices = _matrices_firmadas()
    if nombre == "B4":
        return matrices
    if nombre == "W(D4)":
        return [(m, s) for m, s in matrices if _producto(s) == 1]
    raise ValueError("grupo desconocido: %s" % nombre)


def _imagen(matriz, punto):
    return tuple(sum(matriz[k][i] * punto[i] for i in range(_DIM))
                 for k in range(_DIM))


def _traza(matriz):
    return sum(matriz[i][i] for i in range(_DIM))


def _traza_cuadrado(matriz):
    return sum(matriz[i][k] * matriz[k][i]
               for i in range(_DIM) for k in range(_DIM))


def _determinante(matriz):
    """Determinante exacto por desarrollo de Laplace (``4 x 4``)."""
    if len(matriz) == 1:
        return matriz[0][0]
    total = 0
    for j in range(len(matriz)):
        menor = [fila[:j] + fila[j + 1:] for fila in matriz[1:]]
        total += ((-1) ** j) * matriz[0][j] * _determinante(menor)
    return total


def _accion_grupo(matriz, indice, posicion, aristas, omega):
    """``(g . omega)(g e) = omega(e)`` sobre las aristas."""
    imagen = [_imagen(matriz, punto) for punto in indice]
    salida = [_CERO] * len(aristas)
    for e, (i, j) in enumerate(aristas):
        a = indice[imagen[i]]
        b = indice[imagen[j]]
        salida[posicion[(min(a, b), max(a, b))]] = omega[e]
    return salida


def _caracteres(puntos, aristas, base, grupo):
    """Caracter de la representacion de tensiones en cada elemento."""
    indice = {punto: i for i, punto in enumerate(puntos)}
    adyacencia = {(min(i, j), max(i, j)) for i, j in aristas}
    posicion = {(min(i, j), max(i, j)): e
                for e, (i, j) in enumerate(aristas)}
    combinacion = [sum((omega[e] for omega in base), _CERO)
                   for e in range(len(aristas))]
    promedio = [_CERO] * len(aristas)
    orden = 0
    suma = 0
    suma_cuadrado = 0
    suma_trivial = 0
    suma_lambda2 = 0
    suma_std_det = 0
    frecuencias = {}
    coincide = True
    preserva = True
    ortogonal = True
    for matriz, signos in grupo:
        orden += 1
        imagen = [_imagen(matriz, punto) for punto in puntos]
        fijos_vertices = sum(1 for i in range(len(puntos))
                             if imagen[i] == puntos[i])
        fijos_aristas = 0
        for i, j in aristas:
            a = indice[imagen[i]]
            b = indice[imagen[j]]
            if (min(a, b), max(a, b)) not in adyacencia:
                preserva = False
            if (a == i and b == j) or (a == j and b == i):
                fijos_aristas += 1
        for k in range(_DIM):
            for l in range(_DIM):
                producto = sum(matriz[k][i] * matriz[l][i]
                               for i in range(_DIM))
                if producto != (1 if k == l else 0):
                    ortogonal = False
        traza = _traza(matriz)
        traza2 = _traza_cuadrado(matriz)
        lambda2 = (traza * traza - traza2) // 2
        signo = _determinante(matriz)
        std_det = traza * signo
        caracter = (fijos_aristas - traza * fijos_vertices
                    + traza + lambda2)
        if caracter != lambda2 + std_det:
            coincide = False
        if base:
            imagen_combinacion = _accion_grupo(
                matriz, indice, posicion, aristas, combinacion)
            promedio = [a + b for a, b in zip(promedio, imagen_combinacion)]
        suma += caracter
        suma_cuadrado += caracter * caracter
        suma_trivial += caracter
        suma_lambda2 += caracter * lambda2
        suma_std_det += caracter * std_det
        frecuencias[caracter] = frecuencias.get(caracter, 0) + 1
    divisor = _F5(orden)
    promedio = [x / divisor for x in promedio]
    return {
        "orden": orden,
        "frecuencias": {str(k): frecuencias[k]
                        for k in sorted(frecuencias)},
        "suma": suma,
        "suma_cuadrado": suma_cuadrado,
        "suma_trivial": suma_trivial,
        "suma_lambda2": suma_lambda2,
        "suma_std_det": suma_std_det,
        "coincide": bool(coincide),
        "preserva": bool(preserva),
        "ortogonal": bool(ortogonal),
        "combinacion_no_nula": bool(any(x != _CERO for x in combinacion)),
        "promedio_nulo": bool(all(x == _CERO for x in promedio)),
    }


def _analisis_simetria(nombre, caso, base, grupo_nombre):
    datos = _caracteres(caso["puntos"], caso["aristas"], base,
                        _grupo(grupo_nombre))
    orden = datos["orden"]
    analisis = _analisis_4d(caso["puntos"], caso["aristas"])
    dim = analisis["autotensiones"]
    if nombre == "dieciseis_celdas":
        descomposicion = "irreducible_2"
        correcta = bool(datos["suma_cuadrado"] // orden == 1
                        and datos["suma_lambda2"] // orden == 0
                        and datos["suma_std_det"] // orden == 0
                        and dim == 2)
    else:
        descomposicion = "Lambda2(std) + std(x)det"
        correcta = bool(datos["coincide"]
                        and datos["suma_lambda2"] // orden == 1
                        and datos["suma_std_det"] // orden == 1
                        and datos["suma_cuadrado"] // orden == 2
                        and dim == 10)
    return {
        "grupo": grupo_nombre,
        "orden": orden,
        "dimension": dim,
        "grados_internos": analisis["grados_internos"],
        "formula_valida": bool(analisis["grados_internos"] == 0),
        "frecuencias": datos["frecuencias"],
        "trivial": int(datos["suma_trivial"] // orden),
        "auto": int(datos["suma_cuadrado"] // orden),
        "lambda2": int(datos["suma_lambda2"] // orden),
        "std_det": int(datos["suma_std_det"] // orden),
        "caracteres_coinciden": datos["coincide"],
        "preserva_aristas": datos["preserva"],
        "ortogonal": datos["ortogonal"],
        "combinacion_no_nula": datos["combinacion_no_nula"],
        "promedio_nulo": datos["promedio_nulo"],
        "descomposicion": descomposicion,
        "descomposicion_ok": bool(correcta),
        "sin_trivial": bool(datos["suma_trivial"] // orden == 0),
    }


# ---------------------------------------------------------------------------
# Datos por caso (una sola vez)
# ---------------------------------------------------------------------------

def analisis_casos_4d():
    """Analisis completo de cada politopo, con una sola eliminacion.

    El resultado se memoriza por proceso: es una funcion pura sin
    argumentos y su calculo exacto es el coste dominante del bloque.  Cada
    llamada devuelve una copia profunda para que ningun consumidor pueda
    alterar la cache compartida.
    """
    if _CACHE_ANALISIS:
        return copy.deepcopy(_CACHE_ANALISIS[0])
    tabla = {}
    for nombre, caso in sorted(realizaciones_4d().items()):
        base = autotensiones(caso["puntos"], caso["aristas"], _DIM)
        tabla[nombre] = {
            "caso": caso,
            "analisis": _analisis_4d(caso["puntos"], caso["aristas"]),
            "base": base,
            "tensiones": _analisis_tensiones_4d(
                caso["puntos"], caso["aristas"], base),
        }
    for nombre, grupo in (("dieciseis_celdas", "B4"),
                          ("veinticuatro_celdas", "W(D4)")):
        tabla[nombre]["simetria"] = _analisis_simetria(
            nombre, tabla[nombre]["caso"], tabla[nombre]["base"], grupo)
    _CACHE_ANALISIS.append(tabla)
    return copy.deepcopy(tabla)


# ---------------------------------------------------------------------------
# Leyes
# ---------------------------------------------------------------------------

def ley_maxwell_4d(datos):
    """``H_UNI_103``: la cuenta dual en cuatro dimensiones."""
    tabla = {nombre: dato["analisis"] for nombre, dato in datos.items()}
    ley = {
        "nombre": "H_UNI_103",
        "detalle": tabla,
        "casos": len(tabla),
        "maxwell": bool(all(d["maxwell"] for d in tabla.values())),
        "trivial_independiente":
            bool(all(d["trivial_independiente"] for d in tabla.values())),
    }
    ley["se_cumple"] = bool(ley["maxwell"] and ley["trivial_independiente"])
    return ley


def ley_tensiones_4d(datos):
    """``H_UNI_104``: tensiones, anulacion afin y cota de rango."""
    tabla = {nombre: dato["tensiones"] for nombre, dato in datos.items()}
    ley = {
        "nombre": "H_UNI_104",
        "detalle": tabla,
        "anula_uno": bool(all(d["anula_uno"] for d in tabla.values())),
        "anula_puntos": bool(all(d["anula_puntos"] for d in tabla.values())),
        "cota_respetada":
            bool(all(d["cota_respetada"] for d in tabla.values())),
        "simetria": bool(all(d["simetria"] for d in tabla.values())),
    }
    ley["se_cumple"] = bool(ley["anula_uno"] and ley["anula_puntos"]
                            and ley["cota_respetada"] and ley["simetria"])
    return ley


def ley_simetria_4d(datos):
    """``H_UNI_105``: descomposicion exacta de la representacion.

    El ``16``-celdas se certifica como irreducible de dimension ``2``
    (``<chi, chi> = 1``, sin componente trivial).  El ``24``-celdas se
    certifica con la identidad de caracteres ``chi_S = chi_Lambda2 +
    chi_std(x)det`` punto por punto en los ``192`` elementos de ``W(D4)``;
    como los caracteres de dos representaciones determinan su tipo, esa
    igualdad es un isomorfismo exacto, no una conjetura.  En ambos casos
    el promedio de Reynolds de la suma de la base es exactamente cero.
    """
    tabla = {nombre: dato["simetria"] for nombre, dato in datos.items()
             if "simetria" in dato}
    ley = {
        "nombre": "H_UNI_105",
        "detalle": tabla,
        "descomposicion_ok":
            bool(all(c["descomposicion_ok"] for c in tabla.values())),
        "sin_trivial": bool(all(c["sin_trivial"] for c in tabla.values())),
        "formula_valida":
            bool(all(c["formula_valida"] for c in tabla.values())),
        "grupos": bool(all(c["preserva_aristas"] and c["ortogonal"]
                           for c in tabla.values())),
        "reynolds": bool(all(c["combinacion_no_nula"]
                             and c["promedio_nulo"]
                             for c in tabla.values())),
    }
    ley["se_cumple"] = bool(ley["descomposicion_ok"] and ley["sin_trivial"]
                            and ley["formula_valida"] and ley["grupos"]
                            and ley["reynolds"])
    return ley


def _contraste_k6():
    """Control positivo de ``v0.23.0`` recalculado, no citado.

    En el ``K6`` (octaedro con sus tres diagonales) la tension uniforme
    ``-4`` en las diagonales y ``2`` en las otras doce aristas es una
    autotension cuya matriz ``Omega`` es semidefinida positiva de inercia
    ``(2, 0, 4)``.  Ese caso si contiene la representacion trivial, de modo
    que el teorema sin-PSD no se le aplica y el contraste es honesto.
    """
    caso = casos_nuevos()["k6"]
    matriz = matriz_tensiones(len(caso["puntos"]), caso["aristas"],
                              tension_uniforme_k6())
    return {
        "caso": "k6",
        "origen": "v0.23.0",
        "inercia": list(inercia(matriz)),
        "prestress_semidefinido": bool(es_semidefinida_positiva(matriz)),
    }


def ley_no_psd(simetria, tensiones):
    """``H_UNI_106``: sin invariantes no hay autotension semidefinida."""
    casos = {}
    for nombre, dato in sorted(simetria["detalle"].items()):
        casos[nombre] = {
            "multiplicidad_trivial": dato["trivial"],
            "autotensiones": tensiones["detalle"][nombre]["autotensiones"],
            "inercias": tensiones["detalle"][nombre]["inercias"],
            "sin_psd": bool(dato["trivial"] == 0),
        }
    ley = {
        "nombre": "H_UNI_106",
        "detalle": casos,
        "sin_psd": bool(all(c["sin_psd"] for c in casos.values())),
        "hipotesis": {
            "grupo_finito": True,
            "accion_ortogonal": bool(
                all(d["ortogonal"] for d in simetria["detalle"].values())),
            "representacion_real": True,
        },
        "contraste": _contraste_k6(),
        "enunciado": (
            "Si la representacion de tensiones S de una realizacion no "
            "contiene la representacion trivial del grupo de simetria, "
            "entonces S no contiene ninguna matriz semidefinida positiva "
            "no nula: el promedio de Reynolds de una tal matriz seria una "
            "autotension invariante no nula, que no existe."
        ),
        "demostracion": (
            "Sea G finito y actue ortogonalmente sobre S. Si Omega en S es "
            "semidefinido positivo, su promedio R(Omega) = |G|^-1 sum_g "
            "g.Omega es semidefinido positivo, esta en S y es G-invariante. "
            "Como S no contiene la representacion trivial, R(Omega) = 0. "
            "La traza es invariante bajo conjugacion ortogonal, luego "
            "tr Omega = tr R(Omega) = 0, y una matriz semidefinida positiva "
            "de traza nula es cero. Por tanto Omega = 0."
        ),
    }
    ley["se_cumple"] = bool(ley["sin_psd"]
                            and ley["hipotesis"]["accion_ortogonal"]
                            and ley["contraste"]["prestress_semidefinido"])
    return ley


def ley_cierre_4d(leyes):
    previas = [ley["se_cumple"] for ley in leyes.values()]
    bloque = {"leyes": leyes}
    return {
        "nombre": "H_UNI_107",
        "sin_float": not contiene_float(bloque),
        "sin_rutas_absolutas": not contiene_ruta_absoluta(bloque),
        "leyes_ok": bool(all(previas)),
        "se_cumple": bool(all(previas)),
        "fuera_de_alcance": ["600-celdas", "120-celdas"],
        "enunciado": (
            "El bloque rigidez_4d_simetria_no_psd es aditivo y "
            "determinista: extiende la identidad de Maxwell-Calladine a "
            "cuatro dimensiones, calcula las matrices de tensiones con su "
            "cota de rango afin, descompone la representacion de tensiones "
            "bajo B4 y W(D4) y certifica el teorema sin-PSD; los "
            "600-celdas y 120-celdas quedan fuera de alcance."
        ),
    }


def construir_rigidez_4d_simetria_no_psd():
    """Construye el bloque ``v0.24.0`` del recibo."""
    datos = analisis_casos_4d()
    leyes = {
        "H_UNI_103": ley_maxwell_4d(datos),
        "H_UNI_104": ley_tensiones_4d(datos),
        "H_UNI_105": ley_simetria_4d(datos),
    }
    leyes["H_UNI_106"] = ley_no_psd(leyes["H_UNI_105"],
                                    leyes["H_UNI_104"])
    leyes["H_UNI_107"] = ley_cierre_4d(leyes)
    tensiones = leyes["H_UNI_104"]["detalle"]
    return {
        "maxwell": leyes["H_UNI_103"]["detalle"],
        "tensiones": tensiones,
        "simetria": leyes["H_UNI_105"]["detalle"],
        "no_psd": leyes["H_UNI_106"],
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "realizaciones": len(tensiones),
            "autotensiones": sum(d["autotensiones"]
                                 for d in tensiones.values()),
            "casos_sin_psd": len(leyes["H_UNI_106"]["detalle"]),
            "leyes": len(leyes),
            "vertices_max": max(d["vertices"] for d in tensiones.values()),
            "aristas_max": max(d["aristas"] for d in tensiones.values()),
        },
    }


__all__ = [
    "realizaciones_4d",
    "analisis_casos_4d",
    "ley_maxwell_4d",
    "ley_tensiones_4d",
    "ley_simetria_4d",
    "ley_no_psd",
    "ley_cierre_4d",
    "construir_rigidez_4d_simetria_no_psd",
]
