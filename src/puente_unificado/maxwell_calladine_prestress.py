"""Maxwell-Calladine, autotensiones y estabilidad de prestress.

Bloque aditivo ``v0.23.0`` (``H_UNI_98``-``H_UNI_102``) sobre el puente
unificado.  El bloque anterior midio el rango de ``R(p)``; este cierra su
**lado dual** sin un solo ``float``:

* la identidad de Maxwell-Calladine ``dof_int - s = d n - d(d+1)/2 - m``
  en diecisiete realizaciones: los siete casos platonicos de ``H_UNI_94``,
  cinco realizaciones nuevas (``K33`` en 2D, ``K33`` generico en 3D,
  ``K33`` sobre una conica plana, ``K5`` y ``K6``) y las cinco
  realizaciones isostaticas de ``H_UNI_95`` con una arista suprimida
  (``m = 3|V| - 7``, un grado interno y ninguna autotension)
  (``H_UNI_98``);
* la matriz de tensiones ``Omega(omega)`` de cada autotension, con
  ``Omega = Omega^T``, ``Omega 1 = 0``, ``Omega p_k = 0`` y la cota de
  rango afin ``rango Omega <= n - (dim_aff + 1)`` (``H_UNI_99``); la
  identidad estructural es ``Omega = B^T diag(omega) B`` con ``B`` la
  matriz de incidencia ``m x n``, no ``R^T diag(omega) R``, que es un
  objeto ``dn x dn``;
* la dualidad de Gale en ``n = d + 2``: el vector ``g`` de ``K5`` con
  ``sum g_i = 0`` y ``sum g_i p_i = 0`` produce ``omega_ij = -g_i g_j``
  y ``Omega = g g^T >= 0`` de rango ``1 = n - d - 1`` (``H_UNI_100``);
* el certificado de prestress de ``K6``: la tension uniforme da
  ``Omega^2 = 12 Omega``, ``tr Omega = 24``, rango ``2 = n - 4``, cero
  menores principales negativos y ``Omega >= 0``; el control negativo de
  la conica da inercia ``(2, 1, 3)`` y ``35`` menores negativos, sin
  tension semidefinida posible; el contraste dimensional con
  ``H_UNI_95`` (``planos_paralelos`` rango ``9`` y ``s = 0`` frente a la
  conica rango ``8`` y ``s = 1``) se certifica en el mismo bloque
  (``H_UNI_101``);
* el cierre aditivo con los limites y el recuento de autotensiones
  (``H_UNI_102``).

Todo se calcula con ``int``, ``Fraction`` y ``Q(sqrt 5)``; sin ``float``,
red, reloj ni rutas absolutas.
"""

from .exacto import contiene_float, contiene_ruta_absoluta
from .laplaciano_rigidez_cauchy_dualidad import (
    _CERO,
    _F5,
    _UNO,
    _rango5,
    _texto5,
    aristas_solidos,
    contraste_k33,
    coordenadas_solidos,
    nucleo5,
    refuerzos_solidos,
)
from .rigidez_grados_libertad_platonica import _puntos


# ---------------------------------------------------------------------------
# Geometria de los cinco casos nuevos
# ---------------------------------------------------------------------------

def _punto(t):
    return tuple(_F5(v) for v in t)


def casos_nuevos():
    """Los cinco casos que no cubre el bloque ``v0.22.0``.

    ``dimension`` es la del espacio ambiente; ``puntos`` usa ``Q(sqrt 5)``
    para que la aritmetica sea la misma que la del resto del puente.
    """
    k33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    conica = [(t, t * t, 0) for t in range(6)]
    octaedro = [(1, 0, 0), (-1, 0, 0), (0, 1, 0),
                (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    k6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    return {
        "k33_2d": {
            "puntos": [_punto(p[:2]) for p in _puntos(6, 3)],
            "aristas": k33,
            "dimension": 2,
        },
        "k33_generico": {
            "puntos": [_punto(p) for p in _puntos(6, 3)],
            "aristas": k33,
            "dimension": 3,
        },
        "k33_conica": {
            "puntos": [_punto(p) for p in conica],
            "aristas": k33,
            "dimension": 3,
        },
        "k5": {
            "puntos": [_punto(p) for p in
                       [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1),
                        (1, 1, 1)]],
            "aristas": [(i, j) for i in range(5) for j in range(i + 1, 5)],
            "dimension": 3,
        },
        "k6": {
            "puntos": [_punto(p) for p in octaedro],
            "aristas": k6,
            "dimension": 3,
        },
    }


def casos_suprimidos():
    """Las cinco realizaciones isostaticas con una arista suprimida.

    Son los cinco casos de ``H_UNI_95`` (``m = 3 |V| - 6``) sin su primera
    arista en el orden canonico que fija ``cauchy_dehn``: quedan
    ``m = 3 |V| - 7``, un grado interno y ninguna autotension.
    """
    coordenadas = coordenadas_solidos()
    aristas = aristas_solidos()
    refuerzos = refuerzos_solidos()
    casos = [
        ("tetraedro_sin_arista", coordenadas["tetraedro"],
         aristas["tetraedro"]),
        ("octaedro_sin_arista", coordenadas["octaedro"],
         aristas["octaedro"]),
        ("icosaedro_sin_arista", coordenadas["icosaedro"],
         aristas["icosaedro"]),
        ("cubo_refuerzo_sin_arista", coordenadas["cubo"],
         refuerzos["cubo_refuerzo"]),
        ("dodecaedro_refuerzo_sin_arista", coordenadas["dodecaedro"],
         refuerzos["dodecaedro_refuerzo"]),
    ]
    return {
        nombre: {
            "puntos": list(puntos),
            "aristas": sorted(lista)[1:],
            "dimension": 3,
        }
        for nombre, puntos, lista in casos
    }


# ---------------------------------------------------------------------------
# Algebra exacta: rigidez en dimension d, autotensiones e inercia
# ---------------------------------------------------------------------------

def matriz_rigidez_dim(puntos, aristas, dimension):
    """Matriz ``|E| x (d |V|)`` de una realizacion en dimension ``d``."""
    filas = []
    for i, j in aristas:
        fila = [_CERO] * (dimension * len(puntos))
        for k in range(dimension):
            fila[dimension * i + k] = puntos[i][k] - puntos[j][k]
            fila[dimension * j + k] = puntos[j][k] - puntos[i][k]
        filas.append(fila)
    return filas


def subespacio_trivial_dim(puntos, dimension):
    """``d`` traslaciones y ``d(d-1)/2`` giros infinitesimales."""
    n = dimension * len(puntos)
    salida = []
    for k in range(dimension):
        vector = [_CERO] * n
        for i in range(len(puntos)):
            vector[dimension * i + k] = _UNO
        salida.append(vector)
    for a in range(dimension):
        for b in range(a + 1, dimension):
            vector = [_CERO] * n
            for i in range(len(puntos)):
                vector[dimension * i + a] = puntos[i][b]
                vector[dimension * i + b] = -puntos[i][a]
            salida.append(vector)
    return salida


def autotensiones(puntos, aristas, dimension):
    """Base canonica de ``ker R(p)^T``: las autotensiones de la realizacion."""
    rigidez = matriz_rigidez_dim(puntos, aristas, dimension)
    filas = [[rigidez[e][v] for e in range(len(aristas))]
             for v in range(dimension * len(puntos))]
    return nucleo5(filas, len(aristas))


def equilibrio_autotension(puntos, aristas, omega, dimension):
    """``R(p)^T omega = 0`` escrito como balance en cada vertice."""
    for i in range(len(puntos)):
        for k in range(dimension):
            total = _CERO
            for e, (a, b) in enumerate(aristas):
                if a == i:
                    total = total + omega[e] * (puntos[a][k] - puntos[b][k])
                elif b == i:
                    total = total + omega[e] * (puntos[b][k] - puntos[a][k])
            if total != _CERO:
                return False
    return True


def matriz_tensiones(vertices, aristas, omega):
    """``Omega_ij = -omega_ij`` fuera de la diagonal, ``sum_j omega_ij`` en ella."""
    matriz = [[_CERO] * vertices for _ in range(vertices)]
    for (i, j), peso in zip(aristas, omega):
        matriz[i][j] = matriz[i][j] - peso
        matriz[j][i] = matriz[j][i] - peso
        matriz[i][i] = matriz[i][i] + peso
        matriz[j][j] = matriz[j][j] + peso
    return matriz


def _multiplica(matriz, vector):
    salida = []
    for fila in matriz:
        total = _CERO
        for a, b in zip(fila, vector):
            if a != _CERO and b != _CERO:
                total = total + a * b
        salida.append(total)
    return salida


def _producto_matrices(a, b):
    n = len(a)
    m = len(b[0])
    salida = [[_CERO] * m for _ in range(n)]
    for i in range(n):
        for k in range(len(b)):
            if a[i][k] == _CERO:
                continue
            for j in range(m):
                if b[k][j] != _CERO:
                    salida[i][j] = salida[i][j] + a[i][k] * b[k][j]
    return salida


def _traspuesta(matriz):
    return [list(fila) for fila in zip(*matriz)]


def _traza(matriz):
    total = _CERO
    for i in range(len(matriz)):
        total = total + matriz[i][i]
    return total


def dimension_afin(puntos):
    """Rango de las diferencias ``p_i - p_0``: la dimension del afinn de puntos."""
    if len(puntos) < 2:
        return 0
    filas = []
    for i in range(1, len(puntos)):
        filas.append([puntos[i][k] - puntos[0][k]
                      for k in range(len(puntos[0]))])
    return int(_rango5(filas, len(puntos[0])))


def inercia(matriz):
    """Inercia exacta ``(positivos, negativos, ceros)`` por congruencia.

    Usa pivotes diagonales y, cuando la diagonal activa es nula pero queda
    un par con entrada no nula, el bloque ``[[0, b], [b, c]]`` de
    determinante ``-b^2 < 0``, que aporta un positivo y un negativo y se
    elimina con su complemento de Schur.
    """
    a = [[x if isinstance(x, _F5) else _F5(x) for x in fila]
         for fila in matriz]
    activos = list(range(len(a)))
    positivos = negativos = ceros = 0
    while activos:
        pivote = None
        for i in activos:
            if a[i][i] != _CERO:
                pivote = i
                break
        if pivote is not None:
            valor = a[pivote][pivote]
            if _F5(0) < valor:
                positivos += 1
            else:
                negativos += 1
            for i in activos:
                if i == pivote or a[i][pivote] == _CERO:
                    continue
                factor = a[i][pivote] / valor
                for j in activos:
                    if a[pivote][j] != _CERO:
                        a[i][j] = a[i][j] - factor * a[pivote][j]
            for i in activos:
                a[i][pivote] = _CERO
                a[pivote][i] = _CERO
            activos.remove(pivote)
            continue
        par = None
        for x in range(len(activos)):
            for y in range(x + 1, len(activos)):
                if a[activos[x]][activos[y]] != _CERO:
                    par = (activos[x], activos[y])
                    break
            if par is not None:
                break
        if par is None:
            ceros += len(activos)
            break
        i, j = par
        b = a[i][j]
        c = a[j][j]
        positivos += 1
        negativos += 1
        # B = [[0, b], [b, c]], B^-1 = [[-c/b^2, 1/b], [1/b, 0]]
        inv00 = -c / (b * b)
        inv01 = _UNO / b
        for x in activos:
            if x == i or x == j:
                continue
            cx1 = a[x][i]
            cx2 = a[x][j]
            if cx1 == _CERO and cx2 == _CERO:
                continue
            for y in activos:
                if y == i or y == j:
                    continue
                valor = (cx1 * (inv00 * a[i][y] + inv01 * a[j][y])
                         + cx2 * (inv01 * a[i][y]))
                a[x][y] = a[x][y] - valor
        for x in activos:
            a[x][i] = _CERO
            a[x][j] = _CERO
            a[i][x] = _CERO
            a[j][x] = _CERO
        activos = [x for x in activos if x != i and x != j]
    return (positivos, negativos, ceros)


def es_semidefinida_positiva(matriz):
    """``A >= 0`` exacto: sin valores propios negativos por la inercia."""
    positivos, negativos, _ = inercia(matriz)
    return negativos == 0 and (positivos > 0 or len(matriz) == 0)


def _texto_matriz(matriz):
    return [[_texto5(x) for x in fila] for fila in matriz]


def _texto_vector(vector):
    return [_texto5(x) for x in vector]


# ---------------------------------------------------------------------------
# Incidencia, tension desde B y menores principales exactos
# ---------------------------------------------------------------------------

def matriz_incidencia(vertices, aristas):
    """``B`` de ``m x n`` con ``B[e][i] = 1`` y ``B[e][j] = -1``."""
    matriz = [[_CERO] * vertices for _ in range(len(aristas))]
    for e, (i, j) in enumerate(aristas):
        matriz[e][i] = _UNO
        matriz[e][j] = -_UNO
    return matriz


def tension_desde_incidencia(incidencia, omega):
    """``B^T diag(omega) B``: la forma bilineal de la incidencia."""
    n = len(incidencia[0])
    salida = [[_CERO] * n for _ in range(n)]
    for fila, peso in zip(incidencia, omega):
        if peso == _CERO:
            continue
        for i in range(n):
            if fila[i] == _CERO:
                continue
            for j in range(n):
                if fila[j] != _CERO:
                    salida[i][j] = salida[i][j] + peso * fila[i] * fila[j]
    return salida


def _determinante(matriz):
    """Determinante exacto por eliminacion de Gauss con pivoteo."""
    a = [[x if isinstance(x, _F5) else _F5(x) for x in fila]
         for fila in matriz]
    n = len(a)
    determinante = _UNO
    for columna in range(n):
        pivote = None
        for i in range(columna, n):
            if a[i][columna] != _CERO:
                pivote = i
                break
        if pivote is None:
            return _CERO
        if pivote != columna:
            a[columna], a[pivote] = a[pivote], a[columna]
            determinante = -determinante
        determinante = determinante * a[columna][columna]
        for i in range(columna + 1, n):
            if a[i][columna] == _CERO:
                continue
            factor = a[i][columna] / a[columna][columna]
            for j in range(columna, n):
                if a[columna][j] != _CERO:
                    a[i][j] = a[i][j] - factor * a[columna][j]
    return determinante


def _combinaciones(universo, tam):
    universo = list(universo)
    if tam == 0:
        yield ()
        return
    for i, valor in enumerate(universo):
        for resto in _combinaciones(universo[i + 1:], tam - 1):
            yield (valor,) + resto


def menores_principales(matriz):
    """Determinantes de todos los menores principales no vacios.

    El orden es canonico (tamanos crecientes y combinaciones
    lexicograficas), de modo que la lista es determinista.
    """
    n = len(matriz)
    salida = []
    for tam in range(1, n + 1):
        for combinacion in _combinaciones(range(n), tam):
            salida.append(_determinante(
                [[matriz[i][j] for j in combinacion] for i in combinacion]))
    return salida


def psd_por_menores(matriz):
    """``A >= 0`` exacto: todos los menores principales son no negativos."""
    return all(x >= _CERO for x in menores_principales(matriz))


# ---------------------------------------------------------------------------
# H_UNI_98: identidad de Maxwell-Calladine
# ---------------------------------------------------------------------------

def _analisis_caso(puntos, aristas, dimension):
    n = len(puntos)
    m = len(aristas)
    rango = int(_rango5(matriz_rigidez_dim(puntos, aristas, dimension),
                        dimension * n))
    rigidez = matriz_rigidez_dim(puntos, aristas, dimension)
    trivial = subespacio_trivial_dim(puntos, dimension)
    rango_trivial = int(_rango5(trivial, dimension * n))
    grados_libres = int(dimension * n - rango)
    dof = int(dimension * n - dimension * (dimension + 1) // 2 - rango)
    s = int(m - rango)
    return {
        "vertices": n,
        "aristas": m,
        "dimension": dimension,
        "rango": rango,
        "trivial": rango_trivial,
        "grados_libres": grados_libres,
        "grados_internos": dof,
        "autotensiones": s,
        "maxwell": bool(dof - s
                        == dimension * n - dimension * (dimension + 1) // 2
                        - m),
        "trivial_anula": all(
            all(x == _CERO for x in _multiplica(rigidez, v))
            for v in trivial),
        "trivial_independiente": rango_trivial
        == dimension * (dimension + 1) // 2,
    }


def analisis_maxwell(laplaciano):
    """Identidad de Maxwell-Calladine en los diecisiete casos certificados."""
    tabla = {}
    for nombre in sorted(laplaciano):
        dato = laplaciano[nombre]
        vertices = dato["vertices"]
        aristas = dato["aristas"]
        rango = dato["rango_rigidez"]
        dof = dato["grados_internos"]
        s = aristas - rango
        tabla[nombre] = {
            "vertices": vertices,
            "aristas": aristas,
            "dimension": 3,
            "rango": rango,
            "trivial": dato["trivial"],
            "grados_libres": 3 * vertices - rango,
            "grados_internos": dof,
            "autotensiones": s,
            "maxwell": bool(dof - s == 3 * vertices - 6 - aristas),
            "trivial_anula": dato["trivial_anula"],
            "trivial_independiente": dato["trivial"] == 6,
            "fuente": "v0.22.0",
        }
    for nombre, caso in sorted(casos_nuevos().items()):
        dato = _analisis_caso(caso["puntos"], caso["aristas"],
                              caso["dimension"])
        dato["fuente"] = "v0.23.0"
        tabla[nombre] = dato
    for nombre, caso in sorted(casos_suprimidos().items()):
        dato = _analisis_caso(caso["puntos"], caso["aristas"],
                              caso["dimension"])
        dato["fuente"] = "v0.23.0"
        tabla[nombre] = dato
    return tabla


def ley_maxwell(laplaciano):
    """``H_UNI_98``: la cuenta dual ``dof_int - s = d n - C_d - m``."""
    tabla = analisis_maxwell(laplaciano)
    esperados = {
        "cubo": (8, 12, 6, 0),
        "cubo_refuerzo": (8, 18, 0, 0),
        "cubo_refuerzo_sin_arista": (8, 17, 1, 0),
        "dodecaedro": (20, 30, 24, 0),
        "dodecaedro_refuerzo": (20, 54, 0, 0),
        "dodecaedro_refuerzo_sin_arista": (20, 53, 1, 0),
        "icosaedro": (12, 30, 0, 0),
        "icosaedro_sin_arista": (12, 29, 1, 0),
        "k33_2d": (6, 9, 0, 0),
        "k33_generico": (6, 9, 3, 0),
        "k33_conica": (6, 9, 4, 1),
        "k5": (5, 10, 0, 1),
        "k6": (6, 15, 0, 3),
        "octaedro": (6, 12, 0, 0),
        "octaedro_sin_arista": (6, 11, 1, 0),
        "tetraedro": (4, 6, 0, 0),
        "tetraedro_sin_arista": (4, 5, 1, 0),
    }
    detalle = {}
    for nombre in sorted(tabla):
        dato = tabla[nombre]
        detalle[nombre] = {
            "vertices": dato["vertices"],
            "aristas": dato["aristas"],
            "rango": dato["rango"],
            "grados_internos": dato["grados_internos"],
            "autotensiones": dato["autotensiones"],
            "fuente": dato["fuente"],
        }
    return {
        "nombre": "H_UNI_98",
        "detalle": detalle,
        "casos": len(tabla),
        "identidades": sum(1 for d in tabla.values() if d["maxwell"]),
        "autotensiones_totales": sum(d["autotensiones"]
                                     for d in tabla.values()),
        "se_cumple": bool(
            len(tabla) == 17
            and all(d["maxwell"] and d["trivial_anula"]
                    and d["trivial_independiente"] for d in tabla.values())
            and all(tabla[n]["vertices"] == e[0]
                    and tabla[n]["aristas"] == e[1]
                    and tabla[n]["grados_internos"] == e[2]
                    and tabla[n]["autotensiones"] == e[3]
                    for n, e in esperados.items())),
        "enunciado": (
            "Para R(p) en M_{m x dn} con subespacio trivial de dimension "
            "d(d+1)/2 se cumple dof_int - s = d n - d(d+1)/2 - m: los siete "
            "casos platonicos tienen s = 0 (su flexibilidad es cinematica "
            "pura: cubo 6 y dodecaedro 24), K33 es isostatico en 2D, K33 "
            "generico en 3D tiene 3 grados internos y s = 0, K33 sobre la "
            "conica tiene 4 grados internos y s = 1, K5 tiene s = 1 y K6 "
            "tiene s = 3; las cinco realizaciones isostaticas de H_UNI_95 "
            "con una arista suprimida (m = 3|V| - 7) tienen exactamente un "
            "grado interno y ninguna autotension."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_99: matriz de tensiones y cota de rango afin
# ---------------------------------------------------------------------------

def _analisis_tensiones(nombre, puntos, aristas):
    n = len(puntos)
    s = len(aristas) - int(_rango5(
        matriz_rigidez_dim(puntos, aristas, 3), 3 * n))
    base = autotensiones(puntos, aristas, 3)
    afin = dimension_afin(puntos)
    cota = n - (afin + 1)
    incidencia = matriz_incidencia(n, aristas)
    matrices = []
    ok = True
    rangos = []
    for omega in base:
        simetria = True
        matriz = matriz_tensiones(n, aristas, omega)
        for i in range(n):
            for j in range(n):
                if matriz[i][j] != matriz[j][i]:
                    simetria = False
        unos = [sum((matriz[i][j] for j in range(n)), _CERO)
                for i in range(n)]
        anula_unos = all(x == _CERO for x in unos)
        anula_puntos = True
        for k in range(3):
            vector = [puntos[i][k] for i in range(n)]
            if any(x != _CERO for x in _multiplica(matriz, vector)):
                anula_puntos = False
        rango = int(_rango5(matriz, n))
        rangos.append(rango)
        equilibrio = equilibrio_autotension(puntos, aristas, omega, 3)
        desde_incidencia = tension_desde_incidencia(incidencia, omega)
        incidencia_ok = all(desde_incidencia[i][j] == matriz[i][j]
                            for i in range(n) for j in range(n))
        menores = menores_principales(matriz)
        negativos = sum(1 for x in menores if x < _CERO)
        ok = (ok and simetria and anula_unos and anula_puntos
              and equilibrio and incidencia_ok)
        matrices.append({
            "omega": _texto_vector(omega),
            "omega_no_nula": bool(any(x != _CERO for x in omega)),
            "matriz": _texto_matriz(matriz),
            "rango": rango,
            "simetrica": bool(simetria),
            "anula_unos": bool(anula_unos),
            "anula_puntos": bool(anula_puntos),
            "equilibrio": bool(equilibrio),
            "cota_ok": bool(rango <= cota),
            "incidencia_ok": bool(incidencia_ok),
            "menores_total": len(menores),
            "menores_negativos": negativos,
            "psd_menores": bool(negativos == 0),
        })
    return {
        "vertices": n,
        "aristas": len(aristas),
        "dim_afin": afin,
        "cota_rango": cota,
        "autotensiones": s,
        "base": matrices,
        "rangos": rangos,
        "se_cumple": bool(ok and len(base) == s
                          and all(m["cota_ok"] for m in matrices)),
    }


def ley_matriz_tensiones():
    """``H_UNI_99``: ``Omega 1 = Omega p = 0`` y cota afin de rango."""
    casos = casos_nuevos()
    detalle = {}
    for nombre in ("k33_conica", "k5", "k6"):
        caso = casos[nombre]
        detalle[nombre] = _analisis_tensiones(
            nombre, caso["puntos"], caso["aristas"])
    return {
        "nombre": "H_UNI_99",
        "detalle": detalle,
        "autotensiones": sum(d["autotensiones"]
                             for d in detalle.values()),
        "se_cumple": bool(
            all(d["se_cumple"] for d in detalle.values())
            and sum(d["autotensiones"] for d in detalle.values()) == 5),
        "enunciado": (
            "Para cada autotension omega de K33 sobre la conica, K5 y K6, "
            "Omega(omega) es simetrica, anula el vector de unos y cada "
            "coordenada afin, Omega 1 = Omega p_k = 0, coincide entrada a "
            "entrada con B^T diag(omega) B (B la incidencia m x n) y su "
            "rango respeta la cota afin rango Omega <= n - (dim_aff + 1): "
            "rango 3 = 6-3 en la conica coplanar, rango 1 = 5-4 en K5 y "
            "rango 2 = 6-4 en K6; la cota n-4 seria falsa para la conica. "
            "R^T diag(omega) R es otra matriz, de tamano dn x dn, y no "
            "coincide con Omega."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_100: dualidad de Gale para K5
# ---------------------------------------------------------------------------

def ley_gale():
    """``H_UNI_100``: ``g`` de Gale, ``omega = -g g^T`` y ``Omega = g g^T``."""
    caso = casos_nuevos()["k5"]
    puntos, aristas = caso["puntos"], caso["aristas"]
    g = [_F5(v) for v in (2, -1, -1, -1, 1)]
    suma = sum(g, _CERO)
    momento = [_CERO, _CERO, _CERO]
    for gi, p in zip(g, puntos):
        for k in range(3):
            momento[k] = momento[k] + gi * p[k]
    omega = [-gi * gj for (i, j), gi, gj in
             ((par, g[par[0]], g[par[1]]) for par in aristas)]
    matriz = matriz_tensiones(5, aristas, omega)
    gramo = [[g[i] * g[j] for j in range(5)] for i in range(5)]
    gale_ok = suma == _CERO and all(x == _CERO for x in momento)
    equilibrio = equilibrio_autotension(puntos, aristas, omega, 3)
    coincide = all(matriz[i][j] == gramo[i][j]
                   for i in range(5) for j in range(5))
    rango = int(_rango5(matriz, 5))
    iner = inercia(matriz)
    menores = menores_principales(matriz)
    negativos = sum(1 for x in menores if x < _CERO)
    return {
        "nombre": "H_UNI_100",
        "gale": _texto_vector(g),
        "suma": _texto5(suma),
        "momento": _texto_vector(momento),
        "omega": _texto_vector(omega),
        "matriz": _texto_matriz(matriz),
        "rango": rango,
        "inercia": list(iner),
        "menores_total": len(menores),
        "menores_negativos": negativos,
        "psd_menores": bool(negativos == 0),
        "gale_ok": bool(gale_ok),
        "equilibrio": bool(equilibrio),
        "coincide_gramo": bool(coincide),
        "semidefinida": bool(es_semidefinida_positiva(matriz)),
        "se_cumple": bool(gale_ok and equilibrio and coincide
                          and rango == 1 and iner == (1, 0, 4)
                          and negativos == 0),
        "enunciado": (
            "En K5, n = d + 2 = 5, el vector de Gale g = (2,-1,-1,-1,1) "
            "cumple sum g_i = 0 y sum g_i p_i = 0; la autotension unica es "
            "omega_ij = -g_i g_j y su matriz de tensiones es "
            "Omega = g g^T >= 0, de rango 1 = n - d - 1 e inercia (1,0,4): "
            "es un certificado de estabilidad de prestress en el sentido de "
            "Connelly, cuyas hipotesis algebraicas se certifican aqui."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_101: K6 con prestress y la conica como control negativo
# ---------------------------------------------------------------------------

def tension_uniforme_k6():
    """``-4`` en las tres diagonales largas y ``2`` en las otras doce."""
    caso = casos_nuevos()["k6"]
    largas = {(0, 1), (2, 3), (4, 5)}
    return [-_F5(4) if par in largas else _F5(2)
            for par in caso["aristas"]]


def ley_prestress():
    """``H_UNI_101``: ``Omega^2 = 12 Omega`` en K6 e inercia indefinida en la conica."""
    caso = casos_nuevos()["k6"]
    puntos, aristas = caso["puntos"], caso["aristas"]
    omega = tension_uniforme_k6()
    matriz = matriz_tensiones(6, aristas, omega)
    equilibrio = equilibrio_autotension(puntos, aristas, omega, 3)
    cuadrado = _producto_matrices(matriz, matriz)
    doce = [[matriz[i][j] * _F5(12) for j in range(6)] for i in range(6)]
    annihilator = all(cuadrado[i][j] == doce[i][j]
                      for i in range(6) for j in range(6))
    traza = _traza(matriz)
    rango = int(_rango5(matriz, 6))
    iner = inercia(matriz)
    menores_k6 = menores_principales(matriz)
    negativos_k6 = sum(1 for x in menores_k6 if x < _CERO)
    conica = casos_nuevos()["k33_conica"]
    base_conica = autotensiones(conica["puntos"], conica["aristas"], 3)
    indefinidas = []
    negativos_conica = []
    for w in base_conica:
        m = matriz_tensiones(6, conica["aristas"], w)
        indefinidas.append(list(inercia(m)))
        negativos_conica.append(
            sum(1 for x in menores_principales(m) if x < _CERO))
    k33 = contraste_k33()
    mconica = len(conica["aristas"])
    contraste = {
        "planos_paralelos": {
            "rango": k33["planos_paralelos"]["rango_3d"],
            "grados_internos": k33["planos_paralelos"]
            ["grados_internos_3d"],
            "autotensiones": mconica
            - k33["planos_paralelos"]["rango_3d"],
        },
        "conica": {
            "rango": k33["conica"]["rango_3d"],
            "grados_internos": k33["conica"]["grados_internos_3d"],
            "autotensiones": k33["conica"]["autostress_3d"],
        },
    }
    contraste["ok"] = bool(
        contraste["planos_paralelos"]
        == {"rango": 9, "grados_internos": 3, "autotensiones": 0}
        and contraste["conica"]
        == {"rango": 8, "grados_internos": 4, "autotensiones": 1})
    return {
        "nombre": "H_UNI_101",
        "k6": {
            "omega": _texto_vector(omega),
            "matriz": _texto_matriz(matriz),
            "equilibrio": bool(equilibrio),
            "omega_cuadrado_12_omega": bool(annihilator),
            "traza": _texto5(traza),
            "rango": rango,
            "inercia": list(iner),
            "semidefinida": bool(es_semidefinida_positiva(matriz)),
            "espectro": "{12,12,0,0,0,0}",
            "cota_ok": bool(rango <= 2),
            "menores_total": len(menores_k6),
            "menores_negativos": negativos_k6,
            "psd_menores": bool(negativos_k6 == 0),
        },
        "conica": {
            "autotensiones": len(base_conica),
            "inercias": indefinidas,
            "indefinida": bool(indefinidas
                               and all(i[1] > 0 for i in indefinidas)),
            "menores_negativos": negativos_conica,
            "psd_menores": [n == 0 for n in negativos_conica],
        },
        "contraste_h95": contraste,
        "se_cumple": bool(
            equilibrio and annihilator and traza == _F5(24)
            and rango == 2 and iner == (2, 0, 4)
            and negativos_k6 == 0
            and len(base_conica) == 1
            and all(i[0] > 0 and i[1] > 0 for i in indefinidas)
            and all(n > 0 for n in negativos_conica)
            and contraste["ok"]),
        "enunciado": (
            "En K6 (octaedro con sus tres diagonales) la tension uniforme "
            "omega = 2 en las doce aristas del octaedro y -4 en las tres "
            "diagonales es una autotension; su matriz de tensiones cumple "
            "Omega^2 = 12 Omega, traza 24, rango 2 = n-4 e inercia (2,0,4), "
            "cero menores principales negativos, luego Omega >= 0 con "
            "espectro {12,12,0,0,0,0} y certifica prestress.  En la conica, "
            "la unica autotension tiene inercia (2,1,3) y 35 menores "
            "principales negativos: es indefinida y ninguna tension de su "
            "espacio unidimensional es semidefinida, de modo que alli no "
            "hay certificado de prestress.  El contraste dimensional con "
            "H_UNI_95 separa planos_paralelos (rango 9, 3 grados internos, "
            "s = 0) de la conica (rango 8, 4 grados internos, s = 1)."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_102: cierre
# ---------------------------------------------------------------------------

def ley_cierre(leyes, tensiones):
    """``H_UNI_102``: cierre aditivo y determinista."""
    previas = [ley["se_cumple"] for ley in leyes.values()]
    bloque = {
        "leyes": leyes,
        "matrices_tension": tensiones,
        "inercia_prestress": leyes["H_UNI_100"]["inercia"],
        "inercia_k6": leyes["H_UNI_101"]["k6"]["inercia"],
    }
    return {
        "nombre": "H_UNI_102",
        "sin_float": not contiene_float(bloque),
        "sin_rutas_absolutas": not contiene_ruta_absoluta(bloque),
        "leyes_ok": bool(all(previas)),
        "casos": leyes["H_UNI_98"]["casos"],
        "autotensiones": tensiones,
        "se_cumple": bool(all(previas)
                          and tensiones == 5),
        "enunciado": (
            "El bloque maxwell_calladine_prestress es aditivo y "
            "determinista, sin float, red, reloj ni rutas absolutas; las "
            "cuatro leyes H_UNI_98-H_UNI_101 se cumplen en diecisiete casos "
            "de la cuenta de Maxwell (doce del bloque anterior y cinco "
            "realizaciones isostaticas con una arista suprimida), cinco "
            "autotensiones explicitas (una en la conica, una en K5 y tres "
            "en K6), un certificado de Gale, dos certificados de prestress "
            "semidefinido frente al control negativo indefinido de la "
            "conica y el contraste de rango con H_UNI_95."
        ),
    }


def construir_maxwell_calladine_prestress(laplaciano):
    """Construye el bloque ``v0.23.0`` del recibo."""
    leyes = {
        "H_UNI_98": ley_maxwell(laplaciano),
        "H_UNI_99": ley_matriz_tensiones(),
        "H_UNI_100": ley_gale(),
        "H_UNI_101": ley_prestress(),
    }
    tensiones = (leyes["H_UNI_98"]["autotensiones_totales"])
    leyes["H_UNI_102"] = ley_cierre(leyes, tensiones)
    return {
        "maxwell": leyes["H_UNI_98"]["detalle"],
        "tensiones": leyes["H_UNI_99"]["detalle"],
        "gale": leyes["H_UNI_100"],
        "prestress": leyes["H_UNI_101"],
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "casos": leyes["H_UNI_98"]["casos"],
            "autotensiones": tensiones,
            "autotensiones_prestress": 2,
            "casos_indefinidos": 1,
            "leyes": len(leyes),
            "vertices_max": max(d["vertices"]
                                for d in leyes["H_UNI_98"]["detalle"].values()),
            "aristas_max": max(d["aristas"]
                               for d in leyes["H_UNI_98"]["detalle"].values()),
        },
    }


__all__ = [
    "casos_nuevos",
    "casos_suprimidos",
    "matriz_rigidez_dim",
    "subespacio_trivial_dim",
    "autotensiones",
    "equilibrio_autotension",
    "matriz_tensiones",
    "matriz_incidencia",
    "tension_desde_incidencia",
    "menores_principales",
    "psd_por_menores",
    "dimension_afin",
    "inercia",
    "es_semidefinida_positiva",
    "analisis_maxwell",
    "ley_maxwell",
    "ley_matriz_tensiones",
    "ley_gale",
    "tension_uniforme_k6",
    "ley_prestress",
    "ley_cierre",
    "construir_maxwell_calladine_prestress",
]
