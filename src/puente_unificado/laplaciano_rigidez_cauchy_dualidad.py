"""Laplaciano de rigidez, espacio trivial ``se(3)`` y dualidad polar.

Bloque aditivo ``v0.22.0`` (``H_UNI_94``-``H_UNI_97``) sobre el puente
unificado.  Cuatro capas que se certifican sin un solo ``float``:

* la matriz de rigidez ``R(p)`` y el Laplaciano ``K(p) = R(p)^T R(p)`` de
  los cinco solidos platonicos, del cubo con 18 aristas y del dodecaedro
  con 54, con el subespacio trivial de traslaciones y rotaciones
  infinitesimales ``T(p) = se(3)`` de dimension 6, ``R(p) t = 0`` y la
  descomposicion exacta ``ker K = ker R = T + modos internos`` (``6 + 6``
  en el cubo, ``6 + 24`` en el dodecaedro) (``H_UNI_94``);
* la sensibilidad de Cauchy-Dehn: suprimir una arista de cada una de las
  cinco realizaciones isostaticas baja el rango exactamente en 1 y deja
  un mecanismo interno, y el contraste dimensional del bipartito ``K33``
  (isostatico en 2D, con 3 grados internos en 3D generico y 4 en la
  realizacion sobre una conica) (``H_UNI_95``);
* las matrices de Gram ``G = P P^T`` de las coordenadas centradas, con
  rango 3, norma radial constante y cosenos exactos en ``Q(sqrt 5)``, y
  la dualidad polar por centroides de cara, cuyas aristas al cuadrado
  son constantes y cuyos recuentos reproducen ``TET <-> TET``,
  ``CUB <-> OCT`` e ``ICO <-> DOD`` (``H_UNI_96``);
* el cierre aditivo con los limites explicitos y el control negativo de
  los dos planos paralelos, que no rebajan el rango (``H_UNI_97``).

Todo se calcula con ``int``, ``Fraction`` y la extension cuadratica exacta
``Q(sqrt 5)``; sin ``float``, red, reloj ni rutas absolutas.
"""

from .exacto import contiene_float, contiene_ruta_absoluta
from .rigidez_grados_libertad_platonica import (
    _F5,
    _aristas_minimas,
    _caras_triangulares,
    _ciclos5,
    _coordenadas_dodecaedro,
    _coordenadas_icosaedro,
    _distancia2,
    _orden_ciclico,
    _puntos,
    _rango5,
    _signo5,
    _texto5,
    rango5_puntos,
)

_CERO = _F5(0)
_UNO = _F5(1)

_DUALES = {
    "cubo": "octaedro",
    "dodecaedro": "icosaedro",
    "icosaedro": "dodecaedro",
    "octaedro": "cubo",
    "tetraedro": "tetraedro",
}

_COSENOS = {
    "cubo": {"-1", "-1/3", "1", "1/3"},
    "dodecaedro": {"-1", "-1/3", "-1/3*r5", "1", "1/3", "1/3*r5"},
    "icosaedro": {"-1", "-1/5*r5", "1", "1/5*r5"},
    "octaedro": {"-1", "0", "1"},
    "tetraedro": {"-1/3", "1"},
}

_RADIOS = {
    "cubo": "3",
    "dodecaedro": "3",
    "icosaedro": "5/2+1/2*r5",
    "octaedro": "1",
    "tetraedro": "3",
}


# ---------------------------------------------------------------------------
# Coordenadas, aristas y caras de los cinco solidos
# ---------------------------------------------------------------------------

def _punto(t):
    return tuple(_F5(v) for v in t)


def coordenadas_solidos():
    """Coordenadas centradas exactas de los cinco solidos platonicos."""
    tetraedro = [_punto((1, 1, 1)), _punto((1, -1, -1)),
                 _punto((-1, 1, -1)), _punto((-1, -1, 1))]
    cubo = []
    for i in range(8):
        cubo.append((_F5(1 if i & 1 else -1), _F5(1 if i & 2 else -1),
                     _F5(1 if i & 4 else -1)))
    octaedro = [_punto((1, 0, 0)), _punto((-1, 0, 0)),
                _punto((0, 1, 0)), _punto((0, -1, 0)),
                _punto((0, 0, 1)), _punto((0, 0, -1))]
    return {
        "tetraedro": tetraedro,
        "cubo": cubo,
        "octaedro": octaedro,
        "icosaedro": _coordenadas_icosaedro(),
        "dodecaedro": _coordenadas_dodecaedro(),
    }


def _caras_cubo():
    return [(0, 1, 3, 2), (4, 6, 7, 5), (0, 2, 6, 4),
            (1, 5, 7, 3), (0, 4, 5, 1), (2, 3, 7, 6)]


def caras_solidos():
    """Caras ordenadas de cada solido (triangulos, cuadrados o pentagonos)."""
    coordenadas = coordenadas_solidos()
    salida = {}
    for nombre in ("tetraedro", "octaedro", "icosaedro"):
        puntos = coordenadas[nombre]
        aristas, _ = _aristas_minimas(puntos)
        salida[nombre] = _caras_triangulares(len(puntos), aristas)
    salida["cubo"] = _caras_cubo()
    puntos = coordenadas["dodecaedro"]
    aristas, _ = _aristas_minimas(puntos)
    salida["dodecaedro"] = [tuple(sorted(c))
                            for c in _ciclos5(len(puntos), aristas)]
    return salida


def aristas_solidos():
    """Aristas minimas de cada solido, en orden canonico."""
    coordenadas = coordenadas_solidos()
    salida = {}
    for nombre in sorted(coordenadas):
        aristas, _ = _aristas_minimas(coordenadas[nombre])
        salida[nombre] = sorted(aristas)
    return salida


def refuerzos_solidos():
    """Cubo y dodecaedro con sus diagonales de cara (18 y 54 aristas)."""
    aristas = aristas_solidos()
    caras = caras_solidos()
    salida = {}
    diagonales_cubo = set()
    for cara in caras["cubo"]:
        diagonales_cubo.add(tuple(sorted((cara[0], cara[2]))))
    salida["cubo_refuerzo"] = sorted(
        set(aristas["cubo"]) | diagonales_cubo)
    diagonales_dodecaedro = set()
    for ciclo in caras["dodecaedro"]:
        orden = _orden_ciclico(len(coordenadas_solidos()["dodecaedro"]),
                               aristas["dodecaedro"], ciclo)
        diagonales_dodecaedro.add(tuple(sorted((orden[0], orden[2]))))
        diagonales_dodecaedro.add(tuple(sorted((orden[0], orden[3]))))
    salida["dodecaedro_refuerzo"] = sorted(
        set(aristas["dodecaedro"]) | diagonales_dodecaedro)
    return salida


# ---------------------------------------------------------------------------
# Algebra lineal exacta: rango, RREF y nucleo sobre Q(sqrt 5)
# ---------------------------------------------------------------------------

def matriz_rigidez(puntos, aristas):
    """Matriz de rigidez ``|E| x 3|V|`` de una realizacion explicita."""
    filas = []
    for i, j in aristas:
        fila = [_CERO] * (3 * len(puntos))
        for d in range(3):
            fila[3 * i + d] = puntos[i][d] - puntos[j][d]
            fila[3 * j + d] = puntos[j][d] - puntos[i][d]
        filas.append(fila)
    return filas


def laplaciano(puntos, aristas):
    """Laplaciano de rigidez ``K = R^T R``, simetrico y semidefinido."""
    matriz = matriz_rigidez(puntos, aristas)
    n = 3 * len(puntos)
    salida = [[_CERO] * n for _ in range(n)]
    for fila in matriz:
        for a in range(n):
            if fila[a] == _CERO:
                continue
            for b in range(a, n):
                if fila[b] != _CERO:
                    salida[a][b] = (salida[a][b] + fila[a] * fila[b])
    for a in range(n):
        for b in range(a):
            salida[a][b] = salida[b][a]
    return salida


def _multiplica(matriz, vector):
    salida = []
    for fila in matriz:
        total = _CERO
        for a, b in zip(fila, vector):
            if a != _CERO and b != _CERO:
                total = total + a * b
        salida.append(total)
    return salida


def subespacio_trivial(puntos):
    """Los seis generadores de ``se(3)``: tres traslaciones y tres giros.

    Las rotaciones infinitesimales son ``v -> e_d x p_v``; con la regla de
    la mano derecha ``e_x x p = (0, -p_z, p_y)``, ``e_y x p = (p_z, 0,
    -p_x)`` y ``e_z x p = (-p_y, p_x, 0)``.
    """
    n = 3 * len(puntos)
    salida = []
    for d in range(3):
        vector = [_CERO] * n
        for i in range(len(puntos)):
            vector[3 * i + d] = _UNO
        salida.append(vector)
    for d in range(3):
        vector = [_CERO] * n
        for i in range(len(puntos)):
            p = puntos[i]
            if d == 0:
                vector[3 * i + 1] = -p[2]
                vector[3 * i + 2] = p[1]
            elif d == 1:
                vector[3 * i + 0] = p[2]
                vector[3 * i + 2] = -p[0]
            else:
                vector[3 * i + 0] = -p[1]
                vector[3 * i + 1] = p[0]
        salida.append(vector)
    return salida


def _rref5(filas, n_columnas):
    """Forma escalonada reducida canonica sobre ``Q(sqrt 5)``."""
    matriz = [[x if isinstance(x, _F5) else _F5(x) for x in fila]
              for fila in filas]
    pivotes = []
    fila_actual = 0
    for columna in range(n_columnas):
        pivote = None
        for i in range(fila_actual, len(matriz)):
            if matriz[i][columna] != _CERO:
                pivote = i
                break
        if pivote is None:
            continue
        matriz[fila_actual], matriz[pivote] = (matriz[pivote],
                                               matriz[fila_actual])
        inverso = matriz[fila_actual][columna].inverso()
        matriz[fila_actual] = [x * inverso for x in matriz[fila_actual]]
        for i in range(len(matriz)):
            if i != fila_actual and matriz[i][columna] != _CERO:
                factor = matriz[i][columna]
                matriz[i] = [a - factor * b for a, b in
                             zip(matriz[i], matriz[fila_actual])]
        pivotes.append(columna)
        fila_actual += 1
        if fila_actual == len(matriz):
            break
    return matriz, pivotes


def nucleo5(filas, n_columnas):
    """Base canonica del nucleo: variables libres en orden creciente."""
    matriz, pivotes = _rref5(filas, n_columnas)
    base = []
    for libre in range(n_columnas):
        if libre in pivotes:
            continue
        vector = [_CERO] * n_columnas
        vector[libre] = _UNO
        for fila, columna in enumerate(pivotes):
            vector[columna] = -matriz[fila][libre]
        base.append(vector)
    return base


def _extension_interna(trivial, nucleo):
    """Modos del nucleo que amplian ``T``: exactamente ``dim ker - 6``."""
    filas = [list(v) for v in trivial]
    rango = _rango5(filas, len(filas[0]))
    modos = []
    for vector in nucleo:
        candidato = filas + [list(vector)]
        nuevo = _rango5(candidato, len(vector))
        if nuevo > rango:
            filas = candidato
            rango = nuevo
            modos.append(vector)
    return modos


# ---------------------------------------------------------------------------
# H_UNI_94: Laplaciano, se(3) y modos internos
# ---------------------------------------------------------------------------

def analisis_laplaciano():
    """Rango y nucleo de ``R`` y de ``K = R^T R`` para los siete casos."""
    coordenadas = coordenadas_solidos()
    aristas = aristas_solidos()
    refuerzos = refuerzos_solidos()
    casos = [(nombre, coordenadas[nombre], aristas[nombre])
             for nombre in sorted(coordenadas)]
    casos.append(("cubo_refuerzo", coordenadas["cubo"],
                  refuerzos["cubo_refuerzo"]))
    casos.append(("dodecaedro_refuerzo", coordenadas["dodecaedro"],
                  refuerzos["dodecaedro_refuerzo"]))
    salida = {}
    for nombre, puntos, lista in casos:
        n = 3 * len(puntos)
        rigidez = matriz_rigidez(puntos, lista)
        rango_r = _rango5(rigidez, n)
        k = laplaciano(puntos, lista)
        rango_k = _rango5(k, n)
        trivial = subespacio_trivial(puntos)
        rango_t = _rango5(trivial, n)
        anula = all(all(x == _CERO for x in _multiplica(rigidez, v))
                    for v in trivial)
        simetrica = all(k[a][b] == k[b][a]
                        for a in range(n) for b in range(n))
        diagonal = all(_signo5(k[a][a]) >= 0 for a in range(n))
        nucleo = nucleo5(rigidez, n)
        modos = _extension_interna(trivial, nucleo)
        modos_ok = all(all(x == _CERO for x in _multiplica(rigidez, m))
                       for m in modos)
        independientes = (_rango5(trivial + modos, n)
                          == rango_t + len(modos))
        salida[nombre] = {
            "vertices": len(puntos),
            "aristas": len(lista),
            "cota": int(3 * len(puntos) - 6),
            "rango_rigidez": int(rango_r),
            "rango_laplaciano": int(rango_k),
            "trivial": int(rango_t),
            "trivial_anula": bool(anula),
            "laplaciano_simetrico": bool(simetrica),
            "laplaciano_diagonal_no_negativa": bool(diagonal),
            "nucleo": int(len(nucleo)),
            "grados_internos": int(len(nucleo) - rango_t),
            "modos_cuenta": len(modos),
            "modos_internos": [[_texto5(x) for x in m] for m in modos],
            "isostatico": bool(len(lista) == 3 * len(puntos) - 6
                               and rango_r == 3 * len(puntos) - 6),
            "se_cumple": bool(
                rango_k == rango_r and rango_t == 6 and anula
                and simetrica and diagonal
                and len(nucleo) == n - rango_r
                and len(modos) == n - rango_r - rango_t
                and modos_ok and independientes),
        }
    return salida


def ley_laplaciano(analisis=None):
    """``H_UNI_94``: ``ker K = ker R = se(3) + modos internos``."""
    analisis = (analisis if analisis is not None
                else analisis_laplaciano())
    esperados = {
        "cubo": (12, 6), "cubo_refuerzo": (6, 0),
        "dodecaedro": (30, 24), "dodecaedro_refuerzo": (6, 0),
        "icosaedro": (6, 0), "octaedro": (6, 0), "tetraedro": (6, 0),
    }
    detalle = {}
    for nombre in sorted(analisis):
        dato = analisis[nombre]
        detalle[nombre] = {
            "vertices": dato["vertices"],
            "aristas": dato["aristas"],
            "rango_rigidez": dato["rango_rigidez"],
            "rango_laplaciano": dato["rango_laplaciano"],
            "trivial": dato["trivial"],
            "nucleo": dato["nucleo"],
            "grados_internos": dato["grados_internos"],
            "isostatico": dato["isostatico"],
        }
    cotas_ok = all(dato["rango_rigidez"] <= dato["cota"]
                   and dato["nucleo"] == 3 * dato["vertices"]
                   - dato["rango_rigidez"]
                   for dato in analisis.values())
    esperados_ok = all(
        analisis[nombre]["nucleo"] == esperados[nombre][0]
        and analisis[nombre]["grados_internos"] == esperados[nombre][1]
        for nombre in esperados)
    return {
        "nombre": "H_UNI_94",
        "detalle": detalle,
        "esperados": {k: list(v) for k, v in sorted(esperados.items())},
        "cotas_ok": bool(cotas_ok),
        "esperados_ok": bool(esperados_ok),
        "se_cumple": bool(
            cotas_ok and esperados_ok
            and all(d["se_cumple"] for d in analisis.values())),
        "enunciado": (
            "K(p) = R(p)^T R(p) es simetrico y semidefinido; los seis "
            "generadores de se(3) (tres traslaciones y tres giros) son "
            "independientes y anulan R(p), y ker K(p) = ker R(p) = se(3) "
            "mas los modos internos: nucleo 6 en tetraedro, octaedro, "
            "icosaedro, cubo con 18 aristas y dodecaedro con 54, nucleo "
            "12 = 6 + 6 en el cubo de 12 aristas y nucleo 30 = 6 + 24 en "
            "el dodecaedro de 30 aristas, con modos explicitos que anulan "
            "R(p) y son independientes de se(3)."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_95: Cauchy-Dehn y el contraste dimensional de K33
# ---------------------------------------------------------------------------

def cauchy_dehn():
    """Supresion de la primera arista en las cinco realizaciones isostaticas."""
    coordenadas = coordenadas_solidos()
    aristas = aristas_solidos()
    refuerzos = refuerzos_solidos()
    casos = [
        ("tetraedro", coordenadas["tetraedro"], aristas["tetraedro"]),
        ("octaedro", coordenadas["octaedro"], aristas["octaedro"]),
        ("icosaedro", coordenadas["icosaedro"], aristas["icosaedro"]),
        ("cubo_refuerzo", coordenadas["cubo"],
         refuerzos["cubo_refuerzo"]),
        ("dodecaedro_refuerzo", coordenadas["dodecaedro"],
         refuerzos["dodecaedro_refuerzo"]),
    ]
    salida = {}
    for nombre, puntos, lista in casos:
        lista = sorted(lista)
        n = 3 * len(puntos)
        rango = _rango5(matriz_rigidez(puntos, lista), n)
        sin_arista = lista[1:]
        rigidez = matriz_rigidez(puntos, sin_arista)
        rango_sin = _rango5(rigidez, n)
        nucleo = nucleo5(rigidez, n)
        trivial = subespacio_trivial(puntos)
        modos = _extension_interna(trivial, nucleo)
        mecanismo_ok = (
            len(modos) == 1
            and all(x == _CERO for x in _multiplica(rigidez, modos[0])))
        salida[nombre] = {
            "vertices": len(puntos),
            "aristas": len(lista),
            "rango": int(rango),
            "arista_suprimida": [int(lista[0][0]), int(lista[0][1])],
            "rango_sin_arista": int(rango_sin),
            "caida": int(rango - rango_sin),
            "nucleo_sin_arista": int(len(nucleo)),
            "grados_internos": int(len(nucleo) - len(trivial)),
            "mecanismo": ([_texto5(x) for x in modos[0]]
                          if len(modos) == 1 else []),
            "se_cumple": bool(
                rango == 3 * len(puntos) - 6
                and rango_sin == rango - 1
                and len(modos) == 1 and mecanismo_ok),
        }
    return salida


def contraste_k33():
    """``K33``: isostatico en 2D, con grados internos en 3D."""
    aristas = [(i, 3 + j) for i in range(3) for j in range(3)]
    generico = [list(p) for p in _puntos(6, 3)]
    conica = [[t, t * t, 0] for t in range(6)]
    planos = [[1, 0, 0], [0, 1, 0], [-1, -1, 0],
              [1, 0, 1], [0, 1, 1], [-1, -1, 1]]
    rango_2d_generico = rango5_puntos(
        [p[:2] for p in generico], aristas, 2)
    rango_3d_generico = rango5_puntos(generico, aristas, 3)
    rango_2d_conica = rango5_puntos(
        [p[:2] for p in conica], aristas, 2)
    rango_3d_conica = rango5_puntos(conica, aristas, 3)
    rango_3d_planos = rango5_puntos(planos, aristas, 3)
    generico_dof = 3 * 6 - 6 - rango_3d_generico
    conica_dof = 3 * 6 - 6 - rango_3d_conica
    planos_dof = 3 * 6 - 6 - rango_3d_planos
    return {
        "generico": {
            "rango_2d": int(rango_2d_generico),
            "rango_3d": int(rango_3d_generico),
            "grados_internos_3d": int(generico_dof),
            "autostress_3d": int(len(aristas) - rango_3d_generico),
        },
        "conica": {
            "rango_2d": int(rango_2d_conica),
            "rango_3d": int(rango_3d_conica),
            "grados_internos_3d": int(conica_dof),
            "autostress_3d": int(len(aristas) - rango_3d_conica),
        },
        "planos_paralelos": {
            "rango_3d": int(rango_3d_planos),
            "grados_internos_3d": int(planos_dof),
        },
        "contraste_ok": bool(
            rango_2d_generico == 9
            and rango_3d_generico == 9 and generico_dof == 3
            and rango_2d_conica == 8 and rango_3d_conica == 8
            and conica_dof == 4
            and rango_3d_planos == 9 and planos_dof == 3),
        "se_cumple": bool(
            rango_2d_generico == 9
            and rango_3d_generico == 9 and generico_dof == 3
            and rango_2d_conica == 8 and rango_3d_conica == 8
            and conica_dof == 4
            and rango_3d_planos == 9 and planos_dof == 3),
    }


def ley_cauchy_dehn(datos=None, k33=None):
    """``H_UNI_95``: caida de rango 1 y contraste 2D/3D de ``K33``."""
    datos = datos if datos is not None else cauchy_dehn()
    k33 = k33 if k33 is not None else contraste_k33()
    cinco = all(d["se_cumple"] for d in datos.values())
    caidas = sorted({d["caida"] for d in datos.values()})
    return {
        "nombre": "H_UNI_95",
        "detalle": datos,
        "k33": k33,
        "casos": len(datos),
        "caidas": caidas,
        "cinco_ok": bool(cinco and len(datos) == 5),
        "se_cumple": bool(cinco and len(datos) == 5
                          and caidas == [1] and k33["contraste_ok"]),
        "enunciado": (
            "En las cinco realizaciones isostaticas 3D (tetraedro, "
            "octaedro, icosaedro, cubo con 18 aristas y dodecaedro con 54) "
            "suprimir la primera arista en orden canonico baja el rango de "
            "R(p) exactamente en 1, de 3|V|-6 a 3|V|-7, y deja exactamente "
            "un mecanismo interno que anula R(p) y no es de se(3); K33 es "
            "isostatico en 2D (rango 9 = 2*6-3) pero en 3D generico tiene "
            "rango 9 y 3 grados internos, y sobre una conica plana el "
            "rango baja a 8 en 2D y en 3D con 4 grados internos.  La misma "
            "K33 realizada sobre dos planos paralelos conserva rango 9 y "
            "3 grados internos, de modo que no imita la degeneracion de la "
            "conica: ese control es negativo."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_96: Gram exacto y dualidad polar
# ---------------------------------------------------------------------------

def _producto(p, q):
    total = _CERO
    for d in range(3):
        total = total + p[d] * q[d]
    return total


def gram_platonico():
    """``G = P P^T``: rango 3, norma constante y cosenos exactos."""
    coordenadas = coordenadas_solidos()
    salida = {}
    for nombre in sorted(coordenadas):
        puntos = coordenadas[nombre]
        gram = [[_producto(p, q) for q in puntos] for p in puntos]
        rango = _rango5(gram, len(puntos))
        radio2 = _producto(puntos[0], puntos[0])
        constante = all(_producto(p, p) == radio2 for p in puntos)
        simetrica = all(gram[i][j] == gram[j][i]
                        for i in range(len(puntos))
                        for j in range(len(puntos)))
        cocientes = sorted({_texto5(gram[i][j] / radio2)
                            for i in range(len(puntos))
                            for j in range(len(puntos))})
        esperado = sorted(_COSENOS[nombre])
        salida[nombre] = {
            "vertices": len(puntos),
            "rango_gram": int(rango),
            "radio2": _texto5(radio2),
            "radio_constante": bool(constante),
            "simetrica": bool(simetrica),
            "cosenos": cocientes,
            "cosenos_esperados": esperado,
            "se_cumple": bool(
                rango == 3 and constante and simetrica
                and _texto5(radio2) == _RADIOS[nombre]
                and cocientes == esperado),
        }
    return salida


def dualidad_polar():
    """Centroides de cara, aristas del polar y recuentos duales exactos."""
    coordenadas = coordenadas_solidos()
    caras = caras_solidos()
    aristas = aristas_solidos()
    esperados = {
        "cubo": (6, 12, 8), "dodecaedro": (12, 30, 20),
        "icosaedro": (20, 30, 12), "octaedro": (8, 12, 6),
        "tetraedro": (4, 6, 4),
    }
    salida = {}
    for nombre in sorted(coordenadas):
        puntos = coordenadas[nombre]
        lista = caras[nombre]
        centros = []
        for cara in lista:
            centro = []
            for d in range(3):
                total = _CERO
                for v in cara:
                    total = total + puntos[v][d]
                centro.append(total / _F5(len(cara)))
            centros.append(tuple(centro))
        adyacencia = []
        for i in range(len(lista)):
            for j in range(i + 1, len(lista)):
                if len(set(lista[i]) & set(lista[j])) == 2:
                    adyacencia.append((i, j))
        distancias = sorted({_texto5(_distancia2(centros[i], centros[j]))
                             for i, j in adyacencia})
        vertices_dual = len(lista)
        aristas_dual = len(adyacencia)
        caras_dual = len(puntos)
        conteo = (vertices_dual, aristas_dual, caras_dual)
        salida[nombre] = {
            "vertices": len(puntos),
            "aristas": len(aristas[nombre]),
            "caras": len(lista),
            "vertices_dual": vertices_dual,
            "aristas_dual": aristas_dual,
            "caras_dual": caras_dual,
            "dual": _DUALES[nombre],
            "arista2_dual": distancias,
            "se_cumple": bool(
                conteo == esperados[nombre]
                and conteo == (len(lista), len(aristas[nombre]),
                               len(puntos))
                and len(distancias) == 1
                and vertices_dual == len(lista)
                and aristas_dual == len(aristas[nombre])
                and caras_dual == len(puntos)),
        }
    return salida


def ley_gram_dualidad(gram=None, dual=None):
    """``H_UNI_96``: Gram en ``Q(sqrt 5)`` y dualidad polar exacta."""
    gram = gram if gram is not None else gram_platonico()
    dual = dual if dual is not None else dualidad_polar()
    gram_ok = all(d["se_cumple"] for d in gram.values())
    dual_ok = all(d["se_cumple"] for d in dual.values())
    return {
        "nombre": "H_UNI_96",
        "gram": gram,
        "dualidad": dual,
        "gram_ok": bool(gram_ok and len(gram) == 5),
        "dualidad_ok": bool(dual_ok and len(dual) == 5),
        "se_cumple": bool(gram_ok and len(gram) == 5
                          and dual_ok and len(dual) == 5),
        "enunciado": (
            "Para las coordenadas centradas de los cinco solidos, "
            "G(p) = P P^T tiene rango 3, norma radial al cuadrado "
            "constante (3, 3, 1, (5+sqrt 5)/2, 3 para tetraedro, cubo, "
            "octaedro, icosaedro y dodecaedro) y cosenos normalizados "
            "{1,-1/3}, {1,1/3,-1/3,-1}, {1,0,-1}, {1,+sqrt5/5,-sqrt5/5,-1} "
            "y {1,+sqrt5/3,1/3,-1/3,-sqrt5/3,-1}; los centroides de cara "
            "definen el polar con aristas al cuadrado constantes y "
            "recuentos TET 4/6/4, CUB 6/12/8 <-> OCT 8/12/6 e "
            "ICO 20/30/12 <-> DOD 12/30/20."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_97: cierre
# ---------------------------------------------------------------------------

def ley_cierre(bloque, leyes):
    """``H_UNI_97``: cierre aditivo, determinista y sin ``float``."""
    previas = [ley["se_cumple"] for ley in leyes.values()]
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    modos = sum(d["modos_cuenta"]
                for d in bloque["laplaciano"].values())
    mecanismos = sum(1 for d in bloque["cauchy_dehn"].values()
                     if d["mecanismo"])
    return {
        "nombre": "H_UNI_97",
        "sin_float": bool(sin_float),
        "sin_rutas_absolutas": bool(sin_rutas),
        "leyes_ok": bool(all(previas)),
        "modos_totales": int(modos),
        "mecanismos": int(mecanismos),
        "se_cumple": bool(sin_float and sin_rutas and all(previas)
                          and modos == 30 and mecanismos == 5),
        "enunciado": (
            "El bloque laplaciano_rigidez_cauchy_dualidad es aditivo y "
            "determinista, sin float, red, reloj ni rutas absolutas; las "
            "leyes H_UNI_94-H_UNI_96 se cumplen en los siete casos del "
            "Laplaciano, en las cinco supresiones de Cauchy-Dehn, en el "
            "contraste K33, en las cinco matrices de Gram y en las cinco "
            "dualidades polares, con 30 modos internos explicitos (6 del "
            "cubo y 24 del dodecaedro)."
        ),
    }


def construir_laplaciano_rigidez_cauchy_dualidad():
    """Construye el bloque ``v0.22.0`` sellable del recibo."""
    analisis = analisis_laplaciano()
    supresiones = cauchy_dehn()
    k33 = contraste_k33()
    gram = gram_platonico()
    dual = dualidad_polar()
    leyes = {
        "H_UNI_94": ley_laplaciano(analisis),
        "H_UNI_95": ley_cauchy_dehn(supresiones, k33),
        "H_UNI_96": ley_gram_dualidad(gram, dual),
    }
    leyes["H_UNI_97"] = ley_cierre(
        {"laplaciano": analisis, "cauchy_dehn": supresiones,
         "gram": gram, "dualidad": dual}, leyes)
    return {
        "laplaciano": analisis,
        "cauchy_dehn": supresiones,
        "k33": k33,
        "gram": gram,
        "dualidad": dual,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "solidos": len(coordenadas_solidos()),
            "casos_laplaciano": len(analisis),
            "isostaticos_cauchy": len(supresiones),
            "modos_cubo": analisis["cubo"]["modos_cuenta"],
            "modos_dodecaedro": analisis["dodecaedro"]["modos_cuenta"],
            "modos_totales": sum(d["modos_cuenta"]
                                 for d in analisis.values()),
            "vertices_max": max(d["vertices"]
                                for d in analisis.values()),
            "dimension_max": 3 * max(d["vertices"]
                                     for d in analisis.values()),
            "cosenos": {nombre: len(d["cosenos"])
                        for nombre, d in sorted(gram.items())},
            "leyes": len(leyes),
        },
        "lectura": (
            "El Laplaciano K = R^T R no anade informacion al rango de R: "
            "su nucleo es exactamente el de R, y se descompone en los seis "
            "movimientos triviales de se(3) mas los modos internos, seis "
            "en el cubo y veinticuatro en el dodecaedro, que son los "
            "unicos solidos platonicos flexibles sin diagonales.  "
            "Suprimir una arista de un isostatico destruye la rigidez en "
            "la cantidad minima: una unidad de rango y un mecanismo.  "
            "K33 muestra que la isostaticidad de Laman no sobrevive en 3D: "
            "el mismo grafo gana tres grados internos, y solo una "
            "realizacion singular (la conica plana) los eleva a cuatro; "
            "los dos planos paralelos no producen ese efecto.  Las "
            "matrices de Gram y los centroides de cara certifican la "
            "geometria en Q(sqrt 5) sin aproximar un solo coseno."
        ),
    }


__all__ = [
    "coordenadas_solidos",
    "aristas_solidos",
    "caras_solidos",
    "refuerzos_solidos",
    "matriz_rigidez",
    "laplaciano",
    "subespacio_trivial",
    "nucleo5",
    "analisis_laplaciano",
    "cauchy_dehn",
    "contraste_k33",
    "gram_platonico",
    "dualidad_polar",
    "ley_laplaciano",
    "ley_cauchy_dehn",
    "ley_gram_dualidad",
    "ley_cierre",
    "construir_laplaciano_rigidez_cauchy_dualidad",
]
