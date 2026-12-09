"""Gauge y estratos del prestress ``v0.25.0`` (``H_UNI_114``-``H_UNI_119``).

El bloque ``v0.24.0`` cerro la estructura ``A1``-``A7`` del atlas.  Este
bloque separa las **dos capas** que el atlas mezclaba y convierte en
teoremas exactos las simetrias del certificado:

* ``H_UNI_114`` (capa afin): la matriz de rigidez de una imagen afin
  ``q_i = A p_i + b`` es ``R(q) = R(p) D_{A^T}``, luego
  ``ker R(q)^T = ker R(p)^T``: el espacio de autotensiones ``S``, la matriz
  ``Omega``, el rango, ``s`` y ``dof`` son invariantes **afines**.  El
  soporte canonico de los mecanismos, en cambio, solo es invariante
  euclideo: el dodecaedro reforzado sin arista mueve ``19`` de ``20``
  vertices y bajo ``diag(2,1,1)`` mueve los ``20``.
* ``H_UNI_115`` (obstruccion escalar): ``tr Omega(omega) = 2 tau(omega)``
  con ``tau(omega) = suma de omega_e``.  Si ``tau`` se anula sobre ``S``,
  toda autotension no nula es indefinida (ni PSD ni NSD); es un funcional
  combinatorio, luego independiente de la realizacion.
* ``H_UNI_116`` (gauge de escala): ``omega -> c omega`` da
  ``Omega -> c Omega``; sobreviven rango, nucleo, inercia salvo ``p <-> n``
  y la indefinicion.  La forma ``Omega^2 = (tr Omega / r) Omega``
  caracteriza a las ``Omega`` con un solo autovalor no nulo ("proyector
  escalado").  El censo exacto sobre los ``36`` automorfismos de ``K3,3``
  en la conica da ``20`` casos con ``35`` menores negativos e inercia
  ``(2,1,3)`` y ``16`` con ``17`` e inercia ``(1,2,3)``.
* ``H_UNI_117`` (teorema de rango uno): ``rango Omega = 1`` sii
  ``Omega = +- g g^T`` con ``g`` una dependencia afin sin ceros cuyo
  soporte es un **clique** de ``G``.  En el octaedro hay ``3``
  direcciones **aisladas** de rango ``1`` (los tres cuadrados
  coplanares, ``|Z| = 4 = d+1``) que generan ``S``; las seis tuplas de
  ``d+2`` puntos no dan ninguna porque su dependencia tiene un cero.
  El censo no es finito: el conjunto completo tiene ``k = 2``
  dependencias y ``g = (a,a,b,b,-a-b,-a-b)`` da la imagen de Veronese
  de ``P^1``, una familia infinita de soporte completo.
* ``H_UNI_118``: la hipotesis ``H5`` es **falsa**: ``octaedro_sin_arista``
  y su perturbacion ``p0 + (1/7,0,0)`` comparten soporte canonico
  completo, rango, ``s`` y ``dof`` y no son afines equivalentes; el
  soporte completo es una condicion abierta (no clasifica la clase
  afin).
* ``H_UNI_119``: cierre aditivo, gancho al indice progresivo
  ``ESTADO_PROGRESIVO_PUENTE.json`` y control de ``float``/rutas.

Todo con ``int``, ``Fraction`` y ``Q(sqrt 5)``; sin ``float``, red, reloj
ni rutas absolutas.
"""

import copy
import itertools
import json

from .exacto import contiene_float, contiene_ruta_absoluta, json_canonico
from .laplaciano_rigidez_cauchy_dualidad import (
    _CERO, _F5, _UNO, _rango5, _texto5, nucleo5,
)
from .maxwell_calladine_prestress import (
    _producto_matrices,
    _traza,
    autotensiones,
    casos_nuevos,
    casos_suprimidos,
    es_semidefinida_positiva,
    inercia,
    matriz_rigidez_dim,
    matriz_tensiones,
    menores_principales,
    subespacio_trivial_dim,
    tension_uniforme_k6,
)
from .rigidez_4d_simetria_no_psd import realizaciones_4d

_CACHE = []
_MEMO = {}


def _memo(func):
    """Cachea el resultado de una funcion sin argumentos (capa ``v0.25.0``)."""
    def envuelto():
        if func.__name__ not in _MEMO:
            _MEMO[func.__name__] = func()
        return _MEMO[func.__name__]
    envuelto.__name__ = func.__name__
    envuelto.__doc__ = func.__doc__
    return envuelto

# Mapas afines invertibles de control: determinante 3 en ambos casos.
_A3 = [[1, 2, 0], [0, 1, 0], [0, 0, 3]]
_B3 = (1, -2, 5)
_A4 = [[1, 2, 0, 0], [0, 1, 0, 0], [0, 0, 3, 0], [0, 0, 0, 1]]
_B4 = (1, -2, 5, -7)


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _identidad(n):
    return [[_UNO if i == j else _CERO for j in range(n)] for i in range(n)]


def aplicar_afin(puntos, matriz, traslacion):
    """Imagen afin exacta ``q_i = A p_i + b``."""
    dimension = len(matriz)
    salida = []
    for punto in puntos:
        salida.append(tuple(
            sum((matriz[k][c] * punto[c] for c in range(dimension)), _CERO)
            + traslacion[k] for k in range(dimension)))
    return salida


def _det_entera(matriz):
    """Determinante exacto de una matriz pequena (expansion de Laplace)."""
    n = len(matriz)
    if n == 1:
        return matriz[0][0]
    total = 0
    for j in range(n):
        menor = [[matriz[i][k] for k in range(n) if k != j]
                 for i in range(1, n)]
        total += ((-1) ** j) * matriz[0][j] * _det_entera(menor)
    return total


def _racional(x):
    """Convierte un entero o ``_F5`` con parte irracional nula a ``Fraction``."""
    if isinstance(x, _F5):
        if x.b != 0:
            raise ValueError("coordenada no racional")
        return x.a
    return x


def afin_equivalente(puntos, imagen, dimension):
    """``True`` si existe ``A`` invertible y ``b`` con ``imagen_i = A p_i + b``.

    Sistema lineal exacto ``(d+1) x (d |V| + d)`` resuelto por reduccion;
    solo admite puntos racionales, que es el caso de los testigos.
    """
    incognitas = dimension * (dimension + 1)
    filas = []
    for i in range(len(puntos)):
        for r in range(dimension):
            fila = [0] * incognitas
            for k in range(dimension):
                fila[r * dimension + k] = _racional(puntos[i][k])
            fila[dimension * dimension + r] = 1
            fila.append(_racional(imagen[i][r]))
            filas.append(fila)
    columnas = incognitas
    pivote = 0
    for c in range(columnas):
        elegido = None
        for i in range(pivote, len(filas)):
            if filas[i][c] != 0:
                elegido = i
                break
        if elegido is None:
            continue
        filas[pivote], filas[elegido] = filas[elegido], filas[pivote]
        inverso = filas[pivote][c]
        filas[pivote] = [x / inverso for x in filas[pivote]]
        for i in range(len(filas)):
            if i != pivote and filas[i][c] != 0:
                factor = filas[i][c]
                filas[i] = [a - factor * b
                            for a, b in zip(filas[i], filas[pivote])]
        pivote += 1
        if pivote == len(filas):
            break
    for fila in filas:
        if all(x == 0 for x in fila[:columnas]) and fila[columnas] != 0:
            return False
    return True


def _canonizar_direccion(omega):
    """Normaliza una direccion: primer peso no nulo igual a ``1``."""
    for x in omega:
        if x != _CERO:
            return tuple(y / x for y in omega)
    return None


def _direcciones(vectores):
    """Direcciones distintas (modulo escala no nula) de una lista de vectores."""
    vistas = {}
    for vector in vectores:
        clave = _canonizar_direccion(vector)
        if clave is None or clave in vistas:
            continue
        vistas[clave] = vector
    return list(vistas.values())


def _soporte_omega(n_vertices, aristas, omega):
    soporte = set()
    for (i, j), peso in zip(aristas, omega):
        if peso != _CERO:
            soporte.add(i)
            soporte.add(j)
    return sorted(soporte)


# ---------------------------------------------------------------------------
# H_UNI_114: capa afin vs capa euclidea
# ---------------------------------------------------------------------------

def _casos_afines():
    return (
        ("k5", casos_nuevos()["k5"], 3, _A3, _B3),
        ("k6", casos_nuevos()["k6"], 3, _A3, _B3),
        ("conica", casos_nuevos()["k33_conica"], 3, _A3, _B3),
        ("dieciseis_celdas", realizaciones_4d()["dieciseis_celdas"],
         4, _A4, _B4),
        ("veinticuatro_celdas", realizaciones_4d()["veinticuatro_celdas"],
         4, _A4, _B4),
    )


@_memo
def afin_invariancia():
    """``R(Ap+b) = R(p) D_{A^T}`` y los invariantes que conserva."""
    detalle = {}
    for nombre, caso, dimension, matriz, traslacion in _casos_afines():
        puntos, aristas = caso["puntos"], caso["aristas"]
        n = len(puntos)
        imagen = aplicar_afin(puntos, matriz, traslacion)
        rigidez = matriz_rigidez_dim(puntos, aristas, dimension)
        rigidez_imagen = matriz_rigidez_dim(imagen, aristas, dimension)
        identidad = True
        for e in range(len(aristas)):
            for i in range(n):
                for k in range(dimension):
                    esperado = _CERO
                    for c in range(dimension):
                        esperado = (esperado + rigidez[e][dimension * i + c]
                                    * matriz[k][c])
                    if rigidez_imagen[e][dimension * i + k] != esperado:
                        identidad = False
        base = autotensiones(puntos, aristas, dimension)
        base_imagen = autotensiones(imagen, aristas, dimension)
        rango = int(_rango5(rigidez, dimension * n))
        rango_imagen = int(_rango5(rigidez_imagen, dimension * n))
        omega = _direcciones(base)
        omega_imagen = _direcciones(base_imagen)
        omegas = [_F5_texto_matriz(
            matriz_tensiones(n, aristas, w)) for w in omega]
        omegas_imagen = [_F5_texto_matriz(
            matriz_tensiones(n, aristas, w)) for w in omega_imagen]
        detalle[nombre] = {
            "vertices": n,
            "aristas": len(aristas),
            "dimension": dimension,
            "determinante": int(_det_entera(matriz)),
            "identidad_rigidez": bool(identidad),
            "base_identica": bool(base == base_imagen),
            "direcciones": len(omega),
            "rango": rango,
            "rango_imagen": rango_imagen,
            "autotensiones": len(base),
            "autotensiones_imagen": len(base_imagen),
            "grados_internos": int(dimension * n - rango
                                   - dimension * (dimension + 1) // 2),
            "grados_internos_imagen": int(
                dimension * n - rango_imagen
                - dimension * (dimension + 1) // 2),
            "omega_identicas": bool(omegas == omegas_imagen),
        }
    return detalle


def _F5_texto_matriz(matriz):
    return [[_texto5(x) for x in fila] for fila in matriz]


@_memo
def soporte_no_afin():
    """El soporte canonico del mecanismo es euclideo, no afin."""
    caso = casos_suprimidos()["dodecaedro_refuerzo_sin_arista"]
    puntos, aristas = caso["puntos"], caso["aristas"]
    n = len(puntos)
    total = 3 * n

    def medir(realizacion):
        rigidez = matriz_rigidez_dim(realizacion, aristas, 3)
        triviales = subespacio_trivial_dim(realizacion, 3)
        internos = nucleo5(rigidez + triviales, total)
        nucleo = nucleo5(rigidez, total)
        soporte = []
        for i in range(n):
            if any(internos[0][3 * i + c] != _CERO for c in range(3)):
                soporte.append(i)
        return {
            "rango": int(_rango5(rigidez, total)),
            "dim_ker": len(nucleo),
            "dim_interna": len(internos),
            "moviles": soporte,
            "fijos": [i for i in range(n) if i not in soporte],
        }

    base = medir(puntos)
    escala = []
    for k in range(3):
        coordenadas = []
        for punto in puntos:
            fila = list(punto)
            if k == 0:
                fila[0] = fila[0] * 2
            coordenadas.append(tuple(fila))
        escala.append(medir(coordenadas))
    ortogonal = medir([tuple((-p[0], p[1], p[2])) for p in puntos])
    return {
        "grafo": "dodecaedro_refuerzo_sin_arista",
        "vertices": n,
        "aristas": len(aristas),
        "base": base,
        "diag_2_1_1": escala[0],
        "diag_1_2_1": escala[1],
        "diag_1_1_2": escala[2],
        "reflexion_ortogonal": ortogonal,
    }


def ley_afin():
    """``H_UNI_114``: invariancia afin del atlas y frontera euclidea."""
    invariancia = afin_invariancia()
    soporte = soporte_no_afin()
    ok = bool(
        all(c["identidad_rigidez"] and c["base_identica"]
            and c["omega_identicas"]
            and c["rango"] == c["rango_imagen"]
            and c["autotensiones"] == c["autotensiones_imagen"]
            and c["grados_internos"] == c["grados_internos_imagen"]
            for c in invariancia.values())
        and soporte["base"]["dim_interna"] == 1
        and soporte["base"]["moviles"] == list(range(19))
        and soporte["base"]["fijos"] == [19]
        and soporte["diag_2_1_1"]["moviles"] == list(range(20))
        and soporte["diag_2_1_1"]["fijos"] == []
        and soporte["reflexion_ortogonal"]["moviles"] == list(range(19))
        and all(c["rango"] == 53 for c in (
            soporte["base"], soporte["diag_2_1_1"],
            soporte["diag_1_2_1"], soporte["diag_1_1_2"],
            soporte["reflexion_ortogonal"])))
    return {
        "nombre": "H_UNI_114",
        "detalle": invariancia,
        "soporte": soporte,
        "se_cumple": ok,
        "enunciado": (
            "Para q_i = A p_i + b con A invertible, R(q) = R(p) D_{A^T}; "
            "por tanto ker R(q)^T = ker R(p)^T y el espacio S, Omega, el "
            "rango, s y dof son invariantes afines. El soporte canonico "
            "ker R cap T^perp solo es invariante euclideo: el dodecaedro "
            "reforzado sin arista pasa de 19 a 20 vertices moviles bajo "
            "diag(2,1,1) con rango 53 y S intactos."),
    }


# ---------------------------------------------------------------------------
# H_UNI_115: obstruccion escalar tau
# ---------------------------------------------------------------------------

def _casos_escalar():
    return (
        ("k5", casos_nuevos()["k5"], 3),
        ("k6", casos_nuevos()["k6"], 3),
        ("conica", casos_nuevos()["k33_conica"], 3),
        ("dieciseis_celdas", realizaciones_4d()["dieciseis_celdas"], 4),
        ("veinticuatro_celdas", realizaciones_4d()["veinticuatro_celdas"], 4),
    )


@_memo
def obstruccion_escalar():
    """``tr Omega = 2 tau`` y el criterio ``tau|_S = 0``."""
    detalle = {}
    for nombre, caso, dimension in _casos_escalar():
        puntos, aristas = caso["puntos"], caso["aristas"]
        n = len(puntos)
        base = autotensiones(puntos, aristas, dimension)
        taus = []
        trazas = []
        inercias = []
        doble = True
        for omega in base:
            matriz = matriz_tensiones(n, aristas, omega)
            tau = sum(omega, _CERO)
            traza = _traza(matriz)
            doble = doble and (traza == 2 * tau)
            taus.append(_texto5(tau))
            trazas.append(_texto5(traza))
            inercias.append(list(inercia(matriz)))
        proyeccion = int(_rango5(base, len(aristas))) if base else 0
        tau_nulo = bool(base) and all(t == "0" for t in set(taus))
        detalle[nombre] = {
            "autotensiones": len(base),
            "tau": sorted(set(taus)),
            "traza": sorted(set(trazas)),
            "traza_doble_tau": bool(doble),
            "inercias": sorted(set(tuple(x) for x in inercias)),
            "proyeccion_inyectiva": bool(proyeccion == len(base)),
            "tau_nulo": tau_nulo,
            "todas_indefinidas": bool(
                base and all(x[0] > 0 and x[1] > 0 for x in inercias)),
            "todas_psd": bool(base and all(x[1] == 0 for x in inercias)),
        }
    caso = casos_nuevos()["k6"]
    omega = [2] * len(caso["aristas"])
    for indice, (i, j) in enumerate(caso["aristas"]):
        if (i, j) in ((0, 1), (2, 3), (4, 5)):
            omega[indice] = -4
    matriz = matriz_tensiones(6, caso["aristas"], omega)
    uniforme = {
        "omega_arista": "2",
        "omega_diagonal": "-4",
        "tau": _texto5(sum(omega, _CERO)),
        "traza": _texto5(_traza(matriz)),
        "inercia": list(inercia(matriz)),
        "semidefinida": bool(es_semidefinida_positiva(matriz)),
    }
    return {"casos": detalle, "k6_uniforme": uniforme}


def ley_escalar():
    """``H_UNI_115``: la obstruccion PSD es un funcional escalar."""
    detalle = obstruccion_escalar()
    casos = detalle["casos"]
    uniforme = detalle["k6_uniforme"]
    ok = bool(
        all(c["traza_doble_tau"] and c["proyeccion_inyectiva"]
            for c in casos.values())
        and casos["dieciseis_celdas"]["tau_nulo"]
        and casos["dieciseis_celdas"]["todas_indefinidas"]
        and casos["veinticuatro_celdas"]["tau_nulo"]
        and casos["veinticuatro_celdas"]["todas_indefinidas"]
        and casos["k5"]["tau"] == ["4"]
        and casos["k5"]["todas_psd"]
        and uniforme["traza"] == "24"
        and uniforme["semidefinida"])
    return {
        "nombre": "H_UNI_115",
        "detalle": casos,
        "k6_uniforme": uniforme,
        "se_cumple": ok,
        "enunciado": (
            "tr Omega(omega) = 2 tau(omega) con tau = suma de los pesos. "
            "Si tau se anula sobre S (16-celdas y 24-celdas), como "
            "omega -> Omega es inyectiva, toda autotension no nula tiene "
            "traza 0 y matriz no nula: es indefinida, ni PSD ni NSD, sin "
            "necesidad de promediar por el grupo. En k5 (tau = 4) el "
            "prestress es PSD y en K6 uniforme (traza 24) tambien."),
    }


# ---------------------------------------------------------------------------
# H_UNI_116: gauge de escala y censo de K3,3
# ---------------------------------------------------------------------------

_ESCALAS = (_F5(-1), _F5(3), _F5(5, 0) / _F5(2, 0))


@_memo
def escala_omega():
    """``Omega(c omega) = c Omega(omega)`` y lo que sobrevive."""
    detalle = {}
    casos = (
        ("k5", casos_nuevos()["k5"], 3),
        ("k6", casos_nuevos()["k6"], 3),
        ("conica", casos_nuevos()["k33_conica"], 3),
        ("dieciseis_celdas", realizaciones_4d()["dieciseis_celdas"], 4),
    )
    for nombre, caso, dimension in casos:
        puntos, aristas = caso["puntos"], caso["aristas"]
        n = len(puntos)
        base = autotensiones(puntos, aristas, dimension)
        if not base:
            continue
        omega = base[0]
        matriz = matriz_tensiones(n, aristas, omega)
        rango = int(_rango5(matriz, n))
        registros = {}
        for c in _ESCALAS:
            escalada = [c * x for x in omega]
            matriz_c = matriz_tensiones(n, aristas, escalada)
            proporcional = all(
                matriz_c[i][j] == c * matriz[i][j]
                for i in range(n) for j in range(n))
            p0, n0, _ = inercia(matriz)
            p1, n1, _ = inercia(matriz_c)
            if c == _F5(-1):
                inercia_esperada = [n0, p0, n - p0 - n0]
            else:
                inercia_esperada = [p0, n0, n - p0 - n0]
            registros[_texto5(c)] = {
                "proporcional": bool(proporcional),
                "rango": int(_rango5(matriz_c, n)),
                "inercia": [p1, n1, n - p1 - n1],
                "inercia_esperada": inercia_esperada,
            }
        detalle[nombre] = {
            "rango": rango,
            "escalas": registros,
            "rango_invariante": bool(
                all(r["rango"] == rango for r in registros.values())),
            "inercia_esperada": bool(
                all(r["inercia"] == r["inercia_esperada"]
                    for r in registros.values())),
        }
    return detalle


@_memo
def proyector_escalado():
    """``Omega^2 = (tr Omega / r) Omega``: cuando se cumple y cuando no."""
    casos = []
    k5 = casos_nuevos()["k5"]
    casos.append(("k5", k5["puntos"], k5["aristas"],
                  autotensiones(k5["puntos"], k5["aristas"], 3)[0]))
    k6 = casos_nuevos()["k6"]
    base_k6 = autotensiones(k6["puntos"], k6["aristas"], 3)
    casos.append(("k6_rango_uno", k6["puntos"], k6["aristas"], base_k6[0]))
    casos.append(("k6_rango_dos", k6["puntos"], k6["aristas"], base_k6[1]))
    casos.append(("k6_uniforme", k6["puntos"], k6["aristas"],
                  tension_uniforme_k6()))
    conica = casos_nuevos()["k33_conica"]
    casos.append(("conica", conica["puntos"], conica["aristas"],
                  autotensiones(conica["puntos"], conica["aristas"], 3)[0]))
    dieciseis = realizaciones_4d()["dieciseis_celdas"]
    casos.append(("dieciseis_celdas", dieciseis["puntos"],
                  dieciseis["aristas"],
                  autotensiones(dieciseis["puntos"],
                                dieciseis["aristas"], 4)[0]))
    detalle = {}
    for nombre, puntos, aristas, omega in casos:
        n = len(puntos)
        matriz = matriz_tensiones(n, aristas, omega)
        rango = int(_rango5(matriz, n))
        traza = _traza(matriz)
        cuadrado = _producto_matrices(matriz, matriz)
        vale = bool(rango > 0 and all(
            cuadrado[i][j] == (traza / rango) * matriz[i][j]
            for i in range(n) for j in range(n)))
        detalle[nombre] = {
            "rango": rango,
            "traza": _texto5(traza),
            "factor": _texto5(traza / rango) if rango else "0",
            "cumple": vale,
        }
    return detalle


def _factor_proporcional(imagen, base):
    """Factor ``c`` con ``imagen = c * base``, o ``None`` si no existe."""
    factor = None
    for i in range(len(base)):
        for j in range(len(base)):
            if base[i][j] == _CERO:
                if imagen[i][j] != _CERO:
                    return None
                continue
            valor = imagen[i][j] / base[i][j]
            if factor is None:
                factor = valor
            elif valor != factor:
                return None
    return factor


def _signo_permutacion(permutacion):
    n = len(permutacion)
    visto = [False] * n
    signo = 1
    for i in range(n):
        if visto[i]:
            continue
        j = i
        longitud = 0
        while not visto[j]:
            visto[j] = True
            j = permutacion[j]
            longitud += 1
        if longitud % 2 == 0:
            signo = -signo
    return signo


@_memo
def censo_automorfismos():
    """Los ``36`` automorfismos de ``K3,3`` sobre la conica."""
    caso = casos_nuevos()["k33_conica"]
    puntos, aristas = caso["puntos"], caso["aristas"]
    base = autotensiones(puntos, aristas, 3)
    matriz = matriz_tensiones(6, aristas, base[0])
    menores = {}
    inercias = {}
    factores = {}
    signos = {}
    for permutacion_a in itertools.permutations(range(3)):
        for permutacion_b in itertools.permutations(range(3)):
            orden = list(permutacion_a) + [3 + i for i in permutacion_b]
            imagen = [puntos[orden[i]] for i in range(6)]
            base_imagen = autotensiones(imagen, aristas, 3)
            matriz_imagen = matriz_tensiones(6, aristas, base_imagen[0])
            negativos = sum(1 for x in menores_principales(matriz_imagen)
                            if x < _CERO)
            clave_menor = str(negativos)
            menores[clave_menor] = menores.get(clave_menor, 0) + 1
            p, n, c = inercia(matriz_imagen)
            clave_inercia = "%d,%d,%d" % (p, n, c)
            inercias[clave_inercia] = inercias.get(clave_inercia, 0) + 1
            conjugada = [[matriz[orden[i]][orden[j]] for j in range(6)]
                         for i in range(6)]
            factor = _factor_proporcional(matriz_imagen, conjugada)
            clave_factor = "None" if factor is None else _texto5(factor)
            factores[clave_factor] = factores.get(clave_factor, 0) + 1
            signo = _signo_permutacion(permutacion_a) * _signo_permutacion(
                permutacion_b)
            clave_signo = "%d|%s" % (signo, clave_menor)
            signos[clave_signo] = signos.get(clave_signo, 0) + 1
    negada = [[-x for x in fila] for fila in matriz]
    negativos = sum(1 for x in menores_principales(matriz) if x < _CERO)
    negativos_negada = sum(1 for x in menores_principales(negada)
                           if x < _CERO)
    return {
        "automorfismos": sum(menores.values()),
        "menores": menores,
        "inercias": inercias,
        "factores": factores,
        "signos": signos,
        "omega": {
            "menores": negativos,
            "inercia": list(inercia(matriz)),
            "menores_negada": negativos_negada,
            "inercia_negada": list(inercia(negada)),
            "escala_positiva_preserva": bool(
                sum(1 for x in menores_principales(
                    [[2 * x for x in fila] for fila in matriz])
                    if x < _CERO) == negativos),
        },
    }


def ley_gauge():
    """``H_UNI_116``: gauge de escala, proyector escalado y censo."""
    escala = escala_omega()
    proyector = proyector_escalado()
    censo = censo_automorfismos()
    ok = bool(
        all(c["rango_invariante"] and c["inercia_esperada"]
            and all(r["proporcional"] for r in c["escalas"].values())
            for c in escala.values())
        and proyector["k5"]["cumple"]
        and proyector["k6_rango_uno"]["cumple"]
        and proyector["k6_uniforme"]["cumple"]
        and not proyector["k6_rango_dos"]["cumple"]
        and not proyector["conica"]["cumple"]
        and not proyector["dieciseis_celdas"]["cumple"]
        and censo["automorfismos"] == 36
        and censo["menores"] == {"17": 16, "35": 20}
        and censo["inercias"] == {"1,2,3": 16, "2,1,3": 20}
        and censo["omega"]["menores"] == 35
        and censo["omega"]["menores_negada"] == 17
        and censo["omega"]["escala_positiva_preserva"])
    return {
        "nombre": "H_UNI_116",
        "escala": escala,
        "proyector": proyector,
        "censo": censo,
        "se_cumple": ok,
        "enunciado": (
            "El grupo R* actua por omega -> c omega y Omega -> c Omega: "
            "sobreviven rango, nucleo, inercia salvo p <-> n y la "
            "indefinicion. Omega^2 = (tr Omega / r) Omega caracteriza a "
            "las Omega con un solo autovalor no nulo; vale en r = 1 y en "
            "el K6 uniforme, y falla en el elemento de rango 2 y en la "
            "conica. Sobre los 36 automorfismos de K3,3 en la conica, 20 "
            "dan 35 menores negativos e inercia (2,1,3) y 16 dan 17 e "
            "inercia (1,2,3): el recuento no es invariante."),
    }


# ---------------------------------------------------------------------------
# H_UNI_117: teorema de rango uno
# ---------------------------------------------------------------------------

def _dependencias_afines(puntos, conjunto, dimension):
    filas = [[_UNO] * len(conjunto)]
    for k in range(dimension):
        filas.append([puntos[i][k] for i in conjunto])
    return nucleo5(filas, len(conjunto))


def _es_clique(aristas, conjunto):
    conjunto = set(conjunto)
    for i in conjunto:
        for j in conjunto:
            if i < j and (i, j) not in aristas:
                return False
    return True


def direcciones_rango_uno(puntos, aristas, dimension, tamanos=None):
    """Direcciones de autotension de rango ``1`` via clique + dependencia.

    Recorre los subconjuntos de tamanos indicados (por defecto todos los
    cliques de tamano ``dimension + 1`` en adelante, hasta ``|V|``),
    resuelve el sistema de dependencia afin y devuelve las direcciones
    ``omega_ij = -g_i g_j`` cuyo soporte es el propio conjunto.
    """
    n = len(puntos)
    if tamanos is None:
        tamanos = range(dimension + 1, n + 1)
    encontradas = []
    subconjuntos = 0
    candidatos = 0
    for tamano in tamanos:
        for conjunto in itertools.combinations(range(n), tamano):
            if not _es_clique(aristas, conjunto):
                continue
            subconjuntos += 1
            for g in _dependencias_afines(puntos, conjunto, dimension):
                if any(x == _CERO for x in g):
                    continue
                candidatos += 1
                vector = [_CERO] * n
                for indice, i in enumerate(conjunto):
                    vector[i] = g[indice]
                omega = [-vector[a] * vector[b] for (a, b) in aristas]
                encontradas.append((conjunto, vector, omega))
    return {
        "subconjuntos": subconjuntos,
        "candidatos": candidatos,
        "encontradas": encontradas,
    }


def _testigo_sin_ceros(dependencias, tamano):
    """Combinacion determinista de la base de dependencias sin coordenadas nulas.

    Una base cualquiera del nucleo puede tener ceros aunque el espacio no los
    fuerce (p. ej. el conjunto completo del octaedro).  Se busca el primer
    testigo con coeficientes pequenos y, si el nucleo es grande, una
    combinacion fija de potencias.
    """
    k = len(dependencias)
    if k <= 3:
        iterador = itertools.product((1, 2, 3), repeat=k)
    else:
        iterador = [tuple(2 ** r + 1 for r in range(k))]
    for coefs in iterador:
        g = []
        for i in range(tamano):
            total = _CERO
            for r in range(k):
                if coefs[r]:
                    total = total + coefs[r] * dependencias[r][i]
            g.append(total)
        if all(x != _CERO for x in g):
            return g
    return None


def familias_rango_uno(puntos, aristas, dimension, base):
    """Familias de Veronese: cliques con dependencia afin de dimension ``>= 2``.

    Un subconjunto ``Z`` con ``k = |Z| - dim_aff(Z) - 1 >= 2`` dependencias
    independientes produce la imagen ``g -> g g^T`` de un proyectivo
    ``P^{k-1}``: una familia **infinita** de direcciones de rango uno, todas
    en ``S`` y de soporte ``Z`` (para el testigo generico).  Es el caso que
    el escaneo de dependencias de dimension uno no puede ver.
    """
    n = len(puntos)
    salida = []
    for tamano in range(dimension + 1, n + 1):
        for conjunto in itertools.combinations(range(n), tamano):
            if not _es_clique(aristas, conjunto):
                continue
            dependencias = _dependencias_afines(puntos, conjunto, dimension)
            if len(dependencias) < 2:
                continue
            g = _testigo_sin_ceros(dependencias, tamano)
            if g is None:
                continue
            vector = [_CERO] * n
            for indice, i in enumerate(conjunto):
                vector[i] = g[indice]
            omega = [-vector[a] * vector[b] for (a, b) in aristas]
            matriz = matriz_tensiones(n, aristas, omega)
            salida.append({
                "vertices": list(conjunto),
                "dependencias": len(dependencias),
                "rango": int(_rango5(matriz, n)),
                "inercia": list(inercia(matriz)),
                "en_S": bool(
                    _rango5([list(w) for w in base] + [omega], len(aristas))
                    == len(base)),
                "soporte": len(_soporte_omega(n, aristas, omega)),
            })
    return salida


@_memo
def teorema_rango_uno():
    """``rango Omega = 1`` sii clique + dependencia afin sin ceros."""
    detalle = {}
    for nombre, caso, dimension, _, _ in _casos_afines():
        if nombre != "veinticuatro_celdas":
            puntos, aristas = caso["puntos"], caso["aristas"]
            base = autotensiones(puntos, aristas, dimension)
            if not base:
                continue
            rango = int(_rango5(matriz_tensiones(len(puntos), aristas,
                                                 base[0]), len(puntos)))
            if rango != 1:
                continue
            escaneo = direcciones_rango_uno(puntos, aristas, dimension)
            detalle[nombre] = {
                "autotensiones": len(base),
                "rango": rango,
                "aisladas": len(_direcciones(
                    [omega for _, _, omega in escaneo["encontradas"]])),
                "familias": familias_rango_uno(puntos, aristas, dimension,
                                               base),
                "soportes": [list(s) for s in sorted(set(
                    tuple(_soporte_omega(len(puntos), aristas, omega))
                    for _, _, omega in escaneo["encontradas"]))],
                "subconjuntos": escaneo["subconjuntos"],
                "candidatos": escaneo["candidatos"],
            }
    k6 = casos_nuevos()["k6"]
    puntos, aristas = k6["puntos"], k6["aristas"]
    base = autotensiones(puntos, aristas, 3)
    escaneo = direcciones_rango_uno(puntos, aristas, 3)
    direcciones = _direcciones([omega for _, _, omega in escaneo["encontradas"]])
    soportes = [list(s) for s in sorted(set(
        tuple(_soporte_omega(6, aristas, omega)) for omega in direcciones))]
    en_s = all(
        _rango5([list(w) for w in base] + [omega], len(aristas))
        == len(base) for omega in direcciones)
    rangos = [int(_rango5(matriz_tensiones(6, aristas, omega), 6))
              for omega in direcciones]
    inercias = [list(inercia(matriz_tensiones(6, aristas, omega)))
                for omega in direcciones]
    genera = int(_rango5(direcciones, len(aristas))) if direcciones else 0
    familias = familias_rango_uno(puntos, aristas, 3, base)
    # La dependencia de cada tupla de d+2 = 5 puntos tiene un cero.
    ceros = {}
    for tamano in (5, 6):
        for conjunto in itertools.combinations(range(6), tamano):
            for g in _dependencias_afines(puntos, conjunto, 3):
                if any(x == _CERO for x in g):
                    ceros[str(tamano)] = ceros.get(str(tamano), 0) + 1
                    break
    return {
        "k5": detalle.get("k5"),
        "k6": {
            "autotensiones": len(base),
            "aisladas": len(direcciones),
            "familias": familias,
            "infinitas": bool(familias),
            "soportes": soportes,
            "subconjuntos": escaneo["subconjuntos"],
            "candidatos": escaneo["candidatos"],
            "en_S": bool(en_s),
            "rangos": rangos,
            "inercias": inercias,
            "generan_S": bool(genera == len(base)),
            "dimension_generada": genera,
            "tuplas_con_cero": ceros,
        },
        "codim2": detalle,
    }


def ley_rango_uno():
    """``H_UNI_117``: caracterizacion exacta de las tensiones de rango 1."""
    detalle = teorema_rango_uno()
    k6 = detalle["k6"]
    codim2 = detalle["codim2"]
    ok = bool(
        k6["aisladas"] == 3
        and k6["soportes"] == [[0, 1, 2, 3], [0, 1, 4, 5], [2, 3, 4, 5]]
        and len(k6["familias"]) == 1
        and k6["familias"][0]["vertices"] == [0, 1, 2, 3, 4, 5]
        and k6["familias"][0]["dependencias"] == 2
        and k6["familias"][0]["rango"] == 1
        and k6["familias"][0]["inercia"] == [1, 0, 5]
        and k6["familias"][0]["en_S"]
        and k6["familias"][0]["soporte"] == 6
        and k6["infinitas"]
        and k6["en_S"] and k6["rangos"] == [1, 1, 1]
        and all(x == [1, 0, 5] for x in k6["inercias"])
        and k6["generan_S"] and k6["dimension_generada"] == 3
        and k6["tuplas_con_cero"] == {"5": 6, "6": 1}
        and codim2["k5"]["aisladas"] == 1
        and codim2["k5"]["familias"] == []
        and codim2["k5"]["soportes"] == [[0, 1, 2, 3, 4]])
    return {
        "nombre": "H_UNI_117",
        "detalle": detalle,
        "se_cumple": ok,
        "enunciado": (
            "Hay autotension con rango Omega = 1 sii Omega = +- g g^T con "
            "g una dependencia afin (suma cero y suma g_i p_i = 0) sin "
            "ceros cuyo soporte Z es un clique de G, y entonces "
            "omega_ij = -+ g_i g_j sobre Z. En el octaedro el escaneo de "
            "dependencias de dimension 1 halla 3 direcciones aisladas "
            "sobre los tres cuadrados coplanares (|Z| = 4 = d+1), que "
            "generan S (dim 3); las 6 tuplas de 5 = d+2 puntos no aportan "
            "ninguna porque su dependencia tiene un coeficiente nulo. "
            "Pero el conjunto completo {0..5} tiene dependencia de "
            "dimension 2 y aporta la conica g = (a,a,b,b,-a-b,-a-b): una "
            "familia infinita de direcciones de rango 1 con soporte "
            "completo. El censo de rango 1 no es finito en K6: hay 3 "
            "aisladas (|Z| = d+1) mas una familia de Veronese."),
    }


# ---------------------------------------------------------------------------
# H_UNI_118: refutacion de H5
# ---------------------------------------------------------------------------

def _medir_soporte(puntos, aristas):
    n = len(puntos)
    rigidez = matriz_rigidez_dim(puntos, aristas, 3)
    triviales = subespacio_trivial_dim(puntos, 3)
    internos = nucleo5(rigidez + triviales, 3 * n)
    rango = int(_rango5(rigidez, 3 * n))
    soporte = []
    for i in range(n):
        if any(internos[0][3 * i + c] != _CERO for c in range(3)):
            soporte.append(i)
    return {
        "vertices": n,
        "aristas": len(aristas),
        "rango": rango,
        "autotensiones": len(aristas) - rango,
        "grados_internos": 3 * n - 6 - rango,
        "dim_interna": len(internos),
        "soporte": soporte,
    }


@_memo
def refutacion_h5():
    """``octaedro_sin_arista`` y sus perturbaciones ``p0 + eps e_1``."""
    caso = casos_suprimidos()["octaedro_sin_arista"]
    puntos, aristas = caso["puntos"], caso["aristas"]
    base = _medir_soporte(puntos, aristas)
    variantes = {}
    for eps in (_racional(_F5(1, 0)) / 7, _racional(_F5(1, 0)) / 3,
                _racional(_F5(2, 0)) / 5):
        imagen = []
        for indice, punto in enumerate(puntos):
            fila = list(punto)
            if indice == 0:
                fila[0] = fila[0] + eps
            imagen.append(tuple(fila))
        medida = _medir_soporte(imagen, aristas)
        medida["afin_equivalente"] = bool(
            afin_equivalente(puntos, imagen, 3))
        variantes[_texto5(_F5(eps))] = medida
    return {
        "base": base,
        "variantes": variantes,
        "mismo_atlas": bool(all(
            v["rango"] == base["rango"]
            and v["autotensiones"] == base["autotensiones"]
            and v["grados_internos"] == base["grados_internos"]
            and v["dim_interna"] == base["dim_interna"]
            and v["soporte"] == base["soporte"]
            for v in variantes.values())),
        "ninguna_afin": bool(all(not v["afin_equivalente"]
                                 for v in variantes.values())),
    }


def ley_h5():
    """``H_UNI_118``: H5 es falsa; el soporte no clasifica la clase afin."""
    detalle = refutacion_h5()
    ok = bool(
        detalle["base"]["soporte"] == [0, 1, 2, 3, 4, 5]
        and detalle["base"]["dim_interna"] == 1
        and detalle["base"]["rango"] == 11
        and detalle["mismo_atlas"] and detalle["ninguna_afin"])
    return {
        "nombre": "H_UNI_118",
        "detalle": detalle,
        "se_cumple": ok,
        "enunciado": (
            "H5, en la forma 'soporte canonico completo + mismos "
            "invariantes del atlas implica equivalencia afin', es falsa: "
            "octaedro_sin_arista y p0 + (1/7,0,0), p0 + (1/3,0,0), "
            "p0 + (2/5,0,0) comparten soporte completo, rango 11, s = 0 y "
            "dof = 1, y ninguno es afinmente equivalente a p0 (sistema "
            "18 x 12 incompatible). El soporte completo es una condicion "
            "abierta no vacia; hay que clasificar los estratos, no la "
            "clase afin."),
    }


# ---------------------------------------------------------------------------
# Cierre y construccion
# ---------------------------------------------------------------------------

def ley_cierre(leyes):
    """``H_UNI_119``: cierre aditivo y gancho al indice progresivo."""
    bloque = {"leyes": leyes}
    previas = [ley["se_cumple"] for ley in leyes.values()]
    return {
        "nombre": "H_UNI_119",
        "sin_float": not contiene_float(bloque),
        "sin_rutas_absolutas": not contiene_ruta_absoluta(bloque),
        "leyes_ok": bool(all(previas)),
        "indice_progresivo": "ESTADO_PROGRESIVO_PUENTE.json",
        "determinista": True,
        "se_cumple": bool(all(previas)),
        "enunciado": (
            "El bloque estratos_gauge_afin es aditivo y determinista: "
            "separa la capa afin de la euclidea, cierra la obstruccion "
            "escalar y el teorema de rango 1, refuta H5 y publica el "
            "indice progresivo del corpus."),
    }


def construir_estratos_gauge_afin():
    """Construye el bloque ``v0.25.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    afin = afin_invariancia()
    soporte = soporte_no_afin()
    escalar = obstruccion_escalar()
    escala = escala_omega()
    proyector = proyector_escalado()
    censo = censo_automorfismos()
    rango_uno = teorema_rango_uno()
    h5 = refutacion_h5()
    leyes = {
        "H_UNI_114": ley_afin(),
        "H_UNI_115": ley_escalar(),
        "H_UNI_116": ley_gauge(),
        "H_UNI_117": ley_rango_uno(),
        "H_UNI_118": ley_h5(),
    }
    leyes["H_UNI_119"] = ley_cierre(leyes)
    bloque = {
        "afin": afin,
        "soporte": soporte,
        "escalar": escalar,
        "gauge": {
            "escala": escala,
            "proyector": proyector,
            "censo": censo,
        },
        "rango_uno": rango_uno,
        "h5": h5,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "casos_afines": len(afin),
            "casos_escalar": len(escalar["casos"]),
            "automorfismos": censo["automorfismos"],
            "direcciones_aisladas": rango_uno["k6"]["aisladas"],
            "familias_rango_uno": len(rango_uno["k6"]["familias"]),
            "variantes_h5": len(h5["variantes"]),
            "leyes": len(leyes),
        },
    }
    # El recibo es JSON: listas, no tuplas.  Normalizamos una sola vez para
    # que el bloque en memoria coincida con el que se lee del fichero y las
    # comparaciones del verificador sean canonicas.
    bloque = json.loads(json_canonico(bloque))
    _CACHE.append(bloque)
    return copy.deepcopy(bloque)


__all__ = [
    "aplicar_afin",
    "afin_equivalente",
    "afin_invariancia",
    "soporte_no_afin",
    "obstruccion_escalar",
    "escala_omega",
    "proyector_escalado",
    "censo_automorfismos",
    "direcciones_rango_uno",
    "teorema_rango_uno",
    "refutacion_h5",
    "ley_afin",
    "ley_escalar",
    "ley_gauge",
    "ley_rango_uno",
    "ley_h5",
    "ley_cierre",
    "construir_estratos_gauge_afin",
]
