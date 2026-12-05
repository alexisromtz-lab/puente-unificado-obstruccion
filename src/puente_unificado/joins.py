"""Algebra de joins simpliciales y reparacion secuencial (v0.6.0).

La dualidad de ``v0.5.0`` miraba un complejo ``K`` y su dual de Alexander.
Esta capa mira **dos complejos a la vez** y su union simplicial

    K1 * K2 = { A union B : A en K1, B en K2 }

sobre vertices disjuntos.  El join es el producto natural de la homologia
reducida: la formula de Kunnet para el join es

    H~_k(K1 * K2) = suma_{i+j = k-1} H~_i(K1) tensor H~_j(K2),

de modo que los numeros de Betti reducidos se convolucionan.  El join tambien
conserva la estructura de caras minimales no faciales:

    MinNoCaras(K1 * K2) = MinNoCaras(K1)
                          union { M + n1 : M en MinNoCaras(K2) }.

Sobre esa base se estudia la **reparacion secuencial**: se ordenan las caras
minimales no faciales por ``(tamano, mascara)`` y se anade una sola cara en cada
paso, ``K_{r+1} = K_r union {M_r}``.  Como todas las caras propias de ``M_r``
ya estan en ``K_r``, el complejo sigue siendo simplicial.  La sucesion larga del
par ``(K_r, K_{r+1})``, cuyo cociente es una esfera ``S^{m-1}`` con
``m = |M_r|``, localiza el cambio:

* si ``[dM_r] = 0`` en ``H~_{m-2}(K_r)``, entonces ``b~_{m-1}`` sube en uno;
* si ``[dM_r] != 0``, entonces ``b~_{m-2}`` baja en uno;
* los demas numeros de Betti no cambian.

El grado de libertad topologico ``dof`` cuenta las barras esenciales positivas
de la filtracion por tamano.  En estos testigos coincide con la suma de los
Betti reducidos positivos (``H_UNI_13``), asi que la regla anterior se traduce
en ``dof -> dof + 1`` cuando ``[dM_r] = 0`` y ``dof -> dof - 1`` cuando
``[dM_r] != 0`` y ``m >= 3``.  Para ``m = 2`` el descenso ocurre en grado cero
y no afecta a ``dof``; para ``m = 1`` el unico cambio es ``b~_0``.

El convenio es importante: se repara **una cara cada vez** y se mide el complejo
``K union {M}``, no el join completo de los factores ya rellenados.  Reparar
una cara minimal no facial no es lo mismo que completar el factor: en
``dC2 * dC2`` anadir un triangulo produce ``S^3 v S^2`` (dof 1 -> 2), mientras
que completar el factor produciria un espacio contractil.  Esa diferencia se
registra de forma explicita en los limites del bloque.

La ley del f-vector dual es exacta para todo complejo propio ``K`` sobre ``n``
vertices:

    f_j(K*) + f_{n-2-j}(K) = C(n, j+1),        0 <= j <= n-2.

La ley de Euler del join es igualmente exacta para complejos no vacios:

    chi~(K1 * K2) = - chi~(K1) chi~(K2).

Todo es ``int`` / ``Fraction``; cero ``float``, cero red, cero reloj.
"""

from fractions import Fraction

from . import alexander as ax
from .exacto import combinar, rref_fracciones
from .sistema import familia, hipergrafo_ternario


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _bits(mascara):
    return bin(mascara).count("1")


def _caras_de_instancia(instancia):
    return ax._caras_de_instancia(instancia)


# Las mismas caras se piden muchas veces (testigos, trayectorias y leyes).
# La cache es puramente funcional: la clave es ``(n, caras congeladas)``.
_CACHE = {}


def _cache(nombre, n, caras, funcion):
    clave = (nombre, n, frozenset(caras))
    valor = _CACHE.get(clave)
    if valor is None:
        valor = funcion(n, caras)
        _CACHE[clave] = valor
    return valor


def _f_vector(n, caras):
    return _cache("f", n, caras, ax._f_vector)


def _rango_entero(matriz):
    """Rango exacto sobre Q por eliminacion fraccion-libre de Bareiss."""
    A = [fila[:] for fila in matriz]
    m = len(A)
    columnas = len(A[0]) if m else 0
    rango = 0
    anterior = 1
    for columna in range(columnas):
        pivote = None
        for fila in range(rango, m):
            if A[fila][columna]:
                pivote = fila
                break
        if pivote is None:
            continue
        A[rango], A[pivote] = A[pivote], A[rango]
        pv = A[rango][columna]
        for fila in range(rango + 1, m):
            factor = A[fila][columna]
            if factor:
                actual = A[fila]
                referencia = A[rango]
                for j in range(columna + 1, columnas):
                    actual[j] = (
                        actual[j] * pv - factor * referencia[j]
                    ) // anterior
                actual[columna] = 0
        anterior = pv
        rango += 1
        if rango == m:
            break
    return rango


def _rango_frontera(n, caras, i):
    """Rango de ``d_i`` con el calculo entero rapido."""
    superiores = sorted(S for S in caras if _bits(S) == i + 1)
    inferiores = sorted(S for S in caras if _bits(S) == i)
    if not superiores or not inferiores:
        return 0
    indice = {S: j for j, S in enumerate(inferiores)}
    A = [[0] * len(superiores) for _ in inferiores]
    for j, S in enumerate(superiores):
        vertices = [v for v in range(n) if (S >> v) & 1]
        for pos, v in enumerate(vertices):
            T = S & ~(1 << v)
            if T in indice:
                A[indice[T]][j] = 1 if pos % 2 == 0 else -1
    return _rango_entero(A)


def _betti_reducida_rapida(n, caras):
    """Los mismos Betti reducidos de ``alexander``, con rango entero."""
    f = _f_vector(n, caras)
    rangos = {i: _rango_frontera(n, caras, i) for i in range(1, n + 1)}
    betti = []
    for i in range(n):
        r_i = 0 if i == 0 else rangos.get(i, 0)
        r_siguiente = rangos.get(i + 1, 0)
        betti.append((f[i] - r_i) - r_siguiente)
    reducida = [0] * (n + 1)
    if not any(S for S in caras):
        reducida[0] = 1
    else:
        reducida[1] = betti[0] - 1
        for i in range(1, n):
            reducida[i + 1] = betti[i]
    return reducida


def _betti(n, caras):
    return _cache("betti", n, caras, _betti_reducida_rapida)


def _euler(n, caras):
    return _cache("euler", n, caras, ax._euler_reducida)


def _barras(n, caras):
    return _cache("barras", n, caras, ax._barras_desde_caras)


def _minimales(n, caras):
    return _cache("minimales", n, caras, ax._minimales_no_caras)


def join_simplicial(n1, caras1, n2, caras2):
    """Join de dos complejos sobre vertices disjuntos.

    ``caras1`` y ``caras2`` incluyen la cara vacia.  El segundo complejo se
    desplaza ``n1`` posiciones; el resultado incluye la cara vacia.
    """
    if not isinstance(n1, int) or not isinstance(n2, int):
        raise TypeError("los vertices deben ser int")
    if n1 < 0 or n2 < 0:
        raise ValueError("los vertices no pueden ser negativos")
    n = n1 + n2
    caras = {A | (B << n1) for A in caras1 for B in caras2}
    return n, caras


def _kuneth(n1, beta1, n2, beta2):
    """Convolucion de Betti reducidos, indexada por ``grado + 1``."""
    n = n1 + n2
    salida = [0] * (n + 1)
    for k in range(-1, n):
        total = 0
        for i in range(-1, n1):
            j = k - 1 - i
            if -1 <= j <= n2 - 1:
                total += beta1[i + 1] * beta2[j + 1]
        salida[k + 1] = total
    return salida


def _delta_dof_predicho(m, es_frontera):
    """Cambio de ``dof`` al anadir una cara minimal no facial de tamano ``m``."""
    if m <= 1:
        return 0
    if es_frontera:
        return 1
    return -1 if m >= 3 else 0


def _betti_predicha(beta, m, es_frontera):
    """Betti reducidos predichos tras anadir una cara de tamano ``m``."""
    salida = list(beta)
    if m <= 0:
        return salida
    if m == 1:
        # Un vertice aislado nuevo sube b~_0 (indice 1).
        salida[1] += 1
        return salida
    if es_frontera:
        salida[m] += 1
    else:
        salida[m - 1] -= 1
    return salida


def _es_frontera(n, caras, M):
    """Decide si ``dM`` es una frontera en ``C_{m-2}(K)``.

    Equivale a que la clase ``[dM]`` sea nula en ``H~_{m-2}(K)``.  Se compara
    el rango de las columnas de ``d_m`` con el rango aumentado por ``dM``.
    """
    m = _bits(M)
    if m <= 1:
        return True
    inferiores = sorted(S for S in caras if _bits(S) == m - 1)
    superiores = sorted(S for S in caras if _bits(S) == m)
    indice = {S: j for j, S in enumerate(inferiores)}

    frontera = [Fraction(0)] * len(inferiores)
    for pos, v in enumerate(v for v in range(n) if (M >> v) & 1):
        T = M & ~(1 << v)
        if T in indice:
            frontera[indice[T]] += Fraction(1 if pos % 2 == 0 else -1)

    columnas = [[Fraction(0)] * len(superiores) for _ in inferiores]
    for j, S in enumerate(superiores):
        vertices = [v for v in range(n) if (S >> v) & 1]
        for pos, v in enumerate(vertices):
            T = S & ~(1 << v)
            if T in indice:
                columnas[indice[T]][j] += Fraction(
                    1 if pos % 2 == 0 else -1)

    rango = rref_fracciones(columnas)[2] if columnas else 0
    aumentada = [
        columnas[i] + [frontera[i]] for i in range(len(columnas))
    ]
    rango_aumentado = rref_fracciones(aumentada)[2] if aumentada else 0
    return rango == rango_aumentado


# ---------------------------------------------------------------------------
# Testigos: complejos base y sus joins
# ---------------------------------------------------------------------------

def _complejos_base():
    fam = familia()
    return {
        "ciclo_3_frustrado": _caras_de_instancia(fam["ciclo_3_frustrado"]),
        "ciclo_4_consistente": _caras_de_instancia(
            fam["ciclo_4_consistente"]),
        "arbol_abierto": _caras_de_instancia(fam["arbol_abierto"]),
        "hipergrafo_ternario": _caras_de_instancia(hipergrafo_ternario()),
        "dos_triangulos": _caras_de_instancia(ax._dos_triangulos()),
    }


def _definicion_joins(complejos):
    """Joins canonicos con su lista de factores atomicos."""
    c3 = complejos["ciclo_3_frustrado"]
    c4 = complejos["ciclo_4_consistente"]
    tern = complejos["hipergrafo_ternario"]

    def unir(a, b):
        return join_simplicial(a[0], a[1], b[0], b[1])

    j33 = unir(c3, c3)
    j34 = unir(c3, c4)
    j3t = unir(c3, tern)
    jtt = unir(tern, tern)
    j44 = unir(c4, c4)
    j333 = unir(j33, c3)

    return {
        "c3_join_c3": {
            "factores": ["ciclo_3_frustrado", "ciclo_3_frustrado"],
            "datos": j33,
        },
        "c3_join_c4": {
            "factores": ["ciclo_3_frustrado", "ciclo_4_consistente"],
            "datos": j34,
        },
        "c3_join_ternario": {
            "factores": ["ciclo_3_frustrado", "hipergrafo_ternario"],
            "datos": j3t,
        },
        "ternario_join_ternario": {
            "factores": ["hipergrafo_ternario", "hipergrafo_ternario"],
            "datos": jtt,
        },
        "c4_join_c4": {
            "factores": ["ciclo_4_consistente", "ciclo_4_consistente"],
            "datos": j44,
        },
        "c3_join_c3_join_c3": {
            "factores": [
                "ciclo_3_frustrado", "ciclo_3_frustrado",
                "ciclo_3_frustrado",
            ],
            "datos": j333,
        },
    }


def _betti_kuneth_iterada(factores, complejos):
    """Convoluciona los Betti de los factores en el orden dado."""
    n, caras = complejos[factores[0]]
    beta = _betti(n, caras)
    for nombre in factores[1:]:
        n2, caras2 = complejos[nombre]
        beta = _kuneth(n, beta, n2, _betti(n2, caras2))
        caras = {A | (B << n) for A in caras for B in caras2}
        n += n2
    return beta


def _minimales_iterados(factores, complejos):
    """Minimales no faciales del join, por la regla de aditividad."""
    n, caras = complejos[factores[0]]
    minimales = _minimales(n, caras)
    for nombre in factores[1:]:
        n2, caras2 = complejos[nombre]
        minimales = sorted(
            minimales + [M << n for M in _minimales(n2, caras2)]
        )
        caras = {A | (B << n) for A in caras for B in caras2}
        n += n2
    return minimales


def _euler_iterada(factores, complejos):
    """Euler reducida esperada del join, aplicando ``-a*b`` por paso."""
    n, caras = complejos[factores[0]]
    euler = _euler(n, caras)
    for nombre in factores[1:]:
        n2, caras2 = complejos[nombre]
        euler = -euler * _euler(n2, caras2)
    return euler


def analizar_join(nombre, factores, n, caras, complejos):
    """Analisis exacto de un join y de sus dos leyes estructurales."""
    beta = _betti(n, caras)
    beta_kuneth = _betti_kuneth_iterada(factores, complejos)
    minimales = _minimales(n, caras)
    minimales_esperados = _minimales_iterados(factores, complejos)
    euler = _euler(n, caras)
    euler_esperada = _euler_iterada(factores, complejos)

    dof = ax._dof(_barras(n, caras))
    dofs = []
    for factor in factores:
        nf, carasf = complejos[factor]
        dofs.append(ax._dof(_barras(nf, carasf)))
    producto = 1
    for valor in dofs:
        producto *= valor

    return {
        "clave": nombre,
        "vertices": n,
        "factores": list(factores),
        "caras": len(caras),
        "f_vector": _f_vector(n, caras),
        "dimension": ax._dimension(n, caras),
        "betti_reducida": beta,
        "euler_reducida": euler,
        "conexo": beta[1] == 0,
        "dof": dof,
        "dof_factores": dofs,
        "dof_producto": producto,
        "kuneth": beta_kuneth,
        "kuneth_ok": beta == beta_kuneth,
        "minimales_no_caras": minimales,
        "minimales_esperados": minimales_esperados,
        "minimales_ok": minimales == minimales_esperados,
        "euler_factores": [
            _euler(*complejos[factor]) for factor in factores
        ],
        "euler_esperada": euler_esperada,
        "euler_ok": euler == euler_esperada,
        "dof_multiplicativo": dof == producto,
        "se_cumple": (
            beta == beta_kuneth
            and minimales == minimales_esperados
            and euler == euler_esperada
            and dof == producto
        ),
    }


def _analisis_testigos():
    complejos = _complejos_base()
    joins = _definicion_joins(complejos)
    return {
        nombre: analizar_join(
            nombre, datos["factores"], datos["datos"][0],
            datos["datos"][1], complejos)
        for nombre, datos in joins.items()
    }


# ---------------------------------------------------------------------------
# Reparacion secuencial
# ---------------------------------------------------------------------------

def trayectoria_reparacion_secundaria(n, caras):
    """Version cacheada de la trayectoria de reparacion."""
    return _cache("trayectoria", n, caras, _trayectoria_reparacion)


def _trayectoria_reparacion(n, caras):
    """Anade las caras minimales no faciales en orden ``(tamano, mascara)``.

    Para cada paso se registra el cambio exacto de Betti y de ``dof``, junto
    con la prediccion de la sucesion larga del par.  No se repara el factor
    completo: solo se anade la cara ``M`` al complejo actual.
    """
    minimales = sorted(
        _minimales(n, caras),
        key=lambda S: (_bits(S), S),
    )
    actual = set(caras)
    beta = _betti(n, actual)
    dof = ax._dof(_barras(n, actual))
    trayectoria = [dof]
    pasos = []
    for M in minimales:
        m = _bits(M)
        frontera = _es_frontera(n, actual, M)
        beta_predicha = _betti_predicha(beta, m, frontera)
        dof_predicho = dof + _delta_dof_predicho(m, frontera)
        actual = actual | {M}
        beta_nuevo = _betti(n, actual)
        dof_nuevo = ax._dof(_barras(n, actual))
        pasos.append({
            "anadida": M,
            "tamano": m,
            "frontera_nula": frontera,
            "betti_antes": beta,
            "betti_predicha": beta_predicha,
            "betti_despues": beta_nuevo,
            "dof_antes": dof,
            "dof_predicho": dof_predicho,
            "dof_despues": dof_nuevo,
            "delta_dof": dof_nuevo - dof,
            "se_cumple": (
                beta_nuevo == beta_predicha and dof_nuevo == dof_predicho
            ),
        })
        trayectoria.append(dof_nuevo)
        beta = beta_nuevo
        dof = dof_nuevo
    return {
        "vertices": n,
        "minimales": minimales,
        "dof_inicial": trayectoria[0],
        "dof_final": trayectoria[-1],
        "trayectoria": trayectoria,
        "pasos": pasos,
        "se_cumple": all(paso["se_cumple"] for paso in pasos),
    }


def _trayectorias_por_defecto():
    complejos = _complejos_base()
    joins = _definicion_joins(complejos)
    nombres = [
        "ciclo_3_frustrado",
        "hipergrafo_ternario",
        "dos_triangulos",
        "c3_join_c3",
        "c3_join_c4",
        "c3_join_ternario",
        "ternario_join_ternario",
        "c3_join_c3_join_c3",
    ]
    salida = {}
    for nombre in nombres:
        if nombre in complejos:
            n, caras = complejos[nombre]
        else:
            n, caras = joins[nombre]["datos"]
        salida[nombre] = trayectoria_reparacion_secundaria(n, caras)
    return salida


# ---------------------------------------------------------------------------
# Leyes H_UNI_21 - H_UNI_24
# ---------------------------------------------------------------------------

def ley_kuneth_join(testigos=None):
    """H_UNI_21: Kunnet del join y aditividad de minimales no faciales."""
    if testigos is None:
        testigos = _analisis_testigos()
    resumen = {}
    for nombre, datos in testigos.items():
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "factores": datos["factores"],
            "betti_reducida": datos["betti_reducida"],
            "kuneth": datos["kuneth"],
            "kuneth_ok": datos["kuneth_ok"],
            "minimales_no_caras": datos["minimales_no_caras"],
            "minimales_esperados": datos["minimales_esperados"],
            "minimales_ok": datos["minimales_ok"],
            "dof": datos["dof"],
            "dof_producto": datos["dof_producto"],
            "dof_multiplicativo": datos["dof_multiplicativo"],
            "se_cumple": datos["se_cumple"],
        }
    return {
        "nombre": "H_UNI_21",
        "ley": (
            "Para complejos K1, K2 sobre vertices disjuntos, el join cumple "
            "H~_k(K1*K2) = suma_{i+j=k-1} H~_i(K1) tensor H~_j(K2); en "
            "particular los Betti reducidos se convolucionan.  Las caras "
            "minimales no faciales se suman: MinNoCaras(K1*K2) = "
            "MinNoCaras(K1) union {M+n1 : M en MinNoCaras(K2)}.  Si ambos "
            "factores son conexos y no vacios, dof(K1*K2) = "
            "dof(K1)*dof(K2)."
        ),
        "testigos": resumen,
        "se_cumple": all(t["se_cumple"] for t in resumen.values()),
    }


def ley_reparacion_secundaria(trayectorias=None):
    """H_UNI_22: efecto local exacto de reparar una cara minimal no facial."""
    if trayectorias is None:
        trayectorias = _trayectorias_por_defecto()
    resumen = {}
    for nombre, datos in trayectorias.items():
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "minimales": datos["minimales"],
            "dof_inicial": datos["dof_inicial"],
            "dof_final": datos["dof_final"],
            "trayectoria": datos["trayectoria"],
            "pasos": datos["pasos"],
            "se_cumple": datos["se_cumple"],
        }
    return {
        "nombre": "H_UNI_22",
        "ley": (
            "Sea M una cara minimal no facial de K y K' = K union {M}.  "
            "Solo cambian b~_{m-1} y, si [dM] no es nula, b~_{m-2}: si "
            "[dM]=0 entonces b~_{m-1} sube en uno; si [dM]!=0 entonces "
            "b~_{m-2} baja en uno.  Con dof = suma de Betti reducidos "
            "positivos, dof sube en uno si [dM]=0, y baja en uno si "
            "[dM]!=0 y m>=3; para m=2 el descenso es en grado cero y dof no "
            "cambia.  La trayectoria se calcula en orden (tamano, mascara) y "
            "se verifica paso a paso."
        ),
        "testigos": resumen,
        "se_cumple": all(t["se_cumple"] for t in resumen.values()),
    }


def _complejos_f_vector(complejos=None, joins=None):
    if complejos is None:
        complejos = _complejos_base()
    if joins is None:
        joins = _definicion_joins(complejos)
    salida = dict(complejos)
    for nombre, datos in joins.items():
        salida[nombre] = datos["datos"]
    return salida


def ley_f_vector_dual(complejos=None):
    """H_UNI_23: ``f_j(K*) + f_{n-2-j}(K) = C(n, j+1)``."""
    if complejos is None:
        complejos = _complejos_f_vector()
    testigos = {}
    for nombre, datos in complejos.items():
        n, caras = datos
        if not ax._es_propio(n, caras):
            testigos[nombre] = {
                "aplica": False,
                "motivo": "el complejo es el simplex completo: K* no existe",
                "se_cumple": True,
            }
            continue
        dual = ax._dual_alexander(n, caras)
        f = _f_vector(n, caras)
        f_dual = _f_vector(n, dual)
        pares = []
        for j in range(0, n - 1):
            izquierda = f_dual[j] + f[n - 2 - j]
            derecha = combinar(n, j + 1)
            pares.append({
                "j": j,
                "f_dual": f_dual[j],
                "f_K": f[n - 2 - j],
                "suma": izquierda,
                "combinar": derecha,
                "se_cumple": izquierda == derecha,
            })
        testigos[nombre] = {
            "aplica": True,
            "vertices": n,
            "f_vector": f,
            "f_vector_dual": f_dual,
            "pares": pares,
            "se_cumple": all(par["se_cumple"] for par in pares),
        }
    return {
        "nombre": "H_UNI_23",
        "ley": (
            "Para todo complejo propio K sobre n vertices, el f-vector del "
            "dual de Alexander cumple f_j(K*) + f_{n-2-j}(K) = C(n, j+1) "
            "para 0 <= j <= n-2.  El indice j = n-1 queda excluido: la cara "
            "total N no pertenece a K*, y el complemento de N es la cara "
            "vacia de K."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def ley_euler_join(testigos=None):
    """H_UNI_24: ``chi~(K1*K2) = -chi~(K1) chi~(K2)``."""
    if testigos is None:
        testigos = _analisis_testigos()
    resumen = {}
    for nombre, datos in testigos.items():
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "factores": datos["factores"],
            "euler_reducida": datos["euler_reducida"],
            "euler_factores": datos["euler_factores"],
            "euler_esperada": datos["euler_esperada"],
            "se_cumple": datos["euler_ok"],
        }
    return {
        "nombre": "H_UNI_24",
        "ley": (
            "Para complejos no vacios K1, K2, la caracteristica de Euler "
            "reducida del join cumple chi~(K1*K2) = -chi~(K1) chi~(K2).  "
            "Iterando, chi~ alterna el signo segun el numero de factores: "
            "chi~(A*B*C) = chi~(A) chi~(B) chi~(C)."
        ),
        "testigos": resumen,
        "se_cumple": all(t["se_cumple"] for t in resumen.values()),
    }


def construir_joins():
    """Bloque ``joins_y_reparacion_secuencial`` del recibo, determinista."""
    complejos = _complejos_base()
    joins = _definicion_joins(complejos)
    testigos = {
        nombre: analizar_join(
            nombre, datos["factores"], datos["datos"][0],
            datos["datos"][1], complejos)
        for nombre, datos in joins.items()
    }

    trayectorias = _trayectorias_por_defecto()
    leyes = {
        "H_UNI_21": ley_kuneth_join(testigos),
        "H_UNI_22": ley_reparacion_secundaria(trayectorias),
        "H_UNI_23": ley_f_vector_dual(_complejos_f_vector(complejos, joins)),
        "H_UNI_24": ley_euler_join(testigos),
    }
    nombres = ("H_UNI_21", "H_UNI_22", "H_UNI_23", "H_UNI_24")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)
    return {
        "testigos": testigos,
        "trayectorias": trayectorias,
        "leyes": leyes,
        "todas": leyes["todas"],
        "limites": {
            "dof_es_persistente": (
                "dof cuenta barras esenciales positivas de la filtracion por "
                "tamano; en estos testigos coincide con la suma de Betti "
                "reducidos positivos, no con un unico Betti de grado fijo."
            ),
            "reparacion_una_cara": (
                "cada paso anade una sola cara M a K; no se anaden las caras "
                "M x B del join completo.  Reparar una cara minimal no facial "
                "no es completar el factor: en dC2*dC2 el primer paso da "
                "S^3 v S^2 (dof 2), no un espacio contractil."
            ),
            "kunnet_sobre_Q": (
                "la formula de Kunnet del join se verifica sobre Q y en los "
                "testigos listados; no se afirma nada sobre torsion."
            ),
            "f_vector_propio": (
                "H_UNI_23 exige K propio (vacio en K, N no en K); los "
                "simplex completos se registran como no aplicables."
            ),
            "euler_join_no_vacio": (
                "H_UNI_24 exige factores no vacios; el join con el complejo "
                "vacio queda fuera del enunciado."
            ),
        },
        "lectura": (
            "El join convierte la homologia en convolucion y los fallos en "
            "una union desplazada: dos obstrucciones se combinan sin "
            "interferencia.  La reparacion secuencial muestra el mecanismo "
            "local: si la frontera de la cara ausente ya es una frontera, "
            "aparece una clase nueva; si no, se mata la clase de grado "
            "inferior.  El f-vector dual y la Euler del join cierran las "
            "identidades combinatorias que acompanan a esa geometria."
        ),
    }
