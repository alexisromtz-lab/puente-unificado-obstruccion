"""Persistencia exacta de la filtracion de consistencia (v0.4.0).

``v0.3.0`` describio la obstruccion como **forma**: el complejo de
consistencia ``K`` y sus numeros de Betti.  Esta capa lo describe como
**progresion**: al crecer las coaliciones por tamano,

    K_m = { S in K : |S| <= m },        m = 0, 1, ..., n,

se obtiene una filtracion de ``K``.  Su homologia persistente sobre ``Q``
mide *cuando* nace y *cuando* muere cada clase, sin usar ``float`` ni
ninguna dependencia externa.

El algoritmo es la reduccion exacta por columnas de la matriz de frontera
orientada, con ``Fraction``.  Cada columna se reduce contra las anteriores
por su pivote (el mayor indice de fila); una columna no nula que no es
pivote de otra es un **nacimiento esencial**, y la pareja ``(i, j)`` indica
que la clase nacida en la cara ``i`` muere al entrar la cara ``j``.

Convenciones:

* Las caras se ordenan por ``(tamano, mascara)``.  Ese desempate fija los
  representantes ``mascara_nacimiento`` / ``mascara_muerte``; el multiconjunto
  de intervalos ``(grado, nacimiento, muerte)`` no depende del desempate.
* ``grado = |cara| - 1`` es la dimension homologica.
* ``nacimiento`` y ``muerte`` son **tamanos de coalicion** (aridades), no
  dimensiones: una barra finita de grado ``i`` nace en ``i+1`` y muere en
  ``i+2``.
* ``muerte = None`` significa barra esencial (no muere nunca).

Las cuatro leyes nuevas ``H_UNI_13``-``H_UNI_16`` se restringen a la familia
canonica de cuatro testigos.  El complejo de dos triangulos disjuntos
(``K = dDelta^2 * dDelta^2 = S^3``) se usa en las pruebas como contraste: la
igualdad esencial = Betti sigue valiendo, pero la obstruccion ya no nace en
``n-1`` ni exhibe la escalera binomial.  Por eso la ley de forma/orden se
enuncia bajo la hipotesis ``uniforme`` (solo falla el total).
"""

from fractions import Fraction

from .complejo_consistencia import complejo_de_consistencia, torre
from .exacto import combinar
from .sistema import familia, hipergrafo_ternario


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------

def _bits(mascara):
    return bin(mascara).count("1")


def _caras_ordenadas(n, tabla):
    """Caras no vacias ordenadas por ``(tamano, mascara)``."""
    return sorted(
        (S for S in range(1 << n) if S and tabla[S] == 1),
        key=lambda S: (_bits(S), S),
    )


def _columnas_frontera(n, caras):
    """Columnas de ``d`` con orientacion ``(-1)^pos`` y caras inferiores."""
    indice = {S: j for j, S in enumerate(caras)}
    columnas = []
    for S in caras:
        columna = {}
        vertices = [v for v in range(n) if (S >> v) & 1]
        for pos, v in enumerate(vertices):
            T = S & ~(1 << v)
            if T == 0:
                # La cara vacia no forma parte de la lista de caras de K.
                continue
            columna[indice[T]] = Fraction(1 if pos % 2 == 0 else -1)
        columnas.append(columna)
    return columnas


def _reduccion(columnas):
    """Reduccion exacta por columnas.

    Devuelve ``(parejas, esenciales)``: ``parejas`` son ``(i, j)`` con la
    clase de la cara ``i`` que muere en la cara ``j``; ``esenciales`` son los
    indices de las clases que sobreviven hasta el final.
    """
    bajo = {}
    parejas = []
    nacimientos = []
    for j in range(len(columnas)):
        columna = columnas[j]
        while columna:
            pivote = max(columna)
            if pivote not in bajo:
                break
            k = bajo[pivote]
            factor = columna[pivote] / columnas[k][pivote]
            for fila, valor in columnas[k].items():
                nuevo = columna.get(fila, Fraction(0)) - factor * valor
                if nuevo == 0:
                    columna.pop(fila, None)
                else:
                    columna[fila] = nuevo
        if columna:
            pivote = max(columna)
            bajo[pivote] = j
            parejas.append((pivote, j))
        else:
            nacimientos.append(j)
    filas_pivote = set(bajo)
    esenciales = [j for j in nacimientos if j not in filas_pivote]
    return parejas, esenciales


def _clave_barra(barra, n):
    muerte = n + 1 if barra["muerte"] is None else barra["muerte"]
    return (barra["grado"], barra["nacimiento"], muerte,
            barra["mascara_nacimiento"])


# ---------------------------------------------------------------------------
# Diagrama de persistencia
# ---------------------------------------------------------------------------

def diagrama_persistencia(instancia):
    """Diagrama de barras exacto de la filtracion por tamano de coalicion."""
    comp = complejo_de_consistencia(instancia)
    n = comp["vertices"]
    tabla = comp["tabla"]

    caras = _caras_ordenadas(n, tabla)
    columnas = _columnas_frontera(n, caras)
    parejas, esenciales = _reduccion(columnas)

    barras = []
    for i, j in parejas:
        barras.append({
            "grado": _bits(caras[i]) - 1,
            "nacimiento": _bits(caras[i]),
            "muerte": _bits(caras[j]),
            "tipo": "finita",
            "mascara_nacimiento": caras[i],
            "mascara_muerte": caras[j],
        })
    for j in esenciales:
        barras.append({
            "grado": _bits(caras[j]) - 1,
            "nacimiento": _bits(caras[j]),
            "muerte": None,
            "tipo": "esencial",
            "mascara_nacimiento": caras[j],
            "mascara_muerte": None,
        })
    barras.sort(key=lambda b: _clave_barra(b, n))

    finitas = [0] * n
    esenciales_por_grado = [0] * n
    max_muerte_finita = -1
    for barra in barras:
        if barra["tipo"] == "finita":
            finitas[barra["grado"]] += 1
            if barra["muerte"] > max_muerte_finita:
                max_muerte_finita = barra["muerte"]
        else:
            esenciales_por_grado[barra["grado"]] += 1

    positivas = [
        barra for barra in barras
        if barra["tipo"] == "esencial" and barra["grado"] > 0
    ]
    dof_topologico = len(positivas)
    if dof_topologico == 1:
        grado_obstruccion = positivas[0]["grado"]
        nacimiento_obstruccion = positivas[0]["nacimiento"]
    else:
        grado_obstruccion = None
        nacimiento_obstruccion = None

    if dof_topologico > 0 and max_muerte_finita >= 0:
        orden_persistente = max_muerte_finita + 1
    else:
        orden_persistente = 0

    todas_propias = all(
        tabla[S] == 1 for S in range(1, (1 << n) - 1)
    )
    uniforme = (not comp["es_simplex_completo"]) and todas_propias

    return {
        "clave": instancia.clave,
        "vertices": n,
        "caras": len(caras),
        "obstruido": not comp["es_simplex_completo"],
        "uniforme": uniforme,
        "betti": comp["betti"],
        "finitas_por_grado": finitas,
        "esenciales_por_grado": esenciales_por_grado,
        "max_muerte_finita": max_muerte_finita,
        "grado_obstruccion": grado_obstruccion,
        "nacimiento_obstruccion": nacimiento_obstruccion,
        "dof_topologico": dof_topologico,
        "orden_persistente": orden_persistente,
        "barras": barras,
    }


# ---------------------------------------------------------------------------
# Testigos y leyes H_UNI_13 - H_UNI_16
# ---------------------------------------------------------------------------

def _testigos():
    testigos = dict(familia())
    testigos["hipergrafo_ternario"] = hipergrafo_ternario()
    return testigos


def ley_esencial_igual_betti():
    """H_UNI_13: las barras esenciales de grado ``i`` son ``b_i(K)``."""
    testigos = {}
    for clave, instancia in _testigos().items():
        diagrama = diagrama_persistencia(instancia)
        n = diagrama["vertices"]
        se_cumple = all(
            diagrama["esenciales_por_grado"][i] == diagrama["betti"][i]
            for i in range(n)
        )
        testigos[clave] = {
            "esenciales": diagrama["esenciales_por_grado"],
            "betti": diagrama["betti"],
            "se_cumple": se_cumple,
        }
    return {
        "nombre": "H_UNI_13",
        "ley": (
            "En la filtracion por tamano de coalicion, el numero de barras "
            "esenciales de grado i es exactamente el numero de Betti b_i(K). "
            "La persistencia no pierde ni inventa clases: solo las ordena en "
            "el tiempo."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def ley_obstruccion_esencial_unica():
    """H_UNI_14: una unica barra esencial positiva, nacida en ``n-1``."""
    testigos = {}
    for clave, instancia in _testigos().items():
        diagrama = diagrama_persistencia(instancia)
        n = diagrama["vertices"]
        positivas = [
            barra for barra in diagrama["barras"]
            if barra["tipo"] == "esencial" and barra["grado"] > 0
        ]
        if diagrama["obstruido"]:
            se_cumple = (
                len(positivas) == 1
                and positivas[0]["grado"] == n - 2
                and positivas[0]["nacimiento"] == n - 1
                and positivas[0]["muerte"] is None
            )
        else:
            se_cumple = len(positivas) == 0
        testigos[clave] = {
            "obstruido": diagrama["obstruido"],
            "esenciales_positivas": [
                {
                    "grado": b["grado"],
                    "nacimiento": b["nacimiento"],
                    "muerte": b["muerte"],
                }
                for b in positivas
            ],
            "se_cumple": se_cumple,
        }
    return {
        "nombre": "H_UNI_14",
        "ley": (
            "Para los testigos canonicos, la obstruccion es una unica barra "
            "esencial de grado positivo: nace al entrar la ultima coalicion "
            "propia (tamano n-1), en grado n-2, y nunca muere.  En los "
            "testigos consistentes no hay ninguna barra esencial positiva."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def ley_escalera_binomial():
    """H_UNI_15: barras finitas ``C(n-1, i+1)`` cuando solo falla el total."""
    testigos = {}
    for clave, instancia in _testigos().items():
        diagrama = diagrama_persistencia(instancia)
        n = diagrama["vertices"]
        if not diagrama["uniforme"]:
            testigos[clave] = {
                "aplica": False,
                "motivo": "no es un testigo uniforme (solo falla el total)",
                "se_cumple": True,
            }
            continue
        esperado = [
            combinar(n - 1, i + 1) if i <= n - 3 else 0
            for i in range(n)
        ]
        aridades_ok = all(
            barra["nacimiento"] == barra["grado"] + 1
            and barra["muerte"] == barra["grado"] + 2
            for barra in diagrama["barras"]
            if barra["tipo"] == "finita"
        )
        se_cumple = (
            diagrama["finitas_por_grado"] == esperado and aridades_ok
        )
        testigos[clave] = {
            "aplica": True,
            "esperado": esperado,
            "observado": diagrama["finitas_por_grado"],
            "se_cumple": se_cumple,
        }
    return {
        "nombre": "H_UNI_15",
        "ley": (
            "Si todas las coaliciones propias cierran y solo falla N, las "
            "barras finitas de grado i valen C(n-1, i+1) para 0 <= i <= n-3 "
            "y no hay barras finitas en grado n-2.  Cada barra finita de "
            "grado i nace en i+1 y muere en i+2: es una escalera binomial."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def ley_dof_orden_persistente():
    """H_UNI_16: ``dof`` = barras esenciales positivas; orden = muerte+1."""
    testigos = {}
    for clave, instancia in _testigos().items():
        diagrama = diagrama_persistencia(instancia)
        t = torre(instancia)
        dof = diagrama["dof_topologico"]
        se_cumple = (
            dof == t["topologico"]["dof"]
            and diagrama["orden_persistente"] == t["orden"]
            and (dof == 1) == t["obstruccion"]
        )
        if t["obstruccion"]:
            se_cumple = (
                se_cumple
                and diagrama["orden_persistente"]
                == diagrama["max_muerte_finita"] + 1
                and diagrama["nacimiento_obstruccion"] is not None
                and diagrama["orden_persistente"]
                == diagrama["nacimiento_obstruccion"] + 1
            )
        else:
            se_cumple = se_cumple and diagrama["orden_persistente"] == 0
        testigos[clave] = {
            "dof_topologico": dof,
            "dof_torre": t["topologico"]["dof"],
            "orden_persistente": diagrama["orden_persistente"],
            "orden_torre": t["orden"],
            "max_muerte_finita": diagrama["max_muerte_finita"],
            "nacimiento_obstruccion": diagrama["nacimiento_obstruccion"],
            "se_cumple": se_cumple,
        }
    return {
        "nombre": "H_UNI_16",
        "ley": (
            "El grado de libertad topologico es el numero de barras "
            "esenciales de grado positivo.  En los testigos obstruidos el "
            "orden de interaccion coincide con max_muerte_finita + 1, que es "
            "tambien el nacimiento de la obstruccion + 1; en los "
            "consistentes ambos valen 0."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def construir_persistencia():
    """Bloque ``persistencia_consistencia`` del recibo, determinista."""
    testigos = {
        clave: diagrama_persistencia(instancia)
        for clave, instancia in _testigos().items()
    }
    leyes = {
        "H_UNI_13": ley_esencial_igual_betti(),
        "H_UNI_14": ley_obstruccion_esencial_unica(),
        "H_UNI_15": ley_escalera_binomial(),
        "H_UNI_16": ley_dof_orden_persistente(),
    }
    nombres = ("H_UNI_13", "H_UNI_14", "H_UNI_15", "H_UNI_16")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)
    return {
        "testigos": testigos,
        "leyes": leyes,
        "lectura": (
            "La filtracion por tamano de coalicion convierte la obstruccion "
            "en una barra persistente: nace cuando entra la ultima coalicion "
            "propia y no muere.  Las barras esenciales reproducen los numeros "
            "de Betti y las finitas dibujan una escalera binomial cuando solo "
            "falla el total."
        ),
    }
