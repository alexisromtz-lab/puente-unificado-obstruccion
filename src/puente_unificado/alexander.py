"""Dualidad de Alexander, Euler y estabilidad de reparacion (v0.5.0).

La persistencia de ``v0.4.0`` mostro que la obstruccion es una barra esencial.
Esta capa la mira desde el **complejo dual** de Alexander.  Para un complejo
simplicial propio ``K`` sobre ``N = [n]`` (es decir, ``vacio in K`` y
``N not in K``) se define

    K* = { S subconjunto N : N \\ S not in K }.

La dualidad de Alexander afirma, para toda ``i``,

    H~_i(K*)  =  H~_{n-3-i}(K),

donde ``H~`` es homologia reducida.  El convenio geometrico importante es que
``K* = {vacio}`` realiza el **espacio vacio**, no un punto: por eso
``H~_{-1}({vacio}) = 1``.  Esto explica por que ``C_3`` y el hipergrafo
ternario, cuyos duales son ``{vacio}``, siguen teniendo una clase fundamental.

Ademas, el complemento biyecta las **caras minimales no faciales** de ``K`` con
las **facetas** de ``K*``.  La caracteristica de Euler reducida cumple

    chi~(K) = (-1)^(n-1) chi~(K*),

que es la forma correcta de ``H_UNI_19``.  Con ``chi~ = -1 + sum_i (-1)^i f_i``
la identidad tambien vale para ``K = {vacio}``.

La reparacion se estudia en el caso **uniforme** (solo falla la coalicion
total ``N``): anadir la unica cara minimal no facial ``N`` mata la barra
esencial positiva y crea una barra finita del mismo grado.  No se enuncia una
ley universal: en ``K = dDelta^2 * dDelta^2`` hay dos caras minimales no
faciales y reparar una de ellas **aumenta** el grado de libertad topologico de
``1`` a ``2``.  Ese contraejemplo se registra de forma explicita.

La distancia de cuello de botella entre el diagrama base y el reparado no es
finita (una barra esencial no se empareja con una finita).  En su lugar se usa
un invariante exacto de emparejamiento de barras: se exige el mismo grado y el
mismo nacimiento, y se mide ``coste = muerte_finita - nacimiento``.  En los
testigos uniformes el coste vale ``1`` y el dof baja exactamente en uno.

Todo es ``int`` / ``Fraction``; cero ``float``, cero red, cero reloj.
"""

from collections import Counter

from .complejo_consistencia import complejo_de_consistencia
from .exacto import rref_fracciones
from .persistencia import (
    _caras_ordenadas,
    _columnas_frontera,
    _reduccion,
    diagrama_persistencia,
)
from .sistema import Hipergrafo, familia, hipergrafo_ternario


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _bits(mascara):
    return bin(mascara).count("1")


def _caras_de_instancia(instancia):
    """Devuelve ``(n, caras)`` incluyendo la cara vacia."""
    comp = complejo_de_consistencia(instancia)
    n = comp["vertices"]
    caras = {S for S in range(1 << n) if comp["tabla"][S] == 1}
    return n, caras


def _es_propio(n, caras):
    return ((1 << n) - 1) not in caras


def _es_uniforme(n, caras):
    """Solo falla la coalicion total: todas las propias no vacias son caras."""
    if not _es_propio(n, caras):
        return False
    return all(S in caras for S in range(1, (1 << n) - 1))


def _f_vector(n, caras):
    """``f[i]`` = numero de caras no vacias de dimension ``i``."""
    f = [0] * n
    for S in caras:
        if S:
            f[_bits(S) - 1] += 1
    return f


def _dimension(n, caras):
    return max((_bits(S) - 1 for S in caras), default=-1)


def _rango_frontera(n, caras, i):
    """Rango sobre ``Q`` de ``d_i: C_i -> C_{i-1}``, para ``i >= 1``."""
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
    return rref_fracciones(A)[2]


def _betti_reducida(n, caras):
    """Numeros de Betti reducidos, indexados por ``grado + 1``.

    El indice ``0`` corresponde al grado ``-1``.  Para ``K = {vacio}`` vale
    ``[1, 0, ..., 0]``; en cualquier otro caso ``b~_0 = b_0 - 1``.
    """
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


def _euler_reducida(n, caras):
    """``chi~ = -1 + sum_i (-1)^i f_i``; vale ``-1`` para ``{vacio}``."""
    return -1 + sum((-1) ** i * fi for i, fi in enumerate(_f_vector(n, caras)))


def _dual_alexander(n, caras):
    """``K* = {S : N \\ S not in K}``.  Requiere ``K`` propio."""
    N = (1 << n) - 1
    return {S for S in range(1 << n) if (N & ~S) not in caras}


def _minimales_no_caras(n, caras):
    """Caras no faciales minimales: ``S not in K`` pero todos sus proper son."""
    minimales = []
    for S in range(1, 1 << n):
        if S in caras:
            continue
        vertices = [v for v in range(n) if (S >> v) & 1]
        if all((S & ~(1 << v)) in caras for v in vertices):
            minimales.append(S)
    return sorted(minimales)


def _facetas(n, dual):
    """Caras maximales de ``K*`` por inclusion."""
    return sorted(
        S for S in dual
        if not any(S != T and (S & T) == S for T in dual)
    )


def _biyeccion_complemento(n, minimales, facetas):
    N = (1 << n) - 1
    pares = sorted([S, N & ~S] for S in minimales)
    imagenes = sorted(N & ~S for S in minimales)
    return pares, imagenes == sorted(facetas)


# ---------------------------------------------------------------------------
# Barras y reparacion
# ---------------------------------------------------------------------------

def _barras_desde_caras(n, caras):
    """Barras exactas de la filtracion por tamano para un complejo dado."""
    tabla = [0] * (1 << n)
    for S in caras:
        tabla[S] = 1
    ordenadas = _caras_ordenadas(n, tabla)
    columnas = _columnas_frontera(n, ordenadas)
    parejas, esenciales = _reduccion(columnas)

    barras = []
    for i, j in parejas:
        barras.append({
            "tipo": "finita",
            "grado": _bits(ordenadas[i]) - 1,
            "nacimiento": _bits(ordenadas[i]),
            "muerte": _bits(ordenadas[j]),
            "mascara_nacimiento": ordenadas[i],
            "mascara_muerte": ordenadas[j],
        })
    for j in esenciales:
        barras.append({
            "tipo": "esencial",
            "grado": _bits(ordenadas[j]) - 1,
            "nacimiento": _bits(ordenadas[j]),
            "muerte": None,
            "mascara_nacimiento": ordenadas[j],
            "mascara_muerte": None,
        })
    barras.sort(key=lambda b: (
        b["grado"], b["nacimiento"],
        n + 1 if b["muerte"] is None else b["muerte"],
        b["mascara_nacimiento"],
    ))
    return barras


def _clave_barra(barra):
    muerte = -1 if barra["muerte"] is None else barra["muerte"]
    return (barra["tipo"], barra["grado"], barra["nacimiento"], muerte)


def _barra_desde_clave(clave):
    tipo, grado, nacimiento, muerte = clave
    return {
        "tipo": tipo,
        "grado": grado,
        "nacimiento": nacimiento,
        "muerte": None if muerte < 0 else muerte,
    }


def _dof(barras):
    return sum(
        1 for b in barras if b["tipo"] == "esencial" and b["grado"] > 0
    )


def _diferencia(barras_antes, barras_despues):
    antes = Counter(_clave_barra(b) for b in barras_antes)
    despues = Counter(_clave_barra(b) for b in barras_despues)
    clave = lambda t: (t[1], t[2], t[3], t[0])
    perdidas = sorted((antes - despues).elements(), key=clave)
    ganadas = sorted((despues - antes).elements(), key=clave)
    return perdidas, ganadas


def _emparejamiento(perdidas, ganadas):
    """Emparejamiento exacto de barras perdidas y ganadas.

    No se calcula una distancia de cuello de botella entre esenciales y
    finitas: esa distancia seria infinita.  Se emparejan solo barras
    compatibles y se mide un coste entero.
    """
    pares = []
    usadas = set()
    for p in perdidas:
        tipo_p, grado_p, nac_p, muerte_p = p
        for indice, g in enumerate(ganadas):
            if indice in usadas:
                continue
            tipo_g, grado_g, nac_g, muerte_g = g
            if grado_p != grado_g:
                continue
            if tipo_p == "esencial" and tipo_g == "finita" and nac_p == nac_g:
                pares.append({
                    "tipo": "esencial_a_finita",
                    "grado": grado_p,
                    "nacimiento": nac_p,
                    "muerte_finita": muerte_g,
                    "coste": muerte_g - nac_g,
                })
                usadas.add(indice)
                break
            if tipo_p == "finita" and tipo_g == "finita":
                pares.append({
                    "tipo": "finita_a_finita",
                    "grado": grado_p,
                    "nacimiento": nac_p,
                    "muerte_finita": muerte_g,
                    "coste": max(
                        abs(nac_p - nac_g), abs(muerte_p - muerte_g)),
                })
                usadas.add(indice)
                break
            if tipo_p == "esencial" and tipo_g == "esencial":
                pares.append({
                    "tipo": "esencial_a_esencial",
                    "grado": grado_p,
                    "nacimiento": nac_p,
                    "muerte_finita": None,
                    "coste": abs(nac_p - nac_g),
                })
                usadas.add(indice)
                break
    completo = len(pares) == len(perdidas) == len(ganadas)
    return {
        "pares": pares,
        "completo": completo,
        "coste_total": (
            sum(par["coste"] for par in pares) if completo else None
        ),
    }


# ---------------------------------------------------------------------------
# Analisis de un testigo
# ---------------------------------------------------------------------------

def analizar_testigo(instancia):
    """Bloque de Alexander completo para una instancia."""
    n, caras = _caras_de_instancia(instancia)
    propio = _es_propio(n, caras)
    uniforme = _es_uniforme(n, caras)
    N = (1 << n) - 1

    complejo = {
        "caras": len(caras),
        "f_vector": _f_vector(n, caras),
        "dimension": _dimension(n, caras),
        "betti_reducida": _betti_reducida(n, caras),
    }

    if not propio:
        return {
            "clave": instancia.clave,
            "vertices": n,
            "propio": False,
            "uniforme": False,
            "complejo": complejo,
            "dual": None,
            "euler": None,
            "reparacion": {
                "aplica": False,
                "motivo": (
                    "el complejo es el simplex completo: K* no es un "
                    "complejo y no hay caras minimales no faciales"
                ),
            },
        }

    dual = _dual_alexander(n, caras)
    minimales = _minimales_no_caras(n, caras)
    facetas = _facetas(n, dual)
    pares, biyeccion_ok = _biyeccion_complemento(n, minimales, facetas)

    chi_k = _euler_reducida(n, caras)
    chi_dual = _euler_reducida(n, dual)
    signo = (-1) ** (n - 1)
    producto = signo * chi_dual
    euler = {
        "reducida_K": chi_k,
        "reducida_dual": chi_dual,
        "signo": signo,
        "producto": producto,
        "diferencia": chi_k - producto,
        "se_cumple": chi_k == producto,
    }

    if uniforme:
        antes = _barras_desde_caras(n, caras)
        despues = _barras_desde_caras(n, caras | {N})
        perdidas, ganadas = _diferencia(antes, despues)
        emparejamiento = _emparejamiento(perdidas, ganadas)
        coste = emparejamiento["coste_total"]
        se_repara = (
            minimales == [N]
            and perdidas == [("esencial", n - 2, n - 1, -1)]
            and ganadas == [("finita", n - 2, n - 1, n)]
            and _dof(antes) == 1
            and _dof(despues) == 0
            and emparejamiento["completo"]
            and coste == 1
        )
        reparacion = {
            "aplica": True,
            "minimal_unico": N,
            "barras_perdidas": [_barra_desde_clave(c) for c in perdidas],
            "barras_ganadas": [_barra_desde_clave(c) for c in ganadas],
            "emparejamiento": emparejamiento,
            "dof_antes": _dof(antes),
            "dof_despues": _dof(despues),
            "distancia_cuello_botella": None,
            "motivo_distancia": (
                "una barra esencial no se empareja con una finita: la "
                "distancia de cuello de botella seria infinita"
            ),
            "se_cumple": se_repara,
        }
    else:
        reparacion = {
            "aplica": False,
            "motivo": (
                "el testigo no es uniforme: hay %d caras minimales no "
                "faciales; se registra como contraejemplo"
                % len(minimales)
            ),
            "minimales": minimales,
        }

    return {
        "clave": instancia.clave,
        "vertices": n,
        "propio": True,
        "uniforme": uniforme,
        "complejo": complejo,
        "dual": {
            "caras": len(dual),
            "f_vector": _f_vector(n, dual),
            "dimension": _dimension(n, dual),
            "betti_reducida": _betti_reducida(n, dual),
            "minimales_no_caras": minimales,
            "facetas": facetas,
            "biyeccion": pares,
            "biyeccion_ok": biyeccion_ok,
        },
        "euler": euler,
        "reparacion": reparacion,
    }


def _dos_triangulos():
    """``dDelta^2 * dDelta^2 = S^3``: union de dos ciclos C3 frustrados."""
    return Hipergrafo(
        clave="dos_triangulos",
        vertices=6,
        aristas=((0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)),
        descripcion="union disjunta de dos ciclos C3 frustrados",
    )


def _testigos():
    testigos = dict(familia())
    testigos["hipergrafo_ternario"] = hipergrafo_ternario()
    testigos["dos_triangulos"] = _dos_triangulos()
    return testigos


# ---------------------------------------------------------------------------
# Leyes H_UNI_17 - H_UNI_20
# ---------------------------------------------------------------------------

def ley_dualidad_homologica():
    """H_UNI_17: ``H~_i(K*) = H~_{n-3-i}(K)`` para complejos propios."""
    testigos = {}
    for clave, instancia in _testigos().items():
        analisis = analizar_testigo(instancia)
        if not analisis["propio"]:
            testigos[clave] = {
                "aplica": False,
                "motivo": "el complejo es el simplex completo",
                "se_cumple": True,
            }
            continue
        n = analisis["vertices"]
        beta_k = analisis["complejo"]["betti_reducida"]
        beta_dual = analisis["dual"]["betti_reducida"]
        correspondencia = []
        se_cumple = True
        for grado_dual in range(-1, n):
            grado_k = n - 3 - grado_dual
            if -1 <= grado_k <= n - 1:
                esperado = beta_k[grado_k + 1]
            else:
                esperado = 0
            observado = beta_dual[grado_dual + 1]
            correspondencia.append({
                "grado_dual": grado_dual,
                "grado_K": grado_k,
                "observado": observado,
                "esperado": esperado,
            })
            if observado != esperado:
                se_cumple = False
        testigos[clave] = {
            "aplica": True,
            "n": n,
            "beta_K": beta_k,
            "beta_dual": beta_dual,
            "correspondencia": correspondencia,
            "se_cumple": se_cumple,
        }
    return {
        "nombre": "H_UNI_17",
        "ley": (
            "Para todo complejo propio K (vacio en K, N no en K), el dual de "
            "Alexander K* = {S : N\\S no en K} cumple "
            "H~_i(K*) = H~_{n-3-i}(K) para todo grado i.  La cara vacia "
            "cuenta como espacio vacio: H~_{-1}({vacio}) = 1."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def ley_complemento_facetas():
    """H_UNI_18: caras minimales no faciales <-> facetas del dual."""
    testigos = {}
    for clave, instancia in _testigos().items():
        analisis = analizar_testigo(instancia)
        if not analisis["propio"]:
            testigos[clave] = {
                "aplica": False,
                "motivo": "el complejo es el simplex completo",
                "se_cumple": True,
            }
            continue
        dual = analisis["dual"]
        testigos[clave] = {
            "aplica": True,
            "minimales_no_caras": dual["minimales_no_caras"],
            "facetas": dual["facetas"],
            "biyeccion": dual["biyeccion"],
            "se_cumple": (
                dual["biyeccion_ok"]
                and len(dual["minimales_no_caras"])
                == len(dual["facetas"])
            ),
        }
    return {
        "nombre": "H_UNI_18",
        "ley": (
            "El complemento N\\S biyecta las caras minimales no faciales de K "
            "con las facetas (caras maximales) de K*.  Para los testigos "
            "uniformes hay una sola cara minimal no facial, N, y el dual tiene "
            "la faceta vacia."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def ley_euler_dual():
    """H_UNI_19: ``chi~(K) = (-1)^(n-1) chi~(K*)``."""
    testigos = {}
    for clave, instancia in _testigos().items():
        analisis = analizar_testigo(instancia)
        if not analisis["propio"]:
            testigos[clave] = {
                "aplica": False,
                "motivo": "el complejo es el simplex completo",
                "se_cumple": True,
            }
            continue
        euler = analisis["euler"]
        testigos[clave] = {
            "aplica": True,
            "reducida_K": euler["reducida_K"],
            "reducida_dual": euler["reducida_dual"],
            "signo": euler["signo"],
            "producto": euler["producto"],
            "se_cumple": euler["se_cumple"],
        }
    return {
        "nombre": "H_UNI_19",
        "ley": (
            "La caracteristica de Euler reducida se conserva con el signo de "
            "la dualidad: chi~(K) = (-1)^(n-1) chi~(K*), equivalentemente "
            "chi~(K) - (-1)^(n-1) chi~(K*) = 0.  Con chi~ = -1 + sum_i "
            "(-1)^i f_i la identidad incluye K = {vacio}."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def ley_reparacion_uniforme():
    """H_UNI_20 (restringida): reparar el unico fallo mata la obstruccion."""
    testigos = {}
    for clave, instancia in _testigos().items():
        analisis = analizar_testigo(instancia)
        if not analisis["propio"]:
            testigos[clave] = {
                "aplica": False,
                "motivo": "el complejo es el simplex completo",
                "se_cumple": True,
            }
            continue
        if not analisis["uniforme"]:
            testigos[clave] = {
                "aplica": False,
                "motivo": (
                    "el testigo no es uniforme; su reparacion se registra en "
                    "contraejemplo_dos_triangulos"
                ),
                "se_cumple": True,
            }
            continue
        reparacion = analisis["reparacion"]
        testigos[clave] = {
            "aplica": True,
            "minimal_unico": reparacion["minimal_unico"],
            "barras_perdidas": reparacion["barras_perdidas"],
            "barras_ganadas": reparacion["barras_ganadas"],
            "emparejamiento": reparacion["emparejamiento"],
            "dof_antes": reparacion["dof_antes"],
            "dof_despues": reparacion["dof_despues"],
            "distancia_cuello_botella": None,
            "motivo_distancia": reparacion["motivo_distancia"],
            "se_cumple": reparacion["se_cumple"],
        }
    return {
        "nombre": "H_UNI_20",
        "ley": (
            "En un testigo uniforme (solo falla N), anadir la unica cara "
            "minimal no facial N mata la barra esencial positiva de grado "
            "n-2 nacida en n-1 y crea una barra finita (n-2, n-1, n).  El "
            "grado de libertad topologico baja exactamente de 1 a 0.  El "
            "emparejamiento esencial->finita tiene coste 1; la distancia de "
            "cuello de botella no es finita.  La ley NO es universal: fuera "
            "de la hipotesis uniforme puede aumentar el dof."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def contraejemplo_dos_triangulos():
    """Reparar una cara minimal no facial de ``dDelta^2 * dDelta^2``."""
    instancia = _dos_triangulos()
    n, caras = _caras_de_instancia(instancia)
    antes = _barras_desde_caras(n, caras)
    minimales = _minimales_no_caras(n, caras)
    reparaciones = []
    for M in minimales:
        despues = _barras_desde_caras(n, caras | {M})
        perdidas, ganadas = _diferencia(antes, despues)
        reparaciones.append({
            "anadida": M,
            "barras_perdidas": [_barra_desde_clave(c) for c in perdidas],
            "barras_ganadas": [_barra_desde_clave(c) for c in ganadas],
            "dof_antes": _dof(antes),
            "dof_despues": _dof(despues),
            "reduce_dof": _dof(despues) == _dof(antes) - 1,
        })
    se_cumple = (
        len(minimales) == 2
        and _dof(antes) == 1
        and all(
            r["dof_antes"] == 1
            and r["dof_despues"] == 2
            and not r["reduce_dof"]
            and r["barras_perdidas"] == []
            and r["barras_ganadas"] == [{
                "tipo": "esencial",
                "grado": 2,
                "nacimiento": 3,
                "muerte": None,
            }]
            for r in reparaciones
        )
    )
    return {
        "clave": "dos_triangulos",
        "vertices": n,
        "minimales_no_caras": minimales,
        "dof_inicial": _dof(antes),
        "reparaciones": reparaciones,
        "se_cumple": se_cumple,
        "lectura": (
            "En K = dDelta^2 * dDelta^2 hay dos caras minimales no faciales. "
            "Reparar una sola crea una barra esencial positiva de grado 2 y "
            "aumenta el dof de 1 a 2: no mata la clase de grado 3.  Por eso "
            "H_UNI_20 se restringe a los testigos uniformes."
        ),
    }


def construir_dualidad():
    """Bloque ``dualidad_alexander`` del recibo, determinista."""
    testigos = {
        clave: analizar_testigo(instancia)
        for clave, instancia in _testigos().items()
    }
    leyes = {
        "H_UNI_17": ley_dualidad_homologica(),
        "H_UNI_18": ley_complemento_facetas(),
        "H_UNI_19": ley_euler_dual(),
        "H_UNI_20": ley_reparacion_uniforme(),
    }
    nombres = ("H_UNI_17", "H_UNI_18", "H_UNI_19", "H_UNI_20")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)
    contraejemplo = contraejemplo_dos_triangulos()
    return {
        "testigos": testigos,
        "leyes": leyes,
        "contraejemplo_dos_triangulos": contraejemplo,
        "todas": leyes["todas"] and contraejemplo["se_cumple"],
        "lectura": (
            "El complejo dual de Alexander convierte la obstruccion en su "
            "imagen complementaria: la homologia se refleja en grado "
            "n-3-i, las caras minimales no faciales se vuelven facetas y la "
            "Euler reducida se conserva con signo.  En el caso uniforme, "
            "reparar el unico fallo mata la barra esencial y la convierte en "
            "una barra finita de coste 1; fuera de ese caso la reparacion "
            "puede aumentar el grado de libertad, como muestra el contraejemplo."
        ),
    }
