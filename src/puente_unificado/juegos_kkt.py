"""Lente 4: juegos cooperativos, nucleo y certificado KKT exacto.

La misma red produce un juego de mayoria ponderada: los jugadores son los
modulos y una coalicion gana si su capacidad agregada alcanza la cuota.

* Ciclo impar ``(2,2,1; 3)``: todo par gana, ningun individual.  El nucleo
  es **vacio**: sumando las tres desigualdades de los pares se obtiene
  ``2 >= 3``.  El least core vale ``eps* = 1/3`` y su unico punto es
  ``(1/3,1/3,1/3)``.
* Ciclo par ``(3,1,1,1; 4)``: el nucleo es el punto ``(1,0,0,0)``.
* Arbol ``(1,1,1; 2)``: nucleo no vacio ``(1/3,1/3,1/3)``.

Se calculan exactamente Shapley (promedio sobre permutaciones), Banzhaf
(derivadas discretas), la transformada de Mobius, el nucleolo por
minimizacion lexicografica y los multiplicadores KKT del least core.  Todo
con ``Fraction`` y sin ``float``.
"""

from fractions import Fraction
from itertools import combinations, permutations

from .exacto import (
    fr,
    lp_max,
    lp_min,
    lp_min_vertices,
    resolver_entero,
    resolver_fracciones,
)


# ---------------------------------------------------------------------------
# Valores del juego
# ---------------------------------------------------------------------------

def tabla_valores(juego):
    """``{mascara: v(S)}`` para todas las coaliciones.

    Si el juego trae una ``tabla`` explicita se usa tal cual; en caso
    contrario se induce desde ``pesos`` y ``cuota`` (juego de capacidad).
    """
    n = juego["jugadores"]
    if "tabla" in juego:
        tabla = {int(S): int(juego["tabla"][S]) for S in range(1 << n)}
        return tabla
    pesos = juego["pesos"]
    cuota = juego["cuota"]
    tabla = {}
    for S in range(1 << n):
        total = sum(pesos[i] for i in range(n) if (S >> i) & 1)
        tabla[S] = 1 if total >= cuota else 0
    return tabla


def valor_de(tabla, S):
    return tabla[S]


def coaliciones_propias(n):
    """Coaliciones no vacias y propias (excluye 0 y N)."""
    return [S for S in range(1, (1 << n) - 1)]


def shapley(juego):
    """Valor de Shapley exacto, promedio sobre las ``n!`` permutaciones."""
    n = juego["jugadores"]
    tabla = tabla_valores(juego)
    phi = [Fraction(0) for _ in range(n)]
    perms = list(permutations(range(n)))
    for orden in perms:
        S = 0
        for i in orden:
            previo = S
            S |= 1 << i
            phi[i] += Fraction(tabla[S] - tabla[previo], len(perms))
    return phi


def banzhaf(juego):
    """Indice de Banzhaf: cuentas brutas y normalizadas."""
    n = juego["jugadores"]
    tabla = tabla_valores(juego)
    crudas = []
    for i in range(n):
        cuenta = 0
        for S in range(1 << n):
            if (S >> i) & 1:
                continue
            cuenta += tabla[S | (1 << i)] - tabla[S]
        crudas.append(cuenta)
    denominador = 1 << (n - 1)
    normalizadas = [Fraction(c, denominador) for c in crudas]
    return {
        "crudas": crudas,
        "normalizadas": normalizadas,
        "suma_normalizada": sum(normalizadas, Fraction(0)),
        "denominador": denominador,
    }


def mobius(juego):
    """Transformada de Mobius ``m(S) = sum_{T subset S} (-1)^{|S|-|T|} v(T)``.

    Los coeficientes ``m(S)`` son los **dividendos de Harsanyi**: el juego se
    reconstruye como ``v(S) = sum_{T subset S} m(T)``.  El mayor ``|S|`` con
    ``m(S) != 0`` mide el **orden de interaccion** de la obstruccion: cuantas
    piezas deben cooperar para que el defecto aparezca.
    """
    n = juego["jugadores"]
    tabla = tabla_valores(juego)
    m = {}
    for S in range(1 << n):
        total = 0
        T = S
        while True:
            signo = -1 if ((bin(S).count("1") - bin(T).count("1")) % 2) else 1
            total += signo * tabla[T]
            if T == 0:
                break
            T = (T - 1) & S
        m[S] = total
    return m


def dividendos_harsanyi(juego):
    """Dividendos de Harsanyi y orden de interaccion del juego."""
    m = mobius(juego)
    soporte = {S: v for S, v in m.items() if v != 0}
    orden = max((bin(S).count("1") for S in soporte), default=0)
    por_orden = {}
    for S, v in sorted(soporte.items()):
        k = bin(S).count("1")
        por_orden.setdefault(k, []).append({"coalicion": S, "dividendo": v})
    return {
        "dividendos": m,
        "soporte": soporte,
        "orden_interaccion": orden,
        "por_orden": por_orden,
        "suma_dividendos": sum(m.values()),
    }


def orden_interaccion(juego):
    """Mayor cardinal con dividendo de Harsanyi no nulo (0 si es aditivo)."""
    return dividendos_harsanyi(juego)["orden_interaccion"]


# ---------------------------------------------------------------------------
# Juego de consistencia: el detector de Mobius de la obstruccion global
# ---------------------------------------------------------------------------

def juego_consistencia(instancia, descripcion=None):
    """Juego donde ``v(S) = 1`` si el subsistema inducido por ``S`` cierra.

    Los jugadores son los modulos (vertices).  La coalicion ``S`` activa las
    restricciones contenidas en ``S``; vale ``1`` si ese subsistema tiene
    solucion entera y ``0`` si no.  Para el ciclo frustrado ``C_3`` y para el
    hipergrafo ternario, **todo subconjunto propio** cierra y solo el total
    falla: el dividendo de Harsanyi vive entonces en el grado maximo.  Para
    ``C_4`` y el arbol todo cierra: el juego es constante y su orden es 0.
    """
    n = instancia.vertices
    A = instancia.matriz_paridad()
    b = instancia.vector_b()
    tabla = {}
    for S in range(1 << n):
        indices = instancia.aristas_en(S)
        if not indices:
            tabla[S] = 1
            continue
        filas = [A[e] for e in indices]
        rhs = [b[e] for e in indices]
        tabla[S] = 1 if resolver_entero(filas, rhs) is not None else 0
    return {
        "jugadores": n,
        "tabla": tabla,
        "pesos": None,
        "cuota": None,
        "descripcion": descripcion or (
            "Juego de consistencia: v(S)=1 si el subsistema inducido por S "
            "admite solucion entera.  Mide el orden de la obstruccion global."
        ),
    }


# ---------------------------------------------------------------------------
# Nucleo y least core por programacion lineal exacta
# ---------------------------------------------------------------------------

def _ind(S, n):
    return [1 if (S >> i) & 1 else 0 for i in range(n)]


def _restricciones_core(tabla, n):
    A = []
    b = []
    for S in range(1, (1 << n) - 1):
        A.append([-v for v in _ind(S, n)])
        b.append(-tabla[S])
    A.append([1] * n)
    b.append(tabla[(1 << n) - 1])
    A.append([-1] * n)
    b.append(-tabla[(1 << n) - 1])
    return A, b


def nucleo(juego):
    """``(vacio, punto)``; el punto se obtiene por enumeracion de vertices."""
    n = juego["jugadores"]
    tabla = tabla_valores(juego)
    A, b = _restricciones_core(tabla, n)
    _, punto = lp_min([0] * n, A, b)
    return {
        "vacio": punto is None,
        "punto": punto,
        "restricciones": len(A),
    }


_CACHE_LEAST_CORE = {}


def _clave_juego(juego):
    if "tabla" in juego:
        tabla = tabla_valores(juego)
        return (juego["jugadores"], "tabla",
                tuple(tabla[S] for S in range(1 << juego["jugadores"])))
    return (juego["jugadores"], tuple(juego["pesos"]), juego["cuota"])


def least_core(juego):
    """Minimiza ``eps`` con ``v(S) - x(S) <= eps`` y ``sum x = v(N)``.

    Se resuelve con simplex exacto (mucho mas rapido que enumerar vertices).
    Para las instancias canonicas el optimo es unico, de modo que el punto
    devuelto es el unico punto del least core.
    """
    clave = _clave_juego(juego)
    if clave in _CACHE_LEAST_CORE:
        return _CACHE_LEAST_CORE[clave]
    n = juego["jugadores"]
    tabla = tabla_valores(juego)
    c = [0] * n + [1]
    A = []
    b = []
    for S in range(1, (1 << n) - 1):
        A.append([-v for v in _ind(S, n)] + [-1])
        b.append(-tabla[S])
    A.append([1] * n + [0])
    b.append(tabla[(1 << n) - 1])
    A.append([-1] * n + [0])
    b.append(-tabla[(1 << n) - 1])
    eps, x = lp_min(c, A, b)
    if x is None:
        resultado = {"eps": None, "x": None}
    else:
        resultado = {
            "eps": eps,
            "x": x[:n],
            "x_con_eps": x,
            "activas": [
                S for S in range(1, (1 << n) - 1)
                if tabla[S] - sum(x[i] for i in range(n) if (S >> i) & 1)
                == eps
            ],
        }
    _CACHE_LEAST_CORE[clave] = resultado
    return resultado


def _excesos(tabla, n, x):
    return {
        S: Fraction(tabla[S]) - sum(fr(x[i]) for i in range(n) if (S >> i) & 1)
        for S in range(1, (1 << n) - 1)
    }


def nucleolo(juego):
    """Nucleolo por minimizacion lexicografica de los excesos.

    Etapa a etapa se **maximiza** el minimo exceso de las coaliciones aun
    libres, fijando como igualdades las que quedaron tensas.  Se resuelve
    con simplex exacto (variables libres incluidas) y regla de Bland.
    """
    n = juego["jugadores"]
    tabla = tabla_valores(juego)
    coaliciones = coaliciones_propias(n)
    fijas = {}
    historial = []
    for _ in range(len(coaliciones) + 1):
        libres = [S for S in coaliciones if S not in fijas]
        if not libres:
            break
        A = []
        b = []
        A.append([1] * n + [0])
        b.append(tabla[(1 << n) - 1])
        A.append([-1] * n + [0])
        b.append(-tabla[(1 << n) - 1])
        # exceso e(S) = v(S) - x(S) <= t  ->  -x(S) - t <= -v(S)
        for S in libres:
            A.append([-1 if (S >> i) & 1 else 0 for i in range(n)] + [-1])
            b.append(-tabla[S])
        # exceso fijado: e(S) = val  ->  x(S) = v(S) - val
        for S, val in fijas.items():
            ind = [1 if (S >> i) & 1 else 0 for i in range(n)]
            A.append(ind + [0])
            b.append(tabla[S] - val)
            A.append([-v for v in ind] + [0])
            b.append(-(tabla[S] - val))
        t, x = lp_min([0] * n + [1], A, b)
        if x is None:
            break
        t_estrella = t
        x = x[:n]
        nuevas = [
            S for S in libres
            if Fraction(tabla[S]) - sum(x[i] for i in range(n)
                                        if (S >> i) & 1) == t_estrella
        ]
        historial.append({
            "t": t_estrella,
            "x": x,
            "nuevas": nuevas,
        })
        if not nuevas:
            break
        for S in nuevas:
            fijas[S] = t_estrella
        if len(fijas) == len(coaliciones):
            break
    if not historial:
        return {"x": None, "excesos_ordenados": None, "historial": []}
    x_final = historial[-1]["x"]
    excesos = _excesos(tabla, n, x_final)
    ordenados = sorted(excesos.values())
    return {
        "x": x_final,
        "excesos_ordenados": ordenados,
        "historial": historial,
        "es_least_core": (
            max(ordenados) == least_core(juego)["eps"]
            if ordenados else False
        ),
    }


# ---------------------------------------------------------------------------
# KKT del least core
# ---------------------------------------------------------------------------

def _multiplicadores(activas, n, tabla, x, eps):
    """Busca ``mu >= 0`` y ``lambda`` con ``lambda = sum_{S ni i} mu_S``.

    En un punto extremo basta un soporte de tamano ``<= n``; se enumeran
    subconjuntos de coaliciones activas y se resuelve el sistema exacto.
    """
    if not activas:
        return None
    for tam in range(1, min(n, len(activas)) + 1):
        for sub in combinations(activas, tam):
            # incidencias: A[i][k] = 1 si i pertenece a sub[k]
            filas = []
            rhs = []
            for i in range(n):
                fila = [1] + [(-1 if (S >> i) & 1 else 0) for S in sub]
                filas.append(fila)
                rhs.append(0)
            filas.append([0] + [1] * tam)
            rhs.append(1)
            sol, info = resolver_fracciones(filas, rhs)
            if sol is None:
                continue
            lam = sol[0]
            mus = sol[1:]
            if all(m >= 0 for m in mus):
                return {
                    "lambda": lam,
                    "mu": {S: mus[k] for k, S in enumerate(sub)},
                    "soporte": list(sub),
                    "subconjunto": list(sub),
                }
    return None


def kkt_least_core(juego):
    base = least_core(juego)
    n = juego["jugadores"]
    tabla = tabla_valores(juego)
    if base["x"] is None:
        return {"factible": False, "razon": "least core vacio"}
    x = base["x"]
    eps = base["eps"]
    activas = base["activas"]
    excesos = _excesos(tabla, n, x)
    primal_factible = all(e <= eps for e in excesos.values())
    mult = _multiplicadores(activas, n, tabla, x, eps)
    if mult is None:
        return {
            "factible": True,
            "primal_factible": primal_factible,
            "eps": eps,
            "x": x,
            "activas": activas,
            "certificado_dual": False,
            "razon": "el punto primal es optimo; no se hallo soporte dual "
                     "no negativo con el limite de soporte n",
        }
    lam = mult["lambda"]
    mu = mult["mu"]
    estacionariedad = all(
        lam == sum(mu.get(S, Fraction(0)) for S in activas if (S >> i) & 1)
        for i in range(n)
    )
    complementariedad = all(
        mu.get(S, Fraction(0)) * (excesos[S] - eps) == 0 for S in activas
    )
    return {
        "factible": True,
        "primal_factible": primal_factible,
        "eps": eps,
        "x": x,
        "activas": activas,
        "certificado_dual": True,
        "lambda": lam,
        "mu": mu,
        "soporte": mult["soporte"],
        "estacionariedad": estacionariedad,
        "dual_factible": all(m >= 0 for m in mu.values()),
        "complementariedad": complementariedad,
        "suma_mu": sum(mu.values(), Fraction(0)),
        "razon": "multiplicadores exactos que certifican la optimalidad KKT.",
    }


def dualidad_least_core(juego):
    """Identidad primal-dual exacta del least core (Bondareva-KKT).

    El LP ``min eps`` con ``x(S) + eps >= v(S)`` y ``x(N) = v(N)`` tiene
    dual

        ``eps* = sum_S mu_S v(S) - lambda v(N)``,

    con ``mu >= 0``, ``sum_S mu_S = 1`` y ``lambda = sum_{S ni i} mu_S``.
    La holgura complementaria hace que la media dual de los excesos coincida
    con el exceso maximo: no hay brecha de dualidad.  Ademas, por dualidad
    fuerte, ``nucleo vacio <=> eps* > 0`` (criterio de Bondareva-Shapley).
    """
    n = juego["jugadores"]
    N = (1 << n) - 1
    tabla = tabla_valores(juego)
    base = least_core(juego)
    kkt = kkt_least_core(juego)
    core = nucleo(juego)
    if base["eps"] is None or not kkt.get("certificado_dual"):
        return {
            "disponible": False,
            "razon": "no hay certificado dual exacto para este juego",
            "eps_primal": base["eps"],
            "core_vacio": core["vacio"],
        }
    eps = base["eps"]
    x = base["x"]
    mu = kkt["mu"]
    lam = kkt["lambda"]
    excesos = _excesos(tabla, n, x)
    eps_dual = (
        sum(mu[S] * tabla[S] for S in mu) - lam * tabla[N]
    )
    suma_mu = sum(mu.values(), Fraction(0))
    holgura_media = sum(
        mu.get(S, Fraction(0)) * excesos[S] for S in excesos
    )
    holgura_maxima = max(excesos.values())
    return {
        "disponible": True,
        "eps_primal": eps,
        "eps_dual": eps_dual,
        "identidad_dual": eps_dual == eps,
        "suma_mu": suma_mu,
        "lambda": lam,
        "mu": mu,
        "holgura_maxima": holgura_maxima,
        "holgura_media_dual": holgura_media,
        "holgura_media_igual_maxima": holgura_media == holgura_maxima,
        "complementariedad": all(
            mu.get(S, Fraction(0)) * (excesos[S] - eps) == 0 for S in mu
        ),
        "estacionariedad": all(
            lam == sum(mu.get(S, Fraction(0))
                       for S in mu if (S >> i) & 1)
            for i in range(n)
        ),
        "core_vacio": core["vacio"],
        "eps_no_positivo_ssi_core": (not core["vacio"]) == (eps <= 0),
        "bondareva_balanceado": eps <= 0,
        "lectura": (
            "El precio dual del desequilibrio es eps* = %s; los pesos mu "
            "reparten la holgura entre las coaliciones activas." % (eps,)
        ),
    }


# ---------------------------------------------------------------------------
# Analisis de la lente
# ---------------------------------------------------------------------------

def analizar(instancia, juego):
    n = juego["jugadores"]
    tabla = tabla_valores(juego)
    phi = shapley(juego)
    bz = banzhaf(juego)
    mo = mobius(juego)
    core = nucleo(juego)
    lc = least_core(juego)
    nuc = nucleolo(juego)
    kkt = kkt_least_core(juego)
    return {
        "juego": {
            "jugadores": n,
            "pesos": juego["pesos"],
            "cuota": juego["cuota"],
            "descripcion": juego["descripcion"],
            "tabla": {str(S): tabla[S] for S in sorted(tabla)},
        },
        "shapley": phi,
        "banzhaf": bz,
        "mobius": mo,
        "nucleo": core,
        "least_core": lc,
        "nucleolo": {
            "x": nuc["x"],
            "excesos_ordenados": nuc["excesos_ordenados"],
            "historial": nuc["historial"],
            "es_least_core": nuc["es_least_core"],
        },
        "kkt": kkt,
        "proyeccion_shapley": proyeccion_shapley(juego),
        "core_vacio": core["vacio"],
        "eps_least_core": lc["eps"],
        "obstruccion": bool(core["vacio"] or (lc["eps"] is not None and lc["eps"] > 0)),
        "lectura": (
            "Nucleo vacio y least core con eps = %s: la coalicion de pares "
            "no se puede repartir de forma estable." % (lc["eps"],)
            if core["vacio"]
            else "Nucleo no vacio: el reparto estable existe y eps = 0."
        ),
    }


# ---------------------------------------------------------------------------
# Proyeccion exacta sobre el least core (QP con conjuntos activos)
# ---------------------------------------------------------------------------

def _distancia2(p, x):
    return sum((fr(a) - fr(b)) ** 2 for a, b in zip(p, x))


def _resolver_kkt(p, restricciones, igualdades):
    """Resuelve un QP de igualdad: ``min ||x-p||^2`` con ``C x = d``.

    ``restricciones`` son ``(A, b)`` de las desigualdades activas y
    ``igualdades`` son ``(Ae, be)``.  Devuelve ``(x, mu, nu)`` o ``None``.
    Las ecuaciones KKT son::

        2 (x - p) + A^T mu + Ae^T nu = 0
        A x = b
        Ae x = be
    """
    n = len(p)
    A, b = restricciones
    Ae, be = igualdades
    k = len(A)
    r = len(Ae)
    filas = []
    rhs = []
    for j in range(n):
        fila = [Fraction(0)] * n
        fila[j] = Fraction(2)
        for i in range(k):
            fila.append(Fraction(A[i][j]))
        for i in range(r):
            fila.append(Fraction(Ae[i][j]))
        filas.append(fila)
        rhs.append(2 * fr(p[j]))
    for i in range(k):
        fila = [Fraction(v) for v in A[i]] + [Fraction(0)] * (k + r)
        filas.append(fila)
        rhs.append(fr(b[i]))
    for i in range(r):
        fila = [Fraction(v) for v in Ae[i]] + [Fraction(0)] * (k + r)
        filas.append(fila)
        rhs.append(fr(be[i]))
    sol, info = resolver_fracciones(filas, rhs)
    if sol is None:
        return None
    return sol[:n], sol[n:n + k], sol[n + k:]


def proyectar(p, A_ub, b_ub, A_eq, b_eq):
    """Proyeccion euclidiana exacta sobre un poliedro ``A_ub x <= b_ub``.

    Enumera los conjuntos activos y, para cada uno, resuelve las condiciones
    KKT.  Se queda con el candidato factible de menor distancia cuyo
    multiplicador sea no negativo (o el punto mismo si ya es factible).
    """
    n = len(p)
    m = len(A_ub)
    if (all(sum(fr(A_ub[i][j]) * fr(p[j]) for j in range(n)) <= fr(b_ub[i])
            for i in range(m))
            and all(sum(fr(A_eq[i][j]) * fr(p[j]) for j in range(n)) == fr(b_eq[i])
                    for i in range(len(A_eq)))):
        return {
            "x": [fr(v) for v in p],
            "distancia2": Fraction(0),
            "activas": [],
            "mu": {},
            "dentro": True,
        }
    mejor = None
    for k in range(0, min(n, m) + 1):
        for F in combinations(range(m), k):
            activas = [A_ub[i] for i in F]
            valores = [b_ub[i] for i in F]
            res = _resolver_kkt(p, (activas, valores), (A_eq, b_eq))
            if res is None:
                continue
            x, mu, _ = res
            if any(v < 0 for v in mu):
                continue
            factible = True
            for i in range(m):
                if sum(fr(A_ub[i][j]) * x[j] for j in range(n)) > fr(b_ub[i]):
                    factible = False
                    break
            if not factible:
                continue
            d2 = _distancia2(p, x)
            if mejor is None or d2 < mejor["distancia2"]:
                mejor = {
                    "x": x,
                    "distancia2": d2,
                    "activas": list(F),
                    "mu": {F[t]: mu[t] for t in range(len(F))},
                    "dentro": False,
                }
    if mejor is None:
        return {"x": None, "distancia2": None, "activas": None,
                "mu": None, "dentro": False}
    return mejor


def proyeccion_shapley(juego):
    """Proyecta el valor de Shapley sobre el least core.

    Con el least core escrito como ``v(S) - x(S) <= eps`` y ``sum x = v(N)``,
    la proyeccion se calcula de forma exacta.  Para ``C_3`` el propio
    Shapley ``(1/3,1/3,1/3)`` ya es el punto del least core, de modo que la
    distancia es ``0`` y no hay restricciones activas: la obstruccion
    aparece como ``eps = 1/3 > 0``, no como una violacion de Shapley.
    """
    n = juego["jugadores"]
    tabla = tabla_valores(juego)
    base = least_core(juego)
    eps = base["eps"]
    A = []
    b = []
    for S in range(1, (1 << n) - 1):
        A.append([-1 if (S >> i) & 1 else 0 for i in range(n)])
        b.append(eps - Fraction(tabla[S]))
    A_eq = [[1] * n]
    b_eq = [Fraction(tabla[(1 << n) - 1])]
    p = shapley(juego)
    # Si el least core es un unico punto, la proyeccion es ese punto:
    # evitamos enumerar todos los conjuntos activos (coste factorial).
    dentro = (
        all(sum(fr(A[i][j]) * fr(p[j]) for j in range(n)) <= fr(b[i])
            for i in range(len(A)))
        and sum(p) == b_eq[0]
    )
    if not dentro:
        A_cota = list(A) + [list(A_eq[0]), [-v for v in A_eq[0]]]
        b_cota = list(b) + [b_eq[0], -b_eq[0]]
        cotas = []
        for j in range(n):
            e = [0] * n
            e[j] = 1
            bajo, _ = lp_min(e, A_cota, b_cota)
            alto, _ = lp_max(e, A_cota, b_cota)
            cotas.append((bajo, alto))
        if all(bajo is not None and bajo == alto for bajo, alto in cotas):
            unico = [bajo for bajo, _ in cotas]
            d2 = _distancia2(p, unico)
            return {
                "shapley": p,
                "least_core_eps": eps,
                "punto": unico,
                "distancia2": d2,
                "distancia": _raiz_exacta(d2),
                "activas": [],
                "dentro": False,
                "lectura": "El least core es un unico punto; Shapley se "
                           "proyecta sobre el.",
            }
    res = proyectar(p, A, b, A_eq, b_eq)
    return {
        "shapley": p,
        "least_core_eps": eps,
        "punto": res["x"],
        "distancia2": res["distancia2"],
        "distancia": None if res["distancia2"] is None else _raiz_exacta(res["distancia2"]),
        "activas": res["activas"],
        "dentro": res["dentro"],
        "lectura": (
            "Shapley ya pertenece al least core; la obstruccion es el "
            "exceso minimo eps > 0."
            if res["dentro"]
            else "Shapley se proyecta al least core con restricciones activas."
        ),
    }


def _raiz_exacta(fraccion):
    """Raiz cuadrada de una fraccion si es un cuadrado perfecto, si no None."""
    f = fr(fraccion)
    if f < 0:
        return None
    num = f.numerator
    den = f.denominator
    rn = _entero_raiz(num)
    rd = _entero_raiz(den)
    if rn is not None and rd is not None:
        return Fraction(rn, rd)
    return None


def _entero_raiz(x):
    if x < 0:
        return None
    r = 0
    while r * r < x:
        r += 1
    return r if r * r == x else None
