"""Lente 6: Bellman exacto y brecha de horizonte rodante.

Un agente comercia una unidad por paso con inventario ``0..C``.  La accion
``a in {-1,0,1}`` cambia el inventario y produce recompensa ``-a * p_t``
(comprar cuesta ``p_t``, vender ingresa ``p_t``).  Al final se paga un
costo de mantenimiento ``-h * I_T``.

El valor optimo satisface la ecuacion de Bellman

    V*_t(I) = max_{a} [ -a p_t + V*_{t+1}(I + a) ],   V*_{T+1}(I) = -h I.

Si el planificador solo ve una ventana ``W`` y ejecuta la primera accion,
su valor ``R_W`` puede quedar por debajo de ``V*``.  La brecha se descompone
en residuales no negativos a lo largo de la trayectoria ejecutada:

    delta_t = V*_t(I_{t-1}) - r_t - V*_{t+1}(I_t) >= 0,
    sum_t delta_t = V* - R_W.

* ``C_3`` frustrado (precios ``1,3,2``): ``V* = 2``; con ``W = 1`` el agente
  no compra nunca y ``R = 0``, luego la brecha es ``2`` y
  ``delta = (2,0,0)``.  Con ``W = 2`` la brecha desaparece.
* ``C_4`` consistente (precios ``4,3,2,1``): no hay operacion rentable y la
  brecha es ``0``.
* Arbol: sin ciclo, el horizonte efectivo es el total y la brecha es ``0``.

Todo es ``int`` y ``Fraction``; no hay ``float`` ni aleatoriedad.
"""

from fractions import Fraction


def _acciones_posibles(I, C):
    return [a for a in (-1, 0, 1) if 0 <= I + a <= C]


def valor_terminal(h, I):
    return -fr_int(h) * I


def fr_int(v):
    return Fraction(v, 1)


def _dp_ventana(precios, C, h, inicio, fin):
    """DP desde ``inicio`` hasta ``fin`` (exclusivo) con terminal ``-h I``.

    Devuelve la tabla ``V[t][I]`` para ``t = inicio..fin`` y la politica.
    """
    T = len(precios)
    V = [[None] * (C + 1) for _ in range(T + 2)]
    politica = [[None] * (C + 1) for _ in range(T + 2)]
    for I in range(C + 1):
        V[fin][I] = valor_terminal(h, I)
    for t in range(fin - 1, inicio - 1, -1):
        p = fr_int(precios[t])
        for I in range(C + 1):
            mejor = None
            mejor_a = None
            for a in _acciones_posibles(I, C):
                valor = -a * p + V[t + 1][I + a]
                if mejor is None or valor > mejor:
                    mejor = valor
                    mejor_a = a
            V[t][I] = mejor
            politica[t][I] = mejor_a
    return V, politica


def valor_optimo(precios, C, h):
    """``V*_1(0)``, politica y trayectoria optima completas."""
    T = len(precios)
    V, politica = _dp_ventana(precios, C, h, 0, T)
    I = 0
    trayectoria = [I]
    acciones = []
    for t in range(T):
        a = politica[t][I]
        acciones.append(a)
        I += a
        trayectoria.append(I)
    return {
        "valor": V[0][0],
        "trayectoria": trayectoria,
        "acciones": acciones,
        "tabla": V,
        "politica": politica,
        "terminal": V[T][trayectoria[-1]],
    }


def valor_rodante(precios, C, h, W):
    """Simula horizonte rodante de ventana ``W``.

    En cada paso ``t`` se replantea sobre ``[t, min(t+W, T))`` con valor
    terminal ``-h I`` y se ejecuta solo la primera accion.
    """
    T = len(precios)
    I = 0
    total = Fraction(0)
    trayectoria = [I]
    acciones = []
    for t in range(T):
        fin = min(t + W, T)
        _, politica = _dp_ventana(precios, C, h, t, fin)
        # Con W <= 0 no hay ventana futura: la accion miope es no operar.
        a = 0 if fin <= t else politica[t][I]
        acciones.append(a)
        total += -a * fr_int(precios[t])
        I += a
        trayectoria.append(I)
    terminal = valor_terminal(h, I)
    return {
        "valor": total + terminal,
        "operativo": total,
        "terminal": terminal,
        "trayectoria": trayectoria,
        "acciones": acciones,
        "W": W,
    }


def residuales(precios, C, h, trayectoria, acciones):
    """Residuales de Bellman ``delta_t`` a lo largo de una trayectoria dada."""
    T = len(precios)
    V, _ = _dp_ventana(precios, C, h, 0, T)
    deltas = []
    for t in range(T):
        I_antes = trayectoria[t]
        I_despues = trayectoria[t + 1]
        r = -acciones[t] * fr_int(precios[t])
        delta = V[t][I_antes] - r - V[t + 1][I_despues]
        deltas.append(delta)
    return {
        "deltas": deltas,
        "suma": sum(deltas, Fraction(0)),
        "todos_no_negativos": all(d >= 0 for d in deltas),
    }


def horizonte_efectivo(instancia):
    """``W`` para la simulacion rodante.

    Un arbol no tiene ciclo de retroalimentacion: el horizonte efectivo es
    el total y la brecha debe ser ``0``.  El ciclo frustrado usa ``W = 1``.
    """
    if len(instancia.aristas) < instancia.vertices:
        return len(instancia.precios)
    return 1


def ley_horizonte(precios, C, h):
    """Barrido exacto de ventanas ``W = 0..T``: ley de cierre del horizonte.

    Para cada ``W`` se simula el planificador rodante y se mide la brecha
    ``V* - R_W``.  Se devuelve el **primer** ``W`` que la anula (el horizonte
    efectivo), el soporte de residuales positivos y si la brecha es monotona
    no creciente.  La ley afirma que mirar mas lejos nunca empeora y que la
    brecha se concentra en los pasos donde el agente miope no reacciona.
    """
    T = len(precios)
    optimo = valor_optimo(precios, C, h)
    brechas = []
    for W in range(0, T + 1):
        rodante = valor_rodante(precios, C, h, W)
        brechas.append({
            "W": W,
            "V_rodante": rodante["valor"],
            "brecha": optimo["valor"] - rodante["valor"],
        })
    valores = [b["brecha"] for b in brechas]
    monotona = all(
        valores[k + 1] <= valores[k] for k in range(len(valores) - 1)
    )
    cierre = next((b["W"] for b in brechas if b["brecha"] == 0), None)
    return {
        "T": T,
        "V_optimo": optimo["valor"],
        "brechas_por_W": brechas,
        "cierre_horizonte": cierre,
        "brecha_monotona": monotona,
        "ley": (
            "La brecha es no creciente en W y se anula exactamente en "
            "W* = %s." % (cierre,)
            if cierre is not None
            else "Ningun horizonte W <= T cierra la brecha."
        ),
    }


def analizar(instancia, W=None, W_alternativa=2):
    precios = list(instancia.precios)
    C = int(instancia.capacidad)
    h = 1 if instancia.frustrada else 0
    optimo = valor_optimo(precios, C, h)
    if W is None:
        W = horizonte_efectivo(instancia)
    rodante = valor_rodante(precios, C, h, W)
    res = residuales(precios, C, h, rodante["trayectoria"], rodante["acciones"])
    brecha = optimo["valor"] - rodante["valor"]
    rodante_alt = valor_rodante(precios, C, h, W_alternativa)
    brecha_alt = optimo["valor"] - rodante_alt["valor"]
    ley = ley_horizonte(precios, C, h)
    return {
        "T": len(precios),
        "capacidad": C,
        "costo_mantenimiento": h,
        "precios": precios,
        "V_optimo": optimo["valor"],
        "trayectoria_optima": optimo["trayectoria"],
        "acciones_optimas": optimo["acciones"],
        "W": W,
        "V_rodante": rodante["valor"],
        "trayectoria_rodante": rodante["trayectoria"],
        "acciones_rodantes": rodante["acciones"],
        "brecha": brecha,
        "residuales": res["deltas"],
        "suma_residuales": res["suma"],
        "residuales_no_negativos": res["todos_no_negativos"],
        "coincide_brecha": res["suma"] == brecha,
        "W_alternativa": W_alternativa,
        "V_rodante_alternativa": rodante_alt["valor"],
        "brecha_alternativa": brecha_alt,
        "brecha_cerrada_con": (
            W if brecha == 0 else (W_alternativa if brecha_alt == 0 else None)
        ),
        "W_cierre": ley["cierre_horizonte"],
        "brecha_monotona": ley["brecha_monotona"],
        "soporte_residual": [
            t for t, d in enumerate(res["deltas"]) if d > 0
        ],
        "ley_horizonte": ley,
        "lectura": (
            "Brecha %s: el planificador miope no compra en el precio bajo "
            "y el residual se concentra en el primer paso." % (brecha,)
            if brecha > 0
            else "Brecha 0: el horizonte efectivo reproduce el optimo."
        ),
    }
