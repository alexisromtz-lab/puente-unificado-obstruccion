"""Auslander-Buchsbaum, dualidad de Terai, colapso de Whitehead y UCT.

Esta capa cierra el paso de la homologia combinatoria a la **profundidad**
del anillo de Stanley-Reisner, a la **colapsabilidad** de Whitehead y a la
relacion entre la homologia entera y la homologia modulo ``p``.  Trabaja
sobre un complejo simplicial finito ``K`` con ``n`` vertices y anade cuatro
leyes exactas:

1. **Auslander-Buchsbaum y dualidad de Terai-Eagon-Reiner** (``H_UNI_41``).
   Con ``S = k[x_1, ..., x_n]`` e ``I_K`` el ideal de Stanley-Reisner, la
   formula de Auslander-Buchsbaum para el anillo de Stanley-Reisner es

       depth(S / I_K) + pdim(S / I_K) = n.

   Se define la **deficiencia de Cohen-Macaulay**

       delta_CM = (d + 1) - depth(S / I_K),
       d = dim K,

   de modo que ``K`` es Cohen-Macaulay sobre ``k`` si y solo si
   ``delta_CM = 0``.  La **regularidad** del anillo y del ideal son

       reg_k(k[K]) = max { j - i : beta_{i,j}(S / I_K) != 0 },
       reg_k(I_K)  = reg_k(k[K]) + 1.

   La **dualidad de Terai** afirma

       pdim(S / I_K) = reg_k(I_{K*}),

   donde ``K* = { S : [n] \\ S no pertenece a K }`` es el dual de Alexander.
   La forma **Eagon-Reiner** que se certifica es la equivalencia exacta

       delta_CM(K) = 0  <=>  reg_k(I_{K*}) = n - d - 1,

   que es la lectura de Terai junto con Auslander-Buchsbaum: el lado derecho
   es el valor minimo posible de la regularidad del dual, alcanzado
   exactamente cuando el complejo es Cohen-Macaulay.  Se evalua sobre ``Q``,
   ``F_2`` y ``F_3``: ``RP^2`` es Cohen-Macaulay sobre ``Q`` y ``F_3``
   (``delta_CM = 0``) pero no sobre ``F_2`` (``delta_CM = 1``), mientras que
   el toro minimal no es Cohen-Macaulay sobre ningun cuerpo.

2. **Colapso de Whitehead frente a compresion de Forman-Morse**
   (``H_UNI_42``).  Un **colapso elemental** de Whitehead elimina un par
   ``tau subconjunto sigma`` con ``sigma`` faceta y ``tau`` cara de
   codimension uno contenida en una unica faceta.  El algoritmo es
   determinista: recorre las facetas por ``(tamano, mascara)`` y los
   vertices en orden creciente.  El **nucleo irreducible** ``K_core`` es el
   complejo que queda cuando no existe ningun par colapsable.  Se certifica
   la conservacion de la caracteristica de Euler y la cadena de compresion

       |K| >= |K_core| >= suma_k c_k >= suma_k beta_k,

   donde ``c_k`` son las celdas criticas del campo de Morse canonico de
   Forman (``H_UNI_35``/``H_UNI_38``) y ``beta_k`` los Betti ordinarios.
   La bola solida ``Delta^3`` (4 vertices y 15 caras no vacias) colapsa a un
   unico vertice; una esfera, ``RP^2`` o el toro no admiten ningun colapso
   elemental y son su propio nucleo.

3. **Coeficientes universales** (``H_UNI_43``).  Si ``T_k`` es la torsion
   de ``H_k(K; Z)`` (los factores de Smith ``> 1`` de ``d_{k+1}``), el
   teorema de coeficientes universales da, para cada primo ``p``,

       beta_k(K; F_p) = beta_k(K; Q)
                        + #{ d in T_k     : p divide a d }
                        + #{ d in T_{k-1} : p divide a d }.

   Se certifica para ``p = 2`` y ``p = 3``.  Ademas el **salto modular** de
   la profundidad proyectiva

       Delta pdim_p = pdim(F_p) - pdim(Q)

   es siempre no negativo; en los testigos solo es ``1`` para ``RP^2`` con
   ``p = 2``, donde ``T_1 = [2]`` crea un sumando de torsion que sobrevive
   modulo ``2``.

4. **Cierre aditivo** (``H_UNI_44``): el bloque
   ``auslander_terai_uct_y_colapso`` solo anade claves al recibo, sus
   secciones cubren los testigos declarados, no contiene ``float`` ni rutas
   absolutas y las tres leyes anteriores se cumplen.

Todo es ``int`` puro: cero ``float``, cero red, cero reloj.
"""

from . import alexander as ax
from . import hochster_morse as hm
from . import morse_reisner as mr
from . import torsion as ts
from .exacto import contiene_float, contiene_ruta_absoluta


_CAMPOS = (("Q", 0), ("F_2", 2), ("F_3", 3))
_ETIQUETAS = tuple(etiqueta for etiqueta, _ in _CAMPOS)


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _bits(mascara):
    return bin(mascara).count("1")


def testigos():
    """Los cinco testigos propios: ``nombre -> (n, caras, facetas)``."""
    return hm.testigos()


def _disco_3():
    """Bola solida ``Delta^3``: el 3-simplex completo, 15 caras no vacias."""
    facetas = frozenset([0b1111])
    return (4, hm._cerrar(facetas), facetas)


def testigos_colapso():
    """Los cinco testigos propios mas la bola ``Delta^3``."""
    base = dict(testigos())
    base["disco_3"] = _disco_3()
    return {nombre: base[nombre] for nombre in sorted(base)}


def _regularidad(tabla):
    """``max { j - i : beta_{i,j} != 0 }``; ``None`` si la tabla es vacia."""
    if not tabla:
        return None
    return max(fila["j"] - fila["i"] for fila in tabla)


def _caras_no_vacias(n, caras):
    return len([S for S in caras if S])


# ---------------------------------------------------------------------------
# H_UNI_41: Auslander-Buchsbaum, Terai y Eagon-Reiner
# ---------------------------------------------------------------------------

def _auditar_auslander_terai(n, caras, caras_dual, aplica):
    dimension = ts._dimension(n, caras)
    hoc = hm._betti_hochster(n, caras)
    hoc_dual = hm._betti_hochster(n, caras_dual) if aplica else None
    dimension_dual = ts._dimension(n, caras_dual) if aplica else -1

    campos = {}
    for etiqueta, _ in _CAMPOS:
        campo = hoc["campos"][etiqueta]
        pdim = campo["pdim"]
        depth = n - pdim
        delta_cm = (dimension + 1) - depth
        reg_k = _regularidad(campo["tabla"])
        reg_ideal = None if reg_k is None else reg_k + 1
        datos = {
            "campo": etiqueta,
            "dimension": dimension,
            "pdim": pdim,
            "depth": depth,
            "auslander_buchsbaum": pdim + depth == n,
            "delta_cm": delta_cm,
            "cohen_macaulay": delta_cm == 0,
            "reg_k": reg_k,
            "reg_ideal": reg_ideal,
            "aplica_dual": bool(aplica),
        }
        if aplica:
            campo_dual = hoc_dual["campos"][etiqueta]
            pdim_dual = campo_dual["pdim"]
            depth_dual = n - pdim_dual
            reg_k_dual = _regularidad(campo_dual["tabla"])
            reg_ideal_dual = reg_k_dual + 1
            objetivo = n - dimension - 1
            datos.update({
                "pdim_dual": pdim_dual,
                "depth_dual": depth_dual,
                "delta_cm_dual": (dimension_dual + 1) - depth_dual,
                "reg_k_dual": reg_k_dual,
                "reg_ideal_dual": reg_ideal_dual,
                "objetivo_regularidad": objetivo,
                "terai": pdim == reg_ideal_dual,
                "terai_simetrica": pdim_dual == reg_ideal,
                "eagon_reiner": (delta_cm == 0)
                                 == (reg_ideal_dual == objetivo),
            })
        campos[etiqueta] = datos

    requisitos = []
    for datos in campos.values():
        requisitos.append(datos["auslander_buchsbaum"])
        requisitos.append(datos["delta_cm"] >= 0)
        if aplica:
            requisitos.append(datos["terai"])
            requisitos.append(datos["terai_simetrica"])
            requisitos.append(datos["eagon_reiner"])

    return {
        "vertices": n,
        "caras": len(caras),
        "dimension": dimension,
        "aplica_dual": bool(aplica),
        "dimension_dual": dimension_dual if aplica else None,
        "campos": campos,
        "se_cumple": all(requisitos),
    }


def auditar_auslander_terai_duality(caras_max, n):
    """Auslander-Buchsbaum, Terai y Eagon-Reiner sobre ``Q``, ``F_2``, ``F_3``.

    Recibe las caras maximales ``caras_max`` y el numero de vertices ``n``.
    Si ``K`` es el simplex completo (no es propio), el dual de Alexander es
    el complejo vacio y la dualidad de Terai no se aplica; en ese caso se
    certifican solo Auslander-Buchsbaum y ``delta_CM``.
    """
    caras = hm._cerrar(caras_max)
    N = (1 << n) - 1
    aplica = N not in caras
    caras_dual = frozenset(ax._dual_alexander(n, caras)) if aplica else None
    if aplica and not caras_dual:
        aplica = False
    return _auditar_auslander_terai(n, caras, caras_dual, aplica)


# ---------------------------------------------------------------------------
# H_UNI_42: colapso de Whitehead y compresion de Forman-Morse
# ---------------------------------------------------------------------------

def _emparejar_colapso(n, caras):
    """Primer par colapsable determinista ``(sigma, tau)`` o ``None``.

    ``sigma`` es faceta, ``tau = sigma \\ {v}`` es cara y ``tau`` esta
    contenida en una unica faceta.  Se recorre ``sigma`` por
    ``(tamano, mascara)`` y ``v`` en orden creciente.  Nunca se elimina la
    cara vacia: el nucleo conserva al menos un vertice.
    """
    facetas = sorted(
        hm._facetas(n, caras), key=lambda S: (_bits(S), S))
    for sigma in facetas:
        for v in range(n):
            if not ((sigma >> v) & 1):
                continue
            tau = sigma & ~(1 << v)
            if not tau or tau not in caras:
                continue
            contenedores = [F for F in facetas if (tau & ~F) == 0]
            if len(contenedores) == 1 and contenedores[0] == sigma:
                return sigma, tau
    return None


def jerarquia_colapso_whitehead_morse(caras_max, n):
    """Colapsos elementales de Whitehead y jerarquia con Morse y Betti.

    Devuelve el nucleo irreducible, el numero de colapsos, la conservacion de
    Euler, la homologia preservada y la cadena
    ``|K| >= |K_core| >= suma c_k >= suma beta_k``.
    """
    caras = hm._cerrar(caras_max)
    actual = set(caras)
    pasos = []
    while True:
        elegido = _emparejar_colapso(n, frozenset(actual))
        if elegido is None:
            break
        sigma, tau = elegido
        actual.discard(sigma)
        actual.discard(tau)
        pasos.append((sigma, tau))
    nucleo = frozenset(actual)

    mor = hm.complejo_diferencial_morse(caras_max, n)
    criticos = sum(mor["vector_critico"])
    betti_inicial = mr._betti_ordinario(n, caras, 0)
    betti_nucleo = mr._betti_ordinario(n, nucleo, 0)
    suma_betti = sum(betti_inicial)

    caras_iniciales = _caras_no_vacias(n, caras)
    caras_nucleo = _caras_no_vacias(n, nucleo)
    euler_inicial = ax._euler_reducida(n, caras) + 1
    euler_nucleo = ax._euler_reducida(n, nucleo) + 1

    conservacion_euler = euler_inicial == euler_nucleo
    homologia_preservada = betti_inicial == betti_nucleo
    irreducible = _emparejar_colapso(n, nucleo) is None
    cadena = [caras_iniciales, caras_nucleo, criticos, suma_betti]
    cadena_ok = (
        caras_iniciales >= caras_nucleo >= criticos >= suma_betti)

    return {
        "vertices": n,
        "dimension": ts._dimension(n, caras),
        "caras": caras_iniciales,
        "caras_totales": len(caras),
        "colapsos": len(pasos),
        "pasos": [
            {"sigma": sigma, "tau": tau} for sigma, tau in pasos
        ],
        "nucleo": caras_nucleo,
        "nucleo_irreducible": irreducible,
        "euler_inicial": euler_inicial,
        "euler_nucleo": euler_nucleo,
        "conservacion_euler": conservacion_euler,
        "morse_criticos": list(mor["vector_critico"]),
        "morse_suma": criticos,
        "betti_inicial": list(betti_inicial),
        "betti_nucleo": list(betti_nucleo),
        "betti_suma": suma_betti,
        "homologia_preservada": homologia_preservada,
        "cadena": cadena,
        "cadena_ok": cadena_ok,
        "se_cumple": (
            conservacion_euler
            and homologia_preservada
            and irreducible
            and cadena_ok),
    }


# ---------------------------------------------------------------------------
# H_UNI_43: coeficientes universales
# ---------------------------------------------------------------------------

def _torsion_por_grado(hom, k):
    """``T_k``: torsion de ``H_k`` a partir de la lista indexada por grado+1."""
    indice = k + 1
    if 0 <= indice < len(hom["torsion"]):
        return list(hom["torsion"][indice])
    return []


def auditar_coeficientes_universales(caras_max, n):
    """UCT entero/modulo ``p`` para ``p = 2, 3`` y salto de ``pdim``."""
    caras = hm._cerrar(caras_max)
    hom = ts.homologia_entera_smith(n, caras)
    hoc = hm._betti_hochster(n, caras)
    betti_q = mr._betti_ordinario(n, caras, 0)
    pdim_q = hoc["campos"]["Q"]["pdim"]

    campos = {}
    for etiqueta, primo in (("F_2", 2), ("F_3", 3)):
        betti_p = mr._betti_ordinario(n, caras, primo)
        por_grado = []
        for k in range(len(betti_q)):
            torsion_k = _torsion_por_grado(hom, k)
            torsion_anterior = _torsion_por_grado(hom, k - 1)
            divisibles_k = sum(1 for d in torsion_k if d % primo == 0)
            divisibles_anterior = sum(
                1 for d in torsion_anterior if d % primo == 0)
            prediccion = betti_q[k] + divisibles_k + divisibles_anterior
            por_grado.append({
                "grado": k,
                "betti_Q": betti_q[k],
                "torsion_k": torsion_k,
                "torsion_anterior": torsion_anterior,
                "divisibles_k": divisibles_k,
                "divisibles_anterior": divisibles_anterior,
                "prediccion": prediccion,
                "betti_F_p": betti_p[k],
                "ok": prediccion == betti_p[k],
            })
        uct_ok = all(fila["ok"] for fila in por_grado)
        pdim_p = hoc["campos"][etiqueta]["pdim"]
        salto = pdim_p - pdim_q
        campos[etiqueta] = {
            "campo": etiqueta,
            "primo": primo,
            "betti_Q": list(betti_q),
            "betti_F_p": list(betti_p),
            "por_grado": por_grado,
            "uct_ok": uct_ok,
            "pdim_Q": pdim_q,
            "pdim_F_p": pdim_p,
            "salto_pdim": salto,
            "salto_no_negativo": salto >= 0,
            "se_cumple": uct_ok and salto >= 0,
        }

    return {
        "vertices": n,
        "dimension": ts._dimension(n, caras),
        "torsion": [list(f) for f in hom["torsion"]],
        "betti_Q": list(betti_q),
        "campos": campos,
        "salto_pdim_max": max(
            campo["salto_pdim"] for campo in campos.values()),
        "se_cumple": all(campo["se_cumple"] for campo in campos.values()),
    }


# ---------------------------------------------------------------------------
# Patrones exactos de los testigos
# ---------------------------------------------------------------------------

_AT_ESPERADO = {
    "ciclo_3_frustrado": {
        "pdim": {"Q": 1, "F_2": 1, "F_3": 1},
        "delta_cm": {"Q": 0, "F_2": 0, "F_3": 0},
        "reg_ideal_dual": {"Q": 1, "F_2": 1, "F_3": 1},
        "pdim_dual": {"Q": 3, "F_2": 3, "F_3": 3},
    },
    "esfera_2": {
        "pdim": {"Q": 1, "F_2": 1, "F_3": 1},
        "delta_cm": {"Q": 0, "F_2": 0, "F_3": 0},
        "reg_ideal_dual": {"Q": 1, "F_2": 1, "F_3": 1},
        "pdim_dual": {"Q": 4, "F_2": 4, "F_3": 4},
    },
    "c3_join_c3": {
        "pdim": {"Q": 2, "F_2": 2, "F_3": 2},
        "delta_cm": {"Q": 0, "F_2": 0, "F_3": 0},
        "reg_ideal_dual": {"Q": 2, "F_2": 2, "F_3": 2},
        "pdim_dual": {"Q": 5, "F_2": 5, "F_3": 5},
    },
    "rp2": {
        "pdim": {"Q": 3, "F_2": 4, "F_3": 3},
        "delta_cm": {"Q": 0, "F_2": 1, "F_3": 0},
        "reg_ideal_dual": {"Q": 3, "F_2": 4, "F_3": 3},
        "pdim_dual": {"Q": 3, "F_2": 4, "F_3": 3},
    },
    "toro_7": {
        "pdim": {"Q": 5, "F_2": 5, "F_3": 5},
        "delta_cm": {"Q": 1, "F_2": 1, "F_3": 1},
        "reg_ideal_dual": {"Q": 5, "F_2": 5, "F_3": 5},
        "pdim_dual": {"Q": 4, "F_2": 4, "F_3": 4},
    },
}

_COLAPSO_ESPERADO = {
    "ciclo_3_frustrado": {
        "caras": 6, "nucleo": 6, "colapsos": 0,
        "morse_suma": 2, "betti_suma": 2,
    },
    "esfera_2": {
        "caras": 14, "nucleo": 14, "colapsos": 0,
        "morse_suma": 2, "betti_suma": 2,
    },
    "c3_join_c3": {
        "caras": 48, "nucleo": 48, "colapsos": 0,
        "morse_suma": 2, "betti_suma": 2,
    },
    "rp2": {
        "caras": 31, "nucleo": 31, "colapsos": 0,
        "morse_suma": 3, "betti_suma": 1,
    },
    "toro_7": {
        "caras": 42, "nucleo": 42, "colapsos": 0,
        "morse_suma": 4, "betti_suma": 4,
    },
    "disco_3": {
        "caras": 15, "nucleo": 1, "colapsos": 7,
        "morse_suma": 1, "betti_suma": 1,
    },
}

_UCT_ESPERADO = {
    "ciclo_3_frustrado": {
        "betti_Q": [1, 1, 0], "betti_F_2": [1, 1, 0],
        "betti_F_3": [1, 1, 0], "salto_F_2": 0, "salto_F_3": 0,
    },
    "esfera_2": {
        "betti_Q": [1, 0, 1, 0], "betti_F_2": [1, 0, 1, 0],
        "betti_F_3": [1, 0, 1, 0], "salto_F_2": 0, "salto_F_3": 0,
    },
    "c3_join_c3": {
        "betti_Q": [1, 0, 0, 1, 0, 0],
        "betti_F_2": [1, 0, 0, 1, 0, 0],
        "betti_F_3": [1, 0, 0, 1, 0, 0],
        "salto_F_2": 0, "salto_F_3": 0,
    },
    "rp2": {
        "betti_Q": [1, 0, 0, 0, 0, 0],
        "betti_F_2": [1, 1, 1, 0, 0, 0],
        "betti_F_3": [1, 0, 0, 0, 0, 0],
        "salto_F_2": 1, "salto_F_3": 0,
    },
    "toro_7": {
        "betti_Q": [1, 2, 1, 0, 0, 0, 0],
        "betti_F_2": [1, 2, 1, 0, 0, 0, 0],
        "betti_F_3": [1, 2, 1, 0, 0, 0, 0],
        "salto_F_2": 0, "salto_F_3": 0,
    },
}


# ---------------------------------------------------------------------------
# Leyes H_UNI_41 - H_UNI_44
# ---------------------------------------------------------------------------

def ley_auslander_terai(auslander=None):
    """H_UNI_41: Auslander-Buchsbaum, Terai y Eagon-Reiner."""
    if auslander is None:
        auslander = {
            nombre: auditar_auslander_terai_duality(facetas, n)
            for nombre, (n, _, facetas) in testigos().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in auslander.items():
        esperado = _AT_ESPERADO.get(nombre, {})
        campos = datos["campos"]
        patron = bool(esperado) and all(
            all(campos[etiqueta][clave] == esperado[clave][etiqueta]
                for etiqueta in _ETIQUETAS)
            for clave in ("pdim", "delta_cm", "reg_ideal_dual",
                          "pdim_dual")
        )
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "aplica_dual": datos["aplica_dual"],
            "campos": {
                etiqueta: {
                    "pdim": campos[etiqueta]["pdim"],
                    "depth": campos[etiqueta]["depth"],
                    "delta_cm": campos[etiqueta]["delta_cm"],
                    "reg_k": campos[etiqueta]["reg_k"],
                    "reg_ideal": campos[etiqueta]["reg_ideal"],
                    "pdim_dual": campos[etiqueta].get("pdim_dual"),
                    "reg_ideal_dual":
                        campos[etiqueta].get("reg_ideal_dual"),
                    "terai": campos[etiqueta].get("terai"),
                    "terai_simetrica":
                        campos[etiqueta].get("terai_simetrica"),
                    "eagon_reiner": campos[etiqueta].get("eagon_reiner"),
                    "auslander_buchsbaum":
                        campos[etiqueta]["auslander_buchsbaum"],
                }
                for etiqueta in _ETIQUETAS
            },
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    return {
        "nombre": "H_UNI_41",
        "ley": (
            "Auslander-Buchsbaum: depth(S/I_K) + pdim(S/I_K) = n.  Con "
            "delta_CM = (dim K + 1) - depth, Terai certifica "
            "pdim(S/I_K) = reg(I_{K*}) y su forma simetrica "
            "pdim(S/I_{K*}) = reg(I_K), y Eagon-Reiner certifica "
            "delta_CM = 0 <=> reg(I_{K*}) = n - dim K - 1.  Se evalua sobre "
            "Q, F_2 y F_3; RP^2 tiene delta_CM = 1 solo sobre F_2 y el toro "
            "no es Cohen-Macaulay sobre ningun cuerpo."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global),
    }


def ley_colapso_whitehead(colapso=None):
    """H_UNI_42: colapsos de Whitehead, Euler, Morse y Betti."""
    if colapso is None:
        colapso = {
            nombre: jerarquia_colapso_whitehead_morse(facetas, n)
            for nombre, (n, _, facetas) in testigos_colapso().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in colapso.items():
        esperado = _COLAPSO_ESPERADO.get(nombre, {})
        patron = bool(esperado) and all(
            datos[clave] == valor for clave, valor in esperado.items())
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "caras": datos["caras"],
            "nucleo": datos["nucleo"],
            "colapsos": datos["colapsos"],
            "nucleo_irreducible": datos["nucleo_irreducible"],
            "euler_inicial": datos["euler_inicial"],
            "euler_nucleo": datos["euler_nucleo"],
            "conservacion_euler": datos["conservacion_euler"],
            "morse_suma": datos["morse_suma"],
            "betti_suma": datos["betti_suma"],
            "homologia_preservada": datos["homologia_preservada"],
            "cadena": datos["cadena"],
            "cadena_ok": datos["cadena_ok"],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    return {
        "nombre": "H_UNI_42",
        "ley": (
            "Colapso elemental de Whitehead determinista: se elimina un par "
            "(tau, sigma) con sigma faceta y tau cara de codimension uno "
            "contenida en una unica faceta.  El nucleo irreducible conserva "
            "la caracteristica de Euler y la homologia, y cumple la cadena "
            "|K| >= |K_core| >= suma c_k >= suma beta_k, con c_k las celdas "
            "criticas de Forman-Morse.  La bola Delta^3 (15 caras) colapsa a "
            "un vertice; esfera, RP^2 y toro son su propio nucleo."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global),
    }


def ley_coeficientes_universales(uct=None):
    """H_UNI_43: UCT modulo 2 y 3 y salto modular de pdim."""
    if uct is None:
        uct = {
            nombre: auditar_coeficientes_universales(facetas, n)
            for nombre, (n, _, facetas) in testigos().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in uct.items():
        esperado = _UCT_ESPERADO.get(nombre, {})
        campos = datos["campos"]
        patron = bool(esperado) and (
            datos["betti_Q"] == esperado["betti_Q"]
            and all(
                campos[etiqueta]["betti_F_p"]
                == esperado["betti_F_%s" % etiqueta[-1]]
                and campos[etiqueta]["salto_pdim"]
                == esperado["salto_F_%s" % etiqueta[-1]]
                for etiqueta in ("F_2", "F_3")
            )
        )
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "torsion": datos["torsion"],
            "betti_Q": datos["betti_Q"],
            "campos": {
                etiqueta: {
                    "primo": campos[etiqueta]["primo"],
                    "betti_F_p": campos[etiqueta]["betti_F_p"],
                    "uct_ok": campos[etiqueta]["uct_ok"],
                    "pdim_Q": campos[etiqueta]["pdim_Q"],
                    "pdim_F_p": campos[etiqueta]["pdim_F_p"],
                    "salto_pdim": campos[etiqueta]["salto_pdim"],
                    "salto_no_negativo":
                        campos[etiqueta]["salto_no_negativo"],
                }
                for etiqueta in ("F_2", "F_3")
            },
            "salto_pdim_max": datos["salto_pdim_max"],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    salto_positivo = {
        "%s:%s" % (nombre, etiqueta)
        for nombre, datos in uct.items()
        for etiqueta, campo in datos["campos"].items()
        if campo["salto_pdim"] > 0
    }
    return {
        "nombre": "H_UNI_43",
        "ley": (
            "Coeficientes universales: para p = 2 y p = 3, "
            "beta_k(F_p) = beta_k(Q) + #{d in T_k : p|d} "
            "+ #{d in T_{k-1} : p|d}, con T_k la torsion de H_k(K; Z).  El "
            "salto modular Delta pdim_p = pdim(F_p) - pdim(Q) es no negativo "
            "y solo vale 1 en RP^2 con p = 2, donde T_1 = [2]."
        ),
        "testigos": resumen,
        "salto_positivo": sorted(salto_positivo),
        "patron_global_ok": patron_global,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global
            and salto_positivo == {"rp2:F_2"}),
    }


def ley_cierre_auslander_terai(secciones, leyes_previas):
    """H_UNI_44: bloque aditivo, exacto y con testigos coherentes."""
    propios = set(testigos())
    colapso_esperado = set(testigos_colapso())
    conjuntos_ok = (
        set(secciones["auslander_terai"]) == propios
        and set(secciones["uct"]) == propios
        and set(secciones["colapso"]) == colapso_esperado)
    leyes_ok = all(
        leyes_previas[nombre]["se_cumple"]
        for nombre in ("H_UNI_41", "H_UNI_42", "H_UNI_43"))
    sin_float = not contiene_float(secciones)
    sin_rutas = not contiene_ruta_absoluta(secciones)
    return {
        "nombre": "H_UNI_44",
        "ley": (
            "Cierre aditivo: el bloque auslander_terai_uct_y_colapso solo "
            "anade claves al recibo; auslander_terai y uct cubren los cinco "
            "testigos propios, colapso cubre esos cinco mas la bola Delta^3, "
            "no contiene float ni rutas absolutas y las leyes H_UNI_41, "
            "H_UNI_42 y H_UNI_43 se cumplen.  La verificacion es estructural "
            "y exacta."
        ),
        "testigos_propios": sorted(propios),
        "testigos_colapso": sorted(colapso_esperado),
        "conjuntos_ok": conjuntos_ok,
        "sin_float": sin_float,
        "sin_rutas_absolutas": sin_rutas,
        "leyes_ok": leyes_ok,
        "se_cumple": (
            conjuntos_ok and sin_float and sin_rutas and leyes_ok),
    }


# ---------------------------------------------------------------------------
# Bloque del recibo
# ---------------------------------------------------------------------------

def construir_auslander_terai():
    """Bloque ``auslander_terai_uct_y_colapso`` del recibo, determinista."""
    propios = testigos()
    auslander = {
        nombre: auditar_auslander_terai_duality(facetas, n)
        for nombre, (n, _, facetas) in propios.items()
    }
    colapso = {
        nombre: jerarquia_colapso_whitehead_morse(facetas, n)
        for nombre, (n, _, facetas) in testigos_colapso().items()
    }
    uct = {
        nombre: auditar_coeficientes_universales(facetas, n)
        for nombre, (n, _, facetas) in propios.items()
    }
    leyes = {
        "H_UNI_41": ley_auslander_terai(auslander),
        "H_UNI_42": ley_colapso_whitehead(colapso),
        "H_UNI_43": ley_coeficientes_universales(uct),
    }
    leyes["H_UNI_44"] = ley_cierre_auslander_terai(
        {"auslander_terai": auslander, "colapso": colapso, "uct": uct},
        leyes)
    nombres = ("H_UNI_41", "H_UNI_42", "H_UNI_43", "H_UNI_44")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)

    return {
        "auslander_terai": auslander,
        "colapso": colapso,
        "uct": uct,
        "leyes": leyes,
        "todas": leyes["todas"],
        "limites": {
            "cuerpos": (
                "Auslander-Buchsbaum, Terai y Eagon-Reiner se evaluan sobre "
                "Q, F_2 y F_3; no se afirma para cuerpos de caracteristica "
                "arbitraria."
            ),
            "dual_propio": (
                "la dualidad de Terai se aplica solo a complejos propios "
                "(no al simplex completo); para la bola Delta^3 se certifican "
                "Auslander-Buchsbaum y delta_CM, no el dual."
            ),
            "colapso_determinista": (
                "el colapso de Whitehead es determinista con el orden "
                "declarado; el nucleo irreducible puede depender del orden en "
                "complejos generales, aunque en los testigos es canonico."
            ),
            "resolucion_no_construida": (
                "se calculan pdim, depth y regularidad a partir de los Betti "
                "bigraduados de Hochster; no se construye la resolucion libre "
                "minimal completa."
            ),
            "testigos_finitos": (
                "las leyes se verifican en cinco testigos propios y en la "
                "bola Delta^3 para el colapso; el toro minimal usa 7 vertices "
                "y 14 triangulos."
            ),
        },
        "lectura": (
            "Auslander-Buchsbaum convierte la profundidad en una resta: "
            "depth = n - pdim.  Terai identifica la profundidad proyectiva "
            "de K con la regularidad del ideal del dual de Alexander, y "
            "Eagon-Reiner dice que K es Cohen-Macaulay exactamente cuando esa "
            "regularidad toca su minimo n - d - 1.  RP^2 distingue los "
            "cuerpos: Cohen-Macaulay sobre Q y F_3, no sobre F_2.  El colapso "
            "de Whitehead separa la homotopia de la compresion de Morse: la "
            "bola se reduce a un vertice, pero la esfera, RP^2 y el toro no "
            "admiten ni un colapso, de modo que |K| >= |K_core| >= suma c_k "
            ">= suma beta_k.  Los coeficientes universales explican el salto "
            "modular de pdim en RP^2: la torsion T_1 = [2] crea Betti modulo "
            "2 en los grados 1 y 2."
        ),
    }
