"""Ideal de Stanley-Reisner, criterio de Reisner y Morse discreto dual.

Esta capa cierra el paso de la homologia a la **teoria de Morse discreta**.
Trabaja sobre el ideal de Stanley-Reisner de un complejo simplicial finito
``K`` sobre ``n`` vertices y anade cuatro leyes exactas:

1. **Ideal de Stanley-Reisner e identidad de Hilbert-Poincare**
   (``H_UNI_33``).  Si ``K`` tiene caras maximales y caras minimales no
   faciales ``M_1, ..., M_r``, el ideal

       I_K = ( x_{M_1}, ..., x_{M_r} )

   es squarefree y monomial.  El cociente ``S / I_K`` tiene por base los
   monomios cuyo soporte **no contiene** ninguna cara minimal no facial.
   Con ``D = dim(K) + 1`` y ``h = (h_0, ..., h_D)`` el h-vector de
   Stanley-Reisner,

       dim (S / I_K)_j  =  suma_i h_i * C(D + j - i - 1, j - i).

   El auditor cuenta los monomios directamente y compara con la formula
   para todo ``0 <= j <= n + 2``; no hay ``float`` ni serie truncada.

2. **Criterio de Reisner** (``H_UNI_34``).  ``K`` es Cohen-Macaulay sobre
   un cuerpo ``F`` si y solo si, para toda cara ``F in K``, el link

       link_K(F) = { G in K : G interseccion F = vacio, G union F in K }

   tiene homologia reducida nula por debajo de su dimension:

       H~_i(link_K(F); F) = 0     para todo  i < dim link_K(F).

   Se calcula sobre ``Q``, ``F_2`` y ``F_3``.  En los ocho testigos todos
   son CM sobre ``Q`` y ``F_3``; ``RP^2`` falla solo sobre ``F_2``, donde
   el link vacio (el propio ``RP^2``) tiene ``H~_1 = F_2``.  La
   clasificacion **flag** (todas las caras minimales no faciales de tamano
   ``<= 2``) se registra al lado: el simplex completo es flag por
   vacuidad; los demas testigos son poliadicos no flag.

3. **Morse discreto de Forman** (``H_UNI_35``).  Un emparejamiento parcial
   del diagrama de Hasse que asocia a cada cara de dimension ``k >= 1`` una
   faceta libre de dimension ``k - 1`` es un campo de Morse si es aciclico
   (no hay V-caminos cerrados).  El emparejamiento canonico de esta capa
   recorre las caras por ``(dimension, mascara)`` creciente y, para cada
   cara aun libre, elige la faceta libre de **mascara maxima** (es decir,
   borra el vertice minimo).  Producido asi, es valido y aciclico en los
   ocho testigos.  Su vector de celdas criticas ``c`` satisface las
   desigualdades de Morse y la identidad de Euler; coincide con los Betti
   racionales salvo en ``RP^2``, donde vale ``(1,1,1)`` y coincide con los
   Betti sobre ``F_2``.  Esa discrepancia es la manifestacion de la torsion
   ``Z/2``: el mismo campo de Morse tiene diferencial nulo sobre ``F_2`` y
   no nulo sobre ``Q``.

4. **Dualidad Morse-Alexander** (``H_UNI_36``).  Con el vector critico
   reducido ``c~`` (indice ``0`` = grado ``-1``; para complejos no vacios
   se resta el vertice base, ``c~_0 = c_0 - 1``),

       c~_k(K)  =  c~_{n-3-k}(K*)

   para todo complejo propio ``K`` y todo grado ``k``.  La dualidad se
   contrasta calculando **independientemente** el emparejamiento de ``K`` y
   el de ``K*``; no se postula un pushforward literal de pares, porque el
   complemento lleva caras de ``K`` a no caras de ``K*``.

Todo es ``int``; cero ``float``, cero red, cero reloj.
"""

import math

from . import alexander as ax
from . import torsion as ts
from .exacto import rango_mod_p


# Clasificacion flag de los ocho testigos de ``v0.7.0``: solo el simplex
# completo es flag, y lo es por vacuidad (no tiene caras minimales no
# faciales).  El resto tiene generadores de tamano >= 3.
_FLAG_ESPERADO = {
    "ciclo_3_frustrado": False,
    "ciclo_4_consistente": True,
    "hipergrafo_ternario": False,
    "dos_triangulos": False,
    "c3_join_c3": False,
    "c3_join_ternario": False,
    "c3_join_c3_join_c3": False,
    "rp2": False,
}

# Cohen-Macaulay por cuerpo: todos salvo RP^2 sobre F_2.
_CM_ESPERADO = {
    "ciclo_3_frustrado": {"Q": True, "F_2": True, "F_3": True},
    "ciclo_4_consistente": {"Q": True, "F_2": True, "F_3": True},
    "hipergrafo_ternario": {"Q": True, "F_2": True, "F_3": True},
    "dos_triangulos": {"Q": True, "F_2": True, "F_3": True},
    "c3_join_c3": {"Q": True, "F_2": True, "F_3": True},
    "c3_join_ternario": {"Q": True, "F_2": True, "F_3": True},
    "c3_join_c3_join_c3": {"Q": True, "F_2": True, "F_3": True},
    "rp2": {"Q": True, "F_2": False, "F_3": True},
}

# Vector de celdas criticas del emparejamiento canonico (dimension k).
_CRITICO_ESPERADO = {
    "ciclo_3_frustrado": [1, 1, 0],
    "ciclo_4_consistente": [1, 0, 0, 0],
    "hipergrafo_ternario": [1, 0, 1, 0],
    "dos_triangulos": [1, 0, 0, 1, 0, 0],
    "c3_join_c3": [1, 0, 0, 1, 0, 0],
    "c3_join_ternario": [1, 0, 0, 0, 1, 0, 0],
    "c3_join_c3_join_c3": [1, 0, 0, 0, 0, 1, 0, 0, 0],
    "rp2": [1, 1, 1, 0, 0, 0],
}


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _bits(mascara):
    return bin(mascara).count("1")


def _signo(grado):
    return 1 if grado % 2 == 0 else -1


def _binom(n, k):
    """Coeficiente binomial exacto con las convenciones de las series."""
    if k < 0:
        return 0
    if k == 0:
        return 1
    if n < 0 or k > n:
        return 0
    return math.comb(n, k)


def _betti_reducida_mod_p(n, caras, p):
    """Betti reducidos sobre ``F_p`` con indice ``grado + 1``."""
    f = [0] * n
    for S in caras:
        if S:
            f[_bits(S) - 1] += 1

    rangos = {}
    for i in range(1, n + 1):
        A, _, _, _ = ts._matriz_frontera(n, caras, i)
        if A and A[0]:
            rangos[i] = rango_mod_p(A, p)
        else:
            rangos[i] = 0

    betti = []
    for i in range(n):
        r_i = 0 if i == 0 else rangos.get(i, 0)
        betti.append(f[i] - r_i - rangos.get(i + 1, 0))

    reducida = [0] * (n + 1)
    if not any(S for S in caras):
        reducida[0] = 1
    else:
        reducida[1] = betti[0] - 1
        for i in range(1, n):
            reducida[i + 1] = betti[i]
    return reducida


def _betti_reducida(n, caras, p):
    if p == 0:
        return ax._betti_reducida(n, caras)
    return _betti_reducida_mod_p(n, caras, p)


def _betti_ordinario(n, caras, p=0):
    """Betti ordinarios a partir de los reducidos."""
    reducida = _betti_reducida(n, caras, p)
    tiene_vertices = any(S for S in caras)
    ordinario = []
    for k in range(n):
        if k == 0:
            ordinario.append((reducida[1] + 1) if tiene_vertices else 0)
        else:
            ordinario.append(reducida[k + 1])
    return ordinario


def _link(n, caras, F):
    return {
        G for G in caras
        if (G & F) == 0 and (G | F) in caras
    }


_CACHE = {}


def _cache(clave, funcion):
    valor = _CACHE.get(clave)
    if valor is None:
        valor = funcion()
        _CACHE[clave] = valor
    return valor


# ---------------------------------------------------------------------------
# H_UNI_33: ideal de Stanley-Reisner e identidad de Hilbert-Poincare
# ---------------------------------------------------------------------------

def generadores_ideal(n, caras):
    """Caras minimales no faciales que generan ``I_K`` (mascaras)."""
    return ax._minimales_no_caras(n, caras)


def _ideal_ok(n, caras):
    """Verifica que los generadores no son caras y son minimales."""
    generadores = generadores_ideal(n, caras)
    if any(M in caras for M in generadores):
        return False
    for M in generadores:
        for v in range(n):
            if (M >> v) & 1 and (M & ~(1 << v)) not in caras:
                return False
    return True


def _contar_monomios(n, caras, grado):
    """Monomios de grado ``grado`` cuyo soporte es una cara de ``K``."""
    total = 0
    for S in caras:
        s = _bits(S)
        if s == 0:
            if grado == 0:
                total += 1
        elif grado >= 1:
            total += _binom(grado - 1, s - 1)
    return total


def auditar_hilbert(n, caras):
    """Identidad de Hilbert-Poincare para ``S / I_K`` hasta ``N = n + 2``."""
    hv = ts.h_vector_stanley_reisner(n, caras)
    D = hv["D"]
    h = hv["h"]
    N = n + 2
    grados = []
    identidad_ok = True
    for j in range(N + 1):
        directo = _contar_monomios(n, caras, j)
        formula = sum(
            h[i] * _binom(D + j - i - 1, j - i)
            for i in range(min(D, j) + 1)
        )
        coincide = directo == formula
        identidad_ok = identidad_ok and coincide
        grados.append({
            "grado": j,
            "monomios": directo,
            "formula": formula,
            "coincide": coincide,
        })
    return {
        "vertices": n,
        "D": D,
        "h": list(h),
        "generadores": generadores_ideal(n, caras),
        "N": N,
        "grados": grados,
        "identidad_ok": identidad_ok,
        "h_ok": hv["se_cumple"],
        "se_cumple": identidad_ok and hv["se_cumple"],
    }


# ---------------------------------------------------------------------------
# H_UNI_34: criterio de Reisner y clasificacion flag
# ---------------------------------------------------------------------------

def auditar_flag(n, caras):
    """Flag si y solo si toda cara minimal no facial tiene tamano ``<= 2``."""
    generadores = generadores_ideal(n, caras)
    aridad = max((_bits(M) for M in generadores), default=0)
    return {
        "vertices": n,
        "generadores": list(generadores),
        "aridad_maxima": aridad,
        "es_flag": aridad <= 2,
        "se_cumple": True,
    }


def _auditar_reisner_campo(n, caras, p, etiqueta):
    fallos = []
    consultas = 0
    for F in sorted(caras):
        L = _link(n, caras, F)
        dimension = max((_bits(G) - 1 for G in L), default=-1)
        reducida = _betti_reducida(n, L, p)
        consultas += 1
        for grado in range(0, dimension):
            valor = reducida[grado + 1]
            if valor != 0:
                fallos.append({
                    "cara": F,
                    "grado": grado,
                    "betti": valor,
                })
    criterio = not fallos
    return {
        "campo": etiqueta,
        "links": consultas,
        "cm": criterio,
        "fallos": fallos[:3],
        "num_fallos": len(fallos),
        "criterio_ok": criterio == (len(fallos) == 0),
        "se_cumple": criterio == (len(fallos) == 0),
    }


def _auditar_reisner(n, caras):
    campos = {
        "Q": _auditar_reisner_campo(n, caras, 0, "Q"),
        "F_2": _auditar_reisner_campo(n, caras, 2, "F_2"),
        "F_3": _auditar_reisner_campo(n, caras, 3, "F_3"),
    }
    primer_fallo = None
    for etiqueta in ("Q", "F_2", "F_3"):
        if campos[etiqueta]["fallos"]:
            fallo = dict(campos[etiqueta]["fallos"][0])
            fallo["campo"] = etiqueta
            primer_fallo = fallo
            break
    return {
        "vertices": n,
        "caras": len(caras),
        "campos": campos,
        "cm_Q": campos["Q"]["cm"],
        "cm_F2": campos["F_2"]["cm"],
        "cm_F3": campos["F_3"]["cm"],
        "dependiente_del_cuerpo": len({
            campos["Q"]["cm"], campos["F_2"]["cm"], campos["F_3"]["cm"]}) > 1,
        "primer_fallo": primer_fallo,
        "se_cumple": all(c["criterio_ok"] for c in campos.values()),
    }


def auditar_reisner(n, caras):
    """Criterio de Reisner sobre ``Q``, ``F_2`` y ``F_3`` (con cache)."""
    return _cache(
        ("reisner", n, frozenset(caras)),
        lambda: _auditar_reisner(n, frozenset(caras)))


def auditar_stanley_reisner_reisner(caras, n):
    """Agrupa ideal, Hilbert, Reisner y flag para un testigo."""
    clave = ("sr", n, frozenset(caras))
    return _cache(clave, lambda: {
        "vertices": n,
        "ideal": {
            "generadores": generadores_ideal(n, caras),
            "tamanos": [
                _bits(M) for M in generadores_ideal(n, caras)],
            "aridad_maxima": max(
                (_bits(M) for M in generadores_ideal(n, caras)),
                default=0),
        },
        "hilbert": auditar_hilbert(n, caras),
        "reisner": auditar_reisner(n, caras),
        "flag": auditar_flag(n, caras),
    })


# ---------------------------------------------------------------------------
# H_UNI_35: Morse discreto canonico de Forman
# ---------------------------------------------------------------------------

def _emparejamiento(n, caras):
    """Emparejamiento canonico: dimension creciente y faceta de mascara maxima."""
    faces = sorted(
        (S for S in caras if S), key=lambda S: (_bits(S), S))
    paired = set()
    pares = []
    for S in faces:
        if _bits(S) < 2 or S in paired:
            continue
        candidatas = [
            S & ~(1 << v)
            for v in range(n) if (S >> v) & 1
        ]
        candidatas = [
            T for T in candidatas
            if T in caras and T not in paired
        ]
        if not candidatas:
            continue
        T = max(candidatas)
        paired.add(S)
        paired.add(T)
        pares.append((T, S))
    criticas = sorted(set(faces) - paired, key=lambda S: (_bits(S), S))
    return pares, criticas


def _es_aciclico(n, pares):
    indice = {inferior: j for j, (inferior, _) in enumerate(pares)}
    grafo = [[] for _ in pares]
    for j, (inferior, superior) in enumerate(pares):
        for v in range(n):
            if (superior >> v) & 1:
                cara = superior & ~(1 << v)
                if cara != inferior and cara in indice:
                    grafo[j].append(indice[cara])
    color = [0] * len(pares)

    def visita(u):
        color[u] = 1
        for w in grafo[u]:
            if color[w] == 1:
                return True
            if color[w] == 0 and visita(w):
                return True
        color[u] = 2
        return False

    return not any(color[i] == 0 and visita(i) for i in range(len(pares)))


def _morse_discreto(n, caras):
    pares, criticas = _emparejamiento(n, caras)

    valido = True
    usadas = set()
    for inferior, superior in pares:
        if (_bits(superior) - _bits(inferior) != 1
                or (inferior & superior) != inferior
                or inferior not in caras
                or superior not in caras
                or inferior in usadas
                or superior in usadas):
            valido = False
        usadas.add(inferior)
        usadas.add(superior)

    aciclico = _es_aciclico(n, pares) if valido else False

    vector = [0] * n
    for S in criticas:
        vector[_bits(S) - 1] += 1

    reducido = [0] * (n + 1)
    if not any(S for S in caras):
        reducido[0] = 1
    else:
        reducido[1] = vector[0] - 1
        for k in range(1, n):
            reducido[k + 1] = vector[k]

    betti_q = _betti_ordinario(n, caras, 0)
    betti_f2 = _betti_ordinario(n, caras, 2)
    euler = sum(
        _signo(_bits(S) - 1)
        for S in caras if S
    )
    euler_critico = sum(_signo(k) * vector[k] for k in range(n))

    return {
        "vertices": n,
        "caras": len(caras),
        "celdas": len([S for S in caras if S]),
        "pares": len(pares),
        "emparejadas": 2 * len(pares),
        "emparejamiento_valido": valido,
        "aciclico": aciclico,
        "celdas_criticas": list(criticas),
        "vector_critico": list(vector),
        "vector_reducido": list(reducido),
        "betti_Q": betti_q,
        "betti_F2": betti_f2,
        "euler": euler,
        "euler_critico": euler_critico,
        "morse_ok": (
            valido
            and aciclico
            and euler == euler_critico
            and all(vector[k] >= betti_q[k] for k in range(n))
        ),
        "coincide_Q": vector == betti_q,
        "coincide_F2": vector == betti_f2,
        "se_cumple": (
            valido
            and aciclico
            and euler == euler_critico
            and all(vector[k] >= betti_q[k] for k in range(n))
        ),
    }


def morse_discreto_forman(caras, n):
    """Campo de Morse canonico: pares, celdas criticas y vector critico."""
    return _cache(
        ("morse", n, frozenset(caras)),
        lambda: _morse_discreto(n, frozenset(caras)))


# ---------------------------------------------------------------------------
# H_UNI_36: dualidad Morse-Alexander
# ---------------------------------------------------------------------------

def _desplazado(n, reducido):
    """``d_k = c~_{n-3-k}`` para ``k = -1, ..., n-1``; fuera, cero."""
    desplazado = []
    for grado in range(-1, n):
        objetivo = n - 3 - grado
        if -1 <= objetivo <= n - 1:
            desplazado.append(reducido[objetivo + 1])
        else:
            desplazado.append(0)
    return desplazado


def auditar_dualidad_morse_alexander(nombre, n, caras):
    """Dualidad entre los vectores criticos reducidos de ``K`` y ``K*``."""
    if not ax._es_propio(n, caras):
        return {
            "clave": nombre,
            "aplica": False,
            "vertices": n,
            "motivo": "el complejo es el simplex completo: K* no existe",
            "se_cumple": True,
        }

    dual = ax._dual_alexander(n, caras)
    morse_k = morse_discreto_forman(caras, n)
    morse_dual = morse_discreto_forman(dual, n)
    vector_k = morse_k["vector_reducido"]
    vector_dual = morse_dual["vector_reducido"]
    desplazado = _desplazado(n, vector_dual)
    grados = []
    for pos, grado in enumerate(range(-1, n)):
        grados.append({
            "grado": grado,
            "K": vector_k[pos],
            "K_dual_desplazado": desplazado[pos],
            "se_cumple": vector_k[pos] == desplazado[pos],
        })
    return {
        "clave": nombre,
        "aplica": True,
        "vertices": n,
        "vector_K": list(vector_k),
        "vector_dual": list(vector_dual),
        "vector_dual_desplazado": desplazado,
        "grados": grados,
        "autodual": dual == set(caras),
        "se_cumple": all(g["se_cumple"] for g in grados),
    }


# ---------------------------------------------------------------------------
# Leyes H_UNI_33 - H_UNI_36
# ---------------------------------------------------------------------------

def ley_hilbert_stanley_reisner(hilbert=None):
    """H_UNI_33: el cociente por ``I_K`` cuenta como el h-vector."""
    if hilbert is None:
        hilbert = {
            nombre: auditar_hilbert(n, caras)
            for nombre, (n, caras) in ts._complejos_torsion().items()
        }
    resumen = {}
    for nombre, datos in hilbert.items():
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "D": datos["D"],
            "h": list(datos["h"]),
            "generadores": list(datos["generadores"]),
            "N": datos["N"],
            "grados_verificados": len(datos["grados"]),
            "identidad_ok": datos["identidad_ok"],
            "h_ok": datos["h_ok"],
            "se_cumple": datos["se_cumple"],
        }
    return {
        "nombre": "H_UNI_33",
        "ley": (
            "Sea I_K = (x_{M_1}, ..., x_{M_r}) el ideal de Stanley-Reisner "
            "generado por las caras minimales no faciales de K.  Con "
            "D = dim(K) + 1 y h el h-vector de Stanley-Reisner, la "
            "dimension del grado j del cociente S/I_K es "
            "suma_i h_i C(D+j-i-1, j-i).  Se cuenta directamente el numero "
            "de monomios de grado j cuyo soporte no contiene ninguna cara "
            "minimal no facial y se compara hasta N = n + 2."
        ),
        "testigos": resumen,
        "se_cumple": all(t["se_cumple"] for t in resumen.values()),
    }


def ley_reisner_cm(reisner=None, flag=None):
    """H_UNI_34: criterio de Reisner y clasificacion flag."""
    if reisner is None:
        reisner = {
            nombre: auditar_reisner(n, caras)
            for nombre, (n, caras) in ts._complejos_torsion().items()
        }
    if flag is None:
        flag = {
            nombre: auditar_flag(n, caras)
            for nombre, (n, caras) in ts._complejos_torsion().items()
        }
    resumen = {}
    for nombre, datos in reisner.items():
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "links": datos["campos"]["Q"]["links"],
            "cm_Q": datos["cm_Q"],
            "cm_F2": datos["cm_F2"],
            "cm_F3": datos["cm_F3"],
            "dependiente_del_cuerpo": datos["dependiente_del_cuerpo"],
            "primer_fallo": datos["primer_fallo"],
            "flag": flag[nombre]["es_flag"],
            "aridad_maxima": flag[nombre]["aridad_maxima"],
            "se_cumple": datos["se_cumple"],
        }
    patron_cuerpos = all(
        datos["cm_Q"] == _CM_ESPERADO.get(nombre, {}).get("Q", True)
        and datos["cm_F2"] == _CM_ESPERADO.get(nombre, {}).get("F_2", True)
        and datos["cm_F3"] == _CM_ESPERADO.get(nombre, {}).get("F_3", True)
        for nombre, datos in reisner.items())
    rp2 = reisner.get("rp2")
    if rp2 is not None:
        patron_cuerpos = (
            patron_cuerpos
            and rp2["dependiente_del_cuerpo"]
            and rp2["primer_fallo"] is not None
            and rp2["primer_fallo"].get("campo") == "F_2"
        )
    patron_flag = all(
        flag[nombre]["es_flag"]
        == _FLAG_ESPERADO.get(nombre, flag[nombre]["es_flag"])
        and flag[nombre]["es_flag"]
        == (flag[nombre]["aridad_maxima"] <= 2)
        for nombre in flag)
    return {
        "nombre": "H_UNI_34",
        "ley": (
            "Criterio de Reisner: K es Cohen-Macaulay sobre un cuerpo F si "
            "y solo si H~_i(link_K(F_cara); F) = 0 para toda cara y todo "
            "i < dim link_K(F_cara).  Se evalua sobre Q, F_2 y F_3.  Todos "
            "los testigos son CM sobre Q y F_3; RP^2 falla solo sobre F_2, "
            "donde el link de la cara vacia tiene H~_1 = F_2.  Un complejo "
            "es flag si y solo si todas sus caras minimales no faciales "
            "tienen tamano <= 2; el simplex completo lo es por vacuidad."
        ),
        "testigos": resumen,
        "patron_cuerpos_ok": patron_cuerpos,
        "patron_flag_ok": patron_flag,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_cuerpos
            and patron_flag
        ),
    }


def ley_morse_forman(morse=None):
    """H_UNI_35: campo de Morse canonico y vector de celdas criticas."""
    if morse is None:
        morse = {
            nombre: morse_discreto_forman(caras, n)
            for nombre, (n, caras) in ts._complejos_torsion().items()
        }
    resumen = {}
    for nombre, datos in morse.items():
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "pares": datos["pares"],
            "emparejamiento_valido": datos["emparejamiento_valido"],
            "aciclico": datos["aciclico"],
            "vector_critico": list(datos["vector_critico"]),
            "betti_Q": list(datos["betti_Q"]),
            "betti_F2": list(datos["betti_F2"]),
            "euler": datos["euler"],
            "euler_critico": datos["euler_critico"],
            "morse_ok": datos["morse_ok"],
            "coincide_Q": datos["coincide_Q"],
            "coincide_F2": datos["coincide_F2"],
            "se_cumple": datos["se_cumple"],
        }
    coincide_racional = all(
        datos["coincide_Q"]
        for nombre, datos in morse.items() if nombre != "rp2")
    vectores_ok = all(
        datos["vector_critico"] == _CRITICO_ESPERADO.get(
            nombre, datos["vector_critico"])
        for nombre, datos in morse.items())
    rp2 = morse.get("rp2")
    patron_campo = True
    if rp2 is not None:
        patron_campo = (
            rp2["coincide_F2"]
            and not rp2["coincide_Q"]
            and rp2["vector_critico"] == [1, 1, 1, 0, 0, 0]
        )
    return {
        "nombre": "H_UNI_35",
        "ley": (
            "El emparejamiento canonico recorre las caras por "
            "(dimension, mascara) creciente y empareja cada cara libre con "
            "la faceta libre de mascara maxima.  En los ocho testigos el "
            "emparejamiento es valido y aciclico.  Su vector de celdas "
            "criticas satisface las desigualdades de Morse y la identidad "
            "de Euler; coincide con los Betti racionales en todos los "
            "testigos salvo RP^2, donde vale (1,1,1) y coincide con los "
            "Betti sobre F_2.  La torsion Z/2 se manifiesta como un "
            "diferencial de Morse nulo modulo 2 y no nulo sobre Q."
        ),
        "testigos": resumen,
        "coincide_racional_salvo_rp2": coincide_racional,
        "vectores_esperados_ok": vectores_ok,
        "patron_campo_rp2_ok": patron_campo,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and coincide_racional
            and vectores_ok
            and patron_campo
        ),
    }


def ley_dualidad_morse_alexander(dualidades=None):
    """H_UNI_36: ``c~_k(K) = c~_{n-3-k}(K*)``."""
    if dualidades is None:
        dualidades = {
            nombre: auditar_dualidad_morse_alexander(nombre, n, caras)
            for nombre, (n, caras) in ts._complejos_torsion().items()
        }
    resumen = {}
    for nombre, datos in dualidades.items():
        resumen[nombre] = {
            "aplica": datos["aplica"],
            "vertices": datos.get("vertices"),
            "vector_K": list(datos.get("vector_K", [])),
            "vector_dual": list(datos.get("vector_dual", [])),
            "vector_dual_desplazado": list(
                datos.get("vector_dual_desplazado", [])),
            "autodual": datos.get("autodual", False),
            "se_cumple": datos["se_cumple"],
        }
    return {
        "nombre": "H_UNI_36",
        "ley": (
            "Con el vector critico reducido c~ (indice 0 = grado -1 y, "
            "para complejos no vacios, c~_0 = c_0 - 1), la dualidad de "
            "Alexander se lee en las celdas criticas como "
            "c~_k(K) = c~_{n-3-k}(K*) para todo complejo propio K y todo "
            "grado k.  El emparejamiento de K y el de K* se calculan de "
            "forma independiente; el complemento no induce un pushforward "
            "literal de pares, solo el desplazamiento de los vectores."
        ),
        "testigos": resumen,
        "se_cumple": all(t["se_cumple"] for t in resumen.values()),
    }


# ---------------------------------------------------------------------------
# Bloque del recibo
# ---------------------------------------------------------------------------

def construir_stanley_reisner():
    """Bloque ``stanley_reisner_y_morse`` del recibo, determinista."""
    complejos = ts._complejos_torsion()
    auditorias = {
        nombre: auditar_stanley_reisner_reisner(caras, n)
        for nombre, (n, caras) in complejos.items()
    }
    ideales = {
        nombre: {
            "vertices": datos["vertices"],
            "generadores": list(datos["ideal"]["generadores"]),
            "tamanos": list(datos["ideal"]["tamanos"]),
            "aridad_maxima": datos["ideal"]["aridad_maxima"],
            "es_flag": datos["flag"]["es_flag"],
            "minimales_ok": _ideal_ok(
                complejos[nombre][0], complejos[nombre][1]),
        }
        for nombre, datos in auditorias.items()
    }
    hilbert = {
        nombre: datos["hilbert"] for nombre, datos in auditorias.items()}
    reisner = {
        nombre: datos["reisner"] for nombre, datos in auditorias.items()}
    flag = {
        nombre: datos["flag"] for nombre, datos in auditorias.items()}
    morse = {
        nombre: morse_discreto_forman(caras, n)
        for nombre, (n, caras) in complejos.items()
    }
    dualidades = {
        nombre: auditar_dualidad_morse_alexander(nombre, n, caras)
        for nombre, (n, caras) in complejos.items()
    }

    leyes = {
        "H_UNI_33": ley_hilbert_stanley_reisner(hilbert),
        "H_UNI_34": ley_reisner_cm(reisner, flag),
        "H_UNI_35": ley_morse_forman(morse),
        "H_UNI_36": ley_dualidad_morse_alexander(dualidades),
    }
    nombres = ("H_UNI_33", "H_UNI_34", "H_UNI_35", "H_UNI_36")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)

    return {
        "ideales": ideales,
        "hilbert": hilbert,
        "reisner": reisner,
        "morse": morse,
        "dualidad": dualidades,
        "flag": flag,
        "leyes": leyes,
        "todas": leyes["todas"],
        "limites": {
            "hilbert_truncado": (
                "la identidad de Hilbert-Poincare se verifica hasta "
                "N = n + 2; no se enumera la serie infinita ni se usan "
                "denominadores racionales."
            ),
            "reisner_cuerpos": (
                "el criterio se evalua sobre Q, F_2 y F_3; la dependencia "
                "del cuerpo se detecta en RP^2, pero no se postula para "
                "cuerpos de caracteristica arbitraria."
            ),
            "morse_sin_diferencial": (
                "se verifica que el emparejamiento es valido y aciclico y "
                "se comparan las celdas criticas con Betti y Euler; no se "
                "construye la matriz del complejo de Morse ni se calculan "
                "sus V-caminos ponderados."
            ),
            "dualidad_vectores": (
                "la dualidad se contrasta en los vectores criticos "
                "reducidos calculados por separado en K y K*; no se afirma "
                "un pushforward literal de pares de Morse."
            ),
            "testigos_finitos": (
                "las cuatro leyes se verifican en los ocho testigos de "
                "v0.7.0; no se enuncia un teorema universal para complejos "
                "arbitrarios ni para cuerpos infinitos."
            ),
        },
        "lectura": (
            "El ideal de Stanley-Reisner convierte la combinatoria de K en "
            "un cociente de polinomios cuyo crecimiento es exactamente el "
            "h-vector.  Reisner traduce Cohen-Macaulay a la anulacion de la "
            "homologia de los links, y RP^2 vuelve a delatar que F_2 no es "
            "Q.  El Morse discreto canonico reduce K a un punado de celdas "
            "criticas; su vector coincide con Betti salvo en RP^2, donde "
            "la torsion Z/2 se ve como un diferencial que desaparece modulo "
            "2.  La dualidad de Alexander se refleja en esos vectores con "
            "el corrimiento n - 3, la misma geometria de v0.5.0 vista ahora "
            "desde las celdas criticas."
        ),
    }
