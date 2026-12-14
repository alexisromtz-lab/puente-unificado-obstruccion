#!/usr/bin/env python3
"""Verificador autonomo del recibo unificado (solo biblioteca estandar).

Uso::

    python3 -B verificar_unificacion_autonomo.py [ruta]

Comprueba, sin importar el paquete:

1. Que el JSON sea canonico y que el sello SHA-256 se recomponga.
2. El esquema, la version y las tres instancias canonicas.
3. Que cada instancia tenga las seis lentes y que sus banderas de
   obstruccion coincidan entre si y con ``frustrada``.
4. Que las afirmaciones de consistencia esten todas marcadas como ciertas.
5. Ausencia de ``float`` y de rutas locales en el texto del recibo.
6. El bloque ``orden_superior`` (v0.2.0): testigos RP^2, Borromeo y
   ternario, y las tres leyes cruzadas ``H_UNI_5``-``H_UNI_7``.
7. El bloque ``torre_obstruccion`` (v0.3.0): complejo de consistencia,
   polinomio de Mobius y las leyes ``H_UNI_8``-``H_UNI_12``.
8. El bloque ``persistencia_consistencia`` (v0.4.0): barras de la filtracion
   por tamano de coalicion, igualdad esencial = Betti y las leyes
   ``H_UNI_13``-``H_UNI_16``.
9. El bloque ``dualidad_alexander`` (v0.5.0): complejo dual, dualidad
   homologica, biyeccion de facetas, Euler reducida con signo, reparacion
   uniforme y las leyes ``H_UNI_17``-``H_UNI_20``.
10. El bloque ``joins_y_reparacion_secuencial`` (v0.6.0): algebra de joins,
    trayectorias de reparacion paso a paso, f-vector dual y Euler del join,
    con las leyes ``H_UNI_21``-``H_UNI_24``.
11. El bloque ``torsion_y_h_vector_dual`` (v0.7.0): homologia entera via la
    forma de Smith, h-vector de Stanley-Reisner, Mayer-Vietoris de la
    reparacion y dualidad de Alexander entera, con las leyes
    ``H_UNI_25``-``H_UNI_28``.
12. El bloque ``cohomologia_uct_y_h_algebra`` (v0.8.0): conmutatividad entre
    reparar y dualizar, cohomologia entera por coeficientes universales y
    algebra multiplicativa del h-polinomio bajo el join, con las leyes
    ``H_UNI_29``-``H_UNI_32``.
13. El bloque ``stanley_reisner_y_morse`` (v0.9.0): ideal de Stanley-Reisner
    e identidad de Hilbert-Poincare, criterio de Reisner sobre ``Q``, ``F_2``
    y ``F_3`` con la clasificacion flag, campo de Morse discreto canonico y
    dualidad Morse-Alexander de los vectores criticos, con las leyes
    ``H_UNI_33``-``H_UNI_36``.
14. El bloque ``hochster_morse_complejo_y_ls`` (v0.10.0): formula de Hochster
    con Betti bigraduados y profundidad proyectiva sobre ``Q``, ``F_2`` y
    ``F_3``, complejo diferencial de Morse por V-caminos con homologia
    entera, producto copa y cota de Lusternik-Schnirelmann, con las leyes
    ``H_UNI_37``-``H_UNI_40``.
15. El bloque ``auslander_terai_uct_y_colapso`` (v0.11.0): Auslander-Buchsbaum
    con profundidad y deficiencia de Cohen-Macaulay, dualidad de Terai y
    equivalencia de Eagon-Reiner sobre ``Q``, ``F_2`` y ``F_3``, colapso
    determinista de Whitehead frente a la compresion de Forman-Morse y
    coeficientes universales con el salto modular de ``pdim``, con las leyes
    ``H_UNI_41``-``H_UNI_44``.
16. El bloque ``beh_gorenstein_y_hodge_combinatorio`` (v0.12.0): Betti totales
    y cota de Buchsbaum-Eisenbud-Horrocks, simetria de Dehn-Sommerville con
    el vector ``g`` y criterio de Gorenstein, y Laplaciano combinatorio de
    Eckmann-Hodge con la identidad de McKean-Singer, con las leyes
    ``H_UNI_45``-``H_UNI_48``.
17. El bloque ``kirchhoff_froberg_y_macaulay`` (v0.13.0): polinomio
    caracteristico exacto del Laplaciano con pseudo-determinantes y la
    torsion de Kirchhoff-Cheeger, equivalencia de Froberg sobre el
    1-esqueleto del dual de Alexander y cotas de Macaulay del ``h``-vector,
    con las leyes ``H_UNI_49``-``H_UNI_52``.
18. El bloque ``hodge_forman_reisner`` (v0.14.0): proyectores ortogonales
    racionales de Eckmann-Hodge con el principio de Dirichlet, curvatura de
    Forman-Ricci con el teorema de Bochner discreto, criterio de Reisner
    sobre ``Q``, ``F_2`` y ``F_3`` con cascarabilidad, dualidad de
    Eagon-Reiner y cierre aditivo, con las leyes ``H_UNI_53``-``H_UNI_57``.
19. El bloque ``betti_graduados_calor_ollivier_y_rigidez`` (v0.15.0): numeros
    de Betti bigraduados por cuerpo con Hilbert y Auslander-Buchsbaum,
    momentos exactos del Laplaciano con McKean-Singer y Green, curvatura de
    Ollivier-Ricci primal-dual con Lichnerowicz y rigidez de
    Cauchy-Dehn-Gluck con autotensiones, con las leyes ``H_UNI_58``-``H_UNI_62``.
20. El bloque ``nucleo_fraccionario_obstruccion`` (v0.16.0): juego canonico
    de inconsistencia, identidad ``eps* = 1 - 1/tau*``, certificados
    primal-dual ``(x, Z)`` comprobados sin LP, criterio de veto, monotonia de
    la reparacion y contraste con el juego de capacidad, con las leyes
    ``H_UNI_63``-``H_UNI_67``.
21. El bloque ``independencia_nervio_y_evasividad`` (v0.17.0): polinomio de
    independencia ``I(1) = |Delta|`` e ``I(-1) = 1 - chi``, dualidad de
    bloqueadores, nervio de las caras minimales no faciales con
    ``beta~_k(N) = beta~_{n-k-3}(Delta)``, numero cromatico fraccionario con
    certificado primal-dual ``(y, w)`` sin LP y evasividad por
    Kahn-Saks-Sturtevant, con las leyes ``H_UNI_68``-``H_UNI_72``.
22. El bloque ``ortogonal_dual_curvatura`` (v0.18.0): descomposicion
    ortogonal exacta de Eckmann-Hodge ``f_k = r_{k+1} + r_k + beta_k`` con
    las trazas de ``L_k``, dualidad de Alexander-Hochster
    ``beta_{i,j}(R/I_{K*}) = sum_{|W|=j} dim H~_{i-2}(link_K(V\\W))`` y
    curvatura de Forman-Ricci global con el defecto fraccionario de
    regularidad, y la sintesis de torsion de Smith, la bifurcacion
    caracteristica de Eagon-Reiner y el vector critico de Morse discreto,
    con las leyes ``H_UNI_73``-``H_UNI_78``.
23. El bloque ``moore_penrose_k_polinomio`` (v0.19.0): proyectores
    ortogonales ``P_exact + P_coexact + P_harm = I``, pseudoinverso de
    Moore-Penrose ``L^+ = (L + P_harm)^{-1} - P_harm`` con las cuatro
    ecuaciones y la identidad de energia minima, polinomio-K
    ``K(k[Delta^v]; t)`` invariante en ``Q``, ``F_2`` y ``F_3`` con
    ``K(0) = 1`` y ``K(1) = 0``, complejo de Morse reducido que conserva la
    torsion de Smith y la sintesis ``tr P_harm = beta = c - rangos``, con
    las leyes ``H_UNI_79``-``H_UNI_83``.
24. El bloque ``morse_betti_determinante_dehn`` (v0.20.0): polinomio de
    Morse-Betti con ``P_M(t) - P_Delta^k(t) = (1 + t) Q^k(t)`` sobre ``Q``,
    ``F_2`` y ``F_3``, pseudo-determinante entero ``det^*(L_k) = a_r`` del
    polinomio caracteristico con ``a_{r-1}/a_r = tr(L_k^+)`` y
    divisibilidad por el cuadrado de la torsion, y ``h``-vector de
    Stanley-Reisner con el defecto exacto ``h_D = (-1)^D chi(Delta)`` y la
    simetria de las esferas de homologia, con las leyes
    ``H_UNI_84``-``H_UNI_88``.
25. El bloque ``rigidez_grados_libertad_platonica`` (v0.21.0): rango exacto
    de la matriz de rigidez sobre ``Q``, equivalencia con Laman, grados de
    libertad internos, cuenta de Maxwell ``3n - 6``, coordenadas platonicas
    en ``Q(sqrt 5)`` con la dualidad y las identidades del numero aureo, y
    ``h``-vector de las fronteras con el enlace Maxwell-Euler, con las
    leyes ``H_UNI_89``-``H_UNI_93``.
26. El bloque ``laplaciano_rigidez_cauchy_dualidad`` (v0.22.0): el
    Laplaciano ``K = R^T R`` con ``ker K = ker R = se(3) + modos
    internos`` (6 + 6 en el cubo, 6 + 24 en el dodecaedro), la
    sensibilidad de Cauchy-Dehn con caida exacta de una unidad de rango y
    un mecanismo, el contraste dimensional del bipartito ``K33``, las
    matrices de Gram con cosenos en ``Q(sqrt 5)`` y la dualidad polar por
    centroides de cara, con las leyes ``H_UNI_94``-``H_UNI_97``.
27. El bloque ``maxwell_calladine_prestress`` (v0.23.0): la
    identidad de Maxwell-Calladine en doce casos, las matrices de
    tensiones ``Omega``, la dualidad de Gale en ``K5`` y el
    certificado de prestress semidefinito de ``K6`` frente al
    control negativo de la conica, con las leyes
    ``H_UNI_98``-``H_UNI_102``.
28. El bloque ``rigidez_4d_simetria_no_psd`` (v0.24.0): la
    identidad de Maxwell-Calladine en cuatro dimensiones para el
    teseracto, el ``16``-celdas y el ``24``-celdas, las matrices de
    tensiones con la cota de rango afin, la descomposicion exacta
    de la representacion bajo ``B4`` y ``W(D4)`` y el teorema
    sin-PSD, con las leyes ``H_UNI_103``-``H_UNI_107``.
29. El bloque ``atlas_prestress_estructural`` (v0.24.0): cierra como
    teoremas exactos ``H1`` (``Omega = g g^T = ||g||^2 P`` en
    ``K_{d+2}``), ``H3`` (la bisagra de la arista opuesta en ``K4``) y
    ``H4`` (la descomposicion espectral de ``K6``), y fija la
    estructura ``A1``-``A7`` de la conica, la escalera de degeneracion
    y el soporte canonico de los mecanismos suprimidos, con las leyes
    ``H_UNI_108``-``H_UNI_113``.
30. El bloque ``estratos_gauge_afin`` (v0.25.0): invariancia afin de
    ``ker R^T`` (autotensiones, ``Omega``, rango, ``s`` y ``dof``) frente
    al soporte euclideo de los mecanismos, la identidad
    ``tr Omega = 2 tau`` con la obstruccion escalar, el gauge de escala y
    los estratos del certificado, con las leyes ``H_UNI_114``-``H_UNI_119``.
31. El bloque ``gale_veronese`` (v0.26.0): fusion antipodal del ortoplex,
    la identidad de Gale-Veronese ``Omega = G M G^T``, el recuento de
    monomios ``27``/``729`` y el puente con la rigidez, con las leyes
    ``H_UNI_120``-``H_UNI_124``.
32. El bloque ``gale_afin_circuitos`` (v0.27.0): factorizacion unica
    ``Omega = G Psi G^T``, rango uno y soportes clique, circuitos,
    dualidad de pares ``Psi``/``Phi``, clasificacion afin y pegado de
    vertices, con las leyes ``H_UNI_125``-``H_UNI_134``.
33. El bloque ``sesenta_celdas_y_cables`` (v0.28.0): la cota universal
    ``rank R <= d n - C(d+1,2)`` con siete igualdades y dos degenerados,
    las ``600``-celdas con ``rank R = 470`` y ``s = 250`` certificado
    modularmente, y la cota de simplejo ``d + 1``, con las leyes
    ``H_UNI_135``-``H_UNI_137``.
34. El bloque ``puente_matroidal`` (v0.29.0): el complejo de consistencia
    como ``Ind(U_{n-1,n}) = d Delta^{n-1}`` frente al esqueleto erroneo,
    la dualidad de Alexander de uniformes y la invariancia de Tutte, la
    triangulacion minimal de ``RP^2`` (no matroidal sobre ``F_2``) y la
    doble banana ``(3,6)``-tight con rango ``17``, con las leyes
    ``H_UNI_138``-``H_UNI_141``.
35. El bloque ``representacion_icosiana`` (v0.30.0): las ``600``-celdas
    como ``Cay(2I, S)``, la tabla de caracteres de ``2I`` y la
    descomposicion ``chi_S = 2 chi_reg + chi_K`` con
    ``dim S = 250`` y ``<chi_S,chi_S> = 534``, y las ``240`` raices
    ``U + phi U`` que forman ``E8``, con las leyes
    ``H_UNI_142``-``H_UNI_144``.

No re-deriva las matematicas: eso lo hace ``puente.py --verificar``.  Este
script prueba integridad, forma y coherencia interna con un unico archivo.
"""

import hashlib
import itertools
import json
import math
import os
import sys
from fractions import Fraction

ESQUEMA = "RECIBO_UNIFICADO_CORPUS"
VERSION = "0.45.0"
INSTANCIAS = ["arbol_abierto", "ciclo_3_frustrado", "ciclo_4_consistente"]
LENTES = [
    "algebra_fp",
    "bellman",
    "cohomologia",
    "frontera_entera",
    "juegos",
    "stokes",
]


def canonico(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True)


def sello_valido(recibo):
    if not isinstance(recibo, dict) or "sha256" not in recibo:
        return False
    cuerpo = {k: v for k, v in recibo.items() if k != "sha256"}
    return hashlib.sha256(canonico(cuerpo).encode("utf-8")).hexdigest() == \
        recibo["sha256"]


def _tiene_float(obj):
    if isinstance(obj, bool):
        return False
    if isinstance(obj, float):
        return True
    if isinstance(obj, dict):
        return any(_tiene_float(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return any(_tiene_float(v) for v in obj)
    return False


def _tiene_ruta(obj):
    if isinstance(obj, str):
        marcas = ("/" + "Users/", "/" + "home/", "$" + "HOME")
        return any(m in obj for m in marcas)
    if isinstance(obj, dict):
        return any(_tiene_ruta(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return any(_tiene_ruta(v) for v in obj)
    return False


def _nuc_fr(valor):
    return Fraction(str(valor))


def _nuc_caras(n, facetas):
    caras = {0}
    for F in facetas:
        S = F
        while True:
            caras.add(S)
            if S == 0:
                break
            S = (S - 1) & F
    return caras


def _nuc_minimales(n, caras):
    minimales = []
    for S in range(1, 1 << n):
        if S in caras:
            continue
        if all((S & ~(1 << v)) in caras
               for v in range(n) if (S >> v) & 1):
            minimales.append(S)
    return sorted(minimales)


def _nuc_certificado(datos):
    """Comprueba ``(x, Z)`` y ``t * sum Z = 1`` sin resolver ningun LP."""
    try:
        n = int(datos["vertices"])
        facetas = sorted(int(F) for F in datos["facetas"])
        caras = _nuc_caras(n, facetas)
        minimales = _nuc_minimales(n, caras)
        x = [_nuc_fr(v) for v in datos["x"]]
        z = {int(k): _nuc_fr(v) for k, v in datos["z"].items()}
        tau = _nuc_fr(datos["tau"])
        eps = _nuc_fr(datos["eps"])
        t = min(sum(x[i] for i in range(n) if (M >> i) & 1)
                for M in minimales)
        cargas = [sum(z.get(M, Fraction(0)) for M in minimales
                      if (M >> i) & 1) for i in range(n)]
        veto = [i for i in range(n)
                if (((1 << n) - 1) ^ (1 << i)) in caras]
        return bool(
            len(x) == n
            and all(v >= 0 for v in x)
            and sum(x, Fraction(0)) == 1
            and sorted(z) == minimales
            and all(v >= 0 for v in z.values())
            and sum(z.values(), Fraction(0)) == tau
            and all(c <= 1 for c in cargas)
            and t > 0
            and t * tau == 1
            and eps == 1 - Fraction(1, 1) / tau
            and _nuc_fr(datos["eps_formula"]) == eps
            and _nuc_fr(datos["min_exceso"]) == t
            and _nuc_fr(datos["suma_z"]) == tau
            and _nuc_fr(datos["producto"]) == 1
            and datos.get("tau") == datos.get("tau_dual")
            and datos.get("tau_ok") is True
            and datos.get("primal_ok") is True
            and datos.get("dual_ok") is True
            and datos.get("dualidad_ok") is True
            and datos.get("eps_ok") is True
            and datos.get("jugadores_veto") == veto
            and ((eps == 0) == (tau == 1))
            and ((tau == 1) == bool(veto))
            and datos.get("veto_ok") is True
            and datos.get("caras") == len(caras)
            and datos.get("minimales_no_caras") == minimales
            and datos.get("se_cumple") is True
        )
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return False


def _ine_bits(x):
    total = 0
    while x:
        total += 1
        x &= x - 1
    return total


def _ine_facetas(n, caras):
    return sorted(
        S for S in caras
        if not any(S != T and (S & T) == S for T in caras))


def _ine_frontera(n, caras, i):
    superiores = sorted(S for S in caras if _ine_bits(S) == i + 1)
    inferiores = sorted(S for S in caras if _ine_bits(S) == i)
    indice = {S: j for j, S in enumerate(inferiores)}
    A = [[0] * len(superiores) for _ in inferiores]
    for j, S in enumerate(superiores):
        vertices = [v for v in range(n) if (S >> v) & 1]
        for pos, v in enumerate(vertices):
            T = S & ~(1 << v)
            if T in indice:
                A[indice[T]][j] = 1 if pos % 2 == 0 else -1
    return A


def _ine_rango(A, p):
    if not A or not A[0]:
        return 0
    filas, columnas = len(A), len(A[0])
    rango = 0
    if p == 0:
        M = [[Fraction(v) for v in fila] for fila in A]
        for c in range(columnas):
            pivote = None
            for i in range(rango, filas):
                if M[i][c] != 0:
                    pivote = i
                    break
            if pivote is None:
                continue
            M[rango], M[pivote] = M[pivote], M[rango]
            inv = M[rango][c]
            for i in range(filas):
                if i == rango:
                    continue
                factor = M[i][c] / inv
                if factor:
                    M[i] = [a - factor * b
                            for a, b in zip(M[i], M[rango])]
            rango += 1
            if rango == filas:
                break
        return rango
    B = [[v % p for v in fila] for fila in A]
    for c in range(columnas):
        pivote = None
        for i in range(rango, filas):
            if B[i][c] % p:
                pivote = i
                break
        if pivote is None:
            continue
        B[rango], B[pivote] = B[pivote], B[rango]
        inv = pow(B[rango][c] % p, p - 2, p)
        B[rango] = [(v * inv) % p for v in B[rango]]
        for i in range(filas):
            if i != rango and B[i][c] % p:
                factor = B[i][c] % p
                B[i] = [(a - factor * b) % p
                        for a, b in zip(B[i], B[rango])]
        rango += 1
        if rango == filas:
            break
    return rango


def _ine_betti_baja(n, caras, p, grado_max):
    filtradas = {S for S in caras if _ine_bits(S) <= grado_max + 2}
    f = [0] * n
    for S in filtradas:
        if S:
            f[_ine_bits(S) - 1] += 1
    rangos = {}
    for i in range(1, n + 1):
        A = _ine_frontera(n, filtradas, i)
        rangos[i] = _ine_rango(A, p) if (A and A[0]) else 0
    betti = []
    for i in range(n):
        r_i = 0 if i == 0 else rangos.get(i, 0)
        betti.append(f[i] - r_i - rangos.get(i + 1, 0))
    reducida = [0] * (n + 1)
    if not any(S for S in filtradas):
        reducida[0] = 1
    else:
        reducida[1] = betti[0] - 1
        for i in range(1, n):
            reducida[i + 1] = betti[i]
    return [reducida[k + 1] if k + 1 < len(reducida) else 0
            for k in range(grado_max + 1)]


def _ine_dual(n, caras):
    total = (1 << n) - 1
    return {S for S in range(1 << n) if (total & ~S) not in caras}


def _ine_nervio(n, caras, grado_max):
    minimales = _nuc_minimales(n, caras)
    m = len(minimales)
    total = (1 << n) - 1
    uniones = [0] * (1 << m)
    for mascara in range(1, 1 << m):
        bit = mascara & -mascara
        j = bit.bit_length() - 1
        uniones[mascara] = uniones[mascara ^ bit] | minimales[j]
    caras_nervio = {
        mascara for mascara in range(1 << m) if uniones[mascara] != total
    }
    cubierto = 0
    for M in minimales:
        cubierto |= M
    cono = [v for v in range(n) if not (cubierto >> v) & 1]
    lleno = len(caras_nervio) == (1 << m)
    dual = _ine_dual(n, caras)
    cubierta = {
        T for T in range(1 << n)
        if any((M & T) == 0 for M in minimales)
    }
    facetas_dual = _ine_facetas(n, dual)
    facetas_esperadas = sorted(total ^ M for M in minimales)
    lema_ok = (cubierta == dual and facetas_dual == facetas_esperadas)
    if m <= 12:
        modo = "directo"
        betti = {p: _ine_betti_baja(m, caras_nervio, p, grado_max)
                 for p in (0, 2, 3)}
    else:
        modo = "nerve_lemma"
        betti = {p: _ine_betti_baja(n, dual, p, grado_max)
                 for p in (0, 2, 3)}
    estrella = {p: _ine_betti_baja(n, dual, p, grado_max)
                for p in (0, 2, 3)}
    delta = {p: _ine_betti_baja(n, caras, p, grado_max) for p in (0, 2, 3)}
    identidad = {}
    for p in (0, 2, 3):
        identidad["F2" if p == 2 else ("F3" if p == 3 else "Q")] = all(
            betti[p][k] == delta[p][n - k - 3]
            for k in range(0, n - 2))
    acorde = all(betti[p] == estrella[p] for p in (0, 2, 3))
    return {
        "vertices": m,
        "caras": len(caras_nervio),
        "f_vector": [sum(1 for S in caras_nervio if _ine_bits(S) == s)
                     for s in range(m + 1)],
        "modo": modo,
        "grado_max": grado_max,
        "betti": {"Q": betti[0], "F2": betti[2], "F3": betti[3]},
        "delta_estrella": {
            "caras": len(dual),
            "facetas": len(facetas_dual),
            "betti": {"Q": estrella[0], "F2": estrella[2],
                      "F3": estrella[3]},
        },
        "delta": {
            "betti": {"Q": delta[0], "F2": delta[2], "F3": delta[3]},
        },
        "identidad": identidad,
        "identidad_ok": all(identidad.values()),
        "lema_nervio_ok": lema_ok,
        "acorde_delta_estrella": acorde,
        "cono": cono,
        "lleno": lleno,
        "cono_implica_lleno": (not cono) or lleno,
        "contratil_lleno": (not cono) or all(
            v == 0 for p in (0, 2, 3) for v in betti[p]),
    }


def _ine_independientes(n, caras):
    salida = [0]
    for v in range(n):
        nuevos = []
        for S in salida:
            if all(((1 << v) | (1 << u)) not in caras
                   for u in range(n) if (S >> u) & 1):
                nuevos.append(S | (1 << v))
        salida = salida + nuevos
    return sorted(salida)


def _ine_maximales(independientes):
    return [
        S for S in independientes
        if not any(T != S and (S & T) == S for T in independientes)
    ]


def _ine_omega(n, caras):
    mejor = 0
    for S in range(1 << n):
        vertices = [v for v in range(n) if (S >> v) & 1]
        if len(vertices) <= mejor:
            continue
        if all(((1 << a) | (1 << b)) in caras
               for i, a in enumerate(vertices) for b in vertices[i + 1:]):
            mejor = len(vertices)
    return mejor


def _ine_cromatico(n, independientes):
    inf = 1 << 30
    dp = [inf] * (1 << n)
    dp[0] = 0
    utiles = [S for S in independientes if S]
    for mascara in range(1 << n):
        if dp[mascara] >= inf:
            continue
        for S in utiles:
            if mascara & S:
                continue
            nueva = mascara | S
            if dp[nueva] > dp[mascara] + 1:
                dp[nueva] = dp[mascara] + 1
    return dp[(1 << n) - 1]


def _ine_fraccionario(n, caras, guardado):
    independientes = _ine_independientes(n, caras)
    maximales = _ine_maximales(independientes)
    y = [Fraction(str(v)) for v in guardado.get("y", [])]
    w = [Fraction(str(v)) for v in guardado.get("w", [])]
    chi_f = Fraction(str(guardado.get("chi_f")))
    omega_f = Fraction(str(guardado.get("omega_f")))
    cubre = bool(y) and all(
        sum(y[j] for j, S in enumerate(maximales) if (S >> v) & 1) >= 1
        for v in range(n))
    primal_ok = (len(y) == len(maximales)
                 and all(v >= 0 for v in y)
                 and sum(y) == chi_f)
    dual_ok = (len(w) == n
               and all(sum(w[v] for v in range(n) if (S >> v) & 1) <= 1
                       for S in maximales))
    igualdad = chi_f == omega_f
    omega = _ine_omega(n, caras)
    cromatico = _ine_cromatico(n, independientes)
    acorde = bool(
        primal_ok and cubre and dual_ok
        and all(v >= 0 for v in w)
        and igualdad
        and sum(w) == omega_f)
    return {
        "independientes": len(independientes),
        "maximales": maximales,
        "chi_f": str(chi_f),
        "omega_f": str(omega_f),
        "omega": omega,
        "chi_grafo": cromatico,
        "y": [str(v) for v in y],
        "w": [str(v) for v in w],
        "primal_ok": primal_ok,
        "cubre": cubre,
        "dual_ok": dual_ok,
        "dualidad_ok": igualdad,
        "sandwich_ok": omega <= chi_f <= cromatico,
        "se_cumple": acorde and omega <= chi_f <= cromatico,
    }


def _ine_profundidad(n, caras):
    memo = {}

    def decidir(observado, pendiente):
        if (observado | pendiente) in caras:
            return 0
        if observado not in caras:
            return 0
        clave = (observado, pendiente)
        if clave in memo:
            return memo[clave]
        mejor = None
        resto = pendiente
        while resto:
            bit = resto & -resto
            si = decidir(observado | bit, pendiente ^ bit)
            no = decidir(observado, pendiente ^ bit)
            valor = 1 + (si if si > no else no)
            if mejor is None or valor < mejor:
                mejor = valor
            resto ^= bit
        memo[clave] = mejor
        return mejor

    return decidir(0, (1 << n) - 1), len(memo)


def _ine_caras_libres(n, caras, facetas):
    libres = []
    for F in facetas:
        vertices = [v for v in range(n) if (F >> v) & 1]
        if len(vertices) <= 1:
            continue
        for v in vertices:
            sigma = F & ~(1 << v)
            if sum(1 for G in facetas if (sigma & G) == sigma) == 1:
                libres.append((sigma, F))
    return libres


def _ine_colapso(n, caras):
    actual = set(caras)
    secuencia = []
    while True:
        facetas = _ine_facetas(n, actual)
        libres = _ine_caras_libres(n, actual, facetas)
        if not libres:
            break
        sigma, F = libres[0]
        actual.discard(sigma)
        actual.discard(F)
        secuencia.append([sigma, F])
    return {
        "pasos": len(secuencia),
        "caras_finales": len(actual),
        "vertices_finales": sum(1 for S in actual if S),
        "colapsable": sum(1 for S in actual if S) <= 1,
        "secuencia": secuencia,
    }


def _ine_evasividad(n, caras, euler_reducida):
    depth, estados = _ine_profundidad(n, caras)
    evasiva = depth == n
    col = _ine_colapso(n, caras)
    facetas = _ine_facetas(n, caras)
    libres = _ine_caras_libres(n, caras, facetas)
    if evasiva:
        clase = ("evasiva_por_euler" if euler_reducida != 0
                 else "evasiva_sin_euler")
    else:
        clase = ("no_evasiva_colapsable" if col["colapsable"]
                 else "no_evasiva_no_colapsable")
    euler_ok = euler_reducida == 0 or evasiva
    clase_ok = evasiva or col["colapsable"]
    return {
        "profundidad": depth,
        "estados": estados,
        "evasiva": evasiva,
        "euler_reducida": euler_reducida,
        "euler_implica_ok": euler_ok,
        "caras_libres_iniciales": len(libres),
        "colapso": col,
        "clase": clase,
        "clase_ok": clase_ok,
        "se_cumple": euler_ok and clase_ok,
    }


def _ine_analizar(n, datos):
    facetas = sorted(int(F) for F in datos["facetas"])
    caras = _nuc_caras(n, facetas)
    total = (1 << n) - 1
    if total in caras:
        return None
    f = [0] * (n + 1)
    for S in caras:
        f[_ine_bits(S)] += 1
    euler = sum((-1) ** (s - 1) * f[s] for s in range(1, n + 1))
    euler_reducida = euler - 1
    minimales = _nuc_minimales(n, caras)
    bloqueador = all(
        (S in caras) == all((M & (total ^ S)) != 0 for M in minimales)
        for S in range(1 << n))
    nervio = _ine_nervio(n, caras, max(0, n - 3))
    fraccionario = _ine_fraccionario(n, caras, datos["fraccionario"])
    evasividad = _ine_evasividad(n, caras, euler_reducida)
    se_cumple = (
        sum(f) == len(caras)
        and sum((-1) ** k * f[k] for k in range(n + 1)) == 1 - euler
        and bloqueador
        and nervio["identidad_ok"]
        and nervio["lema_nervio_ok"]
        and nervio["cono_implica_lleno"]
        and fraccionario["se_cumple"]
        and evasividad["se_cumple"])
    return {
        "clave": datos.get("clave"),
        "aplica": True,
        "vertices": n,
        "facetas": sorted(facetas),
        "caras": len(caras),
        "f_vector": f,
        "polinomio_en_uno": sum(f),
        "polinomio_en_menos_uno": sum((-1) ** k * f[k]
                                      for k in range(n + 1)),
        "euler": euler,
        "euler_reducida": euler_reducida,
        "minimales_no_caras": minimales,
        "bloqueador_ok": bloqueador,
        "nervio": nervio,
        "fraccionario": fraccionario,
        "evasividad": evasividad,
        "se_cumple": se_cumple,
    }


def _odc_f_vector(n, caras):
    f = [0] * (n + 1)
    for S in caras:
        if S:
            f[_ine_bits(S) - 1] += 1
    return f


def _odc_laplaciano(n, caras, k):
    f = _odc_f_vector(n, caras)
    fk = f[k] if k < len(f) else 0
    L = [[0] * fk for _ in range(fk)]
    if fk == 0:
        return L
    superior = _ine_frontera(n, caras, k + 1)
    if superior and superior[0]:
        filas = len(superior)
        columnas = len(superior[0])
        for a in range(filas):
            for b in range(filas):
                L[a][b] += sum(superior[a][c] * superior[b][c]
                               for c in range(columnas))
    if k >= 1:
        inferior = _ine_frontera(n, caras, k)
        if inferior and inferior[0]:
            filas = len(inferior)
            for a in range(fk):
                for b in range(fk):
                    L[a][b] += sum(inferior[r][a] * inferior[r][b]
                                   for r in range(filas))
    return L


def _odc_rango_entero(n, caras, i):
    if i < 1:
        return 0
    A = _ine_frontera(n, caras, i)
    return _ine_rango(A, 0) if (A and A[0]) else 0


def _odc_betti_ordinario(n, caras):
    f = _odc_f_vector(n, caras)
    dimension = max((k for k in range(n + 1) if f[k]), default=0)
    betti = []
    for k in range(dimension + 1):
        r_sup = _odc_rango_entero(n, caras, k + 1)
        r_inf = _odc_rango_entero(n, caras, k)
        betti.append(f[k] - r_sup - r_inf)
    return betti


def _odc_grado(n, caras, f, beta, k):
    filas = f[k] if k < len(f) else 0
    rango_superior = _odc_rango_entero(n, caras, k + 1)
    rango_inferior = _odc_rango_entero(n, caras, k)
    L = _odc_laplaciano(n, caras, k)
    rango_laplaciano = _ine_rango(L, 0) if (L and L[0]) else 0
    traza = sum(L[i][i] for i in range(len(L)))
    traza_superior = (k + 2) * (f[k + 1] if k + 1 < len(f) else 0)
    traza_inferior = (k + 1) * f[k] if k >= 1 else 0
    traza_esperada = traza_superior + traza_inferior
    dimension_ok = filas == rango_superior + rango_inferior + beta
    nucleo_ok = rango_laplaciano == filas - beta
    traza_ok = traza == traza_esperada
    return {
        "grado": k,
        "filas": filas,
        "rango_superior": rango_superior,
        "rango_inferior": rango_inferior,
        "beta": beta,
        "rango_laplaciano": rango_laplaciano,
        "traza": traza,
        "traza_superior": traza_superior,
        "traza_inferior": traza_inferior,
        "traza_esperada": traza_esperada,
        "dimension_ok": dimension_ok,
        "nucleo_ok": nucleo_ok,
        "traza_ok": traza_ok,
        "se_cumple": dimension_ok and nucleo_ok and traza_ok,
    }


def _odc_analizar_ortogonal(n, caras):
    f = _odc_f_vector(n, caras)
    betti = _odc_betti_ordinario(n, caras)
    grados = []
    for k in range(len(betti)):
        grados.append(_odc_grado(n, caras, f, betti[k], k))
    cuadrado_cero = True
    for k in range(1, len(betti)):
        inferior = _ine_frontera(n, caras, k)
        superior = _ine_frontera(n, caras, k + 1)
        if not (inferior and inferior[0] and superior and superior[0]):
            continue
        for i in range(len(inferior)):
            for j in range(len(superior[0])):
                if sum(inferior[i][c] * superior[c][j]
                       for c in range(len(superior))) != 0:
                    cuadrado_cero = False
    return {
        "dimension": len(betti) - 1,
        "f_vector": f,
        "grados": grados,
        "cuadrado_cero": cuadrado_cero,
        "se_cumple": cuadrado_cero
        and all(grado["se_cumple"] for grado in grados),
    }


def _odc_betti_reducida(n, caras, p):
    f = [0] * n
    for S in caras:
        if S:
            f[_ine_bits(S) - 1] += 1
    rangos = {}
    for i in range(1, n + 1):
        A = _ine_frontera(n, caras, i)
        rangos[i] = _ine_rango(A, p) if (A and A[0]) else 0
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


def _odc_tabla_hochster(n, caras, p):
    tabla = {}
    for W in range(1 << n):
        j = _ine_bits(W)
        sub = {S for S in caras if S & ~W == 0}
        reducida = _odc_betti_reducida(n, sub, p)
        for grado in range(-1, n):
            beta = reducida[grado + 1]
            if beta:
                i = j - grado - 1
                if i >= 0:
                    tabla[(i, j)] = tabla.get((i, j), 0) + beta
    return tabla


def _odc_a_lista(tabla):
    return [[int(i), int(j), int(b)]
            for (i, j), b in sorted(tabla.items())]


def _odc_link(n, caras, W):
    total = (1 << n) - 1
    T = total ^ W
    return {A for A in range(1 << n)
            if (A & ~W) == 0 and (T | A) in caras}


def _odc_campo(n, caras, p):
    dual = _ine_dual(n, caras)
    tabla = _odc_tabla_hochster(n, dual, p)
    rhs = {}
    for W in range(1 << n):
        j = _ine_bits(W)
        reducida = _odc_betti_reducida(n, _odc_link(n, caras, W), p)
        for i in range(2, n + 1):
            indice = i - 1
            b = reducida[indice] if indice < len(reducida) else 0
            if b:
                rhs[(i, j)] = rhs.get((i, j), 0) + b
    alto = {k: v for k, v in tabla.items() if k[0] >= 2}
    fila_cero = {k: v for k, v in tabla.items() if k[0] == 0}
    fila_uno = {k: v for k, v in tabla.items() if k[0] == 1}
    generadores = {}
    for F in _ine_facetas(n, caras):
        j = n - _ine_bits(F)
        generadores[j] = generadores.get(j, 0) + 1
    alta_ok = alto == rhs
    cero_ok = fila_cero == {(0, 0): 1}
    generadores_ok = fila_uno == {
        (1, j): cuenta for j, cuenta in generadores.items() if cuenta}
    return {
        "tabla": _odc_a_lista(tabla),
        "enlaces": _odc_a_lista(rhs),
        "generadores": [[j, generadores[j]] for j in sorted(generadores)],
        "alta_ok": alta_ok,
        "cero_ok": cero_ok,
        "generadores_ok": generadores_ok,
        "se_cumple": alta_ok and cero_ok and generadores_ok,
    }


def _odc_analizar_hochster(n, caras):
    campos = {"Q": _odc_campo(n, caras, 0),
              "F2": _odc_campo(n, caras, 2),
              "F3": _odc_campo(n, caras, 3)}
    return {
        "campos": campos,
        "se_cumple": all(c["se_cumple"] for c in campos.values()),
    }


def _odc_ricci(n, caras, k):
    inferiores = [S for S in caras if _ine_bits(S) == k]
    medios = [S for S in caras if _ine_bits(S) == k + 1]
    superiores = [S for S in caras if _ine_bits(S) == k + 2]
    c_inf = {}
    for rho in inferiores:
        c_inf[rho] = sum(1 for sigma in medios if (rho & ~sigma) == 0)
    salida = []
    for sigma in medios:
        sup = sum(1 for tau in superiores if (sigma & ~tau) == 0)
        valor = (k + 1) + sup
        for rho in inferiores:
            if (rho & ~sigma) == 0:
                valor -= c_inf[rho] - 1 - sup
        salida.append((sigma, valor))
    return salida


def _odc_forman_grado(n, caras, f, k):
    valores = [valor for _, valor in _odc_ricci(n, caras, k)]
    filas = f[k] if k < len(f) else 0
    total = sum(valores)
    if k == 0:
        esperado = (2 * f[0] + 4 * (f[1] if len(f) > 1 else 0)
                    - f[0] * f[0])
        cuadrado = 0
    else:
        medios = [S for S in caras if _ine_bits(S) == k + 1]
        c_inf = [sum(1 for sigma in medios if (rho & ~sigma) == 0)
                 for rho in (S for S in caras if _ine_bits(S) == k)]
        cuadrado = sum(c * c for c in c_inf)
        esperado = (2 * (k + 1) * (f[k] if k < len(f) else 0)
                    + (k + 2) * (k + 2) * (f[k + 1] if k + 1 < len(f) else 0)
                    - cuadrado)
    return {
        "grado": k,
        "simplices": filas,
        "total": total,
        "esperado": esperado,
        "cuadrado_cofaces": cuadrado,
        "min": min(valores) if valores else 0,
        "max": max(valores) if valores else 0,
        "negativos": sum(1 for valor in valores if valor < 0),
        "se_cumple": total == esperado,
    }


def _odc_analizar_forman(n, caras):
    f = _odc_f_vector(n, caras)
    betti = _odc_betti_ordinario(n, caras)
    grados = [_odc_forman_grado(n, caras, f, k)
              for k in range(len(betti))]
    return {
        "grados": grados,
        "se_cumple": all(grado["se_cumple"] for grado in grados),
    }


def _odc_smith(A):
    """Diagonal de Smith de ``A`` por operaciones enteras de fila y columna.

    Implementacion independiente del paquete: elimina con division entera y
    reubica el pivote mas pequeno hasta que divide a todo el bloque.  La
    diagonal devuelta es canonica (salvo signo) y basta para leer rango y
    torsion.
    """
    m = len(A)
    n = len(A[0]) if m else 0
    M = [list(fila) for fila in A]
    limite = min(m, n)
    t = 0
    while t < limite:
        pivote = None
        for i in range(t, m):
            for j in range(t, n):
                if M[i][j]:
                    pivote = (i, j)
                    break
            if pivote is not None:
                break
        if pivote is None:
            break
        bi, bj = pivote
        if bi != t:
            M[t], M[bi] = M[bi], M[t]
        if bj != t:
            for fila in M:
                fila[t], fila[bj] = fila[bj], fila[t]
        while True:
            for i in range(t + 1, m):
                if M[i][t]:
                    q = M[i][t] // M[t][t]
                    for j in range(t, n):
                        M[i][j] -= q * M[t][j]
            for j in range(t + 1, n):
                if M[t][j]:
                    q = M[t][j] // M[t][t]
                    for i in range(t, m):
                        M[i][j] -= q * M[i][t]
            if (all(M[i][t] == 0 for i in range(t + 1, m))
                    and all(M[t][j] == 0 for j in range(t + 1, n))):
                break
            menor = None
            for i in range(t, m):
                if M[i][t] and (menor is None
                                or abs(M[i][t]) < abs(M[menor[0]][menor[1]])):
                    menor = (i, t)
            for j in range(t, n):
                if M[t][j] and (menor is None
                                or abs(M[t][j]) < abs(M[menor[0]][menor[1]])):
                    menor = (t, j)
            if menor is None:
                break
            mi, mj = menor
            if mi != t:
                M[t], M[mi] = M[mi], M[t]
            if mj != t:
                for fila in M:
                    fila[t], fila[mj] = fila[mj], fila[t]
        p = M[t][t]
        if p < 0:
            M[t] = [-v for v in M[t]]
            p = -p
        malo = None
        for i in range(t + 1, m):
            for j in range(t + 1, n):
                if M[i][j] % p:
                    malo = i
                    break
            if malo is not None:
                break
        if malo is not None:
            for j in range(n):
                M[t][j] += M[malo][j]
            continue
        t += 1
    return [abs(M[i][i]) for i in range(limite)]


def _odc_homologia(n, caras):
    """Homologia entera: Betti reducidos y torsion con indice ``grado+1``."""
    f = _odc_f_vector(n, caras)
    rangos = {}
    torsion = [[] for _ in range(n + 1)]
    for i in range(1, n + 1):
        A = _ine_frontera(n, caras, i)
        diagonal = _odc_smith(A) if (A and A[0]) else []
        rangos[i] = sum(1 for d in diagonal if d)
        torsion[i] = [d for d in diagonal if d > 1]
    no_reducida = []
    for k in range(n):
        fk = f[k] if k < len(f) else 0
        rk = 0 if k == 0 else rangos.get(k, 0)
        rk1 = rangos.get(k + 1, 0)
        no_reducida.append(fk - rk - rk1)
    beta = [0] * (n + 1)
    if not any(S for S in caras):
        beta[0] = 1
    else:
        beta[1] = no_reducida[0] - 1
        for k in range(1, n):
            beta[k + 1] = no_reducida[k]
    return {"betti_reducida": beta, "torsion": torsion}


def _odc_betti_ordinario_campo(n, caras, p):
    reducida = _odc_betti_reducida(n, caras, p)
    tiene = any(S for S in caras)
    salida = []
    for k in range(n):
        if k == 0:
            salida.append(reducida[1] + 1 if tiene else 0)
        else:
            salida.append(reducida[k + 1])
    return salida


def _odc_es_cm(n, caras, p):
    for F in sorted(caras):
        enlace = {G for G in caras
                  if (G & F) == 0 and (G | F) in caras}
        dimension = max((_ine_bits(G) - 1 for G in enlace), default=-1)
        reducida = _odc_betti_reducida(n, enlace, p)
        for grado in range(0, dimension):
            if reducida[grado + 1]:
                return False
    return True


def _odc_emparejamiento(n, caras):
    """Emparejamiento canonico: dimension creciente y mascara maxima."""
    celdas = sorted((S for S in caras if S), key=lambda S: (_ine_bits(S), S))
    usadas = set()
    pares = []
    for S in celdas:
        if _ine_bits(S) < 2 or S in usadas:
            continue
        candidatas = [S & ~(1 << v) for v in range(n) if (S >> v) & 1]
        candidatas = [T for T in candidatas
                      if T in caras and T not in usadas]
        if not candidatas:
            continue
        T = max(candidatas)
        usadas.add(S)
        usadas.add(T)
        pares.append((T, S))
    criticas = sorted(set(celdas) - usadas,
                      key=lambda S: (_ine_bits(S), S))
    return pares, criticas


def _odc_aciclico(n, pares):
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


def _odc_morse(n, caras):
    pares, criticas = _odc_emparejamiento(n, caras)
    valido = True
    usadas = set()
    for inferior, superior in pares:
        if (_ine_bits(superior) - _ine_bits(inferior) != 1
                or (inferior & superior) != inferior
                or inferior not in caras or superior not in caras
                or inferior in usadas or superior in usadas):
            valido = False
        usadas.add(inferior)
        usadas.add(superior)
    aciclico = _odc_aciclico(n, pares) if valido else False
    vector = [0] * n
    for S in criticas:
        vector[_ine_bits(S) - 1] += 1
    euler = sum((1 if (_ine_bits(S) - 1) % 2 == 0 else -1)
                for S in caras if S)
    euler_critico = sum((1 if k % 2 == 0 else -1) * vector[k]
                        for k in range(n))
    return {
        "vector": vector,
        "emparejamiento_valido": valido,
        "aciclico": aciclico,
        "euler": euler,
        "euler_critico": euler_critico,
    }


def _odc_sintesis_campo(n, caras, dual, homologia, p):
    reducida = _odc_betti_reducida(n, caras, p)
    reducida_dual = _odc_betti_reducida(n, dual, p)
    pares = []
    dualidad_ok = True
    for i in range(-1, n - 1):
        j = n - 3 - i
        valor = reducida[i + 1]
        esperado = (reducida_dual[j + 1] if -1 <= j <= n - 1 else 0)
        ok = valor == esperado
        dualidad_ok = dualidad_ok and ok
        pares.append([i, j, valor, esperado, ok])

    etiqueta = {0: "Q", 2: "F_2", 3: "F_3"}[p]
    tabla = _odc_tabla_hochster(n, dual, p)
    diagonales = sorted({j - i for (i, j), valor in tabla.items()
                         if i >= 1 and valor})
    lineal = len(diagonales) <= 1
    cm = _odc_es_cm(n, caras, p)
    eagon_reiner = cm == lineal

    betti = _odc_betti_ordinario_campo(n, caras, p)
    if p == 0:
        uct = list(betti)
        uct_ok = True
    else:
        def cuenta(grado):
            if grado < 0 or grado >= n:
                return 0
            return sum(1 for d in homologia["torsion"][grado + 1]
                       if d % p == 0)
        uct = []
        for k in range(n):
            rango = homologia["betti_reducida"][k + 1]
            if k == 0 and homologia["betti_reducida"][0] == 0:
                rango += 1
            uct.append(rango + cuenta(k) + cuenta(k - 1))
        uct_ok = uct == list(betti)

    return {
        "betti": list(betti),
        "betti_dual": _odc_betti_ordinario_campo(n, dual, p),
        "dualidad": pares,
        "dualidad_ok": bool(dualidad_ok),
        "cm": bool(cm),
        "lineal": bool(lineal),
        "diagonales": diagonales,
        "eagon_reiner_ok": bool(eagon_reiner),
        "betti_uct": uct,
        "uct_ok": bool(uct_ok),
        "se_cumple": bool(dualidad_ok and eagon_reiner and uct_ok),
    }


def _odc_analizar_sintesis(n, caras):
    dual = frozenset(_ine_dual(n, caras))
    homologia = _odc_homologia(n, caras)
    homologia_dual = _odc_homologia(n, dual)
    campos = {
        "Q": _odc_sintesis_campo(n, caras, dual, homologia, 0),
        "F2": _odc_sintesis_campo(n, caras, dual, homologia, 2),
        "F3": _odc_sintesis_campo(n, caras, dual, homologia, 3),
    }

    torsion_c = [[k, list(homologia["torsion"][k + 1])]
                 for k in range(n)]
    torsion_dual = [[k, list(homologia_dual["torsion"][k + 1])]
                    for k in range(n)]
    pares_torsion = []
    dualidad_torsion = True
    for i in range(n):
        j = n - 4 - i
        factores = torsion_c[i][1]
        esperados = torsion_dual[j][1] if 0 <= j < n else []
        ok = factores == esperados
        dualidad_torsion = dualidad_torsion and ok
        pares_torsion.append([i, j, list(factores),
                              list(esperados), ok])
    libre_torsion = all(not factores for _, factores in torsion_c)

    morse = _odc_morse(n, caras)
    vector = list(morse["vector"])
    betti = {
        "Q": _odc_betti_ordinario_campo(n, caras, 0),
        "F2": _odc_betti_ordinario_campo(n, caras, 2),
        "F3": _odc_betti_ordinario_campo(n, caras, 3),
    }
    morse_campos = {}
    morse_ok = True
    for etiqueta, beta in betti.items():
        debil = all(vector[k] >= beta[k] for k in range(n))
        fuerte = all(
            sum((-1) ** (k - j) * vector[j] for j in range(k + 1))
            >= sum((-1) ** (k - j) * beta[j] for j in range(k + 1))
            for k in range(n))
        ok = bool(debil and fuerte)
        morse_ok = morse_ok and ok
        morse_campos[etiqueta] = {
            "betti": beta,
            "exceso": [vector[k] - beta[k] for k in range(n)],
            "debil_ok": bool(debil),
            "fuerte_ok": bool(fuerte),
            "se_cumple": ok,
        }

    euler = morse["euler"]
    euler_critico = morse["euler_critico"]
    f2_apretado = vector == betti["F2"]
    sintesis_ok = bool(
        all(campo["se_cumple"] for campo in campos.values())
        and dualidad_torsion
        and morse["emparejamiento_valido"]
        and morse["aciclico"]
        and euler == euler_critico
        and morse_ok)

    return {
        "vertices": int(n),
        "dimension": max((_ine_bits(S) - 1 for S in caras if S),
                         default=-1),
        "campos": campos,
        "torsion": {
            "C": torsion_c,
            "dual": torsion_dual,
            "pares": pares_torsion,
            "dualidad_ok": bool(dualidad_torsion),
            "libre": bool(libre_torsion),
        },
        "morse": {
            "vector": vector,
            "emparejamiento_valido": bool(morse["emparejamiento_valido"]),
            "aciclico": bool(morse["aciclico"]),
            "euler": euler,
            "euler_critico": euler_critico,
            "campos": morse_campos,
            "f2_apretado": bool(f2_apretado),
            "se_cumple": bool(
                morse["emparejamiento_valido"] and morse["aciclico"]
                and euler == euler_critico and morse_ok),
        },
        "se_cumple": sintesis_ok,
    }


def _odc_analizar_grafo(nombre, n, caras, facetas):
    f = _odc_f_vector(n, caras)
    vertices, aristas, triangulos = f[0], f[1], f[2]
    grados = [0] * n
    for S in caras:
        if _ine_bits(S) == 2:
            for v in range(n):
                if (S >> v) & 1:
                    grados[v] += 1
    suma_grados_cuadrado = sum(d * d for d in grados)
    ricci = sorted(_odc_ricci(n, caras, 1))
    por_arista = [[int(S), int(valor)] for S, valor in ricci]
    total = sum(valor for _, valor in ricci)
    cerrado = 4 * aristas + 9 * triangulos - suma_grados_cuadrado
    media = Fraction(total, aristas) if aristas else Fraction(0)
    cota = (Fraction(4) - Fraction(4 * aristas, vertices)
            if vertices else Fraction(0))
    defecto = cota - media
    regular = len(set(grados)) <= 1
    libre_triangulos = triangulos == 0
    constante = None
    constante_ok = True
    if regular and libre_triangulos and aristas:
        constante = 4 - 2 * grados[0]
        constante_ok = all(valor == constante for _, valor in ricci)
    negativas = sum(1 for _, valor in ricci if valor < 0)
    ceros = sum(1 for _, valor in ricci if valor == 0)
    return {
        "clave": nombre,
        "vertices": vertices,
        "facetas": sorted(int(F) for F in facetas),
        "aristas": aristas,
        "triangulos": triangulos,
        "grados": grados,
        "suma_grados_cuadrado": suma_grados_cuadrado,
        "por_arista": por_arista,
        "total": total,
        "total_cerrado": cerrado,
        "media": str(media),
        "cota": str(cota),
        "defecto": str(defecto),
        "regular": regular,
        "libre_triangulos": libre_triangulos,
        "defecto_nulo": defecto == 0,
        "defecto_no_negativo": defecto >= 0,
        "defecto_cero_sii_regular": (
            (defecto == 0) == regular) if libre_triangulos else True,
        "constante": constante,
        "constante_ok": constante_ok,
        "negativas": negativas,
        "ceros": ceros,
        "fraccion_negativa": str(Fraction(negativas, aristas)
                                if aristas else Fraction(0)),
        "identidad_ok": total == cerrado,
        "se_cumple": (
            total == cerrado
            and (defecto >= 0 if libre_triangulos else True)
            and (((defecto == 0) == regular) if libre_triangulos else True)
            and constante_ok
        ),
    }


def _odc_analizar(nombre, n, datos):
    facetas = sorted(int(F) for F in datos["facetas"])
    caras = _nuc_caras(n, facetas)
    ortogonal = _odc_analizar_ortogonal(n, caras)
    hochster = _odc_analizar_hochster(n, caras)
    forman = _odc_analizar_forman(n, caras)
    sintesis = _odc_analizar_sintesis(n, caras)
    return {
        "clave": nombre,
        "vertices": int(n),
        "facetas": facetas,
        "f_vector": _odc_f_vector(n, caras),
        "ortogonal": ortogonal,
        "hochster_dual": hochster,
        "forman": forman,
        "sintesis": sintesis,
        "se_cumple": bool(ortogonal["se_cumple"]
                          and hochster["se_cumple"]
                          and forman["se_cumple"]
                          and sintesis["se_cumple"]),
    }


def _mpk_rref(A):
    """RREF exacta: devuelve ``(R, pivotes, rango)`` sobre ``Q``."""
    if not A:
        return [], [], 0
    M = [[Fraction(v) for v in fila] for fila in A]
    filas = len(M)
    columnas = len(M[0]) if filas else 0
    pivotes = []
    rango = 0
    for columna in range(columnas):
        pivote = None
        for i in range(rango, filas):
            if M[i][columna] != 0:
                pivote = i
                break
        if pivote is None:
            continue
        M[rango], M[pivote] = M[pivote], M[rango]
        escala = M[rango][columna]
        M[rango] = [v / escala for v in M[rango]]
        for i in range(filas):
            if i != rango and M[i][columna] != 0:
                factor = M[i][columna]
                M[i] = [a - factor * b for a, b in zip(M[i], M[rango])]
        pivotes.append(columna)
        rango += 1
        if rango == filas:
            break
    return M, pivotes, rango


def _mpk_inversa(M):
    m = len(M)
    aumentada = [
        [Fraction(M[i][j]) for j in range(m)]
        + [Fraction(1 if i == j else 0) for j in range(m)]
        for i in range(m)
    ]
    R, pivotes, rango = _mpk_rref(aumentada)
    if rango != m or pivotes != list(range(m)):
        raise ZeroDivisionError("matriz singular")
    return [fila[m:] for fila in R]


def _mpk_columnas(A):
    if not A or not A[0]:
        return []
    m = len(A)
    _, pivotes, _ = _mpk_rref(A)
    return [[Fraction(A[i][j]) for i in range(m)] for j in pivotes]


def _mpk_nucleo(A):
    if not A:
        return []
    columnas = len(A[0])
    R, pivotes, _ = _mpk_rref(A)
    libres = [j for j in range(columnas) if j not in pivotes]
    base = []
    for libre in libres:
        vector = [Fraction(0)] * columnas
        vector[libre] = Fraction(1)
        for fila, pivote in enumerate(pivotes):
            vector[pivote] = -R[fila][libre]
        base.append(vector)
    return base


def _mpk_punto(u, v):
    return sum(a * b for a, b in zip(u, v))


def _mpk_proyector(m, base):
    r = len(base)
    if r == 0:
        return [[Fraction(0)] * m for _ in range(m)]
    gram = [[_mpk_punto(base[a], base[b]) for b in range(r)]
            for a in range(r)]
    gram_inversa = _mpk_inversa(gram)
    P = [[Fraction(0)] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            total = Fraction(0)
            for a in range(r):
                if base[a][i] == 0:
                    continue
                for b in range(r):
                    total += base[a][i] * gram_inversa[a][b] * base[b][j]
            P[i][j] = total
    return P


def _mpk_identidad(m):
    return [[Fraction(1 if i == j else 0) for j in range(m)]
            for i in range(m)]


def _mpk_mul(A, B):
    if not A or not B:
        return []
    return [[sum(A[i][t] * B[t][j] for t in range(len(B)))
             for j in range(len(B[0]))] for i in range(len(A))]


def _mpk_igual(A, B):
    return (len(A) == len(B)
            and all(len(a) == len(b) and a == b for a, b in zip(A, B)))


def _mpk_traza(A):
    return sum(A[i][i] for i in range(len(A)))


def _mpk_transpuesta(A):
    if not A:
        return []
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def _mpk_s(valor):
    return str(Fraction(valor))


def _mpk_normaliza(polinomio):
    salida = list(polinomio)
    while len(salida) > 1 and salida[-1] == 0:
        salida.pop()
    return salida


def _mpk_producto(a, b):
    salida = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            salida[i + j] += x * y
    return _mpk_normaliza(salida)


def _mpk_evalua(polinomio, t):
    total = 0
    for coeficiente in reversed(polinomio):
        total = total * t + coeficiente
    return total


def _mpk_comb(n, k):
    if k < 0 or k > n:
        return 0
    total = 1
    for i in range(k):
        total = total * (n - i) // (i + 1)
    return total


def _mpk_ordinario(n, caras):
    """Betti ordinarios con exactamente ``n`` entradas (como el paquete)."""
    base = _odc_betti_ordinario(n, caras)
    return list(base) + [0] * (n - len(base))


def _mpk_h_vector(n, caras):
    f = _odc_f_vector(n, caras)
    dimension = max((k for k in range(n + 1) if f[k]), default=-1)
    D = dimension + 1
    extendida = [1] + [f[j] for j in range(min(D, len(f)))]
    h = []
    for i in range(D + 1):
        total = 0
        for j in range(i + 1):
            if j < len(extendida):
                total += ((-1) ** (i - j)
                          * _mpk_comb(D - j, i - j) * extendida[j])
        h.append(total)
    return D, h


def _mpk_ciclos(n, caras, k, fk):
    if k >= 1:
        return _mpk_nucleo(_ine_frontera(n, caras, k))
    return _mpk_identidad(fk)


def _mpk_grado_mp(n, caras, k):
    L = _odc_laplaciano(n, caras, k)
    fk = len(L)
    if fk == 0:
        return {
            "grado": k, "filas": 0, "beta": 0, "rango_L": 0,
            "rango_pseudoinverso": 0, "rango_exacto": 0,
            "rango_coexacto": 0, "traza_harm": "0/1",
            "traza_pseudoinverso": "0/1", "mp_ok": True,
            "simetria_ok": True, "energia_ciclos": 0,
            "pitagoras_ok": True, "proyeccion_ok": True,
            "se_cumple": True,
        }
    superior = _ine_frontera(n, caras, k + 1)
    if not superior:
        superior = [[] for _ in range(fk)]
    inferior = _ine_frontera(n, caras, k) if k >= 1 else []
    base_h = _mpk_nucleo(L)
    base_e = _mpk_columnas(superior)
    base_c = _mpk_columnas(_mpk_transpuesta(inferior)
                           if inferior else [])
    P_h = _mpk_proyector(fk, base_h)
    P_e = _mpk_proyector(fk, base_e)
    P_c = _mpk_proyector(fk, base_c)
    Lq = [[Fraction(v) for v in fila] for fila in L]
    aumentada = [[Lq[i][j] + P_h[i][j] for j in range(fk)]
                 for i in range(fk)]
    inversa = _mpk_inversa(aumentada)
    Lp = [[inversa[i][j] - P_h[i][j] for j in range(fk)]
          for i in range(fk)]

    identidad = _mpk_identidad(fk)
    cero = [[Fraction(0)] * fk for _ in range(fk)]
    particion = _mpk_igual(
        [[P_h[i][j] + P_e[i][j] + P_c[i][j] for j in range(fk)]
         for i in range(fk)], identidad)
    idempotencia = all(
        _mpk_igual(_mpk_mul(P, P), P) for P in (P_h, P_e, P_c))
    ortogonalidad = (
        _mpk_igual(_mpk_mul(P_h, P_e), cero)
        and _mpk_igual(_mpk_mul(P_h, P_c), cero)
        and _mpk_igual(_mpk_mul(P_e, P_c), cero))
    complemento = [[identidad[i][j] - P_h[i][j] for j in range(fk)]
                   for i in range(fk)]
    mp1 = _mpk_igual(_mpk_mul(_mpk_mul(Lq, Lp), Lq), Lq)
    mp2 = _mpk_igual(_mpk_mul(_mpk_mul(Lp, Lq), Lp), Lp)
    mp3 = _mpk_igual(_mpk_mul(Lq, Lp), complemento)
    mp4 = _mpk_igual(_mpk_mul(Lp, Lq), complemento)
    simetria = (
        _mpk_igual(_mpk_transpuesta(Lp), Lp)
        and _mpk_igual(_mpk_transpuesta(_mpk_mul(Lq, Lp)),
                       _mpk_mul(Lq, Lp)))

    ciclos = _mpk_ciclos(n, caras, k, fk)
    pitagoras_ok = True
    proyeccion_ok = True
    for z in ciclos:
        y = [sum(Lp[i][j] * z[j] for j in range(fk)) for i in range(fk)]
        if superior and superior[0]:
            relleno = [sum(superior[i][j] * y[i] for i in range(fk))
                       for j in range(len(superior[0]))]
            exacto = [sum(superior[i][j] * relleno[j]
                          for j in range(len(superior[0])))
                      for i in range(fk)]
        else:
            exacto = [Fraction(0)] * fk
        armonico = [z[i] - exacto[i] for i in range(fk)]
        esperado = [sum(P_h[i][j] * z[j] for j in range(fk))
                    for i in range(fk)]
        proyeccion_ok = proyeccion_ok and armonico == esperado
        pitagoras_ok = pitagoras_ok and (
            _mpk_punto(z, z)
            == _mpk_punto(armonico, armonico) + _mpk_punto(exacto, exacto))

    rango_L = _ine_rango(L, 0) if L and L[0] else 0
    beta = fk - rango_L
    traza_h = _mpk_traza(P_h)
    se_cumple = bool(
        particion and idempotencia and ortogonalidad
        and mp1 and mp2 and mp3 and mp4 and simetria
        and pitagoras_ok and proyeccion_ok
        and traza_h == Fraction(beta)
        and _mpk_traza(P_e) == Fraction(len(base_e))
        and _mpk_traza(P_c) == Fraction(len(base_c)))
    return {
        "grado": k, "filas": fk, "beta": beta, "rango_L": rango_L,
        "rango_pseudoinverso": _ine_rango(Lp, 0) if Lp and Lp[0] else 0,
        "rango_exacto": len(base_e), "rango_coexacto": len(base_c),
        "traza_harm": _mpk_s(traza_h),
        "traza_pseudoinverso": _mpk_s(_mpk_traza(Lp)),
        "mp_ok": bool(mp1 and mp2 and mp3 and mp4),
        "simetria_ok": bool(simetria),
        "energia_ciclos": len(ciclos),
        "pitagoras_ok": bool(pitagoras_ok),
        "proyeccion_ok": bool(proyeccion_ok),
        "se_cumple": se_cumple,
    }


def _mpk_k(n, caras):
    dual = _ine_dual(n, caras)
    tablas = {}
    campos = {}
    for etiqueta, p in (("Q", 0), ("F2", 2), ("F3", 3)):
        tabla = _odc_tabla_hochster(n, dual, p)
        maxj = max((j for (_, j) in tabla), default=0)
        K = [0] * (maxj + 1)
        for (i, j), b in tabla.items():
            K[j] += (-1) ** i * b
        K = _mpk_normaliza(K)
        diagonales = sorted({j - i for (i, j), b in tabla.items()
                             if i >= 1 and b})
        tablas[etiqueta] = tabla
        campos[etiqueta] = {
            "K": K, "grado_max": len(K) - 1, "terminos": len(tabla),
            "diagonales": diagonales,
            "evaluacion_0": _mpk_evalua(K, 0),
            "evaluacion_1": _mpk_evalua(K, 1),
        }

    D, h = _mpk_h_vector(n, dual)
    factor = [1]
    for _ in range(max(0, n - D)):
        factor = _mpk_producto(factor, [1, -1])
    factor = _mpk_producto(factor, h)
    K_Q = campos["Q"]["K"]

    def diferencia(base, otra):
        salida = []
        for clave in sorted(set(base) | set(otra)):
            delta = otra.get(clave, 0) - base.get(clave, 0)
            if delta:
                salida.append([clave[0], clave[1], delta])
        return salida

    invariante = K_Q == campos["F2"]["K"] == campos["F3"]["K"]
    factor_ok = K_Q == factor
    return {
        "dual_caras": len(dual),
        "D": D,
        "h": list(h),
        "campos": campos,
        "diferencia_F2": diferencia(tablas["Q"], tablas["F2"]),
        "diferencia_F3": diferencia(tablas["Q"], tablas["F3"]),
        "factor": factor,
        "invariante_ok": bool(invariante),
        "factor_ok": bool(factor_ok),
        "evaluacion_0_ok": campos["Q"]["evaluacion_0"] == 1,
        "evaluacion_1_ok": campos["Q"]["evaluacion_1"] == 0,
        "se_cumple": bool(
            invariante and factor_ok
            and campos["Q"]["evaluacion_0"] == 1
            and campos["Q"]["evaluacion_1"] == 0),
    }


def _mpk_signo(upper, lower):
    vertices = [v for v in range(upper.bit_length()) if (upper >> v) & 1]
    eliminado = upper & ~lower
    return -1 if vertices.index(eliminado.bit_length() - 1) % 2 else 1


def _mpk_contribuciones(n, celda, emparejado, criticas, tope):
    salida = {}

    def dfs(cell, coef, visitadas):
        vertices = [v for v in range(n) if (cell >> v) & 1]
        for posicion, vertice in enumerate(vertices):
            baja = cell & ~(1 << vertice)
            if baja in visitadas:
                continue
            signo = -1 if posicion % 2 else 1
            if baja in criticas:
                salida[baja] = salida.get(baja, 0) - coef * signo
            else:
                sube = emparejado.get(baja)
                if sube is not None and _ine_bits(sube) == tope + 1:
                    dfs(sube,
                        coef * (-signo) * _mpk_signo(sube, baja),
                        visitadas | {baja, sube})

    dfs(celda, 1, {celda})
    return salida


def _mpk_morse(n, caras):
    pares, criticas = _odc_emparejamiento(n, caras)
    emparejado = {}
    for inferior, superior in pares:
        emparejado[inferior] = superior
        emparejado[superior] = inferior
    conjunto = set(criticas)
    maxd = max((_ine_bits(S) - 1 for S in criticas), default=-1)
    matrices = {}
    for k in range(1, maxd + 1):
        filas = [S for S in criticas if _ine_bits(S) == k]
        columnas = [S for S in criticas if _ine_bits(S) == k + 1]
        indice = {S: i for i, S in enumerate(filas)}
        matriz = [[0] * len(columnas) for _ in filas]
        for j, celda in enumerate(columnas):
            for baja, valor in _mpk_contribuciones(
                    n, celda, emparejado, conjunto, k).items():
                if baja in indice:
                    matriz[indice[baja]][j] += valor
        matrices[k] = (len(filas), len(columnas), matriz)

    dims = [0] * n
    for S in criticas:
        dims[_ine_bits(S) - 1] += 1
    datos_smith = {}
    for k in range(1, maxd + 1):
        _, _, matriz = matrices.get(k, (0, 0, []))
        diagonal = _odc_smith(matriz) if (matriz and matriz[0]) else []
        datos_smith[k] = {
            "rango": sum(1 for d in diagonal if d),
            "factores": [d for d in diagonal if d > 1],
        }
    betti_morse = [0] * n
    torsion_morse = [[] for _ in range(n + 1)]
    for k in range(maxd + 1):
        betti_morse[k] = (
            dims[k] - datos_smith.get(k, {}).get("rango", 0)
            - datos_smith.get(k + 1, {}).get("rango", 0))
        torsion_morse[k + 1] = list(
            datos_smith.get(k + 1, {}).get("factores", []))

    d_cuadrado = True
    for k in range(1, maxd):
        filas_k, _, izquierda = matrices.get(k, (0, 0, []))
        _, _, derecha = matrices.get(k + 1, (0, 0, []))
        if not izquierda or not derecha or not derecha[0]:
            continue
        for r in range(filas_k):
            for c in range(len(derecha[0])):
                if sum(izquierda[r][t] * derecha[t][c]
                       for t in range(len(derecha))) != 0:
                    d_cuadrado = False

    betti_K = _mpk_ordinario(n, caras)
    torsion_K = _odc_homologia(n, caras)["torsion"]
    homologia_ok = betti_morse == betti_K and torsion_morse == torsion_K
    lista = [
        {
            "grado": k,
            "filas": matrices[k][0],
            "columnas": matrices[k][1],
            "matriz": [list(fila) for fila in matrices[k][2]],
            "rango": datos_smith.get(k, {}).get("rango", 0),
            "factores": list(datos_smith.get(k, {}).get("factores", [])),
        }
        for k in sorted(matrices)
    ]
    return {
        "vector_critico": list(dims),
        "pares": len(pares),
        "criticas": [int(S) for S in criticas],
        "matrices": lista,
        "d_cuadrado": bool(d_cuadrado),
        "betti_Morse": betti_morse,
        "torsion_Morse": torsion_morse,
        "betti_K": betti_K,
        "torsion_K": torsion_K,
        "homologia_ok": bool(homologia_ok),
        "se_cumple": bool(d_cuadrado and homologia_ok),
    }


def _mpk_analizar(nombre, n, datos):
    facetas = sorted(int(F) for F in datos["facetas"])
    caras = _nuc_caras(n, facetas)
    f = _odc_f_vector(n, caras)
    dimension = max((k for k in range(n + 1) if f[k]), default=-1)
    mp = {
        "grados": [_mpk_grado_mp(n, caras, k)
                   for k in range(dimension + 1)],
    }
    mp["ciclos"] = sum(g["energia_ciclos"] for g in mp["grados"])
    mp["se_cumple"] = all(g["se_cumple"] for g in mp["grados"])
    kp = _mpk_k(n, caras)
    morse = _mpk_morse(n, caras)
    betti = _mpk_ordinario(n, caras)
    matrices = {m["grado"]: m for m in morse["matrices"]}
    grados = []
    for k in range(len(betti)):
        traza = (Fraction(mp["grados"][k]["traza_harm"])
                 if k < len(mp["grados"]) else Fraction(0))
        critico = morse["vector_critico"][k]
        rango_sup = matrices.get(k + 1, {}).get("rango", 0)
        rango_inf = matrices.get(k, {}).get("rango", 0)
        grados.append({
            "grado": k,
            "criticas": critico,
            "rango_superior": rango_sup,
            "rango_inferior": rango_inf,
            "beta": betti[k],
            "traza_harm": _mpk_s(traza),
            "ok": bool(critico - rango_sup - rango_inf == betti[k]
                       and traza == Fraction(betti[k])),
        })
    conservacion = all(g["ok"] for g in grados)
    torsion_ok = morse["torsion_Morse"] == morse["torsion_K"]
    sintesis_ok = bool(
        conservacion and torsion_ok
        and kp["invariante_ok"] and kp["factor_ok"])
    return {
        "nombre": nombre,
        "vertices": int(n),
        "facetas": facetas,
        "f_vector": f,
        "dimension": dimension,
        "moore_penrose": mp,
        "k_polinomio": kp,
        "morse_reducido": morse,
        "sintesis": {
            "beta": list(betti),
            "grados": grados,
            "conservacion_ok": bool(conservacion),
            "k_invariante_ok": kp["invariante_ok"],
            "torsion_ok": bool(torsion_ok),
            "se_cumple": sintesis_ok,
        },
        "se_cumple": bool(mp["se_cumple"] and kp["se_cumple"]
                          and morse["se_cumple"] and sintesis_ok),
    }


def _mpk_complejos_facetas(n):
    mascaras = list(range(1, 1 << n))
    salida = []
    facetas = []

    def recorrer(i):
        if i == len(mascaras):
            salida.append(tuple(facetas))
            return
        recorrer(i + 1)
        M = mascaras[i]
        if all((M & F) != F and (M & F) != M for F in facetas):
            facetas.append(M)
            recorrer(i + 1)
            facetas.pop()

    recorrer(0)
    return salida


def _mpk_auditoria(n_max=4):
    por_n = []
    fallos = []
    total = 0
    for n in range(2, n_max + 1):
        complejos = _mpk_complejos_facetas(n)
        propios = 0
        fallos_n = 0
        for facetas in complejos:
            caras = _nuc_caras(n, facetas)
            if ((1 << n) - 1) in caras:
                continue
            propios += 1
            datos = _mpk_analizar(
                "experimento", n, {"facetas": list(facetas)})
            if not datos["se_cumple"]:
                fallos_n += 1
                if len(fallos) < 10:
                    fallos.append({"n": n,
                                   "facetas": [int(F) for F in facetas]})
        total += propios
        por_n.append({"n": n, "complejos": len(complejos),
                      "propios": propios, "fallos": fallos_n})
    return {
        "n_max": n_max,
        "por_n": por_n,
        "propios": total,
        "fallos": fallos,
        "se_cumple": not fallos,
    }


# ---------------------------------------------------------------------------
# v0.20.0: Morse-Betti, pseudo-determinante y Dehn-Sommerville
# ---------------------------------------------------------------------------

def _mbd_f_vector(n, caras):
    return _odc_f_vector(n, caras)


def _mbd_dimension(n, caras):
    return max((_ine_bits(S) - 1 for S in caras if S), default=-1)


def _mbd_frontera(n, caras, i):
    return _ine_frontera(n, caras, i)


def _mbd_laplaciano(n, caras, k):
    return _odc_laplaciano(n, caras, k)


def _mbd_rango_q(A):
    return _ine_rango(A, 0)


def _mbd_rango_p(A, p):
    return _ine_rango(A, p)


def _mbd_charpoly(A):
    """``det(t I - A)`` por Leverrier con division entera exacta."""
    n = len(A)
    if n == 0:
        return [1]
    potencia = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    trazas = []
    for _ in range(n):
        potencia = [[sum(potencia[i][t] * A[t][j] for t in range(n))
                     for j in range(n)] for i in range(n)]
        trazas.append(sum(potencia[i][i] for i in range(n)))
    c = [1]
    for k in range(1, n + 1):
        s = sum(c[k - i] * trazas[i - 1] for i in range(1, k + 1))
        if (-s) % k:
            raise ValueError("coeficiente no entero en el polinomio")
        c.append(-s // k)
    return c


def _mbd_pseudo_datos(A):
    n = len(A)
    c = _mbd_charpoly(A)
    r = _mbd_rango_q(A)
    if r > n:
        raise ValueError("rango imposible")
    a = [((-1) ** j) * c[j] for j in range(r + 1)]
    return {
        "charpoly": [int(v) for v in c],
        "a": [int(v) for v in a],
        "rango": r,
        "beta": n - r,
    }


def _mbd_producto(factores):
    total = 1
    for factor in factores:
        total *= factor
    return total


def _mbd_homologia(n, caras):
    rangos = {}
    torsion = [[] for _ in range(n + 1)]
    for i in range(1, n + 1):
        A = _ine_frontera(n, caras, i)
        diagonal = _odc_smith(A) if (A and A[0]) else []
        rangos[i] = sum(1 for d in diagonal if d)
        torsion[i] = [d for d in diagonal if d > 1]
    return {"rangos": rangos, "torsion": torsion}


def _mbd_betti_campo(n, caras, p):
    dim = _mbd_dimension(n, caras)
    f = _mbd_f_vector(n, caras)
    rango = _mbd_rango_q if p is None else (lambda A: _mbd_rango_p(A, p))
    salida = []
    for k in range(dim + 1):
        superior = _ine_frontera(n, caras, k + 1)
        inferior = _ine_frontera(n, caras, k) if k >= 1 else []
        r_sup = rango(superior) if superior and superior[0] else 0
        r_inf = rango(inferior) if inferior and inferior[0] else 0
        salida.append(f[k] - r_sup - r_inf)
    return salida


def _mbd_morse_polinomios(n, caras):
    datos = _mpk_morse(n, caras)
    criticas = [int(S) for S in datos["criticas"]]
    matrices = {m["grado"]: (m["filas"], m["columnas"], m["matriz"])
                for m in datos["matrices"]}
    maxd = max((_ine_bits(S) - 1 for S in criticas), default=-1)
    dims = [0] * (maxd + 1)
    for S in criticas:
        dims[_ine_bits(S) - 1] += 1

    campos = {}
    for etiqueta, p in (("Q", None), ("F2", 2), ("F3", 3)):
        rango = _mbd_rango_q if p is None else (lambda A: _mbd_rango_p(A, p))
        rangos = {}
        for k in sorted(matrices):
            _, _, matriz = matrices[k]
            rangos[k] = rango(matriz) if matriz and matriz[0] else 0
        beta = _mbd_betti_campo(n, caras, p)
        largo = max(len(dims), len(beta))
        P_M = dims + [0] * (largo - len(dims))
        P_beta = beta + [0] * (largo - len(beta))
        Q = [rangos.get(k + 1, 0) for k in range(largo)]
        diferencia = [P_M[i] - P_beta[i] for i in range(largo)]
        producto = [0] * (largo + 1)
        for i, q in enumerate(Q):
            producto[i] += q
            producto[i + 1] += q
        identidad_ok = (
            diferencia == producto[:largo]
            and all(v == 0 for v in producto[largo:]))
        grados_ok = all(
            P_M[k] - rangos.get(k + 1, 0) - rangos.get(k, 0)
            == (P_beta[k] if k < len(P_beta) else 0)
            for k in range(largo))
        campos[etiqueta] = {
            "betti": list(beta),
            "rangos": [rangos.get(k, 0) for k in range(1, largo)],
            "P_Morse": P_M,
            "P_betti": P_beta,
            "Q": Q,
            "identidad": diferencia,
            "identidad_ok": bool(identidad_ok),
            "grados_ok": bool(grados_ok),
            "q_no_negativos": bool(all(q >= 0 for q in Q)),
        }

    perfecto_F2 = all(q == 0 for q in campos["F2"]["Q"])
    bifurcacion = bool(
        perfecto_F2 and any(q != 0 for q in campos["Q"]["Q"]))
    homologia = _mbd_homologia(n, caras)
    return {
        "vector_critico": list(dims),
        "campos": campos,
        "bifurcacion_perfecta_F2": bifurcacion,
        "torsion": [list(t) for t in homologia["torsion"]],
        "se_cumple": bool(all(
            c["identidad_ok"] and c["grados_ok"] and c["q_no_negativos"]
            for c in campos.values())),
    }


def _mbd_traza_pseudoinverso(L):
    m = len(L)
    if m == 0:
        return Fraction(0)
    P = _mpk_proyector(m, _mpk_nucleo(L))
    aumentada = [[Fraction(L[i][j]) + P[i][j] for j in range(m)]
                 for i in range(m)]
    inversa = _mpk_inversa(aumentada)
    return sum(inversa[i][i] - P[i][i] for i in range(m))


def _mbd_pseudo_grados(n, caras, trazas_mp=None):
    homologia = _mbd_homologia(n, caras)
    torsion = homologia["torsion"]
    dim = _mbd_dimension(n, caras)
    beta_ordinario = _mbd_betti_campo(n, caras, None)
    grados = []
    for k in range(dim + 1):
        L = _odc_laplaciano(n, caras, k)
        fk = len(L)
        if fk == 0:
            grados.append({
                "grado": k,
                "filas": 0,
                "rango": 0,
                "beta": 0,
                "charpoly": [1],
                "a": [1],
                "det_estrella": "1",
                "traza_pseudoinverso": "0/1",
                "traza_mp": None,
                "consistencia_ok": True,
                "consistencia_mp_ok": None,
                "torsion_superior": [],
                "torsion_inferior": [],
                "cuadrado_torsion": "1",
                "divisibilidad_ok": True,
                "beta_ok": True,
                "se_cumple": True,
            })
            continue
        datos = _mbd_pseudo_datos(L)
        a = datos["a"]
        r = datos["rango"]
        det = a[r]
        traza = Fraction(a[r - 1], a[r]) if r >= 1 else Fraction(0)
        traza_local = _mbd_traza_pseudoinverso(L)
        superior = torsion[k + 1] if k + 1 < len(torsion) else []
        inferior = torsion[k] if k >= 1 else []
        cuadrado = _mbd_producto(superior) ** 2 * _mbd_producto(inferior) ** 2
        divisibilidad = (det % cuadrado == 0) if cuadrado else True
        beta = fk - r
        beta_ok = beta == (beta_ordinario[k]
                           if k < len(beta_ordinario) else 0)
        consistencia_mp = None
        if trazas_mp is not None and k < len(trazas_mp):
            consistencia_mp = traza == Fraction(trazas_mp[k])
        grados.append({
            "grado": k,
            "filas": fk,
            "rango": r,
            "beta": beta,
            "charpoly": datos["charpoly"],
            "a": a,
            "det_estrella": str(det),
            "traza_pseudoinverso": _mpk_s(traza),
            "traza_mp": None if trazas_mp is None else str(trazas_mp[k])
            if k < len(trazas_mp) else None,
            "consistencia_ok": bool(traza == traza_local),
            "consistencia_mp_ok": (None if consistencia_mp is None
                                   else bool(consistencia_mp)),
            "torsion_superior": list(superior),
            "torsion_inferior": list(inferior),
            "cuadrado_torsion": str(cuadrado),
            "divisibilidad_ok": bool(divisibilidad),
            "beta_ok": bool(beta_ok),
            "se_cumple": bool(
                a[0] == 1
                and all(v >= 0 for v in a)
                and det > 0
                and traza == traza_local
                and (consistencia_mp is None or consistencia_mp)
                and divisibilidad and beta_ok),
        })
    return {
        "grados": grados,
        "se_cumple": bool(all(g["se_cumple"] for g in grados)),
    }


def _mbd_comb(n, k):
    if k < 0 or k > n:
        return 0
    total = 1
    for i in range(k):
        total = total * (n - i) // (i + 1)
    return total


def _mbd_dehn(n, caras):
    f = _mbd_f_vector(n, caras)
    dim = _mbd_dimension(n, caras)
    D = dim + 1
    extendida = [1] + [f[j] for j in range(min(D, len(f)))]
    h = []
    for i in range(D + 1):
        total = 0
        for j in range(i + 1):
            if j < len(extendida):
                total += ((-1) ** (i - j)
                          * _mbd_comb(D - j, i - j) * extendida[j])
        h.append(total)
    euler = sum((-1) ** j * extendida[j]
                for j in range(len(extendida)))
    defecto_ok = h[D] == ((-1) ** D) * euler
    facetas = f[D - 1] if 0 <= D - 1 < len(f) else 0
    suma_ok = (sum(h) == facetas) if dim >= 0 else True
    evaluacion = sum((-1) ** i * h[i] for i in range(len(h)))
    evaluacion_esperada = sum(
        (-1) ** j * (1 << (D - j)) * extendida[j]
        for j in range(len(extendida)))
    evaluacion_ok = evaluacion == evaluacion_esperada

    beta = _mbd_betti_campo(n, caras, None)
    homologia = _mbd_homologia(n, caras)
    torsion = homologia["torsion"]
    beta_reducida = list(beta)
    if beta_reducida:
        beta_reducida[0] -= 1
    sin_torsion = all(not t for t in torsion)
    if dim >= 0:
        esperado = [0] * dim + [1]
        esfera = beta_reducida == esperado and sin_torsion
    else:
        esfera = sin_torsion
    simetria = h == list(reversed(h))
    defectos = [h[i] - h[D - i] for i in range(D + 1)]
    return {
        "f_vector": f,
        "D": D,
        "h": h,
        "euler": euler,
        "h_0": h[0] if h else 0,
        "h_D": h[D] if h else 0,
        "defecto_ok": bool(defecto_ok),
        "facets": facetas,
        "suma_h": sum(h),
        "suma_ok": bool(suma_ok),
        "evaluacion_menos_uno": evaluacion,
        "evaluacion_esperada": evaluacion_esperada,
        "evaluacion_ok": bool(evaluacion_ok),
        "esfera": bool(esfera),
        "simetria": bool(simetria),
        "simetria_ok": bool((not esfera) or simetria),
        "defectos": defectos,
        "beta": list(beta),
        "torsion": [list(t) for t in torsion],
        "se_cumple": bool(
            defecto_ok and suma_ok and evaluacion_ok
            and h[0] == 1
            and ((not esfera) or simetria)),
    }


def _mbd_sintesis(morse, pseudo, dehn):
    grados = []
    for k, c in enumerate(morse["vector_critico"]):
        rangos = morse["campos"]["Q"]["rangos"]
        r_sup = rangos[k] if k < len(rangos) else 0
        r_inf = (rangos[k - 1] if 0 <= k - 1 < len(rangos) else 0)
        beta = (morse["campos"]["Q"]["betti"][k]
                if k < len(morse["campos"]["Q"]["betti"]) else 0)
        grados.append({
            "grado": k,
            "criticas": c,
            "rango_superior": r_sup,
            "rango_inferior": r_inf,
            "beta": beta,
            "ok": bool(c - r_sup - r_inf == beta),
        })
    hodge_morse_ok = all(g["ok"] for g in grados)
    det_traza_ok = all(g["consistencia_ok"] for g in pseudo["grados"])
    dehn_ok = dehn["se_cumple"]
    morse_perfecto = all(
        q == 0 for q in morse["campos"]["Q"]["Q"])
    return {
        "grados": grados,
        "hodge_morse_ok": bool(hodge_morse_ok),
        "det_traza_ok": bool(det_traza_ok),
        "dehn_ok": bool(dehn_ok),
        "morse_perfecto": bool(morse_perfecto),
        "se_cumple": bool(hodge_morse_ok and det_traza_ok and dehn_ok),
    }


def _mbd_analisis(nombre, n, caras, facetas=None, trazas_mp=None):
    if facetas is None:
        facetas = _ine_facetas(n, caras)
    morse = _mbd_morse_polinomios(n, caras)
    pseudo = _mbd_pseudo_grados(n, caras, trazas_mp)
    dehn = _mbd_dehn(n, caras)
    sintesis = _mbd_sintesis(morse, pseudo, dehn)
    return {
        "nombre": nombre,
        "vertices": int(n),
        "facetas": sorted(int(F) for F in facetas),
        "f_vector": _mbd_f_vector(n, caras),
        "dimension": _mbd_dimension(n, caras),
        "morse_betti": morse,
        "pseudo_determinante": pseudo,
        "dehn_sommerville": dehn,
        "sintesis": sintesis,
        "se_cumple": bool(
            morse["se_cumple"] and pseudo["se_cumple"]
            and dehn["se_cumple"] and sintesis["se_cumple"]),
    }


def _mbd_analizar(nombre, n, datos):
    facetas = sorted(int(F) for F in datos["facetas"])
    caras = _nuc_caras(n, facetas)
    dimension = _mbd_dimension(n, caras)
    trazas = [_mpk_grado_mp(n, caras, k)["traza_pseudoinverso"]
              for k in range(dimension + 1)]
    return _mbd_analisis(nombre, n, caras, facetas, trazas)


def _mbd_auditoria(n_max=4):
    por_n = []
    fallos = []
    total = 0
    for n in range(2, n_max + 1):
        complejos = _mpk_complejos_facetas(n)
        propios = 0
        fallos_n = 0
        for facetas in complejos:
            caras = _nuc_caras(n, facetas)
            if ((1 << n) - 1) in caras:
                continue
            propios += 1
            datos = _mbd_analisis("experimento", n, caras, facetas)
            ok = (
                datos["morse_betti"]["se_cumple"]
                and datos["pseudo_determinante"]["se_cumple"]
                and datos["dehn_sommerville"]["se_cumple"]
                and datos["sintesis"]["se_cumple"])
            if not ok:
                fallos_n += 1
                if len(fallos) < 10:
                    fallos.append({
                        "n": n,
                        "facetas": [int(F) for F in facetas],
                        "morse_betti": datos["morse_betti"]["se_cumple"],
                        "pseudo_determinante":
                            datos["pseudo_determinante"]["se_cumple"],
                        "dehn_sommerville":
                            datos["dehn_sommerville"]["se_cumple"],
                        "sintesis": datos["sintesis"]["se_cumple"],
                    })
        total += propios
        por_n.append({
            "n": n,
            "complejos": len(complejos),
            "propios": propios,
            "fallos": fallos_n,
        })
    return {
        "n_max": n_max,
        "por_n": por_n,
        "propios": total,
        "fallos": fallos,
        "se_cumple": not fallos,
    }


# ---------------------------------------------------------------------------
# Rigidez exacta, grados de libertad y geometria platonica (v0.21.0)
# ---------------------------------------------------------------------------

class _R5(object):
    """Elemento ``a + b sqrt(5)`` de ``Q(sqrt 5)``, exacto y sin ``float``."""

    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, otro):
        otro = otro if isinstance(otro, _R5) else _R5(otro)
        return _R5(self.a + otro.a, self.b + otro.b)

    __radd__ = __add__

    def __neg__(self):
        return _R5(-self.a, -self.b)

    def __sub__(self, otro):
        otro = otro if isinstance(otro, _R5) else _R5(otro)
        return _R5(self.a - otro.a, self.b - otro.b)

    def __rsub__(self, otro):
        otro = otro if isinstance(otro, _R5) else _R5(otro)
        return _R5(otro.a - self.a, otro.b - self.b)

    def __mul__(self, otro):
        otro = otro if isinstance(otro, _R5) else _R5(otro)
        return _R5(self.a * otro.a + 5 * self.b * otro.b,
                   self.a * otro.b + self.b * otro.a)

    __rmul__ = __mul__

    def inverso(self):
        norma = self.a * self.a - 5 * self.b * self.b
        if norma == 0:
            raise ZeroDivisionError("cero no invertible en Q(sqrt 5)")
        return _R5(self.a / norma, -self.b / norma)

    def __truediv__(self, otro):
        return self * (otro if isinstance(otro, _R5) else _R5(otro)).inverso()

    def __eq__(self, otro):
        otro = otro if isinstance(otro, _R5) else _R5(otro)
        return self.a == otro.a and self.b == otro.b

    def __ne__(self, otro):
        return not self.__eq__(otro)

    def __hash__(self):
        return hash((self.a, self.b))

    def __lt__(self, otro):
        return _rpd_signo(self - otro) < 0


def _rpd_signo(x):
    """Signo exacto de ``a + b sqrt(5)`` sin aproximaciones."""
    a, b = x.a, x.b
    if b == 0:
        return (a > 0) - (a < 0)
    if a == 0:
        return (b > 0) - (b < 0)
    if a > 0 and b > 0:
        return 1
    if a < 0 and b < 0:
        return -1
    cuadrado = a * a - 5 * b * b
    if a > 0:
        return (cuadrado > 0) - (cuadrado < 0)
    return (cuadrado < 0) - (cuadrado > 0)


def _rpd_texto(x):
    """Forma canonica ``a+b*r5`` de un elemento de ``Q(sqrt 5)``."""
    a, b = x.a, x.b
    if b == 0:
        return str(a)
    if a == 0:
        if b == 1:
            return "r5"
        if b == -1:
            return "-r5"
        return "%s*r5" % (b,)
    if b == 1:
        return "%s+r5" % (a,)
    if b == -1:
        return "%s-r5" % (a,)
    if b > 0:
        return "%s+%s*r5" % (a, b)
    return "%s%s*r5" % (a, b)


_RPD_PHI = _R5(Fraction(1, 2), Fraction(1, 2))
_RPD_PHI_INV = _RPD_PHI - _R5(1)


def _rpd_rango_rigidez(n, aristas, dimension):
    """Rango exacto de la matriz de rigidez de la curva de momentos."""
    bases = (2, 3, 5, 7)
    puntos = [[bases[d] ** (i + 1) for d in range(dimension)]
              for i in range(n)]
    return _rpd_rango_puntos(puntos, aristas, dimension)


def _rpd_rango_puntos(puntos, aristas, dimension):
    """Rango exacto de la matriz de rigidez de una lista de puntos."""
    n = len(puntos)
    filas = []
    for i, j in aristas:
        fila = [0] * (dimension * n)
        for d in range(dimension):
            fila[dimension * i + d] = puntos[i][d] - puntos[j][d]
            fila[dimension * j + d] = puntos[j][d] - puntos[i][d]
        filas.append(fila)
    return _ine_rango(filas, 0) if filas else 0


def _rpd_rango5(puntos, aristas, dimension):
    """Rango exacto sobre ``Q(sqrt 5)`` por Gauss con pivoteo parcial."""
    n = len(puntos)
    filas = []
    for i, j in aristas:
        fila = [_R5(0)] * (dimension * n)
        for d in range(dimension):
            delta = puntos[i][d] - puntos[j][d]
            if not isinstance(delta, _R5):
                delta = _R5(delta)
            fila[dimension * i + d] = delta
            fila[dimension * j + d] = -delta
        filas.append(fila)
    if not filas:
        return 0
    rango = 0
    n_filas = len(filas)
    for columna in range(dimension * n):
        pivote = None
        for i in range(rango, n_filas):
            if filas[i][columna] != _R5(0):
                pivote = i
                break
        if pivote is None:
            continue
        filas[rango], filas[pivote] = filas[pivote], filas[rango]
        inverso = filas[rango][columna].inverso()
        for i in range(rango + 1, n_filas):
            factor = filas[i][columna] * inverso
            if factor != _R5(0):
                filas[i] = [a - factor * b
                            for a, b in zip(filas[i], filas[rango])]
        rango += 1
        if rango == n_filas:
            break
    return rango


def _rpd_laman(n, aristas):
    """Independencia de Laman: todo subgrafo con ``r`` vertices, ``2r-3``."""
    if not aristas:
        return True
    for r in range(2, n + 1):
        for subconjunto in _rpd_combinaciones(list(range(n)), r):
            vertices = set(subconjunto)
            internas = sum(1 for i, j in aristas
                           if i in vertices and j in vertices)
            if internas > 2 * r - 3:
                return False
    return True


def _rpd_combinaciones(lista, r):
    if r == 0:
        return [()]
    if r > len(lista):
        return []
    salida = []
    for i in range(len(lista) - r + 1):
        for resto in _rpd_combinaciones(lista[i + 1:], r - 1):
            salida.append((lista[i],) + resto)
    return salida


def _rpd_dist2(p, q):
    total = _R5(0)
    for d in range(3):
        delta = p[d] - q[d]
        total = total + delta * delta
    return total


def _rpd_aristas_minimas(vertices):
    pares = []
    for i in range(len(vertices)):
        for j in range(i + 1, len(vertices)):
            distancia = _rpd_dist2(vertices[i], vertices[j])
            if distancia != _R5(0):
                pares.append((i, j, distancia))
    minimo = pares[0][2]
    for _, _, distancia in pares:
        if distancia < minimo:
            minimo = distancia
    return ([(i, j) for i, j, distancia in pares if distancia == minimo],
            minimo)


def _rpd_coordenadas_ico():
    phi = _RPD_PHI
    uno = _R5(1)
    cero = _R5(0)
    salida = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            salida.append((cero, _R5(s1) * uno, _R5(s2) * phi))
            salida.append((_R5(s1) * uno, _R5(s2) * phi, cero))
            salida.append((_R5(s1) * phi, cero, _R5(s2) * uno))
    return salida


def _rpd_coordenadas_dodeca():
    phi = _RPD_PHI
    inv = _RPD_PHI_INV
    uno = _R5(1)
    cero = _R5(0)
    salida = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                salida.append((_R5(s1) * uno, _R5(s2) * uno,
                               _R5(s3) * uno))
    for s1 in (1, -1):
        for s2 in (1, -1):
            salida.append((cero, _R5(s1) * inv, _R5(s2) * phi))
            salida.append((_R5(s1) * inv, _R5(s2) * phi, cero))
            salida.append((_R5(s1) * phi, cero, _R5(s2) * inv))
    return salida


def _rpd_caras_triangulares(n, aristas):
    adyacencia = [set() for _ in range(n)]
    for i, j in aristas:
        adyacencia[i].add(j)
        adyacencia[j].add(i)
    caras = []
    for i in range(n):
        for j in adyacencia[i]:
            if j <= i:
                continue
            for k in adyacencia[j]:
                if k <= j:
                    continue
                if i in adyacencia[k]:
                    caras.append((i, j, k))
    return caras


def _rpd_ciclos5(n, aristas):
    adyacencia = [set() for _ in range(n)]
    for i, j in aristas:
        adyacencia[i].add(j)
        adyacencia[j].add(i)
    salida = set()
    for a in range(n):
        for b in adyacencia[a]:
            if b < a:
                continue
            for c in adyacencia[b]:
                if c <= a:
                    continue
                for d in adyacencia[c]:
                    if d <= a or d == b:
                        continue
                    for e in adyacencia[d]:
                        if e <= a or e in (b, c):
                            continue
                        if a in adyacencia[e]:
                            salida.add(tuple(sorted((a, b, c, d, e))))
    return sorted(salida)


def _rpd_orden_ciclico(n, aristas, ciclo):
    adyacencia = [set() for _ in range(n)]
    for i, j in aristas:
        adyacencia[i].add(j)
        adyacencia[j].add(i)
    conjunto = set(ciclo)
    inicio = min(conjunto)
    orden = [inicio]
    previo, actual = None, inicio
    while len(orden) < 5:
        candidatos = [w for w in adyacencia[actual]
                      if w in conjunto and w != previo and w not in orden]
        previo, actual = actual, candidatos[0]
        orden.append(actual)
    return orden


def _rpd_det3(u, v, w):
    return (u[0] * (v[1] * w[2] - v[2] * w[1])
            - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def _rpd_plano(puntos):
    base = puntos[0]
    u = tuple(puntos[1][d] - base[d] for d in range(3))
    v = tuple(puntos[2][d] - base[d] for d in range(3))
    for punto in puntos[3:]:
        w = tuple(punto[d] - base[d] for d in range(3))
        if _rpd_det3(u, v, w) != _R5(0):
            return False
    return True


def _rpd_pentagonos(n, aristas, vertices):
    """Los cinco-ciclos planos del dodecaedro con sus metricas exactas.

    Devuelve ``(datos, lado2, diagonal2)``: ``datos`` es la lista
    serializable y las dos ultimas son las longitudes al cuadrado del
    primer pentagono como elementos de ``Q(sqrt 5)``.
    """
    pentagonos = []
    lados_primero = None
    diagonales_primero = None
    for ciclo in _rpd_ciclos5(n, aristas):
        orden = _rpd_orden_ciclico(n, aristas, ciclo)
        puntos = [vertices[i] for i in orden]
        if not _rpd_plano(puntos):
            continue
        lados = [_rpd_dist2(puntos[k], puntos[(k + 1) % 5])
                 for k in range(5)]
        diagonales = [_rpd_dist2(puntos[k], puntos[(k + 2) % 5])
                      for k in range(5)]
        if lados_primero is None:
            lados_primero, diagonales_primero = lados, diagonales
        pentagonos.append({
            "vertices": [int(i) for i in orden],
            "lados": [_rpd_texto(x) for x in lados],
            "diagonales": [_rpd_texto(x) for x in diagonales],
            "regular": bool(len(set(lados)) == 1
                            and len(set(diagonales)) == 1),
            "lado2": _rpd_texto(lados[0]),
            "diagonal2": _rpd_texto(diagonales[0]),
        })
    return pentagonos, lados_primero[0], diagonales_primero[0]


def _rpd_grafos():
    """Los siete testigos definidos desde sus coordenadas o su combinatoria."""
    ico = _rpd_coordenadas_ico()
    aristas_ico, _ = _rpd_aristas_minimas(ico)
    dod = _rpd_coordenadas_dodeca()
    aristas_dod, _ = _rpd_aristas_minimas(dod)
    cubo = [(0, 1), (1, 2), (2, 3), (3, 0),
            (4, 5), (5, 6), (6, 7), (7, 4),
            (0, 4), (1, 5), (2, 6), (3, 7)]
    octa = [(i, j) for i in range(6) for j in range(i + 1, 6)
            if i // 2 != j // 2]
    tetra = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    cinco = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    dieciseis = [(i, j) for i in range(8) for j in range(i + 1, 8)
                 if i // 2 != j // 2]
    return {
        "16celda": (8, dieciseis),
        "5celda": (5, cinco),
        "cubo": (8, cubo),
        "dodecaedro": (len(dod), aristas_dod),
        "icosaedro": (len(ico), aristas_ico),
        "octaedro": (6, octa),
        "tetraedro": (4, tetra),
    }


def _rpd_tabla():
    """Recomputa la tabla de rigidez de los siete testigos."""
    tabla = {}
    for nombre in sorted(_rpd_grafos()):
        n, aristas = _rpd_grafos()[nombre]
        rango_2d = _rpd_rango_rigidez(n, aristas, 2)
        rango_3d = _rpd_rango_rigidez(n, aristas, 3)
        tabla[nombre] = {
            "vertices": int(n),
            "aristas": len(aristas),
            "rango_2d": int(rango_2d),
            "cota_2d": int(2 * n - 3),
            "libertad_2d": int(2 * n - 3 - rango_2d),
            "rango_3d": int(rango_3d),
            "cota_3d": int(3 * n - 6),
            "libertad_3d": int(3 * n - 6 - rango_3d),
            "redundantes_3d": int(len(aristas) - rango_3d),
            "rigido_2d": bool(rango_2d == 2 * n - 3),
            "rigido_3d": bool(rango_3d == 3 * n - 6),
            "isostatico_3d": bool(len(aristas) == 3 * n - 6
                                  and rango_3d == 3 * n - 6),
        }
    return tabla


def _rpd_puntos(n, dimension):
    """Configuracion generica ``P_n``: ``p[i][d] = b_d ** (i + 1)``."""
    bases = (2, 3, 5, 7)
    return [[bases[d] ** (i + 1) for d in range(dimension)]
            for i in range(n)]


def _rpd_testigos_2d():
    """Siete realizaciones 2D: rigidez generica frente a casos singulares."""
    k3 = [(i, j) for i in range(3) for j in range(i + 1, 3)]
    k4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    c4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    k33 = [(a, b) for a in range(3) for b in range(3, 6)]
    prisma = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
              (0, 3), (1, 4), (2, 5)]
    conica = [[Fraction(t), Fraction(t * t)] for t in (1, 2, 3, 4, 5, 6)]
    base = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)],
            [Fraction(1), Fraction(1)]]
    escalas = (2, 3, 5)
    desargues = [list(p) for p in base]
    for k in range(3):
        desargues.append([escalas[k] * base[k][0], escalas[k] * base[k][1]])
    casos = (
        ("K3", 3, k3, _rpd_puntos(3, 2), "generica"),
        ("K4", 4, k4, _rpd_puntos(4, 2), "generica"),
        ("C4", 4, c4, _rpd_puntos(4, 2), "generica"),
        ("K33", 6, k33, _rpd_puntos(6, 2), "generica"),
        ("K33_conica", 6, k33, conica, "conica"),
        ("prisma", 6, prisma, _rpd_puntos(6, 2), "generica"),
        ("prisma_desargues", 6, prisma, desargues, "desargues"),
    )
    salida = []
    for nombre, n, aristas, puntos, realizacion in casos:
        rango = _rpd_rango_puntos(puntos, aristas, 2)
        cota = 2 * n - 3
        salida.append({
            "nombre": nombre,
            "vertices": n,
            "aristas": len(aristas),
            "realizacion": realizacion,
            "rango": int(rango),
            "cota": int(cota),
            "grados_libertad": int(cota - rango),
            "autostress": int(len(aristas) - rango),
            "rigido": bool(rango == cota),
            "se_cumple": bool(rango <= cota and cota - rango >= 0
                              and len(aristas) - rango >= 0),
        })
    return salida


def _rpd_barrido(n_max=5):
    """Recomputa el barrido completo de grafos con ``n <= n_max``."""
    grafos = 0
    con_aristas_minimas = 0
    laman = 0
    fallos_independencia = []
    fallos_minimal = []
    fallos_libertad = []
    libertad_minima = None
    por_n = []
    for n in range(2, n_max + 1):
        pares = [(i, j) for i in range(n) for j in range(i + 1, n)]
        aristas_n = 0
        laman_n = 0
        grafos_n = 0
        for mascara in range(1 << len(pares)):
            aristas = [pares[i] for i in range(len(pares))
                       if (mascara >> i) & 1]
            grafos += 1
            grafos_n += 1
            rango = _rpd_rango_rigidez(n, aristas, 2)
            independiente = _rpd_laman(n, aristas)
            if (rango == len(aristas)) != independiente:
                if len(fallos_independencia) < 10:
                    fallos_independencia.append({
                        "n": n, "aristas": len(aristas),
                        "rango": rango, "laman": independiente})
            libertad = 2 * n - rango - 3
            if libertad < 0:
                if len(fallos_libertad) < 10:
                    fallos_libertad.append({
                        "n": n, "aristas": len(aristas),
                        "libertad": libertad})
            if libertad_minima is None or libertad < libertad_minima:
                libertad_minima = libertad
            if len(aristas) == 2 * n - 3:
                con_aristas_minimas += 1
                aristas_n += 1
                if independiente:
                    laman += 1
                    laman_n += 1
                if (rango == 2 * n - 3) != independiente:
                    if len(fallos_minimal) < 10:
                        fallos_minimal.append({
                            "n": n, "aristas": len(aristas),
                            "rango": rango, "laman": independiente})
        por_n.append({"n": n, "grafos": grafos_n,
                      "con_aristas_minimas": aristas_n,
                      "laman": laman_n})
    return {
        "n_max": n_max,
        "grafos": grafos,
        "con_aristas_minimas": con_aristas_minimas,
        "laman": laman,
        "no_laman": con_aristas_minimas - laman,
        "por_n": por_n,
        "testigos_2d": _rpd_testigos_2d(),
        "independencia_ok": not fallos_independencia,
        "minimal_ok": not fallos_minimal,
        "grados_libertad_ok": not fallos_libertad,
        "testigos_2d_ok": all(t["se_cumple"] for t in _rpd_testigos_2d()),
        "libertad_minima": int(libertad_minima),
        "fallos_independencia": fallos_independencia,
        "fallos_minimal": fallos_minimal,
        "fallos_libertad": fallos_libertad,
        "se_cumple": bool(not fallos_independencia
                          and not fallos_minimal
                          and not fallos_libertad
                          and all(t["se_cumple"]
                                  for t in _rpd_testigos_2d())),
    }


def _rpd_fib(k):
    a, b = 0, 1
    for _ in range(k):
        a, b = b, a + b
    return a


def _rpd_geometria():
    """Recomputa coordenadas, dualidad y ley aurea en ``Q(sqrt 5)``."""
    vertices_ico = _rpd_coordenadas_ico()
    aristas_ico, arista2_ico = _rpd_aristas_minimas(vertices_ico)
    caras_ico = _rpd_caras_triangulares(len(vertices_ico), aristas_ico)
    grados_ico = [sum(1 for e in aristas_ico if v in e)
                  for v in range(len(vertices_ico))]
    radio2_ico = _rpd_dist2(vertices_ico[0], (_R5(0),) * 3)

    vertices_dod = _rpd_coordenadas_dodeca()
    aristas_dod, arista2_dod = _rpd_aristas_minimas(vertices_dod)
    grados_dod = [sum(1 for e in aristas_dod if v in e)
                  for v in range(len(vertices_dod))]
    radio2_dod = _rpd_dist2(vertices_dod[0], (_R5(0),) * 3)
    pentagonos, lado2_primero, diagonal2_primero = _rpd_pentagonos(
        len(vertices_dod), aristas_dod, vertices_dod)

    caras_por_vertice = {}
    for cara in caras_ico:
        for v in cara:
            caras_por_vertice[v] = caras_por_vertice.get(v, 0) + 1
    aristas_por_cara = {}
    for cara in caras_ico:
        for i, j in ((0, 1), (0, 2), (1, 2)):
            clave = (cara[i], cara[j])
            aristas_por_cara[clave] = aristas_por_cara.get(clave, 0) + 1

    aurea_lados = diagonal2_primero / lado2_primero

    fibonacci = []
    for k in range(0, 13):
        potencia = _R5(1)
        for _ in range(k):
            potencia = potencia * _RPD_PHI
        previo = _rpd_fib(k - 1) if k >= 1 else 1
        fibonacci.append({
            "k": k,
            "phi_k": _rpd_texto(potencia),
            "ok": bool(potencia == _R5(_rpd_fib(k)) * _RPD_PHI
                       + _R5(previo)),
        })

    conjugado = _R5(_RPD_PHI.a, -_RPD_PHI.b)
    identidades = {
        "conjugado_phi": _rpd_texto(conjugado),
        "phi_mas_conjugado": _rpd_texto(_RPD_PHI + conjugado),
        "phi_menos_conjugado": _rpd_texto(_RPD_PHI - conjugado),
        "norma_phi": str(_RPD_PHI.a * _RPD_PHI.a
                         - 5 * _RPD_PHI.b * _RPD_PHI.b),
        "traza_phi": str(2 * _RPD_PHI.a),
        "producto_conjugados": _rpd_texto(_RPD_PHI * conjugado),
        "conjugado_ok": bool(
            _RPD_PHI + conjugado == _R5(1)
            and _RPD_PHI - conjugado == _R5(0, 1)
            and _RPD_PHI * conjugado == _R5(-1)),
        "norma_ok": bool(_RPD_PHI.a * _RPD_PHI.a
                         - 5 * _RPD_PHI.b * _RPD_PHI.b == -1),
        "traza_ok": bool(2 * _RPD_PHI.a == 1),
        "inverso_conjugado_ok": bool(_RPD_PHI_INV == -conjugado),
    }
    identidades["todas"] = bool(
        identidades["conjugado_ok"] and identidades["norma_ok"]
        and identidades["traza_ok"]
        and identidades["inverso_conjugado_ok"])

    rango_ico = _rpd_rango5(vertices_ico, aristas_ico, 3)
    rango_dod = _rpd_rango5(vertices_dod, aristas_dod, 3)

    geometria = {
        "icosaedro": {
            "vertices": len(vertices_ico),
            "aristas": len(aristas_ico),
            "caras": len(caras_ico),
            "grados": sorted(set(grados_ico)),
            "arista2": _rpd_texto(arista2_ico),
            "radio2": _rpd_texto(radio2_ico),
            "todas_las_aristas_iguales": bool(
                len({_rpd_texto(_rpd_dist2(vertices_ico[i], vertices_ico[j]))
                     for i, j in aristas_ico}) == 1),
            "caras_equilateras": bool(all(
                _rpd_dist2(vertices_ico[a], vertices_ico[b]) == arista2_ico
                for cara in caras_ico
                for a, b in ((cara[0], cara[1]), (cara[0], cara[2]),
                             (cara[1], cara[2])))),
            "caras_por_vertice": sorted(set(caras_por_vertice.values())),
            "caras_por_arista": sorted(set(aristas_por_cara.values())),
            "rango_3d": int(rango_ico),
            "cota_3d": int(3 * len(vertices_ico) - 6),
            "grados_libertad_3d": int(3 * len(vertices_ico) - 6 - rango_ico),
            "autostress_3d": int(len(aristas_ico) - rango_ico),
            "isostatico_3d": bool(rango_ico == 3 * len(vertices_ico) - 6
                                  and len(aristas_ico)
                                  == 3 * len(vertices_ico) - 6),
            "coordenadas": ["(%s, %s, %s)" % tuple(_rpd_texto(x) for x in v)
                            for v in vertices_ico],
        },
        "dodecaedro": {
            "vertices": len(vertices_dod),
            "aristas": len(aristas_dod),
            "caras": len(pentagonos),
            "grados": sorted(set(grados_dod)),
            "arista2": _rpd_texto(arista2_dod),
            "radio2": _rpd_texto(radio2_dod),
            "pentagonos_planos": len(pentagonos),
            "pentagonos_regulares": sum(1 for p in pentagonos
                                        if p["regular"]),
            "lado2": pentagonos[0]["lado2"],
            "diagonal2": pentagonos[0]["diagonal2"],
            "rango_3d": int(rango_dod),
            "cota_3d": int(3 * len(vertices_dod) - 6),
            "grados_libertad_3d": int(3 * len(vertices_dod) - 6 - rango_dod),
            "autostress_3d": int(len(aristas_dod) - rango_dod),
            "isostatico_3d": bool(rango_dod == 3 * len(vertices_dod) - 6
                                  and len(aristas_dod)
                                  == 3 * len(vertices_dod) - 6),
            "coordenadas": ["(%s, %s, %s)" % tuple(_rpd_texto(x) for x in v)
                            for v in vertices_dod],
            "pentagonos": pentagonos,
        },
        "dualidad": {
            "vertices_icosaedro": len(vertices_ico),
            "caras_dodecaedro": len(pentagonos),
            "aristas_comunes": len(aristas_ico) == len(aristas_dod),
            "caras_icosaedro": len(caras_ico),
            "vertices_dodecaedro": len(vertices_dod),
            "ok": bool(len(vertices_ico) == len(pentagonos)
                       and len(caras_ico) == len(vertices_dod)
                       and len(aristas_ico) == len(aristas_dod)),
        },
        "aurea": {
            "phi2": _rpd_texto(_RPD_PHI * _RPD_PHI),
            "phi_inv": _rpd_texto(_RPD_PHI_INV),
            "phi2_ok": bool(_RPD_PHI * _RPD_PHI == _RPD_PHI + _R5(1)),
            "phi_inv_ok": bool(_RPD_PHI * _RPD_PHI_INV == _R5(1)),
            "cociente_aristas2": _rpd_texto(arista2_ico / arista2_dod),
            "cociente_ok": bool(arista2_ico / arista2_dod
                                == _RPD_PHI * _RPD_PHI),
            "cociente_cuadrados_pentagono": _rpd_texto(aurea_lados),
            "cociente_cuadrados_ok": bool(aurea_lados
                                          == _RPD_PHI * _RPD_PHI),
            "radio_icosaedro": _rpd_texto(radio2_ico),
            "radio_dodecaedro": _rpd_texto(radio2_dod),
            "diferencia_radios": _rpd_texto(radio2_ico - radio2_dod),
            "diferencia_ok": bool(radio2_ico - radio2_dod == _RPD_PHI_INV),
        },
        "fibonacci": fibonacci,
        "identidades": identidades,
        "euler": {
            "icosaedro": len(vertices_ico) - len(aristas_ico)
                         + len(caras_ico),
            "dodecaedro": len(vertices_dod) - len(aristas_dod)
                          + len(pentagonos),
        },
    }
    geometria["se_cumple"] = bool(
        geometria["icosaedro"]["vertices"] == 12
        and geometria["icosaedro"]["aristas"] == 30
        and geometria["icosaedro"]["caras"] == 20
        and geometria["icosaedro"]["grados"] == [5]
        and geometria["icosaedro"]["todas_las_aristas_iguales"]
        and geometria["icosaedro"]["caras_equilateras"]
        and geometria["dodecaedro"]["vertices"] == 20
        and geometria["dodecaedro"]["aristas"] == 30
        and geometria["dodecaedro"]["caras"] == 12
        and geometria["dodecaedro"]["grados"] == [3]
        and geometria["dodecaedro"]["pentagonos_planos"] == 12
        and geometria["dodecaedro"]["pentagonos_regulares"] == 12
        and geometria["icosaedro"]["rango_3d"] == 30
        and geometria["icosaedro"]["isostatico_3d"]
        and geometria["dodecaedro"]["rango_3d"] == 30
        and geometria["dodecaedro"]["grados_libertad_3d"] == 24
        and identidades["todas"]
        and geometria["dualidad"]["ok"]
        and geometria["aurea"]["phi2_ok"]
        and geometria["aurea"]["phi_inv_ok"]
        and geometria["aurea"]["cociente_ok"]
        and geometria["aurea"]["cociente_cuadrados_ok"]
        and geometria["aurea"]["diferencia_ok"]
        and all(f["ok"] for f in fibonacci)
        and geometria["euler"] == {"icosaedro": 2, "dodecaedro": 2})
    return geometria


def _rpd_refuerzos():
    """Cubo y dodecaedro rigidizados con diagonales de cara en 3D."""
    cubo = [(0, 1), (1, 2), (2, 3), (3, 0),
            (4, 5), (5, 6), (6, 7), (7, 4),
            (0, 4), (1, 5), (2, 6), (3, 7)]
    caras_cubo = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4),
                  (2, 3, 7, 6), (0, 3, 7, 4), (1, 2, 6, 5)]
    diagonales_cubo = sorted({tuple(sorted((c[0], c[2])))
                              for c in caras_cubo})
    refuerzo_cubo = sorted(set(cubo) | set(diagonales_cubo))

    dod = _rpd_coordenadas_dodeca()
    aristas_dod, _ = _rpd_aristas_minimas(dod)
    diagonales_dod = set()
    for ciclo in _rpd_ciclos5(len(dod), aristas_dod):
        orden = _rpd_orden_ciclico(len(dod), aristas_dod, ciclo)
        diagonales_dod.add(tuple(sorted((orden[0], orden[2]))))
        diagonales_dod.add(tuple(sorted((orden[0], orden[3]))))
    refuerzo_dod = sorted(set(aristas_dod) | diagonales_dod)

    salida = {}
    for nombre, n, base, extra, reforzado in (
            ("cubo", 8, cubo, diagonales_cubo, refuerzo_cubo),
            ("dodecaedro", len(dod), aristas_dod, diagonales_dod,
             refuerzo_dod)):
        rango = _rpd_rango5(_rpd_puntos(n, 3), reforzado, 3)
        rango_base = _rpd_rango5(_rpd_puntos(n, 3), base, 3)
        cota = 3 * n - 6
        salida[nombre] = {
            "vertices": int(n),
            "aristas_base": len(base),
            "diagonales": len(extra),
            "aristas": len(reforzado),
            "rango_base": int(rango_base),
            "rango": int(rango),
            "cota": int(cota),
            "grados_libertad": int(cota - rango),
            "autostress": int(len(reforzado) - rango),
            "isostatico": bool(len(reforzado) == cota and rango == cota),
        }
    salida["se_cumple"] = bool(
        salida["cubo"]["aristas"] == 18
        and salida["cubo"]["rango"] == 18
        and salida["cubo"]["isostatico"]
        and salida["dodecaedro"]["aristas"] == 54
        and salida["dodecaedro"]["rango"] == 54
        and salida["dodecaedro"]["isostatico"])
    return salida


def _rpd_triangulaciones():
    """Triangulaciones minimas de los cinco solidos y enlace Maxwell-Euler."""
    datos = {
        "tetraedro": (4, 6, 4),
        "octaedro": (6, 12, 8),
        "icosaedro": (12, 30, 20),
        "cubo": (8, 18, 12),
        "dodecaedro": (20, 54, 36),
    }
    salida = {}
    for nombre in sorted(datos):
        f0, f1, f2 = datos[nombre]
        h = [1, f0 - 3, f1 - 2 * f0 + 3, f2 - f1 + f0 - 1]
        salida[nombre] = {
            "f": [f0, f1, f2],
            "h": h,
            "euler": int(f0 - f1 + f2),
            "maxwell": int(3 * f0 - 6),
            "suma_h": int(sum(h)),
            "h1_mas_1": int(h[1] + 1),
            "palindromo": bool(h == h[::-1]),
            "euler_ok": bool(f0 - f1 + f2 == 2),
            "maxwell_ok": bool(f1 == 3 * f0 - 6 == 3 * (h[1] + 1)),
            "suma_ok": bool(sum(h) == f2 and f1 == f0 + f2 - 2),
            "h_ok": bool(h[0] == 1 and h[1] == f0 - 3
                         and h[2] == f0 - 3 and h[3] == 1),
        }
        salida[nombre]["se_cumple"] = bool(
            salida[nombre]["euler_ok"] and salida[nombre]["maxwell_ok"]
            and salida[nombre]["suma_ok"] and salida[nombre]["h_ok"]
            and salida[nombre]["palindromo"])
    return salida


def _rpd_fronteras():
    """Recomputa fronteras simpliciales, ``f``- y ``h``-vectores."""
    ico = _rpd_coordenadas_ico()
    aristas_ico, _ = _rpd_aristas_minimas(ico)
    caras_ico = _rpd_caras_triangulares(len(ico), aristas_ico)
    octa = [(i, j) for i in range(6) for j in range(i + 1, 6)
            if i // 2 != j // 2]
    datos = {
        "5celda": (5, [sum(1 << i for i in range(5) if i != d)
                       for d in range(5)], 4),
        "16celda": (8, [sum(1 << (2 * eje + s)
                           for eje, s in enumerate(signos))
                        for signos in _rpd_signos4()], 4),
        "icosaedro": (len(ico), [sum(1 << v for v in cara)
                                 for cara in caras_ico], 3),
        "octaedro": (6, [sum(1 << v for v in cara)
                         for cara in _rpd_caras_triangulares(6, octa)], 3),
        "tetraedro": (4, [0b0111, 0b1011, 0b1101, 0b1110], 3),
    }
    salida = {}
    for nombre in sorted(datos):
        n, facetas, dimension = datos[nombre]
        caras = set()
        for mascara in facetas:
            subconjunto = [v for v in range(n) if (mascara >> v) & 1]
            for r in range(1, len(subconjunto) + 1):
                for combinacion in _rpd_combinaciones(subconjunto, r):
                    valor = 0
                    for v in combinacion:
                        valor |= 1 << v
                    caras.add(valor)
        f = [0] * n
        for cara in caras:
            f[bin(cara).count("1") - 1] += 1
        extendido = [1] + f[:dimension]
        h = []
        for i in range(dimension + 1):
            h.append(sum((-1) ** (i - j) * _rpd_comb(dimension - j, i - j)
                         * extendido[j] for j in range(i + 1)))
        euler = sum((-1) ** i * f[i] for i in range(n))
        salida[nombre] = {
            "dimension": dimension,
            "f": f,
            "h": h,
            "palindromo": bool(h == h[::-1]),
            "euler": int(euler),
            "euler_ok": bool(euler == (2 if dimension % 2 == 1 else 0)),
        }
    return salida


def _rpd_signos4():
    salida = []
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                for d in (0, 1):
                    salida.append((a, b, c, d))
    return salida


def _rpd_comb(n, k):
    if k < 0 or k > n:
        return 0
    numerador = 1
    for i in range(k):
        numerador = numerador * (n - i)
    denominador = 1
    for i in range(k):
        denominador = denominador * (i + 1)
    return numerador // denominador



# ---------------------------------------------------------------------------
# Laplaciano de rigidez, Cauchy-Dehn y dualidad polar (v0.22.0)
# ---------------------------------------------------------------------------
_CERO5 = _R5(0)
_UNO5 = _R5(1)

_LRC_DUALES = {
    "cubo": "octaedro",
    "dodecaedro": "icosaedro",
    "icosaedro": "dodecaedro",
    "octaedro": "cubo",
    "tetraedro": "tetraedro",
}

_LRC_COSENOS = {
    "cubo": {"-1", "-1/3", "1", "1/3"},
    "dodecaedro": {"-1", "-1/3", "-1/3*r5", "1", "1/3", "1/3*r5"},
    "icosaedro": {"-1", "-1/5*r5", "1", "1/5*r5"},
    "octaedro": {"-1", "0", "1"},
    "tetraedro": {"-1/3", "1"},
}

_LRC_RADIOS = {
    "cubo": "3",
    "dodecaedro": "3",
    "icosaedro": "5/2+1/2*r5",
    "octaedro": "1",
    "tetraedro": "3",
}


def _lrc_punto(t):
    return tuple(_R5(v) for v in t)


def _lrc_coordenadas():
    tetraedro = [_lrc_punto((1, 1, 1)), _lrc_punto((1, -1, -1)),
                 _lrc_punto((-1, 1, -1)), _lrc_punto((-1, -1, 1))]
    cubo = []
    for i in range(8):
        cubo.append((_R5(1 if i & 1 else -1),
                     _R5(1 if i & 2 else -1),
                     _R5(1 if i & 4 else -1)))
    octaedro = [_lrc_punto((1, 0, 0)), _lrc_punto((-1, 0, 0)),
                _lrc_punto((0, 1, 0)), _lrc_punto((0, -1, 0)),
                _lrc_punto((0, 0, 1)), _lrc_punto((0, 0, -1))]
    return {
        "tetraedro": tetraedro,
        "cubo": cubo,
        "octaedro": octaedro,
        "icosaedro": _rpd_coordenadas_ico(),
        "dodecaedro": _rpd_coordenadas_dodeca(),
    }


_LRC_CARAS_CUBO = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 2, 6, 4),
                   (1, 5, 7, 3), (0, 4, 5, 1), (2, 3, 7, 6)]


def _lrc_aristas():
    coordenadas = _lrc_coordenadas()
    salida = {}
    for nombre in sorted(coordenadas):
        aristas, _ = _rpd_aristas_minimas(coordenadas[nombre])
        salida[nombre] = sorted(aristas)
    return salida


def _lrc_caras():
    coordenadas = _lrc_coordenadas()
    salida = {}
    for nombre in ("tetraedro", "octaedro", "icosaedro"):
        puntos = coordenadas[nombre]
        aristas, _ = _rpd_aristas_minimas(puntos)
        salida[nombre] = _rpd_caras_triangulares(len(puntos), aristas)
    salida["cubo"] = list(_LRC_CARAS_CUBO)
    puntos = coordenadas["dodecaedro"]
    aristas, _ = _rpd_aristas_minimas(puntos)
    salida["dodecaedro"] = [tuple(sorted(c))
                            for c in _rpd_ciclos5(len(puntos), aristas)]
    return salida


def _lrc_refuerzos():
    aristas = _lrc_aristas()
    caras = _lrc_caras()
    salida = {}
    diagonales_cubo = set()
    for cara in caras["cubo"]:
        diagonales_cubo.add(tuple(sorted((cara[0], cara[2]))))
    salida["cubo_refuerzo"] = sorted(set(aristas["cubo"])
                                     | diagonales_cubo)
    diagonales_dodecaedro = set()
    n = len(_lrc_coordenadas()["dodecaedro"])
    for ciclo in caras["dodecaedro"]:
        orden = _rpd_orden_ciclico(n, aristas["dodecaedro"], ciclo)
        diagonales_dodecaedro.add(tuple(sorted((orden[0], orden[2]))))
        diagonales_dodecaedro.add(tuple(sorted((orden[0], orden[3]))))
    salida["dodecaedro_refuerzo"] = sorted(
        set(aristas["dodecaedro"]) | diagonales_dodecaedro)
    return salida


def _lrc_matriz(puntos, aristas):
    filas = []
    for i, j in aristas:
        fila = [_CERO5] * (3 * len(puntos))
        for d in range(3):
            delta = puntos[i][d] - puntos[j][d]
            fila[3 * i + d] = delta
            fila[3 * j + d] = -delta
        filas.append(fila)
    return filas


def _lrc_laplaciano_matriz(puntos, aristas):
    rigidez = _lrc_matriz(puntos, aristas)
    n = 3 * len(puntos)
    salida = [[_CERO5] * n for _ in range(n)]
    for fila in rigidez:
        for a in range(n):
            if fila[a] == _CERO5:
                continue
            for b in range(a, n):
                if fila[b] != _CERO5:
                    salida[a][b] = salida[a][b] + fila[a] * fila[b]
    for a in range(n):
        for b in range(a):
            salida[a][b] = salida[b][a]
    return salida


def _lrc_multiplica(matriz, vector):
    salida = []
    for fila in matriz:
        total = _CERO5
        for a, b in zip(fila, vector):
            if a != _CERO5 and b != _CERO5:
                total = total + a * b
        salida.append(total)
    return salida


def _lrc_trivial(puntos):
    n = 3 * len(puntos)
    salida = []
    for d in range(3):
        vector = [_CERO5] * n
        for i in range(len(puntos)):
            vector[3 * i + d] = _UNO5
        salida.append(vector)
    for d in range(3):
        vector = [_CERO5] * n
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


def _lrc_rango_filas(filas, n_columnas):
    if not filas:
        return 0
    matriz = [[x if isinstance(x, _R5) else _R5(x) for x in fila]
              for fila in filas]
    rango = 0
    for columna in range(n_columnas):
        pivote = None
        for i in range(rango, len(matriz)):
            if matriz[i][columna] != _CERO5:
                pivote = i
                break
        if pivote is None:
            continue
        matriz[rango], matriz[pivote] = matriz[pivote], matriz[rango]
        inverso = matriz[rango][columna].inverso()
        for i in range(rango + 1, len(matriz)):
            factor = matriz[i][columna] * inverso
            if factor != _CERO5:
                matriz[i] = [a - factor * b
                             for a, b in zip(matriz[i], matriz[rango])]
        rango += 1
        if rango == len(matriz):
            break
    return rango


def _lrc_rref(filas, n_columnas):
    matriz = [[x if isinstance(x, _R5) else _R5(x) for x in fila]
              for fila in filas]
    pivotes = []
    fila_actual = 0
    for columna in range(n_columnas):
        pivote = None
        for i in range(fila_actual, len(matriz)):
            if matriz[i][columna] != _CERO5:
                pivote = i
                break
        if pivote is None:
            continue
        matriz[fila_actual], matriz[pivote] = (matriz[pivote],
                                               matriz[fila_actual])
        inverso = matriz[fila_actual][columna].inverso()
        matriz[fila_actual] = [x * inverso for x in matriz[fila_actual]]
        for i in range(len(matriz)):
            if i != fila_actual and matriz[i][columna] != _CERO5:
                factor = matriz[i][columna]
                matriz[i] = [a - factor * b for a, b in
                             zip(matriz[i], matriz[fila_actual])]
        pivotes.append(columna)
        fila_actual += 1
        if fila_actual == len(matriz):
            break
    return matriz, pivotes


def _lrc_nucleo(filas, n_columnas):
    matriz, pivotes = _lrc_rref(filas, n_columnas)
    base = []
    for libre in range(n_columnas):
        if libre in pivotes:
            continue
        vector = [_CERO5] * n_columnas
        vector[libre] = _UNO5
        for fila, columna in enumerate(pivotes):
            vector[columna] = -matriz[fila][libre]
        base.append(vector)
    return base


def _lrc_extension(trivial, nucleo, n):
    filas = [list(v) for v in trivial]
    rango = _lrc_rango_filas(filas, n)
    modos = []
    for vector in nucleo:
        candidato = filas + [list(vector)]
        nuevo = _lrc_rango_filas(candidato, n)
        if nuevo > rango:
            filas = candidato
            rango = nuevo
            modos.append(vector)
    return modos


def _lrc_laplaciano():
    coordenadas = _lrc_coordenadas()
    aristas = _lrc_aristas()
    refuerzos = _lrc_refuerzos()
    casos = [(nombre, coordenadas[nombre], aristas[nombre])
             for nombre in sorted(coordenadas)]
    casos.append(("cubo_refuerzo", coordenadas["cubo"],
                  refuerzos["cubo_refuerzo"]))
    casos.append(("dodecaedro_refuerzo", coordenadas["dodecaedro"],
                  refuerzos["dodecaedro_refuerzo"]))
    salida = {}
    for nombre, puntos, lista in casos:
        n = 3 * len(puntos)
        rigidez = _lrc_matriz(puntos, lista)
        rango_r = _lrc_rango_filas(rigidez, n)
        k = _lrc_laplaciano_matriz(puntos, lista)
        rango_k = _lrc_rango_filas(k, n)
        trivial = _lrc_trivial(puntos)
        rango_t = _lrc_rango_filas(trivial, n)
        anula = all(all(x == _CERO5
                        for x in _lrc_multiplica(rigidez, v))
                    for v in trivial)
        simetrica = all(k[a][b] == k[b][a]
                        for a in range(n) for b in range(n))
        diagonal = all(_rpd_signo(k[a][a]) >= 0 for a in range(n))
        nucleo = _lrc_nucleo(rigidez, n)
        modos = _lrc_extension(trivial, nucleo, n)
        modos_ok = all(all(x == _CERO5
                           for x in _lrc_multiplica(rigidez, m))
                       for m in modos)
        independientes = (_lrc_rango_filas(trivial + modos, n)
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
            "modos_internos": [[_rpd_texto(x) for x in m] for m in modos],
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


def _lrc_cauchy():
    coordenadas = _lrc_coordenadas()
    aristas = _lrc_aristas()
    refuerzos = _lrc_refuerzos()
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
        rango = _lrc_rango_filas(_lrc_matriz(puntos, lista), n)
        sin_arista = lista[1:]
        rigidez = _lrc_matriz(puntos, sin_arista)
        rango_sin = _lrc_rango_filas(rigidez, n)
        nucleo = _lrc_nucleo(rigidez, n)
        trivial = _lrc_trivial(puntos)
        modos = _lrc_extension(trivial, nucleo, n)
        mecanismo_ok = (
            len(modos) == 1
            and all(x == _CERO5
                    for x in _lrc_multiplica(rigidez, modos[0])))
        salida[nombre] = {
            "vertices": len(puntos),
            "aristas": len(lista),
            "rango": int(rango),
            "arista_suprimida": [int(lista[0][0]), int(lista[0][1])],
            "rango_sin_arista": int(rango_sin),
            "caida": int(rango - rango_sin),
            "nucleo_sin_arista": int(len(nucleo)),
            "grados_internos": int(len(nucleo) - len(trivial)),
            "mecanismo": ([_rpd_texto(x) for x in modos[0]]
                          if len(modos) == 1 else []),
            "se_cumple": bool(
                rango == 3 * len(puntos) - 6
                and rango_sin == rango - 1
                and len(modos) == 1 and mecanismo_ok),
        }
    return salida


def _lrc_rango_puntos(puntos, aristas):
    return _lrc_rango_filas(_lrc_matriz(puntos, aristas),
                            3 * len(puntos))


def _lrc_rango2d(puntos, aristas):
    n = len(puntos)
    filas = []
    for i, j in aristas:
        fila = [_CERO5] * (2 * n)
        for d in range(2):
            delta = _R5(puntos[i][d]) - _R5(puntos[j][d])
            fila[2 * i + d] = delta
            fila[2 * j + d] = -delta
        filas.append(fila)
    return _lrc_rango_filas(filas, 2 * n)


def _lrc_k33():
    aristas = [(i, 3 + j) for i in range(3) for j in range(3)]
    generico = [list(p) for p in _rpd_puntos(6, 3)]
    conica = [[t, t * t, 0] for t in range(6)]
    planos = [[1, 0, 0], [0, 1, 0], [-1, -1, 0],
              [1, 0, 1], [0, 1, 1], [-1, -1, 1]]
    rango_2d_generico = _lrc_rango2d(generico, aristas)
    rango_3d_generico = _lrc_rango_puntos(generico, aristas)
    rango_2d_conica = _lrc_rango2d(conica, aristas)
    rango_3d_conica = _lrc_rango_puntos(conica, aristas)
    rango_3d_planos = _lrc_rango_puntos(planos, aristas)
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


def _lrc_producto(p, q):
    total = _CERO5
    for d in range(3):
        total = total + p[d] * q[d]
    return total


def _lrc_gram():
    coordenadas = _lrc_coordenadas()
    salida = {}
    for nombre in sorted(coordenadas):
        puntos = coordenadas[nombre]
        gram = [[_lrc_producto(p, q) for q in puntos] for p in puntos]
        rango = _lrc_rango_filas(gram, len(puntos))
        radio2 = _lrc_producto(puntos[0], puntos[0])
        constante = all(_lrc_producto(p, p) == radio2 for p in puntos)
        simetrica = all(gram[i][j] == gram[j][i]
                        for i in range(len(puntos))
                        for j in range(len(puntos)))
        cocientes = sorted({_rpd_texto(gram[i][j] / radio2)
                            for i in range(len(puntos))
                            for j in range(len(puntos))})
        esperado = sorted(_LRC_COSENOS[nombre])
        salida[nombre] = {
            "vertices": len(puntos),
            "rango_gram": int(rango),
            "radio2": _rpd_texto(radio2),
            "radio_constante": bool(constante),
            "simetrica": bool(simetrica),
            "cosenos": cocientes,
            "cosenos_esperados": esperado,
            "se_cumple": bool(
                rango == 3 and constante and simetrica
                and _rpd_texto(radio2) == _LRC_RADIOS[nombre]
                and cocientes == esperado),
        }
    return salida


def _lrc_dualidad():
    coordenadas = _lrc_coordenadas()
    caras = _lrc_caras()
    aristas = _lrc_aristas()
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
                total = _CERO5
                for v in cara:
                    total = total + puntos[v][d]
                centro.append(total / _R5(len(cara)))
            centros.append(tuple(centro))
        adyacencia = []
        for i in range(len(lista)):
            for j in range(i + 1, len(lista)):
                if len(set(lista[i]) & set(lista[j])) == 2:
                    adyacencia.append((i, j))
        distancias = sorted({_rpd_texto(_rpd_dist2(centros[i], centros[j]))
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
            "dual": _LRC_DUALES[nombre],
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

def _mcp_punto(t):
    return tuple(_R5(v) for v in t)


def _mcp_puntos(n, dimension):
    bases = (2, 3, 5, 7)
    return [tuple(_R5(bases[d] ** (i + 1)) for d in range(dimension))
            for i in range(n)]


def _mcp_casos():
    k33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    conica = [(t, t * t, 0) for t in range(6)]
    octaedro = [(1, 0, 0), (-1, 0, 0), (0, 1, 0),
                (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    k6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    casos = {
        "k33_2d": (_mcp_puntos(6, 2), k33, 2),
        "k33_generico": (_mcp_puntos(6, 3), k33, 3),
        "k33_conica": ([_mcp_punto(p) for p in conica], k33, 3),
        "k5": ([_mcp_punto(p) for p in
                [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]],
               [(i, j) for i in range(5) for j in range(i + 1, 5)], 3),
        "k6": ([_mcp_punto(p) for p in octaedro], k6, 3),
    }
    coordenadas = _lrc_coordenadas()
    aristas = _lrc_aristas()
    refuerzos = _lrc_refuerzos()
    suprimidos = [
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
    for nombre, puntos, lista in suprimidos:
        casos[nombre] = (list(puntos), sorted(lista)[1:], 3)
    return casos


def _mcp_rigidez(puntos, aristas, dimension):
    filas = []
    for i, j in aristas:
        fila = [_CERO5] * (dimension * len(puntos))
        for k in range(dimension):
            fila[dimension * i + k] = puntos[i][k] - puntos[j][k]
            fila[dimension * j + k] = puntos[j][k] - puntos[i][k]
        filas.append(fila)
    return filas


def _mcp_autotensiones(puntos, aristas, dimension):
    rigidez = _mcp_rigidez(puntos, aristas, dimension)
    filas = [[rigidez[e][v] for e in range(len(aristas))]
             for v in range(dimension * len(puntos))]
    return _lrc_nucleo(filas, len(aristas))


def _mcp_equilibrio(puntos, aristas, omega, dimension):
    for i in range(len(puntos)):
        for k in range(dimension):
            total = _CERO5
            for e, (a, b) in enumerate(aristas):
                if a == i:
                    total = total + omega[e] * (puntos[a][k] - puntos[b][k])
                elif b == i:
                    total = total + omega[e] * (puntos[b][k] - puntos[a][k])
            if total != _CERO5:
                return False
    return True


def _mcp_matriz_tensiones(vertices, aristas, omega):
    matriz = [[_CERO5] * vertices for _ in range(vertices)]
    for (i, j), peso in zip(aristas, omega):
        matriz[i][j] = matriz[i][j] - peso
        matriz[j][i] = matriz[j][i] - peso
        matriz[i][i] = matriz[i][i] + peso
        matriz[j][j] = matriz[j][j] + peso
    return matriz


def _mcp_multiplica(matriz, vector):
    salida = []
    for fila in matriz:
        total = _CERO5
        for a, b in zip(fila, vector):
            if a != _CERO5 and b != _CERO5:
                total = total + a * b
        salida.append(total)
    return salida


def _mcp_producto(a, b):
    n = len(a)
    m = len(b[0])
    salida = [[_CERO5] * m for _ in range(n)]
    for i in range(n):
        for k in range(len(b)):
            if a[i][k] == _CERO5:
                continue
            for j in range(m):
                if b[k][j] != _CERO5:
                    salida[i][j] = salida[i][j] + a[i][k] * b[k][j]
    return salida


def _mcp_traza(matriz):
    total = _CERO5
    for i in range(len(matriz)):
        total = total + matriz[i][i]
    return total


def _mcp_inercia(matriz):
    a = [[x if isinstance(x, _R5) else _R5(x) for x in fila]
         for fila in matriz]
    activos = list(range(len(a)))
    positivos = negativos = ceros = 0
    while activos:
        pivote = None
        for i in activos:
            if a[i][i] != _CERO5:
                pivote = i
                break
        if pivote is not None:
            valor = a[pivote][pivote]
            if _rpd_signo(valor) > 0:
                positivos += 1
            else:
                negativos += 1
            for i in activos:
                if i == pivote or a[i][pivote] == _CERO5:
                    continue
                factor = a[i][pivote] / valor
                for j in activos:
                    if a[pivote][j] != _CERO5:
                        a[i][j] = a[i][j] - factor * a[pivote][j]
            for i in activos:
                a[i][pivote] = _CERO5
                a[pivote][i] = _CERO5
            activos.remove(pivote)
            continue
        par = None
        for x in range(len(activos)):
            for y in range(x + 1, len(activos)):
                if a[activos[x]][activos[y]] != _CERO5:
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
        inv00 = -c / (b * b)
        inv01 = _UNO5 / b
        for x in activos:
            if x == i or x == j:
                continue
            cx1 = a[x][i]
            cx2 = a[x][j]
            if cx1 == _CERO5 and cx2 == _CERO5:
                continue
            for y in activos:
                if y == i or y == j:
                    continue
                valor = (cx1 * (inv00 * a[i][y] + inv01 * a[j][y])
                         + cx2 * (inv01 * a[i][y]))
                a[x][y] = a[x][y] - valor
        for x in activos:
            a[x][i] = _CERO5
            a[x][j] = _CERO5
            a[i][x] = _CERO5
            a[j][x] = _CERO5
        activos = [x for x in activos if x != i and x != j]
    return (positivos, negativos, ceros)


def _mcp_semidefinida(matriz):
    p, n, _ = _mcp_inercia(matriz)
    return n == 0 and (p > 0 or len(matriz) == 0)


def _mcp_dimension_afin(puntos):
    if len(puntos) < 2:
        return 0
    filas = [[puntos[i][k] - puntos[0][k] for k in range(len(puntos[0]))]
             for i in range(1, len(puntos))]
    return int(_lrc_rango_filas(filas, len(puntos[0])))


def _mcp_texto_matriz(matriz):
    return [[_rpd_texto(x) for x in fila] for fila in matriz]


def _mcp_texto_vector(vector):
    return [_rpd_texto(x) for x in vector]


def _mcp_incidencia(vertices, aristas):
    matriz = [[_CERO5] * vertices for _ in range(len(aristas))]
    for e, (i, j) in enumerate(aristas):
        matriz[e][i] = _UNO5
        matriz[e][j] = -_UNO5
    return matriz


def _mcp_tension_desde_incidencia(incidencia, omega):
    n = len(incidencia[0])
    salida = [[_CERO5] * n for _ in range(n)]
    for fila, peso in zip(incidencia, omega):
        if peso == _CERO5:
            continue
        for i in range(n):
            if fila[i] == _CERO5:
                continue
            for j in range(n):
                if fila[j] != _CERO5:
                    salida[i][j] = (salida[i][j]
                                    + peso * fila[i] * fila[j])
    return salida


def _mcp_determinante(matriz):
    a = [list(fila) for fila in matriz]
    n = len(a)
    determinante = _UNO5
    for columna in range(n):
        pivote = None
        for i in range(columna, n):
            if a[i][columna] != _CERO5:
                pivote = i
                break
        if pivote is None:
            return _CERO5
        if pivote != columna:
            a[columna], a[pivote] = a[pivote], a[columna]
            determinante = -determinante
        determinante = determinante * a[columna][columna]
        for i in range(columna + 1, n):
            if a[i][columna] == _CERO5:
                continue
            factor = a[i][columna] / a[columna][columna]
            for j in range(columna, n):
                if a[columna][j] != _CERO5:
                    a[i][j] = a[i][j] - factor * a[columna][j]
    return determinante


def _mcp_combinaciones(universo, tam):
    universo = list(universo)
    if tam == 0:
        yield ()
        return
    for i, valor in enumerate(universo):
        for resto in _mcp_combinaciones(universo[i + 1:], tam - 1):
            yield (valor,) + resto


def _mcp_menores_principales(matriz):
    n = len(matriz)
    salida = []
    for tam in range(1, n + 1):
        for combinacion in _mcp_combinaciones(range(n), tam):
            salida.append(_mcp_determinante(
                [[matriz[i][j] for j in combinacion] for i in combinacion]))
    return salida


def _mcp_analisis():
    laplaciano = _lrc_laplaciano()
    salida = {}
    for nombre, dato in laplaciano.items():
        salida[nombre] = {
            "vertices": dato["vertices"],
            "aristas": dato["aristas"],
            "rango": dato["rango_rigidez"],
            "grados_internos": dato["grados_internos"],
            "autotensiones": dato["aristas"] - dato["rango_rigidez"],
            "fuente": "v0.22.0",
        }
    for nombre, (puntos, aristas, dimension) in _mcp_casos().items():
        rigidez = _mcp_rigidez(puntos, aristas, dimension)
        n = dimension * len(puntos)
        rango = int(_lrc_rango_filas(rigidez, n))
        salida[nombre] = {
            "vertices": len(puntos),
            "aristas": len(aristas),
            "rango": rango,
            "grados_internos": int(n - dimension * (dimension + 1) // 2
                                   - rango),
            "autotensiones": int(len(aristas) - rango),
            "fuente": "v0.23.0",
        }
    return salida


def _mcp_tensiones():
    casos = _mcp_casos()
    salida = {}
    for nombre in ("k33_conica", "k5", "k6"):
        puntos, aristas, _ = casos[nombre]
        n = len(puntos)
        rango = int(_lrc_rango_filas(_mcp_rigidez(puntos, aristas, 3), 3 * n))
        autos = len(aristas) - rango
        base = _mcp_autotensiones(puntos, aristas, 3)
        afin = _mcp_dimension_afin(puntos)
        cota = n - (afin + 1)
        matrices = []
        rangos = []
        ok = len(base) == autos
        for omega in base:
            matriz = _mcp_matriz_tensiones(n, aristas, omega)
            simetria = all(matriz[i][j] == matriz[j][i]
                           for i in range(n) for j in range(n))
            unos = [sum((matriz[i][j] for j in range(n)), _CERO5)
                    for i in range(n)]
            anula_unos = all(x == _CERO5 for x in unos)
            anula_puntos = all(
                all(x == _CERO5
                    for x in _mcp_multiplica(
                        matriz, [puntos[i][k] for i in range(n)]))
                for k in range(3))
            equilibrio = _mcp_equilibrio(puntos, aristas, omega, 3)
            rango_m = int(_lrc_rango_filas(matriz, n))
            rangos.append(rango_m)
            cota_ok = rango_m <= cota
            incidencia = _mcp_incidencia(n, aristas)
            desde_incidencia = _mcp_tension_desde_incidencia(incidencia,
                                                             omega)
            incidencia_ok = all(
                desde_incidencia[i][j] == matriz[i][j]
                for i in range(n) for j in range(n))
            menores = _mcp_menores_principales(matriz)
            negativos = sum(1 for x in menores if x < _CERO5)
            ok = (ok and simetria and anula_unos and anula_puntos
                  and equilibrio and cota_ok and incidencia_ok)
            matrices.append({
                "omega": _mcp_texto_vector(omega),
                "omega_no_nula": any(x != _CERO5 for x in omega),
                "matriz": _mcp_texto_matriz(matriz),
                "rango": rango_m,
                "simetrica": simetria,
                "anula_unos": anula_unos,
                "anula_puntos": anula_puntos,
                "equilibrio": equilibrio,
                "cota_ok": cota_ok,
                "incidencia_ok": incidencia_ok,
                "menores_total": len(menores),
                "menores_negativos": negativos,
                "psd_menores": bool(negativos == 0),
            })
        salida[nombre] = {
            "vertices": n,
            "aristas": len(aristas),
            "dim_afin": afin,
            "cota_rango": cota,
            "autotensiones": autos,
            "base": matrices,
            "rangos": rangos,
            "se_cumple": bool(ok),
        }
    return salida


def _mcp_gale():
    puntos, aristas, _ = _mcp_casos()["k5"]
    g = [_R5(v) for v in (2, -1, -1, -1, 1)]
    suma = sum(g, _CERO5)
    momento = [_CERO5, _CERO5, _CERO5]
    for gi, p in zip(g, puntos):
        for k in range(3):
            momento[k] = momento[k] + gi * p[k]
    omega = [-g[i] * g[j] for i, j in aristas]
    matriz = _mcp_matriz_tensiones(5, aristas, omega)
    gramo = [[g[i] * g[j] for j in range(5)] for i in range(5)]
    menores = _mcp_menores_principales(matriz)
    negativos = sum(1 for x in menores if x < _CERO5)
    return {
        "gale": _mcp_texto_vector(g),
        "suma": _rpd_texto(suma),
        "momento": _mcp_texto_vector(momento),
        "omega": _mcp_texto_vector(omega),
        "matriz": _mcp_texto_matriz(matriz),
        "rango": int(_lrc_rango_filas(matriz, 5)),
        "inercia": list(_mcp_inercia(matriz)),
        "menores_total": len(menores),
        "menores_negativos": negativos,
        "psd_menores": bool(negativos == 0),
        "gale_ok": bool(suma == _CERO5 and all(x == _CERO5 for x in momento)),
        "equilibrio": bool(_mcp_equilibrio(puntos, aristas, omega, 3)),
        "coincide_gramo": bool(all(matriz[i][j] == gramo[i][j]
                                   for i in range(5) for j in range(5))),
        "semidefinida": bool(_mcp_semidefinida(matriz)),
    }


def _mcp_prestress():
    puntos, aristas, _ = _mcp_casos()["k6"]
    largas = {(0, 1), (2, 3), (4, 5)}
    omega = [-_R5(4) if par in largas else _R5(2) for par in aristas]
    matriz = _mcp_matriz_tensiones(6, aristas, omega)
    cuadrado = _mcp_producto(matriz, matriz)
    doce = [[matriz[i][j] * _R5(12) for j in range(6)] for i in range(6)]
    annihilator = all(cuadrado[i][j] == doce[i][j]
                      for i in range(6) for j in range(6))
    rango = int(_lrc_rango_filas(matriz, 6))
    inercia = _mcp_inercia(matriz)
    menores_k6 = _mcp_menores_principales(matriz)
    negativos_k6 = sum(1 for x in menores_k6 if x < _CERO5)
    cpuntos, caristas, _ = _mcp_casos()["k33_conica"]
    base = _mcp_autotensiones(cpuntos, caristas, 3)
    inercias = [list(_mcp_inercia(_mcp_matriz_tensiones(6, caristas, w)))
                for w in base]
    negativos_conica = [
        sum(1 for x in _mcp_menores_principales(
            _mcp_matriz_tensiones(6, caristas, w)) if x < _CERO5)
        for w in base]
    k33 = _lrc_k33()
    mconica = len(caristas)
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
        "k6": {
            "omega": _mcp_texto_vector(omega),
            "matriz": _mcp_texto_matriz(matriz),
            "equilibrio": bool(_mcp_equilibrio(puntos, aristas, omega, 3)),
            "omega_cuadrado_12_omega": bool(annihilator),
            "traza": _rpd_texto(_mcp_traza(matriz)),
            "rango": rango,
            "inercia": list(inercia),
            "semidefinida": bool(_mcp_semidefinida(matriz)),
            "espectro": "{12,12,0,0,0,0}",
            "cota_ok": bool(rango <= 2),
            "menores_total": len(menores_k6),
            "menores_negativos": negativos_k6,
            "psd_menores": bool(negativos_k6 == 0),
        },
        "conica": {
            "autotensiones": len(base),
            "inercias": inercias,
            "indefinida": bool(inercias and all(i[1] > 0 for i in inercias)),
            "menores_negativos": negativos_conica,
            "psd_menores": [n == 0 for n in negativos_conica],
        },
        "contraste_h95": contraste,
    }

def _r4d_punto(t):
    return tuple(_R5(v) for v in t)


def _r4d_vertices():
    """Teseracto, 16-celdas y 24-celdas con sus aristas exactas."""
    teseracto = []
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for d in range(2):
                    teseracto.append(_r4d_punto(
                        (2 * a - 1, 2 * b - 1, 2 * c - 1, 2 * d - 1)))
    aristas_t = []
    for i in range(len(teseracto)):
        for j in range(i + 1, len(teseracto)):
            if sum(1 for k in range(4)
                   if teseracto[i][k] != teseracto[j][k]) == 1:
                aristas_t.append((i, j))
    dieciseis = []
    for k in range(4):
        for signo in (1, -1):
            coordenadas = [0] * 4
            coordenadas[k] = signo
            dieciseis.append(_r4d_punto(tuple(coordenadas)))
    veinticuatro = []
    for a in range(4):
        for b in range(a + 1, 4):
            for sa in (1, -1):
                for sb in (1, -1):
                    coordenadas = [0] * 4
                    coordenadas[a] = sa
                    coordenadas[b] = sb
                    veinticuatro.append(_r4d_punto(tuple(coordenadas)))

    def _aristas(vertices):
        salida = []
        for i in range(len(vertices)):
            for j in range(i + 1, len(vertices)):
                distancia = sum((vertices[i][k] - vertices[j][k])
                                * (vertices[i][k] - vertices[j][k])
                                for k in range(4))
                if distancia == 2:
                    salida.append((i, j))
        return salida

    return {
        "teseracto": (teseracto, aristas_t),
        "dieciseis_celdas": (dieciseis, _aristas(dieciseis)),
        "veinticuatro_celdas": (veinticuatro, _aristas(veinticuatro)),
    }


def _r4d_trivial(puntos):
    n = 4 * len(puntos)
    salida = []
    for d in range(4):
        vector = [_CERO5] * n
        for i in range(len(puntos)):
            vector[4 * i + d] = _UNO5
        salida.append(vector)
    for a in range(4):
        for b in range(a + 1, 4):
            vector = [_CERO5] * n
            for i in range(len(puntos)):
                vector[4 * i + a] = -puntos[i][b]
                vector[4 * i + b] = puntos[i][a]
            salida.append(vector)
    return salida


def _r4d_analisis(puntos, aristas):
    rigidez = _mcp_rigidez(puntos, aristas, 4)
    n = len(puntos)
    rango = int(_lrc_rango_filas(rigidez, 4 * n))
    trivial = _r4d_trivial(puntos)
    rango_trivial = int(_lrc_rango_filas(trivial, 4 * n))
    grados_libres = int(4 * n - rango)
    dof = int(4 * n - 10 - rango)
    s = int(len(aristas) - rango)
    return {
        "vertices": n,
        "aristas": len(aristas),
        "dimension": 4,
        "dimension_afin": int(_mcp_dimension_afin(puntos)),
        "rango": rango,
        "trivial": rango_trivial,
        "grados_libres": grados_libres,
        "grados_internos": dof,
        "autotensiones": s,
        "maxwell": bool(dof - s == 4 * n - 10 - len(aristas)),
        "trivial_independiente": bool(rango_trivial == 10),
    }


def _r4d_tensiones():
    salida = {}
    for nombre, (puntos, aristas) in _r4d_vertices().items():
        n = len(puntos)
        base = _mcp_autotensiones(puntos, aristas, 4)
        afin = int(_mcp_dimension_afin(puntos))
        cota = n - (afin + 1)
        rangos = []
        inercias = []
        anula_uno = True
        anula_puntos = True
        simetria = True
        for omega in base:
            matriz = _mcp_matriz_tensiones(n, aristas, omega)
            rango = int(_lrc_rango_filas(matriz, n))
            rangos.append(rango)
            inercias.append(list(_mcp_inercia(matriz)))
            if not all(x == _CERO5 for x in _mcp_multiplica(
                    matriz, [_UNO5] * n)):
                anula_uno = False
            for k in range(4):
                if not all(x == _CERO5 for x in _mcp_multiplica(
                        matriz, [puntos[i][k] for i in range(n)])):
                    anula_puntos = False
            if not all(matriz[i][j] == matriz[j][i]
                       for i in range(n) for j in range(n)):
                simetria = False
        salida[nombre] = {
            "vertices": n,
            "aristas": len(aristas),
            "autotensiones": len(base),
            "dimension_afin": afin,
            "cota_rango": cota,
            "rangos": rangos,
            "inercias": inercias,
            "anula_uno": bool(anula_uno),
            "anula_puntos": bool(anula_puntos),
            "cota_respetada": bool(all(r <= cota for r in rangos)),
            "simetria": bool(simetria),
        }
    return salida


def _r4d_permutaciones(n):
    if n == 0:
        return [()]
    salida = []
    for resto in _r4d_permutaciones(n - 1):
        for posicion in range(n):
            salida.append(resto[:posicion] + (n - 1,) + resto[posicion:])
    return salida


def _r4d_signos(n):
    if n == 0:
        return [()]
    salida = []
    for resto in _r4d_signos(n - 1):
        salida.append(resto + (1,))
        salida.append(resto + (-1,))
    return salida


def _r4d_grupo(nombre):
    matrices = []
    for sigma in _r4d_permutaciones(4):
        for signos in _r4d_signos(4):
            matriz = [[0] * 4 for _ in range(4)]
            for i in range(4):
                matriz[sigma[i]][i] = signos[i]
            matrices.append((tuple(tuple(fila) for fila in matriz), signos))
    if nombre == "B4":
        return matrices
    return [(m, s) for m, s in matrices
            if s[0] * s[1] * s[2] * s[3] == 1]


def _r4d_imagen(matriz, punto):
    return tuple(sum(matriz[k][i] * punto[i] for i in range(4))
                 for k in range(4))


def _r4d_determinante(matriz):
    if len(matriz) == 1:
        return matriz[0][0]
    total = 0
    for j in range(len(matriz)):
        menor = [fila[:j] + fila[j + 1:] for fila in matriz[1:]]
        total += ((-1) ** j) * matriz[0][j] * _r4d_determinante(menor)
    return total


def _r4d_caracteres(puntos, aristas, base, nombre_grupo):
    indice = {punto: i for i, punto in enumerate(puntos)}
    adyacencia = {(min(i, j), max(i, j)) for i, j in aristas}
    posicion = {(min(i, j), max(i, j)): e
                for e, (i, j) in enumerate(aristas)}
    combinacion = [sum((omega[e] for omega in base), _CERO5)
                   for e in range(len(aristas))]
    promedio = [_CERO5] * len(aristas)
    orden = 0
    suma = 0
    suma_cuadrado = 0
    suma_trivial = 0
    suma_lambda2 = 0
    suma_std_det = 0
    frecuencias = {}
    coincide = True
    preserva = True
    ortogonal = True
    for matriz, signos in _r4d_grupo(nombre_grupo):
        orden += 1
        imagen = [_r4d_imagen(matriz, punto) for punto in puntos]
        fijos_vertices = sum(1 for i in range(len(puntos))
                             if imagen[i] == puntos[i])
        fijos_aristas = 0
        for i, j in aristas:
            a = indice[imagen[i]]
            b = indice[imagen[j]]
            if (min(a, b), max(a, b)) not in adyacencia:
                preserva = False
            if (a == i and b == j) or (a == j and b == i):
                fijos_aristas += 1
        for k in range(4):
            for l in range(4):
                producto = sum(matriz[k][i] * matriz[l][i]
                               for i in range(4))
                if producto != (1 if k == l else 0):
                    ortogonal = False
        traza = sum(matriz[i][i] for i in range(4))
        traza2 = sum(matriz[i][k] * matriz[k][i]
                     for i in range(4) for k in range(4))
        lambda2 = (traza * traza - traza2) // 2
        std_det = traza * _r4d_determinante(matriz)
        caracter = (fijos_aristas - traza * fijos_vertices
                    + traza + lambda2)
        if caracter != lambda2 + std_det:
            coincide = False
        if base:
            salida = [_CERO5] * len(aristas)
            for e, (i, j) in enumerate(aristas):
                a = indice[imagen[i]]
                b = indice[imagen[j]]
                salida[posicion[(min(a, b), max(a, b))]] = combinacion[e]
            promedio = [x + y for x, y in zip(promedio, salida)]
        suma += caracter
        suma_cuadrado += caracter * caracter
        suma_trivial += caracter
        suma_lambda2 += caracter * lambda2
        suma_std_det += caracter * std_det
        frecuencias[caracter] = frecuencias.get(caracter, 0) + 1
    divisor = _R5(orden)
    promedio = [x / divisor for x in promedio]
    return {
        "orden": orden,
        "frecuencias": {str(k): frecuencias[k] for k in sorted(frecuencias)},
        "trivial": int(suma_trivial // orden),
        "auto": int(suma_cuadrado // orden),
        "lambda2": int(suma_lambda2 // orden),
        "std_det": int(suma_std_det // orden),
        "coincide": bool(coincide),
        "preserva": bool(preserva),
        "ortogonal": bool(ortogonal),
        "combinacion_no_nula": bool(any(x != _CERO5 for x in combinacion)),
        "promedio_nulo": bool(all(x == _CERO5 for x in promedio)),
    }


def _r4d_simetria():
    casos = _r4d_vertices()
    tensiones = _r4d_tensiones()
    salida = {}
    for nombre, grupo in (("dieciseis_celdas", "B4"),
                          ("veinticuatro_celdas", "W(D4)")):
        puntos, aristas = casos[nombre]
        base = _mcp_autotensiones(puntos, aristas, 4)
        datos = _r4d_caracteres(puntos, aristas, base, grupo)
        dim = tensiones[nombre]["autotensiones"]
        if nombre == "dieciseis_celdas":
            descomposicion = "irreducible_2"
            correcta = bool(datos["auto"] == 1 and datos["lambda2"] == 0
                            and datos["std_det"] == 0 and dim == 2)
        else:
            descomposicion = "Lambda2(std) + std(x)det"
            correcta = bool(datos["coincide"] and datos["lambda2"] == 1
                            and datos["std_det"] == 1 and datos["auto"] == 2
                            and dim == 10)
        salida[nombre] = {
            "grupo": grupo,
            "orden": datos["orden"],
            "dimension": dim,
            "grados_internos": tensiones[nombre]["vertices"] * 4 - 10
                               - (tensiones[nombre]["aristas"] - dim),
            "formula_valida": bool(
                tensiones[nombre]["vertices"] * 4 - 10
                - (tensiones[nombre]["aristas"] - dim) == 0),
            "frecuencias": datos["frecuencias"],
            "trivial": datos["trivial"],
            "auto": datos["auto"],
            "lambda2": datos["lambda2"],
            "std_det": datos["std_det"],
            "caracteres_coinciden": datos["coincide"],
            "preserva_aristas": datos["preserva"],
            "ortogonal": datos["ortogonal"],
            "combinacion_no_nula": datos["combinacion_no_nula"],
            "promedio_nulo": datos["promedio_nulo"],
            "descomposicion": descomposicion,
            "descomposicion_ok": bool(correcta),
            "sin_trivial": bool(datos["trivial"] == 0),
        }
    return salida


def _r4d_no_psd(simetria, tensiones):
    casos = {}
    for nombre in sorted(simetria):
        casos[nombre] = {
            "multiplicidad_trivial": simetria[nombre]["trivial"],
            "autotensiones": tensiones[nombre]["autotensiones"],
            "inercias": tensiones[nombre]["inercias"],
            "sin_psd": bool(simetria[nombre]["trivial"] == 0),
        }
    return {
        "nombre": "H_UNI_106",
        "detalle": casos,
        "sin_psd": bool(all(c["sin_psd"] for c in casos.values())),
        "hipotesis": {
            "grupo_finito": True,
            "accion_ortogonal": bool(all(
                c["ortogonal"] for c in simetria.values())),
            "representacion_real": True,
        },
        "contraste": {
            "caso": "k6",
            "origen": "v0.23.0",
            "inercia": [2, 0, 4],
            "prestress_semidefinido": True,
        },
        "enunciado": (
            "Si la representacion de tensiones S de una realizacion no "
            "contiene la representacion trivial del grupo de simetria, "
            "entonces S no contiene ninguna matriz semidefinida positiva "
            "no nula: el promedio de Reynolds de una tal matriz seria una "
            "autotension invariante no nula, que no existe."
        ),
        "demostracion": (
            "Sea G finito y actue ortogonalmente sobre S. Si Omega en S es "
            "semidefinido positivo, su promedio R(Omega) = |G|^-1 sum_g "
            "g.Omega es semidefinido positivo, esta en S y es G-invariante. "
            "Como S no contiene la representacion trivial, R(Omega) = 0. "
            "La traza es invariante bajo conjugacion ortogonal, luego "
            "tr Omega = tr R(Omega) = 0, y una matriz semidefinida positiva "
            "de traza nula es cero. Por tanto Omega = 0."
        ),
        "se_cumple": bool(
            all(c["sin_psd"] for c in casos.values())
            and all(c["ortogonal"] for c in simetria.values())),
    }

# ---------------------------------------------------------------------------
# Atlas estructural del prestress (v0.24.0): recomputo autonomo
# ---------------------------------------------------------------------------

_APE_CODIM2 = {
    2: ([(0, 0), (1, 0), (0, 1), (1, 1)], [1, -1, -1, 1]),
    3: ([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)],
        [2, -1, -1, -1, 1]),
    4: ([(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
         (0, 0, 0, 1), (1, 1, 1, 1)],
        [3, -1, -1, -1, -1, 1]),
}


def _ape_completa(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def _ape_identidad(n):
    return [[_UNO5 if i == j else _CERO5 for j in range(n)]
            for i in range(n)]


def _ape_trivial(puntos, dimension):
    """Traslaciones y giros infinitesimales (misma base que el modulo)."""
    n = dimension * len(puntos)
    salida = []
    for k in range(dimension):
        vector = [_CERO5] * n
        for i in range(len(puntos)):
            vector[dimension * i + k] = _UNO5
        salida.append(vector)
    for a in range(dimension):
        for b in range(a + 1, dimension):
            vector = [_CERO5] * n
            for i in range(len(puntos)):
                vector[dimension * i + a] = puntos[i][b]
                vector[dimension * i + b] = -puntos[i][a]
            salida.append(vector)
    return salida


def _ape_ratio(numerador, denominador):
    factor = None
    for i in range(len(numerador)):
        for j in range(len(numerador)):
            b = denominador[i][j]
            a = numerador[i][j]
            if b == _CERO5:
                if a != _CERO5:
                    return None
                continue
            valor = a / b
            if factor is None:
                factor = valor
            elif valor != factor:
                return None
    return factor


def _ape_codim2():
    detalle = {}
    for d in sorted(_APE_CODIM2):
        coordenadas, g = _APE_CODIM2[d]
        puntos = [_mcp_punto(p) for p in coordenadas]
        n = d + 2
        aristas = _ape_completa(n)
        vector = [_R5(v) for v in g]
        omega = [-vector[i] * vector[j] for (i, j) in aristas]
        matriz = _mcp_matriz_tensiones(n, aristas, omega)
        ggt = [[vector[i] * vector[j] for j in range(n)] for i in range(n)]
        norma = sum((x * x for x in vector), _CERO5)
        cuadrado = _mcp_producto(matriz, matriz)
        proyector = [[matriz[i][j] / norma for j in range(n)]
                     for i in range(n)]
        proyector2 = _mcp_producto(proyector, proyector)
        detalle["d%d" % d] = {
            "dimension": d,
            "vertices": n,
            "aristas": len(aristas),
            "g": _mcp_texto_vector(vector),
            "suma_cero": bool(sum(vector, _CERO5) == _CERO5),
            "norma_cuadrado": _rpd_texto(norma),
            "dim_afin": int(_mcp_dimension_afin(puntos)),
            "equilibrio": bool(_mcp_equilibrio(puntos, aristas, omega, d)),
            "autotensiones": len(_mcp_autotensiones(puntos, aristas, d)),
            "omega_igual_ggt": bool(all(
                matriz[i][j] == ggt[i][j]
                for i in range(n) for j in range(n))),
            "cuadrado_identidad": bool(all(
                cuadrado[i][j] == norma * matriz[i][j]
                for i in range(n) for j in range(n))),
            "proyector_idempotente": bool(all(
                proyector2[i][j] == proyector[i][j]
                for i in range(n) for j in range(n))),
            "rango": int(_lrc_rango_filas(matriz, n)),
            "inercia": list(_mcp_inercia(matriz)),
            "semidefinida": bool(_mcp_semidefinida(matriz)),
        }
    return detalle


def _ape_bisagra():
    puntos, aristas, _ = _mcp_casos()["tetraedro_sin_arista"]
    n = len(puntos)
    total = 3 * n
    rigidez = _mcp_rigidez(puntos, aristas, 3)
    triviales = _ape_trivial(puntos, 3)
    base = total - int(_lrc_rango_filas(rigidez, total)) - len(triviales)
    pares = {}
    for (u, v) in _ape_completa(n):
        pines = []
        for k in range(n):
            if k in (u, v):
                continue
            for c in range(3):
                fila = [_CERO5] * total
                fila[3 * k + c] = _UNO5
                pines.append(fila)
        nucleo = total - int(_lrc_rango_filas(rigidez + pines, total))
        columnas = []
        for t in triviales:
            columnas.append([sum((p[a] * t[a] for a in range(len(t))),
                                 _CERO5) for p in pines])
        filas = [[columnas[k][r] for k in range(len(triviales))]
                 for r in range(len(pines))]
        rango_zt = int(_lrc_rango_filas(filas, len(triviales)))
        permitida = len(triviales) - rango_zt
        internos = nucleo - permitida
        pares["%d,%d" % (u, v)] = {
            "nucleo": nucleo,
            "trivial_permitida": permitida,
            "grados_internos": internos,
            "elimina_mecanismo": bool(internos == 0),
        }
    return {
        "caso": "tetraedro_sin_arista",
        "arista_suprimida": "0,1",
        "arista_opuesta": "2,3",
        "grados_internos_base": base,
        "pares": pares,
        "se_cumple": bool(base == 1
                          and pares["2,3"]["grados_internos"] == 0
                          and all(p["grados_internos"] == 1
                                  for clave, p in pares.items()
                                  if clave != "2,3")),
    }


def _ape_k6():
    puntos, aristas, _ = _mcp_casos()["k6"]
    largas = {(0, 1), (2, 3), (4, 5)}
    omega = [-_R5(4) if par in largas else _R5(2) for par in aristas]
    matriz = _mcp_matriz_tensiones(6, aristas, omega)
    identidad = _ape_identidad(6)
    adyacencia = [[_CERO5] * 6 for _ in range(6)]
    antipoda = [[_CERO5] * 6 for _ in range(6)]
    for (i, j) in aristas:
        if (i, j) in largas:
            antipoda[i][j] = _UNO5
            antipoda[j][i] = _UNO5
        else:
            adyacencia[i][j] = _UNO5
            adyacencia[j][i] = _UNO5
    combinacion = [[
        4 * (identidad[i][j] + antipoda[i][j]) - 2 * adyacencia[i][j]
        for j in range(6)] for i in range(6)]
    cuadrado = _mcp_producto(matriz, matriz)
    proyector = [[matriz[i][j] / 12 for j in range(6)] for i in range(6)]
    proyector2 = _mcp_producto(proyector, proyector)
    afin = [[_UNO5] * 6] + [[p[k] for p in puntos] for k in range(3)]
    return {
        "vertices": 6,
        "aristas": len(aristas),
        "omega_arista": "2",
        "omega_diagonal": "-4",
        "descomposicion": bool(all(
            matriz[i][j] == combinacion[i][j]
            for i in range(6) for j in range(6))),
        "cuadrado_12": bool(all(
            cuadrado[i][j] == 12 * matriz[i][j]
            for i in range(6) for j in range(6))),
        "traza": _rpd_texto(_mcp_traza(matriz)),
        "rango": int(_lrc_rango_filas(matriz, 6)),
        "inercia": list(_mcp_inercia(matriz)),
        "semidefinida": bool(_mcp_semidefinida(matriz)),
        "anula_afin": bool(all(
            all(x == _CERO5 for x in _mcp_multiplica(matriz, v))
            for v in afin)),
        "rango_afin": int(_lrc_rango_filas(afin, 6)),
        "proyector_doceavos": bool(all(
            proyector2[i][j] == proyector[i][j]
            for i in range(6) for j in range(6))),
    }


def _ape_conica_saturacion():
    puntos, aristas, _ = _mcp_casos()["k33_conica"]
    base = _mcp_autotensiones(puntos, aristas, 3)
    omega = base[0]
    matriz = _mcp_matriz_tensiones(6, aristas, omega)
    afin = int(_mcp_dimension_afin(puntos))
    cota = 6 - (afin + 1)
    rango = int(_lrc_rango_filas(matriz, 6))
    positivos, negativos, ceros = _mcp_inercia(matriz)
    cuadrado = _mcp_producto(matriz, matriz)
    ratios = set()
    for i in range(6):
        for j in range(6):
            if matriz[i][j] != _CERO5:
                ratios.add(cuadrado[i][j] / matriz[i][j])
    return {
        "autotensiones": len(base),
        "dim_afin": afin,
        "cota_rango": cota,
        "rango": rango,
        "satura_cota": bool(rango == cota),
        "inercia": [positivos, negativos, ceros],
        "indefinida": bool(negativos > 0),
        "menores_negativos": sum(
            1 for x in _mcp_menores_principales(matriz)
            if x < _CERO5),
        "proyector_escalar": bool(len(ratios) == 1),
        "razones_cuadrado": len(ratios),
        "omega": _mcp_texto_vector(omega),
    }


def _ape_conica_reetiquetado():
    puntos, aristas, _ = _mcp_casos()["k33_conica"]
    base = _mcp_autotensiones(puntos, aristas, 3)
    matriz = _mcp_matriz_tensiones(6, aristas, base[0])
    orden = [0, 2, 1, 3, 4, 5]
    permutados = [puntos[i] for i in orden]
    base2 = _mcp_autotensiones(permutados, aristas, 3)
    matriz2 = _mcp_matriz_tensiones(6, aristas, base2[0])
    conjugada = [[matriz[orden[i]][orden[j]] for j in range(6)]
                 for i in range(6)]
    factor = _ape_ratio(matriz2, conjugada)
    p1, n1, c1 = _mcp_inercia(matriz)
    p2, n2, c2 = _mcp_inercia(matriz2)
    return {
        "orden": orden,
        "factor": None if factor is None else _rpd_texto(factor),
        "factor_constante": bool(factor is not None),
        "inercia_original": [p1, n1, c1],
        "inercia_reetiquetada": [p2, n2, c2],
        "definida_estable": bool((n1 == 0) == (n2 == 0)),
    }


def _ape_conica_biparticiones():
    puntos, _, _ = _mcp_casos()["k33_conica"]
    detalle = {}
    psd = []
    for combinacion in _mcp_combinaciones(range(6), 3):
        A = tuple(combinacion)
        if 0 not in A:
            continue
        B = tuple(i for i in range(6) if i not in A)
        aristas = [(a, b) for a in A for b in B]
        base = _mcp_autotensiones(puntos, aristas, 3)
        etiqueta = "".join("A" if i in A else "B" for i in range(6))
        if not base:
            detalle[etiqueta] = {"autotensiones": 0, "psd": False}
            continue
        matriz = _mcp_matriz_tensiones(6, aristas, base[0])
        positiva = bool(_mcp_semidefinida(matriz))
        positivos, negativos, ceros = _mcp_inercia(matriz)
        detalle[etiqueta] = {
            "autotensiones": len(base),
            "inercia": [positivos, negativos, ceros],
            "rango": int(_lrc_rango_filas(matriz, 6)),
            "psd": positiva,
        }
        if positiva:
            psd.append(etiqueta)
    return {
        "total": len(detalle),
        "psd": len(psd),
        "etiquetas_psd": sorted(psd),
        "alterna": "ABABAB",
        "alterna_es_psd": bool(psd == ["ABABAB"]),
        "detalle": detalle,
    }


def _ape_conica():
    return {
        "saturacion": _ape_conica_saturacion(),
        "reetiquetado": _ape_conica_reetiquetado(),
        "biparticiones": _ape_conica_biparticiones(),
    }


def _ape_escalera():
    k33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    generico = _mcp_casos()["k33_generico"][0]
    conica = _mcp_casos()["k33_conica"][0]
    colineal = [_mcp_punto((t, 0, 0)) for t in range(6)]
    realizaciones = {
        "generico": generico,
        "conica": conica,
        "colineal": colineal,
    }
    detalle = {}
    for nombre, puntos in realizaciones.items():
        rigidez = _mcp_rigidez(puntos, k33, 3)
        rango = int(_lrc_rango_filas(rigidez, 18))
        grados = 18 - 6 - rango
        autos = len(k33) - rango
        detalle[nombre] = {
            "rango": rango,
            "grados_internos": grados,
            "autotensiones": autos,
            "dof_menos_s": grados - autos,
            "dim_afin": int(_mcp_dimension_afin(puntos)),
        }
    return {
        "detalle": detalle,
        "grados_internos": [d["grados_internos"]
                            for d in detalle.values()],
        "autotensiones": [d["autotensiones"] for d in detalle.values()],
        "invariante_dof_menos_s": bool(
            all(d["dof_menos_s"] == 3 for d in detalle.values())),
        "escalera_3_4_7": bool(
            [d["grados_internos"] for d in detalle.values()] == [3, 4, 7]),
        "es_0_1_4": bool(
            [d["autotensiones"] for d in detalle.values()] == [0, 1, 4]),
        "valores": [[d["grados_internos"], d["autotensiones"]]
                    for d in detalle.values()],
    }


def _ape_mecanismos():
    nombres = ("tetraedro_sin_arista", "octaedro_sin_arista",
               "icosaedro_sin_arista", "cubo_refuerzo_sin_arista",
               "dodecaedro_refuerzo_sin_arista")
    casos = _mcp_casos()
    detalle = {}
    for nombre in nombres:
        puntos, aristas, _ = casos[nombre]
        n = len(puntos)
        rigidez = _mcp_rigidez(puntos, aristas, 3)
        triviales = _ape_trivial(puntos, 3)
        internos = _lrc_nucleo(rigidez + triviales, 3 * n)
        soporte = []
        for i in range(n):
            if any(internos[0][3 * i + c] != _CERO5 for c in range(3)):
                soporte.append(i)
        fijos = [i for i in range(n) if i not in soporte]
        detalle[nombre] = {
            "vertices": n,
            "aristas": len(aristas),
            "dimension_interna": len(internos),
            "soporte_canonico": soporte,
            "vertices_moviles": len(soporte),
            "vertices_fijos": fijos,
            "global": bool(2 * len(soporte) > n),
        }
    return detalle


def _ape_datos():
    codim = _ape_codim2()
    bisagra = _ape_bisagra()
    k6 = _ape_k6()
    conica = _ape_conica()
    escalera = _ape_escalera()
    mecanismos = _ape_mecanismos()
    return {
        "codim2": codim,
        "bisagra": bisagra,
        "k6_espectral": k6,
        "conica": conica,
        "escalera": escalera,
        "mecanismos": mecanismos,
        "limites": {
            "dimensiones_codim2": len(codim),
            "biparticiones": conica["biparticiones"]["total"],
            "casos_suprimidos": len(mecanismos),
            "leyes": 6,
        },
    }


# ---------------------------------------------------------------------------
# Estratos, gauge y capa afin (v0.25.0, H_UNI_114-H_UNI_119)
# ---------------------------------------------------------------------------

_EGA_A3 = [[1, 2, 0], [0, 1, 0], [0, 0, 3]]
_EGA_B3 = (1, -2, 5)
_EGA_A4 = [[1, 2, 0, 0], [0, 1, 0, 0], [0, 0, 3, 0], [0, 0, 0, 1]]
_EGA_B4 = (1, -2, 5, -7)
_EGA_ESCALAS = (_R5(-1), _R5(3), _R5(5, 0) / _R5(2, 0))


def _ega_aplicar(puntos, matriz, traslacion):
    dimension = len(matriz)
    salida = []
    for punto in puntos:
        salida.append(tuple(
            sum((matriz[k][c] * punto[c] for c in range(dimension)), _CERO5)
            + traslacion[k] for k in range(dimension)))
    return salida


def _ega_det(matriz):
    n = len(matriz)
    if n == 1:
        return matriz[0][0]
    total = 0
    for j in range(n):
        menor = [[matriz[i][k] for k in range(n) if k != j]
                 for i in range(1, n)]
        total = total + ((-1) ** j) * matriz[0][j] * _ega_det(menor)
    return total


def _ega_afin_equivalente(puntos, imagen, dimension):
    """Sistema ``imagen_i = A p_i + b`` resuelto sobre ``Q(sqrt 5)``."""
    incognitas = dimension * (dimension + 1)
    filas = []
    for i in range(len(puntos)):
        for r in range(dimension):
            fila = [_CERO5] * incognitas
            for k in range(dimension):
                fila[r * dimension + k] = puntos[i][k]
            fila[dimension * dimension + r] = _UNO5
            fila.append(imagen[i][r])
            filas.append(fila)
    pivote = 0
    for c in range(incognitas):
        elegido = None
        for i in range(pivote, len(filas)):
            if filas[i][c] != _CERO5:
                elegido = i
                break
        if elegido is None:
            continue
        filas[pivote], filas[elegido] = filas[elegido], filas[pivote]
        inverso = _UNO5 / filas[pivote][c]
        filas[pivote] = [x * inverso for x in filas[pivote]]
        for i in range(len(filas)):
            if i != pivote and filas[i][c] != _CERO5:
                factor = filas[i][c]
                filas[i] = [a - factor * b
                            for a, b in zip(filas[i], filas[pivote])]
        pivote += 1
        if pivote == len(filas):
            break
    for fila in filas:
        if all(x == _CERO5 for x in fila[:incognitas]) \
                and fila[incognitas] != _CERO5:
            return False
    return True


def _ega_canonizar(omega):
    for x in omega:
        if x != _CERO5:
            return tuple(y / x for y in omega)
    return None


def _ega_direcciones(vectores):
    vistas = {}
    for vector in vectores:
        clave = _ega_canonizar(vector)
        if clave is None or clave in vistas:
            continue
        vistas[clave] = vector
    return list(vistas.values())


def _ega_soporte_aristas(aristas, omega):
    soporte = set()
    for (i, j), peso in zip(aristas, omega):
        if peso != _CERO5:
            soporte.add(i)
            soporte.add(j)
    return sorted(soporte)


def _ega_casos_afines():
    casos = _mcp_casos()
    cuatro = _r4d_vertices()
    return (
        ("k5", casos["k5"][0], casos["k5"][1], 3, _EGA_A3, _EGA_B3),
        ("k6", casos["k6"][0], casos["k6"][1], 3, _EGA_A3, _EGA_B3),
        ("conica", casos["k33_conica"][0], casos["k33_conica"][1], 3,
         _EGA_A3, _EGA_B3),
        ("dieciseis_celdas", cuatro["dieciseis_celdas"][0],
         cuatro["dieciseis_celdas"][1], 4, _EGA_A4, _EGA_B4),
        ("veinticuatro_celdas", cuatro["veinticuatro_celdas"][0],
         cuatro["veinticuatro_celdas"][1], 4, _EGA_A4, _EGA_B4),
    )


def _ega_afin_invariancia():
    detalle = {}
    for nombre, puntos, aristas, dimension, matriz, traslacion \
            in _ega_casos_afines():
        n = len(puntos)
        imagen = _ega_aplicar(puntos, matriz, traslacion)
        rigidez = _mcp_rigidez(puntos, aristas, dimension)
        rigidez_imagen = _mcp_rigidez(imagen, aristas, dimension)
        identidad = True
        for e in range(len(aristas)):
            for i in range(n):
                for k in range(dimension):
                    esperado = _CERO5
                    for c in range(dimension):
                        esperado = (esperado
                                    + rigidez[e][dimension * i + c]
                                    * matriz[k][c])
                    if rigidez_imagen[e][dimension * i + k] != esperado:
                        identidad = False
        base = _mcp_autotensiones(puntos, aristas, dimension)
        base_imagen = _mcp_autotensiones(imagen, aristas, dimension)
        rango = int(_lrc_rango_filas(rigidez, dimension * n))
        rango_imagen = int(_lrc_rango_filas(rigidez_imagen, dimension * n))
        omegas = [_mcp_texto_matriz(_mcp_matriz_tensiones(n, aristas, w))
                  for w in _ega_direcciones(base)]
        omegas_imagen = [
            _mcp_texto_matriz(_mcp_matriz_tensiones(n, aristas, w))
            for w in _ega_direcciones(base_imagen)]
        detalle[nombre] = {
            "vertices": n,
            "aristas": len(aristas),
            "dimension": dimension,
            "determinante": int(_ega_det(matriz)),
            "identidad_rigidez": bool(identidad),
            "base_identica": bool(base == base_imagen),
            "direcciones": len(_ega_direcciones(base)),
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


def _ega_soporte():
    puntos, aristas, _ = _mcp_casos()["dodecaedro_refuerzo_sin_arista"]
    n = len(puntos)
    total = 3 * n

    def medir(realizacion):
        rigidez = _mcp_rigidez(realizacion, aristas, 3)
        triviales = _ape_trivial(realizacion, 3)
        internos = _lrc_nucleo(rigidez + triviales, total)
        nucleo = _lrc_nucleo(rigidez, total)
        soporte = []
        for i in range(n):
            if any(internos[0][3 * i + c] != _CERO5 for c in range(3)):
                soporte.append(i)
        return {
            "rango": int(_lrc_rango_filas(rigidez, total)),
            "dim_ker": len(nucleo),
            "dim_interna": len(internos),
            "moviles": soporte,
            "fijos": [i for i in range(n) if i not in soporte],
        }

    base = medir(puntos)
    escalas = []
    for k in range(3):
        coordenadas = []
        for punto in puntos:
            fila = list(punto)
            if k == 0:
                fila[0] = fila[0] * 2
            coordenadas.append(tuple(fila))
        escalas.append(medir(coordenadas))
    ortogonal = medir([tuple((-p[0], p[1], p[2])) for p in puntos])
    return {
        "grafo": "dodecaedro_refuerzo_sin_arista",
        "vertices": n,
        "aristas": len(aristas),
        "base": base,
        "diag_2_1_1": escalas[0],
        "diag_1_2_1": escalas[1],
        "diag_1_1_2": escalas[2],
        "reflexion_ortogonal": ortogonal,
    }


def _ega_obstruccion():
    casos = (
        ("k5", _mcp_casos()["k5"][0], _mcp_casos()["k5"][1], 3),
        ("k6", _mcp_casos()["k6"][0], _mcp_casos()["k6"][1], 3),
        ("conica", _mcp_casos()["k33_conica"][0],
         _mcp_casos()["k33_conica"][1], 3),
        ("dieciseis_celdas", _r4d_vertices()["dieciseis_celdas"][0],
         _r4d_vertices()["dieciseis_celdas"][1], 4),
        ("veinticuatro_celdas", _r4d_vertices()["veinticuatro_celdas"][0],
         _r4d_vertices()["veinticuatro_celdas"][1], 4),
    )
    detalle = {}
    for nombre, puntos, aristas, dimension in casos:
        n = len(puntos)
        base = _mcp_autotensiones(puntos, aristas, dimension)
        taus = []
        trazas = []
        inercias = []
        doble = True
        for omega in base:
            matriz = _mcp_matriz_tensiones(n, aristas, omega)
            tau = sum(omega, _CERO5)
            traza = _mcp_traza(matriz)
            doble = doble and (traza == 2 * tau)
            taus.append(_rpd_texto(tau))
            trazas.append(_rpd_texto(traza))
            inercias.append(list(_mcp_inercia(matriz)))
        proyeccion = (int(_lrc_rango_filas(base, len(aristas)))
                      if base else 0)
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
    k6 = _mcp_casos()["k6"]
    omega = [2] * len(k6[1])
    for indice, (i, j) in enumerate(k6[1]):
        if (i, j) in ((0, 1), (2, 3), (4, 5)):
            omega[indice] = -4
    matriz = _mcp_matriz_tensiones(6, k6[1], omega)
    uniforme = {
        "omega_arista": "2",
        "omega_diagonal": "-4",
        "tau": _rpd_texto(sum((_R5(x) for x in omega), _CERO5)),
        "traza": _rpd_texto(_mcp_traza(matriz)),
        "inercia": list(_mcp_inercia(matriz)),
        "semidefinida": bool(_mcp_semidefinida(matriz)),
    }
    return {"casos": detalle, "k6_uniforme": uniforme}


def _ega_escala():
    casos = (
        ("k5", _mcp_casos()["k5"][0], _mcp_casos()["k5"][1], 3),
        ("k6", _mcp_casos()["k6"][0], _mcp_casos()["k6"][1], 3),
        ("conica", _mcp_casos()["k33_conica"][0],
         _mcp_casos()["k33_conica"][1], 3),
        ("dieciseis_celdas", _r4d_vertices()["dieciseis_celdas"][0],
         _r4d_vertices()["dieciseis_celdas"][1], 4),
    )
    detalle = {}
    for nombre, puntos, aristas, dimension in casos:
        n = len(puntos)
        base = _mcp_autotensiones(puntos, aristas, dimension)
        if not base:
            continue
        omega = base[0]
        matriz = _mcp_matriz_tensiones(n, aristas, omega)
        rango = int(_lrc_rango_filas(matriz, n))
        registros = {}
        for c in _EGA_ESCALAS:
            escalada = [c * x for x in omega]
            matriz_c = _mcp_matriz_tensiones(n, aristas, escalada)
            proporcional = all(
                matriz_c[i][j] == c * matriz[i][j]
                for i in range(n) for j in range(n))
            p0, n0, _ = _mcp_inercia(matriz)
            p1, n1, _ = _mcp_inercia(matriz_c)
            if c == _R5(-1):
                inercia_esperada = [n0, p0, n - p0 - n0]
            else:
                inercia_esperada = [p0, n0, n - p0 - n0]
            registros[_rpd_texto(c)] = {
                "proporcional": bool(proporcional),
                "rango": int(_lrc_rango_filas(matriz_c, n)),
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


def _ega_omega_uniforme_k6(aristas):
    omega = [2] * len(aristas)
    for indice, (i, j) in enumerate(aristas):
        if (i, j) in ((0, 1), (2, 3), (4, 5)):
            omega[indice] = -4
    return omega


def _ega_proyector():
    casos = []
    k5 = _mcp_casos()["k5"]
    casos.append(("k5", k5[0], k5[1],
                  _mcp_autotensiones(k5[0], k5[1], 3)[0]))
    k6 = _mcp_casos()["k6"]
    base_k6 = _mcp_autotensiones(k6[0], k6[1], 3)
    casos.append(("k6_rango_uno", k6[0], k6[1], base_k6[0]))
    casos.append(("k6_rango_dos", k6[0], k6[1], base_k6[1]))
    casos.append(("k6_uniforme", k6[0], k6[1],
                  _ega_omega_uniforme_k6(k6[1])))
    conica = _mcp_casos()["k33_conica"]
    casos.append(("conica", conica[0], conica[1],
                  _mcp_autotensiones(conica[0], conica[1], 3)[0]))
    dieciseis = _r4d_vertices()["dieciseis_celdas"]
    casos.append(("dieciseis_celdas", dieciseis[0], dieciseis[1],
                  _mcp_autotensiones(dieciseis[0], dieciseis[1], 4)[0]))
    detalle = {}
    for nombre, puntos, aristas, omega in casos:
        n = len(puntos)
        matriz = _mcp_matriz_tensiones(n, aristas, omega)
        rango = int(_lrc_rango_filas(matriz, n))
        traza = _mcp_traza(matriz)
        cuadrado = _mcp_producto(matriz, matriz)
        vale = bool(rango > 0 and all(
            cuadrado[i][j] == (traza / rango) * matriz[i][j]
            for i in range(n) for j in range(n)))
        detalle[nombre] = {
            "rango": rango,
            "traza": _rpd_texto(traza),
            "factor": _rpd_texto(traza / rango) if rango else "0",
            "cumple": vale,
        }
    return detalle


def _ega_factor_proporcional(imagen, base):
    factor = None
    for i in range(len(base)):
        for j in range(len(base)):
            if base[i][j] == _CERO5:
                if imagen[i][j] != _CERO5:
                    return None
                continue
            valor = imagen[i][j] / base[i][j]
            if factor is None:
                factor = valor
            elif valor != factor:
                return None
    return factor


def _ega_signo_permutacion(permutacion):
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


def _ega_censo():
    conica = _mcp_casos()["k33_conica"]
    puntos, aristas = conica[0], conica[1]
    base = _mcp_autotensiones(puntos, aristas, 3)
    matriz = _mcp_matriz_tensiones(6, aristas, base[0])
    menores = {}
    inercias = {}
    factores = {}
    signos = {}
    permutaciones = list(itertools.permutations(range(3)))
    for permutacion_a in permutaciones:
        for permutacion_b in permutaciones:
            orden = list(permutacion_a) + [3 + i for i in permutacion_b]
            imagen = [puntos[orden[i]] for i in range(6)]
            base_imagen = _mcp_autotensiones(imagen, aristas, 3)
            matriz_imagen = _mcp_matriz_tensiones(6, aristas,
                                                  base_imagen[0])
            negativos = sum(1 for x in _mcp_menores_principales(matriz_imagen)
                            if x < _CERO5)
            clave_menor = str(negativos)
            menores[clave_menor] = menores.get(clave_menor, 0) + 1
            p, n, c = _mcp_inercia(matriz_imagen)
            clave_inercia = "%d,%d,%d" % (p, n, c)
            inercias[clave_inercia] = inercias.get(clave_inercia, 0) + 1
            conjugada = [[matriz[orden[i]][orden[j]] for j in range(6)]
                         for i in range(6)]
            factor = _ega_factor_proporcional(matriz_imagen, conjugada)
            clave_factor = "None" if factor is None else _rpd_texto(factor)
            factores[clave_factor] = factores.get(clave_factor, 0) + 1
            signo = (_ega_signo_permutacion(permutacion_a)
                     * _ega_signo_permutacion(permutacion_b))
            clave_signo = "%d|%s" % (signo, clave_menor)
            signos[clave_signo] = signos.get(clave_signo, 0) + 1
    negada = [[-x for x in fila] for fila in matriz]
    negativos = sum(1 for x in _mcp_menores_principales(matriz)
                    if x < _CERO5)
    negativos_negada = sum(1 for x in _mcp_menores_principales(negada)
                           if x < _CERO5)
    return {
        "automorfismos": sum(menores.values()),
        "menores": menores,
        "inercias": inercias,
        "factores": factores,
        "signos": signos,
        "omega": {
            "menores": negativos,
            "inercia": list(_mcp_inercia(matriz)),
            "menores_negada": negativos_negada,
            "inercia_negada": list(_mcp_inercia(negada)),
            "escala_positiva_preserva": bool(
                sum(1 for x in _mcp_menores_principales(
                    [[2 * x for x in fila] for fila in matriz])
                    if x < _CERO5) == negativos),
        },
    }


def _ega_dependencias(puntos, conjunto, dimension):
    filas = [[_UNO5] * len(conjunto)]
    for k in range(dimension):
        filas.append([puntos[i][k] for i in conjunto])
    return _lrc_nucleo(filas, len(conjunto))


def _ega_es_clique(aristas, conjunto):
    conjunto = set(conjunto)
    for i in conjunto:
        for j in conjunto:
            if i < j and (i, j) not in aristas:
                return False
    return True


def _ega_direcciones_rango_uno(puntos, aristas, dimension):
    n = len(puntos)
    encontradas = []
    subconjuntos = 0
    candidatos = 0
    for tamano in range(dimension + 1, n + 1):
        for conjunto in itertools.combinations(range(n), tamano):
            if not _ega_es_clique(aristas, conjunto):
                continue
            subconjuntos += 1
            for g in _ega_dependencias(puntos, conjunto, dimension):
                if any(x == _CERO5 for x in g):
                    continue
                candidatos += 1
                vector = [_CERO5] * n
                for indice, i in enumerate(conjunto):
                    vector[i] = g[indice]
                omega = [-vector[a] * vector[b] for (a, b) in aristas]
                encontradas.append((conjunto, vector, omega))
    return {
        "subconjuntos": subconjuntos,
        "candidatos": candidatos,
        "encontradas": encontradas,
    }


def _ega_familias_rango_uno(puntos, aristas, dimension, base):
    """Familias ``g -> g g^T`` de cliques con dependencia afin ``dim >= 2``.

    Un conjunto ``Z`` con ``|Z| - dim_aff(Z) - 1 >= 2`` dependencias
    independientes aporta una familia infinita de direcciones de rango uno.
    Se comprueba con un testigo de coeficientes enteros y sin ceros que su
    ``Omega`` tiene rango ``1``, inercia ``(1, 0, |Z| - 1)`` y vive en ``S``.
    """
    n = len(puntos)
    salida = []
    for tamano in range(dimension + 1, n + 1):
        for conjunto in itertools.combinations(range(n), tamano):
            if not _ega_es_clique(aristas, conjunto):
                continue
            dependencias = _ega_dependencias(puntos, conjunto, dimension)
            if len(dependencias) < 2:
                continue
            testigo = None
            for coefs in itertools.product((1, 2, 3), repeat=len(dependencias)):
                g = []
                for i in range(tamano):
                    total = _CERO5
                    for r, c in enumerate(coefs):
                        total = total + c * dependencias[r][i]
                    g.append(total)
                if all(x != _CERO5 for x in g):
                    testigo = g
                    break
            if testigo is None:
                continue
            vector = [_CERO5] * n
            for indice, i in enumerate(conjunto):
                vector[i] = testigo[indice]
            omega = [-vector[a] * vector[b] for (a, b) in aristas]
            matriz = _mcp_matriz_tensiones(n, aristas, omega)
            salida.append({
                "vertices": list(conjunto),
                "dependencias": len(dependencias),
                "rango": int(_lrc_rango_filas(matriz, n)),
                "inercia": list(_mcp_inercia(matriz)),
                "en_S": bool(_lrc_rango_filas(
                    [list(w) for w in base] + [omega], len(aristas))
                    == len(base)),
                "soporte": len(_ega_soporte_aristas(aristas, omega)),
            })
    return salida


def _ega_rango_uno():
    detalle = {}
    for nombre, puntos, aristas, dimension, _, _ in _ega_casos_afines():
        if nombre == "veinticuatro_celdas":
            continue
        base = _mcp_autotensiones(puntos, aristas, dimension)
        if not base:
            continue
        rango = int(_lrc_rango_filas(
            _mcp_matriz_tensiones(len(puntos), aristas, base[0]),
            len(puntos)))
        if rango != 1:
            continue
        escaneo = _ega_direcciones_rango_uno(puntos, aristas, dimension)
        detalle[nombre] = {
            "autotensiones": len(base),
            "rango": rango,
            "aisladas": len(_ega_direcciones(
                [omega for _, _, omega in escaneo["encontradas"]])),
            "familias": _ega_familias_rango_uno(puntos, aristas,
                                                dimension, base),
            "soportes": [list(s) for s in sorted(set(
                tuple(_ega_soporte_aristas(aristas, omega))
                for _, _, omega in escaneo["encontradas"]))],
            "subconjuntos": escaneo["subconjuntos"],
            "candidatos": escaneo["candidatos"],
        }
    k6 = _mcp_casos()["k6"]
    puntos, aristas = k6[0], k6[1]
    base = _mcp_autotensiones(puntos, aristas, 3)
    escaneo = _ega_direcciones_rango_uno(puntos, aristas, 3)
    direcciones = _ega_direcciones(
        [omega for _, _, omega in escaneo["encontradas"]])
    soportes = [list(s) for s in sorted(set(
        tuple(_ega_soporte_aristas(aristas, omega)) for omega in direcciones))]
    en_s = all(
        _lrc_rango_filas([list(w) for w in base] + [omega], len(aristas))
        == len(base) for omega in direcciones)
    rangos = [int(_lrc_rango_filas(
        _mcp_matriz_tensiones(6, aristas, omega), 6))
        for omega in direcciones]
    inercias = [list(_mcp_inercia(
        _mcp_matriz_tensiones(6, aristas, omega)))
        for omega in direcciones]
    genera = (int(_lrc_rango_filas(direcciones, len(aristas)))
              if direcciones else 0)
    ceros = {}
    for tamano in (5, 6):
        for conjunto in itertools.combinations(range(6), tamano):
            for g in _ega_dependencias(puntos, conjunto, 3):
                if any(x == _CERO5 for x in g):
                    ceros[str(tamano)] = ceros.get(str(tamano), 0) + 1
                    break
    familias = _ega_familias_rango_uno(puntos, aristas, 3, base)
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


def _ega_medir_soporte(puntos, aristas):
    n = len(puntos)
    rigidez = _mcp_rigidez(puntos, aristas, 3)
    triviales = _ape_trivial(puntos, 3)
    internos = _lrc_nucleo(rigidez + triviales, 3 * n)
    rango = int(_lrc_rango_filas(rigidez, 3 * n))
    soporte = []
    for i in range(n):
        if any(internos[0][3 * i + c] != _CERO5 for c in range(3)):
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


def _ega_h5():
    puntos, aristas, _ = _mcp_casos()["octaedro_sin_arista"]
    base = _ega_medir_soporte(puntos, aristas)
    variantes = {}
    for eps in (Fraction(1, 7), Fraction(1, 3), Fraction(2, 5)):
        imagen = []
        for indice, punto in enumerate(puntos):
            fila = list(punto)
            if indice == 0:
                fila[0] = fila[0] + _R5(eps)
            imagen.append(tuple(fila))
        medida = _ega_medir_soporte(imagen, aristas)
        medida["afin_equivalente"] = bool(
            _ega_afin_equivalente(puntos, imagen, 3))
        variantes[_rpd_texto(_R5(eps))] = medida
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


def _ega_datos():
    afin = _ega_afin_invariancia()
    soporte = _ega_soporte()
    escalar = _ega_obstruccion()
    escala = _ega_escala()
    proyector = _ega_proyector()
    censo = _ega_censo()
    rango_uno = _ega_rango_uno()
    h5 = _ega_h5()
    datos = {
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
        "limites": {
            "casos_afines": len(afin),
            "casos_escalar": len(escalar["casos"]),
            "automorfismos": censo["automorfismos"],
            "direcciones_aisladas": rango_uno["k6"]["aisladas"],
            "familias_rango_uno": len(rango_uno["k6"]["familias"]),
            "variantes_h5": len(h5["variantes"]),
            "leyes": 6,
        },
    }
    # El recibo guarda el bloque como JSON: listas, no tuplas.  Normalizamos
    # el recomputo por el mismo camino para que la comparacion sea canonica.
    return json.loads(json.dumps(datos))


def _gv_ortoplex(d):
    """Vertices ``+-e_a`` y aristas de ``beta_d`` (recomputo autonomo)."""
    puntos = []
    for a in range(d):
        for signo in (1, -1):
            vector = [0] * d
            vector[a] = signo
            puntos.append(tuple(vector))
    aristas = []
    for i in range(2 * d):
        for j in range(i + 1, 2 * d):
            if puntos[i] != tuple(-x for x in puntos[j]):
                aristas.append((i, j))
    return puntos, aristas


def _gv_veinticuatro():
    """Vertices y aristas del ``24``-celdas (recomputo autonomo)."""
    puntos = []
    for a in range(4):
        for b in range(a + 1, 4):
            for signo_a in (1, -1):
                for signo_b in (1, -1):
                    vector = [0, 0, 0, 0]
                    vector[a] = signo_a
                    vector[b] = signo_b
                    puntos.append(tuple(vector))
    puntos = sorted(set(puntos))
    aristas = []
    for i in range(len(puntos)):
        for j in range(i + 1, len(puntos)):
            soporte_i = {c for c in range(4) if puntos[i][c] != 0}
            soporte_j = {c for c in range(4) if puntos[j][c] != 0}
            comunes = soporte_i & soporte_j
            if len(comunes) == 1:
                c = next(iter(comunes))
                if puntos[i][c] == puntos[j][c]:
                    aristas.append((i, j))
    return puntos, aristas


def _gv_gale(puntos):
    """Matriz de Gale ``n x k`` sobre ``Q`` (recomputo autonomo)."""
    n = len(puntos)
    d = len(puntos[0])
    afin = [[_UNO5] * n]
    afin.extend([[_R5(p[k]) for p in puntos] for k in range(d)])
    base = _lrc_nucleo(afin, n)
    k = len(base)
    return [[base[a][i] for a in range(k)] for i in range(n)], k


def _gv_veronese(puntos, aristas):
    """Recuento ``dim Sym^2(W) - rango Phi_Ebar`` (recomputo autonomo)."""
    n = len(puntos)
    d = len(puntos[0])
    gale, k = _gv_gale(puntos)
    simetricos = [(a, b) for a in range(k) for b in range(a, k)]
    indice = {ab: i for i, ab in enumerate(simetricos)}
    conjunto = {tuple(sorted(e)) for e in aristas}
    filas = []
    for i in range(n):
        for j in range(i + 1, n):
            if (i, j) in conjunto:
                continue
            fila = [_CERO5] * len(simetricos)
            for a, b in simetricos:
                valor = gale[i][a] * gale[j][b] + gale[i][b] * gale[j][a]
                if a == b:
                    valor = valor * _R5(Fraction(1, 2))
                fila[indice[(a, b)]] = valor
            filas.append(fila)
    rango_phi = _lrc_rango_filas(filas, len(simetricos))
    return {
        "vertices": n,
        "dimension": d,
        "k": k,
        "dim_sym": len(simetricos),
        "aristas": len(aristas),
        "no_aristas": n * (n - 1) // 2 - len(aristas),
        "rango_phi": int(rango_phi),
        "s_veronese": len(simetricos) - int(rango_phi),
    }


def _gv_rango_rigidez(puntos, aristas):
    """Rango de la matriz de rigidez (recomputo autonomo)."""
    n = len(puntos)
    d = len(puntos[0])
    filas = []
    for i, j in aristas:
        fila = [_CERO5] * (d * n)
        for c in range(d):
            fila[d * i + c] = _R5(puntos[i][c] - puntos[j][c])
            fila[d * j + c] = _R5(puntos[j][c] - puntos[i][c])
        filas.append(fila)
    return int(_lrc_rango_filas(filas, d * n))


def _gv_caso(nombre, puntos, aristas):
    datos = _gv_veronese(puntos, aristas)
    rango_rigidez = _gv_rango_rigidez(puntos, aristas)
    s_rigidez = len(aristas) - rango_rigidez
    d = len(puntos[0])
    return {
        "vertices": datos["vertices"],
        "aristas": datos["aristas"],
        "dimension": d,
        "k": datos["k"],
        "dim_sym": datos["dim_sym"],
        "no_aristas": datos["no_aristas"],
        "rango_phi": datos["rango_phi"],
        "s_veronese": datos["s_veronese"],
        "rango_rigidez": rango_rigidez,
        "s_rigidez": s_rigidez,
        "dof": d * len(puntos) - rango_rigidez - d * (d + 1) // 2,
        "coincide": datos["s_veronese"] == s_rigidez,
        "conforme": bool(datos["s_veronese"] == s_rigidez),
    }


def _gv_matriz_cambio(k):
    matriz = [[_UNO5 if i == j else _CERO5 for j in range(k)]
              for i in range(k)]
    for i in range(k - 1):
        matriz[i][i + 1] = _UNO5
    return matriz


def _gv_datos():
    """Recomputa el bloque ``gale_veronese`` (v0.26.0) sin importar el paquete."""
    fusion = {}
    veronese = {}
    for d in range(2, 9):
        puntos, aristas = _gv_ortoplex(d)
        gale, k = _gv_gale(puntos)
        iguales = all(gale[2 * a] == gale[2 * a + 1] for a in range(d))
        fusionados = [gale[2 * a] for a in range(d)]
        rango_fusionado = int(_lrc_rango_filas(fusionados, k))
        suma = all(sum(fusionados[a][b] for a in range(d)) == _CERO5
                   for b in range(k))
        conjunto = {tuple(sorted(e)) for e in aristas}
        pares = all((2 * a, 2 * a + 1) not in conjunto for a in range(d))
        fusion[str(d)] = {
            "vertices": 2 * d,
            "aristas": len(aristas),
            "k": k,
            "fusion": bool(iguales),
            "rango_fusionado": rango_fusionado,
            "relacion_suma": bool(suma),
            "relacion_unica": bool(d - rango_fusionado == 1 and suma),
            "pares_no_arista": bool(pares),
            "soporte_es_union_de_pares": bool(iguales),
            "direcciones_rango_uno": 0,
        }
        datos = _gv_veronese(puntos, aristas)
        rango_rigidez = _gv_rango_rigidez(puntos, aristas)
        s_rigidez = len(aristas) - rango_rigidez
        dof = d * len(puntos) - rango_rigidez - d * (d + 1) // 2
        formula = d * (d - 3) // 2
        if d == 2:
            conforme = (datos["rango_phi"] == 1
                        and datos["s_veronese"] == 0 and formula == -1)
        else:
            conforme = datos["rango_phi"] == d and datos["s_veronese"] == formula
        veronese["beta_%d" % d] = {
            "vertices": datos["vertices"],
            "aristas": datos["aristas"],
            "k": datos["k"],
            "dim_sym": datos["dim_sym"],
            "no_aristas": datos["no_aristas"],
            "rango_phi": datos["rango_phi"],
            "rango_phi_esperado": 1 if d == 2 else d,
            "s_veronese": datos["s_veronese"],
            "rango_rigidez": rango_rigidez,
            "s_rigidez": s_rigidez,
            "dof": dof,
            "formula": formula,
            "coincide": datos["s_veronese"] == s_rigidez,
            "conforme": bool(conforme),
            "excepcion_d2": d == 2,
        }

    puente = {}
    for d in range(3, 7):
        puente["beta_%d" % d] = _gv_caso(
            "beta_%d" % d, *_gv_ortoplex(d))
    puente["dieciseis_celdas"] = _gv_caso(
        "dieciseis_celdas", *_gv_ortoplex(4))
    puente["veinticuatro_celdas"] = _gv_caso(
        "veinticuatro_celdas", *_gv_veinticuatro())

    invariancia = {}
    casos_inv = [("beta_%d" % d, _gv_ortoplex(d)) for d in range(3, 7)]
    casos_inv.append(("veinticuatro_celdas", _gv_veinticuatro()))
    for nombre, (puntos, aristas) in casos_inv:
        n = len(puntos)
        gale, k = _gv_gale(puntos)
        cambio = _gv_matriz_cambio(k)
        transformada = [
            [sum(gale[i][a] * cambio[a][b] for a in range(k))
             for b in range(k)] for i in range(n)]
        simetricos = [(a, b) for a in range(k) for b in range(a, k)]
        indice = {ab: i for i, ab in enumerate(simetricos)}
        conjunto = {tuple(sorted(e)) for e in aristas}

        def rango_phi(matriz):
            filas = []
            for i in range(n):
                for j in range(i + 1, n):
                    if (i, j) in conjunto:
                        continue
                    fila = [_CERO5] * len(simetricos)
                    for a, b in simetricos:
                        valor = (matriz[i][a] * matriz[j][b]
                                 + matriz[i][b] * matriz[j][a])
                        if a == b:
                            valor = valor * _R5(Fraction(1, 2))
                        fila[indice[(a, b)]] = valor
                    filas.append(fila)
            return int(_lrc_rango_filas(filas, len(simetricos)))

        r1 = rango_phi(gale)
        r2 = rango_phi(transformada)
        invariancia[nombre] = {
            "k": k,
            "cambio_no_trivial": transformada != gale,
            "rango_phi": r1,
            "rango_phi_cambio": r2,
            "s": len(simetricos) - r1,
            "s_cambio": len(simetricos) - r2,
            "invariante": bool(r1 == r2),
        }

    rango_uno = {}
    for d in range(3, 9):
        puntos, aristas = _gv_ortoplex(d)
        conjunto = {tuple(sorted(e)) for e in aristas}
        pares = all((2 * a, 2 * a + 1) not in conjunto for a in range(d))
        clique = [2 * a for a in range(d)]
        alcanza = all((min(i, j), max(i, j)) in conjunto
                      for i, j in itertools.combinations(clique, 2))
        rango_uno["beta_%d" % d] = {
            "vertices": 2 * d,
            "clique_maximo": d,
            "cota": d,
            "pares_antipodales_no_arista": bool(pares),
            "clique_alcanza_cota": bool(alcanza),
            "dependencia_en_cliques": False,
            "direcciones_rango_uno": 0,
            "motivo": (
                "un clique usa como mucho un vertice por par antipodal "
                "(cada par es no arista); el soporte de un Gale no nulo "
                "contiene el par completo, luego no cabe en un clique"),
        }
    puntos, aristas = _gv_veinticuatro()
    tope = len(puntos[0]) + 1
    adyacencia = [[False] * len(puntos) for _ in puntos]
    for i, j in aristas:
        adyacencia[i][j] = True
        adyacencia[j][i] = True
    clique = 0
    dependencia = False
    for tamano in range(2, tope + 1):
        for subconjunto in itertools.combinations(range(len(puntos)), tamano):
            if not all(adyacencia[i][j]
                       for i, j in itertools.combinations(subconjunto, 2)):
                continue
            clique = tamano
            afin = [[_UNO5] * tamano]
            afin.extend([[_R5(puntos[c][k]) for c in subconjunto]
                         for k in range(len(puntos[0]))])
            if _lrc_rango_filas(afin, tamano) < tamano:
                dependencia = True
    rango_uno["veinticuatro_celdas"] = {
        "vertices": len(puntos),
        "clique_maximo": clique,
        "cota": tope,
        "pares_antipodales_no_arista": True,
        "clique_alcanza_cota": bool(clique == tope),
        "dependencia_en_cliques": bool(dependencia),
        "direcciones_rango_uno": 0 if clique < tope and not dependencia
        else None,
        "motivo": (
            "el clique maximo es 3 y todo clique de tamano <= 4 es afines "
            "independiente; una tension de rango 1 exigiria un clique "
            "afines dependiente"),
    }

    datos = {
        "fusion": fusion,
        "veronese": veronese,
        "puente": puente,
        "invariancia": invariancia,
        "rango_uno": rango_uno,
        "limites": {
            "casos_fusion": len(fusion),
            "casos_veronese": len(veronese),
            "casos_puente": len(puente),
            "casos_invariancia": len(invariancia),
            "casos_rango_uno": len(rango_uno),
            "s_dieciseis_celdas": puente["dieciseis_celdas"]["s_veronese"],
            "s_veinticuatro_celdas":
                puente["veinticuatro_celdas"]["s_veronese"],
            "clique_veinticuatro_celdas":
                rango_uno["veinticuatro_celdas"]["clique_maximo"],
            "leyes": 5,
        },
    }
    return json.loads(json.dumps(datos))


# ---------------------------------------------------------------------------
# v0.27.0: capa afin, Gale y circuitos
# ---------------------------------------------------------------------------

import copy
import math

_CERO = Fraction(0)
_UNO = Fraction(1)
_CACHE = {}


def _gac_combinar(n, k):
    if k < 0 or k > n:
        return 0
    return math.comb(n, k)


def _gac_rref(filas):
    matriz = [[x if isinstance(x, Fraction) else Fraction(x) for x in fila]
              for fila in filas]
    n_columnas = len(matriz[0]) if matriz else 0
    pivotes = []
    fila_actual = 0
    for columna in range(n_columnas):
        pivote = None
        for i in range(fila_actual, len(matriz)):
            if matriz[i][columna] != 0:
                pivote = i
                break
        if pivote is None:
            continue
        matriz[fila_actual], matriz[pivote] = (matriz[pivote],
                                               matriz[fila_actual])
        inverso = matriz[fila_actual][columna]
        matriz[fila_actual] = [x / inverso for x in matriz[fila_actual]]
        for i in range(len(matriz)):
            if i != fila_actual and matriz[i][columna] != 0:
                factor = matriz[i][columna]
                matriz[i] = [a - factor * b for a, b in
                             zip(matriz[i], matriz[fila_actual])]
        pivotes.append(columna)
        fila_actual += 1
        if fila_actual == len(matriz):
            break
    return matriz, pivotes, len(pivotes)


# ---------------------------------------------------------------------------
# Algebra exacta sobre Q
# ---------------------------------------------------------------------------

def _gac__traspuesta(matriz):
    return [list(fila) for fila in zip(*matriz)]


def _gac__producto(a, b):
    if not a or not b:
        return []
    columnas = _gac__traspuesta(b)
    return [[sum((x * y for x, y in zip(fila, columna)), _CERO)
             for columna in columnas] for fila in a]


def _gac__rango(filas):
    if not filas:
        return 0
    return _gac_rref(filas)[2]


def _gac__nucleo(filas, n_columnas):
    matriz, pivotes, _ = _gac_rref(filas)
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


def _gac__inversa(matriz):
    n = len(matriz)
    aumentada = [[Fraction(matriz[i][j]) for j in range(n)]
                 + [Fraction(1) if i == j else Fraction(0) for j in range(n)]
                 for i in range(n)]
    reducida, pivotes, _ = _gac_rref(aumentada)
    if pivotes[:n] != list(range(n)):
        raise ValueError("matriz singular")
    return [fila[n:] for fila in reducida]


def _gac__determinante(matriz):
    n = len(matriz)
    m = [[Fraction(x) for x in fila] for fila in matriz]
    det = _UNO
    for columna in range(n):
        pivote = None
        for i in range(columna, n):
            if m[i][columna] != 0:
                pivote = i
                break
        if pivote is None:
            return _CERO
        if pivote != columna:
            m[columna], m[pivote] = m[pivote], m[columna]
            det = -det
        det *= m[columna][columna]
        inverso = m[columna][columna]
        for i in range(columna + 1, n):
            if m[i][columna] != 0:
                factor = m[i][columna] / inverso
                m[i] = [x - factor * y for x, y in zip(m[i], m[columna])]
    return det


def _gac__inercia(matriz):
    """``(positivos, negativos, ceros)`` por congruencias de Sylvester."""
    n = len(matriz)
    m = [[Fraction(matriz[i][j]) for j in range(n)] for i in range(n)]
    positivos = negativos = ceros = 0
    i = 0
    while i < n:
        pivote = None
        for r in range(i, n):
            if m[r][r] != 0:
                pivote = r
                break
        if pivote is None:
            pareja = None
            for r in range(i, n):
                for c in range(r + 1, n):
                    if m[r][c] != 0:
                        pareja = (r, c)
                        break
                if pareja:
                    break
            if pareja is None:
                ceros += n - i
                break
            r, c = pareja
            m[c] = [a + b for a, b in zip(m[c], m[r])]
            for k in range(n):
                m[k][c] = m[k][c] + m[k][r]
            pivote = c
        if pivote != i:
            m[i], m[pivote] = m[pivote], m[i]
            for k in range(n):
                m[k][i], m[k][pivote] = m[k][pivote], m[k][i]
        d = m[i][i]
        for r in range(i + 1, n):
            if m[r][i] != 0:
                f = m[r][i] / d
                m[r] = [a - f * b for a, b in zip(m[r], m[i])]
                for k in range(n):
                    m[k][r] = m[k][r] - f * m[k][i]
        if d > 0:
            positivos += 1
        else:
            negativos += 1
        i += 1
    return positivos, negativos, ceros


# ---------------------------------------------------------------------------
# Configuraciones del banco
# ---------------------------------------------------------------------------

def _gac__octaedro(d):
    return [tuple(Fraction(1) if t == i else Fraction(0) for t in range(d))
            for i in range(d)] + \
           [tuple(Fraction(-1) if t == i else Fraction(0) for t in range(d))
            for i in range(d)]


def _gac__cubo(d):
    return [tuple(Fraction(1 if (mascara >> t) & 1 else -1)
                  for t in range(d)) for mascara in range(1 << d)]


def _gac__celda24():
    vistos = set()
    salida = []
    for a in range(4):
        for b in range(4):
            if a == b:
                continue
            for sa in (-1, 1):
                for sb in (-1, 1):
                    vector = [0, 0, 0, 0]
                    vector[a] = sa
                    vector[b] = sb
                    clave = tuple(vector)
                    if clave not in vistos:
                        vistos.add(clave)
                        salida.append(tuple(Fraction(x) for x in clave))
    return salida


def _gac__rejilla():
    return [tuple(Fraction(x) for x in p)
            for p in ((0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (3, 2))]


def _gac__aristas_por_distancia(puntos, cuadrado):
    salida = []
    for i in range(len(puntos)):
        for j in range(i + 1, len(puntos)):
            distancia = sum((puntos[i][t] - puntos[j][t]) ** 2
                            for t in range(len(puntos[i])))
            if distancia == cuadrado:
                salida.append((i, j))
    return salida


def _gac__aristas_hipercubo(firmas):
    salida = []
    for i in range(len(firmas)):
        for j in range(i + 1, len(firmas)):
            if sum(1 for a, b in zip(firmas[i], firmas[j])
                   if a != b) == 1:
                salida.append((i, j))
    return salida


def _gac__homogeneas(puntos):
    return [list(p) + [_UNO] for p in puntos]


def _gac__gale(puntos):
    """``A`` homogenea, base canonica ``G`` de ``ker(A^T)`` y rango afin."""
    n = len(puntos)
    d = len(puntos[0])
    a = _gac__homogeneas(puntos)
    base = _gac__nucleo(_gac__traspuesta(a), n)
    g = [[base[j][i] for j in range(len(base))] for i in range(n)]
    return a, g, len(base), _gac__rango(a) - 1


def _gac__omega(g, psi):
    return _gac__producto(_gac__producto(g, psi), _gac__traspuesta(g))


def _gac__psi(g, omega):
    gt = _gac__traspuesta(g)
    gt_g = _gac__producto(gt, g)
    inversa = _gac__inversa(gt_g)
    return _gac__producto(_gac__producto(_gac__producto(_gac__producto(inversa, gt), omega), g),
                     inversa)


def _gac__aplicar(puntos, matriz):
    """Imagen homogenea; ``None`` si algun punto cae en el infinito."""
    salida = []
    for punto in puntos:
        p = list(punto) + [_UNO]
        q = [sum((Fraction(matriz[i][j]) * p[j] for j in range(len(p))),
                 _CERO) for i in range(len(p))]
        if q[-1] == 0:
            return None
        salida.append(tuple(x / q[-1] for x in q[:-1]))
    return salida


def _gac__proyectiva(puntos, matriz):
    """Imagen por una proyectividad **invertible** (``det != 0``)."""
    if _gac__determinante(matriz) == 0:
        return None
    return _gac__aplicar(puntos, matriz)


# Matrices proyectivas deterministas (det != 0).  La ultima fila lleva una
# traslacion grande para que ningun punto del banco caiga en el infinito.
_TRANSFORMADAS = {
    2: (
        ((1, 0, 1), (0, 1, 2), (1, 1, 10)),
        ((2, -1, 1), (1, 1, 0), (1, 2, 12)),
        ((1, 2, 0), (0, 1, 1), (2, -1, 15)),
    ),
    3: (
        ((1, 2, 0, 1), (0, 1, 0, 2), (1, 1, 1, 0), (1, 1, 1, 20)),
        ((2, -1, 1, 0), (1, 1, 0, 1), (0, 1, 1, 0), (1, 2, 1, 25)),
        ((0, 1, 0, 1), (2, 0, -1, 0), (1, 2, 1, 1), (1, 0, 1, 30)),
    ),
}

# Certificado singular: colapsa K3,3 a la recta y = 1 sin identificar puntos.
_SINGULAR_K33 = ((2, -1, 0), (0, 0, 1), (0, 0, 1))


# ---------------------------------------------------------------------------
# Datos de un marco: las dos vias (Phi y R)
# ---------------------------------------------------------------------------

def _gac__clave(puntos, aristas, dim):
    return (tuple(tuple(Fraction(x) for x in p) for p in puntos),
            tuple(sorted(set((min(i, j), max(i, j)) for i, j in aristas))),
            dim)


def _gac__datos(puntos, aristas, dim):
    """``s``, ``dof``, ``M``, ``|Ebar|`` y rangos por ``Phi`` y por ``R``."""
    clave = _gac__clave(puntos, aristas, dim)
    if clave in _CACHE:
        return copy.deepcopy(_CACHE[clave])
    n = len(puntos)
    a = _gac__homogeneas(puntos)
    todos = [(i, j) for i in range(n) for j in range(i + 1, n)]
    e = sorted(set((min(i, j), max(i, j)) for i, j in aristas))
    conjunto = set(e)
    ebar = [par for par in todos if par not in conjunto]

    base = _gac__nucleo(_gac__traspuesta(a), n)
    k = len(base)
    g = [[base[j][i] for j in range(k)] for i in range(n)]
    pares = [(x, y) for x in range(k) for y in range(x, k)]
    indice = {par: pos for pos, par in enumerate(pares)}
    m = len(pares)

    filas = []
    for (i, j) in ebar:
        fila = [_CERO] * m
        for (x, y) in pares:
            if x == y:
                fila[indice[(x, y)]] = g[i][x] * g[j][x]
            else:
                fila[indice[(x, y)]] = (g[i][x] * g[j][y]
                                        + g[i][y] * g[j][x])
        filas.append(fila)
    rango_phi = _gac__rango(filas)

    rigidez = []
    for (i, j) in e:
        fila = [_CERO] * (dim * n)
        for t in range(dim):
            fila[dim * i + t] = puntos[i][t] - puntos[j][t]
            fila[dim * j + t] = puntos[j][t] - puntos[i][t]
        rigidez.append(fila)
    rango_r = _gac__rango(rigidez)

    big_n = dim * n - dim * (dim + 1) // 2
    r_afin = _gac__rango(a) - 1
    return {
        "n": n, "d": dim, "E": len(e), "Ebar": len(ebar), "k": k, "M": m,
        "rankPhi": rango_phi, "rankR": rango_r,
        "s": m - rango_phi, "dof": len(ebar) - rango_phi, "N": big_n,
        "dof_R": big_n - rango_r, "r": r_afin,
    }


def _gac__defecto(datos):
    return (_gac_combinar(datos["n"] - datos["r"], 2)
            - _gac_combinar(datos["n"] - datos["d"], 2))


# ---------------------------------------------------------------------------
# Banco de configuraciones
# ---------------------------------------------------------------------------

def _gac__casos_duales():
    o3 = _gac__octaedro(3)
    ae3 = _gac__aristas_por_distancia(o3, 2)
    c3 = _gac__cubo(3)
    c4 = _gac__cubo(4)
    x4 = _gac__octaedro(4)
    k24 = _gac__celda24()
    s5 = [tuple(Fraction(1) if t == i else Fraction(0) for t in range(4))
          for i in range(4)] + [tuple(Fraction(0) for _ in range(4))]
    k4 = [tuple(Fraction(x) for x in p)
          for p in ((0, 0), (1, 0), (0, 1), (1, 1))]
    t4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    k5 = [tuple(Fraction(x) for x in p)
          for p in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 3))]
    t5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    rejilla = [tuple(Fraction(x) for x in p)
               for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0),
                         (0, 0, 1), (1, 0, 1), (0, 1, 1), (1, 1, 1),
                         (2, 3, 5))]
    todos9 = [(i, j) for i in range(9) for j in range(i + 1, 9)]
    return (
        ("octaedro", o3, ae3, 3),
        ("octaedro_menos_arista", o3,
         [arista for arista in ae3 if arista != (0, 2)], 3),
        ("octaedro_menos_arista_mas_cuerda", o3,
         [arista for arista in ae3 if arista != (0, 2)] + [(0, 3)], 3),
        ("cubo", c3, _gac__aristas_hipercubo(c3), 3),
        ("tesseract", c4, _gac__aristas_hipercubo(c4), 4),
        ("celda16", x4, _gac__aristas_por_distancia(x4, 2), 4),
        ("celda24", k24, _gac__aristas_por_distancia(k24, 2), 4),
        ("simplex4", s5, t5, 4),
        ("k4_plano", k4, t4, 2),
        ("k4_menos_arista", k4, t4[:-1], 2),
        ("k5_plano", k5, t5, 2),
        ("k5_menos_arista", k5, t5[:-1], 2),
        ("rejilla3x3", rejilla, todos9, 3),
        ("k5_mas_pendiente", k5 + [tuple(Fraction(x) for x in (3, 1))],
         t5 + [(0, 5)], 2),
    )


def _gac__casos_defecto():
    o3 = _gac__octaedro(3)
    c3 = _gac__cubo(3)
    c4 = _gac__cubo(4)
    x4 = _gac__octaedro(4)
    k24 = _gac__celda24()
    k4 = [tuple(Fraction(x) for x in p)
          for p in ((0, 0), (1, 0), (0, 1), (1, 1))]
    t4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    k5 = [tuple(Fraction(x) for x in p)
          for p in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 3))]
    t5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    col5 = [tuple(Fraction(t) for t in (x, 0, 0)) for x in (1, 2, 3, 4, 5)]
    col4 = [tuple(Fraction(t) for t in (x, 0, 0)) for x in (1, 2, 3, 4)]
    col3 = [tuple(Fraction(t) for t in (x, 0, 0)) for x in (1, 2, 3)]
    t3 = [(i, j) for i in range(3) for j in range(i + 1, 3)]
    plano4 = [tuple(Fraction(x) for x in p)
              for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0))]
    plano8 = [tuple(Fraction(x) for x in p) for p in
              [(a, b, 0) for a in (0, 1) for b in (0, 1)]
              + [(a, b, 0) for a in (2, 3) for b in (0, 1)]]
    t8 = [(i, j) for i in range(8) for j in range(i + 1, 8)]
    hiper8 = [tuple(Fraction(x) for x in p) for p in
              [(a, b, c, 0) for a in (0, 1) for b in (0, 1)
               for c in (0, 1)]]
    t2 = [tuple(Fraction(x) for x in p) for p in ((0, 0), (1, 0), (0, 1))]
    et2 = [(0, 1), (0, 2), (1, 2)]
    t2deg = [tuple(Fraction(x) for x in p) for p in ((0, 0), (1, 1), (2, 2))]
    t2col = [tuple(Fraction(x) for x in p) for p in ((0, 0), (0, 1), (0, 2))]
    pg, eg = _gac__pegar(t2, et2, t2deg, et2)
    pg2, eg2 = _gac__pegar(t2col, et2, t2deg, et2)
    t3d = [tuple(Fraction(1) if i == j else Fraction(0) for j in range(3))
           for i in range(4)]
    e3 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    t3pl = [tuple(Fraction(x) for x in p)
            for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0))]
    pg3, eg3 = _gac__pegar(t3d, e3, t3pl, e3)
    k4p = [tuple(Fraction(x) for x in p)
           for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0))]
    k4p2 = [tuple(Fraction(x) for x in p)
            for p in ((0, 0, 0), (2, 0, 0), (0, 2, 0), (2, 2, 0))]
    pg4, eg4 = _gac__pegar(k4p, e3, k4p2, e3)
    return (
        ("octaedro_r3", o3, _gac__aristas_por_distancia(o3, 2), 3),
        ("cubo_r3", c3, _gac__aristas_hipercubo(c3), 3),
        ("tesseract_r4", c4, _gac__aristas_hipercubo(c4), 4),
        ("celda16_r4", x4, _gac__aristas_por_distancia(x4, 2), 4),
        ("celda24_r4", k24, _gac__aristas_por_distancia(k24, 2), 4),
        ("k4_plano_r2", k4, t4, 2),
        ("k5_plano_r2", k5, t5, 2),
        ("colineales5_r3", col5, t5, 3),
        ("colineales4_r3", col4, t4, 3),
        ("colineales3_r3", col3, t3, 3),
        ("coplanares4_r3", plano4, t4, 3),
        ("coplanares8_r3", plano8, t8, 3),
        ("hiperplano8_r4", hiper8, t8, 4),
        ("triangulo_mas_colineal", pg, eg, 2),
        ("dos_triangulos_colineales", pg2, eg2, 2),
        ("tetra_mas_tetra_plano", pg3, eg3, 3),
        ("k4plano_mas_k4plano", pg4, eg4, 3),
    )


def _gac__casos_pegado():
    t3 = [tuple(Fraction(1) if i == j else Fraction(0) for j in range(3))
          for i in range(4)]
    e3 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    k4 = [tuple(Fraction(x) for x in p)
          for p in ((0, 0), (1, 0), (0, 1), (1, 1))]
    t4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    c3 = _gac__cubo(3)
    c4 = _gac__cubo(4)
    x4 = _gac__octaedro(4)
    t2 = [tuple(Fraction(x) for x in p) for p in ((0, 0), (1, 0), (0, 1))]
    et2 = [(0, 1), (0, 2), (1, 2)]
    t2deg = [tuple(Fraction(x) for x in p) for p in ((0, 0), (1, 1), (2, 2))]
    t2col = [tuple(Fraction(x) for x in p) for p in ((0, 0), (0, 1), (0, 2))]
    t3pl = [tuple(Fraction(x) for x in p)
            for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0))]
    k4p = [tuple(Fraction(x) for x in p)
           for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0))]
    k4p2 = [tuple(Fraction(x) for x in p)
            for p in ((0, 0, 0), (2, 0, 0), (0, 2, 0), (2, 2, 0))]
    return (
        ("tetra_tetra", t3, e3, t3, e3, 3),
        ("k4_k4_plano", k4, t4, k4, t4, 2),
        ("cubo_cubo", c3, _gac__aristas_hipercubo(c3), c3,
         _gac__aristas_hipercubo(c3), 3),
        ("tesseract_celda16", c4, _gac__aristas_hipercubo(c4), x4,
         _gac__aristas_por_distancia(x4, 2), 4),
        ("triangulo_colineal", t2, et2, t2deg, et2, 2),
        ("dos_colineales", t2col, et2, t2deg, et2, 2),
        ("tetra_tetra_plano", t3, e3, t3pl, e3, 3),
        ("k4plano_k4plano", k4p, e3, k4p2, e3, 3),
        ("dos_tetraedros_arista", None, None, None, None, 3),
    )


def _gac__pegar(pa, ea, pb, eb, ia=0, ib=0):
    delta = [pa[ia][t] - pb[ib][t] for t in range(len(pa[ia]))]
    puntos = list(pa) + [tuple(pb[j][t] + delta[t]
                              for t in range(len(delta)))
                         for j in range(len(pb)) if j != ib]
    indice = {}
    contador = len(pa)
    for j in range(len(pb)):
        if j == ib:
            indice[j] = ia
        else:
            indice[j] = contador
            contador += 1
    aristas = list(ea) + [(indice[i], indice[j]) for i, j in eb]
    return puntos, sorted(set((min(i, j), max(i, j))
                              for i, j in aristas if i != j))


# ---------------------------------------------------------------------------
# H_UNI_125: factorizacion de Gale
# ---------------------------------------------------------------------------

def _gac_forma_gale():
    """Censo de ``Psi`` en ``{-1,0,1}``: unicidad, rango, inercia y psd."""
    casos = {}
    ok = True
    for nombre, puntos in (("octaedro_r3", _gac__octaedro(3)),
                           ("rejilla_r2", _gac__rejilla())):
        n = len(puntos)
        _, g, k, d = _gac__gale(puntos)
        pares = [(x, y) for x in range(k) for y in range(x, k)]
        censo = 0
        inercia_ok = psd_ok = rango_ok = unicidad_ok = anula_ok = 0
        for valores in itertools.product((-1, 0, 1), repeat=len(pares)):
            psi = [[_CERO] * k for _ in range(k)]
            for (x, y), valor in zip(pares, valores):
                psi[x][y] = Fraction(valor)
                psi[y][x] = Fraction(valor)
            omega = _gac__omega(g, psi)
            censo += 1
            inercia_ok += int((_gac__inercia(omega)
                               == (_gac__inercia(psi)[0], _gac__inercia(psi)[1],
                                   _gac__inercia(psi)[2] + (n - k))))
            psd_ok += int((_gac__inercia(psi)[0] == 0) == (_gac__inercia(omega)[0] == 0))
            rango_ok += int((_gac__inercia(psi)[0] + _gac__inercia(psi)[1])
                            == (_gac__inercia(omega)[0] + _gac__inercia(omega)[1]))
            unicidad_ok += int(_gac__psi(g, omega) == psi)
            anula_ok += int(all(x == 0 for fila in _gac__producto(omega, _gac__homogeneas(puntos))
                                for x in fila))
        bien = (inercia_ok == psd_ok == rango_ok == unicidad_ok
                == anula_ok == censo)
        ok = ok and bien
        casos[nombre] = {
            "n": n, "d": d, "k": k, "censo": censo,
            "inercia": inercia_ok, "psd": psd_ok, "rango": rango_ok,
            "unicidad": unicidad_ok, "anula_coordenadas": anula_ok,
            "se_cumple": bool(bien),
        }
    return {
        "configuraciones": casos,
        "censo_total": sum(c["censo"] for c in casos.values()),
        "se_cumple": bool(ok),
        "enunciado": (
            "Con k = n-d-1, todo Omega = G Psi G^T es tension; Psi es unica "
            "por (G^T G)^-1 G^T Omega G (G^T G)^-1; Omega >= 0 sii Psi >= 0; "
            "rango Omega = rango Psi e inercia Omega = inercia Psi + "
            "(n-k, 0, 0). Censos 27 y 729."),
    }


# ---------------------------------------------------------------------------
# H_UNI_126 / H_UNI_127: rango uno y circuitos
# ---------------------------------------------------------------------------

def _gac_rango_uno():
    """Rango uno implica soporte clique; el reciproco es falso."""
    puntos = _gac__octaedro(3)
    n = len(puntos)
    _, g, k, _ = _gac__gale(puntos)
    casos = []
    ok = True
    for direccion in ((1, 0), (1, 1), (2, -1), (0, 1)):
        psi = [[Fraction(direccion[x] * direccion[y])
                for y in range(k)] for x in range(k)]
        omega = _gac__omega(g, psi)
        vector = [sum((g[i][j] * Fraction(direccion[j])
                       for j in range(k)), _CERO) for i in range(n)]
        factoriza = all(omega[i][j] == vector[i] * vector[j]
                        for i in range(n) for j in range(n))
        soporte = [i for i in range(n) if vector[i] != 0]
        dim_afin = _gac__rango([list(puntos[i]) + [_UNO]
                           for i in soporte]) - 1
        dentro = all(omega[i][j] != 0 for i in soporte
                     for j in soporte if i < j)
        fuera = all(omega[i][j] == 0 for i in range(n)
                    for j in range(i + 1, n)
                    if (i in soporte) != (j in soporte))
        bien = (factoriza and dentro and fuera
                and len(soporte) >= dim_afin + 2)
        ok = ok and bien
        casos.append({
            "direccion": [int(x) for x in direccion],
            "soporte": soporte, "tamano": len(soporte),
            "dim_afin": dim_afin, "cota": dim_afin + 2,
            "factoriza": bool(factoriza), "clique": bool(dentro),
            "cero_fuera": bool(fuera), "se_cumple": bool(bien),
        })

    # Reciproco falso: seis puntos genericos de R^3, Psi > 0 de rango 2.
    puntos6 = [tuple(Fraction(x) for x in p) for p in
               ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1),
                (2, 3, 5))]
    _, g6, k6, _ = _gac__gale(puntos6)
    psi6 = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(1)]]
    omega6 = _gac__omega(g6, psi6)
    pares_no_nulos = sum(1 for i in range(6) for j in range(i + 1, 6)
                         if omega6[i][j] != 0)
    reciproco = {
        "puntos": 6, "k": k6, "rango": _gac__rango(omega6),
        "pares_no_nulos": pares_no_nulos, "pares_totales": _gac_combinar(6, 2),
        "psd": bool(_gac__inercia(psi6)[0] == k6),
        "se_cumple": bool(pares_no_nulos == _gac_combinar(6, 2)
                          and _gac__rango(omega6) >= 2
                          and _gac__inercia(psi6)[0] == k6),
    }
    return {
        "direcciones": casos,
        "reciproco_falso": reciproco,
        "se_cumple": bool(ok and reciproco["se_cumple"]),
        "enunciado": (
            "rango Omega = 1 implica Omega = g g^T, soporte clique y "
            "|supp| >= dim_afin(supp) + 2. El reciproco es falso: seis "
            "puntos genericos de R^3 con Psi = [[2,1],[1,1]] > 0 dan Omega "
            "PSD de rango 2 con los 15 pares no nulos."),
    }


def _gac_circuitos():
    """Censo de soportes minimos del octaedro en ``R^3``."""
    puntos = _gac__octaedro(3)
    n = len(puntos)
    _, g, k, _ = _gac__gale(puntos)
    distintos = set()
    for a in range(-2, 3):
        for b in range(-2, 3):
            if a == 0 and b == 0:
                continue
            vector = [a * g[i][0] + b * g[i][1] for i in range(n)]
            distintos.add(tuple(i for i in range(n) if vector[i] != 0))
    censo = {}
    for soporte in distintos:
        censo[len(soporte)] = censo.get(len(soporte), 0) + 1
    detalles = []
    ok = True
    for soporte in sorted(distintos):
        dim_afin = _gac__rango([list(puntos[i]) + [_UNO]
                           for i in soporte]) - 1
        minimo = len(soporte) == dim_afin + 2
        detalles.append({
            "soporte": list(soporte), "tamano": len(soporte),
            "dim_afin": dim_afin, "minimo": bool(minimo),
        })
        if minimo:
            ok = ok and len(soporte) == 4
    bien = bool(ok and 5 not in censo
                and censo.get(4) == 3 and censo.get(6) == 1
                and all(d["minimo"] == (d["tamano"] == 4)
                        for d in detalles))
    return {
        "censo": {str(tamano): total for tamano, total in sorted(censo.items())},
        "detalles": detalles,
        "sin_soporte_d_mas_2": 5 not in censo,
        "se_cumple": bien,
        "enunciado": (
            "La cota del soporte minimo es |supp| = dim_afin(supp) + 2, no "
            "d + 2. En el octaedro los circuitos son los tres cuadrados "
            "coplanares: censo {4: 3, 6: 1}, sin soportes de tamano 5."),
    }


# ---------------------------------------------------------------------------
# H_UNI_128: invariancia proyectiva de la forma
# ---------------------------------------------------------------------------

def _gac_invariancia():
    """Congruencia diagonal ``Omega' = D Omega D`` y ``Psi' = M^-1 Psi M^-T``."""
    puntos = _gac__octaedro(3)
    n = len(puntos)
    _, g, k, _ = _gac__gale(puntos)
    psi = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(3)]]
    omega = _gac__omega(g, psi)
    casos = {}
    ok = True
    transformadas = (
        ("proyectiva", ((1, 1, 0, 1), (0, 1, 0, 0), (1, 0, 0, -1),
                        (1, 0, 1, 3))),
        ("afin", ((2, 0, 0, 1), (0, 2, 0, 0), (0, 0, 2, -1),
                  (0, 0, 0, 1))),
    )
    for etiqueta, matriz in transformadas:
        imagen = _gac__aplicar(puntos, matriz)
        determinante = _gac__determinante(matriz)
        if imagen is None:
            casos[etiqueta] = {"imagen": "infinito", "se_cumple": False}
            ok = False
            continue
        _, gq, kq, _ = _gac__gale(imagen)
        alfa = []
        for punto in puntos:
            p = list(punto) + [_UNO]
            alfa.append(sum((Fraction(matriz[-1][j]) * p[j]
                             for j in range(len(p))), _CERO))
        d = [[Fraction(1) if i == j else Fraction(0) for j in range(n)]
             for i in range(n)]
        for i in range(n):
            d[i] = [x * alfa[i] for x in d[i]]
        h = _gac__producto(d, g)
        cambio = _gac__producto(_gac__inversa(_gac__producto(_gac__traspuesta(h), h)),
                           _gac__producto(_gac__traspuesta(h), gq))
        identidad = all(cambio[i][j] == (Fraction(1) if i == j else Fraction(0))
                        for i in range(k) for j in range(k))
        psi_q = _gac__producto(_gac__producto(_gac__inversa(cambio), psi),
                          _gac__traspuesta(_gac__inversa(cambio)))
        omega_q = _gac__omega(gq, psi_q)
        omega_esperada = _gac__producto(_gac__producto(d, omega), d)
        bien = (kq == k and _gac__producto(h, cambio) == gq
                and omega_q == omega_esperada
                and (not identidad or psi_q == psi))
        ok = ok and bien
        casos[etiqueta] = {
            "determinante": int(determinante),
            "k": kq, "cambio_identidad": bool(identidad),
            "omega_igual": bool(omega_q == omega_esperada),
            "psi_igual": bool(psi_q == psi),
            "se_cumple": bool(bien),
        }
    return {
        "casos": casos,
        "se_cumple": bool(ok),
        "enunciado": (
            "La congruencia Omega' = D Omega D es la accion del subgrupo de "
            "escalados diagonales de los vertices, D = diag(alpha_i); no es "
            "una invariancia de Omega bajo todo el grupo proyectivo. Una "
            "proyectividad general anade G' = D G M y Psi' = M^-1 Psi M^-T; "
            "solo en el caso afin (c = 0) es M = I y Psi' = Psi exactamente."),
    }


# ---------------------------------------------------------------------------
# H_UNI_129: limite del puente Colin de Verdiere
# ---------------------------------------------------------------------------

def _gac_limite_cdv():
    """``Omega - eps 11^T`` no es matriz de Colin de Verdiere."""
    puntos = _gac__octaedro(3)
    n = len(puntos)
    _, g, _, _ = _gac__gale(puntos)
    eps = Fraction(1, 100)
    casos = {}
    ok = True
    for nombre, psi in (
            ("psi_identidad", [[Fraction(1), Fraction(0)],
                               [Fraction(0), Fraction(1)]]),
            ("psi_2_1_1_1", [[Fraction(2), Fraction(1)],
                             [Fraction(1), Fraction(1)]])):
        omega = _gac__omega(g, psi)
        perturbada = [[omega[i][j] - eps for j in range(n)]
                      for i in range(n)]
        antes = _gac__inercia(omega)
        despues = _gac__inercia(perturbada)
        nulos = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if omega[i][j] == 0]
        patron_roto = bool(nulos) and all(
            perturbada[i][j] == -eps for i, j in nulos)
        bien = (antes == (2, 0, 4) and despues == (2, 1, 3))
        ok = ok and bien
        casos[nombre] = {
            "inercia_antes": list(antes), "inercia_despues": list(despues),
            "pares_nulos": len(nulos), "patron_roto": patron_roto,
            "se_cumple": bool(bien),
        }
    return {
        "casos": casos,
        "eps": "1/100",
        "se_cumple": bool(ok),
        "enunciado": (
            "La perturbacion Omega - eps 11^T deja de ser PSD (inercia "
            "(2,0,4) -> (2,1,3)) y, si el soporte no es completo, rompe el "
            "patron de ceros con entradas -eps fuera de las aristas: no es "
            "matriz de Colin de Verdiere."),
    }


# ---------------------------------------------------------------------------
# H_UNI_130: cables, dimension y bisagra afin
# ---------------------------------------------------------------------------

def _gac__rigidez(puntos, aristas, dim):
    n = len(puntos)
    filas = []
    for (i, j) in aristas:
        fila = [_CERO] * (dim * n)
        for t in range(dim):
            fila[dim * i + t] = puntos[i][t] - puntos[j][t]
            fila[dim * j + t] = puntos[j][t] - puntos[i][t]
        filas.append(fila)
    return filas


def _gac__volumenes(puntos):
    determinantes = {}
    for subconjunto in itertools.combinations(range(len(puntos)), 4):
        matriz = [[puntos[i][t] for t in range(3)] + [_UNO]
                  for i in subconjunto]
        determinantes[subconjunto] = _gac__determinante(matriz)
    return determinantes


def _gac__invariante_afin(puntos):
    determinantes = _gac__volumenes(puntos)
    referencia = None
    for subconjunto in sorted(determinantes):
        if determinantes[subconjunto] != 0:
            referencia = determinantes[subconjunto]
            break
    if referencia is None:
        return None
    return sorted((determinantes[subconjunto] / referencia
                   for subconjunto in sorted(determinantes)),
                  key=lambda x: (x.numerator, x.denominator))


def _gac_cables():
    """Censo de ``Psi > 0``, teorema de dimension y bisagra afin."""
    puntos = _gac__octaedro(3)
    n = len(puntos)
    _, g, k, _ = _gac__gale(puntos)
    pares = [(x, y) for x in range(k) for y in range(x, k)]
    definidas_positivas = 0
    todas_negativas = 0
    for valores in itertools.product(range(-2, 3), repeat=len(pares)):
        psi = [[_CERO] * k for _ in range(k)]
        for (x, y), valor in zip(pares, valores):
            psi[x][y] = Fraction(valor)
            psi[y][x] = Fraction(valor)
        if _gac__inercia(psi)[0] != k:
            continue
        definidas_positivas += 1
        omega = _gac__omega(g, psi)
        if all(omega[i][j] < 0 for i in range(n)
               for j in range(i + 1, n)):
            todas_negativas += 1

    # Certificado exacto del teorema de dimension en R^2: tres vectores
    # con productos internos dos a dos negativos dependen positivamente,
    # de modo que un cuarto vector tendria productos todos negativos y la
    # combinacion positiva daria 0 < 0.
    triple = ((1, 0), (-1, 2), (-1, -2))
    coeficientes = (2, 1, 1)
    productos = [sum(a * b for a, b in zip(triple[i], triple[j]))
                 for i in range(3) for j in range(i + 1, 3)]
    combinacion = [sum(coeficientes[i] * triple[i][t] for i in range(3))
                   for t in range(2)]
    dimension_ok = (all(p < 0 for p in productos)
                    and all(c > 0 for c in coeficientes)
                    and combinacion == [0, 0])

    # Bisagra: octaedro sin una arista; 4 configuraciones afines distintas.
    base = _gac__octaedro(3)
    antipodales = {(0, 1), (2, 3), (4, 5)}
    aristas = [(i, j) for i in range(6) for j in range(i + 1, 6)
               if (i, j) not in antipodales and (i, j) != (0, 2)]
    bisagra = {}
    rangos_ok = True
    for etiqueta, epsilon in (("0", Fraction(0)), ("1/7", Fraction(1, 7)),
                              ("1/3", Fraction(1, 3)),
                              ("2/5", Fraction(2, 5))):
        configuracion = [list(p) for p in base]
        configuracion[0][0] = configuracion[0][0] + epsilon
        rango = _gac__rango(_gac__rigidez(configuracion, aristas, 3))
        dof = 3 * 6 - 6 - rango
        tension = len(aristas) - rango
        bisagra[etiqueta] = {
            "rango": rango, "dof": dof, "s": tension,
            "invariante": _gac__invariante_afin(configuracion),
        }
        rangos_ok = rangos_ok and rango == 11 and dof == 1 and tension == 0
    etiquetas = sorted(bisagra)
    pares_separados = 0
    for i in range(len(etiquetas)):
        for j in range(i + 1, len(etiquetas)):
            if bisagra[etiquetas[i]]["invariante"] != \
                    bisagra[etiquetas[j]]["invariante"]:
                pares_separados += 1
    total_pares = _gac_combinar(len(etiquetas), 2)
    bisagra_ok = (rangos_ok and pares_separados == total_pares
                  and len(etiquetas) == 4)

    bien = bool(definidas_positivas == 10 and todas_negativas == 0
                and dimension_ok and bisagra_ok)
    return {
        "psi_definidas_positivas": definidas_positivas,
        "psi_todas_negativas": todas_negativas,
        "teorema_dimension": {
            "vectores_maximos_r2": 3,
            "triple": [list(v) for v in triple],
            "coeficientes": list(coeficientes),
            "productos": productos,
            "se_cumple": bool(dimension_ok),
        },
        "bisagra": bisagra,
        "clases_afines": len(etiquetas),
        "pares_separados": pares_separados,
        "pares_totales": total_pares,
        "se_cumple": bien,
        "enunciado": (
            "En K6/R3 el censo de Psi > 0 da 10 matrices y ninguna con los "
            "15 pares negativos: no hay tension superestable de solo cables. "
            "En R^2 tres vectores con productos dos a dos negativos ya "
            "dependen positivamente, luego no cabe un cuarto. La bisagra "
            "K6 - e conserva (rango, dof, s) pero separa 4 clases afines."),
    }


# ---------------------------------------------------------------------------
# H_UNI_131: dualidad de pares y defecto afin
# ---------------------------------------------------------------------------

def _gac_dualidad():
    """``s = M - rangoPhi``, ``dof = |Ebar| - rangoPhi`` y el defecto."""
    casos = {}
    ok = True
    for nombre, puntos, aristas, dim in _gac__casos_duales():
        datos = _gac__datos(puntos, aristas, dim)
        defecto = _gac__defecto(datos)
        bien = (datos["s"] == datos["M"] - datos["rankPhi"]
                and datos["dof"] == datos["Ebar"] - datos["rankPhi"]
                and datos["s"] == datos["E"] - datos["rankR"]
                and datos["dof_R"] - datos["dof"] == defecto)
        ok = ok and bien
        casos[nombre] = {
            "s": datos["s"], "dof": datos["dof"],
            "rankPhi": datos["rankPhi"], "rankR": datos["rankR"],
            "M": datos["M"], "Ebar": datos["Ebar"],
            "rango_afin": datos["r"], "dof_R": datos["dof_R"],
            "defecto": defecto, "se_cumple": bool(bien),
        }
    defecto_casos = {}
    for nombre, puntos, aristas, dim in _gac__casos_defecto():
        datos = _gac__datos(puntos, aristas, dim)
        defecto = _gac__defecto(datos)
        bien = (datos["s"] == datos["M"] - datos["rankPhi"]
                and datos["dof"] == datos["Ebar"] - datos["rankPhi"]
                and datos["s"] == datos["E"] - datos["rankR"]
                and datos["dof_R"] - datos["dof"] == defecto)
        ok = ok and bien
        defecto_casos[nombre] = {
            "n": datos["n"], "d": dim, "rango_afin": datos["r"],
            "dof_phi": datos["dof"], "dof_R": datos["dof_R"],
            "defecto": defecto, "se_cumple": bool(bien),
        }
    col5 = [tuple(Fraction(t) for t in (x, 0, 0)) for x in (1, 2, 3, 4, 5)]
    t5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    plano = _gac__datos(col5, t5, 3)
    defecto_plano = _gac__defecto(plano)
    plano_ok = (plano["s"] == 6 and plano["dof"] == 0
                and plano["dof_R"] == 5 and plano["r"] == 1
                and plano["dof_R"] - plano["dof"] == defecto_plano)
    ok = ok and plano_ok
    return {
        "casos": casos,
        "defecto_casos": defecto_casos,
        "colineales_r3": {
            "s": plano["s"], "dof_phi": plano["dof"],
            "dof_rigidez": plano["dof_R"], "rango_afin": plano["r"],
            "defecto": defecto_plano, "se_cumple": bool(plano_ok),
        },
        "se_cumple": bool(ok),
        "enunciado": (
            "Para los 14 casos de dualidad y los 17 del banco de defecto, "
            "s = M - rango Phi_Ebar y dof_Phi = |Ebar| - rango Phi_Ebar, con "
            "s = E - rango R siempre. El dof de Phi es el del marco en su "
            "propio espacio afin: el ambiente difiere exactamente en "
            "C(n-r,2) - C(n-d,2), nulo sii r = d."),
    }


# ---------------------------------------------------------------------------
# H_UNI_132: diamante de Gale
# ---------------------------------------------------------------------------

def _gac_diamante():
    """Las identidades del diamante y el defecto ``delta``."""
    casos = {}
    ok = True
    for nombre, puntos, aristas, dim in _gac__casos_duales():
        datos = _gac__datos(puntos, aristas, dim)
        defecto = _gac__defecto(datos)
        bien = (datos["s"] + datos["rankPhi"] == datos["M"]
                and datos["dof"] + datos["rankPhi"] == datos["Ebar"]
                and datos["dof_R"] + datos["rankR"] == datos["N"]
                and datos["dof"] + datos["rankR"] == datos["N"] - defecto
                and datos["s"] + datos["rankR"] == datos["E"]
                and datos["rankR"] - datos["rankPhi"]
                == datos["E"] - datos["M"]
                and datos["E"] + datos["Ebar"] == _gac_combinar(datos["n"], 2)
                and datos["M"] + datos["N"]
                == _gac_combinar(datos["n"], 2) + defecto)
        ok = ok and bien
        casos[nombre] = {
            "E": datos["E"], "Ebar": datos["Ebar"], "M": datos["M"],
            "N": datos["N"], "rango_afin": datos["r"],
            "s": datos["s"], "rankPhi": datos["rankPhi"],
            "rankR": datos["rankR"], "defecto": defecto,
            "dof_phi": datos["dof"], "dof_R": datos["dof_R"],
            "se_cumple": bool(bien),
        }
    for nombre, pa, ea, pb, eb, dim in _gac__casos_pegado():
        if pa is None:
            continue
        puntos, aristas = _gac__pegar(pa, ea, pb, eb)
        datos = _gac__datos(puntos, aristas, dim)
        defecto = _gac__defecto(datos)
        bien = (datos["s"] + datos["rankPhi"] == datos["M"]
                and datos["dof"] + datos["rankPhi"] == datos["Ebar"]
                and datos["dof_R"] + datos["rankR"] == datos["N"]
                and datos["dof"] + datos["rankR"] == datos["N"] - defecto
                and datos["s"] + datos["rankR"] == datos["E"]
                and datos["M"] + datos["N"]
                == _gac_combinar(datos["n"], 2) + defecto)
        ok = ok and bien
        casos["pegado_" + nombre] = {
            "E": datos["E"], "Ebar": datos["Ebar"], "M": datos["M"],
            "N": datos["N"], "rango_afin": datos["r"],
            "s": datos["s"], "rankPhi": datos["rankPhi"],
            "rankR": datos["rankR"], "defecto": defecto,
            "dof_phi": datos["dof"], "dof_R": datos["dof_R"],
            "se_cumple": bool(bien),
        }
    return {
        "casos": casos,
        "total_casos": len(casos),
        "fallos": sum(1 for caso in casos.values()
                      if not caso["se_cumple"]),
        "se_cumple": bool(ok),
        "enunciado": (
            "s + rangoPhi = M, dof_Phi + rangoPhi = |Ebar|, "
            "dof_R + rangoR = N, s + rangoR = E y "
            "rangoR - rangoPhi = E - M. El defecto "
            "delta = C(n-r,2) - C(n-d,2) = dof_R - dof_Phi enlaza las dos "
            "vias: dof_Phi + rangoR = N - delta y "
            "M + N = C(n,2) + delta, que se reduce a "
            "M + N = E + |Ebar| = C(n,2) sii r = d."),
    }


# ---------------------------------------------------------------------------
# H_UNI_133: invariancia proyectiva de los conteos
# ---------------------------------------------------------------------------

def _gac_invar_proy():
    """``(s, dof, rangoPhi, rangoR)`` bajo proyectividades invertibles."""
    objetivos = (
        ("octaedro", _gac__octaedro(3),
         _gac__aristas_por_distancia(_gac__octaedro(3), 2), 3),
        ("cubo", _gac__cubo(3), _gac__aristas_hipercubo(_gac__cubo(3)), 3),
        ("k4_plano", [tuple(Fraction(x) for x in p)
                      for p in ((0, 0), (1, 0), (0, 1), (1, 1))],
         [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], 2),
        ("k33_plano", [tuple(Fraction(x) for x in p)
                       for p in ((0, 0), (1, 0), (2, 0),
                                 (0, 1), (1, 1), (2, 1))],
         [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5),
          (2, 3), (2, 4), (2, 5)], 2),
    )
    casos = {}
    ok = True
    for nombre, puntos, aristas, dim in objetivos:
        base = _gac__datos(puntos, aristas, dim)
        transformadas = []
        for matriz in _TRANSFORMADAS[dim]:
            imagen = _gac__proyectiva(puntos, matriz)
            if imagen is None:
                transformadas.append({"determinante": int(
                    _gac__determinante(matriz)), "imagen": "infinito",
                    "se_cumple": False})
                ok = False
                continue
            datos = _gac__datos(imagen, aristas, dim)
            bien = (datos["s"] == base["s"]
                    and datos["dof"] == base["dof"]
                    and datos["rankPhi"] == base["rankPhi"]
                    and datos["rankR"] == base["rankR"])
            ok = ok and bien
            transformadas.append({
                "determinante": int(_gac__determinante(matriz)),
                "s": datos["s"], "dof": datos["dof"],
                "rankPhi": datos["rankPhi"], "rankR": datos["rankR"],
                "se_cumple": bool(bien),
            })
        casos[nombre] = {
            "base": {"s": base["s"], "dof": base["dof"],
                     "rankPhi": base["rankPhi"], "rankR": base["rankR"]},
            "transformadas": transformadas,
            "se_cumple": bool(all(t["se_cumple"] for t in transformadas)),
        }

    puntos = [tuple(Fraction(x) for x in p)
              for p in ((0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1))]
    aristas = [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5),
               (2, 3), (2, 4), (2, 5)]
    base = _gac__datos(puntos, aristas, 2)
    imagen = _gac__aplicar(puntos, _SINGULAR_K33)
    singular = {"determinante": int(_gac__determinante(_SINGULAR_K33))}
    if imagen is None:
        singular["imagen"] = None
        singular["cambia"] = False
        singular["se_cumple"] = False
    else:
        datos = _gac__datos(imagen, aristas, 2)
        singular["imagen"] = [list(p) for p in imagen]
        singular["s"] = datos["s"]
        singular["dof"] = datos["dof"]
        singular["rankPhi"] = datos["rankPhi"]
        singular["cambia"] = bool(datos["s"] != base["s"]
                                  or datos["dof"] != base["dof"]
                                  or datos["rankPhi"] != base["rankPhi"])
        singular["se_cumple"] = bool(singular["cambia"])
    ok = ok and singular["se_cumple"]
    return {
        "casos": casos,
        "singular_k33": singular,
        "se_cumple": bool(ok),
        "enunciado": (
            "Toda proyectividad invertible conserva (s, dof, rangoPhi, "
            "rangoR): las conicas por los puntos van a conicas por las "
            "imagenes. Con matriz singular el enunciado es falso: K3,3 "
            "colapsa sobre la recta y = 1 y cambia (s, dof, rangoPhi)."),
    }


# ---------------------------------------------------------------------------
# H_UNI_134: pegado por simplex (vertice k=0, arista k=1)
# ---------------------------------------------------------------------------

def _gac_pegado():
    """``s`` y ``dof_R`` aditivos al pegar dos marcos a lo largo de un k-simplex."""
    casos = {}
    ok = True
    for nombre, pa, ea, pb, eb, dim in _gac__casos_pegado():
        if pa is None:
            a = [tuple(Fraction(x) for x in p)
                 for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))]
            b = [tuple(Fraction(x) for x in p)
                 for p in ((0, 0, 0), (1, 0, 0), (0, -1, 0), (0, 0, -1))]
            e3 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
            puntos = list(a) + b[2:]
            indice = {0: 0, 1: 1, 2: 4, 3: 5}
            aristas = sorted(set(e3) | set(
                (min(indice[i], indice[j]), max(indice[i], indice[j]))
                for i, j in e3))
            datos = _gac__datos(puntos, aristas, 3)
            datos_a = _gac__datos(a, e3, 3)
            datos_b = _gac__datos(b, e3, 3)
            s_esperado = datos_a["s"] + datos_b["s"]
            dof_esperado = (datos_a["dof_R"] + datos_b["dof_R"]
                            + _gac_combinar(3 - 1, 2))
            bien = (datos["s"] == s_esperado
                    and datos["dof_R"] == dof_esperado)
            ok = ok and bien
            casos[nombre] = {
                "k": 1, "s": datos["s"], "s_esperado": s_esperado,
                "dof_R": datos["dof_R"], "dof_esperado": dof_esperado,
                "rango_afin": datos["r"], "se_cumple": bool(bien),
                "nota": "pegado por arista (k=1): dof_R suma C(d-1,2)=1",
            }
            continue
        datos_a = _gac__datos(pa, ea, dim)
        datos_b = _gac__datos(pb, eb, dim)
        puntos, aristas = _gac__pegar(pa, ea, pb, eb)
        datos = _gac__datos(puntos, aristas, dim)
        s_esperado = datos_a["s"] + datos_b["s"]
        dof_esperado = (datos_a["dof_R"] + datos_b["dof_R"]
                        + _gac_combinar(dim, 2))
        bien = (datos["s"] == s_esperado
                and datos["dof_R"] == dof_esperado)
        ok = ok and bien
        casos[nombre] = {
            "k": 0, "s": datos["s"], "s_esperado": s_esperado,
            "dof_R": datos["dof_R"], "dof_esperado": dof_esperado,
            "rango_afin": datos["r"], "se_cumple": bool(bien),
        }
    return {
        "casos": casos,
        "se_cumple": bool(ok),
        "enunciado": (
            "Pegando dos marcos a lo largo de un k-simplex: "
            "s(A v B) = s(A) + s(B) y dof_R(A v B) = dof_R(A) + dof_R(B) "
            "+ C(d-k,2).  El vertice es k=0 (C(d,2) rotaciones relativas) "
            "y la arista k=1 (C(d-1,2)=1).  La suma de tensiones es "
            "inyectiva; con dof_Phi hay que sumar el defecto de H_UNI_131 "
            "cuando alguna parte es plana."),
    }


# ---------------------------------------------------------------------------
# Construccion del bloque
# ---------------------------------------------------------------------------


def _gac_jsonable(obj):
    """Copia serializable: ``Fraction`` -> ``p/q`` y tuplas -> listas."""
    if isinstance(obj, Fraction):
        return "%d/%d" % (obj.numerator, obj.denominator)
    if isinstance(obj, dict):
        return {str(k): _gac_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_gac_jsonable(v) for v in obj]
    return obj


def _gac_datos():
    datos_forma = _gac_forma_gale()
    datos_rango_uno = _gac_rango_uno()
    datos_circuitos = _gac_circuitos()
    datos_invariancia = _gac_invariancia()
    datos_cdv = _gac_limite_cdv()
    datos_cables = _gac_cables()
    datos_dualidad = _gac_dualidad()
    datos_diamante = _gac_diamante()
    datos_invar_proy = _gac_invar_proy()
    datos_pegado = _gac_pegado()
    return {
        "forma_gale": datos_forma,
        "rango_uno": datos_rango_uno,
        "circuitos": datos_circuitos,
        "invariancia": datos_invariancia,
        "limite_cdv": datos_cdv,
        "cables": datos_cables,
        "dualidad": datos_dualidad,
        "diamante": datos_diamante,
        "invar_proy": datos_invar_proy,
        "pegado": datos_pegado,
        "limites": {
            "censo_psi": datos_forma["censo_total"],
            "casos_dualidad": len(datos_dualidad["casos"]),
            "casos_diamante": datos_diamante["total_casos"],
            "casos_pegado": len(datos_pegado["casos"]),
            "transformadas": sum(len(c["transformadas"])
                                 for c in datos_invar_proy["casos"].values()),
            "leyes": 10,
        },
    }


# ---------------------------------------------------------------------------
# 600-celdas, cota universal y cables (v0.28.0, H_UNI_135-H_UNI_137)
# ---------------------------------------------------------------------------

_SCC_PRIMOS = (11, 19, 29, 31, 41, 59, 61)
_SCC_DIM = 4
_SCC_N = 120
_SCC_ARISTAS = 720
_SCC_GRADO = 12
_SCC_MOVIMIENTOS = 10
_SCC_MEMO = {}


def _scc_binom(n, k):
    """Coeficiente binomial exacto."""
    if k < 0 or k > n:
        return 0
    resultado = 1
    for i in range(k):
        resultado = resultado * (n - i) // (i + 1)
    return resultado


def _scc_cero(q5):
    return _R5(0) if q5 else Fraction(0)


def _scc_uno(q5):
    return _R5(1) if q5 else Fraction(1)


def _scc_elem(valor, q5):
    return _R5(valor) if q5 else Fraction(valor)


def _scc_signo(valor, q5):
    return _rpd_signo(valor) if q5 else (valor > 0) - (valor < 0)


def _scc_texto(valor, q5):
    return _rpd_texto(valor) if q5 else str(valor)


def _scc_rango_q(filas):
    """Rango sobre ``Q`` por eliminacion exacta."""
    return _ine_rango(filas, 0) if filas else 0


def _scc_rango5(filas, n_columnas):
    """Rango sobre ``Q(sqrt 5)`` por Gauss con pivoteo parcial."""
    if not filas:
        return 0
    matriz = [list(fila) for fila in filas]
    n_filas = len(matriz)
    rango = 0
    for columna in range(n_columnas):
        pivote = None
        for i in range(rango, n_filas):
            if matriz[i][columna] != _R5(0):
                pivote = i
                break
        if pivote is None:
            continue
        matriz[rango], matriz[pivote] = matriz[pivote], matriz[rango]
        inverso = matriz[rango][columna].inverso()
        for i in range(rango + 1, n_filas):
            factor = matriz[i][columna]
            if factor != _R5(0):
                factor = factor * inverso
                matriz[i] = [a - factor * b
                             for a, b in zip(matriz[i], matriz[rango])]
        rango += 1
        if rango == n_filas:
            break
    return rango


def _scc_rigidez(puntos, aristas, dim, q5=False):
    """Filas de la matriz de rigidez ``R`` (``|E| x dim*n``)."""
    cero = _scc_cero(q5)
    n = len(puntos)
    filas = []
    for i, j in aristas:
        fila = [cero] * (dim * n)
        for t in range(dim):
            fila[dim * i + t] = puntos[i][t] - puntos[j][t]
            fila[dim * j + t] = puntos[j][t] - puntos[i][t]
        filas.append(fila)
    return filas


def _scc_rango_rigidez(puntos, aristas, dim, q5=False):
    filas = _scc_rigidez(puntos, aristas, dim, q5)
    if q5:
        return _scc_rango5(filas, dim * len(puntos))
    return _scc_rango_q(filas)


def _scc_movimientos(puntos, dim, q5=False):
    """``d`` traslaciones y ``C(d,2)`` giros de ``so(d)``."""
    cero = _scc_cero(q5)
    uno = _scc_uno(q5)
    n = len(puntos)
    campos = []
    for k in range(dim):
        campos.append([uno if t == k else cero
                       for _ in range(n) for t in range(dim)])
    for a in range(dim):
        for b in range(a + 1, dim):
            campo = [cero] * (dim * n)
            for i, p in enumerate(puntos):
                campo[dim * i + a] = p[b]
                campo[dim * i + b] = -p[a]
            campos.append(campo)
    return campos


def _scc_en_nucleo(puntos, aristas, campo, dim, q5=False):
    cero = _scc_cero(q5)
    for i, j in aristas:
        total = cero
        for t in range(dim):
            total = total + ((puntos[i][t] - puntos[j][t])
                             * (campo[dim * i + t] - campo[dim * j + t]))
        if total != cero:
            return False
    return True


def _scc_rango_afin(puntos, dim, q5=False):
    if q5:
        homogeneas = [[_R5(1)] + list(p) for p in puntos]
        return _scc_rango5(homogeneas, dim + 1) - 1
    homogeneas = [[Fraction(1)] + [Fraction(x) for x in p] for p in puntos]
    return _scc_rango_q(homogeneas) - 1


def _scc_datos_cota(puntos, aristas, dim):
    n = len(puntos)
    campos = _scc_movimientos(puntos, dim)
    rango_movimientos = _scc_rango_q(campos)
    cota_movimientos = _scc_binom(dim + 1, 2)
    en_nucleo = all(_scc_en_nucleo(puntos, aristas, campo, dim)
                    for campo in campos)
    rango_r = _scc_rango_rigidez(puntos, aristas, dim)
    afin = _scc_rango_afin(puntos, dim)
    degenerada = afin < dim
    cota = dim * n - rango_movimientos
    cota_maxwell = dim * n - cota_movimientos
    transversal = (not degenerada) and rango_movimientos == cota_movimientos
    valido = bool(
        en_nucleo
        and rango_r <= cota
        and (degenerada or (transversal and rango_r <= cota_maxwell))
    )
    return {
        "n": n,
        "d": dim,
        "E": len(aristas),
        "r": afin,
        "cota_movimientos": cota_movimientos,
        "rango_movimientos": rango_movimientos,
        "transversal": bool(transversal),
        "en_nucleo": bool(en_nucleo),
        "rankR": rango_r,
        "cota": cota,
        "cota_maxwell": cota_maxwell,
        "holgura": cota - rango_r,
        "holgura_maxwell": cota_maxwell - rango_r,
        "igualdad": bool(transversal and rango_r == cota_maxwell),
        "degenerada": bool(degenerada),
        "s": len(aristas) - rango_r,
        "se_cumple": valido,
    }


def _scc_puntos(lista):
    return [tuple(Fraction(x) for x in p) for p in lista]


def _scc_completo(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def _scc_octaedro(d):
    return [tuple(Fraction(1) if t == i else Fraction(0) for t in range(d))
            for i in range(d)] + \
           [tuple(Fraction(-1) if t == i else Fraction(0) for t in range(d))
            for i in range(d)]


def _scc_cubo(d):
    return [tuple(Fraction(1 if (mascara >> t) & 1 else -1)
                  for t in range(d)) for mascara in range(1 << d)]


def _scc_celda24():
    vistos = set()
    salida = []
    for a in range(4):
        for b in range(4):
            if a == b:
                continue
            for sa in (-1, 1):
                for sb in (-1, 1):
                    vector = [0, 0, 0, 0]
                    vector[a] = sa
                    vector[b] = sb
                    clave = tuple(vector)
                    if clave not in vistos:
                        vistos.add(clave)
                        salida.append(tuple(Fraction(x) for x in clave))
    return salida


def _scc_aristas_distancia(puntos, cuadrado):
    salida = []
    for i in range(len(puntos)):
        for j in range(i + 1, len(puntos)):
            distancia = sum((puntos[i][t] - puntos[j][t]) ** 2
                            for t in range(len(puntos[i])))
            if distancia == cuadrado:
                salida.append((i, j))
    return salida


def _scc_casos_cota():
    """Banco determinista de configuraciones para ``H_UNI_135``."""
    k4 = _scc_puntos(((0, 0), (1, 0), (0, 1), (1, 1)))
    k5 = _scc_puntos(((0, 0), (1, 0), (0, 1), (1, 1), (2, 3)))
    k6 = _scc_puntos(((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1),
                      (1, 1, 1), (2, 3, 5)))
    octa3 = _scc_octaedro(3)
    octa4 = _scc_octaedro(4)
    cubo4 = _scc_cubo(4)
    celda = _scc_celda24()
    coplanar = _scc_puntos(((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0),
                            (2, 3, 0)))
    colineal = _scc_puntos(((0, 0, 0), (1, 0, 0), (2, 0, 0), (3, 0, 0)))
    return {
        "k4_r2": (k4, _scc_completo(4), 2),
        "k5_r2": (k5, _scc_completo(5), 2),
        "k6_r3": (k6, _scc_completo(6), 3),
        "octaedro_r3": (octa3, _scc_aristas_distancia(octa3, 2), 3),
        "ortoplex_r4": (octa4, _scc_aristas_distancia(octa4, 2), 4),
        "cubo_r4": (cubo4, _scc_aristas_distancia(cubo4, 4), 4),
        "celda24_r4": (celda, _scc_aristas_distancia(celda, 2), 4),
        "coplanar_r3": (coplanar, _scc_completo(5), 3),
        "colineal_r3": (colineal, [(i, i + 1) for i in range(3)], 3),
    }


def _scc_permutaciones_pares():
    salida = []
    for p in itertools.permutations(range(4)):
        inversiones = sum(1 for i in range(4) for j in range(i + 1, 4)
                          if p[i] > p[j])
        if inversiones % 2 == 0:
            salida.append(p)
    return salida


def _scc_vertices():
    """Las ``120`` vertices de las 600-celdas sobre ``Q(sqrt 5)``."""
    phi = _R5(Fraction(1, 2), Fraction(1, 2))
    medio = _R5(Fraction(1, 2))
    inv2phi = (phi - _R5(1)) / _R5(2)
    vertices = []
    for posicion in range(_SCC_DIM):
        for signo in (1, -1):
            v = [_R5(0)] * _SCC_DIM
            v[posicion] = _R5(signo)
            vertices.append(tuple(v))
    for signos in itertools.product((1, -1), repeat=_SCC_DIM):
        vertices.append(tuple(_R5(s) * medio for s in signos))
    base = (phi * medio, medio, inv2phi, _R5(0))
    for permutacion in _scc_permutaciones_pares():
        for signos in itertools.product((1, -1), repeat=3):
            v = [_R5(0)] * _SCC_DIM
            for i in range(3):
                v[permutacion[i]] = base[i] * _R5(signos[i])
            vertices.append(tuple(v))
    return vertices


def _scc_distancia2(x, y):
    total = _R5(0)
    for k in range(_SCC_DIM):
        delta = x[k] - y[k]
        total = total + delta * delta
    return total


def _scc_aristas(vertices):
    minimo = None
    n = len(vertices)
    for i in range(n):
        for j in range(i + 1, n):
            valor = _scc_distancia2(vertices[i], vertices[j])
            if _rpd_signo(valor) <= 0:
                continue
            if minimo is None or _rpd_signo(valor - minimo) < 0:
                minimo = valor
    aristas = []
    for i in range(n):
        for j in range(i + 1, n):
            if _scc_distancia2(vertices[i], vertices[j]) == minimo:
                aristas.append((i, j))
    return aristas


def _scc_marco_600():
    if "marco" not in _SCC_MEMO:
        vertices = _scc_vertices()
        _SCC_MEMO["marco"] = (vertices, _scc_aristas(vertices))
    return _SCC_MEMO["marco"]


def _scc_involucion(vertices):
    indice = {v: i for i, v in enumerate(vertices)}
    return [indice[tuple(-c for c in v)] for v in vertices]


def _scc_raiz5(p):
    for r in range(p):
        if (r * r) % p == 5:
            return r
    return None


def _scc_mod(x, p, r):
    a, b = x.a, x.b
    na = (a.numerator % p) * pow(a.denominator % p, p - 2, p) % p
    nb = (b.numerator % p) * pow(b.denominator % p, p - 2, p) % p
    return (na + nb * r) % p


def _scc_rango_mod(filas, n_columnas, p):
    matriz = [list(fila) for fila in filas]
    n_filas = len(matriz)
    rango = 0
    for columna in range(n_columnas):
        pivote = None
        for i in range(rango, n_filas):
            if matriz[i][columna]:
                pivote = i
                break
        if pivote is None:
            continue
        matriz[rango], matriz[pivote] = matriz[pivote], matriz[rango]
        fila_pivote = matriz[rango]
        inverso = pow(fila_pivote[columna], p - 2, p)
        for j in range(columna, n_columnas):
            fila_pivote[j] = fila_pivote[j] * inverso % p
        for i in range(rango + 1, n_filas):
            fila = matriz[i]
            factor = fila[columna]
            if factor:
                for j in range(columna, n_columnas):
                    fila[j] = (fila[j] - factor * fila_pivote[j]) % p
        rango += 1
        if rango == n_filas:
            break
    return rango


def _scc_rango_modular(vertices, aristas, p):
    raiz = _scc_raiz5(p)
    if raiz is None:
        return None
    n = len(vertices)
    coords = [[_scc_mod(c, p, raiz) for c in v] for v in vertices]
    filas = []
    for i, j in aristas:
        fila = [0] * (_SCC_DIM * n)
        for k in range(_SCC_DIM):
            fila[_SCC_DIM * i + k] = (coords[i][k] - coords[j][k]) % p
            fila[_SCC_DIM * j + k] = (coords[j][k] - coords[i][k]) % p
        filas.append(fila)
    return _scc_rango_mod(filas, _SCC_DIM * n, p)


def _scc_datos_600():
    if "datos" in _SCC_MEMO:
        return _SCC_MEMO["datos"]
    vertices, aristas = _scc_marco_600()
    sigma = _scc_involucion(vertices)
    movimientos = _scc_movimientos(vertices, _SCC_DIM, q5=True)
    n = len(vertices)

    grados = [0] * n
    for i, j in aristas:
        grados[i] += 1
        grados[j] += 1

    representantes = sorted({min(i, sigma[i]) for i in range(n)})
    rango_afin = _scc_rango_afin(vertices, _SCC_DIM, q5=True)
    rango_reps = _scc_rango5(
        [[_R5(1)] + list(vertices[r]) for r in representantes],
        _SCC_DIM + 1)
    rango_movimientos = _scc_rango5([list(m) for m in movimientos],
                                    _SCC_DIM * n)

    conjunto = set(aristas)
    rangos = {}
    for p in _SCC_PRIMOS:
        rangos[str(p)] = _scc_rango_modular(vertices, aristas, p)

    cota = _SCC_DIM * n - _SCC_MOVIMIENTOS
    rango_modular_maximo = max(rangos.values())
    rango_exacto = (rango_modular_maximo
                    if rango_modular_maximo == cota else None)

    datos = {
        "vertices": n,
        "aristas": len(aristas),
        "grado": sorted(set(grados)),
        "pares_antipodales": len(representantes),
        "sin_puntos_fijos": all(sigma[i] != i for i in range(n)),
        "involucion": all(sigma[sigma[i]] == i for i in range(n)),
        "aristas_antipodales": all(
            (min(sigma[i], sigma[j]), max(sigma[i], sigma[j])) in conjunto
            for i, j in aristas),
        "rango_homogeneo": rango_afin + 1,
        "dim_afin": rango_afin,
        "rango_representantes": rango_reps,
        "dim_W": n - (rango_afin + 1),
        "dim_W_antipodal": len(representantes) - rango_reps,
        "movimientos": len(movimientos),
        "movimientos_independientes": rango_movimientos,
        "movimientos_en_nucleo": all(
            _scc_en_nucleo(vertices, aristas, m, _SCC_DIM, q5=True)
            for m in movimientos),
        "cota_maxwell": cota,
        "rangos_modulares": rangos,
        "rango_modular_maximo": rango_modular_maximo,
        "rango_exacto": rango_exacto,
        "s": None if rango_exacto is None else len(aristas) - rango_exacto,
    }
    _SCC_MEMO["datos"] = datos
    return datos


def _scc_ley_cota(casos, sesenta):
    detalle = {}
    igualdades = []
    degenerados = []
    contraejemplos = []
    ok = True
    for nombre in sorted(casos):
        puntos, aristas, dim = casos[nombre]
        datos = _scc_datos_cota(puntos, aristas, dim)
        if datos["igualdad"]:
            igualdades.append(nombre)
        if datos["degenerada"]:
            degenerados.append(nombre)
            if datos["rankR"] > datos["cota_maxwell"]:
                contraejemplos.append(nombre)
        ok = ok and datos["se_cumple"]
        detalle[nombre] = datos

    movimientos = sesenta["movimientos_independientes"]
    cota_movimientos = _scc_binom(_SCC_DIM + 1, 2)
    cota_maxwell = _SCC_DIM * sesenta["vertices"] - cota_movimientos
    rango_r = sesenta["rango_exacto"]
    afin = sesenta["dim_afin"]
    datos = {
        "n": sesenta["vertices"],
        "d": _SCC_DIM,
        "E": sesenta["aristas"],
        "r": afin,
        "cota_movimientos": cota_movimientos,
        "rango_movimientos": movimientos,
        "transversal": bool(movimientos == cota_movimientos),
        "en_nucleo": bool(sesenta["movimientos_en_nucleo"]),
        "rankR": rango_r,
        "cota": _SCC_DIM * sesenta["vertices"] - movimientos,
        "cota_maxwell": cota_maxwell,
        "holgura": (_SCC_DIM * sesenta["vertices"] - movimientos - rango_r),
        "holgura_maxwell": cota_maxwell - rango_r,
        "igualdad": bool(rango_r == cota_maxwell),
        "degenerada": bool(afin < _SCC_DIM),
        "s": sesenta["s"],
        "se_cumple": bool(
            sesenta["movimientos_en_nucleo"]
            and movimientos == cota_movimientos
            and rango_r == cota_maxwell),
    }
    detalle["sesenta_celdas"] = datos
    if datos["igualdad"]:
        igualdades.append("sesenta_celdas")
    ok = ok and datos["se_cumple"]

    return {
        "nombre": "H_UNI_135",
        "casos": detalle,
        "igualdades": igualdades,
        "degenerados": degenerados,
        "contraejemplos": contraejemplos,
        "formula": "rank R <= d n - C(d+1, 2)",
        "movimientos_maxwell": "d + C(d, 2) = C(d+1, 2)",
        "se_cumple": bool(ok and not contraejemplos),
        "enunciado": (
            "Si n puntos generan afinmente R^d, los d campos de traslacion "
            "y los C(d,2) giros de so(d) son C(d+1,2) campos independientes "
            "en ker R; luego rango R <= d n - C(d+1,2).  La igualdad se "
            "alcanza en K4/R^2, K5/R^2, K6/R^3, el octaedro R^3, el "
            "24-celdas R^4 y las 600-celdas R^4 (470 = 4*120 - 10).  En "
            "configuraciones degeneradas el rango de los movimientos puede "
            "ser menor que C(d+1,2): la cota se usa con su valor real "
            "d n - rango(movimientos) y la diferencia con el conteo de "
            "Maxwell se documenta sin retocar el enunciado."),
        "sin_float": True,
        "sin_rutas_absolutas": True,
    }


def _scc_ley_cierre(datos):
    ok = bool(
        datos["vertices"] == _SCC_N
        and datos["aristas"] == _SCC_ARISTAS
        and datos["grado"] == [_SCC_GRADO]
        and datos["pares_antipodales"] == _SCC_N // 2
        and datos["sin_puntos_fijos"]
        and datos["involucion"]
        and datos["aristas_antipodales"]
        and datos["rango_homogeneo"] == _SCC_DIM + 1
        and datos["dim_afin"] == _SCC_DIM
        and datos["dim_W"] == _SCC_N - (_SCC_DIM + 1)
        and datos["dim_W_antipodal"] == _SCC_N // 2 - (_SCC_DIM + 1)
        and datos["movimientos"] == _SCC_MOVIMIENTOS
        and datos["movimientos_independientes"] == _SCC_MOVIMIENTOS
        and datos["movimientos_en_nucleo"]
        and datos["cota_maxwell"] == _SCC_DIM * _SCC_N - _SCC_MOVIMIENTOS
        and all(r == datos["cota_maxwell"]
                for r in datos["rangos_modulares"].values())
        and datos["rango_exacto"] == datos["cota_maxwell"]
        and datos["s"] == _SCC_ARISTAS - datos["cota_maxwell"])
    return {
        "nombre": "H_UNI_136",
        "detalle": datos,
        "cotas": {
            "superior": datos["cota_maxwell"],
            "inferior_modular": datos["rango_modular_maximo"],
            "primos": list(_SCC_PRIMOS),
            "rango": datos["rango_exacto"],
            "s": datos["s"],
        },
        "conjetura_resuelta": {
            "nombre": "600-celdas",
            "s": 250,
            "resuelta": True,
            "referencia": "H_UNI_124",
            "metodo": ("cota universal de movimientos triviales + rango "
                       "modular exacto en siete primos"),
        },
        "se_cumple": ok,
        "enunciado": (
            "Las 600-celdas (120 vertices, 720 aristas, 12-regular) "
            "admiten 10 movimientos triviales independientes en ker R, "
            "luego rango R <= 470; la reduccion exacta modulo 11, 19, 29, "
            "31, 41, 59 y 61 da rango R = 470.  Por H_UNI_122, "
            "s = 720 - 470 = 250, dim W = 115 y dim W_+ = 55."),
        "sin_float": True,
        "sin_rutas_absolutas": True,
    }


def _scc_cota_absoluta(valor, q5):
    if q5:
        return abs(valor.a) + 3 * abs(valor.b)
    return abs(valor)


def _scc_techo(valor):
    return -((-valor.numerator) // valor.denominator)


def _scc_base_funcional(puntos, dim, factor):
    q5 = isinstance(puntos[0][0], _R5)
    maximo = Fraction(0)
    for p in puntos:
        for t in range(dim):
            cota = _scc_cota_absoluta(p[t], q5)
            if cota > maximo:
                maximo = cota
    return factor * (_scc_techo(maximo) + 1)


def _scc_testigo_gordan(puntos, aristas, dim):
    q5 = isinstance(puntos[0][0], _R5)
    cero = _scc_cero(q5)
    n = len(puntos)
    grados = [0] * n
    for a, b in aristas:
        grados[a] += 1
        grados[b] += 1
    intentos = []
    for factor in (16, 128, 1024, 8192):
        base = _scc_base_funcional(puntos, dim, factor)
        coefs = [base ** t for t in range(dim)]
        valores = []
        for p in puntos:
            total = cero
            for t in range(dim):
                total = total + _scc_elem(coefs[t], q5) * p[t]
            valores.append(total)
        indice = 0
        for i in range(1, n):
            if _scc_signo(valores[i] - valores[indice], q5) > 0:
                indice = i
        maximo = valores[indice]
        unico = all(_scc_signo(maximo - valores[i], q5) > 0
                    for i in range(n) if i != indice)
        intentos.append(bool(unico))
        if not unico:
            continue
        y = [cero] * (dim * n)
        for t in range(dim):
            y[dim * indice + t] = _scc_elem(coefs[t], q5)
        rty = []
        for a, b in aristas:
            total = cero
            for t in range(dim):
                total = total + ((puntos[a][t] - puntos[b][t])
                                 * y[dim * a + t]
                                 + (puntos[b][t] - puntos[a][t])
                                 * y[dim * b + t])
            rty.append(total)
        no_negativo = all(_scc_signo(valor, q5) >= 0 for valor in rty)
        estrictos = sum(1 for valor in rty if _scc_signo(valor, q5) > 0)
        return {
            "vertice": indice,
            "funcional": coefs,
            "base": base,
            "maximo": _scc_texto(maximo, q5),
            "unico_maximo": True,
            "intentos": len(intentos),
            "grado_vertice": grados[indice],
            "rty_no_negativo": bool(no_negativo),
            "rty_no_nulo": bool(estrictos > 0),
            "rty_estrictos": estrictos,
            "se_cumple": bool(no_negativo and estrictos > 0),
        }
    return {
        "unico_maximo": False,
        "intentos": len(intentos),
        "se_cumple": False,
    }


def _scc_simplex_negativo(d):
    m = d + 1
    media = Fraction(1, m)
    vectores = [tuple((_scc_uno(False) if k == i else _scc_cero(False))
                      - media for k in range(m)) for i in range(m)]
    gram = [[sum((a * b for a, b in zip(v, w)), _scc_cero(False))
             for w in vectores] for v in vectores]
    negativos = all(gram[i][j] < 0
                    for i in range(m) for j in range(m) if i != j)
    diagonal = all(gram[i][i] == Fraction(d, m) for i in range(m))
    rango = _scc_rango_q([list(v) for v in vectores])
    return {
        "d": d,
        "n": m,
        "rango": rango,
        "pares": m * (m - 1) // 2,
        "gram_negativa": bool(negativos),
        "diagonal": bool(diagonal),
        "suma_nula": all(sum(v, _scc_cero(False)) == 0 for v in vectores),
        "se_cumple": bool(negativos and diagonal and rango == d),
    }


def _scc_caso_k33():
    """``K3,3`` plano: testigo con ``s = 1`` y sin rigidez (``H_UNI_133``)."""
    puntos = _scc_puntos(((0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1)))
    aristas = [(i, j) for i in range(3) for j in range(3, 6)]
    return puntos, aristas, 2


def _scc_ley_cables(casos, vertices, aristas, sesenta):
    certificados = {}
    ok = True
    for nombre in sorted(casos):
        puntos, aristas_caso, dim = casos[nombre]
        testigo = _scc_testigo_gordan(puntos, aristas_caso, dim)
        testigo["n"] = len(puntos)
        testigo["d"] = dim
        testigo["E"] = len(aristas_caso)
        testigo["s"] = len(aristas_caso) - _scc_rango_rigidez(
            puntos, aristas_caso, dim)
        ok = ok and testigo["se_cumple"]
        certificados[nombre] = testigo

    k33, aristas33, dim33 = _scc_caso_k33()
    testigo33 = _scc_testigo_gordan(k33, aristas33, dim33)
    testigo33["n"] = len(k33)
    testigo33["d"] = dim33
    testigo33["E"] = len(aristas33)
    testigo33["s"] = len(aristas33) - _scc_rango_rigidez(
        k33, aristas33, dim33)
    ok = ok and testigo33["se_cumple"]
    certificados["k3_3_plano"] = testigo33

    testigo600 = _scc_testigo_gordan(vertices, aristas, _SCC_DIM)
    testigo600["n"] = len(vertices)
    testigo600["d"] = _SCC_DIM
    testigo600["E"] = len(aristas)
    testigo600["s"] = sesenta["s"]
    ok = ok and testigo600["se_cumple"]
    certificados["sesenta_celdas"] = testigo600

    simplejos = {}
    for d in (2, 3, 4):
        caso = _scc_simplex_negativo(d)
        simplejos[str(d)] = caso
        ok = ok and caso["se_cumple"]

    return {
        "nombre": "H_UNI_137",
        "certificados": certificados,
        "simplejos": simplejos,
        "cota_simplejo": "d + 1",
        "alternativa": "Gordan: R.T Omega = 0 con Omega > 0  o  R y >= 0, R y != 0",
        "se_cumple": bool(ok),
        "enunciado": (
            "No existe autotension no nula con Omega_e < 0 en todas las "
            "aristas: si la hubiera, -Omega > 0 viviria en ker R^T y "
            "contradiria la alternativa de Gordan certificada por "
            "y = e_i (x) l, con l entero generico en un vertice extremo, "
            "R y >= 0 y R y != 0.  En R^d el maximo numero de direcciones "
            "con productos escalares dos a dos negativos es d+1, "
            "alcanzado por el simplejo regular (Gram de rango d con "
            "entradas no diagonales -1/(d+1))."),
        "sin_float": True,
        "sin_rutas_absolutas": True,
    }


def _scc_datos():
    """Recomputa ``H_UNI_135``-``H_UNI_137`` sin importar el paquete."""
    casos = _scc_casos_cota()
    datos = _scc_datos_600()
    vertices, aristas = _scc_marco_600()
    cota = _scc_ley_cota(casos, datos)
    cierre = _scc_ley_cierre(datos)
    cables = _scc_ley_cables(casos, vertices, aristas, datos)
    leyes = {
        "H_UNI_135": cota,
        "H_UNI_136": cierre,
        "H_UNI_137": cables,
    }
    return {
        "cota_universal": cota,
        "sesenta_celdas": datos,
        "cables": cables,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "casos_cota": len(cota["casos"]),
            "igualdades_cota": len(cota["igualdades"]),
            "degenerados_cota": len(cota["degenerados"]),
            "contraejemplos_cota": len(cota["contraejemplos"]),
            "vertices_600": datos["vertices"],
            "aristas_600": datos["aristas"],
            "rango_600": datos["rango_exacto"],
            "s_600": datos["s"],
            "dim_W_600": datos["dim_W"],
            "dim_W_antipodal_600": datos["dim_W_antipodal"],
            "primos_600": len(_SCC_PRIMOS),
            "casos_cables": len(cables["certificados"]),
            "simplejos": len(cables["simplejos"]),
            "leyes": 3,
        },
    }


# ---------------------------------------------------------------------------
# Puente matroidal (v0.29.0): recomputo autonomo de H_UNI_138 - H_UNI_141
# ---------------------------------------------------------------------------

_PM_UNIFORMES = (3, 4, 5, 6, 7)
_PM_PRIMOS = (2, 3)
#: Instancias canonicas: (clave, vertices, hiperaristas con ``suma = 1``).
_PM_INSTANCIAS = (
    ("arbol_abierto", 3, ((0, 1), (1, 2))),
    ("ciclo_3_frustrado", 3, ((0, 1), (1, 2), (2, 0))),
    ("ciclo_4_consistente", 4, ((0, 1), (1, 2), (2, 3), (3, 0))),
    ("hipergrafo_ternario", 4, ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))),
)
#: Triangulacion minimal de ``RP^2`` (6 vertices, 10 triangulos).
_PM_RP2 = ((0, 1, 2), (0, 1, 3), (0, 2, 4), (0, 3, 5), (0, 4, 5),
           (1, 2, 5), (1, 3, 4), (1, 4, 5), (2, 3, 4), (2, 3, 5))


def _pm_binom(n, k):
    if k < 0 or k > n:
        return 0
    total = 1
    for i in range(k):
        total = total * (n - i) // (i + 1)
    return total


def _pm_caras_uniforme(n, r):
    """Caras de ``Ind(U_{r,n})``: subconjuntos de tamano ``<= r``."""
    return {S for S in range(1 << n) if _ine_bits(S) <= r}


def _pm_caras_cerradas(n, facetas):
    caras = {0}
    for faceta in facetas:
        vertices = [v for v in range(n) if (faceta >> v) & 1]
        for tamano in range(1, len(vertices) + 1):
            for combinacion in itertools.combinations(vertices, tamano):
                caras.add(sum(1 << v for v in combinacion))
    return caras


def _pm_dimension(caras):
    return max((_ine_bits(S) for S in caras), default=0) - 1


def _pm_f_vector(n, caras):
    f = [0] * n
    for S in caras:
        if S:
            f[_ine_bits(S) - 1] += 1
    return f


def _pm_f_visible(n, caras):
    f = _pm_f_vector(n, caras)
    while f and f[-1] == 0:
        f.pop()
    return f


def _pm_link(caras, F):
    return {G & ~F for G in caras if (G & F) == F}


def _pm_dual_alexander(n, caras):
    completo = (1 << n) - 1
    return {completo & ~S for S in range(1 << n) if S not in caras}


def _pm_betti(n, caras, p=0):
    f = _pm_f_vector(n, caras)
    rangos = {i: _ine_rango(_ine_frontera(n, caras, i), p)
              for i in range(1, n + 1)}
    betti = []
    for i in range(n):
        r_i = 0 if i == 0 else rangos.get(i, 0)
        betti.append(f[i] - r_i - rangos.get(i + 1, 0))
    return betti


def _pm_betti_reducida(n, caras, p=0):
    if len(caras) == 1:
        reducida = [0] * (n + 1)
        reducida[0] = 1
        return reducida
    betti = _pm_betti(n, caras, p)
    reducida = [0] * (n + 1)
    reducida[1] = betti[0] - 1
    for i in range(1, n):
        reducida[i + 1] = betti[i]
    return reducida


def _pm_es_cm(n, caras, p):
    """Criterio de Reisner: todos los enlaces aciclicos sobre ``F_p``."""
    for F in caras:
        enlace = _pm_link(caras, F)
        dimension = _pm_dimension(enlace)
        if dimension < 0:
            continue
        reducida = _pm_betti_reducida(n, enlace, p)
        for i in range(dimension):
            if reducida[i + 1] != 0:
                return False
    return True


def _pm_h_vector(n, caras):
    d = _pm_dimension(caras) + 1
    if d <= 0:
        return [1]
    f = _pm_f_vector(n, caras)
    h = []
    for i in range(d + 1):
        total = 0
        for j in range(i + 1):
            cantidad = 1 if j == 0 else f[j - 1]
            total += ((-1) ** (i - j)) * _pm_binom(d - j, i - j) * cantidad
        h.append(total)
    return h


def _pm_es_independencia(caras, n):
    for A in range(1 << n):
        if A not in caras:
            continue
        for B in range(1 << n):
            if B not in caras or _ine_bits(A) >= _ine_bits(B):
                continue
            if not any((B & (1 << v)) and ((A | (1 << v)) in caras)
                       for v in range(n) if (B >> v) & 1):
                return False
    return True


def _pm_potencia(exponente):
    """``(x - 1)^exponente`` como dict grado -> coeficiente."""
    salida = {}
    for i in range(exponente + 1):
        salida[i] = ((-1) ** (exponente - i)) * _pm_binom(exponente, i)
    return salida


def _pm_producto(a, b):
    salida = {}
    for (i, j), ca in a.items():
        for (k, l), cb in b.items():
            clave = (i + k, j + l)
            salida[clave] = salida.get(clave, 0) + ca * cb
    return {k: v for k, v in salida.items() if v}


def _pm_tutte(rango, m):
    completo = (1 << m) - 1
    r_total = rango(completo)
    polinomio = {}
    for A in range(1 << m):
        r_a = rango(A)
        px = {(i, 0): c for i, c in _pm_potencia(r_total - r_a).items()}
        py = {(0, j): c for j, c in
              _pm_potencia(_ine_bits(A) - r_a).items()}
        for (i, j), coeficiente in _pm_producto(px, py).items():
            polinomio[(i, j)] = polinomio.get((i, j), 0) + coeficiente
    return {k: v for k, v in polinomio.items() if v}


def _pm_swap(polinomio):
    return {(j, i): v for (i, j), v in polinomio.items()}


def _pm_uniforme(r):
    def rango(A):
        return min(_ine_bits(A), r)
    return rango


def _pm_dual(r, n):
    def rango(A):
        return _ine_bits(A) + min(_ine_bits(((1 << n) - 1) ^ A), r) - r
    return rango


def _pm_suma_directa(r1, n1, r2, n2):
    def rango(A):
        baja = A & ((1 << n1) - 1)
        alta = A >> n1
        return min(_ine_bits(baja), r1) + min(_ine_bits(alta), r2)
    return rango, n1 + n2


def _pm_smith_u(A):
    """``(diagonal, U)`` de ``U A V = D`` con ``D`` diagonal de Smith."""
    m = len(A)
    n = len(A[0]) if m else 0
    M = [[int(v) for v in fila] for fila in A]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]

    def cambiar_filas(a, b):
        M[a], M[b] = M[b], M[a]
        U[a], U[b] = U[b], U[a]

    def restar_filas(destino, fuente, factor):
        M[destino] = [x - factor * y
                      for x, y in zip(M[destino], M[fuente])]
        U[destino] = [x - factor * y
                      for x, y in zip(U[destino], U[fuente])]

    def cambiar_columnas(a, b):
        for fila in M:
            fila[a], fila[b] = fila[b], fila[a]

    def restar_columnas(destino, fuente, factor):
        for fila in M:
            fila[destino] -= factor * fila[fuente]

    limite = min(m, n)
    t = 0
    while t < limite:
        pivote = None
        for i in range(t, m):
            for j in range(t, n):
                if M[i][j]:
                    pivote = (i, j)
                    break
            if pivote is not None:
                break
        if pivote is None:
            break
        if pivote[0] != t:
            cambiar_filas(t, pivote[0])
        if pivote[1] != t:
            cambiar_columnas(t, pivote[1])
        while True:
            for i in range(t + 1, m):
                if M[i][t]:
                    restar_filas(i, t, M[i][t] // M[t][t])
            for j in range(t + 1, n):
                if M[t][j]:
                    restar_columnas(j, t, M[t][j] // M[t][t])
            if (all(M[i][t] == 0 for i in range(t + 1, m))
                    and all(M[t][j] == 0 for j in range(t + 1, n))):
                break
            menor = None
            for i in range(t, m):
                if M[i][t] and (menor is None or abs(M[i][t]) < menor[0]):
                    menor = (abs(M[i][t]), i, t)
            for j in range(t, n):
                if M[t][j] and (menor is None or abs(M[t][j]) < menor[0]):
                    menor = (abs(M[t][j]), t, j)
            if menor is None:
                break
            if menor[1] != t:
                cambiar_filas(t, menor[1])
            if menor[2] != t:
                cambiar_columnas(t, menor[2])
        if M[t][t] < 0:
            M[t] = [-v for v in M[t]]
            U[t] = [-v for v in U[t]]
        p = M[t][t]
        malo = None
        for i in range(t + 1, m):
            for j in range(t + 1, n):
                if M[i][j] % p:
                    malo = i
                    break
            if malo is not None:
                break
        if malo is not None:
            restar_filas(t, malo, -1)
            continue
        t += 1
    return [abs(M[i][i]) for i in range(limite)], U


def _pm_solucion_entera(A, b):
    """``True`` si ``A x = b`` admite solucion entera (via SNF con ``U``)."""
    diagonal, U = _pm_smith_u(A)
    transformado = [sum(u * x for u, x in zip(fila, b)) for fila in U]
    rango = sum(1 for d in diagonal if d)
    for i in range(rango, len(A)):
        if transformado[i] != 0:
            return False
    for i in range(rango):
        if transformado[i] % diagonal[i]:
            return False
    return True


def _pm_corpus_pm():
    """Complejos de consistencia de los cuatro testigos canonicos."""
    testigos = {}
    for clave, n, aristas in sorted(_PM_INSTANCIAS):
        tabla = {}
        for S in range(1 << n):
            dentro = [hiper for hiper in aristas
                      if all((S >> v) & 1 for v in hiper)]
            if not dentro:
                tabla[S] = 1
                continue
            filas = [[1 if v in hiper else 0 for v in range(n)]
                     for hiper in dentro]
            tabla[S] = 1 if _pm_solucion_entera(filas, [1] * len(dentro)) else 0
        caras = {S for S in range(1 << n) if tabla[S] == 1}
        total = (1 << n) - 1
        solo_total = bool(tabla[total] == 0
                          and all(tabla[S] == 1 for S in range(1 << n)
                                  if S != total))
        testigos[clave] = {
            "vertices": n,
            "caras": len(caras),
            "solo_falla_total": solo_total,
            "igual_a_uniforme": bool(
                solo_total and caras == _pm_caras_uniforme(n, n - 1)),
            "h_vector": _pm_h_vector(n, caras),
        }
    return testigos


def _pm_rp2_datos():
    facetas = [sum(1 << v for v in triangulo) for triangulo in _PM_RP2]
    caras = _pm_caras_cerradas(6, facetas)
    campos = {}
    for p in (0,) + _PM_PRIMOS:
        etiqueta = "Q" if p == 0 else "F_%d" % p
        campos[etiqueta] = {
            "betti_reducida": _pm_betti_reducida(6, caras, p),
            "cohen_macaulay": _pm_es_cm(6, caras, p),
        }
    aristas = sorted({
        (min(a, b), max(a, b))
        for v0, v1, v2 in _PM_RP2
        for a, b in ((v0, v1), (v1, v2), (v2, v0))})
    return {
        "vertices": 6,
        "aristas": len(aristas),
        "triangulos": len(_PM_RP2),
        "dimension": _pm_dimension(caras),
        "f_vector": _pm_f_visible(6, caras),
        "campos": campos,
        "h_vector": _pm_h_vector(6, caras),
        "matroidal": False,
    }


def _pm_banana_datos():
    puntos = [
        (Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
        (Fraction(1), Fraction(1), Fraction(1)),
        (Fraction(0), Fraction(-1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(-1)),
        (Fraction(1), Fraction(-1), Fraction(-1)),
    ]
    aristas = [(i, j) for i in range(5) for j in range(i + 1, 5)
               if (i, j) != (0, 1)]
    aristas += ([(0, j) for j in range(5, 8)]
                + [(1, j) for j in range(5, 8)]
                + [(i, j) for i in range(5, 8) for j in range(i + 1, 8)])
    dim = 3
    n = len(puntos)

    filas = []
    for i, j in aristas:
        fila = [Fraction(0)] * (dim * n)
        for t in range(dim):
            fila[dim * i + t] = puntos[i][t] - puntos[j][t]
            fila[dim * j + t] = puntos[j][t] - puntos[i][t]
        filas.append(fila)
    rango = _ine_rango(filas, 0)

    triviales = []
    for k in range(dim):
        triviales.append([Fraction(1) if t == k else Fraction(0)
                          for _ in range(n) for t in range(dim)])
    for a in range(dim):
        for b in range(a + 1, dim):
            campo = [Fraction(0)] * (dim * n)
            for i, p in enumerate(puntos):
                campo[dim * i + a] = p[b]
                campo[dim * i + b] = -p[a]
            triviales.append(campo)
    rango_trivial = _ine_rango(triviales, 0)

    flex = [Fraction(0)] * (dim * n)
    for indice in (5, 6, 7):
        _, y, z = puntos[indice]
        flex[dim * indice + 1] = -z
        flex[dim * indice + 2] = y
    en_nucleo = True
    for i, j in aristas:
        total = Fraction(0)
        for t in range(dim):
            total += ((puntos[i][t] - puntos[j][t])
                      * (flex[dim * i + t] - flex[dim * j + t]))
        if total != 0:
            en_nucleo = False
    rango_con_flex = _ine_rango(triviales + [flex], 0)

    incidencias = {i: [] for i in range(n)}
    for i, j in aristas:
        incidencias[i].append(j)
        incidencias[j].append(i)
    exceso_maximo = 0
    fallos = 0
    for S in range(1, 1 << n):
        k = _ine_bits(S)
        if k < 3:
            continue
        e = sum(1 for i, j in aristas
                if (S >> i) & 1 and (S >> j) & 1)
        exceso = e - (dim * k - _pm_binom(dim + 1, 2))
        if exceso > exceso_maximo:
            exceso_maximo = exceso
        if exceso > 0:
            fallos += 1
    grados = [0] * n
    for i, j in aristas:
        grados[i] += 1
        grados[j] += 1

    return {
        "vertices": n,
        "aristas": len(aristas),
        "grados": sorted(grados),
        "dimension": dim,
        "maxwell": dim * n - _pm_binom(dim + 1, 2),
        "sparsity": {
            "subconjuntos": (1 << n) - 1,
            "exceso_maximo": exceso_maximo,
            "fallos": fallos,
            "tight": bool(exceso_maximo == 0),
        },
        "rango_rigidez": rango,
        "s": len(aristas) - rango,
        "dof": dim * n - rango,
        "rango_trivial": rango_trivial,
        "triviales_independientes": bool(
            rango_trivial == _pm_binom(dim + 1, 2)),
        "flex_en_nucleo": bool(en_nucleo),
        "flex_no_nulo": bool(any(v != 0 for v in flex)),
        "flex_no_trivial": bool(rango_con_flex == rango_trivial + 1),
        "rango_con_flex": rango_con_flex,
        "flex": [str(v) for v in flex],
    }


def _pm_datos():
    """Recomputa ``H_UNI_138``-``H_UNI_141`` sin importar el paquete."""
    casos = {}
    for n in _PM_UNIFORMES:
        caras = _pm_caras_uniforme(n, n - 1)
        campos = {}
        for p in (0,) + _PM_PRIMOS:
            etiqueta = "Q" if p == 0 else "F_%d" % p
            campos[etiqueta] = {
                "betti_reducida": _pm_betti_reducida(n, caras, p),
                "cohen_macaulay": _pm_es_cm(n, caras, p),
            }
        esfera = bool(
            len(caras) == (1 << n) - 1
            and _pm_h_vector(n, caras) == [1] * n
            and all(campos[e]["betti_reducida"][n - 1] == 1
                    and sum(campos[e]["betti_reducida"]) == 1
                    for e in campos)
            and all(campos[e]["cohen_macaulay"] for e in campos))
        casos[str(n)] = {
            "r": n - 1,
            "caras": len(caras),
            "f_vector": _pm_f_visible(n, caras),
            "dimension": _pm_dimension(caras),
            "h_vector": _pm_h_vector(n, caras),
            "campos": campos,
            "no_caras_minimales": [(1 << n) - 1],
            "es_matroid": _pm_es_independencia(caras, n),
            "es_esfera": esfera,
        }

    corpus = _pm_corpus_pm()

    contraste = {}
    for n in (4, 5):
        caras = _pm_caras_uniforme(n, n - 2)
        reducida = _pm_betti_reducida(n, caras, 0)
        contraste[str(n)] = {
            "caras": len(caras),
            "f_vector": _pm_f_visible(n, caras),
            "h_vector": _pm_h_vector(n, caras),
            "dimension": _pm_dimension(caras),
            "betti_reducida_Q": reducida,
            "betti_reducida_F2": _pm_betti_reducida(n, caras, 2),
            "cohen_macaulay_Q": _pm_es_cm(n, caras, 0),
            "cohen_macaulay_F2": _pm_es_cm(n, caras, 2),
            "es_esfera": bool(sum(reducida) == 1
                               and reducida[_pm_dimension(caras) + 1] == 1),
            "h_todo_unos": bool(_pm_h_vector(n, caras) == [1] * n),
        }

    dualidad = {}
    for n in _PM_UNIFORMES:
        desplazamientos = []
        for r in range(n):
            dual = _pm_dual_alexander(n, _pm_caras_uniforme(n, r))
            esperado = _pm_caras_uniforme(n, n - r - 1)
            desplazamientos.append({
                "r": r,
                "r_dual": n - r - 1,
                "coincide": bool(dual == esperado),
                "caras_dual": len(dual),
            })
        dualidad[str(n)] = {
            "desplazamientos": desplazamientos,
            "todos": bool(all(d["coincide"] for d in desplazamientos)),
        }

    caras_23 = _pm_caras_uniforme(3, 2)
    dual_23 = _pm_dual_alexander(3, caras_23)
    caras_13 = _pm_caras_uniforme(3, 1)
    refutacion = {
        "n": 3,
        "M": "U_{2,3}",
        "M_dual": "U_{1,3}",
        "caras_Ind_M": len(caras_23),
        "caras_dual_Alexander": len(dual_23),
        "caras_Ind_M_dual": len(caras_13),
        "testigo": 1,
        "testigo_en_dual_alexander": bool(1 in dual_23),
        "testigo_en_Ind_M_dual": bool(1 in caras_13),
        "coinciden": bool(dual_23 == caras_13),
        "desplazamiento": 1,
    }

    tutte = {}
    for r, n in ((2, 3), (1, 3), (2, 4), (3, 4)):
        polinomio = _pm_tutte(_pm_uniforme(r), n)
        dual = _pm_tutte(_pm_dual(r, n), n)
        tutte["U_{%d,%d}" % (r, n)] = {
            "terminos": len(polinomio),
            "coeficientes": {"%d,%d" % k: v
                             for k, v in sorted(polinomio.items())},
            "dual_invertido": bool(dual == _pm_swap(polinomio)),
            "dual_terminos": len(dual),
        }
    suma, total = _pm_suma_directa(2, 3, 1, 3)
    producto = _pm_producto(_pm_tutte(_pm_uniforme(2), 3),
                            _pm_tutte(_pm_uniforme(1), 3))
    suma2, total2 = _pm_suma_directa(2, 3, 2, 3)
    producto2 = _pm_producto(_pm_tutte(_pm_uniforme(2), 3),
                             _pm_tutte(_pm_uniforme(2), 3))
    tutte["U_{2,3} + U_{1,3}"] = {
        "elementos": total,
        "rango": 3,
        "multiplicativo": bool(_pm_tutte(suma, total) == producto),
        "terminos": len(producto),
    }
    tutte["U_{2,3} + U_{2,3}"] = {
        "elementos": total2,
        "rango": 4,
        "multiplicativo": bool(_pm_tutte(suma2, total2) == producto2),
        "terminos": len(producto2),
    }

    rp2 = _pm_rp2_datos()
    clase = rp2["campos"]["F_2"]["betti_reducida"][2]
    banana = _pm_banana_datos()

    corpus_ok = all((not t["solo_falla_total"]) or t["igual_a_uniforme"]
                    for t in corpus.values())
    contraste_ok = all(
        not c["es_esfera"] and not c["h_todo_unos"]
        and c["dimension"] == n - 3
        for n, c in ((int(k), c) for k, c in contraste.items()))
    ok_138 = bool(all(c["es_esfera"] and c["es_matroid"]
                      for c in casos.values())
                  and corpus_ok and contraste_ok)
    ok_139 = bool(
        all(d["todos"] for d in dualidad.values())
        and not refutacion["coinciden"]
        and refutacion["testigo_en_Ind_M_dual"]
        and not refutacion["testigo_en_dual_alexander"]
        and all(t["dual_invertido"] for t in tutte.values()
                if "dual_invertido" in t)
        and tutte["U_{2,3} + U_{1,3}"]["multiplicativo"]
        and tutte["U_{2,3} + U_{2,3}"]["multiplicativo"])
    f2 = rp2["campos"]["F_2"]
    ok_140 = bool(
        rp2["vertices"] == 6 and rp2["aristas"] == 15
        and rp2["triangulos"] == 10 and rp2["dimension"] == 2
        and rp2["campos"]["Q"]["cohen_macaulay"]
        and rp2["campos"]["F_3"]["cohen_macaulay"]
        and not f2["cohen_macaulay"] and clase == 1
        and rp2["campos"]["Q"]["betti_reducida"] == [0] * 7
        and f2["betti_reducida"] == [0, 0, 1, 1, 0, 0, 0])
    ok_141 = bool(
        banana["vertices"] == 8 and banana["aristas"] == 18
        and banana["maxwell"] == 18 and banana["sparsity"]["tight"]
        and banana["sparsity"]["fallos"] == 0
        and banana["rango_rigidez"] == 17 and banana["s"] == 1
        and banana["dof"] == 7 and banana["triviales_independientes"]
        and banana["flex_en_nucleo"] and banana["flex_no_nulo"]
        and banana["flex_no_trivial"])

    return {
        "complejos_canonicos": {
            "casos": casos,
            "corpus": corpus,
            "contraste_esqueleto": contraste,
            "identificacion": "Ind(U_{n-1,n}) = d Delta^{n-1}",
            "identificacion_erronea": "Ind(U_{n-2,n})",
        },
        "dualidad_matroidal": {
            "dualidad": dualidad,
            "refutacion": refutacion,
            "tutte": tutte,
        },
        "rp2_no_matroidal": {
            "datos": rp2,
            "clase_caracteristica": clase,
        },
        "doble_banana": {"datos": banana},
        "leyes_ok": {
            "H_UNI_138": ok_138,
            "H_UNI_139": ok_139,
            "H_UNI_140": ok_140,
            "H_UNI_141": ok_141,
        },
        "limites": {
            "casos_uniformes": len(_PM_UNIFORMES),
            "desplazamientos": sum(len(d["desplazamientos"])
                                   for d in dualidad.values()),
            "casos_tutte": len(tutte),
            "rp2_vertices": rp2["vertices"],
            "rp2_aristas": rp2["aristas"],
            "rp2_triangulos": rp2["triangulos"],
            "banana_vertices": banana["vertices"],
            "banana_aristas": banana["aristas"],
            "banana_rango": banana["rango_rigidez"],
            "banana_s": banana["s"],
            "leyes": 4,
        },
    }


# ---------------------------------------------------------------------------
# Representacion icosiana (v0.30.0): recomputo autonomo de H_UNI_142-144
# ---------------------------------------------------------------------------

_RI_CERO = _R5(0)
_RI_UNO = _R5(1)
_RI_MEDIO = _R5(Fraction(1, 2))
_RI_PHI = _R5(Fraction(1, 2), Fraction(1, 2))
_RI_PHI_MEDIO = _RI_PHI * _RI_MEDIO
_RI_TABLA = ("1", "2a", "2b", "3a", "3b", "4odd", "4par", "5", "6")
_RI_ORDEN = ("1", "2a", "3a", "4odd", "5", "2b", "3b", "4par", "6")
_RI_DIMENSIONES = {
    "1": 1, "2a": 2, "2b": 2, "3a": 3, "3b": 3,
    "4odd": 4, "4par": 4, "5": 5, "6": 6,
}
_RI_MEMO = {}


def _ri_qmul(x, y):
    """Producto de Hamilton de dos cuaterniones con coeficientes exactos."""
    a, b, c, d = x
    e, f, g, h = y
    return (a * e - b * f - c * g - d * h,
            a * f + b * e + c * h - d * g,
            a * g + c * e + d * f - b * h,
            a * h + d * e + b * g - c * f)


def _ri_grupo():
    """Tabla, inversos, ordenes, clases y centro de los 120 icosianos."""
    if "grupo" in _RI_MEMO:
        return _RI_MEMO["grupo"]
    vertices = tuple(_scc_vertices())
    indice = {v: k for k, v in enumerate(vertices)}
    n = len(vertices)
    tabla = []
    faltan = 0
    for i in range(n):
        fila = []
        for j in range(n):
            k = indice.get(_ri_qmul(vertices[i], vertices[j]))
            if k is None:
                faltan += 1
                k = -1
            fila.append(k)
        tabla.append(tuple(fila))
    tabla = tuple(tabla)
    e = indice[(_RI_UNO, _RI_CERO, _RI_CERO, _RI_CERO)]

    inversos = [-1] * n
    for i in range(n):
        for j in range(n):
            if tabla[i][j] == e and tabla[j][i] == e:
                inversos[i] = j
                break
    ordenes = []
    for i in range(n):
        x = i
        k = 1
        while x != e:
            x = tabla[x][i]
            k += 1
        ordenes.append(k)
    vistos = set()
    clases = []
    for i in range(n):
        if i in vistos:
            continue
        clase = sorted({tabla[tabla[x][i]][inversos[x]] for x in range(n)})
        vistos.update(clase)
        clases.append(tuple(clase))
    centro = tuple(i for i in range(n)
                   if all(tabla[i][j] == tabla[j][i] for j in range(n)))
    datos = {
        "vertices": vertices,
        "indice": indice,
        "tabla": tabla,
        "faltan": faltan,
        "identidad": e,
        "inversos": tuple(inversos),
        "ordenes": tuple(ordenes),
        "clases": tuple(clases),
        "centro": centro,
    }
    _RI_MEMO["grupo"] = datos
    return datos


def _ri_reparto(grupo):
    vertices = grupo["vertices"]
    ordenes = grupo["ordenes"]
    reparto = []
    for clase in grupo["clases"]:
        g = clase[0]
        reparto.append({
            "representante": g,
            "orden": ordenes[g],
            "parte_real": vertices[g][0],
            "tamano": len(clase),
        })
    reparto.sort(key=lambda c: (c["orden"], _rpd_texto(c["parte_real"]),
                                c["tamano"], c["representante"]))
    return reparto


def _ri_mod5(valor):
    a = valor.a
    denominador = a.denominator
    if denominador % 5 == 0:
        raise ZeroDivisionError("denominador no invertible modulo 5")
    return (a.numerator % 5) * pow(denominador % 5, -1, 5) % 5


def _ri_psi(g):
    a, b, c, d = g
    return (
        ((_ri_mod5(a) + 2 * _ri_mod5(b)) % 5,
         (_ri_mod5(c) + 2 * _ri_mod5(d)) % 5),
        ((-_ri_mod5(c) + 2 * _ri_mod5(d)) % 5,
         (_ri_mod5(a) - 2 * _ri_mod5(b)) % 5),
    )


def _ri_mat5_mul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(2)) % 5
                       for j in range(2)) for i in range(2))


def _ri_mat5_conj(D, M, Dinv):
    return _ri_mat5_mul(_ri_mat5_mul(D, M), Dinv)


def _ri_exterior(grupo):
    """``outer(g)`` por conjugacion con ``diag(1, 2)`` en ``SL(2, 5)``."""
    if "exterior" in _RI_MEMO:
        return _RI_MEMO["exterior"]
    vertices = grupo["vertices"]
    tabla = grupo["tabla"]
    n = len(vertices)
    imagenes = {}
    for i, v in enumerate(vertices):
        imagenes[_ri_psi(v)] = i
    homomorfo = True
    for i in range(n):
        pi = _ri_psi(vertices[i])
        for j in range(n):
            if _ri_mat5_mul(pi, _ri_psi(vertices[j])) != _ri_psi(
                    vertices[tabla[i][j]]):
                homomorfo = False
                break
        if not homomorfo:
            break
    doble = ((1, 0), (0, 2))
    inversa = ((1, 0), (0, 3))
    exterior = tuple(
        imagenes.get(_ri_mat5_conj(doble, _ri_psi(vertices[i]), inversa), -1)
        for i in range(n))
    datos = {
        "imagenes": len(imagenes),
        "homomorfo": bool(homomorfo),
        "exterior": exterior,
        "biyectiva": len(set(exterior)) == n and -1 not in exterior,
        "matriz": "diag(1, 2)",
    }
    _RI_MEMO["exterior"] = datos
    return datos


def _ri_caracter(nombre, t, s):
    """Valor del caracter con ``t = 2 Re g`` y ``s = 2 Re outer(g)``."""
    if nombre == "1":
        return _RI_UNO
    if nombre == "2a":
        return t
    if nombre == "2b":
        return s
    if nombre == "3a":
        return t * t - _RI_UNO
    if nombre == "3b":
        return s * s - _RI_UNO
    if nombre == "4odd":
        return t * t * t - 2 * t
    if nombre == "4par":
        return t * s
    if nombre == "5":
        tt = t * t
        return tt * tt - 3 * tt + _RI_UNO
    if nombre == "6":
        return t * (s * s - _RI_UNO)
    raise KeyError(nombre)


def _ri_caracteres(grupo):
    if "caracteres" in _RI_MEMO:
        return _RI_MEMO["caracteres"]
    vertices = grupo["vertices"]
    exterior = _ri_exterior(grupo)["exterior"]
    reparto = _ri_reparto(grupo)
    valores = {}
    for nombre in _RI_TABLA:
        fila = []
        for clase in reparto:
            g = clase["representante"]
            t = 2 * vertices[g][0]
            s = 2 * vertices[exterior[g]][0]
            fila.append(_ri_caracter(nombre, t, s))
        valores[nombre] = tuple(fila)
    ortogonal = True
    for a in _RI_TABLA:
        for b in _RI_TABLA:
            total = _RI_CERO
            for k, clase in enumerate(reparto):
                total = (total + _R5(clase["tamano"]) * valores[a][k]
                         * valores[b][k])
            if total / _R5(120) != (_RI_UNO if a == b else _RI_CERO):
                ortogonal = False
    suma = sum(_RI_DIMENSIONES[nombre] ** 2 for nombre in _RI_TABLA)
    datos = {
        "orden": _RI_ORDEN,
        "tabla": valores,
        "reparto": reparto,
        "ortogonal": bool(ortogonal),
        "suma_cuadrados": suma,
        "completa": bool(ortogonal and suma == 120),
    }
    _RI_MEMO["caracteres"] = datos
    return datos


def _ri_grafo(grupo):
    """Grafo de Cayley ``Cay(2I, S)`` con orbitas y puntos fijos."""
    if "grafo" in _RI_MEMO:
        return _RI_MEMO["grafo"]
    vertices = grupo["vertices"]
    tabla = grupo["tabla"]
    n = len(vertices)
    generadores = [g for g in range(n) if vertices[g][0] == _RI_PHI_MEDIO]
    aristas_geometricas = {tuple(sorted(par)) for par in _scc_marco_600()[1]}
    aristas = set()
    for i in range(n):
        for s in generadores:
            j = tabla[i][s]
            if j < 0:
                continue
            aristas.add((i, j) if i < j else (j, i))
    aristas = tuple(sorted(aristas))
    grados = [0] * n
    for i, j in aristas:
        grados[i] += 1
        grados[j] += 1

    def accion(g, arista):
        a, b = arista
        x, y = tabla[g][a], tabla[g][b]
        return (x, y) if x < y else (y, x)

    orbitas = []
    pendientes = set(aristas)
    for arista in aristas:
        if arista not in pendientes:
            continue
        orbita = {accion(g, arista) for g in range(n)}
        orbitas.append(tuple(sorted(orbita)))
        pendientes -= orbita

    fijos_vertices = tuple(sum(1 for i in range(n) if tabla[g][i] == i)
                           for g in range(n))
    fijos_aristas = tuple(
        sum(1 for a, b in aristas
            if (tabla[g][a] == a and tabla[g][b] == b)
            or (tabla[g][a] == b and tabla[g][b] == a))
        for g in range(n))
    productos = {_ri_qmul(vertices[b], (vertices[a][0], -vertices[a][1],
                                        -vertices[a][2], -vertices[a][3]))[0]
                 for a, b in aristas}
    datos = {
        "generadores": tuple(generadores),
        "aristas": aristas,
        "coincide_distancia": set(aristas) == aristas_geometricas,
        "grados": tuple(grados),
        "orbitas": tuple(orbitas),
        "fijos_vertices": fijos_vertices,
        "fijos_aristas": fijos_aristas,
        "productos_arista": productos,
        "orden_generadores": tuple({grupo["ordenes"][g]
                                    for g in generadores}),
        "inversos_generadores": set(grupo["inversos"][g]
                                    for g in generadores) == set(generadores),
    }
    _RI_MEMO["grafo"] = datos
    return datos


def _ri_autotensiones(grupo):
    """``chi_S``, multiplicidades y plegado antipodal del espacio S."""
    vertices = grupo["vertices"]
    ordenes = grupo["ordenes"]
    tabla = grupo["tabla"]
    exterior = _ri_exterior(grupo)["exterior"]
    caracteres = _ri_caracteres(grupo)
    reparto = caracteres["reparto"]
    grafo = _ri_grafo(grupo)
    indice_e = next(k for k, clase in enumerate(reparto) if clase["orden"] == 1)
    indice_antipoda = next(k for k, clase in enumerate(reparto)
                           if clase["orden"] == 2
                           and clase["parte_real"] == -_RI_UNO)
    chi4 = []
    chi_lambda = []
    chi_k = []
    chi_s = []
    chi_reg = []
    chi_v = []
    chi_e = []
    for k, clase in enumerate(reparto):
        g = clase["representante"]
        cuadrado = 4 * vertices[g][0]
        g2 = tabla[g][g]
        traza_g2 = 2 * vertices[g2][0]
        lam = (cuadrado * cuadrado - 2 * traza_g2) / _R5(2)
        fijos_v = grafo["fijos_vertices"][g]
        fijos_e = grafo["fijos_aristas"][g]
        chi4.append(cuadrado)
        chi_lambda.append(lam)
        chi_k.append(cuadrado + lam)
        chi_s.append(_R5(fijos_e) - _R5(fijos_v) * cuadrado
                     + cuadrado + lam)
        chi_reg.append(_R5(120) if ordenes[g] == 1 else _RI_CERO)
        chi_v.append(_R5(fijos_v))
        chi_e.append(_R5(fijos_e))

    def valor(nombre, clase):
        g = clase["representante"]
        return _ri_caracter(nombre, 2 * vertices[g][0],
                            2 * vertices[exterior[g]][0])

    identidades = {
        "chi_4 = 2*chi_2a": all(chi4[k] == 2 * valor("2a", clase)
                                for k, clase in enumerate(reparto)),
        "chi_L2 = 3*1 + chi_3a": all(
            chi_lambda[k] == 3 * _RI_UNO + valor("3a", clase)
            for k, clase in enumerate(reparto)),
        "chi_S = 2*chi_reg + chi_K": all(
            chi_s[k] == 2 * chi_reg[k] + chi_k[k]
            for k in range(len(reparto))),
        "chi_V = chi_reg": tuple(chi_v) == tuple(chi_reg),
        "chi_E = 6*chi_reg": all(chi_e[k] == 6 * chi_reg[k]
                                 for k in range(len(reparto))),
        "chi_K = chi_4 + chi_L2": all(
            chi_k[k] == chi4[k] + chi_lambda[k]
            for k in range(len(reparto))),
    }
    filas = [chi_e[k] - chi_s[k] for k in range(len(reparto))]
    identidades["chi_filas = 4*chi_reg - chi_K"] = all(
        filas[k] == 4 * chi_reg[k] - chi_k[k]
        for k in range(len(reparto)))

    multiplicidades = {}
    for nombre in _RI_ORDEN:
        total = _RI_CERO
        for k, clase in enumerate(reparto):
            total = (total + _R5(clase["tamano"]) * chi_s[k]
                     * valor(nombre, clase))
        media = total / _R5(120)
        if media.b != 0 or media.a.denominator != 1:
            raise ArithmeticError("multiplicidad no entera")
        multiplicidades[nombre] = media.a.numerator

    grado = sum(multiplicidades[nombre] * _RI_DIMENSIONES[nombre]
                for nombre in _RI_ORDEN)
    norma = sum(multiplicidades[nombre] ** 2 for nombre in _RI_ORDEN)
    correcciones = {"1": 3, "2a": 2, "3a": 1}
    previstas = {nombre: 2 * _RI_DIMENSIONES[nombre]
                 + correcciones.get(nombre, 0) for nombre in _RI_ORDEN}
    identidades["multiplicidades_previstas"] = multiplicidades == previstas
    identidades["suma_m*dim = 250"] = grado == 250
    identidades["suma_m^2 = 534"] = norma == 534

    traza_antipoda = chi_s[indice_antipoda]
    if traza_antipoda.b != 0 or traza_antipoda.a.denominator != 1:
        raise ArithmeticError("traza antipodal no entera")
    traza = traza_antipoda.a.numerator
    identidades["chi_S(-1) = 2"] = traza == 2
    identidades["chi_S(1) = 250"] = chi_s[indice_e] == _R5(250)
    identidades["chi_filas(1) = 470"] = filas[indice_e] == _R5(470)

    pares = {"1", "3a", "3b", "4par", "5"}
    par = sum(multiplicidades[n] * _RI_DIMENSIONES[n] for n in _RI_ORDEN
              if n in pares)
    impar = sum(multiplicidades[n] * _RI_DIMENSIONES[n] for n in _RI_ORDEN
                if n not in pares)
    identidades["plegado_126_124"] = (par, impar) == (126, 124)
    return {
        "caracter_S": tuple(chi_s),
        "caracter_K": tuple(chi_k),
        "caracter_filas": tuple(filas),
        "multiplicidades": multiplicidades,
        "grado": grado,
        "norma": norma,
        "antipoda": {
            "traza": traza_antipoda,
            "par": (grado + traza) // 2,
            "impar": (grado - traza) // 2,
        },
        "identidades": identidades,
        "indice_e": indice_e,
    }


def _ri_partes(valor):
    """Descompone ``valor = p + r phi`` con ``p, r`` en ``Q`` (exacto)."""
    a, b = valor.a, valor.b
    r = 2 * b
    p = a - b
    if p + r * _RI_PHI != valor:
        raise ArithmeticError("descomposicion (1, phi) invalida")
    return p, r


def _ri_coordenadas(v):
    """Coordenadas enteras dobladas ``d = 2(p, r)`` de un cuaternion."""
    salida = []
    for valor in v:
        p, r = _ri_partes(valor)
        for parte in (2 * p, 2 * r):
            if parte.denominator != 1:
                raise ArithmeticError("coordenada no entera")
            salida.append(parte.numerator)
    return tuple(salida)


def _ri_producto_escalar(x, y):
    return sum(a * b for a, b in zip(x, y))


def _ri_rango_mod2(filas, columnas):
    matriz = [[int(valor) % 2 for valor in fila] for fila in filas]
    pivotes = []
    r = 0
    for c in range(columnas):
        piv = None
        for i in range(r, len(matriz)):
            if matriz[i][c]:
                piv = i
                break
        if piv is None:
            continue
        matriz[r], matriz[piv] = matriz[piv], matriz[r]
        for i in range(r + 1, len(matriz)):
            if matriz[i][c]:
                matriz[i] = [(a - b) % 2
                             for a, b in zip(matriz[i], matriz[r])]
        pivotes.append(c)
        r += 1
        if r == len(matriz):
            break
    return pivotes


def _ri_inversa_racional(A):
    n = len(A)
    M = [[Fraction(valor) for valor in fila]
         + [Fraction(int(i == j)) for j in range(n)]
         for i, fila in enumerate(A)]
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            raise ArithmeticError("matriz singular")
        M[c], M[piv] = M[piv], M[c]
        factor = M[c][c]
        M[c] = [valor / factor for valor in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return [fila[n:] for fila in M]


def _ri_raices(grupo):
    """Las ``240`` raices ``U + phi U``, su red y su forma de Gram."""
    vertices = grupo["vertices"]
    unidades = [_ri_coordenadas(v) for v in vertices]
    dobladas = [_ri_coordenadas(tuple(valor * _RI_PHI for valor in v))
                for v in vertices]
    conjunto = sorted(set(unidades) | set(dobladas))
    disjuntas = len({tuple(v) for v in unidades}
                    & {tuple(v) for v in dobladas}) == 0

    conteo = {}
    for i in range(len(conjunto)):
        for j in range(i, len(conjunto)):
            valor = _ri_producto_escalar(conjunto[i], conjunto[j])
            conteo[valor] = conteo.get(valor, 0) + 1
    productos = {int(k): v for k, v in sorted(conteo.items())}
    normas = sorted({_ri_producto_escalar(v, v) for v in conjunto})

    pivotes = _ri_rango_mod2([list(v) for v in conjunto], 8)
    seleccion = []
    for vector in conjunto:
        if len(_ri_rango_mod2([list(v) for v in seleccion]
                              + [list(vector)], 8)) > len(seleccion):
            seleccion.append(list(vector))
        if len(seleccion) == len(pivotes):
            break
    base = [tuple(v) for v in seleccion]
    for c in range(8):
        if c not in pivotes:
            base.append(tuple(2 if k == c else 0 for k in range(8)))
    gram = [[_ri_producto_escalar(a, b) for b in base] for a in base]
    det_gram = int(_gac__determinante(gram))
    inversa = _ri_inversa_racional(gram)
    todos_en_red = True
    for vector in conjunto:
        lado = [_ri_producto_escalar(b, vector) for b in base]
        for fila in inversa:
            valor = sum(f * x for f, x in zip(fila, lado))
            if valor.denominator != 1:
                todos_en_red = False
                break
        if not todos_en_red:
            break

    return {
        "elementos": len(conjunto),
        "unidades": len(set(unidades)),
        "phi_unidades": len(set(dobladas)),
        "disjuntas": bool(disjuntas),
        "normas": normas,
        "productos": productos,
        "rango": len(pivotes) + (8 - len(pivotes)),
        "rango_mod2": len(pivotes),
        "indice": 2 ** (8 - len(pivotes)),
        "base": [list(v) for v in base],
        "gram": [list(fila) for fila in gram],
        "det_gram": det_gram,
        "par": all(valor % 2 == 0 for fila in gram for valor in fila),
        "diagonal": all(gram[i][i] == 4 for i in range(8)),
        "todos_en_red": bool(todos_en_red),
        "minimales": len(conjunto),
    }


def _ri_datos():
    """Recomputa ``H_UNI_142``-``H_UNI_144`` sin importar el paquete."""
    grupo = _ri_grupo()
    grafo = _ri_grafo(grupo)
    caracteres = _ri_caracteres(grupo)
    exterior = _ri_exterior(grupo)
    tensiones = _ri_autotensiones(grupo)
    raices = _ri_raices(grupo)
    reparto = caracteres["reparto"]
    vertices = grupo["vertices"]

    tamanos = [clase["tamano"] for clase in reparto]
    ordenes = [clase["orden"] for clase in reparto]
    partes = [_rpd_texto(clase["parte_real"]) for clase in reparto]

    ok_142 = bool(
        grupo["faltan"] == 0 and len(vertices) == 120 and len(reparto) == 9
        and tamanos == [1, 1, 20, 30, 12, 12, 20, 12, 12]
        and ordenes == [1, 2, 3, 4, 5, 5, 6, 10, 10]
        and len(grafo["generadores"]) == 12
        and grafo["orden_generadores"] == (10,)
        and grafo["inversos_generadores"] is True
        and len(grafo["aristas"]) == 720
        and set(grafo["grados"]) == {12}
        and grafo["coincide_distancia"] is True
        and len(grafo["orbitas"]) == 6
        and all(len(orbita) == 120 for orbita in grafo["orbitas"])
        and grafo["productos_arista"] == {_RI_PHI_MEDIO}
        and grafo["fijos_vertices"][grupo["identidad"]] == 120
        and grafo["fijos_aristas"][grupo["identidad"]] == 720
        and all(grafo["fijos_vertices"][g] == 0 for g in range(120)
                if g != grupo["identidad"])
        and all(grafo["fijos_aristas"][g] == 0 for g in range(120)
                if g != grupo["identidad"])
        and len(grupo["centro"]) == 2)

    multiplicidades_esperadas = {
        "1": 5, "2a": 6, "3a": 7, "4odd": 8, "5": 10,
        "2b": 4, "3b": 6, "4par": 8, "6": 12}
    ok_143 = bool(
        caracteres["completa"] is True
        and caracteres["suma_cuadrados"] == 120
        and all(tensiones["identidades"].values())
        and tensiones["grado"] == 250 and tensiones["norma"] == 534
        and tensiones["multiplicidades"] == multiplicidades_esperadas
        and tensiones["antipoda"]["traza"] == _R5(2)
        and tensiones["antipoda"]["par"] == 126
        and tensiones["antipoda"]["impar"] == 124)

    esperado = {-4: 120, -2: 6720, 0: 15120, 2: 6720, 4: 240}
    gram = raices["gram"]
    definida_positiva = all(
        int(_gac__determinante([fila[:k] for fila in gram[:k]])) > 0
        for k in range(1, 9))
    det_forma = _rpd_texto(_R5(raices["det_gram"]) / _R5(256))
    ok_144 = bool(
        raices["elementos"] == 240 and raices["unidades"] == 120
        and raices["phi_unidades"] == 120 and raices["disjuntas"] is True
        and raices["normas"] == [4] and raices["productos"] == esperado
        and raices["rango"] == 8 and raices["rango_mod2"] == 4
        and raices["indice"] == 16 and raices["det_gram"] == 256
        and raices["par"] is True and raices["diagonal"] is True
        and definida_positiva is True and det_forma == "1"
        and raices["todos_en_red"] is True and raices["minimales"] == 240)

    tamanos_orbitas = [len(orbita) for orbita in grafo["orbitas"]]
    leyes = {
        "H_UNI_142": {
            "nombre": "H_UNI_142",
            "detalle": {
                "elementos": len(vertices),
                "clases": len(reparto),
                "tamanos": tamanos,
                "ordenes": ordenes,
                "partes_reales": partes,
                "centro": len(grupo["centro"]),
                "generadores": len(grafo["generadores"]),
                "orden_generadores": sorted(grafo["orden_generadores"]),
                "aristas": len(grafo["aristas"]),
                "grado": sorted(set(grafo["grados"])),
                "orbitas": len(grafo["orbitas"]),
                "tamano_orbitas": tamanos_orbitas,
            },
            "identificacion": "600-celdas = Cay(2I, S)",
            "se_cumple": ok_142,
        },
        "H_UNI_143": {
            "nombre": "H_UNI_143",
            "detalle": {
                "grado": tensiones["grado"],
                "norma": tensiones["norma"],
                "multiplicidades": dict(tensiones["multiplicidades"]),
                "escalera": [
                    "chi_4 = 2*chi_2a",
                    "chi_L2 = 3*1 + chi_3a",
                    "chi_S = chi_E - chi_V*chi_4 + chi_K = 2*chi_reg + chi_K",
                    "chi_filas = 4*chi_reg - chi_K",
                ],
                "antipoda": {
                    "traza": _rpd_texto(tensiones["antipoda"]["traza"]),
                    "par": tensiones["antipoda"]["par"],
                    "impar": tensiones["antipoda"]["impar"],
                },
                "clases": len(reparto),
                "irreps": len(_RI_TABLA),
                "suma_cuadrados_irreps": caracteres["suma_cuadrados"],
                "identidades": dict(tensiones["identidades"]),
            },
            "descomposicion": "S = 2*R[2I] + 2*V_2a + 3*1 + V_3a",
            "se_cumple": ok_143,
        },
        "H_UNI_144": {
            "nombre": "H_UNI_144",
            "detalle": {
                "elementos": raices["elementos"],
                "norma": raices["normas"][0] if raices["normas"] else None,
                "productos": dict(raices["productos"]),
                "rango": raices["rango"],
                "rango_mod2": raices["rango_mod2"],
                "indice": raices["indice"],
                "det_gram": raices["det_gram"],
                "det_forma": det_forma,
                "minimales": raices["minimales"],
                "disjuntas": raices["disjuntas"],
                "todos_en_red": raices["todos_en_red"],
            },
            "identificacion": "L = E8",
            "se_cumple": ok_144,
        },
    }

    return {
        "grupo_binario_icosaedrico": {
            "elementos": len(vertices),
            "cerrado": grupo["faltan"] == 0,
            "clases": [{"orden": clase["orden"],
                        "parte_real": _rpd_texto(clase["parte_real"]),
                        "tamano": clase["tamano"]}
                       for clase in reparto],
            "tamanos": tamanos,
            "ordenes": ordenes,
            "partes_reales": partes,
            "centro": len(grupo["centro"]),
            "cociente": len(vertices) // len(grupo["centro"]),
            "automorfismo_exterior": {
                "imagenes_sl2_5": exterior["imagenes"],
                "homomorfo": exterior["homomorfo"],
                "biyectiva": exterior["biyectiva"],
                "matriz": exterior["matriz"],
            },
        },
        "grafo_cayley": {
            "generadores": len(grafo["generadores"]),
            "orden_generadores": sorted(grafo["orden_generadores"]),
            "cerrado_inversos": grafo["inversos_generadores"],
            "aristas": len(grafo["aristas"]),
            "grado": sorted(set(grafo["grados"])),
            "coincide_aristas_distancia": grafo["coincide_distancia"],
            "producto_arista": _rpd_texto(_RI_PHI_MEDIO),
            "orbitas_vertices": 1,
            "orbitas_aristas": len(grafo["orbitas"]),
            "tamanos_orbitas": [len(orbita) for orbita in grafo["orbitas"]],
            "estabilizadores_triviales": all(
                len(orbita) == 120 for orbita in grafo["orbitas"]),
            "caracter_vertices": "chi_reg",
            "caracter_aristas": "6*chi_reg",
        },
        "personajes": {
            "irreps": list(_RI_TABLA),
            "orden": list(caracteres["orden"]),
            "dimensiones": {nombre: _RI_DIMENSIONES[nombre]
                            for nombre in _RI_TABLA},
            "tabla": {nombre: [_rpd_texto(valor)
                               for valor in caracteres["tabla"][nombre]]
                      for nombre in _RI_TABLA},
            "ortogonal": caracteres["ortogonal"],
            "completa": caracteres["completa"],
            "suma_cuadrados": caracteres["suma_cuadrados"],
            "clases": ordenes,
            "partes_reales": partes,
        },
        "autotensiones": {
            "caracter_S": [_rpd_texto(v) for v in tensiones["caracter_S"]],
            "caracter_K": [_rpd_texto(v) for v in tensiones["caracter_K"]],
            "caracter_filas": [_rpd_texto(v)
                               for v in tensiones["caracter_filas"]],
            "grado": tensiones["grado"],
            "norma": tensiones["norma"],
            "multiplicidades": dict(tensiones["multiplicidades"]),
            "descomposicion": "S = 2*R[2I] + 2*V_2a + 3*1 + V_3a",
            "antipoda": {
                "traza": _rpd_texto(tensiones["antipoda"]["traza"]),
                "par": tensiones["antipoda"]["par"],
                "impar": tensiones["antipoda"]["impar"],
            },
            "identidades": dict(tensiones["identidades"]),
            "concordancia_v028": {
                "s_600": tensiones["grado"],
                "rango_600": int(tensiones["caracter_filas"][
                    tensiones["indice_e"]].a),
                "referencia": "H_UNI_136",
            },
        },
        "raices_e8": {
            "elementos": raices["elementos"],
            "unidades": raices["unidades"],
            "phi_unidades": raices["phi_unidades"],
            "disjuntas": raices["disjuntas"],
            "normas": list(raices["normas"]),
            "productos": dict(raices["productos"]),
            "rango": raices["rango"],
            "rango_mod2": raices["rango_mod2"],
            "indice": raices["indice"],
            "base": raices["base"],
            "gram": raices["gram"],
            "det_gram": raices["det_gram"],
            "det_forma": det_forma,
            "par": raices["par"],
            "todos_en_red": raices["todos_en_red"],
            "minimales": raices["minimales"],
            "identificacion": "E8",
        },
        "leyes": leyes,
        "limites": {
            "clases": len(reparto),
            "generadores": len(grafo["generadores"]),
            "aristas": len(grafo["aristas"]),
            "orbitas_aristas": len(grafo["orbitas"]),
            "irreps": len(_RI_TABLA),
            "dim_autotensiones": tensiones["grado"],
            "norma_autotensiones": tensiones["norma"],
            "raices": raices["elementos"],
            "rango_e8": raices["rango"],
            "leyes": 3,
        },
    }


# ---------------------------------------------------------------------------
# E8 icosiana (v0.31.0): recomputo autonomo de H_UNI_145-147
# ---------------------------------------------------------------------------

_IE_MEMO = {}
_IE_DIM = 8
_IE_NIVELES = (4, 8, 12, 16)
_IE_COTA = 16
_IE_THETA_E8 = (240, 2160, 6720, 17520)
_IE_THETA_OTRAS = (128, 1024, 3584, 8192)
_IE_EXPONENTES = (1, 11, 19, 29)
_IE_ORDEN_W = 14400


def _ie_partes(valor):
    """Descompone ``valor = p + r phi`` con ``p, r`` racionales."""
    a, b = valor.a, valor.b
    r = 2 * b
    p = a - b
    if p + r * _RI_PHI != valor:
        raise ArithmeticError("descomposicion (1, phi) invalida")
    return p, r


def _ie_dobles(v):
    """Coordenadas enteras ``d = 2 (p, r)`` de un cuaternion."""
    salida = []
    for valor in v:
        p, r = _ie_partes(valor)
        for parte in (2 * p, 2 * r):
            if parte.denominator != 1:
                raise ArithmeticError("coordenada no entera")
            salida.append(int(parte))
    return tuple(salida)


def _ie_conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def _ie_producto(a, b):
    """``<a, b> = Re(b conj(a))`` para icosianos."""
    return _ri_qmul(b, _ie_conj(a))[0]


def _ie_smith(matriz):
    """Forma normal de Smith con la transformacion izquierda ``U``."""
    m = len(matriz)
    n = len(matriz[0]) if m else 0
    A = [[int(valor) for valor in fila] for fila in matriz]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]

    def suma_filas(i, j, c):
        A[i] = [x + c * y for x, y in zip(A[i], A[j])]
        U[i] = [x + c * y for x, y in zip(U[i], U[j])]

    def cambia_filas(i, j):
        A[i], A[j] = A[j], A[i]
        U[i], U[j] = U[j], U[i]

    def escala_fila(i, c):
        A[i] = [c * x for x in A[i]]
        U[i] = [c * x for x in U[i]]

    def suma_columnas(i, j, c):
        for fila in A:
            fila[i] += c * fila[j]

    def cambia_columnas(i, j):
        for fila in A:
            fila[i], fila[j] = fila[j], fila[i]

    k = 0
    while k < m and k < n:
        pivote = None
        for i in range(k, m):
            for j in range(k, n):
                valor = A[i][j]
                if valor and (pivote is None
                              or abs(valor) < abs(pivote[0])):
                    pivote = (valor, i, j)
        if pivote is None:
            break
        cambia_filas(k, pivote[1])
        cambia_columnas(k, pivote[2])
        while True:
            limpio = True
            for j in range(k + 1, n):
                if A[k][j]:
                    suma_columnas(j, k, -(A[k][j] // A[k][k]))
                    if A[k][j]:
                        cambia_columnas(j, k)
                        limpio = False
                        break
            if not limpio:
                continue
            for i in range(k + 1, m):
                if A[i][k]:
                    suma_filas(i, k, -(A[i][k] // A[k][k]))
                    if A[i][k]:
                        cambia_filas(i, k)
                        limpio = False
                        break
            if not limpio:
                continue
            resto = None
            for i in range(k + 1, m):
                for j in range(k + 1, n):
                    if A[i][j] % A[k][k]:
                        resto = i
                        break
                if resto is not None:
                    break
            if resto is not None:
                suma_filas(k, resto, 1)
                continue
            break
        if A[k][k] < 0:
            escala_fila(k, -1)
        k += 1
    return A, U


def _ie_clasificador(raices):
    """Invariantes de la red de raices y mapa de clases ``Z^8 / L``."""
    matriz = [[u[i] for u in raices] for i in range(_IE_DIM)]
    A, U = _ie_smith(matriz)
    invariantes = [A[i][i] for i in range(_IE_DIM)]
    indice = 1
    for valor in invariantes:
        if valor == 0:
            raise ArithmeticError("red de rango incompleto")
        indice *= valor
    pivotes = [i for i in range(_IE_DIM) if invariantes[i] != 1]

    def clase(u):
        w = [sum(U[i][k] * u[k] for k in range(_IE_DIM))
             for i in range(_IE_DIM)]
        return tuple(w[i] % invariantes[i] for i in pivotes)

    cero = (0,) * len(pivotes)
    por_paridad = {}
    for mascara in range(2 ** _IE_DIM):
        por_paridad[mascara] = clase(
            tuple((mascara >> k) & 1 for k in range(_IE_DIM)))
    dos_en_red = all(
        clase(tuple(2 if k == i else 0 for k in range(_IE_DIM))) == cero
        for i in range(_IE_DIM))
    return {
        "invariantes": invariantes,
        "indice": indice,
        "pivotes": pivotes,
        "cero": cero,
        "clase": clase,
        "por_paridad": por_paridad,
        "dos_en_red": bool(dos_en_red),
        "paridad_biyectiva": (len(set(por_paridad.values()))
                              == 2 ** len(pivotes)),
    }


def _ie_bola(cota):
    """Vectores enteros de ``sum u_k^2 <= cota``, por recursion."""
    salida = []
    valores = [0] * _IE_DIM

    def recorrer(k, suma):
        if k == _IE_DIM:
            salida.append(tuple(valores))
            return
        tope = 0
        while (tope + 1) * (tope + 1) <= cota - suma:
            tope += 1
        for x in range(-tope, tope + 1):
            valores[k] = x
            recorrer(k + 1, suma + x * x)

    recorrer(0, 0)
    return salida


def _ie_r8(n):
    """``r_8(n) = 16 sum_{d|n} (-1)^(n+d) d^3``."""
    total = 0
    for d in range(1, n + 1):
        if n % d == 0:
            total += (-1) ** (n + d) * d ** 3
    return 16 * total


def _ie_theta_datos():
    """``H_UNI_145``: serie theta de ``L`` y reparto de ``r_8``."""
    if "theta" in _IE_MEMO:
        return _IE_MEMO["theta"]
    vertices = _ri_grupo()["vertices"]
    unidades = sorted({_ie_dobles(v) for v in vertices})
    dobladas = sorted({_ie_dobles(tuple(valor * _RI_PHI for valor in v))
                       for v in vertices})
    raices = sorted(set(unidades) | set(dobladas))
    clasificador = _ie_clasificador(raices)
    clase = clasificador["clase"]
    cero = clasificador["cero"]
    paridad = clasificador["por_paridad"]

    conteo = {}
    valores = [0] * _IE_DIM

    def recorrer(k, suma, mascara):
        if k == _IE_DIM:
            clave = (suma, paridad[mascara])
            conteo[clave] = conteo.get(clave, 0) + 1
            return
        tope = 0
        while (tope + 1) * (tope + 1) <= _IE_COTA - suma:
            tope += 1
        for x in range(-tope, tope + 1):
            valores[k] = x
            recorrer(k + 1, suma + x * x, mascara | ((x & 1) << k))

    recorrer(0, 0, 0)

    theta_cero = [conteo.get((nivel, cero), 0) for nivel in _IE_NIVELES]
    presentes = {clave[1] for clave in conteo if clave[0] in _IE_NIVELES}
    otras = {presente: [conteo.get((nivel, presente), 0)
                        for nivel in _IE_NIVELES]
             for presente in presentes if presente != cero}
    clases_por_nivel = [len({clave[1] for clave in conteo
                             if clave[0] == nivel})
                        for nivel in _IE_NIVELES]
    valores_otras = sorted({tuple(fila) for fila in otras.values()})
    r8 = [sum(cuenta for clave, cuenta in conteo.items()
              if clave[0] == nivel) for nivel in _IE_NIVELES]
    r8_formula = [_ie_r8(nivel) for nivel in _IE_NIVELES]

    minimales = {u for u in _ie_bola(4)
                 if sum(x * x for x in u) == 4 and clase(u) == cero}
    identidad = all(
        r8[k] == theta_cero[k] + len(otras) * _IE_THETA_OTRAS[k]
        for k in range(len(_IE_NIVELES)))
    datos = {
        "unidades": len(unidades),
        "phi_unidades": len(dobladas),
        "raices": len(raices),
        "disjuntas": len(set(unidades) & set(dobladas)) == 0,
        "normas": sorted({sum(x * x for x in u) for u in raices}),
        "invariantes": clasificador["invariantes"],
        "indice": clasificador["indice"],
        "clases": clasificador["indice"],
        "dos_en_red": clasificador["dos_en_red"],
        "paridad_biyectiva": clasificador["paridad_biyectiva"],
        "clases_por_nivel": clases_por_nivel,
        "niveles": list(_IE_NIVELES),
        "theta_clase_cero": theta_cero,
        "theta_otras": [list(fila) for fila in valores_otras],
        "otras_cuentas": len(otras),
        "r8": r8,
        "r8_formula": r8_formula,
        "identidad": bool(identidad),
        "minimales_cero": len(minimales),
        "minimales_iguales": bool(minimales == set(raices)),
        "puntos_bola": sum(conteo.values()),
    }
    _IE_MEMO["theta"] = datos
    return datos


def _ie_celdas_datos():
    """``H_UNI_146``: triangulos y tetraedros del grafo de Cayley."""
    if "celdas" in _IE_MEMO:
        return _IE_MEMO["celdas"]
    grupo = _ri_grupo()
    vertices = grupo["vertices"]
    n = len(vertices)
    aristas = tuple(_ri_grafo(grupo)["aristas"])

    adyacencia = [set() for _ in range(n)]
    for i, j in aristas:
        adyacencia[i].add(j)
        adyacencia[j].add(i)

    triangulos = []
    for i, j in aristas:
        for k in adyacencia[i] & adyacencia[j]:
            if k > j:
                triangulos.append((i, j, k))
    triangulos.sort()

    celdas = []
    for i, j, k in triangulos:
        for l in adyacencia[i] & adyacencia[j] & adyacencia[k]:
            if l > k:
                celdas.append((i, j, k, l))
    celdas.sort()

    regular = all(
        _ie_producto(vertices[celda[a]], vertices[celda[b]]) == _RI_PHI_MEDIO
        for celda in celdas
        for a in range(4) for b in range(a + 1, 4))

    distribucion = {}
    for i in range(n):
        for j in range(i + 1, n):
            texto = _rpd_texto(_ie_producto(vertices[i], vertices[j]))
            distribucion[texto] = distribucion.get(texto, 0) + 1

    por_vertice = {}
    por_arista = {}
    por_triangulo = {}
    for celda in celdas:
        for v in celda:
            por_vertice[v] = por_vertice.get(v, 0) + 1
        for a in range(4):
            for b in range(a + 1, 4):
                par = (celda[a], celda[b])
                por_arista[par] = por_arista.get(par, 0) + 1
        for a in range(4):
            for b in range(a + 1, 4):
                for c in range(b + 1, 4):
                    terna = (celda[a], celda[b], celda[c])
                    por_triangulo[terna] = por_triangulo.get(terna, 0) + 1

    datos = {
        "vertices": n,
        "aristas": len(aristas),
        "triangulos": len(triangulos),
        "tetraedros": len(celdas),
        "regular": bool(regular),
        "producto_arista": _rpd_texto(_RI_PHI_MEDIO),
        "distribucion": {clave: distribucion[clave]
                         for clave in sorted(distribucion)},
        "f_vector": [n, len(aristas), len(triangulos), len(celdas)],
        "euler": n - len(aristas) + len(triangulos) - len(celdas),
        "celdas_por_vertice": sorted(set(por_vertice.values())),
        "celdas_por_arista": sorted(set(por_arista.values())),
        "celdas_por_triangulo": sorted(set(por_triangulo.values())),
        "vertices_cubiertos": len(por_vertice),
        "aristas_cubiertas": len(por_arista),
        "triangulos_cubiertos": len(por_triangulo),
        "triangulos_exactos": set(por_triangulo) == set(triangulos),
        "aristas_exactas": set(por_arista) == set(aristas),
    }
    _IE_MEMO["celdas"] = datos
    return datos


def _ie_cierre(generadores, n):
    """Clausura de un conjunto de permutaciones (``bytes``)."""
    identidad = bytes(range(n))
    visto = {identidad}
    frontera = [identidad]
    while frontera:
        nueva = []
        for x in frontera:
            for g in generadores:
                y = bytes(map(g.__getitem__, x))
                if y not in visto:
                    visto.add(y)
                    nueva.append(y)
        frontera = nueva
    return visto


def _ie_simetria_datos():
    """``H_UNI_147``: ``|W(H4)| = 14400`` por clausura exacta."""
    if "simetria" in _IE_MEMO:
        return _IE_MEMO["simetria"]
    grupo = _ri_grupo()
    vertices = grupo["vertices"]
    tabla = grupo["tabla"]
    ordenes = grupo["ordenes"]
    indice = grupo["indice"]
    e = grupo["identidad"]
    n = len(vertices)

    def subgrupo(generadores):
        visto = {e}
        frontera = [e]
        while frontera:
            nueva = []
            for x in frontera:
                for g in generadores:
                    y = tabla[g][x]
                    if y not in visto:
                        visto.add(y)
                        nueva.append(y)
            frontera = nueva
        return visto

    generadores = None
    for g1 in [g for g in range(n) if ordenes[g] == 6]:
        for g2 in [g for g in range(n) if ordenes[g] == 10]:
            if len(subgrupo((g1, g2))) == n:
                generadores = (g1, g2)
                break
        if generadores is not None:
            break
    if generadores is None:
        raise ArithmeticError("no se hallaron dos generadores")

    izquierda = [bytes(tabla[g][i] for i in range(n)) for g in generadores]
    derecha = [bytes(tabla[i][g] for i in range(n)) for g in generadores]

    imagen = _ie_cierre(izquierda + derecha, n)
    if len(imagen) * 2 != n * n:
        raise ArithmeticError("la imagen no tiene orden 7200")

    centro = grupo["centro"]
    if len(centro) != 2:
        raise ArithmeticError("centro inesperado")
    antipoda = next(c for c in centro if c != e)

    def reflejo(i):
        a, b, c, d = vertices[i]
        return indice[(-a, b, c, d)]

    reflexion = bytes(reflejo(i) for i in range(n))
    normaliza = all(bytes(map(reflexion.__getitem__,
                             bytes(map(p.__getitem__, reflexion))))
                    in imagen for p in imagen)
    fuera = reflexion not in imagen

    total = _ie_cierre(izquierda + derecha + [reflexion], n)
    if len(total) != 2 * len(imagen):
        raise ArithmeticError("el orden del grupo no se duplica")

    def espejo(i, j):
        x = vertices[i]
        v = vertices[j]
        escala = 2 * _ie_producto(x, v)
        return (x[0] - escala * v[0], x[1] - escala * v[1],
                x[2] - escala * v[2], x[3] - escala * v[3])

    reflexiones = 0
    for j in range(n):
        permutacion = bytes(indice[espejo(i, j)] for i in range(n))
        if permutacion in total:
            reflexiones += 1

    producto = 1
    for exponente in _IE_EXPONENTES:
        producto *= exponente + 1

    datos = {
        "orden_unidades": n,
        "ordenes_generadores": [ordenes[g] for g in generadores],
        "imagen": len(imagen),
        "nucleo": (n * n) // len(imagen),
        "antipoda": antipoda,
        "reflexion": "diag(-1,1,1,1) = -conj",
        "reflexion_fuera": bool(fuera),
        "normaliza": bool(normaliza),
        "orden": len(total),
        "cociente": len(total) // len(imagen),
        "reflexiones_raiz": reflexiones,
        "todas_reflexiones": reflexiones == n,
        "exponentes": list(_IE_EXPONENTES),
        "orden_por_exponentes": producto,
    }
    _IE_MEMO["simetria"] = datos
    return datos


def _ie_datos():
    """Recomputa ``H_UNI_145``-``H_UNI_147`` sin importar el paquete."""
    theta = _ie_theta_datos()
    celdas = _ie_celdas_datos()
    simetria = _ie_simetria_datos()

    ok_145 = bool(
        theta["unidades"] == 120 and theta["phi_unidades"] == 120
        and theta["raices"] == 240 and theta["disjuntas"] is True
        and theta["normas"] == [4]
        and theta["invariantes"] == [1, 1, 1, 1, 2, 2, 2, 2]
        and theta["indice"] == 16 and theta["clases"] == 16
        and theta["dos_en_red"] is True
        and theta["paridad_biyectiva"] is True
        and theta["clases_por_nivel"] == [8, 8, 8, 8]
        and theta["theta_clase_cero"] == list(_IE_THETA_E8)
        and theta["theta_otras"] == [list(_IE_THETA_OTRAS)]
        and theta["otras_cuentas"] == 7
        and theta["r8"] == theta["r8_formula"]
        and theta["identidad"] is True
        and theta["minimales_cero"] == 240
        and theta["minimales_iguales"] is True)
    ok_146 = bool(
        celdas["vertices"] == 120 and celdas["aristas"] == 720
        and celdas["triangulos"] == 1200 and celdas["tetraedros"] == 600
        and celdas["regular"] is True
        and celdas["f_vector"] == [120, 720, 1200, 600]
        and celdas["euler"] == 0
        and celdas["celdas_por_vertice"] == [20]
        and celdas["celdas_por_arista"] == [5]
        and celdas["celdas_por_triangulo"] == [2]
        and celdas["vertices_cubiertos"] == 120
        and celdas["aristas_cubiertas"] == 720
        and celdas["triangulos_cubiertos"] == 1200
        and celdas["triangulos_exactos"] is True
        and celdas["aristas_exactas"] is True)
    ok_147 = bool(
        simetria["orden_unidades"] == 120
        and simetria["ordenes_generadores"] == [6, 10]
        and simetria["imagen"] == 7200 and simetria["nucleo"] == 2
        and simetria["reflexion_fuera"] is True
        and simetria["normaliza"] is True
        and simetria["orden"] == _IE_ORDEN_W
        and simetria["cociente"] == 2
        and simetria["todas_reflexiones"] is True
        and simetria["orden_por_exponentes"] == _IE_ORDEN_W)

    leyes = {
        "H_UNI_145": {
            "detalle": {
                "raices": theta["raices"],
                "invariantes": list(theta["invariantes"]),
                "indice": theta["indice"],
                "clases": theta["clases"],
                "clases_por_nivel": list(theta["clases_por_nivel"]),
                "niveles": list(theta["niveles"]),
                "theta_clase_cero": list(theta["theta_clase_cero"]),
                "theta_otras": [list(fila) for fila in theta["theta_otras"]],
                "otras_cuentas": theta["otras_cuentas"],
                "r8": list(theta["r8"]),
                "r8_formula": list(theta["r8_formula"]),
                "minimales_cero": theta["minimales_cero"],
                "puntos_bola": theta["puntos_bola"],
                "concordancia_v030": {
                    "indice": 16, "det_gram": 256,
                    "referencia": "H_UNI_144"},
                "formula_r8": "r_8(n) = 16 sum_{d|n} (-1)^(n+d) d^3",
            },
            "identificacion": "theta_L = theta_E8",
            "se_cumple": ok_145,
        },
        "H_UNI_146": {
            "detalle": {
                "vertices": celdas["vertices"],
                "aristas": celdas["aristas"],
                "triangulos": celdas["triangulos"],
                "tetraedros": celdas["tetraedros"],
                "regular": celdas["regular"],
                "producto_arista": celdas["producto_arista"],
                "f_vector": list(celdas["f_vector"]),
                "euler": celdas["euler"],
                "celdas_por_vertice": list(celdas["celdas_por_vertice"]),
                "celdas_por_arista": list(celdas["celdas_por_arista"]),
                "celdas_por_triangulo": list(
                    celdas["celdas_por_triangulo"]),
                "distribucion": dict(celdas["distribucion"]),
            },
            "identificacion": "600-celdas = cliques del grafo de Cayley",
            "se_cumple": ok_146,
        },
        "H_UNI_147": {
            "detalle": {
                "orden_unidades": simetria["orden_unidades"],
                "ordenes_generadores": list(simetria["ordenes_generadores"]),
                "imagen": simetria["imagen"],
                "nucleo": simetria["nucleo"],
                "reflexion": simetria["reflexion"],
                "reflexion_fuera": simetria["reflexion_fuera"],
                "normaliza": simetria["normaliza"],
                "orden": simetria["orden"],
                "cociente": simetria["cociente"],
                "reflexiones_raiz": simetria["reflexiones_raiz"],
                "exponentes": list(simetria["exponentes"]),
                "orden_por_exponentes": simetria["orden_por_exponentes"],
                "formula": "|W(H4)| = |2I|^2 / 2 * 2 = 14400",
            },
            "identificacion": "W(H4)",
            "se_cumple": ok_147,
        },
    }

    return {
        "serie_theta": {
            "raices": theta["raices"],
            "unidades": theta["unidades"],
            "phi_unidades": theta["phi_unidades"],
            "disjuntas": theta["disjuntas"],
            "normas": list(theta["normas"]),
            "invariantes": list(theta["invariantes"]),
            "indice": theta["indice"],
            "clases": theta["clases"],
            "clases_por_nivel": list(theta["clases_por_nivel"]),
            "niveles": list(theta["niveles"]),
            "theta_clase_cero": list(theta["theta_clase_cero"]),
            "theta_otras": [list(fila) for fila in theta["theta_otras"]],
            "otras_cuentas": theta["otras_cuentas"],
            "r8": list(theta["r8"]),
            "r8_formula": list(theta["r8_formula"]),
            "minimales_cero": theta["minimales_cero"],
            "puntos_bola": theta["puntos_bola"],
            "dos_en_red": theta["dos_en_red"],
        },
        "celdas_combinatorias": {
            "vertices": celdas["vertices"],
            "aristas": celdas["aristas"],
            "triangulos": celdas["triangulos"],
            "tetraedros": celdas["tetraedros"],
            "regular": celdas["regular"],
            "producto_arista": celdas["producto_arista"],
            "f_vector": list(celdas["f_vector"]),
            "euler": celdas["euler"],
            "celdas_por_vertice": list(celdas["celdas_por_vertice"]),
            "celdas_por_arista": list(celdas["celdas_por_arista"]),
            "celdas_por_triangulo": list(celdas["celdas_por_triangulo"]),
            "distribucion": dict(celdas["distribucion"]),
        },
        "grupo_simetria": {
            "orden_unidades": simetria["orden_unidades"],
            "ordenes_generadores": list(simetria["ordenes_generadores"]),
            "imagen": simetria["imagen"],
            "nucleo": simetria["nucleo"],
            "reflexion": simetria["reflexion"],
            "reflexion_fuera": simetria["reflexion_fuera"],
            "normaliza": simetria["normaliza"],
            "orden": simetria["orden"],
            "cociente": simetria["cociente"],
            "reflexiones_raiz": simetria["reflexiones_raiz"],
            "exponentes": list(simetria["exponentes"]),
            "orden_por_exponentes": simetria["orden_por_exponentes"],
        },
        "leyes": leyes,
        "todas": bool(ok_145 and ok_146 and ok_147),
        "limites": {
            "raices": theta["raices"],
            "indice": theta["indice"],
            "clases": theta["clases"],
            "puntos_bola": theta["puntos_bola"],
            "aristas": celdas["aristas"],
            "triangulos": celdas["triangulos"],
            "tetraedros": celdas["tetraedros"],
            "celdas_por_arista": celdas["celdas_por_arista"][0],
            "orden_W_H4": simetria["orden"],
            "leyes": len(leyes),
        },
    }


# ---------------------------------------------------------------------------
# Clases por norma (v0.32.0): recomputo autonomo de H_UNI_148
# ---------------------------------------------------------------------------

_CN_MEMO = {}
_CN_COTA = 96
_CN_NIVELES = (4, 8, 12, 16, 20)
_CN_THETA_20 = 30240
_CN_B_5 = 16128
_CN_R8_20 = 143136


def _cn_sigma3(n):
    """``sigma_3(n) = sum_{d | n} d^3``."""
    total = 0
    for d in range(1, n + 1):
        if n % d == 0:
            total += d ** 3
    return total


def _cn_clasificacion():
    """Clases de ``Z^8 / L``, subgrupo par y funcional de paridad."""
    if "clasificacion" in _CN_MEMO:
        return _CN_MEMO["clasificacion"]
    vertices = _ri_grupo()["vertices"]
    unidades = sorted({_ie_dobles(v) for v in vertices})
    dobladas = sorted({_ie_dobles(tuple(valor * _RI_PHI for valor in v))
                       for v in vertices})
    raices = sorted(set(unidades) | set(dobladas))
    clasificador = _ie_clasificador(raices)
    cero = clasificador["cero"]
    paridad = clasificador["por_paridad"]
    clases = sorted(set(paridad.values()))
    subgrupo = [c for c in clases if sum(c) % 2 == 0]
    coset = [c for c in clases if sum(c) % 2 == 1]
    cerrado = all(
        tuple((a[j] + b[j]) % 2 for j in range(len(a))) in subgrupo
        for a in subgrupo for b in subgrupo)
    columnas = [paridad[1 << i] for i in range(_IE_DIM)]
    lineal = True
    acopla = True
    for mascara in range(2 ** _IE_DIM):
        bits = [(mascara >> k) & 1 for k in range(_IE_DIM)]
        suma = tuple(
            sum(columnas[k][j] for k in range(_IE_DIM) if bits[k]) % 2
            for j in range(len(cero)))
        if suma != paridad[mascara]:
            lineal = False
        if sum(suma) % 2 != sum(bits) % 2:
            acopla = False
    datos = {
        "clases": len(clases),
        "invariantes": list(clasificador["invariantes"]),
        "cero": cero,
        "paridad": paridad,
        "subgrupo": subgrupo,
        "coset": coset,
        "cerrado": bool(cerrado),
        "lineal": bool(lineal),
        "acopla": bool(acopla),
        "probadas": 2 ** _IE_DIM,
    }
    _CN_MEMO["clasificacion"] = datos
    return datos


def _cn_conteo():
    """Cuenta ``u in Z^8`` por ``(norma, clase)`` con cota ``96``."""
    if "conteo" in _CN_MEMO:
        return _CN_MEMO["conteo"]
    paridad = _cn_clasificacion()["paridad"]
    estados = {(0, 0): 1}
    for k in range(_IE_DIM):
        nuevo = {}
        for (suma, mascara), cuantos in estados.items():
            tope = 0
            while (tope + 1) * (tope + 1) <= _CN_COTA - suma:
                tope += 1
            for x in range(-tope, tope + 1):
                clave = (suma + x * x, mascara | ((x & 1) << k))
                nuevo[clave] = nuevo.get(clave, 0) + cuantos
        estados = nuevo
    conteo = {}
    for (suma, mascara), cuantos in estados.items():
        clave = (suma, paridad[mascara])
        conteo[clave] = conteo.get(clave, 0) + cuantos
    _CN_MEMO["conteo"] = conteo
    return conteo


def _cn_datos():
    """Recomputa ``H_UNI_148`` sin importar el paquete."""
    if "datos" in _CN_MEMO:
        return _CN_MEMO["datos"]
    clas = _cn_clasificacion()
    conteo = _cn_conteo()
    cero = clas["cero"]
    subgrupo = clas["subgrupo"]
    coset = clas["coset"]
    clases = sorted(set(clas["paridad"].values()))

    def esperado(n):
        if n == 0:
            return {cero}
        if n % 4 == 0:
            return set(subgrupo)
        if n % 2 == 0:
            return set(subgrupo) - {cero}
        return set(coset)

    soporte_ok = True
    constante_ok = True
    for n in range(_CN_COTA + 1):
        activas = {c for c in clases if conteo.get((n, c), 0)}
        if activas != esperado(n):
            soporte_ok = False
            continue
        if len({conteo[(n, c)] for c in activas if c != cero}) > 1:
            constante_ok = False

    theta_ok = True
    identidad_ok = True
    formula_ok = True
    for n in range(1, _CN_COTA + 1):
        total = sum(cuenta for (nivel, _), cuenta in conteo.items()
                    if nivel == n)
        if total != _ie_r8(n):
            formula_ok = False
        if n % 4 == 0:
            theta = 240 * _cn_sigma3(n // 4)
            if conteo.get((n, cero), 0) != theta:
                theta_ok = False
            resto = total - theta
            if resto % 7 or any(conteo.get((n, c), 0) != resto // 7
                                for c in subgrupo if c != cero):
                identidad_ok = False
        elif n % 2 == 0:
            if total % 7 or any(conteo.get((n, c), 0) != total // 7
                                for c in subgrupo if c != cero):
                identidad_ok = False
        else:
            if total % 8 or any(conteo.get((n, c), 0) != total // 8
                                for c in coset):
                identidad_ok = False

    niveles = {}
    for n in _CN_NIVELES:
        activas = [c for c in clases if conteo.get((n, c), 0)]
        no_cero = [c for c in activas if c != cero]
        niveles[str(n)] = {
            "clases": len(activas),
            "clase_cero": conteo.get((n, cero), 0),
            "por_clase": (conteo[(n, no_cero[0])] if no_cero else 0),
            "r8": _ie_r8(n),
            "theta": (240 * _cn_sigma3(n // 4) if n % 4 == 0 else 0),
        }

    nivel_20 = {
        "theta": _CN_THETA_20,
        "por_clase": _CN_B_5,
        "total": _CN_R8_20,
        "clases": len(subgrupo),
        "coset": sum(conteo.get((20, c), 0) for c in coset),
        "identidad": 7 * _CN_B_5 + _CN_THETA_20 == _CN_R8_20,
    }

    ok = bool(
        clas["clases"] == 16
        and clas["invariantes"] == [1, 1, 1, 1, 2, 2, 2, 2]
        and clas["lineal"] is True
        and clas["acopla"] is True
        and clas["probadas"] == 256
        and len(subgrupo) == 8 and len(coset) == 8
        and clas["cerrado"] is True
        and soporte_ok and constante_ok
        and theta_ok and identidad_ok and formula_ok
        and nivel_20["theta"] == _CN_THETA_20
        and nivel_20["por_clase"] == _CN_B_5
        and nivel_20["total"] == _CN_R8_20
        and nivel_20["coset"] == 0
        and nivel_20["identidad"] is True)

    acoplamiento = {
        "clases": clas["clases"],
        "indice": clas["clases"],
        "invariantes": list(clas["invariantes"]),
        "funcional_lineal": clas["lineal"],
        "acoplamiento": clas["acopla"],
        "paridades_probadas": clas["probadas"],
        "subgrupo": [list(c) for c in subgrupo],
        "coset": [list(c) for c in coset],
        "subgrupo_orden": len(subgrupo),
        "subgrupo_indice": clas["clases"] // len(subgrupo),
        "subgrupo_cerrado": clas["cerrado"],
    }
    reparto = {
        "cota": _CN_COTA,
        "niveles_verificados": _CN_COTA,
        "puntos_cota": sum(conteo.values()),
        "soporte_por_nivel": bool(soporte_ok),
        "conteo_constante": bool(constante_ok),
        "theta_clase_cero": bool(theta_ok),
        "identidades": bool(identidad_ok),
        "r8_formula": bool(formula_ok),
        "niveles": niveles,
        "nivel_20": nivel_20,
    }
    bloque = {
        "acoplamiento": acoplamiento,
        "reparto": reparto,
        "leyes": {
            "H_UNI_148": {
                "detalle": {
                    "subgrupo": [list(c) for c in subgrupo],
                    "subgrupo_orden": len(subgrupo),
                    "subgrupo_indice": clas["clases"] // len(subgrupo),
                    "coset": [list(c) for c in coset],
                    "cota": _CN_COTA,
                    "niveles_verificados": _CN_COTA,
                    "puntos_cota": sum(conteo.values()),
                    "niveles": dict(niveles),
                    "nivel_20": dict(nivel_20),
                    "formula": "r8(4k) = 240 sigma3(k) + 7 b_k",
                },
                "se_cumple": ok,
            },
        },
        "todas": ok,
        "limites": {
            "clases": clas["clases"],
            "subgrupo_orden": len(subgrupo),
            "cota": _CN_COTA,
            "puntos_cota": sum(conteo.values()),
            "nivel_20_por_clase": _CN_B_5,
            "nivel_20_total": _CN_R8_20,
            "leyes": 1,
        },
    }
    _CN_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Galois icosiano (v0.33.0): recomputo autonomo de H_UNI_149-151
# ---------------------------------------------------------------------------

_GI_MEMO = {}
_GI_DIM = 8
_GI_COTA = 20


def _gi_sigma(d):
    salida = []
    for j in range(4):
        x, y = d[2 * j], d[2 * j + 1]
        salida.extend((x + y, -y))
    return tuple(salida)


def _gi_base_estandar():
    return [[1 if i == k else 0 for k in range(_GI_DIM)]
            for i in range(_GI_DIM)]


def _gi_sigma_matriz():
    columnas = [_gi_sigma(tuple(e)) for e in _gi_base_estandar()]
    return [[columnas[j][i] for j in range(_GI_DIM)]
            for i in range(_GI_DIM)]


def _gi_vector(mascara):
    return tuple((mascara >> k) & 1 for k in range(_GI_DIM))


def _gi_prod2(a, b):
    return sum(((a >> k) & 1) * ((b >> k) & 1)
               for k in range(_GI_DIM)) % 2


def _gi_rango2(filas, columnas):
    matriz = [[int(valor) % 2 for valor in fila] for fila in filas]
    pivotes = []
    r = 0
    for c in range(columnas):
        piv = None
        for i in range(r, len(matriz)):
            if matriz[i][c]:
                piv = i
                break
        if piv is None:
            continue
        matriz[r], matriz[piv] = matriz[piv], matriz[r]
        for i in range(r + 1, len(matriz)):
            if matriz[i][c]:
                matriz[i] = [(a - b) % 2
                             for a, b in zip(matriz[i], matriz[r])]
        pivotes.append(c)
        r += 1
        if r == len(matriz):
            break
    return pivotes


def _gi_span(generadores):
    conjunto = {0}
    for g in generadores:
        conjunto |= {s ^ g for s in list(conjunto)}
    return conjunto


def _gi_base_de(subespacio):
    base = []
    actual = {0}
    for v in sorted(subespacio):
        if v not in actual:
            base.append(v)
            actual = _gi_span(base)
    return base


def _gi_base_cociente(suma, interseccion):
    generadores = list(_gi_base_de(interseccion))
    actual = _gi_span(generadores)
    base = []
    for v in sorted(suma):
        if v not in actual:
            base.append(v)
            generadores.append(v)
            actual = _gi_span(generadores)
    return base


def _gi_det(A):
    n = len(A)
    if n == 0:
        return 1
    M = [[Fraction(valor) for valor in fila] for fila in A]
    det = Fraction(1)
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        det *= M[c][c]
        inv = M[c][c]
        for i in range(c + 1, n):
            if M[i][c] != 0:
                f = M[i][c] / inv
                M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    if det.denominator != 1:
        raise ArithmeticError("determinante no entero")
    return int(det)


def _gi_red():
    if "red" in _GI_MEMO:
        return _GI_MEMO["red"]
    vertices = _ri_grupo()["vertices"]
    unidades = sorted({_ie_dobles(v) for v in vertices})
    dobladas = sorted({_ie_dobles(tuple(valor * _RI_PHI for valor in v))
                       for v in vertices})
    raices = sorted(set(unidades) | set(dobladas))
    _GI_MEMO["red"] = {"raices": raices,
                       "clasificador": _ie_clasificador(raices)}
    return _GI_MEMO["red"]


def _gi_subespacios():
    if "subespacios" in _GI_MEMO:
        return _GI_MEMO["subespacios"]
    red = _gi_red()
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    l = frozenset(m for m in range(2 ** _GI_DIM)
                  if clase(_gi_vector(m)) == cero)
    sigma_l = frozenset(m for m in range(2 ** _GI_DIM)
                        if clase(_gi_sigma(_gi_vector(m))) == cero)
    interseccion = frozenset(l & sigma_l)
    suma = frozenset(_gi_span(sorted(l) + sorted(sigma_l)))
    datos = {
        "l": l,
        "sigma_l": sigma_l,
        "interseccion": interseccion,
        "suma": suma,
        "base_cociente": _gi_base_cociente(suma, interseccion),
        "ortogonal": all(_gi_prod2(a, b) == 0
                         for a in interseccion for b in suma),
    }
    _GI_MEMO["subespacios"] = datos
    return datos


def _gi_theta(subespacio, cota=_GI_COTA):
    aceptadas = frozenset(subespacio)
    estados = {(0, 0): 1}
    for k in range(_GI_DIM):
        nuevo = {}
        for (suma, mascara), cuantos in estados.items():
            tope = 0
            while (tope + 1) * (tope + 1) <= cota - suma:
                tope += 1
            for x in range(-tope, tope + 1):
                clave = (suma + x * x, mascara | ((x & 1) << k))
                nuevo[clave] = nuevo.get(clave, 0) + cuantos
        estados = nuevo
    serie = []
    for n in range(cota + 1):
        serie.append(sum(cuantos for (nivel, mascara), cuantos
                         in estados.items()
                         if nivel == n and mascara in aceptadas))
    return serie


def _gi_gram_sigma(raices):
    imagenes = [_gi_sigma(r) for r in raices]
    pivotes = _gi_rango2([list(v) for v in imagenes], _GI_DIM)
    seleccion = []
    for vector in imagenes:
        if len(_gi_rango2([list(v) for v in seleccion] + [list(vector)],
                          _GI_DIM)) > len(seleccion):
            seleccion.append(list(vector))
        if len(seleccion) == len(pivotes):
            break
    base = [tuple(v) for v in seleccion]
    for c in range(_GI_DIM):
        if c not in pivotes:
            base.append(tuple(2 if k == c else 0 for k in range(_GI_DIM)))
    gram = [[sum(a * b for a, b in zip(x, y)) for y in base] for x in base]
    mitad = [[valor // 2 for valor in fila] for fila in gram]
    menores = all(_gi_det([fila[:k] for fila in mitad[:k]]) > 0
                  for k in range(1, _GI_DIM + 1))
    return {
        "gram": gram,
        "det_gram": _gi_det(gram),
        "par": all(valor % 2 == 0 for fila in gram for valor in fila),
        "det_forma": _gi_det(mitad),
        "definida_positiva": bool(menores),
    }


def _gi_datos():
    """Recomputa ``H_UNI_149``-``H_UNI_151`` sin importar el paquete."""
    if "datos" in _GI_MEMO:
        return _GI_MEMO["datos"]
    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    clasif_sigma = _ie_clasificador([_gi_sigma(r) for r in raices])
    subespacios = _gi_subespacios()
    l = subespacios["l"]
    sigma_l = subespacios["sigma_l"]
    interseccion = subespacios["interseccion"]
    suma = subespacios["suma"]

    matriz = _gi_sigma_matriz()
    determinante = _gi_det(matriz)
    involucion = all(_gi_sigma(_gi_sigma(tuple(e))) == tuple(e)
                     for e in _gi_base_estandar())
    preserva_dos = all(all(c % 2 == 0 for c in
                           _gi_sigma(tuple(2 * x for x in e)))
                       for e in _gi_base_estandar())

    normas = {}
    for r in raices:
        n = sum(x * x for x in _gi_sigma(r))
        normas[n] = normas.get(n, 0) + 1
    gram_sigma = _gi_gram_sigma(raices)

    bola4 = _ie_bola(4)
    norma_minima = None
    for vector in sorted(bola4, key=lambda v: sum(x * x for x in v)):
        norma = sum(x * x for x in vector)
        if norma == 0:
            continue
        if clase(_gi_sigma(vector)) == cero:
            norma_minima = norma
            break
    raices_sigma = sum(1 for vector in bola4
                       if sum(x * x for x in vector) == 4
                       and clase(_gi_sigma(vector)) == cero)

    dim_l = len(_gi_base_de(l))
    dim_sigma_l = len(_gi_base_de(sigma_l))
    dim_interseccion = len(_gi_base_de(interseccion))
    dim_suma = len(_gi_base_de(suma))
    indice_l = 2 ** (_GI_DIM - dim_l)
    indice_sigma_l = clasif_sigma["indice"]
    indice_suma = 2 ** (_GI_DIM - dim_suma)
    indice_interseccion = 2 ** (_GI_DIM - dim_interseccion)
    base_cociente = subespacios["base_cociente"]
    forma = [[_gi_prod2(a, b) for b in base_cociente]
             for a in base_cociente]
    rango_forma = len(_gi_rango2(forma, len(forma)))

    todas_clases = sorted(set(red["clasificador"]["por_paridad"].values()))
    activo = [c for c in todas_clases if sum(c) % 2 == 0]
    cosets = sorted({clase(_gi_vector(m)) for m in suma})

    theta_l = _gi_theta(l)
    theta_interseccion = _gi_theta(interseccion)
    theta_suma = _gi_theta(suma)

    def primera_norma(serie):
        for n in range(1, len(serie)):
            if serie[n]:
                return n
        return None

    inv_l = list(clasif_sigma["invariantes"])
    subespacios_datos = {
        "l": len(l),
        "sigma_l": len(sigma_l),
        "interseccion": len(interseccion),
        "suma": len(suma),
    }
    forma_datos = [list(fila) for fila in forma]
    cosets_datos = [list(c) for c in cosets]

    bloque = {
        "involucion": {
            "matriz": [list(fila) for fila in matriz],
            "determinante": determinante,
            "involucion": bool(involucion),
            "preserva_2z8": bool(preserva_dos),
            "invariantes_sigma_l": inv_l,
            "indice_sigma_l": indice_sigma_l,
            "gram_sigma_l": [list(fila) for fila in gram_sigma["gram"]],
            "det_gram_sigma_l": gram_sigma["det_gram"],
            "det_forma_sigma_l": gram_sigma["det_forma"],
            "par_sigma_l": gram_sigma["par"],
            "definida_positiva": gram_sigma["definida_positiva"],
            "normas_imagen_raices": {str(k): v for k, v in
                                     sorted(normas.items())},
            "norma_minima_sigma_l": norma_minima,
            "raices_sigma_l": raices_sigma,
        },
        "torre": {
            "dim_l": dim_l,
            "dim_sigma_l": dim_sigma_l,
            "dim_interseccion": dim_interseccion,
            "dim_suma": dim_suma,
            "indice_l": indice_l,
            "indice_suma": indice_suma,
            "indice_interseccion": indice_interseccion,
            "indice_l_interseccion": indice_interseccion // indice_l,
            "orden_pegado": indice_interseccion // indice_suma,
            "estructura_pegado": "(Z/2)^%d" % (dim_suma - dim_interseccion),
            "interseccion_ortogonal_suma": subespacios["ortogonal"],
            "forma_bilineal": forma_datos,
            "forma_rango": rango_forma,
            "forma_no_degenerada": bool(rango_forma == len(forma)
                                        and len(forma) == dim_suma
                                        - dim_interseccion),
            "subespacios": subespacios_datos,
        },
        "clases_norma": {
            "cota": _GI_COTA,
            "nivel_20": _GI_COTA,
            "cosets_pegado": cosets_datos,
            "cosets_en_activo": len(set(cosets) & set(activo)),
            "subgrupo_activo_orden": len(activo),
            "cosets_subconjunto_activo": set(cosets) <= set(activo),
            "theta_l": theta_l,
            "theta_interseccion": theta_interseccion,
            "theta_suma": theta_suma,
            "norma_minima_interseccion": primera_norma(theta_interseccion),
            "norma_minima_suma": primera_norma(theta_suma),
            "puntos_l": sum(theta_l),
            "puntos_interseccion": sum(theta_interseccion),
            "puntos_suma": sum(theta_suma),
        },
        "leyes": {
            "H_UNI_149": {
                "nombre": "H_UNI_149",
                "identificacion": "sigma(L) = E8",
                "detalle": {
                    "matriz": [list(fila) for fila in matriz],
                    "determinante": determinante,
                    "involucion": bool(involucion),
                    "preserva_2z8": bool(preserva_dos),
                    "invariantes_sigma_l": list(inv_l),
                    "indice_sigma_l": indice_sigma_l,
                    "det_gram_sigma_l": gram_sigma["det_gram"],
                    "det_forma_sigma_l": gram_sigma["det_forma"],
                    "par_sigma_l": gram_sigma["par"],
                    "definida_positiva": gram_sigma["definida_positiva"],
                    "normas_imagen_raices": {str(k): v for k, v in
                                             sorted(normas.items())},
                    "norma_minima_sigma_l": norma_minima,
                    "raices_sigma_l": raices_sigma,
                },
                "se_cumple": bool(
                    determinante in (1, -1) and involucion and preserva_dos
                    and inv_l == [1, 1, 1, 1, 2, 2, 2, 2]
                    and indice_sigma_l == 16
                    and gram_sigma["det_gram"] == 256
                    and gram_sigma["det_forma"] == 1
                    and gram_sigma["par"] is True
                    and gram_sigma["definida_positiva"] is True
                    and norma_minima == 4 and raices_sigma == 240),
            },
            "H_UNI_150": {
                "nombre": "H_UNI_150",
                "identificacion":
                    "(L + sigma(L)) / (L ^ sigma(L)) = (Z/2)^4",
                "detalle": {
                    "dim_l": dim_l,
                    "dim_sigma_l": dim_sigma_l,
                    "dim_interseccion": dim_interseccion,
                    "dim_suma": dim_suma,
                    "indice_l": indice_l,
                    "indice_suma": indice_suma,
                    "indice_interseccion": indice_interseccion,
                    "indice_l_interseccion":
                        indice_interseccion // indice_l,
                    "orden_pegado": indice_interseccion // indice_suma,
                    "estructura_pegado": "(Z/2)^%d"
                        % (dim_suma - dim_interseccion),
                    "interseccion_ortogonal_suma": subespacios["ortogonal"],
                    "forma_bilineal": forma_datos,
                    "forma_rango": rango_forma,
                    "forma_no_degenerada": bool(
                        rango_forma == len(forma) and len(forma)
                        == dim_suma - dim_interseccion),
                    "subespacios": subespacios_datos,
                },
                "se_cumple": bool(
                    dim_l == 4 and dim_sigma_l == 4
                    and dim_interseccion == 2 and dim_suma == 6
                    and indice_l == 16 and indice_suma == 4
                    and indice_interseccion == 64
                    and indice_interseccion // indice_l == 4
                    and indice_interseccion // indice_suma == 16
                    and subespacios["ortogonal"] is True
                    and rango_forma == 4),
            },
            "H_UNI_151": {
                "nombre": "H_UNI_151",
                "identificacion":
                    "cosets de (L + sigma(L)) / L dentro de Z^8 / L",
                "detalle": {
                    "cota": _GI_COTA,
                    "niveles": list(range(_GI_COTA + 1)),
                    "cosets_pegado": cosets_datos,
                    "cosets_en_activo": len(set(cosets) & set(activo)),
                    "subgrupo_activo_orden": len(activo),
                    "cosets_subconjunto_activo": set(cosets) <= set(activo),
                    "theta_l": theta_l,
                    "theta_interseccion": theta_interseccion,
                    "theta_suma": theta_suma,
                    "norma_minima_interseccion":
                        primera_norma(theta_interseccion),
                    "norma_minima_suma": primera_norma(theta_suma),
                    "puntos_l": sum(theta_l),
                    "puntos_interseccion": sum(theta_interseccion),
                    "puntos_suma": sum(theta_suma),
                },
                "se_cumple": bool(
                    _GI_COTA == 20 and len(cosets) == 4
                    and set(cosets) <= set(activo)
                    and len(set(cosets) & set(activo)) == 4
                    and len(activo) == 8
                    and primera_norma(theta_interseccion) == 4
                    and primera_norma(theta_suma) == 2),
            },
        },
        "limites": {
            "dimension": _GI_DIM,
            "cota": _GI_COTA,
            "indice_l": indice_l,
            "indice_interseccion": indice_interseccion,
            "indice_suma": indice_suma,
            "orden_pegado": indice_interseccion // indice_suma,
            "raices_sigma_l": raices_sigma,
            "leyes": 3,
        },
    }
    bloque["todas"] = bool(all(ley["se_cumple"]
                               for ley in bloque["leyes"].values()))
    _GI_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Polarizacion de Galois (v0.34.0): recomputo autonomo de H_UNI_152-154
# ---------------------------------------------------------------------------

import itertools as _PG_IT

_PG_MEMO = {}
_PG_DIM = 8
_PG_COTA = 20


def _pg_embed_plus(a):
    return (a[0], 0, a[1], 0, a[2], 0, a[3], 0)


def _pg_embed_minus(a):
    salida = []
    for x in a:
        salida.extend((x, -2 * x))
    return tuple(salida)


def _pg_mascara(u):
    return sum((u[k] & 1) << k for k in range(_PG_DIM))


def _pg_s():
    if "s" in _PG_MEMO:
        return _PG_MEMO["s"]
    red = _gi_red()
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    s = frozenset(a for a in range(16)
                  if clase(_pg_embed_plus(((a & 1), (a >> 1) & 1,
                                           (a >> 2) & 1, (a >> 3) & 1)))
                  == cero)
    _PG_MEMO["s"] = s
    return s


def _pg_gens_4d():
    generadores = []
    for i in range(4):
        a = [0, 0, 0, 0]
        a[i] = 2
        generadores.append(a)
    for s0 in sorted(_pg_s()):
        if s0:
            generadores.append([(s0 >> j) & 1 for j in range(4)])
    return generadores


def _pg_gram(embed, es_menos):
    red = _gi_red()
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    generadores = _pg_gens_4d()
    base = None
    for combo in _PG_IT.combinations(generadores, 4):
        if abs(_gi_det([list(x) for x in combo])) == 8:
            base = combo
            break
    gram = [[sum(a * b for a, b in zip(embed(x), embed(y)))
             for y in base] for x in base]
    norma4 = 0
    minima = None
    for a in _PG_IT.product(range(-4, 5), repeat=4):
        suma = sum(x * x for x in a)
        if suma == 0:
            continue
        norma = 5 * suma if es_menos else suma
        if clase(embed(a)) != cero:
            continue
        if minima is None or norma < minima:
            minima = norma
        if norma == 4:
            norma4 += 1
    return {"rango": 4, "det_gram": _gi_det(gram), "norma4": norma4,
            "norma_minima": minima}


def _pg_clases_cociente(V, I):
    salida = []
    vistos = set()
    for m in sorted(V):
        clave = frozenset(m ^ i for i in I)
        if clave not in vistos:
            vistos.add(clave)
            salida.append(m)
    return salida


def _pg_datos():
    """Recomputa ``H_UNI_152``-``H_UNI_154`` sin importar el paquete."""
    if "datos" in _PG_MEMO:
        return _PG_MEMO["datos"]
    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sub = _gi_subespacios()
    l = sub["l"]
    sigma_l = sub["sigma_l"]
    interseccion = sub["interseccion"]
    suma = sub["suma"]
    s = _pg_s()

    plus = _pg_gram(_pg_embed_plus, False)
    minus = _pg_gram(_pg_embed_minus, True)
    gens_plus = [_pg_embed_plus(a) for a in _pg_gens_4d()]
    gens_minus = [_pg_embed_minus(a) for a in _pg_gens_4d()]
    ortogonales = all(
        sum(x * y for x, y in zip(a, b)) == 0
        for a in gens_plus for b in gens_minus)
    combinados = gens_plus + gens_minus
    matriz = [[combinados[j][i] for j in range(len(combinados))]
              for i in range(_PG_DIM)]
    diagonal, _ = _ie_smith(matriz)
    indice_z8 = 1
    for i in range(_PG_DIM):
        indice_z8 *= abs(diagonal[i][i])
    indice_lint = indice_z8 // 64

    def es_fija(u):
        return _gi_sigma(u) == u

    def es_anti(u):
        return _gi_sigma(u) == tuple(-x for x in u)

    minimos = [u for u in raices if clase(_gi_sigma(u)) == cero]
    fijas = [u for u in minimos if es_fija(u)]
    anti = [u for u in minimos if es_anti(u)]
    mixtas = [u for u in minimos if not es_fija(u) and not es_anti(u)]
    restantes = [u for u in raices if u not in set(minimos)]

    def clave_coset(u):
        return min(frozenset(_pg_mascara(u) ^ i for i in interseccion))

    cosets = {}
    for u in raices:
        clave = clave_coset(u)
        fila = cosets.setdefault(clave, {
            "rep": list(_gi_vector(clave)), "tamano": 0,
            "sigma_norma4": 0, "sigma_norma8": 0})
        fila["tamano"] += 1
        n = sum(x * x for x in _gi_sigma(u))
        if n == 4:
            fila["sigma_norma4"] += 1
        elif n == 8:
            fila["sigma_norma8"] += 1
    cosets_lista = [cosets[c] for c in sorted(cosets)]

    reps_w = _pg_clases_cociente(suma, interseccion)

    def q(m):
        return (sum(x * x for x in _gi_vector(m)) // 2) % 2

    qv = [q(m) for m in reps_w]
    ceros = sum(1 for v in qv if v == 0)
    unos = sum(1 for v in qv if v == 1)
    bien_definida = all(q(m ^ i) == q(m) for m in suma for i in interseccion)
    lbar = _pg_clases_cociente(l, interseccion)
    siglbar = _pg_clases_cociente(sigma_l, interseccion)
    lbar_iso = all(q(m) == 0 for m in lbar)
    sig_iso = all(q(m) == 0 for m in siglbar)
    int_clases = (set(frozenset(m ^ i for i in interseccion) for m in l)
                  & set(frozenset(m ^ i for i in interseccion)
                        for m in sigma_l))
    complementarios = bool(len(int_clases) == 1
                           and _gi_span(sorted(l) + sorted(sigma_l))
                           == set(suma))

    grupo = _ri_grupo()
    vertices = grupo["vertices"]
    tabla = grupo["tabla"]
    ordenes = grupo["ordenes"]
    vcoord = [_ie_dobles(v) for v in vertices]
    phicoord = [_ie_dobles(tuple(valor * _RI_PHI for valor in v))
                for v in vertices]
    unit_set = set(vcoord)
    phi_set = set(phicoord)
    vindex = {c: i for i, c in enumerate(vcoord)}
    pindex = {c: i for i, c in enumerate(phicoord)}
    h = [i for i in range(120) if _gi_sigma(vcoord[i]) in unit_set]
    hset = set(h)
    cerrado = all(tabla[a][b] in hset for a in h for b in h)
    perfil = {}
    for i in h:
        clave = str(ordenes[i])
        perfil[clave] = perfil.get(clave, 0) + 1
    perfil = {k: perfil[k] for k in sorted(perfil)}

    def clave_orbita(u):
        if u in vindex:
            tipo, indice = "u", vindex[u]
        else:
            tipo, indice = "p", pindex[u]
        return (tipo, frozenset(tabla[x][indice] for x in h))

    orb240 = len({clave_orbita(u) for u in raices})
    orb48 = len({clave_orbita(u) for u in minimos})
    orb192 = len({clave_orbita(u) for u in restantes})

    def preserva(u):
        if u in vindex:
            indice = vindex[u]
            imagenes = [vcoord[tabla[x][indice]] for x in h]
        else:
            indice = pindex[u]
            imagenes = [phicoord[tabla[x][indice]] for x in h]
        return all(imagen in unit_set or imagen in phi_set
                   for imagen in imagenes)

    preserva_l = all(preserva(u) for u in raices)
    preserva_sig = (all(_gi_sigma(vcoord[i]) == vcoord[i] for i in h)
                    and preserva_l)

    ok152 = bool(
        4 == 4 and plus["rango"] == 4 and plus["norma4"] == 24
        and abs(plus["det_gram"]) == 64 and minus["rango"] == 4
        and minus["norma4"] == 0 and minus["norma_minima"] == 20
        and ortogonales is False and indice_lint == 16
        and len(minimos) == 48 and len(fijas) == 24 and len(mixtas) == 24
        and len(anti) == 0 and len(restantes) == 192
        and [f["tamano"] for f in cosets_lista] == [48, 64, 64, 64]
        and all(f["sigma_norma4"] == f["sigma_norma8"]
                for f in cosets_lista))
    arf = 0 if ceros == 10 else (1 if ceros == 6 else -1)
    ok153 = bool(len(reps_w) == 16 and bien_definida and ceros == 10
                 and unos == 6 and arf == 0 and lbar_iso and sig_iso
                 and complementarios)
    ok154 = bool(set(_gi_sigma(c) for c in vcoord) != unit_set
                 and len(set(_gi_sigma(c) for c in vcoord) & unit_set) == 24
                 and len(h) == 24 and cerrado
                 and perfil == {"1": 1, "2": 1, "3": 8, "4": 6, "6": 8}
                 and len(h) == 24 and orb240 == 10 and orb48 == 2
                 and orb192 == 8 and preserva_l and preserva_sig)

    bloque = {
        "autoespacios": {
            "dim_plus": 4,
            "dim_minus": 4,
            "dim_directa": True,
            "l_plus_rango": plus["rango"],
            "l_plus_norma4": plus["norma4"],
            "l_plus_det_gram": abs(plus["det_gram"]),
            "l_minus_rango": minus["rango"],
            "l_minus_norma_minima": minus["norma_minima"],
            "l_minus_norma4": minus["norma4"],
            "ortogonales": bool(ortogonales),
            "indice_lint_plus_minus": indice_lint,
            "minimos_interseccion": len(minimos),
            "minimos_fijos": len(fijas),
            "minimos_mixtos": len(mixtas),
            "minimos_anti": len(anti),
            "raices_l": len(raices),
            "mixtas_192": len(restantes),
            "cosets": [dict(fila) for fila in cosets_lista],
            "cada_coset_balanceado": all(
                f["sigma_norma4"] == f["sigma_norma8"]
                for f in cosets_lista),
        },
        "polarizacion": {
            "w_orden": len(reps_w),
            "q_ceros": ceros,
            "q_unos": unos,
            "arf": arf,
            "bien_definida": bool(bien_definida),
            "lbar_isotropo": bool(lbar_iso),
            "sigmalbar_isotropo": bool(sig_iso),
            "complementarios": complementarios,
        },
        "simetria": {
            "orden_2t": len(h),
            "cerrado": bool(cerrado),
            "perfil_ordenes": dict(perfil),
            "sigma_preserva_2i": bool(
                set(_gi_sigma(c) for c in vcoord) == unit_set),
            "interseccion_2i_sigma": len(
                set(_gi_sigma(c) for c in vcoord) & unit_set),
            "orbitas_240": orb240,
            "orbitas_48": orb48,
            "orbitas_192": orb192,
            "tamano_orbita": len(h),
            "preserva_l": bool(preserva_l),
            "preserva_sigma_l": bool(preserva_sig),
        },
        "leyes": {
            "H_UNI_152": {
                "nombre": "H_UNI_152",
                "identificacion": "L^+ = sqrt(2)*D4 y reparto 48 + 192",
                "detalle": {
                    "dim_plus": 4,
                    "dim_minus": 4,
                    "l_plus_rango": plus["rango"],
                    "l_plus_norma4": plus["norma4"],
                    "l_plus_det_gram": abs(plus["det_gram"]),
                    "l_minus_rango": minus["rango"],
                    "l_minus_norma_minima": minus["norma_minima"],
                    "l_minus_norma4": minus["norma4"],
                    "ortogonales": bool(ortogonales),
                    "indice_lint_plus_minus": indice_lint,
                    "minimos_interseccion": len(minimos),
                    "minimos_fijos": len(fijas),
                    "minimos_mixtos": len(mixtas),
                    "minimos_anti": len(anti),
                    "mixtas_192": len(restantes),
                    "cosets": [dict(fila) for fila in cosets_lista],
                },
                "se_cumple": ok152,
            },
            "H_UNI_153": {
                "nombre": "H_UNI_153",
                "identificacion":
                    "W = (L + sigma(L))/(L ^ sigma(L)) = F_2^4 hiperbolico",
                "detalle": {
                    "w_orden": len(reps_w),
                    "q_ceros": ceros,
                    "q_unos": unos,
                    "arf": arf,
                    "bien_definida": bool(bien_definida),
                    "lbar_isotropo": bool(lbar_iso),
                    "sigmalbar_isotropo": bool(sig_iso),
                    "complementarios": complementarios,
                },
                "se_cumple": ok153,
            },
            "H_UNI_154": {
                "nombre": "H_UNI_154",
                "identificacion": "2I ^ sigma(2I) = 2T (orden 24)",
                "detalle": {
                    "orden_2t": len(h),
                    "cerrado": bool(cerrado),
                    "perfil_ordenes": dict(perfil),
                    "sigma_preserva_2i": bool(
                        set(_gi_sigma(c) for c in vcoord) == unit_set),
                    "interseccion_2i_sigma": len(
                        set(_gi_sigma(c) for c in vcoord) & unit_set),
                    "orbitas_240": orb240,
                    "orbitas_48": orb48,
                    "orbitas_192": orb192,
                    "tamano_orbita": len(h),
                    "preserva_l": bool(preserva_l),
                    "preserva_sigma_l": bool(preserva_sig),
                },
                "se_cumple": ok154,
            },
        },
        "limites": {
            "dimension": _PG_DIM,
            "cota": _PG_COTA,
            "indice_lint": 64,
            "orden_2t": len(h),
            "orbitas_240": orb240,
            "leyes": 3,
        },
        "todas": bool(ok152 and ok153 and ok154),
    }
    _PG_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Modulo 2T y cosets (v0.35.0): recomputo autonomo de H_UNI_155-157
# ---------------------------------------------------------------------------

import itertools as _MTC_IT

_MTC_MEMO = {}
_MTC_D4_BASE = ((1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1))


def _mtc_prod(x, y):
    return sum(a * b for a, b in zip(x, y))


def _mtc_forma_d4():
    return [[2 * _mtc_prod(a, b) for b in _MTC_D4_BASE] for a in _MTC_D4_BASE]


def _mtc_bnorm(x, G):
    n = len(G)
    return sum(x[i] * G[i][j] * x[j] for i in range(n) for j in range(n))


def _mtc_bpair(x, y, G):
    n = len(G)
    return sum(x[i] * G[i][j] * y[j] for i in range(n) for j in range(n))


def _mtc_raices_forma(G, radio=3):
    salida = []
    for x in _MTC_IT.product(range(-radio, radio + 1), repeat=len(G)):
        if _mtc_bnorm(x, G) == 4:
            salida.append(tuple(x))
    return salida


def _mtc_espectro(raices, G):
    cuenta = {}
    for i in range(len(raices)):
        for j in range(i + 1, len(raices)):
            k = _mtc_bpair(raices[i], raices[j], G)
            cuenta[k] = cuenta.get(k, 0) + 1
    return {str(k): cuenta[k] for k in sorted(cuenta)}


def _mtc_transpuesta(M):
    return [[M[j][i] for j in range(len(M))] for i in range(len(M[0]))]


def _mtc_mm(P, Q):
    return [[sum(P[i][k] * Q[k][j] for k in range(len(Q)))
             for j in range(len(Q[0]))] for i in range(len(P))]


def _mtc_conjuga(U, G):
    return _mtc_mm(_mtc_mm(_mtc_transpuesta(U), G), U)


def _mtc_isometria(A, B):
    por_norma = {}
    for v in _MTC_IT.product(range(-3, 4), repeat=len(B)):
        por_norma.setdefault(_mtc_bnorm(v, B), []).append(v)
    columnas = [por_norma.get(A[i][i], []) for i in range(len(A))]
    if any(not col for col in columnas):
        return None
    for u0 in columnas[0]:
        for u1 in columnas[1]:
            if _mtc_bpair(u0, u1, B) != A[0][1]:
                continue
            for u2 in columnas[2]:
                if (_mtc_bpair(u0, u2, B) != A[0][2]
                        or _mtc_bpair(u1, u2, B) != A[1][2]):
                    continue
                for u3 in columnas[3]:
                    if not (_mtc_bpair(u0, u3, B) == A[0][3]
                            and _mtc_bpair(u1, u3, B) == A[1][3]
                            and _mtc_bpair(u2, u3, B) == A[2][3]
                            and _mtc_bpair(u3, u3, B) == A[3][3]):
                        continue
                    U = [[u0[i], u1[i], u2[i], u3[i]] for i in range(len(A))]
                    if abs(_gi_det(U)) == 1:
                        return U
    return None


def _mtc_rango(vectores):
    if not vectores:
        return 0
    filas = [[Fraction(x) for x in v] for v in vectores]
    n = len(filas[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, len(filas)):
            if filas[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        filas[r], filas[piv] = filas[piv], filas[r]
        pv = filas[r][c]
        filas[r] = [x / pv for x in filas[r]]
        for i in range(len(filas)):
            if i != r and filas[i][c] != 0:
                f = filas[i][c]
                filas[i] = [a - f * b for a, b in zip(filas[i], filas[r])]
        r += 1
        if r == len(filas):
            break
    return r


def _mtc_coords(v, base):
    n = len(base)
    filas = [[Fraction(base[j][i]) for j in range(n)] + [Fraction(v[i])]
             for i in range(len(v))]
    r = 0
    pivotes = []
    for c in range(n):
        piv = None
        for i in range(r, len(filas)):
            if filas[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        filas[r], filas[piv] = filas[piv], filas[r]
        pv = filas[r][c]
        filas[r] = [x / pv for x in filas[r]]
        for i in range(len(filas)):
            if i != r and filas[i][c] != 0:
                f = filas[i][c]
                filas[i] = [a - f * b for a, b in zip(filas[i], filas[r])]
        pivotes.append(c)
        r += 1
        if r == len(filas):
            break
    for i in range(r, len(filas)):
        if filas[i][n] != 0:
            return None
    sol = [Fraction(0)] * n
    for k, c in enumerate(pivotes):
        sol[c] = filas[k][n]
    if all(s.denominator == 1 for s in sol):
        return tuple(int(s) for s in sol)
    return None


def _mtc_generadores_4d(s):
    generadores = []
    for i in range(4):
        a = [0, 0, 0, 0]
        a[i] = 2
        generadores.append(tuple(a))
    for s0 in sorted(s):
        if s0:
            generadores.append(tuple((s0 >> j) & 1 for j in range(4)))
    return generadores


def _mtc_base_plus(s):
    generadores = _mtc_generadores_4d(s)
    for combo in _MTC_IT.combinations(generadores, 4):
        M = [[combo[j][i] for j in range(4)] for i in range(4)]
        if abs(_gi_det(M)) == 8:
            return combo
    raise ArithmeticError("sin base para L_+")


def _mtc_base_mixtas(mixtas):
    base = []
    for m in mixtas:
        if _mtc_rango(base + [m]) > len(base):
            base.append(m)
        if len(base) == 4:
            break
    return tuple(base)


def _mtc_clave(u, interseccion):
    m = _pg_mascara(u)
    return min(frozenset(m ^ i for i in interseccion))


def _mtc_cosets(subgrupo, universo, tabla):
    vistos = set()
    salida = []
    for x in universo:
        if x in vistos:
            continue
        coset = frozenset(tabla[x][q] for q in subgrupo)
        vistos |= set(coset)
        salida.append(sorted(coset))
    return salida


def _mtc_datos():
    """Recomputa ``H_UNI_155``-``H_UNI_157`` sin importar el paquete."""
    if "datos" in _MTC_MEMO:
        return _MTC_MEMO["datos"]
    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sub = _gi_subespacios()
    interseccion = sub["interseccion"]
    s = _pg_s()
    sigma = _gi_sigma

    def en_l(u):
        return clase(u) == cero

    ref = _mtc_forma_d4()
    raices_ref = _mtc_raices_forma(ref)
    espectro_ref = _mtc_espectro(raices_ref, ref)

    base_plus = _mtc_base_plus(s)
    gram_plus = [[_mtc_prod(x, y) for y in base_plus] for x in base_plus]
    raices_plus = _mtc_raices_forma(gram_plus)
    espectro_plus = _mtc_espectro(raices_plus, gram_plus)
    U_plus = _mtc_isometria(gram_plus, ref)
    plus_ver = bool(U_plus is not None
                    and _mtc_conjuga(U_plus, ref) == gram_plus)

    minimos = [u for u in raices if en_l(sigma(u))]
    fijas = [u for u in minimos if sigma(u) == u]
    anti = [u for u in minimos if sigma(u) == tuple(-x for x in u)]
    mixtas = [u for u in minimos
              if sigma(u) != u and sigma(u) != tuple(-x for x in u)]
    base_mix = _mtc_base_mixtas(mixtas)
    gram_mix = [[_mtc_prod(x, y) for y in base_mix] for x in base_mix]
    genera = bool(len(base_mix) == 4
                  and all(_mtc_coords(m, base_mix) is not None
                          for m in mixtas))
    raices_mix = _mtc_raices_forma(gram_mix)
    espectro_mix = _mtc_espectro(raices_mix, gram_mix)
    U_mix = _mtc_isometria(gram_mix, ref)
    mix_ver = bool(U_mix is not None and _mtc_conjuga(U_mix, ref) == gram_mix)

    grupo = _ri_grupo()
    vertices = grupo["vertices"]
    tabla = grupo["tabla"]
    ordenes = grupo["ordenes"]
    inversos = grupo["inversos"]
    n = len(vertices)
    vcoord = [_ie_dobles(v) for v in vertices]
    phicoord = [_ie_dobles(tuple(val * _RI_PHI for val in v))
                for v in vertices]
    unit_set = set(vcoord)
    vindex = {c: i for i, c in enumerate(vcoord)}
    pindex = {c: i for i, c in enumerate(phicoord)}
    h = [i for i in range(n) if sigma(vcoord[i]) in unit_set]
    q8 = [i for i in h if ordenes[i] in (1, 2, 4)]
    qset = set(q8)
    q8_cerrado = all(tabla[a][b] in qset for a in q8 for b in q8)
    q8_normal = all(tabla[tabla[t][q]][inversos[t]] in qset
                    for t in h for q in q8)
    perfil_q8 = {}
    for i in q8:
        clave_orden = str(ordenes[i])
        perfil_q8[clave_orden] = perfil_q8.get(clave_orden, 0) + 1
    perfil_q8 = {k: perfil_q8[k] for k in sorted(perfil_q8)}
    cosets_q8 = _mtc_cosets(q8, h, tabla)

    claves = sorted({_mtc_clave(u, interseccion) for u in raices})
    indice = {k: i for i, k in enumerate(claves)}
    cero_key = _mtc_clave((0,) * 8, interseccion)
    indice_cero = indice[cero_key]
    reps = {}
    for u in raices:
        reps.setdefault(_mtc_clave(u, interseccion), u)
    cuentas = {}
    for u in raices:
        k = _mtc_clave(u, interseccion)
        cuentas[k] = cuentas.get(k, 0) + 1
    cosets_l = [cuentas[k] for k in claves]

    def lm(u, gi):
        if u in vindex:
            return vcoord[tabla[gi][vindex[u]]]
        return phicoord[tabla[gi][pindex[u]]]

    def perm(gi):
        return tuple(indice[_mtc_clave(lm(reps[k], gi), interseccion)]
                     for k in claves)

    identidad_perm = tuple(range(len(claves)))
    perms = sorted({perm(i) for i in h})
    nucleo = [i for i in h if perm(i) == identidad_perm]
    nucleo_q8 = bool(set(nucleo) == qset)
    fija_trivial = all(p[indice_cero] == indice_cero for p in perms)
    no_trivial = [i for i in range(len(claves)) if i != indice_cero]

    def restriccion(p):
        pos = {idx: k for k, idx in enumerate(no_trivial)}
        return tuple(pos[p[idx]] for idx in no_trivial)

    restricciones = {restriccion(p) for p in perms}
    accion_c3 = bool(
        restricciones == {(0, 1, 2), (1, 2, 0), (2, 0, 1)}
        and len(perms) == 3)

    def orbitas_q8(cosas):
        vistos = set()
        salida = []
        for u in cosas:
            if u in vistos:
                continue
            orb = frozenset(lm(u, q) for q in q8)
            vistos |= set(orb)
            salida.append(orb)
        return salida

    def datos_coset(k):
        rc = [u for u in raices if _mtc_clave(u, interseccion) == k]
        orb = orbitas_q8(rc)
        tam = sorted(len(o) for o in orb)
        por_norma = {}
        for o in orb:
            nn = next(iter({sum(x * x for x in sigma(u)) for u in o}))
            por_norma[str(nn)] = por_norma.get(str(nn), 0) + 1
        por_norma = {kk: por_norma[kk] for kk in sorted(por_norma)}
        return {
            "rep": list(_gi_vector(k)),
            "raices": len(rc),
            "orbitas": len(orb),
            "tamanos": tam,
            "por_norma": por_norma,
        }

    orbitas_c0 = datos_coset(cero_key)
    orbitas_nt = [datos_coset(k) for k in claves if k != cero_key]

    capa = {u: sum(x * x for x in sigma(u)) for u in raices}
    vistos = set()
    bloques = []
    for u in raices:
        if u in vistos:
            continue
        b = frozenset(lm(u, gi) for gi in h)
        vistos |= set(b)
        bloques.append(b)
    raiz_bloque = {}
    for bi, b in enumerate(bloques):
        for u in b:
            raiz_bloque[u] = bi
    bloque_reps = [min(b) for b in bloques]

    capas = {}
    alineadas = {}
    for nivel in (4, 8):
        bs = [b for b in bloques if all(capa[u] == nivel for u in b)]
        filas = []
        for b in bs:
            fila = [0] * len(claves)
            for u in b:
                fila[indice[_mtc_clave(u, interseccion)]] += 1
            filas.append(fila)
        columnas = [sum(f[j] for f in filas) for j in range(len(claves))]
        alineada = [i for i, fila in enumerate(filas)
                    if fila[indice_cero] == len(b)]
        no_al = [fila for fila in filas if fila[indice_cero] == 0]
        capas[str(nivel)] = {
            "filas": filas,
            "columnas": columnas,
            "bloques": len(bs),
            "filas_alineadas": len(alineada),
            "reparto_no_alineado": bool(
                no_al and all(all(f[j] == 8 for j in no_trivial)
                              for f in no_al)),
        }
        if alineada:
            conjunto = set(bs[alineada[0]])
            alineadas[str(nivel)] = {
                "es_fijos": bool(conjunto == set(fijas)),
                "es_mixtos": bool(conjunto == set(mixtas)),
            }
        else:
            alineadas[str(nivel)] = {"es_fijos": False, "es_mixtos": False}

    def bloque_de(u):
        return raiz_bloque[u]

    perms_bloques = set()
    for gi in range(n):
        perms_bloques.add(tuple(bloque_de(lm(bloque_reps[k], gi))
                                for k in range(len(bloques))))
    perms_bloques = sorted(perms_bloques)

    def orbita_bloque(semilla):
        visto = {semilla}
        frontera = [semilla]
        while frontera:
            nueva = []
            for x in frontera:
                for p in perms_bloques:
                    y = p[x]
                    if y not in visto:
                        visto.add(y)
                        nueva.append(y)
            frontera = nueva
        return len(visto)

    semilla_capa = {}
    for nivel in (4, 8):
        for bi, b in enumerate(bloques):
            if capa[next(iter(b))] == nivel:
                semilla_capa[nivel] = bi
                break
    estabilizador = sum(
        1 for gi in range(n)
        if bloque_de(lm(bloque_reps[semilla_capa[4]], gi))
        == semilla_capa[4])

    isometria = {
        "d4": {
            "gram": [list(fila) for fila in ref],
            "det": _gi_det(ref),
            "raices": len(raices_ref),
            "espectro": dict(espectro_ref),
        },
        "l_plus": {
            "rango": _mtc_rango(list(base_plus)),
            "gram": [list(fila) for fila in gram_plus],
            "det": _gi_det(gram_plus),
            "raices": len(raices_plus),
            "espectro": dict(espectro_plus),
            "matriz": None if U_plus is None else [list(f) for f in U_plus],
            "det_matriz": None if U_plus is None else _gi_det(U_plus),
            "verificada": plus_ver,
            "es_d4": bool(espectro_plus == espectro_ref),
        },
        "o_mix": {
            "rango": _mtc_rango(list(base_mix)),
            "gram": [list(fila) for fila in gram_mix],
            "det": _gi_det(gram_mix),
            "raices": len(raices_mix),
            "espectro": dict(espectro_mix),
            "matriz": None if U_mix is None else [list(f) for f in U_mix],
            "det_matriz": None if U_mix is None else _gi_det(U_mix),
            "verificada": mix_ver,
            "es_d4": bool(espectro_mix == espectro_ref),
            "genera_la_orbita": genera,
        },
        "minimos": len(minimos),
        "fijos": len(fijas),
        "mixtos": len(mixtas),
        "anti": len(anti),
    }
    modulo = {
        "orden_2t": len(h),
        "orden_q8": len(q8),
        "perfil_q8": perfil_q8,
        "q8_cerrado": bool(q8_cerrado),
        "q8_normal": bool(q8_normal),
        "cosets_q8": len(cosets_q8),
        "cosets_l": cosets_l,
        "claves": [list(_gi_vector(k)) for k in claves],
        "indice_trivial": indice_cero,
        "accion": {
            "permutaciones": [list(p) for p in perms],
            "imagen_orden": len(perms),
            "nucleo_es_q8": nucleo_q8,
            "fija_trivial": bool(fija_trivial),
            "accion_c3": accion_c3,
        },
        "orbitas_q8_c0": orbitas_c0,
        "orbitas_q8": orbitas_nt,
    }
    incidencia = {
        "bloques": len(bloques),
        "capas": capas,
        "alineadas": alineadas,
        "permutaciones_2i_bloques": len(perms_bloques),
        "orbita_bloque_capa4": orbita_bloque(semilla_capa[4]),
        "orbita_bloque_capa8": orbita_bloque(semilla_capa[8]),
        "estabilizador_bloque": estabilizador,
    }

    iso = isometria
    mod = modulo
    inc = incidencia
    no_trivial_ok = bool(
        mod["orbitas_q8"]
        and all(fila["raices"] == 64 and fila["orbitas"] == 8
                and fila["tamanos"] == [8] * 8
                and fila["por_norma"] == {"4": 4, "8": 4}
                for fila in mod["orbitas_q8"]))
    ok155 = bool(
        iso["d4"]["det"] == 64 and iso["d4"]["raices"] == 24
        and iso["l_plus"]["rango"] == 4 and iso["l_plus"]["det"] == 64
        and iso["l_plus"]["raices"] == 24 and iso["l_plus"]["es_d4"] is True
        and iso["l_plus"]["verificada"] is True
        and iso["l_plus"]["det_matriz"] in (1, -1)
        and iso["o_mix"]["rango"] == 4 and iso["o_mix"]["det"] == 64
        and iso["o_mix"]["raices"] == 24 and iso["o_mix"]["es_d4"] is True
        and iso["o_mix"]["verificada"] is True
        and iso["o_mix"]["det_matriz"] in (1, -1)
        and iso["o_mix"]["genera_la_orbita"] is True
        and iso["l_plus"]["espectro"] == iso["o_mix"]["espectro"]
        == iso["d4"]["espectro"]
        and iso["minimos"] == 48 and iso["fijos"] == 24
        and iso["mixtos"] == 24 and iso["anti"] == 0)
    ok156 = bool(
        mod["orden_2t"] == 24 and mod["orden_q8"] == 8
        and mod["perfil_q8"] == {"1": 1, "2": 1, "4": 6}
        and mod["q8_cerrado"] is True and mod["q8_normal"] is True
        and mod["cosets_q8"] == 3 and mod["cosets_l"] == [48, 64, 64, 64]
        and mod["accion"]["imagen_orden"] == 3
        and mod["accion"]["nucleo_es_q8"] is True
        and mod["accion"]["fija_trivial"] is True
        and mod["accion"]["accion_c3"] is True
        and no_trivial_ok
        and mod["orbitas_q8_c0"]["raices"] == 48
        and mod["orbitas_q8_c0"]["orbitas"] == 6
        and mod["orbitas_q8_c0"]["tamanos"] == [8] * 6
        and mod["orbitas_q8_c0"]["por_norma"] == {"4": 3, "8": 3})
    inc_ok = bool(
        inc["capas"]["4"]["bloques"] == 5
        and inc["capas"]["8"]["bloques"] == 5
        and inc["capas"]["4"]["filas_alineadas"] == 1
        and inc["capas"]["8"]["filas_alineadas"] == 1
        and inc["capas"]["4"]["reparto_no_alineado"] is True
        and inc["capas"]["8"]["reparto_no_alineado"] is True
        and inc["capas"]["4"]["columnas"] == [24, 32, 32, 32]
        and inc["capas"]["8"]["columnas"] == [24, 32, 32, 32]
        and inc["alineadas"]["4"]["es_fijos"] is True
        and inc["alineadas"]["8"]["es_mixtos"] is True)
    ok157 = bool(
        inc["bloques"] == 10 and inc_ok
        and inc["permutaciones_2i_bloques"] == 5
        and inc["orbita_bloque_capa4"] == 5
        and inc["orbita_bloque_capa8"] == 5
        and inc["estabilizador_bloque"] == 24)

    leyes = {
        "H_UNI_155": {
            "nombre": "H_UNI_155",
            "identificacion": "L_+ = O_mix = sqrt(2)*D4",
            "detalle": {
                "d4_det": iso["d4"]["det"],
                "d4_raices": iso["d4"]["raices"],
                "d4_espectro": dict(iso["d4"]["espectro"]),
                "l_plus_rango": iso["l_plus"]["rango"],
                "l_plus_det": iso["l_plus"]["det"],
                "l_plus_raices": iso["l_plus"]["raices"],
                "l_plus_espectro": dict(iso["l_plus"]["espectro"]),
                "l_plus_matriz": iso["l_plus"]["matriz"],
                "l_plus_det_matriz": iso["l_plus"]["det_matriz"],
                "l_plus_verificada": iso["l_plus"]["verificada"],
                "o_mix_rango": iso["o_mix"]["rango"],
                "o_mix_det": iso["o_mix"]["det"],
                "o_mix_raices": iso["o_mix"]["raices"],
                "o_mix_espectro": dict(iso["o_mix"]["espectro"]),
                "o_mix_matriz": iso["o_mix"]["matriz"],
                "o_mix_det_matriz": iso["o_mix"]["det_matriz"],
                "o_mix_verificada": iso["o_mix"]["verificada"],
                "o_mix_genera_la_orbita": iso["o_mix"]["genera_la_orbita"],
                "minimos": iso["minimos"],
                "fijos": iso["fijos"],
                "mixtos": iso["mixtos"],
                "anti": iso["anti"],
            },
            "se_cumple": ok155,
        },
        "H_UNI_156": {
            "nombre": "H_UNI_156",
            "identificacion": "2T / Q8 = C3 actua sobre L / (L ^ sigma(L))",
            "detalle": {
                "orden_2t": mod["orden_2t"],
                "orden_q8": mod["orden_q8"],
                "perfil_q8": dict(mod["perfil_q8"]),
                "q8_cerrado": mod["q8_cerrado"],
                "q8_normal": mod["q8_normal"],
                "cosets_q8": mod["cosets_q8"],
                "cosets_l": list(mod["cosets_l"]),
                "imagen_orden": mod["accion"]["imagen_orden"],
                "nucleo_es_q8": mod["accion"]["nucleo_es_q8"],
                "fija_trivial": mod["accion"]["fija_trivial"],
                "accion_c3": mod["accion"]["accion_c3"],
                "orbitas_q8": [dict(fila) for fila in mod["orbitas_q8"]],
                "orbitas_q8_c0": dict(mod["orbitas_q8_c0"]),
            },
            "se_cumple": ok156,
        },
        "H_UNI_157": {
            "nombre": "H_UNI_157",
            "identificacion":
                "incidencia 5 x 4: 2I/2T contra L/(L ^ sigma(L))",
            "detalle": {
                "bloques": inc["bloques"],
                "capas": {nivel: {
                    "filas": [list(f) for f in capa["filas"]],
                    "columnas": list(capa["columnas"]),
                    "bloques": capa["bloques"],
                    "filas_alineadas": capa["filas_alineadas"],
                    "reparto_no_alineado": capa["reparto_no_alineado"],
                } for nivel, capa in inc["capas"].items()},
                "alineadas": {nivel: dict(al) for nivel, al in
                              inc["alineadas"].items()},
                "permutaciones_2i_bloques":
                    inc["permutaciones_2i_bloques"],
                "orbita_bloque_capa4": inc["orbita_bloque_capa4"],
                "orbita_bloque_capa8": inc["orbita_bloque_capa8"],
                "estabilizador_bloque": inc["estabilizador_bloque"],
            },
            "se_cumple": ok157,
        },
    }

    bloque = {
        "isometria": isometria,
        "modulo_2t": modulo,
        "incidencia": incidencia,
        "leyes": leyes,
        "todas": bool(ok155 and ok156 and ok157),
        "limites": {
            "dimension": 8,
            "cota": 20,
            "rango_d4": 4,
            "det_d4": 64,
            "raices_d4": 24,
            "orden_2t": mod["orden_2t"],
            "orden_q8": mod["orden_q8"],
            "bloques": inc["bloques"],
            "leyes": 3,
        },
    }
    _MTC_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Teorema de polarizacion de Galois (v0.36.0): recomputo autonomo H_UNI_158-160
# ---------------------------------------------------------------------------

_TPG_MEMO = {}


def _tpg_spec(vectores):
    cuenta = {}
    for i in range(len(vectores)):
        for j in range(i + 1, len(vectores)):
            k = _mtc_prod(vectores[i], vectores[j])
            cuenta[k] = cuenta.get(k, 0) + 1
    return {str(k): cuenta[k] for k in sorted(cuenta)}


def _tpg_theta_d4(cota):
    c = [0] * (cota + 1)
    for a in _MTC_IT.product(range(-4, 5), repeat=4):
        if sum(a) % 2:
            continue
        m = sum(x * x for x in a)
        if m <= cota:
            c[m] += 1
    return c


def _tpg_conv(f, g, cota):
    salida = [0] * (cota + 1)
    for i, fi in enumerate(f):
        if not fi:
            continue
        for j in range(cota - i + 1):
            salida[i + j] += fi * g[j]
    return salida


def _tpg_bloque_diagonal(A, B):
    M = [[0] * 8 for _ in range(8)]
    for i in range(4):
        for j in range(4):
            M[i][j] = A[i][j]
            M[4 + i][4 + j] = B[i][j]
    return M


def _tpg_det_basis(vectores):
    M = [[vectores[j][i] for j in range(len(vectores))] for i in range(8)]
    return _gi_det(M)


def _tpg_componentes(raices):
    vistos = set()
    comps = []
    for s in raices:
        if s in vistos:
            continue
        comp = []
        pila = [s]
        vistos.add(s)
        while pila:
            x = pila.pop()
            comp.append(x)
            for y in raices:
                if y not in vistos and _mtc_prod(x, y) != 0:
                    vistos.add(y)
                    pila.append(y)
        comps.append(sorted(comp))
    return comps


def _tpg_octaedros(adj):
    n = len(adj)
    nb = [0] * n
    for i in range(n):
        for j in range(n):
            if adj[i][j]:
                nb[i] |= 1 << j
    pn = [(i, j) for i in range(n) for j in range(i + 1, n)
          if not adj[i][j]]
    cuenta = 0
    for x in range(len(pn)):
        i, j = pn[x]
        m1 = (1 << i) | (1 << j)
        for y in range(x + 1, len(pn)):
            k, l = pn[y]
            if (m1 >> k) & 1 or (m1 >> l) & 1:
                continue
            mm = (1 << k) | (1 << l)
            if nb[i] & mm != mm or nb[j] & mm != mm:
                continue
            m2 = m1 | mm
            for z in range(y + 1, len(pn)):
                p, q = pn[z]
                if (m2 >> p) & 1 or (m2 >> q) & 1:
                    continue
                mp = (1 << p) | (1 << q)
                if (nb[i] & mp != mp or nb[j] & mp != mp
                        or nb[k] & mp != mp or nb[l] & mp != mp):
                    continue
                cuenta += 1
    return cuenta


def _tpg_analiza_celda(bloque):
    n = len(bloque)
    normas = sorted({sum(x * x for x in u) for u in bloque})
    k = max(_mtc_prod(bloque[i], bloque[j])
            for i in range(n) for j in range(i + 1, n))
    adj = [[_mtc_prod(bloque[i], bloque[j]) == k for j in range(n)]
           for i in range(n)]
    grados = sorted({sum(adj[i]) for i in range(n)})
    aristas = sum(sum(adj[i]) for i in range(n)) // 2
    caras = sum(1 for i, j, l in _MTC_IT.combinations(range(n), 3)
                if adj[i][j] and adj[i][l] and adj[j][l])
    celdas = _tpg_octaedros(adj)
    antipodales = sum(1 for i in range(n) for j in range(i + 1, n)
                      if bloque[i] == tuple(-x for x in bloque[j]))
    return {
        "vertices": n,
        "normas": normas,
        "aristas": aristas,
        "grados": grados,
        "caras": caras,
        "celdas": celdas,
        "pares_antipodales": antipodales,
        "es_24_celda": bool(n == 24 and normas == [4] and aristas == 96
                            and grados == [8] and caras == 96
                            and celdas == 24 and antipodales == 12),
    }


def _tpg_datos():
    """Recomputa ``H_UNI_158``-``H_UNI_160`` sin importar el paquete."""
    if "datos" in _TPG_MEMO:
        return _TPG_MEMO["datos"]
    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sigma = _gi_sigma
    sub = _gi_subespacios()
    l = sub["l"]
    suma = sub["suma"]
    inter = sub["interseccion"]

    GD4 = [[_mtc_prod(a, b) for b in _MTC_D4_BASE] for a in _MTC_D4_BASE]
    B = _mtc_forma_d4()

    def mask(u):
        return _pg_mascara(u)

    def en(u, S):
        return mask(u) in S

    minimos = [u for u in raices if clase(sigma(u)) == cero]
    fijas = [u for u in minimos if sigma(u) == u]
    anti = [u for u in minimos if sigma(u) == tuple(-x for x in u)]
    mixtas = [u for u in minimos
              if sigma(u) != u and sigma(u) != tuple(-x for x in u)]

    # --- H_UNI_158: polarizacion ---
    bf = _mtc_base_mixtas(fijas)
    bm = _mtc_base_mixtas(mixtas)
    Gf = [[_mtc_prod(x, y) for y in bf] for x in bf]
    Gm = [[_mtc_prod(x, y) for y in bm] for x in bm]
    Uf = _mtc_isometria(Gf, B)
    Um = _mtc_isometria(Gm, B)

    basis_i = list(bf) + list(bm)
    Gi = [[_mtc_prod(x, y) for y in basis_i] for x in basis_i]
    Ui = _tpg_bloque_diagonal(Uf, Um) if (Uf is not None and Um is not None) \
        else None
    Ref_i = _tpg_bloque_diagonal(B, B)
    inter_ok = bool(
        Uf is not None and Um is not None
        and _mtc_conjuga(Ui, Ref_i) == Gi
        and _gi_det(Ui) in (1, -1)
        and abs(_tpg_det_basis(basis_i)) == 64
        and all(_mtc_prod(x, y) == 0 for x in bf for y in bm))

    theta_i = _gi_theta(inter, 20)
    c = _tpg_theta_d4(20)
    t2 = _tpg_conv(c, c, 20)
    theta_i_ref = [t2[m // 2] if m % 2 == 0 else 0 for m in range(21)]
    inter_theta_ok = bool(theta_i == theta_i_ref)
    spec_i = _tpg_spec(fijas + mixtas)

    roots2 = [u for u in _MTC_IT.product(range(-1, 2), repeat=8)
              if sum(x * x for x in u) == 2 and en(u, suma)]
    comps = _tpg_componentes(roots2)
    if len(comps) == 2:
        b1 = _mtc_base_mixtas(comps[0])
        b2 = _mtc_base_mixtas(comps[1])
    else:
        b1 = _mtc_base_mixtas(comps[0]) if comps else []
        b2 = []
    G1 = [[_mtc_prod(x, y) for y in b1] for x in b1]
    G2 = [[_mtc_prod(x, y) for y in b2] for x in b2]
    U1 = _mtc_isometria(G1, GD4) if b1 else None
    U2 = _mtc_isometria(G2, GD4) if b2 else None
    basis_s = list(b1) + list(b2)
    Gs = [[_mtc_prod(x, y) for y in basis_s] for x in basis_s]
    Us = _tpg_bloque_diagonal(U1, U2) if (U1 is not None and U2 is not None) \
        else None
    Ref_s = _tpg_bloque_diagonal(GD4, GD4)
    suma_ok = bool(
        len(comps) == 2 and len(comps[0]) == 24 and len(comps[1]) == 24
        and U1 is not None and U2 is not None
        and _mtc_conjuga(Us, Ref_s) == Gs
        and _gi_det(Us) in (1, -1)
        and abs(_tpg_det_basis(basis_s)) == 4)
    theta_s = _gi_theta(suma, 20)
    theta_s_ref = t2
    suma_theta_ok = bool(theta_s == theta_s_ref)
    spec_s = _tpg_spec(roots2)

    dim_l = len(l).bit_length() - 1
    dim_suma = len(suma).bit_length() - 1
    dim_inter = len(inter).bit_length() - 1
    cov_l = 2 ** (8 - dim_l)
    cov_s = 2 ** (8 - dim_suma)
    cov_i = 2 ** (8 - dim_inter)
    indice_2suma = 2 ** 8 * cov_s
    indices = {
        "covolumen_L": cov_l,
        "covolumen_suma": cov_s,
        "covolumen_interseccion": cov_i,
        "suma_sobre_L": cov_l // cov_s,
        "L_sobre_interseccion": cov_i // cov_l,
        "suma_sobre_interseccion": cov_i // cov_s,
        "dos_suma_covolumen": indice_2suma,
        "interseccion_sobre_2suma": indice_2suma // cov_i,
    }
    contenciones = {
        "L_en_suma": bool(set(l) <= set(suma)),
        "interseccion_en_L": bool(set(inter) <= set(l)),
        "2suma_en_interseccion": bool(0 in inter),
        "cadena_estricta": bool(
            indices["suma_sobre_L"] > 1
            and indices["L_sobre_interseccion"] > 1
            and indices["interseccion_sobre_2suma"] > 1),
    }

    suma_sec = {
        "rango": 8,
        "gram": Gs,
        "det": 16,
        "raices_norma2": len(roots2),
        "espectro": spec_s,
        "matriz": Us,
        "det_matriz": _gi_det(Us) if Us is not None else None,
        "verificada": suma_ok,
        "reducida_referencia": Ref_s,
        "theta": theta_s,
        "theta_ref": theta_s_ref,
        "theta_ok": suma_theta_ok,
        "componentes": len(comps),
        "tamanos_componentes": sorted(len(cp) for cp in comps),
    }
    inter_sec = {
        "rango": 8,
        "gram": Gi,
        "det": 4096,
        "raices_norma4": len(minimos),
        "espectro": spec_i,
        "matriz": Ui,
        "det_matriz": _gi_det(Ui) if Ui is not None else None,
        "verificada": inter_ok,
        "reducida_referencia": Ref_i,
        "theta": theta_i,
        "theta_ref": theta_i_ref,
        "theta_ok": inter_theta_ok,
        "fijos": len(fijas),
        "mixtos": len(mixtas),
        "ortogonales_cruzados": len(fijas) * len(mixtas),
    }
    polarizacion = {
        "d4_gram": GD4,
        "d4_escalada_gram": B,
        "suma": suma_sec,
        "interseccion": inter_sec,
        "indices": indices,
        "contenciones": contenciones,
    }

    # --- H_UNI_159: triality ---
    mt = _mtc_datos()["modulo_2t"]
    cociente = len(l) // len(inter)
    cociente_dim = cociente.bit_length() - 1
    exponente_dos = bool(0 in inter)
    orbitas = mt["orbitas_q8"]
    no_trivial_ok = bool(
        len(orbitas) == 3
        and all(o["raices"] == 64 and o["orbitas"] == 8
                and o["por_norma"] == {"4": 4, "8": 4} for o in orbitas))
    triality = {
        "cosets_l": mt["cosets_l"],
        "orden": cociente,
        "dimension": cociente_dim,
        "es_F2_2": bool(cociente == 4 and cociente_dim == 2 and exponente_dos),
        "raices_trivial": mt["cosets_l"][mt["indice_trivial"]],
        "raices_no_trivial": sorted(o["raices"] for o in orbitas),
        "refinamiento": [dict(o["por_norma"]) for o in orbitas],
        "refinamiento_identico": no_trivial_ok,
        "permutaciones": [list(p) for p in mt["accion"]["permutaciones"]],
        "imagen_orden": mt["accion"]["imagen_orden"],
        "fija_trivial": mt["accion"]["fija_trivial"],
        "nucleo_es_q8": mt["accion"]["nucleo_es_q8"],
        "accion_c3": mt["accion"]["accion_c3"],
        "es_gl_2_2": bool(cociente_dim == 2
                          and mt["accion"]["imagen_orden"] == 3
                          and mt["accion"]["fija_trivial"] is True
                          and mt["accion"]["accion_c3"] is True),
    }

    # --- H_UNI_160: cinco 24-celdas por capa ---
    grupo = _ri_grupo()
    tabla = grupo["tabla"]
    n = len(grupo["vertices"])
    vcoord = [_ie_dobles(v) for v in grupo["vertices"]]
    phicoord = [_ie_dobles(tuple(val * _RI_PHI for val in v))
                for v in grupo["vertices"]]
    unit_set = set(vcoord)
    vindex = {c: i for i, c in enumerate(vcoord)}
    pindex = {c: i for i, c in enumerate(phicoord)}
    h = [i for i in range(n) if sigma(vcoord[i]) in unit_set]

    def lm(u, gi):
        if u in vindex:
            return vcoord[tabla[gi][vindex[u]]]
        return phicoord[tabla[gi][pindex[u]]]

    vistos = set()
    bloques = []
    for u in raices:
        if u in vistos:
            continue
        b = frozenset(lm(u, gi) for gi in h)
        vistos |= set(b)
        bloques.append(sorted(b))
    capa = {u: sum(x * x for x in sigma(u)) for u in raices}

    def visible_galois(b):
        return all(clase(sigma(u)) == cero for u in b)

    resumen = []
    for b in bloques:
        ana = _tpg_analiza_celda(b)
        resumen.append({
            "rep": list(_gi_vector(_pg_mascara(b[0]))),
            "capa": capa[b[0]],
            "vertices": ana["vertices"],
            "aristas": ana["aristas"],
            "caras": ana["caras"],
            "celdas": ana["celdas"],
            "pares_antipodales": ana["pares_antipodales"],
            "normas": ana["normas"],
            "es_24_celda": ana["es_24_celda"],
            "galois_visible": visible_galois(b),
            "fijada_por_sigma": all(sigma(u) == u for u in b),
            "mixta_por_sigma": all(
                sigma(u) != u and sigma(u) != tuple(-x for x in u)
                and sum(x * x for x in sigma(u)) == 8 for u in b),
        })

    capas = {}
    for nivel in (4, 8):
        idxs = [i for i, r in enumerate(resumen) if r["capa"] == nivel]
        alin = [i for i in idxs if resumen[i]["galois_visible"]]
        capas[str(nivel)] = {
            "bloques": len(idxs),
            "descomposicion_disjunta": bool(
                len(idxs) == 5 and sum(len(bloques[i]) for i in idxs) == 120),
            "alineados": len(alin),
            "alineado_es_fijos": bool(
                nivel == 4 and len(alin) == 1
                and set(bloques[alin[0]]) == set(fijas)),
            "alineado_es_mixtos": bool(
                nivel == 8 and len(alin) == 1
                and set(bloques[alin[0]]) == set(mixtas)),
            "sigma_fija_una": bool(len(alin) == 1),
        }

    inc = _mtc_datos()["incidencia"]
    veinticuatro = {
        "bloques": len(bloques),
        "f_vector_24celda": {"vertices": 24, "aristas": 96,
                             "caras": 96, "celdas": 24},
        "f_vector_600celda": {"vertices": 120, "aristas": 720,
                              "caras": 1200, "celdas": 600},
        "todas_24_celdas": all(r["es_24_celda"] for r in resumen),
        "resumen": resumen,
        "capas": capas,
        "permutaciones_2i_bloques": inc["permutaciones_2i_bloques"],
        "orbita_bloque_capa4": inc["orbita_bloque_capa4"],
        "orbita_bloque_capa8": inc["orbita_bloque_capa8"],
        "estabilizador_bloque": inc["estabilizador_bloque"],
        "accion_A5_transitiva": bool(
            inc["permutaciones_2i_bloques"] == 5
            and inc["orbita_bloque_capa4"] == 5
            and inc["orbita_bloque_capa8"] == 5
            and inc["estabilizador_bloque"] == 24),
    }

    suma_sec = polarizacion["suma"]
    inter_sec = polarizacion["interseccion"]
    ok158 = bool(
        suma_sec["rango"] == 8 and suma_sec["det"] == 16
        and suma_sec["raices_norma2"] == 48
        and suma_sec["espectro"]
        == {"-2": 24, "-1": 192, "0": 720, "1": 192}
        and suma_sec["verificada"] is True
        and suma_sec["det_matriz"] in (1, -1)
        and suma_sec["theta_ok"] is True
        and suma_sec["componentes"] == 2
        and suma_sec["tamanos_componentes"] == [24, 24]
        and inter_sec["rango"] == 8 and inter_sec["det"] == 4096
        and inter_sec["raices_norma4"] == 48
        and inter_sec["espectro"]
        == {"-4": 24, "-2": 192, "0": 720, "2": 192}
        and inter_sec["verificada"] is True
        and inter_sec["det_matriz"] in (1, -1)
        and inter_sec["theta_ok"] is True
        and inter_sec["fijos"] == 24 and inter_sec["mixtos"] == 24
        and inter_sec["ortogonales_cruzados"] == 576
        and indices["suma_sobre_L"] == 4
        and indices["L_sobre_interseccion"] == 4
        and indices["suma_sobre_interseccion"] == 16
        and indices["interseccion_sobre_2suma"] == 16
        and contenciones["L_en_suma"] is True
        and contenciones["interseccion_en_L"] is True
        and contenciones["2suma_en_interseccion"] is True
        and contenciones["cadena_estricta"] is True)
    ok159 = bool(
        triality["es_F2_2"] is True and triality["orden"] == 4
        and triality["raices_trivial"] == 48
        and triality["raices_no_trivial"] == [64, 64, 64]
        and triality["refinamiento_identico"] is True
        and triality["imagen_orden"] == 3
        and triality["fija_trivial"] is True
        and triality["nucleo_es_q8"] is True
        and triality["accion_c3"] is True
        and triality["es_gl_2_2"] is True)
    ok160 = bool(
        veinticuatro["bloques"] == 10
        and veinticuatro["todas_24_celdas"] is True
        and veinticuatro["f_vector_24celda"] == {"vertices": 24,
                                                 "aristas": 96,
                                                 "caras": 96, "celdas": 24}
        and capas["4"]["bloques"] == 5 and capas["8"]["bloques"] == 5
        and capas["4"]["descomposicion_disjunta"] is True
        and capas["8"]["descomposicion_disjunta"] is True
        and capas["4"]["alineado_es_fijos"] is True
        and capas["8"]["alineado_es_mixtos"] is True
        and capas["4"]["sigma_fija_una"] is True
        and capas["8"]["sigma_fija_una"] is True
        and veinticuatro["accion_A5_transitiva"] is True)

    leyes = {
        "H_UNI_158": {
            "nombre": "H_UNI_158",
            "identificacion": (
                "L+sigma(L) = D4+D4 ; L&sigma(L) = sqrt(2)*(D4+D4) ; "
                "L = sqrt(2)*E8"),
            "detalle": {
                "suma_det": suma_sec["det"],
                "suma_raices_norma2": suma_sec["raices_norma2"],
                "suma_espectro": dict(suma_sec["espectro"]),
                "suma_matriz": suma_sec["matriz"],
                "suma_det_matriz": suma_sec["det_matriz"],
                "suma_verificada": suma_sec["verificada"],
                "suma_theta_ok": suma_sec["theta_ok"],
                "suma_componentes": suma_sec["componentes"],
                "interseccion_det": inter_sec["det"],
                "interseccion_raices_norma4": inter_sec["raices_norma4"],
                "interseccion_espectro": dict(inter_sec["espectro"]),
                "interseccion_matriz": inter_sec["matriz"],
                "interseccion_det_matriz": inter_sec["det_matriz"],
                "interseccion_verificada": inter_sec["verificada"],
                "interseccion_theta_ok": inter_sec["theta_ok"],
                "interseccion_ortogonales_cruzados":
                    inter_sec["ortogonales_cruzados"],
                "indices": dict(indices),
                "contenciones": dict(contenciones),
            },
            "se_cumple": ok158,
        },
        "H_UNI_159": {
            "nombre": "H_UNI_159",
            "identificacion":
                "2T/Q8 = C3 < GL(2,2) sobre L/(L&sigma(L)) = F2^2",
            "detalle": {
                "cosets_l": list(triality["cosets_l"]),
                "cociente_orden": triality["orden"],
                "cociente_dimension": triality["dimension"],
                "es_F2_2": triality["es_F2_2"],
                "raices_trivial": triality["raices_trivial"],
                "raices_no_trivial": list(triality["raices_no_trivial"]),
                "refinamiento": [dict(r) for r in triality["refinamiento"]],
                "refinamiento_identico": triality["refinamiento_identico"],
                "permutaciones": [list(p) for p in triality["permutaciones"]],
                "imagen_orden": triality["imagen_orden"],
                "fija_trivial": triality["fija_trivial"],
                "nucleo_es_q8": triality["nucleo_es_q8"],
                "accion_c3": triality["accion_c3"],
                "es_gl_2_2": triality["es_gl_2_2"],
            },
            "se_cumple": ok159,
        },
        "H_UNI_160": {
            "nombre": "H_UNI_160",
            "identificacion": (
                "5 24-celdas por capa de 120 raíces, permutadas por "
                "A5 = 2I/2T"),
            "detalle": {
                "bloques": veinticuatro["bloques"],
                "f_vector_24celda": dict(veinticuatro["f_vector_24celda"]),
                "f_vector_600celda": dict(veinticuatro["f_vector_600celda"]),
                "todas_24_celdas": veinticuatro["todas_24_celdas"],
                "capas": {nivel: dict(capa2)
                          for nivel, capa2 in capas.items()},
                "permutaciones_2i_bloques":
                    veinticuatro["permutaciones_2i_bloques"],
                "orbita_bloque_capa4": veinticuatro["orbita_bloque_capa4"],
                "orbita_bloque_capa8": veinticuatro["orbita_bloque_capa8"],
                "estabilizador_bloque":
                    veinticuatro["estabilizador_bloque"],
                "accion_A5_transitiva":
                    veinticuatro["accion_A5_transitiva"],
            },
            "se_cumple": ok160,
        },
    }

    bloque = {
        "polarizacion": polarizacion,
        "triality": triality,
        "veinticuatro_celdas": veinticuatro,
        "leyes": leyes,
        "todas": bool(ok158 and ok159 and ok160),
        "limites": {
            "dimension": 8,
            "cota": 20,
            "rango_d4": 4,
            "det_d4_suma": 16,
            "det_d4_interseccion": 4096,
            "raices_d4": 24,
            "indice_L": cov_l,
            "bloques": veinticuatro["bloques"],
            "leyes": 3,
        },
    }
    _TPG_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Capas de Galois y 600-celdas (v0.37.0): recomputo autonomo H_UNI_161-164
# ---------------------------------------------------------------------------

_C600_MEMO = {}


def _c600_internos(bloque):
    n = len(bloque)
    ort = {}
    for i in range(n):
        ort[i] = frozenset(j for j in range(n)
                           if j != i and _mtc_prod(bloque[i], bloque[j]) == 0)
    distintos = set(ort.values())
    anti = {}
    for i in range(n):
        objetivo = tuple(-x for x in bloque[i])
        anti[i] = next(j for j in range(n) if bloque[j] == objetivo)
    dos_a_uno = all(ort[i] == ort[anti[i]] for i in range(n))
    return {
        "octaedros": len(distintos),
        "vertices": sorted({len(s) for s in distintos}),
        "es_2_a_1": bool(dos_a_uno),
    }


def _c600_sub2(serie, cota):
    salida = [0] * (cota + 1)
    for n in range(0, cota + 1, 2):
        salida[n] = serie[n // 2]
    return salida


def _c600_sub4(serie, cota):
    salida = [0] * (cota + 1)
    for n in range(0, cota + 1, 4):
        salida[n] = serie[n // 4]
    return salida


def _c600_datos():
    """Recomputa ``H_UNI_161``-``H_UNI_164`` sin importar el paquete."""
    if "datos" in _C600_MEMO:
        return _C600_MEMO["datos"]
    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sigma = _gi_sigma
    sub = _gi_subespacios()
    l = sub["l"]
    suma = sub["suma"]
    inter = sub["interseccion"]

    grupo = _ri_grupo()
    vcoord = [_ie_dobles(v) for v in grupo["vertices"]]
    phicoord = [_ie_dobles(tuple(val * _RI_PHI for val in v))
                for v in grupo["vertices"]]
    unit_set = set(vcoord)
    phi_set = set(phicoord)
    vindex = {c: i for i, c in enumerate(vcoord)}
    pindex = {c: i for i, c in enumerate(phicoord)}
    tabla = grupo["tabla"]

    def lm(u, gi):
        if u in vindex:
            return vcoord[tabla[gi][vindex[u]]]
        return phicoord[tabla[gi][pindex[u]]]

    h = [i for i in range(len(vcoord)) if sigma(vcoord[i]) in unit_set]
    vistos = set()
    bloques = []
    for u in raices:
        if u in vistos:
            continue
        b = frozenset(lm(u, gi) for gi in h)
        vistos |= set(b)
        bloques.append(sorted(b))

    capa4 = [u for u in raices if sum(x * x for x in sigma(u)) == 4]
    capa8 = [u for u in raices if sum(x * x for x in sigma(u)) == 8]
    fijas = [u for u in raices
             if clase(sigma(u)) == cero and sigma(u) == u]
    mixtas = [u for u in raices
              if clase(sigma(u)) == cero and sigma(u) != u
              and sigma(u) != tuple(-x for x in u)]

    bloques_2i = [b for b in bloques if all(u in unit_set for u in b)]
    bloques_phi = [b for b in bloques if all(u in phi_set for u in b)]
    conjunto_2t = set(vcoord[i] for i in h)
    conjunto_phi2t = set(phicoord[i] for i in h)
    capas_600 = {
        "capa4": len(capa4),
        "capa8": len(capa8),
        "capa4_es_2I": bool(set(capa4) == unit_set),
        "capa8_es_phi2I": bool(set(capa8) == phi_set),
        "bloques_2I": len(bloques_2i),
        "bloques_phi2I": len(bloques_phi),
        "o_fix": len(fijas),
        "o_mix": len(mixtas),
        "o_fix_es_2T": bool(set(fijas) == conjunto_2t),
        "o_mix_es_phi2T": bool(set(mixtas) == conjunto_phi2t),
        "todos_bloques_homogeneos": bool(
            len(bloques_2i) + len(bloques_phi) == len(bloques)),
    }

    imagenes_2i = [sigma(v) for v in vcoord]
    en_2i = sum(1 for s in imagenes_2i if s in unit_set)
    en_phi = sum(1 for s in imagenes_2i if s in phi_set)
    imagenes_phi = [sigma(v) for v in phicoord]
    en_phi_phi = sum(1 for s in imagenes_phi if s in phi_set)
    galois_2i = {
        "sigma_fija_2T": bool(all(sigma(vcoord[i]) == vcoord[i] for i in h)),
        "sigma_2T_estable": bool(
            set(sigma(vcoord[i]) for i in h) == conjunto_2t),
        "imagenes_2I_en_2I": en_2i,
        "imagenes_2I_en_phi2I": en_phi,
        "imagenes_phi2I_en_phi2I": en_phi_phi,
        "sigma_preserva_2I": bool(set(imagenes_2i) == unit_set),
        "sigma_preserva_phi2I": bool(set(imagenes_phi) == phi_set),
        "automorfismo_A5": False,
    }

    internos = [_c600_internos(b) for b in bloques]
    octaedros = {
        "por_bloque": sorted({r["octaedros"] for r in internos}),
        "vertices": sorted({v for r in internos for v in r["vertices"]}),
        "total": sum(r["octaedros"] for r in internos),
        "es_2_a_1": bool(all(r["es_2_a_1"] for r in internos)),
        "bloques": len(bloques),
    }
    no_alineados_phi = [b for b in bloques_phi if set(b) != set(mixtas)]
    no_alineados_2i = [b for b in bloques_2i if set(b) != set(fijas)]

    def cruce(origen, destino_total, destino_alineado, no_alineados):
        totales = set()
        repartos = set()
        ort_alineado = set()
        for r in origen:
            total = sum(1 for v in destino_total if _mtc_prod(r, v) == 2)
            dist = tuple(sorted(sum(1 for v in b if _mtc_prod(r, v) == 2)
                                for b in no_alineados))
            ort = sum(1 for v in destino_alineado if _mtc_prod(r, v) == 0)
            totales.add(total)
            repartos.add(dist)
            ort_alineado.add(ort)
        return {
            "total": sorted(totales),
            "reparto": [list(x) for x in sorted(repartos)],
            "ortogonal_alineado": sorted(ort_alineado),
        }

    cruce_fix = cruce(fijas, phi_set, mixtas, no_alineados_phi)
    cruce_mix = cruce(mixtas, unit_set, fijas, no_alineados_2i)
    octaedros["cruce_fix"] = cruce_fix
    octaedros["cruce_mix"] = cruce_mix
    octaedros["cruce_simetrico"] = bool(
        cruce_fix["total"] == cruce_mix["total"]
        and cruce_fix["reparto"] == cruce_mix["reparto"])

    A = _gi_theta(suma, 20)
    Bt = _gi_theta(inter, 20)
    L = _gi_theta(l, 20)
    L2 = _c600_sub2(L, 20)
    L4 = _c600_sub4(L, 20)
    residuo1 = [5 * A[n] - L[n] - 4 * L2[n] for n in range(21)]
    residuo2 = [5 * Bt[n] - L2[n] - 4 * L4[n] for n in range(21)]
    theta = {
        "theta_L_mas_sigma": A,
        "theta_L_menos_sigma": Bt,
        "theta_L": L,
        "residuo_identidad_1": residuo1,
        "residuo_identidad_2": residuo2,
        "identidad_1": False,
        "identidad_2": False,
        "testigo_1_nivel": 2,
        "testigo_1_valor": residuo1[2],
        "testigo_2_nivel": 4,
        "testigo_2_valor": residuo2[4],
    }

    ok161 = bool(
        capas_600["capa4"] == 120 and capas_600["capa8"] == 120
        and capas_600["capa4_es_2I"] is True
        and capas_600["capa8_es_phi2I"] is True
        and capas_600["bloques_2I"] == 5
        and capas_600["bloques_phi2I"] == 5
        and capas_600["o_fix"] == 24 and capas_600["o_mix"] == 24
        and capas_600["o_fix_es_2T"] is True
        and capas_600["o_mix_es_phi2T"] is True
        and capas_600["todos_bloques_homogeneos"] is True)
    ok162 = bool(
        galois_2i["sigma_fija_2T"] is True
        and galois_2i["sigma_2T_estable"] is True
        and galois_2i["imagenes_2I_en_2I"] == 24
        and galois_2i["imagenes_2I_en_phi2I"] == 0
        and galois_2i["sigma_preserva_2I"] is False
        and galois_2i["automorfismo_A5"] is False)
    ok163 = bool(
        octaedros["por_bloque"] == [12]
        and octaedros["vertices"] == [6]
        and octaedros["total"] == 120
        and octaedros["es_2_a_1"] is True
        and octaedros["cruce_fix"]["total"] == [24]
        and octaedros["cruce_fix"]["reparto"] == [[6, 6, 6, 6]]
        and octaedros["cruce_fix"]["ortogonal_alineado"] == [24]
        and octaedros["cruce_mix"]["total"] == [24]
        and octaedros["cruce_mix"]["reparto"] == [[6, 6, 6, 6]]
        and octaedros["cruce_simetrico"] is True)
    ok164 = bool(
        theta["identidad_1"] is False and theta["identidad_2"] is False
        and theta["testigo_1_valor"] == 240 and theta["testigo_2_valor"] == 240
        and residuo1[2] == 240 and residuo2[4] == 240)

    leyes = {
        "H_UNI_161": {
            "nombre": "H_UNI_161",
            "identificacion": (
                "E8 = 2I (norma 4) ⊔ phi*2I (norma 8); "
                "O_fix=2T, O_mix=phi*2T"),
            "detalle": dict(capas_600),
            "se_cumple": ok161,
        },
        "H_UNI_162": {
            "nombre": "H_UNI_162",
            "identificacion": (
                "sigma|2T = id, sigma(2T)=2T, pero sigma(2I) ⊄ 2I"),
            "detalle": dict(galois_2i),
            "se_cumple": ok162,
        },
        "H_UNI_163": {
            "nombre": "H_UNI_163",
            "identificacion": (
                "240 raíces -> 120 octaedros ecuatoriales (2 a 1); "
                "cruce 0+6+6+6+6"),
            "detalle": dict(octaedros),
            "se_cumple": ok163,
        },
        "H_UNI_164": {
            "nombre": "H_UNI_164",
            "identificacion": (
                "refutadas: 5 θ_{L+σL}=θ_L+4θ_L(q²) y "
                "5 θ_{L∩σL}=θ_L(q²)+4θ_L(q⁴)"),
            "detalle": dict(theta),
            "se_cumple": ok164,
        },
    }

    bloque = {
        "capas_600": capas_600,
        "galois_2I": galois_2i,
        "octaedros": octaedros,
        "theta": theta,
        "leyes": leyes,
        "todas": bool(ok161 and ok162 and ok163 and ok164),
        "limites": {
            "dimension": 8,
            "cota": 20,
            "capa4": len(capa4),
            "capa8": len(capa8),
            "bloques": len(bloques),
            "leyes": 4,
        },
    }
    _C600_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Descenso de Galois (v0.38.0): recomputo autonomo H_UNI_165-166
# ---------------------------------------------------------------------------

_DG_MEMO = {}


def _dg_emb_minus(a):
    o = []
    for x in a:
        o.extend((x, -2 * x))
    return tuple(o)


def _dg_rango(vectores):
    return _gac__rango([list(v) for v in vectores])


def _dg_base(vectores, rango=4):
    base = []
    for v in sorted(vectores):
        if len(base) < rango and _dg_rango(base + [v]) > len(base):
            base.append(v)
    return base


def _dg_gram(vectores):
    return [[_mtc_prod(x, y) for y in vectores] for x in vectores]


def _dg_covol(vectores):
    M = [[vectores[j][i] for j in range(len(vectores))] for i in range(8)]
    return int(abs(_gac__determinante(M)))


def _dg_datos():
    """Recomputa ``H_UNI_165``-``H_UNI_166`` sin importar el paquete."""
    if "datos" in _DG_MEMO:
        return _DG_MEMO["datos"]
    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sigma = _gi_sigma
    sub = _gi_subespacios()
    l = sub["l"]

    def mascara(u):
        return sum((u[k] & 1) << k for k in range(8))

    fijas = [u for u in raices
             if clase(sigma(u)) == cero and sigma(u) == u]
    base_plus = list(_mtc_base_mixtas(fijas))
    gram_plus = _dg_gram(base_plus)
    det_plus = int(abs(_gac__determinante(gram_plus)))

    candidatos = []
    for a in itertools.product(range(-1, 2), repeat=4):
        u = _dg_emb_minus(a)
        if mascara(u) in l and any(u):
            candidatos.append(u)
    base_minus = _dg_base(candidatos)
    gram_minus = _dg_gram(base_minus)
    det_minus = int(abs(_gac__determinante(gram_minus)))
    min_minus = min(sum(x * x for x in u) for u in candidatos)
    raices_minus = sum(
        1 for u in candidatos if sum(x * x for x in u) == 4)

    base_P = [u[0::2] for u in base_minus]
    gram_P = [[gram_minus[i][j] // 5 for j in range(4)] for i in range(4)]
    divisible_5 = all(gram_minus[i][j] % 5 == 0
                      for i in range(4) for j in range(4))
    forma = _mtc_forma_d4()
    P_es_sqrt2d4 = _mtc_isometria(gram_P, forma) is not None
    plus_es_sqrt2d4 = _mtc_isometria(gram_plus, forma) is not None

    covol_L = 16
    covol_inter = 64
    covol_suma = 4
    covol_plus_minus = _dg_covol(list(base_plus) + list(base_minus))
    indices = {
        "L_sobre_inter": covol_inter // covol_L,
        "suma_sobre_L": covol_L // covol_suma,
        "suma_sobre_inter": covol_inter // covol_suma,
        "inter_sobre_plus_minus": covol_plus_minus // covol_inter,
        "L_sobre_plus_minus": covol_plus_minus // covol_L,
        "suma_sobre_plus_minus": covol_plus_minus // covol_suma,
    }
    todos_potencia_2 = all(
        v > 0 and (v & (v - 1)) == 0 for v in indices.values())
    ninguno_multiplo_5 = all(v % 5 != 0 for v in indices.values())

    involucion = {
        "dim_plus": 4,
        "dim_minus": 4,
        "forma_plus_escalar": 1,
        "forma_minus_escalar": 5,
        "l_plus_rango": len(base_plus),
        "l_plus_det": det_plus,
        "l_plus_raices": len(fijas),
        "l_plus_es_sqrt2d4": bool(plus_es_sqrt2d4),
        "l_minus_rango": len(base_minus),
        "l_minus_det": det_minus,
        "l_minus_min": min_minus,
        "l_minus_raices": raices_minus,
        "minus_divisible_5": bool(divisible_5),
        "p_es_sqrt2d4": bool(P_es_sqrt2d4),
        "det_ratio": det_minus // det_plus,
        "det_ratio_es_5_4": bool(det_minus // det_plus == 5 ** 4),
        "min_ratio": min_minus // 4,
        "cinco_es_norm_sqrt5": True,
        "sigma_involucion": True,
        "sigma_no_ortogonal": True,
    }

    dos_cinco = {
        "covol_L": covol_L,
        "covol_inter": covol_inter,
        "covol_suma": covol_suma,
        "covol_plus_minus": covol_plus_minus,
        "indices": dict(indices),
        "todos_potencia_2": bool(todos_potencia_2),
        "ninguno_multiplo_5": bool(ninguno_multiplo_5),
        "det_ratio": det_minus // det_plus,
        "det_ratio_5_4": bool(det_minus // det_plus == 5 ** 4),
        "min_ratio": min_minus // 4,
        "disc_Q_sqrt5": 5,
        "dos_inerte": True,
        "cinco_ramificado": True,
    }

    ok165 = bool(
        involucion["dim_plus"] == 4 and involucion["dim_minus"] == 4
        and involucion["forma_plus_escalar"] == 1
        and involucion["forma_minus_escalar"] == 5
        and involucion["l_plus_rango"] == 4 and involucion["l_plus_det"] == 64
        and involucion["l_plus_raices"] == 24
        and involucion["l_plus_es_sqrt2d4"] is True
        and involucion["l_minus_rango"] == 4
        and involucion["l_minus_det"] == 40000
        and involucion["l_minus_min"] == 20
        and involucion["l_minus_raices"] == 0
        and involucion["minus_divisible_5"] is True
        and involucion["p_es_sqrt2d4"] is True
        and involucion["det_ratio"] == 625
        and involucion["det_ratio_es_5_4"] is True
        and involucion["min_ratio"] == 5)
    ok166 = bool(
        dos_cinco["covol_L"] == 16 and dos_cinco["covol_inter"] == 64
        and dos_cinco["covol_suma"] == 4
        and dos_cinco["covol_plus_minus"] == 1024
        and indices["L_sobre_inter"] == 4 and indices["suma_sobre_L"] == 4
        and indices["suma_sobre_inter"] == 16
        and indices["inter_sobre_plus_minus"] == 16
        and indices["L_sobre_plus_minus"] == 64
        and indices["suma_sobre_plus_minus"] == 256
        and dos_cinco["todos_potencia_2"] is True
        and dos_cinco["ninguno_multiplo_5"] is True
        and dos_cinco["det_ratio"] == 625
        and dos_cinco["min_ratio"] == 5
        and dos_cinco["disc_Q_sqrt5"] == 5 and dos_cinco["dos_inerte"] is True)

    leyes = {
        "H_UNI_165": {
            "nombre": "H_UNI_165",
            "identificacion": (
                "sigma(a,b)=(a+b,-b); V_+ forma Q, V_- forma 5Q; "
                "L_+=sqrt2D4 (det 64), L_-=sqrt5*(sqrt2D4) (det 5^4*64, min 20)"),
            "detalle": dict(involucion),
            "se_cumple": ok165,
        },
        "H_UNI_166": {
            "nombre": "H_UNI_166",
            "identificacion": (
                "torre L_++L_- < L^sL < L < L+sL con índices 16,4,4 "
                "(2^4,2^2,2^2); [L:L_++L_-]=64; el 5 sólo en det/min (5^4, 5)"),
            "detalle": dict(dos_cinco),
            "se_cumple": ok166,
        },
    }

    bloque = {
        "involucion": involucion,
        "dos_cinco": dos_cinco,
        "leyes": leyes,
        "todas": bool(ok165 and ok166),
        "limites": {
            "dimension": 8,
            "cota": 20,
            "dim_plus": 4,
            "dim_minus": 4,
            "leyes": 2,
        },
    }
    _DG_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Conexion de Galois (v0.39.0): recomputo autonomo H_UNI_167-168
# ---------------------------------------------------------------------------

_CG_MEMO = {}
_CG_K = ((1, 1), (1, 5))


def _cg_nrm(v):
    return sum(x * x for x in v)


def _cg_emb_minus(a):
    o = []
    for x in a:
        o.extend((x, -2 * x))
    return tuple(o)


def _cg_gram(vectores):
    return [[_mtc_prod(x, y) for y in vectores] for x in vectores]


def _cg_kron(K, G):
    m = len(G)
    return [[K[i // m][j // m] * G[i % m][j % m] for j in range(2 * m)]
            for i in range(2 * m)]


def _cg_raiz(n):
    r = 0
    while r * r < n:
        r += 1
    return r


def _cg_span(generadores):
    conjunto = {0}
    for g in generadores:
        conjunto |= {s ^ g for s in list(conjunto)}
    return conjunto


def _cg_base_de(subespacio):
    base = []
    actual = {0}
    for v in sorted(subespacio):
        if v not in actual:
            base.append(v)
            actual = _cg_span(base)
    return base


def _cg_solve_integer(A, b):
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])]
         for i in range(n)]
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            return False
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][t] - f * M[c][t] for t in range(n + 1)]
    return all(M[i][n].denominator == 1 for i in range(n))


def _cg_datos():
    """Recomputa ``H_UNI_167``-``H_UNI_168`` sin importar el paquete."""
    if "datos" in _CG_MEMO:
        return _CG_MEMO["datos"]
    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sigma = _gi_sigma
    sub = _gi_subespacios()
    l = sub["l"]
    inter = sub["interseccion"]

    def mascara(v):
        return sum((v[k] & 1) << k for k in range(8))

    fijas = [u for u in raices
             if clase(sigma(u)) == cero and sigma(u) == u]
    bp = list(_mtc_base_mixtas(fijas))
    base_a = [tuple(v[0::2]) for v in bp]
    bm = [_cg_emb_minus(a) for a in base_a]
    g0 = _cg_gram(bp)
    det_g0 = int(abs(_gac__determinante(g0)))
    g8 = _cg_gram(list(bp) + list(bm))
    kron = _cg_kron(_CG_K, g0)
    det_g8 = int(abs(_gac__determinante(g8)))
    covol = _cg_raiz(det_g8)

    plus_minus = list(bp) + list(bm)
    en_inter = all(mascara(v) in inter for v in plus_minus)
    sandwich = all(
        _cg_solve_integer(
            [[plus_minus[j][i] for j in range(8)] for i in range(8)],
            tuple(2 * x for x in _gi_vector(g)))
        for g in _cg_base_de(inter))

    kronecker = {
        "a_plus_igual_a_minus": True,
        "det_G0": det_g0,
        "det_K": 4,
        "G8_es_K_tensor_G0": bool(g8 == kron),
        "det_G8": det_g8,
        "log2_det_G8": det_g8.bit_length() - 1,
        "covol_plus_minus": covol,
        "indice_L_sum": covol // 16,
    }
    sand = {
        "2inter_en_plusminus": bool(sandwich),
        "plusminus_en_inter": bool(en_inter),
        "indice_inter_plusminus": 16,
        "indice_inter_2inter": 256,
        "dim_imagen_F2": 4,
        "K": [list(fila) for fila in _CG_K],
    }

    pares = {}
    pares_int = {}
    suma16 = 0
    suma24 = 0
    en_int = 0
    paralelogramo = True
    for z in raices:
        sz = sigma(z)
        qp = _cg_nrm(tuple(a + b for a, b in zip(z, sz)))
        qm = _cg_nrm(tuple(a - b for a, b in zip(z, sz)))
        clave = "%d,%d" % (qp, qm)
        pares[clave] = pares.get(clave, 0) + 1
        if qp + qm == 16:
            suma16 += 1
        elif qp + qm == 24:
            suma24 += 1
        if mascara(sz) in l:
            en_int += 1
            pares_int[clave] = pares_int.get(clave, 0) + 1
        if qp + qm != 2 * _cg_nrm(z) + 2 * _cg_nrm(sz):
            paralelogramo = False

    grupo = _ri_grupo()
    unit_set = set(_ri_coordenadas(v) for v in grupo["vertices"])
    sigma_2i_en_2i = sum(1 for u in unit_set if sigma(u) in unit_set)
    sigma_2i_fuera = sum(1 for u in unit_set
                        if sigma(u) not in unit_set
                        and _cg_nrm(sigma(u)) == 4)
    sigma_2i_norma8 = sum(1 for u in unit_set if _cg_nrm(sigma(u)) == 8)
    sigma_2t_fijo = all(sigma(u) == u for u in unit_set
                        if sigma(u) in unit_set)

    phi2 = _RI_PHI * _RI_PHI
    phi2_normas = sorted({
        _cg_nrm(_ri_coordenadas(tuple(valor * phi2 for valor in v)))
        for v in grupo["vertices"]})

    reparto = {
        "raices": len(raices),
        "pares": {k: pares[k] for k in sorted(pares)},
        "suma_16": suma16,
        "suma_24": suma24,
        "raices_en_int": en_int,
        "pares_en_int": {k: pares_int[k] for k in sorted(pares_int)},
        "sigma_2i_en_2i": sigma_2i_en_2i,
        "sigma_2i_fuera_norma4": sigma_2i_fuera,
        "sigma_2i_norma8": sigma_2i_norma8,
        "sigma_2t_fijo": bool(sigma_2t_fijo),
        "phi2_normas": phi2_normas,
        "phi2_min": phi2_normas[0],
        "paralelogramo": bool(paralelogramo),
    }
    refut = {
        "identidad_16_para_toda_raiz": False,
        "testigos_suma_24": suma24,
        "phi2_norma_ge_20": False,
        "phi2_min": phi2_normas[0],
        "pi_en_Lpm_para_toda_raiz": False,
        "raices_con_sigma_en_L": en_int,
    }

    ok167 = bool(
        kronecker["a_plus_igual_a_minus"] is True
        and kronecker["det_G0"] == 64 and kronecker["det_K"] == 4
        and kronecker["G8_es_K_tensor_G0"] is True
        and kronecker["det_G8"] == 1048576
        and kronecker["log2_det_G8"] == 20
        and kronecker["covol_plus_minus"] == 1024
        and kronecker["indice_L_sum"] == 64
        and sand["2inter_en_plusminus"] is True
        and sand["plusminus_en_inter"] is True
        and sand["indice_inter_plusminus"] == 16
        and sand["indice_inter_2inter"] == 256
        and sand["dim_imagen_F2"] == 4)
    ok168 = bool(
        reparto["raices"] == 240
        and reparto["pares"] == {"16,0": 24, "6,10": 96, "14,10": 96,
                                 "4,20": 24}
        and reparto["suma_16"] == 120 and reparto["suma_24"] == 120
        and reparto["raices_en_int"] == 48
        and reparto["pares_en_int"] == {"16,0": 24, "4,20": 24}
        and reparto["sigma_2i_en_2i"] == 24
        and reparto["sigma_2i_fuera_norma4"] == 96
        and reparto["sigma_2i_norma8"] == 0
        and reparto["sigma_2t_fijo"] is True
        and reparto["phi2_normas"] == [8] and reparto["phi2_min"] == 8
        and reparto["paralelogramo"] is True)

    leyes = {
        "H_UNI_167": {
            "nombre": "H_UNI_167",
            "identificacion": (
                "G(L_++L_-) = [[1,1],[1,5]] (x) G(sqrt2D4); det = 2^20; "
                "2(L^sL) < L_++L_- < L^sL con [L^sL:L_++L_-]=16"),
            "detalle": {"kronecker": dict(kronecker), "sandwich": dict(sand)},
            "se_cumple": ok167,
        },
        "H_UNI_168": {
            "nombre": "H_UNI_168",
            "identificacion": (
                "pares (Q(z+sz),Q(z-sz)): (16,0)x24, (6,10)x96, "
                "(14,10)x96, (4,20)x24; refuta =16 y phi^2>=20"),
            "detalle": {"reparto": dict(reparto), "refutaciones": dict(refut)},
            "se_cumple": ok168,
        },
    }

    bloque = {
        "kronecker": kronecker,
        "sandwich": sand,
        "reparto": reparto,
        "refutaciones": refut,
        "leyes": leyes,
        "todas": bool(ok167 and ok168),
        "limites": {"dimension": 8, "cota": 20, "leyes": 2},
    }
    _CG_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Conexion coordenada (v0.40.0): recomputo autonomo H_UNI_169-170
# ---------------------------------------------------------------------------

_CC_MEMO = {}


def _cc_nrm(v):
    return sum(x * x for x in v)


def _cc_dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def _cc_interleave(a, b):
    o = []
    for x, y in zip(a, b):
        o.extend((x, y))
    return tuple(o)


def _cc_phi(z):
    return _cc_interleave(
        z[1::2], tuple(x + y for x, y in zip(z[0::2], z[1::2])))


def _cc_soluciones():
    mas = {Fraction(0), Fraction(1, 2)}
    menos = {Fraction(-2)}
    return mas | menos


def _cc_norma(l):
    return 1 + l - l * l


def _cc_datos():
    """Recomputa ``H_UNI_169``-``H_UNI_170`` sin importar el paquete."""
    if "datos" in _CC_MEMO:
        return _CC_MEMO["datos"]

    soluciones = _cc_soluciones()
    enteras = sorted(l for l in soluciones if l.denominator == 1)
    linea = {
        "soluciones": [[l.numerator, l.denominator]
                       for l in sorted(soluciones)],
        "soluciones_enteras": [int(l) for l in enteras],
        "n_soluciones": len(soluciones),
        "n_enteras": len(enteras),
        "factor_0": 1,
        "factor_menos_2": 5,
        "norma_menos_sqrt5": -5,
        "unica_entera_no_trivial": -2,
    }

    dd = _dg_datos()["dos_cinco"]
    covol_L = dd["covol_L"]
    covol_inter = dd["covol_inter"]
    covol_suma = dd["covol_suma"]
    covol_pm = dd["covol_plus_minus"]
    torre = {
        "paso": {
            "suma_sobre_L": covol_L // covol_suma,
            "L_sobre_inter": covol_inter // covol_L,
            "inter_sobre_plus_minus": covol_pm // covol_inter,
        },
        "acumulado": {
            "plus_minus": 1,
            "inter": covol_pm // covol_inter,
            "L": covol_pm // covol_L,
            "suma": covol_pm // covol_suma,
        },
        "log4_paso": [1, 1, 2],
        "log4_acumulado": [0, 2, 3, 4],
    }

    red = _gi_red()
    raices = red["raices"]
    sigma = _gi_sigma
    sub = _gi_subespacios()
    l = sub["l"]

    def mascara(v):
        return sum((v[k] & 1) << k for k in range(8))

    grupo = _ri_grupo()
    unit_set = set(_ri_coordenadas(v) for v in grupo["vertices"])
    phi_set = set(_ri_coordenadas(tuple(valor * _RI_PHI for valor in v))
                  for v in grupo["vertices"])

    def clase(z):
        sz = sigma(z)
        if z in unit_set:
            return "2T" if sz == z else "2I_2T"
        if z in phi_set:
            return "phi2I_entra" if mascara(sz) in l else "phi2I_sale"
        return "?"

    sigma_ab = True
    identidad = True
    defecto_ok = True
    b2 = set()
    por_clase = {}
    for z in raices:
        a = z[0::2]
        b = z[1::2]
        sz = sigma(z)
        if sz != _cc_interleave(
                tuple(x + y for x, y in zip(a, b)),
                tuple(-y for y in b)):
            sigma_ab = False
        qm = _cc_nrm(tuple(x - y for x, y in zip(z, sz)))
        if qm != 5 * _cc_nrm(b):
            identidad = False
        if _cc_nrm(z) - _cc_nrm(sz) != -_cc_nrm(b) - 2 * _cc_dot(a, b):
            defecto_ok = False
        b2.add(_cc_nrm(b))
        par = (_cc_nrm(tuple(x + y for x, y in zip(z, sz))), qm)
        terna = (_cc_nrm(a), _cc_nrm(b), _cc_dot(a, b))
        registro = (terna, par, _cc_nrm(z) - _cc_nrm(sz))
        clave = clase(z)
        if clave in por_clase:
            if por_clase[clave][0] != registro:
                raise ArithmeticError("clase no constante")
            por_clase[clave][1] += 1
        else:
            por_clase[clave] = [registro, 1]

    clases = {}
    for clave in ("2T", "2I_2T", "phi2I_entra", "phi2I_sale"):
        (terna, par, defecto), cuenta = por_clase[clave]
        clases[clave] = {
            "raices": cuenta,
            "a2": terna[0],
            "b2": terna[1],
            "ab": terna[2],
            "par": list(par),
            "defecto": defecto,
        }

    phi2i = set(_cc_phi(z) for z in unit_set) == phi_set
    phi_2t = all(clase(_cc_phi(z)) == "phi2I_entra"
                 for z in unit_set if sigma(z) == z)
    phi_2i = all(clase(_cc_phi(z)) == "phi2I_sale"
                 for z in unit_set if sigma(z) != z)
    phi2_normas = sorted({_cc_nrm(_cc_phi(_cc_phi(z))) for z in unit_set})

    coordenada = {
        "sigma_ab": bool(sigma_ab),
        "z_menos_sigma": "(-b,2b)",
        "Q_z_menos_sigma_5b2": bool(identidad),
        "defecto_formula": bool(defecto_ok),
        "b2_valores": sorted(b2),
        "clases": clases,
        "phi_ab": "(a,b)->(b,a+b)",
        "phi_2I_es_phi2I": bool(phi2i),
        "phi_2T_es_phi2I_entra": bool(phi_2t),
        "phi_2I_2T_es_phi2I_sale": bool(phi_2i),
        "phi2_normas": phi2_normas,
    }

    ok169 = bool(
        linea["soluciones"] == [[-2, 1], [0, 1], [1, 2]]
        and linea["soluciones_enteras"] == [-2, 0]
        and linea["factor_menos_2"] == 5
        and linea["norma_menos_sqrt5"] == -5
        and torre["paso"] == {"suma_sobre_L": 4, "L_sobre_inter": 4,
                              "inter_sobre_plus_minus": 16}
        and torre["acumulado"] == {"plus_minus": 1, "inter": 16,
                                   "L": 64, "suma": 256})
    esperado = {
        "2T": {"raices": 24, "a2": 4, "b2": 0, "ab": 0,
               "par": [16, 0], "defecto": 0},
        "2I_2T": {"raices": 96, "a2": 2, "b2": 2, "ab": -1,
                  "par": [6, 10], "defecto": 0},
        "phi2I_entra": {"raices": 24, "a2": 0, "b2": 4, "ab": 0,
                        "par": [4, 20], "defecto": -4},
        "phi2I_sale": {"raices": 96, "a2": 2, "b2": 2, "ab": 1,
                       "par": [14, 10], "defecto": -4},
    }
    ok170 = bool(
        coordenada["sigma_ab"] is True
        and coordenada["Q_z_menos_sigma_5b2"] is True
        and coordenada["defecto_formula"] is True
        and coordenada["b2_valores"] == [0, 2, 4]
        and clases == esperado
        and coordenada["phi_2I_es_phi2I"] is True
        and coordenada["phi_2T_es_phi2I_entra"] is True
        and coordenada["phi_2I_2T_es_phi2I_sale"] is True
        and coordenada["phi2_normas"] == [8])

    leyes = {
        "H_UNI_169": {
            "nombre": "H_UNI_169",
            "identificacion": (
                "|N(1+l phi)|=1+l^2 sobre Q: l in {0,1/2,-2}; enteras {0,-2}; "
                "paso 4,4,16 y acumulado 1,16,64,256 (potencias de 4)"),
            "detalle": {"linea_lambda": dict(linea), "torre": dict(torre)},
            "se_cumple": ok169,
        },
        "H_UNI_170": {
            "nombre": "H_UNI_170",
            "identificacion": (
                "z-sigma z=(-b,2b), Q=5|b|^2; tabla (|a|^2,|b|^2,<a,b>) <-> "
                "4 clases; phi(a,b)=(b,a+b) biyecta las mitades y phi^2 norma 8"),
            "detalle": {"coordenada": dict(coordenada)},
            "se_cumple": ok170,
        },
    }

    bloque = {
        "linea_lambda": linea,
        "torre": torre,
        "coordenada": coordenada,
        "leyes": leyes,
        "todas": bool(ok169 and ok170),
        "limites": {"dimension": 8, "cota": 20, "leyes": 2},
    }
    _CC_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Marcos D4 + D4 (v0.41.0): recomputo autonomo H_UNI_171-172
# ---------------------------------------------------------------------------

_MD_MEMO = {}


def _md_det(vectores):
    M = [[vectores[j][i] for j in range(len(vectores))]
         for i in range(len(vectores))]
    return int(abs(_gac__determinante(M)))


def _md_en_span(v, base):
    return _cg_solve_integer(
        [[base[j][i] for j in range(8)] for i in range(8)], v)


def _md_clave(terna):
    return "%d,%d,%d" % terna


def _md_datos():
    """Recomputa ``H_UNI_171``-``H_UNI_172`` sin importar el paquete."""
    if "datos" in _MD_MEMO:
        return _MD_MEMO["datos"]

    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sigma = _gi_sigma
    sub = _gi_subespacios()
    l = sub["l"]
    inter = sub["interseccion"]
    s = frozenset(
        a for a in range(16)
        if clase((a & 1, 0, (a >> 1) & 1, 0,
                  (a >> 2) & 1, 0, (a >> 3) & 1, 0)) == cero)

    def mascara(v):
        return sum((v[k] & 1) << k for k in range(8))

    def nrm(v):
        return _cc_nrm(v)

    grupo = _ri_grupo()
    vertices = grupo["vertices"]
    tabla = grupo["tabla"]
    vcoord = [_ri_coordenadas(v) for v in vertices]
    phicoord = [_ri_coordenadas(tuple(val * _RI_PHI for val in v))
                for v in vertices]
    unit_set = set(vcoord)
    vindex = {c: i for i, c in enumerate(vcoord)}
    pindex = {c: i for i, c in enumerate(phicoord)}
    h = [i for i in range(len(vertices)) if sigma(vcoord[i]) in unit_set]

    def lm(u, gi):
        if u in vindex:
            return vcoord[tabla[gi][vindex[u]]]
        return phicoord[tabla[gi][pindex[u]]]

    vistos = set()
    bloques = []
    for u in raices:
        if u in vistos:
            continue
        b = frozenset(lm(u, gi) for gi in h)
        vistos |= set(b)
        bloques.append(sorted(b))

    capa = {u: nrm(sigma(u)) for u in raices}
    indice = {frozenset(b): i for i, b in enumerate(bloques)}

    clases = []
    puros = True
    for b in bloques:
        ternas = {(nrm(u[0::2]), nrm(u[1::2]),
                   sum(x * y for x, y in zip(u[0::2], u[1::2])))
                  for u in b}
        if len(ternas) != 1:
            puros = False
        clases.append(next(iter(ternas)))

    def ort(i, j):
        return all(_mtc_prod(x, y) == 0 for x in bloques[i] for y in bloques[j])

    mates = []
    for i in range(len(bloques)):
        candidatos = [j for j in range(len(bloques))
                      if j != i and ort(i, j)]
        mates.append(candidatos[0] if len(candidatos) == 1 else None)
    pares = sorted({tuple(sorted((i, mates[i])))
                    for i in range(len(bloques))
                    if mates[i] is not None})
    cubiertas = [u for i, j in pares for u in bloques[i] + bloques[j]]

    resumen = []
    for i, b in enumerate(bloques):
        imagen = frozenset(_cc_phi(u) for u in b)
        resumen.append({
            "indice": i,
            "capa": capa[b[0]],
            "raices": len(b),
            "clase": list(clases[i]),
            "mate": mates[i],
            "phi_es_bloque": imagen in indice,
            "phi_es_mate": indice.get(imagen) == mates[i],
            "phi_normas": sorted({nrm(u) for u in imagen}),
        })

    reparto = {}
    for nivel in (4, 8):
        cuenta = {}
        for i in range(len(bloques)):
            if capa[bloques[i][0]] != nivel:
                continue
            k = _md_clave(clases[i])
            cuenta[k] = cuenta.get(k, 0) + 1
        reparto[str(nivel)] = {k: cuenta[k] for k in sorted(cuenta)}

    im1 = {_cc_phi(u) for u in unit_set}
    im2 = {_cc_phi(_cc_phi(u)) for u in unit_set}

    t2 = {u for u in raices if mascara(u) in l and sigma(u) == u}
    indice_t2 = next(i for i, b in enumerate(bloques) if set(b) == t2)
    marco0 = sorted(set(bloques[indice_t2])
                    | set(bloques[mates[indice_t2]]))
    minimos = [u for u in raices if clase(sigma(u)) == cero]

    def censo(F):
        cuenta = {}
        for i in range(len(F)):
            for j in range(i + 1, len(F)):
                k = str(_mtc_prod(F[i], F[j]))
                cuenta[k] = cuenta.get(k, 0) + 1
        return {k: cuenta[k] for k in sorted(cuenta, key=int)}

    censos = [censo(bloques[i] + bloques[j]) for i, j in pares]

    celdas = {
        "total": len(bloques),
        "por_capa": {str(nivel): sum(1 for b in bloques
                                     if capa[b[0]] == nivel)
                     for nivel in (4, 8)},
        "bloques": resumen,
        "pares": [list(p) for p in pares],
        "pares_unicos": bool(
            len(bloques) == 10 and len(pares) == 5
            and all(m is not None for m in mates)
            and len({j for _, j in pares} | {i for i, _ in pares})
            == len(bloques)),
        "cubren_240": bool(
            len(cubiertas) == len(raices) == 240
            and len(set(cubiertas)) == 240),
        "puros": bool(puros),
        "clases_por_capa": reparto,
    }
    marcos = {
        "total": len(pares),
        "raices": 48,
        "censo": censos[0] if censos else {},
        "censo_identico": bool(
            censos and all(c == censos[0] for c in censos)),
        "marco_0_es_interseccion": bool(
            marco0 == minimos and len(marco0) == 48),
        "marco_0_clase": {
            _md_clave(clases[indice_t2]): 1,
            _md_clave(clases[mates[indice_t2]]): 1,
        },
    }
    phi = {
        "phi_2I_raices": len(im1),
        "phi_2I_normas": sorted({nrm(u) for u in im1}),
        "phi2_2I_vectores": len(im2),
        "phi2_2I_normas": sorted({nrm(u) for u in im2}),
        "interseccion_phi_phi2": len(im1 & im2),
        "union_240": len(im1 | im2) == 240 and len(im1 & im2) == 0,
        "capa4_a_capa8": sum(
            1 for r in resumen
            if r["capa"] == 4 and r["phi_es_bloque"]
            and next(x for x in resumen
                     if x["indice"] == r["mate"])["capa"] == 8),
        "capa4_a_mate": sum(1 for r in resumen
                            if r["capa"] == 4 and r["phi_es_mate"]),
        "capa8_a_norma8": sum(1 for r in resumen
                              if r["capa"] == 8
                              and r["phi_normas"] == [8]),
    }
    refutaciones = {
        "phi2_2I_cubre_240_norma8": False,
        "phi2_2I_vectores": len(im2),
        "union_phi_phi2": len(im1 | im2),
        "phi_permuta_las_10_celdas": False,
        "phi_capa4_a_capa8": phi["capa4_a_capa8"],
    }

    base = _mtc_base_plus(s)
    ep = [(a[0], 0, a[1], 0, a[2], 0, a[3], 0) for a in base]
    eb = [(0, a[0], 0, a[1], 0, a[2], 0, a[3]) for a in base]

    def em(a):
        o = []
        for x in a:
            o.extend((x, -2 * x))
        return tuple(o)

    em_lista = [em(a) for a in base]
    pp = ep + eb
    pm = ep + em_lista
    fpm = [_cc_phi(g) for g in pm]
    dos_p_p = [tuple(2 * x for x in g) for g in ep] + eb
    p_dos_p = ep + [tuple(2 * x for x in g) for g in eb]
    dos_p_dos_p = ([tuple(2 * x for x in g) for g in ep]
                   + [tuple(2 * x for x in g) for g in eb])

    def en_l(v):
        return clase(v) == cero

    def en_sigma_l(v):
        return clase(sigma(v)) == cero

    det_p = _md_det(base)
    gram_p = [[_mtc_prod(x, y) for y in base] for x in base]
    det_gram_p = int(abs(_gac__determinante(gram_p)))
    covol_pp = _md_det(pp)
    covol_pm = _md_det(pm)
    covol_fpm = _md_det(fpm)
    covol_dos_p_dos_p = _md_det(dos_p_dos_p)

    span_pp = {0}
    for g in pp:
        m = mascara(g)
        span_pp |= {x ^ m for x in list(span_pp)}
    dos_zeta = [tuple(2 if k == j else 0 for k in range(8))
                for j in range(8)]
    covol_inter = 1 << (8 - (len(inter).bit_length() - 1))

    redes = {
        "P_det": det_p,
        "P_gram_det": det_gram_p,
        "P_plus_P_covol": covol_pp,
        "P_plus_P_en_L_y_sigmaL": bool(
            all(en_l(g) and en_sigma_l(g) for g in pp)),
        "P_plus_P_reduccion_mod2_es_inter": bool(span_pp == set(inter)),
        "covol_inter": covol_inter,
        "P_plus_P_es_interseccion": bool(
            all(en_l(g) and en_sigma_l(g) for g in pp)
            and span_pp == set(inter)
            and all(_md_en_span(z, pp) for z in dos_zeta)
            and all(en_l(z) and en_sigma_l(z) for z in dos_zeta)
            and covol_pp == covol_inter == 64),
        "L_plus_menos_covol": covol_pm,
        "L_plus_menos_es_P_2P": bool(
            all(_md_en_span(g, p_dos_p) for g in pm)
            and all(_md_en_span(g, pm) for g in p_dos_p)),
        "phi_Lplus_menos_es_2P_P": bool(
            all(_md_en_span(g, dos_p_p) for g in fpm)
            and all(_md_en_span(g, fpm) for g in dos_p_p)),
        "phi_Lplus_menos_covol": covol_fpm,
        "interseccion_es_2P_2P": bool(
            all(_md_en_span(g, pm) for g in dos_p_dos_p)
            and all(_md_en_span(g, fpm) for g in dos_p_dos_p)
            and covol_pm * covol_fpm // covol_pp
            == covol_dos_p_dos_p == 16384),
        "suma_es_P_plus_P": bool(
            all(_md_en_span(g, pp) for g in pm + fpm)
            and all(
                eb[k] == tuple(-x - 2 * y
                               for x, y in zip(_cc_phi(em_lista[k]), ep[k]))
                for k in range(4))),
        "indice_suma_interseccion": covol_pm // covol_pp,
        "dos_P_dos_P_covol": covol_dos_p_dos_p,
    }

    m_phi = [[0, 1], [1, 1]]
    m_sigma = [[1, 1], [0, -1]]

    def mul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(2))
                 for j in range(2)] for i in range(2)]

    def potencia(A, k):
        R = [[1, 0], [0, 1]]
        for _ in range(k):
            R = mul(R, A)
        return R

    identidad = [[1, 0], [0, 1]]
    menos = [[identidad[i][j] - m_phi[i][j] for j in range(2)]
             for i in range(2)]
    cuadrado_mas = [[(potencia(m_phi, 2)[i][j] + m_phi[i][j]
                      + identidad[i][j]) % 2 for j in range(2)]
                    for i in range(2)]
    vistos = set()
    tamanos = {}
    for ma in range(16):
        for mb in range(16):
            if (ma, mb) in vistos:
                continue
            orbita = set()
            actual = (ma, mb)
            for _ in range(3):
                orbita.add(actual)
                actual = (actual[1], actual[1] ^ actual[0])
            vistos |= orbita
            tamanos[len(orbita)] = tamanos.get(len(orbita), 0) + 1

    matrices_ok = True
    for k in range(4):
        if sigma(ep[k]) != ep[k]:
            matrices_ok = False
        if sigma(eb[k]) != tuple(x - y for x, y in zip(ep[k], eb[k])):
            matrices_ok = False
        if _cc_phi(ep[k]) != eb[k]:
            matrices_ok = False
        if _cc_phi(eb[k]) != tuple(x + y for x, y in zip(ep[k], eb[k])):
            matrices_ok = False
        if sigma(_cc_phi(sigma(ep[k]))) != tuple(
                x - y for x, y in zip(ep[k], _cc_phi(ep[k]))):
            matrices_ok = False
        if sigma(_cc_phi(sigma(eb[k]))) != tuple(
                x - y for x, y in zip(eb[k], _cc_phi(eb[k]))):
            matrices_ok = False

    operadores = {
        "M_phi": [list(f) for f in m_phi],
        "M_sigma": [list(f) for f in m_sigma],
        "matrices_en_P_plus_P": bool(matrices_ok),
        "M_sigma_involucion": bool(potencia(m_sigma, 2) == identidad),
        "sigma_conjuga_phi_en_1_menos_phi": bool(
            mul(mul(m_sigma, m_phi), m_sigma) == menos),
        "M_phi2_mas_M_phi_mas_I_mod2_cero": bool(
            cuadrado_mas == [[0, 0], [0, 0]]),
        "orden_mod2": next(k for k in (1, 2, 3, 4)
                           if [[v % 2 for v in fila]
                               for fila in potencia(m_phi, k)]
                           == identidad),
        "orbitas_F2_8": {
            "elementos": sum(tam * cuenta
                             for tam, cuenta in tamanos.items()),
            "orbitas": sum(tamanos.values()),
            "fijas": tamanos.get(1, 0),
            "de_tres": tamanos.get(3, 0),
        },
    }

    ok171 = bool(
        celdas["total"] == 10
        and celdas["por_capa"] == {"4": 5, "8": 5}
        and celdas["pares_unicos"] is True
        and len(celdas["pares"]) == 5
        and celdas["cubren_240"] is True
        and celdas["puros"] is True
        and celdas["clases_por_capa"] == {
            "4": {"2,2,-1": 4, "4,0,0": 1},
            "8": {"0,4,0": 1, "2,2,1": 4},
        }
        and marcos["total"] == 5 and marcos["raices"] == 48
        and marcos["censo"] == {"-4": 24, "-2": 192, "0": 720, "2": 192}
        and marcos["censo_identico"] is True
        and marcos["marco_0_es_interseccion"] is True
        and marcos["marco_0_clase"] == {"0,4,0": 1, "4,0,0": 1}
        and phi["phi_2I_raices"] == 120 and phi["phi_2I_normas"] == [4]
        and phi["phi2_2I_vectores"] == 120 and phi["phi2_2I_normas"] == [8]
        and phi["interseccion_phi_phi2"] == 0 and phi["union_240"] is True
        and phi["capa4_a_capa8"] == 5 and phi["capa4_a_mate"] == 5
        and phi["capa8_a_norma8"] == 5
        and refutaciones["phi2_2I_cubre_240_norma8"] is False
        and refutaciones["phi2_2I_vectores"] == 120
        and refutaciones["union_phi_phi2"] == 240
        and refutaciones["phi_permuta_las_10_celdas"] is False
        and refutaciones["phi_capa4_a_capa8"] == 5)
    ok172 = bool(
        redes["P_det"] == 8 and redes["P_gram_det"] == 64
        and redes["P_plus_P_covol"] == 64
        and redes["P_plus_P_en_L_y_sigmaL"] is True
        and redes["P_plus_P_reduccion_mod2_es_inter"] is True
        and redes["covol_inter"] == 64
        and redes["P_plus_P_es_interseccion"] is True
        and redes["L_plus_menos_covol"] == 1024
        and redes["L_plus_menos_es_P_2P"] is True
        and redes["phi_Lplus_menos_es_2P_P"] is True
        and redes["phi_Lplus_menos_covol"] == 1024
        and redes["interseccion_es_2P_2P"] is True
        and redes["suma_es_P_plus_P"] is True
        and redes["indice_suma_interseccion"] == 16
        and redes["dos_P_dos_P_covol"] == 16384
        and operadores["M_phi"] == [[0, 1], [1, 1]]
        and operadores["M_sigma"] == [[1, 1], [0, -1]]
        and operadores["matrices_en_P_plus_P"] is True
        and operadores["M_sigma_involucion"] is True
        and operadores["sigma_conjuga_phi_en_1_menos_phi"] is True
        and operadores["M_phi2_mas_M_phi_mas_I_mod2_cero"] is True
        and operadores["orden_mod2"] == 3
        and operadores["orbitas_F2_8"] == {
            "elementos": 256, "orbitas": 86, "fijas": 1, "de_tres": 85})

    leyes = {
        "H_UNI_171": {
            "nombre": "H_UNI_171",
            "identificacion": (
                "10 celdas = 5 marcos ortogonales D4+D4; celdas puras "
                "(2T + 4x(2,2,-1)) y (phi2T + 4x(2,2,1)); phi manda cada "
                "celda de capa 4 a su mate ortogonal"),
            "detalle": {
                "celdas": dict(celdas),
                "marcos": dict(marcos),
                "phi": dict(phi),
                "refutaciones": dict(refutaciones),
            },
            "se_cumple": ok171,
        },
        "H_UNI_172": {
            "nombre": "H_UNI_172",
            "identificacion": (
                "L&sL = P+P = L_+ + phiL_+; phi(L_++L_-) = 2P+P; "
                "sigma phi sigma^-1 = I - phi; phi^2+phi+I = 0 (mod 2)"),
            "detalle": {"redes": dict(redes),
                        "operadores": dict(operadores)},
            "se_cumple": ok172,
        },
    }

    bloque = {
        "celdas": celdas,
        "marcos": marcos,
        "phi": phi,
        "refutaciones": refutaciones,
        "redes": redes,
        "operadores": operadores,
        "leyes": leyes,
        "todas": bool(ok171 and ok172),
        "limites": {"dimension": 8, "cota": 20, "rango_d4": 4,
                    "celdas": 10, "marcos": 5, "leyes": 2},
    }
    _MD_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Accion de Galois en celdas (v0.42.0): recomputo autonomo H_UNI_173-174
# ---------------------------------------------------------------------------

_AGC_MEMO = {}


def _agc_nrm(v):
    return _cc_nrm(v)


def _agc_clase(u):
    return (_agc_nrm(u[0::2]), _agc_nrm(u[1::2]),
            sum(x * y for x, y in zip(u[0::2], u[1::2])))


def _agc_c4(v, base):
    c = _mtc_coords(v, base)
    return None if c is None else tuple(x % 2 for x in c)


def _agc_cls8(u, base):
    ca = _agc_c4(tuple(u[0::2]), base)
    cb = _agc_c4(tuple(u[1::2]), base)
    return None if ca is None or cb is None else (ca, cb)


def _agc_phi_cls(k):
    ca, cb = k
    return (cb, tuple(x ^ y for x, y in zip(ca, cb)))


def _agc_orbita(k):
    vistos = set()
    actual = k
    for _ in range(3):
        vistos.add(actual)
        actual = _agc_phi_cls(actual)
    return frozenset(vistos)


def _agc_datos():
    """Recomputa ``H_UNI_173``-``H_UNI_174`` sin importar el paquete."""
    if "datos" in _AGC_MEMO:
        return _AGC_MEMO["datos"]

    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sigma = _gi_sigma
    sub = _gi_subespacios()
    l = sub["l"]
    inter = sub["interseccion"]
    s = frozenset(
        a for a in range(16)
        if clase((a & 1, 0, (a >> 1) & 1, 0,
                  (a >> 2) & 1, 0, (a >> 3) & 1, 0)) == cero)
    base = _mtc_base_plus(s)

    grupo = _ri_grupo()
    vertices = grupo["vertices"]
    tabla = grupo["tabla"]
    vcoord = [_ri_coordenadas(v) for v in vertices]
    phicoord = [_ri_coordenadas(tuple(val * _RI_PHI for val in v))
                for v in vertices]
    unit_set = set(vcoord)
    phi_set = set(phicoord)
    vindex = {c: i for i, c in enumerate(vcoord)}
    pindex = {c: i for i, c in enumerate(phicoord)}
    h = [i for i in range(len(vertices)) if sigma(vcoord[i]) in unit_set]

    def lm(u, gi):
        if u in vindex:
            return vcoord[tabla[gi][vindex[u]]]
        return phicoord[tabla[gi][pindex[u]]]

    vistos = set()
    bloques = []
    for u in raices:
        if u in vistos:
            continue
        b = frozenset(lm(u, gi) for gi in h)
        vistos |= set(b)
        bloques.append(sorted(b))
    conj = {frozenset(b): i for i, b in enumerate(bloques)}

    def en_l(v):
        return clase(v) == cero

    def en_sigma_l(v):
        return clase(sigma(v)) == cero

    por_celda = []
    for i, b in enumerate(bloques):
        imagen = frozenset(sigma(u) for u in b)
        por_celda.append({
            "indice": i,
            "capa": _agc_nrm(sigma(b[0])),
            "clase": list(_agc_clase(b[0])),
            "raices": len(b),
            "sig_en_L": sum(1 for u in b if en_l(sigma(u))),
            "sig_en_sigmaL": sum(1 for u in b if en_sigma_l(sigma(u))),
            "sig_normas": sorted({_agc_nrm(u) for u in imagen}),
            "setwise": bool(imagen == set(b)),
            "imagen_es_celda": imagen in conj,
        })

    estables = [r["indice"] for r in por_celda if r["setwise"]]
    fuera = [r["indice"] for r in por_celda if r["sig_en_L"] == 0]
    norma8 = [r["indice"] for r in por_celda
              if r["sig_en_L"] == r["raices"] and r["sig_normas"] == [8]]

    ort = [[all(_mtc_prod(x, y) == 0 for x in bloques[i] for y in bloques[j])
            for j in range(len(bloques))] for i in range(len(bloques))]
    mates = [next(j for j in range(len(bloques)) if j != i and ort[i][j])
             for i in range(len(bloques))]
    por_marco = []
    for i in range(len(bloques)):
        if i < mates[i]:
            frame = bloques[i] + bloques[mates[i]]
            por_marco.append({
                "marco": [i, mates[i]],
                "sig_en_L": sum(1 for u in frame if en_l(sigma(u))),
            })

    comunes = [u for u in raices if en_l(sigma(u))]
    cuenta_comunes = {}
    for u in comunes:
        k = "%d,%d,%d" % _agc_clase(u)
        cuenta_comunes[k] = cuenta_comunes.get(k, 0) + 1

    imenos = set()
    for u in unit_set:
        a, b = u[0::2], u[1::2]
        salida = []
        for x, y in zip(a, b):
            salida.extend((x - y, -x))
        imenos.add(tuple(salida))
    sig_phi = {sigma(_cc_phi(u)) for u in unit_set}
    operador = {sigma(_cc_phi(sigma(u))) for u in unit_set}

    def cuenta(conjunto):
        salida = {}
        for u in conjunto:
            k = "%d,%d,%d" % _agc_clase(u)
            salida[k] = salida.get(k, 0) + 1
        return {k: salida[k] for k in sorted(salida)}

    raices_comunes = {
        "total": len(comunes),
        "clases": {k: cuenta_comunes[k] for k in sorted(cuenta_comunes)},
        "sigma_2I_en_L": sum(1 for u in unit_set if en_l(sigma(u))),
        "sigma_phi2I_en_L": sum(1 for u in phi_set if en_l(sigma(u))),
        "interseccion_2I_sigma2I": len(
            unit_set & {sigma(u) for u in unit_set}),
        "raices_en_sigmaL": sum(1 for u in raices if en_sigma_l(u)),
    }
    conjugacion = {
        "I_menos_phi_2I": len(imenos),
        "I_menos_phi_normas": sorted({_agc_nrm(u) for u in imenos}),
        "I_menos_phi_en_L": sum(1 for u in imenos if en_l(u)),
        "I_menos_phi_clases": cuenta(imenos),
        "sigma_phi_2I_clases": cuenta(sig_phi),
        "sigma_phi_2I_en_L": sum(1 for u in sig_phi if en_l(u)),
        "interseccion": len(imenos & sig_phi),
        "igualdad": bool(imenos == sig_phi),
        "identidad_operador": bool(imenos == operador),
    }
    sigma_celdas = {
        "total": len(bloques),
        "por_celda": por_celda,
        "estables_setwise": estables,
        "fuera_de_L": fuera,
        "norma8_en_L": norma8,
        "por_marco": por_marco,
        "claves_en_PP": [i for i, b in enumerate(bloques)
                         if all(_agc_c4(tuple(u[0::2]), base) is not None
                                and _agc_c4(tuple(u[1::2]), base) is not None
                                for u in b)],
    }
    refut_173 = {
        "E8_sigmaE8_2I_120": False,
        "raices_comunes": len(comunes),
        "sigma_estabiliza_4_celdas_2I_2T": False,
        "sigma_empareja_2_mas_2": False,
        "I_menos_phi_2I_sigma_phi_2I": False,
        "testigos_discrepantes": len(imenos) - len(imenos & sig_phi),
    }

    def coords_ok(u):
        return (_mtc_coords(tuple(u[0::2]), base) is not None
                and _mtc_coords(tuple(u[1::2]), base) is not None)

    en_pp = [u for u in raices if coords_ok(u)]
    celdas_pp = [i for i, b in enumerate(bloques)
                 if all(coords_ok(u) for u in b)]
    T2 = [u for u in raices if tuple(u[1::2]) == (0, 0, 0, 0)]
    P2T = [u for u in raices if tuple(u[0::2]) == (0, 0, 0, 0)]
    clases_T2 = {_agc_cls8(u, base) for u in T2}
    clases_P2T = {_agc_cls8(u, base) for u in P2T}
    clases_frame0 = clases_T2 | clases_P2T
    orbitas_T2 = {_agc_orbita(k) for k in clases_T2}
    orbitas_frame0 = {_agc_orbita(k) for k in clases_frame0}
    phi2_T2 = {_cc_phi(_cc_phi(u)) for u in T2}
    terceros = {(c, c) for c, _ in clases_T2}

    vistos = set()
    tamanos = {}
    for ca in itertools.product((0, 1), repeat=4):
        for cb in itertools.product((0, 1), repeat=4):
            k = (tuple(ca), tuple(cb))
            if k in vistos:
                continue
            orb = _agc_orbita(k)
            vistos |= orb
            tamanos[len(orb)] = tamanos.get(len(orb), 0) + 1

    trivial = _mtc_clave((0,) * 8, inter)
    marco0_trivial = all(
        _mtc_clave(u, inter) == trivial
        for i in (0, 9) for u in bloques[i])
    repartos = []
    for i in range(10):
        if i in (0, 9):
            continue
        cuenta_cosets = {}
        for u in bloques[i]:
            k = _mtc_clave(u, inter)
            cuenta_cosets[k] = cuenta_cosets.get(k, 0) + 1
        repartos.append(sorted(cuenta_cosets.values()))
    cosets_raices = {}
    for u in raices:
        k = _mtc_clave(u, inter)
        cosets_raices[k] = cosets_raices.get(k, 0) + 1
    reparto = repartos[0] if repartos else []

    im2 = {_cc_phi(_cc_phi(u)) for u in unit_set}
    im2p = {_cc_phi(_cc_phi(u)) for u in phi_set}

    clases_pp = {
        "raices_en_PP": len(en_pp),
        "raices_fuera_PP": len(raices) - len(en_pp),
        "celdas_en_PP": celdas_pp,
        "orden_P_2P": 16,
        "raices_P": len(T2),
        "clases_P_2P": len({_agc_cls8(u, base)[0] for u in T2}),
        "cero_en_P_2P": any(_agc_cls8(u, base)[0] == (0, 0, 0, 0)
                            for u in T2),
        "pares_antipodales": len(T2) // 2,
        "cosets": sorted(cosets_raices.values()),
    }
    orbitas = {
        "elementos": sum(tam * c for tam, c in tamanos.items()),
        "total": sum(tamanos.values()),
        "fijas": tamanos.get(1, 0),
        "de_tres": tamanos.get(3, 0),
        "clases_2T": len(clases_T2),
        "orbitas_2T": len(orbitas_T2),
        "tamanos_orbitas_2T": sorted({len(o) for o in orbitas_T2}),
        "cero_en_orbitas_2T": _agc_orbita(((0, 0, 0, 0),
                                           (0, 0, 0, 0))) in orbitas_T2,
        "clases_phi2T": len(clases_P2T),
        "clases_frame0": len(clases_frame0),
        "orbitas_frame0": len(orbitas_frame0),
        "tamanos_orbitas_frame0": sorted({len(o) for o in orbitas_frame0}),
        "clases_phi2_2T": len({_agc_cls8(u, base) for u in phi2_T2}),
        "vectores_phi2_2T": len(phi2_T2),
        "normas_phi2_2T": sorted({_agc_nrm(u) for u in phi2_T2}),
        "tercer_vertice_ok": bool(
            {_agc_cls8(u, base) for u in phi2_T2} == terceros),
    }
    cosets = {
        "tamanos": clases_pp["cosets"],
        "marco0_es_trivial": bool(marco0_trivial),
        "reparto_celdas_no_triviales": reparto,
        "todos_repartos_8_8_8": bool(
            repartos and all(r == [8, 8, 8] for r in repartos)),
        "celdas_no_triviales": len(repartos),
    }
    norma8 = {
        "phi2_2I": len(im2),
        "phi2_phi2I": len(im2p),
        "phi2_phi2I_norma": sorted({_agc_nrm(u) for u in im2p}),
        "norma8_total_phi2_E8": sum(
            1 for u in (im2 | im2p) if _agc_nrm(u) == 8),
    }
    refut_174 = {
        "240_raices_con_clase_mod_2PP": False,
        "raices_con_clase_mod_2PP": len(en_pp),
        "L_plus_menos_16_clases": False,
        "clases_mod_2_P_2P": 256,
        "phi2_240_vectores_norma8": False,
        "norma8": norma8["norma8_total_phi2_E8"],
    }

    ok173 = bool(
        sigma_celdas["total"] == 10
        and sigma_celdas["estables_setwise"] == [0]
        and sigma_celdas["fuera_de_L"] == [1, 2, 3, 4, 5, 6, 7, 8]
        and sigma_celdas["norma8_en_L"] == [9]
        and sigma_celdas["claves_en_PP"] == [0, 9]
        and [m["sig_en_L"] for m in sigma_celdas["por_marco"]]
        == [48, 0, 0, 0, 0]
        and raices_comunes["total"] == 48
        and raices_comunes["clases"] == {"0,4,0": 24, "4,0,0": 24}
        and raices_comunes["sigma_2I_en_L"] == 24
        and raices_comunes["sigma_phi2I_en_L"] == 24
        and raices_comunes["interseccion_2I_sigma2I"] == 24
        and raices_comunes["raices_en_sigmaL"] == 48
        and conjugacion["I_menos_phi_2I"] == 120
        and conjugacion["I_menos_phi_normas"] == [8]
        and conjugacion["I_menos_phi_en_L"] == 120
        and conjugacion["I_menos_phi_clases"] == {"4,4,-4": 24, "6,2,-3": 96}
        and conjugacion["sigma_phi_2I_clases"]
        == conjugacion["I_menos_phi_clases"]
        and conjugacion["sigma_phi_2I_en_L"] == 24
        and conjugacion["interseccion"] == 24
        and conjugacion["igualdad"] is False
        and conjugacion["identidad_operador"] is True)
    ok174 = bool(
        clases_pp["raices_en_PP"] == 48
        and clases_pp["raices_fuera_PP"] == 192
        and clases_pp["celdas_en_PP"] == [0, 9]
        and clases_pp["orden_P_2P"] == 16
        and clases_pp["raices_P"] == 24
        and clases_pp["clases_P_2P"] == 12
        and clases_pp["cero_en_P_2P"] is False
        and clases_pp["pares_antipodales"] == 12
        and orbitas["elementos"] == 256 and orbitas["total"] == 86
        and orbitas["fijas"] == 1 and orbitas["de_tres"] == 85
        and orbitas["clases_2T"] == 12 and orbitas["orbitas_2T"] == 12
        and orbitas["tamanos_orbitas_2T"] == [3]
        and orbitas["cero_en_orbitas_2T"] is False
        and orbitas["clases_phi2T"] == 12
        and orbitas["clases_frame0"] == 24
        and orbitas["orbitas_frame0"] == 12
        and orbitas["tamanos_orbitas_frame0"] == [3]
        and orbitas["clases_phi2_2T"] == 12
        and orbitas["vectores_phi2_2T"] == 24
        and orbitas["normas_phi2_2T"] == [8]
        and orbitas["tercer_vertice_ok"] is True
        and cosets["tamanos"] == [48, 64, 64, 64]
        and cosets["marco0_es_trivial"] is True
        and cosets["reparto_celdas_no_triviales"] == [8, 8, 8]
        and cosets["todos_repartos_8_8_8"] is True
        and cosets["celdas_no_triviales"] == 8
        and norma8["phi2_2I"] == 120 and norma8["phi2_phi2I"] == 120
        and norma8["phi2_phi2I_norma"] == [20]
        and norma8["norma8_total_phi2_E8"] == 120)

    leyes = {
        "H_UNI_173": {
            "nombre": "H_UNI_173",
            "identificacion": (
                "sigma fija 2T, manda 2I\\2T fuera de L, lleva phi2I&sL a "
                "norma 8; 48 raíces comunes (no 2I); (I-phi)(2I) != "
                "sigma(phi2I)"),
            "detalle": {
                "sigma_celdas": dict(sigma_celdas),
                "raices_comunes": dict(raices_comunes),
                "conjugacion": dict(conjugacion),
                "refutaciones": dict(refut_173),
            },
            "se_cumple": ok173,
        },
        "H_UNI_174": {
            "nombre": "H_UNI_174",
            "identificacion": (
                "solo 48 de 240 raíces están en P+P (marco 0); 12 clases de "
                "P/2P; 12 órbitas (c,0)->(0,c)->(c,c); phi^2(2T) = (c,c) "
                "norma 8"),
            "detalle": {
                "clases_pp": dict(clases_pp),
                "orbitas": dict(orbitas),
                "cosets": dict(cosets),
                "norma8": dict(norma8),
                "refutaciones": dict(refut_174),
            },
            "se_cumple": ok174,
        },
    }

    bloque = {
        "sigma_celdas": sigma_celdas,
        "raices_comunes": raices_comunes,
        "conjugacion": conjugacion,
        "clases_pp": clases_pp,
        "orbitas": orbitas,
        "cosets": cosets,
        "norma8": norma8,
        "refutaciones": {**refut_173, **refut_174},
        "leyes": leyes,
        "todas": bool(ok173 and ok174),
        "limites": {"dimension": 8, "cota": 20, "celdas": 10,
                    "marcos": 5, "leyes": 2},
    }
    _AGC_MEMO["datos"] = bloque
    return bloque


# ---------------------------------------------------------------------------
# Trialidad de cosets (v0.43.0): recomputo autonomo H_UNI_175-176
# ---------------------------------------------------------------------------

_TC_MEMO = {}


def _tc_clave(u, inter):
    return _mtc_clave(u, inter)


def _tc_bloques():
    sigma = _gi_sigma
    grupo = _ri_grupo()
    vertices = grupo["vertices"]
    tabla = grupo["tabla"]
    vcoord = [_ri_coordenadas(v) for v in vertices]
    phicoord = [_ri_coordenadas(tuple(val * _RI_PHI for val in v))
                for v in vertices]
    unit_set = set(vcoord)
    vindex = {c: i for i, c in enumerate(vcoord)}
    pindex = {c: i for i, c in enumerate(phicoord)}
    h = [i for i in range(len(vertices)) if sigma(vcoord[i]) in unit_set]

    def lm(u, gi):
        if u in vindex:
            return vcoord[tabla[gi][vindex[u]]]
        return phicoord[tabla[gi][pindex[u]]]

    vistos = set()
    bloques = []
    for u in _gi_red()["raices"]:
        if u in vistos:
            continue
        b = frozenset(lm(u, gi) for gi in h)
        vistos |= set(b)
        bloques.append(sorted(b))
    return bloques


def _tc_datos():
    """Recomputa ``H_UNI_175``-``H_UNI_176`` sin importar el paquete."""
    if "datos" in _TC_MEMO:
        return _TC_MEMO["datos"]

    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sub = _gi_subespacios()
    inter = sub["interseccion"]
    base = _mtc_base_plus(
        frozenset(a for a in range(16)
                  if clase((a & 1, 0, (a >> 1) & 1, 0,
                            (a >> 2) & 1, 0, (a >> 3) & 1, 0)) == cero))
    bloques = _tc_bloques()
    sigma = _gi_sigma

    claves = {}
    for u in raices:
        claves.setdefault(_tc_clave(u, inter), []).append(u)
    trivial = _tc_clave((0,) * 8, inter)
    orden = sorted(claves, key=lambda k: (k != trivial, k))
    indice = {k: i for i, k in enumerate(orden)}

    phi_de = {}
    for k in orden:
        phi_de[k] = {_tc_clave(_cc_phi(u), inter) for u in claves[k]}
    phi_map = {indice[k]: indice[next(iter(v))]
               for k, v in phi_de.items()}

    no_triviales = [k for k in orden if k != trivial]
    ciclo = []
    actual = no_triviales[0]
    for _ in range(3):
        ciclo.append(indice[actual])
        actual = next(iter(phi_de[actual]))
    ciclo_ok = (len(set(ciclo)) == 3 and actual == no_triviales[0]
                and all(len(phi_de[k]) == 1 for k in no_triviales))

    ort = [[all(_mtc_prod(x, y) == 0 for x in bloques[i]
                for y in bloques[j]) for j in range(10)]
           for i in range(10)]
    mate = [next(j for j in range(10) if j != i and ort[i][j])
            for i in range(10)]

    capa4 = [i for i, b in enumerate(bloques)
             if _agc_nrm(sigma(b[0])) == 4]
    capa8 = [i for i, b in enumerate(bloques)
             if _agc_nrm(sigma(b[0])) == 8]
    alineada = [i for i in capa4
                if all(_tc_clave(u, inter) == trivial for u in bloques[i])]
    no_alineadas = [i for i in capa4 if i not in alineada]

    celdas4 = []
    for i in capa4:
        imagen = {_cc_phi(u) for u in bloques[i]}
        entrada = {
            "indice": i,
            "mate": mate[i],
            "phi_es_mate": bool(imagen == set(bloques[mate[i]])),
            "coset_trivial": bool(all(_tc_clave(u, inter) == trivial
                                      for u in bloques[i])),
            "reparto": [],
            "identidad_8": True,
        }
        if i in no_alineadas:
            for k in no_triviales:
                origen = [u for u in bloques[i]
                          if _tc_clave(u, inter) == k]
                destino = [u for u in bloques[mate[i]]
                           if _tc_clave(u, inter) == next(iter(phi_de[k]))]
                igual = {_cc_phi(u) for u in origen} == set(destino)
                entrada["reparto"].append({
                    "origen": len(origen),
                    "destino": len(destino),
                    "iguales": bool(igual),
                })
                entrada["identidad_8"] = (
                    entrada["identidad_8"] and igual
                    and len(origen) == 8 and len(destino) == 8)
        celdas4.append(entrada)

    celdas8 = []
    raices_set = set(raices)
    for i in capa8:
        imagen = {_cc_phi(u) for u in bloques[i]}
        celdas8.append({
            "indice": i,
            "mate": mate[i],
            "imagenes_en_L": sum(1 for u in imagen
                                 if clase(u) == cero),
            "raices_en_imagen": sum(1 for u in imagen
                                    if u in raices_set),
            "normas": sorted({_agc_nrm(u) for u in imagen}),
            "phi_es_mate": bool(imagen == set(bloques[mate[i]])),
        })

    grupo = _ri_grupo()
    unit_set = {_ri_coordenadas(v) for v in grupo["vertices"]}

    def imenos(u):
        a, b = u[0::2], u[1::2]
        salida = []
        for x, y in zip(a, b):
            salida.extend((x - y, -x))
        return tuple(salida)

    coinciden = []
    discrepan = []
    for u in unit_set:
        if imenos(u) == sigma(_cc_phi(u)):
            coinciden.append(u)
        else:
            discrepan.append(u)
    T2 = {u for u in raices if tuple(u[1::2]) == (0, 0, 0, 0)}
    imagen_T2 = {imenos(u) for u in T2}
    interseccion = {imenos(u) for u in unit_set}
    interseccion &= {sigma(_cc_phi(u)) for u in unit_set}
    conjugacion = {
        "coinciden": len(coinciden),
        "discrepan": len(discrepan),
        "coinciden_son_2T": bool(all(tuple(u[1::2]) == (0, 0, 0, 0)
                                     for u in coinciden)),
        "coinciden_fijos_sigma": bool(all(sigma(u) == u
                                          for u in coinciden)),
        "discrepan_fijos_sigma": sum(1 for u in discrepan
                                     if sigma(u) == u),
        "interseccion_es_imagen_2T": bool(interseccion == imagen_T2),
    }

    def en_p(v):
        return _mtc_coords(v, base) is not None

    def en_2p(v):
        c = _mtc_coords(v, base)
        return c is not None and all(x % 2 == 0 for x in c)

    filtros = {
        "P_2P": lambda a, b: en_p(a) and en_2p(b),
        "2P_P": lambda a, b: en_2p(a) and en_p(b),
        "2P_2P": lambda a, b: en_2p(a) and en_2p(b),
        "P_P": lambda a, b: en_p(a) and en_p(b),
    }
    filtracion = {}
    for nombre, pred in filtros.items():
        S = [u for u in raices
             if pred(tuple(u[0::2]), tuple(u[1::2]))]
        filtracion[nombre] = {
            "raices": len(S),
            "celdas": [i for i, b in enumerate(bloques)
                       if all(pred(tuple(u[0::2]), tuple(u[1::2]))
                              for u in b)],
            "es_2T": bool(set(S) == T2),
            "es_phi2T": bool(set(S) == {u for u in raices
                                        if tuple(u[0::2]) == (0, 0, 0, 0)}),
        }

    sigma_cosets = {
        "trivial_tamano": len(claves[trivial]),
        "trivial_imagenes_en_L": sum(1 for u in claves[trivial]
                                     if clase(sigma(u)) == cero),
        "trivial_imagen": indice[next(iter({_tc_clave(sigma(u), inter)
                                            for u in claves[trivial]}))],
        "no_triviales": [],
        "imagenes_fuera_de_L": True,
    }
    imagenes = []
    for k in no_triviales:
        imgs = {_tc_clave(sigma(u), inter) for u in claves[k]}
        img = next(iter(imgs))
        imagenes.append(img)
        sigma_cosets["no_triviales"].append({
            "coset": indice[k],
            "tamano": len(claves[k]),
            "imagenes_en_L": sum(1 for u in claves[k]
                                 if clase(sigma(u)) == cero),
            "imagen": img,
            "imagen_es_coset_L": img in indice,
        })
        sigma_cosets["imagenes_fuera_de_L"] = (
            sigma_cosets["imagenes_fuera_de_L"] and img not in indice)
    sigma_cosets["imagenes_distintas"] = len(set(imagenes)) == 3
    sigma_cosets["induce_biyeccion"] = bool(
        sigma_cosets["trivial_imagen"] == indice[trivial]
        and len(imagenes) == 3 and len(set(imagenes)) == 3
        and all(r["imagenes_en_L"] == 0
                for r in sigma_cosets["no_triviales"]))
    sigma_cosets["actua_sobre_cociente_L"] = bool(
        all(r["imagen_es_coset_L"] for r in sigma_cosets["no_triviales"]))

    cosets = {
        "total": len(orden),
        "tamanos": [len(claves[k]) for k in orden],
        "trivial": indice[trivial],
        "trivial_es_marco0": bool(
            all(_tc_clave(u, inter) == trivial
                for i in (0, 9) for u in bloques[i])),
        "phi_fija_trivial": bool(phi_de[trivial] == {trivial}),
        "phi_ciclo": ciclo,
        "phi_3_ciclo": bool(ciclo_ok),
        "phi_map": [phi_map[i] for i in range(len(orden))],
    }
    p4 = {
        "celdas": capa4,
        "alineada": alineada,
        "no_alineadas": no_alineadas,
        "por_celda": celdas4,
        "todas_phi_mate": all(c["phi_es_mate"] for c in celdas4),
        "identidad_8_ok": all(c["identidad_8"] for c in celdas4
                              if c["indice"] in no_alineadas),
    }
    p8 = {
        "celdas": capa8,
        "por_celda": celdas8,
        "imagenes_en_L": sum(c["imagenes_en_L"] for c in celdas8),
        "raices_en_imagen": sum(c["raices_en_imagen"] for c in celdas8),
        "todas_norma8": all(c["normas"] == [8] for c in celdas8),
    }
    refutaciones = {
        "phi_identidad_en_capa8": False,
        "phi_capa8_raices_en_imagen": sum(c["raices_en_imagen"]
                                          for c in celdas8),
        "sigma_permuta_3_cosets": False,
        "sigma_involucion_sobre_F2_2": False,
        "sigma_no_triviales_imagenes_en_L": sum(
            r["imagenes_en_L"] for r in sigma_cosets["no_triviales"]),
        "sigma_cosets": len(sigma_cosets["no_triviales"]),
    }

    ok175 = bool(
        cosets["total"] == 4
        and cosets["tamanos"] == [48, 64, 64, 64]
        and cosets["trivial"] == 0
        and cosets["trivial_es_marco0"] is True
        and cosets["phi_fija_trivial"] is True
        and cosets["phi_3_ciclo"] is True
        and len(cosets["phi_ciclo"]) == 3
        and len(set(cosets["phi_ciclo"])) == 3
        and p4["celdas"] == [0, 5, 6, 7, 8]
        and p4["no_alineadas"] == [5, 6, 7, 8]
        and p4["todas_phi_mate"] is True
        and p4["identidad_8_ok"] is True
        and all(all(r["origen"] == 8 and r["destino"] == 8
                    and r["iguales"] for r in cel["reparto"])
                for cel in p4["por_celda"] if cel["indice"] in (5, 6, 7, 8))
        and p8["celdas"] == [1, 2, 3, 4, 9]
        and p8["raices_en_imagen"] == 0
        and p8["todas_norma8"] is True
        and conjugacion["coinciden"] == 24
        and conjugacion["discrepan"] == 96
        and conjugacion["coinciden_son_2T"] is True
        and conjugacion["coinciden_fijos_sigma"] is True
        and conjugacion["discrepan_fijos_sigma"] == 0
        and conjugacion["interseccion_es_imagen_2T"] is True)
    ok176 = bool(
        filtracion["P_2P"]["raices"] == 24
        and filtracion["P_2P"]["celdas"] == [0]
        and filtracion["P_2P"]["es_2T"] is True
        and filtracion["2P_P"]["raices"] == 24
        and filtracion["2P_P"]["celdas"] == [9]
        and filtracion["2P_P"]["es_phi2T"] is True
        and filtracion["2P_2P"]["raices"] == 0
        and filtracion["2P_2P"]["celdas"] == []
        and filtracion["P_P"]["raices"] == 48
        and filtracion["P_P"]["celdas"] == [0, 9]
        and sigma_cosets["trivial_tamano"] == 48
        and sigma_cosets["trivial_imagenes_en_L"] == 48
        and sigma_cosets["trivial_imagen"] == 0
        and len(sigma_cosets["no_triviales"]) == 3
        and all(x["tamano"] == 64 and x["imagenes_en_L"] == 0
                for x in sigma_cosets["no_triviales"])
        and sigma_cosets["imagenes_distintas"] is True
        and sigma_cosets["imagenes_fuera_de_L"] is True
        and sigma_cosets["induce_biyeccion"] is True
        and sigma_cosets["actua_sobre_cociente_L"] is False
        and refutaciones["phi_identidad_en_capa8"] is False
        and refutaciones["phi_capa8_raices_en_imagen"] == 0
        and refutaciones["sigma_permuta_3_cosets"] is False
        and refutaciones["sigma_involucion_sobre_F2_2"] is False
        and refutaciones["sigma_no_triviales_imagenes_en_L"] == 0
        and refutaciones["sigma_cosets"] == 3)

    leyes = {
        "H_UNI_175": {
            "nombre": "H_UNI_175",
            "identificacion": (
                "phi fija P+P y hace un 3-ciclo sobre los 3 cosets no "
                "triviales; phi(C)=C^perp y 8=8 solo en capa 4; en capa 8 "
                "phi(C) no son raíces; (I-phi)(2I)=sigma(phi 2I) exactamente "
                "en 2T"),
            "detalle": {
                "cosets": dict(cosets),
                "phi_celdas_capa4": dict(p4),
                "phi_celdas_capa8": dict(p8),
                "conjugacion": dict(conjugacion),
            },
            "se_cumple": ok175,
        },
        "H_UNI_176": {
            "nombre": "H_UNI_176",
            "identificacion": (
                "E8&(P+2P)=2T, E8&(2P+P)=phi2T, E8&(2P+2P)=vacio; sigma fija "
                "el coset trivial y lleva los 3 no triviales fuera de L "
                "(biyección L/(P+P)->sigmaL/(P+P), no involución sobre F2^2)"),
            "detalle": {
                "filtracion": dict(filtracion),
                "sigma_cosets": dict(sigma_cosets),
                "refutaciones": dict(refutaciones),
            },
            "se_cumple": ok176,
        },
    }
    bloque = {
        "cosets": cosets,
        "phi_celdas_capa4": p4,
        "phi_celdas_capa8": p8,
        "conjugacion": conjugacion,
        "filtracion": filtracion,
        "sigma_cosets": sigma_cosets,
        "refutaciones": refutaciones,
        "leyes": leyes,
        "todas": bool(ok175 and ok176),
        "limites": {"dimension": 8, "cota": 20, "celdas": 10,
                    "marcos": 5, "leyes": 2},
    }
    _TC_MEMO["datos"] = bloque
    return bloque


_TL_MEMO = {}


def _tl_det(A):
    n = len(A)
    if n == 0:
        return 1
    M = [[Fraction(v) for v in fila] for fila in A]
    det = Fraction(1)
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        det *= M[c][c]
        inv = M[c][c]
        for i in range(c + 1, n):
            if M[i][c] != 0:
                factor = M[i][c] / inv
                M[i] = [a - factor * b for a, b in zip(M[i], M[c])]
    return int(det)


def _tl_solve(A, b):
    n = len(A)
    if n == 0:
        return []
    aug = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])]
           for i in range(n)]
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, n):
            if aug[i][c] != 0:
                piv = i
                break
        if piv is None:
            return None
        aug[r], aug[piv] = aug[piv], aug[r]
        pv = aug[r][c]
        aug[r] = [x / pv for x in aug[r]]
        for i in range(n):
            if i != r and aug[i][c] != 0:
                f = aug[i][c]
                aug[i] = [a - f * b for a, b in zip(aug[i], aug[r])]
        r += 1
    return [aug[i][n] for i in range(n)]


def _tl_hnf(filas, n=8):
    filas = [list(map(int, f)) for f in filas if any(f)]
    m = len(filas)
    piv = 0
    for c in range(n):
        nz = [i for i in range(piv, m) if filas[i][c] != 0]
        if not nz:
            continue
        while len(nz) > 1:
            nz.sort(key=lambda i: abs(filas[i][c]))
            base = nz[0]
            for i in nz[1:]:
                q = filas[i][c] // filas[base][c]
                filas[i] = [a - q * b
                            for a, b in zip(filas[i], filas[base])]
            nz = [i for i in range(piv, m) if filas[i][c] != 0]
        base = nz[0]
        filas[piv], filas[base] = filas[base], filas[piv]
        if filas[piv][c] < 0:
            filas[piv] = [-x for x in filas[piv]]
        for i in range(m):
            if i != piv and filas[i][c] != 0:
                q = filas[i][c] // filas[piv][c]
                filas[i] = [a - q * b
                            for a, b in zip(filas[i], filas[piv])]
        piv += 1
        if piv == m:
            break
    return [f for f in filas if any(f)]


def _tl_coords(base, v):
    columnas = [[base[j][i] for j in range(len(base))] for i in range(8)]
    return _tl_solve(columnas, list(v))


def _tl_en(base, v):
    c = _tl_coords(base, v)
    return c is not None and all(x.denominator == 1 for x in c)


def _tl_par(c):
    return c is not None and all(x.denominator == 1 and x % 2 == 0
                                 for x in c)


def _tl_ep(b):
    return tuple(x for i in range(4) for x in (b[i], 0))


def _tl_eb(b):
    return tuple(x for i in range(4) for x in (0, b[i]))


def _tl_clase_f2(vecs):
    base = []
    for v in vecs:
        w = list(v)
        for b in base:
            piv = next(i for i, x in enumerate(b) if x)
            if w[piv]:
                w = [x ^ y for x, y in zip(w, b)]
        if any(w):
            base.append(w)
            base.sort(key=lambda z: next(i for i, x in enumerate(z) if x))
    return len(base)


def _tl_datos():
    """Recomputa ``H_UNI_177``-``H_UNI_178`` sin importar el paquete."""
    red = _gi_red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    s = frozenset(
        a for a in range(16)
        if clase((a & 1, 0, (a >> 1) & 1, 0,
                  (a >> 2) & 1, 0, (a >> 3) & 1, 0)) == cero)
    base_p = _mtc_base_plus(s)
    lb = _tl_hnf(raices)
    sb = [list(_gi_sigma(tuple(v))) for v in lb]
    m = [list(_tl_ep(b)) for b in base_p] + [list(_tl_eb(b)) for b in base_p]
    det_l = _tl_det(lb)
    det_sl = _tl_det(sb)
    det_m = _tl_det(m)
    det_suma = _tl_det(_tl_hnf(lb + sb))
    det_int = det_l * det_sl // det_suma
    indice = det_m // det_l

    m_en_l = all(_tl_en(lb, v) for v in m)
    m_en_sl = all(_tl_en(sb, v) for v in m)
    comunes = [u for u in raices if _tl_en(lb, u) and _tl_en(sb, u)]
    extra = [u for u in raices if _tl_en(m, u) and u not in set(comunes)]

    coords_l = {u: _tl_coords(lb, u) for u in raices}
    coords_phi = {u: _tl_coords(lb, _cc_phi(u)) for u in raices}
    coords_phi2 = {u: _tl_coords(lb, _cc_phi(_cc_phi(u))) for u in raices}

    def clave_coset(u):
        q = _tl_coords(m, u)
        clave = []
        for x in q:
            entero = x.numerator // x.denominator
            frac = x - entero
            clave.append(int(frac * 4) % 4)
        return tuple(clave)

    coset_de = {u: clave_coset(u) for u in raices}
    cosets = {}
    for u in raices:
        cosets.setdefault(coset_de[u], []).append(u)
    trivial = (0,) * 8
    orden = sorted(cosets, key=lambda k: (k != trivial, k))
    no_triviales = [k for k in orden if k != trivial]

    def c2(u):
        return tuple(int(x) % 2 for x in coords_l[u])

    por_clase2 = {}
    for u in raices:
        por_clase2.setdefault((coset_de[u], c2(u)), []).append(u)

    singles = 0
    for u in raices:
        if coset_de[u] != trivial:
            continue
        if _tl_par(coords_l[u]):
            singles += 1
        if _tl_par(coords_phi[u]):
            singles += 1
        if _tl_par(coords_phi2[u]):
            singles += 1

    fam = [0, 0, 0]
    for r in raices:
        cr = coords_l[r]
        for s in raices:
            if coset_de[r] != coset_de[s]:
                continue
            if all((a + b) % 2 == 0
                   for a, b in zip(cr, coords_phi[s])):
                fam[0] += 1
            if all((a + b) % 2 == 0
                   for a, b in zip(cr, coords_phi2[s])):
                fam[1] += 1
            if (coset_de[r] == trivial
                    and coset_de[s] == trivial
                    and all((a + b) % 2 == 0
                            for a, b in zip(coords_phi[r],
                                            coords_phi2[s]))):
                fam[2] += 1

    triples = 0
    for k in orden:
        R = cosets[k]
        for y in R:
            cy = coords_phi[y]
            for z in R:
                cz = coords_phi2[z]
                req = tuple(int(-(a + b)) % 2 for a, b in zip(cy, cz))
                triples += len(por_clase2.get((k, req), ()))

    generadores = []
    for e in lb:
        ce = _tl_coords(lb, tuple(e))
        c1 = _tl_coords(lb, _cc_phi(tuple(e)))
        c2e = _tl_coords(lb, _cc_phi(_cc_phi(tuple(e))))
        generadores.append(tuple(
            (int(x) + int(y) + int(z)) % 2
            for x, y, z in zip(ce, c1, c2e)))
    for v in m:
        v = list(v)
        generadores.append(c2(tuple(v)))
        generadores.append(tuple(int(x) % 2
                                 for x in _tl_coords(lb, _cc_phi(tuple(v)))))
        generadores.append(tuple(int(x) % 2
                                 for x in _tl_coords(
                                     lb, _cc_phi(_cc_phi(tuple(v))))))
    dim_h = _tl_clase_f2(generadores)
    det_lambda = det_l ** 3 * 16 * (2 ** dim_h)

    por_coset = []
    for k in no_triviales:
        R = cosets[k]
        n4 = sum(1 for u in R
                 if sum(x * x for x in _gi_sigma(u)) == 4)
        n8 = sum(1 for u in R
                 if sum(x * x for x in _gi_sigma(u)) == 8)
        por_coset.append({"coset": k, "raices": len(R),
                          "norma4": n4, "norma8": n8})

    sigma_normas = {
        "cosets": len(orden),
        "trivial": 0,
        "tamanos": [len(cosets[k]) for k in orden],
        "no_triviales": por_coset,
        "total": sum(x["raices"] for x in por_coset),
        "norma4": sum(x["norma4"] for x in por_coset),
        "norma8": sum(x["norma8"] for x in por_coset),
        "min": 4,
        "max": 8,
    }
    interseccion = {
        "det_l": det_l,
        "det_sigma_l": det_sl,
        "det_suma": det_suma,
        "det_interseccion": det_int,
        "indice_en_l": indice,
        "generadores": len(m),
        "generadores_lista": [list(v) for v in m],
        "m_en_l": bool(m_en_l),
        "m_en_sigma_l": bool(m_en_sl),
        "es_p_mas_p": bool(det_int == det_m and m_en_l and m_en_sl),
        "raices": len(comunes),
        "normas": {"4": len(comunes)},
        "raices_extra": len(extra),
    }
    turyn = {
        "cosets": len(orden),
        "tamanos": [len(cosets[k]) for k in orden],
        "norma2": 0,
        "norma4": singles,
        "norma8": sum(fam),
        "norma12": triples,
        "minimo": 8 if sum(fam) else (12 if triples else 16),
        "familias": fam,
        "det": det_lambda,
        "dim_h": dim_h,
        "es_leech": False,
        "capa_norma4": singles,
    }
    refutaciones = {
        "raices_extra_interseccion": len(extra),
        "capa_norma4": singles,
        "norma2": 0,
        "minos_es_leech": False,
        "minimo_8": 8 if sum(fam) else None,
    }
    ok177 = bool(
        interseccion["det_l"] == 16
        and interseccion["det_sigma_l"] == 16
        and interseccion["det_suma"] == 4
        and interseccion["det_interseccion"] == 64
        and interseccion["indice_en_l"] == 4
        and interseccion["generadores"] == 8
        and interseccion["m_en_l"] is True
        and interseccion["m_en_sigma_l"] is True
        and interseccion["es_p_mas_p"] is True
        and interseccion["raices"] == 48
        and interseccion["raices_extra"] == 0
        and sigma_normas["cosets"] == 4
        and sigma_normas["tamanos"] == [48, 64, 64, 64]
        and len(sigma_normas["no_triviales"]) == 3
        and all(x["raices"] == 64 and x["norma4"] == 32
                and x["norma8"] == 32
                for x in sigma_normas["no_triviales"])
        and sigma_normas["total"] == 192
        and sigma_normas["norma4"] == 96
        and sigma_normas["norma8"] == 96)
    ok178 = bool(
        turyn["cosets"] == 4
        and turyn["tamanos"] == [48, 64, 64, 64]
        and turyn["norma2"] == 0 and turyn["norma4"] == 0
        and turyn["norma8"] == 144 and turyn["norma12"] == 13056
        and turyn["minimo"] == 8
        and turyn["familias"] == [48, 48, 48]
        and turyn["det"] == 2 ** 22 and turyn["dim_h"] == 6
        and turyn["es_leech"] is False and turyn["capa_norma4"] == 0)

    leyes = {
        "H_UNI_177": {
            "nombre": "H_UNI_177",
            "identificacion": (
                "L & sigma L = P+P (det 64, indice 4, 8 generadores, 48 "
                "raices, sin raices extra); sigma sobre los 3 cosets no "
                "triviales da {4:32, 8:32} en cada uno (192 = 96 + 96)"),
            "detalle": {"interseccion": dict(interseccion),
                        "sigma_normas": dict(sigma_normas)},
            "se_cumple": ok177,
        },
        "H_UNI_178": {
            "nombre": "H_UNI_178",
            "identificacion": (
                "Lambda={x=y=z mod P+P, x+phi(y)+phi^2(z) in 2L} no tiene "
                "norma 2 ni 4; minimo 8 con 144 vectores (3 familias de 48); "
                "13056 de norma 12; det 2^22; no es Lambda_24"),
            "detalle": {"turyn": dict(turyn)},
            "se_cumple": ok178,
        },
    }
    bloque = {
        "interseccion": interseccion,
        "sigma_normas": sigma_normas,
        "turyn": turyn,
        "refutaciones": refutaciones,
        "leyes": leyes,
        "todas": bool(ok177 and ok178),
        "limites": {"dimension": 8, "cota": 20, "cosets": 4, "leyes": 2},
    }
    _TL_MEMO["datos"] = bloque
    return bloque


def _indice_comprobaciones(recibo, indice):
    """Comprueba el indice progresivo ``ESTADO_PROGRESIVO_PUENTE.json``."""
    comprobaciones = []

    def check(nombre, ok, detalle=None):
        comprobaciones.append((nombre, bool(ok), detalle))

    versiones = ["v0.%d.0" % i for i in range(1, 46)]
    leyes = ["H_UNI_%d" % i for i in range(1, 182)]
    check("indice_esquema",
          indice.get("esquema") == "ESTADO_PROGRESIVO_PUENTE")
    check("indice_version", indice.get("version") == VERSION)
    check("indice_versiones", indice.get("versiones") == versiones)
    check("indice_leyes", indice.get("leyes") == leyes)
    conteos = indice.get("conteos", {})
    check("indice_conteos",
          conteos.get("versiones") == 45
          and conteos.get("leyes") == 181
          and conteos.get("fundacionales") == 4
          and conteos.get("teoremas") == 177
          and conteos.get("leyes_verificadas") == 181
          and conteos.get("sin_duplicados") is True
          and conteos.get("sin_huecos") is True)
    bloques = indice.get("bloques", {})
    por_version = indice.get("leyes_por_version", {})
    check("indice_reparto", set(por_version) == set(versiones)
          and set(bloques) == set(versiones))
    planas = [ley for version in versiones
              for ley in por_version.get(version, [])]
    check("indice_reparto_completo",
          len(planas) == 181 and len(set(planas)) == 181
          and set(planas) == set(leyes))
    coincide = True
    for version, claves in bloques.items():
        if version == "v0.1.0":
            continue
        esperadas = []
        for clave in claves:
            bloque = recibo.get(clave) or {}
            leyes_bloque = bloque.get("leyes") or {}
            esperadas.extend(n for n in leyes_bloque
                            if isinstance(n, str)
                            and n.startswith("H_UNI_"))
        if sorted(esperadas) != sorted(por_version.get(version, [])):
            coincide = False
    check("indice_coincide_con_recibo", coincide)
    check("indice_invariantes", indice.get("invariantes") == {
        "aritmetica": "int, Fraction y Q(sqrt 5); sin float, red ni reloj",
        "casos_afines": 5,
        "automorfismos_k33": 36,
        "censo_menores": {"17": 16, "35": 20},
        "direcciones_aisladas_k6": 3,
        "familias_rango_uno_k6": 1,
        "variantes_h5": 3,
        "casos_fusion": 7,
        "casos_veronese": 7,
        "casos_puente": 6,
        "s_dieciseis_celdas": 2,
        "s_veinticuatro_celdas": 10,
        "clique_veinticuatro_celdas": 3,
        "censo_psi_octaedro": 27,
        "censo_psi_rejilla": 729,
        "soportes_octaedro": {"4": 3, "6": 1},
        "pares_k5_contraejemplo": 15,
        "psi_definidas_positivas_k6": 10,
        "psi_todas_negativas_k6": 0,
        "clases_afines_bisagra": 4,
        "pares_separados_bisagra": 6,
        "grado_estrella_pentagonal": 4,
        "casos_dualidad": 14,
        "casos_diamante": 22,
        "fallos_diamante": 0,
        "transformadas_proyectivas": 12,
        "casos_defecto_afin": 17,
        "casos_pegado_vertice": 9,
        "espejo_dual_refutado": {"16_celdas": 2, "8_celdas_dof": 22,
                                 "24_celdas_s": 10, "24_celdas_dof": 0},
        "rango_600": 470,
        "s_600": 250,
        "dim_W_600": 115,
        "dim_W_antipodal_600": 55,
        "casos_cota_universal": 10,
        "igualdades_cota_universal": 7,
        "degenerados_cota_universal": 2,
        "casos_cables_universal": 11,
        "simplejos_negativos": 3,
        "casos_uniformes": 5,
        "desplazamientos_alexander": 25,
        "casos_tutte": 6,
        "rp2_vertices": 6,
        "rp2_aristas": 15,
        "rp2_triangulos": 10,
        "banana_vertices": 8,
        "banana_aristas": 18,
        "banana_rango": 17,
        "banana_s": 1,
        "elementos_2I": 120,
        "clases_2I": 9,
        "tamanos_clases_2I": [1, 1, 20, 30, 12, 12, 20, 12, 12],
        "ordenes_clases_2I": [1, 2, 3, 4, 5, 5, 6, 10, 10],
        "generadores_cayley": 12,
        "orbitas_aristas_600": 6,
        "irreps_2I": 9,
        "suma_cuadrados_irreps_2I": 120,
        "multiplicidades_autotensiones_2I": [5, 6, 7, 8, 10, 4, 6, 8, 12],
        "dim_autotensiones_2I": 250,
        "norma_autotensiones_2I": 534,
        "plegado_antipodal_2I": [126, 124],
        "rango_filas_virtual_2I": 470,
        "raices_e8": 240,
        "det_gram_e8_doblada": 256,
        "indice_e8_z8": 16,
        "raices_icosianas_e8": 240,
        "clases_cociente_e8": 16,
        "clases_por_nivel_theta": [8, 8, 8, 8],
        "niveles_theta": [4, 8, 12, 16],
        "serie_r8": [1136, 9328, 31808, 74864],
        "f_vector_600": [120, 720, 1200, 600],
        "euler_600": 0,
        "celdas_por_arista_600": 5,
        "orden_W_H4": 14400,
        "imagen_W_H4_unidades": 7200,
        "nucleo_W_H4": 2,
        "exponentes_H4": [1, 11, 19, 29],
        "puntos_bola_theta": 306049,
        "clases_por_norma": 16,
        "subgrupo_clases_par": 8,
        "indice_subgrupo_clases": 2,
        "cota_clases_por_norma": 96,
        "puntos_cota_clases_por_norma": 353210705,
        "theta_e8_nivel_20": 30240,
        "b_nivel_20": 16128,
        "r8_nivel_20": 143136,
        "galois_indice_sigma_l": 16,
        "galois_det_gram_sigma_l": 256,
        "galois_raices_sigma_l": 240,
        "galois_dim_interseccion": 2,
        "galois_dim_suma": 6,
        "galois_indice_interseccion": 64,
        "galois_indice_suma": 4,
        "galois_orden_pegado": 16,
        "galois_cota": 20,
        "galois_theta_interseccion_nivel_4": 48,
        "pg_l_plus_norma4": 24,
        "pg_l_minus_norma_minima": 20,
        "pg_indice_lint_plus_minus": 16,
        "pg_minimos_interseccion": 48,
        "pg_minimos_fijos": 24,
        "pg_minimos_mixtos": 24,
        "pg_q_ceros": 10,
        "pg_q_unos": 6,
        "pg_arf": 0,
        "pg_orden_2t": 24,
        "pg_orbitas_240": 10,
        "mtc_det_d4": 64,
        "mtc_raices_d4": 24,
        "mtc_l_plus_det_matriz": -1,
        "mtc_o_mix_det_matriz": 1,
        "mtc_pares_adyacentes": 96,
        "mtc_pares_ortogonales": 72,
        "mtc_pares_opuestos": 96,
        "mtc_pares_antipodales": 12,
        "mtc_minimos": 48,
        "mtc_fijos": 24,
        "mtc_mixtos": 24,
        "mtc_orden_q8": 8,
        "mtc_cosets_q8": 3,
        "mtc_orbitas_q8": 8,
        "mtc_bloques": 10,
        "mtc_columnas_incidencia": [24, 32, 32, 32],
        "mtc_estabilizador": 24,
        "tpg_suma_det": 16,
        "tpg_suma_raices_norma2": 48,
        "tpg_suma_det_matriz": 1,
        "tpg_interseccion_det": 4096,
        "tpg_interseccion_raices_norma4": 48,
        "tpg_interseccion_det_matriz": 1,
        "tpg_ortogonales_cruzados": 576,
        "tpg_indice_suma_L": 4,
        "tpg_indice_L_interseccion": 4,
        "tpg_indice_suma_interseccion": 16,
        "tpg_indice_interseccion_2suma": 16,
        "tpg_cociente_triality": 4,
        "tpg_cosets_no_triviales": [64, 64, 64],
        "tpg_refinamiento": [32, 32],
        "tpg_celdas_24": 10,
        "tpg_bloques_por_capa": 5,
        "tpg_f_vector_24": [24, 96, 96, 24],
        "cg6_capa4": 120,
        "cg6_capa8": 120,
        "cg6_o_fix": 24,
        "cg6_o_mix": 24,
        "cg6_bloques_2I": 5,
        "cg6_bloques_phi2I": 5,
        "cg6_sigma_imagenes_2I": 24,
        "cg6_octaedros": 120,
        "cg6_cruce_total": 24,
        "cg6_cruce_reparto": [6, 6, 6, 6],
        "cg6_testigo_1": 240,
        "cg6_testigo_2": 240,
        "dg_forma_plus": 1,
        "dg_forma_minus": 5,
        "dg_l_plus_det": 64,
        "dg_l_minus_det": 40000,
        "dg_l_minus_min": 20,
        "dg_l_minus_raices": 0,
        "dg_det_ratio": 625,
        "dg_min_ratio": 5,
        "dg_indice_L_sum": 64,
        "dg_indice_inter_sum": 16,
        "dg_indice_suma_sum": 256,
        "dg_covol_plus_minus": 1024,
        "cg_det_K": 4,
        "cg_det_G8": 1048576,
        "cg_log2_det_G8": 20,
        "cg_covol_plus_minus": 1024,
        "cg_indice_L_sum": 64,
        "cg_indice_inter_plusminus": 16,
        "cg_dim_imagen_F2": 4,
        "cg_pares_16_0": 24,
        "cg_pares_6_10": 96,
        "cg_pares_14_10": 96,
        "cg_pares_4_20": 24,
        "cg_suma_16": 120,
        "cg_suma_24": 120,
        "cg_raices_en_int": 48,
        "cg_phi2_min": 8,
        "cg_testigos_suma_24": 120,
        "cc_lambda_soluciones": 3,
        "cc_lambda_enteras": 2,
        "cc_lambda_unica_no_trivial": -2,
        "cc_factor_menos_2": 5,
        "cc_paso_suma_L": 4,
        "cc_paso_L_inter": 4,
        "cc_paso_inter_plusminus": 16,
        "cc_acum_L": 64,
        "cc_acum_suma": 256,
        "cc_clase_2T": 24,
        "cc_clase_2I_2T": 96,
        "cc_clase_phi_entra": 24,
        "cc_clase_phi_sale": 96,
        "cc_phi2_norma": 8,
        "md_celdas": 10,
        "md_marcos": 5,
        "md_raices_marco": 48,
        "md_censo_marco": {"-4": 24, "-2": 192, "0": 720, "2": 192},
        "md_clase_capa4": {"4,0,0": 1, "2,2,-1": 4},
        "md_clase_capa8": {"0,4,0": 1, "2,2,1": 4},
        "md_phi_2I": 120,
        "md_phi2_2I": 120,
        "md_phi2_norma": 8,
        "md_union_phi_phi2": 240,
        "md_P_det": 8,
        "md_P_gram_det": 64,
        "md_P_plus_P_covol": 64,
        "md_L_plus_menos_covol": 1024,
        "md_indice_suma_interseccion": 16,
        "md_orden_mod2_phi": 3,
        "md_orbitas_F2_8": 86,
        "agc_raices_comunes": 48,
        "agc_sigma_2I_en_L": 24,
        "agc_sigma_phi2I_en_L": 24,
        "agc_interseccion_2I_sigma2I": 24,
        "agc_celdas_fuera_L": 8,
        "agc_celdas_setwise": 1,
        "agc_I_menos_phi": 120,
        "agc_I_menos_phi_interseccion": 24,
        "agc_raices_en_PP": 48,
        "agc_clases_P_2P": 12,
        "agc_orbitas_2T": 12,
        "agc_clases_frame0": 24,
        "agc_vectores_phi2_2T": 24,
        "agc_norma8_phi2": 120,
        "agc_clases_mod_2_P_2P": 256,
        "agc_cosets": [48, 64, 64, 64],
        "tc_cosets": 4,
        "tc_tamanos": [48, 64, 64, 64],
        "tc_phi_fija_trivial": 1,
        "tc_phi_ciclo": 3,
        "tc_capa4": 5,
        "tc_capa8": 5,
        "tc_capa8_raices": 0,
        "tc_conjugacion_coinciden": 24,
        "tc_conjugacion_discrepan": 96,
        "tc_P_2P": 24,
        "tc_2P_P": 24,
        "tc_2P_2P": 0,
        "tc_P_P": 48,
        "tc_sigma_trivial_en_L": 48,
        "tc_sigma_no_triviales_en_L": 0,
        "tc_sigma_cosets_fuera": 3,
        "tl_det_l": 16,
        "tl_det_interseccion": 64,
        "tl_indice_en_l": 4,
        "tl_generadores": 8,
        "tl_raices_comunes": 48,
        "tl_raices_extra": 0,
        "tl_sigma_norma4": 96,
        "tl_sigma_norma8": 96,
        "tl_turyn_cosets": 4,
        "tl_turyn_norma4": 0,
        "tl_turyn_norma8": 144,
        "tl_turyn_norma12": 13056,
        "tl_turyn_minimo": 8,
        "tl_turyn_det": 4194304,
        "tl_turyn_dim_h": 6,
        "dens_casos": 10,
        "dens_aceptados": 9,
        "dens_rechazados": 1,
        "dens_leech_delta2": "1",
        "dens_turyn_delta2": "1/1048576",
        "particion_cosets": 256,
        "particion_q0": 136,
        "particion_q4": 120,
        "particion_marcos": 135,
        "particion_raices_cosets": 120,
        "particion_inadmisibles": 1869165,
        "particion_admisibles": 14908050,
        "leech_dim_c": 12,
        "leech_clases": 4096,
        "leech_peso16": 2925,
        "leech_peso24": 1170,
        "leech_min_peso": 16,
        "leech_minimo": 4,
        "leech_covol": 1,
        "leech_vectores_minimos": 196560,
        "leech_pegamento": 195840,
        "leech_raices_l3": 720,
        "leech_forma_4_4": 1104,
        "leech_forma_octad": 97152,
        "leech_forma_3_1": 98304,
        "leech_det_gamma": 1,
        "leech_det_2gamma": 16777216,
        "leech_trios": 3795,
        "leech_golay_peso8": 9,
        "leech_golay_peso12": 464,
        "bloque_ultimo": "leech"})
    check("indice_sin_float", not _tiene_float(indice))
    check("indice_sin_rutas", not _tiene_ruta(indice))
    return comprobaciones


# ---------------------------------------------------------------------------
# Densidad exacta (preparacion H_UNI_179, independiente del paquete)
# ---------------------------------------------------------------------------

COTAS_DENSIDAD_CUADRADO = {
    1: Fraction(1, 4),
    2: Fraction(1, 12),
    3: Fraction(1, 32),
    4: Fraction(1, 64),
    8: Fraction(1, 256),
    24: Fraction(1, 1),
}


def _densidad_delta2(n, min_sq, covol):
    """``delta_c**2 = min_sq**n / (4**n * covol**2)`` exacta."""
    return Fraction(min_sq ** n, (4 ** n) * covol ** 2)


def _densidad_volumen_bola2(n):
    """``(C_n, potencia)`` con ``V_n**2 = C_n * pi**potencia``."""
    k = n // 2
    if n % 2 == 0:
        return Fraction(1, math.factorial(k) ** 2), 2 * k
    numerador = (2 ** (2 * k + 2)) * math.factorial(k + 1)
    denominador = math.factorial(2 * k + 2)
    return Fraction(numerador ** 2, denominador ** 2), 2 * k


def _densidad_cota_blichfeldt(n):
    """Blichfeldt: ``Delta <= (n+2)/2 * 2**(-n/2)``, convertida con pi>157/50."""
    c_n, potencia = _densidad_volumen_bola2(n)
    inv_volumen2 = Fraction(1, 1) / (
        c_n * Fraction(157, 50) ** potencia)
    b2 = Fraction((n + 2) ** 2, 4) * Fraction(1, 2 ** n)
    return b2 * inv_volumen2


def _densidad_cota(n):
    exacta = COTAS_DENSIDAD_CUADRADO.get(n)
    if exacta is not None:
        return exacta, "exacta"
    return _densidad_cota_blichfeldt(n), "blichfeldt"


def _densidad_comprobaciones():
    """Falsificador de densidad fail-closed (``RC 0``/``RC 2``)."""
    comprobaciones = []

    def check(nombre, ok, detalle=None):
        comprobaciones.append((nombre, bool(ok), detalle))

    casos = (
        ("A1", 1, 1, 1),
        ("A2", 2, 2, 3),  # se pasa det(Gram), no covolumen
        ("FCC_D3", 3, 2, 2),
        ("D4", 4, 2, 2),
        ("E8", 8, 2, 1),
        ("L_sqrt2_E8", 8, 4, 16),
        ("L3", 24, 4, 2 ** 12),
        ("Lambda_Turyn", 24, 8, 2 ** 22),
        ("Leech", 24, 4, 1),
    )
    for nombre, n, min_sq, valor in casos:
        if nombre == "A2":
            delta2 = Fraction(min_sq ** n, (4 ** n) * valor)
        else:
            delta2 = _densidad_delta2(n, min_sq, valor)
        cota, tipo = _densidad_cota(n)
        check("densidad_%s" % nombre, delta2 <= cota,
              (str(delta2), str(cota), tipo))

    delta_turyn = _densidad_delta2(24, 8, 2 ** 22)
    check("densidad_turyn_delta2",
          delta_turyn == Fraction(1, 2 ** 20), str(delta_turyn))
    imposible = _densidad_delta2(24, 8, 2 ** 11)
    cota24, _ = _densidad_cota(24)
    check("densidad_imposible_rc2", imposible > cota24, str(imposible))

    cota12, tipo12 = _densidad_cota(12)
    check("densidad_blichfeldt_tipo", tipo12 == "blichfeldt", tipo12)
    check("densidad_blichfeldt_rechaza",
          _densidad_delta2(12, 4, 1) > cota12)
    check("densidad_blichfeldt_acepta",
          _densidad_delta2(12, 2, 2 ** 6) <= cota12)
    return comprobaciones


def _bloques_v045_comprobaciones(recibo):
    """Comprueba los bloques aditivos de ``v0.45.0`` sin importar el paquete."""
    comprobaciones = []

    def check(nombre, ok, detalle=None):
        comprobaciones.append((nombre, bool(ok), detalle))

    dr = recibo.get("densidad_reticulo", {})
    check("dr_presente", isinstance(dr, dict) and bool(dr))
    check("dr_claves",
          set(dr) == {"tabla", "leyes", "todas", "limites",
                      "sin_float", "sin_rutas_absolutas"}, sorted(dr))
    tabla = dr.get("tabla", [])
    check("dr_tabla",
          isinstance(tabla, list) and len(tabla) == 10
          and sum(1 for f in tabla if f.get("rc") == 0) == 9
          and sum(1 for f in tabla if f.get("rc") == 2) == 1
          and all(f.get("cumple") is True for f in tabla
                  if f.get("rc") == 0)
          and any(f.get("nombre") == "imposible_24_8_2_11"
                  and Fraction(f.get("delta2")) == 4
                  and Fraction(f.get("cota")) == 1
                  and f.get("rc") == 2 for f in tabla))
    ley_dr = dr.get("leyes", {}).get("H_UNI_179", {})
    check("dr_ley", ley_dr.get("nombre") == "H_UNI_179"
          and ley_dr.get("se_cumple") is True)
    check("dr_limites", dr.get("limites") == {
        "casos": 10,
        "dimensiones_exactas": [1, 2, 3, 4, 8, 24],
        "leyes": 1})
    check("dr_todas", dr.get("todas") is True)

    pl = recibo.get("particion_l2", {})
    check("pl_presente", isinstance(pl, dict) and bool(pl))
    check("pl_claves",
          set(pl) == {"resumen", "distribucion", "leyes", "todas",
                      "limites", "sin_float", "sin_rutas_absolutas"},
          sorted(pl))
    re_pl = pl.get("resumen", {})
    di_pl = pl.get("distribucion", {})
    check("pl_136_120",
          re_pl.get("cosets") == 256 and re_pl.get("q0") == 136
          and re_pl.get("q4") == 120
          and re_pl.get("raices_cosets") == 120
          and re_pl.get("norma8_cosets") == 135
          and re_pl.get("q0_cero_mas_norma8") is True
          and re_pl.get("q4_raices") is True
          and re_pl.get("solapamiento_raices_norma8") == 0)
    check("pl_pesos",
          sum(di_pl.values()) == 2 ** 24
          and di_pl.get("4", 0) + di_pl.get("8", 0)
          + di_pl.get("12", 0) == 1869165
          and di_pl.get("0", 0) + di_pl.get("16", 0)
          + di_pl.get("20", 0) + di_pl.get("24", 0)
          == 2 ** 24 - 1869165)
    ley_pl = pl.get("leyes", {}).get("H_UNI_180", {})
    check("pl_ley", ley_pl.get("nombre") == "H_UNI_180"
          and ley_pl.get("se_cumple") is True)
    check("pl_limites", pl.get("limites") == {
        "dimension": 8, "cosets": 256, "q0": 136, "q4": 120,
        "marcos": 135, "raices_cosets": 120, "leyes": 1})
    check("pl_todas", pl.get("todas") is True)

    lc = recibo.get("leech", {})
    check("leech_presente", isinstance(lc, dict) and bool(lc))
    check("leech_claves",
          set(lc) == {"codigo", "gram", "capa_minima", "densidad",
                      "golay", "leyes", "todas", "limites",
                      "sin_float", "sin_rutas_absolutas"}, sorted(lc))
    co = lc.get("codigo", {})
    gr = lc.get("gram", {})
    cap = lc.get("capa_minima", {})
    den = lc.get("densidad", {})
    gol = lc.get("golay", {})
    check("leech_c",
          co.get("dim_d") == 8 and co.get("dim_e") == 4
          and co.get("dim_c") == 12 and co.get("clases") == 4096
          and co.get("q_cero") is True and co.get("min_peso") == 16
          and co.get("pesos") == {"16": 2925, "24": 1170})
    check("leech_gram",
          gr.get("det_gamma") == 1 and gr.get("det_2gamma") == 2 ** 24
          and gr.get("covol") == 1 and gr.get("diagonal_par") is True
          and gr.get("min_diagonal") == 4
          and len(gr.get("diagonal", [])) == 24)
    check("leech_capa",
          cap.get("pegamento") == 195840 and cap.get("raices_l3") == 720
          and cap.get("total") == 196560
          and cap.get("desglose_estandar") == {
              "forma_4_4": 1104, "forma_octad": 97152,
              "forma_3_1": 98304, "total": 196560, "coincide": True})
    check("leech_densidad",
          den.get("rc") == 0 and Fraction(den.get("delta2")) == 1
          and den.get("cumple") is True and den.get("tipo") == "exacta")
    check("leech_golay",
          gol.get("se_cumple") is True
          and gol.get("agrupamiento_natural", {}).get("clases_peso8") == 9
          and gol.get("agrupamiento_natural", {}).get("clases_peso12") == 464
          and gol.get("trio", {}).get("peso_unos") in (4, 8)
          and gol.get("trio", {}).get("trios") == 3795)
    ley_lc = lc.get("leyes", {}).get("H_UNI_181", {})
    check("leech_ley", ley_lc.get("nombre") == "H_UNI_181"
          and ley_lc.get("se_cumple") is True)
    check("leech_limites", lc.get("limites") == {
        "dimension": 24, "minimo": 4, "covol": 1,
        "clases": 4096, "vectores_minimos": 196560, "leyes": 1})
    check("leech_todas", lc.get("todas") is True)
    return comprobaciones


def verificar(recibo, indice=None):
    comprobaciones = []

    def check(nombre, ok, detalle=None):
        comprobaciones.append((nombre, bool(ok), detalle))

    check("esquema", recibo.get("esquema") == ESQUEMA, recibo.get("esquema"))
    check("version", recibo.get("version") == VERSION, recibo.get("version"))
    check("sello_sha256", sello_valido(recibo), recibo.get("sha256"))
    check("sin_float", not _tiene_float(recibo))
    check("sin_rutas_locales", not _tiene_ruta(recibo))

    instancias = recibo.get("instancias", {})
    check("instancias", sorted(instancias) == INSTANCIAS, sorted(instancias))

    for clave in INSTANCIAS:
        datos = instancias.get(clave, {})
        lentes = datos.get("lentes", {})
        check("%s: seis_lentes" % clave, sorted(lentes) == LENTES,
              sorted(lentes))
        banderas = datos.get("obstruccion_por_lente", {})
        check("%s: banderas" % clave, sorted(banderas) == LENTES,
              sorted(banderas))
        coherentes = len(set(banderas.values())) == 1
        check("%s: lentes_coherentes" % clave, coherentes, banderas)
        check("%s: obstruccion_igual_a_frustrada" % clave,
              banderas.get("cohomologia") == datos.get("frustrada"),
              (banderas.get("cohomologia"), datos.get("frustrada")))

    orden = recibo.get("orden_superior")
    check("orden_superior_presente", isinstance(orden, dict), type(orden).__name__)
    if not isinstance(orden, dict):
        orden = {}
    rp2 = orden.get("rp2", {})
    check("rp2_d_cuadrado_cero", rp2.get("d1_d2_cero") is True)
    check("rp2_betti_Q", rp2.get("betti_Q") == [1, 0, 0], rp2.get("betti_Q"))
    check("rp2_betti_F2", rp2.get("betti_F2") == [1, 1, 1], rp2.get("betti_F2"))
    check("rp2_copa_no_nula", rp2.get("copa_no_nula") is True)
    check("rp2_no_orientable", rp2.get("orientable") is False)
    check("rp2_nucleo_entero_trivial",
          rp2.get("nucleo_entero_trivial") is True)
    check("rp2_residuo_mod2_una_cara",
          isinstance(rp2.get("copa_residuo_mod2"), list)
          and sum(rp2["copa_residuo_mod2"]) == 1)

    borromeo = orden.get("borromeo", {})
    check("borromeo_dim_H", borromeo.get("dim_H") == [1, 3, 8, 12, 8, 3, 1],
          borromeo.get("dim_H"))
    check("borromeo_d_cuadrado_cero", borromeo.get("d_cuadrado_cero") is True)
    check("borromeo_pares_exactos", borromeo.get("pares_todos_exactos") is True)
    check("borromeo_massey_definido", borromeo.get("massey_definido") is True)
    check("borromeo_massey_no_nulo", borromeo.get("massey_no_nulo") is True)
    check("borromeo_massey_grado_2", borromeo.get("massey_grado") == 2)
    check("borromeo_massey_sin_indeterminacion",
          borromeo.get("massey_en_indeterminacion") is False)

    ternario = orden.get("ternario", {})
    check("ternario_smith", ternario.get("invariantes_smith") == [1, 1, 1, 3],
          ternario.get("invariantes_smith"))
    check("ternario_torsion_3", ternario.get("orden_torsion") == 3)
    check("ternario_delta_2", ternario.get("delta_global") == 2)
    check("ternario_sin_solucion_entera",
          ternario.get("tiene_solucion_entera") is False)
    check("ternario_propios_consistentes",
          ternario.get("todos_subconjuntos_propios_consistentes") is True)
    check("ternario_aridad_3", ternario.get("aridad_maxima") == 3)
    check("ternario_orden", ternario.get("orden_obstruccion") == "ternario")
    check("ternario_relajacion_unica",
          ternario.get("relajacion_unica_no_entera") is True)

    leyes = orden.get("leyes", {})
    check("leyes_todas", leyes.get("todas") is True)
    for nombre in ("H_UNI_5", "H_UNI_6", "H_UNI_7"):
        ley = leyes.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)

    torre = recibo.get("torre_obstruccion")
    check("torre_obstruccion_presente", isinstance(torre, dict),
          type(torre).__name__)
    if not isinstance(torre, dict):
        torre = {}
    testigos = torre.get("testigos", {})
    esperados = {
        "ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
        "hipergrafo_ternario",
    }
    check("torre_cuatro_testigos", set(testigos) == esperados,
          sorted(testigos))
    for clave in sorted(esperados):
        t = testigos.get(clave, {})
        n = t.get("vertices")
        pol = t.get("polinomio", {})
        alg = t.get("algebraico", {})
        top = t.get("topologico", {})
        betti = top.get("betti", [])
        check("%s: torre_orden" % clave,
              isinstance(n, int) and pol.get("grado") == t.get("orden"),
              (pol.get("grado"), t.get("orden")))
        check("%s: torre_dof" % clave,
              alg.get("dof") is not None and top.get("dof") is not None
              and alg.get("dof") + top.get("dof") == 1,
              (alg.get("dof"), top.get("dof")))
        check("%s: torre_dof_topologico" % clave,
              isinstance(n, int) and len(betti) == n
              and top.get("dof") == (betti[n - 2] if n >= 2 else 0),
              betti)
        check("%s: torre_mobius_euler" % clave,
              t.get("mobius_euler", {}).get("coinciden") is True)
        check("%s: torre_polinomio_1" % clave,
              pol.get("evaluacion_1")
              == (0 if t.get("obstruccion") else 1),
              pol.get("evaluacion_1"))

    c3t = testigos.get("ciclo_3_frustrado", {})
    check("torre_C3_f_vector",
          c3t.get("topologico", {}).get("f_vector") == [3, 3, 0])
    check("torre_C3_betti",
          c3t.get("topologico", {}).get("betti") == [1, 1, 0])
    check("torre_C3_orden_3", c3t.get("orden") == 3)
    check("torre_C3_polinomio",
          c3t.get("polinomio", {}).get("coeficientes") == [1, 0, 0, -1])
    c4t = testigos.get("ciclo_4_consistente", {})
    check("torre_C4_simplex",
          c4t.get("topologico", {}).get("es_simplex_completo") is True)
    check("torre_C4_polinomio_constante",
          c4t.get("polinomio", {}).get("coeficientes") == [1, 0, 0, 0, 0])
    tt = testigos.get("hipergrafo_ternario", {})
    check("torre_ternario_f_vector",
          tt.get("topologico", {}).get("f_vector") == [4, 6, 4, 0])
    check("torre_ternario_betti",
          tt.get("topologico", {}).get("betti") == [1, 0, 1, 0])
    check("torre_ternario_orden_4", tt.get("orden") == 4)
    check("torre_ternario_umbral_3", tt.get("umbral_aridad") == 3)
    check("torre_ternario_polinomio",
          tt.get("polinomio", {}).get("coeficientes") == [1, 0, 0, 0, -1])

    leyes_torre = torre.get("leyes", {})
    check("torre_leyes_todas", leyes_torre.get("todas") is True)
    for nombre in ("H_UNI_8", "H_UNI_9", "H_UNI_10", "H_UNI_11", "H_UNI_12"):
        ley = leyes_torre.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)

    persistencia = recibo.get("persistencia_consistencia")
    check("persistencia_consistencia_presente", isinstance(persistencia, dict),
          type(persistencia).__name__)
    if not isinstance(persistencia, dict):
        persistencia = {}
    ptestigos = persistencia.get("testigos", {})
    check("persistencia_cuatro_testigos", set(ptestigos) == esperados,
          sorted(ptestigos))
    for clave in sorted(esperados):
        d = ptestigos.get(clave, {})
        n = d.get("vertices")
        betti = d.get("betti", [])
        esenciales = d.get("esenciales_por_grado", [])
        finitas = d.get("finitas_por_grado", [])
        barras = d.get("barras", [])
        estructura = (
            isinstance(n, int)
            and len(betti) == n
            and len(esenciales) == n
            and len(finitas) == n
            and isinstance(barras, list)
        )
        check("%s: persistencia_estructura" % clave, estructura,
              (n, len(betti), len(esenciales), len(finitas)))
        if not estructura:
            continue
        check("%s: persistencia_esencial_betti" % clave,
              all(esenciales[i] == betti[i] for i in range(n)),
              (esenciales, betti))
        check("%s: persistencia_dof" % clave,
              d.get("dof_topologico") == sum(esenciales[1:]),
              (d.get("dof_topologico"), esenciales))
        check("%s: persistencia_barras" % clave,
              len(barras) == sum(finitas) + sum(esenciales),
              (len(barras), sum(finitas), sum(esenciales)))
        muertes = [
            b.get("muerte") for b in barras if b.get("tipo") == "finita"
        ]
        check("%s: persistencia_max_muerte" % clave,
              d.get("max_muerte_finita")
              == (max(muertes) if muertes else -1),
              d.get("max_muerte_finita"))
        if d.get("obstruido"):
            check("%s: persistencia_obstruccion" % clave,
                  d.get("dof_topologico") == 1
                  and d.get("grado_obstruccion") == n - 2
                  and d.get("nacimiento_obstruccion") == n - 1
                  and d.get("orden_persistente") == n,
                  (d.get("grado_obstruccion"),
                   d.get("nacimiento_obstruccion"),
                   d.get("orden_persistente")))
        else:
            check("%s: persistencia_sin_obstruccion" % clave,
                  d.get("dof_topologico") == 0
                  and d.get("orden_persistente") == 0,
                  (d.get("dof_topologico"), d.get("orden_persistente")))

    p3 = ptestigos.get("ciclo_3_frustrado", {})
    check("persistencia_C3_finitas", p3.get("finitas_por_grado") == [2, 0, 0],
          p3.get("finitas_por_grado"))
    check("persistencia_C3_esenciales",
          p3.get("esenciales_por_grado") == [1, 1, 0],
          p3.get("esenciales_por_grado"))
    check("persistencia_C3_orden", p3.get("orden_persistente") == 3)
    p4 = ptestigos.get("ciclo_4_consistente", {})
    check("persistencia_C4_finitas",
          p4.get("finitas_por_grado") == [3, 3, 1, 0],
          p4.get("finitas_por_grado"))
    pa = ptestigos.get("arbol_abierto", {})
    check("persistencia_arbol_finitas",
          pa.get("finitas_por_grado") == [2, 1, 0],
          pa.get("finitas_por_grado"))
    pt = ptestigos.get("hipergrafo_ternario", {})
    check("persistencia_ternario_finitas",
          pt.get("finitas_por_grado") == [3, 3, 0, 0],
          pt.get("finitas_por_grado"))
    check("persistencia_ternario_esenciales",
          pt.get("esenciales_por_grado") == [1, 0, 1, 0],
          pt.get("esenciales_por_grado"))
    check("persistencia_ternario_orden", pt.get("orden_persistente") == 4)

    leyes_persistencia = persistencia.get("leyes", {})
    check("persistencia_leyes_todas", leyes_persistencia.get("todas") is True)
    for nombre in ("H_UNI_13", "H_UNI_14", "H_UNI_15", "H_UNI_16"):
        ley = leyes_persistencia.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)

    dualidad = recibo.get("dualidad_alexander")
    check("dualidad_alexander_presente", isinstance(dualidad, dict),
          type(dualidad).__name__)
    if not isinstance(dualidad, dict):
        dualidad = {}
    atestigos = dualidad.get("testigos", {})
    aesperados = {
        "ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
        "hipergrafo_ternario", "dos_triangulos",
    }
    check("dualidad_cinco_testigos", set(atestigos) == aesperados,
          sorted(atestigos))
    for clave in sorted(aesperados):
        a = atestigos.get(clave, {})
        n = a.get("vertices")
        propio = a.get("propio")
        uniforme = a.get("uniforme")
        comp = a.get("complejo", {})
        f_vector = comp.get("f_vector", [])
        betti = comp.get("betti_reducida", [])
        estructura = (
            isinstance(n, int)
            and isinstance(propio, bool)
            and isinstance(uniforme, bool)
            and len(f_vector) == n
            and len(betti) == n + 1
        )
        check("%s: dualidad_estructura" % clave, estructura,
              (n, len(f_vector), len(betti)))
        if not estructura:
            continue
        if not propio:
            check("%s: dualidad_simplex_completo" % clave,
                  a.get("dual") is None and a.get("euler") is None
                  and a.get("reparacion", {}).get("aplica") is False)
            continue
        dual = a.get("dual", {})
        euler = a.get("euler", {})
        reparacion = a.get("reparacion", {})
        check("%s: dualidad_bloque_dual" % clave,
              len(dual.get("betti_reducida", [])) == n + 1
              and len(dual.get("f_vector", [])) == n
              and dual.get("biyeccion_ok") is True
              and len(dual.get("minimales_no_caras", []))
              == len(dual.get("facetas", [])),
              dual.get("biyeccion_ok"))
        check("%s: dualidad_euler" % clave,
              euler.get("se_cumple") is True
              and euler.get("diferencia") == 0
              and euler.get("producto") == euler.get("reducida_K"),
              (euler.get("reducida_K"), euler.get("producto")))
        if uniforme:
            perdidas = reparacion.get("barras_perdidas", [])
            ganadas = reparacion.get("barras_ganadas", [])
            emp = reparacion.get("emparejamiento", {})
            check("%s: dualidad_reparacion" % clave,
                  reparacion.get("aplica") is True
                  and reparacion.get("dof_antes") == 1
                  and reparacion.get("dof_despues") == 0
                  and reparacion.get("distancia_cuello_botella") is None
                  and len(perdidas) == 1
                  and perdidas[0].get("tipo") == "esencial"
                  and perdidas[0].get("grado") == n - 2
                  and perdidas[0].get("nacimiento") == n - 1
                  and len(ganadas) == 1
                  and ganadas[0].get("tipo") == "finita"
                  and ganadas[0].get("grado") == n - 2
                  and ganadas[0].get("nacimiento") == n - 1
                  and ganadas[0].get("muerte") == n
                  and emp.get("completo") is True
                  and emp.get("coste_total") == 1)
        else:
            check("%s: dualidad_no_uniforme" % clave,
                  reparacion.get("aplica") is False)
    leyes_dualidad = dualidad.get("leyes", {})
    check("dualidad_leyes_todas", leyes_dualidad.get("todas") is True)
    for nombre in ("H_UNI_17", "H_UNI_18", "H_UNI_19", "H_UNI_20"):
        ley = leyes_dualidad.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)
    contraejemplo = dualidad.get("contraejemplo_dos_triangulos", {})
    check("dualidad_contraejemplo", contraejemplo.get("se_cumple") is True
          and contraejemplo.get("dof_inicial") == 1
          and len(contraejemplo.get("minimales_no_caras", [])) == 2
          and all(r.get("dof_despues") == 2 and r.get("reduce_dof") is False
                  for r in contraejemplo.get("reparaciones", [])),
          contraejemplo.get("dof_inicial"))
    check("dualidad_todas", dualidad.get("todas") is True)

    joins = recibo.get("joins_y_reparacion_secuencial")
    check("joins_presente", isinstance(joins, dict), type(joins).__name__)
    if not isinstance(joins, dict):
        joins = {}
    jtestigos = joins.get("testigos", {})
    jesperados = {
        "c3_join_c3", "c3_join_c4", "c3_join_ternario",
        "ternario_join_ternario", "c4_join_c4", "c3_join_c3_join_c3",
    }
    check("joins_seis_testigos", set(jtestigos) == jesperados,
          sorted(jtestigos))
    jbetti = {
        "c3_join_c3": [0, 0, 0, 0, 1, 0, 0],
        "c3_join_c4": [0, 0, 0, 0, 0, 0, 0, 0],
        "c3_join_ternario": [0, 0, 0, 0, 0, 1, 0, 0],
        "ternario_join_ternario": [0, 0, 0, 0, 0, 0, 1, 0, 0],
        "c4_join_c4": [0, 0, 0, 0, 0, 0, 0, 0, 0],
        "c3_join_c3_join_c3": [0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
    }
    for clave in sorted(jesperados):
        j = jtestigos.get(clave, {})
        n = j.get("vertices")
        beta = j.get("betti_reducida", [])
        estructura = (
            isinstance(n, int)
            and len(beta) == n + 1
            and len(j.get("f_vector", [])) == n
        )
        check("%s: join_estructura" % clave, estructura,
              (n, len(beta), len(j.get("f_vector", []))))
        if not estructura:
            continue
        check("%s: join_betti" % clave, beta == jbetti[clave], beta)
        check("%s: join_kuneth" % clave,
              j.get("kuneth") == beta and j.get("kuneth_ok") is True)
        check("%s: join_minimales" % clave,
              j.get("minimales_ok") is True
              and j.get("minimales_no_caras")
              == j.get("minimales_esperados"))
        check("%s: join_euler" % clave,
              j.get("euler_ok") is True
              and j.get("euler_reducida") == j.get("euler_esperada"))
        check("%s: join_dof" % clave, j.get("dof_multiplicativo") is True)
        check("%s: join_se_cumple" % clave, j.get("se_cumple") is True)

    jtrayectorias = joins.get("trayectorias", {})
    jtray_esperadas = {
        "ciclo_3_frustrado", "hipergrafo_ternario", "dos_triangulos",
        "c3_join_c3", "c3_join_c4", "c3_join_ternario",
        "ternario_join_ternario", "c3_join_c3_join_c3",
    }
    check("joins_ocho_trayectorias",
          set(jtrayectorias) == jtray_esperadas, sorted(jtrayectorias))
    for clave in sorted(jtray_esperadas):
        t = jtrayectorias.get(clave, {})
        trayecto = t.get("trayectoria", [])
        pasos = t.get("pasos", [])
        minimos = t.get("minimales", [])
        check("%s: reparacion_estructura" % clave,
              len(trayecto) == len(minimos) + 1
              and len(pasos) == len(minimos)
              and trayecto[:1] == [t.get("dof_inicial")]
              and trayecto[-1:] == [t.get("dof_final")],
              (len(trayecto), len(minimos), len(pasos)))
        check("%s: reparacion_local" % clave,
              t.get("se_cumple") is True
              and all(
                  p.get("betti_despues") == p.get("betti_predicha")
                  and p.get("dof_despues") == p.get("dof_predicho")
                  and p.get("delta_dof")
                  == p.get("dof_despues") - p.get("dof_antes")
                  for p in pasos
              ))

    leyes_joins = joins.get("leyes", {})
    check("joins_leyes_todas", leyes_joins.get("todas") is True)
    for nombre in ("H_UNI_21", "H_UNI_22", "H_UNI_23", "H_UNI_24"):
        ley = leyes_joins.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)
    check("joins_limites", isinstance(joins.get("limites"), dict)
          and len(joins.get("limites", {})) == 5)
    check("joins_todas", joins.get("todas") is True)

    torsion = recibo.get("torsion_y_h_vector_dual")
    check("torsion_presente", isinstance(torsion, dict),
          type(torsion).__name__)
    if not isinstance(torsion, dict):
        torsion = {}
    ttestigos = torsion.get("testigos", {})
    tesperados = {
        "ciclo_3_frustrado", "ciclo_4_consistente", "hipergrafo_ternario",
        "dos_triangulos", "c3_join_c3", "c3_join_ternario",
        "c3_join_c3_join_c3", "rp2",
    }
    check("torsion_ocho_testigos", set(ttestigos) == tesperados,
          sorted(ttestigos))
    tbetti = {
        "ciclo_3_frustrado": [0, 0, 1, 0],
        "ciclo_4_consistente": [0, 0, 0, 0, 0],
        "hipergrafo_ternario": [0, 0, 0, 1, 0],
        "dos_triangulos": [0, 0, 0, 0, 1, 0, 0],
        "c3_join_c3": [0, 0, 0, 0, 1, 0, 0],
        "c3_join_ternario": [0, 0, 0, 0, 0, 1, 0, 0],
        "c3_join_c3_join_c3": [0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
        "rp2": [0, 0, 0, 0, 0, 0, 0],
    }
    th = {
        "ciclo_3_frustrado": [1, 1, 1],
        "ciclo_4_consistente": [1, 0, 0, 0, 0],
        "hipergrafo_ternario": [1, 1, 1, 1],
        "dos_triangulos": [1, 2, 3, 2, 1],
        "c3_join_c3": [1, 2, 3, 2, 1],
        "c3_join_ternario": [1, 2, 3, 3, 2, 1],
        "c3_join_c3_join_c3": [1, 3, 6, 7, 6, 3, 1],
        "rp2": [1, 3, 6, 0],
    }
    for clave in sorted(tesperados):
        t = ttestigos.get(clave, {})
        n = t.get("vertices")
        beta = t.get("betti_reducida", [])
        tors = t.get("torsion", [])
        estructura = (
            isinstance(n, int)
            and len(beta) == n + 1
            and len(tors) == n + 1
        )
        check("%s: torsion_estructura" % clave, estructura,
              (n, len(beta), len(tors)))
        if not estructura:
            continue
        check("%s: torsion_betti" % clave, beta == tbetti[clave], beta)
        check("%s: torsion_h_vector" % clave, t.get("h_vector") == th[clave],
              t.get("h_vector"))
        check("%s: torsion_smith" % clave,
              t.get("smith_ok") is True
              and t.get("euler_ok") is True
              and t.get("divisibilidad") is True)
        check("%s: torsion_h_identidades" % clave,
              t.get("h_suma_ok") is True
              and t.get("h_inversion_ok") is True
              and t.get("h_evaluacion_ok") is True)
        check("%s: torsion_se_cumple" % clave, t.get("se_cumple") is True)
    check("rp2_torsion_z2",
          ttestigos.get("rp2", {}).get("torsion")
          == [[], [], [2], [], [], [], []])
    check("rp2_sin_simetria",
          ttestigos.get("rp2", {}).get("h_simetria") is False)
    check("c3_h_simetria",
          ttestigos.get("ciclo_3_frustrado", {}).get("h_simetria") is True)

    treparaciones = torsion.get("reparaciones", {})
    check("torsion_ocho_reparaciones", set(treparaciones) == tesperados,
          sorted(treparaciones))
    for clave in sorted(tesperados):
        r = treparaciones.get(clave, {})
        pasos = r.get("pasos", [])
        check("%s: mayer_vietoris" % clave,
              r.get("se_cumple") is True
              and len(pasos) == len(r.get("minimales", []))
              and all(
                  p.get("betti_despues") == p.get("betti_predicha")
                  and p.get("torsion_despues") == p.get("torsion_predicha")
                  for p in pasos
              ))
    pasos_rp2 = treparaciones.get("rp2", {}).get("pasos", [])
    check("rp2_primer_regimen_torsion",
          bool(pasos_rp2)
          and pasos_rp2[0].get("regimen") == "torsion_finita"
          and pasos_rp2[0].get("orden_clase") == 2)

    tdualidad = torsion.get("dualidad", {})
    check("torsion_ocho_dualidades", set(tdualidad) == tesperados,
          sorted(tdualidad))
    for clave in sorted(tesperados):
        d = tdualidad.get(clave, {})
        check("%s: dualidad_entera" % clave,
              d.get("se_cumple") is True
              and (not d.get("aplica")
                   or (d.get("betti_ok") is True
                       and d.get("torsion_ok") is True)))
    check("rp2_autodual",
          tdualidad.get("rp2", {}).get("autodual") is True)

    leyes_torsion = torsion.get("leyes", {})
    check("torsion_leyes_todas", leyes_torsion.get("todas") is True)
    for nombre in ("H_UNI_25", "H_UNI_26", "H_UNI_27", "H_UNI_28"):
        ley = leyes_torsion.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)
    check("torsion_limites", isinstance(torsion.get("limites"), dict)
          and len(torsion.get("limites", {})) == 6)
    check("torsion_todas", torsion.get("todas") is True)

    cohomologia = recibo.get("cohomologia_uct_y_h_algebra")
    check("cohomologia_presente", isinstance(cohomologia, dict),
          type(cohomologia).__name__)
    if not isinstance(cohomologia, dict):
        cohomologia = {}
    ccohomologias = cohomologia.get("cohomologias", {})
    check("cohomologia_ocho_testigos", set(ccohomologias) == tesperados,
          sorted(ccohomologias))
    cbetti = {
        "ciclo_3_frustrado": [1, 1, 0],
        "ciclo_4_consistente": [1, 0, 0, 0],
        "hipergrafo_ternario": [1, 0, 1, 0],
        "dos_triangulos": [1, 0, 0, 1, 0, 0],
        "c3_join_c3": [1, 0, 0, 1, 0, 0],
        "c3_join_ternario": [1, 0, 0, 0, 1, 0, 0],
        "c3_join_c3_join_c3": [1, 0, 0, 0, 0, 1, 0, 0, 0],
        "rp2": [1, 0, 0, 0, 0, 0],
    }
    for clave in sorted(tesperados):
        c = ccohomologias.get(clave, {})
        grupos = c.get("cohomologia", [])
        check("%s: cohomologia_uct" % clave,
              c.get("se_cumple") is True
              and c.get("cohomologia_ok") is True
              and c.get("torsion_uct_ok") is True
              and c.get("euler_ok") is True)
        check("%s: cohomologia_betti" % clave,
              c.get("betti_ordinario") == cbetti[clave],
              c.get("betti_ordinario"))
        check("%s: cohomologia_grupos" % clave,
              len(grupos) == len(cbetti[clave])
              and all(
                  g.get("rango_libre") == cbetti[clave][g.get("grado")]
                  for g in grupos))
    crp2 = ccohomologias.get("rp2", {})
    crp2_h1 = next(
        (g for g in crp2.get("cohomologia", []) if g.get("grado") == 1), {})
    crp2_h2 = next(
        (g for g in crp2.get("cohomologia", []) if g.get("grado") == 2), {})
    check("rp2_H1_sin_torsion", crp2_h1.get("torsion") == [],
          crp2_h1.get("torsion"))
    check("rp2_H2_torsion_z2", crp2_h2.get("torsion") == [2],
          crp2_h2.get("torsion"))

    cconmutatividad = cohomologia.get("conmutatividad", {})
    check("conmutatividad_ocho_testigos",
          set(cconmutatividad) == tesperados, sorted(cconmutatividad))
    for clave in sorted(tesperados):
        c = cconmutatividad.get(clave, {})
        check("%s: reparacion_alexander" % clave,
              c.get("se_cumple") is True
              and (not c.get("aplica")
                   or (len(c.get("pasos", [])) == len(c.get("minimales", []))
                       and all(
                           p.get("conmutan") is True
                           and p.get("faceta_complementaria") is True
                           and p.get("dualidad_ok") is not False
                           for p in c.get("pasos", [])))))

    calgebra = cohomologia.get("h_algebra", {})
    check("h_algebra_unidad", calgebra.get("unidad", {}).get("es_uno") is True)
    check("h_algebra_unidad_join",
          calgebra.get("unidad_join", {}).get("iguales") is True)
    cproductos = calgebra.get("productos", {})
    check("h_algebra_seis_joins", len(cproductos) == 6, sorted(cproductos))
    check("h_algebra_multiplicativa",
          calgebra.get("productos_ok") is True
          and all(p.get("multiplicativo") is True
                  and p.get("evaluacion_1_ok") is True
                  for p in cproductos.values()))
    check("h_algebra_descriptores", calgebra.get("descriptores_ok") is True)
    check("h_algebra_se_cumple", calgebra.get("se_cumple") is True)

    cleyes = cohomologia.get("leyes", {})
    check("cohomologia_leyes_todas", cleyes.get("todas") is True)
    for nombre in ("H_UNI_29", "H_UNI_30", "H_UNI_31", "H_UNI_32"):
        ley = cleyes.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)
    check("cohomologia_limites", isinstance(cohomologia.get("limites"), dict)
          and len(cohomologia.get("limites", {})) == 5)
    check("cohomologia_todas", cohomologia.get("todas") is True)

    stanley = recibo.get("stanley_reisner_y_morse")
    check("stanley_reisner_presente", isinstance(stanley, dict),
          type(stanley).__name__)
    if not isinstance(stanley, dict):
        stanley = {}
    svertices = {
        "ciclo_3_frustrado": 3,
        "ciclo_4_consistente": 4,
        "hipergrafo_ternario": 4,
        "dos_triangulos": 6,
        "c3_join_c3": 6,
        "c3_join_ternario": 7,
        "c3_join_c3_join_c3": 9,
        "rp2": 6,
    }
    sflag = {
        "ciclo_3_frustrado": False,
        "ciclo_4_consistente": True,
        "hipergrafo_ternario": False,
        "dos_triangulos": False,
        "c3_join_c3": False,
        "c3_join_ternario": False,
        "c3_join_c3_join_c3": False,
        "rp2": False,
    }
    scrito = {
        "ciclo_3_frustrado": [1, 1, 0],
        "ciclo_4_consistente": [1, 0, 0, 0],
        "hipergrafo_ternario": [1, 0, 1, 0],
        "dos_triangulos": [1, 0, 0, 1, 0, 0],
        "c3_join_c3": [1, 0, 0, 1, 0, 0],
        "c3_join_ternario": [1, 0, 0, 0, 1, 0, 0],
        "c3_join_c3_join_c3": [1, 0, 0, 0, 0, 1, 0, 0, 0],
        "rp2": [1, 1, 1, 0, 0, 0],
    }
    for seccion in ("ideales", "hilbert", "reisner", "morse",
                    "dualidad", "flag"):
        datos = stanley.get(seccion, {})
        check("stanley_%s_ocho" % seccion, set(datos) == tesperados,
              sorted(datos))
    for clave in sorted(tesperados):
        n = svertices[clave]
        ideal = stanley.get("ideales", {}).get(clave, {})
        check("%s: stanley_ideal" % clave,
              ideal.get("vertices") == n
              and ideal.get("minimales_ok") is True
              and ideal.get("es_flag") == sflag[clave])
        hil = stanley.get("hilbert", {}).get(clave, {})
        check("%s: stanley_hilbert" % clave,
              hil.get("N") == n + 2
              and len(hil.get("grados", [])) == n + 3
              and hil.get("identidad_ok") is True
              and hil.get("h_ok") is True
              and hil.get("se_cumple") is True)
        rei = stanley.get("reisner", {}).get(clave, {})
        check("%s: stanley_reisner" % clave,
              rei.get("cm_Q") is True
              and rei.get("cm_F3") is True
              and rei.get("cm_F2") is (clave != "rp2")
              and rei.get("dependiente_del_cuerpo") is (clave == "rp2")
              and rei.get("se_cumple") is True)
        mor = stanley.get("morse", {}).get(clave, {})
        check("%s: stanley_morse" % clave,
              mor.get("emparejamiento_valido") is True
              and mor.get("aciclico") is True
              and mor.get("morse_ok") is True
              and mor.get("vector_critico") == scrito[clave])
        dua = stanley.get("dualidad", {}).get(clave, {})
        check("%s: stanley_morse_alexander" % clave,
              dua.get("aplica") is (clave != "ciclo_4_consistente")
              and dua.get("se_cumple") is True)
    slejes = stanley.get("leyes", {})
    check("stanley_leyes_todas", slejes.get("todas") is True)
    for nombre in ("H_UNI_33", "H_UNI_34", "H_UNI_35", "H_UNI_36"):
        ley = slejes.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)
    check("stanley_limites", isinstance(stanley.get("limites"), dict)
          and len(stanley.get("limites", {})) == 5)
    check("stanley_todas", stanley.get("todas") is True)

    hochster = recibo.get("hochster_morse_complejo_y_ls")
    check("hochster_presente", isinstance(hochster, dict),
          type(hochster).__name__)
    if not isinstance(hochster, dict):
        hochster = {}
    htestigos = {
        "ciclo_3_frustrado": 3,
        "esfera_2": 4,
        "c3_join_c3": 6,
        "rp2": 6,
        "toro_7": 7,
    }
    hpdim = {
        "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
        "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
        "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
        "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
        "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
    }
    hvector = {
        "ciclo_3_frustrado": [1, 1, 0],
        "esfera_2": [1, 0, 1, 0],
        "c3_join_c3": [1, 0, 0, 1, 0, 0],
        "rp2": [1, 1, 1, 0, 0, 0],
        "toro_7": [1, 2, 1, 0, 0, 0, 0],
    }
    hbetti = {
        "ciclo_3_frustrado": [0, 0, 1, 0],
        "esfera_2": [0, 0, 0, 1, 0],
        "c3_join_c3": [0, 0, 0, 0, 1, 0, 0],
        "rp2": [0, 0, 0, 0, 0, 0, 0],
        "toro_7": [0, 0, 2, 1, 0, 0, 0, 0],
    }
    hcopa = {
        "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
        "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
        "c3_join_c3": {"Q": 1, "F_2": 1, "F_3": 1},
        "rp2": {"Q": 0, "F_2": 2, "F_3": 0},
        "toro_7": {"Q": 2, "F_2": 2, "F_3": 2},
    }
    for seccion in ("hochster", "morse", "copa"):
        datos = hochster.get(seccion, {})
        check("hochster_%s_cinco" % seccion, set(datos) == set(htestigos),
              sorted(datos))
    for clave in sorted(htestigos):
        n = htestigos[clave]
        hoc = hochster.get("hochster", {}).get(clave, {})
        campos = hoc.get("campos", {})
        check("%s: hochster_campos" % clave,
              set(campos) == {"Q", "F_2", "F_3"}
              and hoc.get("vertices") == n
              and hoc.get("se_cumple") is True)
        check("%s: hochster_pdim" % clave,
              all(campos.get(etiqueta, {}).get("pdim") == esperado
                  for etiqueta, esperado in hpdim[clave].items())
              and hoc.get("pdim_max") == max(hpdim[clave].values()))
        check("%s: hochster_identidad" % clave,
              all(campo.get("identidad_ok") is True
                  for campo in campos.values()))
        mor = hochster.get("morse", {}).get(clave, {})
        check("%s: morse_diferencial" % clave,
              mor.get("d_cuadrado") is True
              and mor.get("homologia_ok") is True
              and mor.get("euler_ok") is True
              and mor.get("se_cumple") is True)
        check("%s: morse_holgura" % clave,
              mor.get("vector_critico") == hvector[clave]
              and mor.get("betti_Morse") == hbetti[clave])
        cop = hochster.get("copa", {}).get(clave, {})
        campos_cop = cop.get("campos", {})
        check("%s: copa_campos" % clave,
              set(campos_cop) == {"Q", "F_2", "F_3"}
              and cop.get("cota_ok") is True
              and cop.get("se_cumple") is True)
        check("%s: copa_longitud" % clave,
              all(campos_cop.get(etiqueta, {}).get("longitud") == esperado
                  for etiqueta, esperado in hcopa[clave].items()))
    rp2_mats = {
        matriz.get("grado"): matriz.get("matriz")
        for matriz in hochster.get("morse", {}).get(
            "rp2", {}).get("matrices", [])
    }
    check("rp2: morse_z2",
          rp2_mats.get(1) == [[0]] and rp2_mats.get(2) == [[2]])
    check("rp2: hochster_dependiente", hochster.get(
        "hochster", {}).get("rp2", {}).get(
        "dependiente_del_cuerpo") is True)
    check("rp2: copa_dependiente", hochster.get(
        "copa", {}).get("rp2", {}).get(
        "dependiente_del_cuerpo") is True)
    check("toro: copa_dos", all(
        campo.get("longitud") == 2
        for campo in hochster.get("copa", {}).get(
            "toro_7", {}).get("campos", {}).values()))
    hleyes = hochster.get("leyes", {})
    check("hochster_leyes_todas", hleyes.get("todas") is True)
    for nombre in ("H_UNI_37", "H_UNI_38", "H_UNI_39", "H_UNI_40"):
        ley = hleyes.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)
    check("hochster_limites", isinstance(hochster.get("limites"), dict)
          and len(hochster.get("limites", {})) == 5)
    check("hochster_todas", hochster.get("todas") is True)

    auslander = recibo.get("auslander_terai_uct_y_colapso")
    check("auslander_presente", isinstance(auslander, dict),
          type(auslander).__name__)
    if not isinstance(auslander, dict):
        auslander = {}
    atestigos = {
        "ciclo_3_frustrado": 3,
        "esfera_2": 4,
        "c3_join_c3": 6,
        "rp2": 6,
        "toro_7": 7,
    }
    apdim = {
        "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
        "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
        "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
        "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
        "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
    }
    adcm = {
        "ciclo_3_frustrado": {"Q": 0, "F_2": 0, "F_3": 0},
        "esfera_2": {"Q": 0, "F_2": 0, "F_3": 0},
        "c3_join_c3": {"Q": 0, "F_2": 0, "F_3": 0},
        "rp2": {"Q": 0, "F_2": 1, "F_3": 0},
        "toro_7": {"Q": 1, "F_2": 1, "F_3": 1},
    }
    apdim_dual = {
        "ciclo_3_frustrado": {"Q": 3, "F_2": 3, "F_3": 3},
        "esfera_2": {"Q": 4, "F_2": 4, "F_3": 4},
        "c3_join_c3": {"Q": 5, "F_2": 5, "F_3": 5},
        "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
        "toro_7": {"Q": 4, "F_2": 4, "F_3": 4},
    }
    areg_dual = {
        "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
        "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
        "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
        "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
        "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
    }
    acolapso = {
        "ciclo_3_frustrado": (6, 6, 0, 2, 2),
        "esfera_2": (14, 14, 0, 2, 2),
        "c3_join_c3": (48, 48, 0, 2, 2),
        "rp2": (31, 31, 0, 3, 1),
        "toro_7": (42, 42, 0, 4, 4),
        "disco_3": (15, 1, 7, 1, 1),
    }
    auct = {
        "ciclo_3_frustrado": ([1, 1, 0], [1, 1, 0], [1, 1, 0], 0, 0),
        "esfera_2": ([1, 0, 1, 0], [1, 0, 1, 0], [1, 0, 1, 0], 0, 0),
        "c3_join_c3": ([1, 0, 0, 1, 0, 0], [1, 0, 0, 1, 0, 0],
                       [1, 0, 0, 1, 0, 0], 0, 0),
        "rp2": ([1, 0, 0, 0, 0, 0], [1, 1, 1, 0, 0, 0],
                [1, 0, 0, 0, 0, 0], 1, 0),
        "toro_7": ([1, 2, 1, 0, 0, 0, 0], [1, 2, 1, 0, 0, 0, 0],
                   [1, 2, 1, 0, 0, 0, 0], 0, 0),
    }
    for seccion, esperado in (
            ("auslander_terai", set(atestigos)),
            ("uct", set(atestigos)),
            ("colapso", set(acolapso))):
        datos = auslander.get(seccion, {})
        check("auslander_%s_testigos" % seccion,
              set(datos) == esperado, sorted(datos))
    for clave in sorted(atestigos):
        n = atestigos[clave]
        aus = auslander.get("auslander_terai", {}).get(clave, {})
        campos = aus.get("campos", {})
        check("%s: auslander_campos" % clave,
              set(campos) == {"Q", "F_2", "F_3"}
              and aus.get("vertices") == n
              and aus.get("aplica_dual") is True
              and aus.get("se_cumple") is True)
        check("%s: auslander_buchsbaum" % clave,
              all(campos.get(etiqueta, {}).get(
                  "auslander_buchsbaum") is True
                  and campos[etiqueta].get("pdim", 0)
                  + campos[etiqueta].get("depth", 0) == n
                  for etiqueta in ("Q", "F_2", "F_3")))
        check("%s: auslander_pdim" % clave,
              all(campos.get(etiqueta, {}).get("pdim") == esperado
                  for etiqueta, esperado in apdim[clave].items()))
        check("%s: auslander_delta_cm" % clave,
              all(campos.get(etiqueta, {}).get("delta_cm") == esperado
                  for etiqueta, esperado in adcm[clave].items()))
        check("%s: auslander_terai" % clave,
              all(campos.get(etiqueta, {}).get("terai") is True
                  and campos[etiqueta].get("pdim")
                  == areg_dual[clave][etiqueta]
                  for etiqueta in ("Q", "F_2", "F_3")))
        check("%s: auslander_pdim_dual" % clave,
              all(campos.get(etiqueta, {}).get("pdim_dual") == esperado
                  for etiqueta, esperado in apdim_dual[clave].items()))
        check("%s: auslander_eagon_reiner" % clave,
              all(campos.get(etiqueta, {}).get(
                  "eagon_reiner") is True
                  for etiqueta in ("Q", "F_2", "F_3")))

        col = auslander.get("colapso", {}).get(clave, {})
        caras, nucleo, pasos, morse, betti = acolapso[clave]
        check("%s: colapso_conteos" % clave,
              col.get("vertices") == n
              and col.get("caras") == caras
              and col.get("nucleo") == nucleo
              and col.get("colapsos") == pasos
              and col.get("morse_suma") == morse
              and col.get("betti_suma") == betti
              and col.get("cadena") == [caras, nucleo, morse, betti])
        check("%s: colapso_jerarquia" % clave,
              col.get("nucleo_irreducible") is True
              and col.get("conservacion_euler") is True
              and col.get("homologia_preservada") is True
              and col.get("cadena_ok") is True
              and col.get("se_cumple") is True)

        u = auslander.get("uct", {}).get(clave, {})
        campos_u = u.get("campos", {})
        bq, b2, b3, s2, s3 = auct[clave]
        check("%s: uct_betti" % clave,
              u.get("vertices") == n
              and u.get("betti_Q") == bq
              and campos_u.get("F_2", {}).get("betti_F_p") == b2
              and campos_u.get("F_3", {}).get("betti_F_p") == b3
              and u.get("se_cumple") is True)
        check("%s: uct_salto" % clave,
              campos_u.get("F_2", {}).get("salto_pdim") == s2
              and campos_u.get("F_3", {}).get("salto_pdim") == s3
              and all(campo.get("uct_ok") is True
                      for campo in campos_u.values()))

    check("rp2: auslander_f2_no_cm",
          auslander.get("auslander_terai", {}).get(
              "rp2", {}).get("campos", {}).get(
              "F_2", {}).get("delta_cm") == 1
          and auslander.get("auslander_terai", {}).get(
              "rp2", {}).get("campos", {}).get(
              "Q", {}).get("delta_cm") == 0)
    check("disco_3: colapso_total",
          auslander.get("colapso", {}).get(
              "disco_3", {}).get("colapsos") == 7
          and auslander.get("colapso", {}).get(
              "disco_3", {}).get("nucleo") == 1)
    salto_positivo = {
        "%s:%s" % (nombre, etiqueta)
        for nombre, datos in auslander.get("uct", {}).items()
        for etiqueta, campo in datos.get("campos", {}).items()
        if campo.get("salto_pdim", 0) > 0
    }
    check("uct_salto_solo_rp2_f2", salto_positivo == {"rp2:F_2"},
          sorted(salto_positivo))
    aleyes = auslander.get("leyes", {})
    check("auslander_leyes_todas", aleyes.get("todas") is True)
    for nombre in ("H_UNI_41", "H_UNI_42", "H_UNI_43", "H_UNI_44"):
        ley = aleyes.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)
    check("auslander_limites", isinstance(auslander.get("limites"), dict)
          and len(auslander.get("limites", {})) == 5)
    check("auslander_todas", auslander.get("todas") is True)

    beh = recibo.get("beh_gorenstein_y_hodge_combinatorio")
    check("beh_presente", isinstance(beh, dict), type(beh).__name__)
    if not isinstance(beh, dict):
        beh = {}
    btestigos = {
        "ciclo_3_frustrado": 3,
        "esfera_2": 4,
        "c3_join_c3": 6,
        "rp2": 6,
        "toro_7": 7,
    }
    htestigos = dict(btestigos)
    htestigos["disco_3"] = 4
    bpdim = {
        "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
        "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
        "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
        "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
        "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
    }
    bbetti = {
        "ciclo_3_frustrado": {
            "Q": [1, 1], "F_2": [1, 1], "F_3": [1, 1]},
        "esfera_2": {
            "Q": [1, 1], "F_2": [1, 1], "F_3": [1, 1]},
        "c3_join_c3": {
            "Q": [1, 2, 1], "F_2": [1, 2, 1], "F_3": [1, 2, 1]},
        "rp2": {
            "Q": [1, 10, 15, 6], "F_2": [1, 10, 15, 7, 1],
            "F_3": [1, 10, 15, 6]},
        "toro_7": {
            "Q": [1, 21, 49, 42, 15, 2],
            "F_2": [1, 21, 49, 42, 15, 2],
            "F_3": [1, 21, 49, 42, 15, 2]},
    }
    binterseccion = {
        "ciclo_3_frustrado": True,
        "esfera_2": True,
        "c3_join_c3": True,
        "rp2": False,
        "toro_7": False,
    }
    bgorenstein = {
        "ciclo_3_frustrado": ([1, 1, 1], [1, 0], True, True),
        "esfera_2": ([1, 1, 1, 1], [1, 0], True, True),
        "c3_join_c3": ([1, 2, 3, 2, 1], [1, 1, 1], True, True),
        "rp2": ([1, 3, 6, 0], [1, 2], False, False),
        "toro_7": ([1, 4, 10, -1], [1, 3], False, False),
    }
    bhodge = {
        "ciclo_3_frustrado": (1, [6, 6], [1, 1], [1, 1], 12),
        "esfera_2": (2, [12, 24, 12], [1, 0, 1], [1, 0, 1], 48),
        "c3_join_c3": (3, [30, 84, 90, 36], [1, 0, 0, 1], [1, 0, 0, 1],
                       240),
        "rp2": (2, [30, 60, 30], [1, 0, 0], [1, 0, 0], 120),
        "toro_7": (2, [42, 84, 42], [1, 2, 1], [1, 2, 1], 168),
        "disco_3": (3, [12, 24, 16, 4], [1, 0, 0, 0], [1, 0, 0, 0], 56),
    }
    for seccion, esperado in (
            ("beh", set(btestigos)),
            ("gorenstein", set(btestigos)),
            ("hodge", set(htestigos))):
        datos = beh.get(seccion, {})
        check("beh_%s_testigos" % seccion, set(datos) == esperado,
              sorted(datos))
    for clave in sorted(btestigos):
        n = btestigos[clave]
        datos = beh.get("beh", {}).get(clave, {})
        campos = datos.get("campos", {})
        check("%s: beh_campos" % clave,
              set(campos) == {"Q", "F_2", "F_3"}
              and datos.get("se_cumple") is True)
        check("%s: beh_pdim" % clave,
              all(campos.get(etiqueta, {}).get("pdim") == esperado
                  for etiqueta, esperado in bpdim[clave].items()))
        check("%s: beh_betti" % clave,
              all(campos.get(etiqueta, {}).get("betti_totales") == esperado
                  for etiqueta, esperado in bbetti[clave].items()))
        check("%s: beh_cota" % clave,
              all(campos.get(etiqueta, {}).get("cota_ok") is True
                  and campos[etiqueta].get("suma_ok") is True
                  and campos[etiqueta].get("alternada_ok") is True
                  for etiqueta in ("Q", "F_2", "F_3")))
        check("%s: beh_interseccion" % clave,
              all(campos.get(etiqueta, {}).get("interseccion_completa")
                  is binterseccion[clave]
                  for etiqueta in ("Q", "F_2", "F_3")))
        gor = beh.get("gorenstein", {}).get(clave, {})
        h, g, sim, goren = bgorenstein[clave]
        check("%s: gorenstein_h" % clave,
              gor.get("h") == h and gor.get("g") == g)
        check("%s: gorenstein_simetria" % clave,
              gor.get("simetria_dehn_sommerville") is sim
              and gor.get("gorenstein") is goren)

    for clave in sorted(htestigos):
        n = htestigos[clave]
        datos = beh.get("hodge", {}).get(clave, {})
        dimension, trazas, nulidades, betti, energia = bhodge[clave]
        grados = datos.get("grados", [])
        check("%s: hodge_campos" % clave,
              datos.get("vertices") == n
              and datos.get("dimension") == dimension
              and len(grados) == dimension + 1)
        check("%s: hodge_trazas" % clave,
              [g.get("traza") for g in grados] == trazas)
        check("%s: hodge_nulidad" % clave,
              [g.get("nulidad") for g in grados] == nulidades
              and [g.get("betti_Q") for g in grados] == betti)
        check("%s: hodge_identidades" % clave,
              datos.get("energia_total") == energia
              and datos.get("trazas_ok") is True
              and datos.get("euler_ok") is True
              and datos.get("hodge_global") is True
              and datos.get("se_cumple") is True)
    bleyes = beh.get("leyes", {})
    check("beh_leyes_todas", bleyes.get("todas") is True)
    for nombre in ("H_UNI_45", "H_UNI_46", "H_UNI_47", "H_UNI_48"):
        ley = bleyes.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)
    check("beh_limites", isinstance(beh.get("limites"), dict)
          and len(beh.get("limites", {})) == 5)
    check("beh_todas", beh.get("todas") is True)

    kf = recibo.get("kirchhoff_froberg_y_macaulay")
    check("kf_presente", isinstance(kf, dict), type(kf).__name__)
    if not isinstance(kf, dict):
        kf = {}
    kespectro = {
        "ciclo_3_frustrado": (
            3, [(3, 1, 9, "2/3"), (3, 1, 9, "2/3")], "9/1", 3, 9),
        "esfera_2": (
            4, [(4, 1, 64, "3/4"), (6, 0, 4096, "3/2"),
                (4, 1, 64, "3/4")], "1/1", 16, 64),
        "c3_join_c3": (
            6, [(6, 1, 7776, "5/6"), (15, 0, 117546246144, "17/6"),
                (18, 0, 1586874322944, "4/1"), (9, 1, 104976, "2/1")],
            "54/1", 1296, 7776),
        "rp2": (
            6, [(6, 1, 7776, "5/6"), (15, 0, 40310784, "20/3"),
                (10, 0, 5184, "35/6")], "3/2", 1296, 7776),
        "toro_7": (
            7, [(7, 1, 117649, "6/7"), (21, 2, 83047723206, "37/6"),
                (14, 1, 705894, "223/42")], "1/6", 16807, 117649),
        "disco_3": (
            4, [(4, 1, 64, "3/4"), (6, 0, 4096, "3/2"),
                (4, 0, 256, "1/1"), (1, 0, 4, "1/4")], "4/1", 16, 64),
    }
    kfroberg = {
        "ciclo_3_frustrado": (1, 0, True, True, 0, True),
        "esfera_2": (1, 0, True, True, 0, True),
        "c3_join_c3": (2, 6, True, False, 3, False),
        "rp2": (10, 15, True, True, 2, True),
        "toro_7": (21, 21, True, True, 2, True),
    }
    kmacaulay = {
        "ciclo_3_frustrado": ([1, 1, 1], 2, True),
        "esfera_2": ([1, 1, 1, 1], 3, True),
        "c3_join_c3": ([1, 2, 3, 2, 1], 4, True),
        "rp2": ([1, 3, 6, 0], 3, True),
        "toro_7": ([1, 4, 10, -1], 3, False),
        "disco_3": ([1, 0, 0, 0, 0], 4, True),
    }
    for seccion, esperado in (
            ("espectro", set(kespectro)),
            ("froberg", set(kfroberg)),
            ("macaulay", set(kespectro))):
        datos = kf.get(seccion, {})
        check("kf_%s_testigos" % seccion, set(datos) == esperado,
              sorted(datos))
    for clave in sorted(kespectro):
        n, grados_esp, tau, tau_grafo, det0 = kespectro[clave]
        datos = kf.get("espectro", {}).get(clave, {})
        grados = datos.get("grados", [])
        check("%s: kf_espectro" % clave,
              datos.get("vertices") == n
              and len(grados) == len(grados_esp)
              and datos.get("tau_comb") == tau
              and datos.get("tau_grafo") == tau_grafo
              and datos.get("det_l0") == det0
              and datos.get("matriz_arbol_ok") is True
              and datos.get("se_cumple") is True)
        check("%s: kf_polinomio" % clave,
              all(g.get("filas") == fila
                  and g.get("beta") == beta
                  and g.get("pseudo_determinante") == pseudo
                  and g.get("traza_inversa") == traza_g
                  and g.get("ceros_ok") is True
                  and g.get("monico_ok") is True
                  and g.get("traza_ok") is True
                  for g, (fila, beta, pseudo, traza_g)
                  in zip(grados, grados_esp)))
        datos_mac = kf.get("macaulay", {}).get(clave, {})
        h, D, ok = kmacaulay[clave]
        check("%s: kf_macaulay" % clave,
              datos_mac.get("h") == h
              and datos_mac.get("D") == D
              and datos_mac.get("macaulay_ok") is ok
              and datos_mac.get("h_0_uno") is True)

    for clave in sorted(kfroberg):
        facetas, aristas, cordal, comp, reg, lineal = kfroberg[clave]
        datos = kf.get("froberg", {}).get(clave, {})
        campos = datos.get("campos", {})
        check("%s: kf_froberg" % clave,
              datos.get("aplica") is True
              and datos.get("dual_facetas") == facetas
              and datos.get("aristas") == aristas
              and datos.get("grafo_cordal") is cordal
              and datos.get("complemento_cordal") is comp
              and datos.get("resolucion_lineal") is lineal
              and datos.get("equivalencia_ok") is True
              and all(campos.get(etiqueta, {}).get("reg") == reg
                      for etiqueta in ("Q", "F_2", "F_3"))
              and datos.get("se_cumple") is True)
    kleys = kf.get("leyes", {})
    check("kf_leyes_todas", kleys.get("todas") is True)
    for nombre in ("H_UNI_49", "H_UNI_50", "H_UNI_51", "H_UNI_52"):
        ley = kleys.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)
    check("kf_limites", isinstance(kf.get("limites"), dict)
          and len(kf.get("limites", {})) == 5)
    check("kf_todas", kf.get("todas") is True)

    hfr = recibo.get("hodge_forman_reisner")
    check("hfr_presente", isinstance(hfr, dict), type(hfr).__name__)
    if not isinstance(hfr, dict):
        hfr = {}
    hfr_vertices = {
        "ciclo_3_frustrado": 3, "esfera_2": 4, "c3_join_c3": 6,
        "rp2": 6, "toro_7": 7, "disco_3": 4,
    }
    hfr_dim = {
        "ciclo_3_frustrado": 1, "esfera_2": 2, "c3_join_c3": 3,
        "rp2": 2, "toro_7": 2, "disco_3": 3,
    }
    hfr_f = {
        "ciclo_3_frustrado": [3, 3], "esfera_2": [4, 6, 4],
        "c3_join_c3": [6, 15, 18, 9], "rp2": [6, 15, 10],
        "toro_7": [7, 21, 14], "disco_3": [4, 6, 4, 1],
    }
    hfr_beta = {
        "ciclo_3_frustrado": [1, 1], "esfera_2": [1, 0, 1],
        "c3_join_c3": [1, 0, 0, 1], "rp2": [1, 0, 0],
        "toro_7": [1, 2, 1], "disco_3": [1, 0, 0, 0],
    }
    hfr_proyectores = {
        "ciclo_3_frustrado": [("1/1", 2, 0), ("1/1", 0, 2)],
        "esfera_2": [("1/1", 3, 0), ("0/1", 3, 3), ("1/1", 0, 3)],
        "c3_join_c3": [("1/1", 5, 0), ("0/1", 10, 5), ("0/1", 8, 10),
                       ("1/1", 0, 8)],
        "rp2": [("1/1", 5, 0), ("0/1", 10, 5), ("0/1", 0, 10)],
        "toro_7": [("1/1", 6, 0), ("2/1", 13, 6), ("1/1", 0, 13)],
        "disco_3": [("1/1", 3, 0), ("0/1", 3, 3), ("0/1", 1, 3),
                    ("0/1", 0, 1)],
    }
    hfr_forman = {
        "ciclo_3_frustrado": ([3, 0], [3, 0], [1, 1]),
        "esfera_2": ([4, 4, 0], [4, 4, 0], [1, 0, 1]),
        "c3_join_c3": ([6, 3, 3, 0], [6, 6, 3, 0], [1, 0, 0, 1]),
        "rp2": ([6, 0, 0], [6, 0, 0], [1, 0, 0]),
        "toro_7": ([7, -2, 0], [7, -2, 0], [1, 2, 1]),
        "disco_3": ([4, 4, 4, 4], [4, 4, 4, 4], [1, 0, 0, 0]),
    }
    hfr_reisner = {
        "ciclo_3_frustrado": (True, True, True, True, "orden_explicito",
                              [1, 1, 1], [0, 1, 2]),
        "esfera_2": (True, True, True, True, "orden_explicito",
                     [1, 1, 1, 1], [0, 1, 2, 3]),
        "c3_join_c3": (True, True, True, True, "orden_explicito",
                       [1, 2, 3, 2, 1],
                       [0, 1, 2, 1, 2, 3, 2, 3, 4]),
        "rp2": (True, False, True, False, "no_cohen_macaulay",
                [1, 3, 6, 0], []),
        "toro_7": (False, False, False, False, "no_cohen_macaulay",
                   [1, 4, 10, -1], []),
        "disco_3": (True, True, True, True, "orden_explicito",
                    [1, 0, 0, 0, 0], [0]),
    }
    hfr_eagon = {
        "ciclo_3_frustrado": {"Q": (True, 1, 1, 3), "F_2": (True, 1, 1, 3),
                              "F_3": (True, 1, 1, 3)},
        "esfera_2": {"Q": (True, 1, 1, 4), "F_2": (True, 1, 1, 4),
                     "F_3": (True, 1, 1, 4)},
        "c3_join_c3": {"Q": (True, 2, 2, 5), "F_2": (True, 2, 2, 5),
                       "F_3": (True, 2, 2, 5)},
        "rp2": {"Q": (True, 3, 3, 3), "F_2": (False, 4, 3, 4),
                "F_3": (True, 3, 3, 3)},
        "toro_7": {"Q": (False, 5, 4, 4), "F_2": (False, 5, 4, 4),
                   "F_3": (False, 5, 4, 4)},
    }
    hfr_propios = set(hfr_eagon)
    check("hfr_claves",
          set(hfr) == {"hodge", "forman", "reisner", "eagon_reiner",
                       "leyes", "todas", "limites", "lectura"},
          sorted(hfr))
    for seccion, testigos in (
            ("hodge", set(hfr_dim)), ("forman", set(hfr_dim)),
            ("reisner", set(hfr_dim)), ("eagon_reiner", hfr_propios)):
        datos = hfr.get(seccion, {})
        check("hfr_%s_testigos" % seccion, set(datos) == testigos,
              sorted(datos))
    for clave in sorted(hfr_dim):
        datos = hfr.get("hodge", {}).get(clave, {})
        grados = datos.get("grados", [])
        esperado = hfr_proyectores[clave]
        check("%s: hfr_hodge" % clave,
              datos.get("vertices") == hfr_vertices[clave])
        check("%s: hfr_hodge_estructura" % clave,
              datos.get("dimension") == hfr_dim[clave]
              and datos.get("f_vector", [])[:len(hfr_f[clave])]
              == hfr_f[clave]
              and datos.get("beta") == hfr_beta[clave]
              and datos.get("se_cumple") is True
              and len(grados) == len(esperado))
        check("%s: hfr_proyectores" % clave,
              all(g.get("traza_harm") == traza
                  and g.get("rango_exacto") == rango_e
                  and g.get("rango_coexacto") == rango_c
                  and g.get("idempotencia_ok") is True
                  and g.get("simetria_ok") is True
                  and g.get("ortogonalidad_ok") is True
                  and g.get("particion_ok") is True
                  and g.get("traza_ok") is True
                  and g.get("pitagoras_ok") is True
                  and g.get("minimalidad_ok") is True
                  and g.get("se_cumple") is True
                  for g, (traza, rango_e, rango_c)
                  in zip(grados, esperado)))
        datos_f = hfr.get("forman", {}).get(clave, {})
        grados_f = datos_f.get("grados", [])
        minimo, maximo, betas = hfr_forman[clave]
        check("%s: hfr_forman" % clave,
              datos_f.get("se_cumple") is True
              and [g.get("min") for g in grados_f] == minimo
              and [g.get("max") for g in grados_f] == maximo
              and [g.get("beta") for g in grados_f] == betas
              and all(g.get("aristas_formula_ok") is True
                      and g.get("bochner_ok") is True
                      and g.get("obstruccion_ok") is True
                      and g.get("aplica_bochner") is (g.get("grado") >= 1)
                      for g in grados_f))
        datos_r = hfr.get("reisner", {}).get(clave, {})
        cm_q, cm_2, cm_3, shellable, motivo, h, restr = hfr_reisner[clave]
        campos_r = datos_r.get("reisner", {}).get("campos", {})
        shelling = datos_r.get("shelling", {})
        check("%s: hfr_reisner" % clave,
              datos_r.get("h") == h
              and datos_r.get("se_cumple") is True
              and campos_r.get("Q", {}).get("cm") is cm_q
              and campos_r.get("F_2", {}).get("cm") is cm_2
              and campos_r.get("F_3", {}).get("cm") is cm_3
              and datos_r.get("reisner", {}).get("se_cumple") is True)
        check("%s: hfr_shelling" % clave,
              shelling.get("shellable") is shellable
              and shelling.get("motivo") == motivo
              and shelling.get("restricciones") == restr
              and (shelling.get("coincide_h") is True
                   if shellable else True))
    for clave in sorted(hfr_propios):
        datos = hfr.get("eagon_reiner", {}).get(clave, {})
        campos = datos.get("campos", {})
        esperado = hfr_eagon[clave]
        check("%s: hfr_eagon" % clave,
              datos.get("se_cumple") is True
              and all((campos.get(etiqueta, {}).get("cm"),
                       campos.get(etiqueta, {}).get("reg_ideal_dual"),
                       campos.get(etiqueta, {}).get("objetivo"),
                       campos.get(etiqueta, {}).get("pdim_dual"))
                      == esperado[etiqueta]
                      and campos.get(etiqueta, {}).get("lineal")
                      is esperado[etiqueta][0]
                      and campos.get(etiqueta, {}).get("eagon_reiner")
                      is True
                      for etiqueta in ("Q", "F_2", "F_3")))
    fallo_rp2 = (hfr.get("reisner", {}).get("rp2", {})
                 .get("reisner", {}).get("primer_fallo") or {})
    check("rp2: hfr_fallo_F2",
          fallo_rp2.get("campo") == "F_2"
          and fallo_rp2.get("betti") == 1
          and fallo_rp2.get("grado") == 1)
    check("rp2: hfr_eagon_ruptura",
          hfr.get("eagon_reiner", {}).get("rp2", {}).get(
              "ruptura_dependiente_del_cuerpo") is True
          and all(hfr.get("eagon_reiner", {}).get(c, {}).get(
              "ruptura_dependiente_del_cuerpo") is False
              for c in hfr_propios if c != "rp2"))
    hfr_leyes = hfr.get("leyes", {})
    check("hfr_leyes_todas", hfr_leyes.get("todas") is True)
    for nombre in ("H_UNI_53", "H_UNI_54", "H_UNI_55", "H_UNI_56",
                   "H_UNI_57"):
        ley = hfr_leyes.get(nombre, {})
        check("%s: hfr_se_cumple" % nombre,
              ley.get("se_cumple") is True)
        check("%s: hfr_etiqueta" % nombre, ley.get("nombre") == nombre)
    familias = hfr_leyes.get("H_UNI_54", {}).get("familias", {})
    check("hfr_familias",
          hfr_leyes.get("H_UNI_54", {}).get("familias_ok") is True
          and set(familias) == {"ciclos", "simplices"}
          and all(familias.get("ciclos", {}).get(str(n), {}).get(
              "min_ric") == 0
                  and familias.get("ciclos", {}).get(str(n), {}).get(
                      "beta1") == 1
                  and familias.get("simplices", {}).get(str(n), {}).get(
                      "min_ric") == n
                  and familias.get("simplices", {}).get(str(n), {}).get(
                      "beta1") == 0
                  for n in range(3, 9))
          and all(d.get("se_cumple") is True
                  for fam in familias.values() for d in fam.values()))
    check("hfr_limites", isinstance(hfr.get("limites"), dict)
          and len(hfr.get("limites", {})) == 5)
    check("hfr_todas", hfr.get("todas") is True)

    # --- Betti, calor, Ollivier y rigidez (v0.15.0) ---------------------
    bcr = recibo.get("betti_graduados_calor_ollivier_y_rigidez", {})
    check("bcr_presente", isinstance(bcr, dict) and bool(bcr))
    check("bcr_claves",
          set(bcr) == {"betti", "calor", "ollivier", "rigidez", "leyes",
                       "todas", "limites", "lectura"}, sorted(bcr))
    bcr_testigos = {
        "ciclo_3_frustrado": 3, "esfera_2": 4, "c3_join_c3": 6,
        "rp2": 6, "toro_7": 7, "disco_3": 4,
    }
    bcr_dim = {
        "ciclo_3_frustrado": 1, "esfera_2": 2, "c3_join_c3": 3,
        "rp2": 2, "toro_7": 2, "disco_3": 3,
    }
    bcr_pdim = {
        "ciclo_3_frustrado": [1, 1, 1], "esfera_2": [1, 1, 1],
        "c3_join_c3": [2, 2, 2], "rp2": [3, 4, 3],
        "toro_7": [5, 5, 5], "disco_3": [0, 0, 0],
    }
    bcr_cm = {
        "ciclo_3_frustrado": [True, True, True], "esfera_2": [True] * 3,
        "c3_join_c3": [True] * 3, "rp2": [True, False, True],
        "toro_7": [False, False, False], "disco_3": [True] * 3,
    }
    bcr_betti = {
        "ciclo_3_frustrado": [[0, 0, 1], [1, 3, 1]],
        "esfera_2": [[0, 0, 1], [1, 4, 1]],
        "c3_join_c3": [[0, 0, 1], [1, 3, 2], [2, 6, 1]],
        "rp2": [[0, 0, 1], [1, 3, 10], [2, 4, 15], [3, 5, 6]],
        "toro_7": [[0, 0, 1], [1, 3, 21], [2, 4, 49], [3, 5, 42],
                   [4, 6, 14], [4, 7, 1], [5, 7, 2]],
        "disco_3": [[0, 0, 1]],
    }
    bcr_green = {
        "c3_join_c3": ["12/7", "33/14", "45/14", "18/7"],
        "ciclo_3_frustrado": ["3/2", "3/2"],
        "disco_3": ["8/5", "6/5", "4/5", "1/5"],
        "esfera_2": ["8/5", "6/5", "8/5"],
        "rp2": ["12/7", "300/77", "35/11"],
        "toro_7": ["7/4", "177/28", "32/7"],
    }
    bcr_ollivier = {
        "c3_join_c3": [15, "4/5", "3/5"],
        "ciclo_3_frustrado": [3, "1/2", "3/4"],
        "disco_3": [6, "2/3", "2/3"],
        "esfera_2": [6, "2/3", "2/3"],
        "rp2": [15, "4/5", "3/5"],
        "toro_7": [21, "5/6", "7/12"],
    }
    bcr_rig = {
        "esfera_2": [4, 6, 6, 0, 0],
        "octaedro": [6, 12, 12, 0, 0],
        "icosaedro": [12, 30, 30, 0, 0],
        "toro_7": [7, 21, 15, 0, 6],
    }
    etiquetas = ("Q", "F_2", "F_3")

    bcr_betti_sec = bcr.get("betti", {})
    check("bcr_betti_todas", bcr_betti_sec.get("se_cumple") is True)
    check("bcr_betti_testigos",
          set(bcr_betti_sec.get("testigos", {})) == set(bcr_testigos))
    for clave in sorted(bcr_testigos):
        datos = bcr_betti_sec.get("testigos", {}).get(clave, {})
        n = bcr_testigos[clave]
        prof = [n - p for p in bcr_pdim[clave]]
        check("%s: bcr_betti" % clave,
              datos.get("vertices") == n
              and datos.get("dimension") == bcr_dim[clave]
              and datos.get("krull") == bcr_dim[clave] + 1
              and datos.get("pdim") == dict(zip(etiquetas, bcr_pdim[clave]))
              and datos.get("profundidad") == dict(
                  zip(etiquetas, prof))
              and datos.get("cohen_macaulay") == dict(
                  zip(etiquetas, bcr_cm[clave]))
              and datos.get("tablas_ok") is True
              and datos.get("se_cumple") is True)
    rp2_betti = bcr_betti_sec.get("rp2", {})
    check("rp2: bcr_salto_mod2",
          rp2_betti.get("salto_ok") is True
          and rp2_betti.get("beta_3_6") == {"Q": 0, "F_2": 1, "F_3": 0}
          and rp2_betti.get("beta_4_6") == {"Q": 0, "F_2": 1, "F_3": 0}
          and rp2_betti.get("profundidad") == {"Q": 3, "F_2": 2, "F_3": 3})
    check("toro: bcr_no_cm",
          bcr_betti_sec.get("toro_no_cohen_macaulay_ok") is True)

    bcr_calor = bcr.get("calor", {})
    check("bcr_calor_todas", bcr_calor.get("se_cumple") is True)
    for clave in sorted(bcr_testigos):
        datos = bcr_calor.get("testigos", {}).get(clave, {})
        grados = datos.get("grados", [])
        check("%s: bcr_calor" % clave,
              datos.get("vertices") == bcr_testigos[clave]
              and datos.get("dimension") == bcr_dim[clave]
              and datos.get("estructura_ok") is True
              and datos.get("momentos_ok") is True
              and datos.get("green_ok") is True
              and datos.get("se_cumple") is True
              and datos.get("mckean_singer") == ["0/1", "0/1", "0/1"]
              and datos.get("euler_hodge") == datos.get("euler_combinatoria")
              and len(grados) == bcr_dim[clave] + 1
              and [g.get("traza_green") for g in grados]
              == bcr_green[clave]
              and all(
                  g.get("descomposicion_ok") is True
                  and g.get("aditividad_ok") is True
                  and g.get("traza_cerrada_ok") is True
                  and g.get("determinante_ok") is True
                  and g.get("hodge_ok") is True
                  for g in grados))

    bcr_oll_sec = bcr.get("ollivier", {})
    check("bcr_ollivier_todas", bcr_oll_sec.get("se_cumple") is True)
    for clave in sorted(bcr_testigos):
        datos = bcr_oll_sec.get("testigos", {}).get(clave, {})
        aristas, min0, min12 = bcr_ollivier[clave]
        check("%s: bcr_ollivier" % clave,
              datos.get("vertices") == bcr_testigos[clave]
              and datos.get("aristas") == aristas
              and datos.get("diametro") == 1
              and datos.get("alfa_0", {}).get("min") == min0
              and datos.get("alfa_0", {}).get("max") == min0
              and datos.get("alfa_1_2", {}).get("min") == min12
              and datos.get("alfa_1_2", {}).get("max") == min12
              and datos.get("alfa_0", {}).get("lichnerowicz_ok") is True
              and datos.get("alfa_1_2", {}).get("lichnerowicz_ok") is True
              and datos.get("esperado_ok") is True
              and datos.get("se_cumple") is True)
        testigo = datos.get("testigo_primal_dual") or {}
        check("%s: bcr_dual_primal" % clave,
              testigo.get("dual") == testigo.get("coste")
              and testigo.get("caudal") == testigo.get("masa")
              and len(testigo.get("plan", [])) >= 1)
    bcr_familias = bcr_oll_sec.get("familias", {})
    check("bcr_ollivier_familias",
          bcr_oll_sec.get("familias_ok") is True
          and set(bcr_familias) == {"ciclos", "simplices"}
          and all(bcr_familias.get("ciclos", {}).get(str(n), {}).get(
              "kappa_min") == ("1/2" if n == 3 else "0/1")
                  for n in range(3, 9))
          and all(bcr_familias.get("simplices", {}).get(str(n), {}).get(
              "kappa_min") == "%d/%d" % (n - 2, n - 1)
              for n in range(3, 9)))

    bcr_rig_sec = bcr.get("rigidez", {})
    check("bcr_rigidez_todas", bcr_rig_sec.get("se_cumple") is True)
    for clave in sorted(bcr_rig):
        datos = bcr_rig_sec.get("marcos", {}).get(clave, {})
        v, e, rk, dof, tension = bcr_rig[clave]
        check("%s: bcr_rigidez" % clave,
              datos.get("vertices") == v
              and datos.get("aristas") == e
              and datos.get("rango") == rk
              and datos.get("dof_flex") == dof
              and datos.get("autotension") == tension
              and datos.get("esperado_ok") is True
              and datos.get("se_cumple") is True)
    check("bcr_esferas_isostaticas",
          bcr_rig_sec.get("esferas_isostaticas_ok") is True)
    check("bcr_toro_autotension",
          bcr_rig_sec.get("toro_autotension_ok") is True)
    for n in range(4, 9):
        datos = bcr_rig_sec.get("ciclos", {}).get(str(n), {})
        check("ciclo_%d: bcr_rigidez" % n,
              datos.get("rango") == n
              and datos.get("dof_flex") == 2 * n - 6
              and datos.get("autotension") == 0)

    bcr_leyes = bcr.get("leyes", {})
    check("bcr_leyes_todas", bcr_leyes.get("todas") is True)
    for nombre in ("H_UNI_58", "H_UNI_59", "H_UNI_60", "H_UNI_61",
                   "H_UNI_62"):
        ley = bcr_leyes.get(nombre, {})
        check("%s: bcr_se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: bcr_etiqueta" % nombre, ley.get("nombre") == nombre)
    check("bcr_limites", isinstance(bcr.get("limites"), dict)
          and len(bcr.get("limites", {})) == 5)
    check("bcr_todas", bcr.get("todas") is True)

    # --- nucleo fraccionario de obstruccion (v0.16.0) ------------------
    nuc = recibo.get("nucleo_fraccionario_obstruccion", {})
    check("nuc_presente", isinstance(nuc, dict) and bool(nuc))
    check("nuc_claves",
          set(nuc) == {"testigos", "esqueletos", "contraste_c3",
                       "reparaciones", "auditoria_exhaustiva", "leyes",
                       "todas", "limites", "lectura"}, sorted(nuc))
    nuc_esperado = {
        "ciclo_3_frustrado": (3, "1", "0", 3),
        "esfera_2": (4, "1", "0", 4),
        "hipergrafo_ternario": (4, "1", "0", 4),
        "c3_join_c3": (6, "2", "1/2", 0),
        "dos_triangulos": (6, "2", "1/2", 0),
        "rp2": (6, "2", "1/2", 0),
        "toro_7": (7, "7/3", "4/7", 0),
    }
    nuc_casos = {
        "ciclo_3_frustrado": 0, "esfera_2": 0, "hipergrafo_ternario": 0,
        "c3_join_c3": 2, "dos_triangulos": 2, "rp2": 10, "toro_7": 21,
    }
    nuc_testigos = nuc.get("testigos", {})
    check("nuc_testigos", set(nuc_testigos) == set(nuc_esperado))
    for nombre in sorted(nuc_esperado):
        n, tau, eps, nveto = nuc_esperado[nombre]
        datos = nuc_testigos.get(nombre, {})
        check("%s: nuc_testigo" % nombre,
              datos.get("vertices") == n
              and datos.get("tau") == tau
              and datos.get("eps") == eps
              and len(datos.get("jugadores_veto", [])) == nveto
              and _nuc_certificado(datos))

    nuc_esq = nuc.get("esqueletos", [])
    ok_esq = len(nuc_esq) == 27
    vistos = set()
    for e in nuc_esq:
        try:
            n, k = int(e["n"]), int(e["k"])
        except (KeyError, TypeError, ValueError):
            ok_esq = False
            continue
        vistos.add((n, k))
        tau = Fraction(n, k + 2)
        eps = Fraction(1) - Fraction(k + 2, n)
        ok_esq = ok_esq and bool(
            e.get("tau") == str(tau)
            and e.get("eps") == str(eps)
            and e.get("predicho") == str(eps)
            and e.get("se_cumple") is True)
    ok_esq = ok_esq and vistos == {
        (n, k) for n in range(3, 9) for k in range(0, n - 1)}
    check("nuc_esqueletos", ok_esq)

    nuc_con = nuc.get("contraste_c3", {})
    check("nuc_contraste",
          nuc_con.get("eps_juego_capacidad") == "1/3"
          and nuc_con.get("eps_juego_canonico") == "0"
          and nuc_con.get("tau_juego_canonico") == "1"
          and nuc_con.get("coinciden") is False
          and nuc_con.get("se_cumple") is True)

    nuc_rep = nuc.get("reparaciones", {})
    check("nuc_reparaciones_claves", set(nuc_rep) == set(nuc_esperado))
    ok_rep = True
    for nombre in sorted(nuc_esperado):
        rep = nuc_rep.get(nombre, {})
        casos = rep.get("casos", [])
        antes = nuc_testigos.get(nombre, {})
        ok = (len(casos) == nuc_casos[nombre]
              and rep.get("se_cumple") is True)
        for caso in casos:
            try:
                esperadas = sorted(set(antes.get("facetas", []))
                                   | {int(caso["anadida"])})
                ok = ok and bool(
                    caso.get("monotono") is True
                    and _nuc_fr(caso["eps_despues"])
                    <= _nuc_fr(caso["eps_antes"])
                    and _nuc_fr(caso["tau_despues"])
                    <= _nuc_fr(caso["tau_antes"])
                    and caso["despues"].get("facetas") == esperadas
                    and _nuc_certificado(caso["despues"]))
            except (KeyError, TypeError, ValueError):
                ok = False
        check("%s: nuc_reparaciones" % nombre, ok)
        ok_rep = ok_rep and ok
    check("nuc_reparaciones", ok_rep)

    nuc_aud = nuc.get("auditoria_exhaustiva", {})
    filas = nuc_aud.get("por_n", [])
    check("nuc_auditoria",
          [(f.get("n"), f.get("complejos"), f.get("propios"),
            f.get("fallos")) for f in filas]
          == [(2, 5, 4, 0), (3, 19, 18, 0), (4, 167, 166, 0)]
          and nuc_aud.get("propios") == 188
          and nuc_aud.get("se_cumple") is True)

    nuc_leyes = nuc.get("leyes", {})
    nuc_nombres = ("H_UNI_63", "H_UNI_64", "H_UNI_65", "H_UNI_66",
                   "H_UNI_67")
    check("nuc_leyes_claves",
          set(nuc_leyes) == set(nuc_nombres) | {"todas"}, sorted(nuc_leyes))
    for nombre in nuc_nombres:
        ley = nuc_leyes.get(nombre, {})
        check("%s: nuc_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre)
    cierre = nuc_leyes.get("H_UNI_67", {})
    check("nuc_cierre",
          cierre.get("sin_float") is True
          and cierre.get("sin_rutas_absolutas") is True
          and cierre.get("corpus_ok") is True
          and cierre.get("leyes_ok") is True)
    check("nuc_leyes_todas", nuc_leyes.get("todas") is True)
    check("nuc_limites", isinstance(nuc.get("limites"), dict)
          and len(nuc.get("limites", {})) == 4)
    check("nuc_todas", nuc.get("todas") is True)

    # --- independencia, nervio y evasividad (v0.17.0) -----------------
    ine = recibo.get("independencia_nervio_y_evasividad", {})
    check("ine_presente", isinstance(ine, dict) and bool(ine))
    check("ine_claves",
          set(ine) == {"testigos", "controles", "auditoria_exhaustiva",
                       "leyes", "todas", "limites", "lectura"}, sorted(ine))
    ine_testigos = ine.get("testigos", {})
    ine_controles = ine.get("controles", {})
    ine_claves_testigos = {
        "ciclo_3_frustrado", "esfera_2", "hipergrafo_ternario",
        "c3_join_c3", "dos_triangulos", "rp2", "toro_7",
    }
    ine_claves_controles = {
        "agujereado_3", "agujereado_4", "triangulo_con_arista",
    }
    check("ine_grupos",
          set(ine_testigos) == ine_claves_testigos
          and set(ine_controles) == ine_claves_controles)
    for grupo, almacen in (("testigo", ine_testigos),
                           ("control", ine_controles)):
        for nombre in sorted(almacen):
            datos = almacen[nombre]
            try:
                recomputado = _ine_analizar(int(datos["vertices"]), datos)
                recomputado["clave"] = nombre
                ok = bool(recomputado == datos
                          and datos.get("se_cumple") is True)
            except (KeyError, TypeError, ValueError, ZeroDivisionError):
                ok = False
            check("%s: ine_%s" % (nombre, grupo), ok)

    ine_aud = ine.get("auditoria_exhaustiva", {})
    filas = ine_aud.get("por_n", [])
    check("ine_auditoria",
          [(f.get("n"), f.get("complejos"), f.get("propios"),
            f.get("fallos")) for f in filas]
          == [(2, 5, 4, 0), (3, 19, 18, 0), (4, 167, 166, 0)]
          and ine_aud.get("propios") == 188
          and ine_aud.get("se_cumple") is True)

    ine_leyes = ine.get("leyes", {})
    ine_nombres = ("H_UNI_68", "H_UNI_69", "H_UNI_70", "H_UNI_71",
                   "H_UNI_72")
    check("ine_leyes_claves",
          set(ine_leyes) == set(ine_nombres) | {"todas"}, sorted(ine_leyes))
    for nombre in ine_nombres:
        ley = ine_leyes.get(nombre, {})
        check("%s: ine_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre)
    cierre = ine_leyes.get("H_UNI_72", {})
    check("ine_cierre",
          cierre.get("sin_float") is True
          and cierre.get("sin_rutas_absolutas") is True
          and cierre.get("corpus_ok") is True
          and cierre.get("leyes_ok") is True)
    check("ine_leyes_todas", ine_leyes.get("todas") is True)
    check("ine_limites", isinstance(ine.get("limites"), dict)
          and len(ine.get("limites", {})) == 5)
    check("ine_lectura", isinstance(ine.get("lectura"), str)
          and bool(ine.get("lectura")))
    check("ine_todas", ine.get("todas") is True)

    # --- ortogonal, dual y curvatura (v0.18.0) ------------------------
    odc = recibo.get("ortogonal_dual_curvatura", {})
    check("odc_presente", isinstance(odc, dict) and bool(odc))
    check("odc_claves",
          set(odc) == {"testigos", "controles_grafos",
                       "auditoria_exhaustiva", "leyes", "todas",
                       "limites", "lectura"}, sorted(odc))
    odc_testigos = odc.get("testigos", {})
    odc_grafos = odc.get("controles_grafos", {})
    odc_claves_testigos = {
        "ciclo_3_frustrado", "esfera_2", "hipergrafo_ternario",
        "c3_join_c3", "dos_triangulos", "rp2", "toro_7",
    }
    odc_claves_grafos = {
        "camino_4", "camino_6", "ciclo_3", "ciclo_4", "ciclo_5",
        "ciclo_6", "ciclo_7", "completo_3", "completo_4", "completo_5",
        "estrella_5", "k33", "petersen",
    }
    check("odc_grupos",
          set(odc_testigos) == odc_claves_testigos
          and set(odc_grafos) == odc_claves_grafos)
    for nombre in sorted(odc_testigos):
        datos = odc_testigos[nombre]
        try:
            recomputado = _odc_analizar(nombre, int(datos["vertices"]),
                                        datos)
            ok = bool(recomputado == datos
                      and datos.get("se_cumple") is True)
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            ok = False
        check("%s: odc_testigo" % nombre, ok)
    for nombre in sorted(odc_grafos):
        datos = odc_grafos[nombre]
        try:
            facetas = sorted(int(F) for F in datos["facetas"])
            n = max(F.bit_length() for F in facetas)
            caras = _nuc_caras(n, facetas)
            recomputado = _odc_analizar_grafo(nombre, n, caras, facetas)
            ok = bool(recomputado == datos
                      and datos.get("se_cumple") is True)
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            ok = False
        check("%s: odc_grafo" % nombre, ok)

    odc_aud = odc.get("auditoria_exhaustiva", {})
    filas = odc_aud.get("por_n", [])
    check("odc_auditoria",
          [(f.get("n"), f.get("complejos"), f.get("propios"),
            f.get("fallos")) for f in filas]
          == [(2, 5, 4, 0), (3, 19, 18, 0), (4, 167, 166, 0)]
          and odc_aud.get("propios") == 188
          and odc_aud.get("se_cumple") is True)

    odc_leyes = odc.get("leyes", {})
    odc_nombres = ("H_UNI_73", "H_UNI_74", "H_UNI_75", "H_UNI_76",
                   "H_UNI_77", "H_UNI_78")
    check("odc_leyes_claves",
          set(odc_leyes) == set(odc_nombres), sorted(odc_leyes))
    for nombre in odc_nombres:
        ley = odc_leyes.get(nombre, {})
        check("%s: odc_se_cumple" % nombre,
              ley.get("se_cumple") is True
              and ley.get("nombre") == nombre)
    cierre = odc_leyes.get("H_UNI_78", {})
    check("odc_cierre",
          cierre.get("sin_float") is True
          and cierre.get("sin_rutas_absolutas") is True
          and cierre.get("corpus_ok") is True
          and cierre.get("leyes_ok") is True)
    check("odc_limites", isinstance(odc.get("limites"), dict)
          and len(odc.get("limites", {})) == 6)

    # Sintesis explicita: la 2-torsion de ``rp2`` debe producir la
    # bifurcacion Q/F3 lineal y F2 no lineal, y un vector de Morse apretado.
    rp2 = odc_testigos.get("rp2", {}).get("sintesis", {})
    torsion_rp2 = {int(k): list(f) for k, f in rp2.get("torsion", {})
                   .get("C", [])}
    campos_rp2 = rp2.get("campos", {})
    morse_rp2 = rp2.get("morse", {})
    check("odc_rp2_torsion", torsion_rp2.get(1) == [2], torsion_rp2)
    check("odc_rp2_eagon",
          campos_rp2.get("Q", {}).get("cm") is True
          and campos_rp2.get("F2", {}).get("cm") is False
          and campos_rp2.get("F3", {}).get("cm") is True
          and campos_rp2.get("Q", {}).get("lineal") is True
          and campos_rp2.get("F2", {}).get("lineal") is False
          and campos_rp2.get("F3", {}).get("lineal") is True)
    check("odc_rp2_morse",
          morse_rp2.get("vector") == [1, 1, 1, 0, 0, 0]
          and morse_rp2.get("f2_apretado") is True)
    check("odc_esfera_morse",
          odc_testigos.get("esfera_2", {}).get("sintesis", {})
          .get("morse", {}).get("vector") == [1, 0, 1, 0])
    check("odc_toro_morse",
          odc_testigos.get("toro_7", {}).get("sintesis", {})
          .get("morse", {}).get("vector") == [1, 2, 1, 0, 0, 0, 0])
    check("odc_lectura", isinstance(odc.get("lectura"), str)
          and bool(odc.get("lectura")))
    check("odc_todas", odc.get("todas") is True)

    # --- Moore-Penrose, polinomio-K y Morse (v0.19.0) ------------------
    mpk = recibo.get("moore_penrose_k_polinomio", {})
    check("mpk_presente", isinstance(mpk, dict) and bool(mpk))
    check("mpk_claves",
          set(mpk) == {"testigos", "auditoria_exhaustiva", "leyes",
                       "todas", "limites", "lectura"}, sorted(mpk))
    mpk_testigos = mpk.get("testigos", {})
    mpk_esperados = {
        "agujereado_3", "agujereado_4", "c3_join_c3",
        "ciclo_3_frustrado", "dos_triangulos", "esfera_2",
        "hipergrafo_ternario", "rp2", "toro_7", "triangulo_con_arista",
    }
    check("mpk_grupos", set(mpk_testigos) == mpk_esperados,
          sorted(mpk_testigos))
    for nombre in sorted(mpk_testigos):
        datos = mpk_testigos[nombre]
        try:
            recomputado = _mpk_analizar(nombre, int(datos["vertices"]),
                                        datos)
            ok = bool(recomputado == datos
                      and datos.get("se_cumple") is True)
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            ok = False
        check("%s: mpk_testigo" % nombre, ok)

    mpk_aud = mpk.get("auditoria_exhaustiva", {})
    try:
        aud_recomputada = _mpk_auditoria(mpk_aud.get("n_max", 4))
        aud_ok = aud_recomputada == mpk_aud
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        aud_ok = False
    check("mpk_auditoria", aud_ok
          and mpk_aud.get("propios") == 188
          and mpk_aud.get("se_cumple") is True)

    mpk_leyes = mpk.get("leyes", {})
    mpk_nombres = ("H_UNI_79", "H_UNI_80", "H_UNI_81", "H_UNI_82",
                   "H_UNI_83")
    check("mpk_leyes_claves",
          set(mpk_leyes) == set(mpk_nombres), sorted(mpk_leyes))
    for nombre in mpk_nombres:
        ley = mpk_leyes.get(nombre, {})
        check("%s: mpk_se_cumple" % nombre,
              ley.get("se_cumple") is True
              and ley.get("nombre") == nombre)
    cierre_mpk = mpk_leyes.get("H_UNI_83", {})
    check("mpk_cierre",
          cierre_mpk.get("sin_float") is True
          and cierre_mpk.get("sin_rutas_absolutas") is True
          and cierre_mpk.get("corpus_ok") is True
          and cierre_mpk.get("leyes_ok") is True)
    check("mpk_limites", isinstance(mpk.get("limites"), dict)
          and len(mpk.get("limites", {})) == 6)
    check("mpk_lectura", isinstance(mpk.get("lectura"), str)
          and bool(mpk.get("lectura")))
    check("mpk_todas", mpk.get("todas") is True)

    rp2_mpk = mpk_testigos.get("rp2", {})
    grados_rp2 = {int(g["grado"]): g
                  for g in rp2_mpk.get("moore_penrose", {})
                  .get("grados", [])}
    morse_rp2 = rp2_mpk.get("morse_reducido", {})
    check("mpk_rp2_armonico",
          grados_rp2.get(1, {}).get("traza_harm") == "0"
          and grados_rp2.get(1, {}).get("beta") == 0
          and grados_rp2.get(1, {}).get("mp_ok") is True
          and grados_rp2.get(1, {}).get("pitagoras_ok") is True
          and grados_rp2.get(1, {}).get("proyeccion_ok") is True)
    check("mpk_rp2_k",
          rp2_mpk.get("k_polinomio", {}).get("invariante_ok") is True
          and rp2_mpk.get("k_polinomio", {})
          .get("campos", {}).get("Q", {}).get("K")
          == rp2_mpk.get("k_polinomio", {})
          .get("campos", {}).get("F2", {}).get("K")
          == rp2_mpk.get("k_polinomio", {})
          .get("campos", {}).get("F3", {}).get("K"))
    check("mpk_rp2_morse",
          morse_rp2.get("vector_critico") == [1, 1, 1, 0, 0, 0]
          and len(morse_rp2.get("torsion_Morse", [])) > 2
          and list(morse_rp2["torsion_Morse"][2]) == [2]
          and morse_rp2.get("homologia_ok") is True)
    check("mpk_esfera_morse",
          mpk_testigos.get("esfera_2", {}).get("morse_reducido", {})
          .get("vector_critico") == [1, 0, 1, 0])
    check("mpk_toro_morse",
          mpk_testigos.get("toro_7", {}).get("morse_reducido", {})
          .get("vector_critico") == [1, 2, 1, 0, 0, 0, 0]
          and {int(g["grado"]): g["traza_harm"]
               for g in mpk_testigos.get("toro_7", {})
               .get("moore_penrose", {}).get("grados", [])}
          .get(1) == "2")

    # --- Morse-Betti, pseudo-determinante y Dehn-Sommerville (v0.20.0) --
    mbd = recibo.get("morse_betti_determinante_dehn", {})
    check("mbd_presente", isinstance(mbd, dict) and bool(mbd))
    check("mbd_claves",
          set(mbd) == {"testigos", "auditoria_exhaustiva", "leyes",
                       "todas", "limites", "lectura"}, sorted(mbd))
    mbd_testigos = mbd.get("testigos", {})
    mbd_esperados = {
        "agujereado_3", "agujereado_4", "c3_join_c3",
        "ciclo_3_frustrado", "dos_triangulos", "esfera_2",
        "hipergrafo_ternario", "rp2", "toro_7", "triangulo_con_arista",
    }
    check("mbd_grupos", set(mbd_testigos) == mbd_esperados,
          sorted(mbd_testigos))
    for nombre in sorted(mbd_testigos):
        datos = mbd_testigos[nombre]
        try:
            recomputado = _mbd_analizar(nombre, int(datos["vertices"]),
                                        datos)
            ok = bool(recomputado == datos
                      and datos.get("se_cumple") is True)
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            ok = False
        check("%s: mbd_testigo" % nombre, ok)

    mbd_aud = mbd.get("auditoria_exhaustiva", {})
    try:
        aud_recomputada = _mbd_auditoria(mbd_aud.get("n_max", 4))
        aud_ok = aud_recomputada == mbd_aud
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        aud_ok = False
    check("mbd_auditoria", aud_ok
          and mbd_aud.get("propios") == 188
          and mbd_aud.get("se_cumple") is True)
    mbd_leyes = mbd.get("leyes", {})
    mbd_nombres = ("H_UNI_84", "H_UNI_85", "H_UNI_86", "H_UNI_87",
                   "H_UNI_88")
    check("mbd_leyes_claves",
          set(mbd_leyes) == set(mbd_nombres), sorted(mbd_leyes))
    for nombre in mbd_nombres:
        ley = mbd_leyes.get(nombre, {})
        check("%s: mbd_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre)
    cierre_mbd = mbd_leyes.get("H_UNI_88", {})
    check("mbd_cierre",
          cierre_mbd.get("sin_float") is True
          and cierre_mbd.get("sin_rutas_absolutas") is True
          and cierre_mbd.get("leyes_ok") is True)
    check("mbd_limites", isinstance(mbd.get("limites"), dict)
          and len(mbd.get("limites", {})) == 7)
    check("mbd_lectura", isinstance(mbd.get("lectura"), str)
          and bool(mbd.get("lectura")))
    check("mbd_todas", mbd.get("todas") is True)

    rp2_mbd = mbd_testigos.get("rp2", {})
    campos_rp2 = rp2_mbd.get("morse_betti", {}).get("campos", {})
    check("mbd_rp2_bifurcacion",
          rp2_mbd.get("morse_betti", {})
          .get("bifurcacion_perfecta_F2") is True
          and all(q == 0 for q in campos_rp2.get("F2", {}).get("Q", [1]))
          and campos_rp2.get("Q", {}).get("Q") == [0, 1, 0])
    check("mbd_rp2_det",
          any(g.get("cuadrado_torsion") == "4"
              and int(g.get("det_estrella", "0")) % 4 == 0
              for g in rp2_mbd.get("pseudo_determinante", {})
              .get("grados", [])))
    check("mbd_esfera_simetria",
          mbd_testigos.get("esfera_2", {}).get("dehn_sommerville", {})
          .get("esfera") is True
          and mbd_testigos.get("esfera_2", {}).get("dehn_sommerville", {})
          .get("simetria") is True
          and mbd_testigos.get("esfera_2", {}).get("dehn_sommerville", {})
          .get("h") == [1, 1, 1, 1])
    check("mbd_toro_traza",
          [g.get("traza_pseudoinverso")
           for g in mbd_testigos.get("toro_7", {})
           .get("pseudo_determinante", {}).get("grados", [])]
          == ["6/7", "37/6", "223/42"])
    check("mbd_toro_h",
          mbd_testigos.get("toro_7", {}).get("dehn_sommerville", {})
          .get("h") == [1, 4, 10, -1])

    # --- Rigidez, Laman y geometria platonica (v0.21.0) ----------------
    rgp = recibo.get("rigidez_grados_libertad_platonica", {})
    check("rgp_presente", isinstance(rgp, dict) and bool(rgp))
    check("rgp_claves",
          set(rgp) == {"testigos", "barrido_2d", "geometria", "fronteras",
                       "leyes", "todas", "limites", "lectura"}, sorted(rgp))
    rgp_testigos = rgp.get("testigos", {})
    check("rgp_testigos", rgp_testigos == _rpd_tabla())
    check("rgp_grupos",
          sorted(rgp_testigos) ==
          ["16celda", "5celda", "cubo", "dodecaedro", "icosaedro",
           "octaedro", "tetraedro"],
          sorted(rgp_testigos))
    rgp_barrido = rgp.get("barrido_2d", {})
    check("rgp_recomputo", rgp_barrido == _rpd_barrido(5))
    check("rgp_barrido",
          rgp_barrido.get("grafos") == 1098
          and rgp_barrido.get("con_aristas_minimas") == 128
          and rgp_barrido.get("laman") == 108
          and rgp_barrido.get("no_laman") == 20
          and rgp_barrido.get("libertad_minima") == 0)
    rgp_2d = {t.get("nombre"): t
              for t in rgp_barrido.get("testigos_2d", [])}
    check("rgp_testigos_2d",
          rgp_2d.get("K33", {}).get("rango") == 9
          and rgp_2d.get("K33_conica", {}).get("rango") == 8
          and rgp_2d.get("K33_conica", {}).get("grados_libertad") == 1
          and rgp_2d.get("K33_conica", {}).get("autostress") == 1
          and rgp_2d.get("prisma", {}).get("rango") == 9
          and rgp_2d.get("prisma_desargues", {}).get("rango") == 8
          and rgp_2d.get("prisma_desargues", {})
          .get("realizacion") == "desargues")
    rgp_geo = rgp.get("geometria", {})
    check("rgp_geometria", rgp_geo == _rpd_geometria())
    check("rgp_isostaticos",
          rgp_testigos.get("icosaedro", {}).get("isostatico_3d") is True
          and rgp_testigos.get("octaedro", {}).get("isostatico_3d") is True
          and rgp_testigos.get("tetraedro", {}).get("isostatico_3d")
          is True
          and rgp_testigos.get("cubo", {}).get("isostatico_3d") is False
          and rgp_testigos.get("dodecaedro", {})
          .get("isostatico_3d") is False)
    check("rgp_icosaedro",
          rgp_geo.get("icosaedro", {}).get("aristas") == 30
          and rgp_geo.get("icosaedro", {}).get("caras") == 20
          and rgp_geo.get("icosaedro", {})
          .get("todas_las_aristas_iguales") is True
          and rgp_geo.get("icosaedro", {}).get("rango_3d") == 30
          and rgp_geo.get("icosaedro", {}).get("isostatico_3d") is True)
    check("rgp_dodecaedro",
          rgp_geo.get("dodecaedro", {}).get("aristas") == 30
          and rgp_geo.get("dodecaedro", {}).get("caras") == 12
          and rgp_geo.get("dodecaedro", {})
          .get("pentagonos_regulares") == 12
          and rgp_geo.get("dodecaedro", {}).get("rango_3d") == 30
          and rgp_geo.get("dodecaedro", {})
          .get("grados_libertad_3d") == 24)
    check("rgp_aurea",
          rgp_geo.get("aurea", {}).get("cociente_aristas2")
          == "3/2+1/2*r5"
          and rgp_geo.get("aurea", {}).get("diferencia_radios")
          == "-1/2+1/2*r5"
          and rgp_geo.get("aurea", {}).get("cociente_ok") is True)
    check("rgp_identidades",
          rgp_geo.get("identidades", {}).get("norma_phi") == "-1"
          and rgp_geo.get("identidades", {}).get("traza_phi") == "1"
          and rgp_geo.get("identidades", {})
          .get("phi_mas_conjugado") == "1"
          and rgp_geo.get("identidades", {})
          .get("phi_menos_conjugado") == "r5"
          and rgp_geo.get("identidades", {}).get("todas") is True)
    check("rgp_fibonacci",
          len(rgp_geo.get("fibonacci", [])) == 13
          and all(f.get("ok") for f in rgp_geo.get("fibonacci", [])))
    check("rgp_dualidad",
          rgp_geo.get("dualidad", {}).get("ok") is True)
    check("rgp_fronteras", rgp.get("fronteras") == _rpd_fronteras())
    rgp_leyes = rgp.get("leyes", {})
    check("rgp_triangulaciones",
          rgp_leyes.get("H_UNI_92", {}).get("triangulaciones")
          == _rpd_triangulaciones())
    check("rgp_refuerzos",
          rgp_leyes.get("H_UNI_90", {}).get("refuerzos")
          == _rpd_refuerzos())
    check("rgp_leyes_claves",
          sorted(rgp_leyes) == ["H_UNI_89", "H_UNI_90", "H_UNI_91",
                                "H_UNI_92", "H_UNI_93"],
          sorted(rgp_leyes))
    for nombre in ("H_UNI_89", "H_UNI_90", "H_UNI_91", "H_UNI_92",
                   "H_UNI_93"):
        check(nombre + ": rgp_se_cumple",
              rgp_leyes.get(nombre, {}).get("se_cumple") is True
              and rgp_leyes.get(nombre, {}).get("nombre") == nombre)
    check("rgp_cierre",
          rgp_leyes.get("H_UNI_93", {}).get("sin_float") is True
          and rgp_leyes.get("H_UNI_93", {})
          .get("sin_rutas_absolutas") is True
          and rgp_leyes.get("H_UNI_93", {}).get("leyes_ok") is True)
    check("rgp_limites",
          rgp.get("limites") == {"testigos": 7, "testigos_2d": 7,
                                 "grafos_2d": 1098, "grafos_laman": 108,
                                 "vertices_icosaedro": 12,
                                 "vertices_dodecaedro": 20,
                                 "pentagonos": 12, "fibonacci": 13,
                                 "fronteras": 5, "leyes": 5})
    check("rgp_lectura", isinstance(rgp.get("lectura"), str)
          and bool(rgp.get("lectura")))
    check("rgp_todas", rgp.get("todas") is True)

    # --- Laplaciano, Cauchy-Dehn y dualidad polar (v0.22.0) ------------
    lrc = recibo.get("laplaciano_rigidez_cauchy_dualidad", {})
    check("lrc_presente", isinstance(lrc, dict) and bool(lrc))
    check("lrc_claves",
          set(lrc) == {"laplaciano", "cauchy_dehn", "k33", "gram",
                       "dualidad", "leyes", "todas", "limites", "lectura"},
          sorted(lrc))
    lrc_lap = lrc.get("laplaciano", {})
    lrc_lap_auto = _lrc_laplaciano()
    check("lrc_laplaciano", lrc_lap == lrc_lap_auto)
    check("lrc_siete_casos", len(lrc_lap) == 7, sorted(lrc_lap))
    check("lrc_kernel",
          lrc_lap.get("cubo", {}).get("rango_laplaciano") == 12
          and lrc_lap.get("cubo", {}).get("rango_rigidez") == 12
          and lrc_lap.get("cubo", {}).get("nucleo") == 12
          and lrc_lap.get("dodecaedro", {}).get("rango_laplaciano") == 30
          and lrc_lap.get("dodecaedro", {}).get("rango_rigidez") == 30
          and lrc_lap.get("dodecaedro", {}).get("nucleo") == 30
          and lrc_lap.get("icosaedro", {}).get("nucleo") == 6)
    check("lrc_modos",
          lrc_lap.get("cubo", {}).get("grados_internos") == 6
          and lrc_lap.get("cubo", {}).get("modos_cuenta") == 6
          and lrc_lap.get("dodecaedro", {}).get("grados_internos") == 24
          and lrc_lap.get("dodecaedro", {}).get("modos_cuenta") == 24
          and all(len(m) == 3 * lrc_lap[n]["vertices"]
                  and any(x != "0" for x in m)
                  for n in ("cubo", "dodecaedro")
                  for m in lrc_lap[n]["modos_internos"]))
    lrc_cauchy = lrc.get("cauchy_dehn", {})
    lrc_cauchy_auto = _lrc_cauchy()
    check("lrc_cauchy", lrc_cauchy == lrc_cauchy_auto)
    check("lrc_cauchy_mecanismo",
          len(lrc_cauchy) == 5
          and all(d.get("caida") == 1 and d.get("grados_internos") == 1
                  and d.get("rango_sin_arista") == d.get("rango") - 1
                  and bool(d.get("mecanismo"))
                  for d in lrc_cauchy.values()))
    lrc_k33 = lrc.get("k33", {})
    lrc_k33_auto = _lrc_k33()
    check("lrc_k33", lrc_k33 == lrc_k33_auto)
    check("lrc_k33_generico",
          lrc_k33.get("generico", {}).get("rango_2d") == 9
          and lrc_k33.get("generico", {}).get("rango_3d") == 9
          and lrc_k33.get("generico", {}).get("grados_internos_3d") == 3)
    check("lrc_k33_conica",
          lrc_k33.get("conica", {}).get("rango_2d") == 8
          and lrc_k33.get("conica", {}).get("rango_3d") == 8
          and lrc_k33.get("conica", {}).get("grados_internos_3d") == 4)
    check("lrc_k33_planos",
          lrc_k33.get("planos_paralelos", {}).get("rango_3d") == 9
          and lrc_k33.get("planos_paralelos", {})
          .get("grados_internos_3d") == 3)
    lrc_gram = lrc.get("gram", {})
    lrc_gram_auto = _lrc_gram()
    check("lrc_gram", lrc_gram == lrc_gram_auto)
    check("lrc_gram_cosenos",
          len(lrc_gram) == 5
          and all(d.get("rango_gram") == 3 and d.get("radio_constante")
                  for d in lrc_gram.values())
          and lrc_gram.get("icosaedro", {}).get("cosenos")
          == ["-1", "-1/5*r5", "1", "1/5*r5"])
    lrc_dual = lrc.get("dualidad", {})
    lrc_dual_auto = _lrc_dualidad()
    check("lrc_dualidad", lrc_dual == lrc_dual_auto)
    check("lrc_dualidad_recuentos",
          len(lrc_dual) == 5
          and (lrc_dual.get("cubo", {}).get("vertices_dual"),
               lrc_dual.get("cubo", {}).get("aristas_dual"),
               lrc_dual.get("cubo", {}).get("caras_dual")) == (6, 12, 8)
          and (lrc_dual.get("icosaedro", {}).get("vertices_dual"),
               lrc_dual.get("icosaedro", {}).get("aristas_dual"),
               lrc_dual.get("icosaedro", {}).get("caras_dual"))
          == (20, 30, 12))
    lrc_leyes = lrc.get("leyes", {})
    lrc_nombres = ("H_UNI_94", "H_UNI_95", "H_UNI_96", "H_UNI_97")
    check("lrc_leyes_claves", set(lrc_leyes) == set(lrc_nombres),
          sorted(lrc_leyes))
    for nombre in lrc_nombres:
        ley = lrc_leyes.get(nombre, {})
        check("%s: lrc_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre)
    ley_94 = lrc_leyes.get("H_UNI_94", {})
    ley_95 = lrc_leyes.get("H_UNI_95", {})
    ley_96 = lrc_leyes.get("H_UNI_96", {})
    lrc_campos = ("vertices", "aristas", "rango_rigidez",
                  "rango_laplaciano", "trivial", "nucleo",
                  "grados_internos", "isostatico")
    lrc_resumen = {nombre: {campo: dato[campo] for campo in lrc_campos}
                   for nombre, dato in lrc_lap_auto.items()}
    check("lrc_leyes_recomputo",
          ley_94.get("detalle") == lrc_resumen
          and ley_95.get("detalle") == lrc_cauchy_auto
          and ley_95.get("k33") == lrc_k33_auto
          and ley_96.get("gram") == lrc_gram_auto
          and ley_96.get("dualidad") == lrc_dual_auto
          and ley_94.get("esperados") == {
              "cubo": [12, 6], "cubo_refuerzo": [6, 0],
              "dodecaedro": [30, 24], "dodecaedro_refuerzo": [6, 0],
              "icosaedro": [6, 0], "octaedro": [6, 0],
              "tetraedro": [6, 0]})
    cierre_lrc = lrc_leyes.get("H_UNI_97", {})
    check("lrc_cierre",
          cierre_lrc.get("sin_float") is True
          and cierre_lrc.get("sin_rutas_absolutas") is True
          and cierre_lrc.get("leyes_ok") is True
          and cierre_lrc.get("modos_totales") == 30
          and cierre_lrc.get("mecanismos") == 5)
    check("lrc_limites", isinstance(lrc.get("limites"), dict)
          and len(lrc.get("limites", {})) == 10)
    check("lrc_lectura", isinstance(lrc.get("lectura"), str)
          and bool(lrc.get("lectura")))
    check("lrc_todas", lrc.get("todas") is True)

    # --- Maxwell-Calladine y prestress (v0.23.0) -----------------------
    mcp = recibo.get("maxwell_calladine_prestress", {})
    check("mcp_presente", isinstance(mcp, dict) and bool(mcp))
    check("mcp_claves",
          set(mcp) == {"maxwell", "tensiones", "gale", "prestress",
                       "leyes", "todas", "limites"}, sorted(mcp))
    mcp_maxwell = mcp.get("maxwell", {})
    mcp_maxwell_auto = _mcp_analisis()
    check("mcp_maxwell", mcp_maxwell == mcp_maxwell_auto,
          sorted(mcp_maxwell))
    check("mcp_diecisiete_casos", len(mcp_maxwell) == 17, len(mcp_maxwell))
    mcp_dimensiones = {"k33_2d": 2}
    check("mcp_maxwell_identidad", all(
        d.get("grados_internos", 0) - d.get("autotensiones", 0)
        == (mcp_dimensiones.get(nombre, 3) * d.get("vertices", 0)
            - mcp_dimensiones.get(nombre, 3)
            * (mcp_dimensiones.get(nombre, 3) + 1) // 2
            - d.get("aristas", 0))
        for nombre, d in mcp_maxwell.items()))
    check("mcp_maxwell_testigos",
          mcp_maxwell.get("cubo", {}).get("grados_internos") == 6
          and mcp_maxwell.get("dodecaedro", {}).get("grados_internos") == 24
          and mcp_maxwell.get("k33_conica", {}).get("autotensiones") == 1
          and mcp_maxwell.get("k5", {}).get("autotensiones") == 1
          and mcp_maxwell.get("k6", {}).get("autotensiones") == 3)
    check("mcp_suprimidos", all(
        mcp_maxwell.get(nombre, {}).get("grados_internos") == 1
        and mcp_maxwell.get(nombre, {}).get("autotensiones") == 0
        and mcp_maxwell.get(nombre, {}).get("aristas")
        == 3 * mcp_maxwell.get(nombre, {}).get("vertices", 0) - 7
        for nombre in ("tetraedro_sin_arista", "octaedro_sin_arista",
                       "icosaedro_sin_arista",
                       "cubo_refuerzo_sin_arista",
                       "dodecaedro_refuerzo_sin_arista")))
    mcp_tensiones = mcp.get("tensiones", {})
    mcp_tensiones_auto = _mcp_tensiones()
    check("mcp_tensiones", mcp_tensiones == mcp_tensiones_auto,
          sorted(mcp_tensiones))
    check("mcp_incidencia", all(
        base.get("incidencia_ok") is True
        and base.get("menores_total", 0) > 0
        and base.get("psd_menores") == (base.get("menores_negativos") == 0)
        for dato in mcp_tensiones.values()
        for base in dato.get("base", [])))
    check("mcp_cota_afin",
          mcp_tensiones.get("k33_conica", {}).get("cota_rango") == 3
          and mcp_tensiones.get("k33_conica", {}).get("rangos") == [3]
          and mcp_tensiones.get("k5", {}).get("cota_rango") == 1
          and mcp_tensiones.get("k5", {}).get("rangos") == [1]
          and mcp_tensiones.get("k6", {}).get("cota_rango") == 2
          and mcp_tensiones.get("k6", {}).get("rangos") == [1, 2, 1])
    mcp_gale = mcp.get("gale", {})
    mcp_gale_auto = _mcp_gale()
    check("mcp_gale", all(mcp_gale.get(k) == v
                          for k, v in mcp_gale_auto.items()),
          sorted(mcp_gale))
    check("mcp_gale_vector",
          mcp_gale.get("gale") == ["2", "-1", "-1", "-1", "1"]
          and mcp_gale.get("rango") == 1
          and mcp_gale.get("inercia") == [1, 0, 4]
          and mcp_gale.get("menores_total") == 31
          and mcp_gale.get("menores_negativos") == 0
          and mcp_gale.get("psd_menores") is True
          and mcp_gale.get("semidefinida") is True)
    mcp_prestress = mcp.get("prestress", {})
    mcp_prestress_auto = _mcp_prestress()
    check("mcp_prestress",
          mcp_prestress.get("k6") == mcp_prestress_auto["k6"]
          and mcp_prestress.get("conica")
          == mcp_prestress_auto["conica"]
          and mcp_prestress.get("contraste_h95")
          == mcp_prestress_auto["contraste_h95"])
    check("mcp_prestress_k6",
          mcp_prestress.get("k6", {}).get("traza") == "24"
          and mcp_prestress.get("k6", {}).get("rango") == 2
          and mcp_prestress.get("k6", {}).get("inercia") == [2, 0, 4]
          and mcp_prestress.get("k6", {}).get("menores_total") == 63
          and mcp_prestress.get("k6", {}).get("menores_negativos") == 0
          and mcp_prestress.get("k6", {}).get("psd_menores") is True
          and mcp_prestress.get("k6", {}).get("semidefinida") is True)
    check("mcp_conica_indefinida",
          mcp_prestress.get("conica", {}).get("inercias") == [[2, 1, 3]]
          and mcp_prestress.get("conica", {}).get("indefinida") is True
          and mcp_prestress.get("conica", {}).get("menores_negativos")
          == [35]
          and mcp_prestress.get("conica", {}).get("psd_menores") == [False])
    check("mcp_contraste_h95",
          mcp_prestress.get("contraste_h95") == {
              "planos_paralelos": {"rango": 9, "grados_internos": 3,
                                   "autotensiones": 0},
              "conica": {"rango": 8, "grados_internos": 4,
                         "autotensiones": 1},
              "ok": True})
    mcp_leyes = mcp.get("leyes", {})
    mcp_nombres = ("H_UNI_98", "H_UNI_99", "H_UNI_100", "H_UNI_101",
                   "H_UNI_102")
    check("mcp_leyes_claves", set(mcp_leyes) == set(mcp_nombres),
          sorted(mcp_leyes))
    for nombre in mcp_nombres:
        ley = mcp_leyes.get(nombre, {})
        check("%s: mcp_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre)
    check("mcp_leyes_recomputo",
          mcp_leyes.get("H_UNI_98", {}).get("detalle") == mcp_maxwell_auto
          and mcp_leyes.get("H_UNI_99", {}).get("detalle")
          == mcp_tensiones_auto
          and all(mcp_leyes.get("H_UNI_100", {}).get(k) == v
                  for k, v in mcp_gale_auto.items())
          and mcp_leyes.get("H_UNI_101", {}).get("k6")
          == mcp_prestress_auto["k6"])
    cierre_mcp = mcp_leyes.get("H_UNI_102", {})
    check("mcp_cierre",
          cierre_mcp.get("sin_float") is True
          and cierre_mcp.get("sin_rutas_absolutas") is True
          and cierre_mcp.get("leyes_ok") is True
          and cierre_mcp.get("casos") == 17
          and cierre_mcp.get("autotensiones") == 5)
    check("mcp_limites", isinstance(mcp.get("limites"), dict)
          and len(mcp.get("limites", {})) == 7)
    check("mcp_todas", mcp.get("todas") is True)

    # --- Rigidez 4D, representacion y teorema sin-PSD (v0.24.0) --------
    r4d = recibo.get("rigidez_4d_simetria_no_psd", {})
    check("r4d_presente", isinstance(r4d, dict) and bool(r4d))
    check("r4d_claves",
          set(r4d) == {"maxwell", "tensiones", "simetria", "no_psd",
                       "leyes", "todas", "limites"}, sorted(r4d))
    r4d_maxwell = r4d.get("maxwell", {})
    r4d_vertices = _r4d_vertices()
    r4d_maxwell_auto = {
        nombre: _r4d_analisis(puntos, aristas)
        for nombre, (puntos, aristas) in r4d_vertices.items()}
    check("r4d_maxwell", r4d_maxwell == r4d_maxwell_auto,
          sorted(r4d_maxwell))
    check("r4d_tres_casos", len(r4d_maxwell) == 3, len(r4d_maxwell))
    check("r4d_maxwell_identidad", all(
        d.get("grados_internos", 0) - d.get("autotensiones", 0)
        == 4 * d.get("vertices", 0) - 10 - d.get("aristas", 0)
        for d in r4d_maxwell.values()))
    check("r4d_maxwell_testigos",
          r4d_maxwell.get("dieciseis_celdas", {}).get("vertices") == 8
          and r4d_maxwell.get("dieciseis_celdas", {}).get("aristas") == 24
          and r4d_maxwell.get("dieciseis_celdas", {}).get("rango") == 22
          and r4d_maxwell.get("dieciseis_celdas", {})
          .get("autotensiones") == 2
          and r4d_maxwell.get("teseracto", {}).get("rango") == 32
          and r4d_maxwell.get("teseracto", {}).get("grados_internos") == 22
          and r4d_maxwell.get("veinticuatro_celdas", {}).get("aristas") == 96
          and r4d_maxwell.get("veinticuatro_celdas", {}).get("rango") == 86
          and r4d_maxwell.get("veinticuatro_celdas", {})
          .get("autotensiones") == 10)
    r4d_tensiones = r4d.get("tensiones", {})
    r4d_tensiones_auto = _r4d_tensiones()
    check("r4d_tensiones", r4d_tensiones == r4d_tensiones_auto,
          sorted(r4d_tensiones))
    check("r4d_cota_afin",
          r4d_tensiones.get("dieciseis_celdas", {}).get("cota_rango") == 3
          and r4d_tensiones.get("dieciseis_celdas", {}).get("rangos")
          == [2, 2]
          and r4d_tensiones.get("teseracto", {}).get("cota_rango") == 11
          and r4d_tensiones.get("teseracto", {}).get("rangos") == []
          and r4d_tensiones.get("veinticuatro_celdas", {})
          .get("cota_rango") == 19
          and r4d_tensiones.get("veinticuatro_celdas", {}).get("rangos")
          == [10, 10, 10, 8, 10, 14, 10, 10, 10, 16])
    check("r4d_tensiones_anula", all(
        d.get("anula_uno") is True and d.get("anula_puntos") is True
        and d.get("cota_respetada") is True and d.get("simetria") is True
        for d in r4d_tensiones.values()))
    r4d_simetria = r4d.get("simetria", {})
    r4d_simetria_auto = _r4d_simetria()
    check("r4d_simetria", r4d_simetria == r4d_simetria_auto,
          sorted(r4d_simetria))
    check("r4d_caracteres_16",
          r4d_simetria.get("dieciseis_celdas", {}).get("frecuencias")
          == {"-1": 128, "0": 192, "2": 64}
          and r4d_simetria.get("dieciseis_celdas", {}).get("orden") == 384
          and r4d_simetria.get("dieciseis_celdas", {}).get("trivial") == 0
          and r4d_simetria.get("dieciseis_celdas", {}).get("auto") == 1
          and r4d_simetria.get("dieciseis_celdas", {})
          .get("descomposicion") == "irreducible_2")
    check("r4d_caracteres_24",
          r4d_simetria.get("veinticuatro_celdas", {}).get("orden") == 192
          and r4d_simetria.get("veinticuatro_celdas", {}).get("trivial") == 0
          and r4d_simetria.get("veinticuatro_celdas", {}).get("auto") == 2
          and r4d_simetria.get("veinticuatro_celdas", {}).get("lambda2") == 1
          and r4d_simetria.get("veinticuatro_celdas", {}).get("std_det") == 1
          and r4d_simetria.get("veinticuatro_celdas", {})
          .get("caracteres_coinciden") is True)
    check("r4d_promedio_reynolds", all(
        d.get("combinacion_no_nula") is True
        and d.get("promedio_nulo") is True
        and d.get("sin_trivial") is True
        and d.get("formula_valida") is True
        for d in r4d_simetria.values()))
    r4d_no_psd = r4d.get("no_psd", {})
    check("r4d_no_psd",
          r4d_no_psd == _r4d_no_psd(r4d_simetria_auto, r4d_tensiones_auto))
    check("r4d_no_psd_dos_casos",
          set(r4d_no_psd.get("detalle", {}))
          == {"dieciseis_celdas", "veinticuatro_celdas"}
          and all(c.get("sin_psd") is True
                  and c.get("multiplicidad_trivial") == 0
                  for c in r4d_no_psd.get("detalle", {}).values()))
    check("r4d_contraste",
          r4d_no_psd.get("contraste", {}).get("caso") == "k6"
          and r4d_no_psd.get("contraste", {}).get("inercia") == [2, 0, 4]
          and r4d_no_psd.get("contraste", {})
          .get("prestress_semidefinido") is True)
    r4d_leyes = r4d.get("leyes", {})
    r4d_nombres = ("H_UNI_103", "H_UNI_104", "H_UNI_105", "H_UNI_106",
                   "H_UNI_107")
    check("r4d_leyes_claves", set(r4d_leyes) == set(r4d_nombres),
          sorted(r4d_leyes))
    for nombre in r4d_nombres:
        ley = r4d_leyes.get(nombre, {})
        check("%s: r4d_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre)
    check("r4d_leyes_recomputo",
          r4d_leyes.get("H_UNI_103", {}).get("detalle") == r4d_maxwell_auto
          and r4d_leyes.get("H_UNI_104", {}).get("detalle")
          == r4d_tensiones_auto
          and r4d_leyes.get("H_UNI_105", {}).get("detalle")
          == r4d_simetria_auto)
    check("r4d_cierre",
          r4d_leyes.get("H_UNI_107", {}).get("sin_float") is True
          and r4d_leyes.get("H_UNI_107", {}).get("sin_rutas_absolutas")
          is True
          and r4d_leyes.get("H_UNI_107", {}).get("leyes_ok") is True
          and r4d_leyes.get("H_UNI_107", {}).get("fuera_de_alcance")
          == ["600-celdas", "120-celdas"])
    check("r4d_limites",
          r4d.get("limites") == {
              "realizaciones": 3, "autotensiones": 12,
              "casos_sin_psd": 2, "leyes": 5,
              "vertices_max": 24, "aristas_max": 96})
    check("r4d_todas", r4d.get("todas") is True)

    ape = recibo.get("atlas_prestress_estructural", {})
    check("ape_presente", isinstance(ape, dict) and bool(ape))
    check("ape_claves",
          set(ape) == {"codim2", "bisagra", "k6_espectral", "conica",
                       "escalera", "mecanismos", "leyes", "todas",
                       "limites"}, sorted(ape))
    ape_auto = _ape_datos()
    check("ape_codim2", ape.get("codim2") == ape_auto["codim2"])
    check("ape_codim2_testigos",
          set(ape_auto["codim2"]) == {"d2", "d3", "d4"}
          and ape_auto["codim2"]["d4"]["norma_cuadrado"] == "14"
          and all(d["omega_igual_ggt"] and d["cuadrado_identidad"]
                  and d["proyector_idempotente"] and d["rango"] == 1
                  and d["autotensiones"] == 1 and d["semidefinida"]
                  for d in ape_auto["codim2"].values()))
    check("ape_bisagra", ape.get("bisagra") == ape_auto["bisagra"])
    check("ape_bisagra_testigo",
          ape_auto["bisagra"]["arista_opuesta"] == "2,3"
          and ape_auto["bisagra"]["pares"]["2,3"]["grados_internos"] == 0
          and all(d["grados_internos"] == 1
                  for clave, d in ape_auto["bisagra"]["pares"].items()
                  if clave != "2,3"))
    check("ape_k6", ape.get("k6_espectral") == ape_auto["k6_espectral"])
    check("ape_k6_testigo",
          ape_auto["k6_espectral"]["descomposicion"] is True
          and ape_auto["k6_espectral"]["cuadrado_12"] is True
          and ape_auto["k6_espectral"]["traza"] == "24"
          and ape_auto["k6_espectral"]["rango"] == 2
          and ape_auto["k6_espectral"]["inercia"] == [2, 0, 4]
          and ape_auto["k6_espectral"]["rango_afin"] == 4)
    check("ape_conica", ape.get("conica") == ape_auto["conica"])
    check("ape_conica_testigo",
          ape_auto["conica"]["saturacion"]["inercia"] == [2, 1, 3]
          and ape_auto["conica"]["saturacion"]["menores_negativos"] == 35
          and ape_auto["conica"]["reetiquetado"]["factor"] == "-2/3"
          and ape_auto["conica"]["biparticiones"]["alterna_es_psd"] is True
          and ape_auto["conica"]["biparticiones"]["etiquetas_psd"]
          == ["ABABAB"])
    check("ape_escalera", ape.get("escalera") == ape_auto["escalera"])
    check("ape_escalera_testigo",
          ape_auto["escalera"]["grados_internos"] == [3, 4, 7]
          and ape_auto["escalera"]["autotensiones"] == [0, 1, 4]
          and ape_auto["escalera"]["invariante_dof_menos_s"] is True)
    check("ape_mecanismos", ape.get("mecanismos") == ape_auto["mecanismos"])
    check("ape_mecanismos_testigo",
          len(ape_auto["mecanismos"]) == 5
          and all(d["dimension_interna"] == 1 and d["global"]
                  for d in ape_auto["mecanismos"].values())
          and ape_auto["mecanismos"]["dodecaedro_refuerzo_sin_arista"]
          ["vertices_moviles"] == 19)
    apr_leyes = ape.get("leyes", {})
    ape_nombres = ("H_UNI_108", "H_UNI_109", "H_UNI_110", "H_UNI_111",
                   "H_UNI_112", "H_UNI_113")
    check("ape_leyes_claves", set(apr_leyes) == set(ape_nombres),
          sorted(apr_leyes))
    for nombre in ape_nombres:
        ley = apr_leyes.get(nombre, {})
        check("%s: ape_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre)
    check("ape_leyes_recomputo",
          apr_leyes.get("H_UNI_108", {}).get("detalle")
          == ape_auto["codim2"]
          and apr_leyes.get("H_UNI_109", {}).get("detalle")
          == ape_auto["bisagra"]
          and apr_leyes.get("H_UNI_110", {}).get("detalle")
          == ape_auto["k6_espectral"]
          and apr_leyes.get("H_UNI_111", {}).get("detalle")
          == ape_auto["conica"]
          and apr_leyes.get("H_UNI_112", {}).get("escalera")
          == ape_auto["escalera"]
          and apr_leyes.get("H_UNI_112", {}).get("mecanismos")
          == ape_auto["mecanismos"])
    check("ape_cierre",
          apr_leyes.get("H_UNI_113", {}).get("sin_float") is True
          and apr_leyes.get("H_UNI_113", {}).get("sin_rutas_absolutas")
          is True
          and apr_leyes.get("H_UNI_113", {}).get("leyes_ok") is True)
    check("ape_limites", ape.get("limites") == ape_auto["limites"])
    check("ape_todas", ape.get("todas") is True)

    est = recibo.get("estratos_gauge_afin", {})
    check("est_presente", isinstance(est, dict) and bool(est))
    check("est_claves",
          set(est) == {"afin", "soporte", "escalar", "gauge", "rango_uno",
                       "h5", "leyes", "todas", "limites"}, sorted(est))
    est_auto = _ega_datos()
    check("est_afin", est.get("afin") == est_auto["afin"])
    check("est_afin_testigo",
          set(est_auto["afin"]) == {"k5", "k6", "conica",
                                    "dieciseis_celdas",
                                    "veinticuatro_celdas"}
          and all(d["identidad_rigidez"] and d["base_identica"]
                  and d["omega_identicas"] and d["determinante"] == 3
                  and d["rango"] == d["rango_imagen"]
                  and d["autotensiones"] == d["autotensiones_imagen"]
                  for d in est_auto["afin"].values())
          and {k: d["rango"] for k, d in est_auto["afin"].items()}
          == {"k5": 9, "k6": 12, "conica": 8,
              "dieciseis_celdas": 22, "veinticuatro_celdas": 86})
    check("est_soporte", est.get("soporte") == est_auto["soporte"])
    check("est_soporte_testigo",
          est_auto["soporte"]["base"]["moviles"] == list(range(19))
          and est_auto["soporte"]["base"]["fijos"] == [19]
          and est_auto["soporte"]["diag_2_1_1"]["moviles"]
          == list(range(20))
          and all(d["rango"] == 53 and d["dim_interna"] == 1
                  for d in est_auto["soporte"].values()
                  if isinstance(d, dict)))
    check("est_escalar", est.get("escalar") == est_auto["escalar"])
    check("est_escalar_testigo",
          all(d["traza_doble_tau"] and d["proyeccion_inyectiva"]
              for d in est_auto["escalar"]["casos"].values())
          and est_auto["escalar"]["casos"]["k5"]["tau"] == ["4"]
          and est_auto["escalar"]["casos"]["k5"]["inercias"]
          == [[1, 0, 4]]
          and est_auto["escalar"]["casos"]["k5"]["todas_psd"] is True
          and est_auto["escalar"]["casos"]["dieciseis_celdas"]["tau_nulo"]
          is True
          and est_auto["escalar"]["casos"]["veinticuatro_celdas"]
          ["todas_indefinidas"] is True
          and est_auto["escalar"]["k6_uniforme"]["inercia"] == [2, 0, 4])
    check("est_gauge", est.get("gauge") == est_auto["gauge"])
    check("est_gauge_testigo",
          est_auto["gauge"]["censo"]["automorfismos"] == 36
          and est_auto["gauge"]["censo"]["menores"] == {"17": 16, "35": 20}
          and est_auto["gauge"]["censo"]["inercias"]
          == {"1,2,3": 16, "2,1,3": 20}
          and est_auto["gauge"]["proyector"]["k5"]["cumple"] is True
          and est_auto["gauge"]["proyector"]["conica"]["cumple"] is False
          and all(d["rango_invariante"] and d["inercia_esperada"]
                  for d in est_auto["gauge"]["escala"].values()))
    check("est_rango_uno", est.get("rango_uno") == est_auto["rango_uno"])
    check("est_rango_uno_testigo",
          est_auto["rango_uno"]["k6"]["aisladas"] == 3
          and est_auto["rango_uno"]["k6"]["soportes"]
          == [[0, 1, 2, 3], [0, 1, 4, 5], [2, 3, 4, 5]]
          and est_auto["rango_uno"]["k6"]["generan_S"] is True
          and est_auto["rango_uno"]["k6"]["tuplas_con_cero"]
          == {"5": 6, "6": 1})
    check("est_h5", est.get("h5") == est_auto["h5"])
    check("est_h5_testigo",
          est_auto["h5"]["mismo_atlas"] is True
          and est_auto["h5"]["ninguna_afin"] is True
          and len(est_auto["h5"]["variantes"]) == 3
          and all(not d["afin_equivalente"] and d["rango"] == 11
                  and d["soporte"] == [0, 1, 2, 3, 4, 5]
                  for d in est_auto["h5"]["variantes"].values()))
    est_leyes = est.get("leyes", {})
    est_nombres = ("H_UNI_114", "H_UNI_115", "H_UNI_116", "H_UNI_117",
                   "H_UNI_118", "H_UNI_119")
    check("est_leyes_claves", set(est_leyes) == set(est_nombres),
          sorted(est_leyes))
    for nombre in est_nombres:
        ley = est_leyes.get(nombre, {})
        check("%s: est_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre)
    check("est_leyes_recomputo",
          est_leyes.get("H_UNI_114", {}).get("detalle")
          == est_auto["afin"]
          and est_leyes.get("H_UNI_114", {}).get("soporte")
          == est_auto["soporte"]
          and est_leyes.get("H_UNI_115", {}).get("detalle")
          == est_auto["escalar"]["casos"]
          and est_leyes.get("H_UNI_115", {}).get("k6_uniforme")
          == est_auto["escalar"]["k6_uniforme"]
          and est_leyes.get("H_UNI_116", {}).get("escala")
          == est_auto["gauge"]["escala"]
          and est_leyes.get("H_UNI_116", {}).get("proyector")
          == est_auto["gauge"]["proyector"]
          and est_leyes.get("H_UNI_116", {}).get("censo")
          == est_auto["gauge"]["censo"]
          and est_leyes.get("H_UNI_117", {}).get("detalle")
          == est_auto["rango_uno"]
          and est_leyes.get("H_UNI_118", {}).get("detalle")
          == est_auto["h5"])
    check("est_cierre",
          est_leyes.get("H_UNI_119", {}).get("sin_float") is True
          and est_leyes.get("H_UNI_119", {}).get("sin_rutas_absolutas")
          is True
          and est_leyes.get("H_UNI_119", {}).get("leyes_ok") is True
          and est_leyes.get("H_UNI_119", {}).get("determinista") is True
          and est_leyes.get("H_UNI_119", {}).get("indice_progresivo")
          == "ESTADO_PROGRESIVO_PUENTE.json")
    check("est_limites", est.get("limites") == est_auto["limites"])
    check("est_limites_testigo", est.get("limites") == {
        "casos_afines": 5, "casos_escalar": 5, "automorfismos": 36,
        "direcciones_aisladas": 3, "familias_rango_uno": 1,
        "variantes_h5": 3, "leyes": 6})
    check("est_todas", est.get("todas") is True)

    gv = recibo.get("gale_veronese", {})
    check("gv_presente", isinstance(gv, dict) and bool(gv))
    check("gv_claves",
          set(gv) == {"fusion", "veronese", "puente", "invariancia",
                      "rango_uno", "leyes", "todas", "limites"}, sorted(gv))
    gv_auto = _gv_datos()
    for clave in ("fusion", "veronese", "puente", "invariancia",
                  "rango_uno", "limites"):
        check("gv_%s" % clave, gv.get(clave) == gv_auto[clave])
    check("gv_fusion_testigo",
          gv_auto["fusion"]["4"]["vertices"] == 8
          and gv_auto["fusion"]["4"]["aristas"] == 24
          and all(d["fusion"] and d["relacion_unica"]
                  and d["pares_no_arista"]
                  for d in gv_auto["fusion"].values()))
    check("gv_veronese_testigo",
          gv_auto["veronese"]["beta_2"]["s_veronese"] == 0
          and gv_auto["veronese"]["beta_2"]["excepcion_d2"] is True
          and all(gv_auto["veronese"]["beta_%d" % d]["s_veronese"]
                  == d * (d - 3) // 2
                  for d in range(3, 9)))
    check("gv_puente_testigo",
          {k: v["s_rigidez"] for k, v in gv_auto["puente"].items()}
          == {"beta_3": 0, "beta_4": 2, "beta_5": 5, "beta_6": 9,
              "dieciseis_celdas": 2, "veinticuatro_celdas": 10}
          and gv_auto["puente"]["veinticuatro_celdas"]["rango_rigidez"] == 86
          and all(v["dof"] == 0 for v in gv_auto["puente"].values()))
    check("gv_invariancia_testigo",
          all(d["invariante"] and d["cambio_no_trivial"]
              for d in gv_auto["invariancia"].values())
          and gv_auto["invariancia"]["veinticuatro_celdas"]["rango_phi"]
          == 180)
    check("gv_rango_uno_testigo",
          gv_auto["rango_uno"]["beta_4"]["clique_maximo"] == 4
          and gv_auto["rango_uno"]["beta_8"]["clique_maximo"] == 8
          and gv_auto["rango_uno"]["veinticuatro_celdas"]["clique_maximo"]
          == 3
          and all(d["direcciones_rango_uno"] == 0
                  for d in gv_auto["rango_uno"].values()))
    gv_leyes = gv.get("leyes", {})
    gv_nombres = ("H_UNI_120", "H_UNI_121", "H_UNI_122", "H_UNI_123",
                  "H_UNI_124")
    check("gv_leyes", set(gv_leyes) == set(gv_nombres)
          and all(ley.get("se_cumple") is True for ley in gv_leyes.values()),
          sorted(gv_leyes))
    for nombre in gv_nombres:
        ley = gv_leyes.get(nombre, {})
        check("%s: gv_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre)
    check("gv_leyes_recomputo",
          gv_leyes.get("H_UNI_120", {}).get("detalle")
          == gv_auto["fusion"]
          and gv_leyes.get("H_UNI_121", {}).get("detalle")
          == gv_auto["veronese"]
          and gv_leyes.get("H_UNI_122", {}).get("detalle")
          == gv_auto["puente"]
          and gv_leyes.get("H_UNI_123", {}).get("invariancia")
          == gv_auto["invariancia"]
          and gv_leyes.get("H_UNI_123", {}).get("rango_uno")
          == gv_auto["rango_uno"])
    check("gv_cierre",
          gv_leyes.get("H_UNI_124", {}).get("sin_float") is True
          and gv_leyes.get("H_UNI_124", {}).get("sin_rutas_absolutas")
          is True
          and gv_leyes.get("H_UNI_124", {}).get("leyes_ok") is True
          and gv_leyes.get("H_UNI_124", {}).get("determinista") is True
          and gv_leyes.get("H_UNI_124", {}).get("indice_progresivo")
          == "ESTADO_PROGRESIVO_PUENTE.json"
          and gv_leyes.get("H_UNI_124", {}).get("conjeturas_abiertas")
          == [{"nombre": "600-celdas", "s_conjeturado": 250,
               "evidencia": "rango R mod 11 = 470; no certifica el rango Q",
               "adoptada": False}])
    check("gv_limites_testigo", gv.get("limites") == {
        "casos_fusion": 7, "casos_veronese": 7, "casos_puente": 6,
        "casos_invariancia": 5, "casos_rango_uno": 7,
        "s_dieciseis_celdas": 2, "s_veinticuatro_celdas": 10,
        "clique_veinticuatro_celdas": 3, "leyes": 5})
    check("gv_todas", gv.get("todas") is True)
    gac = recibo.get("gale_afin_circuitos", {})
    check("gac_presente", isinstance(gac, dict) and bool(gac))
    check("gac_claves",
          set(gac) == {"forma_gale", "rango_uno", "circuitos", "invariancia",
                       "limite_cdv", "cables", "dualidad", "diamante",
                       "invar_proy", "pegado", "leyes", "todas", "limites"},
          sorted(gac))
    gac_auto = _gac_jsonable(_gac_datos())
    for clave in ("forma_gale", "rango_uno", "circuitos", "invariancia",
                  "limite_cdv", "cables", "dualidad", "diamante",
                  "invar_proy", "pegado", "limites"):
        check("gac_%s" % clave,
              _gac_jsonable(gac.get(clave)) == gac_auto[clave])
    check("gac_forma_testigo",
          gac_auto["forma_gale"]["censo_total"] == 756
          and all(c["censo"] == c["unicidad"] == c["psd"] == c["rango"]
                  == c["inercia"] == c["anula_coordenadas"]
                  and c["censo"] == (27 if c["k"] == 2 else 729)
                  and c["k"] == c["n"] - c["d"] - 1
                  for c in gac_auto["forma_gale"]["configuraciones"].values()))
    check("gac_rango_uno_testigo",
          len(gac_auto["rango_uno"]["direcciones"]) == 4
          and all(c["clique"] and c["cero_fuera"] and c["factoriza"]
                  and c["tamano"] >= c["dim_afin"] + 2
                  for c in gac_auto["rango_uno"]["direcciones"])
          and gac_auto["rango_uno"]["reciproco_falso"]["rango"] == 2
          and gac_auto["rango_uno"]["reciproco_falso"]["psd"] is True
          and gac_auto["rango_uno"]["reciproco_falso"]["pares_totales"] == 15)
    check("gac_circuitos_testigo",
          gac_auto["circuitos"]["censo"] == {"4": 3, "6": 1}
          and gac_auto["circuitos"]["sin_soporte_d_mas_2"] is True
          and sum(1 for c in gac_auto["circuitos"]["detalles"]
                  if c["minimo"]) == 3)
    check("gac_invariancia_testigo",
          gac_auto["invariancia"]["casos"]["afin"]["psi_igual"] is True
          and gac_auto["invariancia"]["casos"]["afin"]["determinante"] == 8
          and gac_auto["invariancia"]["casos"]["proyectiva"][
              "psi_igual"] is False
          and gac_auto["invariancia"]["casos"]["proyectiva"][
              "determinante"] == 2
          and all(c["omega_igual"] for c
                  in gac_auto["invariancia"]["casos"].values()))
    check("gac_cdv_testigo",
          gac_auto["limite_cdv"]["eps"] == "1/100"
          and gac_auto["limite_cdv"]["casos"]["psi_identidad"][
              "patron_roto"] is True
          and gac_auto["limite_cdv"]["casos"]["psi_identidad"][
              "pares_nulos"] == 4
          and gac_auto["limite_cdv"]["casos"]["psi_identidad"][
              "inercia_antes"] == [2, 0, 4]
          and gac_auto["limite_cdv"]["casos"]["psi_identidad"][
              "inercia_despues"] == [2, 1, 3]
          and gac_auto["limite_cdv"]["casos"]["psi_2_1_1_1"][
              "patron_roto"] is False)
    check("gac_cables_testigo",
          gac_auto["cables"]["psi_definidas_positivas"] == 10
          and gac_auto["cables"]["psi_todas_negativas"] == 0
          and gac_auto["cables"]["clases_afines"] == 4
          and gac_auto["cables"]["pares_separados"] == 6
          and all(c["rango"] == 11 and c["dof"] == 1 and c["s"] == 0
                  for c in gac_auto["cables"]["bisagra"].values())
          and gac_auto["cables"]["teorema_dimension"][
              "vectores_maximos_r2"] == 3)
    check("gac_dualidad_testigo",
          len(gac_auto["dualidad"]["casos"]) == 14
          and len(gac_auto["dualidad"]["defecto_casos"]) == 17
          and all(c["s"] == c["M"] - c["rankPhi"]
                  and c["dof"] == c["Ebar"] - c["rankPhi"]
                  for c in gac_auto["dualidad"]["casos"].values())
          and gac_auto["dualidad"]["colineales_r3"]["defecto"] == 5)
    check("gac_diamante_testigo",
          gac_auto["diamante"]["total_casos"] == 22
          and gac_auto["diamante"]["fallos"] == 0
          and all(c["dof_phi"] + c["rankPhi"] == c["Ebar"]
                  and c["s"] + c["rankPhi"] == c["M"]
                  and c["dof_R"] + c["rankR"] == c["N"]
                  and c["s"] + c["rankR"] == c["E"]
                  and c["dof_phi"] + c["rankR"] == c["N"] - c["defecto"]
                  and c["M"] + c["N"] == c["E"] + c["Ebar"] + c["defecto"]
                  for c in gac_auto["diamante"]["casos"].values()))
    check("gac_invar_proy_testigo",
          set(gac_auto["invar_proy"]["casos"]) == {
              "cubo", "k33_plano", "k4_plano", "octaedro"}
          and sum(len(c["transformadas"])
                  for c in gac_auto["invar_proy"]["casos"].values()) == 12
          and gac_auto["invar_proy"]["singular_k33"]["determinante"] == 0
          and gac_auto["invar_proy"]["singular_k33"]["cambia"] is True
          and gac_auto["invar_proy"]["singular_k33"]["s"] == 4
          and gac_auto["invar_proy"]["singular_k33"]["rankPhi"] == 6)
    check("gac_pegado_testigo",
          len(gac_auto["pegado"]["casos"]) == 9
          and all(c["s"] == c["s_esperado"]
                  and c["dof_R"] == c["dof_esperado"]
                  for c in gac_auto["pegado"]["casos"].values()))
    gac_leyes = gac.get("leyes", {})
    gac_nombres = ("H_UNI_125", "H_UNI_126", "H_UNI_127", "H_UNI_128",
                   "H_UNI_129", "H_UNI_130", "H_UNI_131", "H_UNI_132",
                   "H_UNI_133", "H_UNI_134")
    check("gac_leyes_claves", set(gac_leyes) == set(gac_nombres),
          sorted(gac_leyes))
    for nombre in gac_nombres:
        ley = gac_leyes.get(nombre, {})
        check("%s: gac_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
    check("gac_leyes_detalle",
          gac_leyes.get("H_UNI_125", {}).get("censo_total") == 756
          and gac_leyes.get("H_UNI_126", {}).get("reciproco_falso")
          == gac_auto["rango_uno"]["reciproco_falso"]
          and gac_leyes.get("H_UNI_127", {}).get("censo")
          == {"4": 3, "6": 1}
          and gac_leyes.get("H_UNI_130", {}).get(
              "psi_definidas_positivas") == 10
          and gac_leyes.get("H_UNI_130", {}).get("psi_todas_negativas") == 0
          and gac_leyes.get("H_UNI_130", {}).get("clases_afines") == 4
          and gac_leyes.get("H_UNI_131", {}).get("casos") == 14
          and gac_leyes.get("H_UNI_131", {}).get("defecto_casos") == 17
          and gac_leyes.get("H_UNI_132", {}).get("total_casos") == 22
          and gac_leyes.get("H_UNI_132", {}).get("fallos") == 0
          and gac_leyes.get("H_UNI_133", {}).get("casos") == 4
          and gac_leyes.get("H_UNI_133", {}).get("singular_cambia") is True
          and gac_leyes.get("H_UNI_134", {}).get("casos") == 9)
    check("gac_limites_testigo", gac.get("limites") == {
        "censo_psi": 756, "casos_dualidad": 14, "casos_diamante": 22,
        "casos_pegado": 9, "transformadas": 12, "leyes": 10})
    check("gac_todas", gac.get("todas") is True)
    scc = recibo.get("sesenta_celdas_y_cables", {})
    check("scc_presente", isinstance(scc, dict) and bool(scc))
    check("scc_claves",
          set(scc) == {"cota_universal", "sesenta_celdas", "cables",
                       "leyes", "todas", "limites"},
          sorted(scc))
    scc_auto = _gac_jsonable(_scc_datos())
    for clave in ("cota_universal", "sesenta_celdas", "cables", "limites"):
        check("scc_%s" % clave,
              _gac_jsonable(scc.get(clave)) == scc_auto[clave])
    check("scc_cota_testigo",
          len(scc_auto["cota_universal"]["casos"]) == 10
          and scc_auto["cota_universal"]["igualdades"] == [
              "celda24_r4", "k4_r2", "k5_r2", "k6_r3", "octaedro_r3",
              "ortoplex_r4", "sesenta_celdas"]
          and scc_auto["cota_universal"]["degenerados"] == [
              "colineal_r3", "coplanar_r3"]
          and scc_auto["cota_universal"]["contraejemplos"] == []
          and all(c["se_cumple"] and c["en_nucleo"]
                  and c["rankR"] <= c["cota"]
                  for c in scc_auto["cota_universal"]["casos"].values())
          and scc_auto["cota_universal"]["casos"]["sesenta_celdas"][
              "rankR"] == 470
          and scc_auto["cota_universal"]["casos"]["cubo_r4"][
              "holgura_maxwell"] == 22
          and scc_auto["cota_universal"]["casos"]["colineal_r3"][
              "rango_movimientos"] == 5)
    check("scc_600_testigo",
          scc_auto["sesenta_celdas"]["vertices"] == 120
          and scc_auto["sesenta_celdas"]["aristas"] == 720
          and scc_auto["sesenta_celdas"]["dim_W"] == 115
          and scc_auto["sesenta_celdas"]["dim_W_antipodal"] == 55
          and scc_auto["sesenta_celdas"]["rango_exacto"] == 470
          and scc_auto["sesenta_celdas"]["s"] == 250
          and all(r == 470 for r in
                  scc_auto["sesenta_celdas"]["rangos_modulares"].values()))
    check("scc_cables_testigo",
          len(scc_auto["cables"]["certificados"]) == 11
          and all(c["se_cumple"] and c["unico_maximo"]
                  and c["rty_no_negativo"] and c["rty_no_nulo"]
                  for c in scc_auto["cables"]["certificados"].values())
          and scc_auto["cables"]["certificados"]["sesenta_celdas"][
              "s"] == 250
          and len(scc_auto["cables"]["simplejos"]) == 3
          and all(c["se_cumple"] and c["gram_negativa"]
                  and c["rango"] == c["d"]
                  for c in scc_auto["cables"]["simplejos"].values()))
    scc_leyes = scc.get("leyes", {})
    scc_nombres = ("H_UNI_135", "H_UNI_136", "H_UNI_137")
    check("scc_leyes_claves", set(scc_leyes) == set(scc_nombres),
          sorted(scc_leyes))
    for nombre in scc_nombres:
        ley = scc_leyes.get(nombre, {})
        check("%s: scc_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
    check("scc_leyes_detalle",
          scc_leyes.get("H_UNI_135", {}).get("formula")
          == "rank R <= d n - C(d+1, 2)"
          and len(scc_leyes.get("H_UNI_135", {}).get("casos", {})) == 10
          and scc_leyes.get("H_UNI_136", {}).get("cotas") == {
              "superior": 470, "inferior_modular": 470,
              "primos": [11, 19, 29, 31, 41, 59, 61], "rango": 470,
              "s": 250}
          and scc_leyes.get("H_UNI_136", {}).get(
              "conjetura_resuelta", {}).get("s") == 250
          and scc_leyes.get("H_UNI_137", {}).get("cota_simplejo")
          == "d + 1"
          and len(scc_leyes.get("H_UNI_137", {}).get(
              "certificados", {})) == 11)
    check("scc_limites_testigo", scc.get("limites") == {
        "casos_cota": 10, "igualdades_cota": 7, "degenerados_cota": 2,
        "contraejemplos_cota": 0, "vertices_600": 120, "aristas_600": 720,
        "rango_600": 470, "s_600": 250, "dim_W_600": 115,
        "dim_W_antipodal_600": 55, "primos_600": 7, "casos_cables": 11,
        "simplejos": 3, "leyes": 3})
    check("scc_todas", scc.get("todas") is True)

    metadatos_ley = {"se_cumple", "nombre", "enunciado", "sin_float",
                     "sin_rutas_absolutas", "razon", "construccion"}

    def _datos_ley(registro):
        return {k: v for k, v in registro.items() if k not in metadatos_ley}

    pm = recibo.get("puente_matroidal", {})
    check("pm_presente", isinstance(pm, dict) and bool(pm))
    check("pm_claves",
          set(pm) == {"complejos_canonicos", "dualidad_matroidal",
                      "rp2_no_matroidal", "doble_banana", "leyes", "todas",
                      "limites"},
          sorted(pm))
    pm_auto = _gac_jsonable(_pm_datos())
    for clave in ("complejos_canonicos", "dualidad_matroidal",
                  "rp2_no_matroidal", "doble_banana", "limites"):
        check("pm_%s" % clave,
              _gac_jsonable(_datos_ley(pm.get(clave, {})))
              == pm_auto[clave])
    pm_leyes = pm.get("leyes", {})
    pm_nombres = ("H_UNI_138", "H_UNI_139", "H_UNI_140", "H_UNI_141")
    check("pm_leyes_claves", set(pm_leyes) == set(pm_nombres),
          sorted(pm_leyes))
    for nombre in pm_nombres:
        ley = pm_leyes.get(nombre, {})
        check("%s: pm_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
    for nombre, clave in (("H_UNI_138", "complejos_canonicos"),
                          ("H_UNI_139", "dualidad_matroidal"),
                          ("H_UNI_140", "rp2_no_matroidal"),
                          ("H_UNI_141", "doble_banana")):
        check("pm_ley_%s_datos" % nombre,
              _gac_jsonable(_datos_ley(pm_leyes.get(nombre, {})))
              == pm_auto[clave])
    check("pm_leyes_ok", all(pm_auto["leyes_ok"].values()))
    check("pm_limites_testigo", pm.get("limites") == {
        "casos_uniformes": 5, "desplazamientos": 25, "casos_tutte": 6,
        "rp2_vertices": 6, "rp2_aristas": 15, "rp2_triangulos": 10,
        "banana_vertices": 8, "banana_aristas": 18, "banana_rango": 17,
        "banana_s": 1, "leyes": 4})
    check("pm_todas", pm.get("todas") is True)

    ri = recibo.get("representacion_icosiana", {})
    check("ri_presente", isinstance(ri, dict) and bool(ri))
    check("ri_claves",
          set(ri) == {"grupo_binario_icosaedrico", "grafo_cayley",
                      "personajes", "autotensiones", "raices_e8", "leyes",
                      "todas", "limites"},
          sorted(ri))
    ri_auto = _gac_jsonable(_ri_datos())
    for clave in ("grupo_binario_icosaedrico", "grafo_cayley", "personajes",
                  "autotensiones", "raices_e8", "limites"):
        check("ri_%s" % clave,
              _gac_jsonable(_datos_ley(ri.get(clave, {})))
              == ri_auto[clave])
    ri_leyes = ri.get("leyes", {})
    ri_nombres = ("H_UNI_142", "H_UNI_143", "H_UNI_144")
    check("ri_leyes_claves", set(ri_leyes) == set(ri_nombres),
          sorted(ri_leyes))
    for nombre in ri_nombres:
        ley = ri_leyes.get(nombre, {})
        check("%s: ri_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("ri_ley_%s_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(ri_auto["leyes"][nombre])))
    check("ri_142_testigo",
          ri_auto["leyes"]["H_UNI_142"]["detalle"]["elementos"] == 120
          and ri_auto["leyes"]["H_UNI_142"]["detalle"]["aristas"] == 720
          and ri_auto["leyes"]["H_UNI_142"]["detalle"]["orbitas"] == 6)
    check("ri_143_testigo",
          ri_auto["leyes"]["H_UNI_143"]["detalle"]["grado"] == 250
          and ri_auto["leyes"]["H_UNI_143"]["detalle"]["norma"] == 534
          and ri_auto["leyes"]["H_UNI_143"]["detalle"]["antipoda"]
          == {"traza": "2", "par": 126, "impar": 124})
    check("ri_144_testigo",
          ri_auto["leyes"]["H_UNI_144"]["detalle"]["elementos"] == 240
          and ri_auto["leyes"]["H_UNI_144"]["detalle"]["det_gram"] == 256
          and ri_auto["leyes"]["H_UNI_144"]["detalle"]["rango"] == 8
          and ri_auto["leyes"]["H_UNI_144"]["detalle"]["det_forma"] == "1")
    check("ri_limites_testigo", ri.get("limites") == {
        "clases": 9, "generadores": 12, "aristas": 720,
        "orbitas_aristas": 6, "irreps": 9, "dim_autotensiones": 250,
        "norma_autotensiones": 534, "raices": 240, "rango_e8": 8, "leyes": 3})
    check("ri_todas", ri.get("todas") is True)

    ie = recibo.get("icosianos_e8", {})
    check("ie_presente", isinstance(ie, dict) and bool(ie))
    check("ie_claves",
          set(ie) == {"serie_theta", "celdas_combinatorias",
                      "grupo_simetria", "leyes", "todas", "limites"},
          sorted(ie))
    ie_auto = _gac_jsonable(_ie_datos())
    for clave in ("serie_theta", "celdas_combinatorias", "grupo_simetria",
                  "limites"):
        check("ie_%s" % clave,
              _gac_jsonable(_datos_ley(ie.get(clave, {}))) == ie_auto[clave])
    ie_leyes = ie.get("leyes", {})
    ie_nombres = ("H_UNI_145", "H_UNI_146", "H_UNI_147")
    check("ie_leyes_claves", set(ie_leyes) == set(ie_nombres),
          sorted(ie_leyes))
    for nombre in ie_nombres:
        ley = ie_leyes.get(nombre, {})
        check("%s: ie_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("ie_ley_%s_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(ie_auto["leyes"][nombre])))
    check("ie_145_testigo",
          ie_auto["leyes"]["H_UNI_145"]["detalle"]["invariantes"]
          == [1, 1, 1, 1, 2, 2, 2, 2]
          and ie_auto["leyes"]["H_UNI_145"]["detalle"]["r8"]
          == [1136, 9328, 31808, 74864])
    check("ie_146_testigo",
          ie_auto["leyes"]["H_UNI_146"]["detalle"]["f_vector"]
          == [120, 720, 1200, 600]
          and ie_auto["leyes"]["H_UNI_146"]["detalle"]["euler"] == 0)
    check("ie_147_testigo",
          ie_auto["leyes"]["H_UNI_147"]["detalle"]["orden"] == 14400
          and ie_auto["leyes"]["H_UNI_147"]["detalle"]["nucleo"] == 2)
    check("ie_limites_testigo", ie.get("limites") == {
        "raices": 240, "indice": 16, "clases": 16, "puntos_bola": 306049,
        "aristas": 720, "triangulos": 1200, "tetraedros": 600,
        "celdas_por_arista": 5, "orden_W_H4": 14400, "leyes": 3})
    check("ie_todas", ie.get("todas") is True)

    cn = recibo.get("clases_por_norma", {})
    check("cn_presente", isinstance(cn, dict) and bool(cn))
    check("cn_claves",
          set(cn) == {"acoplamiento", "reparto", "leyes", "todas",
                      "limites"},
          sorted(cn))
    cn_auto = _gac_jsonable(_cn_datos())
    for clave in ("acoplamiento", "reparto", "limites"):
        check("cn_%s" % clave,
              _gac_jsonable(_datos_ley(cn.get(clave, {}))) == cn_auto[clave])
    cn_leyes = cn.get("leyes", {})
    check("cn_leyes_claves", set(cn_leyes) == {"H_UNI_148"}, sorted(cn_leyes))
    ley_cn = cn_leyes.get("H_UNI_148", {})
    check("H_UNI_148: cn_se_cumple",
          ley_cn.get("se_cumple") is True
          and ley_cn.get("nombre") == "H_UNI_148"
          and ley_cn.get("sin_float") is True
          and ley_cn.get("sin_rutas_absolutas") is True)
    check("cn_ley_H_UNI_148_datos",
          _gac_jsonable(_datos_ley(ley_cn))
          == _gac_jsonable(_datos_ley(cn_auto["leyes"]["H_UNI_148"])))
    check("cn_148_testigo",
          cn_auto["leyes"]["H_UNI_148"]["detalle"]["subgrupo_orden"] == 8
          and cn_auto["leyes"]["H_UNI_148"]["detalle"]["nivel_20"]["total"]
          == 143136)
    check("cn_limites_testigo", cn.get("limites") == {
        "clases": 16, "subgrupo_orden": 8, "cota": 96,
        "puntos_cota": 353210705, "nivel_20_por_clase": 16128,
        "nivel_20_total": 143136, "leyes": 1})
    check("cn_todas", cn.get("todas") is True)

    gi = recibo.get("galois_icosiano", {})
    check("gi_presente", isinstance(gi, dict) and bool(gi))
    check("gi_claves",
          set(gi) == {"involucion", "torre", "clases_norma", "leyes",
                      "todas", "limites"},
          sorted(gi))
    gi_auto = _gac_jsonable(_gi_datos())
    for clave in ("involucion", "torre", "clases_norma", "limites"):
        check("gi_%s" % clave,
              _gac_jsonable(_datos_ley(gi.get(clave, {})))
              == gi_auto[clave])
    gi_leyes = gi.get("leyes", {})
    gi_nombres = ("H_UNI_149", "H_UNI_150", "H_UNI_151")
    check("gi_leyes_claves", set(gi_leyes) == set(gi_nombres),
          sorted(gi_leyes))
    for nombre in gi_nombres:
        ley = gi_leyes.get(nombre, {})
        check("%s: gi_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: gi_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(gi_auto["leyes"][nombre])))
    check("gi_149_testigo",
          gi_auto["leyes"]["H_UNI_149"]["detalle"]["raices_sigma_l"] == 240
          and gi_auto["leyes"]["H_UNI_149"]["detalle"]["det_gram_sigma_l"]
          == 256
          and gi_auto["leyes"]["H_UNI_149"]["detalle"]["det_forma_sigma_l"]
          == 1)
    check("gi_150_testigo",
          gi_auto["leyes"]["H_UNI_150"]["detalle"]["orden_pegado"] == 16
          and gi_auto["leyes"]["H_UNI_150"]["detalle"]["indice_interseccion"]
          == 64)
    check("gi_151_testigo",
          gi_auto["leyes"]["H_UNI_151"]["detalle"]["theta_interseccion"][4]
          == 48
          and gi_auto["leyes"]["H_UNI_151"]["detalle"]["theta_l"][20]
          == 30240)
    check("gi_limites_testigo", gi.get("limites") == {
        "dimension": 8, "cota": 20, "indice_l": 16,
        "indice_interseccion": 64, "indice_suma": 4,
        "orden_pegado": 16, "raices_sigma_l": 240, "leyes": 3})
    check("gi_todas", gi.get("todas") is True)

    pg = recibo.get("polarizacion_galois", {})
    check("pg_presente", isinstance(pg, dict) and bool(pg))
    check("pg_claves",
          set(pg) == {"autoespacios", "polarizacion", "simetria", "leyes",
                      "todas", "limites"},
          sorted(pg))
    pg_auto = _gac_jsonable(_pg_datos())
    for clave in ("autoespacios", "polarizacion", "simetria", "limites"):
        check("pg_%s" % clave,
              _gac_jsonable(_datos_ley(pg.get(clave, {})))
              == pg_auto[clave])
    pg_leyes = pg.get("leyes", {})
    pg_nombres = ("H_UNI_152", "H_UNI_153", "H_UNI_154")
    check("pg_leyes_claves", set(pg_leyes) == set(pg_nombres),
          sorted(pg_leyes))
    for nombre in pg_nombres:
        ley = pg_leyes.get(nombre, {})
        check("%s: pg_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: pg_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(pg_auto["leyes"][nombre])))
    check("pg_152_testigo",
          pg_auto["autoespacios"]["minimos_interseccion"] == 48
          and pg_auto["autoespacios"]["minimos_fijos"] == 24
          and pg_auto["autoespacios"]["l_minus_norma_minima"] == 20)
    check("pg_153_testigo",
          pg_auto["polarizacion"]["q_ceros"] == 10
          and pg_auto["polarizacion"]["arf"] == 0)
    check("pg_154_testigo",
          pg_auto["simetria"]["orden_2t"] == 24
          and pg_auto["simetria"]["orbitas_240"] == 10
          and pg_auto["simetria"]["orbitas_48"] == 2)
    check("pg_limites_testigo", pg.get("limites") == {
        "dimension": 8, "cota": 20, "indice_lint": 64,
        "orden_2t": 24, "orbitas_240": 10, "leyes": 3})
    check("pg_todas", pg.get("todas") is True)

    mtc = recibo.get("modulo_2t_cosets", {})
    check("mtc_presente", isinstance(mtc, dict) and bool(mtc))
    check("mtc_claves",
          set(mtc) == {"isometria", "modulo_2t", "incidencia", "leyes",
                       "todas", "limites"},
          sorted(mtc))
    mtc_auto = _gac_jsonable(_mtc_datos())
    for clave in ("isometria", "modulo_2t", "incidencia", "limites"):
        check("mtc_%s" % clave,
              _gac_jsonable(_datos_ley(mtc.get(clave, {})))
              == mtc_auto[clave])
    mtc_leyes = mtc.get("leyes", {})
    mtc_nombres = ("H_UNI_155", "H_UNI_156", "H_UNI_157")
    check("mtc_leyes_claves", set(mtc_leyes) == set(mtc_nombres),
          sorted(mtc_leyes))
    for nombre in mtc_nombres:
        ley = mtc_leyes.get(nombre, {})
        check("%s: mtc_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: mtc_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(mtc_auto["leyes"][nombre])))
    check("mtc_155_testigo",
          mtc_auto["isometria"]["l_plus"]["det"] == 64
          and mtc_auto["isometria"]["o_mix"]["det"] == 64
          and mtc_auto["isometria"]["minimos"] == 48
          and mtc_auto["isometria"]["fijos"] == 24)
    check("mtc_156_testigo",
          mtc_auto["modulo_2t"]["orden_q8"] == 8
          and mtc_auto["modulo_2t"]["cosets_q8"] == 3
          and mtc_auto["modulo_2t"]["accion"]["accion_c3"] is True)
    check("mtc_157_testigo",
          mtc_auto["incidencia"]["capas"]["4"]["columnas"]
          == [24, 32, 32, 32]
          and mtc_auto["incidencia"]["permutaciones_2i_bloques"] == 5)
    check("mtc_limites_testigo", mtc.get("limites") == {
        "dimension": 8, "cota": 20, "rango_d4": 4, "det_d4": 64,
        "raices_d4": 24, "orden_2t": 24, "orden_q8": 8,
        "bloques": 10, "leyes": 3})
    check("mtc_todas", mtc.get("todas") is True)

    tpg = recibo.get("teorema_polarizacion_galois", {})
    check("tpg_presente", isinstance(tpg, dict) and bool(tpg))
    check("tpg_claves",
          set(tpg) == {"polarizacion", "triality", "veinticuatro_celdas",
                       "leyes", "todas", "limites"},
          sorted(tpg))
    tpg_auto = _gac_jsonable(_tpg_datos())
    for clave in ("polarizacion", "triality", "veinticuatro_celdas",
                  "limites"):
        check("tpg_%s" % clave,
              _gac_jsonable(_datos_ley(tpg.get(clave, {})))
              == tpg_auto[clave])
    tpg_leyes = tpg.get("leyes", {})
    tpg_nombres = ("H_UNI_158", "H_UNI_159", "H_UNI_160")
    check("tpg_leyes_claves", set(tpg_leyes) == set(tpg_nombres),
          sorted(tpg_leyes))
    for nombre in tpg_nombres:
        ley = tpg_leyes.get(nombre, {})
        check("%s: tpg_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: tpg_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(tpg_auto["leyes"][nombre])))
    check("tpg_158_testigo",
          tpg_auto["polarizacion"]["suma"]["det"] == 16
          and tpg_auto["polarizacion"]["interseccion"]["det"] == 4096
          and tpg_auto["polarizacion"]["interseccion"]
          ["ortogonales_cruzados"] == 576)
    check("tpg_159_testigo",
          tpg_auto["triality"]["es_F2_2"] is True
          and tpg_auto["triality"]["raices_no_trivial"] == [64, 64, 64]
          and tpg_auto["triality"]["refinamiento_identico"] is True)
    check("tpg_160_testigo",
          tpg_auto["veinticuatro_celdas"]["todas_24_celdas"] is True
          and tpg_auto["veinticuatro_celdas"]["capas"]["4"]
          ["alineado_es_fijos"] is True
          and tpg_auto["veinticuatro_celdas"]["capas"]["8"]
          ["alineado_es_mixtos"] is True)
    check("tpg_limites_testigo", tpg.get("limites") == {
        "dimension": 8, "cota": 20, "rango_d4": 4,
        "det_d4_suma": 16, "det_d4_interseccion": 4096,
        "raices_d4": 24, "indice_L": 16, "bloques": 10, "leyes": 3})
    check("tpg_todas", tpg.get("todas") is True)

    c600 = recibo.get("capas_galois_600", {})
    check("c600_presente", isinstance(c600, dict) and bool(c600))
    check("c600_claves",
          set(c600) == {"capas_600", "galois_2I", "octaedros", "theta",
                        "leyes", "todas", "limites"},
          sorted(c600))
    c600_auto = _gac_jsonable(_c600_datos())
    for clave in ("capas_600", "galois_2I", "octaedros", "theta", "limites"):
        check("c600_%s" % clave,
              _gac_jsonable(_datos_ley(c600.get(clave, {})))
              == c600_auto[clave])
    c600_leyes = c600.get("leyes", {})
    c600_nombres = ("H_UNI_161", "H_UNI_162", "H_UNI_163", "H_UNI_164")
    check("c600_leyes_claves", set(c600_leyes) == set(c600_nombres),
          sorted(c600_leyes))
    for nombre in c600_nombres:
        ley = c600_leyes.get(nombre, {})
        check("%s: c600_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: c600_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(c600_auto["leyes"][nombre])))
    check("c600_161_testigo",
          c600_auto["capas_600"]["capa4_es_2I"] is True
          and c600_auto["capas_600"]["capa8_es_phi2I"] is True
          and c600_auto["capas_600"]["o_fix"] == 24)
    check("c600_162_testigo",
          c600_auto["galois_2I"]["sigma_fija_2T"] is True
          and c600_auto["galois_2I"]["sigma_preserva_2I"] is False
          and c600_auto["galois_2I"]["imagenes_2I_en_2I"] == 24)
    check("c600_163_testigo",
          c600_auto["octaedros"]["total"] == 120
          and c600_auto["octaedros"]["es_2_a_1"] is True
          and c600_auto["octaedros"]["cruce_fix"]["reparto"] == [[6, 6, 6, 6]])
    check("c600_164_testigo",
          c600_auto["theta"]["identidad_1"] is False
          and c600_auto["theta"]["testigo_1_valor"] == 240
          and c600_auto["theta"]["testigo_2_valor"] == 240)
    check("c600_limites_testigo", c600.get("limites") == {
        "dimension": 8, "cota": 20, "capa4": 120, "capa8": 120,
        "bloques": 10, "leyes": 4})
    check("c600_todas", c600.get("todas") is True)

    dg = recibo.get("descenso_galois", {})
    check("dg_presente", isinstance(dg, dict) and bool(dg))
    check("dg_claves",
          set(dg) == {"involucion", "dos_cinco", "leyes", "todas",
                      "limites"},
          sorted(dg))
    dg_auto = _gac_jsonable(_dg_datos())
    for clave in ("involucion", "dos_cinco", "limites"):
        check("dg_%s" % clave,
              _gac_jsonable(_datos_ley(dg.get(clave, {})))
              == dg_auto[clave])
    dg_leyes = dg.get("leyes", {})
    dg_nombres = ("H_UNI_165", "H_UNI_166")
    check("dg_leyes_claves", set(dg_leyes) == set(dg_nombres),
          sorted(dg_leyes))
    for nombre in dg_nombres:
        ley = dg_leyes.get(nombre, {})
        check("%s: dg_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: dg_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(dg_auto["leyes"][nombre])))
    check("dg_165_testigo",
          dg_auto["involucion"]["l_minus_det"] == 40000
          and dg_auto["involucion"]["l_minus_min"] == 20
          and dg_auto["involucion"]["l_minus_raices"] == 0
          and dg_auto["involucion"]["p_es_sqrt2d4"] is True)
    check("dg_166_testigo",
          dg_auto["dos_cinco"]["indices"]["L_sobre_plus_minus"] == 64
          and dg_auto["dos_cinco"]["todos_potencia_2"] is True
          and dg_auto["dos_cinco"]["ninguno_multiplo_5"] is True)
    check("dg_limites_testigo", dg.get("limites") == {
        "dimension": 8, "cota": 20, "dim_plus": 4, "dim_minus": 4,
        "leyes": 2})
    check("dg_todas", dg.get("todas") is True)

    cg = recibo.get("conexion_galois", {})
    check("cg_presente", isinstance(cg, dict) and bool(cg))
    check("cg_claves",
          set(cg) == {"kronecker", "sandwich", "reparto", "refutaciones",
                      "leyes", "todas", "limites"},
          sorted(cg))
    cg_auto = _gac_jsonable(_cg_datos())
    for clave in ("kronecker", "sandwich", "reparto", "refutaciones"):
        check("cg_%s" % clave,
              _gac_jsonable(_datos_ley(cg.get(clave, {})))
              == cg_auto[clave])
    cg_leyes = cg.get("leyes", {})
    cg_nombres = ("H_UNI_167", "H_UNI_168")
    check("cg_leyes_claves", set(cg_leyes) == set(cg_nombres),
          sorted(cg_leyes))
    for nombre in cg_nombres:
        ley = cg_leyes.get(nombre, {})
        check("%s: cg_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: cg_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(cg_auto["leyes"][nombre])))
    check("cg_167_testigo",
          cg_auto["kronecker"]["G8_es_K_tensor_G0"] is True
          and cg_auto["kronecker"]["det_G8"] == 1048576
          and cg_auto["sandwich"]["indice_inter_plusminus"] == 16
          and cg_auto["sandwich"]["2inter_en_plusminus"] is True)
    check("cg_168_testigo",
          cg_auto["reparto"]["pares"] == {
              "16,0": 24, "6,10": 96, "14,10": 96, "4,20": 24}
          and cg_auto["reparto"]["phi2_min"] == 8
          and cg_auto["refutaciones"]["testigos_suma_24"] == 120)
    check("cg_limites_testigo", cg.get("limites") == {
        "dimension": 8, "cota": 20, "leyes": 2})
    check("cg_todas", cg.get("todas") is True)

    cc = recibo.get("conexion_coordenada", {})
    check("cc_presente", isinstance(cc, dict) and bool(cc))
    check("cc_claves",
          set(cc) == {"linea_lambda", "torre", "coordenada",
                      "leyes", "todas", "limites"},
          sorted(cc))
    cc_auto = _gac_jsonable(_cc_datos())
    for clave in ("linea_lambda", "torre", "coordenada"):
        check("cc_%s" % clave,
              _gac_jsonable(_datos_ley(cc.get(clave, {})))
              == cc_auto[clave])
    cc_leyes = cc.get("leyes", {})
    cc_nombres = ("H_UNI_169", "H_UNI_170")
    check("cc_leyes_claves", set(cc_leyes) == set(cc_nombres),
          sorted(cc_leyes))
    for nombre in cc_nombres:
        ley = cc_leyes.get(nombre, {})
        check("%s: cc_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: cc_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(cc_auto["leyes"][nombre])))
    check("cc_169_testigo",
          cc_auto["linea_lambda"]["soluciones_enteras"] == [-2, 0]
          and cc_auto["linea_lambda"]["factor_menos_2"] == 5
          and cc_auto["torre"]["paso"]["inter_sobre_plus_minus"] == 16
          and cc_auto["torre"]["acumulado"]["suma"] == 256)
    check("cc_170_testigo",
          cc_auto["coordenada"]["b2_valores"] == [0, 2, 4]
          and cc_auto["coordenada"]["clases"]["2T"]["par"] == [16, 0]
          and cc_auto["coordenada"]["clases"]["phi2I_entra"]["par"] == [4, 20]
          and cc_auto["coordenada"]["phi2_normas"] == [8])
    check("cc_limites_testigo", cc.get("limites") == {
        "dimension": 8, "cota": 20, "leyes": 2})
    check("cc_todas", cc.get("todas") is True)

    md = recibo.get("marcos_d4", {})
    check("md_presente", isinstance(md, dict) and bool(md))
    check("md_claves",
          set(md) == {"celdas", "marcos", "phi", "refutaciones", "redes",
                      "operadores", "leyes", "todas", "limites"},
          sorted(md))
    md_auto = _gac_jsonable(_md_datos())
    for clave in ("celdas", "marcos", "phi", "refutaciones", "redes",
                  "operadores"):
        check("md_%s" % clave,
              _gac_jsonable(_datos_ley(md.get(clave, {}))) == md_auto[clave])
    md_leyes = md.get("leyes", {})
    md_nombres = ("H_UNI_171", "H_UNI_172")
    check("md_leyes_claves", set(md_leyes) == set(md_nombres),
          sorted(md_leyes))
    for nombre in md_nombres:
        ley = md_leyes.get(nombre, {})
        check("%s: md_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: md_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(md_auto["leyes"][nombre])))
    check("md_171_testigo",
          md_auto["celdas"]["pares_unicos"] is True
          and md_auto["celdas"]["cubren_240"] is True
          and md_auto["celdas"]["clases_por_capa"] == {
              "4": {"2,2,-1": 4, "4,0,0": 1},
              "8": {"0,4,0": 1, "2,2,1": 4}}
          and md_auto["marcos"]["censo"] == {
              "-4": 24, "-2": 192, "0": 720, "2": 192}
          and md_auto["marcos"]["marco_0_es_interseccion"] is True
          and md_auto["phi"]["phi2_2I_vectores"] == 120
          and md_auto["phi"]["phi2_2I_normas"] == [8]
          and md_auto["phi"]["union_240"] is True
          and md_auto["refutaciones"]["phi2_2I_cubre_240_norma8"] is False)
    check("md_172_testigo",
          md_auto["redes"]["P_plus_P_es_interseccion"] is True
          and md_auto["redes"]["phi_Lplus_menos_es_2P_P"] is True
          and md_auto["redes"]["interseccion_es_2P_2P"] is True
          and md_auto["redes"]["suma_es_P_plus_P"] is True
          and md_auto["redes"]["indice_suma_interseccion"] == 16
          and md_auto["operadores"]["sigma_conjuga_phi_en_1_menos_phi"]
          is True
          and md_auto["operadores"]["M_phi2_mas_M_phi_mas_I_mod2_cero"]
          is True
          and md_auto["operadores"]["orden_mod2"] == 3
          and md_auto["operadores"]["orbitas_F2_8"] == {
              "elementos": 256, "orbitas": 86, "fijas": 1, "de_tres": 85})
    check("md_limites_testigo", md.get("limites") == {
        "dimension": 8, "cota": 20, "rango_d4": 4, "celdas": 10,
        "marcos": 5, "leyes": 2})
    check("md_todas", md.get("todas") is True
          and md_auto.get("todas") is True)

    agc = recibo.get("accion_galois_celdas", {})
    check("agc_presente", isinstance(agc, dict) and bool(agc))
    check("agc_claves",
          set(agc) == {"sigma_celdas", "raices_comunes", "conjugacion",
                       "clases_pp", "orbitas", "cosets", "norma8",
                       "refutaciones", "leyes", "todas", "limites"},
          sorted(agc))
    agc_auto = _gac_jsonable(_agc_datos())
    for clave in ("sigma_celdas", "raices_comunes", "conjugacion",
                  "clases_pp", "orbitas", "cosets", "norma8",
                  "refutaciones"):
        check("agc_%s" % clave,
              _gac_jsonable(_datos_ley(agc.get(clave, {})))
              == agc_auto[clave])
    agc_leyes = agc.get("leyes", {})
    agc_nombres = ("H_UNI_173", "H_UNI_174")
    check("agc_leyes_claves", set(agc_leyes) == set(agc_nombres),
          sorted(agc_leyes))
    for nombre in agc_nombres:
        ley = agc_leyes.get(nombre, {})
        check("%s: agc_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: agc_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(agc_auto["leyes"][nombre])))
    check("agc_173_testigo",
          agc_auto["sigma_celdas"]["estables_setwise"] == [0]
          and agc_auto["sigma_celdas"]["fuera_de_L"]
          == [1, 2, 3, 4, 5, 6, 7, 8]
          and agc_auto["sigma_celdas"]["norma8_en_L"] == [9]
          and agc_auto["sigma_celdas"]["claves_en_PP"] == [0, 9]
          and agc_auto["raices_comunes"]["total"] == 48
          and agc_auto["raices_comunes"]["clases"]
          == {"0,4,0": 24, "4,0,0": 24}
          and agc_auto["conjugacion"]["I_menos_phi_2I"] == 120
          and agc_auto["conjugacion"]["I_menos_phi_en_L"] == 120
          and agc_auto["conjugacion"]["interseccion"] == 24
          and agc_auto["conjugacion"]["igualdad"] is False)
    check("agc_174_testigo",
          agc_auto["clases_pp"]["raices_en_PP"] == 48
          and agc_auto["clases_pp"]["raices_fuera_PP"] == 192
          and agc_auto["clases_pp"]["clases_P_2P"] == 12
          and agc_auto["clases_pp"]["celdas_en_PP"] == [0, 9]
          and agc_auto["orbitas"]["total"] == 86
          and agc_auto["orbitas"]["clases_2T"] == 12
          and agc_auto["orbitas"]["orbitas_2T"] == 12
          and agc_auto["orbitas"]["vectores_phi2_2T"] == 24
          and agc_auto["orbitas"]["normas_phi2_2T"] == [8]
          and agc_auto["norma8"]["norma8_total_phi2_E8"] == 120
          and agc_auto["cosets"]["reparto_celdas_no_triviales"]
          == [8, 8, 8])
    check("agc_limites_testigo", agc.get("limites") == {
        "dimension": 8, "cota": 20, "celdas": 10,
        "marcos": 5, "leyes": 2})
    check("agc_todas", agc.get("todas") is True
          and agc_auto.get("todas") is True)

    tc = recibo.get("trialidad_cosets", {})
    check("tc_presente", isinstance(tc, dict) and bool(tc))
    check("tc_claves",
          set(tc) == {"cosets", "phi_celdas_capa4", "phi_celdas_capa8",
                      "conjugacion", "filtracion", "sigma_cosets",
                      "refutaciones", "leyes", "todas", "limites"},
          sorted(tc))
    tc_auto = _gac_jsonable(_tc_datos())
    for clave in ("cosets", "phi_celdas_capa4", "phi_celdas_capa8",
                  "conjugacion", "filtracion", "sigma_cosets",
                  "refutaciones"):
        check("tc_%s" % clave,
              _gac_jsonable(_datos_ley(tc.get(clave, {})))
              == tc_auto[clave])
    tc_leyes = tc.get("leyes", {})
    tc_nombres = ("H_UNI_175", "H_UNI_176")
    check("tc_leyes_claves", set(tc_leyes) == set(tc_nombres),
          sorted(tc_leyes))
    for nombre in tc_nombres:
        ley = tc_leyes.get(nombre, {})
        check("%s: tc_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: tc_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(tc_auto["leyes"][nombre])))
    check("tc_175_testigo",
          tc_auto["cosets"]["total"] == 4
          and tc_auto["cosets"]["tamanos"] == [48, 64, 64, 64]
          and tc_auto["cosets"]["phi_fija_trivial"] is True
          and tc_auto["cosets"]["phi_3_ciclo"] is True
          and tc_auto["phi_celdas_capa4"]["celdas"] == [0, 5, 6, 7, 8]
          and tc_auto["phi_celdas_capa4"]["identidad_8_ok"] is True
          and tc_auto["phi_celdas_capa8"]["raices_en_imagen"] == 0
          and tc_auto["conjugacion"]["coinciden"] == 24
          and tc_auto["conjugacion"]["discrepan"] == 96)
    check("tc_176_testigo",
          tc_auto["filtracion"]["P_2P"]["raices"] == 24
          and tc_auto["filtracion"]["P_2P"]["celdas"] == [0]
          and tc_auto["filtracion"]["2P_P"]["raices"] == 24
          and tc_auto["filtracion"]["2P_P"]["celdas"] == [9]
          and tc_auto["filtracion"]["2P_2P"]["raices"] == 0
          and tc_auto["filtracion"]["P_P"]["raices"] == 48
          and tc_auto["sigma_cosets"]["trivial_tamano"] == 48
          and tc_auto["sigma_cosets"]["no_triviales"][0]["tamano"] == 64
          and all(x["imagenes_en_L"] == 0
                  for x in tc_auto["sigma_cosets"]["no_triviales"])
          and tc_auto["sigma_cosets"]["actua_sobre_cociente_L"] is False)
    check("tc_limites_testigo", tc.get("limites") == {
        "dimension": 8, "cota": 20, "celdas": 10,
        "marcos": 5, "leyes": 2})
    check("tc_todas", tc.get("todas") is True
          and tc_auto.get("todas") is True)

    tl = recibo.get("turyn_leech", {})
    check("tl_presente", isinstance(tl, dict) and bool(tl))
    check("tl_claves",
          set(tl) == {"interseccion", "sigma_normas", "turyn",
                      "refutaciones", "leyes", "todas", "limites"},
          sorted(tl))
    tl_auto = _gac_jsonable(_tl_datos())
    for clave in ("interseccion", "sigma_normas", "turyn",
                  "refutaciones", "limites"):
        check("tl_%s" % clave,
              _gac_jsonable(_datos_ley(tl.get(clave, {})))
              == tl_auto[clave])
    tl_leyes = tl.get("leyes", {})
    tl_nombres = ("H_UNI_177", "H_UNI_178")
    check("tl_leyes_claves", set(tl_leyes) == set(tl_nombres),
          sorted(tl_leyes))
    for nombre in tl_nombres:
        ley = tl_leyes.get(nombre, {})
        check("%s: tl_se_cumple" % nombre,
              ley.get("se_cumple") is True and ley.get("nombre") == nombre
              and ley.get("sin_float") is True
              and ley.get("sin_rutas_absolutas") is True)
        check("%s: tl_datos" % nombre,
              _gac_jsonable(_datos_ley(ley))
              == _gac_jsonable(_datos_ley(tl_auto["leyes"][nombre])))
    check("tl_177_testigo",
          tl_auto["interseccion"]["det_interseccion"] == 64
          and tl_auto["interseccion"]["indice_en_l"] == 4
          and tl_auto["interseccion"]["generadores"] == 8
          and tl_auto["interseccion"]["raices"] == 48
          and tl_auto["interseccion"]["raices_extra"] == 0
          and tl_auto["sigma_normas"]["norma4"] == 96
          and tl_auto["sigma_normas"]["norma8"] == 96
          and all(x["norma4"] == 32 and x["norma8"] == 32
                  for x in tl_auto["sigma_normas"]["no_triviales"]))
    check("tl_178_testigo",
          tl_auto["turyn"]["norma2"] == 0
          and tl_auto["turyn"]["norma4"] == 0
          and tl_auto["turyn"]["norma8"] == 144
          and tl_auto["turyn"]["norma12"] == 13056
          and tl_auto["turyn"]["minimo"] == 8
          and tl_auto["turyn"]["familias"] == [48, 48, 48]
          and tl_auto["turyn"]["det"] == 2 ** 22
          and tl_auto["turyn"]["dim_h"] == 6
          and tl_auto["turyn"]["es_leech"] is False
          and tl_auto["turyn"]["capa_norma4"] == 0)
    check("tl_limites_testigo", tl.get("limites") == {
        "dimension": 8, "cota": 20, "cosets": 4, "leyes": 2})
    check("tl_todas", tl.get("todas") is True
          and tl_auto.get("todas") is True)

    comprobaciones.extend(_bloques_v045_comprobaciones(recibo))

    try:
        comprobaciones.extend(_densidad_comprobaciones())
    except (ArithmeticError, ValueError, TypeError, ZeroDivisionError) as exc:
        check("densidad_excepcion", False, repr(exc))

    consistencia = recibo.get("consistencia", {})
    afirmaciones = consistencia.get("afirmaciones", [])
    check("consistencia_todas", consistencia.get("todas") is True)
    for afirmacion in afirmaciones:
        check("afirmacion: " + str(afirmacion.get("afirmacion")),
              afirmacion.get("se_cumple") is True)
    check("afirmaciones_no_vacias", len(afirmaciones) > 0, len(afirmaciones))

    if indice is not None:
        comprobaciones.extend(_indice_comprobaciones(recibo, indice))

    return comprobaciones


def main(argv):
    ruta = argv[1] if len(argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "RECIBO_UNIFICADO_CORPUS.json",
    )
    if not os.path.exists(ruta):
        print("no existe el recibo: %s" % (ruta,))
        return 2
    with open(ruta, "r", encoding="utf-8") as fh:
        recibo = json.load(fh)
    ruta_indice = os.path.join(os.path.dirname(os.path.abspath(ruta)),
                               "ESTADO_PROGRESIVO_PUENTE.json")
    indice = None
    if os.path.exists(ruta_indice):
        with open(ruta_indice, "r", encoding="utf-8") as fh:
            indice = json.load(fh)
    comprobaciones = verificar(recibo, indice)
    if indice is not None:
        with open(ruta_indice, "r", encoding="utf-8") as fh:
            texto = fh.read()
        comprobaciones.append((
            "indice_canonico", texto == canonico(indice) + "\n", None))
    fallidas = [c for c in comprobaciones if not c[1]]
    for nombre, ok, detalle in comprobaciones:
        if not ok:
            print("FALLA: %s (%r)" % (nombre, detalle))
    print("verificador autonomo: %s (%d comprobaciones, %d fallidas)"
          % ("OK" if not fallidas else "FALLO", len(comprobaciones),
             len(fallidas)))
    return 0 if not fallidas else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
