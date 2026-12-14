"""Recibo unificado: las seis lentes sobre el mismo sistema canonico.

El recibo no es una narracion: es una proyeccion compacta y determinista
de los seis analisis.  Se sella con SHA-256 sobre JSON canonico, de modo
que cualquier cambio en cualquier entero o fraccion invalida el sello.

Estructura::

    {
      "esquema": "RECIBO_UNIFICADO_CORPUS",
      "version": "0.22.0",
      "sistema": {...},
      "instancias": {
         "ciclo_3_frustrado": {"lentes": {...}, "obstruccion": true},
         ...
      },
      "validacion_secundaria": {...},
      "orden_superior": {
         "rp2": {...}, "borromeo": {...}, "ternario": {...},
         "leyes": {"H_UNI_5": {...}, "H_UNI_6": {...}, "H_UNI_7": {...}}
      },
      "torre_obstruccion": {
         "testigos": {...}, "leyes": {"H_UNI_8": {...}, ...}
      },
      "persistencia_consistencia": {
         "testigos": {...}, "leyes": {"H_UNI_13": {...}, ...}
      },
      "dualidad_alexander": {
         "testigos": {...}, "leyes": {"H_UNI_17": {...}, ...},
         "contraejemplo_dos_triangulos": {...}
      },
      "joins_y_reparacion_secuencial": {
         "testigos": {...}, "trayectorias": {...},
         "leyes": {"H_UNI_21": {...}, ...}
      },
      "torsion_y_h_vector_dual": {
         "testigos": {...}, "reparaciones": {...}, "dualidad": {...},
         "leyes": {"H_UNI_25": {...}, ...}
      },
      "cohomologia_uct_y_h_algebra": {
         "cohomologias": {...}, "conmutatividad": {...},
         "h_algebra": {...}, "leyes": {"H_UNI_29": {...}, ...}
      },
      "stanley_reisner_y_morse": {
         "ideales": {...}, "hilbert": {...}, "reisner": {...},
         "morse": {...}, "dualidad": {...}, "flag": {...},
         "leyes": {"H_UNI_33": {...}, ...}
      },
      "hochster_morse_complejo_y_ls": {
         "hochster": {...}, "morse": {...}, "copa": {...},
         "leyes": {"H_UNI_37": {...}, ...}
      },
      "auslander_terai_uct_y_colapso": {
         "auslander_terai": {...}, "colapso": {...}, "uct": {...},
         "leyes": {"H_UNI_41": {...}, ...}
      },
      "beh_gorenstein_y_hodge_combinatorio": {
         "beh": {...}, "gorenstein": {...}, "hodge": {...},
         "leyes": {"H_UNI_45": {...}, ...}
      },
      "kirchhoff_froberg_y_macaulay": {
         "espectro": {...}, "froberg": {...}, "macaulay": {...},
         "leyes": {"H_UNI_49": {...}, ...}
      },
      "consistencia": {"afirmaciones": [...], "todas": true},
      "sha256": "..."
    }

Cada lente expone solo invariantes exactos y banderas verificables; los
detalles completos viven en los modulos y en el verificador.  El bloque
``orden_superior`` (v0.2.0) conserva intactas todas las claves de v0.1.0 y
anade los testigos secundarios.  El bloque ``torre_obstruccion`` (v0.3.0)
anade la geometria del complejo de consistencia, el polinomio de Mobius y la
conservacion del grado de libertad, sin tocar los bloques anteriores.  El
bloque ``persistencia_consistencia`` (v0.4.0) anade la evolucion exacta de esa
geometria: barras de la filtracion por tamano de coalicion y las leyes
``H_UNI_13``-``H_UNI_16``, de nuevo sin tocar ningun bloque previo.  El bloque
``dualidad_alexander`` (v0.5.0) anade el complejo dual, la dualidad homologica,
la biyeccion de facetas, la identidad de Euler con signo y la ley de reparacion
uniforme ``H_UNI_17``-``H_UNI_20``.  El bloque
``joins_y_reparacion_secuencial`` (v0.6.0) anade el algebra de joins
simpliciales, la reparacion secuencial paso a paso, la identidad del f-vector
dual y la ley de Euler del join ``H_UNI_21``-``H_UNI_24``.  El bloque
``torsion_y_h_vector_dual`` (v0.7.0) anade la homologia entera via la forma
de Smith, el h-vector de Stanley-Reisner, los tres regimenes de
Mayer-Vietoris al reparar y la dualidad de Alexander entera con sus dos
corrimientos ``H_UNI_25``-``H_UNI_28``.  El bloque
``cohomologia_uct_y_h_algebra`` (v0.8.0) anade la conmutatividad entre
reparar y dualizar, la cohomologia entera por coeficientes universales y el
algebra multiplicativa del h-polinomio bajo el join, con el cierre de
coherencia ``H_UNI_29``-``H_UNI_32``.  El bloque ``stanley_reisner_y_morse``
(v0.9.0) anade el ideal de Stanley-Reisner y la identidad de Hilbert-Poincare,
el criterio de Reisner sobre tres cuerpos con la clasificacion flag, el campo
de Morse discreto canonico de Forman y la dualidad Morse-Alexander de los
vectores criticos reducidos ``H_UNI_33``-``H_UNI_36``.  El bloque
``hochster_morse_complejo_y_ls`` (v0.10.0) anade la formula de Hochster con
los Betti bigraduados y la profundidad proyectiva, el complejo diferencial
de Morse por V-caminos con su homologia entera, la longitud de copa y la
cota de Lusternik-Schnirelmann ``H_UNI_37``-``H_UNI_40``.  El bloque
``auslander_terai_uct_y_colapso`` (v0.11.0) anade Auslander-Buchsbaum con
profundidad y deficiencia de Cohen-Macaulay, la dualidad de Terai y la
equivalencia de Eagon-Reiner, el colapso determinista de Whitehead frente a
la compresion de Forman-Morse y los coeficientes universales con el salto
modular de la profundidad proyectiva ``H_UNI_41``-``H_UNI_44``.  El bloque
``beh_gorenstein_y_hodge_combinatorio`` (v0.12.0) anade los Betti totales y la
cota de Buchsbaum-Eisenbud-Horrocks, la simetria de Dehn-Sommerville con el
vector ``g`` y el criterio de Gorenstein sobre el ``h``-vector, y el
Laplaciano combinatorio de Eckmann-Hodge con la identidad de McKean-Singer
``H_UNI_45``-``H_UNI_48``.  El bloque
``kirchhoff_froberg_y_macaulay`` (v0.13.0) anade el polinomio caracteristico
exacto del Laplaciano con sus pseudo-determinantes y la torsion de
Kirchhoff-Cheeger, la equivalencia de Froberg sobre el 1-esqueleto del dual
de Alexander y las cotas de Macaulay del ``h``-vector ``H_UNI_49``-``H_UNI_52``.
El bloque ``hodge_forman_reisner`` (v0.14.0) anade los proyectores
ortogonales racionales de Eckmann-Hodge con el principio de Dirichlet, la
curvatura de Forman-Ricci con la ley de Bochner discreta, el criterio de
Reisner sobre tres cuerpos con shelling explicito y la dualidad de
Eagon-Reiner entre Cohen-Macaulay y resolucion lineal ``H_UNI_53``-``H_UNI_57``.
El bloque ``betti_graduados_calor_ollivier_y_rigidez`` (v0.15.0) anade los
numeros de Betti bigraduados por cuerpo con la identidad de Hilbert y la
desigualdad de Auslander-Buchsbaum, los momentos exactos del Laplaciano con la
cancelacion de McKean-Singer y la traza de Green, la curvatura de
Ollivier-Ricci primal-dual con la desigualdad de Lichnerowicz y la rigidez
infinitesimal de Cauchy-Dehn-Gluck con sus autotensiones ``H_UNI_58``-``H_UNI_62``.
El bloque ``nucleo_fraccionario_obstruccion`` (v0.16.0) anade el juego
canonico de inconsistencia determinado por el complejo, la identidad
``eps* = 1 - 1/tau*``, los certificados primal-dual exactos ``(x, Z)``, el
criterio de veto y la monotonia de la reparacion ``H_UNI_63``-``H_UNI_67``.
El bloque ``independencia_nervio_y_evasividad`` (v0.17.0) anade el polinomio
de independencia con sus evaluaciones ``I(1) = |Delta|`` e ``I(-1) = 1 - chi``,
la dualidad de bloqueadores, el nervio de las caras minimales no faciales con
``beta~_k(N) = beta~_{n-k-3}(Delta)``, el numero cromatico fraccionario del
1-esqueleto con certificado primal-dual y la evasividad por Kahn-Saks-
Sturtevant ``H_UNI_68``-``H_UNI_72``.
El bloque ``ortogonal_dual_curvatura`` (v0.18.0) anade la descomposicion
ortogonal exacta de Eckmann-Hodge ``C_k = im d_{k+1} + im d_k^T + ker L_k``
con ``f_k = r_{k+1} + r_k + beta_k`` y las trazas de ``L_k``, la dualidad de
Alexander-Hochster ``beta_{i,j}(R/I_{K*}) = sum_{|W|=j} dim H~_{i-2}``
``(link_K(V\\W))``, la curvatura de Forman-Ricci global con su defecto
fraccionario de regularidad, y la sintesis de torsion de Smith, la
bifurcacion caracteristica de Eagon-Reiner y el vector critico de Morse
discreto ``H_UNI_73``-``H_UNI_78``.
El bloque ``moore_penrose_k_polinomio`` (v0.19.0) anade los proyectores
ortogonales ``P_exact + P_coexact + P_harm = I`` y el pseudoinverso de
Moore-Penrose ``L_k^+ = (L_k + P_harm,k)^{-1} - P_harm,k`` con las cuatro
ecuaciones ``L L^+ L = L``, la identidad de energia minima
``||z||^2 = ||z_harm||^2 + ||d d^T L^+ z||^2``, el polinomio-K
``K(k[Delta^v]; t) = sum (-1)^i beta_{i,j} t^j`` invariante en ``Q``,
``F_2`` y ``F_3`` con ``K(0) = 1`` y ``K(1) = 0``, el complejo de Morse
reducido que conserva la torsion de Smith, y la sintesis
``tr P_harm,k = beta_k = c_k - rango_Q d^M_{k+1} - rango_Q d^M_k``
``H_UNI_79``-``H_UNI_83``.
El bloque ``morse_betti_determinante_dehn`` (v0.20.0) anade el polinomio
de Morse-Betti con la identidad ``P_M(t) - P_Delta^k(t) = (1 + t) Q^k(t)``
sobre ``Q``, ``F_2`` y ``F_3``, el pseudo-determinante entero
``det^*(L_k) = a_r`` leido del polinomio caracteristico y enlazado con
``tr(L_k^+)`` y la torsion de Smith, y el ``h``-vector de Stanley-Reisner
con el defecto exacto ``h_D = (-1)^D chi(Delta)``, la simetria de las
esferas de homologia y el barrido exhaustivo ``n <= 4``
``H_UNI_84``-``H_UNI_88``.
El bloque ``rigidez_grados_libertad_platonica`` (v0.21.0) anade el rango
exacto de la matriz de rigidez sobre ``Q`` y su equivalencia con la
condicion de Laman, los grados de libertad internos, la cuenta de Maxwell
``rango <= 3n - 6`` sobre los siete testigos y la 16-celda, las
coordenadas platonicas en ``Q(sqrt 5)`` con la dualidad, los doce
pentagonos regulares y las identidades del numero aureo, y el ``h``-vector
de las fronteras con el enlace Maxwell-Euler ``f_1 = 3f_0 - 6 =
3(h_1 + 1)`` ``H_UNI_89``-``H_UNI_93``.
El bloque ``laplaciano_rigidez_cauchy_dualidad`` (v0.22.0) anade el
Laplaciano de rigidez ``K(p) = R(p)^T R(p)`` con ``ker K = ker R =
se(3) + modos internos`` (6 + 6 en el cubo y 6 + 24 en el dodecaedro), la
sensibilidad de Cauchy-Dehn con la caida exacta de una unidad de rango,
el contraste dimensional del bipartito ``K33``, las matrices de Gram con
cosenos exactos en ``Q(sqrt 5)`` y la dualidad polar por centroides de
cara ``H_UNI_94``-``H_UNI_97``.
El bloque ``maxwell_calladine_prestress`` (v0.23.0) anade la
identidad de Maxwell-Calladine ``dof_int - s = d n - d(d+1)/2 - m``
sobre doce casos, la matriz de tensiones ``Omega(omega)`` con
``Omega 1 = 0`` y ``Omega p_k = 0``, la cota de rango afin
``rango Omega <= n - (dim_aff + 1)``, la dualidad de Gale de ``K5``
con ``Omega = g g^T >= 0`` y el certificado de prestress de ``K6``
``Omega^2 = 12 Omega``, ``tr Omega = 24``, frente al control
negativo de la conica ``H_UNI_98``-``H_UNI_102``.
El bloque ``rigidez_4d_simetria_no_psd`` (v0.24.0) sube a cuatro
dimensiones la identidad de Maxwell-Calladine sobre el teseracto,
el ``16``-celdas y el ``24``-celdas, calcula las matrices de
tensiones con la cota de rango afin ``n - (dim_aff + 1)``,
descompone el caracter de la representacion bajo ``B4`` y
``W(D4)`` y certifica el teorema sin-PSD: si no hay componente
trivial, no existe autotension semidefinida positiva no nula
``H_UNI_103``-``H_UNI_107``.
El bloque ``atlas_prestress_estructural`` (v0.24.0) cierra como
teoremas exactos las hipotesis ``H1``, ``H3`` y ``H4`` del atlas: el
proyector de rango ``1`` de ``K_{d+2}``, la bisagra de la arista
opuesta en ``K4`` y la descomposicion espectral de ``K6``, y fija la
estructura ``A1``-``A7`` de la conica, la escalera de degeneracion y
los mecanismos suprimidos ``H_UNI_108``-``H_UNI_113``.
El bloque ``sesenta_celdas_y_cables`` (v0.28.0) cierra la conjetura de las
600-celdas con el rango exacto ``470`` sobre ``Q(sqrt 5)`` y ``s = 250``,
fija la cota universal ``rango R <= d n - C(d+1,2)`` de los movimientos
triviales con sus casos degenerados, y demuestra la ausencia de autotension
con todas las aristas negativas en cualquier dimension ``H_UNI_135``-``H_UNI_137``.
El bloque ``puente_matroidal`` (v0.29.0) identifica el complejo de
consistencia que solo falla en el total con ``Ind(U_{n-1,n}) = dDelta^{n-1}``,
demuestra el desplazamiento de rango en la dualidad de Alexander, separa la
invariancia de Tutte de la no-conmutacion con el dual matroidal, certifica que
``RP^2`` no es matroidal por fallar Cohen-Macaulay sobre ``F_2`` y exhibe la
doble banana ``(3,6)``-tight con ``s = 1`` en ``R^3`` ``H_UNI_138``-``H_UNI_141``.
El bloque ``representacion_icosiana`` (v0.30.0) identifica los 120 vertices
de las 600-celdas con el grupo binario icosaedrico ``2I`` y sus aristas con
``Cay(2I, S)``, descompone el espacio de autotensiones como modulo de ``2I``
(``chi_S = 2 chi_reg + chi_K``, grado ``250``, norma ``534``, plegado
``126 + 124``) y cierra que ``2I`` junto con ``phi * 2I`` son las 240 raices
de ``E8`` ``H_UNI_142``-``H_UNI_144``.
El bloque ``icosianos_e8`` (v0.31.0) lee las ``240`` raices como serie theta
del reticulado icosiano: todos los productos internos son multiplos de ``4``,
la forma es par con indice ``16`` en ``Z^8`` y las ``16`` clases del cociente
se reparten ``8`` por nivel en ``4, 8, 12, 16``; las ``600``-celdas son un
complejo regular de ``f``-vector ``(120, 720, 1200, 600)`` y Euler ``0``; y
el grupo de simetria de ``H4`` actua sobre las unidades con imagen ``7200`` y
nucleo ``2``, de orden ``14400 = 2*12*20*30`` por los exponentes
``1, 11, 19, 29`` ``H_UNI_145``-``H_UNI_147``.
El bloque ``clases_por_norma`` (v0.32.0) cierra la pregunta que ``v0.31.0``
dejo abierta: como ``2 Z^8 <= L`` la clase solo depende de la paridad, el mapa
es ``F_2``-lineal y la suma de los cuatro digitos de la clase es la suma de
coordenadas modulo ``2``; luego el peso de la clase lee la paridad de la norma.
El reparto es exacto para ``1 <= n <= 96`` (``4k`` da las ocho clases pares,
``4k+2`` las siete no nulas y ``n`` impar el coset impar), con
``r_8(4k) = theta_E8(4k) + 7 b_k`` y el nivel ``20`` en
``30240 + 7 * 16128 = 143136 = r_8(20)`` ``H_UNI_148``.
El bloque ``galois_icosiano`` (v0.33.0) lee la conjugacion ``sqrt 5 -> -sqrt 5``
como ``sigma(p, r) = (p + r, -r)`` sobre la red: ``sigma`` es una involucion
unimodular que preserva ``2 Z^8`` y lleva ``L`` a otra copia ``sigma(L)`` de
``E8`` (invariantes de Smith ``(1,1,1,1,2,2,2,2)``, indice ``16``, ``G/2``
par unimodular y ``240`` minimos de norma ``4``).  Leida en ``F_2^8``, la torre
``L > L ^ sigma(L) > 2 Z^8`` da ``[L : L ^ sigma(L)] = 4``,
``[Z^8 : L ^ sigma(L)] = 64``, ``[Z^8 : L + sigma(L)] = 4`` y un grupo de
pegado ``(Z/2)^4`` de orden ``16`` con forma bilineal no degenerada; los ``4``
cosets caen en el subgrupo par y la dinamica de ``v0.32.0`` da las series de
``L ^ sigma(L)`` y ``L + sigma(L)`` hasta nivel ``20`` ``H_UNI_149``-``H_UNI_151``.
El bloque ``polarizacion_galois`` (v0.34.0) lee los autoespacios de ``sigma``:
``L_+`` aporta ``24`` raices de norma ``4`` (``sqrt 2 * D4``) y ``L_-``
ninguna (norma minima ``20``); las ``48`` minimas de ``L ^ sigma(L)`` son
``24`` fijas y ``24`` mixtas, el cociente ``L + sigma(L)`` es hiperbolico con
Arf ``0`` (``10`` isotropos y ``6`` anisotropos en ``F_2^4``), y la simetria
comun ``2I ^ sigma(2I)`` es ``2T`` de orden ``24``, que parte las ``240``
raices en ``10`` orbitas (``2`` sobre las ``48`` y ``8`` sobre las ``192``)
``H_UNI_152``-``H_UNI_154``.
"""

from . import __version__
from . import algebra_fp, bellman_exacto, cache_recibo, cohomologia_stokes
from . import frontera_entera
from . import (
    accion_galois_celdas,
    trialidad_cosets,
    turyn_leech,
    alexander,
    atlas_prestress_estructural,
    auslander_terai,
    beh_hodge,
    betti_calor_ollivier_rigidez,
    capas_galois_600,
    cohomologia_entera,
    conexion_coordenada,
    conexion_galois,
    descenso_galois,
    clases_por_norma,
    complejo_consistencia,
    densidad_reticulo,
    estratos_gauge_afin,
    gale_afin_circuitos,
    gale_veronese,
    galois_icosiano,
    hodge_forman_reisner,
    hochster_morse,
    icosianos_e8,
    independencia_nervio_evasividad,
    joins,
    juegos_kkt,
    kirchhoff_froberg,
    marcos_d4,
    morse_betti_determinante_dehn,
    morse_reisner,
    moore_penrose_k_polinomio,
    modulo_2t_cosets,
    nucleo_fraccionario_obstruccion,
    orden_superior,
    ortogonal_dual_curvatura,
    persistencia,
    polarizacion_galois,
    laplaciano_rigidez_cauchy_dualidad,
    leech,
    maxwell_calladine_prestress,
    particion_l2,
    rigidez_4d_simetria_no_psd,
    rigidez_grados_libertad_platonica,
    puente_matroidal,
    representacion_icosiana,
    sesenta_celdas_y_cables,
    teorema_polarizacion_galois,
    torsion,
)
from .exacto import sellar
from .sistema import familia, juego_capacidad


ESQUEMA = "RECIBO_UNIFICADO_CORPUS"


def _cohomologia(instancia):
    r = cohomologia_stokes.analizar_simplicial(instancia)
    return {
        "betti": r["betti"],
        "dim_H0": r["dim_H0"],
        "dim_H1": r["dim_H1"],
        "dim_H1_es_capacidad": r["dim_H1_es_capacidad"],
        "dim_H2": r["dim_H2"],
        "holonomia": r["holonomia"],
        "clase_holonomia_no_nula": r["clase_holonomia_no_nula"],
        "residuo_clase_mod2": r["residuo_clase_mod2"],
        "emparejamiento_stokes_mod2": r["emparejamiento_stokes_mod2"],
        "stokes_no_nulo": r["stokes_no_nulo"],
        "curvatura_2_celda": r["curvatura_2_celda"],
        "relleno_entero": r["relleno_entero"],
        "orden_obstruccion": r["orden_obstruccion"],
        "lectura": r["lectura"],
    }


def _entero(instancia):
    r = frontera_entera.analizar(instancia)
    return {
        "rango_racional": r["rango_racional"],
        "rango_mod2": r["rango_mod2"],
        "invariantes_smith": r["invariantes_smith"],
        "factores_torsion": r["factores_torsion"],
        "L_Z": r["L_Z"],
        "L_Q": r["L_Q"],
        "delta_global": r["delta_global"],
        "tiene_solucion_racional": r["tiene_solucion_racional"],
        "solucion_racional": r["solucion_racional"],
        "tiene_solucion_entera": r["tiene_solucion_entera"],
        "multiplo_minimo_de_b": r["multiplo_minimo_de_b"],
        "dos_b_en_imagen_entera": r["dos_b_en_imagen_entera"],
        "certificado_paridad": r["certificado_paridad"],
        "local_todo_consistente": r["local_todo_consistente"],
        "defecto_por_pares": r["defecto_por_pares"],
        "lectura": r["lectura"],
    }


def _algebra(instancia):
    r = algebra_fp.analizar(instancia)
    pequeno = r["P_PEQUENO"]
    grande = r["P_BN254"]
    cert = pequeno["booleano"]["certificado"]
    return {
        "p_pequeno": pequeno["p"],
        "p_grande": grande["p"],
        "rango_lineal": pequeno["rango_lineal"],
        "dim_lineal": pequeno["dim_lineal"],
        "solucion_racional": pequeno["solucion_racional"],
        "booleano_satisfacible": pequeno["booleano"]["satisfacible"],
        "dim_cociente": pequeno["booleano"]["dim_cociente"],
        "relajacion_unica_no_booleana": r["relajacion_unica_no_booleana"],
        "certificado": {
            "existe": bool(cert and cert.get("existe")),
            "identidad_completa": bool(cert and cert.get("identidad_completa")),
            "verificado": bool(cert and cert.get("verificado")),
            "testigo_mascara": None if not cert else cert.get("testigo_mascara"),
            "testigo": None if not cert else cert.get("testigo"),
        },
        "identidad_sobre_grande": bool(
            grande["booleano"]["certificado"]
            and grande["booleano"]["certificado"].get("identidad_completa")
        ),
        "lectura": r["lectura"],
    }


def _juegos(instancia, juego):
    r = juegos_kkt.analizar(instancia, juego)
    return {
        "pesos": r["juego"]["pesos"],
        "cuota": r["juego"]["cuota"],
        "shapley": r["shapley"],
        "banzhaf_crudas": r["banzhaf"]["crudas"],
        "banzhaf_normalizadas": r["banzhaf"]["normalizadas"],
        "suma_banzhaf": r["banzhaf"]["suma_normalizada"],
        "nucleo_vacio": r["nucleo"]["vacio"],
        "nucleo_punto": r["nucleo"]["punto"],
        "eps_least_core": r["least_core"]["eps"],
        "least_core_punto": r["least_core"]["x"],
        "nucleolo": r["nucleolo"]["x"],
        "nucleolo_es_least_core": r["nucleolo"]["es_least_core"],
        "kkt": {
            "factible": r["kkt"].get("factible"),
            "certificado_dual": r["kkt"].get("certificado_dual"),
            "lambda": r["kkt"].get("lambda"),
            "mu": r["kkt"].get("mu"),
            "soporte": r["kkt"].get("soporte"),
            "estacionariedad": r["kkt"].get("estacionariedad"),
            "complementariedad": r["kkt"].get("complementariedad"),
        },
        "proyeccion_shapley": r["proyeccion_shapley"],
        "obstruccion": r["obstruccion"],
        "lectura": r["lectura"],
    }


def _stokes(instancia):
    r = cohomologia_stokes.analizar_simplicial(instancia)
    return {
        "periodo_mod2": r["periodo_mod2"],
        "periodo_entero": r["periodo_entero"],
        "emparejamiento_stokes_mod2": r["emparejamiento_stokes_mod2"],
        "stokes_no_nulo": r["stokes_no_nulo"],
        "curvatura_2_celda": r["curvatura_2_celda"],
        "relleno_entero": r["relleno_entero"],
    }


def _bellman(instancia):
    r = bellman_exacto.analizar(instancia)
    return {
        "T": r["T"],
        "capacidad": r["capacidad"],
        "costo_mantenimiento": r["costo_mantenimiento"],
        "precios": r["precios"],
        "V_optimo": r["V_optimo"],
        "W": r["W"],
        "V_rodante": r["V_rodante"],
        "brecha": r["brecha"],
        "residuales": r["residuales"],
        "suma_residuales": r["suma_residuales"],
        "residuales_no_negativos": r["residuales_no_negativos"],
        "coincide_brecha": r["coincide_brecha"],
        "brecha_cerrada_con": r["brecha_cerrada_con"],
        "trayectoria_optima": r["trayectoria_optima"],
        "trayectoria_rodante": r["trayectoria_rodante"],
        "lectura": r["lectura"],
    }


def _obstruccion_de_lentes(lentes):
    """Las seis banderas booleanas de obstruccion, en orden fijo."""
    return {
        "cohomologia": lentes["cohomologia"]["clase_holonomia_no_nula"],
        "frontera_entera": lentes["frontera_entera"]["delta_global"] > 0,
        "algebra_fp": lentes["algebra_fp"]["relajacion_unica_no_booleana"],
        "juegos": lentes["juegos"]["obstruccion"],
        "stokes": lentes["stokes"]["stokes_no_nulo"],
        "bellman": lentes["bellman"]["brecha"] > 0,
    }


def _consistencia(instancias):
    afirmaciones = []

    def afirmar(nombre, valor):
        afirmaciones.append({"afirmacion": nombre, "se_cumple": bool(valor)})

    for clave, datos in instancias.items():
        lentes = datos["lentes"]
        banderas = datos["obstruccion_por_lente"]
        esperado = datos["frustrada"]
        afirmar(
            "%s: las seis lentes coinciden en la obstruccion" % clave,
            len(set(banderas.values())) == 1 and banderas["cohomologia"] == esperado,
        )
        afirmar(
            "%s: frontera entera delta = L_Z - L_Q = %d"
            % (clave, lentes["frontera_entera"]["delta_global"]),
            lentes["frontera_entera"]["delta_global"]
            == (1 if esperado else 0),
        )
        afirmar(
            "%s: Bellman residuales no negativos y suman la brecha" % clave,
            lentes["bellman"]["residuales_no_negativos"]
            and lentes["bellman"]["suma_residuales"] == lentes["bellman"]["brecha"],
        )
        afirmar(
            "%s: KKT certifica el least core" % clave,
            lentes["juegos"]["kkt"]["certificado_dual"] is True,
        )
        if esperado:
            afirmar(
                "%s: Nullstellensatz da 1 en el ideal booleano" % clave,
                lentes["algebra_fp"]["certificado"]["identidad_completa"] is True,
            )
        else:
            afirmar(
                "%s: hay testigo booleano explicito" % clave,
                lentes["algebra_fp"]["booleano_satisfacible"] is True,
            )
    return {
        "afirmaciones": afirmaciones,
        "todas": all(a["se_cumple"] for a in afirmaciones),
    }


def _cuerpo_recibo():
    """Construye el recibo completo desde cero, determinista y sellado."""
    claves = list(familia().keys())
    instancias = {}
    for clave in claves:
        instancia = familia()[clave]
        juego = juego_capacidad(clave)
        lentes = {
            "cohomologia": _cohomologia(instancia),
            "frontera_entera": _entero(instancia),
            "algebra_fp": _algebra(instancia),
            "juegos": _juegos(instancia, juego),
            "stokes": _stokes(instancia),
            "bellman": _bellman(instancia),
        }
        instancias[clave] = {
            "descripcion": instancia.descripcion,
            "frustrada": instancia.frustrada,
            "vertices": instancia.vertices,
            "aristas": instancia.m,
            "holonomia": instancia.holonomia,
            "obstruccion_por_lente": _obstruccion_de_lentes(lentes),
            "lentes": lentes,
        }

    massey = cohomologia_stokes.validar_massey()
    ciclos = cohomologia_stokes.validar_ciclos()
    validacion = {
        "massey_heisenberg": {
            "modelo": massey["modelo"],
            "dim_H": massey["dim_H"],
            "copa_a_b_exacta": massey["copa_a_b"] == [0, 0, 0],
            "massey_definido": massey["massey_a_a_b"]["definido"],
            "massey_no_nulo": massey["massey_a_a_b"]["no_nulo"],
            "massey_clase": massey["massey_a_a_b"]["clase"],
            "indeterminacion": massey["massey_a_a_b"]["en_indeterminacion"],
        },
        "ciclo_frustrado": {
            "dim_H": ciclos["frustrado_h1"]["dim_H"],
            "copa_w_w": ciclos["frustrado_h1"]["copa_w_w"],
            "massey_w_w_w": ciclos["frustrado_h1"]["massey_w_w_w"]["no_nulo"],
            "curvatura": ciclos["frustrado_h1"]["curvatura"],
        },
        "ciclo_consistente": {
            "dim_H": ciclos["consistente_h0"]["dim_H"],
            "copa_w_w": ciclos["consistente_h0"]["copa_w_w"],
            "massey_w_w_w": ciclos["consistente_h0"]["massey_w_w_w"]["no_nulo"],
            "curvatura": ciclos["consistente_h0"]["curvatura"],
        },
        "lectura": (
            "En el 1-esqueleto la copa y Massey son nulos por dimension: la "
            "obstruccion es primaria.  El motor secundario se valida en el "
            "nilmanifold de Heisenberg, donde <a,a,b> = [a.c] != 0."
        ),
    }

    cuerpo = {
        "esquema": ESQUEMA,
        "version": __version__,
        "sistema": {
            "familia": "ciclos C_k con paridad x_i+x_{i+1}=1 y arbol P_3",
            "instancias": claves,
            "aritmetica": "int y Fraction; cero float; cero red; cero reloj",
            "primos": [algebra_fp.P_PEQUENO, algebra_fp.P_BN254],
        },
        "instancias": instancias,
        "validacion_secundaria": validacion,
        "orden_superior": orden_superior.construir_orden_superior(),
        "torre_obstruccion": complejo_consistencia.construir_torre(),
        "persistencia_consistencia": persistencia.construir_persistencia(),
        "dualidad_alexander": alexander.construir_dualidad(),
        "joins_y_reparacion_secuencial": joins.construir_joins(),
        "torsion_y_h_vector_dual": torsion.construir_torsion(),
        "cohomologia_uct_y_h_algebra":
            cohomologia_entera.construir_cohomologia(),
        "stanley_reisner_y_morse":
            morse_reisner.construir_stanley_reisner(),
        "hochster_morse_complejo_y_ls":
            hochster_morse.construir_hochster_morse(),
        "auslander_terai_uct_y_colapso":
            auslander_terai.construir_auslander_terai(),
        "beh_gorenstein_y_hodge_combinatorio":
            beh_hodge.construir_beh_hodge(),
        "kirchhoff_froberg_y_macaulay":
            kirchhoff_froberg.construir_kirchhoff_froberg(),
        "hodge_forman_reisner":
            hodge_forman_reisner.construir_hodge_forman_reisner(),
        "betti_graduados_calor_ollivier_y_rigidez":
            betti_calor_ollivier_rigidez
            .construir_betti_calor_ollivier_rigidez(),
        "nucleo_fraccionario_obstruccion":
            nucleo_fraccionario_obstruccion
            .construir_nucleo_fraccionario_obstruccion(),
        "independencia_nervio_y_evasividad":
            independencia_nervio_evasividad
            .construir_independencia_nervio_evasividad(),
        "ortogonal_dual_curvatura":
            ortogonal_dual_curvatura
            .construir_ortogonal_dual_curvatura(),
        "moore_penrose_k_polinomio":
            moore_penrose_k_polinomio
            .construir_moore_penrose_k_polinomio(),
        "morse_betti_determinante_dehn":
            morse_betti_determinante_dehn
            .construir_morse_betti_determinante_dehn(),
        "rigidez_grados_libertad_platonica":
            rigidez_grados_libertad_platonica
            .construir_rigidez_grados_libertad_platonica(),
        "laplaciano_rigidez_cauchy_dualidad":
            laplaciano_rigidez_cauchy_dualidad
            .construir_laplaciano_rigidez_cauchy_dualidad(),
        "maxwell_calladine_prestress":
            maxwell_calladine_prestress
            .construir_maxwell_calladine_prestress(
                laplaciano_rigidez_cauchy_dualidad
                .analisis_laplaciano()),
        "rigidez_4d_simetria_no_psd":
            rigidez_4d_simetria_no_psd
            .construir_rigidez_4d_simetria_no_psd(),
        "atlas_prestress_estructural":
            atlas_prestress_estructural
            .construir_atlas_prestress_estructural(),
        "estratos_gauge_afin":
            estratos_gauge_afin.construir_estratos_gauge_afin(),
        "gale_afin_circuitos":
            gale_afin_circuitos.construir_gale_afin_circuitos(),
        "gale_veronese":
            gale_veronese.construir_gale_veronese(),
        "sesenta_celdas_y_cables":
            sesenta_celdas_y_cables.construir_sesenta_celdas_y_cables(),
        "puente_matroidal":
            puente_matroidal.construir_puente_matroidal(),
        "representacion_icosiana":
            representacion_icosiana.construir_representacion_icosiana(),
        "icosianos_e8":
            icosianos_e8.construir_icosianos_e8(),
        "clases_por_norma":
            clases_por_norma.construir_clases_por_norma(),
        "galois_icosiano":
            galois_icosiano.construir_galois_icosiano(),
        "polarizacion_galois":
            polarizacion_galois.construir_polarizacion_galois(),
        "modulo_2t_cosets":
            modulo_2t_cosets.construir_modulo_2t_cosets(),
        "teorema_polarizacion_galois":
            teorema_polarizacion_galois
            .construir_teorema_polarizacion_galois(),
        "capas_galois_600":
            capas_galois_600.construir_capas_galois_600(),
        "descenso_galois":
            descenso_galois.construir_descenso_galois(),
        "conexion_galois":
            conexion_galois.construir_conexion_galois(),
        "conexion_coordenada":
            conexion_coordenada.construir_conexion_coordenada(),
        "marcos_d4":
            marcos_d4.construir_marcos_d4(),
        "accion_galois_celdas":
            accion_galois_celdas.construir_accion_galois_celdas(),
        "trialidad_cosets":
            trialidad_cosets.construir_trialidad_cosets(),
        "turyn_leech":
            turyn_leech.construir_turyn_leech(),
        "densidad_reticulo":
            densidad_reticulo.construir_densidad_reticulo(),
        "particion_l2":
            particion_l2.construir_particion_l2(),
        "leech":
            leech.construir_leech(),
    }
    cuerpo["consistencia"] = _consistencia(instancias)
    return sellar(cuerpo)


def construir_recibo(cache=None):
    """Recibo completo, determinista y sellado.

    Con ``cache=True`` (o ``cache=None`` y ``PUENTE_CACHE=1``) se reutiliza
    el recibo guardado si la clave ``(version, huella de los modulos)``
    coincide y el sello se reproduce; en cualquier otro caso se construye
    desde cero.  ``cache=False`` desactiva la cache aunque la variable de
    entorno este puesta: lo usan ``--generar`` y la recomputacion, que deben
    ser independientes de lo guardado en disco.
    """
    if cache is None:
        cache = cache_recibo.activa()
    if not cache:
        return _cuerpo_recibo()
    clave = cache_recibo.clave(__version__)
    guardado = cache_recibo.leer(clave, __version__)
    if guardado is not None:
        return guardado
    recibo = _cuerpo_recibo()
    cache_recibo.escribir(clave, recibo)
    return recibo
