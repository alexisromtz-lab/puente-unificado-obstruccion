"""Cohomologia entera, reparacion-Alexander y algebra del h-polinomio.

Esta capa cierra el circulo abierto en ``v0.7.0``.  Alli se calculo la
homologia entera de un complejo simplicial ``K`` sobre ``n`` vertices con la
forma de Smith y se verifico la dualidad de Alexander con **dos**
corrimientos.  Aqui se anaden tres piezas que solo tienen sentido sobre
``Z``:

1. **Conmutatividad reparacion-Alexander** (``H_UNI_29``).  Si ``M`` es una
   cara minimal no facial de ``K`` y ``K' = K union {M}``, el complemento
   ``F = N \\ M`` (con ``N = [n]``) es una faceta de ``K*`` y

       (K union {M})*  =  K* \\ {F}.

   Reparar y dualizar conmuta con dualizar y borrar la faceta complementaria.
   Ademas, sobre el complejo reparado (cuando sigue siendo propio) la
   dualidad de Alexander se cumple con los mismos dos corrimientos.

2. **Cohomologia entera por coeficientes universales** (``H_UNI_30``).  El
   teorema de coeficientes universales da, para ``k >= 0``,

       H^k(K; Z)  =  libre(H_k(K; Z))  +  torsion(H_{k-1}(K; Z)).

   La parte libre se copia del mismo grado y la **torsion sube un grado**.
   En el recibo no se postula: se calcula ``H^k`` directamente como
   ``ker(delta^k) / im(delta^{k-1})`` a partir de las matrices de
   cofrontera enteras y se compara con la prediccion.  ``RP^2`` es el
   testigo decisivo: ``H_1 = Z/2`` y ``H^2 = Z/2``.

3. **Algebra del h-polinomio** (``H_UNI_31``).  Con ``h_K(t) = suma_i h_i t^i``
   el h-vector de Stanley-Reisner, el join simplicial es multiplicativo:

       h_{K * L}(t)  =  h_K(t) * h_L(t),

   con el complejo ``{vacio}`` como unidad (``h = 1``).  La simetria
   palindromica ``h(t) = t^D h(1/t)`` caracteriza las esferas y falla en
   ``RP^2``.  ``h(1) = f_dim`` y la evaluacion exacta en ``-1`` se conservan.

4. **Cierre de coherencia** (``H_UNI_32``).  Reune las tres leyes: la
   cohomologia calculada coincide con la prediccion UCT en todos los
   testigos, la reparacion conmuta con Alexander, el h-polinomio es
   multiplicativo, y el desplazamiento de torsion ``T_1 -> H^2`` de ``RP^2``
   es el mismo en las dos descripciones.

Todo es ``int`` / ``Fraction``; cero ``float``, cero red, cero reloj.
"""

from . import alexander as ax
from . import joins as jn
from . import torsion as ts
from .exacto import (
    multiplicar_matriz_vector,
    smith_con_transformaciones,
)


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _bits(mascara):
    return bin(mascara).count("1")


def _signo(grado):
    return 1 if grado % 2 == 0 else -1


def _identidad(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def _transponer(A):
    if not A:
        return []
    return [list(columna) for columna in zip(*A)]


def _contar(n, caras, dimension):
    """Numero de caras de dimension ``dimension`` (con ``-1`` la vacia)."""
    return sum(1 for S in caras if _bits(S) - 1 == dimension)


def _matriz_delta(n, caras, k):
    """Matriz entera de la cofrontera ``delta^k : C^k -> C^{k+1}``.

    Es la transpuesta de ``d_{k+1}``.  Para ``k < 0`` se devuelve la matriz
    de ``0 -> C^0`` (``q`` filas y cero columnas).  Puede tener cero filas
    o cero columnas, pero nunca es ``None``.
    """
    if k < 0:
        q = _contar(n, caras, 0)
        return [[] for _ in range(q)]
    A, _, _, _ = ts._matriz_frontera(n, caras, k + 1)
    return _transponer(A)


def _coordenadas_en_base(base, columnas):
    """Coordenadas enteras de ``columnas`` en la base de columnas de ``base``.

    ``base`` es ``q x r`` de rango columna completo y cada columna de
    ``columnas`` (longitud ``q``) vive en el subgrupo generado por ``base``.
    Se hace **una sola** factorizacion de Smith y se resuelven todas las
    columnas a la vez.  Devuelve ``(coordenadas, ok)``.
    """
    q = len(base)
    r = len(base[0]) if q else 0
    if r == 0:
        ok = all(not any(c) for c in columnas)
        return [[] for _ in columnas], ok
    D, U, V = smith_con_transformaciones(base)
    filas = len(D)
    diagonales = [D[i][i] for i in range(r)]
    resultados = []
    ok = True
    for columna in columnas:
        uc = multiplicar_matriz_vector(U, columna)
        for i in range(r, filas):
            if uc[i] != 0:
                ok = False
        y = [0] * r
        for i in range(r):
            d = diagonales[i]
            if d == 0 or uc[i] % d != 0:
                ok = False
            else:
                y[i] = uc[i] // d
        resultados.append(multiplicar_matriz_vector(V, y))
    return resultados, ok


def _grupo_kernel_cociente(A, B, q):
    """Estructura de ``ker(B) / im(A)``.

    ``A`` es ``q x p`` (mapa ``Z^p -> Z^q``), ``B`` es ``r x q`` (mapa
    ``Z^q -> Z^r``) y ``B A = 0``.  Se devuelve el rango libre y la lista
    de factores de torsion ``> 1`` del cociente, calculados de forma exacta.
    """
    if q == 0:
        return {
            "rango_libre": 0,
            "torsion": [],
            "rango_B": 0,
            "dim_kernel": 0,
            "ok": True,
        }
    if not B:
        kernel = _identidad(q)
        rango_B = 0
    else:
        D, _, V = smith_con_transformaciones(B)
        limite = min(len(D), len(D[0]))
        rango_B = sum(1 for t in range(limite) if D[t][t] != 0)
        kernel = [[V[i][j] for j in range(rango_B, q)] for i in range(q)]
    dim_kernel = q - rango_B
    if dim_kernel == 0:
        return {
            "rango_libre": 0,
            "torsion": [],
            "rango_B": rango_B,
            "dim_kernel": 0,
            "ok": True,
        }
    p = len(A[0]) if A else 0
    if p == 0:
        return {
            "rango_libre": dim_kernel,
            "torsion": [],
            "rango_B": rango_B,
            "dim_kernel": dim_kernel,
            "ok": True,
        }
    columnas = [[A[i][j] for i in range(q)] for j in range(p)]
    coordenadas, ok = _coordenadas_en_base(kernel, columnas)
    X = [[coordenadas[j][i] for j in range(p)] for i in range(dim_kernel)]
    Dx, _, _ = smith_con_transformaciones(X)
    limite = min(len(Dx), len(Dx[0])) if Dx else 0
    rango_X = sum(1 for t in range(limite) if Dx[t][t] != 0)
    torsion = sorted(
        abs(Dx[t][t]) for t in range(limite) if abs(Dx[t][t]) > 1)
    return {
        "rango_libre": dim_kernel - rango_X,
        "torsion": torsion,
        "rango_B": rango_B,
        "dim_kernel": dim_kernel,
        "ok": ok,
    }


# ---------------------------------------------------------------------------
# H_UNI_30: cohomologia entera y teorema de coeficientes universales
# ---------------------------------------------------------------------------

def _cohomologia_entera(n, caras):
    """Cohomologia ordinaria ``H^k(K; Z)`` calculada desde las cofronteras."""
    grupos = []
    for k in range(0, n):
        q = _contar(n, caras, k)
        A = _matriz_delta(n, caras, k - 1)
        B = _matriz_delta(n, caras, k)
        grupo = _grupo_kernel_cociente(A, B, q)
        grupos.append({
            "grado": k,
            "rango_libre": grupo["rango_libre"],
            "torsion": list(grupo["torsion"]),
            "dim_kernel": grupo["dim_kernel"],
            "rango_cofrontera": grupo["rango_B"],
            "ok": grupo["ok"],
        })
    return grupos


def _betti_ordinario(n, caras, hom):
    """Numeros de Betti ordinarios (no reducidos) a partir de los reducidos."""
    reducida = hom["betti_reducida"]
    tiene_vertices = any(S for S in caras)
    ordinario = []
    for k in range(n):
        if k == 0:
            ordinario.append((reducida[1] + 1) if tiene_vertices else 0)
        else:
            ordinario.append(reducida[k + 1] if k + 1 < len(reducida) else 0)
    return ordinario


def _prediccion_uct(n, caras, hom):
    """Prediccion de ``H^k`` por coeficientes universales."""
    beta = _betti_ordinario(n, caras, hom)
    torsion_homologia = hom["torsion"]
    prediccion = []
    for k in range(n):
        torsion_anterior = (
            list(torsion_homologia[k])
            if 0 < k < len(torsion_homologia) else []
        )
        prediccion.append({
            "grado": k,
            "rango_libre": beta[k],
            "torsion": torsion_anterior,
        })
    return beta, prediccion


def cohomologia_entera_smith(n, caras):
    """Cohomologia ``H^*(K; Z)`` y su prediccion por coeficientes universales.

    Calcula ``H^k = ker(delta^k) / im(delta^{k-1})`` de forma exacta y lo
    compara, grado a grado, con ``libre(H_k) + torsion(H_{k-1})``.  Devuelve
    los grupos, la prediccion UCT, la caracteristica de Euler de ambas
    descripciones y banderas de coherencia.
    """
    hom = ts.homologia_entera_smith(n, caras)
    cohomologia = _cohomologia_entera(n, caras)
    beta, prediccion = _prediccion_uct(n, caras, hom)

    grupos = []
    cohomologia_ok = True
    for observado, esperado in zip(cohomologia, prediccion):
        coincide = (
            observado["rango_libre"] == esperado["rango_libre"]
            and observado["torsion"] == esperado["torsion"]
        )
        cohomologia_ok = cohomologia_ok and coincide and observado["ok"]
        grupos.append({
            "grado": observado["grado"],
            "rango_libre": observado["rango_libre"],
            "torsion": list(observado["torsion"]),
            "rango_libre_uct": esperado["rango_libre"],
            "torsion_uct": list(esperado["torsion"]),
            "coincide_uct": coincide,
            "se_cumple": coincide and observado["ok"],
        })

    torsion_homologia = [list(f) for f in hom["torsion"]]
    torsion_uct_ok = True
    for k in range(1, n):
        esperada = torsion_homologia[k] if k < len(torsion_homologia) else []
        observada = grupos[k]["torsion"] if k < len(grupos) else []
        if observada != esperada:
            torsion_uct_ok = False

    euler_cohomologia = sum(
        _signo(g["grado"]) * g["rango_libre"] for g in grupos)
    euler_homologia = sum(_signo(k) * beta[k] for k in range(n))
    euler_ok = euler_cohomologia == euler_homologia

    return {
        "vertices": n,
        "dimension": hom["dimension"],
        "betti_reducida": list(hom["betti_reducida"]),
        "torsion_homologia": torsion_homologia,
        "betti_ordinario": beta,
        "cohomologia": grupos,
        "prediccion_uct": [
            {
                "grado": p["grado"],
                "rango_libre": p["rango_libre"],
                "torsion": list(p["torsion"]),
            }
            for p in prediccion
        ],
        "cohomologia_ok": cohomologia_ok,
        "torsion_uct_ok": torsion_uct_ok,
        "euler_cohomologia": euler_cohomologia,
        "euler_homologia": euler_homologia,
        "euler_ok": euler_ok,
        "se_cumple": cohomologia_ok and torsion_uct_ok and euler_ok,
    }


# ---------------------------------------------------------------------------
# H_UNI_29: conmutatividad reparacion-Alexander
# ---------------------------------------------------------------------------

def auditar_conmutatividad_reparacion_alexander(nombre, n, caras):
    """Reparar y dualizar conmuta con dualizar y borrar la faceta dual.

    Para cada cara minimal no facial ``M`` de ``K`` se comprueba

        (K union {M})*  =  K* \\ {N \\ M}

    y que ``N \\ M`` es una faceta de ``K*``.  Si el complejo reparado sigue
    siendo propio se comprueba ademas la dualidad de Alexander entera sobre
    el complejo reparado.
    """
    if not ax._es_propio(n, caras):
        return {
            "clave": nombre,
            "aplica": False,
            "vertices": n,
            "motivo": "el complejo es el simplex completo: K* no existe",
            "se_cumple": True,
        }

    N = (1 << n) - 1
    dual_K = ax._dual_alexander(n, caras)
    facetas = set(ax._facetas(n, dual_K))
    minimales = sorted(
        ax._minimales_no_caras(n, caras), key=lambda S: (_bits(S), S))
    pasos = []
    for M in minimales:
        reparado = set(caras) | {M}
        dual_reparado = ax._dual_alexander(n, reparado)
        F = N & ~M
        dual_borrado = dual_K - {F}
        conmutan = dual_reparado == dual_borrado
        faceta_ok = F in facetas
        reparado_propio = ax._es_propio(n, reparado)

        hom_reparado = ts.homologia_entera_smith(n, reparado)
        hom_dual = ts.homologia_entera_smith(n, dual_reparado)
        if reparado_propio:
            comparacion = ts._pares_dualidad(
                n,
                hom_reparado["betti_reducida"], hom_reparado["torsion"],
                hom_dual["betti_reducida"], hom_dual["torsion"])
            dualidad_ok = (
                comparacion["betti_ok"] and comparacion["torsion_ok"])
        else:
            dualidad_ok = None

        se_cumple = conmutan and faceta_ok and dualidad_ok is not False
        pasos.append({
            "anadida": M,
            "tamano": _bits(M),
            "complementaria": F,
            "conmutan": conmutan,
            "faceta_complementaria": faceta_ok,
            "reparado_propio": reparado_propio,
            "caras_dual_reparado": len(dual_reparado),
            "caras_dual_borrado": len(dual_borrado),
            "betti_reparado": list(hom_reparado["betti_reducida"]),
            "torsion_reparado": [list(f) for f in hom_reparado["torsion"]],
            "betti_dual": list(hom_dual["betti_reducida"]),
            "torsion_dual": [list(f) for f in hom_dual["torsion"]],
            "dualidad_ok": dualidad_ok,
            "se_cumple": se_cumple,
        })

    return {
        "clave": nombre,
        "aplica": True,
        "vertices": n,
        "minimales": minimales,
        "facetas": sorted(facetas),
        "pasos": pasos,
        "se_cumple": all(paso["se_cumple"] for paso in pasos),
    }


# ---------------------------------------------------------------------------
# H_UNI_31: algebra del h-polinomio
# ---------------------------------------------------------------------------

def multiplicar_polinomios(a, b):
    """Producto exacto de polinomios con coeficientes enteros."""
    if not a or not b:
        return []
    resultado = [0] * (len(a) + len(b) - 1)
    for i, cociente_a in enumerate(a):
        if cociente_a == 0:
            continue
        for j, cociente_b in enumerate(b):
            resultado[i + j] += cociente_a * cociente_b
    return resultado


def auditar_algebra_h_polinomio(base=None, joins=None):
    """h-polinomio bajo el join: unidad, multiplicatividad y palindromia."""
    if base is None:
        base = jn._complejos_base()
    if joins is None:
        joins = jn._definicion_joins(base)

    hv_base = {}
    descriptores = {}
    for nombre, (n, caras) in base.items():
        hv = ts.h_vector_stanley_reisner(n, caras)
        hv_base[nombre] = hv
        descriptores[nombre] = {
            "vertices": n,
            "dimension": hv["dimension"],
            "D": hv["D"],
            "h": list(hv["h"]),
            "evaluacion_1": hv["suma"],
            "f_dim": hv["f_dim"],
            "palindromo": hv["simetria"],
            "evaluacion_menos_uno": hv["evaluacion_menos_uno"],
            "suma_ok": hv["suma_ok"],
            "inversion_ok": hv["inversion_ok"],
            "evaluacion_ok": hv["evaluacion_ok"],
            "se_cumple": hv["se_cumple"],
        }

    hv_unidad = ts.h_vector_stanley_reisner(0, {0})
    unidad = {
        "vertices": 0,
        "h": list(hv_unidad["h"]),
        "es_uno": hv_unidad["h"] == [1],
    }

    productos = {}
    for nombre, definicion in joins.items():
        n, caras = definicion["datos"]
        hv = ts.h_vector_stanley_reisner(n, caras)
        esperado = [1]
        for factor in definicion["factores"]:
            esperado = multiplicar_polinomios(esperado, hv_base[factor]["h"])
        multiplicativo = hv["h"] == esperado
        productos[nombre] = {
            "factores": list(definicion["factores"]),
            "vertices": n,
            "D": hv["D"],
            "h": list(hv["h"]),
            "producto_factores": esperado,
            "multiplicativo": multiplicativo,
            "palindromo": hv["simetria"],
            "evaluacion_1": hv["suma"],
            "f_dim": hv["f_dim"],
            "evaluacion_1_ok": hv["suma"] == hv["f_dim"],
            "se_cumple": (
                multiplicativo
                and hv["suma_ok"]
                and hv["inversion_ok"]
                and hv["evaluacion_ok"]
            ),
        }

    candidatos = sorted(base)
    testigo_unidad = (
        "ciclo_3_frustrado" if "ciclo_3_frustrado" in base else candidatos[0])
    n_unidad, caras_unidad = base[testigo_unidad]
    n_join, caras_join = jn.join_simplicial(
        n_unidad, caras_unidad, 0, {0})
    hv_join = ts.h_vector_stanley_reisner(n_join, caras_join)
    unidad_join = {
        "testigo": testigo_unidad,
        "h": list(hv_base[testigo_unidad]["h"]),
        "h_join_vacio": list(hv_join["h"]),
        "iguales": hv_join["h"] == hv_base[testigo_unidad]["h"],
    }

    descriptores_ok = all(d["se_cumple"] for d in descriptores.values())
    productos_ok = all(p["se_cumple"] for p in productos.values())
    se_cumple = (
        unidad["es_uno"]
        and unidad_join["iguales"]
        and descriptores_ok
        and productos_ok
    )
    return {
        "unidad": unidad,
        "descriptores": descriptores,
        "productos": productos,
        "unidad_join": unidad_join,
        "descriptores_ok": descriptores_ok,
        "productos_ok": productos_ok,
        "se_cumple": se_cumple,
    }


# ---------------------------------------------------------------------------
# Leyes H_UNI_29 - H_UNI_32
# ---------------------------------------------------------------------------

def ley_conmutatividad_reparacion_alexander(conmutatividades=None):
    """H_UNI_29: (K union {M})* = K* \\ {N \\ M}."""
    if conmutatividades is None:
        conmutatividades = {
            nombre: auditar_conmutatividad_reparacion_alexander(
                nombre, n, caras)
            for nombre, (n, caras) in ts._complejos_torsion().items()
        }
    resumen = {}
    for nombre, datos in conmutatividades.items():
        resumen[nombre] = {
            "aplica": datos["aplica"],
            "vertices": datos.get("vertices"),
            "minimales": list(datos.get("minimales", [])),
            "facetas": list(datos.get("facetas", [])),
            "pasos": len(datos.get("pasos", [])),
            "se_cumple": datos["se_cumple"],
        }
    return {
        "nombre": "H_UNI_29",
        "ley": (
            "Sea M una cara minimal no facial de K sobre N = [n] y sea "
            "F = N \\ M.  Entonces F es una faceta de K* y "
            "(K union {M})* = K* \\ {F}: reparar K y dualizar conmuta con "
            "dualizar y borrar la faceta complementaria.  Sobre el complejo "
            "reparado, cuando sigue siendo propio, la dualidad de Alexander "
            "entera conserva sus dos corrimientos."
        ),
        "testigos": resumen,
        "se_cumple": all(t["se_cumple"] for t in resumen.values()),
    }


def ley_cohomologia_uct(cohomologias=None):
    """H_UNI_30: H^k = libre(H_k) + torsion(H_{k-1})."""
    if cohomologias is None:
        cohomologias = {
            nombre: cohomologia_entera_smith(n, caras)
            for nombre, (n, caras) in ts._complejos_torsion().items()
        }
    resumen = {}
    for nombre, datos in cohomologias.items():
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "betti_ordinario": list(datos["betti_ordinario"]),
            "torsion_homologia": [
                list(f) for f in datos["torsion_homologia"]],
            "cohomologia": [
                {
                    "grado": g["grado"],
                    "rango_libre": g["rango_libre"],
                    "torsion": list(g["torsion"]),
                }
                for g in datos["cohomologia"]
            ],
            "cohomologia_ok": datos["cohomologia_ok"],
            "torsion_uct_ok": datos["torsion_uct_ok"],
            "euler_ok": datos["euler_ok"],
            "se_cumple": datos["se_cumple"],
        }
    rp2 = resumen.get("rp2", {})
    return {
        "nombre": "H_UNI_30",
        "ley": (
            "Para un complejo simplicial K y cada k >= 0, el teorema de "
            "coeficientes universales da H^k(K; Z) = libre(H_k(K; Z)) + "
            "torsion(H_{k-1}(K; Z)).  La parte libre se copia del mismo "
            "grado; la torsion sube un grado.  H^k se calcula directamente "
            "como ker(delta^k)/im(delta^{k-1}) desde las cofronteras enteras "
            "y se compara con la prediccion.  RP^2 tiene H_1 = Z/2 y "
            "H^2 = Z/2."
        ),
        "testigos": resumen,
        "rp2_desplazamiento": {
            "torsion_H1": (
                rp2.get("torsion_homologia", [None, None, [2]])[2]
                if len(rp2.get("torsion_homologia", [])) > 2 else None),
            "torsion_H2_cohomologia": next(
                (g["torsion"] for g in rp2.get("cohomologia", [])
                 if g["grado"] == 2), None),
        },
        "se_cumple": all(t["se_cumple"] for t in resumen.values()),
    }


def ley_algebra_h_polinomio(auditoria=None):
    """H_UNI_31: h_{K*L}(t) = h_K(t) * h_L(t), unidad {vacio}."""
    if auditoria is None:
        auditoria = auditar_algebra_h_polinomio()
    productos = {
        nombre: {
            "factores": list(datos["factores"]),
            "h": list(datos["h"]),
            "producto_factores": list(datos["producto_factores"]),
            "multiplicativo": datos["multiplicativo"],
            "palindromo": datos["palindromo"],
            "se_cumple": datos["se_cumple"],
        }
        for nombre, datos in auditoria["productos"].items()
    }
    return {
        "nombre": "H_UNI_31",
        "ley": (
            "Con h_K(t) = suma_i h_i t^i el h-vector de Stanley-Reisner, el "
            "join simplicial es multiplicativo: h_{K*L}(t) = h_K(t) h_L(t).  "
            "El complejo {vacio} es la unidad (h = 1).  Para esferas el "
            "h-polinomio es palindromo, h(t) = t^D h(1/t); RP^2 lo rompe.  "
            "Se conservan h(1) = f_dim, la inversion exacta y la evaluacion "
            "en -1."
        ),
        "unidad": auditoria["unidad"],
        "unidad_join": auditoria["unidad_join"],
        "productos": productos,
        "descriptores_ok": auditoria["descriptores_ok"],
        "productos_ok": auditoria["productos_ok"],
        "se_cumple": auditoria["se_cumple"],
    }


def ley_cierre_coherencia(cohomologias, conmutatividades, algebra):
    """H_UNI_32: las tres leyes nuevas son mutuamente coherentes."""
    pruebas = []
    for nombre in sorted(cohomologias):
        pruebas.append({
            "prueba": "coeficientes_universales:" + nombre,
            "se_cumple": cohomologias[nombre]["se_cumple"],
        })
    for nombre in sorted(conmutatividades):
        pruebas.append({
            "prueba": "reparacion_alexander:" + nombre,
            "se_cumple": conmutatividades[nombre]["se_cumple"],
        })
    pruebas.append({
        "prueba": "algebra_h_polinomio",
        "se_cumple": algebra["se_cumple"],
    })

    rp2 = cohomologias.get("rp2", {})
    torsion_homologia = rp2.get("torsion_homologia", [])
    torsion_H1 = (
        list(torsion_homologia[2]) if len(torsion_homologia) > 2 else [])
    torsion_H2 = next(
        (list(g["torsion"]) for g in rp2.get("cohomologia", [])
         if g["grado"] == 2), [])
    desplazamiento_ok = torsion_H1 == torsion_H2 == [2]
    pruebas.append({
        "prueba": "rp2_desplazamiento_T1_a_H2",
        "se_cumple": desplazamiento_ok,
    })

    return {
        "nombre": "H_UNI_32",
        "ley": (
            "Cierre de coherencia de v0.8.0: en todos los testigos la "
            "cohomologia calculada coincide con la prediccion de coeficientes "
            "universales; la reparacion conmuta con la dualidad de Alexander "
            "en todos los complejos propios; el h-polinomio es multiplicativo "
            "bajo el join con {vacio} como unidad.  En RP^2 la torsion "
            "T_1 = Z/2 de la homologia reaparece como H^2 = Z/2, el mismo "
            "desplazamiento en las dos descripciones."
        ),
        "pruebas": pruebas,
        "se_cumple": all(p["se_cumple"] for p in pruebas),
    }


# ---------------------------------------------------------------------------
# Bloque del recibo
# ---------------------------------------------------------------------------

def construir_cohomologia():
    """Bloque ``cohomologia_uct_y_h_algebra`` del recibo, determinista."""
    complejos = ts._complejos_torsion()
    cohomologias = {
        nombre: cohomologia_entera_smith(n, caras)
        for nombre, (n, caras) in complejos.items()
    }
    conmutatividades = {
        nombre: auditar_conmutatividad_reparacion_alexander(nombre, n, caras)
        for nombre, (n, caras) in complejos.items()
    }
    base = jn._complejos_base()
    joins = jn._definicion_joins(base)
    algebra = auditar_algebra_h_polinomio(base, joins)

    leyes = {
        "H_UNI_29":
            ley_conmutatividad_reparacion_alexander(conmutatividades),
        "H_UNI_30": ley_cohomologia_uct(cohomologias),
        "H_UNI_31": ley_algebra_h_polinomio(algebra),
    }
    leyes["H_UNI_32"] = ley_cierre_coherencia(
        cohomologias, conmutatividades, algebra)
    nombres = ("H_UNI_29", "H_UNI_30", "H_UNI_31", "H_UNI_32")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)

    return {
        "cohomologias": cohomologias,
        "conmutatividad": conmutatividades,
        "h_algebra": algebra,
        "leyes": leyes,
        "todas": leyes["todas"],
        "limites": {
            "cohomologia_no_reducida": (
                "H^k se calcula para k >= 0 en el complejo de cocadenas "
                "ordinario, sin aumentar con la cara vacia.  El convenio "
                "reducido b~_k = b_k para k >= 1 y b~_0 = b_0 - 1 se "
                "conserva en la parte de homologia."
            ),
            "desplazamiento_uct": (
                "la parte libre de H^k es la de H_k, pero la torsion es la "
                "de H_{k-1}: usar el mismo grado para ambas es el error que "
                "RP^2 detecta (H_1 = Z/2, H^2 = Z/2)."
            ),
            "reparacion_dual": (
                "la identidad de conjuntos (K union {M})* = K* \\ {N \\ M} es "
                "exacta, pero la dualidad de Alexander solo se contrasta "
                "cuando el complejo reparado sigue siendo propio; el simplex "
                "completo no tiene dual y se omite."
            ),
            "h_polinomio_join": (
                "la multiplicatividad h_{K*L} = h_K h_L se verifica en los "
                "joins canonicos; no se enuncia para un producto arbitrario "
                "de complejos que no sea el join simplicial."
            ),
            "testigos_finitos": (
                "las leyes se verifican en los ocho testigos de v0.7.0 y en "
                "los seis joins canonicos; no se postula un teorema universal "
                "sobre cohomologia de cualquier complejo."
            ),
        },
        "lectura": (
            "La cohomologia entera no es la homologia con los indices "
            "iguales: la torsion se desplaza un grado.  Esa diferencia es "
            "precisamente la que hace que reparar una cara y dualizar "
            "conmute con dualizar y borrar una faceta.  El h-polinomio "
            "convierte el join en producto de polinomios y la esfera en "
            "palindromo; RP^2, que ya rompia la simetria del h-vector, "
            "vuelve a delatar el defecto en H^2."
        ),
    }
