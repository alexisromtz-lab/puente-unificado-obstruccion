"""Lentes 1 y 5: cohomologia, holonomia, copa, Massey y Stokes discreto.

La red se modela como un complejo celular de dimension 1 (vertices y
aristas).  Sobre F_2 el operador borde ``d_1`` tiene rango ``n-1`` en un
ciclo conexo, de modo que ``dim H^1 = 1``: el ciclo es la *capacidad* de
obstruccion.  La obstruccion *efectiva* es la clase de la inhomogeneidad
``b = (1,...,1)`` en ``H^1``; es no nula exactamente cuando ``k`` es impar.

El teorema de Stokes discreto aparece en dos caras equivalentes:

* periodo sobre el 1-ciclo fundamental: ``<b, z> = sum_e b_e`` (mod 2);
* curvatura sobre la 2-celda que rellena el ciclo: ``d^1 b`` evaluada en
  la 2-celda, que vale la misma suma.

Un 1-cociclo cerrado con periodo no nulo no puede ser borde de ninguna
2-cadena entera: si ``z = d_2 w`` entonces ``<b,z> = <d^1 b, w>``; pero
``d^1 b`` es la curvatura no nula.  Esa es la certificacion dual de que no
existe relleno entero.

Ademas se incluye un motor de algebra diferencial graduada (CDGA) para
producto copa y producto de Massey.  En un grafo (dimension 1) el producto
copa y el de Massey son identicamente nulos por dimension: la obstruccion es
primaria.  Para demostrar que el detector no es vacio se evalua sobre el
modelo de Heisenberg, donde ``<a,a,b> = [ac] != 0``.
"""

from fractions import Fraction
from itertools import combinations

from .exacto import (
    fr,
    fstr,
    invariantes_smith,
    rango_mod_p,
    rref_fracciones,
    rref_mod_p,
    resolver_fracciones,
    resolver_mod_p,
)


# ---------------------------------------------------------------------------
# Cohomologia celular sobre F_2
# ---------------------------------------------------------------------------

def _reducir_mod_span(v, generadores):
    """Representante canonico de ``v`` modulo el span de ``generadores``.

    ``v`` y los generadores son listas de enteros/Fractions de la misma
    longitud.  Se reduce la matriz de generadores a RREF y se eliminan de
    ``v`` las coordenadas pivote.  El residuo es canonico: dos vectores de la
    misma clase producen el mismo residuo.
    """
    d = len(v)
    if not generadores:
        return [fr(x) for x in v]
    R, pivotes, _ = rref_fracciones(generadores)
    residuo = [fr(x) for x in v]
    for fila, col in enumerate(pivotes):
        if residuo[col] != 0:
            factor = residuo[col]
            for j in range(d):
                residuo[j] -= factor * R[fila][j]
    return residuo


def _en_span(v, generadores):
    residuo = _reducir_mod_span(v, generadores)
    return all(x == 0 for x in residuo)


def _reducir_mod_span_fp(v, generadores, p):
    """Version modular (F_p) del representante canonico de una clase."""
    if not generadores:
        return [int(x) % p for x in v]
    R, pivotes, _ = rref_mod_p(generadores, p)
    residuo = [int(x) % p for x in v]
    for fila, col in enumerate(pivotes):
        if residuo[col] % p:
            factor = residuo[col]
            for j in range(len(residuo)):
                residuo[j] = (residuo[j] - factor * R[fila][j]) % p
    return [x % p for x in residuo]


def _columnas_como_vectores(matriz):
    """Columnas de una matriz como lista de vectores."""
    if not matriz:
        return []
    m = len(matriz)
    n = len(matriz[0])
    return [[fr(matriz[i][j]) for i in range(m)] for j in range(n)]


def analizar_simplicial(instancia):
    """Betti, clase de holonomia, Stokes y torsion entera."""
    n = instancia.vertices
    m = instancia.m
    B1 = instancia.incidencia(orientada=False)  # n x m
    rango = rango_mod_p(B1, 2)
    dim_h0 = n - rango
    dim_h1 = m - rango
    dim_h2 = 0  # el 1-esqueleto no tiene 2-celdas
    # delta^0 = B1^T (m x n); resolvemos delta^0 x = b sobre F_2
    delta0 = [[B1[i][e] for i in range(n)] for e in range(m)]
    b = instancia.vector_b()
    sol = resolver_mod_p(delta0, b, 2)
    clase_no_nula = not sol["consistente"]
    # representante canonico de b modulo im(delta^0), sobre F_2
    columnas = _columnas_como_vectores(delta0)
    columnas_int = [[int(x) % 2 for x in col] for col in columnas]
    residuo = _reducir_mod_span_fp([x % 2 for x in b], columnas_int, 2)
    residuo = [int(x) % 2 for x in residuo]
    # periodo entero y mod 2
    periodo_entero = sum(b)
    periodo_mod2 = periodo_entero % 2
    # curvatura en la 2-celda que rellena el ciclo
    curvatura = sum(b) % 2
    # torsion entera de la matriz de paridad A (filas = aristas)
    A = instancia.matriz_paridad()
    smith = invariantes_smith(A)
    # existencia de solucion entera
    sol_q, info_q = resolver_fracciones(A, b)
    entera = False
    if sol_q is not None:
        entera = all(x.denominator == 1 for x in sol_q)
        if entera:
            for v in info_q["nulidad"]:
                if any(c.denominator != 1 for c in v):
                    entera = False
                    break
    # 2b en la imagen entera (orden de la obstruccion)
    sol_2b, _ = resolver_fracciones(A, [2 * x for x in b])
    dos_b_entera = (
        sol_2b is not None
        and all(x.denominator == 1 for x in sol_2b)
    )
    orden = 1 if entera else (2 if dos_b_entera else None)
    # pairing de Stokes: <b,z> con z el ciclo fundamental (todas las aristas)
    z = [1] * m
    emparejamiento = sum((b[e] % 2) * (z[e] % 2) for e in range(m)) % 2
    return {
        "vertices": n,
        "aristas": m,
        "rango_borde": rango,
        "dim_H0": dim_h0,
        "dim_H1": dim_h1,
        "dim_H2": dim_h2,
        "betti": [dim_h0, dim_h1, dim_h2],
        "dim_H1_es_capacidad": dim_h1,
        "clase_holonomia_no_nula": clase_no_nula,
        "holonomia": instancia.holonomia,
        "residuo_clase_mod2": residuo,
        "periodo_entero": periodo_entero,
        "periodo_mod2": periodo_mod2,
        "curvatura_2_celda": curvatura,
        "emparejamiento_stokes_mod2": emparejamiento,
        "stokes_no_nulo": bool(emparejamiento % 2),
        "relleno_entero": bool(entera),
        "solucion_entera": entera,
        "solucion_racional": sol_q,
        "orden_obstruccion": orden,
        "dos_b_en_imagen_entera": dos_b_entera,
        "smith": smith,
        "torsion": smith["torsion"],
        "lectura": (
            "H^1 = 1 es la capacidad topologica del ciclo; la clase [b] es "
            "no nula y por tanto no hay 0-cocadena que cierre las aristas."
            if clase_no_nula
            else "La clase [b] se anula: el ciclo admite potencial global."
        ),
    }


# ---------------------------------------------------------------------------
# CDGA finita: algebra graduada con diferencial y producto
# ---------------------------------------------------------------------------

class AlgebraGrados:
    """Algebra graduada finita con diferencial ``d`` y producto bilineal."""

    def __init__(self):
        self.nombres = []
        self.grados = []
        self.producto = {}
        self.diferencial = {}

    def agregar(self, nombre, grado):
        idx = len(self.nombres)
        self.nombres.append(nombre)
        self.grados.append(int(grado))
        return idx

    def indices(self, grado):
        return [i for i, g in enumerate(self.grados) if g == grado]

    def aplicar_d(self, v):
        salida = {}
        for i, coef in v.items():
            for j, c in self.diferencial.get(i, {}).items():
                salida[j] = salida.get(j, Fraction(0)) + coef * c
        return {k: c for k, c in salida.items() if c != 0}

    def multiplicar(self, v, w):
        salida = {}
        for i, a in v.items():
            for j, b in w.items():
                for k, c in self.producto.get((i, j), {}).items():
                    salida[k] = salida.get(k, Fraction(0)) + a * b * c
        return {k: c for k, c in salida.items() if c != 0}

    def es_cerrado(self, v):
        return not self.aplicar_d(v)

    def matriz_d(self, grado):
        filas = self.indices(grado + 1)
        cols = self.indices(grado)
        M = [[Fraction(0) for _ in cols] for _ in filas]
        pos_fila = {idx: i for i, idx in enumerate(filas)}
        pos_col = {idx: j for j, idx in enumerate(cols)}
        for j, idx in enumerate(cols):
            for destino, coef in self.diferencial.get(idx, {}).items():
                if destino in pos_fila:
                    M[pos_fila[destino]][j] = coef
        return M

    def rango_d(self, grado):
        M = self.matriz_d(grado)
        if not M or not M[0]:
            return 0
        return rref_fracciones(M)[2]

    def dim_H(self, grado):
        dim_c = len(self.indices(grado))
        rango_salida = self.rango_d(grado)
        rango_entrada = self.rango_d(grado - 1) if grado > 0 else 0
        return dim_c - rango_salida - rango_entrada

    def imagen(self, grado):
        """Base de im(d_{grado-1}) como vectores de C^grado."""
        if grado <= 0:
            return []
        M = self.matriz_d(grado - 1)
        if not M:
            return []
        # columnas de M
        return _columnas_como_vectores(M)

    def base_grado(self, grado):
        return self.indices(grado)

    def vector(self, grado, coefs):
        """Convierte un dict de indices a vector denso del grado."""
        indices = self.indices(grado)
        pos = {idx: i for i, idx in enumerate(indices)}
        v = [Fraction(0) for _ in indices]
        for idx, c in coefs.items():
            if idx in pos:
                v[pos[idx]] = c
        return v

    def de_vector(self, grado, v):
        indices = self.indices(grado)
        return {idx: c for idx, c in zip(indices, v) if c != 0}

    def reducir_clase(self, v, grado):
        """Reduce un vector de C^grado modulo im(d_{grado-1})."""
        return _reducir_mod_span(v, self.imagen(grado))

    def clase(self, coefs, grado):
        v = self.vector(grado, coefs)
        return self.reducir_clase(v, grado)

    def preimagen(self, coefs, grado_destino):
        """Resuelve d_{grado_destino-1} u = coefs."""
        M = self.matriz_d(grado_destino - 1)
        if not M:
            return None
        b = self.vector(grado_destino, coefs)
        sol, info = resolver_fracciones(M, b)
        if sol is None:
            return None
        return self.de_vector(grado_destino - 1, sol)

    def copa(self, a, b, grado_a, grado_b):
        """Producto copa de dos clases cerradas (devuelve clase reducida)."""
        pa = self.multiplicar(a, b)
        return self.clase(pa, grado_a + grado_b)

    def massey(self, a, b, c, p, q, r):
        """Producto de Massey triple ``<a,b,c>``.

        Requiere ``a.b`` y ``b.c`` exactos.  Devuelve un diccionario con la
        clase, su grado y la indeterminacion.
        """
        if not (self.es_cerrado(a) and self.es_cerrado(b) and self.es_cerrado(c)):
            return {"definido": False, "razon": "alguna clase no es cerrada"}
        ab = self.multiplicar(a, b)
        bc = self.multiplicar(b, c)
        u = self.preimagen(ab, p + q) if ab else {}
        v = self.preimagen(bc, q + r) if bc else {}
        if u is None or v is None:
            return {
                "definido": False,
                "razon": "a.b o b.c no son exactos (Massey no definido)",
            }
        signo = -1 if (p % 2 == 1) else 1  # (-1)^(p+1)
        w = self.multiplicar(a, v)
        w2 = self.multiplicar(u, c)
        for k, val in w2.items():
            w[k] = w.get(k, Fraction(0)) + signo * val
        w = {k: val for k, val in w.items() if val != 0}
        grado_w = p + q + r - 1
        if self.aplicar_d(w):
            return {"definido": False, "razon": "la clase de Massey no es cerrada"}
        clase_w = self.clase(w, grado_w)
        # indeterminacion: a.H^{q+r-1} + H^{p+q-1}.c
        indet = []
        for grado_h in {q + r - 1, p + q - 1}:
            for idx in self.indices(grado_h):
                base = {idx: Fraction(1)}
                if self.es_cerrado(base):
                    if grado_h == q + r - 1:
                        prod = self.multiplicar(a, base)
                    else:
                        prod = self.multiplicar(base, c)
                    indet.append(self.clase(prod, grado_w))
        en_indet = _en_span(
            clase_w,
            [self.vector(grado_w, self.de_vector(grado_w, x)) for x in indet],
        ) if indet else all(x == 0 for x in clase_w)
        return {
            "definido": True,
            "grado": grado_w,
            "clase": clase_w,
            "no_nulo": not all(x == 0 for x in clase_w) and not en_indet,
            "en_indeterminacion": bool(en_indet),
            "u": u,
            "v": v,
            "w": w,
        }


def _base_exterior(nombres):
    """Base del algebra exterior sobre generadores de grado 1."""
    base = [()]
    for k in range(1, len(nombres) + 1):
        for sub in combinations(range(len(nombres)), k):
            base.append(sub)
    return base


def _signo_wedge(a, b):
    """Signo de a^b al reordenar; 0 si comparten generador."""
    if set(a) & set(b):
        return 0
    inversiones = sum(1 for x in a for y in b if x > y)
    return -1 if inversiones % 2 else 1


def modelo_heisenberg():
    """CDGA del nilmanifold de Heisenberg: da = db = 0, dc = a.b.

    Es el testigo no vacio del detector de Massey: ``<a,a,b> = [ac] != 0``.
    """
    al = AlgebraGrados()
    nombres = ["a", "b", "c"]
    base = _base_exterior(nombres)
    mapa = {}        # tupla de nombres -> indice del algebra
    mapa_idx = {}    # tupla de indices -> indice del algebra
    for sub in base:
        etiqueta = "1" if not sub else "".join(nombres[i] for i in sub)
        i_al = al.agregar(etiqueta, len(sub))
        mapa[tuple(nombres[i] for i in sub)] = i_al
        mapa_idx[sub] = i_al
    # productos
    for sa in base:
        for sb in base:
            signo = _signo_wedge(sa, sb)
            if signo == 0:
                continue
            sc = tuple(sorted(sa + sb))
            al.producto[(mapa_idx[sa], mapa_idx[sb])] = {
                mapa_idx[sc]: Fraction(signo)
            }
    # diferencial: d(c) = a.b
    al.diferencial[mapa[("c",)]] = {mapa[("a", "b")]: Fraction(1)}
    return al, mapa, nombres


def modelo_ciclo(holonomia):
    """CDGA minimo del ciclo con curvatura ``h``.

    Generadores: ``1`` (grado 0), ``w`` (grado 1), ``u`` (grado 2,
    curvatura) y ``t`` (grado 2, armonico).  ``d w = h u``, ``d u = d t = 0``.

    * ``h = 1``: la clase de ``w`` es exacta, ``H^1 = 0`` y la curvatura
      ``[u]`` es no nula en ``H^2``.
    * ``h = 0``: el ciclo es plano, ``H^1 = 1`` y ``H^2 = 2``.
    """
    al = AlgebraGrados()
    i1 = al.agregar("1", 0)
    iw = al.agregar("w", 1)
    iu = al.agregar("u", 2)
    it = al.agregar("t", 2)
    iwu = al.agregar("wu", 3)
    iwt = al.agregar("wt", 3)
    # productos (algebra exterior sobre w,u,t)
    al.producto[(i1, i1)] = {i1: Fraction(1)}
    for i in (iw, iu, it, iwu, iwt):
        al.producto[(i1, i)] = {i: Fraction(1)}
        al.producto[(i, i1)] = {i: Fraction(1)}
    al.producto[(iw, iu)] = {iwu: Fraction(1)}
    al.producto[(iu, iw)] = {iwu: Fraction(-1)}
    al.producto[(iw, it)] = {iwt: Fraction(1)}
    al.producto[(it, iw)] = {iwt: Fraction(-1)}
    al.producto[(iu, it)] = {}
    al.producto[(it, iu)] = {}
    for i in (iw, iu, it, iwu, iwt):
        al.producto[(i, i)] = {}
    for i in (iwu, iwt):
        for j in (iw, iu, it, iwu, iwt):
            al.producto[(i, j)] = {}
            al.producto[(j, i)] = {}
    al.diferencial[iw] = ({iu: Fraction(1)} if holonomia else {})
    return al, {"1": i1, "w": iw, "u": iu, "t": it, "wu": iwu, "wt": iwt}


def _resumen_cdga(al, grados_max=3):
    dims = [al.dim_H(k) for k in range(grados_max + 1)]
    return dims


def validar_massey():
    """Evalua el detector sobre Heisenberg y sobre los dos ciclos."""
    al, mapa, nombres = modelo_heisenberg()
    dims = _resumen_cdga(al, 3)
    a = {mapa[("a",)]: Fraction(1)}
    b = {mapa[("b",)]: Fraction(1)}
    c = {mapa[("c",)]: Fraction(1)}
    # a.a = 0; a.b = d(c); <a,a,b> = [a.c]
    massey = al.massey(a, a, b, 1, 1, 1)
    copa_ab = al.copa(a, b, 1, 1)
    copa_aa = al.copa(a, a, 1, 1)
    # indeterminacion explicita
    return {
        "modelo": "heisenberg",
        "dim_H": dims,
        "copa_a_b": copa_ab,
        "copa_a_a": copa_aa,
        "massey_a_a_b": {
            "definido": massey["definido"],
            "grado": massey.get("grado"),
            "clase": massey.get("clase"),
            "no_nulo": massey.get("no_nulo"),
            "en_indeterminacion": massey.get("en_indeterminacion"),
            "u": massey.get("u"),
            "v": massey.get("v"),
        },
        "lectura": (
            "a.b = d(c) es exacto, pero <a,a,b> = [a.c] es no nulo en H^2: "
            "el detector de obstrucciones secundarias funciona."
        ),
    }


def validar_ciclos():
    """Massey y copa sobre los modelos de ciclo frustrado y consistente."""
    salida = {}
    for etiqueta, h in (("frustrado_h1", 1), ("consistente_h0", 0)):
        al, mapa = modelo_ciclo(h)
        dims = _resumen_cdga(al, 3)
        w = {mapa["w"]: Fraction(1)}
        if h == 0:
            copa = al.copa(w, w, 1, 1)
            massey = al.massey(w, w, w, 1, 1, 1)
            bloque_copa = {
                "clase": copa,
                "no_nulo": any(x != 0 for x in copa),
            }
            bloque_massey = {
                "definido": massey["definido"],
                "grado": massey.get("grado"),
                "clase": massey.get("clase"),
                "no_nulo": massey.get("no_nulo"),
                "en_indeterminacion": massey.get("en_indeterminacion"),
                "razon": "w.w = 0: en un grafo no hay productos de grado 2.",
            }
            curvatura_clase = None
        else:
            bloque_copa = {
                "clase": None,
                "no_nulo": False,
                "razon": "H^1 = 0: no hay clases de grado 1 que multiplicar.",
            }
            bloque_massey = {
                "definido": False,
                "grado": None,
                "clase": None,
                "no_nulo": False,
                "en_indeterminacion": None,
                "razon": "H^1 = 0: la clase [w] es exacta (d w = u).",
            }
            curvatura_clase = {"no_nulo": True, "grado": 2}
        salida[etiqueta] = {
            "h": h,
            "dim_H": dims,
            "dim_H1_capacidad": dims[1],
            "copa_w_w": bloque_copa,
            "massey_w_w_w": bloque_massey,
            "curvatura": h,
            "clase_curvatura": curvatura_clase,
        }
    return salida


def analizar(instancia):
    simplicial = analizar_simplicial(instancia)
    # el 1-esqueleto no tiene 2-celdas: copa y Massey nulos por dimension
    return {
        "simplicial": simplicial,
        "copa": {
            "definida": True,
            "valor": None,
            "no_nulo": False,
            "razon": (
                "dim H^2 = 0 en un complejo de dimension 1: todo producto "
                "copa de clases de grado 1 es nulo."
            ),
        },
        "massey": {
            "definido": True,
            "valor": None,
            "no_nulo": False,
            "indeterminacion": None,
            "razon": (
                "dim H^2 = 0: el producto de Massey de tres clases de grado 1 "
                "vive en H^2 = 0.  La obstruccion es primaria (H^1), no "
                "secundaria.  El detector se valida en el modelo de Heisenberg."
            ),
        },
    }
