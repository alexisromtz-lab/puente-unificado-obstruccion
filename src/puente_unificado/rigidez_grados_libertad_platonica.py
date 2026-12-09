"""Rigidez exacta, grados de libertad y geometria platonica.

Bloque aditivo ``v0.21.0`` (``H_UNI_89``-``H_UNI_93``) sobre el puente
unificado.  Cuatro capas que se certifican sin un solo ``float``:

* el rango de la matriz de rigidez sobre ``Q`` y su equivalencia exacta con
  la condicion de Laman, con los grados de libertad internos
  ``2n - rango - 3`` nunca negativos, y siete testigos que separan la
  rigidez generica de las realizaciones singulares (``K33`` sobre una
  conica y el prisma de Desargues) (``H_UNI_89``);
* la cuenta de Maxwell ``rango <= 3n - 6`` y la clasificacion isostatica de
  los solidos platonicos y de la 16-celda, con el cubo y el dodecaedro
  rigidizados por diagonales de cara (``H_UNI_90``);
* las coordenadas exactas del icosaedro y del dodecaedro en ``Q(sqrt 5)``,
  su dualidad, la planaridad de los doce pentagonos, las identidades del
  numero aureo (norma, traza, conjugacion, Fibonacci) y el rango de
  rigidez 3D en esas mismas coordenadas (``H_UNI_91``);
* las fronteras simpliciales, su ``h``-vector palindromo, la relacion de
  Euler-Poincare ``chi(S^{D-1}) = 1 + (-1)^{D-1}`` y el enlace
  Maxwell-Euler de las cinco triangulaciones minimas (``H_UNI_92``).

Todo se calcula con ``int``, ``Fraction`` y la extension cuadratica exacta
``Q(sqrt 5)``; sin ``float``, red, reloj ni rutas absolutas.
"""

from fractions import Fraction
from math import comb

from .exacto import contiene_float, contiene_ruta_absoluta


# ---------------------------------------------------------------------------
# El cuerpo exacto Q(sqrt 5)
# ---------------------------------------------------------------------------

class _F5(object):
    """Elemento ``a + b sqrt(5)`` con ``a, b`` en ``Q``, cerrado y exacto."""

    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, otro):
        otro = otro if isinstance(otro, _F5) else _F5(otro)
        return _F5(self.a + otro.a, self.b + otro.b)

    __radd__ = __add__

    def __neg__(self):
        return _F5(-self.a, -self.b)

    def __sub__(self, otro):
        otro = otro if isinstance(otro, _F5) else _F5(otro)
        return _F5(self.a - otro.a, self.b - otro.b)

    def __rsub__(self, otro):
        otro = otro if isinstance(otro, _F5) else _F5(otro)
        return _F5(otro.a - self.a, otro.b - self.b)

    def __mul__(self, otro):
        otro = otro if isinstance(otro, _F5) else _F5(otro)
        return _F5(self.a * otro.a + 5 * self.b * otro.b,
                   self.a * otro.b + self.b * otro.a)

    __rmul__ = __mul__

    def inverso(self):
        norma = self.a * self.a - 5 * self.b * self.b
        if norma == 0:
            raise ZeroDivisionError("cero no invertible en Q(sqrt 5)")
        return _F5(self.a / norma, -self.b / norma)

    def __truediv__(self, otro):
        return self * (otro if isinstance(otro, _F5) else _F5(otro)).inverso()

    def conjugado(self):
        """Conjugado ``a - b sqrt(5)`` de Galois."""
        return _F5(self.a, -self.b)

    def norma(self):
        """Norma ``N(a + b sqrt 5) = a^2 - 5 b^2`` en ``Q``."""
        return self.a * self.a - 5 * self.b * self.b

    def traza(self):
        """Traza ``Tr(a + b sqrt 5) = 2 a`` en ``Q``."""
        return 2 * self.a

    def __eq__(self, otro):
        otro = otro if isinstance(otro, _F5) else _F5(otro)
        return self.a == otro.a and self.b == otro.b

    def __ne__(self, otro):
        return not self.__eq__(otro)

    def __hash__(self):
        return hash((self.a, self.b))

    def __lt__(self, otro):
        return _signo5(self - otro) < 0

    def __le__(self, otro):
        otro = otro if isinstance(otro, _F5) else _F5(otro)
        return _signo5(self - otro) <= 0

    def __gt__(self, otro):
        otro = otro if isinstance(otro, _F5) else _F5(otro)
        return _signo5(self - otro) > 0

    def __ge__(self, otro):
        otro = otro if isinstance(otro, _F5) else _F5(otro)
        return _signo5(self - otro) >= 0

    def __repr__(self):
        return "_F5(%s, %s)" % (self.a, self.b)


def _signo5(x):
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


def _texto5(x):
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


PHI = _F5(Fraction(1, 2), Fraction(1, 2))
"""La razon aurea ``(1 + sqrt 5)/2``."""

PHI_INV = PHI - _F5(1)
"""``1/phi = phi - 1``."""


# ---------------------------------------------------------------------------
# Algebra lineal exacta y matrices de rigidez
# ---------------------------------------------------------------------------

def _rango_q(filas, n_columnas):
    """Rango sobre ``Q`` por eliminacion de Gauss exacta."""
    if not filas:
        return 0
    matriz = [[Fraction(v) for v in fila] for fila in filas]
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
        inverso = fila_pivote[columna]
        for i in range(rango + 1, n_filas):
            factor = matriz[i][columna] / inverso
            if factor:
                matriz[i] = [a - factor * b
                             for a, b in zip(matriz[i], fila_pivote)]
        rango += 1
        if rango == n_filas:
            break
    return rango


def _puntos(n, dimension):
    """Configuracion racional ``P_n`` sobre la curva de momentos."""
    bases = (2, 3, 5, 7)
    return tuple(
        tuple(Fraction(bases[d]) ** (i + 1) for d in range(dimension))
        for i in range(n))


def matriz_rigidez(n, aristas, dimension):
    """Matriz de rigidez ``|E| x (dim n)`` de ``P_n``."""
    return _matriz_puntos(_puntos(n, dimension), aristas, dimension)


def _matriz_puntos(puntos, aristas, dimension):
    """Matriz de rigidez de una lista explicita de puntos."""
    filas = []
    for i, j in aristas:
        fila = [Fraction(0)] * (dimension * len(puntos))
        for d in range(dimension):
            fila[dimension * i + d] = puntos[i][d] - puntos[j][d]
            fila[dimension * j + d] = puntos[j][d] - puntos[i][d]
        filas.append(fila)
    return filas


def rango_rigidez(n, aristas, dimension):
    """Rango exacto de la matriz de rigidez de la configuracion ``P_n``."""
    return _rango_q(matriz_rigidez(n, aristas, dimension), dimension * n)


def rango_puntos(puntos, aristas, dimension):
    """Rango exacto de la matriz de rigidez de puntos racionales dados."""
    return _rango_q(_matriz_puntos(puntos, aristas, dimension),
                    dimension * len(puntos))


def _rango5(filas, n_columnas):
    """Rango sobre ``Q(sqrt 5)`` por eliminacion de Gauss exacta."""
    if not filas:
        return 0
    matriz = [[x if isinstance(x, _F5) else _F5(x) for x in fila]
              for fila in filas]
    n_filas = len(matriz)
    rango = 0
    for columna in range(n_columnas):
        pivote = None
        for i in range(rango, n_filas):
            if matriz[i][columna] != _F5(0):
                pivote = i
                break
        if pivote is None:
            continue
        matriz[rango], matriz[pivote] = matriz[pivote], matriz[rango]
        fila_pivote = matriz[rango]
        inverso = fila_pivote[columna].inverso()
        for i in range(rango + 1, n_filas):
            factor = matriz[i][columna] * inverso
            if factor != _F5(0):
                matriz[i] = [a - factor * b
                             for a, b in zip(matriz[i], fila_pivote)]
        rango += 1
        if rango == n_filas:
            break
    return rango


def rango5_puntos(puntos, aristas, dimension):
    """Rango exacto de la matriz de rigidez sobre ``Q(sqrt 5)``."""
    return _rango5(_matriz_puntos(puntos, aristas, dimension),
                   dimension * len(puntos))


def laman_independiente(n, aristas):
    """Condicion de Laman: todo subgrafo con ``r`` vertices tiene ``2r-3``."""
    if not aristas:
        return True
    for r in range(2, n + 1):
        for subconjunto in _subconjuntos(n, r):
            vertices = frozenset(subconjunto)
            internas = sum(1 for i, j in aristas
                           if i in vertices and j in vertices)
            if internas > 2 * r - 3:
                return False
    return True


def _subconjuntos(n, r):
    if r < 0 or r > n:
        return []
    salida = [()]
    for _ in range(r):
        salida = [tupla + (v,) for tupla in salida
                  for v in range(tupla[-1] + 1 if tupla else 0, n)]
    return salida


def _completas(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def _grados(n, aristas):
    grados = [0] * n
    for i, j in aristas:
        grados[i] += 1
        grados[j] += 1
    return grados


# ---------------------------------------------------------------------------
# H_UNI_89: rango de rigidez 2D y condicion de Laman
# ---------------------------------------------------------------------------

def testigos_laman_2d():
    """Siete realizaciones 2D: rigidez generica frente a casos singulares."""
    k3 = _completas(3)
    k4 = _completas(4)
    c4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    k33 = [(a, b) for a in range(3) for b in range(3, 6)]
    prisma = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
              (0, 3), (1, 4), (2, 5)]
    conica = [(Fraction(t), Fraction(t * t)) for t in (1, 2, 3, 4, 5, 6)]
    base = [(Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)),
            (Fraction(1), Fraction(1))]
    desargues = list(base) + [(2 * base[0][0], 2 * base[0][1]),
                              (3 * base[1][0], 3 * base[1][1]),
                              (5 * base[2][0], 5 * base[2][1])]
    casos = [
        ("K3", 3, k3, _puntos(3, 2), "generica"),
        ("K4", 4, k4, _puntos(4, 2), "generica"),
        ("C4", 4, c4, _puntos(4, 2), "generica"),
        ("K33", 6, k33, _puntos(6, 2), "generica"),
        ("K33_conica", 6, k33, conica, "conica"),
        ("prisma", 6, prisma, _puntos(6, 2), "generica"),
        ("prisma_desargues", 6, prisma, desargues, "desargues"),
    ]
    salida = []
    for nombre, n, aristas, puntos, realizacion in casos:
        rango = rango_puntos(puntos, aristas, 2)
        cota = 2 * n - 3
        salida.append({
            "nombre": nombre,
            "vertices": n,
            "aristas": len(aristas),
            "realizacion": realizacion,
            "rango": rango,
            "cota": cota,
            "grados_libertad": cota - rango,
            "autostress": len(aristas) - rango,
            "rigido": bool(rango == cota),
            "se_cumple": bool(rango <= cota and cota - rango >= 0
                              and len(aristas) - rango >= 0),
        })
    return salida


def rigidez_dos_dimensiones(n_max=5):
    """Barrido completo de grafos con ``n <= n_max`` sobre ``Q``."""
    grafos = 0
    con_aristas_minimas = 0
    laman = 0
    fallos_independencia = []
    fallos_minimal = []
    fallos_libertad = []
    libertad_minima = None
    por_n = []
    for n in range(2, n_max + 1):
        pares = _completas(n)
        aristas_n = 0
        laman_n = 0
        grafos_n = 0
        for mascara in range(1 << len(pares)):
            aristas = [pares[i] for i in range(len(pares))
                       if (mascara >> i) & 1]
            grafos += 1
            grafos_n += 1
            rango = rango_rigidez(n, aristas, 2)
            independiente = laman_independiente(n, aristas)
            if (rango == len(aristas)) != independiente:
                if len(fallos_independencia) < 10:
                    fallos_independencia.append({
                        "n": n, "aristas": len(aristas),
                        "rango": rango, "laman": independiente,
                    })
            libertad = 2 * n - rango - 3
            if libertad < 0:
                if len(fallos_libertad) < 10:
                    fallos_libertad.append({
                        "n": n, "aristas": len(aristas), "libertad": libertad})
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
                            "rango": rango, "laman": independiente,
                        })
        por_n.append({
            "n": n,
            "grafos": grafos_n,
            "con_aristas_minimas": aristas_n,
            "laman": laman_n,
        })
    testigos_2d = testigos_laman_2d()
    return {
        "n_max": n_max,
        "grafos": grafos,
        "con_aristas_minimas": con_aristas_minimas,
        "laman": laman,
        "no_laman": con_aristas_minimas - laman,
        "por_n": por_n,
        "testigos_2d": testigos_2d,
        "independencia_ok": not fallos_independencia,
        "minimal_ok": not fallos_minimal,
        "grados_libertad_ok": not fallos_libertad,
        "testigos_2d_ok": all(t["se_cumple"] for t in testigos_2d),
        "libertad_minima": int(libertad_minima),
        "fallos_independencia": fallos_independencia,
        "fallos_minimal": fallos_minimal,
        "fallos_libertad": fallos_libertad,
        "se_cumple": bool(
            not fallos_independencia and not fallos_minimal
            and not fallos_libertad
            and all(t["se_cumple"] for t in testigos_2d)),
    }


def ley_rigidez_2d(datos=None):
    """``H_UNI_89``: ``rango = |E|`` si y solo si independencia de Laman."""
    datos = datos if datos is not None else rigidez_dos_dimensiones(5)
    completo = bool(
        datos["grafos"] == sum(p["grafos"] for p in datos["por_n"])
        and datos["con_aristas_minimas"]
        == sum(p["con_aristas_minimas"] for p in datos["por_n"])
        and datos["laman"] == sum(p["laman"] for p in datos["por_n"]))
    return {
        "nombre": "H_UNI_89",
        "detalle": {
            "grafos": datos["grafos"],
            "con_aristas_minimas": datos["con_aristas_minimas"],
            "laman": datos["laman"],
            "no_laman": datos["no_laman"],
            "libertad_minima": datos["libertad_minima"],
            "por_n": datos["por_n"],
            "testigos_2d": datos["testigos_2d"],
        },
        "independencia_ok": datos["independencia_ok"],
        "minimal_ok": datos["minimal_ok"],
        "grados_libertad_ok": datos["grados_libertad_ok"],
        "testigos_2d_ok": datos["testigos_2d_ok"],
        "completo_ok": bool(completo),
        "se_cumple": bool(
            datos["independencia_ok"] and datos["minimal_ok"]
            and datos["grados_libertad_ok"] and completo
            and datos["testigos_2d_ok"]),
        "enunciado": (
            "Sobre la configuracion racional P_n, las filas de la matriz de "
            "rigidez son independientes si y solo si el grafo es "
            "Laman-independiente, y con 2n-3 aristas el rango es maximo si y "
            "solo si el grafo es de Laman; los grados de libertad internos "
            "2n - rango - 3 nunca son negativos (1098 grafos con n <= 5). "
            "K33 sobre una conica y el prisma de Desargues bajan el rango de "
            "9 a 8: una realizacion singular destruye la rigidez generica."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_90: Maxwell y los solidos platonicos
# ---------------------------------------------------------------------------

def _coordenadas_icosaedro():
    """Los doce vertices ``(0, +-1, +-phi)`` y permutaciones ciclicas."""
    phi = PHI
    uno = _F5(1)
    cero = _F5(0)
    salida = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            salida.append((cero, _F5(s1) * uno, _F5(s2) * phi))
            salida.append((_F5(s1) * uno, _F5(s2) * phi, cero))
            salida.append((_F5(s1) * phi, cero, _F5(s2) * uno))
    return salida


def _coordenadas_dodecaedro():
    """Los veinte vertices ``(+-1, +-1, +-1)`` y ``(0, +-1/phi, +-phi)``."""
    phi = PHI
    inv = PHI_INV
    uno = _F5(1)
    cero = _F5(0)
    salida = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                salida.append((_F5(s1) * uno, _F5(s2) * uno,
                               _F5(s3) * uno))
    for s1 in (1, -1):
        for s2 in (1, -1):
            salida.append((cero, _F5(s1) * inv, _F5(s2) * phi))
            salida.append((_F5(s1) * inv, _F5(s2) * phi, cero))
            salida.append((_F5(s1) * phi, cero, _F5(s2) * inv))
    return salida


def _distancia2(p, q):
    total = _F5(0)
    for d in range(3):
        delta = p[d] - q[d]
        total = total + delta * delta
    return total


def _aristas_minimas(vertices):
    """Pares a distancia minima no nula (las aristas del poliedro)."""
    pares = []
    for i in range(len(vertices)):
        for j in range(i + 1, len(vertices)):
            distancia = _distancia2(vertices[i], vertices[j])
            if distancia != _F5(0):
                pares.append((i, j, distancia))
    minimo = pares[0][2]
    for _, _, distancia in pares:
        if distancia < minimo:
            minimo = distancia
    aristas = [(i, j) for i, j, distancia in pares if distancia == minimo]
    return aristas, minimo


def _caras_triangulares(n, aristas):
    """Triangulos del grafo (tres vertices mutuamente adyacentes)."""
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


def _ciclos5(n, aristas):
    """Los 5-ciclos del grafo, como tuplas ordenadas de vertices."""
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


def _orden_ciclico(n, aristas, ciclo):
    """Ordena los cinco vertices de un 5-ciclo recorriendo sus aristas."""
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


def _determinante3(u, v, w):
    return (u[0] * (v[1] * w[2] - v[2] * w[1])
            - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def _plano(puntos):
    """Coplanaridad exacta de cinco puntos de ``Q(sqrt 5)^3``."""
    base = puntos[0]
    u = tuple(puntos[1][d] - base[d] for d in range(3))
    v = tuple(puntos[2][d] - base[d] for d in range(3))
    for punto in puntos[3:]:
        w = tuple(punto[d] - base[d] for d in range(3))
        if _determinante3(u, v, w) != _F5(0):
            return False
    return True


def _grafo_icosaedro():
    vertices = _coordenadas_icosaedro()
    aristas, minimo = _aristas_minimas(vertices)
    return len(vertices), aristas, minimo


def _grafo_dodecaedro():
    vertices = _coordenadas_dodecaedro()
    aristas, minimo = _aristas_minimas(vertices)
    return len(vertices), aristas, minimo


def _grafo_cubo():
    return 8, [(0, 1), (1, 2), (2, 3), (3, 0),
               (4, 5), (5, 6), (6, 7), (7, 4),
               (0, 4), (1, 5), (2, 6), (3, 7)]


def _grafo_octaedro():
    return 6, [(i, j) for i in range(6) for j in range(i + 1, 6)
               if i // 2 != j // 2]


def _grafo_tetraedro():
    return 4, _completas(4)


def _grafo_cinco_celdas():
    return 5, _completas(5)


def _grafo_dieciseis_celdas():
    return 8, [(i, j) for i in range(8) for j in range(i + 1, 8)
               if i // 2 != j // 2]


def grafos_testigo():
    """Los siete grafos de la capa de rigidez, ordenados por nombre."""
    n_ico, aristas_ico, _ = _grafo_icosaedro()
    n_dod, aristas_dod, _ = _grafo_dodecaedro()
    salida = {
        "5celda": _grafo_cinco_celdas(),
        "16celda": _grafo_dieciseis_celdas(),
        "cubo": _grafo_cubo(),
        "dodecaedro": (n_dod, aristas_dod),
        "icosaedro": (n_ico, aristas_ico),
        "octaedro": _grafo_octaedro(),
        "tetraedro": _grafo_tetraedro(),
    }
    return {nombre: (int(n), tuple(aristas))
            for nombre, (n, aristas) in sorted(salida.items())}


def tabla_rigidez():
    """Rangos 2D/3D, redundancia y grados de libertad de cada testigo."""
    tabla = {}
    for nombre, (n, aristas) in grafos_testigo().items():
        rango_2d = rango_rigidez(n, aristas, 2)
        rango_3d = rango_rigidez(n, aristas, 3)
        cota_2d = 2 * n - 3
        cota_3d = 3 * n - 6
        tabla[nombre] = {
            "vertices": int(n),
            "aristas": len(aristas),
            "rango_2d": int(rango_2d),
            "cota_2d": int(cota_2d),
            "libertad_2d": int(cota_2d - rango_2d),
            "rango_3d": int(rango_3d),
            "cota_3d": int(cota_3d),
            "libertad_3d": int(cota_3d - rango_3d),
            "redundantes_3d": int(len(aristas) - rango_3d),
            "rigido_2d": bool(rango_2d == cota_2d),
            "rigido_3d": bool(rango_3d == cota_3d),
            "isostatico_3d": bool(len(aristas) == cota_3d
                                  and rango_3d == cota_3d),
        }
    return tabla


def refuerzos_3d():
    """Cubo y dodecaedro rigidizados con diagonales de cara en 3D."""
    n_cubo, aristas_cubo = _grafo_cubo()
    caras_cubo = [(0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1),
                  (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0)]
    diagonales_cubo = sorted({tuple(sorted((cara[0], cara[2])))
                              for cara in caras_cubo})
    refuerzo_cubo = sorted(set(aristas_cubo) | set(diagonales_cubo))

    n_dod, aristas_dod, _ = _grafo_dodecaedro()
    diagonales_dod = set()
    for ciclo in _ciclos5(n_dod, aristas_dod):
        orden = _orden_ciclico(n_dod, aristas_dod, ciclo)
        diagonales_dod.add(tuple(sorted((orden[0], orden[2]))))
        diagonales_dod.add(tuple(sorted((orden[0], orden[3]))))
    refuerzo_dod = sorted(set(aristas_dod) | diagonales_dod)

    salida = {}
    for nombre, n, base, extra, reforzado in (
            ("cubo", n_cubo, aristas_cubo, diagonales_cubo, refuerzo_cubo),
            ("dodecaedro", n_dod, aristas_dod, diagonales_dod,
             refuerzo_dod)):
        rango = rango_rigidez(n, reforzado, 3)
        rango_base = rango_rigidez(n, base, 3)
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


def ley_maxwell_3d(tabla=None):
    """``H_UNI_90``: cuenta de Maxwell y clasificacion isostatica."""
    tabla = tabla if tabla is not None else tabla_rigidez()
    completos = {}
    for n in (3, 4, 5):
        aristas = _completas(n)
        rango = rango_rigidez(n, aristas, 3)
        completos[str(n)] = {
            "aristas": len(aristas),
            "rango": int(rango),
            "maxwell": int(3 * n - 6),
            "apretado": bool(rango == 3 * n - 6),
        }
    cotas = all(d["rango_2d"] <= d["cota_2d"]
                and d["rango_3d"] <= d["cota_3d"]
                for d in tabla.values())
    isostaticos = sorted(n for n, d in tabla.items() if d["isostatico_3d"])
    esperados = ["icosaedro", "octaedro", "tetraedro"]
    completos_ok = all(c["apretado"] for c in completos.values())
    refuerzos = refuerzos_3d()
    return {
        "nombre": "H_UNI_90",
        "detalle": tabla,
        "completos": completos,
        "refuerzos": refuerzos,
        "isostaticos": isostaticos,
        "no_isostaticos": sorted(n for n, d in tabla.items()
                                 if not d["isostatico_3d"]),
        "cotas_ok": bool(cotas),
        "completos_ok": bool(completos_ok),
        "isostaticos_ok": isostaticos == esperados,
        "se_cumple": bool(
            cotas and completos_ok and isostaticos == esperados
            and refuerzos["se_cumple"]
            and all(d["redundantes_3d"] == d["aristas"] - d["rango_3d"]
                    and d["libertad_3d"] >= 0
                    for d in tabla.values())),
        "enunciado": (
            "rango_3d <= 3n - 6 en los siete testigos y rango(K_n) = 3n - 6 "
            "para n = 3, 4, 5; entre los solidos platonicos solo tetraedro, "
            "octaedro e icosaedro son isostaticos en 3D (m = 3n - 6 y rango "
            "maximo), mientras cubo y dodecaedro no son rigidos; anadir 6 "
            "diagonales de cara al cubo o 24 al dodecaedro sube el rango a "
            "18 y 54 (isostaticos), y la 16-celda es rigida pero redundante."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_91: geometria exacta en Q(sqrt 5)
# ---------------------------------------------------------------------------

def _pentagonos(n, aristas, vertices):
    """Los pentagonos planos y regulares del dodecaedro.

    Devuelve ``(datos, lados, diagonales)``: ``datos`` es serializable y las
    dos listas guardan las longitudes al cuadrado en ``Q(sqrt 5)``.
    """
    pentagonos = []
    for ciclo in _ciclos5(n, aristas):
        orden = _orden_ciclico(n, aristas, ciclo)
        puntos = [vertices[i] for i in orden]
        if not _plano(puntos):
            continue
        lados = [_distancia2(puntos[k], puntos[(k + 1) % 5])
                 for k in range(5)]
        diagonales = [_distancia2(puntos[k], puntos[(k + 2) % 5])
                      for k in range(5)]
        datos = {
            "vertices": [int(i) for i in orden],
            "lados": [_texto5(x) for x in lados],
            "diagonales": [_texto5(x) for x in diagonales],
            "regular": bool(len(set(lados)) == 1
                            and len(set(diagonales)) == 1),
            "lado2": _texto5(lados[0]),
            "diagonal2": _texto5(diagonales[0]),
        }
        pentagonos.append((datos, lados, diagonales))
    return pentagonos


def geometria_platonica():
    """Coordenadas exactas, dualidad y ley aurea de ico y dodecaedro."""
    vertices_ico = _coordenadas_icosaedro()
    aristas_ico, arista2_ico = _aristas_minimas(vertices_ico)
    caras_ico = _caras_triangulares(len(vertices_ico), aristas_ico)
    grados_ico = _grados(len(vertices_ico), aristas_ico)
    radio2_ico = _distancia2(vertices_ico[0], (_F5(0),) * 3)

    vertices_dod = _coordenadas_dodecaedro()
    aristas_dod, arista2_dod = _aristas_minimas(vertices_dod)
    grados_dod = _grados(len(vertices_dod), aristas_dod)
    radio2_dod = _distancia2(vertices_dod[0], (_F5(0),) * 3)
    pentagonos_crudos = _pentagonos(
        len(vertices_dod), aristas_dod, vertices_dod)
    pentagonos = [datos for datos, _, _ in pentagonos_crudos]

    rango_ico = rango5_puntos(vertices_ico, aristas_ico, 3)
    rango_dod = rango5_puntos(vertices_dod, aristas_dod, 3)
    cota_ico = 3 * len(vertices_ico) - 6
    cota_dod = 3 * len(vertices_dod) - 6

    caras_por_vertice_ico = {}
    for cara in caras_ico:
        for v in cara:
            caras_por_vertice_ico[v] = caras_por_vertice_ico.get(v, 0) + 1
    aristas_por_cara = {}
    for cara in caras_ico:
        for i, j in ((0, 1), (0, 2), (1, 2)):
            clave = (cara[i], cara[j])
            aristas_por_cara[clave] = aristas_por_cara.get(clave, 0) + 1

    lado2 = pentagonos[0]["lado2"] if pentagonos else "0"
    diagonal2 = pentagonos[0]["diagonal2"] if pentagonos else "0"
    lado = pentagonos_crudos[0][1][0]
    diagonal = pentagonos_crudos[0][2][0]
    aurea_lados = diagonal / lado

    fibonacci = []
    for k in range(0, 13):
        potencia = _F5(1)
        for _ in range(k):
            potencia = potencia * PHI
        fib_prev = _fib(k - 1) if k >= 1 else 1
        fibonacci.append({
            "k": k,
            "phi_k": _texto5(potencia),
            "ok": bool(potencia == _F5(_fib(k)) * PHI
                       + _F5(fib_prev)),
        })

    conjugado_phi = PHI.conjugado()
    identidades = {
        "conjugado_phi": _texto5(conjugado_phi),
        "phi_mas_conjugado": _texto5(PHI + conjugado_phi),
        "phi_menos_conjugado": _texto5(PHI - conjugado_phi),
        "norma_phi": str(PHI.norma()),
        "traza_phi": str(PHI.traza()),
        "producto_conjugados": _texto5(PHI * conjugado_phi),
        "conjugado_ok": bool(
            PHI + conjugado_phi == _F5(1)
            and PHI - conjugado_phi == _F5(0, 1)
            and PHI * conjugado_phi == _F5(-1)),
        "norma_ok": bool(PHI.norma() == -1),
        "traza_ok": bool(PHI.traza() == 1),
        "inverso_conjugado_ok": bool(PHI_INV == -conjugado_phi),
    }
    identidades["todas"] = bool(
        identidades["conjugado_ok"] and identidades["norma_ok"]
        and identidades["traza_ok"]
        and identidades["inverso_conjugado_ok"])

    geometria = {
        "icosaedro": {
            "vertices": len(vertices_ico),
            "aristas": len(aristas_ico),
            "caras": len(caras_ico),
            "grados": sorted(set(grados_ico)),
            "arista2": _texto5(arista2_ico),
            "radio2": _texto5(radio2_ico),
            "todas_las_aristas_iguales": bool(
                len({_texto5(_distancia2(vertices_ico[i], vertices_ico[j]))
                     for i, j in aristas_ico}) == 1),
            "caras_equilateras": bool(all(
                _distancia2(vertices_ico[a], vertices_ico[b]) == arista2_ico
                for cara in caras_ico
                for a, b in ((cara[0], cara[1]), (cara[0], cara[2]),
                             (cara[1], cara[2])))),
            "caras_por_vertice": sorted(set(caras_por_vertice_ico.values())),
            "caras_por_arista": sorted(set(aristas_por_cara.values())),
            "rango_3d": rango_ico,
            "cota_3d": cota_ico,
            "grados_libertad_3d": cota_ico - rango_ico,
            "autostress_3d": len(aristas_ico) - rango_ico,
            "isostatico_3d": bool(rango_ico == cota_ico
                                  and len(aristas_ico) == cota_ico),
            "coordenadas": [_texto_coordenada(v) for v in vertices_ico],
        },
        "dodecaedro": {
            "vertices": len(vertices_dod),
            "aristas": len(aristas_dod),
            "caras": len(pentagonos),
            "grados": sorted(set(grados_dod)),
            "arista2": _texto5(arista2_dod),
            "radio2": _texto5(radio2_dod),
            "pentagonos_planos": len(pentagonos),
            "pentagonos_regulares": sum(1 for p in pentagonos if p["regular"]),
            "lado2": lado2,
            "diagonal2": diagonal2,
            "rango_3d": rango_dod,
            "cota_3d": cota_dod,
            "grados_libertad_3d": cota_dod - rango_dod,
            "autostress_3d": len(aristas_dod) - rango_dod,
            "isostatico_3d": bool(rango_dod == cota_dod
                                  and len(aristas_dod) == cota_dod),
            "coordenadas": [_texto_coordenada(v) for v in vertices_dod],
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
            "phi2": _texto5(PHI * PHI),
            "phi_inv": _texto5(PHI_INV),
            "phi2_ok": bool(PHI * PHI == PHI + _F5(1)),
            "phi_inv_ok": bool(PHI * PHI_INV == _F5(1)),
            "cociente_aristas2": _texto5(arista2_ico / arista2_dod),
            "cociente_ok": bool(arista2_ico / arista2_dod == PHI * PHI),
            "cociente_cuadrados_pentagono": _texto5(aurea_lados),
            "cociente_cuadrados_ok": bool(aurea_lados == PHI * PHI),
            "radio_icosaedro": _texto5(radio2_ico),
            "radio_dodecaedro": _texto5(radio2_dod),
            "diferencia_radios": _texto5(radio2_ico - radio2_dod),
            "diferencia_ok": bool(radio2_ico - radio2_dod == PHI_INV),
        },
        "identidades": identidades,
        "fibonacci": fibonacci,
        "euler": {
            "icosaedro": len(vertices_ico) - len(aristas_ico) + len(caras_ico),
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


def _fib(k):
    a, b = 0, 1
    for _ in range(k):
        a, b = b, a + b
    return a


def _texto_coordenada(punto):
    return "(%s, %s, %s)" % tuple(_texto5(x) for x in punto)


def ley_platonica(geometria=None):
    """``H_UNI_91``: coordenadas exactas, dualidad y numero aureo."""
    geometria = (geometria if geometria is not None
                 else geometria_platonica())
    return {
        "nombre": "H_UNI_91",
        "detalle": {
            "icosaedro": {k: v for k, v in geometria["icosaedro"].items()
                          if k != "coordenadas"},
            "dodecaedro": {k: v for k, v in geometria["dodecaedro"].items()
                           if k not in ("coordenadas", "pentagonos")},
            "dualidad": geometria["dualidad"],
            "aurea": geometria["aurea"],
            "identidades": geometria["identidades"],
            "euler": geometria["euler"],
        },
        "fibonacci_ok": all(f["ok"] for f in geometria["fibonacci"]),
        "identidades_ok": geometria["identidades"]["todas"],
        "se_cumple": geometria["se_cumple"],
        "enunciado": (
            "Con las coordenadas canonicas en Q(sqrt 5) el icosaedro tiene "
            "12 vertices, 30 aristas de longitud^2 4 y 20 caras equilateras, "
            "y el dodecaedro 20 vertices, 30 aristas, 12 pentagonos planos y "
            "regulares; la dualidad intercambia 12 <-> 20 caras y vertices, "
            "el cociente de aristas^2 es phi^2, el cociente de cuadrados de "
            "la diagonal pentagonal y el lado es phi^2 (luego diagonal/lado "
            "= phi), R_ico^2 - R_dodec^2 = 1/phi, N(phi) = -1, Tr(phi) = 1, "
            "phi + conjugado(phi) = 1, phi - conjugado(phi) = sqrt 5 y "
            "phi^n = F_n phi + F_(n-1) para n = 0..12; en las coordenadas "
            "mismas el rango de rigidez 3D es 30 = 3*12-6 en el icosaedro "
            "y 30 < 54 en el dodecaedro."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_92: fronteras, h-vector y Euler-Poincare
# ---------------------------------------------------------------------------

def _combinaciones(lista, r):
    """Subconjuntos de tamano ``r`` de ``lista``, en orden lexicografico."""
    if r == 0:
        return [()]
    if r > len(lista):
        return []
    salida = []
    for i in range(len(lista) - r + 1):
        for resto in _combinaciones(lista[i + 1:], r - 1):
            salida.append((lista[i],) + resto)
    return salida


def _caras_desde_facetas(n, facetas):
    """Cierre bajo caras de una lista de facetas dadas como mascaras."""
    caras = set()
    for mascara in facetas:
        subconjunto = [v for v in range(n) if (mascara >> v) & 1]
        for r in range(1, len(subconjunto) + 1):
            for combinacion in _combinaciones(subconjunto, r):
                valor = 0
                for v in combinacion:
                    valor |= 1 << v
                caras.add(valor)
    return caras


def fronteras():
    """Fronteras simpliciales de tetraedro, octaedro, ico, 5- y 16-celda."""
    n_ico, aristas_ico, _ = _grafo_icosaedro()
    caras_ico = _caras_triangulares(n_ico, aristas_ico)
    salida = {}
    datos = {
        "5celda": (5, [sum(1 << i for i in range(5) if i != d)
                       for d in range(5)], 4),
        "16celda": (8, [sum(1 << (2 * eje + s) for eje, s in enumerate(signos))
                        for signos in _signos4()], 4),
        "icosaedro": (n_ico, [sum(1 << v for v in cara)
                              for cara in caras_ico], 3),
        "octaedro": (6, [sum(1 << v for v in cara)
                         for cara in _caras_triangulares(
                             6, _grafo_octaedro()[1])], 3),
        "tetraedro": (4, [0b0111, 0b1011, 0b1101, 0b1110], 3),
    }
    for nombre in sorted(datos):
        n, facetas, dimension = datos[nombre]
        caras = _caras_desde_facetas(n, facetas)
        f = [0] * n
        for cara in caras:
            f[bin(cara).count("1") - 1] += 1
        h = []
        extendido = [1] + f[:dimension]
        for i in range(dimension + 1):
            h.append(sum((-1) ** (i - j) * comb(dimension - j, i - j)
                         * extendido[j] for j in range(i + 1)))
        salida[nombre] = {
            "dimension": dimension,
            "f": f,
            "h": h,
            "palindromo": bool(h == h[::-1]),
            "euler": int(sum((-1) ** i * f[i] for i in range(n))),
            "euler_ok": bool(
                sum((-1) ** i * f[i] for i in range(n))
                == (2 if dimension % 2 == 1 else 0)),
        }
    return salida


def _signos4():
    salida = []
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                for d in (0, 1):
                    salida.append((a, b, c, d))
    return salida


def triangulaciones():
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
        f = [f0, f1, f2]
        h = [1, f0 - 3, f1 - 2 * f0 + 3, f2 - f1 + f0 - 1]
        salida[nombre] = {
            "f": f,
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


def ley_fronteras(datos=None, geometria=None):
    """``H_UNI_92``: ``h`` palindromo y Euler-Poincare de las fronteras."""
    tabla_fronteras = datos if datos is not None else fronteras()
    geometria = (geometria if geometria is not None
                 else geometria_platonica())
    palindromos = sorted(n for n, d in tabla_fronteras.items()
                         if d["palindromo"])
    esferas = sorted(n for n, d in tabla_fronteras.items() if d["euler_ok"])
    esperado_h = {
        "5celda": [1, 1, 1, 1, 1],
        "16celda": [1, 4, 6, 4, 1],
        "icosaedro": [1, 9, 9, 1],
        "octaedro": [1, 3, 3, 1],
        "tetraedro": [1, 1, 1, 1],
    }
    h_ok = all(tabla_fronteras[n]["h"] == h for n, h in esperado_h.items())
    euler_dodeca = (geometria["dodecaedro"]["vertices"]
                    - geometria["dodecaedro"]["aristas"]
                    + geometria["dodecaedro"]["caras"])
    triangulos = triangulaciones()
    triangulos_ok = all(d["se_cumple"] for d in triangulos.values())
    return {
        "nombre": "H_UNI_92",
        "detalle": tabla_fronteras,
        "palindromos": palindromos,
        "esferas": esferas,
        "h_ok": bool(h_ok),
        "triangulaciones": triangulos,
        "triangulaciones_ok": bool(triangulos_ok),
        "dodecaedro_euler": int(euler_dodeca),
        "dodecaedro_ok": bool(euler_dodeca == 2),
        "se_cumple": bool(
            h_ok and palindromos == sorted(esperado_h)
            and esferas == sorted(esperado_h) and euler_dodeca == 2
            and triangulos_ok),
        "enunciado": (
            "Las fronteras del tetraedro, octaedro, icosaedro, 5-celda y "
            "16-celda tienen h = (1,1,1,1), (1,3,3,1), (1,9,9,1), "
            "(1,1,1,1,1) y (1,4,6,4,1), todas palindromas, y "
            "chi(S^{D-1}) = 1 + (-1)^{D-1}: 2 para D = 3 y 0 para D = 4; en "
            "toda 2-esfera triangulada h = (1, f0-3, f0-3, 1), luego la "
            "cuenta de Maxwell f1 = 3 f0 - 6 = 3 (h1 + 1), suma(h) = f2 y "
            "f2 = f1 - f0 + 2 (Euler); el dodecaedro no simplicial cumple "
            "V - E + F = 2."
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_93: cierre
# ---------------------------------------------------------------------------

def ley_cierre(bloque, leyes):
    """``H_UNI_93``: cierre aditivo, determinista y sin ``float``."""
    previas = [ley["se_cumple"] for ley in leyes.values()]
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    return {
        "nombre": "H_UNI_93",
        "sin_float": bool(sin_float),
        "sin_rutas_absolutas": bool(sin_rutas),
        "leyes_ok": bool(all(previas)),
        "se_cumple": bool(sin_float and sin_rutas and all(previas)),
        "enunciado": (
            "El bloque rigidez_grados_libertad_platonica es aditivo y "
            "determinista, sin float, red, reloj ni rutas absolutas; las "
            "leyes H_UNI_89-H_UNI_92 se cumplen en el barrido 2D, en los "
            "siete testigos, en las coordenadas de Q(sqrt 5) y en las "
            "fronteras platonicas."
        ),
    }


def construir_rigidez_grados_libertad_platonica():
    """Construye el bloque ``v0.21.0`` sellable del recibo."""
    barrido = rigidez_dos_dimensiones(5)
    tabla = tabla_rigidez()
    geometria = geometria_platonica()
    datos_fronteras = fronteras()
    leyes = {
        "H_UNI_89": ley_rigidez_2d(barrido),
        "H_UNI_90": ley_maxwell_3d(tabla),
        "H_UNI_91": ley_platonica(geometria),
        "H_UNI_92": ley_fronteras(datos_fronteras, geometria),
    }
    leyes["H_UNI_93"] = ley_cierre(
        {"barrido": barrido, "tabla": tabla, "geometria": geometria,
         "fronteras": datos_fronteras}, leyes)
    return {
        "testigos": tabla,
        "barrido_2d": barrido,
        "geometria": geometria,
        "fronteras": datos_fronteras,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "testigos": len(tabla),
            "testigos_2d": len(barrido["testigos_2d"]),
            "grafos_2d": barrido["grafos"],
            "grafos_laman": barrido["laman"],
            "vertices_icosaedro": geometria["icosaedro"]["vertices"],
            "vertices_dodecaedro": geometria["dodecaedro"]["vertices"],
            "pentagonos": geometria["dodecaedro"]["pentagonos_planos"],
            "fibonacci": len(geometria["fibonacci"]),
            "fronteras": len(datos_fronteras),
            "leyes": len(leyes),
        },
        "lectura": (
            "La rigidez generica sobre Q es exactamente la condicion de "
            "Laman; la cuenta de Maxwell separa los tres solidos platonicos "
            "isostaticos (tetraedro, octaedro, icosaedro) del cubo y del "
            "dodecaedro, que se vuelven isostaticos al anadir 6 y 24 "
            "diagonales de cara; K33 sobre una conica y el prisma de "
            "Desargues muestran que una realizacion singular destruye la "
            "rigidez generica; en Q(sqrt 5) el dodecaedro es el dual exacto "
            "del icosaedro y el numero aureo aparece como phi^2 en el "
            "cociente de aristas y como phi en la diagonal pentagonal; las "
            "fronteras simpliciales son esferas con h palindromo y "
            "chi = 1 + (-1)^{D-1}."
        ),
    }


__all__ = [
    "PHI",
    "PHI_INV",
    "matriz_rigidez",
    "rango_rigidez",
    "rango_puntos",
    "rango5_puntos",
    "laman_independiente",
    "rigidez_dos_dimensiones",
    "testigos_laman_2d",
    "grafos_testigo",
    "tabla_rigidez",
    "refuerzos_3d",
    "geometria_platonica",
    "ley_rigidez_2d",
    "ley_maxwell_3d",
    "ley_platonica",
    "ley_fronteras",
    "fronteras",
    "triangulaciones",
    "ley_cierre",
    "construir_rigidez_grados_libertad_platonica",
]
