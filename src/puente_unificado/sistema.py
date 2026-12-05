"""El sistema canonico acoplado que comparten las seis lentes.

Una sola familia de redes: un ciclo de ``k`` modulos con restricciones de
paridad ``x_i + x_{i+1} + s_i = 1 (mod 2)``.  Con ``s = 0``:

* ``k`` impar  -> el ciclo es frustrado: no hay asignacion binaria.
* ``k`` par    -> el ciclo es consistente: hay dos asignaciones.
* un arbol     -> consistente por construccion (sin ciclo).

La misma instancia alimenta cohomologia, frontera entera, algebra sobre F_p,
juegos cooperativos, Stokes y Bellman.  No se importa nada de las otras
pestanas: los datos viven aqui y son autocontenidos.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class Instancia:
    clave: str
    k: int
    vertices: int
    aristas: tuple
    pesos: tuple
    capacidad: int
    precios: tuple
    holonomia: int
    frustrada: bool
    descripcion: str

    @property
    def m(self):
        return len(self.aristas)

    def incidencia(self, orientada=False):
        """Matriz de incidencia vertices x aristas.

        Sin orientar (0/1) para la cohomologia sobre F_2; orientada (+1/-1)
        para la homologia entera.
        """
        M = [[0] * self.m for _ in range(self.vertices)]
        for e, (i, j) in enumerate(self.aristas):
            if orientada:
                M[i][e] = -1
                M[j][e] = 1
            else:
                M[i][e] = 1
                M[j][e] = 1
        return M

    def matriz_paridad(self):
        """Matriz A de las restricciones ``x_i + x_{i+1} = 1``.

        Filas = aristas, columnas = vertices.  Es la matriz no orientada de
        incidencia traspuesta: A[e][i] = A[e][j] = 1.
        """
        A = [[0] * self.vertices for _ in range(self.m)]
        for e, (i, j) in enumerate(self.aristas):
            A[e][i] = 1
            A[e][j] = 1
        return A

    def vector_b(self):
        return [1] * self.m

    def aristas_en(self, mascara):
        """Aristas (indices) inducidas por el subconjunto de vertices."""
        fuera = []
        for e, (i, j) in enumerate(self.aristas):
            if (mascara >> i) & 1 and (mascara >> j) & 1:
                fuera.append(e)
        return fuera


@dataclass(frozen=True)
class Hipergrafo:
    """Hipergrafo de restricciones ``sum_{i in H} x_i = 1``.

    Generaliza la matriz de paridad de ``Instancia`` a hiperaristas de
    aridad arbitraria.  Es lo que necesita el testigo ternario: cuatro
    variables y las cuatro hiperaristas que omiten un vertice.
    """

    clave: str
    vertices: int
    aristas: tuple
    descripcion: str

    @property
    def m(self):
        return len(self.aristas)

    def matriz_paridad(self):
        A = [[0] * self.vertices for _ in range(self.m)]
        for e, hiper in enumerate(self.aristas):
            for i in hiper:
                A[e][i] = 1
        return A

    def vector_b(self):
        return [1] * self.m

    def incidencia(self, orientada=False):
        """Incidencia 0/1 (u orientada +-1) vertices x hiperaristas."""
        M = [[0] * self.m for _ in range(self.vertices)]
        for e, hiper in enumerate(self.aristas):
            for i in hiper:
                M[i][e] = 1
        return M

    def aristas_en(self, mascara):
        """Hiperaristas contenidas por completo en el subconjunto de vertices."""
        return [
            e for e, hiper in enumerate(self.aristas)
            if all((mascara >> i) & 1 for i in hiper)
        ]


def hipergrafo_ternario():
    """Testigo ternario ``J - I`` sobre cuatro variables.

    Las aristas son las cuatro ternas que omiten un vertice:

        {1,2,3}, {0,2,3}, {0,1,3}, {0,1,2}.

    Todo subconjunto propio de restricciones es consistente sobre ``Z``,
    pero el sistema completo no lo es: ``SNF = (1,1,1,3)`` y la solucion
    racional unica es ``(1/3,1/3,1/3,1/3)``.  La obstruccion es de orden
    ternario (cada ecuacion acopla tres variables) y su arista de torsion
    es el primo ``3``.
    """
    return Hipergrafo(
        clave="hipergrafo_ternario",
        vertices=4,
        aristas=((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)),
        descripcion=(
            "Cuatro restricciones ternarias x_j+x_k+x_l=1 que omiten un "
            "vertice cada una: pares consistentes, sistema global frustrado "
            "con torsion Z/3 y solucion racional (1/3,1/3,1/3,1/3)."
        ),
    )


def _instancia(clave, k, vertices, aristas, pesos, capacidad, precios,
               descripcion):
    holonomia = len(aristas)
    # Solo un ciclo cerrado puede frustrarse; el arbol abierto no.
    if len(aristas) == vertices and vertices > 0:
        holonomia = vertices % 2
    else:
        holonomia = 0
    return Instancia(
        clave=clave,
        k=k,
        vertices=vertices,
        aristas=tuple(aristas),
        pesos=tuple(pesos),
        capacidad=capacidad,
        precios=tuple(precios),
        holonomia=holonomia,
        frustrada=bool(holonomia),
        descripcion=descripcion,
    )


def familia():
    """Las tres instancias canonicas, en orden determinista."""
    return {
        "ciclo_3_frustrado": _instancia(
            "ciclo_3_frustrado",
            k=3,
            vertices=3,
            aristas=[(0, 1), (1, 2), (2, 0)],
            pesos=[1, 3, 2],
            capacidad=2,
            precios=[1, 3, 2],
            descripcion=(
                "Ciclo impar C_3 con paridad x_i+x_{i+1}=1: los tres pares "
                "cierran, el ciclo global no.  Holonomia 1 (Z/2)."
            ),
        ),
        "ciclo_4_consistente": _instancia(
            "ciclo_4_consistente",
            k=4,
            vertices=4,
            aristas=[(0, 1), (1, 2), (2, 3), (3, 0)],
            pesos=[4, 3, 2, 1],
            capacidad=2,
            precios=[4, 3, 2, 1],
            descripcion=(
                "Ciclo par C_4: la holonomia se anula y existen dos "
                "asignaciones binarias (0101 y 1010)."
            ),
        ),
        "arbol_abierto": _instancia(
            "arbol_abierto",
            k=3,
            vertices=3,
            aristas=[(0, 1), (1, 2)],
            pesos=[1, 2],
            capacidad=1,
            precios=[1, 2],
            descripcion=(
                "Camino P_3 sin ciclo: H^1 = 0, sin obstruccion posible; "
                "sirve de control negativo."
            ),
        ),
    }


def instancia(clave):
    return familia()[clave]


def juego_capacidad(clave):
    """Juegos de capacidad acoplada (mayoria ponderada) para la lente 4.

    ``v(S) = 1`` si la capacidad de la coalicion alcanza la cuota.
    """
    datos = {
        "ciclo_3_frustrado": "frustrado_3",
        "ciclo_4_consistente": "consistente_4",
        "arbol_abierto": "arbol_3",
    }
    if clave not in datos:
        raise KeyError(clave)
    return juego_por_nombre(datos[clave])


def juego_por_nombre(nombre):
    datos = {
        "frustrado_3": {
            "jugadores": 3,
            "pesos": (2, 2, 1),
            "cuota": 3,
            "descripcion": (
                "Mayoria ponderada (2,2,1; cuota 3): todo par gana, ningun "
                "individual; el nucleo es vacio por el ciclo impar de pares."
            ),
        },
        "consistente_4": {
            "jugadores": 4,
            "pesos": (3, 1, 1, 1),
            "cuota": 4,
            "descripcion": (
                "Mayoria ponderada (3,1,1,1; cuota 4): el jugador 1 necesita "
                "un socio, el nucleo es el punto (1,0,0,0), no vacio."
            ),
        },
        "arbol_3": {
            "jugadores": 3,
            "pesos": (1, 1, 2),
            "cuota": 3,
            "descripcion": (
                "Mayoria ponderada (1,1,2; cuota 3): el jugador 3 manda con "
                "cualquier socio; nucleo no vacio en el punto (0,0,1)."
            ),
        },
    }
    if nombre not in datos:
        raise KeyError(nombre)
    return datos[nombre]


def subconjuntos(n):
    """Mascaras 0..2^n-1 en orden creciente."""
    return list(range(1 << n))


def lista_de_mascara(mascara, n):
    return [i for i in range(n) if (mascara >> i) & 1]


def mascara_de_lista(items):
    m = 0
    for i in items:
        m |= 1 << i
    return m


def cardinal(mascara):
    return bin(mascara).count("1")
