"""Pruebas del sistema canonico: instancias, incidencia y juegos."""

import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado.sistema import (  # noqa: E402
    cardinal,
    familia,
    instancia,
    juego_capacidad,
    juego_por_nombre,
    lista_de_mascara,
    mascara_de_lista,
    subconjuntos,
)


class PruebasFamilia(unittest.TestCase):
    def test_tres_instancias_canonicas(self):
        self.assertEqual(
            list(familia()),
            ["ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto"],
        )

    def test_instancia_por_clave(self):
        self.assertEqual(instancia("ciclo_3_frustrado").vertices, 3)
        with self.assertRaises(KeyError):
            instancia("no_existe")

    def test_c3_frustrado(self):
        c3 = familia()["ciclo_3_frustrado"]
        self.assertTrue(c3.frustrada)
        self.assertEqual(c3.holonomia, 1)
        self.assertEqual(c3.m, 3)
        self.assertEqual(c3.k, 3)

    def test_c4_consistente(self):
        c4 = familia()["ciclo_4_consistente"]
        self.assertFalse(c4.frustrada)
        self.assertEqual(c4.holonomia, 0)
        self.assertEqual(c4.m, 4)
        self.assertEqual(c4.k, 4)

    def test_arbol_consistente_sin_ciclo(self):
        arbol = familia()["arbol_abierto"]
        self.assertFalse(arbol.frustrada)
        self.assertEqual(arbol.holonomia, 0)
        self.assertEqual(arbol.m, 2)
        self.assertEqual(arbol.vertices, 3)


class PruebasIncidencia(unittest.TestCase):
    def test_incidencia_no_orientada(self):
        M = familia()["ciclo_3_frustrado"].incidencia()
        self.assertEqual(M, [[1, 0, 1], [1, 1, 0], [0, 1, 1]])

    def test_incidencia_orientada_suma_cero_por_columna(self):
        M = familia()["ciclo_4_consistente"].incidencia(orientada=True)
        for e in range(4):
            self.assertEqual(sum(M[i][e] for i in range(4)), 0)

    def test_matriz_paridad_filas_con_dos_unos(self):
        for clave, inst in familia().items():
            A = inst.matriz_paridad()
            self.assertEqual(len(A), inst.m)
            for fila in A:
                self.assertEqual(sum(fila), 2)

    def test_vector_b_todo_unos(self):
        for inst in familia().values():
            self.assertEqual(inst.vector_b(), [1] * inst.m)

    def test_aristas_en_subconjunto(self):
        inst = familia()["ciclo_3_frustrado"]
        self.assertEqual(inst.aristas_en(0b111), [0, 1, 2])
        self.assertEqual(inst.aristas_en(0b011), [0])


class PruebasJuegos(unittest.TestCase):
    def test_juego_c3(self):
        juego = juego_capacidad("ciclo_3_frustrado")
        self.assertEqual(juego["jugadores"], 3)
        self.assertEqual(juego["pesos"], (2, 2, 1))
        self.assertEqual(juego["cuota"], 3)

    def test_juego_c4(self):
        juego = juego_capacidad("ciclo_4_consistente")
        self.assertEqual(juego["pesos"], (3, 1, 1, 1))
        self.assertEqual(juego["cuota"], 4)

    def test_juego_arbol(self):
        juego = juego_capacidad("arbol_abierto")
        self.assertEqual(juego["pesos"], (1, 1, 2))
        self.assertEqual(juego["cuota"], 3)

    def test_juego_por_nombre_invalido(self):
        with self.assertRaises(KeyError):
            juego_por_nombre("inexistente")


class PruebasMascaras(unittest.TestCase):
    def test_subconjuntos_y_cardinal(self):
        self.assertEqual(subconjuntos(3), [0, 1, 2, 3, 4, 5, 6, 7])
        self.assertEqual(cardinal(0b101), 2)

    def test_ida_y_vuelta_de_mascara(self):
        self.assertEqual(lista_de_mascara(0b101, 3), [0, 2])
        self.assertEqual(mascara_de_lista([0, 2]), 0b101)


if __name__ == "__main__":
    unittest.main()
