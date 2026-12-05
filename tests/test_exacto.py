"""Pruebas de la aritmetica exacta y de las primitivas de algebra lineal."""

import os
import sys
import unittest
from fractions import Fraction

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado.exacto import (  # noqa: E402
    a_jsonable,
    contiene_float,
    contiene_ruta_absoluta,
    determinante_entero,
    fstr,
    fr,
    invariantes_smith,
    json_canonico,
    lp_factible,
    lp_max,
    lp_min,
    lp_min_vertices,
    multiplicar_matriz,
    resolver_cuadrado,
    resolver_entero,
    resolver_fracciones,
    resolver_mod_p,
    rref_fracciones,
    rref_mod_p,
    rango_mod_p,
    sellar,
    sha256_texto,
    smith_con_transformaciones,
    torsion_de_smith,
    verificar_sello,
)


class PruebasFracciones(unittest.TestCase):
    def test_fr_acepta_int_str_y_fraction(self):
        self.assertEqual(fr(3), Fraction(3, 1))
        self.assertEqual(fr("2/5"), Fraction(2, 5))
        self.assertEqual(fr(Fraction(-7, 3)), Fraction(-7, 3))

    def test_fr_rechaza_float(self):
        with self.assertRaises(TypeError):
            fr(float("0.5"))

    def test_fstr_siempre_lleva_denominador(self):
        self.assertEqual(fstr(2), "2/1")
        self.assertEqual(fstr(Fraction(-4, 6)), "-2/3")

    def test_a_jsonable_convierte_tuplas_y_fracciones(self):
        datos = {"x": (Fraction(1, 3), 7), "b": True}
        self.assertEqual(a_jsonable(datos), {"x": ["1/3", 7], "b": True})


class PruebasSello(unittest.TestCase):
    def test_json_canonico_ordena_claves_y_no_usa_espacios(self):
        self.assertEqual(json_canonico({"b": 1, "a": 2}), '{"a":2,"b":1}')

    def test_json_canonico_serializa_fracciones(self):
        self.assertEqual(json_canonico([Fraction(2, 3)]), '["2/3"]')

    def test_sha256_texto_es_estable(self):
        self.assertEqual(sha256_texto("abc"), sha256_texto("abc"))
        self.assertEqual(len(sha256_texto("abc")), 64)
        self.assertNotEqual(sha256_texto("abc"), sha256_texto("abd"))

    def test_sellar_y_verificar(self):
        recibo = sellar({"version": "0.1.0", "dato": [1, 2, 3]})
        self.assertIn("sha256", recibo)
        self.assertTrue(verificar_sello(recibo))

    def test_sello_detecta_mutacion(self):
        recibo = sellar({"x": 1})
        recibo["x"] = 2
        self.assertFalse(verificar_sello(recibo))

    def test_sin_sello_no_verifica(self):
        self.assertFalse(verificar_sello({"x": 1}))
        self.assertFalse(verificar_sello([]))

    def test_deteccion_de_float(self):
        self.assertTrue(contiene_float({"x": float("0.5")}))
        self.assertFalse(contiene_float({"x": Fraction(1, 2), "b": True}))
        self.assertTrue(contiene_float([1, [2, float("3.0")]]))

    def test_deteccion_de_rutas_locales(self):
        self.assertTrue(contiene_ruta_absoluta(
            {"x": "/" + "Users/alguien/dato"}))
        self.assertTrue(contiene_ruta_absoluta("$" + "HOME/secreto"))
        self.assertFalse(contiene_ruta_absoluta("src/puente_unificado"))


class PruebasAlgebraModular(unittest.TestCase):
    def test_rref_mod_p_rango(self):
        A = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]
        R, pivotes, rango = rref_mod_p(A, 2)
        self.assertEqual(rango, 2)
        self.assertEqual(pivotes, [0, 1])

    def test_rango_mod_p_coincide_con_racional(self):
        A = [[1, 2, 3], [2, 4, 6], [0, 1, 1]]
        self.assertEqual(rango_mod_p(A, 101), 2)

    def test_resolver_mod_p_sistema_consistente(self):
        sol = resolver_mod_p([[1, 1], [1, -1]], [1, 1], 101)
        self.assertTrue(sol["consistente"])
        self.assertEqual(sol["particular"], [1, 0])

    def test_resolver_mod_p_detecta_inconsistencia(self):
        sol = resolver_mod_p([[1, 1, 0], [0, 1, 1], [1, 0, 1]],
                             [1, 1, 1], 2)
        self.assertFalse(sol["consistente"])
        self.assertIsNone(sol["particular"])


class PruebasAlgebraRacional(unittest.TestCase):
    def test_rref_fracciones(self):
        R, pivotes, rango = rref_fracciones(
            [[1, 2, 3], [2, 4, 6], [0, 1, 1]])
        self.assertEqual(rango, 2)
        self.assertEqual(pivotes, [0, 1])
        self.assertEqual(R[0][2], Fraction(1))
        self.assertEqual(R[1][2], Fraction(1))

    def test_resolver_fracciones(self):
        sol, info = resolver_fracciones([[2, 1], [1, -1]], [5, 1])
        self.assertIsNotNone(sol)
        self.assertEqual(sol, [Fraction(2), Fraction(1)])

    def test_resolver_fracciones_inconsistente(self):
        sol, info = resolver_fracciones([[1, 1], [1, 1]], [1, 2])
        self.assertIsNone(sol)

    def test_resolver_cuadrado_singular(self):
        self.assertIsNone(resolver_cuadrado([[1, 1], [2, 2]], [1, 2]))

    def test_determinante_entero(self):
        self.assertEqual(determinante_entero([[1, 2], [3, 4]]), -2)
        self.assertEqual(determinante_entero([[1, 0], [0, 1]]), 1)


class PruebasSmith(unittest.TestCase):
    def test_invariantes_c3(self):
        A = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]
        info = invariantes_smith(A)
        self.assertEqual(info["factores"], [1, 1, 2])
        self.assertEqual(info["torsion"], [2])
        self.assertEqual(info["rango"], 3)

    def test_transformaciones_unimodulares_reconstruyen(self):
        A = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]
        D, U, V = smith_con_transformaciones(A)
        self.assertEqual(multiplicar_matriz(multiplicar_matriz(U, A), V), D)
        self.assertEqual(D, [[1, 0, 0], [0, 1, 0], [0, 0, 2]])
        self.assertEqual(abs(determinante_entero(U)), 1)
        self.assertEqual(abs(determinante_entero(V)), 1)

    def test_torsion_c3_orden_dos(self):
        A = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]
        self.assertEqual(torsion_de_smith(A), {"factores": [2], "orden": 2})

    def test_resolver_entero_c3_imposible(self):
        A = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]
        self.assertIsNone(resolver_entero(A, [1, 1, 1]))

    def test_resolver_entero_c4_posible(self):
        A = [[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1], [1, 0, 0, 1]]
        x = resolver_entero(A, [1, 1, 1, 1])
        self.assertIsNotNone(x)
        self.assertEqual(A[0][0] * x[0] + A[0][1] * x[1], 1)


class PruebasProgramacionLineal(unittest.TestCase):
    def test_lp_max_simplex(self):
        valor, x = lp_max([Fraction(1), Fraction(1)],
                          [[1, 1], [-1, 0], [0, -1]], [1, 0, 0])
        self.assertEqual(valor, Fraction(1))
        self.assertEqual(sum(x), Fraction(1))

    def test_lp_max_infactible(self):
        valor, x = lp_max([Fraction(1)], [[1], [-1]], [0, -1])
        self.assertIsNone(valor)
        self.assertIsNone(x)

    def test_lp_max_no_acotado(self):
        valor, x = lp_max([Fraction(1)], [[-1]], [0])
        self.assertIsNone(valor)

    def test_lp_min_y_vertices_coinciden(self):
        c = [Fraction(3), Fraction(-1)]
        A = [[1, 1], [-1, 0], [0, -1], [1, 0], [0, 1]]
        b = [2, 0, 0, 5, 5]
        v1, _ = lp_min(c, A, b)
        v2, _ = lp_min_vertices(c, A, b)
        self.assertEqual(v1, v2)

    def test_lp_factible(self):
        x = lp_factible([[1], [-1]], [1, 0])
        self.assertIsNotNone(x)
        self.assertTrue(0 <= x[0] <= 1)

    def test_lp_factible_vacio(self):
        self.assertIsNone(lp_factible([[1], [-1]], [0, -1]))

    def test_tableau_entero_coincide_con_vertices(self):
        # Varios poliedros con datos enteros: el simplex entero y la
        # enumeracion de vertices deben dar el mismo optimo exacto.
        casos = [
            ([Fraction(1), Fraction(2)],
             [[1, 1], [-1, 0], [0, -1], [2, 1]], [4, 0, 0, 6]),
            ([Fraction(-3), Fraction(1)],
             [[1, 0], [0, 1], [-1, 0], [0, -1]], [2, 2, 0, 0]),
            ([Fraction(1), Fraction(1), Fraction(1)],
             [[1, 1, 0], [0, 1, 1], [1, 0, 1],
              [-1, 0, 0], [0, -1, 0], [0, 0, -1]],
             [2, 2, 2, 0, 0, 0]),
        ]
        for c, A, b in casos:
            v_simplex, _ = lp_min(c, A, b)
            v_vertices, _ = lp_min_vertices(c, A, b)
            self.assertEqual(v_simplex, v_vertices)

    def test_tableau_entero_escala_fracciones(self):
        # Restricciones con denominadores: se escalan a enteros sin perder
        # exactitud.
        valor, x = lp_max([1], [[Fraction(1, 2)], [Fraction(-1)]],
                          [Fraction(3, 2), 0])
        self.assertEqual(valor, Fraction(3))
        self.assertEqual(x, [Fraction(3)])

    def test_tableau_entero_con_igualdad_degenerada(self):
        # Una restriccion de igualdad se escribe como dos desigualdades:
        # el optimo es unico aunque haya degeneracion.
        valor, x = lp_min([1, 1], [[1, 1], [-1, -1]], [2, -2])
        self.assertEqual(valor, Fraction(2))
        self.assertEqual(sum(x), Fraction(2))

    def test_tableau_entero_sin_restricciones(self):
        valor, x = lp_max([0, 0], [], [])
        self.assertEqual(valor, Fraction(0))
        self.assertEqual(x, [Fraction(0), Fraction(0)])


if __name__ == "__main__":
    unittest.main()
