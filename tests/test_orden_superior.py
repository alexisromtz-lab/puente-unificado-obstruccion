"""Pruebas de las obstrucciones de orden superior y de las leyes cruzadas.

Cubren el bloque ``orden_superior`` de ``v0.2.0``: el complejo ``RP^2``
(torsion 2 secundaria), el par de Borromeo (producto de Massey ternario), el
hipergrafo ternario ``J - I`` (torsion ``Z/3``) y las tres leyes
``H_UNI_5``-``H_UNI_7``.  Todo se comprueba con aritmetica exacta.
"""

import os
import sys
import unittest
from fractions import Fraction

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import cohomologia_stokes, frontera_entera  # noqa: E402
from puente_unificado import juegos_kkt, orden_superior  # noqa: E402
from puente_unificado.sistema import (  # noqa: E402
    familia, hipergrafo_ternario, juego_capacidad,
)


class PruebasRP2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rp2 = cohomologia_stokes.validar_rp2()

    def test_dimensiones(self):
        self.assertEqual(self.rp2["vertices"], 6)
        self.assertEqual(self.rp2["aristas"], 15)
        self.assertEqual(self.rp2["caras"], 10)

    def test_d_cuadrado_cero(self):
        self.assertTrue(self.rp2["d1_d2_cero"])

    def test_rangos_sobre_q(self):
        self.assertEqual(self.rp2["rango_d1_Q"], 5)
        self.assertEqual(self.rp2["rango_d2_Q"], 10)

    def test_rangos_sobre_f2(self):
        self.assertEqual(self.rp2["rango_d1_F2"], 5)
        self.assertEqual(self.rp2["rango_d2_F2"], 9)

    def test_betti_racional_aciclico(self):
        self.assertEqual(self.rp2["betti_Q"], [1, 0, 0])

    def test_betti_mod2_trivial(self):
        self.assertEqual(self.rp2["betti_F2"], [1, 1, 1])

    def test_alpha_es_cociclo(self):
        self.assertTrue(self.rp2["cociclo_alpha"])
        self.assertTrue(any(self.rp2["clase_alpha"]))
        self.assertEqual(len(self.rp2["copa_alpha_alpha"]), 10)

    def test_copa_alpha_alpha_no_nula(self):
        self.assertTrue(self.rp2["copa_no_nula"])
        self.assertEqual(self.rp2["copa_residuo_mod2"],
                         [0, 0, 0, 0, 0, 0, 0, 0, 0, 1])

    def test_no_orientable_y_nucleo_trivial(self):
        self.assertFalse(self.rp2["orientable"])
        self.assertTrue(self.rp2["nucleo_entero_trivial"])

    def test_determinista(self):
        otro = cohomologia_stokes.validar_rp2()
        self.assertEqual(otro["copa_residuo_mod2"],
                         self.rp2["copa_residuo_mod2"])


class PruebasBorromeo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bor = cohomologia_stokes.validar_borromeo()

    def test_d_cuadrado_cero(self):
        self.assertTrue(self.bor["d_cuadrado_cero"])

    def test_dimensiones_de_h(self):
        self.assertEqual(self.bor["dim_H"], [1, 3, 8, 12, 8, 3, 1])

    def test_tres_pares(self):
        self.assertEqual(sorted(self.bor["pares"]), ["a_b", "a_c", "b_c"])

    def test_todos_los_pares_exactos(self):
        self.assertTrue(self.bor["pares_todos_exactos"])
        for par in self.bor["pares"].values():
            self.assertTrue(par["exacto"])

    def test_massey_definido(self):
        self.assertTrue(self.bor["massey"]["definido"])

    def test_massey_grado_dos(self):
        self.assertEqual(self.bor["massey"]["grado"], 2)

    def test_massey_no_nulo(self):
        self.assertTrue(self.bor["massey"]["no_nulo"])

    def test_massey_fuera_de_indeterminacion(self):
        self.assertFalse(self.bor["massey"]["en_indeterminacion"])

    def test_massey_entero(self):
        for valor in self.bor["massey"]["clase"]:
            self.assertEqual(Fraction(valor).denominator, 1)


class PruebasTernario(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.h = hipergrafo_ternario()
        cls.tern = frontera_entera.analizar_hipergrafo(cls.h)

    def test_figura(self):
        self.assertEqual(self.tern["vertices"], 4)
        self.assertEqual(self.tern["aristas"], 4)
        self.assertEqual(self.tern["filas"], 4)

    def test_aridad_tres(self):
        self.assertEqual(self.tern["aridad_maxima"], 3)
        self.assertEqual(self.tern["aridades"], [3])

    def test_smith(self):
        self.assertEqual(self.tern["invariantes_smith"], [1, 1, 1, 3])

    def test_torsion_tres(self):
        self.assertEqual(self.tern["orden_torsion"], 3)
        self.assertEqual(self.tern["factores_torsion"], [3])

    def test_delta_global_dos(self):
        self.assertEqual(self.tern["delta_global"], 2)
        self.assertEqual(self.tern["L_Z"], 3)
        self.assertEqual(self.tern["L_Q"], 1)

    def test_relajacion_racional_unica(self):
        self.assertTrue(self.tern["tiene_solucion_racional"])
        self.assertTrue(self.tern["relajacion_unica_no_entera"])
        self.assertEqual(self.tern["solucion_racional"],
                         [Fraction(1, 3)] * 4)

    def test_sin_solucion_entera(self):
        self.assertFalse(self.tern["tiene_solucion_entera"])
        self.assertIsNone(self.tern["solucion_entera"])

    def test_todo_subconjunto_propio_cierra(self):
        self.assertTrue(self.tern["todos_subconjuntos_propios_consistentes"])
        self.assertEqual(self.tern["subconjuntos_propios_fallidos"], [])

    def test_mod2_y_mod101_no_ven_la_torsion(self):
        self.assertTrue(self.tern["consistente_mod2"])
        self.assertTrue(self.tern["consistente_mod101"])

    def test_orden_ternario(self):
        self.assertEqual(self.tern["orden_obstruccion"], "ternario")


class PruebasJuegoConsistencia(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        fam = familia()
        cls.j3 = juegos_kkt.juego_consistencia(fam["ciclo_3_frustrado"])
        cls.j4 = juegos_kkt.juego_consistencia(fam["ciclo_4_consistente"])
        cls.ja = juegos_kkt.juego_consistencia(fam["arbol_abierto"])
        cls.jt = juegos_kkt.juego_consistencia(hipergrafo_ternario())

    def test_c3_solo_el_total_falla(self):
        self.assertEqual(self.j3["tabla"][7], 0)
        for S in range(7):
            self.assertEqual(self.j3["tabla"][S], 1)

    def test_c3_orden_tres(self):
        self.assertEqual(juegos_kkt.orden_interaccion(self.j3), 3)

    def test_c3_dividendo_en_el_total(self):
        self.assertEqual(juegos_kkt.dividendos_harsanyi(self.j3)["soporte"],
                         {0: 1, 7: -1})

    def test_c4_constante(self):
        self.assertEqual(set(self.j4["tabla"].values()), {1})
        self.assertEqual(juegos_kkt.orden_interaccion(self.j4), 0)

    def test_arbol_constante(self):
        self.assertEqual(set(self.ja["tabla"].values()), {1})
        self.assertEqual(juegos_kkt.orden_interaccion(self.ja), 0)

    def test_ternario_orden_cuatro(self):
        self.assertEqual(self.jt["tabla"][15], 0)
        self.assertEqual(juegos_kkt.orden_interaccion(self.jt), 4)

    def test_ternario_dividendo_maximo(self):
        self.assertEqual(juegos_kkt.dividendos_harsanyi(self.jt)["soporte"],
                         {0: 1, 15: -1})

    def test_sin_pesos_ni_cuota(self):
        for juego in (self.j3, self.j4, self.ja, self.jt):
            self.assertIsNone(juego["pesos"])
            self.assertIsNone(juego["cuota"])


class PruebasDualidad(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        fam = familia()
        cls.casos = {
            "C3": juego_capacidad("ciclo_3_frustrado"),
            "C4": juego_capacidad("ciclo_4_consistente"),
            "arbol": juego_capacidad("arbol_abierto"),
            "tern": orden_superior._juego_capacidad_testigo(
                "hipergrafo_ternario"),
        }
        cls.dual = {k: juegos_kkt.dualidad_least_core(j)
                    for k, j in cls.casos.items()}

    def test_identidad_primal_dual(self):
        for clave, dual in self.dual.items():
            self.assertTrue(dual["identidad_dual"], clave)
            self.assertEqual(dual["eps_primal"], dual["eps_dual"], clave)

    def test_holgura_media_igual_maxima(self):
        for clave, dual in self.dual.items():
            self.assertTrue(dual["holgura_media_igual_maxima"], clave)

    def test_complementariedad(self):
        for dual in self.dual.values():
            self.assertTrue(dual["complementariedad"])

    def test_estacionariedad(self):
        for dual in self.dual.values():
            self.assertTrue(dual["estacionariedad"])

    def test_core_vacio_ssi_eps_positivo(self):
        for dual in self.dual.values():
            self.assertTrue(dual["eps_no_positivo_ssi_core"])

    def test_eps_concretos(self):
        self.assertEqual(self.dual["C3"]["eps_primal"], Fraction(1, 3))
        self.assertEqual(self.dual["C4"]["eps_primal"], Fraction(0))
        self.assertEqual(self.dual["arbol"]["eps_primal"], Fraction(0))
        self.assertEqual(self.dual["tern"]["eps_primal"], Fraction(1, 4))

    def test_bondareva_balanceado(self):
        self.assertFalse(self.dual["C3"]["bondareva_balanceado"])
        self.assertTrue(self.dual["C4"]["bondareva_balanceado"])
        self.assertFalse(self.dual["tern"]["bondareva_balanceado"])

    def test_suma_de_mu(self):
        for clave, dual in self.dual.items():
            self.assertEqual(dual["suma_mu"], 1, clave)


class PruebasLeyes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bloque = orden_superior.construir_orden_superior()
        cls.leyes = cls.bloque["leyes"]

    def test_las_tres_leyes_se_cumplen(self):
        self.assertTrue(self.leyes["todas"])
        for nombre in ("H_UNI_5", "H_UNI_6", "H_UNI_7"):
            self.assertTrue(self.leyes[nombre]["se_cumple"], nombre)

    def test_etiquetas(self):
        for nombre in ("H_UNI_5", "H_UNI_6", "H_UNI_7"):
            self.assertEqual(self.leyes[nombre]["nombre"], nombre)

    def test_h5_refinadas_coinciden(self):
        ley = self.leyes["H_UNI_5"]
        self.assertTrue(ley["refinadas_coinciden"])
        for clave, testigo in ley["testigos"].items():
            self.assertTrue(testigo["refinadas_coinciden"], clave)

    def test_h5_secundario_ternario(self):
        ley = self.leyes["H_UNI_5"]
        self.assertEqual(ley["testigos_secundarios"], ["hipergrafo_ternario"])
        self.assertEqual(ley["secundario_esperado"], ["hipergrafo_ternario"])

    def test_h6_intermedios_nulos(self):
        ley = self.leyes["H_UNI_6"]
        self.assertTrue(ley["intermedios_nulos"])
        self.assertEqual(sorted(ley["obstruidos"]),
                         ["ciclo_3_frustrado", "hipergrafo_ternario"])

    def test_h6_orden_igual_numero_de_piezas(self):
        self.assertTrue(self.leyes["H_UNI_6"]["orden_igual_numero_de_piezas"])

    def test_h7_pitagoras(self):
        ley = self.leyes["H_UNI_7"]
        self.assertTrue(ley["pitagoras"])
        for clave, testigo in ley["testigos"].items():
            self.assertTrue(testigo["pitagoras"], clave)

    def test_h7_identidades(self):
        ley = self.leyes["H_UNI_7"]
        for campo in ("identidad_primal_dual", "holgura_media_igual_maxima",
                      "complementariedad", "estacionariedad",
                      "criterio_bondareva", "pitagoras"):
            self.assertTrue(ley[campo], campo)


class PruebasBloqueOrdenSuperior(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bloque = orden_superior.construir_orden_superior()

    def test_claves_del_bloque(self):
        self.assertEqual(set(self.bloque),
                         {"rp2", "borromeo", "ternario", "leyes"})

    def test_testigos_declarados(self):
        self.assertEqual(orden_superior.TESTIGOS_ORDEN_SUPERIOR,
                         ("ciclo_3_frustrado", "ciclo_4_consistente",
                          "arbol_abierto", "hipergrafo_ternario"))

    def test_bloque_determinista(self):
        from puente_unificado.exacto import json_canonico
        otro = orden_superior.construir_orden_superior()
        self.assertEqual(json_canonico(otro), json_canonico(self.bloque))

    def test_bloque_sin_float_ni_rutas(self):
        from puente_unificado.exacto import (contiene_float,
                                             contiene_ruta_absoluta)
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_ternario_del_bloque(self):
        tern = self.bloque["ternario"]
        self.assertEqual(tern["orden_torsion"], 3)
        self.assertTrue(tern["todos_subconjuntos_propios_consistentes"])
        self.assertFalse(tern["tiene_solucion_entera"])

    def test_rp2_del_bloque(self):
        rp2 = self.bloque["rp2"]
        self.assertTrue(rp2["copa_no_nula"])
        self.assertFalse(rp2["orientable"])
        self.assertTrue(rp2["nucleo_entero_trivial"])

    def test_borromeo_del_bloque(self):
        bor = self.bloque["borromeo"]
        self.assertTrue(bor["massey_no_nulo"])
        self.assertEqual(bor["massey_grado"], 2)


if __name__ == "__main__":
    unittest.main()
