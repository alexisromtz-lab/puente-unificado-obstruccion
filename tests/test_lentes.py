"""Pruebas matematicas de las seis lentes sobre el sistema canonico."""

import os
import sys
import unittest
from fractions import Fraction

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import algebra_fp, bellman_exacto  # noqa: E402
from puente_unificado import cohomologia_stokes, frontera_entera  # noqa: E402
from puente_unificado import juegos_kkt  # noqa: E402
from puente_unificado.exacto import fstr  # noqa: E402
from puente_unificado.sistema import familia, juego_capacidad  # noqa: E402


class BaseLentes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fam = familia()
        cls.c3 = cls.fam["ciclo_3_frustrado"]
        cls.c4 = cls.fam["ciclo_4_consistente"]
        cls.arbol = cls.fam["arbol_abierto"]
        cls.coh = {k: cohomologia_stokes.analizar_simplicial(v)
                   for k, v in cls.fam.items()}
        cls.ent = {k: frontera_entera.analizar(v) for k, v in cls.fam.items()}
        cls.fp = {k: algebra_fp.analizar(v) for k, v in cls.fam.items()}
        cls.juegos = {k: juegos_kkt.analizar(v, juego_capacidad(k))
                      for k, v in cls.fam.items()}
        cls.bell = {k: bellman_exacto.analizar(v) for k, v in cls.fam.items()}


class PruebasCohomologia(BaseLentes):
    def test_betti_c3(self):
        self.assertEqual(self.coh["ciclo_3_frustrado"]["betti"], [1, 1, 0])

    def test_betti_c4(self):
        self.assertEqual(self.coh["ciclo_4_consistente"]["betti"], [1, 1, 0])

    def test_betti_arbol(self):
        self.assertEqual(self.coh["arbol_abierto"]["betti"], [1, 0, 0])

    def test_clase_holonomia_c3_no_nula(self):
        r = self.coh["ciclo_3_frustrado"]
        self.assertTrue(r["clase_holonomia_no_nula"])
        self.assertEqual(r["residuo_clase_mod2"], [0, 0, 1])
        self.assertEqual(r["orden_obstruccion"], 2)

    def test_clase_holonomia_c4_nula(self):
        self.assertFalse(self.coh["ciclo_4_consistente"]["clase_holonomia_no_nula"])
        self.assertEqual(self.coh["ciclo_4_consistente"]["residuo_clase_mod2"],
                         [0, 0, 0, 0])

    def test_stokes_c3_uno_c4_cero(self):
        self.assertEqual(
            self.coh["ciclo_3_frustrado"]["emparejamiento_stokes_mod2"], 1)
        self.assertEqual(
            self.coh["ciclo_4_consistente"]["emparejamiento_stokes_mod2"], 0)

    def test_curvatura_y_relleno(self):
        c3 = self.coh["ciclo_3_frustrado"]
        c4 = self.coh["ciclo_4_consistente"]
        self.assertEqual(c3["curvatura_2_celda"], 1)
        self.assertFalse(c3["relleno_entero"])
        self.assertEqual(c4["curvatura_2_celda"], 0)
        self.assertTrue(c4["relleno_entero"])

    def test_massey_heisenberg_no_nulo(self):
        m = cohomologia_stokes.validar_massey()
        self.assertEqual(m["dim_H"], [1, 2, 2, 1])
        self.assertEqual(m["copa_a_b"], [Fraction(0), Fraction(0), Fraction(0)])
        self.assertTrue(m["massey_a_a_b"]["definido"])
        self.assertTrue(m["massey_a_a_b"]["no_nulo"])
        self.assertFalse(m["massey_a_a_b"]["en_indeterminacion"])

    def test_ciclos_cdga_dimensiones(self):
        r = cohomologia_stokes.validar_ciclos()
        self.assertEqual(r["frustrado_h1"]["dim_H"], [1, 0, 1, 2])
        self.assertEqual(r["consistente_h0"]["dim_H"], [1, 1, 2, 2])
        self.assertTrue(r["frustrado_h1"]["curvatura"])
        self.assertFalse(r["consistente_h0"]["curvatura"])


class PruebasFronteraEntera(BaseLentes):
    def test_smith_c3_dos(self):
        r = self.ent["ciclo_3_frustrado"]
        self.assertEqual(r["invariantes_smith"], [1, 1, 2])
        self.assertEqual(r["factores_torsion"], [2])
        self.assertEqual(r["orden_torsion"], 2)

    def test_delta_c3_uno(self):
        r = self.ent["ciclo_3_frustrado"]
        self.assertEqual((r["L_Z"], r["L_Q"], r["delta_global"]), (2, 1, 1))
        self.assertFalse(r["tiene_solucion_entera"])
        self.assertTrue(r["tiene_solucion_racional"])

    def test_multiplo_minimo_dos(self):
        r = self.ent["ciclo_3_frustrado"]
        self.assertEqual(r["multiplo_minimo_de_b"], 2)
        self.assertTrue(r["dos_b_en_imagen_entera"])

    def test_certificado_paridad_c3(self):
        cert = self.ent["ciclo_3_frustrado"]["certificado_paridad"]
        self.assertIsNotNone(cert)
        self.assertTrue(cert["verificado"])
        self.assertEqual(cert["y"], [1, 1, 1])
        self.assertEqual(cert["y_dot_b_mod2"], 1)

    def test_delta_cero_c4_y_arbol(self):
        self.assertEqual(self.ent["ciclo_4_consistente"]["delta_global"], 0)
        self.assertEqual(self.ent["arbol_abierto"]["delta_global"], 0)

    def test_solucion_entera_c4(self):
        r = self.ent["ciclo_4_consistente"]
        self.assertTrue(r["tiene_solucion_entera"])
        self.assertTrue(r["local_todo_consistente"])


class PruebasAlgebraFp(BaseLentes):
    def test_c3_booleano_insatisfacible(self):
        r = self.fp["ciclo_3_frustrado"]["P_PEQUENO"]
        self.assertFalse(r["booleano"]["satisfacible"])
        self.assertEqual(r["booleano"]["dim_cociente"], 0)

    def test_c3_certificado_nullstellensatz(self):
        cert = self.fp["ciclo_3_frustrado"]["P_PEQUENO"]["booleano"]["certificado"]
        self.assertTrue(cert["existe"])
        self.assertTrue(cert["identidad_completa"])
        self.assertTrue(cert["verificado"])

    def test_c3_relajacion_unica(self):
        r = self.fp["ciclo_3_frustrado"]
        self.assertTrue(r["relajacion_unica_no_booleana"])
        self.assertEqual(r["P_PEQUENO"]["solucion_racional"],
                         [Fraction(1, 2)] * 3)

    def test_identidad_tambien_mod_p_grande(self):
        r = self.fp["ciclo_3_frustrado"]["P_BN254"]
        self.assertTrue(r["booleano"]["certificado"]["identidad_completa"])

    def test_c4_testigo_booleano(self):
        r = self.fp["ciclo_4_consistente"]["P_PEQUENO"]["booleano"]
        self.assertTrue(r["satisfacible"])
        self.assertFalse(r["certificado"]["existe"])
        self.assertIsNotNone(r["certificado"]["testigo_mascara"])

    def test_arbol_testigo_booleano(self):
        r = self.fp["arbol_abierto"]["P_PEQUENO"]["booleano"]
        self.assertTrue(r["satisfacible"])


class PruebasJuegos(BaseLentes):
    def test_shapley_c3_simetrico(self):
        self.assertEqual(self.juegos["ciclo_3_frustrado"]["shapley"],
                         [Fraction(1, 3)] * 3)

    def test_banzhaf_c3(self):
        r = self.juegos["ciclo_3_frustrado"]["banzhaf"]
        self.assertEqual(r["crudas"], [2, 2, 2])
        self.assertEqual(r["normalizadas"], [Fraction(1, 2)] * 3)
        self.assertEqual(r["suma_normalizada"], Fraction(3, 2))

    def test_nucleo_c3_vacio(self):
        self.assertTrue(self.juegos["ciclo_3_frustrado"]["nucleo"]["vacio"])

    def test_nucleo_c4_punto(self):
        r = self.juegos["ciclo_4_consistente"]["nucleo"]
        self.assertFalse(r["vacio"])
        self.assertEqual(r["punto"], [Fraction(1), Fraction(0),
                                      Fraction(0), Fraction(0)])

    def test_nucleo_arbol_punto(self):
        r = self.juegos["arbol_abierto"]["nucleo"]
        self.assertFalse(r["vacio"])
        self.assertEqual(r["punto"], [Fraction(0), Fraction(0), Fraction(1)])

    def test_least_core_c3_un_tercio(self):
        r = self.juegos["ciclo_3_frustrado"]["least_core"]
        self.assertEqual(r["eps"], Fraction(1, 3))
        self.assertEqual(r["x"], [Fraction(1, 3)] * 3)

    def test_least_core_cero_consistente(self):
        self.assertEqual(
            self.juegos["ciclo_4_consistente"]["least_core"]["eps"], 0)
        self.assertEqual(
            self.juegos["arbol_abierto"]["least_core"]["eps"], 0)

    def test_nucleolo_es_least_core(self):
        for clave in ("ciclo_3_frustrado", "ciclo_4_consistente",
                      "arbol_abierto"):
            r = self.juegos[clave]["nucleolo"]
            self.assertTrue(r["es_least_core"])
        self.assertEqual(self.juegos["ciclo_3_frustrado"]["nucleolo"]["x"],
                         [Fraction(1, 3)] * 3)

    def test_kkt_certifica_least_core(self):
        for clave in self.juegos:
            r = self.juegos[clave]["kkt"]
            self.assertTrue(r["certificado_dual"])
            self.assertTrue(r["estacionariedad"])
            self.assertTrue(r["complementariedad"])

    def test_kkt_mu_c3(self):
        r = self.juegos["ciclo_3_frustrado"]["kkt"]
        self.assertEqual(r["lambda"], Fraction(2, 3))
        self.assertEqual(r["mu"], {3: Fraction(1, 3), 5: Fraction(1, 3),
                                   6: Fraction(1, 3)})

    def test_proyeccion_shapley_distancias(self):
        self.assertEqual(
            self.juegos["ciclo_3_frustrado"]["proyeccion_shapley"]["distancia2"], 0)
        self.assertEqual(
            self.juegos["ciclo_4_consistente"]["proyeccion_shapley"]["distancia2"],
            Fraction(1, 12))
        self.assertEqual(
            self.juegos["arbol_abierto"]["proyeccion_shapley"]["distancia2"],
            Fraction(1, 6))


class PruebasBellman(BaseLentes):
    def test_c3_brecha_dos(self):
        r = self.bell["ciclo_3_frustrado"]
        self.assertEqual(r["V_optimo"], 2)
        self.assertEqual(r["V_rodante"], 0)
        self.assertEqual(r["brecha"], 2)

    def test_c3_residuales_telescopan(self):
        r = self.bell["ciclo_3_frustrado"]
        self.assertEqual(r["residuales"], [2, 0, 0])
        self.assertTrue(r["residuales_no_negativos"])
        self.assertTrue(r["coincide_brecha"])
        self.assertEqual(sum(r["residuales"]), r["brecha"])

    def test_c3_ventana_cierra_en_dos(self):
        r = self.bell["ciclo_3_frustrado"]
        self.assertEqual(r["W"], 1)
        self.assertEqual(r["brecha_cerrada_con"], 2)

    def test_c4_y_arbol_sin_brecha(self):
        self.assertEqual(self.bell["ciclo_4_consistente"]["brecha"], 0)
        self.assertEqual(self.bell["arbol_abierto"]["brecha"], 0)

    def test_arbol_ventana_total(self):
        r = self.bell["arbol_abierto"]
        self.assertEqual(r["W"], r["T"])


if __name__ == "__main__":
    unittest.main()
