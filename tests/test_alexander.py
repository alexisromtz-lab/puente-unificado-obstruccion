"""Pruebas de la dualidad de Alexander, Euler y reparacion (v0.5.0)."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import alexander as ax  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
)
from puente_unificado.sistema import (  # noqa: E402
    familia,
    hipergrafo_ternario,
)


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fam = familia()
        cls.c3 = cls.fam["ciclo_3_frustrado"]
        cls.c4 = cls.fam["ciclo_4_consistente"]
        cls.arbol = cls.fam["arbol_abierto"]
        cls.ternario = hipergrafo_ternario()
        cls.dos = ax._dos_triangulos()
        cls.a3 = ax.analizar_testigo(cls.c3)
        cls.a4 = ax.analizar_testigo(cls.c4)
        cls.aa = ax.analizar_testigo(cls.arbol)
        cls.at = ax.analizar_testigo(cls.ternario)
        cls.ad = ax.analizar_testigo(cls.dos)
        cls.bloque = ax.construir_dualidad()


class PruebasUtilidades(Base):
    def test_version(self):
        self.assertEqual(__version__, "0.24.0")

    def test_bits(self):
        self.assertEqual(ax._bits(0), 0)
        self.assertEqual(ax._bits(7), 3)
        self.assertEqual(ax._bits(56), 3)

    def test_caras_c3_cuenta(self):
        n, caras = ax._caras_de_instancia(self.c3)
        self.assertEqual(n, 3)
        self.assertEqual(len(caras), 7)
        self.assertIn(0, caras)
        self.assertNotIn(7, caras)

    def test_caras_c4_simplex_completo(self):
        n, caras = ax._caras_de_instancia(self.c4)
        self.assertEqual(len(caras), 1 << n)
        self.assertFalse(ax._es_propio(n, caras))

    def test_arbol_simplex_completo(self):
        n, caras = ax._caras_de_instancia(self.arbol)
        self.assertEqual(len(caras), 1 << n)
        self.assertFalse(ax._es_propio(n, caras))

    def test_c3_propio(self):
        self.assertTrue(self.a3["propio"])

    def test_ternario_propio(self):
        self.assertTrue(self.at["propio"])

    def test_dos_triangulos_propio(self):
        self.assertTrue(self.ad["propio"])

    def test_c3_uniforme(self):
        self.assertTrue(self.a3["uniforme"])

    def test_ternario_uniforme(self):
        self.assertTrue(self.at["uniforme"])

    def test_dos_triangulos_no_uniforme(self):
        self.assertFalse(self.ad["uniforme"])

    def test_f_vector_c3(self):
        self.assertEqual(self.a3["complejo"]["f_vector"], [3, 3, 0])

    def test_f_vector_ternario(self):
        self.assertEqual(self.at["complejo"]["f_vector"], [4, 6, 4, 0])

    def test_f_vector_dos_triangulos(self):
        self.assertEqual(
            self.ad["complejo"]["f_vector"], [6, 15, 18, 9, 0, 0])

    def test_dimension_c3(self):
        self.assertEqual(self.a3["complejo"]["dimension"], 1)

    def test_dimension_dual_c3(self):
        self.assertEqual(self.a3["dual"]["dimension"], -1)

    def test_dimension_dos(self):
        self.assertEqual(self.ad["complejo"]["dimension"], 3)


class PruebasBettiEuler(Base):
    def test_betti_c3(self):
        self.assertEqual(self.a3["complejo"]["betti_reducida"],
                         [0, 0, 1, 0])

    def test_betti_c4(self):
        self.assertEqual(self.a4["complejo"]["betti_reducida"],
                         [0, 0, 0, 0, 0])

    def test_betti_ternario(self):
        self.assertEqual(self.at["complejo"]["betti_reducida"],
                         [0, 0, 0, 1, 0])

    def test_betti_dos_triangulos(self):
        self.assertEqual(self.ad["complejo"]["betti_reducida"],
                         [0, 0, 0, 0, 1, 0, 0])

    def test_betti_dual_c3(self):
        self.assertEqual(self.a3["dual"]["betti_reducida"],
                         [1, 0, 0, 0])

    def test_betti_dual_ternario(self):
        self.assertEqual(self.at["dual"]["betti_reducida"],
                         [1, 0, 0, 0, 0])

    def test_betti_dual_dos_triangulos(self):
        self.assertEqual(self.ad["dual"]["betti_reducida"],
                         [0, 1, 0, 0, 0, 0, 0])

    def test_euler_c3(self):
        self.assertEqual(self.a3["euler"]["reducida_K"], -1)

    def test_euler_c4(self):
        n, caras = ax._caras_de_instancia(self.c4)
        self.assertEqual(ax._euler_reducida(n, caras), 0)

    def test_euler_ternario(self):
        self.assertEqual(self.at["euler"]["reducida_K"], 1)

    def test_euler_dos_triangulos(self):
        self.assertEqual(self.ad["euler"]["reducida_K"], -1)


class PruebasDual(Base):
    def test_dual_c3_es_solo_vacio(self):
        n, caras = ax._caras_de_instancia(self.c3)
        self.assertEqual(ax._dual_alexander(n, caras), {0})

    def test_dual_ternario_es_solo_vacio(self):
        n, caras = ax._caras_de_instancia(self.ternario)
        self.assertEqual(ax._dual_alexander(n, caras), {0})

    def test_dual_dos_triangulos_cuenta(self):
        self.assertEqual(self.ad["dual"]["caras"], 15)

    def test_minimales_c3(self):
        self.assertEqual(self.a3["dual"]["minimales_no_caras"], [7])

    def test_minimales_ternario(self):
        self.assertEqual(self.at["dual"]["minimales_no_caras"], [15])

    def test_minimales_dos_triangulos(self):
        self.assertEqual(self.a3["dual"]["minimales_no_caras"], [7])
        self.assertEqual(self.ad["dual"]["minimales_no_caras"], [7, 56])

    def test_facetas_c3(self):
        self.assertEqual(self.a3["dual"]["facetas"], [0])

    def test_facetas_dos_triangulos(self):
        self.assertEqual(self.ad["dual"]["facetas"], [7, 56])

    def test_biyeccion_c3(self):
        self.assertTrue(self.a3["dual"]["biyeccion_ok"])
        self.assertEqual(self.a3["dual"]["biyeccion"], [[7, 0]])

    def test_biyeccion_dos_triangulos(self):
        self.assertTrue(self.ad["dual"]["biyeccion_ok"])
        self.assertEqual(self.ad["dual"]["biyeccion"],
                         [[7, 56], [56, 7]])

    def test_dualidad_homologica_c3(self):
        beta = self.a3["complejo"]["betti_reducida"]
        dual = self.a3["dual"]["betti_reducida"]
        self.assertEqual(dual[0], beta[2])
        self.assertEqual(dual[1], 0)
        self.assertTrue(ax.ley_dualidad_homologica()["se_cumple"])

    def test_dualidad_homologica_dos_triangulos(self):
        beta = self.ad["complejo"]["betti_reducida"]
        dual = self.ad["dual"]["betti_reducida"]
        self.assertEqual(dual[0], beta[5])
        self.assertEqual(dual[1], beta[4])
        self.assertEqual(dual[1], 1)


class PruebasLeyes(Base):
    def test_h17_todas(self):
        self.assertTrue(self.bloque["leyes"]["H_UNI_17"]["se_cumple"])

    def test_h17_excluye_simplex(self):
        t = self.bloque["leyes"]["H_UNI_17"]["testigos"]
        self.assertFalse(t["ciclo_4_consistente"]["aplica"])
        self.assertTrue(t["ciclo_4_consistente"]["se_cumple"])
        self.assertFalse(t["arbol_abierto"]["aplica"])

    def test_h18_todas(self):
        self.assertTrue(self.bloque["leyes"]["H_UNI_18"]["se_cumple"])

    def test_h18_complemento_c3(self):
        t = self.bloque["leyes"]["H_UNI_18"]["testigos"][
            "ciclo_3_frustrado"]
        self.assertEqual(t["minimales_no_caras"], [7])
        self.assertEqual(t["facetas"], [0])
        self.assertEqual(t["biyeccion"], [[7, 0]])

    def test_h19_todas(self):
        self.assertTrue(self.bloque["leyes"]["H_UNI_19"]["se_cumple"])

    def test_h19_signo_c3(self):
        e = self.a3["euler"]
        self.assertEqual(e["signo"], 1)
        self.assertEqual(e["reducida_K"], -1)
        self.assertEqual(e["reducida_dual"], -1)
        self.assertEqual(e["producto"], -1)

    def test_h19_signo_ternario(self):
        e = self.at["euler"]
        self.assertEqual(e["signo"], -1)
        self.assertEqual(e["reducida_K"], 1)
        self.assertEqual(e["reducida_dual"], -1)
        self.assertEqual(e["producto"], 1)

    def test_h20_todas(self):
        self.assertTrue(self.bloque["leyes"]["H_UNI_20"]["se_cumple"])

    def test_h20_c3_repara(self):
        r = self.a3["reparacion"]
        self.assertTrue(r["aplica"])
        self.assertTrue(r["se_cumple"])
        self.assertEqual(r["minimal_unico"], 7)
        self.assertEqual(r["dof_antes"], 1)
        self.assertEqual(r["dof_despues"], 0)

    def test_h20_c3_barras(self):
        r = self.a3["reparacion"]
        self.assertEqual(
            [(b["tipo"], b["grado"], b["nacimiento"], b["muerte"])
             for b in r["barras_perdidas"]],
            [("esencial", 1, 2, None)])
        self.assertEqual(
            [(b["tipo"], b["grado"], b["nacimiento"], b["muerte"])
             for b in r["barras_ganadas"]],
            [("finita", 1, 2, 3)])

    def test_h20_ternario_repara(self):
        r = self.at["reparacion"]
        self.assertTrue(r["aplica"])
        self.assertTrue(r["se_cumple"])
        self.assertEqual(r["minimal_unico"], 15)
        self.assertEqual(r["dof_antes"], 1)
        self.assertEqual(r["dof_despues"], 0)
        self.assertEqual(
            [(b["tipo"], b["grado"], b["nacimiento"], b["muerte"])
             for b in r["barras_ganadas"]],
            [("finita", 2, 3, 4)])

    def test_h20_excluye_no_uniforme(self):
        t = self.bloque["leyes"]["H_UNI_20"]["testigos"][
            "dos_triangulos"]
        self.assertFalse(t["aplica"])
        self.assertTrue(t["se_cumple"])

    def test_emparejamiento_coste_uno(self):
        for a in (self.a3, self.at):
            emp = a["reparacion"]["emparejamiento"]
            self.assertTrue(emp["completo"])
            self.assertEqual(emp["coste_total"], 1)
            self.assertEqual(len(emp["pares"]), 1)
            self.assertEqual(emp["pares"][0]["tipo"], "esencial_a_finita")

    def test_cuello_botella_no_definido(self):
        for a in (self.a3, self.at):
            r = a["reparacion"]
            self.assertIsNone(r["distancia_cuello_botella"])
            self.assertIn("infinita", r["motivo_distancia"])


class PruebasContraejemplo(Base):
    def test_contraejemplo_se_cumple(self):
        self.assertTrue(self.bloque["contraejemplo_dos_triangulos"][
            "se_cumple"])

    def test_contraejemplo_minimales(self):
        c = self.bloque["contraejemplo_dos_triangulos"]
        self.assertEqual(c["minimales_no_caras"], [7, 56])
        self.assertEqual(c["dof_inicial"], 1)

    def test_contraejemplo_dos_reparaciones(self):
        c = self.bloque["contraejemplo_dos_triangulos"]
        self.assertEqual(len(c["reparaciones"]), 2)

    def test_contraejemplo_aumenta_dof(self):
        for r in self.bloque["contraejemplo_dos_triangulos"][
                "reparaciones"]:
            self.assertEqual(r["dof_antes"], 1)
            self.assertEqual(r["dof_despues"], 2)
            self.assertFalse(r["reduce_dof"])

    def test_contraejemplo_gana_esencial_grado_2(self):
        for r in self.bloque["contraejemplo_dos_triangulos"][
                "reparaciones"]:
            self.assertEqual(r["barras_perdidas"], [])
            self.assertEqual(
                [(b["tipo"], b["grado"], b["nacimiento"], b["muerte"])
                 for b in r["barras_ganadas"]],
                [("esencial", 2, 3, None)])


class PruebasBloque(Base):
    def test_claves_del_bloque(self):
        self.assertEqual(
            set(self.bloque),
            {"testigos", "leyes", "contraejemplo_dos_triangulos",
             "todas", "lectura"})

    def test_cinco_testigos(self):
        self.assertEqual(
            set(self.bloque["testigos"]),
            {"ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
             "hipergrafo_ternario", "dos_triangulos"})

    def test_etiquetas_de_leyes(self):
        for nombre in ("H_UNI_17", "H_UNI_18", "H_UNI_19", "H_UNI_20"):
            self.assertEqual(self.bloque["leyes"][nombre]["nombre"], nombre)

    def test_todas(self):
        self.assertTrue(self.bloque["leyes"]["todas"])
        self.assertTrue(self.bloque["todas"])

    def test_determinista(self):
        otro = ax.construir_dualidad()
        self.assertEqual(json_canonico(self.bloque), json_canonico(otro))

    def test_sin_float(self):
        self.assertFalse(contiene_float(self.bloque))

    def test_sin_rutas_absolutas(self):
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_json_serializable(self):
        texto = json_canonico(self.bloque)
        self.assertEqual(json.loads(texto), json.loads(texto))


if __name__ == "__main__":
    unittest.main()
