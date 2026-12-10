"""Pruebas del puente matroidal (``H_UNI_138``-``H_UNI_141``)."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado import puente_matroidal as pm  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
)
from puente_unificado.verificador import _estructura_pm  # noqa: E402

LEYES = tuple("H_UNI_%d" % i for i in range(138, 142))


class PruebasBloque(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bloque = pm.construir_puente_matroidal()

    def test_claves_y_leyes(self):
        self.assertEqual(
            set(self.bloque),
            {"complejos_canonicos", "dualidad_matroidal",
             "rp2_no_matroidal", "doble_banana", "leyes", "todas",
             "limites"})
        self.assertEqual(set(self.bloque["leyes"]), set(LEYES))
        self.assertTrue(self.bloque["todas"])
        for nombre in LEYES:
            self.assertTrue(self.bloque["leyes"][nombre]["se_cumple"])

    def test_pureza(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))
        json.dumps(self.bloque)

    def test_canonicos(self):
        canonicos = self.bloque["complejos_canonicos"]
        self.assertEqual(canonicos["identificacion"],
                         "Ind(U_{n-1,n}) = d Delta^{n-1}")
        esperados = {
            "3": [3, 3], "4": [4, 6, 4], "5": [5, 10, 10, 5],
            "6": [6, 15, 20, 15, 6], "7": [7, 21, 35, 35, 21, 7]}
        for n, caso in canonicos["casos"].items():
            self.assertTrue(caso["es_esfera"])
            self.assertTrue(caso["es_matroid"])
            self.assertEqual(caso["f_vector"], esperados[n])
            self.assertEqual(caso["dimension"], int(n) - 2)
            self.assertEqual(caso["h_vector"], [1] * int(n))
            self.assertEqual(caso["caras"], (1 << int(n)) - 1)
        self.assertTrue(canonicos["corpus"]["ciclo_3_frustrado"][
            "igual_a_uniforme"])
        self.assertTrue(canonicos["corpus"]["hipergrafo_ternario"][
            "igual_a_uniforme"])
        for contraste in canonicos["contraste_esqueleto"].values():
            self.assertFalse(contraste["es_esfera"])
            self.assertFalse(contraste["h_todo_unos"])

    def test_dualidad(self):
        dualidad = self.bloque["dualidad_matroidal"]
        for n, caso in dualidad["dualidad"].items():
            self.assertTrue(caso["todos"])
            for desplazamiento in caso["desplazamientos"]:
                self.assertEqual(desplazamiento["r_dual"],
                                 int(n) - desplazamiento["r"] - 1)
        refutacion = dualidad["refutacion"]
        self.assertFalse(refutacion["coinciden"])
        self.assertFalse(refutacion["testigo_en_dual_alexander"])
        self.assertTrue(refutacion["testigo_en_Ind_M_dual"])
        self.assertTrue(dualidad["tutte"]["U_{2,3}"]["dual_invertido"])
        self.assertTrue(dualidad["tutte"]["U_{2,3} + U_{1,3}"][
            "multiplicativo"])
        self.assertTrue(dualidad["tutte"]["U_{2,3} + U_{2,3}"][
            "multiplicativo"])

    def test_rp2(self):
        rp2 = self.bloque["rp2_no_matroidal"]
        self.assertEqual(rp2["datos"]["vertices"], 6)
        self.assertEqual(rp2["datos"]["aristas"], 15)
        self.assertEqual(rp2["datos"]["triangulos"], 10)
        self.assertTrue(rp2["datos"]["campos"]["Q"]["cohen_macaulay"])
        self.assertTrue(rp2["datos"]["campos"]["F_3"]["cohen_macaulay"])
        self.assertFalse(rp2["datos"]["campos"]["F_2"]["cohen_macaulay"])
        self.assertEqual(
            rp2["datos"]["campos"]["F_2"]["betti_reducida"],
            [0, 0, 1, 1, 0, 0, 0])
        self.assertEqual(rp2["datos"]["campos"]["Q"]["betti_reducida"],
                         [0] * 7)
        self.assertEqual(rp2["clase_caracteristica"], 1)

    def test_doble_banana(self):
        datos = self.bloque["doble_banana"]["datos"]
        self.assertEqual(datos["vertices"], 8)
        self.assertEqual(datos["aristas"], 18)
        self.assertEqual(datos["maxwell"], 18)
        self.assertEqual(datos["grados"], [4] * 6 + [6, 6])
        self.assertTrue(datos["sparsity"]["tight"])
        self.assertEqual(datos["sparsity"]["fallos"], 0)
        self.assertEqual(datos["rango_rigidez"], 17)
        self.assertEqual(datos["s"], 1)
        self.assertEqual(datos["dof"], 7)
        self.assertEqual(datos["rango_trivial"], 6)
        self.assertTrue(datos["flex_en_nucleo"])
        self.assertTrue(datos["flex_no_nulo"])
        self.assertTrue(datos["flex_no_trivial"])

    def test_limites(self):
        self.assertEqual(self.bloque["limites"], {
            "casos_uniformes": 5, "desplazamientos": 25, "casos_tutte": 6,
            "rp2_vertices": 6, "rp2_aristas": 15, "rp2_triangulos": 10,
            "banana_vertices": 8, "banana_aristas": 18,
            "banana_rango": 17, "banana_s": 1, "leyes": 4})

    def test_verificador_detecta_mutaciones(self):
        self.assertTrue(all(c["se_cumple"]
                            for c in _estructura_pm(self.bloque)))
        mutado = json.loads(json.dumps(self.bloque))
        mutado["doble_banana"]["datos"]["rango_rigidez"] = 18
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_pm(mutado)))

    def test_indice(self):
        self.assertEqual(epg.estructura()["conteos"]["leyes"], 144)
        self.assertEqual(epg.estructura()["conteos"]["versiones"], 30)
        self.assertEqual(epg.BLOQUES["v0.29.0"], ("puente_matroidal",))

    def test_version(self):
        self.assertEqual(__version__, "0.30.0")


if __name__ == "__main__":
    unittest.main()
