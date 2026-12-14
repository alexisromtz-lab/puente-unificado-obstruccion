"""Pruebas exactas de ``H_UNI_179``-``H_UNI_181`` (``v0.45.0``).

Cubren la densidad por covolumen, la partición ``136/120`` de ``L/2L``, la
obstrucción del código de Golay ``G_24`` y la construcción positiva de Leech
``Gamma = L^3 + (1/2)C`` con ``C = D + E``.
"""

from __future__ import annotations

import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import densidad_reticulo as dr  # noqa: E402
from puente_unificado import golay as gl  # noqa: E402
from puente_unificado import leech as lc  # noqa: E402
from puente_unificado import particion_l2 as pl  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
)


class GolayTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = gl._datos()

    def test_parametros(self):
        d = self.d
        self.assertEqual(len(d["base24"]), 12)
        self.assertEqual(d["min_distancia"], 8)
        self.assertTrue(d["autodual"])
        self.assertEqual(d["distribucion"], {
            0: 1, 8: 759, 12: 2576, 16: 759, 24: 1})
        self.assertEqual(len(d["octads"]), 759)

    def test_agrupamiento_natural(self):
        n = gl.agrupamiento_natural()
        self.assertEqual(n["min_peso"], 8)
        self.assertFalse(n["admisible"])
        self.assertEqual(n["clases_peso8"], 9)
        self.assertEqual(n["clases_peso12"], 464)
        self.assertEqual(n["histograma"], {
            8: 9, 12: 464, 16: 1387, 20: 1648, 24: 587})
        self.assertEqual(len(n["testigos_peso8"]), 9)

    def test_trio(self):
        t = gl._trio()
        self.assertEqual(t["trios"], 3795)
        self.assertEqual(len(t["octads"]), 3)
        self.assertEqual(t["peso_unos"], 8)
        self.assertFalse(t["admisible"])
        self.assertTrue(all(b["peso_octad"] == 8 for b in t["bloques"]))

    def test_obstruccion(self):
        o = gl.obstruccion()
        self.assertTrue(o["se_cumple"])
        self.assertEqual(o["criterio"]["tuplas_inadmisibles"], 1869165)
        self.assertEqual(o["criterio"]["golay_inadmisibles"], 473)
        self.assertEqual(o["criterio"]["q0"], 136)
        self.assertEqual(o["criterio"]["q4"], 120)


class LeechTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.b = lc.construir_leech()

    def test_codigo(self):
        c = self.b["codigo"]
        self.assertEqual(c["dim_d"], 8)
        self.assertEqual(c["dim_e"], 4)
        self.assertEqual(c["dim_c"], 12)
        self.assertEqual(c["clases"], 4096)
        self.assertTrue(c["q_cero"])
        self.assertEqual(c["min_peso"], 16)
        self.assertEqual(c["pesos"], {16: 2925, 24: 1170})
        self.assertEqual(len(c["generadores"]), 12)
        self.assertEqual(len(set(c["generadores"])), 12)

    def test_gram(self):
        g = self.b["gram"]
        self.assertEqual(g["det_gamma"], 1)
        self.assertEqual(g["det_2gamma"], 2 ** 24)
        self.assertEqual(g["covol"], 1)
        self.assertEqual(g["min_diagonal"], 4)
        self.assertEqual(len(g["diagonal"]), 24)
        self.assertTrue(g["diagonal_par"])
        self.assertTrue(all(x % 2 == 0 for x in g["diagonal"]))

    def test_capa_minima(self):
        cap = self.b["capa_minima"]
        self.assertEqual(cap["pegamento"], 195840)
        self.assertEqual(cap["raices_l3"], 720)
        self.assertEqual(cap["total"], 196560)
        self.assertEqual(cap["desglose_estandar"], {
            "forma_4_4": 1104,
            "forma_octad": 97152,
            "forma_3_1": 98304,
            "total": 196560,
            "coincide": True,
        })

    def test_densidad(self):
        d = self.b["densidad"]
        self.assertEqual(d["rc"], 0)
        self.assertEqual(d["delta2"], 1)
        self.assertTrue(d["cumple"])
        self.assertEqual(d["tipo"], "exacta")

    def test_golay(self):
        g = self.b["golay"]
        self.assertTrue(g["se_cumple"])
        self.assertEqual(g["agrupamiento_natural"]["clases_peso8"], 9)
        self.assertEqual(g["agrupamiento_natural"]["clases_peso12"], 464)
        self.assertEqual(g["trio"]["trios"], 3795)
        self.assertEqual(g["trio"]["peso_unos"], 8)

    def test_ley(self):
        ley = self.b["leyes"]["H_UNI_181"]
        self.assertEqual(ley["nombre"], "H_UNI_181")
        self.assertTrue(ley["se_cumple"])
        self.assertTrue(self.b["todas"])
        self.assertTrue(self.b["sin_float"])
        self.assertTrue(self.b["sin_rutas_absolutas"])


class ParticionDensidadTest(unittest.TestCase):
    def test_particion_l2(self):
        b = pl.construir_particion_l2()
        ley = b["leyes"]["H_UNI_180"]
        self.assertEqual(ley["nombre"], "H_UNI_180")
        self.assertTrue(ley["se_cumple"])
        self.assertTrue(b["todas"])
        r = b["resumen"]
        self.assertEqual(r["cosets"], 256)
        self.assertEqual(r["q0"], 136)
        self.assertEqual(r["q4"], 120)
        d = b["distribucion"]
        self.assertEqual(d[4] + d[8] + d[12], 1869165)
        self.assertEqual(sum(d.values()), 2 ** 24)

    def test_densidad_reticulo(self):
        b = dr.construir_densidad_reticulo()
        ley = b["leyes"]["H_UNI_179"]
        self.assertEqual(ley["nombre"], "H_UNI_179")
        self.assertTrue(ley["se_cumple"])
        self.assertTrue(b["todas"])
        self.assertEqual(len(b["tabla"]), 10)
        imposible = [f for f in b["tabla"]
                     if f["nombre"] == "imposible_24_8_2_11"][0]
        self.assertEqual(imposible["rc"], 2)
        self.assertEqual(imposible["delta2"], 4)
        leech = [f for f in b["tabla"] if f["nombre"] == "Leech"][0]
        self.assertEqual(leech["rc"], 0)
        self.assertEqual(leech["delta2"], 1)


class LimpiezaTest(unittest.TestCase):
    def test_sin_float_ni_rutas(self):
        for bloque in (gl.construir_golay(), pl.construir_particion_l2(),
                       dr.construir_densidad_reticulo(),
                       lc.construir_leech()):
            self.assertFalse(contiene_float(bloque))
            self.assertFalse(contiene_ruta_absoluta(bloque))


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
