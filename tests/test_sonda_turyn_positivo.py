"""Pruebas exactas de ``H_UNI_181``: construcción positiva de Leech."""

from __future__ import annotations

import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import sonda_turyn_positivo as s  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
)


class ConstruccionTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = s.resumen()

    def test_dimensiones(self):
        r = self.r
        self.assertEqual(r["dim_d"], 8)
        self.assertEqual(r["dim_e"], 4)
        self.assertEqual(r["dim_c"], 12)
        self.assertEqual(r["clases"], 4096)

    def test_q_cero(self):
        self.assertTrue(self.r["q_cero"])
        for c in s.codigo():
            p = s._preparar()
            self.assertEqual(p["qsum"](c), 0)

    def test_pesos(self):
        r = self.r
        self.assertEqual(r["pesos"], {16: 2925, 24: 1170})
        self.assertEqual(r["min_peso"], 16)
        self.assertEqual(r["clases_peso16"], 2925)
        self.assertEqual(r["clases_peso24"], 1170)

    def test_conteo_capa_minima(self):
        r = self.r
        self.assertEqual(r["vectores_norma4_pegamento"], 195840)
        self.assertEqual(r["raices_l3"], 720)
        self.assertEqual(r["vectores_norma4"], 196560)

    def test_covolumen_y_minimo(self):
        r = self.r
        self.assertEqual(r["covol"], 1)
        self.assertEqual(r["minimo"], 4)
        self.assertEqual(r["norma2"], 0)

    def test_certificado_gram(self):
        g = self.r["gram"]
        self.assertEqual(g["det_2gamma"], 2 ** 24)
        self.assertEqual(g["det_gamma"], 1)
        self.assertEqual(g["covol"], 1)
        self.assertEqual(g["min_diagonal"], 4)
        self.assertEqual(len(g["diagonal"]), 24)
        self.assertTrue(g["diagonal_par"])
        self.assertTrue(all(x % 2 == 0 for x in g["diagonal"]))

    def test_phi_no_es_isometria(self):
        self.assertEqual(self.r["phi_normas"], {4: 120, 8: 120})

    def test_generadores(self):
        g = s.generadores()
        self.assertEqual(len(g), 12)
        self.assertEqual(len(set(g)), 12)
        self.assertEqual(len(s.codigo()), 4096)
        self.assertIn(0, s.codigo())


class LimpiezaTest(unittest.TestCase):
    def test_sin_float_ni_rutas(self):
        r = s.resumen()
        self.assertFalse(contiene_float(r))
        self.assertFalse(contiene_ruta_absoluta(r))

    def test_determinista(self):
        self.assertEqual(s.resumen(), s.resumen())


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
