"""Pruebas del bloque ``v0.38.0``: descenso de Galois de E8.

Cubre ``H_UNI_165`` (formas ``Q``/``5Q`` sobre ``V_+``/``V_-``, ``L_+`` y
``L_-``) y ``H_UNI_166`` (torre con índices potencia de 2; el 5 sólo escala),
con determinismo y falsadores.
"""

from __future__ import annotations

import copy
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import descenso_galois as dg  # noqa: E402
from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado.exacto import contiene_float, contiene_ruta_absoluta  # noqa: E402
from puente_unificado.verificador import _estructura_dg  # noqa: E402


class DescensoGaloisTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = dg.datos_descenso_galois()
        cls.bloque = dg.construir_descenso_galois()

    # -- H_UNI_165 ---------------------------------------------------------
    def test_formas(self):
        inv = self.datos["involucion"]
        self.assertEqual(inv["dim_plus"], 4)
        self.assertEqual(inv["dim_minus"], 4)
        self.assertEqual(inv["forma_plus_escalar"], 1)
        self.assertEqual(inv["forma_minus_escalar"], 5)

    def test_l_plus(self):
        inv = self.datos["involucion"]
        self.assertEqual(inv["l_plus_rango"], 4)
        self.assertEqual(inv["l_plus_det"], 64)
        self.assertEqual(inv["l_plus_raices"], 24)
        self.assertTrue(inv["l_plus_es_sqrt2d4"])

    def test_l_minus(self):
        inv = self.datos["involucion"]
        self.assertEqual(inv["l_minus_rango"], 4)
        self.assertEqual(inv["l_minus_det"], 40000)
        self.assertEqual(inv["l_minus_min"], 20)
        self.assertEqual(inv["l_minus_raices"], 0)
        self.assertTrue(inv["minus_divisible_5"])
        self.assertTrue(inv["p_es_sqrt2d4"])
        self.assertEqual(inv["det_ratio"], 625)
        self.assertTrue(inv["det_ratio_es_5_4"])
        self.assertEqual(inv["min_ratio"], 5)

    # -- H_UNI_166 ---------------------------------------------------------
    def test_torre_indices(self):
        dc = self.datos["dos_cinco"]
        self.assertEqual(dc["covol_L"], 16)
        self.assertEqual(dc["covol_inter"], 64)
        self.assertEqual(dc["covol_suma"], 4)
        self.assertEqual(dc["covol_plus_minus"], 1024)
        self.assertEqual(dc["indices"], {
            "L_sobre_inter": 4, "suma_sobre_L": 4, "suma_sobre_inter": 16,
            "inter_sobre_plus_minus": 16, "L_sobre_plus_minus": 64,
            "suma_sobre_plus_minus": 256})
        self.assertTrue(dc["todos_potencia_2"])
        self.assertTrue(dc["ninguno_multiplo_5"])

    def test_aritmetica_cinco(self):
        dc = self.datos["dos_cinco"]
        self.assertEqual(dc["det_ratio"], 625)
        self.assertTrue(dc["det_ratio_5_4"])
        self.assertEqual(dc["min_ratio"], 5)
        self.assertEqual(dc["disc_Q_sqrt5"], 5)
        self.assertTrue(dc["dos_inerte"])

    # -- leyes y bloque ----------------------------------------------------
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), {"H_UNI_165", "H_UNI_166"})
        for nombre, ley in leyes.items():
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)
        self.assertTrue(self.bloque["todas"])

    def test_bloque_limpio(self):
        self.assertEqual(set(self.bloque),
                         {"involucion", "dos_cinco", "leyes", "todas",
                          "limites"})
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))
        self.assertEqual(self.bloque["limites"], {
            "dimension": 8, "cota": 20, "dim_plus": 4, "dim_minus": 4,
            "leyes": 2})

    def test_determinista(self):
        self.assertEqual(self.bloque, dg.construir_descenso_galois())

    # -- verificador -------------------------------------------------------
    def test_verificador_acepta(self):
        comprobaciones = _estructura_dg(self.bloque)
        self.assertTrue(all(c["se_cumple"] for c in comprobaciones),
                        [c for c in comprobaciones if not c["se_cumple"]])

    def _mutar(self, ruta, valor):
        bloque = copy.deepcopy(self.bloque)
        nodo = bloque
        for clave in ruta[:-1]:
            nodo = nodo[clave]
        nodo[ruta[-1]] = valor
        return bloque

    def test_falsador_involucion(self):
        bloque = self._mutar(("involucion", "l_minus_det"), 1000)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_dg(bloque)))

    def test_falsador_indices(self):
        bloque = self._mutar(("dos_cinco", "covol_plus_minus"), 512)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_dg(bloque)))

    # -- indice aditivo ----------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        for version in ("v0.36.0", "v0.37.0", "v0.38.0", "v0.39.0", "v0.40.0"):
            self.assertIn(version, base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 42)
        self.assertEqual(base["conteos"]["leyes"], 174)
        self.assertEqual(base["conteos"]["teoremas"], 170)
        self.assertEqual(epg.BLOQUES["v0.38.0"], ("descenso_galois",))
        self.assertEqual(epg.BLOQUES["v0.39.0"], ("conexion_galois",))
        self.assertEqual(epg.BLOQUES["v0.40.0"], ("conexion_coordenada",))
        self.assertEqual(epg.INVARIANTES["bloque_ultimo"],
                         "accion_galois_celdas")


if __name__ == "__main__":
    unittest.main()
