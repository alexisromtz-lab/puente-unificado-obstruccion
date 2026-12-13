"""Pruebas del bloque ``v0.39.0``: conexión de Galois de E8.

Cubre ``H_UNI_167`` (identidad de Kronecker, ``2(L+sigmaL) < L_+ + L_-``) y
``H_UNI_168`` (reparto exacto de las 240 raíces y refutaciones de la
identidad ``=16`` y de ``phi^2 >= 20``), con determinismo y falsadores.
"""

from __future__ import annotations

import copy
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import conexion_galois as cg  # noqa: E402
from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado.exacto import contiene_float, contiene_ruta_absoluta  # noqa: E402
from puente_unificado.verificador import _estructura_cg  # noqa: E402


class ConexionGaloisTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = cg.datos_conexion_galois()
        cls.bloque = cg.construir_conexion_galois()

    # -- H_UNI_167 ---------------------------------------------------------
    def test_kronecker(self):
        k = self.datos["kronecker"]
        self.assertTrue(k["a_plus_igual_a_minus"])
        self.assertEqual(k["det_G0"], 64)
        self.assertEqual(k["det_K"], 4)
        self.assertTrue(k["G8_es_K_tensor_G0"])
        self.assertEqual(k["det_G8"], 1048576)
        self.assertEqual(k["log2_det_G8"], 20)
        self.assertEqual(k["covol_plus_minus"], 1024)
        self.assertEqual(k["indice_L_sum"], 64)

    def test_sandwich(self):
        s = self.datos["sandwich"]
        self.assertTrue(s["2inter_en_plusminus"])
        self.assertTrue(s["plusminus_en_inter"])
        self.assertEqual(s["indice_inter_plusminus"], 16)
        self.assertEqual(s["indice_inter_2inter"], 256)
        self.assertEqual(s["dim_imagen_F2"], 4)
        self.assertEqual(s["K"], [[1, 1], [1, 5]])

    # -- H_UNI_168 ---------------------------------------------------------
    def test_reparto(self):
        r = self.datos["reparto"]
        self.assertEqual(r["raices"], 240)
        self.assertEqual(r["pares"], {"16,0": 24, "6,10": 96,
                                      "14,10": 96, "4,20": 24})
        self.assertEqual(r["suma_16"], 120)
        self.assertEqual(r["suma_24"], 120)
        self.assertEqual(r["raices_en_int"], 48)
        self.assertEqual(r["pares_en_int"], {"16,0": 24, "4,20": 24})
        self.assertTrue(r["paralelogramo"])

    def test_sigma_y_phi2(self):
        r = self.datos["reparto"]
        self.assertEqual(r["sigma_2i_en_2i"], 24)
        self.assertEqual(r["sigma_2i_fuera_norma4"], 96)
        self.assertEqual(r["sigma_2i_norma8"], 0)
        self.assertTrue(r["sigma_2t_fijo"])
        self.assertEqual(r["phi2_normas"], [8])
        self.assertEqual(r["phi2_min"], 8)

    def test_refutaciones(self):
        f = self.datos["refutaciones"]
        self.assertFalse(f["identidad_16_para_toda_raiz"])
        self.assertEqual(f["testigos_suma_24"], 120)
        self.assertFalse(f["phi2_norma_ge_20"])
        self.assertEqual(f["phi2_min"], 8)
        self.assertFalse(f["pi_en_Lpm_para_toda_raiz"])
        self.assertEqual(f["raices_con_sigma_en_L"], 48)

    # -- leyes y bloque ----------------------------------------------------
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), {"H_UNI_167", "H_UNI_168"})
        for nombre, ley in leyes.items():
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)
        self.assertTrue(self.bloque["todas"])

    def test_bloque_limpio(self):
        self.assertEqual(set(self.bloque),
                         {"kronecker", "sandwich", "reparto", "refutaciones",
                          "leyes", "todas", "limites"})
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))
        self.assertEqual(self.bloque["limites"], {
            "dimension": 8, "cota": 20, "leyes": 2})

    def test_determinista(self):
        self.assertEqual(self.bloque, cg.construir_conexion_galois())

    # -- verificador -------------------------------------------------------
    def test_verificador_acepta(self):
        comprobaciones = _estructura_cg(self.bloque)
        self.assertTrue(all(c["se_cumple"] for c in comprobaciones),
                        [c for c in comprobaciones if not c["se_cumple"]])

    def _mutar(self, ruta, valor):
        bloque = copy.deepcopy(self.bloque)
        nodo = bloque
        for clave in ruta[:-1]:
            nodo = nodo[clave]
        nodo[ruta[-1]] = valor
        return bloque

    def test_falsador_kronecker(self):
        bloque = self._mutar(("kronecker", "det_G8"), 1048575)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_cg(bloque)))

    def test_falsador_reparto(self):
        bloque = self._mutar(("reparto", "suma_24"), 0)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_cg(bloque)))

    # -- indice aditivo ----------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        for version in ("v0.37.0", "v0.38.0", "v0.39.0", "v0.40.0"):
            self.assertIn(version, base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 42)
        self.assertEqual(base["conteos"]["leyes"], 174)
        self.assertEqual(base["conteos"]["teoremas"], 170)
        self.assertEqual(epg.BLOQUES["v0.39.0"], ("conexion_galois",))
        self.assertEqual(epg.BLOQUES["v0.40.0"], ("conexion_coordenada",))
        self.assertEqual(epg.INVARIANTES["bloque_ultimo"],
                         "accion_galois_celdas")


if __name__ == "__main__":
    unittest.main()
