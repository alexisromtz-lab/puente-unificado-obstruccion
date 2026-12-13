"""Pruebas del bloque ``v0.40.0``: conexión coordenada de Galois.

Cubre ``H_UNI_169`` (línea de Galois ``lambda in {0,1/2,-2}`` y torre graduada
por ``4``) y ``H_UNI_170`` (identidad ``z-sigma z=(-b,2b)``, tabla
``(|a|^2,|b|^2,<a,b>)`` y acción ``phi(a,b)=(b,a+b)``), con determinismo y
falsadores.
"""

from __future__ import annotations

import copy
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import conexion_coordenada as cc  # noqa: E402
from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado.exacto import contiene_float, contiene_ruta_absoluta  # noqa: E402
from puente_unificado.verificador import _estructura_cc  # noqa: E402


class ConexionCoordenadaTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = cc.datos_conexion_coordenada()
        cls.bloque = cc.construir_conexion_coordenada()

    # -- H_UNI_169 ---------------------------------------------------------
    def test_linea_lambda(self):
        l = self.datos["linea_lambda"]
        self.assertEqual(l["soluciones"], [[-2, 1], [0, 1], [1, 2]])
        self.assertEqual(l["soluciones_enteras"], [-2, 0])
        self.assertEqual(l["factor_0"], 1)
        self.assertEqual(l["factor_menos_2"], 5)
        self.assertEqual(l["norma_menos_sqrt5"], -5)
        self.assertEqual(l["unica_entera_no_trivial"], -2)

    def test_torre(self):
        t = self.datos["torre"]
        self.assertEqual(t["paso"], {"suma_sobre_L": 4, "L_sobre_inter": 4,
                                     "inter_sobre_plus_minus": 16})
        self.assertEqual(t["acumulado"], {"plus_minus": 1, "inter": 16,
                                         "L": 64, "suma": 256})
        self.assertEqual(t["log4_paso"], [1, 1, 2])
        self.assertEqual(t["log4_acumulado"], [0, 2, 3, 4])

    # -- H_UNI_170 ---------------------------------------------------------
    def test_identidad(self):
        c = self.datos["coordenada"]
        self.assertTrue(c["sigma_ab"])
        self.assertTrue(c["Q_z_menos_sigma_5b2"])
        self.assertTrue(c["defecto_formula"])
        self.assertEqual(c["b2_valores"], [0, 2, 4])

    def test_clases(self):
        c = self.datos["coordenada"]["clases"]
        self.assertEqual(c["2T"], {"raices": 24, "a2": 4, "b2": 0, "ab": 0,
                                   "par": [16, 0], "defecto": 0})
        self.assertEqual(c["2I_2T"], {"raices": 96, "a2": 2, "b2": 2,
                                      "ab": -1, "par": [6, 10],
                                      "defecto": 0})
        self.assertEqual(c["phi2I_entra"], {"raices": 24, "a2": 0, "b2": 4,
                                            "ab": 0, "par": [4, 20],
                                            "defecto": -4})
        self.assertEqual(c["phi2I_sale"], {"raices": 96, "a2": 2, "b2": 2,
                                           "ab": 1, "par": [14, 10],
                                           "defecto": -4})

    def test_accion_phi(self):
        c = self.datos["coordenada"]
        self.assertTrue(c["phi_2I_es_phi2I"])
        self.assertTrue(c["phi_2T_es_phi2I_entra"])
        self.assertTrue(c["phi_2I_2T_es_phi2I_sale"])
        self.assertEqual(c["phi2_normas"], [8])

    # -- leyes y bloque ----------------------------------------------------
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), {"H_UNI_169", "H_UNI_170"})
        for nombre, ley in leyes.items():
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)
        self.assertTrue(self.bloque["todas"])

    def test_bloque_limpio(self):
        self.assertEqual(set(self.bloque),
                         {"linea_lambda", "torre", "coordenada", "leyes",
                          "todas", "limites"})
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))
        self.assertEqual(self.bloque["limites"], {
            "dimension": 8, "cota": 20, "leyes": 2})

    def test_determinista(self):
        self.assertEqual(self.bloque, cc.construir_conexion_coordenada())

    # -- verificador -------------------------------------------------------
    def test_verificador_acepta(self):
        comprobaciones = _estructura_cc(self.bloque)
        self.assertTrue(all(c["se_cumple"] for c in comprobaciones),
                        [c for c in comprobaciones if not c["se_cumple"]])

    def _mutar(self, ruta, valor):
        bloque = copy.deepcopy(self.bloque)
        nodo = bloque
        for clave in ruta[:-1]:
            nodo = nodo[clave]
        nodo[ruta[-1]] = valor
        return bloque

    def test_falsador_lambda(self):
        bloque = self._mutar(("linea_lambda", "factor_menos_2"), 4)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_cc(bloque)))

    def test_falsador_clase(self):
        bloque = self._mutar(
            ("coordenada", "clases"),
            {"2T": {"raices": 24, "a2": 4, "b2": 0, "ab": 0,
                    "par": [16, 0], "defecto": 0},
             "2I_2T": {"raices": 96, "a2": 2, "b2": 2, "ab": -1,
                       "par": [6, 10], "defecto": 0},
             "phi2I_entra": {"raices": 24, "a2": 0, "b2": 4, "ab": 0,
                             "par": [4, 20], "defecto": 0},
             "phi2I_sale": {"raices": 96, "a2": 2, "b2": 2, "ab": 1,
                            "par": [14, 10], "defecto": -4}})
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_cc(bloque)))

    # -- indice aditivo ----------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        for version in ("v0.38.0", "v0.39.0", "v0.40.0"):
            self.assertIn(version, base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 42)
        self.assertEqual(base["conteos"]["leyes"], 174)
        self.assertEqual(base["conteos"]["teoremas"], 170)
        self.assertEqual(epg.BLOQUES["v0.40.0"], ("conexion_coordenada",))
        self.assertEqual(epg.INVARIANTES["bloque_ultimo"],
                         "accion_galois_celdas")


if __name__ == "__main__":
    unittest.main()
