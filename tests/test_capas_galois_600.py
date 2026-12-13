"""Pruebas del bloque ``v0.37.0``: capas de Galois y 600-celdas.

Cubre ``H_UNI_161`` (E8 = 2I ⊔ phi*2I), ``H_UNI_162`` (sigma fija 2T pero no
preserva 2I), ``H_UNI_163`` (autodualidad 2 a 1 e incidencia cruzada) y
``H_UNI_164`` (refutación exacta de las identidades theta), con determinismo
y falsadores.
"""

from __future__ import annotations

import copy
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import capas_galois_600 as c600  # noqa: E402
from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado.exacto import contiene_float, contiene_ruta_absoluta  # noqa: E402
from puente_unificado.verificador import _estructura_c600  # noqa: E402


class CapasGalois600Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = c600.datos_capas_galois_600()
        cls.bloque = c600.construir_capas_galois_600()

    # -- H_UNI_161 ---------------------------------------------------------
    def test_capas_son_600_celdas(self):
        cap = self.datos["capas_600"]
        self.assertEqual(cap["capa4"], 120)
        self.assertEqual(cap["capa8"], 120)
        self.assertTrue(cap["capa4_es_2I"])
        self.assertTrue(cap["capa8_es_phi2I"])
        self.assertEqual(cap["bloques_2I"], 5)
        self.assertEqual(cap["bloques_phi2I"], 5)
        self.assertTrue(cap["todos_bloques_homogeneos"])

    def test_alineadas(self):
        cap = self.datos["capas_600"]
        self.assertEqual(cap["o_fix"], 24)
        self.assertEqual(cap["o_mix"], 24)
        self.assertTrue(cap["o_fix_es_2T"])
        self.assertTrue(cap["o_mix_es_phi2T"])

    # -- H_UNI_162 ---------------------------------------------------------
    def test_sigma_no_preserva_2I(self):
        gal = self.datos["galois_2I"]
        self.assertTrue(gal["sigma_fija_2T"])
        self.assertTrue(gal["sigma_2T_estable"])
        self.assertEqual(gal["imagenes_2I_en_2I"], 24)
        self.assertEqual(gal["imagenes_2I_en_phi2I"], 0)
        self.assertFalse(gal["sigma_preserva_2I"])
        self.assertFalse(gal["sigma_preserva_phi2I"])
        self.assertFalse(gal["automorfismo_A5"])

    # -- H_UNI_163 ---------------------------------------------------------
    def test_octaedros_ecuatoriales(self):
        octs = self.datos["octaedros"]
        self.assertEqual(octs["por_bloque"], [12])
        self.assertEqual(octs["vertices"], [6])
        self.assertEqual(octs["total"], 120)
        self.assertTrue(octs["es_2_a_1"])
        self.assertEqual(octs["bloques"], 10)

    def test_incidencia_cruzada(self):
        octs = self.datos["octaedros"]
        self.assertEqual(octs["cruce_fix"]["total"], [24])
        self.assertEqual(octs["cruce_fix"]["reparto"], [[6, 6, 6, 6]])
        self.assertEqual(octs["cruce_fix"]["ortogonal_alineado"], [24])
        self.assertEqual(octs["cruce_mix"]["total"], [24])
        self.assertEqual(octs["cruce_mix"]["reparto"], [[6, 6, 6, 6]])
        self.assertTrue(octs["cruce_simetrico"])

    # -- H_UNI_164 ---------------------------------------------------------
    def test_identidades_refutadas(self):
        th = self.datos["theta"]
        self.assertFalse(th["identidad_1"])
        self.assertFalse(th["identidad_2"])
        self.assertEqual(th["testigo_1_nivel"], 2)
        self.assertEqual(th["testigo_1_valor"], 240)
        self.assertEqual(th["testigo_2_nivel"], 4)
        self.assertEqual(th["testigo_2_valor"], 240)
        self.assertEqual(th["residuo_identidad_1"][2], 240)
        self.assertEqual(th["residuo_identidad_2"][4], 240)

    def test_series_theta_base(self):
        th = self.datos["theta"]
        self.assertEqual(th["theta_L_mas_sigma"][:5], [1, 0, 48, 0, 624])
        self.assertEqual(th["theta_L_menos_sigma"][:5], [1, 0, 0, 0, 48])
        self.assertEqual(th["theta_L"][:5], [1, 0, 0, 0, 240])

    # -- leyes y bloque ----------------------------------------------------
    def test_leyes_se_cumplen(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes),
                         {"H_UNI_161", "H_UNI_162", "H_UNI_163",
                          "H_UNI_164"})
        for nombre, ley in leyes.items():
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)
        self.assertTrue(self.bloque["todas"])

    def test_bloque_limpio(self):
        self.assertEqual(
            set(self.bloque),
            {"capas_600", "galois_2I", "octaedros", "theta", "leyes",
             "todas", "limites"})
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))
        self.assertEqual(self.bloque["limites"], {
            "dimension": 8, "cota": 20, "capa4": 120, "capa8": 120,
            "bloques": 10, "leyes": 4})

    def test_determinista(self):
        self.assertEqual(self.bloque,
                         c600.construir_capas_galois_600())

    # -- verificador -------------------------------------------------------
    def test_verificador_acepta(self):
        comprobaciones = _estructura_c600(self.bloque)
        self.assertTrue(all(c["se_cumple"] for c in comprobaciones),
                        [c for c in comprobaciones if not c["se_cumple"]])

    def _mutar(self, ruta, valor):
        bloque = copy.deepcopy(self.bloque)
        nodo = bloque
        for clave in ruta[:-1]:
            nodo = nodo[clave]
        nodo[ruta[-1]] = valor
        return bloque

    def test_falsador_capas(self):
        bloque = self._mutar(("capas_600", "capa4_es_2I"), False)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_c600(bloque)))

    def test_falsador_octaedros(self):
        bloque = self._mutar(("octaedros", "total"), 240)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_c600(bloque)))

    def test_falsador_theta(self):
        bloque = self._mutar(("theta", "identidad_1"), True)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_c600(bloque)))

    # -- indice aditivo ----------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        for version in ("v0.35.0", "v0.36.0", "v0.37.0", "v0.38.0",
                        "v0.39.0", "v0.40.0"):
            self.assertIn(version, base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 42)
        self.assertEqual(base["conteos"]["leyes"], 174)
        self.assertEqual(base["conteos"]["teoremas"], 170)
        self.assertEqual(epg.BLOQUES["v0.37.0"], ("capas_galois_600",))
        self.assertEqual(epg.BLOQUES["v0.38.0"], ("descenso_galois",))
        self.assertEqual(epg.BLOQUES["v0.39.0"], ("conexion_galois",))
        self.assertEqual(epg.BLOQUES["v0.40.0"], ("conexion_coordenada",))
        self.assertEqual(epg.INVARIANTES["bloque_ultimo"],
                         "accion_galois_celdas")


if __name__ == "__main__":
    unittest.main()
