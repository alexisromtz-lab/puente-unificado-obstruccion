"""Pruebas del bloque ``v0.43.0``: trialidad de cosets y filtración.

Cubre ``H_UNI_175`` (``phi`` fija ``P+P``, ``3``-ciclo sobre los cosets no
triviales y ``8=8`` solo en capa 4) y ``H_UNI_176`` (intersecciones exactas
``P+2P``, ``2P+P``, ``2P+2P`` y acción de ``sigma`` fuera de ``L``), con
determinismo y falsadores.
"""

from __future__ import annotations

import copy
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))
sys.path.insert(0, RAIZ)

from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado import trialidad_cosets as tc  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
)
from puente_unificado.verificador import _estructura_tc  # noqa: E402


class TrialidadCosetsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = tc.construir_trialidad_cosets()

    # -- H_UNI_175 ---------------------------------------------------------
    def test_cosets(self):
        c = self.datos["cosets"]
        self.assertEqual(c["total"], 4)
        self.assertEqual(c["tamanos"], [48, 64, 64, 64])
        self.assertEqual(c["trivial"], 0)
        self.assertTrue(c["trivial_es_marco0"])
        self.assertTrue(c["phi_fija_trivial"])
        self.assertTrue(c["phi_3_ciclo"])
        self.assertEqual(len(c["phi_ciclo"]), 3)
        self.assertEqual(len(set(c["phi_ciclo"])), 3)

    def test_celdas_capa4(self):
        p4 = self.datos["phi_celdas_capa4"]
        self.assertEqual(p4["celdas"], [0, 5, 6, 7, 8])
        self.assertEqual(p4["alineada"], [0])
        self.assertEqual(p4["no_alineadas"], [5, 6, 7, 8])
        self.assertTrue(p4["todas_phi_mate"])
        self.assertTrue(p4["identidad_8_ok"])
        for celda in p4["por_celda"]:
            if celda["indice"] in (5, 6, 7, 8):
                self.assertEqual(len(celda["reparto"]), 3)
                for r in celda["reparto"]:
                    self.assertEqual(r["origen"], 8)
                    self.assertEqual(r["destino"], 8)
                    self.assertTrue(r["iguales"])

    def test_celdas_capa8(self):
        p8 = self.datos["phi_celdas_capa8"]
        self.assertEqual(p8["celdas"], [1, 2, 3, 4, 9])
        self.assertEqual(p8["raices_en_imagen"], 0)
        self.assertTrue(p8["todas_norma8"])
        for celda in p8["por_celda"]:
            self.assertEqual(celda["raices_en_imagen"], 0)
            self.assertEqual(celda["normas"], [8])

    def test_conjugacion(self):
        c = self.datos["conjugacion"]
        self.assertEqual(c["coinciden"], 24)
        self.assertEqual(c["discrepan"], 96)
        self.assertTrue(c["coinciden_son_2T"])
        self.assertTrue(c["coinciden_fijos_sigma"])
        self.assertEqual(c["discrepan_fijos_sigma"], 0)
        self.assertTrue(c["interseccion_es_imagen_2T"])

    # -- H_UNI_176 ---------------------------------------------------------
    def test_filtracion(self):
        f = self.datos["filtracion"]
        self.assertEqual(f["P_2P"]["raices"], 24)
        self.assertEqual(f["P_2P"]["celdas"], [0])
        self.assertTrue(f["P_2P"]["es_2T"])
        self.assertEqual(f["2P_P"]["raices"], 24)
        self.assertEqual(f["2P_P"]["celdas"], [9])
        self.assertTrue(f["2P_P"]["es_phi2T"])
        self.assertEqual(f["2P_2P"]["raices"], 0)
        self.assertEqual(f["2P_2P"]["celdas"], [])
        self.assertEqual(f["P_P"]["raices"], 48)
        self.assertEqual(f["P_P"]["celdas"], [0, 9])

    def test_sigma_cosets(self):
        s = self.datos["sigma_cosets"]
        self.assertEqual(s["trivial_tamano"], 48)
        self.assertEqual(s["trivial_imagenes_en_L"], 48)
        self.assertEqual(s["trivial_imagen"], 0)
        self.assertEqual(len(s["no_triviales"]), 3)
        for x in s["no_triviales"]:
            self.assertEqual(x["tamano"], 64)
            self.assertEqual(x["imagenes_en_L"], 0)
            self.assertFalse(x["imagen_es_coset_L"])
        self.assertTrue(s["imagenes_distintas"])
        self.assertTrue(s["imagenes_fuera_de_L"])
        self.assertTrue(s["induce_biyeccion"])
        self.assertFalse(s["actua_sobre_cociente_L"])

    def test_refutaciones(self):
        r = self.datos["refutaciones"]
        self.assertFalse(r["phi_identidad_en_capa8"])
        self.assertEqual(r["phi_capa8_raices_en_imagen"], 0)
        self.assertFalse(r["sigma_permuta_3_cosets"])
        self.assertFalse(r["sigma_involucion_sobre_F2_2"])
        self.assertEqual(r["sigma_no_triviales_imagenes_en_L"], 0)
        self.assertEqual(r["sigma_cosets"], 3)

    # -- leyes y bloque ----------------------------------------------------
    def test_leyes(self):
        leyes = self.datos["leyes"]
        self.assertEqual(set(leyes), {"H_UNI_175", "H_UNI_176"})
        for nombre, ley in leyes.items():
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)
        self.assertTrue(self.datos["todas"])

    def test_bloque_limpio(self):
        self.assertEqual(
            set(self.datos),
            {"cosets", "phi_celdas_capa4", "phi_celdas_capa8",
             "conjugacion", "filtracion", "sigma_cosets", "refutaciones",
             "leyes", "todas", "limites"})
        self.assertFalse(contiene_float(self.datos))
        self.assertFalse(contiene_ruta_absoluta(self.datos))
        self.assertEqual(self.datos["limites"], {
            "dimension": 8, "cota": 20, "celdas": 10,
            "marcos": 5, "leyes": 2})

    def test_determinista(self):
        self.assertEqual(self.datos, tc.construir_trialidad_cosets())

    # -- verificador -------------------------------------------------------
    def test_verificador_acepta(self):
        comprobaciones = _estructura_tc(self.datos)
        self.assertTrue(all(c["se_cumple"] for c in comprobaciones),
                        [c for c in comprobaciones if not c["se_cumple"]])

    def _mutar(self, ruta, valor):
        bloque = copy.deepcopy(self.datos)
        nodo = bloque
        for clave in ruta[:-1]:
            nodo = nodo[clave]
        nodo[ruta[-1]] = valor
        return bloque

    def test_falsador_ciclo(self):
        bloque = self._mutar(("cosets", "phi_3_ciclo"), False)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tc(bloque)))

    def test_falsador_capa4(self):
        bloque = self._mutar(("phi_celdas_capa4", "identidad_8_ok"), False)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tc(bloque)))

    def test_falsador_capa8(self):
        bloque = self._mutar(("phi_celdas_capa8", "raices_en_imagen"), 24)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tc(bloque)))

    def test_falsador_filtracion(self):
        bloque = self._mutar(("filtracion", "P_2P"),
                             {"raices": 48, "celdas": [0], "es_2T": True,
                              "es_phi2T": False})
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tc(bloque)))

    def test_falsador_sigma(self):
        bloque = self._mutar(("sigma_cosets", "actua_sobre_cociente_L"),
                             True)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tc(bloque)))

    def test_falsador_conjugacion(self):
        bloque = self._mutar(("conjugacion", "coinciden"), 120)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tc(bloque)))

    # -- indice y version --------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        for version in ("v0.41.0", "v0.42.0", "v0.43.0"):
            self.assertIn(version, base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 43)
        self.assertEqual(base["conteos"]["leyes"], 176)
        self.assertEqual(base["conteos"]["teoremas"], 172)
        self.assertEqual(epg.BLOQUES["v0.43.0"], ("trialidad_cosets",))
        self.assertEqual(epg.INVARIANTES["bloque_ultimo"],
                         "trialidad_cosets")

    def test_version_coherente(self):
        from puente_unificado import __version__
        import verificar_unificacion_autonomo as autonomo

        self.assertEqual(autonomo.VERSION, __version__)
        self.assertEqual(epg.VERSIONES[-1], "v" + __version__)
        self.assertEqual(epg.LEYES[-1], "H_UNI_176")


if __name__ == "__main__":
    unittest.main()
