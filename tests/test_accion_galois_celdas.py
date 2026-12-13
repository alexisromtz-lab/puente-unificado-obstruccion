"""Pruebas del bloque ``v0.42.0``: acción de Galois en celdas y clases mód 2.

Cubre ``H_UNI_173`` (``sigma`` fija ``2T``, manda ``2I \\\\ 2T`` fuera de ``L``,
``48`` raíces comunes y ``(I-phi)(2I) != sigma(phi 2I)``) y ``H_UNI_174``
(solo ``48`` raíces en ``P+P``, ``12`` clases de ``P/2P``, ``12`` órbitas
``(c,0)->(0,c)->(c,c)`` y ``120`` vectores de norma ``8``), con determinismo y
falsadores.
"""

from __future__ import annotations

import copy
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))
sys.path.insert(0, RAIZ)

from puente_unificado import accion_galois_celdas as agc  # noqa: E402
from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
)
from puente_unificado.verificador import _estructura_agc  # noqa: E402


class AccionGaloisCeldasTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = agc.datos_accion_galois_celdas()
        cls.bloque = agc.construir_accion_galois_celdas()

    # -- H_UNI_173 ---------------------------------------------------------
    def test_sigma_celdas(self):
        s = self.datos["datos173"]["sigma_celdas"]
        self.assertEqual(s["total"], 10)
        self.assertEqual(s["estables_setwise"], [0])
        self.assertEqual(s["fuera_de_L"], [1, 2, 3, 4, 5, 6, 7, 8])
        self.assertEqual(s["norma8_en_L"], [9])
        self.assertEqual(s["claves_en_PP"], [0, 9])
        self.assertEqual([m["sig_en_L"] for m in s["por_marco"]],
                         [48, 0, 0, 0, 0])

    def test_raices_comunes(self):
        r = self.datos["datos173"]["raices_comunes"]
        self.assertEqual(r["total"], 48)
        self.assertEqual(r["clases"], {"0,4,0": 24, "4,0,0": 24})
        self.assertEqual(r["sigma_2I_en_L"], 24)
        self.assertEqual(r["sigma_phi2I_en_L"], 24)
        self.assertEqual(r["interseccion_2I_sigma2I"], 24)
        self.assertEqual(r["raices_en_sigmaL"], 48)

    def test_conjugacion(self):
        c = self.datos["datos173"]["conjugacion"]
        self.assertEqual(c["I_menos_phi_2I"], 120)
        self.assertEqual(c["I_menos_phi_normas"], [8])
        self.assertEqual(c["I_menos_phi_en_L"], 120)
        self.assertEqual(c["I_menos_phi_clases"],
                         {"4,4,-4": 24, "6,2,-3": 96})
        self.assertEqual(c["sigma_phi_2I_clases"], c["I_menos_phi_clases"])
        self.assertEqual(c["sigma_phi_2I_en_L"], 24)
        self.assertEqual(c["interseccion"], 24)
        self.assertFalse(c["igualdad"])
        self.assertTrue(c["identidad_operador"])

    def test_refutaciones_173(self):
        f = self.datos["datos173"]["refutaciones"]
        self.assertFalse(f["E8_sigmaE8_2I_120"])
        self.assertEqual(f["raices_comunes"], 48)
        self.assertFalse(f["sigma_estabiliza_4_celdas_2I_2T"])
        self.assertFalse(f["sigma_empareja_2_mas_2"])
        self.assertFalse(f["I_menos_phi_2I_sigma_phi_2I"])
        self.assertEqual(f["testigos_discrepantes"], 96)

    # -- H_UNI_174 ---------------------------------------------------------
    def test_clases_pp(self):
        c = self.datos["datos174"]["clases_pp"]
        self.assertEqual(c["raices_en_PP"], 48)
        self.assertEqual(c["raices_fuera_PP"], 192)
        self.assertEqual(c["celdas_en_PP"], [0, 9])
        self.assertEqual(c["orden_P_2P"], 16)
        self.assertEqual(c["raices_P"], 24)
        self.assertEqual(c["clases_P_2P"], 12)
        self.assertFalse(c["cero_en_P_2P"])
        self.assertEqual(c["pares_antipodales"], 12)
        self.assertEqual(c["cosets"], [48, 64, 64, 64])

    def test_orbitas(self):
        o = self.datos["datos174"]["orbitas"]
        self.assertEqual(o["elementos"], 256)
        self.assertEqual(o["total"], 86)
        self.assertEqual(o["fijas"], 1)
        self.assertEqual(o["de_tres"], 85)
        self.assertEqual(o["clases_2T"], 12)
        self.assertEqual(o["orbitas_2T"], 12)
        self.assertEqual(o["tamanos_orbitas_2T"], [3])
        self.assertFalse(o["cero_en_orbitas_2T"])
        self.assertEqual(o["clases_phi2T"], 12)
        self.assertEqual(o["clases_frame0"], 24)
        self.assertEqual(o["orbitas_frame0"], 12)
        self.assertEqual(o["tamanos_orbitas_frame0"], [3])
        self.assertEqual(o["clases_phi2_2T"], 12)
        self.assertEqual(o["vectores_phi2_2T"], 24)
        self.assertEqual(o["normas_phi2_2T"], [8])
        self.assertTrue(o["tercer_vertice_ok"])

    def test_cosets_y_norma8(self):
        s = self.datos["datos174"]["cosets"]
        self.assertEqual(s["tamanos"], [48, 64, 64, 64])
        self.assertTrue(s["marco0_es_trivial"])
        self.assertEqual(s["reparto_celdas_no_triviales"], [8, 8, 8])
        self.assertTrue(s["todos_repartos_8_8_8"])
        self.assertEqual(s["celdas_no_triviales"], 8)
        n = self.datos["datos174"]["norma8"]
        self.assertEqual(n["phi2_2I"], 120)
        self.assertEqual(n["phi2_phi2I"], 120)
        self.assertEqual(n["phi2_phi2I_norma"], [20])
        self.assertEqual(n["norma8_total_phi2_E8"], 120)

    def test_refutaciones_174(self):
        f = self.datos["datos174"]["refutaciones"]
        self.assertFalse(f["240_raices_con_clase_mod_2PP"])
        self.assertEqual(f["raices_con_clase_mod_2PP"], 48)
        self.assertFalse(f["L_plus_menos_16_clases"])
        self.assertEqual(f["clases_mod_2_P_2P"], 256)
        self.assertFalse(f["phi2_240_vectores_norma8"])
        self.assertEqual(f["norma8"], 120)

    # -- leyes y bloque ----------------------------------------------------
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), {"H_UNI_173", "H_UNI_174"})
        for nombre, ley in leyes.items():
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)
        self.assertTrue(self.bloque["todas"])

    def test_bloque_limpio(self):
        self.assertEqual(
            set(self.bloque),
            {"sigma_celdas", "raices_comunes", "conjugacion", "clases_pp",
             "orbitas", "cosets", "norma8", "refutaciones", "leyes",
             "todas", "limites"})
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))
        self.assertEqual(self.bloque["limites"], {
            "dimension": 8, "cota": 20, "celdas": 10,
            "marcos": 5, "leyes": 2})

    def test_determinista(self):
        self.assertEqual(self.bloque, agc.construir_accion_galois_celdas())

    # -- verificador -------------------------------------------------------
    def test_verificador_acepta(self):
        comprobaciones = _estructura_agc(self.bloque)
        self.assertTrue(all(c["se_cumple"] for c in comprobaciones),
                        [c for c in comprobaciones if not c["se_cumple"]])

    def _mutar(self, ruta, valor):
        bloque = copy.deepcopy(self.bloque)
        nodo = bloque
        for clave in ruta[:-1]:
            nodo = nodo[clave]
        nodo[ruta[-1]] = valor
        return bloque

    def test_falsador_estables(self):
        bloque = self._mutar(("sigma_celdas", "estables_setwise"), [0, 1])
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_agc(bloque)))

    def test_falsador_interseccion(self):
        bloque = self._mutar(("conjugacion", "interseccion"), 120)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_agc(bloque)))

    def test_falsador_raices_pp(self):
        bloque = self._mutar(("clases_pp", "raices_en_PP"), 240)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_agc(bloque)))

    def test_falsador_norma8(self):
        bloque = self._mutar(("norma8", "norma8_total_phi2_E8"), 240)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_agc(bloque)))

    def test_falsador_cosets(self):
        bloque = self._mutar(("cosets", "reparto_celdas_no_triviales"),
                              [24, 0, 0])
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_agc(bloque)))

    # -- indice y version --------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        for version in ("v0.40.0", "v0.41.0", "v0.42.0"):
            self.assertIn(version, base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 42)
        self.assertEqual(base["conteos"]["leyes"], 174)
        self.assertEqual(base["conteos"]["teoremas"], 170)
        self.assertEqual(epg.BLOQUES["v0.42.0"],
                         ("accion_galois_celdas",))
        self.assertEqual(epg.INVARIANTES["bloque_ultimo"],
                         "accion_galois_celdas")

    def test_version_coherente(self):
        from puente_unificado import __version__
        import verificar_unificacion_autonomo as autonomo

        self.assertEqual(autonomo.VERSION, __version__)
        self.assertEqual(epg.VERSIONES[-1], "v" + __version__)
        self.assertEqual(epg.LEYES[-1], "H_UNI_174")


if __name__ == "__main__":
    unittest.main()
