"""Pruebas del bloque ``v0.41.0``: marcos ``D4 + D4`` y puente algebraico.

Cubre ``H_UNI_171`` (cinco marcos ortogonales, celdas puras, ``phi`` de capa 4
a su mate y ``phi^2(2I)`` de norma 8) y ``H_UNI_172`` (``L&sL = P+P``,
``phi(L_++L_-) = 2P+P``, conjugación de Galois y ``phi^3 = I (mod 2)``), con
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
from puente_unificado import marcos_d4 as md  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
)
from puente_unificado.verificador import _estructura_md  # noqa: E402


class MarcosD4Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = md.datos_marcos_d4()
        cls.bloque = md.construir_marcos_d4()

    # -- H_UNI_171: celdas y marcos ---------------------------------------
    def test_celdas(self):
        c = self.datos["datos171"]["celdas"]
        self.assertEqual(c["total"], 10)
        self.assertEqual(c["por_capa"], {"4": 5, "8": 5})
        self.assertTrue(c["pares_unicos"])
        self.assertTrue(c["cubren_240"])
        self.assertTrue(c["puros"])
        self.assertEqual(c["clases_por_capa"], {
            "4": {"2,2,-1": 4, "4,0,0": 1},
            "8": {"0,4,0": 1, "2,2,1": 4},
        })

    def test_marcos(self):
        m = self.datos["datos171"]["marcos"]
        self.assertEqual(m["total"], 5)
        self.assertEqual(m["raices"], 48)
        self.assertEqual(m["censo"], {"-4": 24, "-2": 192, "0": 720,
                                      "2": 192})
        self.assertTrue(m["censo_identico"])
        self.assertTrue(m["marco_0_es_interseccion"])
        self.assertEqual(m["marco_0_clase"], {"4,0,0": 1, "0,4,0": 1})

    # -- H_UNI_171: phi y refutaciones ------------------------------------
    def test_phi(self):
        p = self.datos["datos171"]["phi"]
        self.assertEqual(p["phi_2I_raices"], 120)
        self.assertEqual(p["phi_2I_normas"], [4])
        self.assertEqual(p["phi2_2I_vectores"], 120)
        self.assertEqual(p["phi2_2I_normas"], [8])
        self.assertEqual(p["interseccion_phi_phi2"], 0)
        self.assertTrue(p["union_240"])
        self.assertEqual(p["capa4_a_capa8"], 5)
        self.assertEqual(p["capa4_a_mate"], 5)
        self.assertEqual(p["capa8_a_norma8"], 5)

    def test_refutaciones(self):
        f = self.datos["datos171"]["refutaciones"]
        # Falsador: phi^2(2I) tiene 120 vectores, no 240.
        self.assertFalse(f["phi2_2I_cubre_240_norma8"])
        self.assertEqual(f["phi2_2I_vectores"], 120)
        self.assertEqual(f["union_phi_phi2"], 240)
        self.assertFalse(f["phi_permuta_las_10_celdas"])
        self.assertEqual(f["phi_capa4_a_capa8"], 5)

    # -- H_UNI_172: redes --------------------------------------------------
    def test_redes(self):
        r = self.datos["datos172"]["redes"]
        self.assertEqual(r["P_det"], 8)
        self.assertEqual(r["P_gram_det"], 64)
        self.assertEqual(r["P_plus_P_covol"], 64)
        self.assertTrue(r["P_plus_P_en_L_y_sigmaL"])
        self.assertTrue(r["P_plus_P_reduccion_mod2_es_inter"])
        self.assertEqual(r["covol_inter"], 64)
        self.assertTrue(r["P_plus_P_es_interseccion"])
        self.assertEqual(r["L_plus_menos_covol"], 1024)
        self.assertTrue(r["L_plus_menos_es_P_2P"])
        self.assertTrue(r["phi_Lplus_menos_es_2P_P"])
        self.assertEqual(r["phi_Lplus_menos_covol"], 1024)
        self.assertTrue(r["interseccion_es_2P_2P"])
        self.assertTrue(r["suma_es_P_plus_P"])
        self.assertEqual(r["indice_suma_interseccion"], 16)
        self.assertEqual(r["dos_P_dos_P_covol"], 16384)

    # -- H_UNI_172: operadores --------------------------------------------
    def test_operadores(self):
        o = self.datos["datos172"]["operadores"]
        self.assertEqual(o["M_phi"], [[0, 1], [1, 1]])
        self.assertEqual(o["M_sigma"], [[1, 1], [0, -1]])
        self.assertTrue(o["matrices_en_P_plus_P"])
        self.assertTrue(o["M_sigma_involucion"])
        self.assertTrue(o["sigma_conjuga_phi_en_1_menos_phi"])
        self.assertTrue(o["M_phi2_mas_M_phi_mas_I_mod2_cero"])
        self.assertEqual(o["orden_mod2"], 3)
        self.assertEqual(o["orbitas_F2_8"], {"elementos": 256,
                                             "orbitas": 86,
                                             "fijas": 1, "de_tres": 85})

    # -- leyes y bloque ----------------------------------------------------
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), {"H_UNI_171", "H_UNI_172"})
        for nombre, ley in leyes.items():
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)
        self.assertTrue(self.bloque["todas"])

    def test_bloque_limpio(self):
        self.assertEqual(
            set(self.bloque),
            {"celdas", "marcos", "phi", "refutaciones", "redes",
             "operadores", "leyes", "todas", "limites"})
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))
        self.assertEqual(self.bloque["limites"], {
            "dimension": 8, "cota": 20, "rango_d4": 4, "celdas": 10,
            "marcos": 5, "leyes": 2})

    def test_determinista(self):
        self.assertEqual(self.bloque, md.construir_marcos_d4())

    # -- verificador -------------------------------------------------------
    def test_verificador_acepta(self):
        comprobaciones = _estructura_md(self.bloque)
        self.assertTrue(all(c["se_cumple"] for c in comprobaciones),
                        [c for c in comprobaciones if not c["se_cumple"]])

    def _mutar(self, ruta, valor):
        bloque = copy.deepcopy(self.bloque)
        nodo = bloque
        for clave in ruta[:-1]:
            nodo = nodo[clave]
        nodo[ruta[-1]] = valor
        return bloque

    def test_falsador_pares(self):
        bloque = self._mutar(("celdas", "pares_unicos"), False)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_md(bloque)))

    def test_falsador_phi2(self):
        bloque = self._mutar(("phi", "phi2_2I_vectores"), 240)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_md(bloque)))

    def test_falsador_indice(self):
        bloque = self._mutar(("redes", "indice_suma_interseccion"), 8)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_md(bloque)))

    def test_falsador_orden(self):
        bloque = self._mutar(("operadores", "orden_mod2"), 2)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_md(bloque)))

    # -- indice y version --------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        for version in ("v0.39.0", "v0.40.0", "v0.41.0"):
            self.assertIn(version, base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 42)
        self.assertEqual(base["conteos"]["leyes"], 174)
        self.assertEqual(base["conteos"]["teoremas"], 170)
        self.assertEqual(epg.BLOQUES["v0.41.0"], ("marcos_d4",))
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
