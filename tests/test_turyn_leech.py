"""Pruebas del bloque ``v0.44.0``: intersección, espectro de ``sigma`` y Turyn.

Cubre ``H_UNI_177`` (``L & sigma L = P+P``, índice ``4``, ``48`` raíces y
espectro ``{4:32, 8:32}`` por coset no trivial) y ``H_UNI_178`` (retículo de
pegado sin norma ``2`` ni ``4``, mínimo ``8`` con ``144`` vectores, det
``2^22`` y refutación de ``Lambda_24``), con determinismo y falsadores.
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
from puente_unificado import turyn_leech as tl  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
)
from puente_unificado.verificador import _estructura_tl  # noqa: E402


class TurynLeechTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = tl.construir_turyn_leech()

    # -- H_UNI_177 ---------------------------------------------------------
    def test_interseccion(self):
        i = self.datos["interseccion"]
        self.assertEqual(i["det_l"], 16)
        self.assertEqual(i["det_sigma_l"], 16)
        self.assertEqual(i["det_suma"], 4)
        self.assertEqual(i["det_interseccion"], 64)
        self.assertEqual(i["indice_en_l"], 4)
        self.assertEqual(i["generadores"], 8)
        self.assertTrue(i["m_en_l"])
        self.assertTrue(i["m_en_sigma_l"])
        self.assertTrue(i["es_p_mas_p"])
        self.assertEqual(i["raices"], 48)
        self.assertEqual(i["normas"], {"4": 48})
        self.assertEqual(i["raices_extra"], 0)

    def test_sigma_normas(self):
        s = self.datos["sigma_normas"]
        self.assertEqual(s["cosets"], 4)
        self.assertEqual(s["trivial"], 0)
        self.assertEqual(s["tamanos"], [48, 64, 64, 64])
        self.assertEqual(len(s["no_triviales"]), 3)
        for coset in s["no_triviales"]:
            self.assertEqual(coset["raices"], 64)
            self.assertEqual(coset["norma4"], 32)
            self.assertEqual(coset["norma8"], 32)
        self.assertEqual(s["total"], 192)
        self.assertEqual(s["norma4"], 96)
        self.assertEqual(s["norma8"], 96)
        self.assertEqual(s["min"], 4)
        self.assertEqual(s["max"], 8)

    # -- H_UNI_178 ---------------------------------------------------------
    def test_turyn(self):
        t = self.datos["turyn"]
        self.assertEqual(t["cosets"], 4)
        self.assertEqual(t["tamanos"], [48, 64, 64, 64])
        self.assertEqual(t["norma2"], 0)
        self.assertEqual(t["norma4"], 0)
        self.assertEqual(t["capa_norma4"], 0)
        self.assertEqual(t["norma8"], 144)
        self.assertEqual(t["norma12"], 13056)
        self.assertEqual(t["minimo"], 8)
        self.assertEqual(t["familias"], [48, 48, 48])
        self.assertEqual(t["det"], 2 ** 22)
        self.assertEqual(t["dim_h"], 6)
        self.assertFalse(t["es_leech"])

    def test_refutaciones(self):
        r = self.datos["refutaciones"]
        self.assertEqual(r["raices_extra_interseccion"], 0)
        self.assertEqual(r["capa_norma4"], 0)
        self.assertEqual(r["norma2"], 0)
        self.assertFalse(r["minos_es_leech"])
        self.assertEqual(r["minimo_8"], 8)

    # -- leyes y bloque ----------------------------------------------------
    def test_leyes(self):
        leyes = self.datos["leyes"]
        self.assertEqual(set(leyes), {"H_UNI_177", "H_UNI_178"})
        for nombre, ley in leyes.items():
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)
        self.assertTrue(self.datos["todas"])

    def test_bloque_limpio(self):
        self.assertEqual(
            set(self.datos),
            {"interseccion", "sigma_normas", "turyn", "refutaciones",
             "leyes", "todas", "limites"})
        self.assertFalse(contiene_float(self.datos))
        self.assertFalse(contiene_ruta_absoluta(self.datos))
        self.assertEqual(self.datos["limites"], {
            "dimension": 8, "cota": 20, "cosets": 4, "leyes": 2})

    def test_determinista(self):
        self.assertEqual(self.datos, tl.construir_turyn_leech())

    # -- verificador -------------------------------------------------------
    def test_verificador_acepta(self):
        comprobaciones = _estructura_tl(self.datos)
        self.assertTrue(all(c["se_cumple"] for c in comprobaciones),
                        [c for c in comprobaciones if not c["se_cumple"]])

    def _mutar(self, ruta, valor):
        bloque = copy.deepcopy(self.datos)
        nodo = bloque
        for clave in ruta[:-1]:
            nodo = nodo[clave]
        nodo[ruta[-1]] = valor
        return bloque

    def test_falsador_interseccion(self):
        bloque = self._mutar(("interseccion", "det_interseccion"), 32)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tl(bloque)))

    def test_falsador_sigma(self):
        bloque = self._mutar(("sigma_normas", "norma4"), 64)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tl(bloque)))

    def test_falsador_turyn(self):
        bloque = self._mutar(("turyn", "norma4"), 48)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tl(bloque)))

    def test_falsador_leech(self):
        bloque = self._mutar(("turyn", "es_leech"), True)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tl(bloque)))

    def test_falsador_minimo(self):
        bloque = self._mutar(("turyn", "minimo"), 4)
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_tl(bloque)))

    # -- indice y version --------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        self.assertIn("v0.44.0", base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 44)
        self.assertEqual(base["conteos"]["leyes"], 178)
        self.assertEqual(base["conteos"]["teoremas"], 174)
        self.assertEqual(epg.BLOQUES["v0.44.0"], ("turyn_leech",))
        self.assertEqual(epg.INVARIANTES["bloque_ultimo"], "turyn_leech")
        self.assertEqual(epg.INVARIANTES["tl_det_interseccion"], 64)
        self.assertEqual(epg.INVARIANTES["tl_turyn_minimo"], 8)

    def test_version_coherente(self):
        from puente_unificado import __version__
        import verificar_unificacion_autonomo as autonomo

        self.assertEqual(autonomo.VERSION, __version__)
        self.assertEqual(epg.VERSIONES[-1], "v" + __version__)
        self.assertEqual(epg.LEYES[-1], "H_UNI_178")


if __name__ == "__main__":
    unittest.main()
