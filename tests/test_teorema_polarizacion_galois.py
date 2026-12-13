"""Pruebas del bloque ``v0.36.0``: teorema de polarización de Galois.

Cubre ``H_UNI_158`` (polarización ``D4 + D4`` con isometrías 8x8 y series
theta), ``H_UNI_159`` (triality ``2T/Q8 = C3 < GL(2,2)``) y ``H_UNI_160``
(cinco 24-celdas por capa bajo ``A5``), más determinismo y falsadores.
"""

from __future__ import annotations

import copy
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado import teorema_polarizacion_galois as tpg
from puente_unificado.exacto import contiene_float, contiene_ruta_absoluta
from puente_unificado.verificador import _estructura_tpg


class TeoremaPolarizacionGaloisTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = tpg.datos_teorema_polarizacion_galois()
        cls.bloque = tpg.construir_teorema_polarizacion_galois()

    # -- H_UNI_158 ---------------------------------------------------------
    def test_polarizacion_suma(self):
        suma = self.datos["polarizacion"]["suma"]
        self.assertEqual(suma["rango"], 8)
        self.assertEqual(suma["det"], 16)
        self.assertEqual(suma["raices_norma2"], 48)
        self.assertEqual(suma["espectro"],
                         {"-2": 24, "-1": 192, "0": 720, "1": 192})
        self.assertTrue(suma["verificada"])
        self.assertIn(suma["det_matriz"], (1, -1))
        self.assertTrue(suma["theta_ok"])
        self.assertEqual(suma["componentes"], 2)
        self.assertEqual(suma["tamanos_componentes"], [24, 24])

    def test_polarizacion_interseccion(self):
        inter = self.datos["polarizacion"]["interseccion"]
        self.assertEqual(inter["rango"], 8)
        self.assertEqual(inter["det"], 4096)
        self.assertEqual(inter["raices_norma4"], 48)
        self.assertEqual(inter["espectro"],
                         {"-4": 24, "-2": 192, "0": 720, "2": 192})
        self.assertTrue(inter["verificada"])
        self.assertIn(inter["det_matriz"], (1, -1))
        self.assertTrue(inter["theta_ok"])
        self.assertEqual(inter["fijos"], 24)
        self.assertEqual(inter["mixtos"], 24)
        self.assertEqual(inter["ortogonales_cruzados"], 576)

    def test_polarizacion_escala_no_es_2D4D4(self):
        # La interseccion es sqrt(2)*(D4+D4), no 2*(D4+D4): 4096 != 2^20.
        inter = self.datos["polarizacion"]["interseccion"]
        self.assertEqual(inter["det"], 2 ** 8 * 16)
        self.assertNotEqual(inter["det"], 2 ** 16 * 16)

    def test_polarizacion_cadena(self):
        pol = self.datos["polarizacion"]
        ind = pol["indices"]
        con = pol["contenciones"]
        self.assertEqual(ind["covolumen_L"], 16)
        self.assertEqual(ind["covolumen_suma"], 4)
        self.assertEqual(ind["covolumen_interseccion"], 64)
        self.assertEqual(ind["suma_sobre_L"], 4)
        self.assertEqual(ind["L_sobre_interseccion"], 4)
        self.assertEqual(ind["suma_sobre_interseccion"], 16)
        self.assertEqual(ind["interseccion_sobre_2suma"], 16)
        self.assertTrue(con["L_en_suma"])
        self.assertTrue(con["interseccion_en_L"])
        self.assertTrue(con["2suma_en_interseccion"])
        self.assertTrue(con["cadena_estricta"])

    def test_matrices_8x8_unimodulares(self):
        pol = self.datos["polarizacion"]
        for clave in ("suma", "interseccion"):
            matriz = pol[clave]["matriz"]
            self.assertEqual(len(matriz), 8)
            self.assertEqual(len(matriz[0]), 8)
            self.assertIn(pol[clave]["det_matriz"], (1, -1))

    def test_series_theta(self):
        pol = self.datos["polarizacion"]
        self.assertEqual(pol["suma"]["theta"], pol["suma"]["theta_ref"])
        self.assertEqual(pol["interseccion"]["theta"],
                         pol["interseccion"]["theta_ref"])
        self.assertEqual(pol["suma"]["theta"][2], 48)
        self.assertEqual(pol["interseccion"]["theta"][4], 48)

    # -- H_UNI_159 ---------------------------------------------------------
    def test_triality(self):
        tri = self.datos["triality"]
        self.assertTrue(tri["es_F2_2"])
        self.assertEqual(tri["orden"], 4)
        self.assertEqual(tri["dimension"], 2)
        self.assertEqual(tri["raices_trivial"], 48)
        self.assertEqual(list(tri["raices_no_trivial"]), [64, 64, 64])
        self.assertTrue(tri["refinamiento_identico"])
        for ref in tri["refinamiento"]:
            self.assertEqual(ref, {"4": 4, "8": 4})
        self.assertEqual(tri["imagen_orden"], 3)
        self.assertTrue(tri["nucleo_es_q8"])
        self.assertTrue(tri["es_gl_2_2"])

    def test_triality_tres_ciclo(self):
        tri = self.datos["triality"]
        perms = [tuple(p) for p in tri["permutaciones"]]
        identidad = tuple(range(4))
        self.assertIn(identidad, perms)
        no_trivial = [p for p in perms if p != identidad]
        self.assertEqual(len(no_trivial), 2)
        for p in no_trivial:
            q = p
            for _ in range(2):
                q = tuple(p[q[i]] for i in range(4))
            self.assertEqual(q, identidad)  # orden 3

    # -- H_UNI_160 ---------------------------------------------------------
    def test_veinticuatro_celdas(self):
        vc = self.datos["veinticuatro_celdas"]
        self.assertEqual(vc["bloques"], 10)
        self.assertTrue(vc["todas_24_celdas"])
        self.assertEqual(vc["f_vector_24celda"],
                         {"vertices": 24, "aristas": 96,
                          "caras": 96, "celdas": 24})
        for fila in vc["resumen"]:
            self.assertEqual(fila["vertices"], 24)
            self.assertEqual(fila["aristas"], 96)
            self.assertEqual(fila["caras"], 96)
            self.assertEqual(fila["celdas"], 24)
            self.assertEqual(fila["pares_antipodales"], 12)
            self.assertEqual(fila["normas"], [4])

    def test_veinticuatro_capas(self):
        vc = self.datos["veinticuatro_celdas"]
        self.assertEqual(vc["capas"]["4"]["bloques"], 5)
        self.assertEqual(vc["capas"]["8"]["bloques"], 5)
        self.assertTrue(vc["capas"]["4"]["descomposicion_disjunta"])
        self.assertTrue(vc["capas"]["8"]["descomposicion_disjunta"])
        self.assertTrue(vc["capas"]["4"]["alineado_es_fijos"])
        self.assertTrue(vc["capas"]["8"]["alineado_es_mixtos"])
        self.assertTrue(vc["capas"]["4"]["sigma_fija_una"])
        self.assertTrue(vc["capas"]["8"]["sigma_fija_una"])
        self.assertTrue(vc["accion_A5_transitiva"])
        self.assertEqual(vc["permutaciones_2i_bloques"], 5)
        self.assertEqual(vc["estabilizador_bloque"], 24)

    # -- leyes y bloque ----------------------------------------------------
    def test_leyes_se_cumplen(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes),
                         {"H_UNI_158", "H_UNI_159", "H_UNI_160"})
        for nombre, ley in leyes.items():
            self.assertTrue(ley["se_cumple"], nombre)
        self.assertTrue(self.bloque["todas"])

    def test_bloque_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"polarizacion", "triality", "veinticuatro_celdas",
             "leyes", "todas", "limites"})
        for nombre, ley in self.bloque["leyes"].items():
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_limites(self):
        self.assertEqual(self.bloque["limites"], {
            "dimension": 8, "cota": 20, "rango_d4": 4,
            "det_d4_suma": 16, "det_d4_interseccion": 4096,
            "raices_d4": 24, "indice_L": 16, "bloques": 10, "leyes": 3})

    def test_determinista(self):
        otro = tpg.construir_teorema_polarizacion_galois()
        self.assertEqual(self.bloque, otro)

    # -- verificador: recibo correcto y falsadores -------------------------
    def test_verificador_acepta(self):
        comprobaciones = _estructura_tpg(self.bloque)
        self.assertTrue(all(c["se_cumple"] for c in comprobaciones),
                        [c for c in comprobaciones if not c["se_cumple"]])

    def _mutar(self, ruta, valor):
        bloque = copy.deepcopy(self.bloque)
        nodo = bloque
        for clave in ruta[:-1]:
            nodo = nodo[clave]
        nodo[ruta[-1]] = valor
        return bloque

    def test_falsador_suma_det(self):
        bloque = self._mutar(("polarizacion", "suma", "det"), 4096)
        comprobaciones = _estructura_tpg(bloque)
        self.assertFalse(all(c["se_cumple"] for c in comprobaciones))

    def test_falsador_triality(self):
        bloque = self._mutar(("triality", "es_F2_2"), False)
        comprobaciones = _estructura_tpg(bloque)
        self.assertFalse(all(c["se_cumple"] for c in comprobaciones))

    def test_falsador_24_celdas(self):
        bloque = self._mutar(
            ("veinticuatro_celdas", "todas_24_celdas"), False)
        comprobaciones = _estructura_tpg(bloque)
        self.assertFalse(all(c["se_cumple"] for c in comprobaciones))

    # -- indice aditivo ----------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        for version in ("v0.34.0", "v0.35.0", "v0.36.0", "v0.37.0",
                        "v0.38.0", "v0.39.0", "v0.40.0"):
            self.assertIn(version, base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 42)
        self.assertEqual(base["conteos"]["leyes"], 174)
        self.assertEqual(base["conteos"]["teoremas"], 170)
        self.assertEqual(epg.BLOQUES["v0.36.0"],
                         ("teorema_polarizacion_galois",))
        self.assertEqual(epg.BLOQUES["v0.37.0"], ("capas_galois_600",))
        self.assertEqual(epg.BLOQUES["v0.38.0"], ("descenso_galois",))
        self.assertEqual(epg.BLOQUES["v0.39.0"], ("conexion_galois",))
        self.assertEqual(epg.BLOQUES["v0.40.0"], ("conexion_coordenada",))
        self.assertEqual(epg.INVARIANTES["bloque_ultimo"],
                         "accion_galois_celdas")


if __name__ == "__main__":
    unittest.main()
