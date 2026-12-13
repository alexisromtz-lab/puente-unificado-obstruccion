"""Pruebas del bloque ``v0.35.0``: modulo ``2T`` y cosets (``H_UNI_155``-``157``).

El bloque es aditivo: no toca ``v0.34.0`` y se apoya en sus subespacios, en la
tabla de ``2I`` y en la simetria ``2T``.  Las pruebas cubren la isometria
``sqrt(2)*D4`` de ``L_+`` y ``O_mix``, el cociente ``2T/Q8 = C3`` con sus
orbitas de ``Q8`` y la incidencia ``5 x 4`` entre los cosets de ``2I/2T`` y los
de ``L / (L ^ sigma(L))``.
"""

import copy
import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import modulo_2t_cosets as mtc  # noqa: E402
from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
)

_ESPECTRO_D4 = {"-4": 12, "-2": 96, "0": 72, "2": 96}


class PruebasModulo2TCosets(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = mtc.datos_modulo_2t_cosets()
        cls.bloque = mtc.construir_modulo_2t_cosets()

    # -- H_UNI_155 ---------------------------------------------------------
    def test_l_plus_es_d4(self):
        plus = self.datos["isometria"]["l_plus"]
        self.assertEqual(plus["rango"], 4)
        self.assertEqual(plus["det"], 64)
        self.assertEqual(plus["raices"], 24)
        self.assertEqual(plus["det_matriz"], -1)
        self.assertTrue(plus["verificada"])
        self.assertTrue(plus["es_d4"])

    def test_o_mix_es_d4(self):
        mix = self.datos["isometria"]["o_mix"]
        self.assertEqual(mix["rango"], 4)
        self.assertEqual(mix["det"], 64)
        self.assertEqual(mix["raices"], 24)
        self.assertEqual(mix["det_matriz"], 1)
        self.assertTrue(mix["verificada"])
        self.assertTrue(mix["es_d4"])
        self.assertTrue(mix["genera_la_orbita"])

    def test_espectro_comun(self):
        iso = self.datos["isometria"]
        self.assertEqual(iso["d4"]["espectro"], _ESPECTRO_D4)
        self.assertEqual(iso["l_plus"]["espectro"], _ESPECTRO_D4)
        self.assertEqual(iso["o_mix"]["espectro"], _ESPECTRO_D4)

    def test_reparto_minimos(self):
        iso = self.datos["isometria"]
        self.assertEqual(iso["minimos"], 48)
        self.assertEqual(iso["fijos"], 24)
        self.assertEqual(iso["mixtos"], 24)
        self.assertEqual(iso["anti"], 0)

    # -- H_UNI_156 ---------------------------------------------------------
    def test_q8(self):
        mod = self.datos["modulo_2t"]
        self.assertEqual(mod["orden_2t"], 24)
        self.assertEqual(mod["orden_q8"], 8)
        self.assertEqual(mod["perfil_q8"], {"1": 1, "2": 1, "4": 6})
        self.assertTrue(mod["q8_cerrado"])
        self.assertTrue(mod["q8_normal"])
        self.assertEqual(mod["cosets_q8"], 3)

    def test_accion_c3(self):
        mod = self.datos["modulo_2t"]
        self.assertEqual(mod["cosets_l"], [48, 64, 64, 64])
        self.assertEqual(mod["accion"]["imagen_orden"], 3)
        self.assertTrue(mod["accion"]["nucleo_es_q8"])
        self.assertTrue(mod["accion"]["fija_trivial"])
        self.assertTrue(mod["accion"]["accion_c3"])

    def test_orbitas_q8(self):
        mod = self.datos["modulo_2t"]
        for fila in mod["orbitas_q8"]:
            self.assertEqual(fila["raices"], 64)
            self.assertEqual(fila["orbitas"], 8)
            self.assertEqual(fila["tamanos"], [8] * 8)
            self.assertEqual(fila["por_norma"], {"4": 4, "8": 4})
        c0 = mod["orbitas_q8_c0"]
        self.assertEqual(c0["raices"], 48)
        self.assertEqual(c0["orbitas"], 6)
        self.assertEqual(c0["tamanos"], [8] * 6)
        self.assertEqual(c0["por_norma"], {"4": 3, "8": 3})

    # -- H_UNI_157 ---------------------------------------------------------
    def test_incidencia(self):
        inc = self.datos["incidencia"]
        self.assertEqual(inc["bloques"], 10)
        for nivel in ("4", "8"):
            capa = inc["capas"][nivel]
            self.assertEqual(capa["bloques"], 5)
            self.assertEqual(capa["filas_alineadas"], 1)
            self.assertTrue(capa["reparto_no_alineado"])
            self.assertEqual(capa["columnas"], [24, 32, 32, 32])
            filas = sorted(capa["filas"])
            self.assertEqual(filas, sorted([[24, 0, 0, 0]] +
                                           [[0, 8, 8, 8]] * 4))
        self.assertTrue(inc["alineadas"]["4"]["es_fijos"])
        self.assertTrue(inc["alineadas"]["8"]["es_mixtos"])

    def test_bloques_y_2i(self):
        inc = self.datos["incidencia"]
        self.assertEqual(inc["permutaciones_2i_bloques"], 5)
        self.assertEqual(inc["orbita_bloque_capa4"], 5)
        self.assertEqual(inc["orbita_bloque_capa8"], 5)
        self.assertEqual(inc["estabilizador_bloque"], 24)

    # -- bloque ------------------------------------------------------------
    def test_leyes(self):
        for nombre in ("H_UNI_155", "H_UNI_156", "H_UNI_157"):
            ley = self.bloque["leyes"][nombre]
            self.assertEqual(ley["nombre"], nombre)
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)

    def test_bloque_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"isometria", "modulo_2t", "incidencia", "leyes", "todas",
             "limites"})
        self.assertEqual(set(self.bloque["leyes"]),
                         {"H_UNI_155", "H_UNI_156", "H_UNI_157"})
        self.assertTrue(self.bloque["todas"])

    def test_limites(self):
        self.assertEqual(self.bloque["limites"], {
            "dimension": 8, "cota": 20, "rango_d4": 4, "det_d4": 64,
            "raices_d4": 24, "orden_2t": 24, "orden_q8": 8,
            "bloques": 10, "leyes": 3})

    def test_determinismo(self):
        otra = mtc.construir_modulo_2t_cosets()
        self.assertEqual(json_canonico(otra), json_canonico(self.bloque))

    def test_el_bloque_no_expone_el_memo(self):
        copia = copy.deepcopy(self.bloque)
        copia["modulo_2t"]["orden_q8"] = 0
        self.assertEqual(mtc.datos_modulo_2t_cosets()["modulo_2t"]["orden_q8"], 8)

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    # -- indice aditivo ----------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        for version in ("v0.33.0", "v0.34.0", "v0.35.0", "v0.36.0",
                        "v0.37.0", "v0.38.0", "v0.39.0", "v0.40.0"):
            self.assertIn(version, base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 42)
        self.assertEqual(base["conteos"]["leyes"], 174)
        self.assertEqual(base["conteos"]["teoremas"], 170)
        self.assertEqual(epg.BLOQUES["v0.35.0"], ("modulo_2t_cosets",))
        self.assertEqual(epg.BLOQUES["v0.36.0"],
                         ("teorema_polarizacion_galois",))
        self.assertEqual(epg.BLOQUES["v0.37.0"], ("capas_galois_600",))
        self.assertEqual(epg.BLOQUES["v0.38.0"], ("descenso_galois",))
        self.assertEqual(epg.BLOQUES["v0.39.0"], ("conexion_galois",))
        self.assertEqual(epg.BLOQUES["v0.40.0"], ("conexion_coordenada",))
        self.assertEqual(epg.INVARIANTES["bloque_ultimo"],
                         "accion_galois_celdas")

    # -- verificador -------------------------------------------------------
    def test_estructura_del_verificador(self):
        from puente_unificado.verificador import _estructura_mtc
        comprobaciones = _estructura_mtc(self.bloque)
        fallidas = [c for c in comprobaciones if not c["se_cumple"]]
        self.assertEqual(fallidas, [])

    def test_mutacion_l_plus_det_detectada(self):
        from puente_unificado.verificador import _estructura_mtc
        mutado = copy.deepcopy(self.bloque)
        mutado["isometria"]["l_plus"]["det"] = 16
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_mtc(mutado)))

    def test_mutacion_q8_detectada(self):
        from puente_unificado.verificador import _estructura_mtc
        mutado = copy.deepcopy(self.bloque)
        mutado["modulo_2t"]["orden_q8"] = 24
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_mtc(mutado)))

    def test_mutacion_incidencia_detectada(self):
        from puente_unificado.verificador import _estructura_mtc
        mutado = copy.deepcopy(self.bloque)
        mutado["incidencia"]["capas"]["4"]["columnas"] = [48, 24, 24, 24]
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_mtc(mutado)))

    def test_mutacion_accion_detectada(self):
        from puente_unificado.verificador import _estructura_mtc
        mutado = copy.deepcopy(self.bloque)
        mutado["modulo_2t"]["accion"]["accion_c3"] = False
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_mtc(mutado)))


if __name__ == "__main__":
    unittest.main()
