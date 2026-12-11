"""Pruebas del bloque ``v0.34.0``: polarizacion de Galois (``H_UNI_152``-``154``).

El bloque es aditivo: no toca ``v0.33.0`` y se apoya en sus subespacios y en
la tabla de ``2I``.  Las pruebas cubren los autoespacios de ``sigma``, el
reparto ``48 + 192``, la forma hiperbolica con Arf ``0`` y la simetria
``2T``, con falsadores explicitos de las predicciones que no se cumplen
(``L_-`` sin raices de norma ``4``, ``L_+`` y ``L_-`` no ortogonales,
``|2I ^ sigma(2I)| = 24`` y no ``120``).
"""

import copy
import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import polarizacion_galois as pg  # noqa: E402
from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
)


class PruebasPolarizacionGalois(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = pg.datos_polarizacion()
        cls.bloque = pg.construir_polarizacion_galois()

    # -- H_UNI_152 ---------------------------------------------------------
    def test_autoespacios(self):
        self.assertEqual(self.datos["dim_plus"], 4)
        self.assertEqual(self.datos["dim_minus"], 4)
        self.assertTrue(self.datos["dim_directa"])

    def test_l_plus_es_d4_reescalado(self):
        self.assertEqual(self.datos["l_plus_rango"], 4)
        self.assertEqual(self.datos["l_plus_norma4"], 24)
        self.assertEqual(self.datos["l_plus_det_gram"], 64)

    def test_l_minus_no_tiene_norma_4(self):
        # Falsador: la lectura D4 + D4 desde los autoespacios no se cumple.
        self.assertEqual(self.datos["l_minus_rango"], 4)
        self.assertEqual(self.datos["l_minus_norma4"], 0)
        self.assertEqual(self.datos["l_minus_norma_minima"], 20)

    def test_no_ortogonales(self):
        self.assertFalse(self.datos["ortogonales"])

    def test_indice_plus_minus(self):
        self.assertEqual(self.datos["indice_lint_plus_minus"], 16)

    def test_reparto_48(self):
        self.assertEqual(self.datos["minimos_interseccion"], 48)
        self.assertEqual(self.datos["minimos_fijos"], 24)
        self.assertEqual(self.datos["minimos_mixtos"], 24)
        self.assertEqual(self.datos["minimos_anti"], 0)
        self.assertEqual(self.datos["raices_l"], 240)
        self.assertEqual(self.datos["mixtas_192"], 192)

    def test_cosets(self):
        self.assertEqual([f["tamano"] for f in self.datos["cosets"]],
                         [48, 64, 64, 64])
        self.assertTrue(self.datos["cada_coset_balanceado"])

    # -- H_UNI_153 ---------------------------------------------------------
    def test_hiperbolica(self):
        self.assertEqual(self.datos["w_orden"], 16)
        self.assertTrue(self.datos["bien_definida"])
        self.assertEqual(self.datos["q_ceros"], 10)
        self.assertEqual(self.datos["q_unos"], 6)
        self.assertEqual(self.datos["arf"], 0)

    def test_isotropos_complementarios(self):
        self.assertTrue(self.datos["lbar_isotropo"])
        self.assertTrue(self.datos["sigmalbar_isotropo"])
        self.assertTrue(self.datos["complementarios"])

    # -- H_UNI_154 ---------------------------------------------------------
    def test_simetria_2t(self):
        # Falsador: sigma no preserva 2I; el subgrupo comun tiene orden 24.
        self.assertFalse(self.datos["sigma_preserva_2i"])
        self.assertEqual(self.datos["interseccion_2i_sigma"], 24)
        self.assertEqual(self.datos["orden_2t"], 24)
        self.assertTrue(self.datos["cerrado"])
        self.assertEqual(self.datos["perfil_ordenes"],
                         {"1": 1, "2": 1, "3": 8, "4": 6, "6": 8})

    def test_orbitas(self):
        self.assertEqual(self.datos["tamano_orbita"], 24)
        self.assertEqual(self.datos["orbitas_240"], 10)
        self.assertEqual(self.datos["orbitas_48"], 2)
        self.assertEqual(self.datos["orbitas_192"], 8)

    def test_invariancia_48_192(self):
        self.assertTrue(self.datos["preserva_l"])
        self.assertTrue(self.datos["preserva_sigma_l"])

    # -- bloque ------------------------------------------------------------
    def test_leyes(self):
        for nombre in ("H_UNI_152", "H_UNI_153", "H_UNI_154"):
            ley = self.bloque["leyes"][nombre]
            self.assertEqual(ley["nombre"], nombre)
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)

    def test_bloque_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"autoespacios", "polarizacion", "simetria", "leyes", "todas",
             "limites"})
        self.assertEqual(set(self.bloque["leyes"]),
                         {"H_UNI_152", "H_UNI_153", "H_UNI_154"})
        self.assertTrue(self.bloque["todas"])

    def test_limites(self):
        self.assertEqual(self.bloque["limites"], {
            "dimension": 8, "cota": 20, "indice_lint": 64,
            "orden_2t": 24, "orbitas_240": 10, "leyes": 3})

    def test_determinismo(self):
        otra = pg.construir_polarizacion_galois()
        self.assertEqual(json_canonico(otra), json_canonico(self.bloque))

    def test_el_bloque_no_expone_el_memo(self):
        copia = copy.deepcopy(self.bloque)
        copia["simetria"]["orden_2t"] = 0
        self.assertEqual(pg.datos_polarizacion()["orden_2t"], 24)

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    # -- indice aditivo ----------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        for version in ("v0.31.0", "v0.32.0", "v0.33.0", "v0.34.0",
                        "v0.35.0", "v0.36.0", "v0.37.0", "v0.38.0",
                        "v0.39.0", "v0.40.0"):
            self.assertIn(version, base["versiones"])
        self.assertEqual(base["conteos"]["versiones"], 40)
        self.assertEqual(base["conteos"]["leyes"], 170)
        self.assertEqual(base["conteos"]["teoremas"], 166)
        self.assertEqual(epg.BLOQUES["v0.33.0"], ("galois_icosiano",))
        self.assertEqual(epg.BLOQUES["v0.34.0"], ("polarizacion_galois",))
        self.assertEqual(epg.BLOQUES["v0.35.0"], ("modulo_2t_cosets",))
        self.assertEqual(epg.BLOQUES["v0.36.0"],
                         ("teorema_polarizacion_galois",))
        self.assertEqual(epg.BLOQUES["v0.37.0"], ("capas_galois_600",))
        self.assertEqual(epg.BLOQUES["v0.38.0"], ("descenso_galois",))
        self.assertEqual(epg.BLOQUES["v0.39.0"], ("conexion_galois",))
        self.assertEqual(epg.BLOQUES["v0.40.0"], ("conexion_coordenada",))

    # -- verificador -------------------------------------------------------
    def test_estructura_del_verificador(self):
        from puente_unificado.verificador import _estructura_pg
        comprobaciones = _estructura_pg(self.bloque)
        fallidas = [c for c in comprobaciones if not c["se_cumple"]]
        self.assertEqual(fallidas, [])

    def test_mutacion_l_minus_detectada(self):
        from puente_unificado.verificador import _estructura_pg
        mutado = copy.deepcopy(self.bloque)
        mutado["autoespacios"]["l_minus_norma_minima"] = 4
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_pg(mutado)))

    def test_mutacion_minimos_detectada(self):
        from puente_unificado.verificador import _estructura_pg
        mutado = copy.deepcopy(self.bloque)
        mutado["autoespacios"]["minimos_fijos"] = 23
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_pg(mutado)))

    def test_mutacion_q_detectada(self):
        from puente_unificado.verificador import _estructura_pg
        mutado = copy.deepcopy(self.bloque)
        mutado["polarizacion"]["q_ceros"] = 6
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_pg(mutado)))

    def test_mutacion_orden_2t_detectada(self):
        from puente_unificado.verificador import _estructura_pg
        mutado = copy.deepcopy(self.bloque)
        mutado["simetria"]["orden_2t"] = 120
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_pg(mutado)))

    def test_mutacion_orbitas_detectada(self):
        from puente_unificado.verificador import _estructura_pg
        mutado = copy.deepcopy(self.bloque)
        mutado["simetria"]["orbitas_240"] = 9
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_pg(mutado)))


if __name__ == "__main__":
    unittest.main()
