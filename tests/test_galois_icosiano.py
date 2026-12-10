"""Pruebas del bloque ``v0.33.0``: involucion de Galois ``H_UNI_149``-``H_UNI_151``.

El bloque es aditivo: no toca ``v0.32.0`` y se apoya en su clasificador y en
la serie theta de ``v0.31.0``.  Las pruebas cubren la involucion unimodular y
la segunda copia ``sigma(L)`` de ``E8``, la torre leida en ``F_2^8`` con el
grupo de pegado ``(Z/2)^4``, el cruce con las clases de norma de ``v0.32.0``
y la deteccion de mutaciones por el verificador.
"""

import copy
import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import galois_icosiano as gi  # noqa: E402
from puente_unificado import estado_progresivo as epg  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
)

THETA_L = [1, 0, 0, 0, 240, 0, 0, 0, 2160, 0, 0, 0,
           6720, 0, 0, 0, 17520, 0, 0, 0, 30240]


class PruebasGaloisIcosiano(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = gi.datos_galois()
        cls.bloque = gi.construir_galois_icosiano()

    # -- H_UNI_149 ---------------------------------------------------------
    def test_sigma_involucion_unimodular(self):
        matriz = self.datos["matriz"]
        self.assertIn(self.datos["determinante"], (1, -1))
        self.assertTrue(self.datos["involucion"])
        self.assertTrue(self.datos["preserva_2z8"])
        producto = [[sum(matriz[i][k] * matriz[k][j] for k in range(8))
                     for j in range(8)] for i in range(8)]
        identidad = [[1 if i == j else 0 for j in range(8)]
                     for i in range(8)]
        self.assertEqual(producto, identidad)

    def test_sigma_accion_sobre_pares(self):
        self.assertEqual(gi._sigma((2, 0, 0, 0, 0, 0, 0, 0)),
                         (2, 0, 0, 0, 0, 0, 0, 0))
        self.assertEqual(gi._sigma((0, 2, 0, 0, 0, 0, 0, 0)),
                         (2, -2, 0, 0, 0, 0, 0, 0))
        red = gi._red()
        self.assertTrue(all(gi._sigma(gi._sigma(r)) == tuple(r)
                            for r in red["raices"]))

    def test_sigma_no_es_isometria_de_la_forma_estandar(self):
        # Falsador explicito: sigma NO permuta las raices, las reparte
        # 120 de norma 4 y 120 de norma 8.
        self.assertEqual(self.datos["normas_imagen_raices"],
                         {"4": 120, "8": 120})

    def test_sigma_l_es_e8(self):
        self.assertEqual(self.datos["invariantes_sigma_l"],
                         [1, 1, 1, 1, 2, 2, 2, 2])
        self.assertEqual(self.datos["indice_sigma_l"], 16)
        self.assertEqual(self.datos["det_gram_sigma_l"], 256)
        self.assertEqual(self.datos["det_forma_sigma_l"], 1)
        self.assertTrue(self.datos["par_sigma_l"])
        self.assertTrue(self.datos["definida_positiva"])
        self.assertEqual(self.datos["norma_minima_sigma_l"], 4)
        self.assertEqual(self.datos["raices_sigma_l"], 240)

    # -- H_UNI_150 ---------------------------------------------------------
    def test_torre_dimensiones(self):
        self.assertEqual(self.datos["dim_l"], 4)
        self.assertEqual(self.datos["dim_sigma_l"], 4)
        self.assertEqual(self.datos["dim_interseccion"], 2)
        self.assertEqual(self.datos["dim_suma"], 6)

    def test_torre_indices(self):
        self.assertEqual(self.datos["indice_l"], 16)
        self.assertEqual(self.datos["indice_suma"], 4)
        self.assertEqual(self.datos["indice_interseccion"], 64)
        self.assertEqual(self.datos["indice_l_interseccion"], 4)
        self.assertEqual(self.datos["orden_pegado"], 16)
        self.assertEqual(self.datos["estructura_pegado"], "(Z/2)^4")

    def test_forma_bilineal_no_degenerada(self):
        self.assertTrue(self.datos["interseccion_ortogonal_suma"])
        self.assertEqual(self.datos["forma_rango"], 4)
        self.assertTrue(self.datos["forma_no_degenerada"])
        forma = self.datos["forma_bilineal"]
        self.assertEqual(len(forma), 4)
        self.assertTrue(all(forma[i][j] in (0, 1)
                            for i in range(4) for j in range(4)))

    # -- H_UNI_151 ---------------------------------------------------------
    def test_cosets_dentro_del_subgrupo_activo(self):
        self.assertEqual(self.datos["cosets_pegado"],
                         [[0, 0, 0, 0], [0, 1, 0, 1],
                          [1, 0, 1, 0], [1, 1, 1, 1]])
        self.assertEqual(self.datos["cosets_en_activo"], 4)
        self.assertEqual(self.datos["subgrupo_activo_orden"], 8)
        self.assertTrue(self.datos["cosets_subconjunto_activo"])

    def test_serie_theta_de_l(self):
        self.assertEqual(self.datos["theta_l"], THETA_L)
        self.assertEqual(self.datos["cota"], 20)
        self.assertEqual(len(self.datos["theta_l"]), 21)

    def test_series_interseccion_y_suma(self):
        self.assertEqual(self.datos["norma_minima_interseccion"], 4)
        self.assertEqual(self.datos["norma_minima_suma"], 2)
        self.assertEqual(self.datos["theta_interseccion"][4], 48)
        self.assertEqual(len(self.datos["theta_interseccion"]), 21)
        self.assertEqual(len(self.datos["theta_suma"]), 21)

    # -- bloque ------------------------------------------------------------
    def test_leyes(self):
        for nombre in ("H_UNI_149", "H_UNI_150", "H_UNI_151"):
            ley = self.bloque["leyes"][nombre]
            self.assertEqual(ley["nombre"], nombre)
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["sin_float"], nombre)
            self.assertTrue(ley["sin_rutas_absolutas"], nombre)

    def test_bloque_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"involucion", "torre", "clases_norma", "leyes", "todas",
             "limites"})
        self.assertEqual(set(self.bloque["leyes"]),
                         {"H_UNI_149", "H_UNI_150", "H_UNI_151"})
        self.assertTrue(self.bloque["todas"])

    def test_limites(self):
        self.assertEqual(self.bloque["limites"], {
            "dimension": 8, "cota": 20, "indice_l": 16,
            "indice_interseccion": 64, "indice_suma": 4,
            "orden_pegado": 16, "raices_sigma_l": 240, "leyes": 3})

    def test_determinismo(self):
        otra = gi.construir_galois_icosiano()
        self.assertEqual(json_canonico(otra), json_canonico(self.bloque))

    def test_el_bloque_no_expone_el_memo(self):
        copia = copy.deepcopy(self.bloque)
        copia["involucion"]["raices_sigma_l"] = 0
        self.assertEqual(gi.datos_galois()["raices_sigma_l"], 240)

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    # -- indice aditivo ----------------------------------------------------
    def test_indice_aditivo(self):
        base = epg.estructura()
        self.assertIn("v0.31.0", base["versiones"])
        self.assertIn("v0.32.0", base["versiones"])
        self.assertIn("v0.33.0", base["versiones"])
        self.assertGreaterEqual(base["conteos"]["versiones"], 33)
        self.assertGreaterEqual(base["conteos"]["leyes"], 151)
        self.assertGreaterEqual(base["conteos"]["teoremas"], 147)
        self.assertEqual(epg.BLOQUES["v0.31.0"], ("icosianos_e8",))
        self.assertEqual(epg.BLOQUES["v0.32.0"], ("clases_por_norma",))
        self.assertEqual(epg.BLOQUES["v0.33.0"], ("galois_icosiano",))

    # -- verificador -------------------------------------------------------
    def test_estructura_del_verificador(self):
        from puente_unificado.verificador import _estructura_gi
        comprobaciones = _estructura_gi(self.bloque)
        fallidas = [c for c in comprobaciones if not c["se_cumple"]]
        self.assertEqual(fallidas, [])

    def test_mutacion_raices_sigma_detectada(self):
        from puente_unificado.verificador import _estructura_gi
        mutado = copy.deepcopy(self.bloque)
        mutado["involucion"]["raices_sigma_l"] = 239
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_gi(mutado)))

    def test_mutacion_orden_pegado_detectada(self):
        from puente_unificado.verificador import _estructura_gi
        mutado = copy.deepcopy(self.bloque)
        mutado["torre"]["orden_pegado"] = 8
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_gi(mutado)))

    def test_mutacion_theta_detectada(self):
        from puente_unificado.verificador import _estructura_gi
        mutado = copy.deepcopy(self.bloque)
        mutado["clases_norma"]["theta_interseccion"][4] = 0
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_gi(mutado)))

    def test_mutacion_cosets_detectada(self):
        from puente_unificado.verificador import _estructura_gi
        mutado = copy.deepcopy(self.bloque)
        mutado["clases_norma"]["cosets_en_activo"] = 0
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_gi(mutado)))

    def test_mutacion_det_gram_detectada(self):
        from puente_unificado.verificador import _estructura_gi
        mutado = copy.deepcopy(self.bloque)
        mutado["involucion"]["det_gram_sigma_l"] = 255
        self.assertFalse(all(c["se_cumple"]
                             for c in _estructura_gi(mutado)))


if __name__ == "__main__":
    unittest.main()
