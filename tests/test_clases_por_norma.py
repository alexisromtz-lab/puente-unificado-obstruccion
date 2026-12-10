"""Pruebas del bloque ``v0.32.0``: acoplamiento clase/norma (``H_UNI_148``).

El bloque es aditivo: no toca ``v0.31.0`` y se apoya en su clasificador.
Las pruebas cubren la parte demostrada (linealidad y acoplamiento sobre las
``256`` paridades), la parte computada (dinamica exacta hasta la cota
declarada), las identidades por nivel, el caso 20 y la deteccion de
mutaciones por el verificador.
"""

import copy
import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import clases_por_norma as cn  # noqa: E402
from puente_unificado.exacto import json_canonico  # noqa: E402
from puente_unificado.icosianos_e8 import _r8  # noqa: E402


class PruebasClasesPorNorma(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = cn.datos_clases()
        cls.bloque = cn.construir_clases_por_norma()

    # -- parte demostrada --------------------------------------------------
    def test_clasificacion_smith(self):
        self.assertEqual(self.datos["clases"], 16)
        self.assertEqual(self.datos["indice"], 16)
        self.assertEqual(self.datos["invariantes"], [1, 1, 1, 1, 2, 2, 2, 2])

    def test_funcional_lineal(self):
        self.assertTrue(self.datos["funcional_lineal"])
        self.assertEqual(self.datos["paridades_probadas"], 256)

    def test_acoplamiento_clase_norma(self):
        # sum_i c_i(u) == sum_k u_k (mod 2) para las 256 paridades
        self.assertTrue(self.datos["acoplamiento"])

    def test_particion(self):
        subgrupo = {tuple(c) for c in self.datos["subgrupo"]}
        coset = {tuple(c) for c in self.datos["coset"]}
        self.assertEqual(len(subgrupo), 8)
        self.assertEqual(len(coset), 8)
        self.assertTrue(subgrupo.isdisjoint(coset))
        self.assertTrue(all(sum(c) % 2 == 0 for c in subgrupo))
        self.assertTrue(all(sum(c) % 2 == 1 for c in coset))
        self.assertEqual(len(subgrupo | coset), 16)
        self.assertTrue(self.datos["subgrupo_cerrado"])
        self.assertEqual(self.datos["subgrupo_orden"], 8)
        self.assertEqual(self.datos["subgrupo_indice"], 2)

    # -- parte computada ---------------------------------------------------
    def test_total_por_norma(self):
        self.assertTrue(self.datos["r8_formula"])
        self.assertEqual(self.datos["niveles_verificados"], 96)
        self.assertEqual(self.datos["cota"], 96)

    def test_soporte_por_nivel(self):
        self.assertTrue(self.datos["soporte_por_nivel"])

    def test_conteo_constante(self):
        self.assertTrue(self.datos["conteo_constante"])

    def test_theta_clase_cero(self):
        self.assertTrue(self.datos["theta_clase_cero"])
        self.assertEqual(cn._sigma3(5), 126)
        self.assertEqual(240 * cn._sigma3(5), 30240)

    def test_identidades_por_nivel(self):
        self.assertTrue(self.datos["identidades"])

    def test_niveles_publicados(self):
        niveles = self.datos["niveles"]
        self.assertEqual(sorted(niveles), ["12", "16", "20", "4", "8"])
        for nombre, fila in niveles.items():
            n = int(nombre)
            self.assertEqual(fila["clases"], 8, nombre)
            self.assertEqual(fila["r8"], _r8(n), nombre)
            if n % 4 == 0:
                self.assertEqual(fila["theta"], 240 * cn._sigma3(n // 4),
                                 nombre)
                self.assertEqual(fila["clase_cero"], fila["theta"], nombre)
                self.assertEqual(fila["r8"],
                                 fila["theta"] + 7 * fila["por_clase"], nombre)

    def test_nivel_20(self):
        fila = self.datos["nivel_20"]
        self.assertEqual(fila["theta"], 30240)
        self.assertEqual(fila["por_clase"], 16128)
        self.assertEqual(fila["total"], 143136)
        self.assertEqual(fila["total"], _r8(20))
        self.assertTrue(fila["identidad"])
        self.assertEqual(7 * fila["por_clase"] + fila["theta"], fila["total"])

    def test_ley(self):
        ley = cn.ley_148()
        self.assertEqual(ley["nombre"], "H_UNI_148")
        self.assertTrue(ley["se_cumple"])
        self.assertEqual(ley["detalle"]["nivel_20"]["total"], 143136)

    # -- bloque ------------------------------------------------------------
    def test_bloque_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"acoplamiento", "reparto", "leyes", "todas", "limites"})
        self.assertEqual(set(self.bloque["leyes"]), {"H_UNI_148"})
        self.assertTrue(self.bloque["todas"])
        ley = self.bloque["leyes"]["H_UNI_148"]
        self.assertTrue(ley["se_cumple"])
        self.assertTrue(ley["sin_float"])
        self.assertTrue(ley["sin_rutas_absolutas"])

    def test_limites(self):
        self.assertEqual(self.bloque["limites"], {
            "clases": 16,
            "subgrupo_orden": 8,
            "cota": 96,
            "puntos_cota": self.datos["puntos_cota"],
            "nivel_20_por_clase": 16128,
            "nivel_20_total": 143136,
            "leyes": 1,
        })

    def test_determinismo(self):
        otra = cn.construir_clases_por_norma()
        self.assertEqual(json_canonico(otra), json_canonico(self.bloque))

    def test_el_bloque_no_expone_el_memo(self):
        copia = copy.deepcopy(self.bloque)
        copia["reparto"]["nivel_20"]["total"] = 0
        self.assertEqual(cn.datos_clases()["nivel_20"]["total"], 143136)

    def test_sin_float_ni_rutas(self):
        from puente_unificado.exacto import contiene_float, contiene_ruta_absoluta
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    # -- verificador -------------------------------------------------------
    def test_estructura_del_verificador(self):
        from puente_unificado.verificador import _estructura_cn
        comprobaciones = _estructura_cn(self.bloque)
        self.assertTrue(comprobaciones)
        fallidas = [c for c in comprobaciones if not c["se_cumple"]]
        self.assertEqual(fallidas, [])

    def test_mutacion_acoplamiento_detectada(self):
        from puente_unificado.verificador import _estructura_cn
        mutado = copy.deepcopy(self.bloque)
        mutado["acoplamiento"]["acoplamiento"] = False
        self.assertFalse(all(c["se_cumple"] for c in _estructura_cn(mutado)))

    def test_mutacion_nivel_20_detectada(self):
        from puente_unificado.verificador import _estructura_cn
        mutado = copy.deepcopy(self.bloque)
        mutado["reparto"]["nivel_20"]["total"] = 0
        self.assertFalse(all(c["se_cumple"] for c in _estructura_cn(mutado)))

    def test_mutacion_soporte_detectada(self):
        from puente_unificado.verificador import _estructura_cn
        mutado = copy.deepcopy(self.bloque)
        mutado["reparto"]["soporte_por_nivel"] = False
        self.assertFalse(all(c["se_cumple"] for c in _estructura_cn(mutado)))


if __name__ == "__main__":
    unittest.main()
