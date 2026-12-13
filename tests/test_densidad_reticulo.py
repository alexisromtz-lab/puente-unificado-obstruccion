"""Pruebas exactas de ``densidad_reticulo`` (preparación ``v0.45.0``).

Fijan la convención covolumen vs. ``det(Gram)``, la densidad de centro de
``L``, ``L**3``, ``Lambda`` y Leech, la dirección de los índices del pegado y
el contraejemplo de la métrica ingenua que produce ``4`` para ``Lambda``.
"""

from __future__ import annotations

import os
import sys
import unittest
from fractions import Fraction

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import densidad_reticulo as dr  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    a_jsonable,
    contiene_float,
    contiene_ruta_absoluta,
)


class ConvencionTest(unittest.TestCase):
    def test_covolumen_no_es_det_gram(self):
        """El ``det`` del corpus es ``V``; ``det(Gram) = V**2``."""
        self.assertEqual(dr.DET_GRAM_L, dr.COVOL_L ** 2)
        self.assertEqual(dr.DET_GRAM_L, 256)
        self.assertEqual(dr.COVOL_L, 16)

    def test_l3_es_2_a_la_12(self):
        self.assertEqual(dr.COVOL_L3, 4096)
        self.assertEqual(dr.COVOL_L3, 2 ** 12)

    def test_lambda_es_2_a_la_22(self):
        self.assertEqual(dr.COVOL_LAMBDA, 2 ** 22)


class CentroDensidadTest(unittest.TestCase):
    def test_e8_estandar_y_escalado_coinciden(self):
        """``delta_c`` no es invariante de escala: E8 y ``sqrt(2)E8`` dan 1/16."""
        self.assertEqual(dr.centro_densidad(8, 2, 1), Fraction(1, 16))
        self.assertEqual(dr.centro_densidad(8, 4, 16), Fraction(1, 16))
        self.assertEqual(dr.cota_optima(8), Fraction(1, 16))

    def test_l_es_optimo_en_dimension_8(self):
        ficha = dr.diagnostico_turyn()["L"]
        self.assertEqual(ficha["delta_c"], Fraction(1, 16))
        self.assertTrue(ficha["dentro"])
        self.assertTrue(ficha["optimo"])

    def test_l3_en_dimension_24(self):
        ficha = dr.diagnostico_turyn()["L3"]
        self.assertEqual(ficha["delta_c"], Fraction(1, 4096))
        self.assertTrue(ficha["dentro"])
        self.assertFalse(ficha["optimo"])

    def test_lambda_es_valido_y_disperso(self):
        ficha = dr.diagnostico_turyn()["Lambda"]
        self.assertEqual(ficha["delta_c"], Fraction(1, 1024))
        self.assertLess(ficha["delta_c"], 1)
        self.assertTrue(ficha["dentro"])
        self.assertFalse(ficha["optimo"])

    def test_leech_es_optimo_y_satura(self):
        ficha = dr.diagnostico_turyn()["Leech"]
        self.assertEqual(ficha["delta_c"], Fraction(1, 1))
        self.assertTrue(ficha["dentro"])
        self.assertTrue(ficha["optimo"])

    def test_falsador_n8(self):
        """En n=8 sí hay cota exacta: ``(m=6, V=16)`` la viola."""
        self.assertEqual(dr.centro_densidad(8, 6, 16), Fraction(81, 256))
        self.assertFalse(dr.dentro_de_cota(8, 6, 16))

    def test_falsador_n24(self):
        """En n=24 la cota de Leech rechaza ``(m=6, V=1)``."""
        self.assertGreater(dr.centro_densidad(24, 6, 1), 1)
        self.assertFalse(dr.dentro_de_cota(24, 6, 1))

    def test_sin_cota_exacta_no_se_opina(self):
        self.assertIsNone(dr.cota_optima(12))
        self.assertIsNone(dr.dentro_de_cota(12, 4, 1))

    def test_n_impar_o_no_positivo_no_se_aproxima(self):
        for n in (1, 3, 0, -2):
            with self.assertRaises(ValueError):
                dr.centro_densidad(n, 4, 1)

    def test_entradas_no_enteras(self):
        with self.assertRaises(ValueError):
            dr.centro_densidad(8, 4.0, 16)
        with self.assertRaises(ValueError):
            dr.centro_densidad(8, 4, 0)


class DireccionTest(unittest.TestCase):
    def test_lambda_es_subreticulo_de_l3(self):
        self.assertEqual(dr.indice(dr.COVOL_LAMBDA, dr.COVOL_L3), 2 ** 10)

    def test_leech_es_superreticulo_de_l3(self):
        self.assertEqual(dr.indice(dr.COVOL_L3, dr.COVOL_LEECH), 2 ** 12)

    def test_direccion_explicita(self):
        direccion = dr.diagnostico_turyn()["direccion"]
        self.assertIn("superretículo", direccion)
        self.assertIn("2**12", direccion)

    def test_indice_no_entero(self):
        with self.assertRaises(ValueError):
            dr.indice(3, 2)


class MetricaIngenuaTest(unittest.TestCase):
    def test_produce_el_4_de_gemini(self):
        """``m**n/(4**n * V)`` con ``V=2**22`` da 4: no es una densidad."""
        valor = dr.metrica_gram_ingenua(24, 8, 2 ** 22)
        self.assertEqual(valor, 4)
        self.assertNotEqual(valor, dr.centro_densidad(24, 8, 2 ** 22))
        self.assertGreater(valor, 1)

    def test_el_error_es_usar_covolumen_en_el_hueco_de_gram(self):
        ficha = dr.diagnostico_turyn()
        self.assertEqual(ficha["metrica_ingenua_Lambda"], 4)
        self.assertEqual(ficha["Lambda"]["delta_c"], Fraction(1, 1024))

    def test_det_gram_real_da_delta_c_al_cuadrado(self):
        """Con ``det(Gram)=V**2`` y sin ``V_n`` se obtiene ``delta_c**2``."""
        delta = dr.centro_densidad(24, 8, dr.COVOL_LAMBDA)
        cuadrado = dr.metrica_gram_ingenua(24, 8, dr.COVOL_LAMBDA ** 2)
        self.assertEqual(cuadrado, delta * delta)
        self.assertLessEqual(cuadrado, 1)


class DensidadCuadradaTest(unittest.TestCase):
    """``delta_c**2 = m**n / (4**n * V**2)`` y falsificador fail-closed."""

    def test_turyn(self):
        self.assertEqual(dr.delta_cuadrado(24, 8, 2 ** 22),
                         Fraction(1, 2 ** 20))
        self.assertEqual(dr.delta_cuadrado(24, 8, 2 ** 11), 4)

    def test_e8_y_d4(self):
        self.assertEqual(dr.delta_cuadrado(8, 2, 1), Fraction(1, 256))
        self.assertEqual(dr.delta_cuadrado(8, 4, 16), Fraction(1, 256))
        self.assertEqual(dr.delta_cuadrado(4, 2, 2), Fraction(1, 64))

    def test_leech_y_l3(self):
        self.assertEqual(dr.delta_cuadrado(24, 4, 1), Fraction(1, 1))
        self.assertEqual(dr.delta_cuadrado(24, 4, 2 ** 12),
                         Fraction(1, 2 ** 24))

    def test_a2_por_gram(self):
        self.assertEqual(dr.delta_cuadrado_gram(2, 2, 3),
                         Fraction(1, 12))

    def test_cotas_exactas(self):
        esperado = {
            1: Fraction(1, 4),
            2: Fraction(1, 12),
            3: Fraction(1, 32),
            4: Fraction(1, 64),
            8: Fraction(1, 256),
            24: Fraction(1, 1),
        }
        for n, cota in esperado.items():
            self.assertEqual(dr.cota_optima_cuadrado(n), cota)
            self.assertEqual(dr.cota_densidad_cuadrado(n), (cota, "exacta"))

    def test_blichfeldt_en_dimension_sin_cota(self):
        self.assertIsNone(dr.cota_optima_cuadrado(12))
        cota, tipo = dr.cota_densidad_cuadrado(12)
        self.assertEqual(tipo, "blichfeldt")
        self.assertIsInstance(cota, Fraction)
        self.assertGreater(cota, 0)
        self.assertLess(cota, 1)

    def test_blichfeldt_acepta_y_rechaza(self):
        self.assertEqual(dr.evaluar_densidad(12, 2, 2 ** 6)["rc"], 0)
        self.assertEqual(dr.evaluar_densidad(12, 4, 1)["rc"], 2)

    def test_tabla(self):
        tabla = dr.tabla_densidades()
        self.assertEqual(len(tabla), 10)
        nombres = [f["nombre"] for f in tabla]
        for nombre in ("D4", "E8", "Leech", "Lambda_Turyn"):
            self.assertIn(nombre, nombres)
        validos = [f for f in tabla
                   if f["nombre"] != "imposible_24_8_2_11"]
        self.assertTrue(all(f["rc"] == 0 and f["cumple"] for f in validos))
        imposible = next(f for f in tabla
                         if f["nombre"] == "imposible_24_8_2_11")
        self.assertEqual(imposible["rc"], 2)
        self.assertFalse(imposible["cumple"])
        self.assertEqual(imposible["delta2"], 4)

    def test_entrada_invalida_rc2(self):
        for args in ((0, 1, 1), (24, 0, 1), (24, 8, 0),
                     (24, True, 1), (24, 8, 1.5)):
            ficha = dr.evaluar_densidad(*args)
            self.assertEqual(ficha["rc"], 2)
            self.assertFalse(ficha["cumple"])
            self.assertIsNone(ficha["delta2"])

    def test_sin_float_tabla(self):
        tabla = dr.tabla_densidades()
        self.assertFalse(contiene_float(tabla))
        self.assertFalse(contiene_ruta_absoluta(tabla))
        self.assertEqual(a_jsonable(tabla), a_jsonable(dr.tabla_densidades()))


class LimpiezaTest(unittest.TestCase):
    def test_sin_float_ni_rutas(self):
        ficha = dr.diagnostico_turyn()
        self.assertFalse(contiene_float(ficha))
        self.assertFalse(contiene_ruta_absoluta(ficha))

    def test_jsonable_y_determinista(self):
        uno = dr.diagnostico_turyn()
        dos = dr.diagnostico_turyn()
        self.assertEqual(uno, dos)
        serial = a_jsonable(uno)
        self.assertEqual(serial, a_jsonable(dos))
        self.assertFalse(contiene_float(serial))


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
