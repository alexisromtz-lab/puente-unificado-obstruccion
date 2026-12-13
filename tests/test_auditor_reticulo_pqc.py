"""Pruebas del auditor PQC y de la hipótesis ``H_UNI_179``.

Cubre el presupuesto de acarreos encadenados: ``k_max`` exacto por ancho y la
cota del desfase de encadenamiento, ``desfase(k) = bits(k*C) - bits(C) -
floor(log2 k)`` en ``{0, 1}`` con ``desfase = 0`` en potencias de dos.  Todo en
aritmética entera exacta, sin dependencias externas.
"""

from __future__ import annotations

import copy
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))
sys.path.insert(0, RAIZ)

import auditar_reticulo_pqc as aud  # noqa: E402


class DesfaseTest(unittest.TestCase):
    def test_desfase_acotado_por_uno(self):
        """``bits(k*C) - bits(C) - floor(log2 k)`` nunca sale de ``{0, 1}``."""
        for cota in (1, 3, 1024, 708837376, 4494807829315584):
            bits_base = cota.bit_length()
            for k in range(1, 513):
                desfase = ((k * cota).bit_length() - bits_base
                           - (k.bit_length() - 1))
                self.assertIn(desfase, (0, 1))

    def test_desfase_nulo_en_potencias_de_dos(self):
        """El coste en bits es exactamente ``log2(k)`` en potencias de dos."""
        for cota in (1, 7, 3329 * 3329, 708837376):
            bits_base = cota.bit_length()
            for k in aud.PROFUNDIDADES:
                self.assertEqual((k * cota).bit_length() - bits_base,
                                 k.bit_length() - 1)

    def test_existe_desfase_uno_fuera_de_potencias(self):
        """El ``1`` es alcanzable: no es un ``0`` disfrazado."""
        cota = 708837376
        bits_base = cota.bit_length()
        desfases = {((k * cota).bit_length() - bits_base - (k.bit_length() - 1))
                    for k in range(1, 257)}
        self.assertEqual(desfases, {0, 1})


class KmaxTest(unittest.TestCase):
    def test_kmax_es_el_cociente_exacto(self):
        """``k_max`` coincide con ``floor(tope / cota)`` con signo y sin signo."""
        for cota in (1, 1024, 708837376, 4494807829315584):
            for ancho in aud.ANCHOS:
                bits = int(ancho[3:])
                self.assertEqual(aud._kmax(cota, ancho, True),
                                 ((1 << (bits - 1)) - 1) // cota)
                self.assertEqual(aud._kmax(cota, ancho, False),
                                 ((1 << bits) - 1) // cota)

    def test_kmax_acota_por_construccion(self):
        """``k_max`` cabe y ``k_max + 1`` no: la frontera es exacta."""
        cota, ancho = 708837376, "int32"
        kmax = aud._kmax(cota, ancho, True)
        self.assertLessEqual(kmax * cota, (1 << 31) - 1)
        self.assertGreater((kmax + 1) * cota, (1 << 31) - 1)

    def test_kmax_nulo_si_no_cabe_una_operacion(self):
        self.assertEqual(aud._kmax(1 << 40, "int16", True), 0)

    def test_ancho_desconocido_no_es_un_numero(self):
        self.assertEqual(aud._kmax(1024, "int128", True), 0)


class PresetsTest(unittest.TestCase):
    def test_ml_kem_1024_int32_no_cabe_sin_reducir(self):
        """Rango ``k = 4`` de ML-KEM-1024 excede el acumulador ``int32``."""
        _, margenes = aud.auditar([dict(p) for p in aud.PRESETS])
        cadena = margenes["ML-KEM-1024"]["cadena"]
        self.assertTrue(cadena["aplica"])
        self.assertEqual(cadena["profundidad_disponible"], 3)
        self.assertEqual(cadena["profundidad_requerida"], 4)
        self.assertFalse(cadena["suficiente_sin_reducir"])
        self.assertEqual(cadena["ahorro_maximo"], [2, 3])

    def test_ml_kem_768_int32_cabe_justo(self):
        _, margenes = aud.auditar([dict(p) for p in aud.PRESETS])
        cadena = margenes["ML-KEM-768"]["cadena"]
        self.assertTrue(cadena["suficiente_sin_reducir"])
        self.assertEqual(cadena["profundidad_disponible"], 3)

    def test_ml_dsa_necesita_int64(self):
        _, margenes = aud.auditar([dict(p) for p in aud.PRESETS])
        cadena = margenes["ML-DSA-44"]["cadena"]
        self.assertEqual(cadena["k_max_con_signo"]["int32"], 0)
        self.assertGreater(cadena["k_max_con_signo"]["int64"],
                           cadena["profundidad_requerida"])
        self.assertTrue(cadena["suficiente_sin_reducir"])

    def test_falcon_no_aplica(self):
        _, margenes = aud.auditar([dict(p) for p in aud.PRESETS])
        cadena = margenes["Falcon-512"]["cadena"]
        self.assertFalse(cadena["aplica"])
        self.assertIn("NTT", cadena["motivo"])

    def test_desfase_cero_en_las_profundidades_auditadas(self):
        _, margenes = aud.auditar([dict(p) for p in aud.PRESETS])
        for nombre, margen in margenes.items():
            cadena = margen["cadena"]
            if not cadena["aplica"]:
                continue
            for k in cadena["profundidades"]:
                self.assertEqual(
                    cadena["por_profundidad"][str(k)]["desfase"], 0,
                    "%s en k=%d" % (nombre, k))


class ReciboTest(unittest.TestCase):
    def test_recibo_determinista_y_verificable(self):
        esquemas = [dict(p) for p in aud.PRESETS]
        uno = aud.construir_recibo(esquemas, "presets-nist")
        dos = aud.construir_recibo(copy.deepcopy(esquemas), "presets-nist")
        self.assertEqual(uno, dos)
        self.assertEqual(uno["resumen"]["estado"], "VERIFICADO")
        ok, motivos = aud.verificar_recibo(copy.deepcopy(uno))
        self.assertTrue(ok, motivos)

    def test_cadena_entra_en_el_sello(self):
        """El diagnóstico de cadena queda cubierto por el sha256 del recibo."""
        esquemas = [dict(p) for p in aud.PRESETS]
        recibo = aud.construir_recibo(esquemas, "presets-nist")
        manipulado = copy.deepcopy(recibo)
        cadena = manipulado["entrada"]["margenes"]["ML-KEM-512"]["cadena"]
        cadena["k_max_con_signo"]["int32"] = 99
        ok, motivos = aud.verificar_recibo(manipulado)
        self.assertFalse(ok)
        self.assertTrue(motivos)

    def test_parametro_ausente_es_indeterminado(self):
        esquema = dict(aud.PRESETS[3])
        del esquema["beta"]
        recibo = aud.construir_recibo([esquema], "prueba")
        self.assertEqual(recibo["resumen"]["estado"], "INDETERMINADO")
        self.assertEqual(aud._codigo(recibo["resumen"], False), 2)


if __name__ == "__main__":
    unittest.main()
