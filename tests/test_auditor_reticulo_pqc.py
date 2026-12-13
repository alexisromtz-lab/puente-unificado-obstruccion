"""Pruebas del auditor PQC y de las hipótesis ``H_PQC_1``/``H_PQC_2``/``H_PQC_3``.

Cubre el presupuesto de acarreos encadenados: ``k_max`` exacto por ancho y la
cota del desfase de encadenamiento, ``desfase(k) = bits(k*C) - bits(C) -
floor(log2 k)`` en ``{0, 1}`` con ``desfase = 0`` en potencias de dos; la
matriz ``dominio x residuo`` (coeficientes/basecase, centrado/perezoso) y el
paquete B2B determinista.  Todo en aritmética entera exacta, sin dependencias
externas.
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


class PresupuestoTest(unittest.TestCase):
    """``H_PQC_2``: dominio x residuo con cotas exactas ``m*b^2``."""

    @staticmethod
    def _presupuestos():
        _, margenes = aud.auditar([dict(p) for p in aud.PRESETS])
        return {n: m["presupuesto"] for n, m in margenes.items()}

    def test_cuatro_cuadrantes(self):
        pr = self._presupuestos()["ML-KEM-1024"]
        self.assertEqual(sorted(pr["cuadrantes"]),
                         ["coeficientes/centrado", "coeficientes/perezoso",
                          "ntt_basecase/centrado", "ntt_basecase/perezoso"])
        self.assertEqual(pr["dominios"], {"coeficientes": 256,
                                         "ntt_basecase": 3})
        self.assertEqual(pr["residuos"], {"centrado": 1664,
                                          "perezoso": 3329})

    def test_perezoso_hunde_el_dominio_de_coeficientes(self):
        """En ``int32`` y coeficientes, el residuo perezoso no admite k = 1."""
        pr = self._presupuestos()["ML-KEM-1024"]
        centrado = pr["cuadrantes"]["coeficientes/centrado"]
        perezoso = pr["cuadrantes"]["coeficientes/perezoso"]
        self.assertEqual(centrado["k_max_con_signo"]["int32"], 3)
        self.assertTrue(centrado["acumulable"])
        self.assertEqual(perezoso["k_max_con_signo"]["int32"], 0)
        self.assertFalse(perezoso["acumulable"])
        self.assertIsNone(perezoso["ahorro_maximo"])
        self.assertIsNone(perezoso["reducciones_una_multiplicacion"])
        self.assertEqual(perezoso["cota"], 256 * 3329 ** 2)
        self.assertEqual(centrado["cota"], 256 * 1664 ** 2)

    def test_basecase_es_el_cuadrante_de_referencia(self):
        pr = self._presupuestos()["ML-KEM-1024"]
        base = pr["cuadrantes"]["ntt_basecase/perezoso"]
        self.assertTrue(base["es_cuadrante_de_referencia"])
        self.assertEqual(base["k_max_con_signo"]["int32"], 64)
        self.assertEqual(base["reducciones_una_multiplicacion"], 1)
        self.assertEqual(base["ahorro_una_multiplicacion"], [2, 3])

    def test_perezoso_cuesta_exactamente_dos_bits(self):
        """``q = 2b+1`` con ``q^2 < 4.01*b^2``: costo de 2 bits en los 3 q."""
        for nombre, pr in self._presupuestos().items():
            if not pr["aplica"]:
                continue
            self.assertEqual(pr["coste_perezoso_bits"], 2, nombre)
            for dominio in ("coeficientes", "ntt_basecase"):
                centrado = pr["cuadrantes"][dominio + "/centrado"]
                perezoso = pr["cuadrantes"][dominio + "/perezoso"]
                self.assertEqual(perezoso["bits"] - centrado["bits"], 2)
                for ancho in aud.ANCHOS:
                    self.assertGreaterEqual(
                        centrado["k_max_con_signo"][ancho],
                        perezoso["k_max_con_signo"][ancho])

    def test_m_maximo_int32_perezoso_excluye_el_dominio_completo(self):
        """``m_max = floor((2^31-1)/q^2) = 193 < n = 256`` en ML-KEM."""
        presupuestos = self._presupuestos()
        self.assertEqual(presupuestos["ML-KEM-512"]["m_maximo_int32_perezoso"],
                         193)
        self.assertLess(presupuestos["ML-KEM-512"]["m_maximo_int32_perezoso"],
                        presupuestos["ML-KEM-512"]["dominios"]["coeficientes"])
        self.assertGreater(
            presupuestos["ML-KEM-512"]["m_maximo_int64_perezoso"], 256)

    def test_ml_dsa_no_cabe_en_int32_en_ningun_cuadrante(self):
        pr = self._presupuestos()["ML-DSA-44"]
        for clave, c in pr["cuadrantes"].items():
            self.assertEqual(c["k_max_con_signo"]["int32"], 0, clave)
            self.assertTrue(c["acumulable"], clave)  # int64 declarado cabe
            self.assertGreater(c["k_max_con_signo"]["int64"], 0, clave)

    def test_frontera_exacta_por_envolvente(self):
        """``k_max`` cabe y ``k_max+1`` desborda en complemento a dos."""
        for nombre, pr in self._presupuestos().items():
            if not pr["aplica"]:
                continue
            for clave, c in pr["cuadrantes"].items():
                for ancho, f in c["frontera"].items():
                    if f["k_max"] < 1:
                        continue
                    self.assertTrue(f["cabe_en_k_max"], (nombre, clave))
                    self.assertTrue(f["exacta"], (nombre, clave, ancho))
                    self.assertNotEqual(f["envolvente_en_k_max_mas_1"],
                                        (f["k_max"] + 1) * c["cota"])

    def test_falcon_no_tiene_presupuesto_de_acumulacion(self):
        pr = self._presupuestos()["Falcon-512"]
        self.assertFalse(pr["aplica"])
        self.assertIn("FFT", pr["motivo"])

    def test_cota_l2_de_falcon_es_exacta(self):
        hallazgos, _ = aud.auditar([dict(p) for p in aud.PRESETS])
        ids = {h["id"] for h in hallazgos if h["familia"] == "Falcon"}
        for nombre in ("Falcon-512", "Falcon-1024"):
            self.assertIn(nombre + "/beta2_bajo_caja_centrada", ids)
            self.assertIn(nombre + "/cuadrado_cabe_en_int32", ids)
            self.assertIn(nombre + "/suma_cabe_en_int64", ids)
        malos = [h for h in hallazgos
                 if h["familia"] == "Falcon" and not h["se_cumple"]]
        self.assertEqual(malos, [])


class InformePaqueteTest(unittest.TestCase):
    """Informe Markdown y paquete B2B: determinismo y fail-closed."""

    @staticmethod
    def _recibo():
        return aud.construir_recibo([dict(p) for p in aud.PRESETS],
                                    "presets-nist")

    def test_informe_determinista_y_con_el_sello(self):
        recibo = self._recibo()
        uno = aud.informe_markdown(recibo)
        dos = aud.informe_markdown(copy.deepcopy(recibo))
        self.assertEqual(uno, dos)
        self.assertIn(recibo["sha256"], uno)
        self.assertIn("H_PQC_2", uno)
        self.assertIn("Límite del sello", uno)
        self.assertNotIn("NaN", uno)

    def test_paquete_emite_y_verifica(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            manifiesto = aud.emitir_paquete(tmp, self._recibo())
            self.assertEqual(manifiesto["estado"], "VERIFICADO")
            self.assertEqual(
                sorted(a["ruta"] for a in manifiesto["archivos"]),
                ["AUDITORIA_PQC.json", "INFORME_AUDITORIA_PQC.md"])
            ok, motivos = aud.verificar_paquete(tmp)
            self.assertTrue(ok, motivos)

    def test_paquete_detecta_manipulacion_del_informe(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            aud.emitir_paquete(tmp, self._recibo())
            ruta = os.path.join(tmp, aud.INFORME_POR_DEFECTO)
            with open(ruta, "r", encoding="utf-8") as fh:
                texto = fh.read()
            with open(ruta, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(texto + "\nmanipulado\n")
            ok, motivos = aud.verificar_paquete(tmp)
            self.assertFalse(ok)
            self.assertTrue(any("INFORME" in m or "sha256" in m
                                for m in motivos), motivos)

    def test_paquete_detecta_archivo_ausente(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            aud.emitir_paquete(tmp, self._recibo())
            os.unlink(os.path.join(tmp, "AUDITORIA_PQC.json"))
            ok, motivos = aud.verificar_paquete(tmp)
            self.assertFalse(ok)
            self.assertTrue(motivos)

    def test_informe_md_aborta_si_el_recibo_fue_alterado(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "r.json")
            recibo = self._recibo()
            recibo["resumen"]["comprobaciones"] = 1
            with open(ruta, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(aud.json_canonico(recibo) + "\n")
            md = os.path.join(tmp, "i.md")
            rc = aud.main(["--salida", ruta, "--informe-md", md])
            self.assertEqual(rc, 1)
            self.assertFalse(os.path.exists(md))

    def test_informe_md_se_emite_desde_un_recibo_intacto(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "r.json")
            self.assertEqual(aud.main(["--salida", ruta]), 0)
            md = os.path.join(tmp, "i.md")
            self.assertEqual(aud.main(["--salida", ruta, "--informe-md", md]),
                             0)
            self.assertTrue(os.path.exists(md))

    def test_paquete_no_se_emite_si_falta_un_parametro(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            esquema = dict(aud.PRESETS[3])
            del esquema["beta"]
            manifiesto = os.path.join(tmp, "m.json")
            with open(manifiesto, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(aud.json_canonico({"esquemas": [esquema]}) + "\n")
            rc = aud.main(["--entrada", manifiesto,
                           "--salida", os.path.join(tmp, "r.json"),
                           "--paquete-b2b", os.path.join(tmp, "pkg")])
            self.assertEqual(rc, 2)
            self.assertFalse(os.path.exists(os.path.join(tmp, "pkg")))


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

    def test_presupuesto_entra_en_el_sello(self):
        """La matriz ``H_PQC_2`` queda cubierta por el sha256 del recibo."""
        recibo = aud.construir_recibo([dict(p) for p in aud.PRESETS],
                                      "presets-nist")
        manipulado = copy.deepcopy(recibo)
        cuadrante = (manipulado["entrada"]["margenes"]["ML-KEM-1024"]
                     ["presupuesto"]["cuadrantes"]["coeficientes/perezoso"])
        cuadrante["k_max_con_signo"]["int32"] = 3
        ok, motivos = aud.verificar_recibo(manipulado)
        self.assertFalse(ok)
        self.assertTrue(motivos)

    def test_parametro_ausente_es_indeterminado(self):
        esquema = dict(aud.PRESETS[3])
        del esquema["beta"]
        recibo = aud.construir_recibo([esquema], "prueba")
        self.assertEqual(recibo["resumen"]["estado"], "INDETERMINADO")
        self.assertEqual(aud._codigo(recibo["resumen"], False), 2)


class AnilloTest(unittest.TestCase):
    """``H_PQC_3``: factorización de ``X^n+1`` sobre ``F_q`` y NTT."""

    @staticmethod
    def _anillos():
        _, margenes = aud.auditar([dict(p) for p in aud.PRESETS])
        return {n: m["anillo"] for n, m in margenes.items()}

    def test_utilidades_exactas(self):
        self.assertEqual(aud._phi(512), 256)
        self.assertEqual(aud._phi(2048), 1024)
        self.assertEqual(aud._orden_mod(3329, 512), 2)
        self.assertEqual(aud._orden_mod(8380417, 512), 1)
        self.assertEqual(aud._orden_mod(12289, 2048), 1)

    def test_ml_kem_ntt_incompleta(self):
        """``ord_512(3329)=2``: 128 factores cuadráticos, sin raíz 512-ésima."""
        a = self._anillos()["ML-KEM-512"]
        self.assertTrue(a["aplica"])
        self.assertEqual(a["orden_2n"], 2)
        self.assertEqual(a["phi_2n"], 256)
        self.assertEqual(a["factores"], 128)
        self.assertEqual(a["grado"], 2)
        self.assertFalse(a["raiz_primitiva_2n"])
        self.assertFalse(a["ntt_completa"])
        self.assertEqual(a["gcd_xq"], 0)
        self.assertEqual(a["gcd_xq2"], 256)

    def test_ml_dsa_ntt_completa(self):
        """``q = 1 (mod 512)``: 256 factores lineales y raíz primitiva."""
        a = self._anillos()["ML-DSA-44"]
        self.assertEqual(a["orden_2n"], 1)
        self.assertEqual(a["factores"], 256)
        self.assertEqual(a["grado"], 1)
        self.assertTrue(a["raiz_primitiva_2n"])
        self.assertTrue(a["ntt_completa"])
        self.assertEqual(a["gcd_xq"], 256)
        self.assertEqual(a["gcd_xq2"], 256)

    def test_falcon_ntt_completa(self):
        anillos = self._anillos()
        for nombre, n in (("Falcon-512", 512), ("Falcon-1024", 1024)):
            a = anillos[nombre]
            self.assertEqual(a["n"], n)
            self.assertEqual(a["orden_2n"], 1)
            self.assertEqual(a["factores"], n)
            self.assertEqual(a["grado"], 1)
            self.assertTrue(a["ntt_completa"])
            self.assertEqual(a["gcd_xq"], n)

    def test_orden_divide_phi_y_reparte_el_grado(self):
        for nombre, a in self._anillos().items():
            self.assertEqual(a["phi_2n"] % a["orden_2n"], 0, nombre)
            self.assertEqual(a["factores"] * a["grado"], a["phi_2n"], nombre)
            self.assertEqual(a["factores"] * a["grado"], a["n"], nombre)

    def test_gcd_coherente_con_el_orden(self):
        for nombre, a in self._anillos().items():
            esperado1 = a["n"] if a["orden_2n"] == 1 else 0
            esperado2 = a["n"] if a["orden_2n"] in (1, 2) else 0
            self.assertEqual(a["gcd_xq"], esperado1, nombre)
            self.assertEqual(a["gcd_xq2"], esperado2, nombre)

    def test_anillo_entra_en_el_sello(self):
        recibo = aud.construir_recibo([dict(p) for p in aud.PRESETS],
                                      "presets-nist")
        manipulado = copy.deepcopy(recibo)
        anillo = manipulado["entrada"]["margenes"]["ML-KEM-512"]["anillo"]
        anillo["factores"] = 64
        ok, motivos = aud.verificar_recibo(manipulado)
        self.assertFalse(ok)
        self.assertTrue(motivos)

    def test_q_no_primo_es_indeterminado(self):
        esquema = dict(aud.PRESETS[0])
        esquema["q"] = 3327  # 3 * 1109
        recibo = aud.construir_recibo([esquema], "prueba")
        self.assertEqual(recibo["resumen"]["estado"], "INDETERMINADO")
        self.assertEqual(aud._codigo(recibo["resumen"], False), 2)
        ids = {h["id"] for h in recibo["hallazgos"] if not h["se_cumple"]}
        self.assertIn("ML-KEM-512/anillo_q_primo", ids)

    def test_n_no_potencia_de_dos_es_indeterminado(self):
        esquema = dict(aud.PRESETS[0])
        esquema["n"] = 255
        recibo = aud.construir_recibo([esquema], "prueba")
        self.assertEqual(recibo["resumen"]["estado"], "INDETERMINADO")
        self.assertEqual(aud._codigo(recibo["resumen"], False), 2)
        ids = {h["id"] for h in recibo["hallazgos"] if not h["se_cumple"]}
        self.assertIn("ML-KEM-512/anillo_n_potencia_de_dos", ids)


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
