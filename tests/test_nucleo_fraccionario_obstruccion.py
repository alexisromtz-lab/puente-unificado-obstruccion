"""Pruebas del nucleo fraccionario de obstruccion y sus certificados (v0.16.0)."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import (  # noqa: E402
    __version__,
    nucleo_fraccionario_obstruccion as nfo,
)
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
    sellar,
    verificar_sello,
)
from puente_unificado.recibo import construir_recibo  # noqa: E402
from puente_unificado.verificador import (  # noqa: E402
    verificar,
    verificar_estructura,
)

CLAVE = "nucleo_fraccionario_obstruccion"

_CACHE = {}


def _cache():
    """Construye una sola vez el bloque y el recibo para todas las clases."""
    if not _CACHE:
        _CACHE["propios"] = nfo.testigos_propios()
        _CACHE["bloque"] = nfo.construir_nucleo_fraccionario_obstruccion()
        _CACHE["recibo"] = construir_recibo()
    return _CACHE


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cache = _cache()
        cls.propios = cache["propios"]
        cls.bloque = cache["bloque"]
        cls.recibo = cache["recibo"]

    def datos(self, nombre):
        n, caras, facetas = self.propios[nombre]
        return nfo.analizar(nombre, n, caras, facetas)


class PruebasJuego(Base):
    def test_v_es_indicador_de_inconsistencia(self):
        n, caras, _ = self.propios["ciclo_3_frustrado"]
        juego = nfo.juego_inconsistencia(n, caras)
        self.assertEqual(juego["jugadores"], n)
        for S, v in juego["tabla"].items():
            self.assertEqual(v, 0 if S in caras else 1)

    def test_vacio_consistente_y_total_inconsistente(self):
        n, caras, _ = self.propios["ciclo_3_frustrado"]
        tabla = nfo.juego_inconsistencia(n, caras)["tabla"]
        self.assertEqual(tabla[0], 0)
        self.assertEqual(tabla[(1 << n) - 1], 1)

    def test_simplex_completo_no_aplica(self):
        self.assertFalse(nfo.analizar("completo", 3, {0, 1, 2, 3, 4, 5, 6, 7})
                         ["aplica"])

    def test_siete_testigos_propios(self):
        self.assertEqual(
            set(self.propios),
            {"ciclo_3_frustrado", "esfera_2", "hipergrafo_ternario",
             "c3_join_c3", "dos_triangulos", "rp2", "toro_7"})


class PruebasIdentidad(Base):
    def test_c3_tau_uno_y_eps_cero(self):
        datos = self.datos("ciclo_3_frustrado")
        self.assertEqual(datos["minimales_no_caras"], [7])
        self.assertEqual(datos["tau"], "1")
        self.assertEqual(datos["eps"], "0")
        self.assertEqual(datos["jugadores_veto"], [0, 1, 2])

    def test_esfera_tau_uno_y_eps_cero(self):
        datos = self.datos("esfera_2")
        self.assertEqual(datos["tau"], "1")
        self.assertEqual(datos["eps"], "0")

    def test_rp2_tau_dos(self):
        datos = self.datos("rp2")
        self.assertEqual(datos["tau"], "2")
        self.assertEqual(datos["eps"], "1/2")

    def test_toro_tau_siete_tercios(self):
        datos = self.datos("toro_7")
        self.assertEqual(datos["tau"], "7/3")
        self.assertEqual(datos["eps"], "4/7")

    def test_dos_triangulos_repartido(self):
        datos = self.datos("dos_triangulos")
        self.assertEqual(datos["minimales_no_caras"], [7, 56])
        self.assertEqual(datos["tau"], "2")
        self.assertEqual(datos["eps"], "1/2")

    def test_esqueletos_n4(self):
        esperado = {0: Fraction(1, 2), 1: Fraction(1, 4), 2: Fraction(0)}
        for k, valor in esperado.items():
            datos = nfo.analizar("esq", 4, nfo._esqueleto(4, k))
            self.assertEqual(Fraction(datos["eps"]), valor)
            self.assertEqual(Fraction(datos["tau"]), Fraction(4, k + 2))

    def test_veintisiete_esqueletos(self):
        esqueletos = self.bloque["esqueletos"]
        self.assertEqual(len(esqueletos), 27)
        self.assertTrue(all(e["se_cumple"] for e in esqueletos))


class PruebasCertificados(Base):
    def test_x_suma_uno_y_es_no_negativo(self):
        for nombre in self.propios:
            datos = self.datos(nombre)
            x = [Fraction(v) for v in datos["x"]]
            self.assertEqual(sum(x), 1, nombre)
            self.assertTrue(all(v >= 0 for v in x), nombre)

    def test_z_es_empaquetamiento_con_carga_uno(self):
        for nombre in self.propios:
            datos = self.datos(nombre)
            z = {int(k): Fraction(v) for k, v in datos["z"].items()}
            n = datos["vertices"]
            for i in range(n):
                carga = sum(z[M] for M in z if (M >> i) & 1)
                self.assertLessEqual(carga, 1, (nombre, i))
            self.assertEqual(sum(z.values()), Fraction(datos["tau"]))

    def test_dualidad_fuerte_producto_uno(self):
        for nombre in self.propios:
            datos = self.datos(nombre)
            self.assertEqual(datos["producto"], "1", nombre)
            self.assertEqual(Fraction(datos["min_exceso"]),
                             Fraction(1, 1) / Fraction(datos["tau"]))

    def test_identidad_y_formula(self):
        for nombre in self.propios:
            datos = self.datos(nombre)
            self.assertEqual(Fraction(datos["eps"]), Fraction(datos["eps_formula"]))
            self.assertEqual(
                Fraction(datos["eps"]),
                Fraction(1) - Fraction(1, 1) / Fraction(datos["tau"]))


class PruebasVeto(Base):
    def test_veto_equivale_a_eps_cero(self):
        for nombre in self.propios:
            datos = self.datos(nombre)
            self.assertTrue(datos["veto_ok"], nombre)
            self.assertEqual(Fraction(datos["eps"]) == 0,
                             bool(datos["jugadores_veto"]), nombre)
            self.assertEqual(Fraction(datos["tau"]) == 1,
                             bool(datos["jugadores_veto"]), nombre)

    def test_c3_veto_total(self):
        datos = self.datos("ciclo_3_frustrado")
        self.assertEqual(datos["jugadores_veto"], [0, 1, 2])
        self.assertEqual(datos["interseccion"], 7)

    def test_rp2_sin_veto(self):
        datos = self.datos("rp2")
        self.assertEqual(datos["jugadores_veto"], [])
        self.assertEqual(datos["interseccion"], 0)


class PruebasReparacion(Base):
    def test_contraste_c3(self):
        contraste = self.bloque["contraste_c3"]
        self.assertEqual(contraste["eps_juego_capacidad"], "1/3")
        self.assertEqual(contraste["eps_juego_canonico"], "0")
        self.assertFalse(contraste["coinciden"])
        self.assertTrue(contraste["se_cumple"])

    def test_reparacion_dos_triangulos(self):
        casos = self.bloque["reparaciones"]["dos_triangulos"]["casos"]
        self.assertEqual(len(casos), 2)
        for caso in casos:
            self.assertEqual(caso["eps_antes"], "1/2")
            self.assertEqual(caso["eps_despues"], "2/5")
            self.assertEqual(caso["tau_despues"], "5/3")
            self.assertEqual(caso["dof_antes"], 1)
            self.assertEqual(caso["dof_despues"], 2)
            self.assertTrue(caso["monotono"])
            self.assertTrue(caso["despues"]["se_cumple"])

    def test_todas_las_reparaciones_monotonas(self):
        self.assertTrue(self.bloque["leyes"]["H_UNI_66"]["se_cumple"])
        for nombre, rep in self.bloque["reparaciones"].items():
            self.assertTrue(rep["se_cumple"], nombre)
            for caso in rep["casos"]:
                self.assertLessEqual(Fraction(caso["eps_despues"]),
                                     Fraction(caso["eps_antes"]), nombre)
                self.assertLessEqual(Fraction(caso["tau_despues"]),
                                     Fraction(caso["tau_antes"]), nombre)


class PruebasAuditoria(Base):
    def test_exhaustiva_n5(self):
        auditoria = nfo.auditoria_exhaustiva(5)
        self.assertTrue(auditoria["se_cumple"])
        self.assertEqual(auditoria["propios"], 7767)
        self.assertEqual(
            [(f["n"], f["propios"], f["fallos"])
             for f in auditoria["por_n"]],
            [(2, 4, 0), (3, 18, 0), (4, 166, 0), (5, 7579, 0)])

    def test_monotona_n4(self):
        monotona = nfo.auditoria_monotona(4)
        self.assertTrue(monotona["se_cumple"])
        self.assertEqual(monotona["sube"], 0)
        self.assertEqual(monotona["reparaciones"], 486)


class PruebasBloque(Base):
    def test_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"testigos", "esqueletos", "contraste_c3", "reparaciones",
             "auditoria_exhaustiva", "leyes", "todas", "limites", "lectura"})

    def test_leyes_cinco(self):
        leyes = self.bloque["leyes"]
        for nombre in ("H_UNI_63", "H_UNI_64", "H_UNI_65", "H_UNI_66",
                       "H_UNI_67"):
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
        self.assertTrue(leyes["todas"])
        self.assertTrue(self.bloque["todas"])

    def test_determinista(self):
        self.assertEqual(
            json_canonico(self.bloque),
            json_canonico(nfo.construir_nucleo_fraccionario_obstruccion()))

    def test_sin_float(self):
        self.assertFalse(contiene_float(self.bloque))

    def test_sin_rutas_absolutas(self):
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_auditoria_en_bloque(self):
        auditoria = self.bloque["auditoria_exhaustiva"]
        self.assertEqual(auditoria["propios"], 188)
        self.assertEqual(
            [(f["n"], f["propios"], f["fallos"]) for f in auditoria["por_n"]],
            [(2, 4, 0), (3, 18, 0), (4, 166, 0)])

    def test_recibo_contiene_bloque(self):
        self.assertIn(CLAVE, self.recibo)
        self.assertEqual(self.recibo["version"], "0.26.0")
        self.assertTrue(self.recibo[CLAVE]["todas"])


class PruebasMutacion(Base):
    def _mutado(self, funcion, recalcular=False):
        recibo = json.loads(json_canonico(self.recibo))
        funcion(recibo[CLAVE])
        mutado = sellar(recibo)
        self.assertTrue(verificar_sello(mutado))
        resultado = verificar(mutado, recalcular=recalcular)
        self.assertFalse(resultado["ok"])
        self.assertFalse(resultado["estructura"]["ok"])
        return mutado

    def test_mutacion_x_resellada_falla(self):
        self._mutado(lambda b: b["testigos"]["toro_7"]["x"].__setitem__(0, "1/2"))

    def test_mutacion_x_recomputo_falla(self):
        self._mutado(
            lambda b: b["testigos"]["toro_7"]["x"].__setitem__(0, "1/2"),
            recalcular=True)

    def test_mutacion_z_resellada_falla(self):
        self._mutado(lambda b: b["testigos"]["rp2"]["z"].__setitem__("13", "1"))

    def test_mutacion_tau_resellada_falla(self):
        self._mutado(lambda b: b["testigos"]["dos_triangulos"].__setitem__(
            "tau", "3"))

    def test_mutacion_reparacion_resellada_falla(self):
        self._mutado(lambda b: b["reparaciones"]["toro_7"]["casos"][0][
            "despues"].__setitem__("eps", "0"))

    def test_autonomo_rechaza_testigo_mutado(self):
        mutado = self._mutado(
            lambda b: b["testigos"]["toro_7"]["x"].__setitem__(0, "1"),
            recalcular=False)
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "recibo.json")
            with open(ruta, "w", encoding="utf-8") as fh:
                fh.write(json_canonico(mutado) + "\n")
            proceso = subprocess.run(
                [sys.executable, "-B",
                 os.path.join(RAIZ, "verificar_unificacion_autonomo.py"),
                 ruta],
                capture_output=True, text=True)
            self.assertEqual(proceso.returncode, 1, proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.26.0")


if __name__ == "__main__":
    unittest.main()
