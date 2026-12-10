"""Pruebas de dualidad de Gale y Veronese (``H_UNI_120``-``H_UNI_124``)."""

import json
import os
import subprocess
import sys
import tempfile
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))
sys.path.insert(0, RAIZ)

import verificar_unificacion_autonomo as autonomo  # noqa: E402

from puente_unificado import (  # noqa: E402
    __version__,
    estado_progresivo as epg,
    gale_veronese as gv,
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

CLAVE = "gale_veronese"
LEYES = ("H_UNI_120", "H_UNI_121", "H_UNI_122", "H_UNI_123", "H_UNI_124")
CLAVES = {"fusion", "veronese", "puente", "invariancia", "rango_uno",
          "leyes", "todas", "limites"}

_CACHE = {}


def _cache():
    if not _CACHE:
        recibo = construir_recibo()
        _CACHE["recibo"] = recibo
        _CACHE["bloque"] = recibo[CLAVE]
    return _CACHE


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cache = _cache()
        cls.bloque = cache["bloque"]
        cls.recibo = cache["recibo"]


class PruebasFusion(Base):
    def test_claves(self):
        self.assertEqual(set(self.bloque), CLAVES)

    def test_siete_casos(self):
        self.assertEqual(set(self.bloque["fusion"]),
                         {str(d) for d in range(2, 9)})

    def test_fusion_antipodal(self):
        for d, dato in self.bloque["fusion"].items():
            self.assertTrue(dato["fusion"], d)
            self.assertTrue(dato["soporte_es_union_de_pares"], d)
            self.assertEqual(dato["rango_fusionado"], dato["k"], d)
            self.assertEqual(dato["rango_fusionado"], int(d) - 1, d)
            self.assertTrue(dato["relacion_suma"], d)
            self.assertTrue(dato["relacion_unica"], d)
            self.assertTrue(dato["pares_no_arista"], d)
            self.assertEqual(dato["direcciones_rango_uno"], 0, d)

    def test_dimensiones(self):
        for d, dato in self.bloque["fusion"].items():
            self.assertEqual(dato["vertices"], 2 * int(d))
            self.assertEqual(dato["aristas"], 2 * int(d) * (int(d) - 1))

    def test_caso_cuatro(self):
        dato = self.bloque["fusion"]["4"]
        self.assertEqual(dato["vertices"], 8)
        self.assertEqual(dato["aristas"], 24)
        self.assertEqual(dato["k"], 3)

    def test_recomputo(self):
        self.assertEqual(gv.fusion_antipodal(), self.bloque["fusion"])


class PruebasVeronese(Base):
    def test_siete_casos(self):
        self.assertEqual(set(self.bloque["veronese"]),
                         {"beta_%d" % d for d in range(2, 9)})

    def test_formula_generica(self):
        for d in range(3, 9):
            dato = self.bloque["veronese"]["beta_%d" % d]
            self.assertEqual(dato["rango_phi"], d, d)
            self.assertEqual(dato["rango_phi_esperado"], d, d)
            self.assertEqual(dato["s_veronese"], d * (d - 3) // 2, d)
            self.assertEqual(dato["s_veronese"], dato["s_rigidez"], d)
            self.assertEqual(dato["s_veronese"], dato["formula"], d)
            self.assertEqual(dato["dof"], 0, d)
            self.assertTrue(dato["coincide"], d)
            self.assertTrue(dato["conforme"], d)
            self.assertFalse(dato["excepcion_d2"], d)

    def test_excepcion_dos(self):
        dato = self.bloque["veronese"]["beta_2"]
        self.assertTrue(dato["excepcion_d2"])
        self.assertEqual(dato["rango_phi"], 1)
        self.assertEqual(dato["rango_phi_esperado"], 1)
        self.assertEqual(dato["s_veronese"], 0)
        self.assertEqual(dato["s_rigidez"], 0)
        self.assertEqual(dato["dof"], 1)
        self.assertEqual(dato["formula"], -1)
        self.assertTrue(dato["coincide"])
        self.assertTrue(dato["conforme"])

    def test_valores(self):
        esperado = {2: 0, 3: 0, 4: 2, 5: 5, 6: 9, 7: 14, 8: 20}
        for d, s in esperado.items():
            dato = self.bloque["veronese"]["beta_%d" % d]
            self.assertEqual(dato["s_veronese"], s, d)
            self.assertEqual(dato["s_rigidez"], s, d)

    def test_recomputo(self):
        self.assertEqual(gv.recuento_veronese(), self.bloque["veronese"])


class PruebasPuente(Base):
    def test_seis_casos(self):
        self.assertEqual(set(self.bloque["puente"]),
                         {"beta_3", "beta_4", "beta_5", "beta_6",
                          "dieciseis_celdas", "veinticuatro_celdas"})

    def test_valores(self):
        esperado = {
            "beta_3": (0, 12, 0),
            "beta_4": (2, 22, 0),
            "beta_5": (5, 35, 0),
            "beta_6": (9, 51, 0),
            "dieciseis_celdas": (2, 22, 0),
            "veinticuatro_celdas": (10, 86, 0),
        }
        for nombre, (s, rango, dof) in esperado.items():
            dato = self.bloque["puente"][nombre]
            self.assertEqual(dato["s_veronese"], s, nombre)
            self.assertEqual(dato["s_rigidez"], s, nombre)
            self.assertEqual(dato["rango_rigidez"], rango, nombre)
            self.assertEqual(dato["dof"], dof, nombre)
            self.assertTrue(dato["coincide"], nombre)
            self.assertTrue(dato["conforme"], nombre)

    def test_dimensiones(self):
        self.assertEqual(self.bloque["puente"]["dieciseis_celdas"]
                         ["vertices"], 8)
        self.assertEqual(self.bloque["puente"]["dieciseis_celdas"]
                         ["aristas"], 24)
        self.assertEqual(self.bloque["puente"]["veinticuatro_celdas"]
                         ["vertices"], 24)
        self.assertEqual(self.bloque["puente"]["veinticuatro_celdas"]
                         ["aristas"], 96)

    def test_recomputo(self):
        self.assertEqual(gv.puente_rigidez(), self.bloque["puente"])


class PruebasInvariancia(Base):
    def test_cinco_casos(self):
        self.assertEqual(set(self.bloque["invariancia"]),
                         {"beta_3", "beta_4", "beta_5", "beta_6",
                          "veinticuatro_celdas"})

    def test_invariante(self):
        for nombre, dato in self.bloque["invariancia"].items():
            self.assertTrue(dato["invariante"], nombre)
            self.assertTrue(dato["cambio_no_trivial"], nombre)
            self.assertEqual(dato["rango_phi"], dato["rango_phi_cambio"],
                             nombre)
            self.assertEqual(dato["s"], dato["s_cambio"], nombre)

    def test_veinticuatro(self):
        dato = self.bloque["invariancia"]["veinticuatro_celdas"]
        self.assertEqual(dato["k"], 19)
        self.assertEqual(dato["rango_phi"], 180)
        self.assertEqual(dato["s"], 10)

    def test_recomputo(self):
        self.assertEqual(gv.invariancia_gale(),
                         self.bloque["invariancia"])


class PruebasRangoUno(Base):
    def test_siete_casos(self):
        self.assertEqual(set(self.bloque["rango_uno"]),
                         {"beta_%d" % d for d in range(3, 9)}
                         | {"veinticuatro_celdas"})

    def test_beta_clique(self):
        for d in range(3, 9):
            dato = self.bloque["rango_uno"]["beta_%d" % d]
            self.assertEqual(dato["clique_maximo"], d, d)
            self.assertEqual(dato["cota"], d, d)
            self.assertTrue(dato["pares_antipodales_no_arista"], d)
            self.assertTrue(dato["clique_alcanza_cota"], d)
            self.assertFalse(dato["dependencia_en_cliques"], d)
            self.assertEqual(dato["direcciones_rango_uno"], 0, d)

    def test_veinticuatro(self):
        dato = self.bloque["rango_uno"]["veinticuatro_celdas"]
        self.assertEqual(dato["vertices"], 24)
        self.assertEqual(dato["clique_maximo"], 3)
        self.assertEqual(dato["cota"], 5)
        self.assertFalse(dato["dependencia_en_cliques"])
        self.assertEqual(dato["direcciones_rango_uno"], 0)

    def test_recomputo(self):
        self.assertEqual(gv.ausencia_rango_uno(),
                         self.bloque["rango_uno"])


class PruebasLeyes(Base):
    def test_claves(self):
        self.assertEqual(set(self.bloque["leyes"]), set(LEYES))

    def test_se_cumplen(self):
        for nombre in LEYES:
            ley = self.bloque["leyes"][nombre]
            self.assertEqual(ley["nombre"], nombre)
            self.assertTrue(ley["se_cumple"], nombre)
            self.assertTrue(ley["enunciado"], nombre)

    def test_recomputo_leyes(self):
        self.assertEqual(self.bloque["leyes"]["H_UNI_120"]["detalle"],
                         self.bloque["fusion"])
        self.assertEqual(self.bloque["leyes"]["H_UNI_121"]["detalle"],
                         self.bloque["veronese"])
        self.assertEqual(self.bloque["leyes"]["H_UNI_122"]["detalle"],
                         self.bloque["puente"])
        self.assertEqual(self.bloque["leyes"]["H_UNI_123"]["invariancia"],
                         self.bloque["invariancia"])
        self.assertEqual(self.bloque["leyes"]["H_UNI_123"]["rango_uno"],
                         self.bloque["rango_uno"])

    def test_cierre(self):
        cierre = self.bloque["leyes"]["H_UNI_124"]
        self.assertTrue(cierre["sin_float"])
        self.assertTrue(cierre["sin_rutas_absolutas"])
        self.assertTrue(cierre["leyes_ok"])
        self.assertTrue(cierre["determinista"])
        self.assertEqual(cierre["indice_progresivo"],
                         "ESTADO_PROGRESIVO_PUENTE.json")

    def test_conjetura_600(self):
        conjetura = self.bloque["leyes"]["H_UNI_124"][
            "conjeturas_abiertas"]
        self.assertEqual(conjetura, [{
            "nombre": "600-celdas",
            "s_conjeturado": 250,
            "evidencia": "rango R mod 11 = 470; no certifica el rango Q",
            "adoptada": False,
        }])

    def test_todas_y_limites(self):
        self.assertTrue(self.bloque["todas"])
        self.assertEqual(self.bloque["limites"], {
            "casos_fusion": 7, "casos_veronese": 7, "casos_puente": 6,
            "casos_invariancia": 5, "casos_rango_uno": 7,
            "s_dieciseis_celdas": 2, "s_veinticuatro_celdas": 10,
            "clique_veinticuatro_celdas": 3, "leyes": 5})

    def test_aritmetica_exacta(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))


class PruebasRecibo(Base):
    def test_bloque_registrado(self):
        self.assertIn(CLAVE, self.recibo)
        self.assertEqual(json_canonico(self.recibo[CLAVE]),
                         json_canonico(self.bloque))
        self.assertEqual(self.recibo["version"], "0.30.0")

    def test_sello(self):
        self.assertTrue(verificar_sello(self.recibo))

    def test_estructura(self):
        resultado = verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("gv_presente", "gv_claves", "gv_fusion",
                          "gv_veronese", "gv_puente", "gv_invariancia",
                          "gv_rango_uno", "gv_leyes", "gv_cierre",
                          "gv_limites", "gv_todas"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        datos = autonomo._gv_datos()
        for clave in ("fusion", "veronese", "puente", "invariancia",
                      "rango_uno", "limites"):
            self.assertEqual(datos[clave], self.bloque[clave], clave)

    def test_autonomo_comprobaciones(self):
        # ``construir_recibo`` conserva ``Fraction`` en memoria; el
        # verificador autonomo consume la forma JSON canonica.
        recibo = json.loads(json_canonico(self.recibo))
        comprobaciones = autonomo.verificar(recibo)
        nombres = {nombre for nombre, _, _ in comprobaciones}
        for requerido in ("gv_presente", "gv_claves", "gv_fusion",
                          "gv_veronese", "gv_puente", "gv_invariancia",
                          "gv_rango_uno", "gv_leyes", "gv_cierre",
                          "gv_limites", "gv_todas"):
            self.assertIn(requerido, nombres)
        self.assertTrue(all(ok for _, ok, _ in comprobaciones))


class PruebasIndice(Base):
    def test_estructura_base(self):
        base = epg.estructura()
        self.assertEqual(base["version"], "0.30.0")
        self.assertEqual(base["versiones"],
                         ["v0.%d.0" % i for i in range(1, 31)])
        self.assertEqual(base["leyes"],
                         ["H_UNI_%d" % i for i in range(1, 145)])
        self.assertEqual(base["conteos"]["versiones"], 30)
        self.assertEqual(base["conteos"]["leyes"], 144)
        self.assertEqual(base["conteos"]["teoremas"], 140)

    def test_bloque_ultimo(self):
        indice = epg.estado_progresivo(self.recibo)
        self.assertEqual(indice["bloques"]["v0.26.0"], [CLAVE])
        self.assertEqual(indice["leyes_por_version"]["v0.26.0"],
                         list(LEYES))
        self.assertTrue(indice["conteos"]["sin_duplicados"])
        self.assertTrue(indice["conteos"]["sin_huecos"])
        self.assertEqual(indice["conteos"]["leyes_verificadas"], 144)
        self.assertEqual(indice["invariantes"]["s_veinticuatro_celdas"], 10)
        self.assertEqual(indice["invariantes"]["clique_veinticuatro_celdas"],
                         3)

    def test_indice_en_disco(self):
        ruta = os.path.join(RAIZ, "ESTADO_PROGRESIVO_PUENTE.json")
        self.assertTrue(os.path.exists(ruta))
        with open(ruta, "r", encoding="utf-8") as fh:
            texto = fh.read()
        indice = json.loads(texto)
        self.assertEqual(texto, json_canonico(indice) + "\n")
        self.assertEqual(indice, epg.estado_progresivo(self.recibo))
        self.assertFalse(contiene_float(indice))
        self.assertFalse(contiene_ruta_absoluta(indice))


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

    def test_mutacion_fusion(self):
        self._mutado(
            lambda b: b["fusion"]["4"].__setitem__("rango_fusionado", 2))

    def test_mutacion_veronese(self):
        self._mutado(
            lambda b: b["veronese"]["beta_5"].__setitem__(
                "s_veronese", 4))

    def test_mutacion_puente(self):
        self._mutado(
            lambda b: b["puente"]["veinticuatro_celdas"].__setitem__(
                "rango_rigidez", 85))

    def test_mutacion_invariancia(self):
        self._mutado(
            lambda b: b["invariancia"]["beta_4"].__setitem__(
                "invariante", False))

    def test_mutacion_rango_uno(self):
        self._mutado(
            lambda b: b["rango_uno"]["veinticuatro_celdas"].__setitem__(
                "clique_maximo", 4))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["limites"].__setitem__(
                "s_veinticuatro_celdas", 9),
            recalcular=True)

    def test_autonomo_rechaza_mutacion(self):
        mutado = self._mutado(
            lambda b: b["veronese"]["beta_6"].__setitem__(
                "s_veronese", 8))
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
            self.assertIn("gv_", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.30.0")


if __name__ == "__main__":
    unittest.main()
