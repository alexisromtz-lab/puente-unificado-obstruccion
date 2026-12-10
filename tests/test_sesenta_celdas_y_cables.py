"""Pruebas del cierre de 600-celdas y cables (``H_UNI_135``-``H_UNI_137``)."""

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
    sesenta_celdas_y_cables as scc,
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

CLAVE = "sesenta_celdas_y_cables"
LEYES = tuple("H_UNI_%d" % i for i in range(135, 138))
CLAVES = {"cota_universal", "sesenta_celdas", "cables", "leyes", "todas",
          "limites"}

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


class PruebasCotaUniversal(Base):
    def test_censo(self):
        datos = self.bloque["cota_universal"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(len(datos["casos"]), 10)
        self.assertEqual(datos["formula"], "rank R <= d n - C(d+1, 2)")
        self.assertEqual(datos["movimientos_maxwell"],
                         "d + C(d, 2) = C(d+1, 2)")

    def test_igualdades(self):
        datos = self.bloque["cota_universal"]
        self.assertEqual(
            sorted(datos["igualdades"]),
            ["celda24_r4", "k4_r2", "k5_r2", "k6_r3", "octaedro_r3",
             "ortoplex_r4", "sesenta_celdas"])

    def test_degenerados(self):
        datos = self.bloque["cota_universal"]
        self.assertEqual(sorted(datos["degenerados"]),
                         ["colineal_r3", "coplanar_r3"])
        self.assertEqual(datos["contraejemplos"], [])
        colineal = datos["casos"]["colineal_r3"]
        self.assertTrue(colineal["degenerada"])
        self.assertLess(colineal["rango_movimientos"],
                        colineal["cota_movimientos"])
        self.assertLessEqual(colineal["rankR"], colineal["cota"])
        coplanar = datos["casos"]["coplanar_r3"]
        self.assertTrue(coplanar["degenerada"])
        self.assertFalse(coplanar["transversal"])
        self.assertEqual(coplanar["rango_movimientos"],
                         coplanar["cota_movimientos"])
        self.assertEqual(coplanar["rankR"], 7)
        self.assertEqual(coplanar["cota"], 9)

    def test_movimientos_triviales(self):
        for nombre, caso in self.bloque["cota_universal"]["casos"].items():
            self.assertTrue(caso["en_nucleo"], nombre)
            self.assertLessEqual(caso["rankR"], caso["cota"], nombre)
            if not caso["degenerada"]:
                self.assertTrue(caso["transversal"], nombre)
                self.assertLessEqual(caso["rankR"], caso["cota_maxwell"],
                                     nombre)
            self.assertEqual(caso["holgura"],
                             caso["cota"] - caso["rankR"], nombre)

    def test_valores_clave(self):
        casos = self.bloque["cota_universal"]["casos"]
        self.assertEqual(casos["k4_r2"]["rankR"], 5)
        self.assertEqual(casos["k5_r2"]["rankR"], 7)
        self.assertEqual(casos["k6_r3"]["rankR"], 12)
        self.assertEqual(casos["octaedro_r3"]["rankR"], 12)
        self.assertEqual(casos["celda24_r4"]["rankR"], 86)
        self.assertEqual(casos["sesenta_celdas"]["rankR"], 470)
        self.assertEqual(casos["sesenta_celdas"]["cota"], 470)
        self.assertTrue(casos["sesenta_celdas"]["igualdad"])

    def test_recomputo(self):
        datos = scc.ley_cota_universal(scc._casos_cota(),
                                       sesenta=scc.datos_600())
        seccion = {clave: valor
                   for clave, valor in self.bloque["cota_universal"].items()
                   if clave not in ("sin_float", "sin_rutas_absolutas")}
        self.assertEqual(datos, seccion)


class PruebasSesentaCeldas(Base):
    def test_marco(self):
        datos = self.bloque["sesenta_celdas"]
        self.assertEqual(datos["vertices"], 120)
        self.assertEqual(datos["aristas"], 720)
        self.assertEqual(datos["grado"], [12])
        self.assertEqual(datos["pares_antipodales"], 60)
        self.assertTrue(datos["sin_puntos_fijos"])
        self.assertTrue(datos["involucion"])
        self.assertTrue(datos["aristas_antipodales"])

    def test_rango(self):
        datos = self.bloque["sesenta_celdas"]
        self.assertEqual(datos["rango_homogeneo"], 5)
        self.assertEqual(datos["dim_afin"], 4)
        self.assertEqual(datos["dim_W"], 115)
        self.assertEqual(datos["dim_W_antipodal"], 55)
        self.assertEqual(datos["movimientos"], 10)
        self.assertEqual(datos["movimientos_independientes"], 10)
        self.assertTrue(datos["movimientos_en_nucleo"])
        self.assertEqual(datos["cota_maxwell"], 470)
        self.assertEqual(datos["rango_modular_maximo"], 470)
        self.assertEqual(datos["rango_exacto"], 470)
        self.assertEqual(datos["s"], 250)

    def test_primos(self):
        datos = self.bloque["sesenta_celdas"]
        self.assertEqual(sorted(int(p) for p in datos["rangos_modulares"]),
                         [11, 19, 29, 31, 41, 59, 61])
        for primo, rango in datos["rangos_modulares"].items():
            self.assertEqual(rango, 470, primo)

    def test_recomputo(self):
        self.assertEqual(scc.datos_600(), self.bloque["sesenta_celdas"])


class PruebasCables(Base):
    def test_certificados(self):
        datos = self.bloque["cables"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(len(datos["certificados"]), 11)
        self.assertIn("sesenta_celdas", datos["certificados"])
        for nombre, caso in datos["certificados"].items():
            self.assertTrue(caso["se_cumple"], nombre)
            self.assertTrue(caso["unico_maximo"], nombre)
            self.assertTrue(caso["rty_no_negativo"], nombre)
            self.assertTrue(caso["rty_no_nulo"], nombre)
            self.assertGreater(caso["rty_estrictos"], 0, nombre)

    def test_seiscientas(self):
        caso = self.bloque["cables"]["certificados"]["sesenta_celdas"]
        self.assertEqual(caso["E"], 720)
        self.assertEqual(caso["s"], 250)
        self.assertEqual(caso["grado_vertice"], 12)
        self.assertTrue(caso["se_cumple"])

    def test_simplejos(self):
        datos = self.bloque["cables"]["simplejos"]
        self.assertEqual(sorted(datos), ["2", "3", "4"])
        for clave, caso in datos.items():
            self.assertTrue(caso["se_cumple"], clave)
            self.assertEqual(caso["n"], caso["d"] + 1, clave)
            self.assertEqual(caso["rango"], caso["d"], clave)
            self.assertTrue(caso["gram_negativa"], clave)
            self.assertTrue(caso["diagonal"], clave)
            self.assertTrue(caso["suma_nula"], clave)
            self.assertEqual(caso["pares"],
                             caso["n"] * (caso["n"] - 1) // 2, clave)
        self.assertEqual(datos["2"]["pares"], 3)
        self.assertEqual(datos["3"]["pares"], 6)
        self.assertEqual(datos["4"]["pares"], 10)

    def test_recomputo(self):
        vertices, aristas = scc._marco_600()
        datos = scc.ley_cables(scc._casos_cota(), vertices, aristas,
                               scc.datos_600())
        seccion = {clave: valor
                   for clave, valor in self.bloque["cables"].items()
                   if clave not in ("sin_float", "sin_rutas_absolutas")}
        self.assertEqual(datos, seccion)


class PruebasSintesis(Base):
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["sin_float"], nombre)
            self.assertTrue(leyes[nombre]["sin_rutas_absolutas"], nombre)

    def test_limites(self):
        self.assertEqual(
            self.bloque["limites"],
            {"casos_cota": 10, "igualdades_cota": 7, "degenerados_cota": 2,
             "contraejemplos_cota": 0, "vertices_600": 120,
             "aristas_600": 720, "rango_600": 470, "s_600": 250,
             "dim_W_600": 115, "dim_W_antipodal_600": 55, "primos_600": 7,
             "casos_cables": 11, "simplejos": 3, "leyes": 3})

    def test_todas(self):
        self.assertTrue(self.bloque["todas"])
        self.assertTrue(all(ley["se_cumple"]
                            for ley in self.bloque["leyes"].values()))

    def test_determinista(self):
        otro = scc.construir_sesenta_celdas_y_cables()
        self.assertEqual(json_canonico(otro), json_canonico(self.bloque))

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_aritmetica_exacta(self):
        def _exacto(valor):
            if isinstance(valor, dict):
                return all(_exacto(v) for v in valor.values())
            if isinstance(valor, list):
                return all(_exacto(v) for v in valor)
            if valor is None or isinstance(valor, bool):
                return True
            return isinstance(valor, (int, str))

        self.assertTrue(_exacto(self.bloque))
        self.assertFalse(contiene_float(self.bloque))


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
        for requerido in ("scc_presente", "scc_claves", "scc_cota",
                          "scc_sesenta", "scc_cables", "scc_leyes",
                          "scc_limites", "scc_todas"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        datos = autonomo._scc_datos()
        for clave in ("cota_universal", "sesenta_celdas", "cables",
                      "limites"):
            self.assertEqual(datos[clave], self.bloque[clave], clave)


class PruebasIndice(Base):
    """Indice progresivo ``ESTADO_PROGRESIVO_PUENTE.json`` (H_UNI_137)."""

    def test_estructura_base(self):
        base = epg.estructura()
        self.assertEqual(base["esquema"], "ESTADO_PROGRESIVO_PUENTE")
        self.assertEqual(base["version"], "0.30.0")
        self.assertEqual(base["versiones"],
                         ["v0.%d.0" % i for i in range(1, 31)])
        self.assertEqual(base["leyes"],
                         ["H_UNI_%d" % i for i in range(1, 145)])
        self.assertEqual(base["conteos"]["versiones"], 30)
        self.assertEqual(base["conteos"]["leyes"], 144)
        self.assertEqual(base["conteos"]["fundacionales"], 4)
        self.assertEqual(base["conteos"]["teoremas"], 140)

    def test_indice_desde_recibo(self):
        indice = epg.estado_progresivo(self.recibo)
        self.assertEqual(indice["leyes"],
                         ["H_UNI_%d" % i for i in range(1, 145)])
        self.assertTrue(indice["conteos"]["sin_duplicados"])
        self.assertTrue(indice["conteos"]["sin_huecos"])
        self.assertEqual(indice["conteos"]["leyes_verificadas"], 144)
        planas = [ley for version in indice["versiones"]
                  for ley in indice["leyes_por_version"][version]]
        self.assertEqual(sorted(planas,
                                key=lambda n: int(n.rsplit("_", 1)[1])),
                         indice["leyes"])
        self.assertEqual(indice["invariantes"]["bloque_ultimo"],
                         "representacion_icosiana")

    def test_invariantes(self):
        invariantes = epg.estado_progresivo(self.recibo)["invariantes"]
        self.assertEqual(invariantes["rango_600"], 470)
        self.assertEqual(invariantes["s_600"], 250)
        self.assertEqual(invariantes["dim_W_600"], 115)
        self.assertEqual(invariantes["dim_W_antipodal_600"], 55)
        self.assertEqual(invariantes["casos_cota_universal"], 10)
        self.assertEqual(invariantes["igualdades_cota_universal"], 7)
        self.assertEqual(invariantes["degenerados_cota_universal"], 2)
        self.assertEqual(invariantes["casos_cables_universal"], 11)
        self.assertEqual(invariantes["simplejos_negativos"], 3)

    def test_reparto_coincide_con_recibo(self):
        indice = epg.estado_progresivo(self.recibo)
        for version, claves in indice["bloques"].items():
            if version == "v0.1.0":
                self.assertEqual(indice["leyes_por_version"][version],
                                 ["H_UNI_1", "H_UNI_2", "H_UNI_3",
                                  "H_UNI_4"])
                continue
            esperadas = []
            for clave in claves:
                esperadas.extend(
                    nombre for nombre in self.recibo[clave]["leyes"]
                    if nombre.startswith("H_UNI_"))
            self.assertEqual(sorted(indice["leyes_por_version"][version]),
                             sorted(esperadas), version)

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

    def test_autonomo_valida_indice(self):
        indice = epg.estado_progresivo(self.recibo)
        comprobaciones = autonomo._indice_comprobaciones(
            self.recibo, indice)
        self.assertTrue(all(ok for _, ok, _ in comprobaciones))
        nombres = {nombre for nombre, _, _ in comprobaciones}
        self.assertIn("indice_coincide_con_recibo", nombres)

    def test_autonomo_rechaza_indice_mutado(self):
        indice = epg.estado_progresivo(self.recibo)
        indice["leyes_por_version"]["v0.28.0"] = ["H_UNI_135"]
        indice["conteos"]["leyes_verificadas"] = 138
        comprobaciones = autonomo._indice_comprobaciones(
            self.recibo, indice)
        self.assertFalse(all(ok for _, ok, _ in comprobaciones))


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

    def test_mutacion_cota(self):
        self._mutado(
            lambda b: b["cota_universal"]["casos"]["k6_r3"].__setitem__(
                "rankR", 11))

    def test_mutacion_igualdades(self):
        self._mutado(
            lambda b: b["cota_universal"].__setitem__("igualdades", []))

    def test_mutacion_degenerados(self):
        self._mutado(
            lambda b: b["cota_universal"]["casos"]["colineal_r3"].__setitem__(
                "degenerada", False))

    def test_mutacion_sesenta(self):
        self._mutado(
            lambda b: b["sesenta_celdas"].__setitem__("rango_exacto", 469))

    def test_mutacion_sesenta_s(self):
        self._mutado(
            lambda b: b["sesenta_celdas"].__setitem__("s", 249))

    def test_mutacion_primos(self):
        self._mutado(
            lambda b: b["sesenta_celdas"]["rangos_modulares"].__setitem__(
                "29", 469))

    def test_mutacion_cables(self):
        self._mutado(
            lambda b: b["cables"]["certificados"]["sesenta_celdas"].__setitem__(
                "rty_no_negativo", False))

    def test_mutacion_simplejos(self):
        self._mutado(
            lambda b: b["cables"]["simplejos"]["2"].__setitem__(
                "gram_negativa", False))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["limites"].__setitem__("rango_600", 469),
            recalcular=True)

    def test_cli_rechaza_mutacion(self):
        proceso = subprocess.run(
            [sys.executable, "-B",
             os.path.join(RAIZ, "puente.py"), "--mutacion"],
            capture_output=True, text=True, cwd=RAIZ)
        self.assertEqual(proceso.returncode, 1, proceso.stdout)
        self.assertIn("mutacion: detectada", proceso.stdout)

    def test_autonomo_rechaza_mutacion(self):
        mutado = self._mutado(
            lambda b: b["cables"]["simplejos"]["3"].__setitem__(
                "rango", 2))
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
            self.assertIn("scc_", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.30.0")


if __name__ == "__main__":
    unittest.main()
