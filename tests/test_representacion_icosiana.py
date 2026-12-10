"""Pruebas de la representacion icosiana (``H_UNI_142``-``H_UNI_144``)."""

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
    representacion_icosiana as ri,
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

CLAVE = "representacion_icosiana"
LEYES = tuple("H_UNI_%d" % i for i in range(142, 145))
CLAVES = {"grupo_binario_icosaedrico", "grafo_cayley", "personajes",
          "autotensiones", "raices_e8", "leyes", "todas", "limites"}
CLASES = (
    (1, "1", 1),
    (2, "-1", 1),
    (3, "-1/2", 20),
    (4, "0", 30),
    (5, "-1/4+1/4*r5", 12),
    (5, "-1/4-1/4*r5", 12),
    (6, "1/2", 20),
    (10, "1/4+1/4*r5", 12),
    (10, "1/4-1/4*r5", 12),
)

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


class PruebasGrupo(Base):
    def test_grupo(self):
        datos = self.bloque["grupo_binario_icosaedrico"]
        self.assertEqual(datos["elementos"], 120)
        self.assertTrue(datos["cerrado"])
        self.assertEqual(datos["clases"],
                         [{"orden": o, "parte_real": p, "tamano": t}
                          for o, p, t in CLASES])
        self.assertEqual(datos["tamanos"], [1, 1, 20, 30, 12, 12, 20, 12, 12])
        self.assertEqual(datos["ordenes"], [1, 2, 3, 4, 5, 5, 6, 10, 10])
        self.assertEqual(datos["centro"], 2)
        self.assertEqual(datos["cociente"], 60)

    def test_automorfismo_exterior(self):
        datos = self.bloque["grupo_binario_icosaedrico"][
            "automorfismo_exterior"]
        self.assertEqual(datos["imagenes_sl2_5"], 120)
        self.assertTrue(datos["homomorfo"])
        self.assertTrue(datos["biyectiva"])
        self.assertEqual(datos["matriz"], "diag(1, 2)")


class PruebasGrafo(Base):
    def test_cayley(self):
        datos = self.bloque["grafo_cayley"]
        self.assertEqual(datos["generadores"], 12)
        self.assertEqual(datos["orden_generadores"], [10])
        self.assertTrue(datos["cerrado_inversos"])
        self.assertEqual(datos["aristas"], 720)
        self.assertEqual(datos["grado"], [12])
        self.assertTrue(datos["coincide_aristas_distancia"])
        self.assertEqual(datos["producto_arista"], "1/4+1/4*r5")

    def test_accion_libre(self):
        datos = self.bloque["grafo_cayley"]
        self.assertEqual(datos["orbitas_vertices"], 1)
        self.assertEqual(datos["orbitas_aristas"], 6)
        self.assertEqual(datos["tamanos_orbitas"], [120] * 6)
        self.assertTrue(datos["estabilizadores_triviales"])
        self.assertEqual(datos["caracter_vertices"], "chi_reg")
        self.assertEqual(datos["caracter_aristas"], "6*chi_reg")


class PruebasPersonajes(Base):
    def test_tabla(self):
        datos = self.bloque["personajes"]
        self.assertEqual(datos["irreps"],
                         ["1", "2a", "2b", "3a", "3b", "4odd", "4par",
                          "5", "6"])
        self.assertEqual(datos["dimensiones"],
                         {"1": 1, "2a": 2, "2b": 2, "3a": 3, "3b": 3,
                          "4odd": 4, "4par": 4, "5": 5, "6": 6})
        self.assertTrue(datos["ortogonal"])
        self.assertTrue(datos["completa"])
        self.assertEqual(datos["suma_cuadrados"], 120)
        self.assertEqual(len(datos["tabla"]), 9)
        for nombre, fila in datos["tabla"].items():
            self.assertEqual(len(fila), 9, nombre)
            self.assertEqual(fila[0], str(datos["dimensiones"][nombre]),
                             nombre)

    def test_recomputo(self):
        completo = ri.construir_representacion_icosiana()
        self.assertEqual(completo["personajes"],
                         self.bloque["personajes"])


class PruebasAutotensiones(Base):
    def test_caracteres(self):
        datos = self.bloque["autotensiones"]
        self.assertEqual(datos["grado"], 250)
        self.assertEqual(datos["norma"], 534)
        self.assertEqual(datos["caracter_S"][0], "250")
        self.assertEqual(datos["caracter_filas"][0], "470")
        self.assertEqual(datos["multiplicidades"],
                         {"1": 5, "2a": 6, "3a": 7, "4odd": 8, "5": 10,
                          "2b": 4, "3b": 6, "4par": 8, "6": 12})
        self.assertTrue(all(datos["identidades"].values()))
        self.assertEqual(datos["descomposicion"],
                         "S = 2*R[2I] + 2*V_2a + 3*1 + V_3a")

    def test_antipoda(self):
        datos = self.bloque["autotensiones"]
        self.assertEqual(datos["antipoda"],
                         {"traza": "2", "par": 126, "impar": 124})

    def test_concordancia(self):
        datos = self.bloque["autotensiones"]
        self.assertEqual(datos["concordancia_v028"],
                         {"s_600": 250, "rango_600": 470,
                          "referencia": "H_UNI_136"})

    def test_recomputo(self):
        datos = ri.datos_autotensiones()
        self.assertEqual([ri._texto(v) for v in datos["caracter_S"]],
                         self.bloque["autotensiones"]["caracter_S"])
        self.assertEqual([ri._texto(v) for v in datos["caracter_K"]],
                         self.bloque["autotensiones"]["caracter_K"])
        self.assertEqual([ri._texto(v) for v in datos["caracter_filas"]],
                         self.bloque["autotensiones"]["caracter_filas"])
        for clave in ("grado", "norma", "multiplicidades", "identidades"):
            self.assertEqual(datos[clave],
                             self.bloque["autotensiones"][clave], clave)
        self.assertEqual(datos["antipoda"]["par"], 126)
        self.assertEqual(datos["antipoda"]["impar"], 124)
        self.assertEqual(ri._texto(datos["antipoda"]["traza"]), "2")


class PruebasRaicesE8(Base):
    def test_raices(self):
        datos = self.bloque["raices_e8"]
        self.assertEqual(datos["elementos"], 240)
        self.assertEqual(datos["unidades"], 120)
        self.assertEqual(datos["phi_unidades"], 120)
        self.assertTrue(datos["disjuntas"])
        self.assertEqual(datos["normas"], [4])
        self.assertEqual({str(clave): valor
                          for clave, valor in datos["productos"].items()},
                         {"-4": 120, "-2": 6720, "0": 15120,
                          "2": 6720, "4": 240})
        self.assertEqual(datos["minimales"], 240)

    def test_red(self):
        datos = self.bloque["raices_e8"]
        self.assertEqual(datos["rango"], 8)
        self.assertEqual(datos["rango_mod2"], 4)
        self.assertEqual(datos["indice"], 16)
        self.assertEqual(datos["det_gram"], 256)
        self.assertEqual(datos["det_forma"], "1")
        self.assertTrue(datos["par"])
        self.assertTrue(datos["todos_en_red"])
        self.assertEqual(datos["identificacion"], "E8")

    def test_gram(self):
        datos = self.bloque["raices_e8"]
        self.assertEqual(len(datos["gram"]), 8)
        for i, fila in enumerate(datos["gram"]):
            self.assertEqual(len(fila), 8)
            self.assertEqual(fila[i], 4)
            self.assertTrue(all(valor % 2 == 0 for valor in fila))

    def test_recomputo(self):
        datos = ri.datos_raices_e8()
        for clave in ("elementos", "unidades", "phi_unidades", "disjuntas",
                      "rango", "rango_mod2", "indice", "det_gram", "par",
                      "todos_en_red", "minimales"):
            self.assertEqual(datos[clave], self.bloque["raices_e8"][clave],
                             clave)
        self.assertEqual([list(fila) for fila in datos["base"]],
                         self.bloque["raices_e8"]["base"])
        self.assertEqual([list(fila) for fila in datos["gram"]],
                         self.bloque["raices_e8"]["gram"])
        self.assertEqual(list(datos["normas"]),
                         self.bloque["raices_e8"]["normas"])
        self.assertEqual({str(clave): valor
                          for clave, valor in datos["productos"].items()},
                         self.bloque["raices_e8"]["productos"])
        self.assertEqual(ri._texto(ri._F5(datos["det_forma"])),
                         self.bloque["raices_e8"]["det_forma"])


class PruebasSintesis(Base):
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["sin_float"], nombre)
            self.assertTrue(leyes[nombre]["sin_rutas_absolutas"], nombre)

    def test_detalle_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(leyes["H_UNI_142"]["detalle"]["elementos"], 120)
        self.assertEqual(leyes["H_UNI_142"]["detalle"]["aristas"], 720)
        self.assertEqual(leyes["H_UNI_143"]["detalle"]["grado"], 250)
        self.assertEqual(leyes["H_UNI_143"]["detalle"]["norma"], 534)
        self.assertEqual(leyes["H_UNI_143"]["detalle"]["antipoda"],
                         {"traza": "2", "par": 126, "impar": 124})
        self.assertEqual(leyes["H_UNI_144"]["detalle"]["det_gram"], 256)
        self.assertEqual(leyes["H_UNI_144"]["detalle"]["rango"], 8)

    def test_limites(self):
        self.assertEqual(
            self.bloque["limites"],
            {"clases": 9, "generadores": 12, "aristas": 720,
             "orbitas_aristas": 6, "irreps": 9, "dim_autotensiones": 250,
             "norma_autotensiones": 534, "raices": 240, "rango_e8": 8,
             "leyes": 3})

    def test_todas(self):
        self.assertTrue(self.bloque["todas"])
        self.assertTrue(all(ley["se_cumple"]
                            for ley in self.bloque["leyes"].values()))

    def test_determinista(self):
        otro = ri.construir_representacion_icosiana()
        self.assertEqual(json_canonico(otro), json_canonico(self.bloque))

    def test_sin_float_ni_rutas(self):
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
        for requerido in ("ri_presente", "ri_claves", "ri_grupo",
                          "ri_grafo", "ri_personajes", "ri_autotensiones",
                          "ri_raices_e8", "ri_limites", "ri_todas"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        datos = autonomo._gac_jsonable(autonomo._ri_datos())
        for clave in ("grupo_binario_icosaedrico", "grafo_cayley",
                      "personajes", "autotensiones", "raices_e8",
                      "limites"):
            self.assertEqual(json_canonico(datos[clave]),
                             json_canonico(self.bloque[clave]), clave)
        for nombre in LEYES:
            for campo in ("detalle", "identificacion", "descomposicion"):
                if campo not in self.bloque["leyes"][nombre]:
                    continue
                self.assertEqual(
                    json_canonico(datos["leyes"][nombre][campo]),
                    json_canonico(self.bloque["leyes"][nombre][campo]),
                    "%s.%s" % (nombre, campo))


class PruebasIndice(Base):
    """Indice progresivo ``ESTADO_PROGRESIVO_PUENTE.json`` (H_UNI_144)."""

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
        self.assertEqual(invariantes["elementos_2I"], 120)
        self.assertEqual(invariantes["clases_2I"], 9)
        self.assertEqual(invariantes["tamanos_clases_2I"],
                         [1, 1, 20, 30, 12, 12, 20, 12, 12])
        self.assertEqual(invariantes["ordenes_clases_2I"],
                         [1, 2, 3, 4, 5, 5, 6, 10, 10])
        self.assertEqual(invariantes["generadores_cayley"], 12)
        self.assertEqual(invariantes["orbitas_aristas_600"], 6)
        self.assertEqual(invariantes["irreps_2I"], 9)
        self.assertEqual(invariantes["suma_cuadrados_irreps_2I"], 120)
        self.assertEqual(invariantes["multiplicidades_autotensiones_2I"],
                         [5, 6, 7, 8, 10, 4, 6, 8, 12])
        self.assertEqual(invariantes["dim_autotensiones_2I"], 250)
        self.assertEqual(invariantes["norma_autotensiones_2I"], 534)
        self.assertEqual(invariantes["plegado_antipodal_2I"], [126, 124])
        self.assertEqual(invariantes["rango_filas_virtual_2I"], 470)
        self.assertEqual(invariantes["raices_e8"], 240)
        self.assertEqual(invariantes["det_gram_e8_doblada"], 256)
        self.assertEqual(invariantes["indice_e8_z8"], 16)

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
        indice["leyes_por_version"]["v0.30.0"] = ["H_UNI_142"]
        indice["conteos"]["leyes_verificadas"] = 141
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

    def test_mutacion_grupo(self):
        self._mutado(
            lambda b: b["grupo_binario_icosaedrico"].__setitem__(
                "elementos", 119))

    def test_mutacion_clases(self):
        self._mutado(
            lambda b: b["grupo_binario_icosaedrico"].__setitem__(
                "tamanos", [1, 1, 20, 30, 12, 12, 21, 12, 12]))

    def test_mutacion_grafo(self):
        self._mutado(
            lambda b: b["grafo_cayley"].__setitem__("aristas", 719))

    def test_mutacion_orbitas(self):
        self._mutado(
            lambda b: b["grafo_cayley"].__setitem__("orbitas_aristas", 5))

    def test_mutacion_personajes(self):
        self._mutado(
            lambda b: b["personajes"].__setitem__("suma_cuadrados", 121))

    def test_mutacion_autotensiones(self):
        self._mutado(
            lambda b: b["autotensiones"].__setitem__("grado", 249))

    def test_mutacion_antipoda(self):
        self._mutado(
            lambda b: b["autotensiones"]["antipoda"].__setitem__("par", 127))

    def test_mutacion_multiplicidades(self):
        self._mutado(
            lambda b: b["autotensiones"]["multiplicidades"].__setitem__(
                "1", 6))

    def test_mutacion_raices(self):
        self._mutado(
            lambda b: b["raices_e8"].__setitem__("elementos", 239))

    def test_mutacion_red(self):
        self._mutado(
            lambda b: b["raices_e8"].__setitem__("det_gram", 255))

    def test_mutacion_indice_red(self):
        self._mutado(
            lambda b: b["raices_e8"].__setitem__("indice", 8))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["limites"].__setitem__("aristas", 719),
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
            lambda b: b["raices_e8"].__setitem__("rango", 7))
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
            self.assertIn("ri_", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.30.0")


if __name__ == "__main__":
    unittest.main()
