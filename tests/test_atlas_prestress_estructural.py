"""Pruebas del atlas estructural del prestress (``H1``, ``H3`` y ``H4``)."""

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
    atlas_prestress_estructural as ape,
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

CLAVE = "atlas_prestress_estructural"
LEYES = ("H_UNI_108", "H_UNI_109", "H_UNI_110", "H_UNI_111", "H_UNI_112",
         "H_UNI_113")
NORMAS = {"d2": "4", "d3": "8", "d4": "14"}
DOF = [3, 4, 7]
AUTOS = [0, 1, 4]
SUPRIMIDOS = {
    "tetraedro_sin_arista": (4, 4),
    "octaedro_sin_arista": (6, 6),
    "icosaedro_sin_arista": (12, 12),
    "cubo_refuerzo_sin_arista": (8, 8),
    "dodecaedro_refuerzo_sin_arista": (19, 20),
}
CLAVES_CODIM2 = {
    "dimension", "vertices", "aristas", "g", "suma_cero", "norma_cuadrado",
    "dim_afin", "equilibrio", "autotensiones", "omega_igual_ggt",
    "cuadrado_identidad", "proyector_idempotente", "rango", "inercia",
    "semidefinida",
}
CLAVES_BISAGRA = {
    "caso", "arista_suprimida", "arista_opuesta", "grados_internos_base",
    "pares", "se_cumple",
}
CLAVES_PAR = {"nucleo", "trivial_permitida", "grados_internos",
              "elimina_mecanismo"}
CLAVES_K6 = {
    "vertices", "aristas", "omega_arista", "omega_diagonal",
    "descomposicion", "cuadrado_12", "traza", "rango", "inercia",
    "semidefinida", "anula_afin", "rango_afin", "proyector_doceavos",
}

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


class PruebasCodim2(Base):
    def test_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"codim2", "bisagra", "k6_espectral", "conica", "escalera",
             "mecanismos", "leyes", "todas", "limites"})

    def test_dimensiones(self):
        self.assertEqual(set(self.bloque["codim2"]), set(NORMAS))
        for nombre, d in self.bloque["codim2"].items():
            self.assertEqual(set(d), CLAVES_CODIM2, nombre)
            self.assertEqual(d["dimension"], int(nombre[1:]), nombre)
            self.assertEqual(d["vertices"], d["dimension"] + 2, nombre)
            self.assertEqual(d["aristas"],
                             (d["vertices"] * (d["vertices"] - 1)) // 2,
                             nombre)
            self.assertEqual(d["dim_afin"], d["dimension"], nombre)

    def test_proyector_rango_uno(self):
        for nombre, d in self.bloque["codim2"].items():
            self.assertEqual(d["rango"], 1, nombre)
            self.assertEqual(d["autotensiones"], 1, nombre)
            self.assertTrue(d["semidefinida"], nombre)
            self.assertTrue(d["omega_igual_ggt"], nombre)
            self.assertTrue(d["cuadrado_identidad"], nombre)
            self.assertTrue(d["proyector_idempotente"], nombre)
            self.assertTrue(d["equilibrio"], nombre)
            self.assertTrue(d["suma_cero"], nombre)
            self.assertEqual(d["inercia"],
                             [1, 0, d["vertices"] - 1], nombre)

    def test_normas(self):
        for nombre, norma in NORMAS.items():
            self.assertEqual(self.bloque["codim2"][nombre]["norma_cuadrado"],
                             norma, nombre)

    def test_g_suma_cero(self):
        for nombre, d in self.bloque["codim2"].items():
            valores = [int(x) for x in d["g"]]
            self.assertEqual(sum(valores), 0, nombre)
            self.assertEqual(sum(v * v for v in valores),
                             int(d["norma_cuadrado"]), nombre)

    def test_recomputo(self):
        self.assertEqual(ape.codim2(), self.bloque["codim2"])


class PruebasBisagra(Base):
    def test_claves(self):
        bisagra = self.bloque["bisagra"]
        self.assertEqual(set(bisagra), CLAVES_BISAGRA)
        self.assertEqual(bisagra["caso"], "tetraedro_sin_arista")
        self.assertEqual(bisagra["arista_suprimida"], "0,1")
        self.assertEqual(bisagra["arista_opuesta"], "2,3")

    def test_seis_pares(self):
        pares = self.bloque["bisagra"]["pares"]
        self.assertEqual(len(pares), 6)
        for nombre, dato in pares.items():
            self.assertEqual(set(dato), CLAVES_PAR, nombre)
            self.assertEqual(
                dato["grados_internos"],
                dato["nucleo"] - dato["trivial_permitida"], nombre)
            self.assertEqual(dato["elimina_mecanismo"],
                             dato["grados_internos"] == 0, nombre)

    def test_bisagra_arista_opuesta(self):
        bisagra = self.bloque["bisagra"]
        self.assertEqual(bisagra["grados_internos_base"], 1)
        self.assertEqual(bisagra["pares"]["2,3"]["grados_internos"], 0)
        for nombre, dato in bisagra["pares"].items():
            if nombre != "2,3":
                self.assertEqual(dato["grados_internos"], 1, nombre)
        self.assertTrue(bisagra["se_cumple"])

    def test_recomputo(self):
        self.assertEqual(ape.bisagra_k4(), self.bloque["bisagra"])


class PruebasK6(Base):
    def test_claves(self):
        self.assertEqual(set(self.bloque["k6_espectral"]), CLAVES_K6)

    def test_espectro(self):
        k6 = self.bloque["k6_espectral"]
        self.assertEqual(k6["vertices"], 6)
        self.assertEqual(k6["aristas"], 15)
        self.assertEqual(k6["omega_arista"], "2")
        self.assertEqual(k6["omega_diagonal"], "-4")
        self.assertTrue(k6["descomposicion"])
        self.assertTrue(k6["cuadrado_12"])
        self.assertEqual(k6["traza"], "24")
        self.assertEqual(k6["rango"], 2)
        self.assertEqual(k6["inercia"], [2, 0, 4])
        self.assertTrue(k6["semidefinida"])
        self.assertTrue(k6["proyector_doceavos"])

    def test_anula_afin(self):
        k6 = self.bloque["k6_espectral"]
        self.assertTrue(k6["anula_afin"])
        self.assertEqual(k6["rango_afin"], 4)
        self.assertEqual(k6["vertices"] - k6["rango_afin"], k6["rango"])

    def test_recomputo(self):
        self.assertEqual(ape.k6_espectro(), self.bloque["k6_espectral"])


class PruebasConica(Base):
    def test_saturacion(self):
        saturacion = self.bloque["conica"]["saturacion"]
        self.assertEqual(saturacion["autotensiones"], 1)
        self.assertEqual(saturacion["dim_afin"], 2)
        self.assertEqual(saturacion["cota_rango"], 3)
        self.assertEqual(saturacion["rango"], 3)
        self.assertTrue(saturacion["satura_cota"])
        self.assertEqual(saturacion["inercia"], [2, 1, 3])
        self.assertTrue(saturacion["indefinida"])
        self.assertEqual(saturacion["menores_negativos"], 35)
        self.assertFalse(saturacion["proyector_escalar"])

    def test_reetiquetado(self):
        reetiquetado = self.bloque["conica"]["reetiquetado"]
        self.assertEqual(reetiquetado["orden"], [0, 2, 1, 3, 4, 5])
        self.assertEqual(reetiquetado["factor"], "-2/3")
        self.assertTrue(reetiquetado["factor_constante"])
        self.assertTrue(reetiquetado["definida_estable"])
        self.assertEqual(reetiquetado["inercia_original"], [2, 1, 3])
        self.assertEqual(reetiquetado["inercia_reetiquetada"], [1, 2, 3])

    def test_biparticiones(self):
        biparticiones = self.bloque["conica"]["biparticiones"]
        self.assertEqual(biparticiones["total"], 10)
        self.assertEqual(biparticiones["psd"], 1)
        self.assertEqual(biparticiones["etiquetas_psd"], ["ABABAB"])
        self.assertTrue(biparticiones["alterna_es_psd"])
        self.assertEqual(len(biparticiones["detalle"]), 10)
        self.assertTrue(biparticiones["detalle"]["ABABAB"]["psd"])

    def test_recomputo(self):
        self.assertEqual(ape.conica(), self.bloque["conica"])


class PruebasEscalera(Base):
    def test_escalera(self):
        escalera = self.bloque["escalera"]
        self.assertEqual(escalera["grados_internos"], DOF)
        self.assertEqual(escalera["autotensiones"], AUTOS)
        self.assertEqual(escalera["valores"],
                         [[3, 0], [4, 1], [7, 4]])
        self.assertTrue(escalera["invariante_dof_menos_s"])
        self.assertTrue(escalera["escalera_3_4_7"])
        self.assertTrue(escalera["es_0_1_4"])

    def test_invariante(self):
        for nombre, dato in self.bloque["escalera"]["detalle"].items():
            self.assertEqual(dato["dof_menos_s"], 3, nombre)
            self.assertEqual(dato["grados_internos"] - dato["autotensiones"],
                             3, nombre)
            self.assertEqual(dato["rango"],
                             18 - 6 - dato["grados_internos"], nombre)

    def test_recomputo(self):
        self.assertEqual(ape.escalera(), self.bloque["escalera"])


class PruebasMecanismos(Base):
    def test_cinco_casos(self):
        self.assertEqual(set(self.bloque["mecanismos"]), set(SUPRIMIDOS))

    def test_soporte(self):
        for nombre, (moviles, total) in SUPRIMIDOS.items():
            dato = self.bloque["mecanismos"][nombre]
            self.assertEqual(dato["vertices"], total, nombre)
            self.assertEqual(dato["vertices_moviles"], moviles, nombre)
            self.assertEqual(dato["dimension_interna"], 1, nombre)
            self.assertEqual(len(dato["soporte_canonico"]), moviles, nombre)
            self.assertEqual(len(dato["vertices_fijos"]), total - moviles,
                             nombre)
            self.assertEqual(dato["global"], 2 * moviles > total, nombre)
            self.assertTrue(dato["global"], nombre)

    def test_dodecaedro(self):
        dodecaedro = self.bloque["mecanismos"][
            "dodecaedro_refuerzo_sin_arista"]
        self.assertEqual(dodecaedro["vertices_moviles"], 19)
        self.assertEqual(dodecaedro["vertices_fijos"], [19])

    def test_recomputo(self):
        self.assertEqual(ape.mecanismos_suprimidos(),
                         self.bloque["mecanismos"])


class PruebasSintesis(Base):
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
            self.assertEqual(leyes[nombre]["nombre"], nombre)

    def test_leyes_detalle(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(leyes["H_UNI_108"]["detalle"],
                         self.bloque["codim2"])
        self.assertEqual(leyes["H_UNI_109"]["detalle"],
                         self.bloque["bisagra"])
        self.assertEqual(leyes["H_UNI_110"]["detalle"],
                         self.bloque["k6_espectral"])
        self.assertEqual(leyes["H_UNI_111"]["detalle"],
                         self.bloque["conica"])
        self.assertEqual(leyes["H_UNI_112"]["escalera"],
                         self.bloque["escalera"])
        self.assertEqual(leyes["H_UNI_112"]["mecanismos"],
                         self.bloque["mecanismos"])

    def test_cierre(self):
        cierre = self.bloque["leyes"]["H_UNI_113"]
        self.assertTrue(cierre["sin_float"])
        self.assertTrue(cierre["sin_rutas_absolutas"])
        self.assertTrue(cierre["leyes_ok"])
        self.assertTrue(cierre["se_cumple"])

    def test_limites(self):
        self.assertEqual(
            self.bloque["limites"],
            {"dimensiones_codim2": 3, "biparticiones": 10,
             "casos_suprimidos": 5, "leyes": 6})

    def test_todas(self):
        self.assertTrue(self.bloque["todas"])
        self.assertTrue(all(ley["se_cumple"]
                            for ley in self.bloque["leyes"].values()))

    def test_determinista(self):
        otro = ape.construir_atlas_prestress_estructural()
        self.assertEqual(json_canonico(otro), json_canonico(self.bloque))

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_aritmetica_exacta(self):
        texto = json_canonico(self.bloque)
        self.assertNotIn("e-", texto)
        limpio = (texto.replace('"v0.23.0"', '"v"')
                  .replace('"v0.24.0"', '"v"'))
        self.assertNotIn(".0", limpio)


class PruebasRecibo(Base):
    def test_bloque_registrado(self):
        self.assertIn(CLAVE, self.recibo)
        self.assertEqual(json_canonico(self.recibo[CLAVE]),
                         json_canonico(self.bloque))
        self.assertEqual(self.recibo["version"], "0.27.0")

    def test_sello(self):
        self.assertTrue(verificar_sello(self.recibo))

    def test_estructura(self):
        resultado = verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("ape_presente", "ape_claves", "ape_codim2",
                          "ape_bisagra", "ape_k6", "ape_conica",
                          "ape_escalera", "ape_mecanismos", "ape_leyes",
                          "ape_cierre", "ape_limites", "ape_todas"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        datos = autonomo._ape_datos()
        self.assertEqual(datos["codim2"], self.bloque["codim2"])
        self.assertEqual(datos["bisagra"], self.bloque["bisagra"])
        self.assertEqual(datos["k6_espectral"], self.bloque["k6_espectral"])
        self.assertEqual(datos["conica"], self.bloque["conica"])
        self.assertEqual(datos["escalera"], self.bloque["escalera"])
        self.assertEqual(datos["mecanismos"], self.bloque["mecanismos"])
        self.assertEqual(datos["limites"], self.bloque["limites"])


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

    def test_mutacion_norma(self):
        self._mutado(
            lambda b: b["codim2"]["d4"].__setitem__(
                "norma_cuadrado", "18"))

    def test_mutacion_rango_codim2(self):
        self._mutado(
            lambda b: b["codim2"]["d2"].__setitem__("rango", 2))

    def test_mutacion_bisagra(self):
        self._mutado(
            lambda b: b["bisagra"]["pares"]["2,3"].__setitem__(
                "grados_internos", 1))

    def test_mutacion_k6(self):
        self._mutado(
            lambda b: b["k6_espectral"].__setitem__("rango", 3))

    def test_mutacion_conica(self):
        self._mutado(
            lambda b: b["conica"]["saturacion"].__setitem__(
                "inercia", [3, 0, 3]))

    def test_mutacion_biparticiones(self):
        self._mutado(
            lambda b: b["conica"]["biparticiones"].__setitem__(
                "etiquetas_psd", ["AAAAAA"]))

    def test_mutacion_escalera(self):
        self._mutado(
            lambda b: b["escalera"].__setitem__(
                "grados_internos", [3, 3, 3]))

    def test_mutacion_mecanismos(self):
        self._mutado(
            lambda b: b["mecanismos"]["dodecaedro_refuerzo_sin_arista"]
            .__setitem__("vertices_moviles", 0))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["k6_espectral"].__setitem__("traza", "36"),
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
            lambda b: b["conica"]["saturacion"].__setitem__(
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
            self.assertIn("ape_", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.27.0")


if __name__ == "__main__":
    unittest.main()
