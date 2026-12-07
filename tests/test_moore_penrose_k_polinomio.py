"""Pruebas del bloque Moore-Penrose, polinomio-K y Morse (v0.19.0)."""

import json
import os
import shutil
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
    moore_penrose_k_polinomio as mpk,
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

CLAVE = "moore_penrose_k_polinomio"
TESTIGOS = {
    "agujereado_3", "agujereado_4", "c3_join_c3", "ciclo_3_frustrado",
    "dos_triangulos", "esfera_2", "hipergrafo_ternario", "rp2", "toro_7",
    "triangulo_con_arista",
}
LEYES = ("H_UNI_79", "H_UNI_80", "H_UNI_81", "H_UNI_82", "H_UNI_83")

_CACHE = {}


def _cache():
    if not _CACHE:
        _CACHE["bloque"] = mpk.construir_moore_penrose_k_polinomio()
        _CACHE["recibo"] = construir_recibo()
        _CACHE["auditoria"] = _CACHE["bloque"]["auditoria_exhaustiva"]
    return _CACHE


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cache = _cache()
        cls.bloque = cache["bloque"]
        cls.recibo = cache["recibo"]
        cls.auditoria = cache["auditoria"]
        cls.testigos = cls.bloque["testigos"]


class PruebasMoorePenrose(Base):
    def test_grupos(self):
        self.assertEqual(set(self.testigos), TESTIGOS)
        self.assertEqual(
            set(self.bloque["limites"]),
            {"testigos", "grados_moore_penrose", "ciclos_energia",
             "campos", "complejos_propios", "leyes"})
        for nombre, datos in self.testigos.items():
            self.assertTrue(datos["se_cumple"], nombre)
            self.assertTrue(
                datos["moore_penrose"]["se_cumple"], nombre)

    def test_particion_y_trazas(self):
        esperado = {
            "ciclo_3_frustrado": [1, 1],
            "esfera_2": [1, 0, 1],
            "rp2": [1, 0, 0],
            "toro_7": [1, 2, 1],
        }
        for nombre, betas in esperado.items():
            grados = self.testigos[nombre]["moore_penrose"]["grados"]
            self.assertEqual([g["beta"] for g in grados], betas, nombre)
            for grado in grados:
                self.assertTrue(grado["mp_ok"], (nombre, grado["grado"]))
                self.assertTrue(grado["simetria_ok"],
                                (nombre, grado["grado"]))
                self.assertEqual(
                    grado["filas"],
                    grado["rango_exacto"] + grado["rango_coexacto"]
                    + grado["beta"], (nombre, grado["grado"]))
                self.assertEqual(
                    grado["traza_harm"], str(grado["beta"]),
                    (nombre, grado["grado"]))

    def test_pseudoinverso_exacto(self):
        esperado = {
            "ciclo_3_frustrado": ["2/3", "2/3"],
            "esfera_2": ["3/4", "3/2", "3/4"],
            "rp2": ["5/6", "20/3", "35/6"],
            "toro_7": ["6/7", "37/6", "223/42"],
        }
        for nombre, trazas in esperado.items():
            grados = self.testigos[nombre]["moore_penrose"]["grados"]
            self.assertEqual(
                [g["traza_pseudoinverso"] for g in grados], trazas,
                nombre)

    def test_rp2_harmonicos_nulos(self):
        grados = self.testigos["rp2"]["moore_penrose"]["grados"]
        self.assertEqual(grados[1]["beta"], 0)
        self.assertEqual(grados[1]["traza_harm"], "0")
        self.assertEqual(grados[1]["rango_exacto"], 10)
        self.assertEqual(grados[1]["rango_coexacto"], 5)
        self.assertTrue(grados[1]["mp_ok"])
        self.assertTrue(grados[1]["pitagoras_ok"])
        self.assertTrue(grados[1]["proyeccion_ok"])

    def test_toro_armonicos(self):
        grados = self.testigos["toro_7"]["moore_penrose"]["grados"]
        self.assertEqual(grados[1]["beta"], 2)
        self.assertEqual(grados[1]["traza_harm"], "2")
        self.assertEqual(grados[2]["beta"], 1)

    def test_energia_minima(self):
        for nombre, datos in self.testigos.items():
            grados = datos["moore_penrose"]["grados"]
            self.assertEqual(
                datos["moore_penrose"]["ciclos"],
                sum(g["energia_ciclos"] for g in grados), nombre)
            for grado in grados:
                self.assertTrue(grado["pitagoras_ok"],
                                (nombre, grado["grado"]))
                self.assertTrue(grado["proyeccion_ok"],
                                (nombre, grado["grado"]))


class PruebasKPolinomio(Base):
    def test_invariancia_de_cuerpo(self):
        for nombre, datos in self.testigos.items():
            kp = datos["k_polinomio"]
            self.assertTrue(kp["invariante_ok"], nombre)
            self.assertTrue(kp["factor_ok"], nombre)
            self.assertEqual(
                kp["campos"]["Q"]["K"], kp["campos"]["F2"]["K"], nombre)
            self.assertEqual(
                kp["campos"]["Q"]["K"], kp["campos"]["F3"]["K"], nombre)

    def test_evaluaciones(self):
        for nombre, datos in self.testigos.items():
            kp = datos["k_polinomio"]
            self.assertEqual(kp["campos"]["Q"]["evaluacion_0"], 1, nombre)
            self.assertEqual(kp["campos"]["Q"]["evaluacion_1"], 0, nombre)
            self.assertTrue(kp["evaluacion_0_ok"], nombre)
            self.assertTrue(kp["evaluacion_1_ok"], nombre)

    def test_rp2_cancelacion_f2(self):
        kp = self.testigos["rp2"]["k_polinomio"]
        self.assertEqual(kp["campos"]["Q"]["K"], [1, 0, 0, -10, 15, -6])
        self.assertEqual(kp["campos"]["F2"]["K"], [1, 0, 0, -10, 15, -6])
        self.assertEqual(kp["campos"]["F3"]["K"], [1, 0, 0, -10, 15, -6])
        self.assertEqual(kp["diferencia_F2"],
                         [[3, 6, 1], [4, 6, 1]])
        self.assertEqual(kp["diferencia_F3"], [])

    def test_k_conocidos(self):
        esperado = {
            "ciclo_3_frustrado": [1, -3, 3, -1],
            "esfera_2": [1, -4, 6, -4, 1],
            "c3_join_c3": [1, 0, -9, 18, -15, 6, -1],
            "dos_triangulos": [1, 0, -9, 18, -15, 6, -1],
            "agujereado_3": [1, -1],
        }
        for nombre, K in esperado.items():
            self.assertEqual(
                self.testigos[nombre]["k_polinomio"]["campos"]["Q"]["K"],
                K, nombre)

    def test_factor_h(self):
        for nombre, datos in self.testigos.items():
            kp = datos["k_polinomio"]
            self.assertEqual(kp["campos"]["Q"]["K"], kp["factor"], nombre)


class PruebasMorseReducido(Base):
    def test_vectores_criticos(self):
        esperado = {
            "ciclo_3_frustrado": [1, 1, 0],
            "esfera_2": [1, 0, 1, 0],
            "hipergrafo_ternario": [1, 0, 1, 0],
            "c3_join_c3": [1, 0, 0, 1, 0, 0],
            "dos_triangulos": [1, 0, 0, 1, 0, 0],
            "rp2": [1, 1, 1, 0, 0, 0],
            "toro_7": [1, 2, 1, 0, 0, 0, 0],
        }
        for nombre, vector in esperado.items():
            morse = self.testigos[nombre]["morse_reducido"]
            self.assertEqual(morse["vector_critico"], vector, nombre)
            self.assertTrue(morse["d_cuadrado"], nombre)
            self.assertTrue(morse["homologia_ok"], nombre)

    def test_rp2_torsion(self):
        morse = self.testigos["rp2"]["morse_reducido"]
        self.assertEqual(morse["betti_Morse"], morse["betti_K"])
        self.assertEqual(morse["torsion_Morse"], morse["torsion_K"])
        self.assertEqual(morse["torsion_Morse"][2], [2])
        grados = {m["grado"]: m for m in morse["matrices"]}
        self.assertEqual(grados[2]["matriz"], [[2]])
        self.assertEqual(grados[2]["factores"], [2])
        self.assertEqual(grados[2]["rango"], 1)

    def test_toro_matrices_nulas(self):
        morse = self.testigos["toro_7"]["morse_reducido"]
        self.assertEqual(morse["vector_critico"], [1, 2, 1, 0, 0, 0, 0])
        for matriz in morse["matrices"]:
            self.assertEqual(matriz["rango"], 0, matriz["grado"])
            self.assertEqual(matriz["factores"], [], matriz["grado"])

    def test_torsion_de_todos(self):
        for nombre, datos in self.testigos.items():
            morse = datos["morse_reducido"]
            self.assertEqual(morse["torsion_Morse"], morse["torsion_K"],
                             nombre)


class PruebasSintesis(Base):
    def test_conservacion_por_grado(self):
        for nombre, datos in self.testigos.items():
            sintesis = datos["sintesis"]
            self.assertTrue(sintesis["conservacion_ok"], nombre)
            self.assertTrue(sintesis["k_invariante_ok"], nombre)
            self.assertTrue(sintesis["torsion_ok"], nombre)
            for grado in sintesis["grados"]:
                self.assertTrue(grado["ok"], (nombre, grado["grado"]))
                self.assertEqual(
                    grado["criticas"],
                    grado["rango_superior"] + grado["rango_inferior"]
                    + grado["beta"], (nombre, grado["grado"]))
                self.assertEqual(
                    grado["traza_harm"], str(grado["beta"]),
                    (nombre, grado["grado"]))

    def test_auditoria(self):
        aud = self.auditoria
        self.assertEqual(
            [(f["n"], f["complejos"], f["propios"], f["fallos"])
             for f in aud["por_n"]],
            [(2, 5, 4, 0), (3, 19, 18, 0), (4, 167, 166, 0)])
        self.assertEqual(aud["propios"], 188)
        self.assertEqual(aud["fallos"], [])
        self.assertTrue(aud["se_cumple"])

    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
        cierre = leyes["H_UNI_83"]
        self.assertTrue(cierre["sin_float"])
        self.assertTrue(cierre["sin_rutas_absolutas"])
        self.assertTrue(cierre["leyes_ok"])
        self.assertTrue(cierre["corpus_ok"])

    def test_limites_y_cierre(self):
        limites = self.bloque["limites"]
        self.assertEqual(limites["testigos"], 10)
        self.assertEqual(limites["campos"], 3)
        self.assertEqual(limites["complejos_propios"], 188)
        self.assertEqual(limites["leyes"], 5)
        self.assertGreater(limites["grados_moore_penrose"], 0)
        self.assertGreater(limites["ciclos_energia"], 0)
        self.assertTrue(self.bloque["todas"])
        self.assertTrue(isinstance(self.bloque["lectura"], str))

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))


class PruebasRecibo(Base):
    def test_bloque_registrado(self):
        self.assertIn(CLAVE, self.recibo)
        self.assertEqual(json_canonico(self.recibo[CLAVE]),
                         json_canonico(self.bloque))
        self.assertEqual(self.recibo["version"], "0.20.0")

    def test_sello(self):
        self.assertTrue(verificar_sello(self.recibo))

    def test_estructura(self):
        resultado = verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("mpk_presente", "mpk_todas", "mpk_auditoria",
                          "mpk_limites", "mpk_cierre"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        for nombre in sorted(TESTIGOS):
            datos = self.testigos[nombre]
            recomputado = autonomo._mpk_analizar(
                nombre, datos["vertices"], datos)
            self.assertEqual(json_canonico(recomputado),
                             json_canonico(datos), nombre)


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

    def test_mutacion_traza_armonica(self):
        self._mutado(
            lambda b: b["testigos"]["esfera_2"]["moore_penrose"]
            ["grados"][0].__setitem__("traza_harm", "2"))

    def test_mutacion_pseudoinverso(self):
        self._mutado(
            lambda b: b["testigos"]["toro_7"]["moore_penrose"]
            ["grados"][1].__setitem__("traza_pseudoinverso", "0"))

    def test_mutacion_k_f2(self):
        self._mutado(
            lambda b: b["testigos"]["rp2"]["k_polinomio"]["campos"]
            ["F2"]["K"].__setitem__(0, 0))

    def test_mutacion_torsion_morse(self):
        self._mutado(
            lambda b: b["testigos"]["rp2"]["morse_reducido"]
            ["torsion_Morse"].__setitem__(2, []))

    def test_mutacion_matriz_morse(self):
        self._mutado(
            lambda b: b["testigos"]["rp2"]["morse_reducido"]["matrices"][1]
            ["matriz"][0].__setitem__(0, 1))

    def test_mutacion_sintesis(self):
        self._mutado(
            lambda b: b["testigos"]["ciclo_3_frustrado"]["sintesis"]
            ["grados"][1].__setitem__("beta", 0))

    def test_mutacion_auditoria(self):
        self._mutado(
            lambda b: b.__setitem__("auditoria_exhaustiva", {
                "n_max": 4, "por_n": [], "propios": 187, "fallos": [],
                "se_cumple": True}))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["testigos"]["toro_7"]["sintesis"]["grados"][0]
            .__setitem__("traza_harm", "0"),
            recalcular=True)

    def test_autonomo_rechaza_testigo_mutado(self):
        mutado = self._mutado(
            lambda b: b["testigos"]["rp2"]["morse_reducido"]
            ["torsion_Morse"].__setitem__(2, []))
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
            self.assertIn("mpk_testigo", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.20.0")


class PruebasCompatibilidad(unittest.TestCase):
    """Las secciones ``v0.1.0``-``v0.18.0`` deben ser identicas a ``03f46b7``."""

    def test_secciones_previas_identicas(self):
        referencia = "03f46b734eefd3234ec686f0dc56013255926814"
        sonda = subprocess.run(
            ["git", "-C", RAIZ, "rev-parse", "--verify",
             referencia + "^{commit}"],
            capture_output=True, text=True)
        if sonda.returncode != 0:
            self.skipTest("la referencia %s no esta disponible" % referencia)
        tmp = tempfile.mkdtemp(prefix="puente-compat-")
        arbol = os.path.join(tmp, "arbol")
        try:
            add = subprocess.run(
                ["git", "-C", RAIZ, "worktree", "add", "--detach", arbol,
                 referencia],
                capture_output=True, text=True)
            if add.returncode != 0:
                self.skipTest("no se pudo crear el arbol de trabajo")
            viejo = subprocess.run(
                [sys.executable, "-B", "-c",
                 "import sys; sys.path.insert(0,'src'); "
                 "from puente_unificado.recibo import construir_recibo; "
                 "from puente_unificado.exacto import json_canonico; "
                 "print(json_canonico(construir_recibo()))"],
                cwd=arbol, capture_output=True, text=True)
            self.assertEqual(viejo.returncode, 0, viejo.stderr)
            anterior = json.loads(viejo.stdout)
            actual = _cache()["recibo"]
            self.assertEqual(anterior["version"], "0.18.0")
            for clave, valor in anterior.items():
                if clave in ("version", "sha256"):
                    continue
                self.assertEqual(json_canonico(valor), json_canonico(
                    actual[clave]), clave)
        finally:
            subprocess.run(
                ["git", "-C", RAIZ, "worktree", "remove", "--force", arbol],
                capture_output=True, text=True)
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
