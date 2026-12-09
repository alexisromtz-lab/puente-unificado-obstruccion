"""Pruebas del bloque Morse-Betti, pseudo-determinante y Dehn-Sommerville."""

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
    morse_betti_determinante_dehn as mbd,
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

CLAVE = "morse_betti_determinante_dehn"
TESTIGOS = {
    "agujereado_3", "agujereado_4", "c3_join_c3", "ciclo_3_frustrado",
    "dos_triangulos", "esfera_2", "hipergrafo_ternario", "rp2", "toro_7",
    "triangulo_con_arista",
}
LEYES = ("H_UNI_84", "H_UNI_85", "H_UNI_86", "H_UNI_87", "H_UNI_88")

_CACHE = {}


def _cache():
    if not _CACHE:
        _CACHE["bloque"] = mbd.construir_morse_betti_determinante_dehn()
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


class PruebasMorseBetti(Base):
    def test_grupos(self):
        self.assertEqual(set(self.testigos), TESTIGOS)
        self.assertEqual(
            set(self.bloque["limites"]),
            {"testigos", "campos", "grados_morse_betti",
             "pseudo_determinantes", "h_vectores", "complejos_propios",
             "leyes"})
        for nombre, datos in self.testigos.items():
            self.assertTrue(datos["se_cumple"], nombre)
            self.assertTrue(datos["morse_betti"]["se_cumple"], nombre)

    def test_vectores_criticos(self):
        esperado = {
            "agujereado_3": [1],
            "agujereado_4": [1],
            "c3_join_c3": [1, 0, 0, 1],
            "ciclo_3_frustrado": [1, 1],
            "dos_triangulos": [1, 0, 0, 1],
            "esfera_2": [1, 0, 1],
            "hipergrafo_ternario": [1, 0, 1],
            "rp2": [1, 1, 1],
            "toro_7": [1, 2, 1],
            "triangulo_con_arista": [1],
        }
        for nombre, vector in esperado.items():
            self.assertEqual(
                self.testigos[nombre]["morse_betti"]["vector_critico"],
                vector, nombre)

    def test_identidad_en_tres_cuerpos(self):
        for nombre, datos in self.testigos.items():
            morse = datos["morse_betti"]
            for etiqueta in ("Q", "F2", "F3"):
                campo = morse["campos"][etiqueta]
                self.assertTrue(campo["identidad_ok"], (nombre, etiqueta))
                self.assertTrue(campo["grados_ok"], (nombre, etiqueta))
                self.assertTrue(campo["q_no_negativos"],
                                (nombre, etiqueta))
                desplazado = campo["Q"][:]
                producto = [0] * (len(desplazado) + 1)
                for i, q in enumerate(desplazado):
                    producto[i] += q
                    producto[i + 1] += q
                self.assertEqual(
                    [campo["P_Morse"][i] - campo["P_betti"][i]
                     for i in range(len(desplazado))],
                    producto[:len(desplazado)], (nombre, etiqueta))

    def test_rp2_bifurcacion(self):
        morse = self.testigos["rp2"]["morse_betti"]
        self.assertTrue(morse["bifurcacion_perfecta_F2"])
        self.assertEqual(morse["campos"]["F2"]["Q"], [0, 0, 0])
        self.assertEqual(morse["campos"]["Q"]["Q"], [0, 1, 0])
        self.assertEqual(morse["campos"]["F3"]["Q"], [0, 1, 0])

    def test_perfectos_sobre_q(self):
        for nombre, datos in self.testigos.items():
            morse = datos["morse_betti"]
            if nombre == "rp2":
                continue
            self.assertEqual(morse["campos"]["Q"]["Q"],
                             [0] * len(morse["campos"]["Q"]["Q"]),
                             nombre)


class PruebasPseudoDeterminante(Base):
    def test_det_estrella_conocidos(self):
        esperado = {
            "rp2": ["7776", "40310784", "5184"],
            "toro_7": ["117649", "83047723206", "705894"],
            "esfera_2": ["64", "4096", "64"],
            "ciclo_3_frustrado": ["9", "9"],
        }
        for nombre, dets in esperado.items():
            grados = self.testigos[nombre]["pseudo_determinante"]["grados"]
            self.assertEqual(
                [g["det_estrella"] for g in grados], dets, nombre)

    def test_trazas_pseudoinverso(self):
        esperado = {
            "rp2": ["5/6", "20/3", "35/6"],
            "toro_7": ["6/7", "37/6", "223/42"],
            "esfera_2": ["3/4", "3/2", "3/4"],
            "ciclo_3_frustrado": ["2/3", "2/3"],
        }
        for nombre, trazas in esperado.items():
            grados = self.testigos[nombre]["pseudo_determinante"]["grados"]
            self.assertEqual(
                [g["traza_pseudoinverso"] for g in grados], trazas, nombre)

    def test_caracteristica_y_rango(self):
        for nombre, datos in self.testigos.items():
            for grado in datos["pseudo_determinante"]["grados"]:
                self.assertTrue(grado["consistencia_ok"],
                                (nombre, grado["grado"]))
                self.assertTrue(grado["divisibilidad_ok"],
                                (nombre, grado["grado"]))
                self.assertEqual(grado["a"][0], 1,
                                 (nombre, grado["grado"]))
                self.assertEqual(grado["filas"],
                                 grado["rango"] + grado["beta"],
                                 (nombre, grado["grado"]))
                self.assertEqual(len(grado["charpoly"]),
                                 grado["filas"] + 1,
                                 (nombre, grado["grado"]))

    def test_rp2_torsion_divide(self):
        grados = self.testigos["rp2"]["pseudo_determinante"]["grados"]
        divisibles = [g for g in grados
                      if g["cuadrado_torsion"] == "4"]
        self.assertTrue(divisibles)
        for grado in divisibles:
            self.assertEqual(int(grado["det_estrella"]) % 4, 0)


class PruebasDehnSommerville(Base):
    def test_h_conocidos(self):
        esperado = {
            "rp2": [1, 3, 6, 0],
            "toro_7": [1, 4, 10, -1],
            "esfera_2": [1, 1, 1, 1],
            "ciclo_3_frustrado": [1, 1, 1],
            "c3_join_c3": [1, 2, 3, 2, 1],
            "triangulo_con_arista": [1, 1, -1, 0],
        }
        for nombre, h in esperado.items():
            self.assertEqual(
                self.testigos[nombre]["dehn_sommerville"]["h"], h, nombre)

    def test_defecto_exacto(self):
        for nombre, datos in self.testigos.items():
            dehn = datos["dehn_sommerville"]
            D = dehn["D"]
            self.assertEqual(dehn["h_0"], 1, nombre)
            self.assertEqual(dehn["h_D"],
                             ((-1) ** D) * dehn["euler"], nombre)
            self.assertTrue(dehn["defecto_ok"], nombre)
            self.assertTrue(dehn["evaluacion_ok"], nombre)
            self.assertTrue(dehn["suma_ok"], nombre)
            self.assertEqual(dehn["suma_h"],
                             sum(dehn["h"]), nombre)

    def test_esferas_simultaneas(self):
        esferas = sorted(nombre for nombre, datos in self.testigos.items()
                         if datos["dehn_sommerville"]["esfera"])
        self.assertEqual(esferas, [
            "c3_join_c3", "ciclo_3_frustrado", "dos_triangulos",
            "esfera_2", "hipergrafo_ternario"])
        for nombre in esferas:
            dehn = self.testigos[nombre]["dehn_sommerville"]
            self.assertTrue(dehn["simetria"], nombre)
            self.assertEqual(dehn["h"], list(reversed(dehn["h"])), nombre)

    def test_simetria_caracteriza_esferas(self):
        for nombre, datos in self.testigos.items():
            dehn = datos["dehn_sommerville"]
            self.assertTrue(dehn["simetria_ok"], nombre)
            if not dehn["esfera"]:
                self.assertFalse(dehn["simetria"], nombre)


class PruebasSintesis(Base):
    def test_hodge_morse_por_grado(self):
        for nombre, datos in self.testigos.items():
            sintesis = datos["sintesis"]
            self.assertTrue(sintesis["hodge_morse_ok"], nombre)
            self.assertTrue(sintesis["det_traza_ok"], nombre)
            self.assertTrue(sintesis["dehn_ok"], nombre)
            for grado in sintesis["grados"]:
                self.assertTrue(grado["ok"], (nombre, grado["grado"]))
                self.assertEqual(
                    grado["criticas"],
                    grado["rango_superior"] + grado["rango_inferior"]
                    + grado["beta"], (nombre, grado["grado"]))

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
        cierre = leyes["H_UNI_88"]
        self.assertTrue(cierre["sin_float"])
        self.assertTrue(cierre["sin_rutas_absolutas"])
        self.assertTrue(cierre["leyes_ok"])

    def test_limites_y_cierre(self):
        limites = self.bloque["limites"]
        self.assertEqual(limites["testigos"], 10)
        self.assertEqual(limites["campos"], 3)
        self.assertEqual(limites["complejos_propios"], 188)
        self.assertEqual(limites["leyes"], 5)
        self.assertGreater(limites["grados_morse_betti"], 0)
        self.assertGreater(limites["pseudo_determinantes"], 0)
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
        self.assertEqual(self.recibo["version"], "0.24.0")

    def test_sello(self):
        self.assertTrue(verificar_sello(self.recibo))

    def test_estructura(self):
        resultado = verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("mbd_presente", "mbd_todas", "mbd_auditoria",
                          "mbd_limites", "mbd_cierre",
                          "mbd_rp2_bifurcacion", "mbd_esfera_simetria"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        for nombre in sorted(TESTIGOS):
            datos = self.testigos[nombre]
            recomputado = autonomo._mbd_analizar(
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

    def test_mutacion_q_f2(self):
        self._mutado(
            lambda b: b["testigos"]["rp2"]["morse_betti"]["campos"]
            ["F2"]["Q"].__setitem__(1, 1))

    def test_mutacion_det_estrella(self):
        self._mutado(
            lambda b: b["testigos"]["rp2"]["pseudo_determinante"]["grados"]
            [1].__setitem__("det_estrella", "1"))

    def test_mutacion_traza_pseudoinverso(self):
        self._mutado(
            lambda b: b["testigos"]["toro_7"]["pseudo_determinante"]
            ["grados"][1].__setitem__("traza_pseudoinverso", "0"))

    def test_mutacion_h_vector(self):
        self._mutado(
            lambda b: b["testigos"]["esfera_2"]["dehn_sommerville"]
            ["h"].__setitem__(1, 2))

    def test_mutacion_simetria(self):
        self._mutado(
            lambda b: b["testigos"]["esfera_2"]["dehn_sommerville"]
            .__setitem__("simetria", False))

    def test_mutacion_defecto(self):
        self._mutado(
            lambda b: b["testigos"]["triangulo_con_arista"]
            ["dehn_sommerville"].__setitem__("defecto_ok", False))

    def test_mutacion_sintesis(self):
        self._mutado(
            lambda b: b["testigos"]["c3_join_c3"]["sintesis"]["grados"]
            [0].__setitem__("ok", False))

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
            lambda b: b["testigos"]["toro_7"]["dehn_sommerville"]["h"]
            .__setitem__(0, 2),
            recalcular=True)

    def test_autonomo_rechaza_testigo_mutado(self):
        mutado = self._mutado(
            lambda b: b["testigos"]["rp2"]["pseudo_determinante"]["grados"]
            [1].__setitem__("det_estrella", "1"))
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
            self.assertIn("mbd_testigo", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.24.0")


class PruebasCompatibilidad(unittest.TestCase):
    """Las secciones ``v0.1.0``-``v0.19.0`` deben ser identicas a ``664296d``."""

    def test_secciones_previas_identicas(self):
        referencia = "664296d3bec03b474d0550147d83bac41d89e787"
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
            self.assertEqual(anterior["version"], "0.19.0")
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
