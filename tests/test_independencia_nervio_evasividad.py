"""Pruebas de independencia, nervio y evasividad (v0.17.0)."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import (  # noqa: E402
    __version__,
    independencia_nervio_evasividad as ine,
)
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
    sellar,
    verificar_sello,
)
from puente_unificado.nucleo_fraccionario_obstruccion import (  # noqa: E402
    _caras_desde_facetas,
)
from puente_unificado.recibo import construir_recibo  # noqa: E402
from puente_unificado.verificador import (  # noqa: E402
    verificar,
    verificar_estructura,
)

CLAVE = "independencia_nervio_y_evasividad"
TESTIGOS = {
    "ciclo_3_frustrado", "esfera_2", "hipergrafo_ternario", "c3_join_c3",
    "dos_triangulos", "rp2", "toro_7",
}
CONTROLES = {"agujereado_3", "agujereado_4", "triangulo_con_arista"}

_CACHE = {}


def _cache():
    """Construye una sola vez el bloque y el recibo para todas las clases."""
    if not _CACHE:
        _CACHE["bloque"] = ine.construir_independencia_nervio_evasividad()
        _CACHE["recibo"] = construir_recibo()
        _CACHE["auditoria_n5"] = ine.auditoria_exhaustiva(5)
    return _CACHE


def _caras(n, facetas):
    return frozenset(_caras_desde_facetas(facetas))


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cache = _cache()
        cls.bloque = cache["bloque"]
        cls.recibo = cache["recibo"]
        cls.auditoria_n5 = cache["auditoria_n5"]
        cls.testigos = cls.bloque["testigos"]
        cls.controles = cls.bloque["controles"]


class PruebasPolinomio(Base):
    def test_siete_testigos(self):
        self.assertEqual(set(self.testigos), TESTIGOS)
        self.assertEqual(set(self.controles), CONTROLES)
        for datos in self.testigos.values():
            self.assertTrue(datos["aplica"])
            self.assertTrue(datos["se_cumple"])

    def test_figuras_del_corpus(self):
        esperado = {
            "ciclo_3_frustrado": (3, 7, [1, 3, 3, 0], 0, -1),
            "esfera_2": (4, 15, [1, 4, 6, 4, 0], 2, 1),
            "hipergrafo_ternario": (4, 15, [1, 4, 6, 4, 0], 2, 1),
            "c3_join_c3": (6, 49, [1, 6, 15, 18, 9, 0, 0], 0, -1),
            "dos_triangulos": (6, 49, [1, 6, 15, 18, 9, 0, 0], 0, -1),
            "rp2": (6, 32, [1, 6, 15, 10, 0, 0, 0], 1, 0),
            "toro_7": (7, 43, [1, 7, 21, 14, 0, 0, 0, 0], 0, -1),
        }
        for nombre, (n, caras, f, euler, euler_red) in esperado.items():
            datos = self.testigos[nombre]
            self.assertEqual(datos["vertices"], n, nombre)
            self.assertEqual(datos["caras"], caras, nombre)
            self.assertEqual(datos["f_vector"], f, nombre)
            self.assertEqual(datos["euler"], euler, nombre)
            self.assertEqual(datos["euler_reducida"], euler_red, nombre)

    def test_identidades_del_polinomio(self):
        for grupo in (self.testigos, self.controles):
            for nombre, datos in grupo.items():
                self.assertEqual(datos["polinomio_en_uno"],
                                 datos["caras"], nombre)
                self.assertEqual(datos["polinomio_en_menos_uno"],
                                 1 - datos["euler"], nombre)
                self.assertEqual(datos["polinomio_en_menos_uno"],
                                 -datos["euler_reducida"], nombre)
                self.assertTrue(datos["bloqueador_ok"], nombre)
                f = datos["f_vector"]
                self.assertEqual(sum(f), datos["caras"], nombre)
                self.assertEqual(
                    sum((-1) ** k * f[k] for k in range(len(f))),
                    1 - datos["euler"], nombre)

    def test_bloqueador_por_complemento(self):
        for nombre, datos in self.testigos.items():
            n = datos["vertices"]
            caras = _caras(n, datos["facetas"])
            total = (1 << n) - 1
            minimos = datos["minimales_no_caras"]
            for S in range(1 << n):
                transversal = all((M & (total ^ S)) != 0 for M in minimos)
                self.assertEqual(S in caras, transversal, (nombre, S))

    def test_simplejo_lleno_no_aplica(self):
        n = 3
        caras = frozenset(range(1 << n))
        datos = ine.analizar("lleno", n, caras)
        self.assertFalse(datos["aplica"])

    def test_analizar_es_idempotente(self):
        for nombre, datos in list(self.testigos.items()) + list(
                self.controles.items()):
            n = datos["vertices"]
            caras = _caras(n, datos["facetas"])
            self.assertEqual(
                json_canonico(ine.analizar(nombre, n, caras, datos["facetas"])),
                json_canonico(datos), nombre)


class PruebasNervio(Base):
    def test_dualidad_de_alexander(self):
        for nombre, datos in list(self.testigos.items()) + list(
                self.controles.items()):
            n = datos["vertices"]
            nervio = datos["nervio"]
            self.assertTrue(nervio["identidad_ok"], nombre)
            self.assertTrue(nervio["lema_nervio_ok"], nombre)
            self.assertTrue(nervio["cono_implica_lleno"], nombre)
            for clave in ("Q", "F2", "F3"):
                betti = nervio["betti"][clave]
                delta = nervio["delta"]["betti"][clave]
                for k in range(0, n - 2):
                    self.assertEqual(betti[k], delta[n - k - 3],
                                     (nombre, clave, k))

    def test_nervio_directo_y_estrella(self):
        for nombre, datos in list(self.testigos.items()) + list(
                self.controles.items()):
            nervio = datos["nervio"]
            if nervio["modo"] == "directo":
                self.assertTrue(nervio["acorde_delta_estrella"], nombre)
                self.assertEqual(nervio["caras"],
                                 sum(nervio["f_vector"]), nombre)

    def test_toro_7_por_lema_del_nervio(self):
        datos = self.testigos["toro_7"]
        nervio = datos["nervio"]
        self.assertEqual(len(datos["minimales_no_caras"]), 21)
        self.assertEqual(nervio["vertices"], 21)
        self.assertEqual(nervio["caras"], 27483)
        self.assertEqual(nervio["modo"], "nerve_lemma")
        self.assertEqual(nervio["betti"]["Q"], [0, 0, 1, 2, 0])
        self.assertEqual(nervio["betti"]["F2"], [0, 0, 1, 2, 0])
        self.assertEqual(nervio["delta"]["betti"]["Q"], [0, 2, 1, 0, 0])
        self.assertTrue(nervio["lema_nervio_ok"])

    def test_rp2_nervio_directo(self):
        datos = self.testigos["rp2"]
        nervio = datos["nervio"]
        self.assertEqual(nervio["vertices"], 10)
        self.assertEqual(nervio["caras"], 152)
        self.assertEqual(nervio["modo"], "directo")
        self.assertEqual(nervio["betti"]["F2"], [0, 1, 1, 0])
        self.assertEqual(nervio["betti"]["Q"], [0, 0, 0, 0])

    def test_cono_implica_simplejo_lleno(self):
        for nombre, datos in self.testigos.items():
            nervio = datos["nervio"]
            if nervio["cono"]:
                self.assertTrue(nervio["lleno"], nombre)
                self.assertTrue(nervio["contratil_lleno"], nombre)


class PruebasFraccionario(Base):
    def test_certificado_primal_dual(self):
        for nombre, datos in list(self.testigos.items()) + list(
                self.controles.items()):
            n = datos["vertices"]
            frac = datos["fraccionario"]
            caras = _caras(n, datos["facetas"])
            maximales = ine._maximales(ine._independientes(n, caras))
            y = [Fraction(v) for v in frac["y"]]
            w = [Fraction(v) for v in frac["w"]]
            self.assertEqual(len(y), len(maximales), nombre)
            self.assertEqual(len(w), n, nombre)
            for v in range(n):
                self.assertGreaterEqual(
                    sum(y[j] for j, S in enumerate(maximales) if (S >> v) & 1),
                    1, (nombre, v))
            self.assertEqual(sum(y), Fraction(frac["chi_f"]), nombre)
            for S in maximales:
                self.assertLessEqual(
                    sum(w[v] for v in range(n) if (S >> v) & 1), 1,
                    (nombre, S))
            self.assertEqual(sum(w), Fraction(frac["omega_f"]), nombre)
            self.assertEqual(Fraction(frac["chi_f"]),
                             Fraction(frac["omega_f"]), nombre)
            self.assertTrue(frac["primal_ok"], nombre)
            self.assertTrue(frac["cubre"], nombre)
            self.assertTrue(frac["dual_ok"], nombre)
            self.assertTrue(frac["dualidad_ok"], nombre)

    def test_sandwich_entero(self):
        for nombre, datos in list(self.testigos.items()) + list(
                self.controles.items()):
            frac = datos["fraccionario"]
            chi_f = Fraction(frac["chi_f"])
            self.assertLessEqual(frac["omega"], chi_f, nombre)
            self.assertLessEqual(chi_f, frac["chi_grafo"], nombre)
            self.assertTrue(frac["sandwich_ok"], nombre)

    def test_figuras_chi_f(self):
        esperado = {
            "ciclo_3_frustrado": ("3", 3, 3),
            "esfera_2": ("4", 4, 4),
            "hipergrafo_ternario": ("4", 4, 4),
            "c3_join_c3": ("6", 6, 6),
            "dos_triangulos": ("6", 6, 6),
            "rp2": ("6", 6, 6),
            "toro_7": ("7", 7, 7),
            "agujereado_3": ("2", 2, 2),
            "agujereado_4": ("3", 3, 3),
            "triangulo_con_arista": ("3", 3, 3),
        }
        for nombre, (chi_f, omega, chi) in esperado.items():
            grupo = self.testigos if nombre in self.testigos else self.controles
            frac = grupo[nombre]["fraccionario"]
            self.assertEqual(frac["chi_f"], chi_f, nombre)
            self.assertEqual(frac["omega"], omega, nombre)
            self.assertEqual(frac["chi_grafo"], chi, nombre)
            self.assertTrue(frac["se_cumple"], nombre)


class PruebasEvasividad(Base):
    def test_euler_no_nulo_implica_evasiva(self):
        for nombre, datos in list(self.testigos.items()) + list(
                self.controles.items()):
            evas = datos["evasividad"]
            if evas["euler_reducida"] != 0:
                self.assertTrue(evas["evasiva"], nombre)
                self.assertEqual(evas["profundidad"],
                                 datos["vertices"], nombre)
            self.assertTrue(evas["euler_implica_ok"], nombre)
            self.assertTrue(evas["se_cumple"], nombre)

    def test_controles_no_evasivos_y_colapsables(self):
        for nombre, datos in self.controles.items():
            evas = datos["evasividad"]
            self.assertFalse(evas["evasiva"], nombre)
            self.assertLess(evas["profundidad"], datos["vertices"], nombre)
            self.assertTrue(evas["colapso"]["colapsable"], nombre)
            self.assertEqual(evas["clase"], "no_evasiva_colapsable", nombre)

    def test_rp2_evasiva_sin_euler(self):
        evas = self.testigos["rp2"]["evasividad"]
        self.assertEqual(evas["euler_reducida"], 0)
        self.assertTrue(evas["evasiva"])
        self.assertEqual(evas["profundidad"], 6)
        self.assertEqual(evas["caras_libres_iniciales"], 0)
        self.assertFalse(evas["colapso"]["colapsable"])
        self.assertEqual(evas["clase"], "evasiva_sin_euler")
        self.assertTrue(evas["clase_ok"])

    def test_profundidades(self):
        esperado = {
            "ciclo_3_frustrado": 3,
            "esfera_2": 4,
            "hipergrafo_ternario": 4,
            "c3_join_c3": 6,
            "dos_triangulos": 6,
            "rp2": 6,
            "toro_7": 7,
            "agujereado_3": 1,
            "agujereado_4": 1,
            "triangulo_con_arista": 3,
        }
        for nombre, profundidad in esperado.items():
            grupo = self.testigos if nombre in self.testigos else self.controles
            self.assertEqual(grupo[nombre]["evasividad"]["profundidad"],
                             profundidad, nombre)


class PruebasBloque(Base):
    def test_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"testigos", "controles", "auditoria_exhaustiva", "leyes",
             "todas", "limites", "lectura"})

    def test_leyes_cinco(self):
        leyes = self.bloque["leyes"]
        for nombre in ("H_UNI_68", "H_UNI_69", "H_UNI_70", "H_UNI_71",
                       "H_UNI_72"):
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
        self.assertTrue(leyes["todas"])
        self.assertTrue(self.bloque["todas"])

    def test_auditoria_en_bloque(self):
        auditoria = self.bloque["auditoria_exhaustiva"]
        self.assertEqual(auditoria["propios"], 188)
        self.assertTrue(auditoria["se_cumple"])
        self.assertEqual(
            [(f["n"], f["complejos"], f["propios"], f["fallos"])
             for f in auditoria["por_n"]],
            [(2, 5, 4, 0), (3, 19, 18, 0), (4, 167, 166, 0)])

    def test_limites_y_lectura(self):
        self.assertEqual(len(self.bloque["limites"]), 5)
        self.assertIn("nervio", self.bloque["limites"])
        self.assertIsInstance(self.bloque["lectura"], str)
        self.assertTrue(self.bloque["lectura"])

    def test_determinista(self):
        self.assertEqual(
            json_canonico(self.bloque),
            json_canonico(ine.construir_independencia_nervio_evasividad()))

    def test_sin_float(self):
        self.assertFalse(contiene_float(self.bloque))

    def test_sin_rutas_absolutas(self):
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_recibo_contiene_bloque(self):
        self.assertIn(CLAVE, self.recibo)
        self.assertEqual(self.recibo["version"], "0.27.0")
        self.assertTrue(self.recibo[CLAVE]["todas"])
        resultado = verificar_estructura(self.recibo)
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("ine_presente", "ine_grupos", "ine_auditoria",
                          "ine_leyes_todas", "ine_todas"):
            self.assertIn(requerido, nombres)


class PruebasAuditoria(Base):
    def test_exhaustiva_n5(self):
        auditoria = self.auditoria_n5
        self.assertTrue(auditoria["se_cumple"])
        self.assertEqual(auditoria["propios"], 7767)
        self.assertEqual(auditoria["fallos"], [])
        self.assertEqual(
            [(f["n"], f["complejos"], f["propios"], f["evasivas"],
              f["no_evasivas"], f["euler_no_nulo"], f["fallos"])
             for f in auditoria["por_n"]],
            [(2, 5, 4, 2, 2, 2, 0),
             (3, 19, 18, 9, 9, 9, 0),
             (4, 167, 166, 102, 64, 98, 0),
             (5, 7580, 7579, 6114, 1465, 5724, 0)])

    def test_n5_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.auditoria_n5))
        self.assertFalse(contiene_ruta_absoluta(self.auditoria_n5))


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

    def test_mutacion_betti_nervio_resellada_falla(self):
        self._mutado(
            lambda b: b["testigos"]["toro_7"]["nervio"]["betti"][
                "Q"].__setitem__(2, 0))

    def test_mutacion_profundidad_resellada_falla(self):
        self._mutado(
            lambda b: b["testigos"]["toro_7"]["evasividad"].__setitem__(
                "profundidad", 6))

    def test_mutacion_f_vector_resellada_falla(self):
        self._mutado(
            lambda b: b["testigos"]["rp2"]["f_vector"].__setitem__(3, 9))

    def test_mutacion_auditoria_resellada_falla(self):
        self._mutado(
            lambda b: b["auditoria_exhaustiva"].__setitem__("propios", 187))

    def test_mutacion_leyes_resellada_falla(self):
        def mutar(bloque):
            bloque["leyes"]["H_UNI_70"]["se_cumple"] = False
            bloque["leyes"]["todas"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_chi_f_recomputo_falla(self):
        self._mutado(
            lambda b: b["testigos"]["rp2"]["fraccionario"].__setitem__(
                "chi_f", "7"),
            recalcular=True)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["controles"]["agujereado_4"]["fraccionario"][
                "y"].__setitem__(0, "0"),
            recalcular=True)

    def test_autonomo_rechaza_testigo_mutado(self):
        mutado = self._mutado(
            lambda b: b["testigos"]["rp2"]["fraccionario"].__setitem__(
                "chi_f", "7"))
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
            self.assertIn("ine_testigo", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.27.0")


class PruebasCompatibilidad(unittest.TestCase):
    """Las secciones ``v0.1.0``-``v0.16.0`` deben ser identicas a ``f94cce6``."""

    def test_secciones_previas_identicas(self):
        referencia = "f94cce6"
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
            self.assertEqual(anterior["version"], "0.16.0")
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
