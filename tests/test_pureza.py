"""Pruebas de pureza: sin float, sin red, sin reloj y sin rutas locales."""

import ast
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

PROHIBIDOS = {
    "socket", "ssl", "http", "urllib", "requests", "ftplib", "smtplib",
    "telnetlib", "asyncio", "time", "datetime", "random", "secrets",
}


def archivos_python():
    for base in ("src", "tests"):
        for dirpath, dirnames, filenames in os.walk(os.path.join(RAIZ, base)):
            dirnames[:] = [d for d in dirnames if d != "__pycache__"]
            for nombre in sorted(filenames):
                if nombre.endswith(".py"):
                    yield os.path.join(dirpath, nombre)
    for nombre in ("puente.py", "verificar_unificacion_autonomo.py"):
        ruta = os.path.join(RAIZ, nombre)
        if os.path.exists(ruta):
            yield ruta


class PruebasPureza(unittest.TestCase):
    def test_todos_los_archivos_compilan(self):
        for ruta in archivos_python():
            with open(ruta, "r", encoding="utf-8") as fh:
                fuente = fh.read()
            compile(fuente, ruta, "exec")

    def test_cero_literales_float(self):
        for ruta in archivos_python():
            with open(ruta, "r", encoding="utf-8") as fh:
                arbol = ast.parse(fh.read(), ruta)
            for nodo in ast.walk(arbol):
                if isinstance(nodo, ast.Constant):
                    self.assertNotIsInstance(
                        nodo.value, float, "%s:%s" % (ruta, nodo.lineno))

    def test_sin_importaciones_de_red_reloj_o_azar(self):
        for ruta in archivos_python():
            if "tests" + os.sep in ruta:
                continue
            with open(ruta, "r", encoding="utf-8") as fh:
                arbol = ast.parse(fh.read(), ruta)
            for nodo in ast.walk(arbol):
                if isinstance(nodo, ast.Import):
                    for alias in nodo.names:
                        self.assertNotIn(alias.name.split(".")[0], PROHIBIDOS,
                                         "%s:%s" % (ruta, nodo.lineno))
                elif isinstance(nodo, ast.ImportFrom) and nodo.level == 0:
                    self.assertNotIn((nodo.module or "").split(".")[0],
                                     PROHIBIDOS,
                                     "%s:%s" % (ruta, nodo.lineno))

    def test_sin_rutas_absolutas_en_el_codigo(self):
        marcas = ["/" + "Users/", "/" + "home/", "$" + "HOME",
                  "file" + "://"]
        for ruta in archivos_python():
            with open(ruta, "r", encoding="utf-8") as fh:
                fuente = fh.read()
            for marca in marcas:
                self.assertNotIn(marca, fuente, ruta)

    def test_sin_subprocesos_en_la_biblioteca(self):
        for ruta in archivos_python():
            if "tests" + os.sep in ruta:
                continue
            with open(ruta, "r", encoding="utf-8") as fh:
                fuente = fh.read()
            self.assertNotIn("subprocess", fuente, ruta)
            self.assertNotIn("os.system", fuente, ruta)
            self.assertNotIn("eval(", fuente, ruta)

    def test_no_queda_pycache(self):
        encontrados = []
        for dirpath, dirnames, filenames in os.walk(RAIZ):
            dirnames[:] = [d for d in dirnames if d != ".git"]
            if os.path.basename(dirpath) == "__pycache__":
                encontrados.append(dirpath)
        self.assertEqual(encontrados, [])

    def test_cada_lente_expone_analizar(self):
        from puente_unificado import (algebra_fp, bellman_exacto,
                                      cohomologia_stokes, frontera_entera,
                                      juegos_kkt)
        for modulo in (algebra_fp, bellman_exacto, cohomologia_stokes,
                       frontera_entera, juegos_kkt):
            self.assertTrue(callable(getattr(modulo, "analizar", None)),
                            modulo.__name__)


if __name__ == "__main__":
    unittest.main()
