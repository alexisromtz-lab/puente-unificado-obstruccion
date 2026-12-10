"""Pruebas de la cache determinista del recibo (``v0.31.x``, ``PUENTE_CACHE``).

Todo se prueba con un directorio temporal via ``PUENTE_CACHE_DIR``; nunca se
escribe en el repositorio ni se llama a la construccion real del recibo.
"""

import json
import os
import pathlib
import sys
import tempfile
import unittest
from unittest import mock

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import cache_recibo as cr  # noqa: E402
from puente_unificado import recibo as rc  # noqa: E402
from puente_unificado.exacto import json_canonico, sellar  # noqa: E402

VERSION = "0.31.0"


class PruebasCacheRecibo(unittest.TestCase):
    def setUp(self):
        self._temporal = tempfile.TemporaryDirectory()
        self.addCleanup(self._temporal.cleanup)
        self._entorno = {k: os.environ.get(k) for k in
                         (cr.VARIABLE, cr.VARIABLE_DIR)}
        os.environ[cr.VARIABLE_DIR] = self._temporal.name
        os.environ.pop(cr.VARIABLE, None)

    def tearDown(self):
        for clave, valor in self._entorno.items():
            if valor is None:
                os.environ.pop(clave, None)
            else:
                os.environ[clave] = valor

    # -- clave determinista ------------------------------------------------
    def test_huella_determinista_y_hex(self):
        primera = cr.huella()
        segunda = cr.huella()
        self.assertEqual(primera, segunda)
        self.assertEqual(len(primera), 64)
        int(primera, 16)

    def test_clave_depende_de_version(self):
        self.assertNotEqual(cr.clave("0.31.0"), cr.clave("0.31.1"))
        self.assertEqual(cr.clave(VERSION), cr.clave(VERSION))

    def test_huella_cambia_con_un_byte(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = pathlib.Path(tmp) / "a.py"
            ruta.write_text("x = 1\n", encoding="utf-8")
            with mock.patch.object(cr, "paquete", lambda: pathlib.Path(tmp)):
                antes = cr.huella()
                ruta.write_text("x = 2\n", encoding="utf-8")
                despues = cr.huella()
        self.assertNotEqual(antes, despues)

    def test_huella_ignora_pycache(self):
        with tempfile.TemporaryDirectory() as tmp:
            raiz = pathlib.Path(tmp)
            (raiz / "a.py").write_text("x = 1\n", encoding="utf-8")
            with mock.patch.object(cr, "paquete", lambda: raiz):
                antes = cr.huella()
                cache = raiz / "__pycache__"
                cache.mkdir()
                (cache / "a.cpython-39.pyc").write_bytes(b"basura")
                despues = cr.huella()
        self.assertEqual(antes, despues)

    # -- ida y vuelta ------------------------------------------------------
    def test_escritura_y_lectura(self):
        recibo = sellar({"version": VERSION, "dato": [1, 2, 3]})
        clave = cr.clave(VERSION)
        ruta = cr.escribir(clave, recibo)
        self.assertTrue(ruta.exists())
        self.assertEqual(cr.leer(clave, VERSION), recibo)

    def test_lectura_sin_archivo(self):
        self.assertIsNone(cr.leer(cr.clave(VERSION), VERSION))

    def test_archivo_corrupto_se_descarta(self):
        clave = cr.clave(VERSION)
        ruta = cr.ruta(clave)
        ruta.parent.mkdir(parents=True, exist_ok=True)
        ruta.write_text("{ no es json", encoding="utf-8")
        self.assertIsNone(cr.leer(clave, VERSION))

    def test_sello_manipulado_se_descarta(self):
        recibo = sellar({"version": VERSION, "dato": 7})
        recibo["dato"] = 8
        clave = cr.clave(VERSION)
        ruta = cr.ruta(clave)
        ruta.parent.mkdir(parents=True, exist_ok=True)
        ruta.write_text(json_canonico({
            "esquema": cr.ESQUEMA, "clave": clave, "recibo": recibo,
        }), encoding="utf-8")
        self.assertIsNone(cr.leer(clave, VERSION))

    def test_clave_ajena_se_descarta(self):
        recibo = sellar({"version": VERSION})
        clave = cr.clave(VERSION)
        cr.escribir(clave, recibo)
        self.assertIsNone(cr.leer(cr.clave("0.32.0"), VERSION))

    def test_version_distinta_se_descarta(self):
        recibo = sellar({"version": "0.30.0"})
        clave = cr.clave(VERSION)
        cr.escribir(clave, recibo)
        self.assertIsNone(cr.leer(clave, VERSION))

    def test_esquema_distinto_se_descarta(self):
        recibo = sellar({"version": VERSION})
        clave = cr.clave(VERSION)
        ruta = cr.ruta(clave)
        ruta.parent.mkdir(parents=True, exist_ok=True)
        ruta.write_text(json_canonico({
            "esquema": "OTRO", "clave": clave, "recibo": recibo,
        }), encoding="utf-8")
        self.assertIsNone(cr.leer(clave, VERSION))

    # -- interruptor -------------------------------------------------------
    def test_activa_por_entorno(self):
        self.assertFalse(cr.activa())
        for valor in ("1", "true", "YES", " si "):
            os.environ[cr.VARIABLE] = valor
            self.assertTrue(cr.activa(), valor)
        for valor in ("", "0", "no", "off"):
            os.environ[cr.VARIABLE] = valor
            self.assertFalse(cr.activa(), valor)

    def test_directorio_por_entorno(self):
        self.assertEqual(cr.directorio(), pathlib.Path(self._temporal.name))
        os.environ.pop(cr.VARIABLE_DIR, None)
        self.assertEqual(cr.directorio().name, cr.DIRECTORIO)

    # -- integracion con construir_recibo ---------------------------------
    def test_construir_recibo_usa_la_cache(self):
        llamadas = []

        def falso():
            llamadas.append(1)
            return sellar({"version": VERSION, "n": len(llamadas)})

        with mock.patch.object(rc, "_cuerpo_recibo", falso):
            primero = rc.construir_recibo(cache=True)
            segundo = rc.construir_recibo(cache=True)
        self.assertEqual(len(llamadas), 1)
        self.assertEqual(json_canonico(primero), json_canonico(segundo))
        self.assertEqual(primero["sha256"], segundo["sha256"])

    def test_construir_recibo_sin_cache_reconstruye(self):
        llamadas = []

        def falso():
            llamadas.append(1)
            return sellar({"version": VERSION, "n": len(llamadas)})

        with mock.patch.object(rc, "_cuerpo_recibo", falso):
            rc.construir_recibo(cache=True)
            rc.construir_recibo(cache=False)
            rc.construir_recibo(cache=False)
        self.assertEqual(len(llamadas), 3)

    def test_variable_de_entorno_activa_la_cache(self):
        llamadas = []

        def falso():
            llamadas.append(1)
            return sellar({"version": VERSION})

        os.environ[cr.VARIABLE] = "1"
        with mock.patch.object(rc, "_cuerpo_recibo", falso):
            rc.construir_recibo()
            rc.construir_recibo()
        self.assertEqual(len(llamadas), 1)

    def test_cache_vencida_reconstruye(self):
        llamadas = []

        def falso():
            llamadas.append(1)
            return sellar({"version": VERSION, "n": len(llamadas)})

        with mock.patch.object(rc, "_cuerpo_recibo", falso):
            rc.construir_recibo(cache=True)
            os.environ[cr.VARIABLE_DIR] = os.path.join(
                self._temporal.name, "otra")
            rc.construir_recibo(cache=True)
        self.assertEqual(len(llamadas), 2)

    def test_recomputo_nunca_usa_la_cache(self):
        from puente_unificado import verificador as vf

        visto = {}

        def espia(cache=None):
            visto["cache"] = cache
            return sellar({"version": VERSION, "n": 1})

        with mock.patch.object(vf, "construir_recibo", espia):
            vf.verificar_por_recomputo({"version": VERSION})
        self.assertIs(visto["cache"], False)


if __name__ == "__main__":
    unittest.main()
