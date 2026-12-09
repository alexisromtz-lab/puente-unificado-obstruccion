"""Pruebas del Laplaciano de rigidez, Cauchy-Dehn y dualidad polar."""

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
sys.path.insert(0, RAIZ)

import verificar_unificacion_autonomo as autonomo  # noqa: E402

from puente_unificado import (  # noqa: E402
    __version__,
    laplaciano_rigidez_cauchy_dualidad as lrc,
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

CLAVE = "laplaciano_rigidez_cauchy_dualidad"
LEYES = ("H_UNI_94", "H_UNI_95", "H_UNI_96", "H_UNI_97")
CASOS = {
    "cubo", "cubo_refuerzo", "dodecaedro", "dodecaedro_refuerzo",
    "icosaedro", "octaedro", "tetraedro",
}
LAPLACIANO = {
    "cubo": {"vertices": 8, "aristas": 12, "rango": 12, "nucleo": 12,
             "grados_internos": 6, "modos": 6, "isostatico": False},
    "cubo_refuerzo": {"vertices": 8, "aristas": 18, "rango": 18,
                      "nucleo": 6, "grados_internos": 0, "modos": 0,
                      "isostatico": True},
    "dodecaedro": {"vertices": 20, "aristas": 30, "rango": 30,
                   "nucleo": 30, "grados_internos": 24, "modos": 24,
                   "isostatico": False},
    "dodecaedro_refuerzo": {"vertices": 20, "aristas": 54, "rango": 54,
                            "nucleo": 6, "grados_internos": 0,
                            "modos": 0, "isostatico": True},
    "icosaedro": {"vertices": 12, "aristas": 30, "rango": 30, "nucleo": 6,
                  "grados_internos": 0, "modos": 0, "isostatico": True},
    "octaedro": {"vertices": 6, "aristas": 12, "rango": 12, "nucleo": 6,
                 "grados_internos": 0, "modos": 0, "isostatico": True},
    "tetraedro": {"vertices": 4, "aristas": 6, "rango": 6, "nucleo": 6,
                  "grados_internos": 0, "modos": 0, "isostatico": True},
}
CAUCHY = {
    "cubo_refuerzo": (8, 18, 18, 17),
    "dodecaedro_refuerzo": (20, 54, 54, 53),
    "icosaedro": (12, 30, 30, 29),
    "octaedro": (6, 12, 12, 11),
    "tetraedro": (4, 6, 6, 5),
}
COSENOS = {
    "cubo": ["-1", "-1/3", "1", "1/3"],
    "dodecaedro": ["-1", "-1/3", "-1/3*r5", "1", "1/3", "1/3*r5"],
    "icosaedro": ["-1", "-1/5*r5", "1", "1/5*r5"],
    "octaedro": ["-1", "0", "1"],
    "tetraedro": ["-1/3", "1"],
}
RADIOS = {"cubo": "3", "dodecaedro": "3", "icosaedro": "5/2+1/2*r5",
          "octaedro": "1", "tetraedro": "3"}
DUALES = {
    "cubo": ("octaedro", (6, 12, 8), "2"),
    "dodecaedro": ("icosaedro", (12, 30, 20), "6/5+2/5*r5"),
    "icosaedro": ("dodecaedro", (20, 30, 12), "2/3+2/9*r5"),
    "octaedro": ("cubo", (8, 12, 6), "4/9"),
    "tetraedro": ("tetraedro", (4, 6, 4), "8/9"),
}

_CACHE = {}


def _cache():
    if not _CACHE:
        _CACHE["bloque"] = (
            lrc.construir_laplaciano_rigidez_cauchy_dualidad())
        _CACHE["recibo"] = construir_recibo()
    return _CACHE


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cache = _cache()
        cls.bloque = cache["bloque"]
        cls.recibo = cache["recibo"]


class PruebasLaplaciano(Base):
    def test_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"laplaciano", "cauchy_dehn", "k33", "gram", "dualidad",
             "leyes", "todas", "limites", "lectura"})
        self.assertEqual(set(self.bloque["laplaciano"]), CASOS)

    def test_dimensiones(self):
        for nombre, esperado in LAPLACIANO.items():
            dato = self.bloque["laplaciano"][nombre]
            self.assertEqual(dato["vertices"], esperado["vertices"], nombre)
            self.assertEqual(dato["aristas"], esperado["aristas"], nombre)
            self.assertEqual(dato["rango_rigidez"], esperado["rango"],
                             nombre)
            self.assertEqual(dato["nucleo"], esperado["nucleo"], nombre)
            self.assertEqual(dato["grados_internos"],
                             esperado["grados_internos"], nombre)
            self.assertEqual(dato["modos_cuenta"], esperado["modos"], nombre)

    def test_laplaciano_y_rigidez(self):
        for nombre, dato in self.bloque["laplaciano"].items():
            self.assertEqual(dato["rango_laplaciano"],
                             dato["rango_rigidez"], nombre)
            self.assertTrue(dato["laplaciano_simetrico"], nombre)
            self.assertTrue(dato["laplaciano_diagonal_no_negativa"], nombre)
            self.assertTrue(dato["trivial_anula"], nombre)

    def test_subespacio_trivial(self):
        for nombre in sorted(lrc.coordenadas_solidos()):
            puntos = lrc.coordenadas_solidos()[nombre]
            trivial = lrc.subespacio_trivial(puntos)
            self.assertEqual(lrc._rango5(trivial, 3 * len(puntos)), 6,
                             nombre)
            rigidez = lrc.matriz_rigidez(
                puntos, lrc.aristas_solidos()[nombre])
            for vector in trivial:
                self.assertEqual(
                    [x for x in lrc._multiplica(rigidez, vector)
                     if x != lrc._CERO], [], nombre)

    def test_isostaticos(self):
        for nombre, esperado in LAPLACIANO.items():
            self.assertEqual(
                self.bloque["laplaciano"][nombre]["isostatico"],
                esperado["isostatico"], nombre)

    def test_modos_cubo(self):
        dato = self.bloque["laplaciano"]["cubo"]
        self.assertEqual(len(dato["modos_internos"]), 6)
        for modo in dato["modos_internos"]:
            self.assertEqual(len(modo), 24)
            self.assertTrue(any(x != "0" for x in modo))

    def test_modos_explicitos_anulan(self):
        coordenadas = lrc.coordenadas_solidos()
        aristas = lrc.aristas_solidos()
        for nombre, cuenta in (("cubo", 6), ("dodecaedro", 24)):
            puntos = coordenadas[nombre]
            rigidez = lrc.matriz_rigidez(puntos, aristas[nombre])
            trivial = lrc.subespacio_trivial(puntos)
            modos = lrc._extension_interna(
                trivial, lrc.nucleo5(rigidez, 3 * len(puntos)))
            self.assertEqual(len(modos), cuenta, nombre)
            for modo in modos:
                self.assertTrue(
                    all(x == lrc._CERO
                        for x in lrc._multiplica(rigidez, modo)), nombre)
            filas = trivial + modos
            self.assertEqual(lrc._rango5(filas, 3 * len(puntos)),
                             6 + cuenta, nombre)

    def test_modos_registrados_coinciden(self):
        coordenadas = lrc.coordenadas_solidos()
        aristas = lrc.aristas_solidos()
        for nombre in ("cubo", "dodecaedro"):
            puntos = coordenadas[nombre]
            modos = lrc._extension_interna(
                lrc.subespacio_trivial(puntos),
                lrc.nucleo5(lrc.matriz_rigidez(puntos, aristas[nombre]),
                            3 * len(puntos)))
            from puente_unificado.rigidez_grados_libertad_platonica import (
                _texto5,
            )
            textos = [[_texto5(x) for x in modo] for modo in modos]
            self.assertEqual(self.bloque["laplaciano"][nombre]
                             ["modos_internos"], textos, nombre)

    def test_determinista(self):
        otro = lrc.construir_laplaciano_rigidez_cauchy_dualidad()
        self.assertEqual(json_canonico(otro), json_canonico(self.bloque))


class PruebasCauchy(Base):
    def test_tabla(self):
        for nombre, (vertices, aristas, rango, sin_arista) in (
                CAUCHY.items()):
            dato = self.bloque["cauchy_dehn"][nombre]
            self.assertEqual(dato["vertices"], vertices, nombre)
            self.assertEqual(dato["aristas"], aristas, nombre)
            self.assertEqual(dato["rango"], rango, nombre)
            self.assertEqual(dato["rango_sin_arista"], sin_arista, nombre)
            self.assertEqual(dato["caida"], 1, nombre)
            self.assertEqual(dato["grados_internos"], 1, nombre)

    def test_cinco_casos(self):
        self.assertEqual(len(self.bloque["cauchy_dehn"]), 5)
        self.assertTrue(all(d["se_cumple"]
                            for d in self.bloque["cauchy_dehn"].values()))

    def test_mecanismos_anulan(self):
        coordenadas = lrc.coordenadas_solidos()
        refuerzos = lrc.refuerzos_solidos()
        aristas = dict(lrc.aristas_solidos())
        aristas.update(refuerzos)
        for nombre, dato in self.bloque["cauchy_dehn"].items():
            puntos = (coordenadas["cubo"] if nombre == "cubo_refuerzo"
                      else coordenadas["dodecaedro"]
                      if nombre == "dodecaedro_refuerzo"
                      else coordenadas[nombre])
            lista = sorted(aristas[nombre])[1:]
            rigidez = lrc.matriz_rigidez(puntos, lista)
            from puente_unificado.rigidez_grados_libertad_platonica import (
                _texto5,
            )
            modos = lrc._extension_interna(
                lrc.subespacio_trivial(puntos),
                lrc.nucleo5(rigidez, 3 * len(puntos)))
            self.assertEqual(len(modos), 1, nombre)
            self.assertEqual(dato["mecanismo"],
                             [_texto5(x) for x in modos[0]], nombre)

    def test_k33_generico(self):
        dato = self.bloque["k33"]["generico"]
        self.assertEqual(dato["rango_2d"], 9)
        self.assertEqual(dato["rango_3d"], 9)
        self.assertEqual(dato["grados_internos_3d"], 3)
        self.assertEqual(dato["autostress_3d"], 0)

    def test_k33_conica(self):
        dato = self.bloque["k33"]["conica"]
        self.assertEqual(dato["rango_2d"], 8)
        self.assertEqual(dato["rango_3d"], 8)
        self.assertEqual(dato["grados_internos_3d"], 4)
        self.assertEqual(dato["autostress_3d"], 1)

    def test_k33_planos_control(self):
        dato = self.bloque["k33"]["planos_paralelos"]
        self.assertEqual(dato["rango_3d"], 9)
        self.assertEqual(dato["grados_internos_3d"], 3)

    def test_contraste(self):
        self.assertTrue(self.bloque["k33"]["se_cumple"])
        self.assertTrue(self.bloque["k33"]["contraste_ok"])


class PruebasGram(Base):
    def test_rango_y_radios(self):
        for nombre, radio in RADIOS.items():
            dato = self.bloque["gram"][nombre]
            self.assertEqual(dato["rango_gram"], 3, nombre)
            self.assertEqual(dato["radio2"], radio, nombre)
            self.assertTrue(dato["radio_constante"], nombre)
            self.assertTrue(dato["simetrica"], nombre)

    def test_cosenos(self):
        for nombre, cosenos in COSENOS.items():
            self.assertEqual(self.bloque["gram"][nombre]["cosenos"],
                             cosenos, nombre)
            self.assertEqual(
                self.bloque["gram"][nombre]["cosenos_esperados"],
                cosenos, nombre)

    def test_grupo(self):
        self.assertEqual(len(self.bloque["gram"]), 5)
        self.assertTrue(all(d["se_cumple"]
                            for d in self.bloque["gram"].values()))


class PruebasDualidad(Base):
    def test_duales(self):
        for nombre, (dual, conteo, arista2) in DUALES.items():
            dato = self.bloque["dualidad"][nombre]
            self.assertEqual(dato["dual"], dual, nombre)
            self.assertEqual((dato["vertices_dual"], dato["aristas_dual"],
                              dato["caras_dual"]), conteo, nombre)
            self.assertEqual(dato["arista2_dual"], [arista2], nombre)

    def test_caras(self):
        caras = {"cubo": 6, "dodecaedro": 12, "icosaedro": 20,
                 "octaedro": 8, "tetraedro": 4}
        for nombre, cuenta in caras.items():
            self.assertEqual(self.bloque["dualidad"][nombre]["caras"],
                             cuenta, nombre)

    def test_grupo(self):
        self.assertEqual(len(self.bloque["dualidad"]), 5)
        self.assertTrue(all(d["se_cumple"]
                            for d in self.bloque["dualidad"].values()))


class PruebasSintesis(Base):
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["enunciado"])

    def test_cierre(self):
        cierre = self.bloque["leyes"]["H_UNI_97"]
        self.assertTrue(cierre["sin_float"])
        self.assertTrue(cierre["sin_rutas_absolutas"])
        self.assertTrue(cierre["leyes_ok"])
        self.assertEqual(cierre["modos_totales"], 30)
        self.assertEqual(cierre["mecanismos"], 5)

    def test_limites(self):
        self.assertEqual(
            self.bloque["limites"],
            {"solidos": 5, "casos_laplaciano": 7, "isostaticos_cauchy": 5,
             "modos_cubo": 6, "modos_dodecaedro": 24, "modos_totales": 30,
             "vertices_max": 20, "dimension_max": 60,
             "cosenos": {"cubo": 4, "dodecaedro": 6, "icosaedro": 4,
                         "octaedro": 3, "tetraedro": 2}, "leyes": 4})

    def test_todas_y_lectura(self):
        self.assertTrue(self.bloque["todas"])
        self.assertIn("se(3)", self.bloque["lectura"])
        self.assertIn("Q(sqrt 5)", self.bloque["lectura"])

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_aritmetica_exacta(self):
        texto = json_canonico(self.bloque)
        self.assertNotIn("e-", texto)
        self.assertNotIn(".0", texto)


class PruebasRecibo(Base):
    def test_bloque_registrado(self):
        self.assertIn(CLAVE, self.recibo)
        self.assertEqual(json_canonico(self.recibo[CLAVE]),
                         json_canonico(self.bloque))
        self.assertEqual(self.recibo["version"], "0.26.0")

    def test_sello(self):
        self.assertTrue(verificar_sello(self.recibo))

    def test_estructura(self):
        resultado = verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("lrc_presente", "lrc_claves", "lrc_laplaciano",
                          "lrc_kernel", "lrc_modos", "lrc_cauchy",
                          "lrc_cauchy_mecanismo", "lrc_k33", "lrc_gram",
                          "lrc_dualidad", "lrc_leyes", "lrc_cierre",
                          "lrc_todas"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        self.assertEqual(autonomo._lrc_laplaciano(),
                         self.bloque["laplaciano"])
        self.assertEqual(autonomo._lrc_cauchy(),
                         self.bloque["cauchy_dehn"])
        self.assertEqual(autonomo._lrc_k33(), self.bloque["k33"])
        self.assertEqual(autonomo._lrc_gram(), self.bloque["gram"])
        self.assertEqual(autonomo._lrc_dualidad(),
                         self.bloque["dualidad"])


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

    def test_mutacion_nucleo(self):
        self._mutado(
            lambda b: b["laplaciano"]["cubo"].__setitem__("nucleo", 13))

    def test_mutacion_rango_laplaciano(self):
        self._mutado(
            lambda b: b["laplaciano"]["icosaedro"].__setitem__(
                "rango_laplaciano", 29))

    def test_mutacion_modos(self):
        self._mutado(
            lambda b: b["laplaciano"]["dodecaedro"].__setitem__(
                "modos_cuenta", 23))

    def test_mutacion_modo_vector(self):
        self._mutado(
            lambda b: b["laplaciano"]["cubo"]["modos_internos"][0]
            .__setitem__(0, "9"))

    def test_mutacion_caida(self):
        self._mutado(
            lambda b: b["cauchy_dehn"]["icosaedro"].__setitem__(
                "caida", 2))

    def test_mutacion_mecanismo(self):
        self._mutado(
            lambda b: b["cauchy_dehn"]["tetraedro"].__setitem__(
                "mecanismo", []))

    def test_mutacion_k33(self):
        self._mutado(
            lambda b: b["k33"]["conica"].__setitem__(
                "grados_internos_3d", 3))

    def test_mutacion_gram(self):
        self._mutado(
            lambda b: b["gram"]["icosaedro"]["cosenos"].__setitem__(
                0, "-1/3"))

    def test_mutacion_dualidad(self):
        self._mutado(
            lambda b: b["dualidad"]["cubo"].__setitem__(
                "aristas_dual", 8))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["cauchy_dehn"]["octaedro"].__setitem__(
                "rango_sin_arista", 12),
            recalcular=True)

    def test_autonomo_rechaza_mutacion(self):
        mutado = self._mutado(
            lambda b: b["laplaciano"]["cubo"].__setitem__(
                "grados_internos", 5))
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
            self.assertIn("lrc_", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.26.0")


class PruebasCompatibilidad(unittest.TestCase):
    """Las secciones ``v0.1.0``-``v0.21.0`` iguales a la version publicada.

    La referencia es el commit ``v0.21.0``
    ``fe801dfbb2b6f37580c21c2d7b1df2c1956a84e3``.
    """

    def test_secciones_previas_identicas(self):
        referencia = "fe801dfbb2b6f37580c21c2d7b1df2c1956a84e3"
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
            self.assertEqual(anterior["version"], "0.21.0")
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
