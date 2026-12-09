"""Pruebas de rigidez en 4D, representacion de tensiones y teorema sin-PSD."""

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
    rigidez_4d_simetria_no_psd as r4d,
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

CLAVE = "rigidez_4d_simetria_no_psd"
LEYES = ("H_UNI_103", "H_UNI_104", "H_UNI_105", "H_UNI_106", "H_UNI_107")
MAXWELL = {
    "dieciseis_celdas": (8, 24, 22, 0, 2),
    "teseracto": (16, 32, 32, 22, 0),
    "veinticuatro_celdas": (24, 96, 86, 0, 10),
}
TENSIONES = {
    "dieciseis_celdas": (3, [2, 2]),
    "teseracto": (11, []),
    "veinticuatro_celdas": (19, [10, 10, 10, 8, 10, 14, 10, 10, 10, 16]),
}
FRECUENCIAS_16 = {"-1": 128, "0": 192, "2": 64}
CLAVES_MAXWELL = {
    "vertices", "aristas", "dimension", "dimension_afin", "rango",
    "trivial", "grados_libres", "grados_internos", "autotensiones",
    "maxwell", "trivial_independiente"}
CLAVES_TENSIONES = {
    "vertices", "aristas", "autotensiones", "dimension_afin", "cota_rango",
    "rangos", "inercias", "anula_uno", "anula_puntos", "cota_respetada",
    "simetria"}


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


class PruebasMaxwell4D(Base):
    def test_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"maxwell", "tensiones", "simetria", "no_psd", "leyes",
             "todas", "limites"})
        self.assertEqual(set(self.bloque["maxwell"]), set(MAXWELL))

    def test_dimensiones(self):
        for nombre, (vertices, aristas, rango, dof, s) in MAXWELL.items():
            dato = self.bloque["maxwell"][nombre]
            self.assertEqual(set(dato), CLAVES_MAXWELL, nombre)
            self.assertEqual(dato["vertices"], vertices, nombre)
            self.assertEqual(dato["aristas"], aristas, nombre)
            self.assertEqual(dato["rango"], rango, nombre)
            self.assertEqual(dato["grados_internos"], dof, nombre)
            self.assertEqual(dato["autotensiones"], s, nombre)
            self.assertEqual(dato["dimension"], 4, nombre)
            self.assertEqual(dato["dimension_afin"], 4, nombre)

    def test_identidad_maxwell(self):
        for nombre, dato in self.bloque["maxwell"].items():
            self.assertEqual(
                dato["grados_internos"] - dato["autotensiones"],
                4 * dato["vertices"] - 10 - dato["aristas"], nombre)

    def test_trivial(self):
        for nombre, dato in self.bloque["maxwell"].items():
            self.assertEqual(dato["trivial"], 10, nombre)
            self.assertTrue(dato["trivial_independiente"], nombre)
            self.assertTrue(dato["maxwell"], nombre)
            self.assertEqual(dato["grados_libres"],
                             4 * dato["vertices"] - dato["rango"], nombre)

    def test_recomputo(self):
        casos = r4d.realizaciones_4d()
        for nombre, caso in casos.items():
            recomputado = r4d._analisis_4d(caso["puntos"], caso["aristas"])
            self.assertEqual(recomputado, self.bloque["maxwell"][nombre],
                             nombre)


class PruebasTensiones4D(Base):
    def test_claves(self):
        self.assertEqual(set(self.bloque["tensiones"]), set(TENSIONES))
        for dato in self.bloque["tensiones"].values():
            self.assertEqual(set(dato), CLAVES_TENSIONES)

    def test_cota_y_rangos(self):
        for nombre, (cota, rangos) in TENSIONES.items():
            dato = self.bloque["tensiones"][nombre]
            self.assertEqual(dato["cota_rango"], cota, nombre)
            self.assertEqual(dato["rangos"], rangos, nombre)
            self.assertEqual(dato["cota_rango"],
                             dato["vertices"] - (dato["dimension_afin"] + 1),
                             nombre)
            self.assertTrue(dato["cota_respetada"], nombre)
            self.assertTrue(all(r <= cota for r in dato["rangos"]), nombre)

    def test_anula_uno_y_puntos(self):
        for nombre, dato in self.bloque["tensiones"].items():
            self.assertTrue(dato["anula_uno"], nombre)
            self.assertTrue(dato["anula_puntos"], nombre)
            self.assertTrue(dato["simetria"], nombre)

    def test_base_completa(self):
        for nombre, dato in self.bloque["tensiones"].items():
            self.assertEqual(len(dato["rangos"]), dato["autotensiones"],
                             nombre)
            self.assertEqual(len(dato["inercias"]), dato["autotensiones"],
                             nombre)
        self.assertEqual(
            sum(d["autotensiones"]
                for d in self.bloque["tensiones"].values()), 12)

    def test_inercia_suma(self):
        for nombre, dato in self.bloque["tensiones"].items():
            for inercia in dato["inercias"]:
                self.assertEqual(sum(inercia), dato["vertices"], nombre)

    def test_cota_no_es_n_menos_cinco_fijo(self):
        self.assertEqual(self.bloque["tensiones"]["dieciseis_celdas"]
                         ["cota_rango"], 8 - 5)
        self.assertEqual(self.bloque["tensiones"]["veinticuatro_celdas"]
                         ["cota_rango"], 24 - 5)
        self.assertEqual(24 - (4 + 1), 19)
        self.assertLessEqual(max(self.bloque["tensiones"]
                                 ["veinticuatro_celdas"]["rangos"]), 19)

    def test_recomputo(self):
        casos = r4d.realizaciones_4d()
        for nombre, caso in casos.items():
            base = r4d.autotensiones(caso["puntos"], caso["aristas"], 4)
            recomputado = r4d._analisis_tensiones_4d(
                caso["puntos"], caso["aristas"], base)
            self.assertEqual(recomputado, self.bloque["tensiones"][nombre],
                             nombre)


class PruebasSimetria(Base):
    def test_grupos(self):
        esperado = {"dieciseis_celdas": ("B4", 384),
                    "veinticuatro_celdas": ("W(D4)", 192)}
        for nombre, (grupo, orden) in esperado.items():
            dato = self.bloque["simetria"][nombre]
            self.assertEqual(dato["grupo"], grupo, nombre)
            self.assertEqual(dato["orden"], orden, nombre)
            self.assertTrue(dato["preserva_aristas"], nombre)
            self.assertTrue(dato["ortogonal"], nombre)
            self.assertTrue(dato["descomposicion_ok"], nombre)
        # La identidad caractero ``chi_S = chi_L2 + chi_std(x)det`` es un
        # hecho del 24-celdas; en el 16-celdas ``S`` es irreducible y por
        # tanto la identidad debe fallar.  Exigirla seria matematicamente
        # falso.
        self.assertFalse(
            self.bloque["simetria"]["dieciseis_celdas"]
            ["caracteres_coinciden"])
        self.assertTrue(
            self.bloque["simetria"]["veinticuatro_celdas"]
            ["caracteres_coinciden"])

    def test_frecuencias_dieciseis(self):
        dato = self.bloque["simetria"]["dieciseis_celdas"]
        self.assertEqual(dato["frecuencias"], FRECUENCIAS_16)
        self.assertEqual(sum(dato["frecuencias"].values()), 384)
        self.assertEqual(dato["trivial"], 0)
        self.assertEqual(dato["auto"], 1)
        self.assertEqual(dato["lambda2"], 0)
        self.assertEqual(dato["std_det"], 0)

    def test_descomposicion_dieciseis(self):
        dato = self.bloque["simetria"]["dieciseis_celdas"]
        self.assertEqual(dato["dimension"], 2)
        self.assertEqual(dato["descomposicion"], "irreducible_2")
        self.assertTrue(dato["descomposicion_ok"])
        self.assertTrue(dato["formula_valida"])
        self.assertTrue(dato["sin_trivial"])

    def test_caracteres_veinticuatro(self):
        dato = self.bloque["simetria"]["veinticuatro_celdas"]
        self.assertEqual(sum(dato["frecuencias"].values()), 192)
        self.assertEqual(dato["trivial"], 0)
        self.assertEqual(dato["auto"], 2)
        self.assertEqual(dato["lambda2"], 1)
        self.assertEqual(dato["std_det"], 1)
        self.assertEqual(dato["dimension"], 10)
        self.assertEqual(dato["descomposicion"],
                         "Lambda2(std) + std(x)det")
        self.assertTrue(dato["descomposicion_ok"])

    def test_caracter_identidad(self):
        identidad = tuple(tuple(1 if i == j else 0 for j in range(4))
                          for i in range(4))
        for nombre, caso in r4d.realizaciones_4d().items():
            n = len(caso["puntos"])
            m = len(caso["aristas"])
            self.assertEqual(r4d._traza(identidad), 4)
            self.assertEqual(r4d._traza_cuadrado(identidad), 4)
            self.assertEqual(
                (r4d._traza(identidad) ** 2
                 - r4d._traza_cuadrado(identidad)) // 2, 6)
        # La formula caractero describe el cociente de tensiones y solo es
        # valida cuando no hay grados internos.  El teseracto tiene 22: alli
        # el caracter en la identidad vale ``-dof_int`` y no el numero de
        # autotensiones (que es cero).
        for nombre, caso in r4d.realizaciones_4d().items():
            n = len(caso["puntos"])
            m = len(caso["aristas"])
            dato = self.bloque["maxwell"][nombre]
            if dato["grados_internos"] == 0:
                self.assertTrue(self.bloque["simetria"][nombre]
                                ["formula_valida"], nombre)
                self.assertEqual(m - 4 * n + 4 + 6,
                                 dato["autotensiones"], nombre)
            else:
                # El teseracto no admite el cociente de tensiones (tiene 22
                # grados internos) y por eso no lleva analisis de simetria.
                self.assertNotIn(nombre, self.bloque["simetria"])
                self.assertEqual(m - 4 * n + 4 + 6,
                                 -dato["grados_internos"], nombre)
                self.assertEqual(dato["autotensiones"], 0, nombre)

    def test_reynolds(self):
        for nombre, dato in self.bloque["simetria"].items():
            self.assertTrue(dato["combinacion_no_nula"], nombre)
            self.assertTrue(dato["promedio_nulo"], nombre)


class PruebasNoPSD(Base):
    def test_detalle(self):
        no_psd = self.bloque["no_psd"]
        self.assertEqual(no_psd["nombre"], "H_UNI_106")
        self.assertEqual(set(no_psd["detalle"]),
                         {"dieciseis_celdas", "veinticuatro_celdas"})
        self.assertTrue(no_psd["sin_psd"])
        self.assertTrue(no_psd["se_cumple"])
        for nombre, caso in no_psd["detalle"].items():
            self.assertEqual(caso["multiplicidad_trivial"], 0, nombre)
            self.assertTrue(caso["sin_psd"], nombre)
            self.assertEqual(caso["autotensiones"],
                             len(caso["inercias"]), nombre)
            self.assertTrue(all(i[1] > 0 for i in caso["inercias"]), nombre)

    def test_hipotesis(self):
        hipotesis = self.bloque["no_psd"]["hipotesis"]
        self.assertTrue(hipotesis["grupo_finito"])
        self.assertTrue(hipotesis["accion_ortogonal"])
        self.assertTrue(hipotesis["representacion_real"])

    def test_contraste(self):
        contraste = self.bloque["no_psd"]["contraste"]
        self.assertEqual(contraste["caso"], "k6")
        self.assertEqual(contraste["origen"], "v0.23.0")
        self.assertEqual(contraste["inercia"], [2, 0, 4])
        self.assertTrue(contraste["prestress_semidefinido"])

    def test_enunciado(self):
        no_psd = self.bloque["no_psd"]
        self.assertIn("Reynolds", no_psd["enunciado"])
        self.assertIn("trivial", no_psd["enunciado"])
        # La demostracion certifica los dos pasos: promedio de Reynolds
        # nulo y traza nula implican la matriz cero.
        self.assertIn("R(Omega)", no_psd["demostracion"])
        self.assertIn("traza nula", no_psd["demostracion"])

    def test_bases_indefinidas(self):
        inercias = (self.bloque["no_psd"]["detalle"]
                    ["veinticuatro_celdas"]["inercias"])
        self.assertTrue(all(i[1] > 0 for i in inercias))
        self.assertEqual(self.bloque["no_psd"]["contraste"]["inercia"][1], 0)


class PruebasSintesis(Base):
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
            self.assertEqual(leyes[nombre]["nombre"], nombre)
        # Solo el teorema (106) y el cierre (107) llevan enunciado textual;
        # las leyes de calculo certifican con su detalle numerico.
        for nombre in ("H_UNI_106", "H_UNI_107"):
            self.assertTrue(leyes[nombre]["enunciado"], nombre)

    def test_cierre(self):
        cierre = self.bloque["leyes"]["H_UNI_107"]
        self.assertTrue(cierre["sin_float"])
        self.assertTrue(cierre["sin_rutas_absolutas"])
        self.assertTrue(cierre["leyes_ok"])
        self.assertEqual(cierre["fuera_de_alcance"],
                         ["600-celdas", "120-celdas"])

    def test_limites(self):
        self.assertEqual(
            self.bloque["limites"],
            {"realizaciones": 3, "autotensiones": 12, "casos_sin_psd": 2,
             "leyes": 5, "vertices_max": 24, "aristas_max": 96})

    def test_todas(self):
        self.assertTrue(self.bloque["todas"])
        self.assertTrue(all(ley["se_cumple"]
                            for ley in self.bloque["leyes"].values()))

    def test_determinista(self):
        otro = r4d.construir_rigidez_4d_simetria_no_psd()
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
        self.assertEqual(self.recibo["version"], "0.26.0")

    def test_sello(self):
        self.assertTrue(verificar_sello(self.recibo))

    def test_estructura(self):
        resultado = verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("r4d_presente", "r4d_claves", "r4d_maxwell",
                          "r4d_tensiones", "r4d_simetria", "r4d_no_psd",
                          "r4d_leyes", "r4d_cierre", "r4d_todas"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        maxwell = {
            nombre: autonomo._r4d_analisis(puntos, aristas)
            for nombre, (puntos, aristas)
            in autonomo._r4d_vertices().items()}
        self.assertEqual(maxwell, self.bloque["maxwell"])
        tensiones = autonomo._r4d_tensiones()
        self.assertEqual(tensiones, self.bloque["tensiones"])
        simetria = autonomo._r4d_simetria()
        self.assertEqual(simetria, self.bloque["simetria"])
        self.assertEqual(autonomo._r4d_no_psd(simetria, tensiones),
                         self.bloque["no_psd"])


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

    def test_mutacion_rango(self):
        self._mutado(
            lambda b: b["maxwell"]["dieciseis_celdas"].__setitem__(
                "rango", 23))

    def test_mutacion_dof(self):
        self._mutado(
            lambda b: b["maxwell"]["teseracto"].__setitem__(
                "grados_internos", 21))

    def test_mutacion_autotensiones(self):
        self._mutado(
            lambda b: b["maxwell"]["veinticuatro_celdas"].__setitem__(
                "autotensiones", 9))

    def test_mutacion_rangos(self):
        self._mutado(
            lambda b: b["tensiones"]["veinticuatro_celdas"].__setitem__(
                "rangos", [10] * 10))

    def test_mutacion_cota(self):
        self._mutado(
            lambda b: b["tensiones"]["dieciseis_celdas"].__setitem__(
                "cota_rango", 2))

    def test_mutacion_inercia(self):
        self._mutado(
            lambda b: b["tensiones"]["dieciseis_celdas"]["inercias"][0]
            .__setitem__(1, 0))

    def test_mutacion_frecuencias(self):
        self._mutado(
            lambda b: b["simetria"]["dieciseis_celdas"]["frecuencias"]
            .__setitem__("2", 63))

    def test_mutacion_trivial(self):
        self._mutado(
            lambda b: b["simetria"]["veinticuatro_celdas"].__setitem__(
                "trivial", 1))

    def test_mutacion_descomposicion(self):
        self._mutado(
            lambda b: b["simetria"]["veinticuatro_celdas"].__setitem__(
                "descomposicion", "inducida"))

    def test_mutacion_no_psd(self):
        self._mutado(
            lambda b: b["no_psd"].__setitem__("sin_psd", False))

    def test_mutacion_contraste(self):
        self._mutado(
            lambda b: b["no_psd"]["contraste"].__setitem__(
                "inercia", [3, 0, 3]))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["maxwell"]["dieciseis_celdas"].__setitem__(
                "rango", 21),
            recalcular=True)

    def test_autonomo_rechaza_mutacion(self):
        mutado = self._mutado(
            lambda b: b["tensiones"]["veinticuatro_celdas"].__setitem__(
                "cota_rango", 18))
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
            self.assertIn("r4d_", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.26.0")


class PruebasCompatibilidad(unittest.TestCase):
    """Las secciones ``v0.1.0``-``v0.23.0`` iguales a la version publicada.

    La referencia es el commit que publica ``v0.23.0`` antes de este
    bloque; se fija al integrar la version.
    """

    def test_secciones_previas_identicas(self):
        referencia = "9199d464201208df9153c09dc4333449aa9be34c"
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
            self.assertEqual(anterior["version"], "0.23.0")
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
