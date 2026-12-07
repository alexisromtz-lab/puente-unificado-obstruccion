"""Pruebas del bloque ortogonal, dual y curvatura (v0.18.0)."""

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
    ortogonal_dual_curvatura as odc,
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

CLAVE = "ortogonal_dual_curvatura"
TESTIGOS = {
    "ciclo_3_frustrado", "esfera_2", "hipergrafo_ternario", "c3_join_c3",
    "dos_triangulos", "rp2", "toro_7",
}
GRAFOS = {
    "camino_4", "camino_6", "ciclo_3", "ciclo_4", "ciclo_5", "ciclo_6",
    "ciclo_7", "completo_3", "completo_4", "completo_5", "estrella_5",
    "k33", "petersen",
}
LEYES = ("H_UNI_73", "H_UNI_74", "H_UNI_75", "H_UNI_76", "H_UNI_77",
         "H_UNI_78")

_CACHE = {}


def _cache():
    if not _CACHE:
        _CACHE["bloque"] = odc.construir_ortogonal_dual_curvatura()
        _CACHE["recibo"] = construir_recibo()
        _CACHE["auditoria"] = odc.auditoria_exhaustiva(4)
    return _CACHE


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cache = _cache()
        cls.bloque = cache["bloque"]
        cls.recibo = cache["recibo"]
        cls.auditoria = cache["auditoria"]
        cls.testigos = cls.bloque["testigos"]
        cls.grafos = cls.bloque["controles_grafos"]


class PruebasFiguras(Base):
    def test_grupos(self):
        self.assertEqual(set(self.testigos), TESTIGOS)
        self.assertEqual(set(self.grafos), GRAFOS)
        for datos in self.testigos.values():
            self.assertTrue(datos["se_cumple"], datos["clave"])
            self.assertTrue(datos["sintesis"]["se_cumple"], datos["clave"])

    def test_f_vectors(self):
        esperado = {
            "ciclo_3_frustrado": [3, 3, 0, 0],
            "esfera_2": [4, 6, 4, 0, 0],
            "hipergrafo_ternario": [4, 6, 4, 0, 0],
            "c3_join_c3": [6, 15, 18, 9, 0, 0, 0],
            "dos_triangulos": [6, 15, 18, 9, 0, 0, 0],
            "rp2": [6, 15, 10, 0, 0, 0, 0],
            "toro_7": [7, 21, 14, 0, 0, 0, 0, 0],
        }
        for nombre, f in esperado.items():
            self.assertEqual(self.testigos[nombre]["f_vector"], f, nombre)

    def test_grados_ortogonales(self):
        esperado = {
            "ciclo_3_frustrado": ([1, 1], [6, 6]),
            "esfera_2": ([1, 0, 1], [12, 24, 12]),
            "rp2": ([1, 0, 0], [30, 60, 30]),
            "toro_7": ([1, 2, 1], [42, 84, 42]),
        }
        for nombre, (beta, traza) in esperado.items():
            grados = self.testigos[nombre]["ortogonal"]["grados"]
            self.assertEqual([g["beta"] for g in grados], beta, nombre)
            self.assertEqual([g["traza"] for g in grados], traza, nombre)

    def test_descomposicion_exacta(self):
        for nombre, datos in self.testigos.items():
            f = datos["f_vector"]
            for grado in datos["ortogonal"]["grados"]:
                k = grado["grado"]
                self.assertEqual(
                    f[k],
                    grado["rango_superior"] + grado["rango_inferior"]
                    + grado["beta"], (nombre, k))
                self.assertEqual(
                    grado["traza"], grado["traza_esperada"], (nombre, k))
                self.assertTrue(grado["se_cumple"], (nombre, k))

    def test_forman_totales(self):
        esperado = {
            "ciclo_3_frustrado": [9, 0],
            "esfera_2": [16, 24, 0],
            "rp2": [36, 0, 0],
            "toro_7": [49, -42, 0],
        }
        for nombre, totales in esperado.items():
            grados = self.testigos[nombre]["forman"]["grados"]
            self.assertEqual([g["total"] for g in grados], totales, nombre)

    def test_defectos_de_grafos(self):
        defectos = {nombre: datos["defecto"]
                    for nombre, datos in self.grafos.items()}
        self.assertEqual(defectos["camino_4"], "1/3")
        self.assertEqual(defectos["camino_6"], "4/15")
        self.assertEqual(defectos["estrella_5"], "9/5")
        for d in range(3, 8):
            self.assertEqual(defectos["ciclo_%d" % d], "0")
        for nombre, datos in self.grafos.items():
            self.assertTrue(datos["se_cumple"], nombre)


class PruebasDualidadHochster(Base):
    def test_rp2_bifurcacion_de_tabla(self):
        campos = self.testigos["rp2"]["hochster_dual"]["campos"]
        q = [fila[:2] for fila in campos["Q"]["tabla"]]
        f3 = [fila[:2] for fila in campos["F3"]["tabla"]]
        f2 = [fila[:2] for fila in campos["F2"]["tabla"]]
        self.assertEqual(q, [[0, 0], [1, 3], [2, 4], [3, 5]])
        self.assertEqual(f3, q)
        self.assertEqual(f2, q + [[3, 6], [4, 6]])
        self.assertTrue(campos["Q"]["se_cumple"])
        self.assertTrue(campos["F2"]["se_cumple"])
        self.assertTrue(campos["F3"]["se_cumple"])

    def test_toro_7_tabla(self):
        tabla = [fila[:2]
                 for fila in self.testigos["toro_7"]["hochster_dual"]
                 ["campos"]["Q"]["tabla"]]
        self.assertEqual(tabla, [[0, 0], [1, 4], [2, 5], [3, 6],
                                 [3, 7], [4, 7]])

    def test_dualidad_de_alexander_por_campo(self):
        for nombre, datos in self.testigos.items():
            for etiqueta, campo in datos["hochster_dual"]["campos"].items():
                self.assertTrue(campo["se_cumple"], (nombre, etiqueta))

    def test_alta_igual_enlaces_en_todos(self):
        for nombre, datos in self.testigos.items():
            campo = datos["hochster_dual"]["campos"]["Q"]
            alta = [fila for fila in campo["tabla"] if fila[0] >= 2]
            self.assertEqual(alta, campo["enlaces"], nombre)


class PruebasSintesis(Base):
    def test_torsion_por_grado(self):
        rp2 = {k: f for k, f in self.testigos["rp2"]["sintesis"]
               ["torsion"]["C"] if f}
        self.assertEqual(rp2, {1: [2]})
        for nombre in ("esfera_2", "toro_7", "c3_join_c3",
                       "ciclo_3_frustrado", "dos_triangulos",
                       "hipergrafo_ternario"):
            torsion = self.testigos[nombre]["sintesis"]["torsion"]
            self.assertTrue(torsion["libre"], nombre)
            self.assertEqual(torsion["dualidad_ok"], True, nombre)

    def test_dualidad_entera(self):
        for nombre, datos in self.testigos.items():
            torsion = datos["sintesis"]["torsion"]
            for i, j, factores, esperados, ok in torsion["pares"]:
                self.assertTrue(ok, (nombre, i, j))
                self.assertEqual(factores, esperados, (nombre, i, j))

    def test_eagon_reiner_por_campo(self):
        for nombre, datos in self.testigos.items():
            campos = datos["sintesis"]["campos"]
            for etiqueta, campo in campos.items():
                self.assertEqual(campo["cm"], campo["lineal"],
                                 (nombre, etiqueta))
                self.assertTrue(campo["eagon_reiner_ok"],
                                (nombre, etiqueta))
                self.assertTrue(campo["dualidad_ok"],
                                (nombre, etiqueta))
                self.assertTrue(campo["uct_ok"], (nombre, etiqueta))

    def test_rp2_torsion_y_linealidad(self):
        campos = self.testigos["rp2"]["sintesis"]["campos"]
        self.assertTrue(campos["Q"]["cm"])
        self.assertFalse(campos["F2"]["cm"])
        self.assertTrue(campos["F3"]["cm"])
        self.assertTrue(campos["Q"]["lineal"])
        self.assertFalse(campos["F2"]["lineal"])
        self.assertTrue(campos["F3"]["lineal"])
        self.assertEqual(campos["F2"]["diagonales"], [2, 3])
        self.assertEqual(campos["Q"]["diagonales"], [2])
        self.assertEqual(campos["F3"]["diagonales"], [2])

    def test_controles_de_linealidad(self):
        esfera = self.testigos["esfera_2"]["sintesis"]["campos"]
        for campo in esfera.values():
            self.assertTrue(campo["lineal"])
            self.assertTrue(campo["cm"])
        toro = self.testigos["toro_7"]["sintesis"]["campos"]
        for campo in toro.values():
            self.assertFalse(campo["lineal"])
            self.assertFalse(campo["cm"])
            self.assertEqual(campo["diagonales"], [3, 4])

    def test_morse_vectores(self):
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
            morse = self.testigos[nombre]["sintesis"]["morse"]
            self.assertEqual(morse["vector"], vector, nombre)
            self.assertTrue(morse["emparejamiento_valido"], nombre)
            self.assertTrue(morse["aciclico"], nombre)
            self.assertEqual(morse["euler"], morse["euler_critico"],
                             nombre)
            self.assertTrue(morse["se_cumple"], nombre)

    def test_morse_apretado_sobre_f2(self):
        for nombre, datos in self.testigos.items():
            self.assertTrue(datos["sintesis"]["morse"]["f2_apretado"],
                            nombre)

    def test_desigualdades_morse_por_campo(self):
        for nombre, datos in self.testigos.items():
            morse = datos["sintesis"]["morse"]
            vector = morse["vector"]
            for etiqueta, campo in morse["campos"].items():
                beta = campo["betti"]
                self.assertTrue(campo["debil_ok"], (nombre, etiqueta))
                self.assertTrue(campo["fuerte_ok"], (nombre, etiqueta))
                for k in range(len(vector)):
                    self.assertGreaterEqual(vector[k], beta[k],
                                            (nombre, etiqueta, k))
                    self.assertGreaterEqual(
                        sum((-1) ** (k - j) * vector[j]
                            for j in range(k + 1)),
                        sum((-1) ** (k - j) * beta[j]
                            for j in range(k + 1)),
                        (nombre, etiqueta, k))

    def test_betti_uct_sobre_f2_y_f3(self):
        self.assertEqual(self.testigos["rp2"]["sintesis"]["campos"]
                         ["F2"]["betti"], [1, 1, 1, 0, 0, 0])
        self.assertEqual(self.testigos["rp2"]["sintesis"]["campos"]
                         ["F2"]["betti_uct"], [1, 1, 1, 0, 0, 0])
        self.assertEqual(self.testigos["rp2"]["sintesis"]["campos"]
                         ["F3"]["betti"], [1, 0, 0, 0, 0, 0])


class PruebasBloque(Base):
    def test_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"testigos", "controles_grafos", "auditoria_exhaustiva",
             "leyes", "todas", "limites", "lectura"})

    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
        self.assertTrue(leyes["H_UNI_78"]["sin_float"])
        self.assertTrue(leyes["H_UNI_78"]["sin_rutas_absolutas"])
        self.assertTrue(self.bloque["todas"])

    def test_sintesis_detalle(self):
        detalle = self.bloque["leyes"]["H_UNI_77"]["detalle"]
        self.assertTrue(detalle["rp2"]["torsion"])
        self.assertEqual(detalle["rp2"]["torsion"], [[2]])
        self.assertFalse(detalle["rp2"]["lineal"]["F2"])
        self.assertTrue(detalle["rp2"]["lineal"]["Q"])
        self.assertEqual(detalle["toro_7"]["vector_morse"],
                         [1, 2, 1, 0, 0, 0, 0])

    def test_auditoria(self):
        self.assertEqual(self.auditoria["propios"], 188)
        self.assertTrue(self.auditoria["se_cumple"])
        self.assertEqual(
            [(f["n"], f["complejos"], f["propios"], f["fallos"])
             for f in self.auditoria["por_n"]],
            [(2, 5, 4, 0), (3, 19, 18, 0), (4, 167, 166, 0)])
        self.assertEqual(self.auditoria["fallos"], [])

    def test_limites_y_lectura(self):
        self.assertEqual(len(self.bloque["limites"]), 6)
        self.assertIn("sintesis", self.bloque["limites"])
        self.assertIsInstance(self.bloque["lectura"], str)
        self.assertTrue(self.bloque["lectura"])

    def test_determinista(self):
        self.assertEqual(
            json_canonico(self.bloque),
            json_canonico(odc.construir_ortogonal_dual_curvatura()))

    def test_sin_float(self):
        self.assertFalse(contiene_float(self.bloque))

    def test_sin_rutas_absolutas(self):
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_recibo_contiene_bloque(self):
        self.assertIn(CLAVE, self.recibo)
        self.assertEqual(self.recibo["version"], "0.18.0")
        self.assertTrue(self.recibo[CLAVE]["todas"])
        resultado = verificar_estructura(self.recibo)
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("odc_presente", "odc_grupos", "odc_auditoria",
                          "odc_rp2_torsion", "odc_rp2_eagon",
                          "odc_rp2_morse", "odc_cierre", "odc_todas"):
            self.assertIn(requerido, nombres)


class PruebasIndependencia(Base):
    """El verificador autonomo debe recalcular igual sin importar el paquete."""

    def test_recomputo_de_testigos(self):
        for nombre, datos in self.testigos.items():
            recomputado = autonomo._odc_analizar(
                nombre, datos["vertices"], {"facetas": datos["facetas"]})
            self.assertEqual(json_canonico(recomputado),
                             json_canonico(datos), nombre)

    def test_recomputo_de_grafos(self):
        for nombre, datos in self.grafos.items():
            facetas = sorted(int(F) for F in datos["facetas"])
            n = max(F.bit_length() for F in facetas)
            caras = autonomo._nuc_caras(n, facetas)
            recomputado = autonomo._odc_analizar_grafo(
                nombre, n, caras, facetas)
            self.assertEqual(json_canonico(recomputado),
                             json_canonico(datos), nombre)

    def test_smith_independiente(self):
        for nombre, datos in self.testigos.items():
            sintesis = autonomo._odc_analizar_sintesis(
                datos["vertices"], autonomo._nuc_caras(
                    datos["vertices"], datos["facetas"]))
            self.assertEqual(json_canonico(sintesis),
                             json_canonico(datos["sintesis"]), nombre)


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

    def test_mutacion_vector_morse_resellada(self):
        self._mutado(
            lambda b: b["testigos"]["rp2"]["sintesis"]["morse"][
                "vector"].__setitem__(1, 0))

    def test_mutacion_linealidad_resellada(self):
        self._mutado(
            lambda b: b["testigos"]["toro_7"]["sintesis"]["campos"][
                "F2"].__setitem__("lineal", True))

    def test_mutacion_torsion_resellada(self):
        self._mutado(
            lambda b: b["testigos"]["rp2"]["sintesis"]["torsion"]["C"][
                1].__setitem__(1, []))

    def test_mutacion_betti_resellada(self):
        self._mutado(
            lambda b: b["testigos"]["esfera_2"]["sintesis"]["campos"]["Q"][
                "betti"].__setitem__(2, 0))

    def test_mutacion_auditoria_resellada(self):
        self._mutado(
            lambda b: b["auditoria_exhaustiva"].__setitem__("propios", 187))

    def test_mutacion_leyes_resellada(self):
        def mutar(bloque):
            bloque["leyes"]["H_UNI_77"]["se_cumple"] = False
            bloque["leyes"]["H_UNI_78"]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["testigos"]["rp2"]["sintesis"]["campos"]["F2"][
                "diagonales"].__setitem__(0, 1),
            recalcular=True)

    def test_autonomo_rechaza_testigo_mutado(self):
        mutado = self._mutado(
            lambda b: b["testigos"]["rp2"]["sintesis"]["morse"][
                "vector"].__setitem__(1, 0))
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
            self.assertIn("odc_testigo", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.18.0")


class PruebasCompatibilidad(unittest.TestCase):
    """Las secciones ``v0.1.0``-``v0.17.0`` deben ser identicas a ``a1bc053``."""

    def test_secciones_previas_identicas(self):
        referencia = "a1bc053"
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
            self.assertEqual(anterior["version"], "0.17.0")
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
