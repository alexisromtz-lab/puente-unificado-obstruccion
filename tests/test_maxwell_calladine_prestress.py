"""Pruebas de Maxwell-Calladine, autotensiones y estabilidad de prestress."""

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
    maxwell_calladine_prestress as mcp,
)
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
    sellar,
    verificar_sello,
)
from puente_unificado.laplaciano_rigidez_cauchy_dualidad import (  # noqa: E402
    analisis_laplaciano,
)
from puente_unificado.recibo import construir_recibo  # noqa: E402
from puente_unificado.verificador import (  # noqa: E402
    verificar,
    verificar_estructura,
)

CLAVE = "maxwell_calladine_prestress"
LEYES = ("H_UNI_98", "H_UNI_99", "H_UNI_100", "H_UNI_101", "H_UNI_102")
MAXWELL = {
    "cubo": (8, 12, 6, 0),
    "cubo_refuerzo": (8, 18, 0, 0),
    "cubo_refuerzo_sin_arista": (8, 17, 1, 0),
    "dodecaedro": (20, 30, 24, 0),
    "dodecaedro_refuerzo": (20, 54, 0, 0),
    "dodecaedro_refuerzo_sin_arista": (20, 53, 1, 0),
    "icosaedro": (12, 30, 0, 0),
    "icosaedro_sin_arista": (12, 29, 1, 0),
    "k33_2d": (6, 9, 0, 0),
    "k33_conica": (6, 9, 4, 1),
    "k33_generico": (6, 9, 3, 0),
    "k5": (5, 10, 0, 1),
    "k6": (6, 15, 0, 3),
    "octaedro": (6, 12, 0, 0),
    "octaedro_sin_arista": (6, 11, 1, 0),
    "tetraedro": (4, 6, 0, 0),
    "tetraedro_sin_arista": (4, 5, 1, 0),
}
FUENTES = {
    "cubo": "v0.22.0",
    "cubo_refuerzo": "v0.22.0",
    "cubo_refuerzo_sin_arista": "v0.23.0",
    "dodecaedro": "v0.22.0",
    "dodecaedro_refuerzo": "v0.22.0",
    "dodecaedro_refuerzo_sin_arista": "v0.23.0",
    "icosaedro": "v0.22.0",
    "icosaedro_sin_arista": "v0.23.0",
    "octaedro": "v0.22.0",
    "octaedro_sin_arista": "v0.23.0",
    "tetraedro": "v0.22.0",
    "tetraedro_sin_arista": "v0.23.0",
    "k33_2d": "v0.23.0",
    "k33_conica": "v0.23.0",
    "k33_generico": "v0.23.0",
    "k5": "v0.23.0",
    "k6": "v0.23.0",
}
TENSIONES = {
    "k33_conica": (3, (3,)),
    "k5": (1, (1,)),
    "k6": (2, (1, 2, 1)),
}
OMEGA_GALE = ["2", "2", "2", "-2", "-1", "-1", "1", "-1", "1", "1"]
OMEGA_K6 = ["-4", "2", "2", "2", "2", "2", "2", "2", "2",
            "-4", "2", "2", "2", "2", "-4"]

_CACHE = {}


def _cache():
    if not _CACHE:
        _CACHE["bloque"] = mcp.construir_maxwell_calladine_prestress(
            analisis_laplaciano())
        _CACHE["recibo"] = construir_recibo()
    return _CACHE


def _textos(filas):
    return [[mcp._texto5(x) for x in fila] for fila in filas]


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cache = _cache()
        cls.bloque = cache["bloque"]
        cls.recibo = cache["recibo"]


class PruebasMaxwell(Base):
    def test_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"maxwell", "tensiones", "gale", "prestress", "leyes",
             "todas", "limites"})
        self.assertEqual(set(self.bloque["maxwell"]), set(MAXWELL))

    def test_dimensiones(self):
        for nombre, (vertices, aristas, dof, s) in MAXWELL.items():
            dato = self.bloque["maxwell"][nombre]
            self.assertEqual(
                set(dato),
                {"vertices", "aristas", "rango", "grados_internos",
                 "autotensiones", "fuente"})
            self.assertEqual(dato["vertices"], vertices, nombre)
            self.assertEqual(dato["aristas"], aristas, nombre)
            self.assertEqual(dato["grados_internos"], dof, nombre)
            self.assertEqual(dato["autotensiones"], s, nombre)
            self.assertEqual(dato["rango"], aristas - s, nombre)

    def test_identidad_maxwell(self):
        for nombre, dato in self.bloque["maxwell"].items():
            d = 2 if nombre == "k33_2d" else 3
            self.assertEqual(
                dato["grados_internos"] - dato["autotensiones"],
                d * dato["vertices"] - d * (d + 1) // 2 - dato["aristas"],
                nombre)

    def test_trivial_se_anula(self):
        for nombre, caso in mcp.casos_nuevos().items():
            dato = mcp._analisis_caso(
                caso["puntos"], caso["aristas"], caso["dimension"])
            self.assertTrue(dato["trivial_anula"], nombre)
            self.assertTrue(dato["trivial_independiente"], nombre)
            self.assertEqual(dato["trivial"],
                             caso["dimension"] * (caso["dimension"] + 1) // 2,
                             nombre)
            self.assertTrue(dato["maxwell"], nombre)

    def test_fuentes(self):
        for nombre, dato in self.bloque["maxwell"].items():
            self.assertEqual(dato["fuente"], FUENTES[nombre], nombre)

    def test_recomputo_casos_nuevos(self):
        casos = mcp.casos_nuevos()
        self.assertEqual(len(casos), 5)
        for nombre, caso in casos.items():
            recomputado = mcp._analisis_caso(
                caso["puntos"], caso["aristas"], caso["dimension"])
            for campo in ("vertices", "aristas", "rango", "grados_internos",
                          "autotensiones"):
                self.assertEqual(self.bloque["maxwell"][nombre][campo],
                                 recomputado[campo], (nombre, campo))

    def test_casos_suprimidos(self):
        casos = mcp.casos_suprimidos()
        self.assertEqual(len(casos), 5)
        for nombre, caso in casos.items():
            self.assertEqual(caso["dimension"], 3, nombre)
            self.assertEqual(len(caso["aristas"]),
                             3 * len(caso["puntos"]) - 7, nombre)
            dato = self.bloque["maxwell"][nombre]
            self.assertEqual(dato["grados_internos"], 1, nombre)
            self.assertEqual(dato["autotensiones"], 0, nombre)
            recomputado = mcp._analisis_caso(
                caso["puntos"], caso["aristas"], caso["dimension"])
            for campo in ("vertices", "aristas", "rango", "grados_internos",
                          "autotensiones"):
                self.assertEqual(dato[campo], recomputado[campo],
                                 (nombre, campo))

    def test_k33_tres_realizaciones(self):
        self.assertEqual(self.bloque["maxwell"]["k33_2d"]["rango"], 9)
        self.assertEqual(mcp.casos_nuevos()["k33_2d"]["dimension"], 2)
        self.assertEqual(self.bloque["maxwell"]["k33_generico"]["rango"], 9)
        self.assertEqual(self.bloque["maxwell"]["k33_generico"]
                         ["grados_internos"], 3)
        self.assertEqual(self.bloque["maxwell"]["k33_conica"]["rango"], 8)
        self.assertEqual(self.bloque["maxwell"]["k33_conica"]
                         ["autotensiones"], 1)

    def test_k5_y_k6(self):
        self.assertEqual(self.bloque["maxwell"]["k5"]["rango"], 9)
        self.assertEqual(self.bloque["maxwell"]["k5"]["autotensiones"], 1)
        self.assertEqual(self.bloque["maxwell"]["k6"]["rango"], 12)
        self.assertEqual(self.bloque["maxwell"]["k6"]["autotensiones"], 3)
        for nombre in ("k5", "k6"):
            self.assertEqual(self.bloque["maxwell"][nombre]
                             ["grados_internos"], 0)

    def test_rigidez_dim(self):
        caso = mcp.casos_nuevos()["k33_2d"]
        self.assertEqual(len(mcp.matriz_rigidez_dim(
            caso["puntos"], caso["aristas"], 2)[0]), 12)
        caso3 = mcp.casos_nuevos()["k33_generico"]
        self.assertEqual(len(mcp.matriz_rigidez_dim(
            caso3["puntos"], caso3["aristas"], 3)[0]), 18)


class PruebasTensiones(Base):
    def test_claves(self):
        self.assertEqual(set(self.bloque["tensiones"]), set(TENSIONES))
        for dato in self.bloque["tensiones"].values():
            self.assertEqual(
                set(dato),
                {"vertices", "aristas", "dim_afin", "cota_rango",
                 "autotensiones", "base", "rangos", "se_cumple"})

    def test_afin_y_cota(self):
        for nombre, (cota, rangos) in TENSIONES.items():
            dato = self.bloque["tensiones"][nombre]
            self.assertEqual(dato["cota_rango"], cota, nombre)
            self.assertEqual(tuple(dato["rangos"]), rangos, nombre)
            self.assertEqual(dato["cota_rango"],
                             dato["vertices"] - (dato["dim_afin"] + 1),
                             nombre)

    def test_simetria(self):
        for nombre, dato in self.bloque["tensiones"].items():
            for base in dato["base"]:
                matriz = base["matriz"]
                for i in range(len(matriz)):
                    for j in range(len(matriz)):
                        self.assertEqual(matriz[i][j], matriz[j][i],
                                         (nombre, i, j))
                self.assertTrue(base["simetrica"], nombre)

    def test_anula_unos_y_puntos(self):
        for nombre, dato in self.bloque["tensiones"].items():
            for base in dato["base"]:
                self.assertTrue(base["anula_unos"], nombre)
                self.assertTrue(base["anula_puntos"], nombre)

    def test_equilibrio(self):
        for nombre, dato in self.bloque["tensiones"].items():
            for base in dato["base"]:
                self.assertTrue(base["equilibrio"], nombre)
                self.assertTrue(base["omega_no_nula"], nombre)
                self.assertTrue(base["cota_ok"], nombre)

    def test_incidencia(self):
        casos = mcp.casos_nuevos()
        for nombre, dato in self.bloque["tensiones"].items():
            puntos, aristas, _ = (casos[nombre]["puntos"],
                                  casos[nombre]["aristas"], 3)
            incidencia = mcp.matriz_incidencia(len(puntos), aristas)
            self.assertEqual(len(incidencia), len(aristas), nombre)
            self.assertEqual(len(incidencia[0]), len(puntos), nombre)
            for base in dato["base"]:
                self.assertTrue(base["incidencia_ok"], nombre)
                omega = [mcp._F5(x) for x in base["omega"]]
                matriz = mcp.matriz_tensiones(len(puntos), aristas, omega)
                desde = mcp.tension_desde_incidencia(incidencia, omega)
                self.assertEqual(mcp._texto_matriz(desde),
                                 base["matriz"], nombre)
                self.assertEqual(mcp._texto_matriz(matriz),
                                 base["matriz"], nombre)

    def test_menores_principales(self):
        for nombre, dato in self.bloque["tensiones"].items():
            for base in dato["base"]:
                self.assertEqual(base["menores_total"],
                                 2 ** len(base["matriz"]) - 1, nombre)
                self.assertEqual(base["psd_menores"],
                                 base["menores_negativos"] == 0, nombre)
        conica = self.bloque["tensiones"]["k33_conica"]["base"][0]
        self.assertEqual(conica["menores_total"], 63)
        self.assertEqual(conica["menores_negativos"], 35)
        self.assertFalse(conica["psd_menores"])
        gale = self.bloque["gale"]
        self.assertEqual((gale["menores_total"], gale["menores_negativos"]),
                         (31, 0))
        self.assertTrue(gale["psd_menores"])

    def test_cota_afin_no_es_n_menos_cuatro(self):
        conica = self.bloque["tensiones"]["k33_conica"]
        self.assertEqual(conica["vertices"], 6)
        self.assertEqual(conica["dim_afin"], 2)
        self.assertEqual(conica["rangos"], [3])
        self.assertGreater(conica["rangos"][0], 6 - 4)
        self.assertEqual(conica["rangos"][0], 6 - 3)

    def test_base_completa(self):
        for nombre, dato in self.bloque["tensiones"].items():
            self.assertEqual(len(dato["base"]), dato["autotensiones"],
                             nombre)
            self.assertEqual(len(dato["rangos"]), dato["autotensiones"],
                             nombre)
            self.assertTrue(dato["se_cumple"], nombre)
        self.assertEqual(
            sum(d["autotensiones"]
                for d in self.bloque["tensiones"].values()), 5)

    def test_equilibrio_vertice(self):
        caso = mcp.casos_nuevos()["k5"]
        base = mcp.autotensiones(caso["puntos"], caso["aristas"], 3)
        self.assertEqual(len(base), 1)
        self.assertTrue(mcp.equilibrio_autotension(
            caso["puntos"], caso["aristas"], base[0], 3))
        alterada = [x + mcp._UNO for x in base[0]]
        self.assertFalse(mcp.equilibrio_autotension(
            caso["puntos"], caso["aristas"], alterada, 3))

    def test_dimension_afin(self):
        esperados = {"k33_2d": 2, "k33_generico": 3, "k33_conica": 2,
                     "k5": 3, "k6": 3}
        for nombre, caso in mcp.casos_nuevos().items():
            self.assertEqual(mcp.dimension_afin(caso["puntos"]),
                             esperados[nombre], nombre)


class PruebasGale(Base):
    def test_vector_y_momentos(self):
        gale = self.bloque["gale"]
        self.assertEqual(gale["nombre"], "H_UNI_100")
        self.assertEqual(gale["gale"], ["2", "-1", "-1", "-1", "1"])
        self.assertEqual(gale["suma"], "0")
        self.assertEqual(gale["momento"], ["0", "0", "0"])
        self.assertTrue(gale["gale_ok"])

    def test_omega_y_producto_externo(self):
        gale = self.bloque["gale"]
        self.assertEqual(gale["omega"], OMEGA_GALE)
        self.assertTrue(gale["coincide_gramo"])
        self.assertEqual(gale["matriz"], mcp._texto_matriz(
            [[mcp._F5(a) * mcp._F5(b) for b in gale["gale"]]
             for a in gale["gale"]]))

    def test_rango_inercia(self):
        gale = self.bloque["gale"]
        self.assertEqual(gale["rango"], 1)
        self.assertEqual(gale["inercia"], [1, 0, 4])
        self.assertTrue(gale["semidefinida"])
        self.assertTrue(gale["equilibrio"])
        self.assertTrue(gale["se_cumple"])
        self.assertIn("Gale", gale["enunciado"])


class PruebasPrestress(Base):
    def test_nombre_y_omega_k6(self):
        dato = self.bloque["prestress"]
        self.assertEqual(dato["nombre"], "H_UNI_101")
        self.assertEqual(dato["k6"]["omega"], OMEGA_K6)

    def test_matriz_k6_formula(self):
        parejas = {(0, 1), (2, 3), (4, 5)}
        matriz = []
        for i in range(6):
            fila = []
            for j in range(6):
                valor = 6 if i == j else 0
                if (min(i, j), max(i, j)) in parejas:
                    valor += 6
                fila.append(mcp._texto5(mcp._F5(valor) - 2))
            matriz.append(fila)
        self.assertEqual(self.bloque["prestress"]["k6"]["matriz"], matriz)

    def test_cuadrado_traza_rango(self):
        k6 = self.bloque["prestress"]["k6"]
        self.assertTrue(k6["omega_cuadrado_12_omega"])
        self.assertEqual(k6["traza"], "24")
        self.assertEqual(k6["rango"], 2)
        self.assertEqual(k6["inercia"], [2, 0, 4])
        self.assertEqual(k6["espectro"], "{12,12,0,0,0,0}")
        self.assertTrue(k6["cota_ok"])

    def test_semidefinida(self):
        self.assertTrue(self.bloque["prestress"]["k6"]["semidefinida"])
        self.assertTrue(self.bloque["prestress"]["k6"]["equilibrio"])

    def test_conica_control_negativo(self):
        conica = self.bloque["prestress"]["conica"]
        self.assertEqual(conica["autotensiones"], 1)
        self.assertEqual(conica["inercias"], [[2, 1, 3]])
        self.assertTrue(conica["indefinida"])
        self.assertEqual(conica["menores_negativos"], [35])
        self.assertEqual(conica["psd_menores"], [False])

    def test_menores_prestress(self):
        k6 = self.bloque["prestress"]["k6"]
        self.assertEqual(k6["menores_total"], 63)
        self.assertEqual(k6["menores_negativos"], 0)
        self.assertTrue(k6["psd_menores"])
        menores = mcp.menores_principales(
            [[mcp._F5(x) for x in fila] for fila in k6["matriz"]])
        self.assertEqual(len(menores), k6["menores_total"])
        self.assertTrue(mcp.psd_por_menores(
            [[mcp._F5(x) for x in fila] for fila in k6["matriz"]]))
        conica = self.bloque["tensiones"]["k33_conica"]["base"][0]
        self.assertFalse(mcp.psd_por_menores(
            [[mcp._F5(x) for x in fila] for fila in conica["matriz"]]))

    def test_contraste_h95(self):
        contraste = self.bloque["prestress"]["contraste_h95"]
        self.assertEqual(contraste["planos_paralelos"],
                         {"rango": 9, "grados_internos": 3,
                          "autotensiones": 0})
        self.assertEqual(contraste["conica"],
                         {"rango": 8, "grados_internos": 4,
                          "autotensiones": 1})
        self.assertTrue(contraste["ok"])

    def test_contraste(self):
        self.assertTrue(self.bloque["prestress"]["k6"]["semidefinida"])
        self.assertTrue(self.bloque["prestress"]["conica"]["indefinida"])
        self.assertTrue(self.bloque["prestress"]["se_cumple"])

    def test_inercia_aritmetica(self):
        cero, uno = mcp._CERO, mcp._UNO
        self.assertEqual(mcp.inercia([[uno, cero], [cero, uno]]), (2, 0, 0))
        self.assertEqual(mcp.inercia([[-uno, cero], [cero, -uno]]),
                         (0, 2, 0))
        self.assertEqual(mcp.inercia([[cero, uno], [uno, cero]]), (1, 1, 0))
        self.assertEqual(mcp.inercia([[cero, cero], [cero, cero]]),
                         (0, 0, 2))
        self.assertTrue(mcp.es_semidefinida_positiva(
            [[uno, uno], [uno, uno]]))
        self.assertFalse(mcp.es_semidefinida_positiva(
            [[cero, uno], [uno, cero]]))


class PruebasSintesis(Base):
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["enunciado"])

    def test_cierre(self):
        cierre = self.bloque["leyes"]["H_UNI_102"]
        self.assertTrue(cierre["sin_float"])
        self.assertTrue(cierre["sin_rutas_absolutas"])
        self.assertTrue(cierre["leyes_ok"])
        self.assertEqual(cierre["casos"], 17)
        self.assertEqual(cierre["autotensiones"], 5)

    def test_limites(self):
        self.assertEqual(
            self.bloque["limites"],
            {"casos": 17, "autotensiones": 5,
             "autotensiones_prestress": 2, "casos_indefinidos": 1,
             "leyes": 5, "vertices_max": 20, "aristas_max": 54})

    def test_todas(self):
        self.assertTrue(self.bloque["todas"])
        self.assertTrue(all(ley["se_cumple"]
                            for ley in self.bloque["leyes"].values()))

    def test_determinista(self):
        otro = mcp.construir_maxwell_calladine_prestress(
            analisis_laplaciano())
        self.assertEqual(json_canonico(otro), json_canonico(self.bloque))

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_aritmetica_exacta(self):
        texto = json_canonico(self.bloque)
        self.assertNotIn("e-", texto)
        limpio = (texto.replace('"v0.22.0"', '"v"')
                  .replace('"v0.23.0"', '"v"'))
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
        for requerido in ("mcp_presente", "mcp_claves", "mcp_maxwell",
                          "mcp_tensiones", "mcp_gale", "mcp_prestress",
                          "mcp_leyes", "mcp_cierre", "mcp_todas"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        self.assertEqual(autonomo._mcp_analisis(),
                         self.bloque["maxwell"])
        self.assertEqual(autonomo._mcp_tensiones(),
                         self.bloque["tensiones"])
        gale = autonomo._mcp_gale()
        self.assertEqual(set(gale),
                         set(self.bloque["gale"]) - {"enunciado", "nombre",
                                                     "se_cumple"})
        for campo, valor in gale.items():
            self.assertEqual(self.bloque["gale"][campo], valor, campo)
        prestress = autonomo._mcp_prestress()
        self.assertEqual(set(prestress), {"k6", "conica", "contraste_h95"})
        self.assertEqual(prestress["k6"], self.bloque["prestress"]["k6"])
        self.assertEqual(prestress["conica"],
                         self.bloque["prestress"]["conica"])
        self.assertEqual(prestress["contraste_h95"],
                         self.bloque["prestress"]["contraste_h95"])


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

    def test_mutacion_dof(self):
        self._mutado(
            lambda b: b["maxwell"]["k33_conica"].__setitem__(
                "grados_internos", 3))

    def test_mutacion_autotensiones(self):
        self._mutado(
            lambda b: b["maxwell"]["k5"].__setitem__("autotensiones", 0))

    def test_mutacion_rango_tension(self):
        self._mutado(
            lambda b: b["tensiones"]["k6"].__setitem__("rangos", [1, 1, 1]))

    def test_mutacion_cota(self):
        self._mutado(
            lambda b: b["tensiones"]["k33_conica"].__setitem__(
                "cota_rango", 2))

    def test_mutacion_matriz_tension(self):
        self._mutado(
            lambda b: b["tensiones"]["k5"]["base"][0]["matriz"][0]
            .__setitem__(0, "1"))

    def test_mutacion_gale(self):
        self._mutado(
            lambda b: b["gale"].__setitem__(
                "gale", ["1", "1", "1", "1", "-4"]))

    def test_mutacion_inercia_gale(self):
        self._mutado(
            lambda b: b["gale"].__setitem__("inercia", [2, 0, 3]))

    def test_mutacion_omega_k6(self):
        self._mutado(
            lambda b: b["prestress"]["k6"]["omega"].__setitem__(0, "-2"))

    def test_mutacion_traza(self):
        self._mutado(
            lambda b: b["prestress"]["k6"].__setitem__("traza", "36"))

    def test_mutacion_inercia_k6(self):
        self._mutado(
            lambda b: b["prestress"]["k6"].__setitem__(
                "inercia", [3, 0, 3]))

    def test_mutacion_conica(self):
        self._mutado(
            lambda b: b["prestress"]["conica"].__setitem__(
                "inercias", [[2, 0, 4]]))

    def test_mutacion_fuente(self):
        self._mutado(
            lambda b: b["maxwell"]["k6"].__setitem__("fuente", "v0.22.0"))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["maxwell"]["k6"].__setitem__("rango", 13),
            recalcular=True)

    def test_autonomo_rechaza_mutacion(self):
        mutado = self._mutado(
            lambda b: b["tensiones"]["k5"].__setitem__("rangos", [2]))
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
            self.assertIn("mcp_", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.27.0")


class PruebasCompatibilidad(unittest.TestCase):
    """Las secciones ``v0.1.0``-``v0.22.0`` iguales a la version publicada.

    La referencia es el commit que publica ``v0.22.0`` antes de este
    bloque; se fija al integrar la version.
    """

    def test_secciones_previas_identicas(self):
        referencia = "6e23fb5d245127cb64cdc64997d345606d598fa6"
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
            self.assertEqual(anterior["version"], "0.22.0")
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
