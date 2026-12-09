"""Pruebas de Buchsbaum-Eisenbud-Horrocks, Dehn-Sommerville y Hodge."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import beh_hodge as bh  # noqa: E402
from puente_unificado import hochster_morse as hm  # noqa: E402
from puente_unificado import recibo as rc  # noqa: E402
from puente_unificado import verificador as vf  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
    sellar,
)


COMPLEJOS = bh.testigos()
HODGE = bh.testigos_hodge()
ETIQUETAS = ("Q", "F_2", "F_3")

PDIM = {
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

BETTI = {
    "ciclo_3_frustrado": {
        "Q": [1, 1], "F_2": [1, 1], "F_3": [1, 1]},
    "esfera_2": {
        "Q": [1, 1], "F_2": [1, 1], "F_3": [1, 1]},
    "c3_join_c3": {
        "Q": [1, 2, 1], "F_2": [1, 2, 1], "F_3": [1, 2, 1]},
    "rp2": {
        "Q": [1, 10, 15, 6], "F_2": [1, 10, 15, 7, 1],
        "F_3": [1, 10, 15, 6]},
    "toro_7": {
        "Q": [1, 21, 49, 42, 15, 2],
        "F_2": [1, 21, 49, 42, 15, 2],
        "F_3": [1, 21, 49, 42, 15, 2]},
}

INTERSECCION = {
    "ciclo_3_frustrado": True,
    "esfera_2": True,
    "c3_join_c3": True,
    "rp2": False,
    "toro_7": False,
}

H_VECTOR = {
    "ciclo_3_frustrado": [1, 1, 1],
    "esfera_2": [1, 1, 1, 1],
    "c3_join_c3": [1, 2, 3, 2, 1],
    "rp2": [1, 3, 6, 0],
    "toro_7": [1, 4, 10, -1],
}

G_VECTOR = {
    "ciclo_3_frustrado": [1, 0],
    "esfera_2": [1, 0],
    "c3_join_c3": [1, 1, 1],
    "rp2": [1, 2],
    "toro_7": [1, 3],
}

SIMETRIA = {
    "ciclo_3_frustrado": True,
    "esfera_2": True,
    "c3_join_c3": True,
    "rp2": False,
    "toro_7": False,
}

F_VECTOR = {
    "ciclo_3_frustrado": [3, 3],
    "esfera_2": [4, 6, 4],
    "c3_join_c3": [6, 15, 18, 9],
    "rp2": [6, 15, 10],
    "toro_7": [7, 21, 14],
    "disco_3": [4, 6, 4, 1],
}

TRAZAS = {
    "ciclo_3_frustrado": [6, 6],
    "esfera_2": [12, 24, 12],
    "c3_join_c3": [30, 84, 90, 36],
    "rp2": [30, 60, 30],
    "toro_7": [42, 84, 42],
    "disco_3": [12, 24, 16, 4],
}

NULIDADES = {
    "ciclo_3_frustrado": [1, 1],
    "esfera_2": [1, 0, 1],
    "c3_join_c3": [1, 0, 0, 1],
    "rp2": [1, 0, 0],
    "toro_7": [1, 2, 1],
    "disco_3": [1, 0, 0, 0],
}

BETTI_Q = {
    "ciclo_3_frustrado": [1, 1],
    "esfera_2": [1, 0, 1],
    "c3_join_c3": [1, 0, 0, 1],
    "rp2": [1, 0, 0],
    "toro_7": [1, 2, 1],
    "disco_3": [1, 0, 0, 0],
}

ENERGIA = {
    "ciclo_3_frustrado": 12,
    "esfera_2": 48,
    "c3_join_c3": 240,
    "rp2": 120,
    "toro_7": 168,
    "disco_3": 56,
}

EULER = {
    "ciclo_3_frustrado": 0,
    "esfera_2": 2,
    "c3_join_c3": 0,
    "rp2": 1,
    "toro_7": 0,
    "disco_3": 1,
}


class PruebasEstructura(unittest.TestCase):
    def test_testigos_cinco(self):
        self.assertEqual(len(COMPLEJOS), 5)

    def test_testigos_nombres(self):
        self.assertEqual(
            set(COMPLEJOS),
            {"ciclo_3_frustrado", "esfera_2", "c3_join_c3", "rp2",
             "toro_7"})

    def test_testigos_hodge_seis(self):
        self.assertEqual(len(HODGE), 6)
        self.assertIn("disco_3", HODGE)
        self.assertTrue(set(COMPLEJOS) <= set(HODGE))

    def test_disco_3_vertices(self):
        self.assertEqual(HODGE["disco_3"][0], 4)

    def test_cerrar_es_idempotente(self):
        for nombre, (_, caras, _) in COMPLEJOS.items():
            self.assertEqual(hm._cerrar(hm._cerrar(caras)),
                             hm._cerrar(caras), nombre)


class PruebasBEH(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = {
            nombre: bh.auditar_beh_y_gorenstein(facetas, n)
            for nombre, (n, _, facetas) in COMPLEJOS.items()
        }

    def test_campos_tres(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(set(datos["beh"]["campos"]), set(ETIQUETAS),
                             nombre)

    def test_vertices(self):
        for nombre, (n, _, _) in COMPLEJOS.items():
            self.assertEqual(self.datos[nombre]["vertices"], n, nombre)

    def test_pdim_tabla(self):
        for nombre, datos in self.datos.items():
            for etiqueta, esperado in PDIM[nombre].items():
                self.assertEqual(
                    datos["beh"]["campos"][etiqueta]["pdim"], esperado,
                    (nombre, etiqueta))

    def test_betti_totales_tabla(self):
        for nombre, datos in self.datos.items():
            for etiqueta, esperado in BETTI[nombre].items():
                self.assertEqual(
                    datos["beh"]["campos"][etiqueta]["betti_totales"],
                    esperado, (nombre, etiqueta))

    def test_betti_longitud_pdim_mas_uno(self):
        for nombre, datos in self.datos.items():
            for campo in datos["beh"]["campos"].values():
                self.assertEqual(len(campo["betti_totales"]),
                                 campo["pdim"] + 1, nombre)

    def test_cota_binomial(self):
        for nombre, datos in self.datos.items():
            for campo in datos["beh"]["campos"].values():
                self.assertTrue(campo["cota_ok"], nombre)
                self.assertEqual(len(campo["binomio"]),
                                 campo["pdim"] + 1, nombre)

    def test_binomio_coeficientes(self):
        for nombre, datos in self.datos.items():
            for campo in datos["beh"]["campos"].values():
                self.assertEqual(campo["binomio"][0], 1, nombre)
                self.assertEqual(campo["binomio"][-1], 1, nombre)

    def test_betti_domina_binomio(self):
        for nombre, datos in self.datos.items():
            for campo in datos["beh"]["campos"].values():
                for bi, ci in zip(campo["betti_totales"],
                                  campo["binomio"]):
                    self.assertGreaterEqual(bi, ci, nombre)

    def test_suma_minima_dos_a_p(self):
        for nombre, datos in self.datos.items():
            for campo in datos["beh"]["campos"].values():
                self.assertEqual(campo["suma_minima"], 2 ** campo["pdim"],
                                 nombre)
                self.assertGreaterEqual(campo["suma"],
                                        campo["suma_minima"], nombre)
                self.assertTrue(campo["suma_ok"], nombre)

    def test_identidad_alternada(self):
        for nombre, datos in self.datos.items():
            for campo in datos["beh"]["campos"].values():
                self.assertEqual(campo["alternada"], 0, nombre)
                self.assertEqual(campo["alternada_esperada"], 0, nombre)
                self.assertTrue(campo["alternada_ok"], nombre)

    def test_codimension(self):
        for nombre, (n, _, facetas) in COMPLEJOS.items():
            caras = hm._cerrar(facetas)
            dimension = bh.ts._dimension(n, caras)
            self.assertEqual(self.datos[nombre]["beh"]["codimension"],
                             n - dimension - 1, nombre)

    def test_interseccion_tabla(self):
        for nombre, datos in self.datos.items():
            for campo in datos["beh"]["campos"].values():
                self.assertEqual(campo["interseccion_completa"],
                                 INTERSECCION[nombre], nombre)

    def test_interseccion_igual_binomio(self):
        for nombre, datos in self.datos.items():
            if not INTERSECCION[nombre]:
                continue
            for campo in datos["beh"]["campos"].values():
                self.assertEqual(campo["betti_totales"], campo["binomio"],
                                 nombre)

    def test_exceso_proyectivo_estricto(self):
        for nombre in ("rp2", "toro_7"):
            for campo in self.datos[nombre]["beh"]["campos"].values():
                self.assertTrue(
                    any(b > c for b, c in zip(campo["betti_totales"],
                                              campo["binomio"])), nombre)

    def test_beh_se_cumple(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["beh"]["se_cumple"], nombre)

    def test_beh_global(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["se_cumple"], nombre)


class PruebasGorenstein(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = {
            nombre: bh.auditar_beh_y_gorenstein(facetas, n)["gorenstein"]
            for nombre, (n, _, facetas) in COMPLEJOS.items()
        }

    def test_h_vector_tabla(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["h"], H_VECTOR[nombre], nombre)

    def test_g_vector_tabla(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["g"], G_VECTOR[nombre], nombre)

    def test_h_0_uno(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["h_0"], 1, nombre)
            self.assertEqual(datos["h"][0], 1, nombre)

    def test_dimension_h(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["D"] + 1, len(datos["h"]), nombre)

    def test_g_recurrencia(self):
        for nombre, datos in self.datos.items():
            h = datos["h"]
            g = datos["g"]
            self.assertEqual(g[0], 1, nombre)
            for i in range(1, len(g)):
                self.assertEqual(g[i], h[i] - h[i - 1], (nombre, i))

    def test_g_no_negativo(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["g_no_negativo"], nombre)
            self.assertTrue(all(x >= 0 for x in datos["g"]), nombre)

    def test_simetria_tabla(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["simetria_dehn_sommerville"],
                             SIMETRIA[nombre], nombre)

    def test_simetria_indices(self):
        for nombre, datos in self.datos.items():
            h = datos["h"]
            D = datos["D"]
            igualdades = [h[i] == h[D - i] for i in range(D + 1)]
            if SIMETRIA[nombre]:
                self.assertTrue(all(igualdades), nombre)
            else:
                self.assertFalse(all(igualdades), nombre)

    def test_gorenstein_tabla(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["gorenstein"], SIMETRIA[nombre], nombre)

    def test_esferas_gorenstein(self):
        for nombre in ("ciclo_3_frustrado", "esfera_2", "c3_join_c3"):
            self.assertTrue(self.datos[nombre]["gorenstein"], nombre)
            self.assertEqual(self.datos[nombre]["h_D"], 1, nombre)

    def test_proyectivas_no_gorenstein(self):
        for nombre in ("rp2", "toro_7"):
            self.assertFalse(self.datos[nombre]["gorenstein"], nombre)

    def test_c3_join_h_simetrico(self):
        self.assertEqual(self.datos["c3_join_c3"]["h"],
                         [1, 2, 3, 2, 1])

    def test_toro_h_ultimo_negativo(self):
        self.assertEqual(self.datos["toro_7"]["h_D"], -1)

    def test_disco_h(self):
        n, _, facetas = HODGE["disco_3"]
        disco = bh.auditar_beh_y_gorenstein(facetas, n)["gorenstein"]
        self.assertEqual(disco["h"], [1, 0, 0, 0, 0])
        self.assertFalse(disco["gorenstein"])

    def test_gorenstein_se_cumple(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["se_cumple"], nombre)


class PruebasHodge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = {
            nombre: bh.auditar_laplaciano_eckmann_hodge(facetas, n)
            for nombre, (n, _, facetas) in HODGE.items()
        }

    def test_grados_dimension_mas_uno(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(len(datos["grados"]),
                             datos["dimension"] + 1, nombre)

    def test_f_vector_tabla(self):
        for nombre, datos in self.datos.items():
            self.assertEqual([g["filas"] for g in datos["grados"]],
                             F_VECTOR[nombre], nombre)

    def test_trazas_tabla(self):
        for nombre, datos in self.datos.items():
            self.assertEqual([g["traza"] for g in datos["grados"]],
                             TRAZAS[nombre], nombre)

    def test_nulidades_tabla(self):
        for nombre, datos in self.datos.items():
            self.assertEqual([g["nulidad"] for g in datos["grados"]],
                             NULIDADES[nombre], nombre)

    def test_betti_tabla(self):
        for nombre, datos in self.datos.items():
            self.assertEqual([g["betti_Q"] for g in datos["grados"]],
                             BETTI_Q[nombre], nombre)

    def test_hodge_por_grado(self):
        for nombre, datos in self.datos.items():
            for grado in datos["grados"]:
                self.assertEqual(grado["nulidad"], grado["betti_Q"],
                                 (nombre, grado["grado"]))
                self.assertTrue(grado["hodge_ok"],
                                (nombre, grado["grado"]))

    def test_rango_mas_nulidad_igual_filas(self):
        for nombre, datos in self.datos.items():
            for grado in datos["grados"]:
                self.assertEqual(grado["rango"] + grado["nulidad"],
                                 grado["filas"],
                                 (nombre, grado["grado"]))

    def test_trazas_alternadas_nulas(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["suma_trazas_alternada"], 0, nombre)
            self.assertTrue(datos["trazas_ok"], nombre)

    def test_suma_trazas(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(
                datos["suma_trazas"],
                sum(g["traza"] for g in datos["grados"]), nombre)

    def test_energia_tabla(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["energia_total"], ENERGIA[nombre], nombre)
            self.assertTrue(datos["energia_no_negativa"], nombre)

    def test_euler_tabla(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["euler_f"], EULER[nombre], nombre)
            self.assertEqual(datos["euler_betti"], EULER[nombre], nombre)
            self.assertTrue(datos["euler_ok"], nombre)

    def test_hodge_global(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["hodge_global"], nombre)
            self.assertTrue(datos["se_cumple"], nombre)

    def test_laplaciano_cuadrado_y_simetrico(self):
        for nombre, (n, _, facetas) in COMPLEJOS.items():
            caras = hm._cerrar(facetas)
            for k in range(len(F_VECTOR[nombre])):
                L = bh._laplaciano(n, caras, k)
                self.assertEqual(len(L), F_VECTOR[nombre][k], (nombre, k))
                for a in range(len(L)):
                    self.assertEqual(len(L[a]), len(L), (nombre, k, a))
                    for b in range(len(L)):
                        self.assertEqual(L[a][b], L[b][a],
                                         (nombre, k, a, b))
                        self.assertIsInstance(L[a][b], int,
                                             (nombre, k, a, b))

    def test_disco_hodge(self):
        n, _, facetas = HODGE["disco_3"]
        datos = bh.auditar_laplaciano_eckmann_hodge(facetas, n)
        self.assertEqual([g["traza"] for g in datos["grados"]],
                         [12, 24, 16, 4])
        self.assertEqual(datos["suma_trazas"], 56)
        self.assertTrue(datos["se_cumple"])

    def test_toro_betti_medio_dos(self):
        self.assertEqual(self.datos["toro_7"]["grados"][1]["betti_Q"], 2)
        self.assertEqual(self.datos["toro_7"]["grados"][1]["nulidad"], 2)


class PruebasLeyes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bloque = bh.construir_beh_hodge()

    def test_bloque_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"beh", "gorenstein", "hodge", "leyes", "todas", "limites",
             "lectura"})

    def test_bloque_todas(self):
        self.assertTrue(self.bloque["todas"])

    def test_leyes_cuatro(self):
        self.assertEqual(
            set(self.bloque["leyes"]),
            {"H_UNI_45", "H_UNI_46", "H_UNI_47", "H_UNI_48", "todas"})

    def test_leyes_nombres(self):
        for nombre in ("H_UNI_45", "H_UNI_46", "H_UNI_47", "H_UNI_48"):
            self.assertEqual(self.bloque["leyes"][nombre]["nombre"], nombre)

    def test_leyes_todas(self):
        self.assertTrue(self.bloque["leyes"]["todas"])
        for nombre in ("H_UNI_45", "H_UNI_46", "H_UNI_47", "H_UNI_48"):
            self.assertTrue(self.bloque["leyes"][nombre]["se_cumple"], nombre)

    def test_limites_cinco(self):
        self.assertEqual(len(self.bloque["limites"]), 5)

    def test_sin_float(self):
        self.assertFalse(contiene_float(self.bloque))

    def test_sin_rutas(self):
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_serializable(self):
        texto = json_canonico(self.bloque)
        self.assertEqual(json.loads(texto), self.bloque)

    def test_determinista(self):
        self.assertEqual(json_canonico(bh.construir_beh_hodge()),
                         json_canonico(self.bloque))

    def test_ley45_patron(self):
        ley = self.bloque["leyes"]["H_UNI_45"]
        self.assertTrue(ley["patron_global_ok"])
        self.assertEqual(set(ley["testigos"]), set(COMPLEJOS))

    def test_ley45_campos_resumen(self):
        for nombre, datos in self.bloque["leyes"]["H_UNI_45"][
                "testigos"].items():
            for etiqueta, campo in datos["campos"].items():
                self.assertEqual(campo["betti_totales"],
                                 BETTI[nombre][etiqueta], nombre)
                self.assertTrue(campo["cota_ok"], (nombre, etiqueta))
                self.assertTrue(campo["alternada_ok"], (nombre, etiqueta))

    def test_ley46_patron(self):
        ley = self.bloque["leyes"]["H_UNI_46"]
        self.assertTrue(ley["patron_global_ok"])
        self.assertEqual(set(ley["testigos"]), set(COMPLEJOS))

    def test_ley46_h_y_g(self):
        for nombre, datos in self.bloque["leyes"]["H_UNI_46"][
                "testigos"].items():
            self.assertEqual(datos["h"], H_VECTOR[nombre], nombre)
            self.assertEqual(datos["g"], G_VECTOR[nombre], nombre)

    def test_ley47_patron(self):
        ley = self.bloque["leyes"]["H_UNI_47"]
        self.assertTrue(ley["patron_global_ok"])
        self.assertEqual(set(ley["testigos"]), set(HODGE))

    def test_ley47_energias(self):
        for nombre, datos in self.bloque["leyes"]["H_UNI_47"][
                "testigos"].items():
            self.assertEqual(datos["energia_total"], ENERGIA[nombre], nombre)

    def test_ley48_cierre(self):
        ley = self.bloque["leyes"]["H_UNI_48"]
        self.assertTrue(ley["conjuntos_ok"])
        self.assertTrue(ley["sin_float"])
        self.assertTrue(ley["sin_rutas_absolutas"])
        self.assertTrue(ley["leyes_ok"])
        self.assertEqual(set(ley["testigos_propios"]), set(COMPLEJOS))
        self.assertEqual(set(ley["testigos_hodge"]), set(HODGE))

    def test_lectura(self):
        self.assertIsInstance(self.bloque["lectura"], str)
        self.assertIn("Hodge", self.bloque["lectura"])
        self.assertIn("Dehn-Sommerville", self.bloque["lectura"])


class PruebasRecibo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.recibo = rc.construir_recibo()

    def test_version(self):
        self.assertEqual(__version__, "0.25.0")
        self.assertEqual(self.recibo["version"], "0.25.0")

    def test_bloque_presente(self):
        self.assertIn("beh_gorenstein_y_hodge_combinatorio", self.recibo)
        self.assertTrue(
            self.recibo["beh_gorenstein_y_hodge_combinatorio"]["todas"])

    def test_estructura(self):
        resultado = vf.verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        self.assertIn("beh_presente", nombres)
        self.assertIn("H_UNI_48_se_cumple", nombres)
        self.assertIn("rp2: beh_interseccion", nombres)

    def test_recomputo(self):
        resultado = vf.verificar_por_recomputo(self.recibo)
        self.assertTrue(resultado["ok"])

    def test_self_test_incluye_bloque(self):
        resultado = vf.self_test()
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        self.assertIn("bh_leyes_todas", nombres)
        self.assertIn("rp2_beh_f2_exceso", nombres)

    def test_mutacion_beh_resellada(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["beh_gorenstein_y_hodge_combinatorio"]["beh"]["rp2"][
            "campos"]["F_2"]["pdim"] = 3
        mutado = sellar(mutado)
        resultado = vf.verificar(mutado)
        self.assertFalse(resultado["ok"])
        self.assertFalse(resultado["estructura"]["ok"])

    def test_mutacion_gorenstein_resellada(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["beh_gorenstein_y_hodge_combinatorio"]["gorenstein"][
            "toro_7"]["g"] = [1, 4]
        mutado = sellar(mutado)
        resultado = vf.verificar(mutado)
        self.assertFalse(resultado["ok"])

    def test_mutacion_hodge_resellada(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["beh_gorenstein_y_hodge_combinatorio"]["hodge"][
            "esfera_2"]["grados"][1]["nulidad"] = 1
        mutado = sellar(mutado)
        resultado = vf.verificar(mutado)
        self.assertFalse(resultado["ok"])

    def test_autonomo_local(self):
        import subprocess
        ruta = os.path.join(RAIZ, "RECIBO_UNIFICADO_CORPUS.json")
        if not os.path.exists(ruta):
            self.skipTest("recibo generado no disponible")
        resultado = subprocess.run(
            [sys.executable, "-B",
             os.path.join(RAIZ, "verificar_unificacion_autonomo.py"), ruta],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.assertEqual(resultado.returncode, 0, resultado.stdout)


if __name__ == "__main__":
    unittest.main()
