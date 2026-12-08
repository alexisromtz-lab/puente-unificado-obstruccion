"""Pruebas de Kirchhoff-Cheeger, Froberg y cotas de Macaulay."""

import json
import os
import sys
import unittest
from fractions import Fraction

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import kirchhoff_froberg as kf  # noqa: E402
from puente_unificado import recibo as rc  # noqa: E402
from puente_unificado import verificador as vf  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
    sellar,
)

ETIQUETAS = ("Q", "F_2", "F_3")

ESPECTRO = {
    "ciclo_3_frustrado": {
        "dimension": 1,
        "grados": [(3, 1, 9, "2/3"), (3, 1, 9, "2/3")],
        "tau_comb": "9/1", "tau_grafo": 3, "det_l0": 9,
    },
    "esfera_2": {
        "dimension": 2,
        "grados": [(4, 1, 64, "3/4"), (6, 0, 4096, "3/2"),
                   (4, 1, 64, "3/4")],
        "tau_comb": "1/1", "tau_grafo": 16, "det_l0": 64,
    },
    "c3_join_c3": {
        "dimension": 3,
        "grados": [(6, 1, 7776, "5/6"), (15, 0, 117546246144, "17/6"),
                   (18, 0, 1586874322944, "4/1"), (9, 1, 104976, "2/1")],
        "tau_comb": "54/1", "tau_grafo": 1296, "det_l0": 7776,
    },
    "rp2": {
        "dimension": 2,
        "grados": [(6, 1, 7776, "5/6"), (15, 0, 40310784, "20/3"),
                   (10, 0, 5184, "35/6")],
        "tau_comb": "3/2", "tau_grafo": 1296, "det_l0": 7776,
    },
    "toro_7": {
        "dimension": 2,
        "grados": [(7, 1, 117649, "6/7"), (21, 2, 83047723206, "37/6"),
                   (14, 1, 705894, "223/42")],
        "tau_comb": "1/6", "tau_grafo": 16807, "det_l0": 117649,
    },
    "disco_3": {
        "dimension": 3,
        "grados": [(4, 1, 64, "3/4"), (6, 0, 4096, "3/2"),
                   (4, 0, 256, "1/1"), (1, 0, 4, "1/4")],
        "tau_comb": "4/1", "tau_grafo": 16, "det_l0": 64,
    },
}

FROBERG = {
    "ciclo_3_frustrado": (1, 0, True, True, 0, True),
    "esfera_2": (1, 0, True, True, 0, True),
    "c3_join_c3": (2, 6, True, False, 3, False),
    "rp2": (10, 15, True, True, 2, True),
    "toro_7": (21, 21, True, True, 2, True),
}

MACAULAY = {
    "ciclo_3_frustrado": ([1, 1, 1], 2, True),
    "esfera_2": ([1, 1, 1, 1], 3, True),
    "c3_join_c3": ([1, 2, 3, 2, 1], 4, True),
    "rp2": ([1, 3, 6, 0], 3, True),
    "toro_7": ([1, 4, 10, -1], 3, False),
    "disco_3": ([1, 0, 0, 0, 0], 4, True),
}


_CACHE = {}


def datos_espectro():
    if "espectro" not in _CACHE:
        _CACHE["espectro"] = {
            nombre: kf.auditar_espectro_kirchhoff_cheeger(facetas, n)
            for nombre, (n, _, facetas) in kf.testigos_espectro().items()
        }
    return _CACHE["espectro"]


def datos_froberg_macaulay():
    if "fm" not in _CACHE:
        _CACHE["fm"] = {
            nombre: kf.auditar_froberg_y_macaulay(facetas, n)
            for nombre, (n, _, facetas) in kf.testigos_espectro().items()
        }
    return _CACHE["fm"]


def bloque():
    if "bloque" not in _CACHE:
        _CACHE["bloque"] = kf.construir_kirchhoff_froberg()
    return _CACHE["bloque"]


class PruebasEstructura(unittest.TestCase):
    def test_testigos_propios_cinco(self):
        self.assertEqual(len(kf.testigos()), 5)

    def test_testigos_espectro_seis(self):
        self.assertEqual(len(kf.testigos_espectro()), 6)

    def test_testigos_espectro_incluye_disco(self):
        self.assertIn("disco_3", kf.testigos_espectro())

    def test_nombres_testigos(self):
        self.assertEqual(
            sorted(kf.testigos()),
            ["c3_join_c3", "ciclo_3_frustrado", "esfera_2", "rp2",
             "toro_7"])


class PruebasUtilidades(unittest.TestCase):
    def test_binomio_basico(self):
        self.assertEqual(kf._binomio(5, 2), 10)

    def test_binomio_fuera_de_rango(self):
        self.assertEqual(kf._binomio(2, 5), 0)

    def test_polinomio_vacio(self):
        self.assertEqual(kf._polinomio_caracteristico([]), [1])

    def test_polinomio_escalar(self):
        self.assertEqual(kf._polinomio_caracteristico([[2]]), [-2, 1])

    def test_polinomio_diagonal(self):
        self.assertEqual(
            kf._polinomio_caracteristico([[1, 0], [0, 2]]), [2, -3, 1])

    def test_polinomio_monico(self):
        for datos in datos_espectro().values():
            for grado in datos["grados"]:
                self.assertEqual(grado["coeficientes"][-1], 1)

    def test_polinomio_identidad(self):
        self.assertEqual(
            kf._polinomio_caracteristico([[1, 0], [0, 1]]), [1, -2, 1])

    def test_inversa_identidad(self):
        self.assertEqual(
            kf._inversa_fracciones([[1, 0], [0, 1]]),
            [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]])

    def test_inversa_dos_por_dos(self):
        inversa = kf._inversa_fracciones([[1, 2], [3, 4]])
        self.assertEqual(inversa[0][0], Fraction(-2))
        self.assertEqual(inversa[1][0], Fraction(3, 2))

    def test_inversa_singular(self):
        with self.assertRaises(ArithmeticError):
            kf._inversa_fracciones([[1, 0], [0, 0]])

    def test_columnas_independientes(self):
        self.assertEqual(
            kf._columnas_independientes([[1, 0, 0], [0, 0, 0],
                                         [0, 0, 1]], 2), [0, 2])

    def test_matriz_arbol_triangulo(self):
        self.assertEqual(kf._matriz_arbol(3, frozenset([3, 5, 6])), 3)

    def test_matriz_arbol_un_vertice(self):
        self.assertEqual(kf._matriz_arbol(1, frozenset([0])), 1)

    def test_mcs_cordal_camino(self):
        _, cordal = kf._mcs_chordal(3, [(0, 1), (1, 2)])
        self.assertTrue(cordal)

    def test_mcs_no_cordal_ciclo(self):
        _, cordal = kf._mcs_chordal(4, [(0, 1), (1, 2), (2, 3), (0, 3)])
        self.assertFalse(cordal)

    def test_mcs_cordal_triangulo(self):
        _, cordal = kf._mcs_chordal(3, [(0, 1), (1, 2), (0, 2)])
        self.assertTrue(cordal)

    def test_aristas_del_simplexo(self):
        self.assertEqual(kf._aristas(3, frozenset([3, 5, 6])),
                         [(0, 1), (0, 2), (1, 2)])

    def test_aristas_solo_dimension_dos(self):
        self.assertEqual(kf._aristas(3, frozenset([7, 3])), [(0, 1)])

    def test_complejo_independencia_triangulo(self):
        caras = kf._complejo_independencia(
            3, [(0, 1), (1, 2), (0, 2)])
        self.assertEqual(len(caras), 4)

    def test_complejo_independencia_sin_aristas(self):
        caras = kf._complejo_independencia(3, [])
        self.assertEqual(len(caras), 8)

    def test_regularidad_ideal_vacio(self):
        campos, ok = kf._regularidad_ideal_aristas(3, [])
        self.assertTrue(ok)
        self.assertEqual(campos["Q"]["reg"], 0)

    def test_macaulay_repr_nueve(self):
        self.assertEqual(kf._macaulay_repr(9, 2), [(4, 2), (3, 1)])

    def test_macaulay_repr_exacto(self):
        self.assertEqual(kf._macaulay_repr(10, 2), [(5, 2)])

    def test_macaulay_transform_cuatro(self):
        self.assertEqual(kf._macaulay_transform(4, 2), 5)

    def test_macaulay_transform_nueve(self):
        self.assertEqual(kf._macaulay_transform(9, 2), 16)

    def test_macaulay_transform_cero(self):
        self.assertEqual(kf._macaulay_transform(0, 2), 0)

    def test_macaulay_transform_uno(self):
        self.assertEqual(kf._macaulay_transform(1, 1), 1)


class PruebasEspectro(unittest.TestCase):
    def test_vertices(self):
        for nombre, (n, _, _) in kf.testigos_espectro().items():
            self.assertEqual(datos_espectro()[nombre]["vertices"], n)

    def test_dimension(self):
        for nombre, esperado in ESPECTRO.items():
            self.assertEqual(
                datos_espectro()[nombre]["dimension"],
                esperado["dimension"])

    def test_grados_dimension_mas_uno(self):
        for nombre, datos in datos_espectro().items():
            self.assertEqual(
                len(datos["grados"]), datos["dimension"] + 1, nombre)

    def test_filas(self):
        for nombre, esperado in ESPECTRO.items():
            self.assertEqual(
                [g["filas"] for g in datos_espectro()[nombre]["grados"]],
                [g[0] for g in esperado["grados"]], nombre)

    def test_beta(self):
        for nombre, esperado in ESPECTRO.items():
            self.assertEqual(
                [g["beta"] for g in datos_espectro()[nombre]["grados"]],
                [g[1] for g in esperado["grados"]], nombre)

    def test_pseudo_determinantes(self):
        for nombre, esperado in ESPECTRO.items():
            self.assertEqual(
                datos_espectro()[nombre]["pseudo_determinantes"],
                [g[2] for g in esperado["grados"]], nombre)

    def test_trazas_inversas(self):
        for nombre, esperado in ESPECTRO.items():
            self.assertEqual(
                [g["traza_inversa"]
                 for g in datos_espectro()[nombre]["grados"]],
                [g[3] for g in esperado["grados"]], nombre)

    def test_trazas_coinciden_con_independiente(self):
        for nombre, datos in datos_espectro().items():
            for grado in datos["grados"]:
                self.assertTrue(
                    grado["traza_ok"],
                    "%s grado %d" % (nombre, grado["grado"]))

    def test_ceros_bajo_beta(self):
        for nombre, datos in datos_espectro().items():
            for grado in datos["grados"]:
                self.assertTrue(grado["ceros_ok"], nombre)

    def test_coeficientes_cero_bajo_beta(self):
        for datos in datos_espectro().values():
            for grado in datos["grados"]:
                self.assertTrue(
                    all(c == 0
                        for c in grado["coeficientes"][:grado["beta"]]))

    def test_monico(self):
        for datos in datos_espectro().values():
            for grado in datos["grados"]:
                self.assertTrue(grado["monico_ok"])

    def test_pseudo_positivo(self):
        for datos in datos_espectro().values():
            for grado in datos["grados"]:
                self.assertGreater(grado["pseudo_determinante"], 0)

    def test_rango_mas_beta_igual_filas(self):
        for datos in datos_espectro().values():
            for grado in datos["grados"]:
                self.assertEqual(
                    grado["rango"] + grado["beta"], grado["filas"])

    def test_tau_comb(self):
        for nombre, esperado in ESPECTRO.items():
            self.assertEqual(
                datos_espectro()[nombre]["tau_comb"],
                esperado["tau_comb"], nombre)

    def test_tau_grafo(self):
        for nombre, esperado in ESPECTRO.items():
            self.assertEqual(
                datos_espectro()[nombre]["tau_grafo"],
                esperado["tau_grafo"], nombre)

    def test_det_l0(self):
        for nombre, esperado in ESPECTRO.items():
            self.assertEqual(
                datos_espectro()[nombre]["det_l0"],
                esperado["det_l0"], nombre)

    def test_matriz_arbol(self):
        for nombre, datos in datos_espectro().items():
            self.assertTrue(datos["matriz_arbol_ok"], nombre)
            self.assertEqual(
                datos["matriz_arbol_esperado"],
                datos["vertices"] * datos["tau_grafo"])

    def test_pseudo_determinante_grado_cero(self):
        for nombre, datos in datos_espectro().items():
            self.assertEqual(
                datos["pseudo_determinantes"][0], datos["det_l0"], nombre)

    def test_se_cumple(self):
        for nombre, datos in datos_espectro().items():
            self.assertTrue(datos["se_cumple"], nombre)

    def test_grado_cero_ceros_es_beta(self):
        for nombre, datos in datos_espectro().items():
            self.assertEqual(datos["grados"][0]["beta"], 1, nombre)

    def test_c3_tau_comb_nueve(self):
        self.assertEqual(
            datos_espectro()["ciclo_3_frustrado"]["tau_comb"], "9/1")

    def test_esfera_tau_comb_uno(self):
        self.assertEqual(datos_espectro()["esfera_2"]["tau_comb"], "1/1")

    def test_join_tau_comb(self):
        self.assertEqual(
            datos_espectro()["c3_join_c3"]["tau_comb"], "54/1")

    def test_rp2_tau_comb_medio(self):
        self.assertEqual(datos_espectro()["rp2"]["tau_comb"], "3/2")

    def test_toro_tau_comb_sexto(self):
        self.assertEqual(datos_espectro()["toro_7"]["tau_comb"], "1/6")

    def test_disco_tau_comb(self):
        self.assertEqual(datos_espectro()["disco_3"]["tau_comb"], "4/1")

    def test_toro_beta_central_dos(self):
        self.assertEqual(datos_espectro()["toro_7"]["grados"][1]["beta"], 2)

    def test_toro_pseudo_central(self):
        self.assertEqual(
            datos_espectro()["toro_7"]["grados"][1][
                "pseudo_determinante"], 83047723206)

    def test_join_pseudo_grado_dos(self):
        self.assertEqual(
            datos_espectro()["c3_join_c3"]["grados"][2][
                "pseudo_determinante"], 1586874322944)

    def test_disco_grado_tres_fila_uno(self):
        grado = datos_espectro()["disco_3"]["grados"][3]
        self.assertEqual(grado["filas"], 1)
        self.assertEqual(grado["pseudo_determinante"], 4)


class PruebasFroberg(unittest.TestCase):
    def test_aplica_cinco(self):
        fm = datos_froberg_macaulay()
        for nombre in FROBERG:
            self.assertTrue(fm[nombre]["froberg"]["aplica"], nombre)

    def test_dual_facetas(self):
        fm = datos_froberg_macaulay()
        for nombre, esperado in FROBERG.items():
            self.assertEqual(
                fm[nombre]["froberg"]["dual_facetas"], esperado[0], nombre)

    def test_aristas(self):
        fm = datos_froberg_macaulay()
        for nombre, esperado in FROBERG.items():
            self.assertEqual(
                fm[nombre]["froberg"]["aristas"], esperado[1], nombre)

    def test_grafo_cordal(self):
        fm = datos_froberg_macaulay()
        for nombre, esperado in FROBERG.items():
            self.assertIs(
                fm[nombre]["froberg"]["grafo_cordal"], esperado[2], nombre)

    def test_complemento_cordal(self):
        fm = datos_froberg_macaulay()
        for nombre, esperado in FROBERG.items():
            self.assertIs(
                fm[nombre]["froberg"]["complemento_cordal"],
                esperado[3], nombre)

    def test_regularidad_tres_campos(self):
        fm = datos_froberg_macaulay()
        for nombre, esperado in FROBERG.items():
            campos = fm[nombre]["froberg"]["campos"]
            for etiqueta in ETIQUETAS:
                self.assertEqual(
                    campos[etiqueta]["reg"], esperado[4],
                    "%s:%s" % (nombre, etiqueta))

    def test_resolucion_lineal(self):
        fm = datos_froberg_macaulay()
        for nombre, esperado in FROBERG.items():
            self.assertIs(
                fm[nombre]["froberg"]["resolucion_lineal"],
                esperado[5], nombre)

    def test_equivalencia(self):
        fm = datos_froberg_macaulay()
        for nombre in FROBERG:
            self.assertTrue(
                fm[nombre]["froberg"]["equivalencia_ok"], nombre)

    def test_equivalencia_es_complemento(self):
        fm = datos_froberg_macaulay()
        for nombre in FROBERG:
            froberg = fm[nombre]["froberg"]
            self.assertEqual(
                froberg["resolucion_lineal"],
                froberg["complemento_cordal"], nombre)

    def test_se_cumple(self):
        fm = datos_froberg_macaulay()
        for nombre in FROBERG:
            self.assertTrue(fm[nombre]["froberg"]["se_cumple"], nombre)

    def test_unico_no_lineal_join(self):
        fm = datos_froberg_macaulay()
        no_lineales = [
            nombre for nombre in FROBERG
            if fm[nombre]["froberg"]["resolucion_lineal"] is False]
        self.assertEqual(no_lineales, ["c3_join_c3"])

    def test_join_reg_tres(self):
        campos = datos_froberg_macaulay()["c3_join_c3"]["froberg"]["campos"]
        for etiqueta in ETIQUETAS:
            self.assertEqual(campos[etiqueta]["reg"], 3)

    def test_join_complemento_k33_no_cordal(self):
        froberg = datos_froberg_macaulay()["c3_join_c3"]["froberg"]
        self.assertTrue(froberg["grafo_cordal"])
        self.assertFalse(froberg["complemento_cordal"])

    def test_c3_grafo_vacio(self):
        froberg = datos_froberg_macaulay()["ciclo_3_frustrado"]["froberg"]
        self.assertEqual(froberg["aristas"], 0)
        self.assertEqual(froberg["campos"]["Q"]["reg"], 0)

    def test_rp2_grafo_completo(self):
        froberg = datos_froberg_macaulay()["rp2"]["froberg"]
        self.assertEqual(froberg["aristas"], 15)
        self.assertTrue(froberg["grafo_cordal"])

    def test_mcs_orden_permutacion(self):
        fm = datos_froberg_macaulay()
        for nombre, (n, _, _) in kf.testigos_espectro().items():
            if nombre not in FROBERG:
                continue
            orden = fm[nombre]["froberg"]["mcs_orden"]
            self.assertEqual(sorted(orden), list(range(n)), nombre)

    def test_campos_completos(self):
        fm = datos_froberg_macaulay()
        for nombre in FROBERG:
            self.assertEqual(
                set(fm[nombre]["froberg"]["campos"]), set(ETIQUETAS))


class PruebasMacaulay(unittest.TestCase):
    def test_h_vectors(self):
        fm = datos_froberg_macaulay()
        for nombre, esperado in MACAULAY.items():
            self.assertEqual(fm[nombre]["macaulay"]["h"], esperado[0], nombre)

    def test_dimensiones(self):
        fm = datos_froberg_macaulay()
        for nombre, esperado in MACAULAY.items():
            self.assertEqual(fm[nombre]["macaulay"]["D"], esperado[1], nombre)

    def test_h_cero_uno(self):
        fm = datos_froberg_macaulay()
        for nombre in MACAULAY:
            self.assertTrue(fm[nombre]["macaulay"]["h_0_uno"], nombre)

    def test_macaulay_ok(self):
        fm = datos_froberg_macaulay()
        for nombre, esperado in MACAULAY.items():
            self.assertIs(
                fm[nombre]["macaulay"]["macaulay_ok"], esperado[2], nombre)

    def test_cotas_dimension(self):
        fm = datos_froberg_macaulay()
        for nombre, datos in fm.items():
            self.assertEqual(
                len(datos["macaulay"]["cotas"]),
                datos["macaulay"]["D"] - 1, nombre)

    def test_transformada_binomial(self):
        fm = datos_froberg_macaulay()
        for nombre, datos in fm.items():
            for cota in datos["macaulay"]["cotas"]:
                self.assertEqual(
                    cota["transformada"],
                    kf._macaulay_transform(cota["h_i"], cota["i"]), nombre)

    def test_cota_indice(self):
        for datos in datos_froberg_macaulay().values():
            for i, cota in enumerate(datos["macaulay"]["cotas"], start=1):
                self.assertEqual(cota["i"], i)

    def test_h_siguiente(self):
        fm = datos_froberg_macaulay()
        for nombre, datos in fm.items():
            h = datos["macaulay"]["h"]
            for cota in datos["macaulay"]["cotas"]:
                self.assertEqual(cota["h_siguiente"], h[cota["i"] + 1])

    def test_toro_rompe_negatividad(self):
        macaulay = datos_froberg_macaulay()["toro_7"]["macaulay"]
        self.assertEqual(macaulay["h"], [1, 4, 10, -1])
        self.assertFalse(macaulay["macaulay_ok"])
        self.assertLess(macaulay["h"][3], 0)

    def test_toro_cota_negativa(self):
        macaulay = datos_froberg_macaulay()["toro_7"]["macaulay"]
        self.assertFalse(macaulay["cotas"][1]["se_cumple"])

    def test_rp2_satisface_pese_a_no_gorenstein(self):
        macaulay = datos_froberg_macaulay()["rp2"]["macaulay"]
        self.assertEqual(macaulay["h"], [1, 3, 6, 0])
        self.assertTrue(macaulay["macaulay_ok"])

    def test_join_satisface(self):
        self.assertTrue(
            datos_froberg_macaulay()["c3_join_c3"]["macaulay"][
                "macaulay_ok"])

    def test_disco_satisface(self):
        self.assertTrue(
            datos_froberg_macaulay()["disco_3"]["macaulay"][
                "macaulay_ok"])

    def test_se_cumple(self):
        fm = datos_froberg_macaulay()
        for nombre, datos in fm.items():
            self.assertIs(
                datos["macaulay"]["se_cumple"], MACAULAY[nombre][2], nombre)

    def test_solo_toro_falla(self):
        fm = datos_froberg_macaulay()
        fallan = [
            nombre for nombre, datos in fm.items()
            if not datos["macaulay"]["macaulay_ok"]]
        self.assertEqual(fallan, ["toro_7"])


class PruebasLeyes(unittest.TestCase):
    def test_bloque_claves(self):
        self.assertEqual(
            set(bloque()),
            {"espectro", "froberg", "macaulay", "leyes", "todas",
             "limites", "lectura"})

    def test_bloque_todas(self):
        self.assertTrue(bloque()["todas"])

    def test_espectro_testigos(self):
        self.assertEqual(
            set(bloque()["espectro"]), set(kf.testigos_espectro()))

    def test_froberg_testigos(self):
        self.assertEqual(set(bloque()["froberg"]), set(kf.testigos()))

    def test_macaulay_testigos(self):
        self.assertEqual(
            set(bloque()["macaulay"]), set(kf.testigos_espectro()))

    def test_leyes_cuatro(self):
        leyes = bloque()["leyes"]
        for nombre in ("H_UNI_49", "H_UNI_50", "H_UNI_51", "H_UNI_52"):
            self.assertIn(nombre, leyes)

    def test_leyes_se_cumplen(self):
        leyes = bloque()["leyes"]
        for nombre in ("H_UNI_49", "H_UNI_50", "H_UNI_51", "H_UNI_52"):
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)

    def test_leyes_etiquetas(self):
        leyes = bloque()["leyes"]
        for nombre in ("H_UNI_49", "H_UNI_50", "H_UNI_51", "H_UNI_52"):
            self.assertEqual(leyes[nombre]["nombre"], nombre)

    def test_leyes_todas(self):
        self.assertTrue(bloque()["leyes"]["todas"])

    def test_limites_cinco(self):
        self.assertEqual(len(bloque()["limites"]), 5)

    def test_lectura_no_vacia(self):
        self.assertIsInstance(bloque()["lectura"], str)
        self.assertGreater(len(bloque()["lectura"]), 0)

    def test_ley49_patron(self):
        ley = bloque()["leyes"]["H_UNI_49"]
        self.assertTrue(ley["patron_global_ok"])
        for nombre in ESPECTRO:
            self.assertTrue(ley["testigos"][nombre]["patron_ok"], nombre)

    def test_ley50_patron(self):
        ley = bloque()["leyes"]["H_UNI_50"]
        self.assertTrue(ley["patron_global_ok"])
        for nombre in FROBERG:
            self.assertTrue(ley["testigos"][nombre]["patron_ok"], nombre)

    def test_ley51_patron(self):
        ley = bloque()["leyes"]["H_UNI_51"]
        self.assertTrue(ley["patron_global_ok"])
        for nombre in MACAULAY:
            self.assertTrue(ley["testigos"][nombre]["patron_ok"], nombre)

    def test_ley52_cierre(self):
        ley = bloque()["leyes"]["H_UNI_52"]
        self.assertTrue(ley["conjuntos_ok"])
        self.assertTrue(ley["leyes_ok"])

    def test_sin_float(self):
        self.assertFalse(contiene_float(bloque()))

    def test_sin_rutas(self):
        self.assertFalse(contiene_ruta_absoluta(bloque()))

    def test_serializable(self):
        texto = json_canonico(bloque())
        self.assertEqual(json.loads(texto), bloque())

    def test_determinista(self):
        self.assertEqual(
            json_canonico(kf.construir_kirchhoff_froberg()),
            json_canonico(bloque()))

    def test_testigos_cierre(self):
        ley = bloque()["leyes"]["H_UNI_52"]
        self.assertEqual(set(ley["testigos_propios"]), set(kf.testigos()))
        self.assertEqual(
            set(ley["testigos_espectro"]), set(kf.testigos_espectro()))


class PruebasRecibo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.recibo = rc.construir_recibo()

    def test_version(self):
        self.assertEqual(__version__, "0.23.0")
        self.assertEqual(self.recibo["version"], "0.23.0")

    def test_bloque_presente(self):
        self.assertIn("kirchhoff_froberg_y_macaulay", self.recibo)

    def test_bloque_igual(self):
        self.assertEqual(
            json_canonico(self.recibo["kirchhoff_froberg_y_macaulay"]),
            json_canonico(bloque()))

    def test_verificacion_estructura(self):
        resultado = vf.verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])

    def test_verificacion_completa(self):
        resultado = vf.verificar(self.recibo, recalcular=True)
        self.assertTrue(resultado["ok"])

    def test_self_test_incluye_bloque(self):
        resultado = vf.self_test()
        self.assertTrue(resultado["ok"])
        nombres = {
            c["comprobacion"] for c in resultado["comprobaciones"]}
        self.assertIn("kf_todas", nombres)
        self.assertIn("H_UNI_49", nombres)
        self.assertIn("H_UNI_50", nombres)
        self.assertIn("H_UNI_51", nombres)
        self.assertIn("H_UNI_52", nombres)

    def test_estructura_nombres(self):
        resultado = vf.verificar_estructura(self.recibo)
        nombres = {
            c["comprobacion"] for c in resultado["comprobaciones"]}
        self.assertIn("kirchhoff_presente", nombres)
        self.assertIn("kirchhoff_espectro_testigos", nombres)
        self.assertIn("kirchhoff_froberg_testigos", nombres)
        self.assertIn("kirchhoff_macaulay_testigos", nombres)
        self.assertIn("kirchhoff_todas", nombres)

    def test_mutacion_resellada_cambia_sello(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["kirchhoff_froberg_y_macaulay"]["espectro"]["rp2"][
            "grados"][1]["pseudo_determinante"] = 1
        mutado = sellar(copia)
        self.assertNotEqual(mutado["sha256"], self.recibo["sha256"])
        self.assertTrue(vf.verificar_sello(mutado))

    def test_mutacion_resellada_falla(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["kirchhoff_froberg_y_macaulay"]["macaulay"]["toro_7"][
            "macaulay_ok"] = True
        mutado = sellar(copia)
        resultado = vf.verificar(mutado, recalcular=True)
        self.assertFalse(resultado["ok"])

    def test_estructura_acepta_mutacion_de_ley(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["kirchhoff_froberg_y_macaulay"]["leyes"]["H_UNI_50"][
            "se_cumple"] = False
        resultado = vf.verificar_estructura(sellar(copia))
        self.assertFalse(resultado["ok"])

    def test_recibo_sin_float(self):
        self.assertFalse(contiene_float(self.recibo))


if __name__ == "__main__":
    unittest.main()
