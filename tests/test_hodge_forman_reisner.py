"""Pruebas de Eckmann-Hodge racional, Forman-Ricci, Reisner y Eagon-Reiner."""

import json
import os
import sys
import unittest
from fractions import Fraction

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import hodge_forman_reisner as hf  # noqa: E402
from puente_unificado import recibo as rc  # noqa: E402
from puente_unificado import verificador as vf  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
    sellar,
)

ETIQUETAS = ("Q", "F_2", "F_3")

# (traza_harm, rango_exacto, rango_coexacto, beta, energia_total,
#  energia_harmonica) por grado.
HODGE = {
    "ciclo_3_frustrado": {
        "dimension": 1, "f_vector": [3, 3], "beta": [1, 1],
        "grados": [
            ("1/1", 2, 0, 1, "3/1", "3/1"),
            ("1/1", 0, 2, 1, "3/1", "1/3"),
        ],
    },
    "esfera_2": {
        "dimension": 2, "f_vector": [4, 6, 4], "beta": [1, 0, 1],
        "grados": [
            ("1/1", 3, 0, 1, "4/1", "4/1"),
            ("0/1", 3, 3, 0, "6/1", "0/1"),
            ("1/1", 0, 3, 1, "4/1", "0/1"),
        ],
    },
    "c3_join_c3": {
        "dimension": 3, "f_vector": [6, 15, 18, 9], "beta": [1, 0, 0, 1],
        "grados": [
            ("1/1", 5, 0, 1, "6/1", "6/1"),
            ("0/1", 10, 5, 0, "15/1", "0/1"),
            ("0/1", 8, 10, 0, "18/1", "0/1"),
            ("1/1", 0, 8, 1, "9/1", "1/9"),
        ],
    },
    "rp2": {
        "dimension": 2, "f_vector": [6, 15, 10], "beta": [1, 0, 0],
        "grados": [
            ("1/1", 5, 0, 1, "6/1", "6/1"),
            ("0/1", 10, 5, 0, "15/1", "0/1"),
            ("0/1", 0, 10, 0, "10/1", "0/1"),
        ],
    },
    "toro_7": {
        "dimension": 2, "f_vector": [7, 21, 14], "beta": [1, 2, 1],
        "grados": [
            ("1/1", 6, 0, 1, "7/1", "7/1"),
            ("2/1", 13, 6, 2, "21/1", "8/3"),
            ("1/1", 0, 13, 1, "14/1", "0/1"),
        ],
    },
    "disco_3": {
        "dimension": 3, "f_vector": [4, 6, 4, 1], "beta": [1, 0, 0, 0],
        "grados": [
            ("1/1", 3, 0, 1, "4/1", "4/1"),
            ("0/1", 3, 3, 0, "6/1", "0/1"),
            ("0/1", 1, 3, 0, "4/1", "0/1"),
            ("0/1", 0, 1, 0, "1/1", "0/1"),
        ],
    },
}

FORMAN = {
    "ciclo_3_frustrado": {"min": [3, 0], "max": [3, 0], "beta": [1, 1]},
    "esfera_2": {"min": [4, 4, 0], "max": [4, 4, 0], "beta": [1, 0, 1]},
    "c3_join_c3": {"min": [6, 3, 3, 0], "max": [6, 6, 3, 0],
                   "beta": [1, 0, 0, 1]},
    "rp2": {"min": [6, 0, 0], "max": [6, 0, 0], "beta": [1, 0, 0]},
    "toro_7": {"min": [7, -2, 0], "max": [7, -2, 0], "beta": [1, 2, 1]},
    "disco_3": {"min": [4, 4, 4, 4], "max": [4, 4, 4, 4],
                "beta": [1, 0, 0, 0]},
}

# (Q, F_2, F_3, shellable, motivo, h, restricciones, caras).
REISNER = {
    "ciclo_3_frustrado": (
        True, True, True, True, "orden_explicito",
        [1, 1, 1], [0, 1, 2], 7),
    "esfera_2": (
        True, True, True, True, "orden_explicito",
        [1, 1, 1, 1], [0, 1, 2, 3], 15),
    "c3_join_c3": (
        True, True, True, True, "orden_explicito",
        [1, 2, 3, 2, 1], [0, 1, 2, 1, 2, 3, 2, 3, 4], 49),
    "rp2": (
        True, False, True, False, "no_cohen_macaulay",
        [1, 3, 6, 0], [], 32),
    "toro_7": (
        False, False, False, False, "no_cohen_macaulay",
        [1, 4, 10, -1], [], 43),
    "disco_3": (
        True, True, True, True, "orden_explicito",
        [1, 0, 0, 0, 0], [0], 16),
}

# (cm, reg_ideal_dual, objetivo, pdim_dual) por cuerpo.
EAGON = {
    "ciclo_3_frustrado": {
        "Q": (True, 1, 1, 3), "F_2": (True, 1, 1, 3),
        "F_3": (True, 1, 1, 3)},
    "esfera_2": {
        "Q": (True, 1, 1, 4), "F_2": (True, 1, 1, 4),
        "F_3": (True, 1, 1, 4)},
    "c3_join_c3": {
        "Q": (True, 2, 2, 5), "F_2": (True, 2, 2, 5),
        "F_3": (True, 2, 2, 5)},
    "rp2": {
        "Q": (True, 3, 3, 3), "F_2": (False, 4, 3, 4),
        "F_3": (True, 3, 3, 3)},
    "toro_7": {
        "Q": (False, 5, 4, 4), "F_2": (False, 5, 4, 4),
        "F_3": (False, 5, 4, 4)},
}

PROPIOS = tuple(sorted(EAGON))


_CACHE = {}


def datos_hodge():
    if "hodge" not in _CACHE:
        _CACHE["hodge"] = {
            nombre: hf.auditar_proyectores_hodge(facetas, n)
            for nombre, (n, _, facetas) in hf.testigos_hodge().items()
        }
    return _CACHE["hodge"]


def datos_forman():
    if "forman" not in _CACHE:
        _CACHE["forman"] = {
            nombre: hf.auditar_forman_ricci(facetas, n)
            for nombre, (n, _, facetas) in hf.testigos_hodge().items()
        }
    return _CACHE["forman"]


def datos_reisner():
    if "reisner" not in _CACHE:
        _CACHE["reisner"] = {
            nombre: hf.auditar_reisner_shelling(facetas, n)
            for nombre, (n, _, facetas) in hf.testigos_hodge().items()
        }
    return _CACHE["reisner"]


def datos_eagon():
    if "eagon" not in _CACHE:
        _CACHE["eagon"] = {
            nombre: hf.auditar_eagon_reiner(facetas, n)
            for nombre, (n, _, facetas) in hf.testigos().items()
        }
    return _CACHE["eagon"]


def bloque():
    if "bloque" not in _CACHE:
        _CACHE["bloque"] = hf.construir_hodge_forman_reisner()
    return _CACHE["bloque"]


class PruebasEstructura(unittest.TestCase):
    def test_testigos_cinco(self):
        self.assertEqual(len(hf.testigos()), 5)

    def test_testigos_hodge_seis(self):
        self.assertEqual(len(hf.testigos_hodge()), 6)

    def test_testigos_hodge_incluye_disco(self):
        self.assertIn("disco_3", hf.testigos_hodge())

    def test_testigos_propios_sin_disco(self):
        self.assertEqual(
            sorted(hf.testigos()),
            ["c3_join_c3", "ciclo_3_frustrado", "esfera_2", "rp2",
             "toro_7"])

    def test_campos_tres(self):
        self.assertEqual(hf._ETIQUETAS, ETIQUETAS)


class PruebasAlgebraLineal(unittest.TestCase):
    def test_inversa_identidad(self):
        self.assertEqual(
            hf._inversa([[1, 0], [0, 1]]),
            [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]])

    def test_inversa_dos_por_dos(self):
        inversa = hf._inversa([[1, 2], [3, 4]])
        self.assertEqual(inversa[0][0], Fraction(-2))
        self.assertEqual(inversa[1][0], Fraction(3, 2))

    def test_inversa_singular(self):
        with self.assertRaises(ArithmeticError):
            hf._inversa([[1, 0], [0, 0]])

    def test_rank_identidad(self):
        self.assertEqual(hf._rank([[1, 0], [0, 1]]), 2)

    def test_rank_deficiente(self):
        self.assertEqual(hf._rank([[1, 2], [2, 4]]), 1)

    def test_rank_vacia(self):
        self.assertEqual(hf._rank([]), 0)

    def test_base_nucleo_cero(self):
        base = hf._base_nucleo([[1, 0]])
        self.assertEqual(base, [[Fraction(0), Fraction(1)]])

    def test_base_nucleo_uno(self):
        base = hf._base_nucleo([[1, -1]])
        self.assertEqual(len(base), 1)
        self.assertEqual(base[0], [Fraction(1), Fraction(1)])

    def test_proyector_recta(self):
        P = hf._proyector(2, [[Fraction(1), Fraction(0)]])
        self.assertEqual(
            [[f for f in fila] for fila in P],
            [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(0)]])

    def test_proyector_vacio(self):
        self.assertEqual(
            hf._proyector(2, []),
            [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)]])

    def test_preimagen_compatible(self):
        x = hf._preimagen([[1, 0], [0, 1]], [Fraction(2), Fraction(3)])
        self.assertEqual(x, [Fraction(2), Fraction(3)])

    def test_preimagen_incompatible(self):
        self.assertIsNone(hf._preimagen([[0]], [Fraction(1)]))

    def test_pertenece(self):
        self.assertTrue(hf._pertenece([[1, 0], [0, 1]], [Fraction(1),
                                                        Fraction(1)]))

    def test_producto_cero(self):
        self.assertTrue(hf._producto_cero([[0]], [[7]]))
        self.assertFalse(hf._producto_cero([[1]], [[7]]))


class PruebasHodge(unittest.TestCase):
    def test_vertices(self):
        for nombre, (n, _, _) in hf.testigos_hodge().items():
            self.assertEqual(datos_hodge()[nombre]["vertices"], n, nombre)

    def test_dimension(self):
        for nombre, esperado in HODGE.items():
            self.assertEqual(
                datos_hodge()[nombre]["dimension"],
                esperado["dimension"], nombre)

    def test_f_vector(self):
        for nombre, esperado in HODGE.items():
            self.assertEqual(
                datos_hodge()[nombre]["f_vector"][:len(esperado["f_vector"])],
                esperado["f_vector"], nombre)

    def test_beta(self):
        for nombre, esperado in HODGE.items():
            self.assertEqual(
                datos_hodge()[nombre]["beta"], esperado["beta"], nombre)

    def test_grados_dimension_mas_uno(self):
        for nombre, datos in datos_hodge().items():
            self.assertEqual(
                len(datos["grados"]), datos["dimension"] + 1, nombre)

    def test_trazas_armonicas(self):
        for nombre, esperado in HODGE.items():
            self.assertEqual(
                [g["traza_harm"] for g in datos_hodge()[nombre]["grados"]],
                [g[0] for g in esperado["grados"]], nombre)

    def test_rangos_exactos(self):
        for nombre, esperado in HODGE.items():
            self.assertEqual(
                [g["rango_exacto"]
                 for g in datos_hodge()[nombre]["grados"]],
                [g[1] for g in esperado["grados"]], nombre)

    def test_rangos_coexactos(self):
        for nombre, esperado in HODGE.items():
            self.assertEqual(
                [g["rango_coexacto"]
                 for g in datos_hodge()[nombre]["grados"]],
                [g[2] for g in esperado["grados"]], nombre)

    def test_energias(self):
        for nombre, esperado in HODGE.items():
            self.assertEqual(
                [g["energia_total"]
                 for g in datos_hodge()[nombre]["grados"]],
                [g[4] for g in esperado["grados"]], nombre)
            self.assertEqual(
                [g["energia_harm"]
                 for g in datos_hodge()[nombre]["grados"]],
                [g[5] for g in esperado["grados"]], nombre)

    def test_traza_igual_beta(self):
        for nombre, datos in datos_hodge().items():
            for grado in datos["grados"]:
                self.assertEqual(grado["traza_harm"],
                                 "%d/1" % grado["beta"], nombre)

    def test_idempotencia(self):
        for nombre, datos in datos_hodge().items():
            for grado in datos["grados"]:
                self.assertTrue(grado["idempotencia_ok"], nombre)

    def test_simetria(self):
        for nombre, datos in datos_hodge().items():
            for grado in datos["grados"]:
                self.assertTrue(grado["simetria_ok"], nombre)

    def test_ortogonalidad(self):
        for nombre, datos in datos_hodge().items():
            for grado in datos["grados"]:
                self.assertTrue(grado["ortogonalidad_ok"], nombre)

    def test_particion(self):
        for nombre, datos in datos_hodge().items():
            for grado in datos["grados"]:
                self.assertTrue(grado["particion_ok"], nombre)

    def test_pitagoras(self):
        for nombre, datos in datos_hodge().items():
            for grado in datos["grados"]:
                self.assertTrue(grado["pitagoras_ok"], nombre)

    def test_minimalidad_dirichlet(self):
        for nombre, datos in datos_hodge().items():
            for grado in datos["grados"]:
                self.assertTrue(grado["minimalidad_ok"], nombre)

    def test_rango_mas_beta_igual_filas(self):
        for datos in datos_hodge().values():
            for grado in datos["grados"]:
                self.assertEqual(
                    grado["rango_exacto"] + grado["beta"]
                    + grado["rango_coexacto"], grado["filas"])

    def test_se_cumple(self):
        for nombre, datos in datos_hodge().items():
            self.assertTrue(datos["se_cumple"], nombre)

    def test_proyectores_ciclo3_exactos(self):
        n, _, facetas = hf.testigos_hodge()["ciclo_3_frustrado"]
        datos = hf.auditar_proyectores_hodge(facetas, n, matrices=True)
        for grado in datos["grados"]:
            self.assertEqual(
                grado["proyectores"],
                hf._PROYECTORES_CICLO3[grado["grado"]],
                grado["grado"])

    def test_ciclo3_traza_un_tercio(self):
        datos = datos_hodge()["ciclo_3_frustrado"]
        self.assertEqual(datos["grados"][0]["traza_harm"], "1/1")
        self.assertEqual(datos["grados"][1]["traza_harm"], "1/1")

    def test_toro_central_traza_dos(self):
        self.assertEqual(
            datos_hodge()["toro_7"]["grados"][1]["traza_harm"], "2/1")

    def test_esfera_armonica_superior(self):
        self.assertEqual(
            datos_hodge()["esfera_2"]["grados"][2]["traza_harm"], "1/1")


class PruebasForman(unittest.TestCase):
    def test_minimos(self):
        for nombre, esperado in FORMAN.items():
            self.assertEqual(
                [g["min"] for g in datos_forman()[nombre]["grados"]],
                esperado["min"], nombre)

    def test_maximos(self):
        for nombre, esperado in FORMAN.items():
            self.assertEqual(
                [g["max"] for g in datos_forman()[nombre]["grados"]],
                esperado["max"], nombre)

    def test_betti(self):
        for nombre, esperado in FORMAN.items():
            self.assertEqual(
                [g["beta"] for g in datos_forman()[nombre]["grados"]],
                esperado["beta"], nombre)

    def test_grado_cero_no_aplica_bochner(self):
        for datos in datos_forman().values():
            self.assertFalse(datos["grados"][0]["aplica_bochner"])

    def test_grados_positivos_aplican_bochner(self):
        for datos in datos_forman().values():
            for grado in datos["grados"][1:]:
                self.assertTrue(grado["aplica_bochner"])

    def test_formula_aristas(self):
        for datos in datos_forman().values():
            self.assertTrue(datos["grados"][1]["aristas_formula_ok"])

    def test_esfera_aristas_cuatro(self):
        self.assertEqual(
            [a["ric"] for a in datos_forman()["esfera_2"]["grados"][1][
                "aristas"]],
            [4, 4, 4, 4, 4, 4])

    def test_ciclo_aristas_cero(self):
        self.assertEqual(
            [a["ric"] for a in datos_forman()["ciclo_3_frustrado"]["grados"][
                1]["aristas"]],
            [0, 0, 0])

    def test_toro_min_negativo(self):
        self.assertEqual(datos_forman()["toro_7"]["grados"][1]["min"], -2)

    def test_bochner(self):
        for nombre, datos in datos_forman().items():
            for grado in datos["grados"]:
                self.assertTrue(grado["bochner_ok"], nombre)

    def test_obstruccion(self):
        for nombre, datos in datos_forman().items():
            for grado in datos["grados"]:
                self.assertTrue(grado["obstruccion_ok"], nombre)

    def test_se_cumple(self):
        for nombre, datos in datos_forman().items():
            self.assertTrue(datos["se_cumple"], nombre)

    def test_familias_ciclos(self):
        familias = bloque()["leyes"]["H_UNI_54"]["familias"]["ciclos"]
        for n in range(3, 9):
            datos = familias[str(n)]
            self.assertEqual(datos["min_ric"], 0, n)
            self.assertEqual(datos["max_ric"], 0, n)
            self.assertEqual(datos["beta1"], 1, n)
            self.assertTrue(datos["se_cumple"], n)

    def test_familias_simplices(self):
        familias = bloque()["leyes"]["H_UNI_54"]["familias"]["simplices"]
        for n in range(3, 9):
            datos = familias[str(n)]
            self.assertEqual(datos["min_ric"], n, n)
            self.assertEqual(datos["max_ric"], n, n)
            self.assertEqual(datos["beta1"], 0, n)
            self.assertTrue(datos["se_cumple"], n)


class PruebasReisner(unittest.TestCase):
    def test_h_vectors(self):
        for nombre, esperado in REISNER.items():
            self.assertEqual(
                datos_reisner()[nombre]["h"], esperado[5], nombre)

    def test_cm_tres_campos(self):
        for nombre, esperado in REISNER.items():
            campos = datos_reisner()[nombre]["reisner"]["campos"]
            for i, etiqueta in enumerate(ETIQUETAS):
                self.assertIs(
                    campos[etiqueta]["cm"], esperado[i],
                    "%s:%s" % (nombre, etiqueta))

    def test_shellable(self):
        for nombre, esperado in REISNER.items():
            self.assertIs(
                datos_reisner()[nombre]["shelling"]["shellable"],
                esperado[3], nombre)

    def test_motivo(self):
        for nombre, esperado in REISNER.items():
            self.assertEqual(
                datos_reisner()[nombre]["shelling"]["motivo"],
                esperado[4], nombre)

    def test_restricciones(self):
        for nombre, esperado in REISNER.items():
            self.assertEqual(
                datos_reisner()[nombre]["shelling"]["restricciones"],
                esperado[6], nombre)

    def test_h_shelling_coincide(self):
        for nombre, esperado in REISNER.items():
            shelling = datos_reisner()[nombre]["shelling"]
            if not esperado[3]:
                continue
            self.assertTrue(shelling["coincide_h"], nombre)
            self.assertEqual(shelling["h_shelling"], esperado[5], nombre)

    def test_caras(self):
        for nombre, esperado in REISNER.items():
            self.assertEqual(
                datos_reisner()[nombre]["caras"], esperado[7], nombre)

    def test_pureza(self):
        for nombre, datos in datos_reisner().items():
            self.assertTrue(datos["shelling"]["puro"], nombre)

    def test_rp2_no_cm_mod2(self):
        campos = datos_reisner()["rp2"]["reisner"]["campos"]
        self.assertTrue(campos["Q"]["cm"])
        self.assertFalse(campos["F_2"]["cm"])
        self.assertTrue(campos["F_3"]["cm"])

    def test_rp2_primer_fallo_f2(self):
        fallo = datos_reisner()["rp2"]["reisner"]["primer_fallo"]
        self.assertEqual(fallo["campo"], "F_2")
        self.assertEqual(fallo["grado"], 1)
        self.assertEqual(fallo["betti"], 1)

    def test_toro_no_cm_ningun_campo(self):
        campos = datos_reisner()["toro_7"]["reisner"]["campos"]
        for etiqueta in ETIQUETAS:
            self.assertFalse(campos[etiqueta]["cm"], etiqueta)

    def test_toro_h_negativo(self):
        self.assertEqual(datos_reisner()["toro_7"]["h"], [1, 4, 10, -1])

    def test_enlace_vacio_bajo_dimension(self):
        # Reisner falla exactamente cuando algun enlace, incluido el vacio,
        # tiene homologia reducida no nula bajo su dimension.  Solo los
        # testigos Cohen-Macaulay sobre los tres cuerpos lo satisfacen.
        for nombre in ("ciclo_3_frustrado", "esfera_2", "c3_join_c3",
                       "disco_3"):
            datos = datos_reisner()[nombre]
            for etiqueta in ETIQUETAS:
                self.assertTrue(
                    datos["enlace_vacio"][etiqueta][
                        "cero_bajo_dimension"], nombre)

    def test_rp2_falla_enlace_vacio_mod2(self):
        datos = datos_reisner()["rp2"]["enlace_vacio"]
        self.assertTrue(datos["Q"]["cero_bajo_dimension"])
        self.assertFalse(datos["F_2"]["cero_bajo_dimension"])
        self.assertTrue(datos["F_3"]["cero_bajo_dimension"])

    def test_se_cumple(self):
        for nombre, datos in datos_reisner().items():
            self.assertTrue(datos["se_cumple"], nombre)


class PruebasEagonReiner(unittest.TestCase):
    def test_campos_completos(self):
        for nombre, datos in datos_eagon().items():
            self.assertEqual(set(datos["campos"]), set(ETIQUETAS), nombre)

    def test_tuplas(self):
        for nombre, esperado in EAGON.items():
            campos = datos_eagon()[nombre]["campos"]
            for etiqueta in ETIQUETAS:
                self.assertEqual(
                    (campos[etiqueta]["cm"],
                     campos[etiqueta]["reg_ideal_dual"],
                     campos[etiqueta]["objetivo"],
                     campos[etiqueta]["pdim_dual"]),
                    esperado[etiqueta], "%s:%s" % (nombre, etiqueta))

    def test_lineal_equivale_cm(self):
        for datos in datos_eagon().values():
            for etiqueta in ETIQUETAS:
                campo = datos["campos"][etiqueta]
                self.assertIs(campo["lineal"], campo["cm"],
                              etiqueta)

    def test_eagon_reiner(self):
        for datos in datos_eagon().values():
            for etiqueta in ETIQUETAS:
                self.assertTrue(
                    datos["campos"][etiqueta]["eagon_reiner"], etiqueta)

    def test_rp2_ruptura_mod2(self):
        campos = datos_eagon()["rp2"]["campos"]
        self.assertTrue(campos["Q"]["lineal"])
        self.assertFalse(campos["F_2"]["lineal"])
        self.assertTrue(campos["F_3"]["lineal"])
        self.assertEqual(campos["F_2"]["reg_ideal_dual"], 4)
        self.assertEqual(campos["F_2"]["objetivo"], 3)

    def test_toro_no_lineal(self):
        campos = datos_eagon()["toro_7"]["campos"]
        for etiqueta in ETIQUETAS:
            self.assertFalse(campos[etiqueta]["lineal"], etiqueta)
            self.assertEqual(campos[etiqueta]["reg_ideal_dual"], 5)
            self.assertEqual(campos[etiqueta]["objetivo"], 4)

    def test_ruptura_solo_rp2(self):
        rupturas = {
            nombre for nombre, datos in datos_eagon().items()
            if datos["ruptura_dependiente_del_cuerpo"]}
        self.assertEqual(rupturas, {"rp2"})

    def test_se_cumple(self):
        for nombre, datos in datos_eagon().items():
            self.assertTrue(datos["se_cumple"], nombre)


class PruebasLeyes(unittest.TestCase):
    def test_bloque_claves(self):
        self.assertEqual(
            set(bloque()),
            {"hodge", "forman", "reisner", "eagon_reiner", "leyes",
             "todas", "limites", "lectura"})

    def test_bloque_todas(self):
        self.assertTrue(bloque()["todas"])

    def test_hodge_testigos(self):
        self.assertEqual(set(bloque()["hodge"]), set(hf.testigos_hodge()))

    def test_forman_testigos(self):
        self.assertEqual(set(bloque()["forman"]), set(hf.testigos_hodge()))

    def test_reisner_testigos(self):
        self.assertEqual(
            set(bloque()["reisner"]), set(hf.testigos_hodge()))

    def test_eagon_testigos(self):
        self.assertEqual(
            set(bloque()["eagon_reiner"]), set(hf.testigos()))

    def test_leyes_cinco(self):
        leyes = bloque()["leyes"]
        for nombre in ("H_UNI_53", "H_UNI_54", "H_UNI_55", "H_UNI_56",
                       "H_UNI_57"):
            self.assertIn(nombre, leyes)

    def test_leyes_se_cumplen(self):
        leyes = bloque()["leyes"]
        for nombre in ("H_UNI_53", "H_UNI_54", "H_UNI_55", "H_UNI_56",
                       "H_UNI_57"):
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)

    def test_leyes_etiquetas(self):
        leyes = bloque()["leyes"]
        for nombre in ("H_UNI_53", "H_UNI_54", "H_UNI_55", "H_UNI_56",
                       "H_UNI_57"):
            self.assertEqual(leyes[nombre]["nombre"], nombre)

    def test_leyes_todas(self):
        self.assertTrue(bloque()["leyes"]["todas"])

    def test_limites_cinco(self):
        self.assertEqual(len(bloque()["limites"]), 5)

    def test_lectura_no_vacia(self):
        self.assertIsInstance(bloque()["lectura"], str)
        self.assertGreater(len(bloque()["lectura"]), 0)

    def test_ley53_patron(self):
        ley = bloque()["leyes"]["H_UNI_53"]
        self.assertTrue(ley["patron_global_ok"])
        for nombre in HODGE:
            self.assertTrue(ley["testigos"][nombre]["patron_ok"], nombre)

    def test_ley54_patron(self):
        ley = bloque()["leyes"]["H_UNI_54"]
        self.assertTrue(ley["patron_global_ok"])
        self.assertTrue(ley["familias_ok"])

    def test_ley55_patron(self):
        ley = bloque()["leyes"]["H_UNI_55"]
        self.assertTrue(ley["patron_global_ok"])
        for nombre in REISNER:
            self.assertTrue(ley["testigos"][nombre]["patron_ok"], nombre)

    def test_ley56_patron(self):
        ley = bloque()["leyes"]["H_UNI_56"]
        self.assertTrue(ley["patron_global_ok"])
        for nombre in EAGON:
            self.assertTrue(ley["testigos"][nombre]["patron_ok"], nombre)

    def test_ley57_cierre(self):
        ley = bloque()["leyes"]["H_UNI_57"]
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
            json_canonico(hf.construir_hodge_forman_reisner()),
            json_canonico(bloque()))

    def test_cierre_testigos(self):
        ley = bloque()["leyes"]["H_UNI_57"]
        self.assertEqual(set(ley["testigos_propios"]), set(hf.testigos()))
        self.assertEqual(
            set(ley["testigos_hodge"]), set(hf.testigos_hodge()))


class PruebasRecibo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.recibo = rc.construir_recibo()

    def test_version(self):
        self.assertEqual(__version__, "0.22.0")
        self.assertEqual(self.recibo["version"], "0.22.0")

    def test_bloque_presente(self):
        self.assertIn("hodge_forman_reisner", self.recibo)

    def test_bloque_igual(self):
        self.assertEqual(
            json_canonico(self.recibo["hodge_forman_reisner"]),
            json_canonico(bloque()))

    def test_verificacion_estructura(self):
        self.assertTrue(vf.verificar_estructura(self.recibo)["ok"])

    def test_verificacion_completa(self):
        self.assertTrue(
            vf.verificar(self.recibo, recalcular=True)["ok"])

    def test_self_test_incluye_bloque(self):
        resultado = vf.self_test()
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        self.assertIn("hfr_todas", nombres)
        for nombre in ("H_UNI_53", "H_UNI_54", "H_UNI_55", "H_UNI_56",
                       "H_UNI_57"):
            self.assertIn(nombre, nombres)

    def test_estructura_nombres(self):
        resultado = vf.verificar_estructura(self.recibo)
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for nombre in (
                "hodge_forman_presente", "hodge_forman_claves",
                "hodge_forman_hodge_testigos",
                "hodge_forman_forman_testigos",
                "hodge_forman_reisner_testigos",
                "hodge_forman_eagon_testigos",
                "hodge_forman_familias", "hodge_forman_limites",
                "hodge_forman_todas"):
            self.assertIn(nombre, nombres)

    def test_mutacion_una_clave_resellada(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["hodge_forman_reisner"]["hodge"]["toro_7"]["grados"][1][
            "traza_harm"] = "3/1"
        mutado = sellar(copia)
        self.assertNotEqual(mutado["sha256"], self.recibo["sha256"])
        self.assertTrue(vf.verificar_sello(mutado))
        self.assertFalse(vf.verificar_estructura(mutado)["ok"])
        self.assertFalse(vf.verificar(mutado, recalcular=True)["ok"])

    def test_mutacion_booleana_resellada(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["hodge_forman_reisner"]["reisner"]["rp2"]["reisner"][
            "campos"]["F_2"]["cm"] = True
        mutado = sellar(copia)
        self.assertTrue(vf.verificar_sello(mutado))
        self.assertFalse(vf.verificar(mutado, recalcular=True)["ok"])

    def test_mutacion_ley_resellada(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["hodge_forman_reisner"]["leyes"]["H_UNI_54"][
            "se_cumple"] = False
        self.assertFalse(
            vf.verificar_estructura(sellar(copia))["ok"])

    def test_mutacion_sin_resellar_rompe_sello(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["hodge_forman_reisner"]["forman"]["toro_7"]["grados"][1][
            "min"] = 0
        self.assertFalse(vf.verificar_sello(copia))

    def test_recibo_sin_float(self):
        self.assertFalse(contiene_float(self.recibo))


if __name__ == "__main__":
    unittest.main()
