"""Pruebas de Betti graduados, calor, Ollivier-Ricci y rigidez (v0.15.0)."""

import json
import os
import sys
import unittest
from fractions import Fraction

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import (  # noqa: E402
    betti_calor_ollivier_rigidez as bc,
)
from puente_unificado import recibo as rc  # noqa: E402
from puente_unificado import verificador as vf  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
    sellar,
)

ETIQUETAS = ("Q", "F_2", "F_3")

DIM = {
    "ciclo_3_frustrado": 1,
    "esfera_2": 2,
    "c3_join_c3": 3,
    "rp2": 2,
    "toro_7": 2,
    "disco_3": 3,
}

F_VECTOR = {
    "ciclo_3_frustrado": [3, 3],
    "esfera_2": [4, 6, 4],
    "c3_join_c3": [6, 15, 18, 9],
    "rp2": [6, 15, 10],
    "toro_7": [7, 21, 14],
    "disco_3": [4, 6, 4, 1],
}

BETTI = {
    "c3_join_c3": {
        "Q": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
        "F_2": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
        "F_3": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
    },
    "ciclo_3_frustrado": {
        "Q": [(0, 0, 1), (1, 3, 1)],
        "F_2": [(0, 0, 1), (1, 3, 1)],
        "F_3": [(0, 0, 1), (1, 3, 1)],
    },
    "disco_3": {
        "Q": [(0, 0, 1)], "F_2": [(0, 0, 1)], "F_3": [(0, 0, 1)],
    },
    "esfera_2": {
        "Q": [(0, 0, 1), (1, 4, 1)],
        "F_2": [(0, 0, 1), (1, 4, 1)],
        "F_3": [(0, 0, 1), (1, 4, 1)],
    },
    "rp2": {
        "Q": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6)],
        "F_2": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6),
                (3, 6, 1), (4, 6, 1)],
        "F_3": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6)],
    },
    "toro_7": {
        "Q": [(0, 0, 1), (1, 3, 21), (2, 4, 49), (3, 5, 42),
              (4, 6, 14), (4, 7, 1), (5, 7, 2)],
        "F_2": [(0, 0, 1), (1, 3, 21), (2, 4, 49), (3, 5, 42),
                (4, 6, 14), (4, 7, 1), (5, 7, 2)],
        "F_3": [(0, 0, 1), (1, 3, 21), (2, 4, 49), (3, 5, 42),
                (4, 6, 14), (4, 7, 1), (5, 7, 2)],
    },
}

PDIM = {
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "disco_3": {"Q": 0, "F_2": 0, "F_3": 0},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

CM = {
    "c3_join_c3": {"Q": True, "F_2": True, "F_3": True},
    "ciclo_3_frustrado": {"Q": True, "F_2": True, "F_3": True},
    "disco_3": {"Q": True, "F_2": True, "F_3": True},
    "esfera_2": {"Q": True, "F_2": True, "F_3": True},
    "rp2": {"Q": True, "F_2": False, "F_3": True},
    "toro_7": {"Q": False, "F_2": False, "F_3": False},
}

TOTAL = {
    "c3_join_c3": {"Q": 4, "F_2": 4, "F_3": 4},
    "ciclo_3_frustrado": {"Q": 2, "F_2": 2, "F_3": 2},
    "disco_3": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 2, "F_2": 2, "F_3": 2},
    "rp2": {"Q": 32, "F_2": 34, "F_3": 32},
    "toro_7": {"Q": 130, "F_2": 130, "F_3": 130},
}

# grado -> (filas, ((M_1, bajo, alto), (M_2, ...), (M_3, ...)))
MOMENTOS = {
    "c3_join_c3": {
        0: (6, ((30, 0, 30), (180, 0, 180), (1080, 0, 1080))),
        1: (15, ((84, 30, 54), (486, 180, 306), (2862, 1080, 1782))),
        2: (18, ((90, 54, 36), (486, 306, 180), (2754, 1782, 972))),
        3: (9, ((36, 36, 0), (180, 180, 0), (972, 972, 0))),
    },
    "ciclo_3_frustrado": {
        0: (3, ((6, 0, 6), (18, 0, 18), (54, 0, 54))),
        1: (3, ((6, 6, 0), (18, 18, 0), (54, 54, 0))),
    },
    "disco_3": {
        0: (4, ((12, 0, 12), (48, 0, 48), (192, 0, 192))),
        1: (6, ((24, 12, 12), (96, 48, 48), (384, 192, 192))),
        2: (4, ((16, 12, 4), (64, 48, 16), (256, 192, 64))),
        3: (1, ((4, 4, 0), (16, 16, 0), (64, 64, 0))),
    },
    "esfera_2": {
        0: (4, ((12, 0, 12), (48, 0, 48), (192, 0, 192))),
        1: (6, ((24, 12, 12), (96, 48, 48), (384, 192, 192))),
        2: (4, ((12, 12, 0), (48, 48, 0), (192, 192, 0))),
    },
    "rp2": {
        0: (6, ((30, 0, 30), (180, 0, 180), (1080, 0, 1080))),
        1: (15, ((60, 30, 30), (300, 180, 120), (1620, 1080, 540))),
        2: (10, ((30, 30, 0), (120, 120, 0), (540, 540, 0))),
    },
    "toro_7": {
        0: (7, ((42, 0, 42), (294, 0, 294), (2058, 0, 2058))),
        1: (21, ((84, 42, 42), (462, 294, 168), (2814, 2058, 756))),
        2: (14, ((42, 42, 0), (168, 168, 0), (756, 756, 0))),
    },
}

GREEN = {
    "c3_join_c3": ["12/7", "33/14", "45/14", "18/7"],
    "ciclo_3_frustrado": ["3/2", "3/2"],
    "disco_3": ["8/5", "6/5", "4/5", "1/5"],
    "esfera_2": ["8/5", "6/5", "8/5"],
    "rp2": ["12/7", "300/77", "35/11"],
    "toro_7": ["7/4", "177/28", "32/7"],
}

# aristas, kappa(alfa=0) min/max, kappa(alfa=1/2) min/max
OLLIVIER = {
    "c3_join_c3": (15, "4/5", "4/5", "3/5", "3/5"),
    "ciclo_3_frustrado": (3, "1/2", "1/2", "3/4", "3/4"),
    "disco_3": (6, "2/3", "2/3", "2/3", "2/3"),
    "esfera_2": (6, "2/3", "2/3", "2/3", "2/3"),
    "rp2": (15, "4/5", "4/5", "3/5", "3/5"),
    "toro_7": (21, "5/6", "5/6", "7/12", "7/12"),
}

RIGIDEZ = {
    "esfera_2": (4, 6, 6, 0, 0),
    "octaedro": (6, 12, 12, 0, 0),
    "icosaedro": (12, 30, 30, 0, 0),
    "toro_7": (7, 21, 15, 0, 6),
}

_CACHE = {}


def _bco_s(valor):
    if isinstance(valor, str):
        return valor
    return "%d/1" % (valor,)


def bloque():
    if "bloque" not in _CACHE:
        _CACHE["bloque"] = bc.construir_betti_calor_ollivier_rigidez()
    return _CACHE["bloque"]


def betti():
    if "betti" not in _CACHE:
        _CACHE["betti"] = {
            nombre: bc.auditar_betti(n, facetas)
            for nombre, (n, _, facetas) in bc.testigos_hodge().items()
        }
    return _CACHE["betti"]


def calor():
    if "calor" not in _CACHE:
        _CACHE["calor"] = {
            nombre: bc.auditar_calor(n, caras)
            for nombre, (n, caras, _) in bc.testigos_hodge().items()
        }
    return _CACHE["calor"]


def ollivier():
    if "ollivier" not in _CACHE:
        _CACHE["ollivier"] = {
            nombre: bc.auditar_ollivier(n, caras)
            for nombre, (n, caras, _) in bc.testigos_hodge().items()
        }
    return _CACHE["ollivier"]


class PruebasEstructura(unittest.TestCase):
    def test_testigos_cinco(self):
        self.assertEqual(len(bc.testigos()), 5)

    def test_testigos_hodge_seis(self):
        self.assertEqual(len(bc.testigos_hodge()), 6)

    def test_testigos_hodge_incluye_disco(self):
        self.assertIn("disco_3", bc.testigos_hodge())

    def test_testigos_sin_disco(self):
        self.assertNotIn("disco_3", bc.testigos())

    def test_campos_tres(self):
        self.assertEqual(bc._ETIQUETAS, ETIQUETAS)

    def test_alfas_dos(self):
        self.assertEqual(
            [fstr for fstr, _ in bc._ALFAS], ["alfa_0", "alfa_1_2"])
        self.assertEqual([valor for _, valor in bc._ALFAS],
                         [Fraction(0), Fraction(1, 2)])

    def test_nombres_testigos_esperados(self):
        self.assertEqual(sorted(bc.testigos_hodge()), sorted(DIM))


class PruebasBettiGraduados(unittest.TestCase):
    def test_tablas_y_cuerpos(self):
        for nombre in sorted(DIM):
            datos = betti()[nombre]
            with self.subTest(testigo=nombre):
                self.assertEqual(datos["vertices"],
                                 bc.testigos_hodge()[nombre][0])
                self.assertEqual(datos["dimension"], DIM[nombre])
                self.assertEqual(datos["krull"], DIM[nombre] + 1)
                self.assertIs(datos["se_cumple"], True)
                for etiqueta in ETIQUETAS:
                    campo = datos["campos"][etiqueta]
                    self.assertEqual(campo["pdim"], PDIM[nombre][etiqueta])
                    self.assertEqual(
                        campo["profundidad"],
                        datos["vertices"] - PDIM[nombre][etiqueta])
                    self.assertIs(campo["cohen_macaulay"],
                                  CM[nombre][etiqueta])
                    self.assertEqual(
                        [tuple(fila) for fila in campo["tabla"]],
                        BETTI[nombre][etiqueta])
                    self.assertEqual(campo["total_betti"],
                                     TOTAL[nombre][etiqueta])
                    self.assertIs(campo["tabla_esperada_ok"], True)
                    self.assertIs(campo["identidad_hilbert_ok"], True)
                    self.assertIs(campo["auslander_buchsbaum_ok"], True)
                    self.assertIs(campo["euler_graduada_ok"], True)

    def test_hilbert_grado_total(self):
        # La identidad de Hilbert se certifica entrada por entrada.
        for nombre in sorted(DIM):
            datos = betti()[nombre]
            with self.subTest(testigo=nombre):
                self.assertEqual(
                    len(datos["h_vector"]), datos["dimension"] + 2)

    def test_rp2_salto_mod2(self):
        rp2 = betti()["rp2"]
        self.assertEqual(rp2["campos"]["F_2"]["tabla"][-1], [4, 6, 1])
        self.assertEqual(rp2["campos"]["F_2"]["tabla"][-2], [3, 6, 1])
        self.assertEqual(rp2["campos"]["Q"]["profundidad"], 3)
        self.assertEqual(rp2["campos"]["F_2"]["profundidad"], 2)
        self.assertEqual(rp2["campos"]["F_3"]["profundidad"], 3)
        self.assertFalse(rp2["campos"]["F_2"]["cohen_macaulay"])
        self.assertTrue(rp2["campos"]["Q"]["cohen_macaulay"])
        self.assertTrue(rp2["dependiente_del_cuerpo"])

    def test_toro_no_cohen_macaulay(self):
        datos = betti()["toro_7"]
        for etiqueta in ETIQUETAS:
            self.assertFalse(datos["campos"][etiqueta]["cohen_macaulay"])
            self.assertEqual(datos["campos"][etiqueta]["profundidad"], 2)
        self.assertFalse(datos["dependiente_del_cuerpo"])

    def test_ley_58(self):
        ley = bc.ley_betti_graduados()
        self.assertEqual(ley["nombre"], "H_UNI_58")
        self.assertIs(ley["se_cumple"], True)
        self.assertIs(ley["rp2"]["salto_ok"], True)
        self.assertIs(ley["toro_no_cohen_macaulay_ok"], True)
        self.assertEqual(ley["rp2"]["beta_4_6"],
                         {"Q": 0, "F_2": 1, "F_3": 0})
        self.assertEqual(ley["rp2"]["profundidad"],
                         {"Q": 3, "F_2": 2, "F_3": 3})

    def test_ley_58_bloque(self):
        ley = bloque()["betti"]
        self.assertEqual(ley, bloque()["leyes"]["H_UNI_58"])
        self.assertIs(ley["se_cumple"], True)


class PruebasCalor(unittest.TestCase):
    def test_momentos_por_grado(self):
        for nombre in sorted(DIM):
            datos = calor()[nombre]
            esperado = MOMENTOS[nombre]
            with self.subTest(testigo=nombre):
                self.assertIs(datos["se_cumple"], True)
                self.assertEqual(len(datos["grados"]), len(esperado))
                for grado in datos["grados"]:
                    k = grado["grado"]
                    filas, triples = esperado[k]
                    self.assertEqual(grado["filas"], filas)
                    self.assertEqual(
                        [[_bco_s(x) for x in momento]
                         for momento in grado["momentos"]],
                        [[_bco_s(x) for x in triple] for triple in triples])
                    self.assertIs(grado["aditividad_ok"], True)
                    self.assertIs(grado["descomposicion_ok"], True)
                    self.assertIs(grado["traza_cerrada_ok"], True)

    def test_mckean_singer(self):
        for nombre in sorted(DIM):
            datos = calor()[nombre]
            with self.subTest(testigo=nombre):
                self.assertEqual(datos["mckean_singer"], [Fraction(0)] * 3)
                self.assertIs(datos["mckean_singer_ok"], True)

    def test_euleridad_hodge(self):
        for nombre in sorted(DIM):
            datos = calor()[nombre]
            with self.subTest(testigo=nombre):
                self.assertEqual(datos["euler_hodge"],
                                 datos["euler_combinatoria"])
                self.assertIs(datos["euler_ok"], True)
                f = datos["f_vector"]
                self.assertEqual(
                    datos["euler_combinatoria"],
                    sum((-1) ** k * f[k] for k in range(DIM[nombre] + 1)))

    def test_hodge_betti(self):
        for nombre in sorted(DIM):
            datos = calor()[nombre]
            with self.subTest(testigo=nombre):
                for grado in datos["grados"]:
                    self.assertIs(grado["hodge_ok"], True)
                    self.assertEqual(grado["betti"],
                                     grado["betti_topologico"])

    def test_f_vector(self):
        for nombre in sorted(DIM):
            datos = calor()[nombre]
            with self.subTest(testigo=nombre):
                self.assertEqual(datos["f_vector"][:len(F_VECTOR[nombre])],
                                 F_VECTOR[nombre])

    def test_green(self):
        for nombre in sorted(DIM):
            datos = calor()[nombre]
            with self.subTest(testigo=nombre):
                self.assertEqual(
                    [fstr(grado["traza_green"])
                     for grado in datos["grados"]],
                    GREEN[nombre])
                for grado in datos["grados"]:
                    self.assertIs(grado["determinante_ok"], True)

    def test_green_inversa_directa_grados_pequenos(self):
        for nombre in sorted(DIM):
            for grado in calor()[nombre]["grados"]:
                if 0 < grado["filas"] <= 4:
                    self.assertIsNotNone(grado["inversa_directa_ok"],
                                         "%s k=%d" % (nombre, grado["grado"]))
                    self.assertIs(grado["inversa_directa_ok"], True)

    def test_faddeev_leverrier_identidad(self):
        # Con M = I + L = [[3, 1], [1, 4]]: det M = 11 y
        # Tr(M^{-1}) = 7/11.
        L = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(3)]]
        traza, det = bc._traza_green(L)
        self.assertEqual(det, Fraction(11))
        self.assertEqual(traza, Fraction(7, 11))

    def test_ley_59(self):
        ley = bc.ley_calor_mckean_singer()
        self.assertEqual(ley["nombre"], "H_UNI_59")
        self.assertIs(ley["se_cumple"], True)
        self.assertEqual(set(ley["testigos"]), set(DIM))
        for nombre in sorted(DIM):
            self.assertIs(ley["testigos"][nombre]["green_ok"], True)

    def test_ley_59_bloque(self):
        ley = bloque()["calor"]
        self.assertEqual(ley, bloque()["leyes"]["H_UNI_59"])
        self.assertIs(ley["se_cumple"], True)


class PruebasOllivier(unittest.TestCase):
    def test_curvaturas_min_max(self):
        for nombre in sorted(DIM):
            datos = ollivier()[nombre]
            aristas, min0, max0, min12, max12 = OLLIVIER[nombre]
            with self.subTest(testigo=nombre):
                self.assertEqual(datos["aristas"], aristas)
                self.assertEqual(datos["diametro"], 1)
                self.assertEqual(fstr(datos["alfa_0"]["min"]), min0)
                self.assertEqual(fstr(datos["alfa_0"]["max"]), max0)
                self.assertEqual(fstr(datos["alfa_1_2"]["min"]), min12)
                self.assertEqual(fstr(datos["alfa_1_2"]["max"]), max12)
                self.assertIs(datos["se_cumple"], True)

    def test_dual_primal(self):
        for nombre in sorted(DIM):
            datos = ollivier()[nombre]
            with self.subTest(testigo=nombre):
                self.assertIs(datos["alfa_0"]["dualidad_ok"], True)
                self.assertIs(datos["alfa_0"]["transbordo_ok"], True)
                self.assertIs(datos["alfa_1_2"]["dualidad_ok"], True)
                self.assertIs(datos["alfa_1_2"]["transbordo_ok"], True)
                testigo = datos["testigo_primal_dual"]
                self.assertEqual(testigo["dual"], testigo["coste"])
                self.assertEqual(testigo["caudal"], testigo["masa"])
                self.assertGreaterEqual(len(testigo["plan"]), 1)

    def test_plan_tenso(self):
        # Cada arista usada por el plan primal es tensa.
        nombre = "ciclo_3_frustrado"
        n, caras, _ = bc.testigos_hodge()[nombre]
        aristas = bc.aristas_de_caras(n, caras)
        adyacencia = bc._adyacencia(n, aristas)
        distancias = bc._distancias(n, adyacencia)
        u, v = aristas[0]
        datos = bc._w1_primal_dual(
            n, aristas, distancias,
            bc._marginal(n, adyacencia, u, Fraction(0)),
            bc._marginal(n, adyacencia, v, Fraction(0)))
        potencial = datos["potencial"]
        for i, j, _flujo in datos["plan"]:
            self.assertEqual(distancias[i][j], potencial[i] - potencial[j])

    def test_lichnerowicz(self):
        for nombre in sorted(DIM):
            datos = ollivier()[nombre]
            with self.subTest(testigo=nombre):
                self.assertIs(datos["alfa_0"]["lichnerowicz_ok"], True)
                self.assertIs(datos["alfa_1_2"]["lichnerowicz_ok"], True)

    def test_curvatura_ciclo3(self):
        # C_3 = K_3: kappa = 1/2 para alfa = 0 y 3/4 para alfa = 1/2.
        datos = ollivier()["ciclo_3_frustrado"]
        self.assertEqual(fstr(datos["alfa_0"]["min"]), "1/2")
        self.assertEqual(fstr(datos["alfa_1_2"]["min"]), "3/4")

    def test_curvatura_toro(self):
        datos = ollivier()["toro_7"]
        self.assertEqual(fstr(datos["alfa_0"]["min"]), "5/6")
        self.assertEqual(fstr(datos["alfa_1_2"]["min"]), "7/12")

    def test_familias(self):
        familias = bc.ley_ollivier_ricci()["familias"]
        self.assertEqual(set(familias), {"ciclos", "simplices"})
        for n in range(3, 9):
            esperado_c = "1/2" if n == 3 else "0/1"
            self.assertEqual(
                familias["ciclos"][str(n)]["kappa_min"], esperado_c)
            self.assertEqual(
                familias["ciclos"][str(n)]["kappa_min"],
                familias["ciclos"][str(n)]["kappa_max"])
            self.assertEqual(
                familias["simplices"][str(n)]["kappa_min"],
                fstr(Fraction(n - 2, n - 1)))

    def test_ley_60(self):
        ley = bc.ley_ollivier_ricci()
        self.assertEqual(ley["nombre"], "H_UNI_60")
        self.assertIs(ley["se_cumple"], True)
        self.assertIs(ley["familias_ok"], True)
        self.assertIs(ley["ciclos_ok"], True)
        self.assertIs(ley["simplices_ok"], True)

    def test_ley_60_bloque(self):
        ley = bloque()["ollivier"]
        self.assertEqual(ley, bloque()["leyes"]["H_UNI_60"])
        self.assertIs(ley["se_cumple"], True)


class PruebasRigidez(unittest.TestCase):
    def test_marcos(self):
        ley = bc.ley_rigidez()
        for nombre in sorted(RIGIDEZ):
            datos = ley["marcos"][nombre]
            esperado = RIGIDEZ[nombre]
            with self.subTest(marco=nombre):
                self.assertEqual(
                    (datos["vertices"], datos["aristas"], datos["rango"],
                     datos["dof_flex"], datos["autotension"]), esperado)
                self.assertIs(datos["esperado_ok"], True)
                self.assertIs(datos["se_cumple"], True)

    def test_esferas_isostaticas(self):
        ley = bc.ley_rigidez()
        for nombre in ("esfera_2", "octaedro", "icosaedro"):
            datos = ley["marcos"][nombre]
            self.assertIs(datos["isostatico"], True)
            self.assertEqual(datos["aristas"], 3 * datos["vertices"] - 6)
            self.assertEqual(datos["rango"], datos["cuerpo_libre"])
        self.assertIs(ley["esferas_isostaticas_ok"], True)

    def test_toro_autotension(self):
        ley = bc.ley_rigidez()
        datos = ley["marcos"]["toro_7"]
        self.assertEqual(datos["autotension"], 6)
        self.assertEqual(
            datos["autotension"], datos["aristas"] - datos["cuerpo_libre"])
        self.assertIs(datos["isostatico"], False)
        self.assertIs(ley["toro_autotension_ok"], True)

    def test_ciclos(self):
        ley = bc.ley_rigidez()
        for n in range(4, 9):
            datos = ley["ciclos"][str(n)]
            self.assertEqual(datos["rango"], n)
            self.assertEqual(datos["dof_flex"], 2 * n - 6)
            self.assertEqual(datos["autotension"], 0)
            self.assertIs(datos["esperado_ok"], True)
        self.assertIs(ley["ciclos_ok"], True)

    def test_matriz_rigidez_dimensiones(self):
        n, aristas = bc._vigas_de_testigo("esfera_2")
        R = bc.matriz_rigidez(n, aristas, bc.puntos_momento(n))
        self.assertEqual(len(R), len(aristas))
        self.assertEqual(len(R[0]), 3 * n)

    def test_octaedro_aristas(self):
        n, aristas = bc.octaedro()
        self.assertEqual(n, 6)
        self.assertEqual(len(aristas), 12)

    def test_icosaedro_aristas(self):
        n, aristas = bc.icosaedro()
        self.assertEqual(n, 12)
        self.assertEqual(len(aristas), 30)
        self.assertEqual(len(set(aristas)), 30)

    def test_base_autotension(self):
        for nombre in sorted(RIGIDEZ):
            n, aristas = bc._vigas_de_testigo(nombre)
            datos = bc.auditar_rigidez(
                n, aristas, bc.puntos_momento(n))
            self.assertEqual(
                len(bc._base_nucleo(bc._transpuesta(
                    bc.matriz_rigidez(
                        n, aristas, bc.puntos_momento(n))))),
                datos["autotension"], nombre)

    def test_ley_61(self):
        ley = bc.ley_rigidez()
        self.assertEqual(ley["nombre"], "H_UNI_61")
        self.assertIs(ley["se_cumple"], True)

    def test_ley_61_bloque(self):
        ley = bloque()["rigidez"]
        self.assertEqual(ley, bloque()["leyes"]["H_UNI_61"])
        self.assertIs(ley["se_cumple"], True)


class PruebasLeyes(unittest.TestCase):
    def test_etiquetas(self):
        leyes = bloque()["leyes"]
        for nombre in ("H_UNI_58", "H_UNI_59", "H_UNI_60", "H_UNI_61",
                       "H_UNI_62"):
            self.assertIn(nombre, leyes)
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertIs(leyes[nombre]["se_cumple"], True)
        self.assertIs(leyes["todas"], True)

    def test_ley_62(self):
        ley = bloque()["leyes"]["H_UNI_62"]
        self.assertIs(ley["conjuntos_ok"], True)
        self.assertIs(ley["sin_float"], True)
        self.assertIs(ley["sin_rutas_absolutas"], True)
        self.assertIs(ley["leyes_ok"], True)
        self.assertEqual(set(ley["testigos_rigidez"]), set(RIGIDEZ))
        self.assertEqual(ley["ciclos"],
                         [str(n) for n in range(4, 9)])

    def test_limites_cinco(self):
        limites = bloque()["limites"]
        self.assertEqual(len(limites), 5)
        self.assertEqual(
            set(limites),
            {"betti_cuerpos", "calor_momentos", "ollivier_esqueleto",
             "lichnerowicz_alcance", "rigidez_alcance"})

    def test_todas(self):
        self.assertIs(bloque()["todas"], True)

    def test_sin_float(self):
        self.assertFalse(contiene_float(bloque()))

    def test_sin_rutas_absolutas(self):
        self.assertFalse(contiene_ruta_absoluta(bloque()))

    def test_serializable(self):
        texto = json_canonico(bloque())
        self.assertEqual(json.loads(texto), bloque())

    def test_determinista(self):
        self.assertEqual(
            json_canonico(bc.construir_betti_calor_ollivier_rigidez()),
            json_canonico(bloque()))

    def test_claves_bloque(self):
        self.assertEqual(
            set(bloque()),
            {"betti", "calor", "ollivier", "rigidez", "leyes", "todas",
             "limites", "lectura"})


class PruebasRecibo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.recibo = rc.construir_recibo()

    def test_version(self):
        self.assertEqual(__version__, "0.27.0")
        self.assertEqual(self.recibo["version"], "0.27.0")

    def test_bloque_presente(self):
        self.assertIn("betti_graduados_calor_ollivier_y_rigidez",
                      self.recibo)

    def test_bloque_igual(self):
        self.assertEqual(
            json_canonico(
                self.recibo["betti_graduados_calor_ollivier_y_rigidez"]),
            json_canonico(bloque()))

    def test_verificacion_estructura(self):
        self.assertTrue(vf.verificar_estructura(self.recibo)["ok"])

    def test_verificacion_completa(self):
        self.assertTrue(vf.verificar(self.recibo, recalcular=True)["ok"])

    def test_estructura_nombres(self):
        resultado = vf.verificar_estructura(self.recibo)
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for nombre in (
                "betti_calor_presente", "betti_calor_claves",
                "betti_calor_testigos_betti",
                "betti_calor_testigos_calor",
                "betti_calor_testigos_ollivier",
                "ollivier_familias", "rigidez_marcos_claves",
                "rigidez_esferas_isostaticas", "rigidez_toro_autotension",
                "rigidez_ciclos", "betti_calor_limites",
                "betti_calor_todas"):
            self.assertIn(nombre, nombres)

    def test_mutacion_estructura_resellada(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["betti_graduados_calor_ollivier_y_rigidez"]["betti"][
            "rp2"]["profundidad"]["F_2"] = 3
        mutado = sellar(copia)
        self.assertNotEqual(mutado["sha256"], self.recibo["sha256"])
        self.assertTrue(vf.verificar_sello(mutado))
        self.assertFalse(vf.verificar_estructura(mutado)["ok"])

    def test_mutacion_recomputo_resellada(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["betti_graduados_calor_ollivier_y_rigidez"]["calor"][
            "testigos"]["toro_7"]["grados"][1]["traza_green"] = "1/1"
        mutado = sellar(copia)
        self.assertTrue(vf.verificar_sello(mutado))
        self.assertFalse(vf.verificar(mutado, recalcular=True)["ok"])

    def test_mutacion_ley_resellada(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["betti_graduados_calor_ollivier_y_rigidez"]["leyes"][
            "H_UNI_60"]["se_cumple"] = False
        self.assertFalse(
            vf.verificar_estructura(sellar(copia))["ok"])

    def test_mutacion_sin_resellar_rompe_sello(self):
        copia = json.loads(json_canonico(self.recibo))
        copia["betti_graduados_calor_ollivier_y_rigidez"]["rigidez"][
            "marcos"]["toro_7"]["autotension"] = 0
        self.assertFalse(vf.verificar_sello(copia))

    def test_recibo_sin_float(self):
        self.assertFalse(contiene_float(self.recibo))


def fstr(valor):
    valor = Fraction(valor)
    return "%d/%d" % (valor.numerator, valor.denominator)


if __name__ == "__main__":
    unittest.main()
