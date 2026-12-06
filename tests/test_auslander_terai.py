"""Pruebas de Auslander-Buchsbaum, Terai, colapso de Whitehead y UCT."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import auslander_terai as at  # noqa: E402
from puente_unificado import recibo as rc  # noqa: E402
from puente_unificado import verificador as vf  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
    sellar,
)


COMPLEJOS = at.testigos()
COLAPSOS = at.testigos_colapso()
ETIQUETAS = ("Q", "F_2", "F_3")

PDIM = {
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

DCM = {
    "ciclo_3_frustrado": {"Q": 0, "F_2": 0, "F_3": 0},
    "esfera_2": {"Q": 0, "F_2": 0, "F_3": 0},
    "c3_join_c3": {"Q": 0, "F_2": 0, "F_3": 0},
    "rp2": {"Q": 0, "F_2": 1, "F_3": 0},
    "toro_7": {"Q": 1, "F_2": 1, "F_3": 1},
}

REG_K = {
    "ciclo_3_frustrado": {"Q": 2, "F_2": 2, "F_3": 2},
    "esfera_2": {"Q": 3, "F_2": 3, "F_3": 3},
    "c3_join_c3": {"Q": 4, "F_2": 4, "F_3": 4},
    "rp2": {"Q": 2, "F_2": 3, "F_3": 2},
    "toro_7": {"Q": 3, "F_2": 3, "F_3": 3},
}

REG_DUAL = {
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

PDIM_DUAL = {
    "ciclo_3_frustrado": {"Q": 3, "F_2": 3, "F_3": 3},
    "esfera_2": {"Q": 4, "F_2": 4, "F_3": 4},
    "c3_join_c3": {"Q": 5, "F_2": 5, "F_3": 5},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 4, "F_2": 4, "F_3": 4},
}

OBJETIVO = {
    "ciclo_3_frustrado": 1,
    "esfera_2": 1,
    "c3_join_c3": 2,
    "rp2": 3,
    "toro_7": 4,
}

DIMENSION_DUAL = {
    "ciclo_3_frustrado": -1,
    "esfera_2": -1,
    "c3_join_c3": 2,
    "rp2": 2,
    "toro_7": 3,
}

COLAPSO = {
    "ciclo_3_frustrado": (6, 6, 0, 2, 2),
    "esfera_2": (14, 14, 0, 2, 2),
    "c3_join_c3": (48, 48, 0, 2, 2),
    "rp2": (31, 31, 0, 3, 1),
    "toro_7": (42, 42, 0, 4, 4),
    "disco_3": (15, 1, 7, 1, 1),
}

BETTI_Q = {
    "ciclo_3_frustrado": [1, 1, 0],
    "esfera_2": [1, 0, 1, 0],
    "c3_join_c3": [1, 0, 0, 1, 0, 0],
    "rp2": [1, 0, 0, 0, 0, 0],
    "toro_7": [1, 2, 1, 0, 0, 0, 0],
}

BETTI_F2 = {
    "ciclo_3_frustrado": [1, 1, 0],
    "esfera_2": [1, 0, 1, 0],
    "c3_join_c3": [1, 0, 0, 1, 0, 0],
    "rp2": [1, 1, 1, 0, 0, 0],
    "toro_7": [1, 2, 1, 0, 0, 0, 0],
}

BETTI_F3 = {
    "ciclo_3_frustrado": [1, 1, 0],
    "esfera_2": [1, 0, 1, 0],
    "c3_join_c3": [1, 0, 0, 1, 0, 0],
    "rp2": [1, 0, 0, 0, 0, 0],
    "toro_7": [1, 2, 1, 0, 0, 0, 0],
}

SALTO = {
    "ciclo_3_frustrado": (0, 0),
    "esfera_2": (0, 0),
    "c3_join_c3": (0, 0),
    "rp2": (1, 0),
    "toro_7": (0, 0),
}


class PruebasEstructura(unittest.TestCase):
    def test_testigos_cinco(self):
        self.assertEqual(len(COMPLEJOS), 5)

    def test_testigos_nombres(self):
        self.assertEqual(
            set(COMPLEJOS),
            {"ciclo_3_frustrado", "esfera_2", "c3_join_c3", "rp2",
             "toro_7"})

    def test_testigos_vertices(self):
        for nombre, (n, _, _) in COMPLEJOS.items():
            self.assertEqual(n, vf._AT_TESTIGOS[nombre], nombre)

    def test_disco_3_vertices(self):
        self.assertEqual(at._disco_3()[0], 4)

    def test_disco_3_caras(self):
        _, caras, _ = at._disco_3()
        self.assertEqual(len(caras), 16)
        self.assertEqual(len([S for S in caras if S]), 15)

    def test_disco_3_facetas(self):
        _, _, facetas = at._disco_3()
        self.assertEqual(facetas, frozenset([0b1111]))

    def test_testigos_colapso_seis(self):
        self.assertEqual(len(COLAPSOS), 6)
        self.assertIn("disco_3", COLAPSOS)
        self.assertTrue(set(COMPLEJOS) <= set(COLAPSOS))

    def test_bits(self):
        self.assertEqual([at._bits(0), at._bits(1), at._bits(0b1011)],
                         [0, 1, 3])

    def test_regularidad_vacia(self):
        self.assertIsNone(at._regularidad([]))

    def test_regularidad_simple(self):
        self.assertEqual(
            at._regularidad([{"i": 0, "j": 1}, {"i": 2, "j": 4}]), 2)

    def test_torsion_por_grado_fuera(self):
        hom = {"torsion": [[9], [2], [], [7]]}
        self.assertEqual(at._torsion_por_grado(hom, 0), [2])
        self.assertEqual(at._torsion_por_grado(hom, 1), [])
        self.assertEqual(at._torsion_por_grado(hom, 7), [])

    def test_torsion_por_grado_rp2(self):
        _, caras, _ = COMPLEJOS["rp2"]
        hom = at.ts.homologia_entera_smith(6, caras)
        self.assertEqual(at._torsion_por_grado(hom, 0), [])
        self.assertEqual(at._torsion_por_grado(hom, 1), [2])


class PruebasAuslander(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.propios = {
            nombre: at.auditar_auslander_terai_duality(facetas, n)
            for nombre, (n, _, facetas) in COMPLEJOS.items()
        }
        n, _, facetas = at._disco_3()
        cls.disco = at.auditar_auslander_terai_duality(facetas, n)

    def test_campos_tres(self):
        for nombre, datos in self.propios.items():
            self.assertEqual(set(datos["campos"]), set(ETIQUETAS), nombre)

    def test_vertices(self):
        for nombre, (n, _, _) in COMPLEJOS.items():
            self.assertEqual(self.propios[nombre]["vertices"], n, nombre)

    def test_aplica_dual_propios(self):
        for nombre, datos in self.propios.items():
            self.assertTrue(datos["aplica_dual"], nombre)

    def test_disco_sin_dual(self):
        self.assertFalse(self.disco["aplica_dual"])
        self.assertIsNone(self.disco["dimension_dual"])

    def test_auslander_buchsbaum(self):
        for nombre, datos in self.propios.items():
            for etiqueta, campo in datos["campos"].items():
                self.assertTrue(campo["auslander_buchsbaum"],
                                (nombre, etiqueta))

    def test_pdim_tabla(self):
        for nombre, datos in self.propios.items():
            for etiqueta, esperado in PDIM[nombre].items():
                self.assertEqual(
                    datos["campos"][etiqueta]["pdim"], esperado,
                    (nombre, etiqueta))

    def test_depth_tabla(self):
        for nombre, (n, _, _) in COMPLEJOS.items():
            for etiqueta, campo in self.propios[nombre]["campos"].items():
                self.assertEqual(campo["depth"], n - PDIM[nombre][etiqueta],
                                 (nombre, etiqueta))

    def test_delta_cm_tabla(self):
        for nombre, datos in self.propios.items():
            for etiqueta, esperado in DCM[nombre].items():
                self.assertEqual(
                    datos["campos"][etiqueta]["delta_cm"], esperado,
                    (nombre, etiqueta))

    def test_delta_cm_no_negativo(self):
        for nombre, datos in self.propios.items():
            for campo in datos["campos"].values():
                self.assertGreaterEqual(campo["delta_cm"], 0, nombre)

    def test_cohen_macaulay_flag(self):
        for nombre, datos in self.propios.items():
            for etiqueta, campo in datos["campos"].items():
                self.assertEqual(campo["cohen_macaulay"],
                                 campo["delta_cm"] == 0, (nombre, etiqueta))

    def test_reg_k(self):
        for nombre, datos in self.propios.items():
            for etiqueta, esperado in REG_K[nombre].items():
                self.assertEqual(
                    datos["campos"][etiqueta]["reg_k"], esperado,
                    (nombre, etiqueta))

    def test_reg_ideal(self):
        for nombre, datos in self.propios.items():
            for etiqueta, campo in datos["campos"].items():
                self.assertEqual(campo["reg_ideal"],
                                 REG_K[nombre][etiqueta] + 1,
                                 (nombre, etiqueta))

    def test_pdim_dual(self):
        for nombre, datos in self.propios.items():
            for etiqueta, esperado in PDIM_DUAL[nombre].items():
                self.assertEqual(
                    datos["campos"][etiqueta]["pdim_dual"], esperado,
                    (nombre, etiqueta))

    def test_reg_ideal_dual(self):
        for nombre, datos in self.propios.items():
            for etiqueta, esperado in REG_DUAL[nombre].items():
                self.assertEqual(
                    datos["campos"][etiqueta]["reg_ideal_dual"], esperado,
                    (nombre, etiqueta))

    def test_terai(self):
        for nombre, datos in self.propios.items():
            for etiqueta, campo in datos["campos"].items():
                self.assertTrue(campo["terai"], (nombre, etiqueta))
                self.assertEqual(
                    campo["pdim"], REG_DUAL[nombre][etiqueta],
                    (nombre, etiqueta))

    def test_terai_simetrica(self):
        for nombre, datos in self.propios.items():
            for etiqueta, campo in datos["campos"].items():
                self.assertTrue(campo["terai_simetrica"],
                                (nombre, etiqueta))
                self.assertEqual(
                    campo["pdim_dual"], REG_K[nombre][etiqueta] + 1,
                    (nombre, etiqueta))

    def test_eagon_reiner(self):
        for nombre, datos in self.propios.items():
            for etiqueta, campo in datos["campos"].items():
                self.assertTrue(campo["eagon_reiner"],
                                (nombre, etiqueta))
                self.assertEqual(
                    campo["delta_cm"] == 0,
                    campo["reg_ideal_dual"] == OBJETIVO[nombre],
                    (nombre, etiqueta))

    def test_objetivo_regularidad(self):
        for nombre, datos in self.propios.items():
            for campo in datos["campos"].values():
                self.assertEqual(campo["objetivo_regularidad"],
                                 OBJETIVO[nombre], nombre)

    def test_dimension_dual(self):
        for nombre, datos in self.propios.items():
            self.assertEqual(datos["dimension_dual"], DIMENSION_DUAL[nombre],
                             nombre)

    def test_rp2_f2_no_cm(self):
        campo = self.propios["rp2"]["campos"]["F_2"]
        self.assertEqual(campo["delta_cm"], 1)
        self.assertFalse(campo["cohen_macaulay"])

    def test_rp2_q_cm(self):
        for etiqueta in ("Q", "F_3"):
            campo = self.propios["rp2"]["campos"][etiqueta]
            self.assertEqual(campo["delta_cm"], 0, etiqueta)

    def test_toro_no_cm_todos(self):
        for etiqueta, campo in self.propios["toro_7"]["campos"].items():
            self.assertEqual(campo["delta_cm"], 1, etiqueta)

    def test_disco_pdim_y_dcm(self):
        for etiqueta, campo in self.disco["campos"].items():
            self.assertEqual(campo["pdim"], 0, etiqueta)
            self.assertEqual(campo["delta_cm"], 0, etiqueta)

    def test_se_cumple(self):
        for nombre, datos in self.propios.items():
            self.assertTrue(datos["se_cumple"], nombre)
        self.assertTrue(self.disco["se_cumple"])


class PruebasColapso(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = {
            nombre: at.jerarquia_colapso_whitehead_morse(facetas, n)
            for nombre, (n, _, facetas) in COLAPSOS.items()
        }

    def test_caras_tabla(self):
        for nombre, (caras, _, _, _, _) in COLAPSO.items():
            self.assertEqual(self.datos[nombre]["caras"], caras, nombre)

    def test_nucleo_tabla(self):
        for nombre, (_, nucleo, _, _, _) in COLAPSO.items():
            self.assertEqual(self.datos[nombre]["nucleo"], nucleo, nombre)

    def test_colapsos_tabla(self):
        for nombre, (_, _, pasos, _, _) in COLAPSO.items():
            self.assertEqual(self.datos[nombre]["colapsos"], pasos, nombre)
            self.assertEqual(len(self.datos[nombre]["pasos"]), pasos, nombre)

    def test_morse_suma(self):
        for nombre, (_, _, _, morse, _) in COLAPSO.items():
            self.assertEqual(self.datos[nombre]["morse_suma"], morse, nombre)

    def test_betti_suma(self):
        for nombre, (_, _, _, _, betti) in COLAPSO.items():
            self.assertEqual(self.datos[nombre]["betti_suma"], betti, nombre)

    def test_cadena(self):
        for nombre, (caras, nucleo, _, morse, betti) in COLAPSO.items():
            self.assertEqual(self.datos[nombre]["cadena"],
                             [caras, nucleo, morse, betti], nombre)

    def test_cadena_ok(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["cadena_ok"], nombre)
            a, b, c, d = datos["cadena"]
            self.assertGreaterEqual(a, b, nombre)
            self.assertGreaterEqual(b, c, nombre)
            self.assertGreaterEqual(c, d, nombre)

    def test_euler_conserva(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["conservacion_euler"], nombre)
            self.assertEqual(datos["euler_inicial"], datos["euler_nucleo"],
                             nombre)

    def test_homologia_preservada(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["homologia_preservada"], nombre)
            self.assertEqual(datos["betti_inicial"], datos["betti_nucleo"],
                             nombre)

    def test_nucleo_irreducible(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["nucleo_irreducible"], nombre)

    def test_se_cumple(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["se_cumple"], nombre)

    def test_disco_pasos_siete(self):
        self.assertEqual(self.datos["disco_3"]["colapsos"], 7)

    def test_disco_nucleo_vertice(self):
        self.assertEqual(self.datos["disco_3"]["nucleo"], 1)

    def test_disco_caras_quince(self):
        self.assertEqual(self.datos["disco_3"]["caras"], 15)

    def test_disco_euler(self):
        disco = self.datos["disco_3"]
        self.assertEqual(disco["euler_inicial"], 1)
        self.assertEqual(disco["euler_nucleo"], 1)

    def test_disco_cadena(self):
        self.assertEqual(self.datos["disco_3"]["cadena"], [15, 1, 1, 1])

    def test_sin_colapso_esferas(self):
        for nombre in ("esfera_2", "rp2", "toro_7"):
            self.assertEqual(self.datos[nombre]["colapsos"], 0, nombre)

    def test_pasos_forma(self):
        for nombre, datos in self.datos.items():
            for paso in datos["pasos"]:
                self.assertEqual(set(paso), {"sigma", "tau"}, nombre)
                self.assertNotEqual(paso["sigma"], paso["tau"], nombre)

    def test_pasos_tau_no_vacio(self):
        for nombre, datos in self.datos.items():
            for paso in datos["pasos"]:
                self.assertNotEqual(paso["tau"], 0, nombre)

    def test_pasos_sigma_contiene_tau(self):
        for nombre, datos in self.datos.items():
            for paso in datos["pasos"]:
                self.assertEqual(paso["sigma"] & ~paso["tau"],
                                 paso["sigma"] ^ paso["tau"], nombre)
                self.assertEqual(paso["sigma"] & paso["tau"], paso["tau"],
                                 nombre)

    def test_morse_criticos(self):
        for nombre, (_, _, _, morse, _) in COLAPSO.items():
            self.assertEqual(
                sum(self.datos[nombre]["morse_criticos"]), morse, nombre)


class PruebasUCT(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = {
            nombre: at.auditar_coeficientes_universales(facetas, n)
            for nombre, (n, _, facetas) in COMPLEJOS.items()
        }

    def test_betti_Q(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["betti_Q"], BETTI_Q[nombre], nombre)

    def test_betti_F2(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(
                datos["campos"]["F_2"]["betti_F_p"], BETTI_F2[nombre], nombre)

    def test_betti_F3(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(
                datos["campos"]["F_3"]["betti_F_p"], BETTI_F3[nombre], nombre)

    def test_por_grado_ok(self):
        for nombre, datos in self.datos.items():
            for etiqueta, campo in datos["campos"].items():
                self.assertTrue(campo["uct_ok"], (nombre, etiqueta))
                for fila in campo["por_grado"]:
                    self.assertTrue(fila["ok"], (nombre, etiqueta, fila))
                    self.assertEqual(
                        fila["prediccion"], fila["betti_F_p"],
                        (nombre, etiqueta, fila))

    def test_formula_uct(self):
        for datos in self.datos.values():
            for campo in datos["campos"].items():
                for fila in campo[1]["por_grado"]:
                    self.assertEqual(
                        fila["prediccion"],
                        fila["betti_Q"] + fila["divisibles_k"]
                        + fila["divisibles_anterior"], fila)

    def test_torsion_rp2(self):
        self.assertEqual(self.datos["rp2"]["torsion"][2], [2])

    def test_sin_torsion_otros(self):
        for nombre in ("ciclo_3_frustrado", "esfera_2", "c3_join_c3",
                       "toro_7"):
            self.assertTrue(
                all(not grado for grado in self.datos[nombre]["torsion"]),
                nombre)

    def test_salto_pdim(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(
                datos["campos"]["F_2"]["salto_pdim"], SALTO[nombre][0], nombre)
            self.assertEqual(
                datos["campos"]["F_3"]["salto_pdim"], SALTO[nombre][1], nombre)

    def test_salto_no_negativo(self):
        for nombre, datos in self.datos.items():
            for campo in datos["campos"].values():
                self.assertTrue(campo["salto_no_negativo"], nombre)

    def test_salto_maximo(self):
        for nombre, datos in self.datos.items():
            esperado = max(SALTO[nombre])
            self.assertEqual(datos["salto_pdim_max"], esperado, nombre)

    def test_salto_solo_rp2(self):
        positivos = {
            nombre for nombre, datos in self.datos.items()
            if datos["salto_pdim_max"] > 0
        }
        self.assertEqual(positivos, {"rp2"})

    def test_se_cumple(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["se_cumple"], nombre)


class PruebasLeyes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bloque = at.construir_auslander_terai()

    def test_bloque_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"auslander_terai", "colapso", "uct", "leyes", "todas",
             "limites", "lectura"})

    def test_bloque_todas(self):
        self.assertTrue(self.bloque["todas"])

    def test_leyes_cuatro(self):
        self.assertEqual(
            set(self.bloque["leyes"]),
            {"H_UNI_41", "H_UNI_42", "H_UNI_43", "H_UNI_44", "todas"})

    def test_leyes_nombres(self):
        for nombre in ("H_UNI_41", "H_UNI_42", "H_UNI_43", "H_UNI_44"):
            self.assertEqual(self.bloque["leyes"][nombre]["nombre"], nombre)

    def test_leyes_todas(self):
        self.assertTrue(self.bloque["leyes"]["todas"])
        for nombre in ("H_UNI_41", "H_UNI_42", "H_UNI_43", "H_UNI_44"):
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
        self.assertEqual(json_canonico(at.construir_auslander_terai()),
                         json_canonico(self.bloque))

    def test_ley41_patron(self):
        ley = self.bloque["leyes"]["H_UNI_41"]
        self.assertTrue(ley["patron_global_ok"])
        self.assertEqual(set(ley["testigos"]), set(COMPLEJOS))

    def test_ley41_campos_resumen(self):
        for nombre, datos in self.bloque["leyes"]["H_UNI_41"][
                "testigos"].items():
            for etiqueta, campo in datos["campos"].items():
                self.assertTrue(campo["auslander_buchsbaum"],
                                (nombre, etiqueta))
                self.assertTrue(campo["terai"], (nombre, etiqueta))
                self.assertTrue(campo["eagon_reiner"], (nombre, etiqueta))

    def test_ley42_patron(self):
        ley = self.bloque["leyes"]["H_UNI_42"]
        self.assertTrue(ley["patron_global_ok"])
        self.assertEqual(set(ley["testigos"]), set(COLAPSOS))

    def test_ley43_patron(self):
        ley = self.bloque["leyes"]["H_UNI_43"]
        self.assertTrue(ley["patron_global_ok"])
        self.assertEqual(ley["salto_positivo"], ["rp2:F_2"])

    def test_ley44_cierre(self):
        ley = self.bloque["leyes"]["H_UNI_44"]
        self.assertTrue(ley["conjuntos_ok"])
        self.assertTrue(ley["sin_float"])
        self.assertTrue(ley["sin_rutas_absolutas"])
        self.assertTrue(ley["leyes_ok"])
        self.assertEqual(set(ley["testigos_propios"]), set(COMPLEJOS))
        self.assertEqual(set(ley["testigos_colapso"]), set(COLAPSOS))

    def test_lectura(self):
        self.assertIsInstance(self.bloque["lectura"], str)
        self.assertIn("Terai", self.bloque["lectura"])


class PruebasRecibo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.recibo = rc.construir_recibo()

    def test_version(self):
        self.assertEqual(__version__, "0.13.0")
        self.assertEqual(self.recibo["version"], "0.13.0")

    def test_bloque_presente(self):
        self.assertIn("auslander_terai_uct_y_colapso", self.recibo)
        self.assertTrue(
            self.recibo["auslander_terai_uct_y_colapso"]["todas"])

    def test_estructura(self):
        resultado = vf.verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        self.assertIn("auslander_presente", nombres)
        self.assertIn("H_UNI_44_se_cumple", nombres)

    def test_recomputo(self):
        resultado = vf.verificar_por_recomputo(self.recibo)
        self.assertTrue(resultado["ok"])

    def test_mutacion_resellada(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["auslander_terai_uct_y_colapso"]["auslander_terai"]["rp2"][
            "campos"]["F_2"]["delta_cm"] = 0
        mutado = sellar(mutado)
        resultado = vf.verificar(mutado)
        self.assertFalse(resultado["ok"])
        self.assertFalse(resultado["estructura"]["ok"])

    def test_mutacion_uct_resellada(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["auslander_terai_uct_y_colapso"]["uct"]["rp2"]["campos"][
            "F_2"]["salto_pdim"] = 0
        mutado = sellar(mutado)
        resultado = vf.verificar(mutado)
        self.assertFalse(resultado["ok"])

    def test_autonomo_local(self):
        # El bloque nuevo debe ser aceptado por el verificador autonomo.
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
