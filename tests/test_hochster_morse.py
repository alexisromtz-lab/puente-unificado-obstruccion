"""Pruebas de la formula de Hochster, el diferencial de Morse y la copa."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import hochster_morse as hm  # noqa: E402
from puente_unificado import morse_reisner as mr  # noqa: E402
from puente_unificado import recibo as rc  # noqa: E402
from puente_unificado import verificador as vf  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
    sellar,
)


COMPLEJOS = hm.testigos()

HOCHSTER = {
    "ciclo_3_frustrado": {
        "Q": [(0, 0, 1), (1, 3, 1)],
        "F_2": [(0, 0, 1), (1, 3, 1)],
        "F_3": [(0, 0, 1), (1, 3, 1)],
    },
    "esfera_2": {
        "Q": [(0, 0, 1), (1, 4, 1)],
        "F_2": [(0, 0, 1), (1, 4, 1)],
        "F_3": [(0, 0, 1), (1, 4, 1)],
    },
    "c3_join_c3": {
        "Q": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
        "F_2": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
        "F_3": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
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
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

VECTOR = {
    "ciclo_3_frustrado": [1, 1, 0],
    "esfera_2": [1, 0, 1, 0],
    "c3_join_c3": [1, 0, 0, 1, 0, 0],
    "rp2": [1, 1, 1, 0, 0, 0],
    "toro_7": [1, 2, 1, 0, 0, 0, 0],
}

BETTI = {
    "ciclo_3_frustrado": [0, 0, 1, 0],
    "esfera_2": [0, 0, 0, 1, 0],
    "c3_join_c3": [0, 0, 0, 0, 1, 0, 0],
    "rp2": [0, 0, 0, 0, 0, 0, 0],
    "toro_7": [0, 0, 2, 1, 0, 0, 0, 0],
}

COPA = {
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 1, "F_2": 1, "F_3": 1},
    "rp2": {"Q": 0, "F_2": 2, "F_3": 0},
    "toro_7": {"Q": 2, "F_2": 2, "F_3": 2},
}

MATRICES = {
    "ciclo_3_frustrado": {1: [[0]]},
    "esfera_2": {1: [[]], 2: []},
    "c3_join_c3": {1: [[]], 2: [], 3: []},
    "rp2": {1: [[0]], 2: [[2]]},
    "toro_7": {1: [[0, 0]], 2: [[0], [0]]},
}

BLOQUE = hm.construir_hochster_morse()


def _tabla(campo):
    return [(fila["i"], fila["j"], fila["betti"])
            for fila in campo["tabla"]]


class PruebasTestigos(unittest.TestCase):
    def test_cinco_testigos(self):
        self.assertEqual(
            set(COMPLEJOS),
            {"ciclo_3_frustrado", "esfera_2", "c3_join_c3",
             "rp2", "toro_7"})

    def test_vertices(self):
        for nombre, n in (("ciclo_3_frustrado", 3), ("esfera_2", 4),
                          ("c3_join_c3", 6), ("rp2", 6), ("toro_7", 7)):
            self.assertEqual(COMPLEJOS[nombre][0], n, nombre)

    def test_esfera_facetas(self):
        n, caras, facetas = COMPLEJOS["esfera_2"]
        self.assertEqual(n, 4)
        self.assertEqual(len(facetas), 4)
        self.assertEqual(len(caras), 15)
        self.assertEqual(
            sorted(bin(F).count("1") for F in facetas), [3, 3, 3, 3])

    def test_toro_facetas(self):
        n, caras, facetas = COMPLEJOS["toro_7"]
        self.assertEqual(n, 7)
        self.assertEqual(len(facetas), 14)
        self.assertEqual(len(caras), 43)
        self.assertEqual(
            sorted(bin(F).count("1") for F in facetas), [3] * 14)

    def test_toro_f_vector(self):
        n, caras, _ = COMPLEJOS["toro_7"]
        f = [sum(1 for S in caras if bin(S).count("1") == k)
             for k in range(1, 4)]
        self.assertEqual(f, [7, 21, 14])

    def test_toro_dimension_y_betti(self):
        n, caras, _ = COMPLEJOS["toro_7"]
        self.assertEqual(hm.ts._dimension(n, caras), 2)
        f = [sum(1 for S in caras if bin(S).count("1") == k)
             for k in range(1, 4)]
        self.assertEqual(f[0] - f[1] + f[2], 0)
        self.assertEqual(hm.ts.homologia_entera_smith(n, caras)[
            "betti_reducida"][1:4], [0, 2, 1])

    def test_cierre_idempotente(self):
        for nombre, (_, caras, facetas) in COMPLEJOS.items():
            self.assertEqual(hm._cerrar(facetas), caras, nombre)
            self.assertEqual(hm._cerrar(caras), caras, nombre)

    def test_cache_identidad(self):
        n, _, facetas = COMPLEJOS["rp2"]
        self.assertIs(
            hm.betti_hochster_stanley_reisner(facetas, n),
            hm.betti_hochster_stanley_reisner(facetas, n))
        self.assertIs(
            hm.complejo_diferencial_morse(facetas, n),
            hm.complejo_diferencial_morse(facetas, n))
        self.assertIs(
            hm.longitud_copa_y_ls(facetas, n),
            hm.longitud_copa_y_ls(facetas, n))


class PruebasHochster(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = {
            nombre: hm.betti_hochster_stanley_reisner(facetas, n)
            for nombre, (n, _, facetas) in COMPLEJOS.items()
        }

    def test_campos_presentes(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(set(datos["campos"]),
                             {"Q", "F_2", "F_3"}, nombre)

    def test_beta_cero_cero_uno(self):
        for nombre, datos in self.datos.items():
            for etiqueta, campo in datos["campos"].items():
                self.assertEqual(
                    _tabla(campo)[0], (0, 0, 1), (nombre, etiqueta))

    def test_tabla_ciclo(self):
        self.assertEqual(
            _tabla(self.datos["ciclo_3_frustrado"]["campos"]["Q"]),
            HOCHSTER["ciclo_3_frustrado"]["Q"])

    def test_tabla_esfera(self):
        self.assertEqual(
            _tabla(self.datos["esfera_2"]["campos"]["Q"]),
            HOCHSTER["esfera_2"]["Q"])

    def test_tabla_join(self):
        self.assertEqual(
            _tabla(self.datos["c3_join_c3"]["campos"]["Q"]),
            HOCHSTER["c3_join_c3"]["Q"])

    def test_tabla_rp2_Q(self):
        self.assertEqual(
            _tabla(self.datos["rp2"]["campos"]["Q"]), HOCHSTER["rp2"]["Q"])

    def test_tabla_rp2_F2(self):
        self.assertEqual(
            _tabla(self.datos["rp2"]["campos"]["F_2"]),
            HOCHSTER["rp2"]["F_2"])

    def test_tabla_rp2_F3(self):
        self.assertEqual(
            _tabla(self.datos["rp2"]["campos"]["F_3"]),
            HOCHSTER["rp2"]["F_3"])

    def test_tabla_toro(self):
        for etiqueta in ("Q", "F_2", "F_3"):
            self.assertEqual(
                _tabla(self.datos["toro_7"]["campos"][etiqueta]),
                HOCHSTER["toro_7"][etiqueta], etiqueta)

    def test_pdim(self):
        for nombre, datos in self.datos.items():
            for etiqueta, esperado in PDIM[nombre].items():
                self.assertEqual(
                    datos["campos"][etiqueta]["pdim"], esperado,
                    (nombre, etiqueta))

    def test_pdim_max(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["pdim_max"], max(PDIM[nombre].values()))

    def test_rp2_dependiente_del_cuerpo(self):
        self.assertTrue(self.datos["rp2"]["dependiente_del_cuerpo"])

    def test_otros_independientes_del_cuerpo(self):
        for nombre in ("ciclo_3_frustrado", "esfera_2", "c3_join_c3",
                       "toro_7"):
            self.assertFalse(
                self.datos[nombre]["dependiente_del_cuerpo"], nombre)

    def test_identidad_hilbert(self):
        for nombre, datos in self.datos.items():
            for etiqueta, campo in datos["campos"].items():
                self.assertTrue(
                    campo["identidad_ok"], (nombre, etiqueta))
                self.assertEqual(
                    campo["identidad"]["betti"],
                    campo["identidad"]["hilbert"],
                    (nombre, etiqueta))

    def test_identidad_toro(self):
        identidad = self.datos["toro_7"]["campos"]["Q"]["identidad"]
        self.assertEqual(
            identidad["betti"], [1, 0, 0, -21, 49, -42, 14, -1])

    def test_se_cumple(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["se_cumple"], nombre)

    def test_tabla_ordenada(self):
        for datos in self.datos.values():
            for campo in datos["campos"].values():
                claves = [(fila["i"], fila["j"]) for fila in campo["tabla"]]
                self.assertEqual(claves, sorted(claves))

    def test_filas_coinciden(self):
        for datos in self.datos.values():
            for campo in datos["campos"].values():
                self.assertEqual(campo["filas"], len(campo["tabla"]))


class PruebasMorse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = {
            nombre: hm.complejo_diferencial_morse(facetas, n)
            for nombre, (n, _, facetas) in COMPLEJOS.items()
        }

    def test_d_cuadrado(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["d_cuadrado"], nombre)

    def test_homologia_coincide(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["homologia_ok"], nombre)

    def test_euler(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["euler_ok"], nombre)
            self.assertEqual(datos["euler"], datos["euler_betti"], nombre)

    def test_vector_critico(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["vector_critico"], VECTOR[nombre], nombre)

    def test_betti(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(datos["betti_Morse"], BETTI[nombre], nombre)

    def test_torsion_rp2(self):
        self.assertEqual(
            self.datos["rp2"]["torsion_Morse"],
            [[], [], [2], [], [], [], []])

    def test_sin_torsion_resto(self):
        for nombre in ("ciclo_3_frustrado", "esfera_2", "c3_join_c3",
                       "toro_7"):
            self.assertEqual(
                self.datos[nombre]["torsion_Morse"],
                [[] for _ in range(len(VECTOR[nombre]) + 1)], nombre)

    def test_matriz_rp2_d1(self):
        matrices = {m["grado"]: m["matriz"]
                    for m in self.datos["rp2"]["matrices"]}
        self.assertEqual(matrices[1], [[0]])

    def test_matriz_rp2_d2(self):
        matrices = {m["grado"]: m["matriz"]
                    for m in self.datos["rp2"]["matrices"]}
        self.assertEqual(matrices[2], [[2]])

    def test_matrices_ciclo(self):
        matrices = {m["grado"]: m["matriz"]
                    for m in self.datos["ciclo_3_frustrado"]["matrices"]}
        self.assertEqual(matrices[1], MATRICES["ciclo_3_frustrado"][1])

    def test_matrices_esfera(self):
        matrices = {m["grado"]: m["matriz"]
                    for m in self.datos["esfera_2"]["matrices"]}
        self.assertEqual(matrices[1], MATRICES["esfera_2"][1])
        self.assertEqual(matrices[2], MATRICES["esfera_2"][2])

    def test_matrices_join(self):
        matrices = {m["grado"]: m["matriz"]
                    for m in self.datos["c3_join_c3"]["matrices"]}
        self.assertEqual(sorted(matrices), [1, 2, 3])
        for grado in (1, 2, 3):
            self.assertEqual(matrices[grado], MATRICES["c3_join_c3"][grado])

    def test_matrices_toro(self):
        matrices = {m["grado"]: m["matriz"]
                    for m in self.datos["toro_7"]["matrices"]}
        self.assertEqual(matrices[1], [[0, 0]])
        self.assertEqual(matrices[2], [[0], [0]])

    def test_formas(self):
        for nombre, datos in self.datos.items():
            for matriz in datos["matrices"]:
                self.assertEqual(
                    len(matriz["matriz"]), matriz["filas"], nombre)
                for fila in matriz["matriz"]:
                    self.assertEqual(
                        len(fila), matriz["columnas"], nombre)

    def test_se_cumple(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["se_cumple"], nombre)

    def test_pares_y_criticas(self):
        for nombre, datos in self.datos.items():
            self.assertEqual(
                sum(datos["vector_critico"]), len(datos["criticas"]), nombre)
            self.assertEqual(
                2 * datos["pares"] + len(datos["criticas"]),
                datos["caras"] - 1, nombre)


class PruebasCopa(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datos = {
            nombre: hm.longitud_copa_y_ls(facetas, n)
            for nombre, (n, _, facetas) in COMPLEJOS.items()
        }

    def test_longitudes_ciclo(self):
        self.assertEqual(
            {k: v["longitud"]
             for k, v in self.datos["ciclo_3_frustrado"]["campos"].items()},
            COPA["ciclo_3_frustrado"])

    def test_longitudes_esfera(self):
        self.assertEqual(
            {k: v["longitud"]
             for k, v in self.datos["esfera_2"]["campos"].items()},
            COPA["esfera_2"])

    def test_longitudes_join(self):
        self.assertEqual(
            {k: v["longitud"]
             for k, v in self.datos["c3_join_c3"]["campos"].items()},
            COPA["c3_join_c3"])

    def test_longitudes_rp2(self):
        self.assertEqual(
            {k: v["longitud"]
             for k, v in self.datos["rp2"]["campos"].items()},
            COPA["rp2"])

    def test_longitudes_toro(self):
        self.assertEqual(
            {k: v["longitud"]
             for k, v in self.datos["toro_7"]["campos"].items()},
            COPA["toro_7"])

    def test_rp2_dependiente_del_cuerpo(self):
        self.assertTrue(self.datos["rp2"]["dependiente_del_cuerpo"])

    def test_otros_independientes_del_cuerpo(self):
        for nombre in ("ciclo_3_frustrado", "esfera_2", "c3_join_c3",
                       "toro_7"):
            self.assertFalse(
                self.datos[nombre]["dependiente_del_cuerpo"], nombre)

    def test_cota_ok(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["cota_ok"], nombre)

    def test_cota_texto(self):
        for datos in self.datos.values():
            self.assertIn("cat(K)", datos["cota"])

    def test_clases_ciclo(self):
        self.assertEqual(
            self.datos["ciclo_3_frustrado"]["campos"]["Q"]["clases"],
            {"1": 1})

    def test_clases_toro(self):
        self.assertEqual(
            self.datos["toro_7"]["campos"]["Q"]["clases"],
            {"1": 2, "2": 1})

    def test_rp2_clases_por_cuerpo(self):
        campos = self.datos["rp2"]["campos"]
        self.assertEqual(campos["Q"]["clases"], {})
        self.assertEqual(campos["F_3"]["clases"], {})
        self.assertEqual(campos["F_2"]["clases"], {"1": 1, "2": 1})

    def test_copa_positiva(self):
        for nombre, datos in self.datos.items():
            for campo in datos["campos"].values():
                self.assertGreaterEqual(campo["longitud"], 0, nombre)
                self.assertLessEqual(
                    campo["longitud"], datos["dimension"], nombre)

    def test_se_cumple(self):
        for nombre, datos in self.datos.items():
            self.assertTrue(datos["se_cumple"], nombre)


class PruebasLeyes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.leyes = BLOQUE["leyes"]

    def test_ley_37(self):
        self.assertEqual(self.leyes["H_UNI_37"]["nombre"], "H_UNI_37")
        self.assertTrue(self.leyes["H_UNI_37"]["se_cumple"])
        self.assertTrue(self.leyes["H_UNI_37"]["patron_global_ok"])
        self.assertTrue(self.leyes["H_UNI_37"]["patron_rp2_ok"])

    def test_ley_38(self):
        self.assertEqual(self.leyes["H_UNI_38"]["nombre"], "H_UNI_38")
        self.assertTrue(self.leyes["H_UNI_38"]["se_cumple"])
        self.assertTrue(self.leyes["H_UNI_38"]["patron_global_ok"])
        self.assertTrue(self.leyes["H_UNI_38"]["patron_rp2_ok"])

    def test_ley_39(self):
        self.assertEqual(self.leyes["H_UNI_39"]["nombre"], "H_UNI_39")
        self.assertTrue(self.leyes["H_UNI_39"]["se_cumple"])
        self.assertTrue(self.leyes["H_UNI_39"]["patron_global_ok"])
        self.assertTrue(self.leyes["H_UNI_39"]["patron_rp2_ok"])
        self.assertTrue(self.leyes["H_UNI_39"]["patron_toro_ok"])

    def test_ley_40(self):
        self.assertEqual(self.leyes["H_UNI_40"]["nombre"], "H_UNI_40")
        self.assertTrue(self.leyes["H_UNI_40"]["se_cumple"])
        self.assertTrue(self.leyes["H_UNI_40"]["testigos_coherentes"])
        self.assertTrue(self.leyes["H_UNI_40"]["leyes_ok"])

    def test_todas(self):
        self.assertTrue(self.leyes["todas"])
        self.assertTrue(BLOQUE["todas"])

    def test_cierre_sin_float(self):
        self.assertTrue(self.leyes["H_UNI_40"]["sin_float"])
        self.assertTrue(self.leyes["H_UNI_40"]["sin_rutas_absolutas"])

    def test_cierre_testigos(self):
        self.assertEqual(
            self.leyes["H_UNI_40"]["testigos"],
            sorted(COMPLEJOS))

    def test_testigos_coherentes(self):
        self.assertEqual(
            set(BLOQUE["hochster"]), set(BLOQUE["morse"]))
        self.assertEqual(
            set(BLOQUE["morse"]), set(BLOQUE["copa"]))

    def test_etiquetas(self):
        for nombre in ("H_UNI_37", "H_UNI_38", "H_UNI_39", "H_UNI_40"):
            self.assertEqual(self.leyes[nombre]["nombre"], nombre)
            self.assertIsInstance(self.leyes[nombre]["ley"], str)

    def test_limites(self):
        self.assertEqual(len(BLOQUE["limites"]), 5)

    def test_limites_claves(self):
        self.assertEqual(
            set(BLOQUE["limites"]),
            {"hochster_campos", "resolucion_no_construida",
             "morse_v_caminos", "copa_sin_cat", "testigos_finitos"})


class PruebasBloque(unittest.TestCase):
    def test_claves(self):
        self.assertEqual(
            set(BLOQUE),
            {"hochster", "morse", "copa", "leyes", "todas",
             "limites", "lectura"})

    def test_todas(self):
        self.assertIs(BLOQUE["todas"], True)

    def test_sin_float(self):
        self.assertFalse(contiene_float(BLOQUE))

    def test_sin_rutas_absolutas(self):
        self.assertFalse(contiene_ruta_absoluta(BLOQUE))

    def test_json_canonico_estable(self):
        self.assertEqual(
            json_canonico(BLOQUE),
            json_canonico(hm.construir_hochster_morse()))

    def test_determinista(self):
        self.assertEqual(
            BLOQUE, hm.construir_hochster_morse())

    def test_lectura(self):
        self.assertIn("Hochster", BLOQUE["lectura"])
        self.assertIn("Lusternik", BLOQUE["lectura"])

    def test_solo_anade_claves(self):
        bloque = rc.construir_recibo()["hochster_morse_complejo_y_ls"]
        self.assertEqual(set(bloque), set(BLOQUE))


class PruebasIntegracion(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.recibo = rc.construir_recibo()

    def test_version(self):
        self.assertEqual(__version__, "0.13.0")
        self.assertEqual(self.recibo["version"], "0.13.0")

    def test_recibo_contiene_bloque(self):
        self.assertIn("hochster_morse_complejo_y_ls", self.recibo)
        self.assertTrue(
            self.recibo["hochster_morse_complejo_y_ls"]["todas"])

    def test_recibo_coincide_construccion(self):
        self.assertEqual(
            json_canonico(
                self.recibo["hochster_morse_complejo_y_ls"]),
            json_canonico(BLOQUE))

    def test_estructura_ok(self):
        self.assertTrue(vf.verificar_estructura(self.recibo)["ok"])

    def test_estructura_nombres(self):
        nombres = {
            c["comprobacion"]
            for c in vf.verificar_estructura(self.recibo)["comprobaciones"]}
        for requerido in (
                "hochster_presente", "hochster_hochster_cinco",
                "hochster_morse_cinco", "hochster_copa_cinco",
                "rp2: morse_torsion_z2", "toro: copa_dos_en_tres_cuerpos",
                "hochster_leyes_todas", "hochster_todas"):
            self.assertIn(requerido, nombres)

    def test_estructura_detecta_pdim(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["hochster_morse_complejo_y_ls"]["hochster"]["rp2"][
            "campos"]["F_2"]["pdim"] = 3
        mutado = sellar(mutado)
        r = vf.verificar_estructura(mutado)
        self.assertFalse(r["ok"])

    def test_mutacion_resellada_falla(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["hochster_morse_complejo_y_ls"]["copa"]["toro_7"][
            "campos"]["Q"]["longitud"] = 1
        mutado = sellar(mutado)
        self.assertTrue(vf.verificar_sello(mutado))
        self.assertFalse(vf.verificar(mutado)["ok"])

    def test_mutacion_legal_estructura_falla(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["hochster_morse_complejo_y_ls"]["morse"]["rp2"][
            "d_cuadrado"] = False
        mutado = sellar(mutado)
        self.assertFalse(vf.verificar_estructura(mutado)["ok"])

    def test_self_test(self):
        resultado = vf.self_test()
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("hm_cinco_testigos", "rp2_morse_z2",
                          "hm_leyes_todas", "hm_todas"):
            self.assertIn(requerido, nombres)


if __name__ == "__main__":
    unittest.main()
