"""Pruebas del bloque de rigidez, grados de libertad y geometria platonica."""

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
    rigidez_grados_libertad_platonica as rgp,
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

CLAVE = "rigidez_grados_libertad_platonica"
TESTIGOS = {
    "16celda", "5celda", "cubo", "dodecaedro", "icosaedro", "octaedro",
    "tetraedro",
}
LEYES = ("H_UNI_89", "H_UNI_90", "H_UNI_91", "H_UNI_92", "H_UNI_93")

TABLA = {
    "16celda": {
        "vertices": 8, "aristas": 24, "rango_2d": 13, "cota_2d": 13,
        "libertad_2d": 0, "rango_3d": 18, "cota_3d": 18,
        "libertad_3d": 0, "redundantes_3d": 6, "rigido_2d": True,
        "rigido_3d": True, "isostatico_3d": False,
    },
    "5celda": {
        "vertices": 5, "aristas": 10, "rango_2d": 7, "cota_2d": 7,
        "libertad_2d": 0, "rango_3d": 9, "cota_3d": 9,
        "libertad_3d": 0, "redundantes_3d": 1, "rigido_2d": True,
        "rigido_3d": True, "isostatico_3d": False,
    },
    "cubo": {
        "vertices": 8, "aristas": 12, "rango_2d": 12, "cota_2d": 13,
        "libertad_2d": 1, "rango_3d": 12, "cota_3d": 18,
        "libertad_3d": 6, "redundantes_3d": 0, "rigido_2d": False,
        "rigido_3d": False, "isostatico_3d": False,
    },
    "dodecaedro": {
        "vertices": 20, "aristas": 30, "rango_2d": 30, "cota_2d": 37,
        "libertad_2d": 7, "rango_3d": 30, "cota_3d": 54,
        "libertad_3d": 24, "redundantes_3d": 0, "rigido_2d": False,
        "rigido_3d": False, "isostatico_3d": False,
    },
    "icosaedro": {
        "vertices": 12, "aristas": 30, "rango_2d": 21, "cota_2d": 21,
        "libertad_2d": 0, "rango_3d": 30, "cota_3d": 30,
        "libertad_3d": 0, "redundantes_3d": 0, "rigido_2d": True,
        "rigido_3d": True, "isostatico_3d": True,
    },
    "octaedro": {
        "vertices": 6, "aristas": 12, "rango_2d": 9, "cota_2d": 9,
        "libertad_2d": 0, "rango_3d": 12, "cota_3d": 12,
        "libertad_3d": 0, "redundantes_3d": 0, "rigido_2d": True,
        "rigido_3d": True, "isostatico_3d": True,
    },
    "tetraedro": {
        "vertices": 4, "aristas": 6, "rango_2d": 5, "cota_2d": 5,
        "libertad_2d": 0, "rango_3d": 6, "cota_3d": 6,
        "libertad_3d": 0, "redundantes_3d": 0, "rigido_2d": True,
        "rigido_3d": True, "isostatico_3d": True,
    },
}

_CACHE = {}


def _cache():
    if not _CACHE:
        _CACHE["bloque"] = (
            rgp.construir_rigidez_grados_libertad_platonica())
        _CACHE["recibo"] = construir_recibo()
    return _CACHE


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cache = _cache()
        cls.bloque = cache["bloque"]
        cls.recibo = cache["recibo"]
        cls.testigos = cls.bloque["testigos"]


class PruebasRigidez(Base):
    def test_grupos_y_claves(self):
        self.assertEqual(set(self.testigos), TESTIGOS)
        self.assertEqual(
            set(self.bloque),
            {"testigos", "barrido_2d", "geometria", "fronteras", "leyes",
             "todas", "limites", "lectura"})

    def test_tabla(self):
        self.assertEqual(self.testigos, TABLA)

    def test_barrido(self):
        barrido = self.bloque["barrido_2d"]
        self.assertEqual(
            {k: v for k, v in barrido.items() if k != "testigos_2d"},
            {
                "n_max": 5,
                "grafos": 1098,
                "con_aristas_minimas": 128,
                "laman": 108,
                "no_laman": 20,
                "por_n": [
                    {"n": 2, "grafos": 2, "con_aristas_minimas": 1,
                     "laman": 1},
                    {"n": 3, "grafos": 8, "con_aristas_minimas": 1,
                     "laman": 1},
                    {"n": 4, "grafos": 64, "con_aristas_minimas": 6,
                     "laman": 6},
                    {"n": 5, "grafos": 1024, "con_aristas_minimas": 120,
                     "laman": 100},
                ],
                "independencia_ok": True,
                "minimal_ok": True,
                "grados_libertad_ok": True,
                "testigos_2d_ok": True,
                "libertad_minima": 0,
                "fallos_independencia": [],
                "fallos_minimal": [],
                "fallos_libertad": [],
                "se_cumple": True,
            })

    def test_testigos_2d(self):
        testigos = {t["nombre"]: t
                    for t in self.bloque["barrido_2d"]["testigos_2d"]}
        self.assertEqual(sorted(testigos),
                         ["C4", "K3", "K33", "K33_conica", "K4",
                          "prisma", "prisma_desargues"])
        self.assertEqual(testigos["K3"]["rango"], 3)
        self.assertEqual(testigos["K3"]["grados_libertad"], 0)
        self.assertEqual(testigos["K4"]["rango"], 5)
        self.assertEqual(testigos["K4"]["autostress"], 1)
        self.assertEqual(testigos["C4"]["rango"], 4)
        self.assertEqual(testigos["C4"]["grados_libertad"], 1)
        self.assertEqual(testigos["K33"]["rango"], 9)
        self.assertEqual(testigos["K33_conica"]["rango"], 8)
        self.assertEqual(testigos["K33_conica"]["grados_libertad"], 1)
        self.assertEqual(testigos["K33_conica"]["autostress"], 1)
        self.assertTrue(testigos["prisma"]["rigido"])
        self.assertEqual(testigos["prisma"]["rango"], 9)
        self.assertEqual(testigos["prisma_desargues"]["rango"], 8)
        self.assertEqual(testigos["prisma_desargues"]["realizacion"],
                         "desargues")
        for datos in testigos.values():
            self.assertTrue(datos["se_cumple"], datos["nombre"])

    def test_rango_generico(self):
        k4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
        self.assertEqual(rgp.rango_rigidez(4, k4, 2), 5)
        self.assertEqual(rgp.rango_rigidez(4, k4, 3), 6)
        self.assertEqual(rgp.rango_rigidez(3, [(0, 1), (1, 2)], 2), 2)
        self.assertEqual(
            rgp.rango_rigidez(3, [(0, 1), (1, 2), (0, 2)], 2), 3)

    def test_equivalencia_laman(self):
        k4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
        self.assertFalse(rgp.laman_independiente(4, k4))
        self.assertEqual(rgp.rango_rigidez(4, k4, 2), len(k4) - 1)
        self.assertTrue(rgp.laman_independiente(3, [(0, 1), (1, 2)]))
        self.assertEqual(rgp.rango_rigidez(3, [(0, 1), (1, 2)], 2), 2)

    def test_minimal_no_laman(self):
        aristas = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (0, 4)]
        self.assertEqual(len(aristas), 2 * 5 - 3)
        self.assertFalse(rgp.laman_independiente(5, aristas))
        self.assertLess(rgp.rango_rigidez(5, aristas, 2), len(aristas))

    def test_libertad_no_negativa(self):
        self.assertEqual(self.bloque["barrido_2d"]["libertad_minima"], 0)
        for datos in self.testigos.values():
            self.assertGreaterEqual(datos["libertad_2d"], 0)
            self.assertGreaterEqual(datos["libertad_3d"], 0)


class PruebasMaxwell(Base):
    def test_isostaticos(self):
        self.assertEqual(self.bloque["leyes"]["H_UNI_90"]["isostaticos"],
                         ["icosaedro", "octaedro", "tetraedro"])
        self.assertEqual(
            self.bloque["leyes"]["H_UNI_90"]["no_isostaticos"],
            ["16celda", "5celda", "cubo", "dodecaedro"])

    def test_completos(self):
        self.assertEqual(
            self.bloque["leyes"]["H_UNI_90"]["completos"], {
                "3": {"aristas": 3, "rango": 3, "maxwell": 3,
                      "apretado": True},
                "4": {"aristas": 6, "rango": 6, "maxwell": 6,
                      "apretado": True},
                "5": {"aristas": 10, "rango": 9, "maxwell": 9,
                      "apretado": True},
            })

    def test_cotas(self):
        for nombre, datos in self.testigos.items():
            self.assertLessEqual(datos["rango_2d"], datos["cota_2d"], nombre)
            self.assertLessEqual(datos["rango_3d"], datos["cota_3d"], nombre)
            self.assertEqual(datos["redundantes_3d"],
                             datos["aristas"] - datos["rango_3d"], nombre)

    def test_16celda_redundante(self):
        datos = self.testigos["16celda"]
        self.assertTrue(datos["rigido_3d"])
        self.assertEqual(datos["redundantes_3d"], 6)
        self.assertFalse(datos["isostatico_3d"])

    def test_dodecaedro_flexible(self):
        datos = self.testigos["dodecaedro"]
        self.assertFalse(datos["rigido_3d"])
        self.assertEqual(datos["libertad_3d"], 24)

    def test_refuerzos_3d(self):
        refuerzos = self.bloque["leyes"]["H_UNI_90"]["refuerzos"]
        cubo = refuerzos["cubo"]
        self.assertEqual(cubo["vertices"], 8)
        self.assertEqual(cubo["aristas_base"], 12)
        self.assertEqual(cubo["diagonales"], 6)
        self.assertEqual(cubo["aristas"], 18)
        self.assertEqual(cubo["rango_base"], 12)
        self.assertEqual(cubo["rango"], 18)
        self.assertEqual(cubo["grados_libertad"], 0)
        self.assertEqual(cubo["autostress"], 0)
        self.assertTrue(cubo["isostatico"])
        dodeca = refuerzos["dodecaedro"]
        self.assertEqual(dodeca["vertices"], 20)
        self.assertEqual(dodeca["aristas_base"], 30)
        self.assertEqual(dodeca["diagonales"], 24)
        self.assertEqual(dodeca["aristas"], 54)
        self.assertEqual(dodeca["rango_base"], 30)
        self.assertEqual(dodeca["rango"], 54)
        self.assertEqual(dodeca["autostress"], 0)
        self.assertTrue(dodeca["isostatico"])
        self.assertTrue(refuerzos["se_cumple"])


class PruebasCuerpo(unittest.TestCase):
    def test_phi(self):
        self.assertEqual(rgp.PHI * rgp.PHI, rgp.PHI + rgp._F5(1))
        self.assertEqual(rgp.PHI * rgp.PHI_INV, rgp._F5(1))
        self.assertEqual(rgp.PHI - rgp._F5(1), rgp.PHI_INV)

    def test_division(self):
        self.assertEqual((rgp.PHI / rgp._F5(2)) * rgp._F5(2), rgp.PHI)
        self.assertEqual(rgp._F5(3) / rgp._F5(3), rgp._F5(1))
        with self.assertRaises(ZeroDivisionError):
            rgp._F5(0).inverso()

    def test_orden_exacto(self):
        self.assertTrue(rgp.PHI < rgp._F5(2))
        self.assertFalse(rgp._F5(2) < rgp.PHI)
        self.assertTrue(rgp._F5(-3) < rgp._F5(-1))
        self.assertTrue(rgp.PHI <= rgp._F5(2))
        self.assertTrue(rgp._F5(2) > rgp.PHI)
        self.assertFalse(rgp._F5(2) <= rgp.PHI)
        self.assertTrue(rgp.PHI >= rgp.PHI_INV)
        self.assertTrue(rgp._F5(-3) <= rgp._F5(-3))

    def test_texto(self):
        self.assertEqual(rgp._texto5(rgp.PHI), "1/2+1/2*r5")
        self.assertEqual(rgp._texto5(rgp._F5(0)), "0")
        self.assertEqual(rgp._texto5(rgp._F5(0) - rgp._F5(0, 1)), "-r5")


class PruebasQ5(Base):
    def test_icosaedro(self):
        ico = self.bloque["geometria"]["icosaedro"]
        self.assertEqual(ico["vertices"], 12)
        self.assertEqual(ico["aristas"], 30)
        self.assertEqual(ico["caras"], 20)
        self.assertEqual(ico["grados"], [5])
        self.assertEqual(ico["arista2"], "4")
        self.assertEqual(ico["radio2"], "5/2+1/2*r5")
        self.assertTrue(ico["todas_las_aristas_iguales"])
        self.assertTrue(ico["caras_equilateras"])
        self.assertEqual(ico["caras_por_vertice"], [5])
        self.assertEqual(ico["caras_por_arista"], [2])
        self.assertEqual(len(ico["coordenadas"]), 12)

    def test_dodecaedro(self):
        dod = self.bloque["geometria"]["dodecaedro"]
        self.assertEqual(dod["vertices"], 20)
        self.assertEqual(dod["aristas"], 30)
        self.assertEqual(dod["caras"], 12)
        self.assertEqual(dod["grados"], [3])
        self.assertEqual(dod["arista2"], "6-2*r5")
        self.assertEqual(dod["radio2"], "3")
        self.assertEqual(dod["pentagonos_planos"], 12)
        self.assertEqual(dod["pentagonos_regulares"], 12)
        self.assertEqual(dod["lado2"], "6-2*r5")
        self.assertEqual(dod["diagonal2"], "4")
        self.assertEqual(len(dod["coordenadas"]), 20)

    def test_pentagonos(self):
        pentagonos = self.bloque["geometria"]["dodecaedro"]["pentagonos"]
        self.assertEqual(len(pentagonos), 12)
        vistos = set()
        for pentagono in pentagonos:
            self.assertTrue(pentagono["regular"])
            self.assertEqual(pentagono["lados"], ["6-2*r5"] * 5)
            self.assertEqual(pentagono["diagonales"], ["4"] * 5)
            vistos.add(tuple(sorted(pentagono["vertices"])))
        self.assertEqual(len(vistos), 12)

    def test_dualidad(self):
        dual = self.bloque["geometria"]["dualidad"]
        self.assertEqual(dual["vertices_icosaedro"], 12)
        self.assertEqual(dual["caras_icosaedro"], 20)
        self.assertEqual(dual["vertices_dodecaedro"], 20)
        self.assertEqual(dual["caras_dodecaedro"], 12)
        self.assertTrue(dual["aristas_comunes"])
        self.assertTrue(dual["ok"])

    def test_aurea(self):
        aurea = self.bloque["geometria"]["aurea"]
        self.assertEqual(aurea["phi2"], "3/2+1/2*r5")
        self.assertTrue(aurea["phi2_ok"])
        self.assertTrue(aurea["phi_inv_ok"])
        self.assertEqual(aurea["cociente_aristas2"], "3/2+1/2*r5")
        self.assertTrue(aurea["cociente_ok"])
        self.assertEqual(aurea["cociente_cuadrados_pentagono"],
                         "3/2+1/2*r5")
        self.assertTrue(aurea["cociente_cuadrados_ok"])
        self.assertEqual(aurea["radio_icosaedro"], "5/2+1/2*r5")
        self.assertEqual(aurea["radio_dodecaedro"], "3")
        self.assertEqual(aurea["diferencia_radios"], "-1/2+1/2*r5")
        self.assertTrue(aurea["diferencia_ok"])

    def test_fibonacci(self):
        fibonacci = self.bloque["geometria"]["fibonacci"]
        self.assertEqual([f["k"] for f in fibonacci], list(range(0, 13)))
        self.assertTrue(all(f["ok"] for f in fibonacci))
        self.assertEqual(fibonacci[0]["phi_k"], "1")
        self.assertEqual(fibonacci[1]["phi_k"], "1/2+1/2*r5")
        self.assertEqual(fibonacci[10]["phi_k"], "123/2+55/2*r5")
        self.assertEqual(fibonacci[12]["phi_k"], "161+72*r5")

    def test_identidades(self):
        identidades = self.bloque["geometria"]["identidades"]
        self.assertEqual(identidades["conjugado_phi"], "1/2-1/2*r5")
        self.assertEqual(identidades["phi_mas_conjugado"], "1")
        self.assertEqual(identidades["phi_menos_conjugado"], "r5")
        self.assertEqual(identidades["norma_phi"], "-1")
        self.assertEqual(identidades["traza_phi"], "1")
        self.assertEqual(identidades["producto_conjugados"], "-1")
        self.assertTrue(identidades["conjugado_ok"])
        self.assertTrue(identidades["norma_ok"])
        self.assertTrue(identidades["traza_ok"])
        self.assertTrue(identidades["inverso_conjugado_ok"])
        self.assertTrue(identidades["todas"])

    def test_rigidez_3d_coordenadas(self):
        ico = self.bloque["geometria"]["icosaedro"]
        dod = self.bloque["geometria"]["dodecaedro"]
        self.assertEqual(ico["rango_3d"], 30)
        self.assertEqual(ico["cota_3d"], 30)
        self.assertEqual(ico["grados_libertad_3d"], 0)
        self.assertEqual(ico["autostress_3d"], 0)
        self.assertTrue(ico["isostatico_3d"])
        self.assertEqual(dod["rango_3d"], 30)
        self.assertEqual(dod["cota_3d"], 54)
        self.assertEqual(dod["grados_libertad_3d"], 24)
        self.assertEqual(dod["autostress_3d"], 0)
        self.assertFalse(dod["isostatico_3d"])

    def test_euler(self):
        self.assertEqual(self.bloque["geometria"]["euler"],
                         {"icosaedro": 2, "dodecaedro": 2})


class PruebasFronteras(Base):
    def test_f_vectores(self):
        fronteras = self.bloque["fronteras"]
        self.assertEqual(set(fronteras),
                         {"5celda", "16celda", "icosaedro", "octaedro",
                          "tetraedro"})
        self.assertEqual(fronteras["tetraedro"]["f"], [4, 6, 4, 0])
        self.assertEqual(fronteras["octaedro"]["f"], [6, 12, 8, 0, 0, 0])
        self.assertEqual(fronteras["icosaedro"]["f"],
                         [12, 30, 20] + [0] * 9)
        self.assertEqual(fronteras["5celda"]["f"], [5, 10, 10, 5, 0])
        self.assertEqual(fronteras["16celda"]["f"], [8, 24, 32, 16] + [0] * 4)

    def test_h_vectores(self):
        fronteras = self.bloque["fronteras"]
        self.assertEqual(fronteras["tetraedro"]["h"], [1, 1, 1, 1])
        self.assertEqual(fronteras["octaedro"]["h"], [1, 3, 3, 1])
        self.assertEqual(fronteras["icosaedro"]["h"], [1, 9, 9, 1])
        self.assertEqual(fronteras["5celda"]["h"], [1, 1, 1, 1, 1])
        self.assertEqual(fronteras["16celda"]["h"], [1, 4, 6, 4, 1])

    def test_palindromos_y_euler(self):
        fronteras = self.bloque["fronteras"]
        for nombre, datos in fronteras.items():
            self.assertTrue(datos["palindromo"], nombre)
            self.assertTrue(datos["euler_ok"], nombre)
        self.assertEqual(fronteras["tetraedro"]["euler"], 2)
        self.assertEqual(fronteras["16celda"]["euler"], 0)
        self.assertEqual(fronteras["5celda"]["euler"], 0)

    def test_dodecaedro_euler(self):
        ley = self.bloque["leyes"]["H_UNI_92"]
        self.assertEqual(ley["dodecaedro_euler"], 2)
        self.assertTrue(ley["dodecaedro_ok"])

    def test_triangulaciones(self):
        tabla = self.bloque["leyes"]["H_UNI_92"]["triangulaciones"]
        self.assertEqual(sorted(tabla),
                         ["cubo", "dodecaedro", "icosaedro", "octaedro",
                          "tetraedro"])
        self.assertEqual(tabla["tetraedro"]["f"], [4, 6, 4])
        self.assertEqual(tabla["tetraedro"]["h"], [1, 1, 1, 1])
        self.assertEqual(tabla["octaedro"]["f"], [6, 12, 8])
        self.assertEqual(tabla["octaedro"]["h"], [1, 3, 3, 1])
        self.assertEqual(tabla["icosaedro"]["f"], [12, 30, 20])
        self.assertEqual(tabla["icosaedro"]["h"], [1, 9, 9, 1])
        self.assertEqual(tabla["cubo"]["f"], [8, 18, 12])
        self.assertEqual(tabla["cubo"]["h"], [1, 5, 5, 1])
        self.assertEqual(tabla["dodecaedro"]["f"], [20, 54, 36])
        self.assertEqual(tabla["dodecaedro"]["h"], [1, 17, 17, 1])
        for nombre, datos in tabla.items():
            self.assertTrue(datos["se_cumple"], nombre)
            self.assertEqual(datos["maxwell"], 3 * datos["f"][0] - 6)
            self.assertEqual(datos["maxwell"], 3 * (datos["h"][1] + 1))
            self.assertEqual(datos["suma_h"], datos["f"][2])
            self.assertEqual(datos["euler"], 2)


class PruebasSintesis(Base):
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["enunciado"])

    def test_cierre(self):
        cierre = self.bloque["leyes"]["H_UNI_93"]
        self.assertTrue(cierre["sin_float"])
        self.assertTrue(cierre["sin_rutas_absolutas"])
        self.assertTrue(cierre["leyes_ok"])

    def test_limites(self):
        self.assertEqual(
            self.bloque["limites"],
            {"testigos": 7, "testigos_2d": 7, "grafos_2d": 1098,
             "grafos_laman": 108, "vertices_icosaedro": 12,
             "vertices_dodecaedro": 20, "pentagonos": 12,
             "fibonacci": 13, "fronteras": 5, "leyes": 5})

    def test_todas_y_lectura(self):
        self.assertTrue(self.bloque["todas"])
        self.assertIn("Laman", self.bloque["lectura"])

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_determinista(self):
        otro = rgp.construir_rigidez_grados_libertad_platonica()
        self.assertEqual(json_canonico(otro),
                         json_canonico(self.bloque))


class PruebasRecibo(Base):
    def test_bloque_registrado(self):
        self.assertIn(CLAVE, self.recibo)
        self.assertEqual(json_canonico(self.recibo[CLAVE]),
                         json_canonico(self.bloque))
        self.assertEqual(self.recibo["version"], "0.24.0")

    def test_sello(self):
        self.assertTrue(verificar_sello(self.recibo))

    def test_estructura(self):
        resultado = verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("rgp_presente", "rgp_recomputo",
                          "rgp_isostaticos", "rgp_barrido", "rgp_fronteras",
                          "rgp_cierre", "rgp_limites", "rgp_todas"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        self.assertEqual(autonomo._rpd_tabla(),
                         self.bloque["testigos"])
        self.assertEqual(autonomo._rpd_barrido(5),
                         self.bloque["barrido_2d"])
        self.assertEqual(autonomo._rpd_geometria(),
                         self.bloque["geometria"])
        self.assertEqual(autonomo._rpd_fronteras(),
                         self.bloque["fronteras"])
        self.assertEqual(autonomo._rpd_refuerzos(),
                         self.bloque["leyes"]["H_UNI_90"]["refuerzos"])
        self.assertEqual(
            autonomo._rpd_triangulaciones(),
            self.bloque["leyes"]["H_UNI_92"]["triangulaciones"])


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
            lambda b: b["testigos"]["icosaedro"].__setitem__(
                "rango_3d", 29))

    def test_mutacion_isostatico(self):
        self._mutado(
            lambda b: b["testigos"]["cubo"].__setitem__(
                "isostatico_3d", True))

    def test_mutacion_arista2(self):
        self._mutado(
            lambda b: b["geometria"]["icosaedro"].__setitem__(
                "arista2", "5"))

    def test_mutacion_pentagonos(self):
        self._mutado(
            lambda b: b["geometria"]["dodecaedro"].__setitem__(
                "pentagonos_regulares", 11))

    def test_mutacion_aurea(self):
        self._mutado(
            lambda b: b["geometria"]["aurea"].__setitem__(
                "cociente_aristas2", "2"))

    def test_mutacion_frontera_h(self):
        self._mutado(
            lambda b: b["fronteras"]["icosaedro"]["h"].__setitem__(1, 8))

    def test_mutacion_barrido(self):
        self._mutado(
            lambda b: b["barrido_2d"].__setitem__("laman", 107))

    def test_mutacion_testigo_2d(self):
        self._mutado(
            lambda b: b["barrido_2d"]["testigos_2d"][4].__setitem__(
                "rango", 9))

    def test_mutacion_refuerzo(self):
        self._mutado(
            lambda b: b["leyes"]["H_UNI_90"]["refuerzos"]["cubo"].__setitem__(
                "rango", 17))

    def test_mutacion_triangulacion(self):
        self._mutado(
            lambda b: b["leyes"]["H_UNI_92"]["triangulaciones"][
                "dodecaedro"]["h"].__setitem__(1, 16))

    def test_mutacion_identidad(self):
        self._mutado(
            lambda b: b["geometria"]["identidades"].__setitem__(
                "norma_phi", "1"))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["testigos"]["octaedro"].__setitem__(
                "rango_2d", 8),
            recalcular=True)

    def test_autonomo_rechaza_testigo_mutado(self):
        mutado = self._mutado(
            lambda b: b["testigos"]["tetraedro"].__setitem__(
                "rango_3d", 5))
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
            self.assertIn("rgp_testigo", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.24.0")


class PruebasCompatibilidad(unittest.TestCase):
    """Las secciones ``v0.1.0``-``v0.20.0`` iguales a la version publicada.

    La referencia es el commit ``v0.20.0``
    ``1cae53d35222006891ef7e1543242d0ed582c1ed``.
    """

    def test_secciones_previas_identicas(self):
        referencia = "1cae53d35222006891ef7e1543242d0ed582c1ed"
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
            self.assertEqual(anterior["version"], "0.20.0")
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
