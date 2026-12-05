"""Pruebas de cohomologia entera, reparacion-Alexander y h-polinomio."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import cohomologia_entera as ce  # noqa: E402
from puente_unificado import joins as jn  # noqa: E402
from puente_unificado import torsion as ts  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
)


BETTI_ORDINARIO = {
    "ciclo_3_frustrado": [1, 1, 0],
    "ciclo_4_consistente": [1, 0, 0, 0],
    "hipergrafo_ternario": [1, 0, 1, 0],
    "dos_triangulos": [1, 0, 0, 1, 0, 0],
    "c3_join_c3": [1, 0, 0, 1, 0, 0],
    "c3_join_ternario": [1, 0, 0, 0, 1, 0, 0],
    "c3_join_c3_join_c3": [1, 0, 0, 0, 0, 1, 0, 0, 0],
    "rp2": [1, 0, 0, 0, 0, 0],
}

MINIMALES = {
    "ciclo_3_frustrado": 1,
    "ciclo_4_consistente": 0,
    "hipergrafo_ternario": 1,
    "dos_triangulos": 2,
    "c3_join_c3": 2,
    "c3_join_ternario": 2,
    "c3_join_c3_join_c3": 3,
    "rp2": 10,
}

JOINS = (
    "c3_join_c3",
    "c3_join_c4",
    "c3_join_ternario",
    "ternario_join_ternario",
    "c4_join_c4",
    "c3_join_c3_join_c3",
)


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.complejos = ts._complejos_torsion()
        cls.bloque = ce.construir_cohomologia()
        cls.cohomologias = cls.bloque["cohomologias"]
        cls.conmutatividad = cls.bloque["conmutatividad"]
        cls.algebra = cls.bloque["h_algebra"]

    def coh(self, nombre):
        return self.cohomologias[nombre]


class PruebasUtilidades(Base):
    def test_version(self):
        self.assertEqual(__version__, "0.11.0")

    def test_bits(self):
        self.assertEqual(ce._bits(0), 0)
        self.assertEqual(ce._bits(7), 3)
        self.assertEqual(ce._bits(56), 3)

    def test_signo(self):
        self.assertEqual([ce._signo(k) for k in range(4)], [1, -1, 1, -1])

    def test_transponer_vacia(self):
        self.assertEqual(ce._transponer([]), [])

    def test_transponer_rectangular(self):
        self.assertEqual(
            ce._transponer([[1, 2, 3], [4, 5, 6]]),
            [[1, 4], [2, 5], [3, 6]])

    def test_contar_dimensiones(self):
        n, caras = self.complejos["ciclo_3_frustrado"]
        self.assertEqual(ce._contar(n, caras, -1), 1)
        self.assertEqual(ce._contar(n, caras, 0), 3)
        self.assertEqual(ce._contar(n, caras, 1), 3)
        self.assertEqual(ce._contar(n, caras, 2), 0)

    def test_matriz_delta_dimensiones(self):
        n, caras = self.complejos["ciclo_3_frustrado"]
        self.assertEqual(len(ce._matriz_delta(n, caras, -1)), 3)
        self.assertEqual(len(ce._matriz_delta(n, caras, 0)), 3)
        self.assertEqual(len(ce._matriz_delta(n, caras, 0)[0]), 3)
        self.assertEqual(len(ce._matriz_delta(n, caras, 1)), 0)
        self.assertEqual(ce._matriz_delta(n, caras, 1), [])

    def test_matriz_delta_cuadrado_cero(self):
        for nombre, (n, caras) in self.complejos.items():
            for k in range(0, n):
                A = ce._matriz_delta(n, caras, k - 1)
                B = ce._matriz_delta(n, caras, k)
                compuesta = [
                    [sum(B[i][t] * A[t][j] for t in range(len(A)))
                     for j in range(len(A[0]) if A and A[0] else 0)]
                    for i in range(len(B))
                ]
                for fila in compuesta:
                    self.assertTrue(all(valor == 0 for valor in fila),
                                    (nombre, k))

    def test_identidad(self):
        self.assertEqual(ce._identidad(3), [[1, 0, 0], [0, 1, 0], [0, 0, 1]])

    def test_multiplicar_polinomios(self):
        self.assertEqual(
            ce.multiplicar_polinomios([1, 2], [1, 3, 1]), [1, 5, 7, 2])

    def test_multiplicar_polinomios_unidad(self):
        self.assertEqual(ce.multiplicar_polinomios([1], [4, 5, 6]), [4, 5, 6])

    def test_grupo_cociente_trivial(self):
        # 0 -> Z -> Z con B = 0: kernel total, imagen nula.
        grupo = ce._grupo_kernel_cociente([[] for _ in range(2)], [], 2)
        self.assertEqual(grupo["rango_libre"], 2)
        self.assertEqual(grupo["torsion"], [])

    def test_grupo_cociente_z2(self):
        # Z --x2--> Z -> 0: cociente Z/2.
        A = [[2]]
        B = []
        grupo = ce._grupo_kernel_cociente(A, B, 1)
        self.assertEqual(grupo["rango_libre"], 0)
        self.assertEqual(grupo["torsion"], [2])
        self.assertTrue(grupo["ok"])


class PruebasCohomologia(Base):
    def test_ocho_testigos(self):
        self.assertEqual(set(self.cohomologias), set(BETTI_ORDINARIO))

    def test_betti_ciclo_3(self):
        self.assertEqual(self.coh("ciclo_3_frustrado")["betti_ordinario"],
                         [1, 1, 0])

    def test_betti_ciclo_4(self):
        self.assertEqual(self.coh("ciclo_4_consistente")["betti_ordinario"],
                         [1, 0, 0, 0])

    def test_betti_ternario(self):
        self.assertEqual(self.coh("hipergrafo_ternario")["betti_ordinario"],
                         [1, 0, 1, 0])

    def test_betti_dos_triangulos(self):
        self.assertEqual(self.coh("dos_triangulos")["betti_ordinario"],
                         [1, 0, 0, 1, 0, 0])

    def test_betti_c3_c3(self):
        self.assertEqual(self.coh("c3_join_c3")["betti_ordinario"],
                         [1, 0, 0, 1, 0, 0])

    def test_betti_c3_ternario(self):
        self.assertEqual(self.coh("c3_join_ternario")["betti_ordinario"],
                         [1, 0, 0, 0, 1, 0, 0])

    def test_betti_c3_c3_c3(self):
        self.assertEqual(self.coh("c3_join_c3_join_c3")["betti_ordinario"],
                         [1, 0, 0, 0, 0, 1, 0, 0, 0])

    def test_betti_rp2(self):
        self.assertEqual(self.coh("rp2")["betti_ordinario"],
                         [1, 0, 0, 0, 0, 0])

    def test_betti_todos_los_testigos(self):
        for nombre, esperado in BETTI_ORDINARIO.items():
            self.assertEqual(self.coh(nombre)["betti_ordinario"], esperado,
                             nombre)

    def test_grupos_por_grado_c3(self):
        grupos = self.coh("ciclo_3_frustrado")["cohomologia"]
        self.assertEqual(
            [(g["grado"], g["rango_libre"], g["torsion"]) for g in grupos],
            [(0, 1, []), (1, 1, []), (2, 0, [])])

    def test_grupos_por_grado_ternario(self):
        grupos = self.coh("hipergrafo_ternario")["cohomologia"]
        self.assertEqual(
            [(g["grado"], g["rango_libre"], g["torsion"]) for g in grupos],
            [(0, 1, []), (1, 0, []), (2, 1, []), (3, 0, [])])

    def test_grupos_por_grado_rp2(self):
        grupos = self.coh("rp2")["cohomologia"]
        self.assertEqual(
            [(g["grado"], g["rango_libre"], g["torsion"]) for g in grupos],
            [(0, 1, []), (1, 0, []), (2, 0, [2]),
             (3, 0, []), (4, 0, []), (5, 0, [])])

    def test_grupos_longitud_vertices(self):
        for nombre, datos in self.cohomologias.items():
            self.assertEqual(len(datos["cohomologia"]), datos["vertices"],
                             nombre)

    def test_h0_libre_rango_uno(self):
        for nombre, datos in self.cohomologias.items():
            self.assertEqual(datos["cohomologia"][0]["rango_libre"], 1, nombre)
            self.assertEqual(datos["cohomologia"][0]["torsion"], [], nombre)

    def test_cohomologia_ok_todos(self):
        for nombre, datos in self.cohomologias.items():
            self.assertTrue(datos["cohomologia_ok"], nombre)

    def test_torsion_uct_ok_todos(self):
        for nombre, datos in self.cohomologias.items():
            self.assertTrue(datos["torsion_uct_ok"], nombre)

    def test_euler_ok_todos(self):
        for nombre, datos in self.cohomologias.items():
            self.assertTrue(datos["euler_ok"], nombre)
            self.assertEqual(datos["euler_cohomologia"],
                             datos["euler_homologia"], nombre)

    def test_se_cumple_todos(self):
        for nombre, datos in self.cohomologias.items():
            self.assertTrue(datos["se_cumple"], nombre)

    def test_torsion_solo_rp2(self):
        con_torsion = [
            nombre for nombre, datos in self.cohomologias.items()
            if any(g["torsion"] for g in datos["cohomologia"])
        ]
        self.assertEqual(con_torsion, ["rp2"])

    def test_rp2_h1_sin_torsion(self):
        grupos = {g["grado"]: g for g in self.coh("rp2")["cohomologia"]}
        self.assertEqual(grupos[1]["torsion"], [])
        self.assertEqual(grupos[1]["rango_libre"], 0)

    def test_rp2_h2_torsion_z2(self):
        grupos = {g["grado"]: g for g in self.coh("rp2")["cohomologia"]}
        self.assertEqual(grupos[2]["torsion"], [2])
        self.assertEqual(grupos[2]["rango_libre"], 0)

    def test_rp2_torsion_homologia_t1(self):
        datos = self.coh("rp2")
        self.assertEqual(datos["torsion_homologia"][2], [2])
        self.assertEqual(datos["torsion_homologia"][1], [])

    def test_uct_copia_libre_mismo_grado(self):
        for nombre, datos in self.cohomologias.items():
            for grupo in datos["cohomologia"]:
                self.assertEqual(grupo["rango_libre"],
                                 grupo["rango_libre_uct"], (nombre, grupo))
                self.assertEqual(grupo["rango_libre"],
                                 BETTI_ORDINARIO[nombre][grupo["grado"]],
                                 (nombre, grupo))

    def test_uct_desplaza_torsion(self):
        for nombre, datos in self.cohomologias.items():
            grados = {g["grado"]: g for g in datos["cohomologia"]}
            for k in range(1, datos["vertices"]):
                self.assertEqual(grados[k]["torsion_uct"],
                                 datos["torsion_homologia"][k], (nombre, k))

    def test_prediccion_uct_estructura(self):
        for nombre, datos in self.cohomologias.items():
            prediccion = datos["prediccion_uct"]
            self.assertEqual(len(prediccion), datos["vertices"], nombre)
            self.assertEqual(
                [p["rango_libre"] for p in prediccion],
                datos["betti_ordinario"], nombre)

    def test_cohomologia_es_determinista(self):
        otra = ce.cohomologia_entera_smith(*self.complejos["rp2"])
        self.assertEqual(json_canonico(otra), json_canonico(self.coh("rp2")))


class PruebasConmutatividad(Base):
    def test_ocho_testigos(self):
        self.assertEqual(set(self.conmutatividad), set(MINIMALES))

    def test_se_cumple_todos(self):
        for nombre, datos in self.conmutatividad.items():
            self.assertTrue(datos["se_cumple"], nombre)

    def test_c4_no_aplica(self):
        datos = self.conmutatividad["ciclo_4_consistente"]
        self.assertFalse(datos["aplica"])
        self.assertNotIn("pasos", datos)

    def test_siete_aplican(self):
        aplican = [n for n, d in self.conmutatividad.items() if d["aplica"]]
        self.assertEqual(len(aplican), 7)

    def test_minimales_por_testigo(self):
        for nombre, esperado in MINIMALES.items():
            datos = self.conmutatividad[nombre]
            if not datos["aplica"]:
                continue
            self.assertEqual(len(datos["minimales"]), esperado, nombre)

    def test_pasos_igual_minimales(self):
        for nombre, datos in self.conmutatividad.items():
            if not datos["aplica"]:
                continue
            self.assertEqual(len(datos["pasos"]), len(datos["minimales"]),
                             nombre)

    def test_todos_los_pasos_conmutan(self):
        for nombre, datos in self.conmutatividad.items():
            for paso in datos.get("pasos", []):
                self.assertTrue(paso["conmutan"], (nombre, paso["anadida"]))
                self.assertTrue(paso["faceta_complementaria"],
                                (nombre, paso["anadida"]))

    def test_complementaria_es_complemento(self):
        for nombre, datos in self.conmutatividad.items():
            if not datos["aplica"]:
                continue
            n = datos["vertices"]
            N = (1 << n) - 1
            for paso in datos["pasos"]:
                self.assertEqual(paso["complementaria"],
                                 N & ~paso["anadida"], nombre)

    def test_complementaria_es_faceta_dual(self):
        for nombre, datos in self.conmutatividad.items():
            if not datos["aplica"]:
                continue
            self.assertIn(
                datos["pasos"][0]["complementaria"], datos["facetas"], nombre)

    def test_facetas_igual_minimales(self):
        for nombre, datos in self.conmutatividad.items():
            if not datos["aplica"]:
                continue
            self.assertEqual(len(datos["facetas"]), len(datos["minimales"]),
                             nombre)

    def test_dualidad_reparada_no_falla(self):
        for nombre, datos in self.conmutatividad.items():
            for paso in datos.get("pasos", []):
                self.assertIsNot(paso["dualidad_ok"], False,
                                 (nombre, paso["anadida"]))

    def test_dualidad_reparada_cuando_propio(self):
        for nombre, datos in self.conmutatividad.items():
            for paso in datos.get("pasos", []):
                if paso["reparado_propio"]:
                    self.assertTrue(paso["dualidad_ok"],
                                    (nombre, paso["anadida"]))

    def test_c3_complementaria_unica(self):
        datos = self.conmutatividad["ciclo_3_frustrado"]
        self.assertEqual(datos["minimales"], [7])
        self.assertEqual(datos["pasos"][0]["complementaria"], 0)

    def test_rp2_diez_pasos(self):
        datos = self.conmutatividad["rp2"]
        self.assertEqual(len(datos["pasos"]), 10)
        for paso in datos["pasos"]:
            self.assertTrue(paso["conmutan"])
            self.assertTrue(paso["faceta_complementaria"])

    def test_c333_tres_pasos(self):
        datos = self.conmutatividad["c3_join_c3_join_c3"]
        self.assertEqual(len(datos["pasos"]), 3)
        self.assertTrue(all(p["conmutan"] for p in datos["pasos"]))

    def test_conteo_dual_coincide(self):
        for nombre, datos in self.conmutatividad.items():
            for paso in datos.get("pasos", []):
                self.assertEqual(paso["caras_dual_reparado"],
                                 paso["caras_dual_borrado"],
                                 (nombre, paso["anadida"]))

    def test_ley_conmutatividad(self):
        ley = self.bloque["leyes"]["H_UNI_29"]
        self.assertEqual(ley["nombre"], "H_UNI_29")
        self.assertTrue(ley["se_cumple"])
        self.assertEqual(set(ley["testigos"]), set(MINIMALES))


class PruebasHAlgebra(Base):
    def test_unidad_es_uno(self):
        self.assertTrue(self.algebra["unidad"]["es_uno"])
        self.assertEqual(self.algebra["unidad"]["h"], [1])

    def test_unidad_join(self):
        self.assertTrue(self.algebra["unidad_join"]["iguales"])

    def test_descriptores_base(self):
        base = set(jn._complejos_base())
        self.assertEqual(set(self.algebra["descriptores"]), base)

    def test_productos_seis(self):
        self.assertEqual(set(self.algebra["productos"]), set(JOINS))

    def test_productos_ok(self):
        self.assertTrue(self.algebra["productos_ok"])

    def test_descriptores_ok(self):
        self.assertTrue(self.algebra["descriptores_ok"])

    def test_se_cumple(self):
        self.assertTrue(self.algebra["se_cumple"])

    def test_multiplicativo_c3_c3(self):
        datos = self.algebra["productos"]["c3_join_c3"]
        self.assertTrue(datos["multiplicativo"])
        self.assertEqual(datos["h"], [1, 2, 3, 2, 1])
        self.assertEqual(datos["producto_factores"], [1, 2, 3, 2, 1])

    def test_multiplicativo_c3_c4(self):
        datos = self.algebra["productos"]["c3_join_c4"]
        self.assertTrue(datos["multiplicativo"])
        self.assertEqual(datos["h"], [1, 1, 1, 0, 0, 0, 0])

    def test_multiplicativo_c3_ternario(self):
        datos = self.algebra["productos"]["c3_join_ternario"]
        self.assertTrue(datos["multiplicativo"])
        self.assertEqual(datos["h"], [1, 2, 3, 3, 2, 1])

    def test_multiplicativo_ternario_ternario(self):
        datos = self.algebra["productos"]["ternario_join_ternario"]
        self.assertTrue(datos["multiplicativo"])
        self.assertEqual(datos["h"], [1, 2, 3, 4, 3, 2, 1])

    def test_multiplicativo_c4_c4(self):
        datos = self.algebra["productos"]["c4_join_c4"]
        self.assertTrue(datos["multiplicativo"])
        self.assertEqual(datos["h"], [1, 0, 0, 0, 0, 0, 0, 0, 0])

    def test_multiplicativo_c333(self):
        datos = self.algebra["productos"]["c3_join_c3_join_c3"]
        self.assertTrue(datos["multiplicativo"])
        self.assertEqual(datos["h"], [1, 3, 6, 7, 6, 3, 1])

    def test_todos_multiplicativos(self):
        for nombre, datos in self.algebra["productos"].items():
            self.assertTrue(datos["multiplicativo"], nombre)

    def test_evaluacion_uno_todos(self):
        for nombre, datos in self.algebra["productos"].items():
            self.assertEqual(datos["evaluacion_1"], datos["f_dim"], nombre)
            self.assertTrue(datos["evaluacion_1_ok"], nombre)

    def test_palindromia_esferas(self):
        for nombre in ("c3_join_c3", "c3_join_ternario",
                       "ternario_join_ternario", "c3_join_c3_join_c3"):
            self.assertTrue(self.algebra["productos"][nombre]["palindromo"],
                            nombre)

    def test_palindromia_falla_contractiles(self):
        for nombre in ("c3_join_c4", "c4_join_c4"):
            self.assertFalse(self.algebra["productos"][nombre]["palindromo"],
                             nombre)

    def test_palindromia_rp2_falla(self):
        n, caras = self.complejos["rp2"]
        hv = ts.h_vector_stanley_reisner(n, caras)
        self.assertEqual(hv["h"], [1, 3, 6, 0])
        self.assertFalse(hv["simetria"])

    def test_palindromia_c3(self):
        self.assertTrue(self.algebra["descriptores"]["ciclo_3_frustrado"][
            "palindromo"])

    def test_asociatividad_producto(self):
        c3 = self.algebra["descriptores"]["ciclo_3_frustrado"]["h"]
        izquierda = ce.multiplicar_polinomios(
            ce.multiplicar_polinomios(c3, c3), c3)
        derecha = ce.multiplicar_polinomios(
            c3, ce.multiplicar_polinomios(c3, c3))
        self.assertEqual(izquierda, derecha)
        self.assertEqual(
            izquierda,
            self.algebra["productos"]["c3_join_c3_join_c3"]["h"])

    def test_conmutatividad_producto(self):
        a = self.algebra["descriptores"]["ciclo_3_frustrado"]["h"]
        b = self.algebra["descriptores"]["hipergrafo_ternario"]["h"]
        self.assertEqual(ce.multiplicar_polinomios(a, b),
                         ce.multiplicar_polinomios(b, a))

    def test_evaluacion_menos_uno_esferas(self):
        datos = self.algebra["productos"]
        polinomio = datos["c3_join_c3"]["h"]
        self.assertEqual(polinomio[:2], [1, 2])
        self.assertEqual(
            sum(((-1) ** i) * c for i, c in enumerate(polinomio)), 1)

    def test_resultado_no_depende_del_orden_de_factores(self):
        base = jn._complejos_base()
        inv = jn._definicion_joins(base)
        datos = inv["c3_join_c3"]
        directo = ce.multiplicar_polinomios(
            self.algebra["descriptores"][datos["factores"][0]]["h"],
            self.algebra["descriptores"][datos["factores"][1]]["h"])
        inverso = ce.multiplicar_polinomios(
            self.algebra["descriptores"][datos["factores"][1]]["h"],
            self.algebra["descriptores"][datos["factores"][0]]["h"])
        self.assertEqual(directo, inverso)
        self.assertEqual(directo, self.algebra["productos"]["c3_join_c3"]["h"])

    def test_ley_algebra(self):
        ley = self.bloque["leyes"]["H_UNI_31"]
        self.assertEqual(ley["nombre"], "H_UNI_31")
        self.assertTrue(ley["se_cumple"])
        self.assertEqual(set(ley["productos"]), set(JOINS))


class PruebasBloque(Base):
    def test_leyes_presentes(self):
        self.assertEqual(
            set(self.bloque["leyes"]),
            {"H_UNI_29", "H_UNI_30", "H_UNI_31", "H_UNI_32", "todas"})

    def test_cuatro_leyes_se_cumplen(self):
        for nombre in ("H_UNI_29", "H_UNI_30", "H_UNI_31", "H_UNI_32"):
            self.assertTrue(self.bloque["leyes"][nombre]["se_cumple"], nombre)

    def test_todas(self):
        self.assertTrue(self.bloque["todas"])
        self.assertTrue(self.bloque["leyes"]["todas"])

    def test_limites_cinco(self):
        self.assertEqual(
            set(self.bloque["limites"]),
            {"cohomologia_no_reducida", "desplazamiento_uct",
             "reparacion_dual", "h_polinomio_join", "testigos_finitos"})

    def test_ley_uct(self):
        ley = self.bloque["leyes"]["H_UNI_30"]
        self.assertEqual(ley["nombre"], "H_UNI_30")
        self.assertTrue(ley["se_cumple"])
        self.assertEqual(ley["rp2_desplazamiento"]["torsion_H1"], [2])
        self.assertEqual(
            ley["rp2_desplazamiento"]["torsion_H2_cohomologia"], [2])

    def test_ley_cierre(self):
        ley = self.bloque["leyes"]["H_UNI_32"]
        self.assertEqual(ley["nombre"], "H_UNI_32")
        self.assertTrue(ley["se_cumple"])
        pruebas = {p["prueba"]: p["se_cumple"] for p in ley["pruebas"]}
        self.assertTrue(pruebas["rp2_desplazamiento_T1_a_H2"])
        self.assertTrue(pruebas["algebra_h_polinomio"])

    def test_sin_float(self):
        self.assertFalse(contiene_float(self.bloque))

    def test_sin_rutas_absolutas(self):
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_json_canonico_determinista(self):
        otra = ce.construir_cohomologia()
        self.assertEqual(json_canonico(self.bloque), json_canonico(otra))

    def test_bloque_serializa(self):
        texto = json.dumps(self.bloque, sort_keys=True)
        self.assertIsInstance(texto, str)
        self.assertNotIn("/" + "Users/", texto)

    def test_recibo_contiene_bloque(self):
        from puente_unificado.recibo import construir_recibo
        recibo = construir_recibo()
        self.assertIn("cohomologia_uct_y_h_algebra", recibo)
        self.assertTrue(recibo["cohomologia_uct_y_h_algebra"]["todas"])
        self.assertEqual(recibo["version"], "0.11.0")


if __name__ == "__main__":
    unittest.main()
