"""Pruebas del algebra de joins y la reparacion secuencial (v0.6.0)."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import alexander as ax  # noqa: E402
from puente_unificado import joins as jn  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
)
from puente_unificado.sistema import (  # noqa: E402
    familia,
    hipergrafo_ternario,
)


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fam = familia()
        cls.base = jn._complejos_base()
        cls.joins = jn._definicion_joins(cls.base)
        cls.n3, cls.c3 = cls.base["ciclo_3_frustrado"]
        cls.n4, cls.c4 = cls.base["ciclo_4_consistente"]
        cls.nt, cls.tern = cls.base["hipergrafo_ternario"]
        cls.nd, cls.dos = cls.base["dos_triangulos"]
        cls.n33, cls.c33 = cls.joins["c3_join_c3"]["datos"]
        cls.n34, cls.c34 = cls.joins["c3_join_c4"]["datos"]
        cls.n3t, cls.c3t = cls.joins["c3_join_ternario"]["datos"]
        cls.ntt, cls.ctt = cls.joins["ternario_join_ternario"]["datos"]
        cls.n44, cls.c44 = cls.joins["c4_join_c4"]["datos"]
        cls.n333, cls.c333 = cls.joins["c3_join_c3_join_c3"]["datos"]
        cls.bloque = jn.construir_joins()


class PruebasUtilidades(Base):
    def test_version(self):
        self.assertEqual(__version__, "0.14.0")

    def test_bits(self):
        self.assertEqual(jn._bits(0), 0)
        self.assertEqual(jn._bits(1), 1)
        self.assertEqual(jn._bits(7), 3)
        self.assertEqual(jn._bits(1 << 20), 1)

    def test_rango_entero_vacio(self):
        self.assertEqual(jn._rango_entero([]), 0)
        self.assertEqual(jn._rango_entero([[], []]), 0)

    def test_rango_entero_identidad(self):
        self.assertEqual(jn._rango_entero([[1, 0], [0, 1]]), 2)

    def test_rango_entero_dependiente(self):
        self.assertEqual(jn._rango_entero([[1, 2], [2, 4]]), 1)

    def test_rango_entero_ceros(self):
        self.assertEqual(jn._rango_entero([[0, 0], [0, 0]]), 0)

    def test_betti_rapido_igual_a_alexander_base(self):
        for nombre in ("ciclo_3_frustrado", "ciclo_4_consistente",
                       "arbol_abierto", "hipergrafo_ternario",
                       "dos_triangulos"):
            n, caras = self.base[nombre]
            self.assertEqual(
                jn._betti(n, caras), ax._betti_reducida(n, caras), nombre)

    def test_betti_rapido_igual_a_alexander_joins(self):
        for nombre, datos in self.joins.items():
            n, caras = datos["datos"]
            self.assertEqual(
                jn._betti(n, caras), ax._betti_reducida(n, caras), nombre)


class PruebasJoin(Base):
    def test_vertices_suman(self):
        self.assertEqual(self.n33, self.n3 + self.n3)
        self.assertEqual(self.n3t, self.n3 + self.nt)
        self.assertEqual(self.n333, 3 * self.n3)

    def test_incluye_cara_vacia(self):
        self.assertIn(0, self.c33)
        self.assertIn(0, self.c3t)

    def test_numero_de_caras(self):
        self.assertEqual(len(self.c33), len(self.c3) * len(self.c3))
        self.assertEqual(len(self.c3t), len(self.c3) * len(self.tern))

    def test_join_asociativo(self):
        izquierda = jn.join_simplicial(self.n33, self.c33, self.n3, self.c3)
        derecha = jn.join_simplicial(
            self.n3, self.c3,
            *jn.join_simplicial(self.n3, self.c3, self.n3, self.c3))
        self.assertEqual(izquierda, derecha)

    def test_join_tipo_incorrecto(self):
        with self.assertRaises(TypeError):
            jn.join_simplicial("3", self.c3, 3, self.c3)

    def test_join_vertices_negativos(self):
        with self.assertRaises(ValueError):
            jn.join_simplicial(-1, self.c3, 3, self.c3)

    def test_join_con_simplex_es_cono(self):
        # C4 es el simplex completo Delta^3: su join es contractible.
        self.assertEqual(jn._betti(self.n34, self.c34),
                         [0] * (self.n34 + 1))
        self.assertEqual(jn._euler(self.n34, self.c34), 0)

    def test_join_dos_simplex(self):
        self.assertEqual(jn._betti(self.n44, self.c44),
                         [0] * (self.n44 + 1))


class PruebasBetti(Base):
    def test_c3_join_c3(self):
        self.assertEqual(jn._betti(self.n33, self.c33),
                         [0, 0, 0, 0, 1, 0, 0])

    def test_c3_join_c4(self):
        self.assertEqual(jn._betti(self.n34, self.c34),
                         [0, 0, 0, 0, 0, 0, 0, 0])

    def test_c3_join_ternario(self):
        self.assertEqual(jn._betti(self.n3t, self.c3t),
                         [0, 0, 0, 0, 0, 1, 0, 0])

    def test_ternario_join_ternario(self):
        self.assertEqual(jn._betti(self.ntt, self.ctt),
                         [0, 0, 0, 0, 0, 0, 1, 0, 0])

    def test_c3_cubo(self):
        self.assertEqual(jn._betti(self.n333, self.c333),
                         [0, 0, 0, 0, 0, 0, 1, 0, 0, 0])

    def test_f_vector_c3_join_c3(self):
        self.assertEqual(jn._f_vector(self.n33, self.c33),
                         [6, 15, 18, 9, 0, 0])

    def test_dimension_c3_join_c3(self):
        self.assertEqual(ax._dimension(self.n33, self.c33), 3)

    def test_dimension_c3_join_c4(self):
        self.assertEqual(ax._dimension(self.n34, self.c34), 5)

    def test_conexo(self):
        for nombre, datos in self.joins.items():
            self.assertTrue(
                jn.analizar_join(
                    nombre, datos["factores"], datos["datos"][0],
                    datos["datos"][1], self.base)["conexo"], nombre)


class PruebasKuneth(Base):
    def test_kuneth_longitud(self):
        beta = jn._kuneth(self.n3, jn._betti(self.n3, self.c3),
                          self.n3, jn._betti(self.n3, self.c3))
        self.assertEqual(len(beta), self.n33 + 1)

    def test_kuneth_c3_c3(self):
        beta = jn._kuneth(self.n3, jn._betti(self.n3, self.c3),
                          self.n3, jn._betti(self.n3, self.c3))
        self.assertEqual(beta, [0, 0, 0, 0, 1, 0, 0])

    def test_kuneth_c3_ternario(self):
        beta = jn._kuneth(self.n3, jn._betti(self.n3, self.c3),
                          self.nt, jn._betti(self.nt, self.tern))
        self.assertEqual(beta, [0, 0, 0, 0, 0, 1, 0, 0])

    def test_kuneth_cono_anula(self):
        beta = jn._kuneth(self.n3, jn._betti(self.n3, self.c3),
                          self.n4, jn._betti(self.n4, self.c4))
        self.assertEqual(beta, [0] * (self.n34 + 1))

    def test_kuneth_iterada(self):
        beta = jn._betti_kuneth_iterada(
            ["ciclo_3_frustrado", "ciclo_3_frustrado",
             "ciclo_3_frustrado"], self.base)
        self.assertEqual(beta, jn._betti(self.n333, self.c333))

    def test_kuneth_coincide_con_betti(self):
        for nombre, datos in self.joins.items():
            n, caras = datos["datos"]
            self.assertEqual(
                jn.analizar_join(
                    nombre, datos["factores"], n, caras, self.base)["kuneth"],
                jn._betti(n, caras), nombre)


class PruebasMinimales(Base):
    def test_minimales_c3(self):
        self.assertEqual(jn._minimales(self.n3, self.c3), [7])

    def test_minimales_ternario(self):
        self.assertEqual(jn._minimales(self.nt, self.tern), [15])

    def test_minimales_c3_join_c3(self):
        self.assertEqual(jn._minimales(self.n33, self.c33), [7, 56])

    def test_minimales_aditivos_c3_c3(self):
        self.assertEqual(
            jn._minimales_iterados(
                ["ciclo_3_frustrado", "ciclo_3_frustrado"], self.base),
            [7, 56])

    def test_minimales_aditivos_c3_ternario(self):
        esperados = [7, 15 << self.n3]
        self.assertEqual(
            jn._minimales_iterados(
                ["ciclo_3_frustrado", "hipergrafo_ternario"], self.base),
            esperados)

    def test_minimales_aditivos_ternario_ternario(self):
        esperados = sorted([15, 15 << self.nt])
        self.assertEqual(
            jn._minimales_iterados(
                ["hipergrafo_ternario", "hipergrafo_ternario"], self.base),
            esperados)

    def test_minimales_aditivos_c3_cubo(self):
        esperados = sorted([7, 56, 7 << (2 * self.n3)])
        self.assertEqual(
            jn._minimales_iterados(
                ["ciclo_3_frustrado", "ciclo_3_frustrado",
                 "ciclo_3_frustrado"], self.base),
            esperados)

    def test_minimales_simplex_vacio(self):
        self.assertEqual(jn._minimales(self.n4, self.c4), [])

    def test_minimales_join_coinciden(self):
        for nombre, datos in self.joins.items():
            n, caras = datos["datos"]
            analisis = jn.analizar_join(
                nombre, datos["factores"], n, caras, self.base)
            self.assertTrue(analisis["minimales_ok"], nombre)


class PruebasEuler(Base):
    def test_euler_c3(self):
        self.assertEqual(jn._euler(self.n3, self.c3), -1)

    def test_euler_ternario(self):
        self.assertEqual(jn._euler(self.nt, self.tern), 1)

    def test_euler_join_c3_c3(self):
        self.assertEqual(jn._euler(self.n33, self.c33), -1)

    def test_euler_join_c3_c4(self):
        self.assertEqual(jn._euler(self.n34, self.c34), 0)

    def test_euler_join_c3_ternario(self):
        self.assertEqual(jn._euler(self.n3t, self.c3t), 1)

    def test_euler_join_ternario_ternario(self):
        self.assertEqual(jn._euler(self.ntt, self.ctt), -1)

    def test_euler_cubo(self):
        self.assertEqual(jn._euler(self.n333, self.c333), -1)

    def test_euler_signo_producto(self):
        self.assertEqual(
            jn._euler(self.n33, self.c33),
            -jn._euler(self.n3, self.c3) * jn._euler(self.n3, self.c3))

    def test_euler_iterada(self):
        self.assertEqual(
            jn._euler_iterada(
                ["ciclo_3_frustrado", "ciclo_3_frustrado",
                 "ciclo_3_frustrado"], self.base),
            jn._euler(self.n333, self.c333))


class PruebasDof(Base):
    def test_dof_c3(self):
        self.assertEqual(ax._dof(jn._barras(self.n3, self.c3)), 1)

    def test_dof_c3_join_c3(self):
        self.assertEqual(ax._dof(jn._barras(self.n33, self.c33)), 1)

    def test_dof_join_c3_c4(self):
        self.assertEqual(ax._dof(jn._barras(self.n34, self.c34)), 0)

    def test_dof_multiplicativo(self):
        for nombre, datos in self.joins.items():
            n, caras = datos["datos"]
            analisis = jn.analizar_join(
                nombre, datos["factores"], n, caras, self.base)
            self.assertTrue(analisis["dof_multiplicativo"], nombre)

    def test_dof_producto_factores(self):
        analisis = jn.analizar_join(
            "c3_join_c3", ["ciclo_3_frustrado", "ciclo_3_frustrado"],
            self.n33, self.c33, self.base)
        self.assertEqual(analisis["dof_factores"], [1, 1])
        self.assertEqual(analisis["dof_producto"], 1)


class PruebasPrediccion(Base):
    def test_prediccion_m1(self):
        self.assertEqual(
            jn._betti_predicha([0, 0, 0], 1, True), [0, 1, 0])

    def test_prediccion_frontera(self):
        self.assertEqual(
            jn._betti_predicha([0, 0, 1, 0], 3, True), [0, 0, 1, 1])

    def test_prediccion_no_frontera(self):
        self.assertEqual(
            jn._betti_predicha([0, 0, 1, 0], 3, False), [0, 0, 0, 0])

    def test_prediccion_m2_no_frontera(self):
        self.assertEqual(
            jn._betti_predicha([0, 1, 0], 2, False), [0, 0, 0])

    def test_delta_dof_frontera(self):
        self.assertEqual(jn._delta_dof_predicho(3, True), 1)

    def test_delta_dof_no_frontera(self):
        self.assertEqual(jn._delta_dof_predicho(3, False), -1)

    def test_delta_dof_arista(self):
        self.assertEqual(jn._delta_dof_predicho(2, False), 0)

    def test_delta_dof_vertice(self):
        self.assertEqual(jn._delta_dof_predicho(1, True), 0)

    def test_es_frontera_arista(self):
        self.assertTrue(jn._es_frontera(self.n3, self.c3, 7 & 3))

    def test_es_frontera_c3_triangulo(self):
        self.assertFalse(jn._es_frontera(self.n3, self.c3, 7))

    def test_es_frontera_ternario(self):
        self.assertFalse(jn._es_frontera(self.nt, self.tern, 15))


class PruebasTrayectoria(Base):
    def test_c3_trayectoria(self):
        t = jn.trayectoria_reparacion_secundaria(self.n3, self.c3)
        self.assertEqual(t["trayectoria"], [1, 0])
        self.assertTrue(t["se_cumple"])

    def test_ternario_trayectoria(self):
        t = jn.trayectoria_reparacion_secundaria(self.nt, self.tern)
        self.assertEqual(t["trayectoria"], [1, 0])
        self.assertTrue(t["se_cumple"])

    def test_dos_triangulos_trayectoria(self):
        t = jn.trayectoria_reparacion_secundaria(self.nd, self.dos)
        self.assertEqual(t["trayectoria"], [1, 2, 3])
        self.assertTrue(t["se_cumple"])

    def test_dos_triangulos_suben(self):
        t = jn.trayectoria_reparacion_secundaria(self.nd, self.dos)
        self.assertTrue(all(p["delta_dof"] == 1 for p in t["pasos"]))

    def test_c3_join_c3_trayectoria(self):
        t = jn.trayectoria_reparacion_secundaria(self.n33, self.c33)
        self.assertEqual(t["trayectoria"], [1, 2, 3])
        self.assertTrue(t["se_cumple"])

    def test_c3_join_c4_trayectoria(self):
        t = jn.trayectoria_reparacion_secundaria(self.n34, self.c34)
        self.assertEqual(t["trayectoria"], [0, 1])
        self.assertTrue(t["se_cumple"])

    def test_c3_join_ternario_trayectoria(self):
        t = jn.trayectoria_reparacion_secundaria(self.n3t, self.c3t)
        self.assertEqual(t["trayectoria"], [1, 2, 3])
        self.assertTrue(t["se_cumple"])

    def test_ternario_join_ternario_trayectoria(self):
        t = jn.trayectoria_reparacion_secundaria(self.ntt, self.ctt)
        self.assertEqual(t["trayectoria"], [1, 2, 3])
        self.assertTrue(t["se_cumple"])

    def test_cubo_trayectoria(self):
        t = jn.trayectoria_reparacion_secundaria(self.n333, self.c333)
        self.assertEqual(t["trayectoria"], [1, 2, 3, 4])
        self.assertTrue(t["se_cumple"])

    def test_trayectoria_orden(self):
        t = jn.trayectoria_reparacion_secundaria(self.n333, self.c333)
        self.assertEqual(t["minimales"], [7, 56, 448])

    def test_trayectoria_longitud(self):
        t = jn.trayectoria_reparacion_secundaria(self.n33, self.c33)
        self.assertEqual(len(t["trayectoria"]), len(t["minimales"]) + 1)
        self.assertEqual(len(t["pasos"]), len(t["minimales"]))

    def test_trayectoria_extremos(self):
        t = jn.trayectoria_reparacion_secundaria(self.n33, self.c33)
        self.assertEqual(t["trayectoria"][0], t["dof_inicial"])
        self.assertEqual(t["trayectoria"][-1], t["dof_final"])

    def test_pasos_coherentes(self):
        t = jn.trayectoria_reparacion_secundaria(self.n333, self.c333)
        for paso in t["pasos"]:
            self.assertEqual(paso["betti_despues"], paso["betti_predicha"])
            self.assertEqual(paso["dof_despues"], paso["dof_predicho"])
            self.assertEqual(
                paso["delta_dof"],
                paso["dof_despues"] - paso["dof_antes"])


class PruebasFVectorDual(Base):
    def test_dual_c3(self):
        ley = jn.ley_f_vector_dual()
        self.assertTrue(ley["testigos"]["ciclo_3_frustrado"]["aplica"])
        self.assertEqual(
            ley["testigos"]["ciclo_3_frustrado"]["f_vector_dual"], [0, 0, 0])

    def test_dual_ternario(self):
        ley = jn.ley_f_vector_dual()
        self.assertEqual(
            ley["testigos"]["hipergrafo_ternario"]["f_vector_dual"],
            [0, 0, 0, 0])

    def test_dual_c3_pares(self):
        ley = jn.ley_f_vector_dual()
        pares = ley["testigos"]["ciclo_3_frustrado"]["pares"]
        self.assertEqual([p["suma"] for p in pares], [3, 3])

    def test_dual_dos_triangulos(self):
        ley = jn.ley_f_vector_dual()
        datos = ley["testigos"]["dos_triangulos"]
        self.assertTrue(datos["aplica"])
        self.assertTrue(datos["se_cumple"])

    def test_dual_c3_join_c3(self):
        ley = jn.ley_f_vector_dual()
        datos = ley["testigos"]["c3_join_c3"]
        self.assertEqual(datos["f_vector_dual"][0], 6)
        self.assertTrue(datos["se_cumple"])

    def test_dual_cubo(self):
        ley = jn.ley_f_vector_dual()
        datos = ley["testigos"]["c3_join_c3_join_c3"]
        self.assertTrue(datos["se_cumple"])

    def test_dual_par_identidad(self):
        ley = jn.ley_f_vector_dual()
        for nombre, datos in ley["testigos"].items():
            if not datos.get("aplica"):
                continue
            n = datos["vertices"]
            for par in datos["pares"]:
                self.assertLessEqual(par["j"], n - 2)
                self.assertEqual(par["suma"], par["combinar"], nombre)

    def test_dual_simplex_no_aplica(self):
        ley = jn.ley_f_vector_dual()
        self.assertFalse(ley["testigos"]["ciclo_4_consistente"]["aplica"])

    def test_dual_todas(self):
        self.assertTrue(jn.ley_f_vector_dual()["se_cumple"])


class PruebasLeyes(Base):
    def test_h21_etiqueta(self):
        self.assertEqual(jn.ley_kuneth_join()["nombre"], "H_UNI_21")

    def test_h21_cumple(self):
        self.assertTrue(jn.ley_kuneth_join()["se_cumple"])

    def test_h22_etiqueta(self):
        self.assertEqual(
            jn.ley_reparacion_secundaria()["nombre"], "H_UNI_22")

    def test_h22_cumple(self):
        self.assertTrue(jn.ley_reparacion_secundaria()["se_cumple"])

    def test_h23_etiqueta(self):
        self.assertEqual(jn.ley_f_vector_dual()["nombre"], "H_UNI_23")

    def test_h23_cumple(self):
        self.assertTrue(jn.ley_f_vector_dual()["se_cumple"])

    def test_h24_etiqueta(self):
        self.assertEqual(jn.ley_euler_join()["nombre"], "H_UNI_24")

    def test_h24_cumple(self):
        self.assertTrue(jn.ley_euler_join()["se_cumple"])

    def test_bloque_leyes_todas(self):
        self.assertTrue(self.bloque["leyes"]["todas"])

    def test_bloque_cuatro_leyes(self):
        for nombre in ("H_UNI_21", "H_UNI_22", "H_UNI_23", "H_UNI_24"):
            self.assertTrue(self.bloque["leyes"][nombre]["se_cumple"], nombre)

    def test_bloque_todas(self):
        self.assertTrue(self.bloque["todas"])

    def test_bloque_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"testigos", "trayectorias", "leyes", "todas", "limites",
             "lectura"})

    def test_bloque_seis_testigos(self):
        self.assertEqual(
            set(self.bloque["testigos"]),
            {"c3_join_c3", "c3_join_c4", "c3_join_ternario",
             "ternario_join_ternario", "c4_join_c4",
             "c3_join_c3_join_c3"})

    def test_bloque_ocho_trayectorias(self):
        self.assertEqual(
            set(self.bloque["trayectorias"]),
            {"ciclo_3_frustrado", "hipergrafo_ternario", "dos_triangulos",
             "c3_join_c3", "c3_join_c4", "c3_join_ternario",
             "ternario_join_ternario", "c3_join_c3_join_c3"})

    def test_bloque_limites(self):
        self.assertEqual(
            set(self.bloque["limites"]),
            {"dof_es_persistente", "reparacion_una_cara", "kunnet_sobre_Q",
             "f_vector_propio", "euler_join_no_vacio"})

    def test_bloque_lectura(self):
        self.assertIsInstance(self.bloque["lectura"], str)
        self.assertTrue(self.bloque["lectura"])

    def test_bloque_determinista(self):
        otro = jn.construir_joins()
        self.assertEqual(json_canonico(otro), json_canonico(self.bloque))

    def test_bloque_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_bloque_json_serializable(self):
        texto = json.dumps(self.bloque, sort_keys=True)
        self.assertEqual(json.loads(texto), self.bloque)


if __name__ == "__main__":
    unittest.main()
