"""Pruebas del complejo de consistencia y de la torre de la obstruccion."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import complejo_consistencia as cc  # noqa: E402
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
        cls.c3 = cls.fam["ciclo_3_frustrado"]
        cls.c4 = cls.fam["ciclo_4_consistente"]
        cls.arbol = cls.fam["arbol_abierto"]
        cls.ternario = hipergrafo_ternario()
        cls.testigos = {
            "ciclo_3_frustrado": cls.c3,
            "ciclo_4_consistente": cls.c4,
            "arbol_abierto": cls.arbol,
            "hipergrafo_ternario": cls.ternario,
        }


class PruebasComplejo(Base):
    def test_version(self):
        self.assertEqual(__version__, "0.16.0")

    def test_complejo_c3_f_vector(self):
        comp = cc.complejo_de_consistencia(self.c3)
        self.assertEqual(comp["vertices"], 3)
        self.assertEqual(comp["f_vector"], [3, 3, 0])

    def test_complejo_c3_betti(self):
        comp = cc.complejo_de_consistencia(self.c3)
        self.assertEqual(comp["betti"], [1, 1, 0])

    def test_complejo_c3_no_simplex(self):
        comp = cc.complejo_de_consistencia(self.c3)
        self.assertFalse(comp["es_simplex_completo"])
        self.assertEqual(comp["mascara_inconsistente_minima"], 0b111)

    def test_complejo_c3_euler_cero(self):
        self.assertEqual(cc.complejo_de_consistencia(self.c3)["euler"], 0)

    def test_complejo_c3_dimension_1(self):
        self.assertEqual(cc.complejo_de_consistencia(self.c3)["dimension"], 1)

    def test_complejo_c4_simplex_completo(self):
        comp = cc.complejo_de_consistencia(self.c4)
        self.assertTrue(comp["es_simplex_completo"])
        self.assertEqual(comp["f_vector"], [4, 6, 4, 1])
        self.assertEqual(comp["betti"], [1, 0, 0, 0])

    def test_complejo_arbol_simplex_completo(self):
        comp = cc.complejo_de_consistencia(self.arbol)
        self.assertTrue(comp["es_simplex_completo"])
        self.assertEqual(comp["f_vector"], [3, 3, 1])

    def test_complejo_ternario_f_vector(self):
        comp = cc.complejo_de_consistencia(self.ternario)
        self.assertEqual(comp["f_vector"], [4, 6, 4, 0])

    def test_complejo_ternario_betti_esfera(self):
        comp = cc.complejo_de_consistencia(self.ternario)
        self.assertEqual(comp["betti"], [1, 0, 1, 0])
        self.assertFalse(comp["es_simplex_completo"])

    def test_caras_son_cerradas_hacia_abajo(self):
        for clave, instancia in self.testigos.items():
            comp = cc.complejo_de_consistencia(instancia)
            tabla = comp["tabla"]
            n = comp["vertices"]
            for S in range(1 << n):
                if tabla[S] != 1:
                    continue
                for v in range(n):
                    T = S & ~(1 << v)
                    self.assertEqual(tabla[T], 1, (clave, S, T))

    def test_tabla_guarda_n_entradas(self):
        for instancia in self.testigos.values():
            comp = cc.complejo_de_consistencia(instancia)
            self.assertEqual(len(comp["tabla"]), 1 << comp["vertices"])

    def test_complejo_determinista(self):
        a = cc.complejo_de_consistencia(self.c3)
        b = cc.complejo_de_consistencia(self.c3)
        self.assertEqual(json_canonico(a), json_canonico(b))


class PruebasMobius(Base):
    def test_identidad_en_los_cuatro_testigos(self):
        for clave, instancia in self.testigos.items():
            mob = cc.mobius_topologico(instancia)
            self.assertTrue(mob["coinciden"], clave)
            self.assertEqual(mob["fallos"], [], clave)

    def test_verifica_todas_las_coaliciones(self):
        for instancia in self.testigos.values():
            mob = cc.mobius_topologico(instancia)
            self.assertEqual(
                mob["verificados"], 1 << instancia.vertices)

    def test_dividendos_c3(self):
        mob = cc.mobius_topologico(self.c3)
        self.assertEqual(mob["dividendos"].get(0), 1)
        self.assertEqual(mob["dividendos"].get(0b111), -1)

    def test_dividendos_c4_constantes(self):
        mob = cc.mobius_topologico(self.c4)
        no_nulos = {S: v for S, v in mob["dividendos"].items() if v}
        self.assertEqual(no_nulos, {0: 1})

    def test_dividendos_ternario(self):
        mob = cc.mobius_topologico(self.ternario)
        self.assertEqual(mob["dividendos"].get(0), 1)
        self.assertEqual(mob["dividendos"].get(0b1111), -1)

    def test_dividendo_nulo_en_subconjuntos_propios(self):
        # Cuando solo falla el total, mu se anula en todo subconjunto
        # propio no vacio y el polinomio es 1 - t^n.
        mob = cc.mobius_topologico(self.c3)
        n = self.c3.vertices
        for S in range(1, (1 << n) - 1):
            self.assertEqual(mob["dividendos"].get(S, 0), 0, S)


class PruebasPolinomio(Base):
    def test_c3_binomio(self):
        pol = cc.polinomio_obstruccion(self.c3)
        self.assertEqual(pol["coeficientes"], [1, 0, 0, -1])
        self.assertEqual(pol["grado"], 3)
        self.assertEqual(pol["forma"], "binomio 1 - t^3")

    def test_c3_evaluacion_1_cero(self):
        self.assertEqual(cc.polinomio_obstruccion(self.c3)["evaluacion_1"], 0)

    def test_c3_derivada_1(self):
        self.assertEqual(cc.polinomio_obstruccion(self.c3)["derivada_1"], -3)

    def test_c4_constante(self):
        pol = cc.polinomio_obstruccion(self.c4)
        self.assertEqual(pol["coeficientes"], [1, 0, 0, 0, 0])
        self.assertEqual(pol["grado"], 0)
        self.assertEqual(pol["forma"], "constante 1")
        self.assertEqual(pol["evaluacion_1"], 1)

    def test_arbol_constante(self):
        pol = cc.polinomio_obstruccion(self.arbol)
        self.assertEqual(pol["coeficientes"], [1, 0, 0, 0])
        self.assertEqual(pol["evaluacion_1"], 1)

    def test_ternario_binomio(self):
        pol = cc.polinomio_obstruccion(self.ternario)
        self.assertEqual(pol["coeficientes"], [1, 0, 0, 0, -1])
        self.assertEqual(pol["grado"], 4)
        self.assertEqual(pol["forma"], "binomio 1 - t^4")

    def test_p_1_igual_a_juego_consistencia(self):
        from puente_unificado import juegos_kkt

        for instancia in self.testigos.values():
            juego = juegos_kkt.juego_consistencia(instancia)
            v_n = juego["tabla"][(1 << instancia.vertices) - 1]
            self.assertEqual(
                cc.polinomio_obstruccion(instancia)["evaluacion_1"], v_n)


class PruebasFiltracion(Base):
    def test_aridad_maxima(self):
        self.assertEqual(cc.filtracion_aridad(self.c3)["aridad_maxima"], 2)
        self.assertEqual(
            cc.filtracion_aridad(self.ternario)["aridad_maxima"], 3)

    def test_umbral_c3(self):
        fil = cc.filtracion_aridad(self.c3)
        self.assertEqual(fil["umbral"], 2)
        self.assertEqual([e["global_consistente"] for e in fil["etapas"]],
                         [True, True, False])

    def test_umbral_ternario(self):
        fil = cc.filtracion_aridad(self.ternario)
        self.assertEqual(fil["umbral"], 3)
        self.assertEqual([e["global_consistente"] for e in fil["etapas"]],
                         [True, True, True, False])

    def test_sin_umbral_en_consistentes(self):
        for instancia in (self.c4, self.arbol):
            self.assertIsNone(cc.filtracion_aridad(instancia)["umbral"])

    def test_etapas_monotonas(self):
        for instancia in self.testigos.values():
            fil = cc.filtracion_aridad(instancia)
            valores = [e["global_consistente"] for e in fil["etapas"]]
            for antes, despues in zip(valores, valores[1:]):
                self.assertFalse(antes is False and despues is True)


class PruebasTorre(Base):
    def test_obstruccion_y_orden(self):
        esperado = {
            "ciclo_3_frustrado": (True, 3),
            "ciclo_4_consistente": (False, 0),
            "arbol_abierto": (False, 0),
            "hipergrafo_ternario": (True, 4),
        }
        for clave, instancia in self.testigos.items():
            t = cc.torre(instancia)
            self.assertEqual((t["obstruccion"], t["orden"]), esperado[clave])

    def test_dof_se_conserva(self):
        for instancia in self.testigos.values():
            t = cc.torre(instancia)
            dof = t["algebraico"]["dof"] + t["topologico"]["dof"]
            self.assertEqual(dof, 1)

    def test_dof_topologico_solo_si_obstruido(self):
        for instancia in self.testigos.values():
            t = cc.torre(instancia)
            self.assertEqual(
                t["topologico"]["dof"] == 1, t["obstruccion"])

    def test_c3_esfera_s1(self):
        t = cc.torre(self.c3)
        self.assertTrue(t["topologico"]["es_esfera"])
        self.assertEqual(t["topologico"]["grado_homologico"], 1)
        self.assertEqual(t["topologico"]["betti"], [1, 1, 0])

    def test_ternario_esfera_s2(self):
        t = cc.torre(self.ternario)
        self.assertTrue(t["topologico"]["es_esfera"])
        self.assertEqual(t["topologico"]["grado_homologico"], 2)
        self.assertEqual(t["topologico"]["betti"], [1, 0, 1, 0])

    def test_consistentes_contratiles(self):
        for instancia in (self.c4, self.arbol):
            t = cc.torre(instancia)
            self.assertTrue(t["topologico"]["es_simplex_completo"])
            self.assertFalse(t["topologico"]["es_esfera"])
            self.assertIsNone(t["topologico"]["grado_homologico"])

    def test_delta_es_torsion_menos_uno(self):
        for instancia in self.testigos.values():
            arit = cc.torre(instancia)["aritmetico"]
            self.assertEqual(
                arit["delta_global"], arit["orden_torsion"] - 1)

    def test_torsion_positiva_solo_si_obstruido(self):
        for instancia in self.testigos.values():
            t = cc.torre(instancia)
            self.assertEqual(
                t["aritmetico"]["orden_torsion"] > 1, t["obstruccion"])

    def test_orden_igual_umbral_mas_uno(self):
        for instancia in self.testigos.values():
            t = cc.torre(instancia)
            if t["obstruccion"]:
                self.assertEqual(t["orden"], t["umbral_aridad"] + 1)
            else:
                self.assertIsNone(t["umbral_aridad"])

    def test_torre_determinista(self):
        a = cc.torre(self.ternario)
        b = cc.torre(self.ternario)
        self.assertEqual(json_canonico(a), json_canonico(b))


class PruebasLeyes(Base):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.torre = cc.construir_torre()

    def test_todas_las_leyes(self):
        self.assertTrue(self.torre["leyes"]["todas"])

    def test_ocho_a_doce_presentes(self):
        for nombre in ("H_UNI_8", "H_UNI_9", "H_UNI_10", "H_UNI_11",
                       "H_UNI_12"):
            ley = self.torre["leyes"][nombre]
            self.assertEqual(ley["nombre"], nombre)
            self.assertTrue(ley["se_cumple"], nombre)

    def test_cuatro_testigos(self):
        self.assertEqual(
            set(self.torre["testigos"]),
            {"ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
             "hipergrafo_ternario"},
        )

    def test_ley_mobius_tiene_fallos_vacios(self):
        for clave, datos in self.torre["leyes"]["H_UNI_8"][
                "testigos"].items():
            self.assertTrue(datos["coinciden"], clave)
            self.assertEqual(datos["fallos"], [], clave)

    def test_ley_polinomio_evaluacion(self):
        for clave, datos in self.torre["leyes"]["H_UNI_9"][
                "testigos"].items():
            self.assertIn(datos["evaluacion_1"], (0, 1), clave)
            self.assertTrue(datos["se_cumple"], clave)

    def test_ley_esfera_y_contratil(self):
        testigos = self.torre["leyes"]["H_UNI_10"]["testigos"]
        self.assertEqual(testigos["ciclo_3_frustrado"]["forma"], "esfera S^1")
        self.assertEqual(
            testigos["hipergrafo_ternario"]["forma"], "esfera S^2")
        self.assertEqual(
            testigos["ciclo_4_consistente"]["forma"], "contratil")

    def test_ley_progresion(self):
        testigos = self.torre["leyes"]["H_UNI_11"]["testigos"]
        self.assertEqual(testigos["ciclo_3_frustrado"]["umbral"], 2)
        self.assertEqual(testigos["hipergrafo_ternario"]["umbral"], 3)
        self.assertIsNone(testigos["arbol_abierto"]["umbral"])

    def test_ley_conservacion(self):
        for clave, datos in self.torre["leyes"]["H_UNI_12"][
                "testigos"].items():
            self.assertEqual(datos["suma"], 1, clave)
            self.assertTrue(datos["se_cumple"], clave)


class PruebasPureza(Base):
    def test_torre_sin_float(self):
        self.assertFalse(contiene_float(cc.construir_torre()))

    def test_torre_sin_rutas(self):
        self.assertFalse(contiene_ruta_absoluta(cc.construir_torre()))

    def test_torre_json_canonico_repetible(self):
        a = cc.construir_torre()
        b = cc.construir_torre()
        self.assertEqual(json_canonico(a), json_canonico(b))

    def test_solo_enteros_en_polinomio_y_betti(self):
        for instancia in self.testigos.values():
            t = cc.torre(instancia)
            for c in t["polinomio"]["coeficientes"]:
                self.assertIsInstance(c, int)
            for b in t["topologico"]["betti"]:
                self.assertIsInstance(b, int)


class PruebasCompatibilidad(Base):
    def test_v010_intacto(self):
        from puente_unificado.recibo import construir_recibo

        recibo = construir_recibo()
        self.assertEqual(
            sorted(recibo["instancias"]),
            ["arbol_abierto", "ciclo_3_frustrado", "ciclo_4_consistente"],
        )
        c3 = recibo["instancias"]["ciclo_3_frustrado"]["lentes"][
            "frontera_entera"]
        self.assertEqual(c3["invariantes_smith"], [1, 1, 2])
        self.assertEqual(c3["delta_global"], 1)

    def test_v020_intacto(self):
        from puente_unificado.recibo import construir_recibo

        recibo = construir_recibo()
        orden = recibo["orden_superior"]
        self.assertEqual(set(orden), {"rp2", "borromeo", "ternario", "leyes"})
        for nombre in ("H_UNI_5", "H_UNI_6", "H_UNI_7"):
            self.assertTrue(orden["leyes"][nombre]["se_cumple"])

    def test_torre_en_el_recibo(self):
        from puente_unificado.recibo import construir_recibo

        recibo = construir_recibo()
        self.assertEqual(
            recibo["torre_obstruccion"], json.loads(
                json_canonico(cc.construir_torre())))

    def test_recibo_verifica(self):
        from puente_unificado.recibo import construir_recibo
        from puente_unificado.verificador import verificar

        self.assertTrue(verificar(construir_recibo())["ok"])


if __name__ == "__main__":
    unittest.main()
