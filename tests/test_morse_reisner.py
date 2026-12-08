"""Pruebas del ideal de Stanley-Reisner, Reisner y Morse discreto dual."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import alexander as ax  # noqa: E402
from puente_unificado import morse_reisner as mr  # noqa: E402
from puente_unificado import torsion as ts  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
)


TESTIGOS = {
    "ciclo_3_frustrado": 3,
    "ciclo_4_consistente": 4,
    "hipergrafo_ternario": 4,
    "dos_triangulos": 6,
    "c3_join_c3": 6,
    "c3_join_ternario": 7,
    "c3_join_c3_join_c3": 9,
    "rp2": 6,
}

H_VECTOR = {
    "ciclo_3_frustrado": [1, 1, 1],
    "ciclo_4_consistente": [1, 0, 0, 0, 0],
    "hipergrafo_ternario": [1, 1, 1, 1],
    "dos_triangulos": [1, 2, 3, 2, 1],
    "c3_join_c3": [1, 2, 3, 2, 1],
}

CRITICO = {
    "ciclo_3_frustrado": [1, 1, 0],
    "ciclo_4_consistente": [1, 0, 0, 0],
    "hipergrafo_ternario": [1, 0, 1, 0],
    "dos_triangulos": [1, 0, 0, 1, 0, 0],
    "c3_join_c3": [1, 0, 0, 1, 0, 0],
    "c3_join_ternario": [1, 0, 0, 0, 1, 0, 0],
    "c3_join_c3_join_c3": [1, 0, 0, 0, 0, 1, 0, 0, 0],
    "rp2": [1, 1, 1, 0, 0, 0],
}

FLAG = {
    "ciclo_3_frustrado": False,
    "ciclo_4_consistente": True,
    "hipergrafo_ternario": False,
    "dos_triangulos": False,
    "c3_join_c3": False,
    "c3_join_ternario": False,
    "c3_join_c3_join_c3": False,
    "rp2": False,
}

GENERADORES = {
    "ciclo_3_frustrado": 1,
    "ciclo_4_consistente": 0,
    "hipergrafo_ternario": 1,
    "dos_triangulos": 2,
    "c3_join_c3": 2,
    "c3_join_ternario": 2,
    "c3_join_c3_join_c3": 3,
    "rp2": 10,
}

BETTI_Q = {
    "ciclo_3_frustrado": [1, 1, 0],
    "ciclo_4_consistente": [1, 0, 0, 0],
    "hipergrafo_ternario": [1, 0, 1, 0],
    "dos_triangulos": [1, 0, 0, 1, 0, 0],
    "c3_join_c3": [1, 0, 0, 1, 0, 0],
    "c3_join_ternario": [1, 0, 0, 0, 1, 0, 0],
    "c3_join_c3_join_c3": [1, 0, 0, 0, 0, 1, 0, 0, 0],
    "rp2": [1, 0, 0, 0, 0, 0],
}


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.complejos = ts._complejos_torsion()
        cls.bloque = mr.construir_stanley_reisner()
        cls.ideales = cls.bloque["ideales"]
        cls.hilbert = cls.bloque["hilbert"]
        cls.reisner = cls.bloque["reisner"]
        cls.morse = cls.bloque["morse"]
        cls.dualidad = cls.bloque["dualidad"]
        cls.flag = cls.bloque["flag"]

    def morse_de(self, nombre):
        n, caras = self.complejos[nombre]
        return mr.morse_discreto_forman(caras, n)


class PruebasUtilidades(Base):
    def test_version(self):
        self.assertEqual(__version__, "0.22.0")

    def test_bits(self):
        self.assertEqual(mr._bits(0), 0)
        self.assertEqual(mr._bits(7), 3)
        self.assertEqual(mr._bits(56), 3)

    def test_signo(self):
        self.assertEqual([mr._signo(k) for k in range(4)], [1, -1, 1, -1])

    def test_binom_convenciones(self):
        self.assertEqual(mr._binom(-1, 0), 1)
        self.assertEqual(mr._binom(-1, 1), 0)
        self.assertEqual(mr._binom(3, -1), 0)
        self.assertEqual(mr._binom(3, 4), 0)
        self.assertEqual(mr._binom(6, 2), 15)

    def test_generadores_ciclo_3(self):
        n, caras = self.complejos["ciclo_3_frustrado"]
        self.assertEqual(mr.generadores_ideal(n, caras), [7])

    def test_generadores_simplex_vacio(self):
        n, caras = self.complejos["ciclo_4_consistente"]
        self.assertEqual(mr.generadores_ideal(n, caras), [])

    def test_generadores_rp2(self):
        n, caras = self.complejos["rp2"]
        generadores = mr.generadores_ideal(n, caras)
        self.assertEqual(len(generadores), 10)
        self.assertEqual(generadores, sorted(generadores))

    def test_ideal_ok(self):
        for nombre, (n, caras) in self.complejos.items():
            self.assertTrue(mr._ideal_ok(n, caras), nombre)
            self.assertTrue(all(M not in caras
                                for M in mr.generadores_ideal(n, caras)))

    def test_link_cara_vacia(self):
        n, caras = self.complejos["ciclo_3_frustrado"]
        self.assertEqual(mr._link(n, caras, 0), set(caras))

    def test_link_contiene_caras_disjuntas(self):
        n, caras = self.complejos["ciclo_3_frustrado"]
        link = mr._link(n, caras, 1)
        self.assertTrue(all((G & 1) == 0 for G in link))
        self.assertTrue(all((G | 1) in caras for G in link))

    def test_cache_reisner(self):
        n, caras = self.complejos["rp2"]
        self.assertIs(mr.auditar_reisner(n, caras),
                      mr.auditar_reisner(n, set(caras)))


class PruebasHilbert(Base):
    def test_ocho_testigos(self):
        self.assertEqual(set(self.hilbert), set(TESTIGOS))

    def test_vertices(self):
        for nombre, datos in self.hilbert.items():
            self.assertEqual(datos["vertices"], TESTIGOS[nombre], nombre)

    def test_truncamiento(self):
        for nombre, datos in self.hilbert.items():
            self.assertEqual(datos["N"], TESTIGOS[nombre] + 2, nombre)
            self.assertEqual(len(datos["grados"]), TESTIGOS[nombre] + 3)

    def test_identidad_todos(self):
        for nombre, datos in self.hilbert.items():
            self.assertTrue(datos["identidad_ok"], nombre)
            self.assertTrue(datos["se_cumple"], nombre)
            self.assertTrue(all(g["coincide"] for g in datos["grados"]),
                            nombre)

    def test_grado_cero(self):
        for nombre, datos in self.hilbert.items():
            self.assertEqual(datos["grados"][0]["grado"], 0, nombre)
            self.assertEqual(datos["grados"][0]["monomios"], 1, nombre)

    def test_h_vector_coincide_con_torsion(self):
        for nombre, (n, caras) in self.complejos.items():
            esperado = ts.h_vector_stanley_reisner(n, caras)["h"]
            self.assertEqual(self.hilbert[nombre]["h"], esperado, nombre)

    def test_h_vector_conocidos(self):
        for nombre, esperado in H_VECTOR.items():
            self.assertEqual(self.hilbert[nombre]["h"], esperado, nombre)

    def test_d_simplex(self):
        self.assertEqual(self.hilbert["ciclo_4_consistente"]["D"], 4)
        self.assertEqual(self.hilbert["ciclo_4_consistente"]["h"],
                         [1, 0, 0, 0, 0])

    def test_generadores_registrados(self):
        for nombre, datos in self.hilbert.items():
            self.assertEqual(len(datos["generadores"]), GENERADORES[nombre])

    def test_formula_explicita_ciclo_3(self):
        # h = (1,1,1), D = 2: dim(S/I)_j = 1 + C(j,1) + C(j-1,1).
        datos = self.hilbert["ciclo_3_frustrado"]
        for g in datos["grados"]:
            j = g["grado"]
            esperado = 1 if j == 0 else 3 * j
            self.assertEqual(g["formula"], esperado)
            self.assertEqual(g["monomios"], esperado)


class PruebasReisner(Base):
    def test_ocho_testigos(self):
        self.assertEqual(set(self.reisner), set(TESTIGOS))

    def test_cm_racional(self):
        for nombre, datos in self.reisner.items():
            self.assertTrue(datos["cm_Q"], nombre)

    def test_cm_f3(self):
        for nombre, datos in self.reisner.items():
            self.assertTrue(datos["cm_F3"], nombre)

    def test_cm_f2_salvo_rp2(self):
        for nombre, datos in self.reisner.items():
            self.assertEqual(datos["cm_F2"], nombre != "rp2", nombre)

    def test_rp2_fallo(self):
        datos = self.reisner["rp2"]
        self.assertFalse(datos["cm_F2"])
        self.assertTrue(datos["dependiente_del_cuerpo"])
        fallo = datos["primer_fallo"]
        self.assertEqual(fallo["campo"], "F_2")
        self.assertEqual(fallo["grado"], 1)
        self.assertEqual(fallo["betti"], 1)

    def test_dependencia_solo_rp2(self):
        for nombre, datos in self.reisner.items():
            self.assertEqual(datos["dependiente_del_cuerpo"],
                             nombre == "rp2", nombre)

    def test_links_contados(self):
        for nombre, datos in self.reisner.items():
            self.assertEqual(datos["campos"]["Q"]["links"],
                             len(self.complejos[nombre][1]), nombre)

    def test_flag_clasificacion(self):
        for nombre, datos in self.flag.items():
            self.assertEqual(datos["es_flag"], FLAG[nombre], nombre)

    def test_flag_equivalentcia_aridad(self):
        for nombre, datos in self.flag.items():
            self.assertEqual(datos["es_flag"],
                             datos["aridad_maxima"] <= 2, nombre)

    def test_simplex_flag_vacuidad(self):
        datos = self.flag["ciclo_4_consistente"]
        self.assertTrue(datos["es_flag"])
        self.assertEqual(datos["aridad_maxima"], 0)
        self.assertEqual(datos["generadores"], [])

    def test_poliadicos_no_flag(self):
        for nombre in ("ciclo_3_frustrado", "hipergrafo_ternario",
                       "dos_triangulos", "c3_join_c3",
                       "c3_join_ternario", "c3_join_c3_join_c3", "rp2"):
            self.assertFalse(self.flag[nombre]["es_flag"], nombre)
            self.assertGreaterEqual(self.flag[nombre]["aridad_maxima"], 3)

    def test_tamanos_generadores(self):
        for nombre, datos in self.ideales.items():
            self.assertEqual(datos["tamanos"],
                             [mr._bits(M) for M in datos["generadores"]])

    def test_se_cumple(self):
        for nombre, datos in self.reisner.items():
            self.assertTrue(datos["se_cumple"], nombre)


class PruebasMorse(Base):
    def test_ocho_testigos(self):
        self.assertEqual(set(self.morse), set(TESTIGOS))

    def test_emparejamiento_valido(self):
        for nombre, datos in self.morse.items():
            self.assertTrue(datos["emparejamiento_valido"], nombre)

    def test_aciclico(self):
        for nombre, datos in self.morse.items():
            self.assertTrue(datos["aciclico"], nombre)

    def test_vector_critico(self):
        for nombre, datos in self.morse.items():
            self.assertEqual(datos["vector_critico"], CRITICO[nombre], nombre)

    def test_identidad_euler(self):
        for nombre, datos in self.morse.items():
            self.assertEqual(datos["euler"], datos["euler_critico"], nombre)

    def test_desigualdades_morse(self):
        for nombre, datos in self.morse.items():
            for k, valor in enumerate(datos["vector_critico"]):
                self.assertGreaterEqual(valor, BETTI_Q[nombre][k],
                                        (nombre, k))

    def test_pares_y_celdas(self):
        for nombre, datos in self.morse.items():
            criticas = sum(datos["vector_critico"])
            self.assertEqual(datos["celdas"], datos["emparejadas"] + criticas)
            self.assertEqual(datos["pares"] * 2, datos["emparejadas"])
            self.assertEqual(len(datos["celdas_criticas"]), criticas)

    def test_celdas_criticas_no_vacias(self):
        for nombre, datos in self.morse.items():
            self.assertNotIn(0, datos["celdas_criticas"], nombre)

    def test_grados_criticos(self):
        for nombre, datos in self.morse.items():
            conteo = [0] * TESTIGOS[nombre]
            for cara in datos["celdas_criticas"]:
                conteo[mr._bits(cara) - 1] += 1
            self.assertEqual(conteo, datos["vector_critico"], nombre)

    def test_coincide_racional_salvo_rp2(self):
        for nombre, datos in self.morse.items():
            self.assertEqual(datos["coincide_Q"],
                             nombre != "rp2", nombre)

    def test_rp2_campo_f2(self):
        datos = self.morse["rp2"]
        self.assertFalse(datos["coincide_Q"])
        self.assertTrue(datos["coincide_F2"])
        self.assertEqual(datos["vector_critico"], [1, 1, 1, 0, 0, 0])

    def test_vector_reducido(self):
        for nombre, datos in self.morse.items():
            n = TESTIGOS[nombre]
            self.assertEqual(len(datos["vector_reducido"]), n + 1)
            self.assertEqual(datos["vector_reducido"][0], 0)
            self.assertEqual(datos["vector_reducido"][1],
                             datos["vector_critico"][0] - 1)
            self.assertEqual(datos["vector_reducido"][2:],
                             datos["vector_critico"][1:])

    def test_morse_ok(self):
        for nombre, datos in self.morse.items():
            self.assertTrue(datos["morse_ok"], nombre)
            self.assertTrue(datos["se_cumple"], nombre)

    def test_determinista(self):
        n, caras = self.complejos["hipergrafo_ternario"]
        otro = mr.morse_discreto_forman(caras, n)
        self.assertEqual(json_canonico(otro),
                         json_canonico(self.morse["hipergrafo_ternario"]))


class PruebasDualidad(Base):
    def test_ocho_testigos(self):
        self.assertEqual(set(self.dualidad), set(TESTIGOS))

    def test_aplicabilidad(self):
        for nombre, datos in self.dualidad.items():
            self.assertEqual(datos["aplica"],
                             nombre != "ciclo_4_consistente", nombre)

    def test_se_cumple(self):
        for nombre, datos in self.dualidad.items():
            self.assertTrue(datos["se_cumple"], nombre)

    def test_grados_comparados(self):
        for nombre, datos in self.dualidad.items():
            if not datos["aplica"]:
                continue
            self.assertTrue(all(g["se_cumple"] for g in datos["grados"]),
                            nombre)
            self.assertEqual(datos["vector_K"],
                             datos["vector_dual_desplazado"], nombre)

    def test_autodual_solo_rp2(self):
        for nombre, datos in self.dualidad.items():
            if datos["aplica"]:
                self.assertEqual(datos["autodual"], nombre == "rp2", nombre)

    def test_desplazamiento_ciclo_3(self):
        datos = self.dualidad["ciclo_3_frustrado"]
        self.assertEqual(datos["vector_K"], [0, 0, 1, 0])
        self.assertEqual(datos["vector_dual"], [1, 0, 0, 0])
        self.assertEqual(datos["vector_dual_desplazado"], [0, 0, 1, 0])

    def test_duales_calculados_de_forma_independiente(self):
        n, caras = self.complejos["dos_triangulos"]
        dual = ax._dual_alexander(n, caras)
        directo = mr.morse_discreto_forman(dual, n)
        self.assertEqual(
            directo["vector_reducido"],
            self.dualidad["dos_triangulos"]["vector_dual"])


class PruebasLeyes(Base):
    def test_cuatro_leyes(self):
        leyes = self.bloque["leyes"]
        for nombre in ("H_UNI_33", "H_UNI_34", "H_UNI_35", "H_UNI_36"):
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
            self.assertEqual(set(leyes[nombre]["testigos"]), set(TESTIGOS))

    def test_todas(self):
        self.assertTrue(self.bloque["leyes"]["todas"])
        self.assertTrue(self.bloque["todas"])

    def test_ley_hilbert(self):
        ley = self.bloque["leyes"]["H_UNI_33"]
        self.assertTrue(ley["se_cumple"])
        for nombre, datos in ley["testigos"].items():
            self.assertEqual(datos["grados_verificados"],
                             TESTIGOS[nombre] + 3, nombre)

    def test_ley_reisner(self):
        ley = self.bloque["leyes"]["H_UNI_34"]
        self.assertTrue(ley["patron_cuerpos_ok"])
        self.assertTrue(ley["patron_flag_ok"])
        self.assertTrue(ley["testigos"]["rp2"]["dependiente_del_cuerpo"])

    def test_ley_morse(self):
        ley = self.bloque["leyes"]["H_UNI_35"]
        self.assertTrue(ley["coincide_racional_salvo_rp2"])
        self.assertTrue(ley["vectores_esperados_ok"])
        self.assertTrue(ley["patron_campo_rp2_ok"])

    def test_ley_dualidad(self):
        ley = self.bloque["leyes"]["H_UNI_36"]
        self.assertTrue(ley["se_cumple"])
        self.assertTrue(ley["testigos"]["rp2"]["autodual"])

    def test_limites(self):
        limites = self.bloque["limites"]
        self.assertEqual(set(limites), {
            "hilbert_truncado", "reisner_cuerpos", "morse_sin_diferencial",
            "dualidad_vectores", "testigos_finitos"})
        self.assertTrue(all(isinstance(v, str) and v for v in limites.values()))

    def test_lectura(self):
        self.assertIsInstance(self.bloque["lectura"], str)
        self.assertIn("Stanley-Reisner", self.bloque["lectura"])


class PruebasIntegracion(Base):
    def test_sin_float(self):
        self.assertFalse(contiene_float(self.bloque))

    def test_sin_rutas_absolutas(self):
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_serializa(self):
        texto = json.dumps(self.bloque, sort_keys=True)
        self.assertIsInstance(texto, str)
        self.assertNotIn("/" + "Users/", texto)

    def test_determinista(self):
        otro = mr.construir_stanley_reisner()
        self.assertEqual(json_canonico(self.bloque), json_canonico(otro))

    def test_recibo_contiene_bloque(self):
        from puente_unificado.recibo import construir_recibo
        recibo = construir_recibo()
        self.assertIn("stanley_reisner_y_morse", recibo)
        self.assertEqual(recibo["version"], "0.22.0")
        self.assertTrue(recibo["stanley_reisner_y_morse"]["todas"])

    def test_verificador_estructura(self):
        from puente_unificado.recibo import construir_recibo
        from puente_unificado.verificador import verificar_estructura
        recibo = construir_recibo()
        resultado = verificar_estructura(recibo)
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("stanley_reisner_presente",
                          "stanley_reisner_leyes_todas",
                          "stanley_reisner_todas",
                          "H_UNI_33_se_cumple", "H_UNI_36_se_cumple"):
            self.assertIn(requerido, nombres)
        self.assertTrue(resultado["ok"])

    def test_mutacion_resellada_falla(self):
        from puente_unificado.cli import _mutar
        from puente_unificado.recibo import construir_recibo
        from puente_unificado.verificador import verificar
        recibo = construir_recibo()
        mutado = _mutar(recibo)
        self.assertNotEqual(mutado["sha256"], recibo["sha256"])
        resultado = verificar(mutado, recalcular=False)
        self.assertFalse(resultado["ok"])


if __name__ == "__main__":
    unittest.main()
