"""Pruebas de homologia entera, h-vector y dualidad de Alexander (v0.7.0)."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado import alexander as ax  # noqa: E402
from puente_unificado import torsion as ts  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
)


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.complejos = ts._complejos_torsion()
        cls.n3, cls.c3 = cls.complejos["ciclo_3_frustrado"]
        cls.n4, cls.c4 = cls.complejos["ciclo_4_consistente"]
        cls.nt, cls.tern = cls.complejos["hipergrafo_ternario"]
        cls.nd, cls.dos = cls.complejos["dos_triangulos"]
        cls.n33, cls.c33 = cls.complejos["c3_join_c3"]
        cls.n3t, cls.c3t = cls.complejos["c3_join_ternario"]
        cls.n333, cls.c333 = cls.complejos["c3_join_c3_join_c3"]
        cls.nr, cls.rp2 = cls.complejos["rp2"]
        cls.bloque = ts.construir_torsion()

    def hom(self, nombre):
        n, caras = self.complejos[nombre]
        return ts.homologia_entera_smith(n, caras)

    def hv(self, nombre):
        n, caras = self.complejos[nombre]
        return ts.h_vector_stanley_reisner(n, caras)


class PruebasUtilidades(Base):
    def test_version(self):
        self.assertEqual(__version__, "0.12.0")

    def test_bits(self):
        self.assertEqual(ts._bits(0), 0)
        self.assertEqual(ts._bits(1), 1)
        self.assertEqual(ts._bits(7), 3)
        self.assertEqual(ts._bits(1 << 20), 1)

    def test_signo(self):
        self.assertEqual(ts._signo(0), 1)
        self.assertEqual(ts._signo(1), -1)
        self.assertEqual(ts._signo(2), 1)
        self.assertEqual(ts._signo(3), -1)

    def test_smith_identidad(self):
        datos = ts._smith_entero([[1, 0], [0, 1]])
        self.assertEqual(datos["rango"], 2)
        self.assertEqual(datos["factores"], [])
        self.assertTrue(datos["divisibilidad"])

    def test_smith_factores_no_triviales(self):
        datos = ts._smith_entero([[2, 0], [0, 6]])
        self.assertEqual(datos["rango"], 2)
        self.assertEqual(datos["factores"], [2, 6])
        self.assertTrue(datos["divisibilidad"])

    def test_smith_divisibilidad(self):
        datos = ts._smith_entero([[2, 0], [0, 3]])
        self.assertEqual(datos["factores"], [6])
        self.assertTrue(datos["divisibilidad"])

    def test_smith_cero_columnas(self):
        datos = ts._smith_entero([[], [], []])
        self.assertEqual(datos["rango"], 0)
        self.assertEqual(datos["factores"], [])

    def test_matriz_frontera_dimensiones(self):
        A, sup, inf, indice = ts._matriz_frontera(self.n3, self.c3, 1)
        self.assertEqual(len(A), 3)
        self.assertEqual(len(A[0]), 3)
        self.assertEqual(len(sup), 3)
        self.assertEqual(len(inf), 3)
        self.assertEqual(len(indice), 3)

    def test_matriz_frontera_d2_sin_caras(self):
        A, sup, inf, indice = ts._matriz_frontera(self.n3, self.c3, 2)
        self.assertEqual(len(A), 3)
        self.assertEqual(len(A[0]), 0)
        self.assertEqual(sup, [])
        self.assertEqual(len(inf), 3)

    def test_matriz_frontera_cuadrado_nulo(self):
        c3 = self.c3
        A1, _, _, _ = ts._matriz_frontera(self.n3, c3, 1)
        A2, _, inf2, _ = ts._matriz_frontera(self.n3, c3, 2)
        producto = [
            [sum(A1[i][k] * A2[k][j] for k in range(len(A2)))
             for j in range(len(A2[0]) if A2 else 0)]
            for i in range(len(A1))
        ]
        for fila in producto:
            self.assertEqual(fila, [])

    def test_cache_homologia_consistente(self):
        n, caras = self.n3, self.c3
        primera = ts.homologia_entera_smith(n, caras)
        segunda = ts.homologia_entera_smith(n, caras)
        self.assertIs(primera, segunda)


class PruebasHomologia(Base):
    def test_homologia_c3_betti(self):
        self.assertEqual(self.hom("ciclo_3_frustrado")["betti_reducida"],
                         [0, 0, 1, 0])

    def test_homologia_c3_torsion_trivial(self):
        self.assertEqual(self.hom("ciclo_3_frustrado")["torsion"],
                         [[], [], [], []])

    def test_homologia_c4_contractil(self):
        self.assertEqual(self.hom("ciclo_4_consistente")["betti_reducida"],
                         [0, 0, 0, 0, 0])

    def test_homologia_ternario_betti(self):
        self.assertEqual(self.hom("hipergrafo_ternario")["betti_reducida"],
                         [0, 0, 0, 1, 0])

    def test_homologia_dos_triangulos_betti(self):
        self.assertEqual(self.hom("dos_triangulos")["betti_reducida"],
                         [0, 0, 0, 0, 1, 0, 0])

    def test_homologia_c3_c3_betti(self):
        self.assertEqual(self.hom("c3_join_c3")["betti_reducida"],
                         [0, 0, 0, 0, 1, 0, 0])

    def test_homologia_c3_ternario_betti(self):
        self.assertEqual(self.hom("c3_join_ternario")["betti_reducida"],
                         [0, 0, 0, 0, 0, 1, 0, 0])

    def test_homologia_c3_c3_c3_betti(self):
        self.assertEqual(self.hom("c3_join_c3_join_c3")["betti_reducida"],
                         [0, 0, 0, 0, 0, 0, 1, 0, 0, 0])

    def test_homologia_rp2_betti_nulo(self):
        self.assertEqual(self.hom("rp2")["betti_reducida"], [0] * 7)

    def test_homologia_rp2_torsion_z2(self):
        self.assertEqual(self.hom("rp2")["torsion"],
                         [[], [], [2], [], [], [], []])

    def test_homologia_rp2_smith(self):
        datos = self.hom("rp2")
        self.assertTrue(datos["smith_ok"])
        self.assertTrue(datos["euler_ok"])

    def test_homologia_rp2_divisibilidad(self):
        self.assertTrue(self.hom("rp2")["divisibilidad"])

    def test_homologia_torsion_indexada_por_grado(self):
        datos = self.hom("rp2")
        self.assertEqual(datos["torsion"][2], [2])
        self.assertEqual(datos["grupos"][2]["grado"], 1)
        self.assertEqual(datos["grupos"][2]["torsion"], [2])

    def test_homologia_grupos_longitud(self):
        datos = self.hom("rp2")
        self.assertEqual(len(datos["grupos"]), datos["vertices"] + 1)

    def test_homologia_rangos_longitud(self):
        datos = self.hom("rp2")
        self.assertEqual(len(datos["rangos_frontera"]), datos["vertices"])

    def test_homologia_euler_betti(self):
        for nombre in self.complejos:
            datos = self.hom(nombre)
            self.assertEqual(datos["euler_betti"], datos["euler_reducida"],
                             nombre)

    def test_homologia_solo_rp2_tiene_torsion(self):
        con_torsion = [nombre for nombre in self.complejos
                       if any(self.hom(nombre)["torsion"])]
        self.assertEqual(con_torsion, ["rp2"])

    def test_homologia_se_cumple_todos(self):
        for nombre in self.complejos:
            self.assertTrue(self.hom(nombre)["se_cumple"], nombre)

    def test_homologia_betti_coincide_con_alexander(self):
        for nombre, (n, caras) in self.complejos.items():
            self.assertEqual(self.hom(nombre)["betti_reducida"],
                             ax._betti_reducida(n, caras), nombre)

    def test_homologia_analisis_completo(self):
        datos = ts.analizar_homologia("rp2", self.nr, self.rp2)
        self.assertEqual(datos["clave"], "rp2")
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(datos["torsion_no_trivial"],
                         [{"grado": 1, "factores": [2]}])


class PruebasHVector(Base):
    def test_h_vector_c3(self):
        self.assertEqual(self.hv("ciclo_3_frustrado")["h"], [1, 1, 1])

    def test_h_vector_ternario(self):
        self.assertEqual(self.hv("hipergrafo_ternario")["h"], [1, 1, 1, 1])

    def test_h_vector_c4(self):
        self.assertEqual(self.hv("ciclo_4_consistente")["h"],
                         [1, 0, 0, 0, 0])

    def test_h_vector_rp2(self):
        self.assertEqual(self.hv("rp2")["h"], [1, 3, 6, 0])

    def test_h_vector_c3_c3(self):
        self.assertEqual(self.hv("c3_join_c3")["h"], [1, 2, 3, 2, 1])

    def test_h_vector_c3_c3_c3(self):
        self.assertEqual(self.hv("c3_join_c3_join_c3")["h"],
                         [1, 3, 6, 7, 6, 3, 1])

    def test_h_vector_dimension(self):
        for nombre in self.complejos:
            datos = self.hv(nombre)
            self.assertEqual(datos["D"], datos["dimension"] + 1, nombre)

    def test_h_vector_suma_igual_f_dim(self):
        for nombre in self.complejos:
            datos = self.hv(nombre)
            self.assertTrue(datos["suma_ok"], nombre)
            self.assertEqual(datos["suma"], datos["f_dim"], nombre)

    def test_h_vector_inversion(self):
        for nombre in self.complejos:
            self.assertTrue(self.hv(nombre)["inversion_ok"], nombre)

    def test_h_vector_evaluacion(self):
        for nombre in self.complejos:
            datos = self.hv(nombre)
            self.assertTrue(datos["evaluacion_ok"], nombre)
            self.assertEqual(datos["evaluacion_menos_uno"],
                             datos["evaluacion_f"], nombre)

    def test_h_vector_rp2_evaluacion_cuatro(self):
        datos = self.hv("rp2")
        self.assertEqual(datos["evaluacion_menos_uno"], 4)

    def test_h_vector_simetria_esferas(self):
        for nombre in ("ciclo_3_frustrado", "hipergrafo_ternario",
                       "dos_triangulos", "c3_join_c3", "c3_join_ternario",
                       "c3_join_c3_join_c3"):
            self.assertTrue(self.hv(nombre)["simetria"], nombre)

    def test_h_vector_rp2_rompe_simetria(self):
        self.assertFalse(self.hv("rp2")["simetria"])

    def test_h_vector_c4_rompe_simetria(self):
        self.assertFalse(self.hv("ciclo_4_consistente")["simetria"])

    def test_h_vector_f_extendida_empieza_en_uno(self):
        for nombre in self.complejos:
            self.assertEqual(self.hv(nombre)["f_extendida"][0], 1, nombre)

    def test_h_vector_se_cumple(self):
        for nombre in self.complejos:
            self.assertTrue(self.hv(nombre)["se_cumple"], nombre)


class PruebasOrdenClase(Base):
    def test_orden_c3_infinito(self):
        clase = ts.orden_clase(self.n3, self.c3, (1 << self.n3) - 1)
        self.assertIsNone(clase["orden"])
        self.assertFalse(clase["finita"])
        self.assertFalse(clase["es_frontera"])

    def test_orden_rp2_dos(self):
        minimales = sorted(ts.ax._minimales_no_caras(self.nr, self.rp2),
                           key=lambda S: (ts._bits(S), S))
        clase = ts.orden_clase(self.nr, self.rp2, minimales[0])
        self.assertEqual(clase["orden"], 2)
        self.assertTrue(clase["finita"])

    def test_orden_dos_triangulos_nulo(self):
        minimales = sorted(ts.ax._minimales_no_caras(self.nd, self.dos),
                           key=lambda S: (ts._bits(S), S))
        clase = ts.orden_clase(self.nd, self.dos, minimales[0])
        self.assertEqual(clase["orden"], 1)
        self.assertTrue(clase["es_frontera"])

    def test_orden_cara_pequena(self):
        clase = ts.orden_clase(self.n3, self.c3, 1)
        self.assertEqual(clase["orden"], 1)
        self.assertEqual(clase["tamano"], 1)

    def test_regimen_etiquetas(self):
        self.assertEqual(ts._regimen(1, 1), "vertice")
        self.assertEqual(ts._regimen(3, 1), "frontera_nula")
        self.assertEqual(ts._regimen(3, None), "orden_infinito")
        self.assertEqual(ts._regimen(3, 2), "torsion_finita")

    def test_frontera_de_cara_triangulo(self):
        n, caras = 3, {0, 1, 2, 4, 3, 5, 6, 7}
        _, _, inferiores, indice = ts._matriz_frontera(n, caras, 2)
        y = ts._frontera_de_cara(n, 7, indice)
        self.assertEqual(y, [1, -1, 1])


class PruebasMayerVietoris(Base):
    def test_mayer_vietoris_todos(self):
        for nombre, (n, caras) in self.complejos.items():
            datos = ts.auditar_mayer_vietoris_reparacion(n, caras)
            self.assertTrue(datos["se_cumple"], nombre)

    def test_mayer_vietoris_c4_sin_pasos(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.n4, self.c4)
        self.assertEqual(datos["pasos"], [])

    def test_mayer_vietoris_c3_un_paso(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.n3, self.c3)
        self.assertEqual(len(datos["pasos"]), 1)

    def test_mayer_vietoris_c3_regimen_infinito(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.n3, self.c3)
        paso = datos["pasos"][0]
        self.assertEqual(paso["regimen"], "orden_infinito")
        self.assertIsNone(paso["orden_clase"])

    def test_mayer_vietoris_c3_mata_betti_uno(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.n3, self.c3)
        paso = datos["pasos"][0]
        self.assertEqual(paso["betti_antes"], [0, 0, 1, 0])
        self.assertEqual(paso["betti_despues"], [0, 0, 0, 0])

    def test_mayer_vietoris_rp2_pasos(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.nr, self.rp2)
        self.assertEqual(len(datos["pasos"]), 10)

    def test_mayer_vietoris_rp2_primer_regimen(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.nr, self.rp2)
        paso = datos["pasos"][0]
        self.assertEqual(paso["regimen"], "torsion_finita")
        self.assertEqual(paso["orden_clase"], 2)

    def test_mayer_vietoris_rp2_mata_z2(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.nr, self.rp2)
        paso = datos["pasos"][0]
        self.assertEqual(paso["torsion_antes"][2], [2])
        self.assertEqual(paso["torsion_despues"][2], [])

    def test_mayer_vietoris_rp2_crea_betti_dos(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.nr, self.rp2)
        paso = datos["pasos"][0]
        self.assertEqual(paso["betti_antes"], [0] * 7)
        self.assertEqual(paso["betti_despues"][3], 1)

    def test_mayer_vietoris_rp2_final_sin_torsion(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.nr, self.rp2)
        self.assertEqual(datos["torsion_final"],
                         [[], [], [], [], [], [], []])

    def test_mayer_vietoris_rp2_final_dos_esqueleto(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.nr, self.rp2)
        self.assertEqual(datos["betti_final"], [0, 0, 0, 10, 0, 0, 0])

    def test_mayer_vietoris_pasos_locales(self):
        for nombre, (n, caras) in self.complejos.items():
            datos = ts.auditar_mayer_vietoris_reparacion(n, caras)
            for paso in datos["pasos"]:
                self.assertEqual(paso["betti_despues"],
                                 paso["betti_predicha"], nombre)
                self.assertEqual(paso["torsion_despues"],
                                 paso["torsion_predicha"], nombre)

    def test_mayer_vietoris_dos_triangulos_frontera_nula(self):
        datos = ts.auditar_mayer_vietoris_reparacion(self.nd, self.dos)
        self.assertTrue(datos["pasos"])
        self.assertTrue(all(p["regimen"] == "frontera_nula"
                            for p in datos["pasos"]))


class PruebasDualidadEntera(Base):
    def test_dualidad_rp2(self):
        datos = ts.analizar_dualidad_entera("rp2", self.nr, self.rp2)
        self.assertTrue(datos["se_cumple"])

    def test_dualidad_rp2_autodual(self):
        datos = ts.analizar_dualidad_entera("rp2", self.nr, self.rp2)
        self.assertTrue(datos["autodual"])

    def test_dualidad_rp2_betti(self):
        datos = ts.analizar_dualidad_entera("rp2", self.nr, self.rp2)
        self.assertTrue(datos["betti_ok"])

    def test_dualidad_rp2_torsion(self):
        datos = ts.analizar_dualidad_entera("rp2", self.nr, self.rp2)
        self.assertTrue(datos["torsion_ok"])

    def test_dualidad_rp2_torsion_corrimiento(self):
        datos = ts.analizar_dualidad_entera("rp2", self.nr, self.rp2)
        par = next(p for p in datos["pares"] if p["grado"] == 1)
        self.assertEqual(par["grado_torsion"], self.nr - 4 - 1)

    def test_dualidad_c3(self):
        datos = ts.analizar_dualidad_entera(
            "ciclo_3_frustrado", self.n3, self.c3)
        self.assertTrue(datos["se_cumple"])
        self.assertTrue(datos["betti_ok"])
        self.assertTrue(datos["torsion_ok"])

    def test_dualidad_c4_no_aplica(self):
        datos = ts.analizar_dualidad_entera(
            "ciclo_4_consistente", self.n4, self.c4)
        self.assertFalse(datos["aplica"])
        self.assertTrue(datos["se_cumple"])

    def test_dualidad_todos(self):
        for nombre, (n, caras) in self.complejos.items():
            datos = ts.analizar_dualidad_entera(nombre, n, caras)
            self.assertTrue(datos["se_cumple"], nombre)

    def test_dualidad_pares_longitud(self):
        datos = ts.analizar_dualidad_entera("rp2", self.nr, self.rp2)
        self.assertEqual(len(datos["pares"]), self.nr + 1)

    def test_dualidad_betti_corrimiento(self):
        datos = ts.analizar_dualidad_entera("rp2", self.nr, self.rp2)
        for par in datos["pares"]:
            self.assertEqual(par["grado_betti"],
                             self.nr - 3 - par["grado"])


class PruebasBloque(Base):
    def test_bloque_testigos(self):
        self.assertEqual(len(self.bloque["testigos"]), 8)

    def test_bloque_reparaciones(self):
        self.assertEqual(len(self.bloque["reparaciones"]), 8)

    def test_bloque_dualidad(self):
        self.assertEqual(len(self.bloque["dualidad"]), 8)

    def test_ley_25(self):
        self.assertTrue(self.bloque["leyes"]["H_UNI_25"]["se_cumple"])

    def test_ley_26(self):
        self.assertTrue(self.bloque["leyes"]["H_UNI_26"]["se_cumple"])

    def test_ley_27(self):
        self.assertTrue(self.bloque["leyes"]["H_UNI_27"]["se_cumple"])

    def test_ley_28(self):
        self.assertTrue(self.bloque["leyes"]["H_UNI_28"]["se_cumple"])

    def test_leyes_todas(self):
        leyes = self.bloque["leyes"]
        self.assertTrue(leyes["todas"])
        for nombre in ("H_UNI_25", "H_UNI_26", "H_UNI_27", "H_UNI_28"):
            self.assertEqual(leyes[nombre]["nombre"], nombre)

    def test_bloque_todas(self):
        self.assertTrue(self.bloque["todas"])

    def test_bloque_limites(self):
        limites = self.bloque["limites"]
        self.assertEqual(len(limites), 6)
        for clave in ("torsion_de_smith", "h_vector_convencion",
                      "dehn_sommerville", "dos_corrimientos",
                      "reparacion_una_cara", "testigos_finitos"):
            self.assertIn(clave, limites)

    def test_bloque_contraejemplo_euler(self):
        contra = self.bloque["leyes"]["H_UNI_26"]["contraejemplo_euler"]
        self.assertEqual(contra["h_vector"], [1, 3, 6, 0])
        self.assertEqual(contra["evaluacion_menos_uno"], 4)
        self.assertTrue(contra["identidad_ingenua_falsa"])

    def test_bloque_determinista(self):
        otro = ts.construir_torsion()
        self.assertEqual(json_canonico(otro), json_canonico(self.bloque))

    def test_bloque_sin_float(self):
        self.assertFalse(contiene_float(self.bloque))

    def test_bloque_sin_rutas(self):
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_bloque_serializa_canonico(self):
        texto = json_canonico(self.bloque)
        self.assertEqual(json.loads(texto), self.bloque)

    def test_bloque_lectura(self):
        self.assertIsInstance(self.bloque["lectura"], str)
        self.assertGreater(len(self.bloque["lectura"]), 100)


if __name__ == "__main__":
    unittest.main()
