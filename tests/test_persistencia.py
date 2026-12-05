"""Pruebas de la persistencia exacta de la filtracion de consistencia."""

import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import persistencia as per  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
)
from puente_unificado.sistema import (  # noqa: E402
    Hipergrafo,
    familia,
    hipergrafo_ternario,
)


def dos_triangulos():
    """``dDelta^2 * dDelta^2 = S^3``: contraste no uniforme (v0.3.0 doc)."""
    return Hipergrafo(
        clave="dos_triangulos",
        vertices=6,
        aristas=((0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)),
        descripcion="union disjunta de dos ciclos C3 frustrados",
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


class PruebasDiagrama(Base):
    def test_c3_finitas_y_esenciales(self):
        d = per.diagrama_persistencia(self.c3)
        self.assertEqual(d["finitas_por_grado"], [2, 0, 0])
        self.assertEqual(d["esenciales_por_grado"], [1, 1, 0])
        self.assertEqual(d["max_muerte_finita"], 2)
        self.assertEqual(d["grado_obstruccion"], 1)
        self.assertEqual(d["nacimiento_obstruccion"], 2)
        self.assertEqual(d["dof_topologico"], 1)
        self.assertEqual(d["orden_persistente"], 3)

    def test_c4_solo_esencial_en_grado_cero(self):
        d = per.diagrama_persistencia(self.c4)
        self.assertEqual(d["finitas_por_grado"], [3, 3, 1, 0])
        self.assertEqual(d["esenciales_por_grado"], [1, 0, 0, 0])
        self.assertEqual(d["dof_topologico"], 0)
        self.assertEqual(d["orden_persistente"], 0)
        self.assertIsNone(d["grado_obstruccion"])
        self.assertIsNone(d["nacimiento_obstruccion"])

    def test_arbol_solo_esencial_en_grado_cero(self):
        d = per.diagrama_persistencia(self.arbol)
        self.assertEqual(d["finitas_por_grado"], [2, 1, 0])
        self.assertEqual(d["esenciales_por_grado"], [1, 0, 0])
        self.assertEqual(d["orden_persistente"], 0)

    def test_ternario_dos_esenciales(self):
        d = per.diagrama_persistencia(self.ternario)
        self.assertEqual(d["finitas_por_grado"], [3, 3, 0, 0])
        self.assertEqual(d["esenciales_por_grado"], [1, 0, 1, 0])
        self.assertEqual(d["grado_obstruccion"], 2)
        self.assertEqual(d["nacimiento_obstruccion"], 3)
        self.assertEqual(d["orden_persistente"], 4)

    def test_finitas_viven_un_paso(self):
        # En la filtracion por tamano, toda barra finita de grado i nace en
        # i+1 y muere en i+2.
        for instancia in self.testigos.values():
            d = per.diagrama_persistencia(instancia)
            for barra in d["barras"]:
                if barra["tipo"] == "finita":
                    self.assertEqual(barra["nacimiento"], barra["grado"] + 1)
                    self.assertEqual(barra["muerte"], barra["grado"] + 2)

    def test_esenciales_no_mueren(self):
        for instancia in self.testigos.values():
            d = per.diagrama_persistencia(instancia)
            for barra in d["barras"]:
                if barra["tipo"] == "esencial":
                    self.assertIsNone(barra["muerte"])

    def test_barras_cuentan_nacimientos(self):
        # Cada cara es o un nacimiento (barra) o la muerte de una pareja.
        # Asi: barra == caras - finitas, y toda barra es finita o esencial.
        for instancia in self.testigos.values():
            d = per.diagrama_persistencia(instancia)
            finitas = sum(d["finitas_por_grado"])
            self.assertEqual(len(d["barras"]), d["caras"] - finitas)
            self.assertEqual(
                len(d["barras"]),
                finitas + sum(d["esenciales_por_grado"]))

    def test_mascaras_de_nacimiento_unicas(self):
        for instancia in self.testigos.values():
            d = per.diagrama_persistencia(instancia)
            nacimientos = [b["mascara_nacimiento"] for b in d["barras"]]
            self.assertEqual(len(nacimientos), len(set(nacimientos)))

    def test_barras_ordenadas(self):
        for instancia in self.testigos.values():
            d = per.diagrama_persistencia(instancia)
            claves = [
                (b["grado"], b["nacimiento"],
                 d["vertices"] + 1 if b["muerte"] is None else b["muerte"],
                 b["mascara_nacimiento"])
                for b in d["barras"]
            ]
            self.assertEqual(claves, sorted(claves))

    def test_determinista(self):
        a = per.diagrama_persistencia(self.ternario)
        b = per.diagrama_persistencia(self.ternario)
        self.assertEqual(json_canonico(a), json_canonico(b))


class PruebasLeyes(Base):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.bloque = per.construir_persistencia()

    def test_todas_las_leyes(self):
        self.assertTrue(self.bloque["leyes"]["todas"])

    def test_trece_a_dieciseis_presentes(self):
        for nombre in ("H_UNI_13", "H_UNI_14", "H_UNI_15", "H_UNI_16"):
            ley = self.bloque["leyes"][nombre]
            self.assertEqual(ley["nombre"], nombre)
            self.assertTrue(ley["se_cumple"], nombre)

    def test_cuatro_testigos(self):
        self.assertEqual(
            set(self.bloque["testigos"]),
            {"ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
             "hipergrafo_ternario"},
        )

    def test_esencial_igual_betti_en_los_testigos(self):
        for clave, datos in self.bloque["leyes"]["H_UNI_13"][
                "testigos"].items():
            self.assertTrue(datos["se_cumple"], clave)
            self.assertEqual(datos["esenciales"], datos["betti"], clave)

    def test_ley_obstruccion_esencial_unica(self):
        testigos = self.bloque["leyes"]["H_UNI_14"]["testigos"]
        self.assertTrue(testigos["ciclo_3_frustrado"]["se_cumple"])
        self.assertEqual(
            [b["grado"] for b in
             testigos["ciclo_3_frustrado"]["esenciales_positivas"]], [1])
        self.assertEqual(
            [b["nacimiento"] for b in
             testigos["ciclo_3_frustrado"]["esenciales_positivas"]], [2])
        self.assertTrue(testigos["ciclo_4_consistente"]["se_cumple"])
        self.assertEqual(
            testigos["ciclo_4_consistente"]["esenciales_positivas"], [])

    def test_ley_escalera_binomial(self):
        testigos = self.bloque["leyes"]["H_UNI_15"]["testigos"]
        for clave in ("ciclo_3_frustrado", "hipergrafo_ternario"):
            self.assertTrue(testigos[clave]["aplica"], clave)
            self.assertTrue(testigos[clave]["se_cumple"], clave)
            self.assertEqual(
                testigos[clave]["observado"],
                testigos[clave]["esperado"], clave)
        # C3: C(2,1)=2, C(2,2)=1 pero el grado 2 no tiene barras finitas.
        self.assertEqual(
            testigos["ciclo_3_frustrado"]["observado"], [2, 0, 0])
        # Ternario: C(3,1)=3, C(3,2)=3, C(3,3)=1 -> tope en grado 1.
        self.assertEqual(
            testigos["hipergrafo_ternario"]["observado"], [3, 3, 0, 0])
        # Los consistentes no son "uniforme" y quedan fuera de la ley.
        self.assertFalse(testigos["ciclo_4_consistente"]["aplica"])

    def test_ley_dof_orden_persistente(self):
        testigos = self.bloque["leyes"]["H_UNI_16"]["testigos"]
        for clave, datos in testigos.items():
            self.assertTrue(datos["se_cumple"], clave)
            self.assertEqual(
                datos["dof_topologico"], datos["dof_torre"], clave)
            self.assertEqual(
                datos["orden_persistente"], datos["orden_torre"], clave)


class PruebasContraste(Base):
    """Dos triangulos disjuntos: ``K = dDelta^2 * dDelta^2 = S^3``.

    La igualdad esencial = Betti sobrevive, pero la obstruccion no nace en
    ``n-1`` ni el testigo es uniforme (fallan tres coaliciones totales).  Por
    eso ``H_UNI_14``/``H_UNI_15`` se enuncian bajo la hipotesis ``uniforme``.
    """

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.s3 = dos_triangulos()
        cls.d = per.diagrama_persistencia(cls.s3)

    def test_forma_es_s3(self):
        self.assertEqual(self.d["vertices"], 6)
        self.assertEqual(self.d["betti"], [1, 0, 0, 1, 0, 0])

    def test_esencial_igual_betti_aun_vale(self):
        d = self.d
        self.assertEqual(
            d["esenciales_por_grado"][:d["vertices"]], d["betti"])
        self.assertEqual(d["esenciales_por_grado"], [1, 0, 0, 1, 0, 0])

    def test_no_es_uniforme(self):
        self.assertTrue(self.d["obstruido"])
        self.assertFalse(self.d["uniforme"])

    def test_obstruccion_no_nace_en_n_menos_1(self):
        # n = 6, pero la clase esencial positiva nace en aridad 4 = n - 2.
        self.assertEqual(self.d["nacimiento_obstruccion"], 4)
        self.assertNotEqual(self.d["nacimiento_obstruccion"],
                            self.d["vertices"] - 1)
        self.assertEqual(self.d["grado_obstruccion"], 3)

    def test_dof_topologico_una_barra(self):
        self.assertEqual(self.d["dof_topologico"], 1)

    def test_escalera_no_aplica_fuera_de_uniforme(self):
        # El diagrama no es el de dDelta^{n-1}: las barras finitas no siguen
        # C(n-1, i+1).
        self.assertEqual(self.d["finitas_por_grado"], [5, 10, 8, 0, 0, 0])
        from puente_unificado.exacto import combinar
        esperado_uniforme = [
            combinar(5, i + 1) if i <= 3 else 0 for i in range(6)]
        self.assertNotEqual(self.d["finitas_por_grado"], esperado_uniforme)


class PruebasPureza(Base):
    def test_sin_float(self):
        self.assertFalse(contiene_float(per.construir_persistencia()))

    def test_sin_rutas_absolutas(self):
        self.assertFalse(
            contiene_ruta_absoluta(per.construir_persistencia()))

    def test_json_canonico_repetible(self):
        a = per.construir_persistencia()
        b = per.construir_persistencia()
        self.assertEqual(json_canonico(a), json_canonico(b))

    def test_solo_enteros_en_el_diagrama(self):
        d = per.diagrama_persistencia(self.ternario)
        for clave in ("vertices", "caras", "max_muerte_finita",
                      "dof_topologico", "orden_persistente"):
            self.assertIsInstance(d[clave], int, clave)
        for barra in d["barras"]:
            self.assertIsInstance(barra["grado"], int)
            self.assertIsInstance(barra["nacimiento"], int)
            if barra["muerte"] is not None:
                self.assertIsInstance(barra["muerte"], int)

    def test_reduccion_no_usa_float(self):
        # La reduccion trabaja con ``Fraction``: comprobar que el tipo
        # importado por el modulo es exacto.
        import fractions
        from puente_unificado import persistencia

        self.assertIs(persistencia.Fraction, fractions.Fraction)


class PruebasCompatibilidad(Base):
    def test_bloque_en_el_recibo(self):
        from puente_unificado.recibo import construir_recibo

        recibo = construir_recibo()
        self.assertEqual(
            recibo["persistencia_consistencia"],
            json.loads(json_canonico(per.construir_persistencia())))

    def test_torre_intacta(self):
        from puente_unificado.recibo import construir_recibo
        from puente_unificado import complejo_consistencia as cc

        recibo = construir_recibo()
        self.assertEqual(
            recibo["torre_obstruccion"],
            json.loads(json_canonico(cc.construir_torre())))

    def test_recibo_verifica(self):
        from puente_unificado.recibo import construir_recibo
        from puente_unificado.verificador import verificar

        self.assertTrue(verificar(construir_recibo())["ok"])


if __name__ == "__main__":
    unittest.main()
