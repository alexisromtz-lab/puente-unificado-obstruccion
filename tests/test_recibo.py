"""Pruebas del recibo unificado y del verificador de dos niveles."""

import copy
import json
import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import __version__  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
    sellar,
    verificar_sello,
)
from puente_unificado.recibo import ESQUEMA, construir_recibo  # noqa: E402
from puente_unificado.verificador import (  # noqa: E402
    self_test,
    verificar,
    verificar_estructura,
    verificar_por_recomputo,
)

LENTES = {"cohomologia", "frontera_entera", "algebra_fp", "juegos",
          "stokes", "bellman"}


class PruebasRecibo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.recibo = construir_recibo()

    def test_esquema_y_version(self):
        self.assertEqual(self.recibo["esquema"], ESQUEMA)
        self.assertEqual(self.recibo["version"], __version__)

    def test_sello_autorreferente(self):
        self.assertTrue(verificar_sello(self.recibo))
        self.assertEqual(len(self.recibo["sha256"]), 64)

    def test_emision_determinista(self):
        otro = construir_recibo()
        self.assertEqual(json_canonico(otro), json_canonico(self.recibo))

    def test_tres_instancias(self):
        self.assertEqual(
            sorted(self.recibo["instancias"]),
            ["arbol_abierto", "ciclo_3_frustrado", "ciclo_4_consistente"],
        )

    def test_seis_lentes_por_instancia(self):
        for datos in self.recibo["instancias"].values():
            self.assertEqual(set(datos["lentes"]), LENTES)
            self.assertEqual(set(datos["obstruccion_por_lente"]), LENTES)

    def test_banderas_coherentes(self):
        for clave, datos in self.recibo["instancias"].items():
            banderas = datos["obstruccion_por_lente"]
            self.assertEqual(len(set(banderas.values())), 1, clave)
            self.assertEqual(banderas["cohomologia"], datos["frustrada"])

    def test_obstruccion_c3_en_todas_las_lentes(self):
        banderas = self.recibo["instancias"]["ciclo_3_frustrado"][
            "obstruccion_por_lente"]
        self.assertTrue(all(banderas.values()))
        self.assertTrue(self.recibo["instancias"]["ciclo_3_frustrado"]["frustrada"])

    def test_sin_obstruccion_c4_y_arbol(self):
        for clave in ("ciclo_4_consistente", "arbol_abierto"):
            banderas = self.recibo["instancias"][clave]["obstruccion_por_lente"]
            self.assertFalse(any(banderas.values()), clave)

    def test_consistencia_todas_ciertas(self):
        consistencia = self.recibo["consistencia"]
        self.assertTrue(consistencia["todas"])
        self.assertGreaterEqual(len(consistencia["afirmaciones"]), 15)
        for afirmacion in consistencia["afirmaciones"]:
            self.assertTrue(afirmacion["se_cumple"], afirmacion["afirmacion"])

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.recibo))
        self.assertFalse(contiene_ruta_absoluta(self.recibo))

    def test_validacion_secundaria_massey(self):
        val = self.recibo["validacion_secundaria"]
        self.assertEqual(val["massey_heisenberg"]["dim_H"], [1, 2, 2, 1])
        self.assertTrue(val["massey_heisenberg"]["massey_no_nulo"])
        self.assertFalse(val["massey_heisenberg"]["massey_definido"] is False)

    def test_validacion_secundaria_ciclos(self):
        val = self.recibo["validacion_secundaria"]
        self.assertEqual(val["ciclo_frustrado"]["dim_H"], [1, 0, 1, 2])
        self.assertEqual(val["ciclo_consistente"]["dim_H"], [1, 1, 2, 2])
        self.assertFalse(val["ciclo_frustrado"]["massey_w_w_w"])

    def test_estructura_verificada(self):
        r = verificar_estructura(self.recibo)
        self.assertTrue(r["ok"])
        self.assertTrue(all(c["se_cumple"] for c in r["comprobaciones"]))

    def test_recomputo_coincide(self):
        r = verificar_por_recomputo(self.recibo)
        self.assertTrue(r["ok"])
        self.assertEqual(r["sha256_declarado"], r["sha256_recomputado"])

    def test_verificacion_completa(self):
        r = verificar(self.recibo)
        self.assertTrue(r["ok"])
        self.assertTrue(r["recomputo"]["ok"])

    def test_bloque_orden_superior_presente(self):
        orden = self.recibo["orden_superior"]
        self.assertEqual(set(orden),
                         {"rp2", "borromeo", "ternario", "leyes"})
        self.assertTrue(orden["leyes"]["todas"])

    def test_estructura_comprueba_orden_superior(self):
        r = verificar_estructura(self.recibo)
        nombres = {c["comprobacion"] for c in r["comprobaciones"]}
        for requerido in ("orden_superior_presente", "rp2_copa_no_nula",
                          "borromeo_massey_no_nulo",
                          "ternario_torsion_3", "leyes_todas",
                          "torre_obstruccion_presente",
                          "torre_cuatro_testigos", "torre_leyes_todas"):
            self.assertIn(requerido, nombres)

    def test_claves_v015_intactas(self):
        # v0.22.0 anade ``laplaciano_rigidez_cauchy_dualidad``,
        # v0.23.0 ``maxwell_calladine_prestress``, v0.24.0
        # ``rigidez_4d_simetria_no_psd`` y ``atlas_prestress_estructural``,
        # v0.25.0 ``estratos_gauge_afin``, v0.26.0 ``gale_veronese``,
        # v0.27.0 ``gale_afin_circuitos``, v0.28.0
        # ``sesenta_celdas_y_cables``, v0.29.0 ``puente_matroidal``,
        # v0.30.0 ``representacion_icosiana``, v0.31.0 ``icosianos_e8``,
        # v0.32.0 ``clases_por_norma``, v0.33.0 ``galois_icosiano`` y
        # v0.34.0 ``polarizacion_galois`` sin tocar lo previo.
        self.assertEqual(
            set(self.recibo),
            {"esquema", "version", "sistema", "instancias",
             "validacion_secundaria", "orden_superior", "torre_obstruccion",
             "persistencia_consistencia", "dualidad_alexander",
             "joins_y_reparacion_secuencial", "torsion_y_h_vector_dual",
             "cohomologia_uct_y_h_algebra", "stanley_reisner_y_morse",
             "hochster_morse_complejo_y_ls",
             "auslander_terai_uct_y_colapso",
             "beh_gorenstein_y_hodge_combinatorio",
             "kirchhoff_froberg_y_macaulay",
             "hodge_forman_reisner",
             "betti_graduados_calor_ollivier_y_rigidez",
             "nucleo_fraccionario_obstruccion",
             "independencia_nervio_y_evasividad",
             "ortogonal_dual_curvatura",
             "moore_penrose_k_polinomio",
             "morse_betti_determinante_dehn",
             "rigidez_grados_libertad_platonica",
             "laplaciano_rigidez_cauchy_dualidad",
             "maxwell_calladine_prestress",
             "rigidez_4d_simetria_no_psd",
             "atlas_prestress_estructural",
             "estratos_gauge_afin",
             "gale_afin_circuitos",
             "gale_veronese",
             "sesenta_celdas_y_cables",
             "puente_matroidal",
             "representacion_icosiana",
             "icosianos_e8",
             "clases_por_norma",
             "galois_icosiano",
             "polarizacion_galois",
             "modulo_2t_cosets",
             "teorema_polarizacion_galois",
             "capas_galois_600",
             "descenso_galois",
             "conexion_galois",
             "conexion_coordenada",
             "consistencia", "sha256"},
        )
        c3 = self.recibo["instancias"]["ciclo_3_frustrado"]["lentes"][
            "frontera_entera"]
        self.assertEqual(c3["delta_global"], 1)
        self.assertEqual(c3["invariantes_smith"], [1, 1, 2])

    def test_version_dieciocho(self):
        self.assertEqual(self.recibo["version"], __version__)

    def test_bloque_torre_presente(self):
        torre = self.recibo["torre_obstruccion"]
        self.assertEqual(
            set(torre["testigos"]),
            {"ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
             "hipergrafo_ternario"},
        )
        self.assertTrue(torre["leyes"]["todas"])
        for nombre in ("H_UNI_8", "H_UNI_9", "H_UNI_10", "H_UNI_11",
                       "H_UNI_12"):
            self.assertTrue(torre["leyes"][nombre]["se_cumple"], nombre)

    def test_mutacion_torre_resellada_falla(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["torre_obstruccion"]["testigos"]["ciclo_3_frustrado"][
            "topologico"]["betti"] = [1, 0, 0]
        mutado = sellar(mutado)
        self.assertTrue(verificar_sello(mutado))
        r = verificar(mutado)
        self.assertFalse(r["ok"])
        self.assertFalse(r["recomputo"]["ok"])
        self.assertFalse(r["estructura"]["ok"])

    def test_mutacion_orden_superior_resellada_falla(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["orden_superior"]["rp2"]["betti_F2"] = [1, 1, 0]
        mutado["orden_superior"]["ternario"]["orden_torsion"] = 1
        mutado = sellar(mutado)
        self.assertTrue(verificar_sello(mutado))
        r = verificar(mutado)
        self.assertFalse(r["ok"])
        self.assertFalse(r["recomputo"]["ok"])
        self.assertFalse(r["estructura"]["ok"])


    def test_bloque_dualidad_presente(self):
        dualidad = self.recibo["dualidad_alexander"]
        self.assertEqual(
            set(dualidad["testigos"]),
            {"ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
             "hipergrafo_ternario", "dos_triangulos"})
        self.assertTrue(dualidad["leyes"]["todas"])
        self.assertTrue(dualidad["todas"])
        for nombre in ("H_UNI_17", "H_UNI_18", "H_UNI_19", "H_UNI_20"):
            self.assertTrue(dualidad["leyes"][nombre]["se_cumple"], nombre)

    def test_estructura_comprueba_dualidad(self):
        r = verificar_estructura(self.recibo)
        nombres = {c["comprobacion"] for c in r["comprobaciones"]}
        for requerido in ("dualidad_alexander_presente",
                          "dualidad_cinco_testigos",
                          "H_UNI_17_se_cumple", "H_UNI_18_se_cumple",
                          "H_UNI_19_se_cumple", "H_UNI_20_se_cumple",
                          "dualidad_contraejemplo_dos_triangulos",
                          "dualidad_todas"):
            self.assertIn(requerido, nombres)

    def test_mutacion_dualidad_resellada_falla(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["dualidad_alexander"]["testigos"]["ciclo_3_frustrado"][
            "reparacion"]["dof_despues"] = 1
        mutado = sellar(mutado)
        self.assertTrue(verificar_sello(mutado))
        r = verificar(mutado)
        self.assertFalse(r["ok"])
        self.assertFalse(r["recomputo"]["ok"])
        self.assertFalse(r["estructura"]["ok"])


    def test_bloque_joins_presente(self):
        joins = self.recibo["joins_y_reparacion_secuencial"]
        self.assertEqual(
            set(joins["testigos"]),
            {"c3_join_c3", "c3_join_c4", "c3_join_ternario",
             "ternario_join_ternario", "c4_join_c4",
             "c3_join_c3_join_c3"})
        self.assertEqual(
            set(joins["trayectorias"]),
            {"ciclo_3_frustrado", "hipergrafo_ternario", "dos_triangulos",
             "c3_join_c3", "c3_join_c4", "c3_join_ternario",
             "ternario_join_ternario", "c3_join_c3_join_c3"})
        self.assertTrue(joins["leyes"]["todas"])
        self.assertTrue(joins["todas"])
        for nombre in ("H_UNI_21", "H_UNI_22", "H_UNI_23", "H_UNI_24"):
            self.assertTrue(joins["leyes"][nombre]["se_cumple"], nombre)

    def test_estructura_comprueba_joins(self):
        r = verificar_estructura(self.recibo)
        nombres = {c["comprobacion"] for c in r["comprobaciones"]}
        for requerido in ("joins_presente", "joins_seis_testigos",
                          "joins_ocho_trayectorias",
                          "H_UNI_21_se_cumple", "H_UNI_22_se_cumple",
                          "H_UNI_23_se_cumple", "H_UNI_24_se_cumple",
                          "joins_todas"):
            self.assertIn(requerido, nombres)

    def test_mutacion_joins_resellada_falla(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["joins_y_reparacion_secuencial"]["testigos"]["c3_join_c3"][
            "caras"] += 1
        mutado = sellar(mutado)
        self.assertTrue(verificar_sello(mutado))
        r = verificar(mutado)
        self.assertFalse(r["ok"])
        self.assertFalse(r["recomputo"]["ok"])
        self.assertTrue(r["estructura"]["ok"])


    def test_bloque_torsion_presente(self):
        torsion = self.recibo["torsion_y_h_vector_dual"]
        self.assertEqual(
            set(torsion["testigos"]),
            {"ciclo_3_frustrado", "ciclo_4_consistente",
             "hipergrafo_ternario", "dos_triangulos", "c3_join_c3",
             "c3_join_ternario", "c3_join_c3_join_c3", "rp2"})
        self.assertEqual(set(torsion["reparaciones"]),
                         set(torsion["testigos"]))
        self.assertEqual(set(torsion["dualidad"]),
                         set(torsion["testigos"]))
        self.assertTrue(torsion["leyes"]["todas"])
        self.assertTrue(torsion["todas"])
        for nombre in ("H_UNI_25", "H_UNI_26", "H_UNI_27", "H_UNI_28"):
            self.assertTrue(torsion["leyes"][nombre]["se_cumple"], nombre)

    def test_torsion_rp2_en_el_recibo(self):
        rp2 = self.recibo["torsion_y_h_vector_dual"]["testigos"]["rp2"]
        self.assertEqual(rp2["betti_reducida"], [0] * 7)
        self.assertEqual(rp2["torsion"], [[], [], [2], [], [], [], []])
        self.assertEqual(rp2["h_vector"], [1, 3, 6, 0])
        self.assertFalse(rp2["h_simetria"])

    def test_estructura_comprueba_torsion(self):
        r = verificar_estructura(self.recibo)
        nombres = {c["comprobacion"] for c in r["comprobaciones"]}
        for requerido in ("torsion_presente", "torsion_ocho_testigos",
                          "torsion_ocho_reparaciones", "torsion_ocho_dualidades",
                          "H_UNI_25_se_cumple", "H_UNI_26_se_cumple",
                          "H_UNI_27_se_cumple", "H_UNI_28_se_cumple",
                          "rp2_torsion_z2", "rp2_primer_regimen_torsion",
                          "rp2_autodual", "torsion_todas"):
            self.assertIn(requerido, nombres)

    def test_mutacion_torsion_resellada_falla(self):
        mutado = json.loads(json_canonico(self.recibo))
        mutado["torsion_y_h_vector_dual"]["testigos"]["rp2"]["torsion"] = [
            [], [], [], [], [], [], []]
        mutado = sellar(mutado)
        self.assertTrue(verificar_sello(mutado))
        r = verificar(mutado)
        self.assertFalse(r["ok"])
        self.assertFalse(r["recomputo"]["ok"])
        self.assertFalse(r["estructura"]["ok"])


class PruebasMutacion(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.original = construir_recibo()

    def test_mutacion_resellada_falla_por_recomputo(self):
        mutado = json.loads(json_canonico(self.original))
        mutado["instancias"]["ciclo_3_frustrado"]["lentes"][
            "frontera_entera"]["delta_global"] = 0
        mutado = sellar(mutado)
        self.assertTrue(verificar_sello(mutado))
        r = verificar(mutado)
        self.assertFalse(r["ok"])
        self.assertFalse(r["recomputo"]["ok"])

    def test_mutacion_sin_resellar_falla_por_sello(self):
        mutado = copy.deepcopy(self.original)
        mutado["version"] = "9.9.9"
        self.assertFalse(verificar_sello(mutado))
        r = verificar(mutado)
        self.assertFalse(r["ok"])
        self.assertFalse(r["estructura"]["ok"])

    def test_mutacion_de_bandera_falla_estructura(self):
        mutado = copy.deepcopy(self.original)
        mutado["instancias"]["arbol_abierto"]["obstruccion_por_lente"][
            "bellman"] = True
        mutado = sellar(mutado)
        r = verificar(mutado)
        self.assertFalse(r["estructura"]["ok"])

    def test_eliminar_lente_falla_estructura(self):
        mutado = copy.deepcopy(self.original)
        del mutado["instancias"]["ciclo_4_consistente"]["lentes"]["stokes"]
        mutado = sellar(mutado)
        self.assertFalse(verificar_estructura(mutado)["ok"])


class PruebasAutoTest(unittest.TestCase):
    def test_self_test_matematico(self):
        r = self_test()
        self.assertTrue(r["ok"])
        self.assertGreaterEqual(r["total"], 50)


if __name__ == "__main__":
    unittest.main()
