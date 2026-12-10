"""Pruebas de la capa afin, Gale y circuitos (``H_UNI_125``-``H_UNI_134``)."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))
sys.path.insert(0, RAIZ)

import verificar_unificacion_autonomo as autonomo  # noqa: E402

from puente_unificado import (  # noqa: E402
    __version__,
    estado_progresivo as epg,
    gale_afin_circuitos as gac,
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

CLAVE = "gale_afin_circuitos"
LEYES = tuple("H_UNI_%d" % i for i in range(125, 135))
CLAVES = {"forma_gale", "rango_uno", "circuitos", "invariancia", "limite_cdv",
          "cables", "dualidad", "diamante", "invar_proy", "pegado", "leyes",
          "todas", "limites"}

_CACHE = {}


def _cache():
    if not _CACHE:
        recibo = construir_recibo()
        _CACHE["recibo"] = recibo
        _CACHE["bloque"] = recibo[CLAVE]
    return _CACHE


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cache = _cache()
        cls.bloque = cache["bloque"]
        cls.recibo = cache["recibo"]


class PruebasFormaGale(Base):
    def test_total(self):
        datos = self.bloque["forma_gale"]
        self.assertEqual(datos["censo_total"], 756)
        self.assertTrue(datos["se_cumple"])
        configuraciones = datos["configuraciones"]
        self.assertEqual(configuraciones["octaedro_r3"]["censo"], 27)
        self.assertEqual(configuraciones["rejilla_r2"]["censo"], 729)

    def test_unicidad_y_psd(self):
        for nombre, caso in self.bloque["forma_gale"]["configuraciones"].items():
            self.assertEqual(caso["censo"], caso["unicidad"], nombre)
            self.assertEqual(caso["censo"], caso["psd"], nombre)
            self.assertEqual(caso["censo"], caso["rango"], nombre)
            self.assertEqual(caso["censo"], caso["inercia"], nombre)
            self.assertEqual(caso["censo"], caso["anula_coordenadas"], nombre)
            self.assertEqual(caso["k"], caso["n"] - caso["d"] - 1, nombre)
            self.assertTrue(caso["se_cumple"], nombre)

    def test_recomputo(self):
        self.assertEqual(gac.forma_gale(), self.bloque["forma_gale"])


class PruebasRangoUno(Base):
    def test_total(self):
        datos = self.bloque["rango_uno"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(len(datos["direcciones"]), 4)

    def test_direcciones(self):
        for caso in self.bloque["rango_uno"]["direcciones"]:
            self.assertTrue(caso["se_cumple"], caso["soporte"])
            self.assertTrue(caso["clique"], caso["soporte"])
            self.assertTrue(caso["cero_fuera"], caso["soporte"])
            self.assertTrue(caso["factoriza"], caso["soporte"])
            self.assertGreaterEqual(caso["tamano"], caso["dim_afin"] + 2)
            self.assertEqual(caso["tamano"], len(caso["soporte"]))
            self.assertEqual(caso["cota"], caso["dim_afin"] + 2)

    def test_reciproco_falso(self):
        datos = self.bloque["rango_uno"]["reciproco_falso"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(datos["k"], 2)
        self.assertEqual(datos["puntos"], 6)
        self.assertEqual(datos["pares_no_nulos"], 15)
        self.assertEqual(datos["pares_totales"], 15)
        self.assertEqual(datos["rango"], 2)
        self.assertTrue(datos["psd"])

    def test_recomputo(self):
        self.assertEqual(gac.rango_uno(), self.bloque["rango_uno"])


class PruebasCircuitos(Base):
    def test_censo(self):
        datos = self.bloque["circuitos"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(datos["censo"], {"4": 3, "6": 1})
        self.assertTrue(datos["sin_soporte_d_mas_2"])

    def test_detalles(self):
        detalles = self.bloque["circuitos"]["detalles"]
        self.assertEqual(len(detalles), 4)
        minimos = [c for c in detalles if c["minimo"]]
        self.assertEqual(len(minimos), 3)
        for caso in detalles:
            self.assertEqual(caso["tamano"], len(caso["soporte"]))

    def test_recomputo(self):
        self.assertEqual(gac.circuitos(), self.bloque["circuitos"])


class PruebasInvariancia(Base):
    def test_afin(self):
        caso = self.bloque["invariancia"]["casos"]["afin"]
        self.assertTrue(caso["se_cumple"])
        self.assertTrue(caso["cambio_identidad"])
        self.assertTrue(caso["omega_igual"])
        self.assertTrue(caso["psi_igual"])
        self.assertEqual(caso["determinante"], 8)

    def test_proyectiva(self):
        caso = self.bloque["invariancia"]["casos"]["proyectiva"]
        self.assertTrue(caso["se_cumple"])
        self.assertFalse(caso["cambio_identidad"])
        self.assertTrue(caso["omega_igual"])
        self.assertFalse(caso["psi_igual"])
        self.assertEqual(caso["determinante"], 2)

    def test_recomputo(self):
        self.assertEqual(gac.invariancia(), self.bloque["invariancia"])


class PruebasLimiteCdv(Base):
    def test_total(self):
        datos = self.bloque["limite_cdv"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(datos["eps"], "1/100")

    def test_casos(self):
        casos = self.bloque["limite_cdv"]["casos"]
        identidad = casos["psi_identidad"]
        self.assertTrue(identidad["se_cumple"])
        self.assertTrue(identidad["patron_roto"])
        self.assertEqual(identidad["pares_nulos"], 4)
        self.assertEqual(identidad["inercia_antes"], [2, 0, 4])
        self.assertEqual(identidad["inercia_despues"], [2, 1, 3])
        no_completo = casos["psi_2_1_1_1"]
        self.assertTrue(no_completo["se_cumple"])
        self.assertFalse(no_completo["patron_roto"])
        self.assertEqual(no_completo["pares_nulos"], 0)

    def test_recomputo(self):
        self.assertEqual(gac.limite_cdv(), self.bloque["limite_cdv"])


class PruebasCables(Base):
    def test_censo(self):
        datos = self.bloque["cables"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(datos["psi_definidas_positivas"], 10)
        self.assertEqual(datos["psi_todas_negativas"], 0)
        self.assertEqual(datos["clases_afines"], 4)
        self.assertEqual(datos["pares_separados"], datos["pares_totales"])
        self.assertEqual(datos["pares_separados"], 6)

    def test_bisagra(self):
        bisagra = self.bloque["cables"]["bisagra"]
        self.assertEqual(len(bisagra), 4)
        invariantes = set()
        for clave, caso in bisagra.items():
            self.assertEqual(caso["rango"], 11, clave)
            self.assertEqual(caso["dof"], 1, clave)
            self.assertEqual(caso["s"], 0, clave)
            invariantes.add(tuple(caso["invariante"]))
        self.assertEqual(len(invariantes), 4)

    def test_teorema_dimension(self):
        datos = self.bloque["cables"]["teorema_dimension"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(datos["vectores_maximos_r2"], 3)
        self.assertEqual(datos["productos"], [-1, -1, -3])

    def test_recomputo(self):
        self.assertEqual(gac.cables(), self.bloque["cables"])


class PruebasDualidad(Base):
    def test_total(self):
        datos = self.bloque["dualidad"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(len(datos["casos"]), 14)
        self.assertEqual(len(datos["defecto_casos"]), 17)

    def test_identidades(self):
        for nombre, caso in self.bloque["dualidad"]["casos"].items():
            self.assertTrue(caso["se_cumple"], nombre)
            self.assertEqual(caso["s"], caso["M"] - caso["rankPhi"], nombre)
            self.assertEqual(caso["dof"],
                             caso["Ebar"] - caso["rankPhi"], nombre)

    def test_casos_clave(self):
        casos = self.bloque["dualidad"]["casos"]
        celda24 = casos["celda24"]
        self.assertEqual(celda24["s"], 10)
        self.assertEqual(celda24["M"], 190)
        self.assertEqual(celda24["Ebar"], 180)
        self.assertEqual(celda24["rankPhi"], 180)
        self.assertEqual(celda24["rankR"], 86)
        self.assertEqual(celda24["defecto"], 0)
        rejilla = casos["rejilla3x3"]
        self.assertEqual((rejilla["rankPhi"], rejilla["rankR"]),
                         (0, 21))
        self.assertEqual(rejilla["s"], 15)
        plano = casos["k4_plano"]
        self.assertEqual((plano["Ebar"], plano["rankPhi"], plano["s"]),
                         (0, 0, 1))

    def test_colineales(self):
        datos = self.bloque["dualidad"]["colineales_r3"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(datos["s"], 6)
        self.assertEqual(datos["dof_phi"], 0)
        self.assertEqual(datos["dof_rigidez"], 5)
        self.assertEqual(datos["defecto"], 5)
        self.assertEqual(datos["rango_afin"], 1)

    def test_defecto(self):
        for nombre, caso in self.bloque["dualidad"]["defecto_casos"].items():
            self.assertTrue(caso["se_cumple"], nombre)
            self.assertEqual(caso["defecto"],
                             caso["dof_R"] - caso["dof_phi"], nombre)

    def test_recomputo(self):
        self.assertEqual(gac.dualidad(), self.bloque["dualidad"])


class PruebasDiamante(Base):
    def test_total(self):
        datos = self.bloque["diamante"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(datos["total_casos"], 22)
        self.assertEqual(datos["fallos"], 0)
        self.assertEqual(len(datos["casos"]), 22)

    def test_identidades(self):
        for nombre, caso in self.bloque["diamante"]["casos"].items():
            self.assertTrue(caso["se_cumple"], nombre)
            self.assertEqual(caso["dof_phi"] + caso["rankPhi"],
                             caso["Ebar"], nombre)
            self.assertEqual(caso["s"] + caso["rankPhi"], caso["M"], nombre)
            self.assertEqual(caso["dof_R"] + caso["rankR"], caso["N"], nombre)
            self.assertEqual(caso["s"] + caso["rankR"], caso["E"], nombre)
            self.assertEqual(caso["rankR"] - caso["rankPhi"],
                             caso["E"] - caso["M"], nombre)
            self.assertEqual(caso["dof_phi"] + caso["rankR"],
                             caso["N"] - caso["defecto"], nombre)
            self.assertEqual(caso["M"] + caso["N"],
                             caso["E"] + caso["Ebar"] + caso["defecto"],
                             nombre)

    def test_plano(self):
        caso = self.bloque["diamante"]["casos"]["pegado_k4plano_k4plano"]
        self.assertEqual(caso["defecto"], 4)
        self.assertEqual(caso["dof_phi"], 1)
        self.assertEqual(caso["dof_R"], 5)

    def test_recomputo(self):
        self.assertEqual(gac.diamante(), self.bloque["diamante"])


class PruebasInvarProy(Base):
    def test_total(self):
        datos = self.bloque["invar_proy"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(set(datos["casos"]),
                         {"cubo", "k33_plano", "k4_plano", "octaedro"})

    def test_invariancia(self):
        total = 0
        for nombre, caso in self.bloque["invar_proy"]["casos"].items():
            self.assertTrue(caso["se_cumple"], nombre)
            base = caso["base"]
            for transformada in caso["transformadas"]:
                total += 1
                self.assertTrue(transformada["se_cumple"], nombre)
                self.assertNotEqual(transformada["determinante"], 0, nombre)
                self.assertEqual(transformada["s"], base["s"], nombre)
                self.assertEqual(transformada["dof"], base["dof"], nombre)
                self.assertEqual(transformada["rankPhi"],
                                 base["rankPhi"], nombre)
                self.assertEqual(transformada["rankR"],
                                 base["rankR"], nombre)
        self.assertEqual(total, 12)

    def test_singular(self):
        datos = self.bloque["invar_proy"]["singular_k33"]
        self.assertTrue(datos["se_cumple"])
        self.assertTrue(datos["cambia"])
        self.assertEqual(datos["determinante"], 0)
        self.assertEqual(datos["s"], 4)
        self.assertEqual(datos["rankPhi"], 6)
        self.assertEqual(datos["dof"], 0)
        self.assertEqual(len(datos["imagen"]), 6)

    def test_recomputo(self):
        self.assertEqual(gac.invar_proy(), self.bloque["invar_proy"])


class PruebasPegado(Base):
    def test_total(self):
        datos = self.bloque["pegado"]
        self.assertTrue(datos["se_cumple"])
        self.assertEqual(len(datos["casos"]), 9)

    def test_ley(self):
        for nombre, caso in self.bloque["pegado"]["casos"].items():
            self.assertTrue(caso["se_cumple"], nombre)
            self.assertEqual(caso["s"], caso["s_esperado"], nombre)
            self.assertEqual(caso["dof_R"], caso["dof_esperado"], nombre)

    def test_casos_clave(self):
        casos = self.bloque["pegado"]["casos"]
        self.assertEqual((casos["tetra_tetra"]["s"],
                          casos["tetra_tetra"]["dof_R"]), (0, 3))
        self.assertEqual((casos["cubo_cubo"]["s"],
                          casos["cubo_cubo"]["dof_R"]), (0, 15))
        self.assertEqual((casos["k4plano_k4plano"]["s"],
                          casos["k4plano_k4plano"]["dof_R"]), (2, 5))
        self.assertEqual(casos["dos_colineales"]["s"], 2)

    def test_recomputo(self):
        self.assertEqual(gac.pegado(), self.bloque["pegado"])


class PruebasSintesis(Base):
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
            self.assertEqual(leyes[nombre]["nombre"], nombre)
            self.assertTrue(leyes[nombre]["sin_float"], nombre)
            self.assertTrue(leyes[nombre]["sin_rutas_absolutas"], nombre)

    def test_limites(self):
        self.assertEqual(
            self.bloque["limites"],
            {"censo_psi": 756, "casos_dualidad": 14, "casos_diamante": 22,
             "casos_pegado": 9, "transformadas": 12, "leyes": 10})

    def test_todas(self):
        self.assertTrue(self.bloque["todas"])
        self.assertTrue(all(ley["se_cumple"]
                            for ley in self.bloque["leyes"].values()))

    def test_determinista(self):
        otro = gac.construir_gale_afin_circuitos()
        self.assertEqual(json_canonico(otro), json_canonico(self.bloque))

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_aritmetica_exacta(self):
        def _exacto(valor):
            if isinstance(valor, dict):
                return all(_exacto(v) for v in valor.values())
            if isinstance(valor, list):
                return all(_exacto(v) for v in valor)
            if valor is None or isinstance(valor, bool):
                return True
            # ``Fraction`` es exacta y se publica como ``"p/q"``; lo que
            # se prohibe es el punto flotante (comprobado justo abajo).
            return isinstance(valor, (int, str, Fraction))

        self.assertTrue(_exacto(self.bloque))
        self.assertFalse(contiene_float(self.bloque))


class PruebasRecibo(Base):
    def test_bloque_registrado(self):
        self.assertIn(CLAVE, self.recibo)
        self.assertEqual(json_canonico(self.recibo[CLAVE]),
                         json_canonico(self.bloque))
        self.assertEqual(self.recibo["version"], "0.30.0")

    def test_sello(self):
        self.assertTrue(verificar_sello(self.recibo))

    def test_estructura(self):
        resultado = verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("gac_presente", "gac_claves", "gac_forma_gale",
                          "gac_rango_uno", "gac_circuitos", "gac_invariancia",
                          "gac_limite_cdv", "gac_cables", "gac_dualidad",
                          "gac_diamante", "gac_invar_proy", "gac_pegado",
                          "gac_leyes", "gac_limites", "gac_todas"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        datos = autonomo._gac_datos()
        for clave in ("forma_gale", "rango_uno", "circuitos", "invariancia",
                      "limite_cdv", "cables", "dualidad", "diamante",
                      "invar_proy", "pegado", "limites"):
            self.assertEqual(datos[clave], self.bloque[clave], clave)


class PruebasIndice(Base):
    """Indice progresivo ``ESTADO_PROGRESIVO_PUENTE.json`` (H_UNI_134)."""

    def test_estructura_base(self):
        base = epg.estructura()
        self.assertEqual(base["esquema"], "ESTADO_PROGRESIVO_PUENTE")
        self.assertEqual(base["version"], "0.30.0")
        self.assertEqual(base["versiones"],
                         ["v0.%d.0" % i for i in range(1, 31)])
        self.assertEqual(base["leyes"],
                         ["H_UNI_%d" % i for i in range(1, 145)])
        self.assertEqual(base["conteos"]["versiones"], 30)
        self.assertEqual(base["conteos"]["leyes"], 144)
        self.assertEqual(base["conteos"]["fundacionales"], 4)
        self.assertEqual(base["conteos"]["teoremas"], 140)

    def test_indice_desde_recibo(self):
        indice = epg.estado_progresivo(self.recibo)
        self.assertEqual(indice["leyes"],
                         ["H_UNI_%d" % i for i in range(1, 145)])
        self.assertTrue(indice["conteos"]["sin_duplicados"])
        self.assertTrue(indice["conteos"]["sin_huecos"])
        self.assertEqual(indice["conteos"]["leyes_verificadas"], 144)
        planas = [ley for version in indice["versiones"]
                  for ley in indice["leyes_por_version"][version]]
        self.assertEqual(sorted(planas,
                                key=lambda n: int(n.rsplit("_", 1)[1])),
                         indice["leyes"])
        self.assertEqual(indice["invariantes"]["bloque_ultimo"],
                         "representacion_icosiana")

    def test_invariantes(self):
        invariantes = epg.estado_progresivo(self.recibo)["invariantes"]
        self.assertEqual(invariantes["censo_psi_octaedro"], 27)
        self.assertEqual(invariantes["censo_psi_rejilla"], 729)
        self.assertEqual(invariantes["soportes_octaedro"], {"4": 3, "6": 1})
        self.assertEqual(invariantes["pares_k5_contraejemplo"], 15)
        self.assertEqual(invariantes["psi_definidas_positivas_k6"], 10)
        self.assertEqual(invariantes["psi_todas_negativas_k6"], 0)
        self.assertEqual(invariantes["clases_afines_bisagra"], 4)
        self.assertEqual(invariantes["pares_separados_bisagra"], 6)
        self.assertEqual(invariantes["grado_estrella_pentagonal"], 4)
        self.assertEqual(invariantes["casos_dualidad"], 14)
        self.assertEqual(invariantes["casos_diamante"], 22)
        self.assertEqual(invariantes["fallos_diamante"], 0)
        self.assertEqual(invariantes["transformadas_proyectivas"], 12)
        self.assertEqual(invariantes["casos_defecto_afin"], 17)
        self.assertEqual(invariantes["casos_pegado_vertice"], 9)
        espejo = invariantes["espejo_dual_refutado"]
        self.assertEqual(espejo["16_celdas"], 2)
        self.assertEqual(espejo["8_celdas_dof"], 22)
        self.assertEqual(espejo["24_celdas_s"], 10)
        self.assertEqual(espejo["24_celdas_dof"], 0)

    def test_reparto_coincide_con_recibo(self):
        indice = epg.estado_progresivo(self.recibo)
        for version, claves in indice["bloques"].items():
            if version == "v0.1.0":
                self.assertEqual(indice["leyes_por_version"][version],
                                 ["H_UNI_-1", "H_UNI_0", "H_UNI_1",
                                  "H_UNI_2"])
                continue
            esperadas = []
            for clave in claves:
                esperadas.extend(
                    ley for ley in self.recibo[clave]["leyes"]
                    if ley.startswith("H_UNI_"))
            self.assertEqual(sorted(indice["leyes_por_version"][version]),
                             sorted(esperadas), version)

    def test_indice_en_disco(self):
        ruta = os.path.join(RAIZ, "ESTADO_PROGRESIVO_PUENTE.json")
        self.assertTrue(os.path.exists(ruta))
        with open(ruta, "r", encoding="utf-8") as fh:
            texto = fh.read()
        indice = json.loads(texto)
        self.assertEqual(texto, json_canonico(indice) + "\n")
        self.assertEqual(indice, epg.estado_progresivo(self.recibo))
        self.assertFalse(contiene_float(indice))
        self.assertFalse(contiene_ruta_absoluta(indice))

    def test_autonomo_valida_indice(self):
        indice = epg.estado_progresivo(self.recibo)
        comprobaciones = autonomo._indice_comprobaciones(
            self.recibo, indice)
        self.assertTrue(all(ok for _, ok, _ in comprobaciones))
        nombres = {nombre for nombre, _, _ in comprobaciones}
        self.assertIn("indice_coincide_con_recibo", nombres)

    def test_autonomo_rechaza_indice_mutado(self):
        indice = epg.estado_progresivo(self.recibo)
        indice["leyes_por_version"]["v0.27.0"] = ["H_UNI_121"]
        indice["conteos"]["leyes_verificadas"] = 135
        comprobaciones = autonomo._indice_comprobaciones(
            self.recibo, indice)
        self.assertFalse(all(ok for _, ok, _ in comprobaciones))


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

    def test_mutacion_forma(self):
        self._mutado(
            lambda b: b["forma_gale"].__setitem__("censo_total", 755))

    def test_mutacion_rango_uno(self):
        self._mutado(
            lambda b: b["rango_uno"]["reciproco_falso"].__setitem__(
                "rango", 1))

    def test_mutacion_circuitos(self):
        self._mutado(
            lambda b: b["circuitos"]["censo"].__setitem__("5", 0))

    def test_mutacion_invariancia(self):
        self._mutado(
            lambda b: b["invariancia"]["casos"]["afin"].__setitem__(
                "psi_igual", False))

    def test_mutacion_cdv(self):
        self._mutado(
            lambda b: b["limite_cdv"]["casos"]["psi_identidad"].__setitem__(
                "pares_nulos", 0))

    def test_mutacion_cables(self):
        self._mutado(
            lambda b: b["cables"].__setitem__("clases_afines", 3))

    def test_mutacion_dualidad(self):
        self._mutado(
            lambda b: b["dualidad"]["casos"]["celda24"].__setitem__(
                "s", 9))

    def test_mutacion_diamante(self):
        self._mutado(
            lambda b: b["diamante"].__setitem__("fallos", 1))

    def test_mutacion_invar_proy(self):
        self._mutado(
            lambda b: b["invar_proy"]["singular_k33"].__setitem__(
                "cambia", False))

    def test_mutacion_pegado(self):
        self._mutado(
            lambda b: b["pegado"]["casos"]["cubo_cubo"].__setitem__(
                "dof_R", 14))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["dualidad"]["casos"]["celda16"].__setitem__(
                "rankPhi", 3),
            recalcular=True)

    def test_cli_rechaza_mutacion(self):
        proceso = subprocess.run(
            [sys.executable, "-B",
             os.path.join(RAIZ, "puente.py"), "--mutacion"],
            capture_output=True, text=True, cwd=RAIZ)
        self.assertEqual(proceso.returncode, 1, proceso.stdout)
        self.assertIn("mutacion: detectada", proceso.stdout)

    def test_autonomo_rechaza_mutacion(self):
        mutado = self._mutado(
            lambda b: b["pegado"]["casos"]["dos_colineales"].__setitem__(
                "s", 1))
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
            self.assertIn("gac_", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.30.0")


if __name__ == "__main__":
    unittest.main()
