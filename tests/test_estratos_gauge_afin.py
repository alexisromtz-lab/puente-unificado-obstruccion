"""Pruebas de estratos, gauge y capa afin (``H_UNI_114``-``H_UNI_119``)."""

import json
import os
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
    estado_progresivo as epg,
    estratos_gauge_afin as ega,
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

CLAVE = "estratos_gauge_afin"
LEYES = ("H_UNI_114", "H_UNI_115", "H_UNI_116", "H_UNI_117", "H_UNI_118",
         "H_UNI_119")
CASOS_AFINES = {"k5", "k6", "conica", "dieciseis_celdas",
                "veinticuatro_celdas"}
CLAVES_AFIN = {
    "vertices", "aristas", "dimension", "determinante",
    "identidad_rigidez", "base_identica", "direcciones", "rango",
    "rango_imagen", "autotensiones", "autotensiones_imagen",
    "grados_internos", "grados_internos_imagen", "omega_identicas",
}
CLAVES_ESCALAR = {
    "autotensiones", "tau", "traza", "traza_doble_tau", "inercias",
    "proyeccion_inyectiva", "tau_nulo", "todas_indefinidas", "todas_psd",
}
CLAVES_SOPORTE = {"rango", "dim_ker", "dim_interna", "moviles", "fijos"}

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


class PruebasAfin(Base):
    def test_claves(self):
        self.assertEqual(
            set(self.bloque),
            {"afin", "soporte", "escalar", "gauge", "rango_uno", "h5",
             "leyes", "todas", "limites"})

    def test_cinco_casos(self):
        self.assertEqual(set(self.bloque["afin"]), CASOS_AFINES)
        for nombre, dato in self.bloque["afin"].items():
            self.assertEqual(set(dato), CLAVES_AFIN, nombre)
            self.assertEqual(dato["determinante"], 3, nombre)
            self.assertTrue(dato["identidad_rigidez"], nombre)
            self.assertTrue(dato["base_identica"], nombre)
            self.assertTrue(dato["omega_identicas"], nombre)
            self.assertEqual(dato["rango"], dato["rango_imagen"], nombre)
            self.assertEqual(dato["autotensiones"],
                             dato["autotensiones_imagen"], nombre)
            self.assertEqual(dato["grados_internos"],
                             dato["grados_internos_imagen"], nombre)

    def test_dimensiones(self):
        esperado = {
            "k5": (5, 10, 3),
            "k6": (6, 15, 3),
            "conica": (6, 9, 3),
            "dieciseis_celdas": (8, 24, 4),
            "veinticuatro_celdas": (24, 96, 4),
        }
        for nombre, (vertices, aristas, dimension) in esperado.items():
            dato = self.bloque["afin"][nombre]
            self.assertEqual(dato["vertices"], vertices, nombre)
            self.assertEqual(dato["aristas"], aristas, nombre)
            self.assertEqual(dato["dimension"], dimension, nombre)

    def test_invariantes(self):
        esperado = {
            "k5": (9, 1),
            "k6": (12, 3),
            "conica": (8, 1),
            "dieciseis_celdas": (22, 2),
            "veinticuatro_celdas": (86, 10),
        }
        for nombre, (rango, autos) in esperado.items():
            dato = self.bloque["afin"][nombre]
            self.assertEqual(dato["rango"], rango, nombre)
            self.assertEqual(dato["autotensiones"], autos, nombre)
            self.assertEqual(dato["direcciones"], autos, nombre)

    def test_soporte_euclideo(self):
        soporte = self.bloque["soporte"]
        self.assertEqual(soporte["grafo"],
                         "dodecaedro_refuerzo_sin_arista")
        self.assertEqual(soporte["vertices"], 20)
        self.assertEqual(soporte["aristas"], 53)
        for nombre in ("base", "diag_2_1_1", "diag_1_2_1", "diag_1_1_2",
                       "reflexion_ortogonal"):
            self.assertEqual(set(soporte[nombre]), CLAVES_SOPORTE, nombre)
            self.assertEqual(soporte[nombre]["rango"], 53, nombre)
            self.assertEqual(soporte[nombre]["dim_interna"], 1, nombre)
        self.assertEqual(soporte["base"]["moviles"], list(range(19)))
        self.assertEqual(soporte["base"]["fijos"], [19])
        self.assertEqual(soporte["diag_2_1_1"]["moviles"], list(range(20)))
        self.assertEqual(soporte["diag_2_1_1"]["fijos"], [])
        self.assertEqual(soporte["reflexion_ortogonal"]["moviles"],
                         list(range(19)))

    def test_recomputo(self):
        self.assertEqual(ega.afin_invariancia(), self.bloque["afin"])
        self.assertEqual(ega.soporte_no_afin(), self.bloque["soporte"])


class PruebasObstruccion(Base):
    def test_cinco_casos(self):
        casos = self.bloque["escalar"]["casos"]
        self.assertEqual(set(casos), CASOS_AFINES)
        for nombre, dato in casos.items():
            self.assertEqual(set(dato), CLAVES_ESCALAR, nombre)
            self.assertTrue(dato["traza_doble_tau"], nombre)
            self.assertTrue(dato["proyeccion_inyectiva"], nombre)

    def test_traza_doble_tau(self):
        for nombre, dato in self.bloque["escalar"]["casos"].items():
            for tau in dato["tau"]:
                self.assertIn(tau, ("-2", "0", "3/5", "4"), nombre)
            for traza in dato["traza"]:
                self.assertIn(traza, ("-4", "0", "6/5", "8"), nombre)

    def test_tau_nulo_indefinido(self):
        casos = self.bloque["escalar"]["casos"]
        for nombre in ("dieciseis_celdas", "veinticuatro_celdas"):
            self.assertTrue(casos[nombre]["tau_nulo"], nombre)
            self.assertTrue(casos[nombre]["todas_indefinidas"], nombre)
            self.assertFalse(casos[nombre]["todas_psd"], nombre)
        self.assertTrue(casos["k5"]["todas_psd"])
        self.assertEqual(casos["k5"]["tau"], ["4"])
        self.assertEqual(casos["k5"]["inercias"], [[1, 0, 4]])

    def test_conica_indefinida(self):
        conica = self.bloque["escalar"]["casos"]["conica"]
        self.assertEqual(conica["tau"], ["3/5"])
        self.assertEqual(conica["traza"], ["6/5"])
        self.assertTrue(conica["todas_indefinidas"])
        self.assertEqual(conica["inercias"], [[2, 1, 3]])

    def test_k6_uniforme(self):
        uniforme = self.bloque["escalar"]["k6_uniforme"]
        self.assertEqual(uniforme["omega_arista"], "2")
        self.assertEqual(uniforme["omega_diagonal"], "-4")
        self.assertEqual(uniforme["tau"], "12")
        self.assertEqual(uniforme["traza"], "24")
        self.assertEqual(uniforme["inercia"], [2, 0, 4])
        self.assertTrue(uniforme["semidefinida"])

    def test_recomputo(self):
        self.assertEqual(json_canonico(ega.obstruccion_escalar()),
                         json_canonico(self.bloque["escalar"]))


class PruebasGauge(Base):
    def test_escala(self):
        escala = self.bloque["gauge"]["escala"]
        self.assertEqual(set(escala),
                         {"k5", "k6", "conica", "dieciseis_celdas"})
        for nombre, dato in escala.items():
            self.assertTrue(dato["rango_invariante"], nombre)
            self.assertTrue(dato["inercia_esperada"], nombre)
            self.assertEqual(set(dato["escalas"]), {"-1", "3", "5/2"},
                             nombre)
            for factor, registro in dato["escalas"].items():
                self.assertTrue(registro["proporcional"], nombre)
                self.assertEqual(registro["rango"], dato["rango"], nombre)
                self.assertEqual(registro["inercia"],
                                 registro["inercia_esperada"], nombre)

    def test_signo_permuta_inercia(self):
        for nombre, dato in self.bloque["gauge"]["escala"].items():
            base = dato["escalas"]["3"]["inercia"]
            negada = dato["escalas"]["-1"]["inercia"]
            self.assertEqual(negada, [base[1], base[0], base[2]], nombre)

    def test_proyector(self):
        proyector = self.bloque["gauge"]["proyector"]
        self.assertEqual(set(proyector),
                         {"k5", "k6_rango_uno", "k6_rango_dos",
                          "k6_uniforme", "conica", "dieciseis_celdas"})
        self.assertTrue(proyector["k5"]["cumple"])
        self.assertTrue(proyector["k6_rango_uno"]["cumple"])
        self.assertTrue(proyector["k6_uniforme"]["cumple"])
        self.assertFalse(proyector["k6_rango_dos"]["cumple"])
        self.assertFalse(proyector["conica"]["cumple"])
        self.assertFalse(proyector["dieciseis_celdas"]["cumple"])
        for nombre, dato in proyector.items():
            self.assertEqual(dato["cumple"], dato["rango"] == 1
                             or (nombre == "k6_uniforme"), nombre)

    def test_censo(self):
        censo = self.bloque["gauge"]["censo"]
        self.assertEqual(censo["automorfismos"], 36)
        self.assertEqual(censo["menores"], {"17": 16, "35": 20})
        self.assertEqual(censo["inercias"], {"1,2,3": 16, "2,1,3": 20})
        self.assertEqual(censo["factores"],
                         {"-1/3": 8, "-2/3": 8, "1": 8, "1/3": 4, "1/4": 4,
                          "5/3": 4})
        self.assertEqual(censo["signos"],
                         {"-1|17": 8, "-1|35": 10, "1|17": 8, "1|35": 10})

    def test_signo_no_clasifica(self):
        censo = self.bloque["gauge"]["censo"]
        self.assertEqual(censo["signos"]["1|35"], 10)
        self.assertEqual(censo["signos"]["1|17"], 8)
        self.assertEqual(censo["signos"]["-1|35"], 10)
        self.assertEqual(censo["signos"]["-1|17"], 8)

    def test_omega_y_negada(self):
        omega = self.bloque["gauge"]["censo"]["omega"]
        self.assertEqual(omega["menores"], 35)
        self.assertEqual(omega["inercia"], [2, 1, 3])
        self.assertEqual(omega["menores_negada"], 17)
        self.assertEqual(omega["inercia_negada"], [1, 2, 3])
        self.assertTrue(omega["escala_positiva_preserva"])

    def test_recomputo(self):
        self.assertEqual(ega.escala_omega(), self.bloque["gauge"]["escala"])
        self.assertEqual(ega.proyector_escalado(),
                         self.bloque["gauge"]["proyector"])
        self.assertEqual(ega.censo_automorfismos(),
                         self.bloque["gauge"]["censo"])


class PruebasRangoUno(Base):
    def test_k6(self):
        k6 = self.bloque["rango_uno"]["k6"]
        self.assertEqual(k6["autotensiones"], 3)
        self.assertEqual(k6["aisladas"], 3)
        self.assertEqual(k6["soportes"],
                         [[0, 1, 2, 3], [0, 1, 4, 5], [2, 3, 4, 5]])
        self.assertTrue(k6["en_S"])
        self.assertTrue(k6["generan_S"])
        self.assertEqual(k6["dimension_generada"], 3)
        self.assertEqual(k6["rangos"], [1, 1, 1])
        self.assertEqual(k6["inercias"], [[1, 0, 5], [1, 0, 5], [1, 0, 5]])
        self.assertEqual(k6["subconjuntos"], 22)
        self.assertEqual(k6["candidatos"], 3)

    def test_familia_veronese_k6(self):
        k6 = self.bloque["rango_uno"]["k6"]
        self.assertTrue(k6["infinitas"])
        self.assertEqual(len(k6["familias"]), 1)
        familia = k6["familias"][0]
        self.assertEqual(familia["vertices"], [0, 1, 2, 3, 4, 5])
        self.assertEqual(familia["dependencias"], 2)
        self.assertEqual(familia["rango"], 1)
        self.assertEqual(familia["inercia"], [1, 0, 5])
        self.assertTrue(familia["en_S"])
        self.assertEqual(familia["soporte"], 6)

    def test_familia_excluye_los_aislados(self):
        k6 = self.bloque["rango_uno"]["k6"]
        aislados = {tuple(soporte) for soporte in k6["soportes"]}
        for familia in k6["familias"]:
            self.assertNotIn(tuple(familia["vertices"]), aislados)
        self.assertEqual(
            self.bloque["rango_uno"]["codim2"]["k5"]["familias"], [])

    def test_cota_generica(self):
        k6 = self.bloque["rango_uno"]["k6"]
        self.assertEqual(k6["tuplas_con_cero"], {"5": 6, "6": 1})
        for soporte in k6["soportes"]:
            self.assertEqual(len(soporte), 4)

    def test_k5(self):
        k5 = self.bloque["rango_uno"]["k5"]
        self.assertEqual(k5["aisladas"], 1)
        self.assertEqual(k5["familias"], [])
        self.assertEqual(k5["soportes"], [[0, 1, 2, 3, 4]])
        self.assertEqual(k5["subconjuntos"], 6)

    def test_codim2(self):
        codim = self.bloque["rango_uno"]["codim2"]
        self.assertEqual(set(codim), {"k5", "k6"})
        for nombre, dato in codim.items():
            self.assertEqual(dato["rango"], 1, nombre)
            self.assertEqual(dato["aisladas"], dato["autotensiones"],
                             nombre)

    def test_recomputo(self):
        self.assertEqual(json_canonico(ega.teorema_rango_uno()),
                         json_canonico(self.bloque["rango_uno"]))


class PruebasH5(Base):
    def test_base(self):
        base = self.bloque["h5"]["base"]
        self.assertEqual(base["vertices"], 6)
        self.assertEqual(base["aristas"], 11)
        self.assertEqual(base["rango"], 11)
        self.assertEqual(base["autotensiones"], 0)
        self.assertEqual(base["grados_internos"], 1)
        self.assertEqual(base["dim_interna"], 1)
        self.assertEqual(base["soporte"], [0, 1, 2, 3, 4, 5])

    def test_variantes(self):
        h5 = self.bloque["h5"]
        self.assertEqual(set(h5["variantes"]), {"1/7", "1/3", "2/5"})
        for nombre, dato in h5["variantes"].items():
            self.assertFalse(dato["afin_equivalente"], nombre)
            self.assertEqual(dato["rango"], 11, nombre)
            self.assertEqual(dato["grados_internos"], 1, nombre)
            self.assertEqual(dato["soporte"], [0, 1, 2, 3, 4, 5], nombre)
        self.assertTrue(h5["mismo_atlas"])
        self.assertTrue(h5["ninguna_afin"])

    def test_recomputo(self):
        self.assertEqual(ega.refutacion_h5(), self.bloque["h5"])


class PruebasSintesis(Base):
    def test_leyes(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(set(leyes), set(LEYES))
        for nombre in LEYES:
            self.assertTrue(leyes[nombre]["se_cumple"], nombre)
            self.assertEqual(leyes[nombre]["nombre"], nombre)

    def test_detalle(self):
        leyes = self.bloque["leyes"]
        self.assertEqual(leyes["H_UNI_114"]["detalle"],
                         self.bloque["afin"])
        self.assertEqual(leyes["H_UNI_114"]["soporte"],
                         self.bloque["soporte"])
        self.assertEqual(leyes["H_UNI_115"]["detalle"],
                         self.bloque["escalar"]["casos"])
        self.assertEqual(leyes["H_UNI_115"]["k6_uniforme"],
                         self.bloque["escalar"]["k6_uniforme"])
        self.assertEqual(leyes["H_UNI_116"]["escala"],
                         self.bloque["gauge"]["escala"])
        self.assertEqual(leyes["H_UNI_116"]["proyector"],
                         self.bloque["gauge"]["proyector"])
        self.assertEqual(leyes["H_UNI_116"]["censo"],
                         self.bloque["gauge"]["censo"])
        self.assertEqual(leyes["H_UNI_117"]["detalle"],
                         self.bloque["rango_uno"])
        self.assertEqual(leyes["H_UNI_118"]["detalle"], self.bloque["h5"])

    def test_cierre(self):
        cierre = self.bloque["leyes"]["H_UNI_119"]
        self.assertTrue(cierre["sin_float"])
        self.assertTrue(cierre["sin_rutas_absolutas"])
        self.assertTrue(cierre["leyes_ok"])
        self.assertTrue(cierre["determinista"])
        self.assertTrue(cierre["se_cumple"])
        self.assertEqual(cierre["indice_progresivo"],
                         "ESTADO_PROGRESIVO_PUENTE.json")

    def test_limites(self):
        self.assertEqual(
            self.bloque["limites"],
            {"casos_afines": 5, "casos_escalar": 5, "automorfismos": 36,
             "direcciones_aisladas": 3, "familias_rango_uno": 1,
             "variantes_h5": 3, "leyes": 6})

    def test_todas(self):
        self.assertTrue(self.bloque["todas"])
        self.assertTrue(all(ley["se_cumple"]
                            for ley in self.bloque["leyes"].values()))

    def test_determinista(self):
        otro = ega.construir_estratos_gauge_afin()
        self.assertEqual(json_canonico(otro), json_canonico(self.bloque))

    def test_sin_float_ni_rutas(self):
        self.assertFalse(contiene_float(self.bloque))
        self.assertFalse(contiene_ruta_absoluta(self.bloque))

    def test_aritmetica_exacta(self):
        texto = json_canonico(self.bloque)
        self.assertNotIn("e-", texto)
        # Los enunciados son prosa y llevan puntos; lo que se prohibe es un
        # literal decimal (float disfrazado de cadena numerica).
        self.assertNotRegex(texto, r"\d\.\d")


class PruebasRecibo(Base):
    def test_bloque_registrado(self):
        self.assertIn(CLAVE, self.recibo)
        self.assertEqual(json_canonico(self.recibo[CLAVE]),
                         json_canonico(self.bloque))
        self.assertEqual(self.recibo["version"], "0.27.0")

    def test_sello(self):
        self.assertTrue(verificar_sello(self.recibo))

    def test_estructura(self):
        resultado = verificar_estructura(self.recibo)
        self.assertTrue(resultado["ok"])
        nombres = {c["comprobacion"] for c in resultado["comprobaciones"]}
        for requerido in ("est_presente", "est_claves", "est_afin",
                          "est_soporte", "est_escalar", "est_escala",
                          "est_proyector", "est_censo", "est_rango_uno",
                          "est_h5", "est_leyes", "est_cierre",
                          "est_limites", "est_todas"):
            self.assertIn(requerido, nombres)

    def test_recomputo_autonomo(self):
        datos = autonomo._ega_datos()
        self.assertEqual(datos["afin"], self.bloque["afin"])
        self.assertEqual(datos["soporte"], self.bloque["soporte"])
        self.assertEqual(datos["escalar"], self.bloque["escalar"])
        self.assertEqual(datos["gauge"], self.bloque["gauge"])
        self.assertEqual(datos["rango_uno"], self.bloque["rango_uno"])
        self.assertEqual(datos["h5"], self.bloque["h5"])
        self.assertEqual(datos["limites"], self.bloque["limites"])


class PruebasIndice(Base):
    """Indice progresivo ``ESTADO_PROGRESIVO_PUENTE.json`` (H_UNI_119)."""

    def test_estructura_base(self):
        base = epg.estructura()
        self.assertEqual(base["esquema"], "ESTADO_PROGRESIVO_PUENTE")
        self.assertEqual(base["version"], "0.27.0")
        self.assertEqual(base["versiones"],
                         ["v0.%d.0" % i for i in range(1, 28)])
        self.assertEqual(base["leyes"],
                         ["H_UNI_%d" % i for i in range(1, 135)])
        self.assertEqual(base["conteos"]["versiones"], 27)
        self.assertEqual(base["conteos"]["leyes"], 134)
        self.assertEqual(base["conteos"]["fundacionales"], 4)
        self.assertEqual(base["conteos"]["teoremas"], 130)

    def test_indice_desde_recibo(self):
        indice = epg.estado_progresivo(self.recibo)
        self.assertEqual(indice["leyes"],
                         ["H_UNI_%d" % i for i in range(1, 135)])
        self.assertTrue(indice["conteos"]["sin_duplicados"])
        self.assertTrue(indice["conteos"]["sin_huecos"])
        self.assertEqual(indice["conteos"]["leyes_verificadas"], 134)
        planas = [ley for version in indice["versiones"]
                  for ley in indice["leyes_por_version"][version]]
        self.assertEqual(sorted(planas), sorted(indice["leyes"]))
        self.assertEqual(indice["invariantes"]["automorfismos_k33"], 36)

    def test_reparto_coincide_con_recibo(self):
        indice = epg.estado_progresivo(self.recibo)
        for version, claves in indice["bloques"].items():
            if version == "v0.1.0":
                self.assertEqual(indice["leyes_por_version"][version],
                                 ["H_UNI_1", "H_UNI_2", "H_UNI_3",
                                  "H_UNI_4"])
                continue
            esperadas = []
            for clave in claves:
                esperadas.extend(
                    nombre for nombre in self.recibo[clave]["leyes"]
                    if nombre.startswith("H_UNI_"))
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
        indice["leyes_por_version"]["v0.23.0"] = ["H_UNI_98"]
        indice["conteos"]["leyes_verificadas"] = 118
        comprobaciones = autonomo._indice_comprobaciones(
            self.recibo, indice)
        self.assertFalse(all(ok for _, ok, _ in comprobaciones))

    def test_cli_estado_determinista(self):
        with tempfile.TemporaryDirectory() as tmp:
            a = os.path.join(tmp, "a.json")
            b = os.path.join(tmp, "b.json")
            for ruta in (a, b):
                proceso = subprocess.run(
                    [sys.executable, "-B",
                     os.path.join(RAIZ, "puente.py"), "--estado", ruta],
                    capture_output=True, text=True, cwd=RAIZ)
                self.assertEqual(proceso.returncode, 0, proceso.stdout)
            with open(a, "rb") as fa, open(b, "rb") as fb:
                self.assertEqual(fa.read(), fb.read())
            with open(os.path.join(RAIZ,
                                   "ESTADO_PROGRESIVO_PUENTE.json"),
                      "rb") as fh:
                self.assertEqual(fh.read(), open(a, "rb").read())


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

    def test_mutacion_afin(self):
        self._mutado(
            lambda b: b["afin"]["k5"].__setitem__("rango", 8))

    def test_mutacion_identidad_rigidez(self):
        self._mutado(
            lambda b: b["afin"]["k6"].__setitem__(
                "identidad_rigidez", False))

    def test_mutacion_soporte(self):
        self._mutado(
            lambda b: b["soporte"]["diag_2_1_1"].__setitem__(
                "moviles", list(range(19))))

    def test_mutacion_escalar(self):
        self._mutado(
            lambda b: b["escalar"]["casos"]["k5"].__setitem__(
                "tau", ["0"]))

    def test_mutacion_escala(self):
        self._mutado(
            lambda b: b["gauge"]["escala"]["k5"]["escalas"]["3"]
            .__setitem__("rango", 2))

    def test_mutacion_proyector(self):
        self._mutado(
            lambda b: b["gauge"]["proyector"]["conica"].__setitem__(
                "cumple", True))

    def test_mutacion_censo(self):
        self._mutado(
            lambda b: b["gauge"]["censo"]["menores"].__setitem__("35", 16))

    def test_mutacion_rango_uno(self):
        self._mutado(
            lambda b: b["rango_uno"]["k6"].__setitem__("aisladas", 2))

    def test_mutacion_h5(self):
        self._mutado(
            lambda b: b["h5"]["variantes"]["1/7"].__setitem__(
                "afin_equivalente", True))

    def test_mutacion_leyes(self):
        def mutar(bloque):
            for nombre in LEYES:
                bloque["leyes"][nombre]["se_cumple"] = False
            bloque["todas"] = False
        self._mutado(mutar)

    def test_mutacion_y_recomputo_falla(self):
        self._mutado(
            lambda b: b["gauge"]["censo"]["menores"].__setitem__("17", 20),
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
            lambda b: b["rango_uno"]["k6"].__setitem__(
                "tuplas_con_cero", {"5": 5, "6": 1}))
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
            self.assertIn("est_", proceso.stdout)

    def test_version(self):
        self.assertEqual(__version__, "0.27.0")


if __name__ == "__main__":
    unittest.main()
