"""Pruebas del bloque ``v0.31.0``: theta de E8, 600-celdas y ``W(H4)``.

Cubren ``H_UNI_145``-``H_UNI_147`` del modulo ``icosianos_e8``.  Los
recomputos de las pruebas no usan las funciones de datos del propio bloque
salvo donde se indica: reconstruyen las clases con la transformacion de
Smith, cuentan los cliques con la tabla del grupo y verifican el nucleo de
la accion izquierda-derecha por pares.
"""

import json
import os
import sys
import unittest
from fractions import Fraction
from unittest import mock

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))
sys.path.insert(0, RAIZ)

from puente_unificado import icosianos_e8 as ie  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
    json_canonico,
)
from puente_unificado.representacion_icosiana import (  # noqa: E402
    _coordenadas,
    _q_conj,
    _q_mul,
    _q_re,
    datos_grafo,
    datos_grupo,
)
from puente_unificado.rigidez_grados_libertad_platonica import _F5  # noqa: E402

CLAVE = "icosianos_e8"
LEYES = ("H_UNI_145", "H_UNI_146", "H_UNI_147")

_CACHE = {}


def _bloque():
    if "bloque" not in _CACHE:
        _CACHE["bloque"] = ie.construir_icosianos_e8()
    return _CACHE["bloque"]


def _clasificador():
    if "clasificador" not in _CACHE:
        unidades, dobladas = ie._raices()
        _CACHE["clasificador"] = ie._clasificador(
            sorted(set(unidades) | set(dobladas)))
        _CACHE["raices"] = (unidades, dobladas)
    return _CACHE["clasificador"]


def _cuenta_por_clase(cota):
    """Cuenta vectores de ``sum u_k^2 <= cota`` por nivel y clase exacta."""
    clasificador = _clasificador()
    clase = clasificador["clase"]
    conteo = {}
    valores = [0] * 8

    def recorrer(k, suma):
        if k == 8:
            clave = (suma, clase(tuple(valores)))
            conteo[clave] = conteo.get(clave, 0) + 1
            return
        tope = 0
        while (tope + 1) ** 2 <= cota - suma:
            tope += 1
        for x in range(-tope, tope + 1):
            valores[k] = x
            recorrer(k + 1, suma + x * x)

    recorrer(0, 0)
    return conteo


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bloque = _bloque()


class PruebasSerieTheta(Base):
    def test_raices(self):
        datos = self.bloque["serie_theta"]
        self.assertEqual(datos["raices"], 240)
        self.assertEqual(datos["unidades"], 120)
        self.assertEqual(datos["phi_unidades"], 120)
        self.assertTrue(datos["disjuntas"])
        self.assertEqual(datos["normas"], [4])

    def test_reticulo(self):
        datos = self.bloque["serie_theta"]
        self.assertEqual(datos["invariantes"], [1, 1, 1, 1, 2, 2, 2, 2])
        self.assertEqual(datos["indice"], 16)
        self.assertEqual(datos["clases"], 16)
        self.assertTrue(datos["dos_en_red"])

    def test_reparto(self):
        datos = self.bloque["serie_theta"]
        self.assertEqual(datos["clases_por_nivel"], [8, 8, 8, 8])
        self.assertEqual(datos["theta_clase_cero"],
                         [240, 2160, 6720, 17520])
        self.assertEqual(datos["theta_otras"], [[128, 1024, 3584, 8192]])
        self.assertEqual(datos["otras_cuentas"], 7)
        self.assertEqual(datos["minimales_cero"], 240)

    def test_r8(self):
        datos = self.bloque["serie_theta"]
        self.assertEqual(datos["r8"], [1136, 9328, 31808, 74864])
        self.assertEqual(datos["r8"], datos["r8_formula"])
        for nivel, total, cero, otro in zip(
                datos["niveles"], datos["r8"], datos["theta_clase_cero"],
                datos["theta_otras"][0]):
            self.assertEqual(total, cero + 7 * otro, nivel)

    def test_formula_r8_directa(self):
        # Conteo combinatorio de Z^8 en normas 1, 2, 3, 4.
        self.assertEqual(ie._r8(1), 2 * 8)
        self.assertEqual(ie._r8(2), 4 * 28)
        self.assertEqual(ie._r8(3), 8 * 56)
        self.assertEqual(ie._r8(4), 2 * 8 + 16 * 70)
        self.assertEqual(ie._r8(4), 1136)

    def test_reparto_independiente(self):
        # Recomputo sin el atajo de paridad: clase exacta de cada vector.
        conteo = _cuenta_por_clase(8)
        clasificador = _clasificador()
        cero = clasificador["cero"]
        datos = self.bloque["serie_theta"]
        for k, nivel in enumerate((4, 8)):
            self.assertEqual(conteo.get((nivel, cero), 0),
                             datos["theta_clase_cero"][k], nivel)
        clases = {clave[1] for clave in conteo
                  if clave[0] in (4, 8) and clave[1] != cero}
        self.assertEqual(len(clases), 7)
        for clase in clases:
            for k, nivel in enumerate((4, 8)):
                self.assertEqual(conteo.get((nivel, clase), 0),
                                 datos["theta_otras"][0][k], (clase, nivel))
        # En los niveles impares aparecen las otras ocho clases (una por
        # cada vector de paridad impar), todas con igual multiplicidad.
        for nivel in (1, 3, 5, 7):
            del_nivel = {clave[1]: valor for clave, valor in conteo.items()
                         if clave[0] == nivel}
            self.assertEqual(len(del_nivel), 8, nivel)
            self.assertEqual(len(set(del_nivel.values())), 1, nivel)
            self.assertNotIn(cero, del_nivel)

    def test_minimales_son_raices(self):
        clasificador = _clasificador()
        unidades, dobladas = _CACHE["raices"]
        raices = set(unidades) | set(dobladas)
        self.assertEqual(len(raices), 240)
        for u in raices:
            self.assertEqual(sum(x * x for x in u), 4)
            self.assertEqual(clasificador["clase"](u), clasificador["cero"])

    def test_mutacion_indice(self):
        mutado = dict(ie.datos_theta(), indice=8)
        with mock.patch.object(ie, "datos_theta", return_value=mutado):
            self.assertFalse(ie.ley_theta()["se_cumple"])

    def test_mutacion_serie(self):
        mutado = dict(ie.datos_theta(), theta_clase_cero=[240, 2160, 6720, 0])
        with mock.patch.object(ie, "datos_theta", return_value=mutado):
            self.assertFalse(ie.ley_theta()["se_cumple"])


class PruebasCeldas(Base):
    def test_incidencia(self):
        datos = self.bloque["celdas_combinatorias"]
        self.assertEqual(datos["f_vector"], [120, 720, 1200, 600])
        self.assertEqual(datos["euler"], 0)
        self.assertEqual(datos["celdas_por_vertice"], [20])
        self.assertEqual(datos["celdas_por_arista"], [5])
        self.assertEqual(datos["celdas_por_triangulo"], [2])
        self.assertTrue(datos["regular"])

    def test_distribucion(self):
        datos = self.bloque["celdas_combinatorias"]["distribucion"]
        self.assertEqual(sum(datos.values()), 120 * 119 // 2)
        self.assertEqual(datos["1/2"], 1200)
        self.assertEqual(datos["0"], 1800)
        self.assertEqual(datos["-1"], 60)
        self.assertEqual(datos["1/4+1/4*r5"], 720)
        self.assertEqual(datos["1/4-1/4*r5"], 720)
        self.assertEqual(datos["-1/2"], 1200)
        self.assertEqual(datos["-1/4+1/4*r5"], 720)
        self.assertEqual(datos["-1/4-1/4*r5"], 720)

    def test_enlace_icosaedrico(self):
        datos = datos_grupo()
        n = len(datos["vertices"])
        aristas = set(datos_grafo()["aristas"])
        self.assertEqual(len(aristas), 720)
        for v in range(n):
            vecinos = [i for i in range(n) if i != v and
                       (min(i, v), max(i, v)) in aristas]
            self.assertEqual(len(vecinos), 12)
            enlaces = {(min(a, b), max(a, b))
                       for a in vecinos for b in vecinos
                       if a < b and (a, b) in aristas}
            self.assertEqual(len(enlaces), 30)
            triangulos = sum(1 for a in vecinos for b in vecinos
                             for c in vecinos
                             if a < b < c and (a, b) in aristas
                             and (a, c) in aristas and (b, c) in aristas)
            self.assertEqual(triangulos, 20)

    def test_reconstruccion_independiente(self):
        datos = datos_grupo()
        vertices = datos["vertices"]
        n = len(vertices)
        aristas = set(datos_grafo()["aristas"])
        triangulos = set()
        celdas = set()
        for i, j in aristas:
            comunes = {k for k in range(n)
                       if k > j and (min(i, k), max(i, k)) in aristas
                       and (min(j, k), max(j, k)) in aristas}
            for k in comunes:
                triangulos.add((i, j, k))
        for i, j, k in triangulos:
            comunes = {l for l in range(n)
                       if l > k and (min(i, l), max(i, l)) in aristas
                       and (min(j, l), max(j, l)) in aristas
                       and (min(k, l), max(k, l)) in aristas}
            for l in comunes:
                celdas.add((i, j, k, l))
        self.assertEqual(len(triangulos), 1200)
        self.assertEqual(len(celdas), 600)
        for celda in celdas:
            for a in range(4):
                for b in range(a + 1, 4):
                    producto = _q_re(_q_mul(vertices[celda[b]],
                                            _q_conj(vertices[celda[a]])))
                    self.assertEqual(producto, _F5(Fraction(1, 4),
                                                   Fraction(1, 4)))

    def test_mutacion_tetraedros(self):
        mutado = dict(ie.datos_celdas(), tetraedros=599)
        with mock.patch.object(ie, "datos_celdas", return_value=mutado):
            self.assertFalse(ie.ley_celdas()["se_cumple"])


class PruebasSimetria(Base):
    def setUp(self):
        self.datos = datos_grupo()
        self.tabla = self.datos["tabla"]
        self.n = len(self.datos["vertices"])

    def test_generadores(self):
        datos = self.bloque["grupo_simetria"]
        self.assertEqual(datos["ordenes_generadores"], [6, 10])
        self.assertEqual(datos["imagen"], 7200)
        self.assertEqual(datos["nucleo"], 2)

    def test_generan_el_grupo(self):
        datos = ie.datos_simetria()
        generadores = datos["generadores"]
        e = self.datos["identidad"]
        visto = {e}
        frontera = [e]
        while frontera:
            nueva = []
            for x in frontera:
                for g in generadores:
                    y = self.tabla[g][x]
                    if y not in visto:
                        visto.add(y)
                        nueva.append(y)
            frontera = nueva
        self.assertEqual(len(visto), 120)

    def test_nucleo_por_pares(self):
        tabla = self.tabla
        n = self.n
        triviales = []
        for g in range(n):
            fila = tabla[g]
            for h in range(n):
                if all(tabla[fila[i]][h] == i for i in range(n)):
                    triviales.append((g, h))
        self.assertEqual(len(triviales), 2)
        e = self.datos["identidad"]
        centro = set(self.datos["centro"])
        self.assertEqual({g for g, _ in triviales}, centro)
        self.assertEqual({h for _, h in triviales}, centro)
        self.assertIn((e, e), triviales)

    def test_reflexion(self):
        datos = self.datos
        vertices = datos["vertices"]
        indice = datos["indice"]
        reflejo = [indice[(-a, b, c, d)] for a, b, c, d in vertices]
        self.assertEqual(sorted(reflejo), list(range(self.n)))
        self.assertNotEqual(reflejo, list(range(self.n)))
        # r no es la accion de ningun par (g, h).
        tabla = self.tabla
        hallado = False
        for g in range(self.n):
            fila = tabla[g]
            for h in range(self.n):
                if reflejo[0] != tabla[fila[0]][h]:
                    continue
                if all(reflejo[i] == tabla[fila[i]][h]
                       for i in range(self.n)):
                    hallado = True
                    break
            if hallado:
                break
        self.assertFalse(hallado)

    def test_orden(self):
        datos = self.bloque["grupo_simetria"]
        self.assertEqual(datos["orden"], 14400)
        self.assertEqual(datos["cociente"], 2)
        self.assertEqual(datos["reflexiones_raiz"], 120)
        self.assertEqual(datos["orden_por_exponentes"], 14400)
        self.assertEqual(datos["exponentes"], [1, 11, 19, 29])
        self.assertEqual(datos["orden"], 2 * datos["imagen"])

    def test_mutacion_orden(self):
        mutado = dict(ie.datos_simetria(), orden=14399)
        with mock.patch.object(ie, "datos_simetria", return_value=mutado):
            self.assertFalse(ie.ley_simetria()["se_cumple"])

    def test_mutacion_imagen(self):
        mutado = dict(ie.datos_simetria(), imagen=7201)
        with mock.patch.object(ie, "datos_simetria", return_value=mutado):
            self.assertFalse(ie.ley_simetria()["se_cumple"])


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
            {"raices": 240, "indice": 16, "clases": 16,
             "puntos_bola": 306049, "aristas": 720, "triangulos": 1200,
             "tetraedros": 600, "celdas_por_arista": 5,
             "orden_W_H4": 14400, "leyes": 3})

    def test_todas(self):
        self.assertTrue(self.bloque["todas"])

    def test_determinista(self):
        otro = ie.construir_icosianos_e8()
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
            return isinstance(valor, (int, str))

        self.assertTrue(_exacto(self.bloque))

    def test_json_canonico(self):
        texto = json_canonico(self.bloque)
        self.assertEqual(json.loads(texto), json.loads(texto))
        self.assertEqual(json_canonico(json.loads(texto)), texto)

    def test_estructura_del_verificador(self):
        from puente_unificado.verificador import _estructura_ie

        comprobaciones = _estructura_ie(self.bloque)
        fallidas = [c["comprobacion"] for c in comprobaciones
                    if not c["se_cumple"]]
        self.assertEqual(fallidas, [])


if __name__ == "__main__":
    unittest.main()
