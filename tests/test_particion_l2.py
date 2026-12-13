"""Pruebas exactas de la partición ``L/2L`` (preparación ``v0.45.0``).

Corrigen el conteo ``16 + 240``: la partición real es ``1 + 135 + 120`` y las
``240`` raíces ocupan sólo ``120`` cosets.
"""

from __future__ import annotations

import os
import sys
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado import particion_l2 as pl  # noqa: E402
from puente_unificado.exacto import (  # noqa: E402
    contiene_float,
    contiene_ruta_absoluta,
)


class ParticionTest(unittest.TestCase):
    def test_resumen_exacto(self):
        r = pl.resumen()
        self.assertEqual(r["dim"], 8)
        self.assertEqual(r["cosets"], 256)
        self.assertEqual(r["q0"], 136)
        self.assertEqual(r["q4"], 120)
        self.assertEqual(r["raices_vectores"], 240)
        self.assertEqual(r["raices_cosets"], 120)
        self.assertEqual(r["norma8_vectores"], 2160)
        self.assertEqual(r["norma8_cosets"], 135)
        self.assertEqual(r["det_l"], 16)

    def test_particion_completa(self):
        """``1 + 135 + 120 = 256`` y sin solapamientos."""
        r = pl.resumen()
        self.assertEqual(r["cero"] + r["norma8_cosets"] + r["raices_cosets"],
                         r["cosets"])
        self.assertTrue(r["q0_cero_mas_norma8"])
        self.assertTrue(r["q4_raices"])
        self.assertEqual(r["solapamiento_raices_norma8"], 0)

    def test_solo_dos_valores_de_q(self):
        q = pl.datos()["q"]
        self.assertEqual(set(q.values()), {0, 4})

    def test_forma_bilineal_no_degenerada(self):
        m = pl.matriz_bilineal()
        self.assertEqual(len(m), 8)
        self.assertEqual(pl.rango_f2(m), 8)
        for i in range(8):
            for j in range(8):
                self.assertEqual(m[i][j], m[j][i])

    def test_refinamiento_cuadratico(self):
        self.assertTrue(pl.refinamiento_cuadratico())


class PesosTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        d = pl.datos()
        cls.cero = d["cero"]
        cls.raiz = next(iter(d["cos_raices"]))
        cls.marco = next(iter(d["cos8"]))

    def test_peso_coset(self):
        self.assertEqual(pl.peso_coset(self.cero), 0)
        self.assertEqual(pl.peso_coset(self.raiz), 4)
        self.assertEqual(pl.peso_coset(self.marco), 8)

    def test_inadmisibles(self):
        c, r, f = self.cero, self.raiz, self.marco
        for tupla in ((r, c, c), (f, c, c), (r, r, c),
                      (r, f, c), (r, r, r)):
            self.assertFalse(pl.admisible(tupla), tupla)

    def test_admisibles(self):
        c, r, f = self.cero, self.raiz, self.marco
        for tupla in ((c, c, c), (f, f, c), (r, r, f),
                      (r, f, f), (f, f, f)):
            self.assertTrue(pl.admisible(tupla), tupla)

    def test_distribucion_de_pesos(self):
        dist = pl.distribucion_pesos()
        self.assertEqual(sum(dist.values()), 2 ** 24)
        self.assertEqual(dist[0], 1)
        self.assertEqual(dist[4], 360)
        self.assertEqual(dist[8], 43605)
        self.assertEqual(dist[12], 1825200)
        self.assertEqual(dist[16], 54675 + 5832000)
        self.assertEqual(dist[20], 6561000)
        self.assertEqual(dist[24], 2460375)
        prohibidos = dist[4] + dist[8] + dist[12]
        self.assertEqual(prohibidos, 1869165)
        self.assertEqual(dist[0] + sum(dist[w] for w in (16, 20, 24)),
                         2 ** 24 - prohibidos)

    def test_tupla_de_longitud_incorrecta(self):
        with self.assertRaises(ValueError):
            pl.peso_tupla((self.cero, self.cero))


class LimpiezaTest(unittest.TestCase):
    def test_sin_float_ni_rutas(self):
        r = pl.resumen()
        self.assertFalse(contiene_float(r))
        self.assertFalse(contiene_ruta_absoluta(r))

    def test_determinista(self):
        self.assertEqual(pl.resumen(), pl.resumen())


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
