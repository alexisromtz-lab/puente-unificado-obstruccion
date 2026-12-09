"""Pruebas de extremo a extremo de la CLI y de los codigos de salida."""

import os
import subprocess
import sys
import tempfile
import unittest

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PY = sys.executable


def ejecutar(*args, cwd=RAIZ):
    return subprocess.run(
        [PY, "-B"] + list(args),
        cwd=cwd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )


class PruebasCLI(unittest.TestCase):
    def test_self_test_rc_cero(self):
        r = ejecutar("puente.py", "--self-test")
        self.assertEqual(r.returncode, 0, r.stdout)
        self.assertIn("self-test: OK", r.stdout)

    def test_ayuda_rc_cero(self):
        r = ejecutar("puente.py", "--help")
        self.assertEqual(r.returncode, 0, r.stdout)
        self.assertIn("--generar", r.stdout)
        self.assertIn("--verificar", r.stdout)

    def test_generar_verificar_y_autonomo(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "recibo.json")
            r = ejecutar("puente.py", "--generar", ruta)
            self.assertEqual(r.returncode, 0, r.stdout)
            self.assertTrue(os.path.exists(ruta))
            self.assertGreater(os.path.getsize(ruta), 1000)

            r = ejecutar("puente.py", "--verificar", ruta)
            self.assertEqual(r.returncode, 0, r.stdout)
            self.assertIn("verificacion: OK", r.stdout)

            r = ejecutar("verificar_unificacion_autonomo.py", ruta)
            self.assertEqual(r.returncode, 0, r.stdout)
            self.assertIn("verificador autonomo: OK", r.stdout)

    def test_mutacion_rc_uno(self):
        r = ejecutar("puente.py", "--mutacion")
        self.assertEqual(r.returncode, 1, r.stdout)
        self.assertIn("mutacion: detectada", r.stdout)

    def test_verificar_archivo_inexistente_rc_uno(self):
        r = ejecutar("puente.py", "--verificar", os.path.join(
            tempfile.gettempdir(), "no-existe-recibo-xyz.json"))
        self.assertEqual(r.returncode, 1)
        self.assertIn("no existe el recibo", r.stdout)

    def test_doble_emision_byte_a_byte(self):
        with tempfile.TemporaryDirectory() as tmp:
            a = os.path.join(tmp, "a.json")
            b = os.path.join(tmp, "b.json")
            self.assertEqual(ejecutar("puente.py", "--generar", a).returncode, 0)
            self.assertEqual(ejecutar("puente.py", "--generar", b).returncode, 0)
            with open(a, "rb") as fa, open(b, "rb") as fb:
                self.assertEqual(fa.read(), fb.read())

    def test_recibo_generado_no_contiene_home(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "recibo.json")
            self.assertEqual(ejecutar("puente.py", "--generar", ruta).returncode, 0)
            with open(ruta, "r", encoding="utf-8") as fh:
                texto = fh.read()
            marcas = ("/" + "Users/", "$" + "HOME", "/" + "home/")
            for marca in marcas:
                self.assertNotIn(marca, texto)

    def test_ayuda_menciona_version_nueva(self):
        r = ejecutar("puente.py", "--help")
        self.assertEqual(r.returncode, 0, r.stdout)
        self.assertIn("v0.24.0", r.stdout)

    def test_autonomo_rechaza_mutacion_torre_resellada(self):
        import hashlib
        import json
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "recibo.json")
            self.assertEqual(
                ejecutar("puente.py", "--generar", ruta).returncode, 0)
            with open(ruta, "r", encoding="utf-8") as fh:
                recibo = json.load(fh)
            self.assertEqual(
                recibo["torre_obstruccion"]["testigos"][
                    "ciclo_3_frustrado"]["polinomio"]["coeficientes"],
                [1, 0, 0, -1])
            recibo["torre_obstruccion"]["testigos"][
                "ciclo_3_frustrado"]["polinomio"]["coeficientes"] = [
                    1, 0, 0, 0]
            cuerpo = {k: v for k, v in recibo.items() if k != "sha256"}
            canon = json.dumps(cuerpo, sort_keys=True, separators=(",", ":"),
                               ensure_ascii=True)
            recibo["sha256"] = hashlib.sha256(
                canon.encode("utf-8")).hexdigest()
            with open(ruta, "w", encoding="utf-8") as fh:
                fh.write(json.dumps(recibo, sort_keys=True,
                                    separators=(",", ":")) + "\n")
            r = ejecutar("verificar_unificacion_autonomo.py", ruta)
            self.assertEqual(r.returncode, 1, r.stdout)
            self.assertIn("torre_C3_polinomio", r.stdout)

    def test_autonomo_rechaza_mutacion_resellada(self):
        # Mutacion semantica de un byte en el bloque nuevo, con el sello
        # SHA-256 **recomputado**: solo la comprobacion de estructura puede
        # detectarla.
        import hashlib
        import json
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "recibo.json")
            self.assertEqual(ejecutar("puente.py", "--generar", ruta).returncode, 0)
            with open(ruta, "r", encoding="utf-8") as fh:
                recibo = json.load(fh)
            self.assertEqual(recibo["orden_superior"]["rp2"]["betti_F2"],
                             [1, 1, 1])
            recibo["orden_superior"]["rp2"]["betti_F2"] = [1, 1, 0]
            cuerpo = {k: v for k, v in recibo.items() if k != "sha256"}
            canon = json.dumps(cuerpo, sort_keys=True, separators=(",", ":"),
                               ensure_ascii=True)
            recibo["sha256"] = hashlib.sha256(canon.encode("utf-8")).hexdigest()
            with open(ruta, "w", encoding="utf-8") as fh:
                fh.write(json.dumps(recibo, sort_keys=True,
                                    separators=(",", ":")) + "\n")
            r = ejecutar("verificar_unificacion_autonomo.py", ruta)
            self.assertEqual(r.returncode, 1, r.stdout)
            self.assertIn("rp2_betti_F2", r.stdout)

    def test_autonomo_rechaza_mutacion_persistencia_resellada(self):
        # Mutacion semantica del bloque de persistencia con el sello
        # recomputado: solo las comprobaciones de estructura la detectan.
        import hashlib
        import json
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "recibo.json")
            self.assertEqual(
                ejecutar("puente.py", "--generar", ruta).returncode, 0)
            with open(ruta, "r", encoding="utf-8") as fh:
                recibo = json.load(fh)
            self.assertEqual(
                recibo["persistencia_consistencia"]["testigos"][
                    "ciclo_3_frustrado"]["esenciales_por_grado"],
                [1, 1, 0])
            recibo["persistencia_consistencia"]["testigos"][
                "ciclo_3_frustrado"]["esenciales_por_grado"] = [1, 0, 0]
            cuerpo = {k: v for k, v in recibo.items() if k != "sha256"}
            canon = json.dumps(cuerpo, sort_keys=True, separators=(",", ":"),
                               ensure_ascii=True)
            recibo["sha256"] = hashlib.sha256(
                canon.encode("utf-8")).hexdigest()
            with open(ruta, "w", encoding="utf-8") as fh:
                fh.write(json.dumps(recibo, sort_keys=True,
                                    separators=(",", ":")) + "\n")
            r = ejecutar("verificar_unificacion_autonomo.py", ruta)
            self.assertEqual(r.returncode, 1, r.stdout)
            self.assertIn("persistencia", r.stdout)

    def test_autonomo_rechaza_mutacion_joins_resellada(self):
        # Mutacion semantica del bloque de joins con el sello recomputado:
        # solo las comprobaciones de estructura la detectan.
        import hashlib
        import json
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "recibo.json")
            self.assertEqual(
                ejecutar("puente.py", "--generar", ruta).returncode, 0)
            with open(ruta, "r", encoding="utf-8") as fh:
                recibo = json.load(fh)
            self.assertEqual(
                recibo["joins_y_reparacion_secuencial"]["testigos"][
                    "c3_join_c3"]["betti_reducida"],
                [0, 0, 0, 0, 1, 0, 0])
            recibo["joins_y_reparacion_secuencial"]["testigos"][
                "c3_join_c3"]["betti_reducida"] = [0, 0, 0, 0, 0, 0, 0]
            cuerpo = {k: v for k, v in recibo.items() if k != "sha256"}
            canon = json.dumps(cuerpo, sort_keys=True, separators=(",", ":"),
                               ensure_ascii=True)
            recibo["sha256"] = hashlib.sha256(
                canon.encode("utf-8")).hexdigest()
            with open(ruta, "w", encoding="utf-8") as fh:
                fh.write(json.dumps(recibo, sort_keys=True,
                                    separators=(",", ":")) + "\n")
            r = ejecutar("verificar_unificacion_autonomo.py", ruta)
            self.assertEqual(r.returncode, 1, r.stdout)
            self.assertIn("join_betti", r.stdout)

    def test_autonomo_rechaza_mutacion_stanley_resellada(self):
        # Mutacion semantica del bloque de Stanley-Reisner con el sello
        # recomputado: solo las comprobaciones de estructura la detectan.
        import hashlib
        import json
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "recibo.json")
            self.assertEqual(
                ejecutar("puente.py", "--generar", ruta).returncode, 0)
            with open(ruta, "r", encoding="utf-8") as fh:
                recibo = json.load(fh)
            self.assertIs(
                recibo["stanley_reisner_y_morse"]["hilbert"][
                    "ciclo_3_frustrado"]["identidad_ok"], True)
            recibo["stanley_reisner_y_morse"]["hilbert"][
                "ciclo_3_frustrado"]["identidad_ok"] = False
            cuerpo = {k: v for k, v in recibo.items() if k != "sha256"}
            canon = json.dumps(cuerpo, sort_keys=True, separators=(",", ":"),
                               ensure_ascii=True)
            recibo["sha256"] = hashlib.sha256(
                canon.encode("utf-8")).hexdigest()
            with open(ruta, "w", encoding="utf-8") as fh:
                fh.write(json.dumps(recibo, sort_keys=True,
                                    separators=(",", ":")) + "\n")
            r = ejecutar("verificar_unificacion_autonomo.py", ruta)
            self.assertEqual(r.returncode, 1, r.stdout)
            self.assertIn("stanley_hilbert", r.stdout)

    def test_autonomo_rechaza_recibo_alterado(self):
        with tempfile.TemporaryDirectory() as tmp:
            ruta = os.path.join(tmp, "recibo.json")
            self.assertEqual(ejecutar("puente.py", "--generar", ruta).returncode, 0)
            with open(ruta, "r", encoding="utf-8") as fh:
                texto = fh.read()
            with open(ruta, "w", encoding="utf-8") as fh:
                fh.write(texto.replace('"delta_global":1',
                                       '"delta_global":0', 1))
            r = ejecutar("verificar_unificacion_autonomo.py", ruta)
            self.assertEqual(r.returncode, 1, r.stdout)
            self.assertIn("FALLA", r.stdout)


if __name__ == "__main__":
    unittest.main()
