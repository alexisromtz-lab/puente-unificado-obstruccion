"""Cache determinista del recibo unificado (opt-in con ``PUENTE_CACHE=1``).

El recibo es caro (``~14 min``) y se reconstruye en cada ``--generar``, en
cada ``--verificar`` y en cada ``setUpClass`` de las pruebas.  Esta cache lo
reutiliza sin tocar la aritmetica:

* **Clave.**  ``sha256(version | sha256 de los archivos del paquete)``, con
  los archivos en orden lexicografico.  No entra el reloj, ni la ruta, ni el
  sistema de archivos mas alla de los bytes de los modulos: si cambia un
  byte de codigo, cambia la clave y la entrada vieja se ignora sola.
* **Validacion al leer.**  Se exige la clave, la version, el esquema y que
  el cuerpo re-sellado reproduzca el ``sha256`` declarado.  Un archivo
  corrupto o manipulado se descarta en silencio (se devuelve ``None``).
* **Escritura atomica.**  Se escribe un temporal y se renombra, de modo que
  dos procesos concurrentes no dejan un JSON a medias.
* **Opt-in.**  Por defecto la cache esta apagada: ``--generar`` y
  ``verificar_por_recomputo`` siguen construyendo el recibo desde cero.  La
  recomputacion **nunca** usa cache (ver ``verificador``), porque una cache
  envenenada pasaria por buena si se comparase consigo misma.

Sin ``float``, sin red y sin reloj dentro del paquete; el unico acceso
externo es leer y escribir el archivo de cache.
"""

import hashlib
import json
import os
from pathlib import Path

from .exacto import json_canonico, sha256_texto, sellar

ESQUEMA = "CACHE_RECIBO_UNIFICADO"
VARIABLE = "PUENTE_CACHE"
VARIABLE_DIR = "PUENTE_CACHE_DIR"
DIRECTORIO = ".puente_cache"
_VERDADEROS = ("1", "true", "si", "sí", "yes", "on")


def paquete():
    """Directorio del paquete: la raiz de los archivos que entran en la clave."""
    return Path(__file__).resolve().parent


def activa():
    """``True`` si ``PUENTE_CACHE`` pide usar la cache."""
    return os.environ.get(VARIABLE, "").strip().lower() in _VERDADEROS


def huella():
    """``sha256`` de todos los archivos del paquete, en orden lexicografico."""
    piezas = []
    for ruta in sorted(paquete().rglob("*")):
        if not ruta.is_file():
            continue
        relativa = ruta.relative_to(paquete())
        if "__pycache__" in relativa.parts or ruta.suffix == ".pyc":
            continue
        piezas.append("%s:%s" % (relativa.as_posix(),
                                 hashlib.sha256(ruta.read_bytes()).hexdigest()))
    return sha256_texto("\n".join(piezas))


def clave(version):
    """Clave de cache para una version declarada del paquete."""
    return sha256_texto("%s|%s" % (version, huella()))


def directorio():
    """Carpeta de cache: ``PUENTE_CACHE_DIR`` o ``<raiz del repositorio>``."""
    elegido = os.environ.get(VARIABLE_DIR)
    if elegido:
        return Path(elegido)
    return paquete().parent.parent / DIRECTORIO


def ruta(clave_valor):
    """Ruta del archivo de cache para una clave."""
    return directorio() / ("recibo-%s.json" % clave_valor[:32])


def leer(clave_valor, version):
    """Recibo cacheado o ``None`` si falta o no supera la validacion."""
    try:
        with open(ruta(clave_valor), "r", encoding="utf-8") as fh:
            datos = json.load(fh)
    except (OSError, ValueError):
        return None
    if not isinstance(datos, dict):
        return None
    if datos.get("esquema") != ESQUEMA:
        return None
    if datos.get("clave") != clave_valor:
        return None
    recibo = datos.get("recibo")
    if not isinstance(recibo, dict):
        return None
    if recibo.get("version") != version:
        return None
    sello = recibo.get("sha256")
    if not isinstance(sello, str):
        return None
    cuerpo = {k: v for k, v in recibo.items() if k != "sha256"}
    if sellar(cuerpo).get("sha256") != sello:
        return None
    return recibo


def escribir(clave_valor, recibo):
    """Guarda el recibo bajo la clave dada; devuelve la ruta o ``None``."""
    destino = ruta(clave_valor)
    contenido = json_canonico({
        "esquema": ESQUEMA,
        "clave": clave_valor,
        "recibo": recibo,
    })
    temporal = destino.with_name(destino.name + ".tmp")
    try:
        destino.parent.mkdir(parents=True, exist_ok=True)
        with open(temporal, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(contenido)
        os.replace(temporal, destino)
    except OSError:
        try:
            temporal.unlink()
        except OSError:
            pass
        return None
    return destino
