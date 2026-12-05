#!/usr/bin/env python3
"""Lanzador del Puente Unificado: ``python3 -B puente.py <bandera>``.

Inserta ``src/`` en el camino de importacion y delega en la CLI.  No
contiene rutas absolutas ni depende del directorio de trabajo.
"""

import os
import sys

RAIZ = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(RAIZ, "src"))

from puente_unificado.cli import main  # noqa: E402


if __name__ == "__main__":
    sys.exit(main())
