"""Conexión coordenada de Galois (v0.40.0).  ``H_UNI_169``-``H_UNI_170``.

Bloque estrictamente aditivo sobre ``conexion_galois`` (v0.39.0).  Aritmética
exacta (``int``, ``Fraction``; cero ``float``).

``H_UNI_169`` (línea de Galois y torre graduada).  Sobre ``Q``, la ecuación
``|N(1+lambda*phi)| = 1 + lambda^2`` (norma algebraica vs. factor traza) sólo
tiene soluciones ``lambda in {0, 1/2, -2}``; las pendientes **enteras** son
``{0, -2}`` (fija ``L_+`` factor 1, anti ``L_-`` factor ``5 = |N(-sqrt5)|``).
La torre ``L_+ + L_- < L & sigma L < L < L + sigma L`` tiene índices de paso
``4, 4, 16`` y acumulados ``4^0, 4^2, 4^3, 4^4 = 1, 16, 64, 256``.

``H_UNI_170`` (identidad coordenada y clasificación).  Con ``z = (a, b)``
(``sigma(a,b) = (a+b, -b)``, ``Q = |a|^2 + |b|^2 = 4``)::

    z - sigma(z) = (-b, 2b),        Q(z - sigma(z)) = 5 |b|^2,
    Q(z) - Q(sigma(z)) = -|b|^2 - 2 <a,b>,

con ``|b|^2 in {0,2,4}``.  Las cuatro clases geométricas quedan biyectadas con
la terna ``(|a|^2, |b|^2, <a,b>)`` y el par ``(Q(z+sigma z), Q(z-sigma z))``::

    2T          (4,0, 0)  par (16,0)  defecto  0   24
    2I \\ 2T     (2,2,-1)  par (6,10)  defecto  0   96
    phi2I & sL  (0,4, 0)  par (4,20)  defecto -4   24
    phi2I \\ sL  (2,2, 1)  par (14,10) defecto -4   96

La multiplicación por ``phi`` es ``phi(a,b) = (b, a+b)`` y actúa como biyección
exacta ``2T <-> phi2I & sL`` y ``2I \\ 2T <-> phi2I \\ sL``, con
``|phi^2(a,b)|^2 = 8`` (el salto de ``H_UNI_168`` por álgebra pura).
"""

import copy
from fractions import Fraction

from .exacto import contiene_float, contiene_ruta_absoluta
from .modulo_2t_cosets import _grupo
from .polarizacion_galois import _mascara, _red, _sigma, _subespacios

_MEMO = {}
_CLASES = ("2T", "2I_2T", "phi2I_entra", "phi2I_sale")


def _nrm(v):
    return sum(x * x for x in v)


def _dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def _interleave(a, b):
    salida = []
    for x, y in zip(a, b):
        salida.extend((x, y))
    return tuple(salida)


def _phi(z):
    return _interleave(z[1::2],
                       tuple(x + y for x, y in zip(z[0::2], z[1::2])))


def _fraccion(valor):
    return [valor.numerator, valor.denominator]


def _soluciones_lambda():
    """Resuelve ``|1 + l - l^2| = 1 + l^2`` sobre ``Q`` por ramas exactas."""
    # Rama +: 1 + l - l^2 = 1 + l^2  =>  l (1 - 2 l) = 0
    mas = {Fraction(0), Fraction(1, 2)}
    # Rama -: 1 + l - l^2 = -1 - l^2  =>  2 + l = 0
    menos = {Fraction(-2)}
    return mas | menos


def _norma_polinomio(l):
    return 1 + l - l * l


def _clase(z, unit_set, phi_set, l):
    sz = _sigma(z)
    if z in unit_set:
        return "2T" if sz == z else "2I_2T"
    if z in phi_set:
        return "phi2I_entra" if _mascara(sz) in l else "phi2I_sale"
    return "?"


def datos_conexion_coordenada():
    """Calcula ``H_UNI_169``-``H_UNI_170`` desde cero."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])

    # --- H_UNI_169: línea lambda y torre graduada ---
    soluciones = _soluciones_lambda()
    enteras = sorted(l for l in soluciones if l.denominator == 1)
    verificadas = sorted(
        (l for l in soluciones
         if abs(_norma_polinomio(l)) == 1 + l * l))
    if verificadas != sorted(soluciones):
        raise ArithmeticError("solucion lambda invalida")

    from .descenso_galois import datos_descenso_galois
    dd = datos_descenso_galois()["dos_cinco"]
    covol_L = dd["covol_L"]
    covol_inter = dd["covol_inter"]
    covol_suma = dd["covol_suma"]
    covol_pm = dd["covol_plus_minus"]
    paso = {
        "suma_sobre_L": covol_L // covol_suma,
        "L_sobre_inter": covol_inter // covol_L,
        "inter_sobre_plus_minus": covol_pm // covol_inter,
    }
    acum = {
        "plus_minus": 1,
        "inter": covol_pm // covol_inter,
        "L": covol_pm // covol_L,
        "suma": covol_pm // covol_suma,
    }
    linea = {
        "soluciones": [_fraccion(l) for l in sorted(soluciones)],
        "soluciones_enteras": [int(l) for l in enteras],
        "n_soluciones": len(soluciones),
        "n_enteras": len(enteras),
        "factor_0": 1,
        "factor_menos_2": 5,
        "norma_menos_sqrt5": -5,
        "unica_entera_no_trivial": -2,
    }
    torre = {
        "paso": paso,
        "acumulado": acum,
        "log4_paso": [1, 1, 2],
        "log4_acumulado": [0, 2, 3, 4],
    }

    # --- H_UNI_170: identidad coordenada y clasificación ---
    red = _red()
    raices = red["raices"]
    sigma = _sigma
    grupo = _grupo()
    unit_set = grupo["unit_set"]
    phi_set = grupo["phi_set"]
    l = _subespacios()["l"]

    sigma_ab = True
    identidad = True
    defecto_ok = True
    b2 = set()
    tabla = {}
    por_clase = {}
    for z in raices:
        a = z[0::2]
        b = z[1::2]
        sz = sigma(z)
        if sz != _interleave(tuple(x + y for x, y in zip(a, b)),
                             tuple(-y for y in b)):
            sigma_ab = False
        qm = _nrm(tuple(x - y for x, y in zip(z, sz)))
        if qm != 5 * _nrm(b):
            identidad = False
        if _nrm(z) - _nrm(sz) != -_nrm(b) - 2 * _dot(a, b):
            defecto_ok = False
        b2.add(_nrm(b))
        par = (_nrm(tuple(x + y for x, y in zip(z, sz))), qm)
        clave = _clase(z, unit_set, phi_set, l)
        terna = (_nrm(a), _nrm(b), _dot(a, b))
        registro = (terna, par, _nrm(z) - _nrm(sz))
        if clave in por_clase:
            if por_clase[clave][0] != registro:
                raise ArithmeticError("clase %s no constante" % clave)
            por_clase[clave][1] += 1
        else:
            por_clase[clave] = [registro, 1]
        tabla[clave] = registro

    clases = {}
    for clave in _CLASES:
        (terna, par, defecto), cuenta = por_clase[clave]
        clases[clave] = {
            "raices": cuenta,
            "a2": terna[0],
            "b2": terna[1],
            "ab": terna[2],
            "par": list(par),
            "defecto": defecto,
        }

    phi_es_phi2i = set(_phi(z) for z in unit_set) == phi_set
    phi_2t = all(_clase(_phi(z), unit_set, phi_set, l) == "phi2I_entra"
                 for z in unit_set if sigma(z) == z)
    phi_2i = all(_clase(_phi(z), unit_set, phi_set, l) == "phi2I_sale"
                 for z in unit_set if sigma(z) != z)
    phi2_normas = sorted({_nrm(_phi(_phi(z))) for z in unit_set})

    coordenada = {
        "sigma_ab": bool(sigma_ab),
        "z_menos_sigma": "(-b,2b)",
        "Q_z_menos_sigma_5b2": bool(identidad),
        "defecto_formula": bool(defecto_ok),
        "b2_valores": sorted(b2),
        "clases": clases,
        "phi_ab": "(a,b)->(b,a+b)",
        "phi_2I_es_phi2I": bool(phi_es_phi2i),
        "phi_2T_es_phi2I_entra": bool(phi_2t),
        "phi_2I_2T_es_phi2I_sale": bool(phi_2i),
        "phi2_normas": phi2_normas,
    }

    datos = {
        "linea_lambda": linea,
        "torre": torre,
        "coordenada": coordenada,
        "limites": {"dimension": 8, "cota": 20, "leyes": 2},
    }
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


def ley_169():
    """``H_UNI_169``: línea de Galois y torre graduada."""
    d = datos_conexion_coordenada()
    l = d["linea_lambda"]
    t = d["torre"]
    ok = (
        l["soluciones"] == [[-2, 1], [0, 1], [1, 2]]
        and l["soluciones_enteras"] == [-2, 0]
        and l["n_soluciones"] == 3 and l["n_enteras"] == 2
        and l["factor_0"] == 1 and l["factor_menos_2"] == 5
        and l["norma_menos_sqrt5"] == -5
        and l["unica_entera_no_trivial"] == -2
        and t["paso"] == {"suma_sobre_L": 4, "L_sobre_inter": 4,
                          "inter_sobre_plus_minus": 16}
        and t["acumulado"] == {"plus_minus": 1, "inter": 16,
                               "L": 64, "suma": 256}
        and t["log4_paso"] == [1, 1, 2]
        and t["log4_acumulado"] == [0, 2, 3, 4]
    )
    return {
        "nombre": "H_UNI_169",
        "detalle": {"linea_lambda": dict(l), "torre": dict(t)},
        "identificacion": (
            "|N(1+l phi)|=1+l^2 sobre Q: l in {0,1/2,-2}; enteras {0,-2}; "
            "paso 4,4,16 y acumulado 1,16,64,256 (potencias de 4)"),
        "se_cumple": bool(ok),
        "enunciado": (
            "Sobre Q, |N(1+lambda phi)| = 1+lambda^2 sólo en "
            "lambda in {0, 1/2, -2}; las pendientes enteras son {0, -2}, con "
            "factores 1 (L_+) y 5=|N(-sqrt5)| (L_-). La torre L_++L_- < "
            "L&sL < L < L+sL tiene índices de paso 4,4,16 y acumulados "
            "1,16,64,256 = 4^0,4^2,4^3,4^4."),
    }


def ley_170():
    """``H_UNI_170``: identidad coordenada y clasificación biyectiva."""
    d = datos_conexion_coordenada()
    c = d["coordenada"]
    esperado = {
        "2T": {"raices": 24, "a2": 4, "b2": 0, "ab": 0,
               "par": [16, 0], "defecto": 0},
        "2I_2T": {"raices": 96, "a2": 2, "b2": 2, "ab": -1,
                  "par": [6, 10], "defecto": 0},
        "phi2I_entra": {"raices": 24, "a2": 0, "b2": 4, "ab": 0,
                        "par": [4, 20], "defecto": -4},
        "phi2I_sale": {"raices": 96, "a2": 2, "b2": 2, "ab": 1,
                       "par": [14, 10], "defecto": -4},
    }
    ok = (
        c["sigma_ab"] is True
        and c["Q_z_menos_sigma_5b2"] is True
        and c["defecto_formula"] is True
        and c["b2_valores"] == [0, 2, 4]
        and c["clases"] == esperado
        and c["phi_2I_es_phi2I"] is True
        and c["phi_2T_es_phi2I_entra"] is True
        and c["phi_2I_2T_es_phi2I_sale"] is True
        and c["phi2_normas"] == [8]
    )
    return {
        "nombre": "H_UNI_170",
        "detalle": {"coordenada": dict(c)},
        "identificacion": (
            "z-sigma z=(-b,2b), Q=5|b|^2; tabla (|a|^2,|b|^2,<a,b>) <-> "
            "4 clases; phi(a,b)=(b,a+b) biyecta las mitades y phi^2 norma 8"),
        "se_cumple": bool(ok),
        "enunciado": (
            "Con z=(a,b), sigma(a,b)=(a+b,-b) y Q=|a|^2+|b|^2=4: "
            "z-sigma z=(-b,2b), Q(z-sigma z)=5|b|^2 (|b|^2 in {0,2,4}) y "
            "Q(z)-Q(sigma z)=-|b|^2-2<a,b>. Las cuatro clases se biyectan con "
            "(|a|^2,|b|^2,<a,b>) y con el par de normas: 2T=(4,0,0)->(16,0); "
            "2I\\2T=(2,2,-1)->(6,10); phi2I&sL=(0,4,0)->(4,20); "
            "phi2I\\sL=(2,2,1)->(14,10). La multiplicación por phi es "
            "phi(a,b)=(b,a+b), biyecta 2T<->phi2I&sL y 2I\\2T<->phi2I\\sL, y "
            "phi^2 tiene norma 8."),
    }


def construir_conexion_coordenada():
    """Bloque aditivo ``v0.40.0`` con ``H_UNI_169``-``H_UNI_170``."""
    datos = datos_conexion_coordenada()
    leyes = {}
    for ley in (ley_169(), ley_170()):
        ley["sin_float"] = not contiene_float(ley["detalle"])
        ley["sin_rutas_absolutas"] = not contiene_ruta_absoluta(ley["detalle"])
        leyes[ley["nombre"]] = ley
    todas = all(
        ley["se_cumple"] and ley["sin_float"] and ley["sin_rutas_absolutas"]
        for ley in leyes.values())
    return {
        "linea_lambda": dict(datos["linea_lambda"]),
        "torre": dict(datos["torre"]),
        "coordenada": dict(datos["coordenada"]),
        "leyes": leyes,
        "todas": bool(todas),
        "limites": dict(datos["limites"]),
    }
