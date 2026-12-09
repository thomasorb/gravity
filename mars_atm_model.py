# -*- coding: utf-8 -*-
"""
Modèle tabulé de l'atmosphère de Mars (0 - 120 km).

Source des données : Grossir & Chazot (2019).

Les valeurs entre deux points du tableau sont obtenues par interpolation
« semi-logarithmique » : la température est interpolée linéairement, alors
que la pression et la masse volumique sont interpolées linéairement en
log(y) en fonction de h. Cela revient à supposer une décroissance
exponentielle entre deux points (atmosphère isotherme par morceaux,
P(h) = P_i * exp(-(h - h_i) / H_i)), ce qui est l'hypothèse physique
habituelle pour une atmosphère.

Fonctions exportées (h en mètres) :
    fdens(h) -> masse volumique en kg/m³
    ftemp(h) -> température en °C
    fpres(h) -> pression en Pa

Copyright (C) 2025 Thomas Martin
Logiciel libre distribué sous licence GNU GPL v3 (voir LICENSE).
"""
import numpy as np
import scipy.interpolate

# altitude au-dessus de la surface (m)
altitude = [
    1e3,
    20e3,
    40e3,
    60e3,
    80e3,
    100e3,
    120e3
    ]

# masse volumique (kg/m³)
density = [
    1.2e-2,
    3e-3,
    3e-4,
    3e-5,
    2.5e-6,
    2e-7,
    1.5e-8
]

# température (K)
temperature = [
    240,
    190,
    160,
    165,
    155,
    140,
    120
    ]

# pression (Pa)
pressure = [
    5e2,
    1e2,
    1e1,
    8e-1,
    7e-2,
    4e-3,
    3e-4
]


def semilog_interp1d(xx, yy, kind='linear'):
    """Interpolation de log10(y) en fonction de x (décroissance exponentielle
    entre les points). Extrapole en dehors du tableau."""
    logy = np.log10(yy)
    lin_interp = scipy.interpolate.interp1d(xx, logy, kind=kind,
                                            bounds_error=False,
                                            fill_value='extrapolate')
    return lambda zz: np.power(10.0, lin_interp(zz))


fdens = semilog_interp1d(altitude, density)
fpres = semilog_interp1d(altitude, pressure)
ftemp = scipy.interpolate.interp1d(altitude, np.array(temperature) - 273.15,  # K -> °C
                                   kind='linear', bounds_error=False,
                                   fill_value='extrapolate')
