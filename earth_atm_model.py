# -*- coding: utf-8 -*-
"""
Modèle tabulé de l'atmosphère terrestre (0 - 200 km).

Source : U.S. Standard Atmosphere 1976 (valeurs aux limites des couches).

Même méthode d'interpolation que pour Mars (voir mars_atm_model.py) :
température linéaire, pression et masse volumique exponentielles entre deux
points.

Fonctions exportées (h en mètres) :
    fdens(h) -> masse volumique en kg/m³
    ftemp(h) -> température en °C
    fpres(h) -> pression en Pa

Copyright (C) 2025 Thomas Martin
Logiciel libre distribué sous licence GNU GPL v3 (voir LICENSE).
"""
import numpy as np
import scipy.interpolate

from mars_atm_model import semilog_interp1d

# altitude (m)
altitude = [
    0,
    11e3,
    20e3,
    32e3,
    47e3,
    51e3,
    71e3,
    86e3,
    100e3,
    120e3,
    150e3,
    200e3,
]

# température (K)
temperature = [
    288.15,
    216.65,
    216.65,
    228.65,
    270.65,
    270.65,
    214.65,
    186.87,
    195.08,
    360.0,
    634.39,
    854.56,
]

# pression (Pa)
pressure = [
    101325,
    22632,
    5474.9,
    868.02,
    110.91,
    66.939,
    3.9564,
    0.37338,
    3.2011e-2,
    2.5378e-3,
    4.5422e-4,
    8.4736e-5,
]

# masse volumique (kg/m³)
density = [
    1.225,
    0.36392,
    8.8035e-2,
    1.3225e-2,
    1.4275e-3,
    8.6160e-4,
    6.4211e-5,
    6.958e-6,
    5.604e-7,
    2.222e-8,
    2.076e-9,
    2.541e-10,
]

fdens = semilog_interp1d(altitude, density)
fpres = semilog_interp1d(altitude, pressure)
ftemp = scipy.interpolate.interp1d(altitude, np.array(temperature) - 273.15,  # K -> °C
                                   kind='linear', bounds_error=False,
                                   fill_value='extrapolate')
