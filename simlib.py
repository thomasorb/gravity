# -*- coding: utf-8 -*-
"""
simlib : petite bibliothèque de simulation de trajectoires (sondes, fusées,
satellites) dans le champ de gravité d'une planète, avec atmosphère.

Copyright (C) 2025 Thomas Martin
Ce programme est un logiciel libre distribué sous la licence GNU GPL v3
(voir le fichier LICENSE).

Le modèle est en 2D : la planète est centrée à l'origine (0, 0) et le
vaisseau se déplace dans le plan (x, y). Toutes les grandeurs sont en unités
SI (m, s, kg, N, Pa), sauf la température qui est en °C.

Organisation :
    Action            : enveloppe une fonction pour qu'elle ne s'exécute qu'une fois
    Engine            : moteur-fusée (étage) : poussée, débit, propergol
    AtmosphericLayer  : une couche d'atmosphère T(h), P(h), rho(h)
    Atmosphere        : empilement de couches
    Planet            : masse, rayon, gravité, atmosphère, orbites
    SpaceCraft        : le vaisseau et l'intégrateur numérique (Verlet)
    Mars, Earth       : planètes prêtes à l'emploi

Voir README.md pour les équations et hypothèses du modèle.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches

import mars_atm_model
import earth_atm_model

g0 = 9.80665  # accélération de la pesanteur standard (m/s²), utilisée pour l'Isp


class Action(object):
    """Enveloppe une fonction pour qu'elle ne soit exécutée qu'une seule fois.

    Pratique dans une boucle de simulation : on peut appeler l'action à chaque
    pas de temps dès qu'une condition est vraie, elle ne s'exécutera qu'au
    premier appel.

        rotate = Action(rocket.rotate)
        ...
        if h > 500e3:
            rotate(-75)   # exécuté une seule fois
    """

    def __init__(self, f):
        assert callable(f), 'f must be a function'
        self.f = f
        self.done = False

    def __call__(self, *args, **kwargs):
        if not self.done:
            print('action', self.f)
            self.f(*args, **kwargs)
            self.done = True


###############################################################################
# Données des étages d'Ariane 5 ECA
#
# https://en.wikipedia.org/wiki/Ariane_5
# https://core.ac.uk/download/pdf/77231853.pdf
# https://www.ariane.group/wp-content/uploads/2020/06/VULCAIN2.1_2020_04_PS_EN_Web.pdf
# http://www.astronautix.com/
#
# Clés :
#   diameter             : diamètre de l'étage (m) - informatif, non utilisé
#                          (la surface de traînée est donnée à SpaceCraft)
#   nozzle_exit_diameter : diamètre de sortie de la tuyère (m), sert à
#                          calculer la perte de poussée due à la pression
#                          ambiante
#   Ispvac               : impulsion spécifique dans le vide (s)
#   dry_mass             : masse à vide de l'étage (kg)
#   thrust_vac           : poussée dans le vide (N)
#   max_mass             : masse maximale de l'étage plein (kg)
###############################################################################

# Étage principal cryotechnique EPC (H173), moteur Vulcain 2
ariane_stage1_EPC_H173 = {
    'diameter': 5.4,
    'nozzle_exit_diameter': 2.1,
    'Ispvac': 432,
    'dry_mass': 14.7e3,
    'thrust_vac': 1390e3,
    'max_mass': 184700,
}

# Étage supérieur ESC-A, moteur HM7B
ariane_stage2_ESC_A = {
    'diameter': 0,  # déjà compté dans l'étage 1
    'nozzle_exit_diameter': 0.99,
    'Ispvac': 446,
    'dry_mass': 4.54e3,
    'thrust_vac': 67e3,
    'max_mass': 19440,
}

# Astuce pour simuler un 2e allumage de l'ESC-A : on ajoute un « moteur »
# sans masse à vide (la masse à vide est déjà comptée dans ariane_stage2).
# Attention : compute_deltaV() n'a pas de sens pour ce moteur (masse sèche nulle).
ariane_stage2_ESC_A_second_burn = {
    'diameter': 0,
    'nozzle_exit_diameter': 0.99,
    'Ispvac': 446,
    'dry_mass': 0,
    'thrust_vac': 67e3,
    'max_mass': 19440,
}

# Étage d'accélération à poudre EAP (P241) : un booster latéral
ariane_booster_EAP_P241 = {
    'diameter': 3.06,
    'nozzle_exit_diameter': 3.06,
    'Ispvac': 275,
    'dry_mass': 33e3,
    'thrust_vac': 7080e3,
    'max_mass': 273000,
}

# Anciens noms (EAP/EPC étaient inversés) conservés pour compatibilité
ariane_stage1_EAP_P241 = ariane_stage1_EPC_H173
ariane_booster_EPC_H173 = ariane_booster_EAP_P241

# Noms courts utilisés dans les notebooks
ariane_stage1 = ariane_stage1_EPC_H173
ariane_stage2 = ariane_stage2_ESC_A
ariane_stage2_second_burn = ariane_stage2_ESC_A_second_burn
ariane_booster = ariane_booster_EAP_P241


class Engine():
    """Un étage propulsif : moteur + réservoir de propergol.

    Paramètres
    ----------
    propellant_mass : float ou None
        Masse de propergol embarquée (kg). None = réservoir plein
        (max_mass - dry_mass).
    model : dict
        Caractéristiques de l'étage (voir ariane_stage1 par exemple).
    stage_number : int
        Numéro de l'étage (pour l'affichage).
    """

    def __init__(self, propellant_mass=None, model=ariane_stage1, stage_number=1):

        def compute_mdot(thrust_vac, Ispvac):
            # débit massique : F_vac = mdot * ve  avec  ve = Isp * g0
            return thrust_vac / (Ispvac * g0)  # kg/s

        self.stage_number = stage_number
        self.started = False
        self.Ae = model['nozzle_exit_diameter']**2 * np.pi / 4  # aire de sortie de tuyère (m²)
        self.Ispvac = model['Ispvac']  # s
        self.thrust_vac = model['thrust_vac']  # N
        self.mdot = compute_mdot(model['thrust_vac'], model['Ispvac'])  # kg/s
        self.dry_mass = model['dry_mass']  # kg
        self.max_mass = model['max_mass']  # kg
        if propellant_mass is None:
            propellant_mass = self.max_mass - self.dry_mass
        if propellant_mass + self.dry_mass > self.max_mass:
            print(f'WARNING: too much propellant, max propellant mass: {self.max_mass - self.dry_mass}')
        self.propellant_mass = float(propellant_mass)  # kg
        self.exhaust_velocity = g0 * self.Ispvac  # vitesse d'éjection effective dans le vide (m/s)

    def is_started(self):
        return bool(self.started)

    def start(self):
        if self.is_started():
            print('warning: engine already started')
        else:
            self.started = True

    def stop(self):
        if not self.is_started():
            print('warning: engine not started')
        else:
            self.started = False

    def thrust(self, dt, p0=101325):
        """Retourne la poussée (N) moyenne sur la durée dt et consomme le
        propergol correspondant.

        dt : durée de la poussée (s)
        p0 : pression ambiante (Pa)
        """
        if not self.is_started():
            return 0.
        if self.is_empty():
            return 0.

        # masse nécessaire pour pousser pendant dt ; s'il en reste moins,
        # on ne pousse qu'une fraction (ratio) du pas de temps
        needed_mass = self.mdot * dt
        ratio = min(1., self.propellant_mass / needed_mass)
        self.propellant_mass -= needed_mass * ratio

        return self.get_F(p0=p0) * ratio

    def get_F(self, p0=101325):
        """Poussée (N) à la pression ambiante p0 (Pa).

        F = F_vac - Ae * p0
        (https://en.wikipedia.org/wiki/Rocket_engine_nozzle)
        """
        return max(0., self.thrust_vac - self.Ae * p0)

    def get_mass(self):
        """Masse totale de l'étage (kg)."""
        return self.dry_mass + self.propellant_mass

    def is_empty(self):
        return not self.propellant_mass > 0

    def compute_deltaV(self, propellant_mass=None, dry_mass=None):
        """Équation de Tsiolkovski : dV = ve * ln(m_initiale / m_finale).

        dry_mass doit inclure tout ce qui est poussé par l'étage (charge utile,
        étages supérieurs...), pas seulement la masse à vide de l'étage.
        """
        if propellant_mass is None:
            propellant_mass = self.propellant_mass
        if dry_mass is None:
            dry_mass = self.dry_mass
        mi = dry_mass + propellant_mass
        return self.exhaust_velocity * np.log(mi / dry_mass)

    def compute_propellant_mass(self, deltaV, dry_mass=None):
        """Inverse de Tsiolkovski : masse de propergol (kg) nécessaire pour
        obtenir deltaV (m/s) avec une masse finale dry_mass (kg)."""
        if dry_mass is None:
            dry_mass = self.dry_mass
        return dry_mass * (np.exp(deltaV / self.exhaust_velocity) - 1)


class AtmosphericLayer(object):
    """Une couche d'atmosphère valide entre deux altitudes.

    Paramètres
    ----------
    altitude_range : (h_min, h_max) en m
    model : 'exponential' ou 'function'

    model='exponential' (modèle de la NASA pour Mars,
    https://www.grc.nasa.gov/www/k-12/airplane/atmosmrm.html) :
        T(h) = T_params[0] + T_params[1] * h            (°C)
        P(h) = P_params[0] * exp(P_params[1] * h)       (P_params[0] en kPa)
        rho  = P / (R_spec * (T + 273.15))              (gaz parfait)
        R_params[0] = constante spécifique du gaz en kJ/(kg·K) (0.1921 pour Mars)

    model='function' : T_params, P_params et R_params sont directement les
    fonctions T(h) (°C), P(h) (Pa) et rho(h) (kg/m³).
    """

    def __init__(self, altitude_range, T_params, P_params, R_params, model='exponential'):

        self.altitude_range = np.array(altitude_range, dtype=float)

        if model == 'exponential':
            self.T = lambda h: T_params[0] + T_params[1] * h  # °C
            self.P = lambda h: 1e3 * P_params[0] * np.exp(P_params[1] * h)  # kPa -> Pa
            self.R = lambda h: self.P(h) / (1e3 * R_params[0] * (self.T(h) + 273.15))  # kg/m³

        elif model == 'function':
            self.T = T_params
            self.P = P_params
            self.R = R_params

        else:
            raise ValueError('bad atmospheric model type, must be exponential or function')

    def plot(self):

        h = np.linspace(*self.altitude_range, 1000)

        fig, axes = plt.subplots(1, 3, figsize=(15, 5))
        axes[0].plot(self.R(h), h)
        axes[0].set_title('Density')
        axes[0].set_xlabel(r'$\rho$ (kg/m$^3$)')
        axes[0].set_ylabel('altitude (m)')
        axes[0].grid()

        axes[1].plot(self.T(h), h)
        axes[1].set_title('Temperature')
        axes[1].set_xlabel(r'T ($^\circ$C)')
        axes[1].set_ylabel('altitude (m)')
        axes[1].grid()

        axes[2].plot(self.P(h), h)
        axes[2].set_title('Pressure')
        axes[2].set_xlabel(r'P (Pa)')
        axes[2].set_ylabel('altitude (m)')
        axes[2].grid()


class Atmosphere(object):
    """Atmosphère composée de plusieurs couches (AtmosphericLayer).

    En dessous de la couche la plus basse, on utilise les valeurs au bas de
    l'atmosphère. Au-dessus de la couche la plus haute, on est dans le vide :
    P = 0 et rho = 0 (la température garde sa dernière valeur).
    """

    def __init__(self):
        self.layers = list()
        self.h_min = None
        self.h_max = None
        self.h_limits = list()  # altitudes des sommets des couches (pour les graphiques)

    def add_layer(self, layer):
        self.layers.append(layer)
        self.update()

    def update(self):
        """Recalcule les bornes de l'atmosphère à partir des couches."""
        self.h_limits = [float(np.max(layer.altitude_range)) for layer in self.layers]
        self.h_min = min(float(np.min(layer.altitude_range)) for layer in self.layers)
        self.h_max = max(self.h_limits)

    def get_parameter(self, h, param):
        """Retourne T (°C), P (Pa) ou R (= rho, kg/m³) à l'altitude h (m).

        h peut être un scalaire (retourne un float) ou un tableau.
        """
        if param not in ('T', 'P', 'R'):
            raise ValueError('param must be T, P or R')

        scalar = np.ndim(h) == 0
        h = np.array(h, dtype=float, ndmin=1)  # copie : on ne modifie pas le tableau de l'appelant
        above = h > self.h_max  # hors de l'atmosphère
        h = np.clip(h, self.h_min, self.h_max)
        p = np.full_like(h, np.nan)

        for layer in self.layers:
            ok = (h >= np.min(layer.altitude_range)) & (h <= np.max(layer.altitude_range))
            f = getattr(layer, param)
            p[ok] = f(h[ok])

        if np.any(np.isnan(p)):
            raise Exception('The atmosphere is ill defined, some ranges of altitudes between the layers may not be defined')

        if param in ('P', 'R'):
            p[above] = 0.  # vide spatial

        if scalar:
            return float(p[0])
        return p

    def get_R(self, h):
        """Masse volumique (kg/m³)."""
        return self.get_parameter(h, 'R')

    def get_T(self, h):
        """Température (°C)."""
        return self.get_parameter(h, 'T')

    def get_P(self, h):
        """Pression (Pa)."""
        return self.get_parameter(h, 'P')

    def plot(self):

        def plot_limits(ax):
            for ih in self.h_limits:
                ax.axhline(ih, c='gray', ls='--')

        h = np.linspace(self.h_min, self.h_max, 1000)

        fig, axes = plt.subplots(1, 3, figsize=(15, 5))
        axes[0].plot(self.get_R(h), h)
        axes[0].set_title('Density')
        axes[0].set_xlabel(r'$\rho$ (kg/m$^3$)')
        axes[0].set_ylabel('altitude (m)')
        plot_limits(axes[0])
        axes[0].set_xscale('log')
        axes[0].grid()

        axes[1].plot(self.get_T(h), h)
        axes[1].set_title('Temperature')
        axes[1].set_xlabel(r'T ($^\circ$C)')
        axes[1].set_ylabel('altitude (m)')
        axes[1].grid()

        axes[2].plot(self.get_P(h), h)
        axes[2].set_title('Pressure')
        axes[2].set_xlabel(r'P (Pa)')
        axes[2].set_ylabel('altitude (m)')
        axes[2].set_xscale('log')
        plot_limits(axes[2])
        axes[2].grid()


class Planet(object):
    """Planète sphérique de masse `mass` (kg) et de rayon `radius` (m),
    centrée à l'origine, avec un modèle d'atmosphère `atm_model`."""

    G = 6.6743e-11  # constante gravitationnelle (N·m²/kg²)

    def __init__(self, mass, radius, atm_model):
        self.mass = mass  # kg
        self.radius = radius  # m
        self.atm_model = atm_model

    def get_g(self, h):
        """Norme de l'accélération gravitationnelle (m/s²) à l'altitude h (m) :
        g = G M / (R + h)²"""
        return self.G * self.mass / (self.radius + h)**2

    def get_R(self, h):
        """Masse volumique de l'atmosphère (kg/m³)."""
        return self.atm_model.get_R(h)

    def get_P(self, h):
        """Pression de l'atmosphère (Pa)."""
        return self.atm_model.get_P(h)

    def plot(self):
        self.atm_model.plot()

        h = np.linspace(self.atm_model.h_min, self.atm_model.h_max, 1000)
        plt.figure()
        plt.plot(self.get_g(h), h)
        plt.grid()
        plt.xlabel('g (m/s$^2$)')
        plt.ylabel('altitude (m)')
        plt.title('Gravitational Acceleration')

    def compute_htheta(self, xy):
        """Position cartésienne (x, y) -> altitude h (m) et angle polaire theta (rad)."""
        xy = np.asarray(xy, dtype=float)
        h = np.sqrt(np.sum(xy**2)) - self.radius
        theta = np.arctan2(xy[1], xy[0])
        return h, theta

    def get_PRgh(self, xy, v=None):
        """Conditions au point xy (m) : retourne
            P : pression (Pa)
            R : masse volumique (kg/m³)
            g : vecteur accélération gravitationnelle (m/s²), dirigé vers le centre
            h : altitude (m)
        (v n'est pas utilisé, conservé pour compatibilité)
        """
        h, theta = self.compute_htheta(xy)
        g = -self.get_g(h) * np.array([np.cos(theta), np.sin(theta)])
        R = self.get_R(h)
        P = self.get_P(h)
        return P, R, g, h

    def get_circular_orbit_velocity(self, h):
        """Vitesse d'une orbite circulaire à l'altitude h : v = sqrt(GM / r)."""
        return np.sqrt(self.G * self.mass / (h + self.radius))

    def get_transfer_orbit_velocity(self, h, h1, h2):
        """Vitesse à l'altitude h sur l'ellipse de transfert entre h1 et h2
        (équation vis-viva avec a = (r1 + r2) / 2) :
            v² = GM (2/r - 1/a) = 2 GM (1/r - 1/(r1 + r2))"""
        r1 = self.radius + h1
        r2 = self.radius + h2
        r = self.radius + h
        return (2 * self.G * self.mass * ((1 / r) - (1 / (r1 + r2))))**0.5

    def get_Hohmann_transfer_deltaV(self, h1, h2):
        """Les deux impulsions (m/s) d'un transfert de Hohmann de l'orbite
        circulaire h1 vers l'orbite circulaire h2."""
        deltaV1 = self.get_transfer_orbit_velocity(h1, h1, h2) - self.get_circular_orbit_velocity(h1)
        deltaV2 = -(self.get_transfer_orbit_velocity(h2, h1, h2) - self.get_circular_orbit_velocity(h2))
        print(f'deltaV1: {deltaV1} m/s\ndeltaV2: {deltaV2} m/s')
        return deltaV1, deltaV2


class SpaceCraft(object):
    """Un vaisseau (sonde, fusée...) assimilé à un point matériel.

    Paramètres
    ----------
    mass : masse de la charge utile (kg), sans les étages
    p0 : position initiale (x, y) en m
    v0 : vitesse initiale (vx, vy) en m/s
    a0 : accélération initiale (ax, ay) en m/s²
    area : surface de référence pour la traînée (m²)
    F0 : force initiale (pour l'historique seulement)
    gridsize_min : distance (m) parcourue à chaque pas de temps, sert à
        choisir dt automatiquement
    min_dt, max_dt : bornes du pas de temps (s)
    engines : liste de tuples (modèle d'étage, masse de propergol), dans
        l'ordre de largage : le premier de la liste est largué en premier
    drag_coefficient : coefficient de traînée Cd (1 par défaut)

    Historique (une valeur par pas) : all_p, all_v, all_a, all_t (attention :
    all_t contient les pas dt, le temps est np.cumsum(all_t)), all_K, all_U,
    all_mass, all_parachute_tension...
    """

    def __init__(self, mass, p0, v0, a0, area, F0=(0, 0), gridsize_min=3,
                 min_dt=0.1, max_dt=1000, engines=None, drag_coefficient=1.):

        self.mass = mass  # charge utile en kg

        # étages / moteurs, du premier largué au dernier
        self.engines = list()
        if engines is not None:
            for istage, (iengine, ipropellant_mass) in enumerate(engines):
                self.engines.append(Engine(ipropellant_mass, model=iengine, stage_number=istage+1))

        self.max_microthrust = 0  # N
        self.microthrust = 0
        self.F = np.array(F0, dtype=float)  # force totale (Fx, Fy) en N
        self.p = np.array(p0, dtype=float)  # position (x, y) en m
        self.v = np.array(v0, dtype=float)  # vitesse (vx, vy) en m/s
        self.a = np.array(a0, dtype=float)  # accélération (ax, ay) en m/s²
        self.parachute_tension = np.zeros(2)  # (Tx, Ty) en N
        self.probe_area = float(area)  # surface de la sonde seule (m²)
        self.area = float(area)  # surface actuelle (sonde ou parachute) en m²
        self.drag_coefficient = float(drag_coefficient)
        self.gridsize_min = gridsize_min  # m
        self.max_dt = max_dt  # s
        self.min_dt = min_dt  # s
        self._last_dt = 0.  # pas de temps précédent (pour l'intégrateur de Verlet)

        # historique
        self.all_F = [np.array(F0, dtype=float), ]
        self.all_p = [np.array(self.p), ]
        self.all_v = [np.array(self.v), ]
        self.all_a = [np.array(self.a), ]
        self.all_t = [0., ]  # pas de temps dt (et non le temps t !)
        self.all_K = [np.nan, ]  # énergie cinétique (J)
        self.all_U = [np.nan, ]  # énergie potentielle gravitationnelle (J)
        self.all_mass = [float(self.get_mass()), ]

        self.t = 0.  # temps écoulé (s)
        self.all_parachute_tension = [self.parachute_tension, ]
        self.parachute_deployed = False
        self.all_parachute_deployed = [self.parachute_deployed, ]
        self.microthruster_on = False
        self.all_microthruster_on = [self.microthruster_on, ]
        self.all_microthrust = [self.microthrust, ]
        self.thruster_on = False
        self.all_thruster_on = [self.thruster_on, ]

        self.all_actions = list()  # événements (nom, position, temps) affichés sur la trajectoire

    def add_action(self, name):
        self.all_actions.append((name, np.copy(self.p), float(self.t)))

    def compute_dt(self):
        """Choisit dt pour que le vaisseau parcoure environ gridsize_min
        pendant le pas, en résolvant  s = V dt + A dt² / 2  pour dt
        (forme numériquement stable de la racine positive)."""
        V = np.sqrt(np.sum(self.v**2))
        A = np.sqrt(np.sum(self.a**2))
        s = self.gridsize_min
        denom = V + np.sqrt(V**2 + 2 * A * s)
        dt = 2 * s / denom if denom > 0 else self.max_dt
        return max(min(dt, self.max_dt), self.min_dt)

    def update(self, P, R, g, r=None, Fext=(0., 0.), dt=None):
        """Avance la simulation d'un pas de temps.

        P : pression ambiante (Pa)
        R : masse volumique de l'air (kg/m³)
        g : vecteur accélération gravitationnelle (m/s²) à la position actuelle
            (un scalaire 0 est accepté pour « pas de gravité »)
        r : ignoré (conservé pour compatibilité avec les anciens notebooks ;
            la distance au centre est calculée à partir de la position)
        Fext : force extérieure supplémentaire (N)
        dt : pas de temps (s), calculé automatiquement si None

        Retourne le pas de temps dt utilisé.

        Intégrateur : Verlet « vitesse »
            p(t+dt) = p(t) + v(t) dt + a(t) dt² / 2
            v(t+dt) = v(t) + [a(t) + a(t+dt)] dt / 2
        Comme les forces à t+dt ne sont connues qu'à l'appel suivant (c'est
        l'utilisateur qui fournit g, P, R), v(t+dt) est d'abord prédite avec
        a(t), puis corrigée au début du pas suivant avec a(t+dt).
        """
        g = np.asarray(g, dtype=float)
        if g.ndim == 0:
            g = np.full(2, float(g))

        if dt is None:
            dt = self.compute_dt()

        mass = self.get_mass()  # masse au début du pas

        # --- calcul des forces à l'instant t --------------------------------

        # micro-propulseur (poussée le long de la vitesse ; négative = freinage)
        if self.microthruster_on:
            self.microthrust = self.along_v(float(self.max_microthrust))
        else:
            self.microthrust = 0
            self.max_microthrust = 0

        # forces extérieures
        self.F = np.array(Fext, dtype=float)

        # traînée : F = 1/2 rho Cd A v², opposée à la vitesse
        v = np.sqrt(np.sum(self.v**2))
        drag = -self.along_v(0.5 * R * self.drag_coefficient * self.area * v**2)
        self.F += drag

        # poids et micro-propulseur
        self.F += mass * g
        self.F += self.microthrust

        # largage : seul le premier étage de la liste peut être largué, et
        # seulement s'il a été allumé et qu'il est vide (un étage supérieur vide
        # n'est pas largué tant que les étages inférieurs sont présents)
        if len(self.engines) > 0:
            if self.engines[0].is_empty() and self.engines[0].is_started():
                print(f'engine {self.engines[0].stage_number} detached')
                del self.engines[0]
                self.add_action('engine detached')

        # poussée des moteurs allumés, dirigée selon la vitesse (gravity turn)
        for iengine in self.engines:
            self.F += self.along_v(iengine.thrust(dt, p0=P))

        new_a = self.F / self.get_mass()

        # --- intégrateur de Verlet ------------------------------------------

        # correction de la vitesse prédite au pas précédent :
        # v(t) = v(t-dt) + [a(t-dt) + a(t)] dt / 2
        self.v += 0.5 * (new_a - self.a) * self._last_dt

        # énergies à l'instant t (U = -GMm/r = -|g| m r)
        r_now = np.sqrt(np.sum(self.p**2))
        self.all_K[-1] = 0.5 * mass * np.sum(self.v**2)
        self.all_U[-1] = -np.sqrt(np.sum(g**2)) * mass * r_now

        # tension du parachute : tout l'effort de traînée passe par le parachute
        if self.parachute_deployed:
            self.parachute_tension = -drag
        else:
            self.parachute_tension = np.zeros(2)
        self.all_parachute_tension[-1] = np.array(self.parachute_tension)

        # position à t+dt, puis vitesse prédite à t+dt (corrigée au prochain pas)
        self.p += self.v * dt + 0.5 * new_a * dt**2
        self.v += new_a * dt
        self.a = new_a
        self._last_dt = dt

        # --- sauvegarde de l'état à t+dt -----------------------------------
        self.all_F.append(np.array(self.F))
        self.all_p.append(np.array(self.p))
        self.all_v.append(np.array(self.v))
        self.all_a.append(np.array(self.a))
        self.all_t.append(float(dt))
        self.all_K.append(np.nan)  # calculées au prochain pas
        self.all_U.append(np.nan)
        self.all_parachute_tension.append(np.array(self.parachute_tension))
        self.all_parachute_deployed.append(bool(self.parachute_deployed))
        self.all_microthruster_on.append(bool(self.microthruster_on))
        self.all_microthrust.append(float(self.max_microthrust))
        self.all_thruster_on.append(any(e.is_started() and not e.is_empty() for e in self.engines))
        self.all_mass.append(float(self.get_mass()))
        self.t += dt
        return dt

    def get_mass(self):
        """Masse totale (kg) : charge utile + étages restants."""
        mass = float(self.mass)
        for iengine in self.engines:
            mass += iengine.get_mass()
        return mass

    def rotate(self, angle):
        """Tourne le vecteur vitesse de `angle` degrés (sens trigonométrique).
        Comme la poussée suit la vitesse, cela oriente aussi la fusée."""
        theta = np.deg2rad(angle)
        rot = np.array([[np.cos(theta), -np.sin(theta)],
                        [np.sin(theta), np.cos(theta)]])

        self.v = np.dot(rot, self.v)
        self.add_action(f'rotation by {angle} degrees')

    def deploy_parachute(self, area):
        """Déploie un parachute de surface `area` (m²) : il remplace la
        surface de la sonde dans le calcul de la traînée."""
        self.area = float(area)
        self.parachute_deployed = True

    def detach_parachute(self):
        if not self.parachute_deployed:
            raise Exception('parachute was not deployed')
        self.area = float(self.probe_area)
        self.parachute_deployed = False

    def start_microthruster(self, max_microthrust):
        """Allume le micro-propulseur avec une poussée de max_microthrust (N),
        > 0 vers l'avant, < 0 pour freiner. Sa masse de carburant est négligée."""
        self.max_microthrust = max_microthrust
        self.microthruster_on = True

    def stop_microthruster(self):
        self.microthruster_on = False

    def start_thruster(self):
        """Allume le prochain moteur non allumé (dans l'ordre de la liste)."""
        if len(self.engines) > 0:
            for iengine in self.engines:
                if not iengine.is_started():
                    iengine.start()
                    self.add_action('engine started')
                    print(f'engine {iengine.stage_number} started: {iengine.propellant_mass/1e3} T')
                    return
            raise Exception('All engines started')
        else:
            raise Exception('No engine attached')

    def stop_thruster(self):
        """Éteint le premier étage de la liste."""
        if len(self.engines) == 0:
            raise Exception('No engine attached')
        self.engines[0].stop()

    def along_v(self, a):
        """Projette le scalaire a selon la direction de la vitesse.

        Si la vitesse est nulle, on utilise la direction radiale (verticale
        locale, la planète étant à l'origine)."""
        if np.any(self.v != 0):
            u = self.v
        elif np.any(self.p != 0):
            u = self.p
        else:
            return np.zeros(2)
        return a * u / np.sqrt(np.sum(u**2))

    ###########################################################################
    # Graphiques
    ###########################################################################

    def plot_trajectory(self, planet, theta_target=None, overplot=False, altitude_target=None, alpha=0.01, color='tab:blue'):
        """Dessine la trajectoire autour de la planète.

        theta_target : (theta1, theta2) en degrés, zone cible à la surface
            (angle mesuré depuis l'axe y, dans le sens horaire)
        altitude_target : altitude(s) cible(s) en m, dessinées en cercles rouges
        overplot : dessine sur la figure courante (pour comparer des trajectoires)
        Couleurs : vert = parachute, violet = micro-poussée > 0, rouge = < 0
        """
        if not overplot:
            plt.figure(figsize=(10, 10))
        ax = plt.gca()

        xy = np.array(self.all_p)
        colors = np.where(self.all_parachute_deployed, 'tab:green', color)
        colors = np.where(np.array(self.all_microthrust) > 0, 'purple', colors)
        colors = np.where(np.array(self.all_microthrust) < 0, 'red', colors)

        plt.scatter(xy[:, 0], xy[:, 1], marker='.', c=colors, alpha=alpha)

        if not overplot:
            # couches d'atmosphère et planète
            for ih in planet.atm_model.h_limits:
                cc = matplotlib.patches.Circle((0., 0.), planet.radius + ih, color='gray', fill=True, alpha=0.1)
                ax.add_patch(cc)

            cc = matplotlib.patches.Circle((0., 0.), planet.radius, color='moccasin', fill=True)
            ax.add_patch(cc)

        if theta_target is not None:
            thetas = np.linspace(*theta_target, 100)
            target_xy = [planet.radius * np.cos(np.deg2rad(90 - thetas)),
                         planet.radius * np.sin(np.deg2rad(90 - thetas))]
            plt.plot(*target_xy, c='red')

        if altitude_target is not None:
            altitude_target = np.atleast_1d(altitude_target)
            for ialt in altitude_target:
                cc = matplotlib.patches.Circle((0., 0.), planet.radius + ialt, color='red', fill=False, alpha=0.5)
                ax.add_patch(cc)

        xlim = np.min(xy[:, 0]), np.max(xy[:, 0])
        ylim = np.min(xy[:, 1]), np.max(xy[:, 1])

        if theta_target is not None:
            xlim = min(xlim[0], np.min(target_xy[0])), max(xlim[1], np.max(target_xy[0]))
            ylim = min(ylim[0], np.min(target_xy[1])), max(ylim[1], np.max(target_xy[1]))

        dx = max((xlim[1] - xlim[0]), (ylim[1] - ylim[0])) * 0.1
        dy = dx

        # une dizaine de repères temporels le long de la trajectoire
        t = np.cumsum(self.all_t)
        times = np.arange(0, np.size(t), max(1, np.size(t) // 11))
        for itime in times:
            plt.scatter(xy[itime, 0], xy[itime, 1], marker='.', alpha=1, color='red')
            plt.text(xy[itime, 0] + dx*0.1, xy[itime, 1] + dy*0.1, '{:.0f}s'.format(t[itime]))

        plt.xlim(xlim[0] - dx, xlim[1] + dx)
        plt.ylim(ylim[0] - dy, ylim[1] + dy)

        for iaction in self.all_actions:
            plt.scatter(iaction[1][0], iaction[1][1], c='tab:green', marker='s')
            plt.text(iaction[1][0] - dx*0.1, iaction[1][1] + dy*0.1, '{} {:.0f}s'.format(iaction[0], iaction[2]), ha='right', color='tab:green')

        if not overplot:
            plt.xlabel('x (m)')
            plt.ylabel('y (m)')
            plt.title('Probe Trajectory')
            ax.set_aspect('equal', 'box')
            plt.grid()

    def plot_energy(self):
        """Énergies cinétique K, potentielle U et mécanique E = K + U.
        Sans frottement ni poussée, E doit rester constante."""
        t = np.cumsum(self.all_t)
        K = np.array(self.all_K)
        U = np.array(self.all_U)
        plt.figure()
        plt.plot(t, U, label='U')
        plt.plot(t, K, label='K')
        plt.plot(t, K + U, label='E')
        plt.xlabel('t (s)')
        plt.ylabel('Energy (J)')
        plt.title('Energy')
        plt.legend()
        plt.grid()

    def plot_velocity(self):
        plt.figure()
        plt.plot(np.cumsum(self.all_t), np.sqrt(np.sum(np.array(self.all_v)**2, axis=1)))
        plt.xlabel('t (s)')
        plt.ylabel('v (m/s)')
        plt.title('Probe Velocity')
        plt.grid()

    def plot_acceleration(self):
        plt.figure()
        plt.plot(np.cumsum(self.all_t), np.sqrt(np.sum(np.array(self.all_a)**2, axis=1)))
        plt.xlabel('t (s)')
        plt.ylabel(r'a (m/s$^2$)')
        plt.title('Probe Acceleration')
        plt.grid()

    def plot_mass(self):
        plt.figure()
        plt.plot(np.cumsum(self.all_t), self.all_mass)
        plt.xlabel('t (s)')
        plt.ylabel(r'mass (kg)')
        plt.title('Probe Mass')
        plt.grid()

    def plot_parachute_tension(self, max_tension=5e3):
        plt.figure()
        plt.plot(np.cumsum(self.all_t), np.sqrt(np.sum(np.array(self.all_parachute_tension)**2, axis=1)))
        plt.axhline(max_tension, c='red')
        plt.xlabel('t (s)')
        plt.ylabel(r'T (N)')
        plt.title('Parachute Tension')
        plt.grid()


###############################################################################
# Planètes prêtes à l'emploi
###############################################################################

# Mars : atmosphère tabulée de Grossir & Chazot (2019), de 1 m à 120 km
# (modèle exponentiel de la NASA laissé en commentaire comme alternative :
#  https://www.grc.nasa.gov/www/k-12/airplane/atmosmrm.html)
mars_atm = Atmosphere()
#mars_atm.add_layer(AtmosphericLayer([0, 7000], [-31, -0.000998], [.699, -0.00009], [.1921]))
#mars_atm.add_layer(AtmosphericLayer([7000, 20000], [-23.4, -0.00222], [.699, -0.00009], [.1921]))
mars_atm.add_layer(AtmosphericLayer([1, 120000], mars_atm_model.ftemp, mars_atm_model.fpres, mars_atm_model.fdens, model='function'))
Mars = Planet(6.417e23, 3389.5e3, mars_atm)

# Terre : U.S. Standard Atmosphere 1976, de 0 à 200 km
earth_atm = Atmosphere()
earth_atm.add_layer(AtmosphericLayer([0, 200e3], earth_atm_model.ftemp, earth_atm_model.fpres, earth_atm_model.fdens, model='function'))
Earth = Planet(5.972e24, 6371e3, earth_atm)
