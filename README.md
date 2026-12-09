# gravity — simulations de trajectoires dans un champ de gravité

Petite bibliothèque Python (`simlib.py`) et notebooks Jupyter pour simuler,
pas à pas, le mouvement d'un objet (balle, sonde, fusée, satellite) soumis à
la gravité d'une planète, à la traînée atmosphérique et à la poussée de
moteurs-fusées. Conçu pour l'enseignement au collégial.

## Contenu

| Fichier | Rôle |
|---|---|
| `simlib.py` | Le modèle : planètes, atmosphères, moteurs, vaisseau, intégrateur |
| `mars_atm_model.py` | Atmosphère de Mars tabulée (Grossir & Chazot, 2019), 0–120 km |
| `earth_atm_model.py` | Atmosphère terrestre tabulée (U.S. Standard Atmosphere 1976), 0–200 km |
| `introduction.ipynb` | Introduction : intégration pas à pas d'un projectile, avec et sans frottement |
| `projectile_avec_frottement.ipynb` | Comparaison simulation / données mesurées (`data_projectile.txt`) |
| `reentry_simulation.ipynb` | Rentrée atmosphérique d'une sonde sur Mars avec parachute |
| `orbital_change.ipynb` | Orbite circulaire et changement d'orbite autour de Mars |
| `GEO_transfer.ipynb` | Lancement d'une Ariane 5 et transfert de Hohmann vers l'orbite géostationnaire |
| `asteroid.ipynb` | Interception d'un astéroïde (en cours d'écriture) |

## Installation

Il faut Python 3 avec `numpy`, `scipy` et `matplotlib` (et `pandas` pour
`projectile_avec_frottement.ipynb`) :

```bash
pip install numpy scipy matplotlib pandas jupyter
```

Les notebooks importent `simlib` : lancez Jupyter depuis ce dossier.

## Exemple minimal

```python
import numpy as np
import simlib

mars = simlib.Mars
h0 = 2000e3                                        # altitude (m)
p0 = (0, mars.radius + h0)                         # position (m)
v0 = (mars.get_circular_orbit_velocity(h0), 0)     # vitesse (m/s)
probe = simlib.SpaceCraft(300, p0, v0, (0, 0), 0, gridsize_min=30000)

for i in range(1500):
    P, R, g, h = mars.get_PRgh(probe.p)            # conditions au point actuel
    probe.update(P, R, g)                          # un pas de temps
    if h < 0:
        print('crash !')
        break

probe.plot_trajectory(mars, altitude_target=h0, alpha=0.3)
probe.plot_energy()
```

La boucle de simulation est volontairement écrite par l'utilisateur : c'est
là qu'on décide quand allumer un moteur, déployer un parachute, tourner,
etc. La classe `Action` permet de n'exécuter un événement qu'une seule fois.

---

## Le modèle physique

### Géométrie et unités

- Le problème est **plan (2D)**. La planète est une sphère (un disque) de
  rayon $R_p$ et de masse $M$ **centrée à l'origine et immobile**.
- Le vaisseau est un **point matériel** de position $\vec p = (x, y)$ et de
  vitesse $\vec v$. Son orientation n'est pas modélisée (voir *poussée*).
- L'altitude est $h = |\vec p| - R_p$.
- La planète **ne tourne pas** : pas de vitesse d'entraînement au lancement,
  pas de force de Coriolis ni centrifuge, et l'atmosphère est immobile.
- Unités SI partout (m, s, kg, N, Pa), sauf la température en °C.

### Deuxième loi de Newton

$$
m\,\vec a = \vec F_g + \vec F_D + \vec F_T + \vec F_\mu + \vec F_{ext}
$$

#### Gravité

Loi de la gravitation universelle de Newton (planète à symétrie sphérique) :

$$
\vec F_g = m\,\vec g, \qquad
\vec g = -\frac{G M}{(R_p + h)^2}\,\hat r, \qquad
G = 6{,}6743\times10^{-11}\ \mathrm{N\,m^2/kg^2}
$$

où $\hat r = \vec p / |\vec p|$. C'est `Planet.get_g()` et `Planet.get_PRgh()`.

| Planète | $M$ (kg) | $R_p$ (km) |
|---|---|---|
| Mars | $6{,}417\times10^{23}$ | 3389,5 |
| Terre | $5{,}972\times10^{24}$ | 6371 |

#### Traînée

$$
\vec F_D = -\tfrac12\,\rho(h)\,C_D\,A\,|\vec v|\,\vec v
$$

- $\rho(h)$ : masse volumique de l'atmosphère à l'altitude $h$ ;
- $A$ : surface de référence (`area`) ; quand un parachute est déployé, sa
  surface **remplace** celle de la sonde ;
- $C_D$ : coefficient de traînée (`drag_coefficient`, **1 par défaut**,
  donc en pratique $C_D A$ est la « surface effective »).

La traînée est toujours opposée à la vitesse (pas de portance). Le vent est
nul.

**Tension du parachute** : on suppose que toute la traînée passe par le
parachute, donc la tension dans les suspentes vaut $|\vec F_D|$.

#### Poussée des moteurs

Chaque étage (`Engine`) est décrit par sa poussée dans le vide $F_{vac}$,
son impulsion spécifique dans le vide $I_{sp}$, sa masse à vide et le
diamètre de sortie de sa tuyère (aire $A_e$).

- Vitesse d'éjection et débit massique (constants) :

$$
v_e = I_{sp}\,g_0, \qquad \dot m = \frac{F_{vac}}{I_{sp}\,g_0},
\qquad g_0 = 9{,}80665\ \mathrm{m/s^2}
$$

- Poussée à la pression ambiante $P(h)$ (perte de poussée due à la
  contre-pression sur la sortie de la tuyère) :

$$
F_T = F_{vac} - A_e\,P(h)
$$

- Pendant un pas $\Delta t$, l'étage consomme $\dot m\,\Delta t$ de
  propergol. S'il en reste moins, il ne pousse que pendant la fraction du
  pas correspondante.
- **La poussée est dirigée selon la vitesse** (hypothèse de *gravity turn* :
  la fusée est toujours alignée avec sa vitesse). Pour « orienter » la
  fusée, on fait tourner le vecteur vitesse avec `SpaceCraft.rotate(angle)`.
  Si la vitesse est nulle, la poussée est verticale.
- Les étages sont rangés dans l'ordre de largage. Seul le premier de la
  liste peut être largué, quand il a été allumé et qu'il est vide.
- Masse du vaisseau : $m = m_{charge\ utile} + \sum (m_{sèche} + m_{propergol})$
  sur les étages encore attachés.

**Équation de Tsiolkovski** (`compute_deltaV`, `compute_propellant_mass`) :

$$
\Delta v = v_e \ln\frac{m_i}{m_f}
\qquad\Longleftrightarrow\qquad
m_{propergol} = m_f\left(e^{\Delta v / v_e} - 1\right)
$$

Elle est utile pour dimensionner une manœuvre, mais la simulation, elle,
intègre la poussée pas à pas (avec gravité et traînée).

Les données d'Ariane 5 ECA fournies (`ariane_booster`, `ariane_stage1`,
`ariane_stage2`) sont des ordres de grandeur tirés de la littérature :

| Étage | $F_{vac}$ (kN) | $I_{sp}$ (s) | masse sèche (t) | masse pleine (t) |
|---|---|---|---|---|
| EAP P241 (booster à poudre, ×2) | 7080 | 275 | 33 | 273 |
| EPC H173 (Vulcain 2) | 1390 | 432 | 14,7 | 184,7 |
| ESC-A (HM7B) | 67 | 446 | 4,54 | 19,44 |

`ariane_stage2_second_burn` est une astuce pour rallumer l'ESC-A : un second
« moteur » de masse sèche nulle qui contient le propergol du 2ᵉ allumage.

#### Micro-propulseur

`start_microthruster(F)` applique une force constante $F$ le long de la
vitesse ($F>0$ : accélération, $F<0$ : freinage). La masse de carburant
consommée est négligée.

### Atmosphère

Une `Atmosphere` est un empilement de couches (`AtmosphericLayer`) qui
donnent $T(h)$, $P(h)$ et $\rho(h)$.

- **Modèles tabulés** (utilisés par défaut pour Mars et la Terre) : la
  température est interpolée linéairement, la pression et la masse
  volumique le sont en $\log$ :

$$
\rho(h) = \rho_i \left(\frac{\rho_{i+1}}{\rho_i}\right)^{\frac{h-h_i}{h_{i+1}-h_i}}
$$

  ce qui revient à supposer une décroissance exponentielle
  $\rho \propto e^{-h/H}$ entre deux points du tableau (atmosphère
  isotherme par morceaux, de hauteur d'échelle $H$ constante sur chaque
  intervalle).
- **Modèle exponentiel** (option, modèle de la NASA pour Mars) :
  $T = T_0 + \alpha h$, $P = P_0\,e^{-kh}$ et la loi des gaz parfaits
  $\rho = P / (R_{spec}\,T)$ avec $R_{spec} = 192{,}1\ \mathrm{J/(kg\,K)}$
  pour Mars.
- En dessous de la couche la plus basse, on garde les valeurs du bas.
  **Au-dessus du sommet de l'atmosphère, c'est le vide** : $P = \rho = 0$.

### Orbites

Pour une orbite circulaire de rayon $r = R_p + h$ :

$$
v_{circ} = \sqrt{\frac{GM}{r}}
$$

Sur une ellipse de demi-grand axe $a$, l'équation *vis-viva* donne
$v^2 = GM\left(\frac{2}{r} - \frac1a\right)$. Pour un **transfert de Hohmann**
entre deux orbites circulaires $r_1$ et $r_2$, $a = (r_1 + r_2)/2$ et

$$
\Delta v_1 = \sqrt{\frac{2GM\,r_2}{r_1(r_1+r_2)}} - \sqrt{\frac{GM}{r_1}},
\qquad
\Delta v_2 = \sqrt{\frac{GM}{r_2}} - \sqrt{\frac{2GM\,r_1}{r_2(r_1+r_2)}}
$$

(`Planet.get_Hohmann_transfer_deltaV`).

### Énergie

À chaque pas, on enregistre l'énergie cinétique et l'énergie potentielle
gravitationnelle :

$$
K = \tfrac12 m v^2, \qquad U = -\frac{GMm}{r} = -|\vec g|\,m\,r,
\qquad E = K + U
$$

Sans traînée ni poussée, $E$ doit rester constante : `plot_energy()` est un
bon moyen de vérifier la précision de la simulation (et de voir l'énergie
dissipée par la traînée ou apportée par les moteurs).

---

## Méthode numérique

### Intégrateur de Verlet « vitesse »

À chaque appel de `SpaceCraft.update(P, R, g)` :

1. on calcule la force totale au temps $t$ et $\vec a(t) = \vec F / m$ ;
2. on termine le pas précédent :
   $\vec v(t) = \vec v(t-\Delta t) + \tfrac12\left[\vec a(t-\Delta t) + \vec a(t)\right]\Delta t$ ;
3. on avance la position :
   $\vec p(t+\Delta t) = \vec p(t) + \vec v(t)\,\Delta t + \tfrac12\vec a(t)\,\Delta t^2$ ;
4. on prédit la vitesse $\vec v(t+\Delta t) \approx \vec v(t) + \vec a(t)\,\Delta t$,
   qui sera corrigée à l'étape 2 du pas suivant.

Pour des forces qui ne dépendent que de la position (gravité), c'est
exactement l'algorithme de Verlet vitesse : il est d'ordre 2 et conserve
très bien l'énergie sur de longues durées (orbites stables). La correction
est décalée d'un pas parce que c'est l'utilisateur qui fournit $\vec g$, $P$
et $\rho$ à la position courante. Les forces qui dépendent de la vitesse
(traînée) sont évaluées avec la vitesse prédite.

### Pas de temps adaptatif

Si `dt` n'est pas imposé, il est choisi pour que le vaisseau parcoure
environ `gridsize_min` mètres pendant le pas, en résolvant

$$
s = V\,\Delta t + \tfrac12 A\,\Delta t^2
\quad\Rightarrow\quad
\Delta t = \frac{2s}{V + \sqrt{V^2 + 2As}}
$$

puis borné entre `min_dt` et `max_dt`. Plus `gridsize_min` est petit, plus
la simulation est précise… et lente.

### Historique

Chaque pas ajoute une entrée aux listes `all_p`, `all_v`, `all_a`, `all_t`,
`all_mass`, `all_K`, `all_U`, … Attention : **`all_t` contient les pas de
temps $\Delta t$**, le temps écoulé est `np.cumsum(all_t)` (ou `t` pour le
temps courant).

---

## Hypothèses et limites (résumé)

- Mouvement plan, point matériel, pas d'attitude ni de portance.
- Planète sphérique, homogène, immobile et sans rotation ; un seul corps
  attracteur (pas de Soleil, de Lune, ni de perturbations $J_2$).
- Atmosphère immobile (pas de vent), uniquement fonction de l'altitude.
- $C_D$ constant (pas d'effet du nombre de Mach ni de Reynolds).
- Poussée toujours alignée avec la vitesse ; débit et $I_{sp}$ constants.
- Micro-propulseur sans consommation de masse.
- Pas de modélisation thermique de la rentrée.

## Licence

Copyright (C) 2025 Thomas Martin

Ce programme est un logiciel libre : vous pouvez le redistribuer et/ou le
modifier selon les termes de la **GNU General Public License version 3**
telle que publiée par la Free Software Foundation. Il est distribué dans
l'espoir qu'il sera utile, mais **sans aucune garantie**. Voir le fichier
[`LICENSE`](LICENSE) pour le texte complet.
