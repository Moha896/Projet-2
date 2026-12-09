# Campagne de mesure – Banc virtuel

## Configuration

Les essais sont réalisés sur un banc virtuel :

- Simulation : 100 Hz.
- Enregistrement CSV : 50 Hz (1 000 échantillons sur 20 s).
- Télémétrie du Jeu B : 10 Hz (100 ms).

### Capteurs et repères

- Repère monde $R_o$ : ENU, $X, Y \in [-2, 2]\text{ m}$ et $Z \in [0, 3]\text{ m}$.
- Repère drone $R_b$ : FLU.
- Position de la caméra : $T_{bc} = (0.08, 0, 0.01)\text{ m}$.
- Position de la cible : $(1.20, 0, 1.35)\text{ m}$, demi-taille $0.17\text{ m}$.
- Caméra : $1280 \times 720\text{ px}$, $f_x = f_y = 920\text{ px}$, centre $(640, 360)\text{ px}$.
- Champ de vision utile : $|x| \le 0.85$, $|y| \le 0.62$.
- Bruit sur les coins : $\sigma_{\text{px}} = 0.8\text{ px}$.
- Jeu A : données filtrées avec $\tau_f = 0.050\text{ s}$.
- Jeu B : télémétrie à 10 Hz, $\sigma_v \approx 0.025\text{ m/s}$, $\omega_z$ obtenu par dérivation de l'attitude.

## 2. Résultats des essais

Chaque essai dure 20 secondes et contient 1 000 échantillons.

### Essai 1 – Orbite latérale avec lacet

- Profondeur $Z$ : de 1,920 à 2,023 m (moyenne : 1,988 m).
- Vitesse du Jeu A : moyenne de 0,064 m/s, maximum de 0,065 m/s.
- $\omega_{z,A}$ : moyenne de 0,031 rad/s, maximum de 0,148 rad/s.
- Écart moyen de vitesse entre A et B : 0,0372 m/s.
- Visibilité : 100 %.

### Essai 2 – Sans parallaxe

Le drone reste presque immobile autour de $(-0.80, 0, 1.35)\text{ m}$.

- Profondeur $Z$ : de 1,920 à 1,928 m.
- Vitesse du Jeu A : moyenne de 0,006 m/s, maximum de 0,010 m/s.
- $|\omega_{z,A}|_{\max}$ : 0,002 rad/s.
- Écart moyen de vitesse entre A et B : 0,0369 m/s.
- Visibilité : 100 %.

### Essai 3 – Avancement direct

Le drone avance directement vers la cible. Sa position selon l'axe $x$ passe de -0,80 à -0,09 m.

- Profondeur $Z$ : de 1,919 à 1,206 m.
- Vitesse du Jeu A : moyenne et maximum de 0,036 m/s.
- $\omega_{z,A} = 0\text{ rad/s}$.
- Écart moyen de vitesse entre A et B : 0,0394 m/s.
- Visibilité : 100 %.

### Essai 4 – Oscillations latérales rapides

Le drone effectue des oscillations latérales à 0,85 Hz, avec une amplitude de 0,65 m.

- Profondeur $Z$ : de 1,920 à 1,914 m.
- Vitesse du Jeu A : moyenne de 0,201 m/s, maximum de 0,240 m/s.
- $|\omega_{z,A}|_{\max}$ : 0,087 rad/s.
- Écart moyen de vitesse entre A et B : 0,0992 m/s (maximum : 0,3403 m/s).
- Visibilité : 100 %.

### Essai 5 – Orbite rapide élargie

Le drone effectue une orbite plus large, avec une consigne de vitesse latérale de -0,82 m/s.

- Profondeur $Z$ : de 1,918 à 2,075 m (valeur finale : 2,003 m).
- Vitesse du Jeu A : moyenne de 0,116 m/s, maximum de 0,118 m/s.
- $|\omega_{z,A}|_{\max}$ : 0,263 rad/s.
- Écart moyen de vitesse entre A et B : 0,0365 m/s.

### Essai 6 – Translation oblique à vitesse fixe

Le drone effectue une translation oblique avec une vitesse commandée de 0,12 m/s et un angle de $25^\circ$.

- Profondeur $Z$ : de 2,626 à 2,294 m (moyenne : 2,460 m).
- Vitesse du Jeu A : moyenne de 0,0171 m/s, maximum de 0,0172 m/s.
- $|\omega_{z,A}|_{\max}$ : 0,0019 rad/s.
- Écart moyen de vitesse entre A et B : environ 0,0377 m/s.
- Visibilité : 100 %.

### Essai 7 – Orbites en boucle ouverte

Quatre configurations sont testées avec deux rayons d'orbite et différentes vitesses.

- Essai 7a : $R = 1.5\text{ m}$ et $v = 0.18\text{ m/s}$.
  - Profondeur $Z$ : de 1,4200 à 1,0847 m (moyenne : 1,3962 m).
  - Vitesse du Jeu A : moyenne de 0,1680 m/s, maximum de 0,1800 m/s.
  - $\omega_{z,A}$ : moyenne de 0,1197 rad/s, maximum de 0,1200 rad/s.
  - Écart moyen de vitesse entre A et B : 0,0387 m/s.
  - Visibilité : 100 %.

- Essai 7b : $R = 1.5\text{ m}$ et $v = 0.32\text{ m/s}$.
  - Profondeur $Z$ : de 1,4200 à 1,0521 m (minimum : 0,5700 m ; moyenne : 1,1121 m).
  - Vitesse du Jeu A : moyenne de 0,3025 m/s, maximum de 0,3200 m/s.
  - $\omega_{z,A}$ : moyenne de 0,2128 rad/s, maximum de 0,2133 rad/s.
  - Écart moyen de vitesse entre A et B : 0,0390 m/s.
  - Visibilité : 100 %.

- Essai 7c : $R = 2.5\text{ m}$ et $v = 0.22\text{ m/s}$.
  - Profondeur $Z$ : de 2,4200 à 1,7816 m (minimum : 1,7700 m ; moyenne : 2,1801 m).
  - Vitesse du Jeu A : moyenne de 0,2113 m/s, maximum de 0,2200 m/s.
  - $\omega_{z,A}$ : moyenne de 0,0878 rad/s, maximum de 0,0880 rad/s.
  - Écart moyen de vitesse entre A et B : 0,0386 m/s.
  - Visibilité : 100 %.

- Essai 7d : $R = 2.5\text{ m}$ et $v = 0.38\text{ m/s}$.
  - Profondeur $Z$ : de 2,4200 à 0,5266 m (minimum : 0,5217 m ; moyenne : 1,7354 m).
  - Vitesse du Jeu A : moyenne de 0,3278 m/s, maximum de 0,3800 m/s.
  - $\omega_{z,A}$ : moyenne de 0,1517 rad/s, maximum de 0,1520 rad/s.
  - Écart moyen de vitesse entre A et B : 0,0382 m/s.
  - Visibilité : 99,70 %.
