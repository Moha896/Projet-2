# Campagne de mesure – Banc virtuel

## 1. Configuration

Les essais sont réalisés sur un banc virtuel, en remplacement
des expérimentations sur le drone DJI Tello et le système Vicon.

- Simulation : 100 Hz.
- Enregistrement CSV : 50 Hz (1 000 échantillons sur 20 s).
- Télémétrie du Jeu B : 10 Hz (100 ms).

### Capteurs et repères

- Repère monde $R_o$ : ENU.
- Repère drone $R_b$ : FLU.
- Repère caméra $R_c$ : axe horizontal vers la droite,
  axe vertical vers le bas et axe optique vers l'avant.
- Volière des essais 1 à 5 : $X,Y \in [-2,2]\text{ m}$,
  $Z \in [0,3]\text{ m}$.
- Volière des essais 6 et 7 : $X,Y \in [-4,4]\text{ m}$,
  $Z \in [0,3]\text{ m}$.
- Position de la caméra dans le repère du drone :
  $T_{bc} = (0.08,0,0.01)\text{ m}$.
- Position fixe de la cible : $(1.20,0,1.35)\text{ m}$.
- Cible des essais 1 à 6 : marqueur plan simulé
  de demi-taille $0.17\text{ m}$.
- Cible de l'essai 7 : cible ponctuelle virtuelle
  omnidirectionnelle.
- Caméra : $1280 \times 720\text{ px}$,
  $f_x=f_y=920\text{ px}$,
  centre optique $(640,360)\text{ px}$.
- Seuils de visibilité simulés pour les essais 1 à 5 :
  $|x|\leq 0.85$, $|y|\leq 0.62$.
- Champ de vision utile pour les essais 6 et 7 :
  $|x|\leq 0.696$, $|y|\leq 0.391$.
- Bruit des mesures visuelles simulées :
  $\sigma_{\text{px}}=0.8\text{ px}$.
- Jeu A : données filtrées avec $\tau_f=0.050\text{ s}$.
- Jeu B : télémétrie à 10 Hz,
  $\sigma_v\approx 0.025\text{ m/s}$,
  $\omega_z$ obtenu par dérivation de l'attitude.

L'agrandissement de la volière pour les essais 6 et 7
permet d'éviter la saturation des trajectoires.
La cible ponctuelle virtuelle de l'essai 7 permet
une observation depuis différents angles.

## 2. Résultats des essais

La campagne comprend sept scénarios correspondant
à dix essais enregistrés.

Chaque essai dure 20 secondes et contient 1 000 échantillons.

### Essai 1 – Orbite latérale avec lacet

- Profondeur $Z$ : de 1,920 à 2,023 m
  (moyenne : 1,988 m).
- Vitesse du Jeu A : moyenne de 0,064 m/s,
  maximum de 0,065 m/s.
- $\omega_{z,A}$ : stabilisation autour de 0,031 rad/s,
  valeur absolue maximale de 0,148 rad/s.
- Écart moyen de vitesse entre A et B : 0,0372 m/s.
- Visibilité simulée : 100 %.

### Essai 2 – Faible parallaxe

Le drone reste presque immobile autour de
$(-0.80,0,1.35)\text{ m}$.

- Profondeur $Z$ : de 1,920 à 1,928 m.
- Vitesse du Jeu A : moyenne de 0,006 m/s,
  maximum de 0,010 m/s.
- $|\omega_{z,A}|_{\max}$ : 0,002 rad/s.
- Écart moyen de vitesse entre A et B : 0,0369 m/s.
- Visibilité simulée : 100 %.

### Essai 3 – Avancement direct

Le drone avance directement vers la cible.
Sa position selon l'axe $x$ passe de -0,80 à -0,09 m.

- Profondeur $Z$ : de 1,919 à 1,206 m.
- Vitesse du Jeu A : moyenne et maximum de 0,036 m/s.
- $\omega_{z,A}=0\text{ rad/s}$.
- Écart moyen de vitesse entre A et B : 0,0394 m/s.
- Visibilité simulée : 100 %.

### Essai 4 – Oscillations latérales rapides

Le drone effectue des oscillations latérales à 0,85 Hz,
avec une amplitude de consigne de 0,65 m.

- Profondeur $Z$ : de 1,920 à 1,914 m.
- Vitesse du Jeu A : moyenne de 0,201 m/s,
  maximum de 0,240 m/s.
- $|\omega_{z,A}|_{\max}$ : 0,087 rad/s.
- Écart moyen de vitesse entre A et B : 0,0992 m/s
  (maximum : 0,3403 m/s).
- Visibilité simulée : 100 %.

### Essai 5 – Orbite rapide

Le drone effectue un mouvement orbital plus rapide
que celui de l'essai 1, avec une consigne de vitesse
latérale de -0,82 m/s.

- Profondeur $Z$ : comprise entre 1,918 et 2,075 m
  (valeur finale : 2,003 m).
- Vitesse du Jeu A : moyenne de 0,116 m/s,
  maximum de 0,118 m/s.
- $|\omega_{z,A}|_{\max}$ : 0,263 rad/s.
- Écart moyen de vitesse entre A et B : 0,0365 m/s.

Le drone atteint une limite de la volière initiale,
ce qui constitue une limitation de cet essai.

### Essai 6 – Translation oblique à vitesse constante

Le drone effectue une translation oblique à une vitesse
constante de 0,12 m/s, avec une direction de $25^\circ$
dans le plan horizontal du repère monde.

- Profondeur $Z$ : de 3,8018 à 1,4829 m
  (moyenne : 2,6306 m).
- Profondeur inverse $\chi$ : de 0,26303 à 0,67434 m⁻¹.
- Vitesse du Jeu A : moyenne de 0,1197 m/s,
  maximum de 0,1201 m/s.
- Distance parcourue : 2,40 m.
- $|\omega_{z,A}|_{\max}$ : 0,0289 rad/s.
- Écart moyen de vitesse entre A et B : 0,0377 m/s.
- Visibilité simulée : 100 %.

### Essai 7 – Orbites en boucle ouverte

Quatre configurations sont testées avec deux rayons
d'orbite et deux vitesses pour chaque rayon.

Le drone conserve une orientation dirigée vers la cible
virtuelle, selon la relation $\psi=\theta+\pi$.

La vitesse angulaire théorique est définie par :

$$\omega=\frac{v}{R}$$

#### Essai 7a : $R=1.5\text{ m}$ et $v=0.18\text{ m/s}$

- Profondeur $Z$ : constante à 1,4200 m.
- Profondeur inverse $\chi$ : constante à 0,70423 m⁻¹.
- Vitesse du Jeu A : moyenne de 0,1796 m/s,
  maximum de 0,1800 m/s.
- $\omega_{z,A}$ : moyenne de 0,1197 rad/s,
  maximum de 0,1200 rad/s.
- Rayon moyen obtenu : 1,5000 m.
- Arc parcouru : 137,51°.
- Écart moyen de vitesse entre A et B : 0,0379 m/s.
- Visibilité simulée : 100 %.

#### Essai 7b : $R=1.5\text{ m}$ et $v=0.32\text{ m/s}$

- Profondeur $Z$ : constante à 1,4200 m.
- Profondeur inverse $\chi$ : constante à 0,70423 m⁻¹.
- Vitesse du Jeu A : moyenne de 0,3193 m/s,
  maximum de 0,3200 m/s.
- $\omega_{z,A}$ : moyenne de 0,2128 rad/s,
  maximum de 0,2133 rad/s.
- Rayon moyen obtenu : 1,5000 m.
- Arc parcouru : 244,46°.
- Écart moyen de vitesse entre A et B : 0,0374 m/s.
- Visibilité simulée : 100 %.

#### Essai 7c : $R=2.5\text{ m}$ et $v=0.22\text{ m/s}$

- Profondeur $Z$ : constante à 2,4200 m.
- Profondeur inverse $\chi$ : constante à 0,41322 m⁻¹.
- Vitesse du Jeu A : moyenne de 0,2195 m/s,
  maximum de 0,2200 m/s.
- $\omega_{z,A}$ : moyenne de 0,0878 rad/s,
  maximum de 0,0880 rad/s.
- Rayon moyen obtenu : 2,5000 m.
- Arc parcouru : 100,84°.
- Écart moyen de vitesse entre A et B : 0,0367 m/s.
- Visibilité simulée : 100 %.

#### Essai 7d : $R=2.5\text{ m}$ et $v=0.38\text{ m/s}$

- Profondeur $Z$ : constante à 2,4200 m.
- Profondeur inverse $\chi$ : constante à 0,41322 m⁻¹.
- Vitesse du Jeu A : moyenne de 0,3791 m/s,
  maximum de 0,3800 m/s.
- $\omega_{z,A}$ : moyenne de 0,1517 rad/s,
  maximum de 0,1520 rad/s.
- Rayon moyen obtenu : 2,5000 m.
- Arc parcouru : 174,18°.
- Écart moyen de vitesse entre A et B : 0,0392 m/s.
- Visibilité simulée : 100 %.

## 3. Limites de la campagne

- Les données sont générées par simulation et ne constituent
  pas des mesures expérimentales réelles.
- La télémétrie Tello et les mesures visuelles sont modélisées
  numériquement avec ajout de bruit.
- L'essai 5 présente une limitation liée aux dimensions
  de la volière initiale.
- L'utilisation d'une cible ponctuelle omnidirectionnelle
  dans l'essai 7 constitue une simplification du modèle
  d'observation.

## 4. Perspectives – J3

Les données enregistrées serviront à la validation hors ligne
des observateurs de profondeur étudiés au J1.

Les profondeurs estimées seront comparées à la vérité terrain
simulée en utilisant les jeux d'entrées A et B.

L'objectif sera d'évaluer :

- La précision de l'estimation de profondeur.
- La vitesse de convergence des observateurs.
- L'influence de l'excitation du mouvement.
- La sensibilité au bruit et à la fréquence d'échantillonnage.
- L'apport de la commande active lors de son intégration
  dans la boucle de simulation.
