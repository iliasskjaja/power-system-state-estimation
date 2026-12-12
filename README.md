# Estimation d'état d'un réseau électrique — IEEE 14 bus

Estimateur d'état en moindres carrés pondérés (WLS) pour un réseau de transport,
appliqué au jeu de test **IEEE 14 bus**. Le point de fonctionnement de référence est
résolu par un load flow Newton-Raphson, les mesures sont synthétiques et bruitées,
et l'estimateur reconstruit tensions et angles à partir de ces seules mesures.

Démo interactive : **https://iliasskjaja.github.io/power-system-state-estimation/**

[![CI](https://github.com/iliasskjaja/power-system-state-estimation/actions/workflows/ci.yml/badge.svg)](https://github.com/iliasskjaja/power-system-state-estimation/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)
![License](https://img.shields.io/badge/license-MIT-green)

![Réseau IEEE 14 bus et points de mesure](figures/network.png)

## Load flow ou estimation d'état ?

| | Load flow | Estimation d'état |
|---|---|---|
| Entrées | injections et consignes **spécifiées** (P des groupes, V des groupes, charges) | **mesures** de tension, d'injection et de flux, bruitées et redondantes |
| Inconnues | V et θ de chaque bus | V et θ de chaque bus |
| Système | carré, une solution | sur-déterminé, solution au sens des moindres carrés |
| Question | où le réseau va-t-il se stabiliser ? | quel est le point de fonctionnement réel, vu par la télémesure ? |

L'estimation d'état est ce qui tourne dans un centre de conduite : le load flow
planifie, l'estimateur observe. Le TP de répartition de puissance donnait les
entrées ; ici les entrées sont remplacées par 53 mesures bruitées.

## Ce que fait le code

- **Load flow Newton-Raphson** polaire avec Jacobien analytique, tap des
  transformateurs et shunt inclus dans la matrice d'admittances.
- **Modèle de mesure** : tension de bus, injection P/Q de bus, flux P/Q aux
  extrémités de branches, avec Jacobien analytique vérifié contre différences finies.
- **Estimateur WLS** : Gauss-Newton, 27 états (13 angles + 14 modules), poids
  `1/σ²`, initialisation à plat (1,0 pu, 0°).
- **Test d'observabilité** par rang du Jacobien (SVD), qui nomme les bus dont
  aucun état n'est fixé par les mesures.
- **Démo navigateur** : même modèle, mêmes données, recalculés à chaque clic.

## Résultats mesurés

Réseau `case14` (100 MVA, 14 bus, 20 branches, 5 transformateurs). Load flow de
référence : convergence en 5 itérations, déséquilibre final 1,6·10⁻¹⁴ pu, pertes
actives **13,393 MW**.

Vérification du load flow contre deux sources indépendantes :

| Comparaison | Écart max |
|---|---|
| valeurs publiées IEEE 14 bus (colonnes Vm/Va de `case14`) | 1,33·10⁻³ pu / 0,017° |
| `pandapower` `networks.case14()` + `runpp` | 4,4·10⁻¹⁶ pu / 8,9·10⁻¹⁵° |

### Récupération exacte

Mesures sans bruit, jeu complet : l'estimateur retrouve le point de
fonctionnement à **4,4·10⁻¹⁶ pu** en tension et **9,5·10⁻¹⁵ °** en angle,
objectif J ≈ 6·10⁻²⁵, en 5 itérations depuis l'initialisation à plat.

### Mesures bruitées

Bruit gaussien à σ nominal (0,4 % en tension, 1 MW / 1 MVar en puissance),
graine fixe 20261212, 53 mesures pour 27 états (redondance 26) :

| Grandeur | Valeur |
|---|---|
| Erreur max sur la tension | **4,03·10⁻³ pu** (4,0 m pu) |
| Erreur max sur l'angle | **0,276 °** |
| Erreur RMS tension / angle | 1,88·10⁻³ pu / 0,134 ° |
| Objectif J (26 degrés de liberté) | 16,4 |
| Itérations | 5 |

J suit une loi du χ² à 26 degrés de liberté : sur 50 tirages, la moyenne de J
vaut 27,8 pour 26 attendus. C'est le contrôle de cohérence statistique classique
d'un estimateur WLS.

### Sensibilité au bruit (50 tirages par niveau)

| Bruit (× σ nominal) | Erreur max \|ΔV\| | RMS \|Δθ\| | J moyen |
|---|---|---|---|
| 0 | 0 m pu | 0 ° | 0 |
| 0,25 | 1,40 m pu | 0,075 ° | 1,7 |
| 0,5 | 2,79 m pu | 0,151 ° | 6,9 |
| 1 | 5,58 m pu | 0,302 ° | 27,8 |
| 2 | 11,16 m pu | 0,604 ° | 111,1 |
| 4 | 22,28 m pu | 1,210 ° | 444,2 |

L'erreur croît linéairement avec le bruit, et J croît comme son carré : le
comportement attendu d'un estimateur non biaisé.

![Tension et angle, référence contre estimé](figures/estimate.png)

![Erreur en fonction du niveau de bruit](figures/error_vs_noise.png)

## Observabilité : ce qui se passe quand on perd des mesures

27 états à déterminer. Le jeu complet (53 canaux) donne un Jacobien de rang 27,
conditionné à 49. Si on retire toutes les télémesures de la zone 10-14, y compris
les injections des bus frontières 6 et 9 qui dépendent des tensions voisines, il
reste 33 canaux mais le rang tombe à **17** : 10 directions de l'état ne sont
fixées par aucune mesure.

Le code ne renvoie pas un résultat plausible dans ce cas, il lève une exception
qui nomme les bus concernés :

```
NotObservableError: measurement set is not observable: rank(Jacobian) = 17 < 27 states
with 33 measurements; unobservable buses: 10, 11, 12, 13, 14
```

C'est le point dur de l'estimation d'état : une solution de moindres carrés
existe toujours, mais elle n'a aucun sens si le réseau n'est pas observable.

## Démo en ligne

La page `docs/` refait le calcul dans le navigateur : mêmes données, même
modèle de mesure, même Gauss-Newton, écrits en JavaScript (`docs/se-core.js`).
Curseur de bruit, graine aléatoire, choix du jeu de mesures, table par bus,
courbes de convergence. Le point de fonctionnement de référence est celui du
load flow Python, exporté par `scripts/build_demo_data.py` ; les tirages
aléatoires du navigateur utilisent un générateur différent de celui de numpy,
donc les chiffres affichés diffèrent légèrement des tableaux ci-dessus.

## Structure

```
src/se/case14.py        données IEEE 14 bus (MATPOWER case14)
src/se/network.py       Ybus, load flow Newton-Raphson
src/se/measurements.py  modèle de mesure, Jacobien, jeux de mesures, bruit
src/se/wls.py           estimateur WLS, test d'observabilité
src/se/plots.py         figures
scripts/run_case.py     exécute le cas complet -> results/summary.json + figures/
scripts/build_demo_data.py  exporte les données vers la démo
tests/                  17 tests (load flow, Jacobien, observabilité, WLS)
docs/                   démo navigateur (GitHub Pages)
```

## Lancer

```bash
pip install -r requirements-dev.txt
python scripts/run_case.py     # résultats + figures
pytest -q                      # 17 tests
```

Le test `test_matches_pandapower` se saute automatiquement si pandapower n'est
pas installé.

## Sources

- Données du réseau : MATPOWER `case14`, converti du fichier IEEE Common Data
  Format — https://matpower.org/docs/ref/matpower6.0/case14.html
- Méthode et conventions de mesure : documentation de l'estimation d'état
  pandapower — https://pandapower.readthedocs.io/en/stable/estimation.html

Les mesures de ce dépôt sont **synthétiques** : elles sont tirées du load flow de
référence puis bruitées avec une graine fixe. Aucune donnée de terrain n'est utilisée.

## Licence

MIT — Iliass Kjaja.
