# Section Analyse & Validation — Filtrage Numérique et Analyse Spectrale (Dataset CWRU)

## 1. Alignement de l'architecture et validation du chargeur de données CWRU

L'interface entre la configuration globale ([`config.py`](../config.py)), la bibliothèque de conception/filtrage ([`filtres.py`](../filtres.py)) et le module d'analyse ([`src/data_analysis.py`](../src/data_analysis.py)) a été unifiée autour des constantes du cahier des charges :

- **Fréquence d'échantillonnage** : $f_e = 48\,000\text{ Hz}$ (`FE = 48000`).
- **Taille de fenêtre d'analyse** : $N = 48\,000\text{ échantillons}$ soit $1\text{ s}$ (`N_SAMPLES = 48000`).
- **5 méthodes de filtrage** (noms exacts de `filtres.DESIGNERS`) : `rectangulaire`, `hann`, `blackman`, `kaiser` (RIF, vecteurs 1D de coefficients $h[n]$) et `butterworth` (RII au format **SOS**, matrice 2D de sections biquad de dimension $n_{\text{sections}} \times 6$).
- **3 bandes fréquentielles** :
  - **BF** : $20\text{ – }500\text{ Hz}$ ($\Delta f = 40\text{ Hz}$ en RIF ; $w_s = [10, 1000]\text{ Hz}$ en Butterworth),
  - **MF** : $500\text{ – }4\,000\text{ Hz}$ ($\Delta f = 200\text{ Hz}$ ; $w_s = [250, 8000]\text{ Hz}$),
  - **HF** : $4\,000\text{ – }12\,000\text{ Hz}$ ($\Delta f = 500\text{ Hz}$ ; $w_s = [2000, 16000]\text{ Hz}$).

### Validation de `load_cwru_signal` sur les 10 classes

La fonction `load_cwru_signal(class_name, segment_idx=0)` extrait automatiquement le canal accélérométrique *Drive-End* (`*_DE_time`), gère le cas particulier de `IR014_1_175` (qui contient deux colonnes `_DE_time` : `X217_DE_time` et `X175_DE_time`, en sélectionnant la clé `X175_DE_time` correspondant à l'identifiant du fichier), découpe un segment 1D de $48\,000$ échantillons et supprime sa composante continue (centrage exact, $|\bar{x}| < 10^{-17}$).

| Classe | Fichier source | $N$ | Moyenne | RMS | Pic ($\max\vert x\vert$) |
| --- | --- | ---: | ---: | ---: | ---: |
| `Normal_1` | `Time_Normal_1_098` | 48 000 | $1.05 \times 10^{-18}$ | 0.0651 | 0.2620 |
| `Ball_007_1` | `B007_1_123` | 48 000 | $3.26 \times 10^{-18}$ | 0.1395 | 0.6442 |
| `Ball_014_1` | `B014_1_190` | 48 000 | $2.22 \times 10^{-19}$ | 0.1732 | 2.4991 |
| `Ball_021_1` | `B021_1_227` | 48 000 | $-1.17 \times 10^{-18}$ | 0.1857 | 1.2822 |
| `IR_007_1` | `IR007_1_110` | 48 000 | $-6.29 \times 10^{-19}$ | 0.2804 | 1.5843 |
| `IR_014_1` | `IR014_1_175` | 48 000 | $1.63 \times 10^{-18}$ | 0.2696 | 2.4176 |
| `IR_021_1` | `IR021_1_214` | 48 000 | $1.96 \times 10^{-18}$ | 0.5797 | 2.7550 |
| `OR_007_6_1` | `OR007_6_1_136` | 48 000 | $7.07 \times 10^{-18}$ | 1.0598 | 5.2936 |
| `OR_014_6_1` | `OR014_6_1_202` | 48 000 | $-1.11 \times 10^{-18}$ | 0.1469 | 1.0508 |
| `OR_021_6_1` | `OR021_6_1_239` | 48 000 | $3.96 \times 10^{-18}$ | 0.6252 | 6.3137 |

Les 10 classes sont chargées sans erreur, avec des valeurs finies et un niveau vibratoire (RMS et valeur crête) nettement plus élevé sur les défauts sévères (`IR_021_1`, `OR_007_6_1`, `OR_021_6_1`) que sur le roulement sain (`Normal_1`).

---

## 2. Analyse fréquentielle des filtres : Diagrammes de Bode

L'ensemble des diagrammes de Bode a été généré via `filtres.plot_bode()` dans `outputs/bode/` :
- **5 vues par méthode (3 bandes BF, MF, HF)** : `bode_rectangulaire_3bandes.png`, `bode_hann_3bandes.png`, `bode_blackman_3bandes.png`, `bode_kaiser_3bandes.png`, `bode_butterworth_3bandes.png`.
- **3 vues comparatives bande par bande (5 méthodes superposées)** : `bode_comparaison_BF.png`, `bode_comparaison_MF.png`, `bode_comparaison_HF.png`.

### Observations clés
1. **Pente de transition et sélectivité** : Les filtres RIF (Hann, Kaiser, Blackman) présentent une transition beaucoup plus raide que Butterworth à la coupure haute de chaque bande (ex. $500\text{ Hz}$ en BF et $4\,000\text{ Hz}$ en MF), ce qui limite fortement les fuites entre bandes adjacentes.
2. **Ondulations et lobes secondaires** :
   - La fenêtre **rectangulaire** souffre d'un phénomène de Gibbs marqué : ondulation en bande passante de $1.26\text{ à }1.81\text{ dB}$ et premiers lobes secondaires à seulement $-20\text{ dB}$ (non conforme au cahier des charges).
   - **Hann** atteint $\ge 55.2\text{ dB}$ hors bande (ondulation $\approx 0.02\text{ dB}$), **Kaiser** atteint $\ge 65.5\text{ dB}$ (ondulation $< 0.01\text{ dB}$, conforme au gabarit $A = 60\text{ dB}$) et **Blackman** atteint $\ge 83.0\text{ dB}$ (au prix d'un ordre maximal).
   - **Butterworth** présente une réponse *maximally flat* en bande passante (zéro ondulation de type Chebyshev) et garantit $\ge 41.3\text{ dB}$ sur sa bande atténuée $w_s$, mais avec une bande de transition large d'un facteur 2 (une octave).
3. **Remarque sur la coupure basse BF ($20\text{ Hz}$)** : Pour les filtres RIF en BF, la largeur de transition $\Delta f = 40\text{ Hz}$ étant centrée autour de $f_{c1} = 20\text{ Hz}$, la pente basse s'étend jusqu'à $0\text{ Hz}$ : à $f = 10\text{ Hz}$ ($w_{s1}$ de Butterworth), les RIF sont encore dans leur zone de transition (atténuation de $16\text{ à }23.5\text{ dB}$), alors que Butterworth atteint déjà $44\text{ dB}$. En revanche, au-delà de $f_{c2} + \Delta f = 540\text{ Hz}$, Kaiser et Blackman dépassent $66\text{ dB}$ contre seulement $\sim 5\text{ dB}$ pour Butterworth.
4. **Linéarité de phase** : Les 4 filtres RIF possèdent une phase rigoureusement linéaire en bande passante (retard de groupe constant égal à $N/2$), tandis que la phase de Butterworth causal est non linéaire, avec une forte courbure au voisinage des fréquences de coupure.

---

## 3. Réponses impulsionnelles $h[n]$

Les figures `outputs/impulsionnelle/reponses_impulsionnelles_{BF,MF,HF}.png` mettent en évidence la différence structurelle entre filtres RIF et RII :

- **Filtres RIF (`rectangulaire`, `hann`, `blackman`, `kaiser`)** :
  - $h[n]$ est directement le vecteur de coefficients renvoyé par `DESIGNERS[methode](bande)`.
  - Les réponses sont **causales** ($h[n] = 0$ pour $n < 0$), **à support fini** (de $87$ échantillons / $1.8\text{ ms}$ en HF Rectangulaire jusqu'à $6\,601$ échantillons / $137.5\text{ ms}$ en BF Blackman) et **parfaitement symétriques** par rapport à $N/2$ (erreur de symétrie numérique $\max|h[n] - h[N-n]| \le 10^{-18}$), ce qui garantit mathématiquement la phase linéaire exacte.
- **Filtre RII Butterworth (format SOS)** :
  - Obtenue en injectant une impulsion de Dirac $\delta[n]$ dans `sosfilt(sos, delta)`.
  - La réponse $h[n]$ est **causale**, **asymétrique** (d'où la distorsion de phase en mode causal) et **à durée infinie exponentiellement décroissante**, s'amortissant lentement en BF (constante de temps élevée liée aux pôles proches du cercle unité) et rapidement en HF.

---

## 4. Carte des pôles et zéros (Plan Z) et stabilité BIBO

Les cartes ont été exportées dans `outputs/plan_z/` (`plan_z_butterworth_3bandes.png` et `plan_z_rif_HF.png`), accompagnées du tableau de vérification `outputs/stabilite_bibo.csv`.

### Filtres RIF (stabilité BIBO inconditionnelle)
- Tous les filtres RIF sont purement transverses : l'ensemble de leurs $N$ pôles est confondu à l'origine **$z = 0$** ($|p_i| = 0 < 1$), assurant une **stabilité BIBO inconditionnelle**.
- Sur la bande HF (ordres $86$ à $528$), le calcul des zéros via `np.roots(h)` (après élagage des coefficients de bord nuls des fenêtres Hann/Blackman) montre les zéros de la bande atténuée répartis sur le cercle unité $|z| = 1$ et les zéros de la bande passante organisés en paires/quadruplets réciproques $(z_k, 1/z_k^*)$, signature caractéristique des filtres à phase linéaire.

### Filtres RII Butterworth (format SOS)
L'extraction exacte des pôles et zéros par `scipy.signal.sos2zpk(sos)` confirme la stabilité BIBO sur les 3 bandes ($\forall i,\ |p_i| < 1$) :

| Bande | Sections SOS | Ordre | Nb zéros | Nb pôles | $\max_i \vert p_i\vert$ | Marge ($1 - \max\vert p_i\vert$) | Stable BIBO |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **BF** ($20\text{–}500\text{ Hz}$) | 7 | 14 | 14 | 14 | **0.999459** | $5.41 \times 10^{-4}$ | **Oui** |
| **MF** ($500\text{–}4\,000\text{ Hz}$) | 6 | 12 | 12 | 12 | **0.986602** | $1.34 \times 10^{-2}$ | **Oui** |
| **HF** ($4\,000\text{–}12\,000\text{ Hz}$) | 7 | 14 | 14 | 14 | **0.936843** | $6.32 \times 10^{-2}$ | **Oui** |

> **Point technique majeur** : En bande BF à $f_e = 48\text{ kHz}$, la fréquence de coupure basse normalisée vaut $f_{c1} / (f_e/2) = 8.3 \times 10^{-4}$, ce qui place les pôles à seulement $5.41 \times 10^{-4}$ du cercle unité (visible sur le panneau zoomé de `plan_z_butterworth_3bandes.png`). Une représentation directe en polynômes $(b, a)$ d'ordre 14 serait numériquement fragile en virgule flottante ; le choix du **format SOS** dans `filtres.py` est donc pleinement justifié et indispensable pour garantir la stabilité numérique.

---

## 5. Analyse spectrale FFT bilatérale avant/après filtrage

Les spectres bilatéraux centrés sur $0\text{ Hz}$ (`fft` + `fftshift`) ont été tracés sur un signal sain (`Normal_1`) et trois défauts sévères (`IR_021_1`, `Ball_021_1`, `OR_021_6_1`) dans `outputs/fft/` :
- `fft_bilaterale_kaiser_{Normal_1,IR_021_1,Ball_021_1,OR_021_6_1}.png`
- `fft_bilaterale_butterworth_{Normal_1,IR_021_1}.png`
- `fft_bilaterale_comparaison_classes.png`

### Isolation énergétique par bande (`zero_phase=True`)

| Classe | Méthode | Énergie dans BF ($20\text{–}500\text{ Hz}$) | Énergie dans MF ($500\text{–}4\,000\text{ Hz}$) | Énergie dans HF ($4\,000\text{–}12\,000\text{ Hz}$) |
| --- | --- | ---: | ---: | ---: |
| `Normal_1` | **Kaiser** | **99.85 %** | **99.86 %** | **99.96 %** |
| `IR_021_1` | **Kaiser** | **95.71 %** | **99.98 %** | **99.72 %** |
| `Ball_021_1` | **Kaiser** | **96.71 %** | **99.997 %** | **99.97 %** |
| `OR_021_6_1` | **Kaiser** | **98.61 %** | **99.996 %** | **99.90 %** |
| `Normal_1` | Butterworth | 98.25 % | 88.36 % | 99.66 % |
| `IR_021_1` | Butterworth | 74.67 % | 99.94 % | 94.75 % |

- Avec **Kaiser**, plus de **95.7 % à 99.997 %** de l'énergie de chaque sous-signal est confinée dans la bande cible : la séparation spectrale BF / MF / HF est extrêmement propre, sans fuite significative hors bande.
- Avec **Butterworth**, la pente plus douce autour de $500\text{ Hz}$ laisse passer jusqu'à **25.3 %** d'énergie hors bande en BF sur `IR_021_1` (en raison de l'énergie vibratoire très forte concentrée juste au-dessus de $500\text{ Hz}$ dans la bande MF : $\text{RMS}_{\text{MF}} = 0.575$ contre $\text{RMS}_{\text{BF}} = 0.095$).
- On observe par ailleurs physiquement que les défauts de roulement (`IR_021_1`, `Ball_021_1`, `OR_021_6_1`) excitent massivement les résonances structurelles de la bande **MF** ($2\text{–}4\text{ kHz}$), tandis que le roulement sain (`Normal_1`) répartit faiblement son énergie sur les trois bandes ($\text{RMS} \approx 0.032\text{–}0.043$).

---

## 6. Effet du zero-padding sur la FFT

La figure `outputs/fft/fft_zero_padding_IR_021_1_N512.png` compare les FFT d'un court extrait de `IR_021_1` de longueur $N = 512$ échantillons (durée $T = 10.67\text{ ms}$) calculées pour $N_{\text{fft}} \in \{N, 2N, 4N, 8N\} = \{512, 1024, 2048, 4096\}$ :

- Le pas d'échantillonnage de la grille fréquentielle diminue de $93.75\text{ Hz}$ ($N$) à $46.88\text{ Hz}$ ($2N$), $23.44\text{ Hz}$ ($4N$) puis $11.72\text{ Hz}$ ($8N$).
- Le zoom autour du pic dominant à **$2\,578\text{ Hz}$** montre clairement que le zero-padding **interpole et lisse** la transformée de Fourier à temps discret (DTFT) : il corrige l'erreur de *picket-fence* (l'amplitude du pic passe de $0.17$ à $N_{\text{fft}} = N$ à sa vraie valeur locale $0.24$ dès $2N/4N$), mais **ne rétrécit aucun lobe principal** et **n'améliore pas la résolution fréquentielle réelle**, qui reste strictement bornée par la durée utile du signal : $\Delta f_{\text{réelle}} = f_e / N = 93.75\text{ Hz}$.

---

## 7. Tableau comparatif RIF vs RII et validation du banc final

### Synthèse comparative des 5 méthodes

| Méthode | Type | Ordre (BF / MF / HF) | Atténuation min. gabarit (dB) | Ondulation BP (dB) | Respect gabarit ($\ge 40\text{ dB}$) | Linéarité de phase | Stabilité BIBO | Temps 3 bandes / 1 s (ms) |
| --- | --- | --- | ---: | ---: | :---: | --- | --- | ---: |
| **Rectangulaire** | RIF | 1080 / 216 / 86 | 20.0 | 1.26 – 1.81 | **Non** | Oui (exacte, sym.) | Oui (pôles en $z=0$) | 53.7 |
| **Hann** | RIF | 3720 / 744 / 298 | 55.2 | 0.022 – 0.025 | **Oui** | Oui (exacte, sym.) | Oui (pôles en $z=0$) | 1016.0 |
| **Blackman** | RIF | 6600 / 1320 / 528 | 83.0 | 0.001 | **Oui** | Oui (exacte, sym.) | Oui (pôles en $z=0$) | 4416.9 |
| **Kaiser** ($A=60\text{ dB}$) | RIF | 4352 / 872 / 350 | 65.5 | 0.008 – 0.009 | **Oui** | Oui (exacte, sym.) | Oui (pôles en $z=0$) | 1531.7 |
| **Butterworth** | RII (SOS) | 14 / 12 / 14 | 41.3 | 0.08 – 0.48 | **Oui** | Non (causal ; 0 via `sosfiltfilt`) | Oui ($\max\vert p\vert = 0.999459$) | **7.8** |

*(Détail complet par bande disponible dans [`outputs/tableau_comparatif_filtres.md`](tableau_comparatif_filtres.md) et [`outputs/tableau_comparatif_detaille.csv`](tableau_comparatif_detaille.csv).)*

### Décision et justification du banc de filtres retenu (coordination Groupes 1 & 3)

1. **Méthodes écartées** :
   - **Rectangulaire** : éliminée car l'atténuation hors bande ($\approx 20\text{ dB}$) et l'ondulation en bande passante ($> 1.2\text{ dB}$) ne respectent pas le gabarit.
   - **Blackman** : bien qu'offrant $83\text{ dB}$ d'atténuation, son ordre excessif ($6\,600$ en BF) triple le temps de calcul par rapport à Kaiser ($4.4\text{ s}$ par seconde de signal) sans gain pratique pour la classification.
   - **Hann** : satisfaisante ($55.2\text{ dB}$), mais strictement dominée en maîtrise du compromis ordre/atténuation par Kaiser.

2. **Choix officiel du banc de filtres** :
   - **Banc principal validé pour le pipeline d'analyse et l'extraction de features (Groupe 3 — Diagnostic / Machine Learning hors-ligne)** : **RIF fenêtre de Kaiser (`methode="kaiser"`, `zero_phase=True`)**.
     - *Justification* : il offre le meilleur compromis global entre **sélectivité spectrale** ($65.5\text{–}66.5\text{ dB}$ hors bande, isolation énergétique de **95.7 % à 99.997 %** sur les signaux CWRU), **fidélité d'amplitude** (ondulation $< 0.01\text{ dB}$), **phase rigoureusement linéaire** (aucune distorsion temporelle des impacts périodiques de défaut de roulement) et **stabilité BIBO inconditionnelle**.
   - **Alternative validée en contrainte temps réel / embarqué** : **RII Butterworth au format SOS (`methode="butterworth"`)**.
     - *Justification* : avec seulement 6 à 7 sections biquad (ordre 12–14), il est **~196× plus rapide** que Kaiser ($7.8\text{ ms}$ contre $1.53\text{ s}$ par seconde de signal) tout en restant rigoureusement stable BIBO grâce au format SOS. En traitement hors-ligne, l'utilisation de `sosfiltfilt` compense en outre sa non-linéarité de phase (au prix d'une fuite inter-bande plus marquée autour de $500\text{ Hz}$).

---

## 8. Inventaire des livrables générés dans `outputs/`

- **Bode (`outputs/bode/`)** : 5 diagrammes par méthode (3 bandes) + 3 comparaisons multi-méthodes (`BF`, `MF`, `HF`).
- **Réponses impulsionnelles (`outputs/impulsionnelle/`)** : `reponses_impulsionnelles_{BF,MF,HF}.png`.
- **Plan Z & Stabilité (`outputs/plan_z/` & `outputs/stabilite_bibo.csv`)** : `plan_z_butterworth_3bandes.png`, `plan_z_rif_HF.png`.
- **Analyse FFT & Zero-padding (`outputs/fft/`)** : spectres bilatéraux `fft_bilaterale_*.png`, `fft_bilaterale_comparaison_classes.png`, `fft_zero_padding_IR_021_1_N512.png`, `outputs/isolation_energie_bandes.csv`.
- **Tableaux & Rapport (`outputs/`)** : `resume_10_classes_cwru.csv`, `tableau_comparatif_detaille.csv`, `tableau_comparatif_synthese.csv`, `tableau_comparatif_filtres.md`, `rapport_analyse_validation.md`.
