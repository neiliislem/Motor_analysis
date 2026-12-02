# Analyse des résultats — Diagnostic Multi-Bandes (`main.py` & `detection.py`)

Ce document analyse les résultats produits par le pipeline de détection ([`main.py`](main.py) et [`detection.py`](detection.py)) sur les 10 classes du jeu de données **CWRU** (charge 1 HP, $f_e = 48\text{ kHz}$, fenêtres de $N = 48\,000$ échantillons soit $1\text{ s}$), et les met en relation avec l'étude des filtres menée dans [`outputs/rapport_analyse_validation.md`](outputs/rapport_analyse_validation.md).

---

## 1. Place dans l'architecture du projet

Le pipeline de diagnostic s'appuie directement sur les modules communs du projet :

1. **Configuration centrale ([`config.py`](config.py))** : définit $f_e = 48\,000\text{ Hz}$, $N = 48\,000$, les 3 bandes (`BF` : $20\text{–}500\text{ Hz}$, `MF` : $500\text{–}4\,000\text{ Hz}$, `HF` : $4\,000\text{–}12\,000\text{ Hz}$) et les 10 classes CWRU.
2. **Bancs de filtres ([`filtres.py`](filtres.py))** : `main.py` évalue les deux méthodes retenues lors de la phase de validation (`rapport_analyse_validation.md`, §7) :
   - **RIF fenêtre de Kaiser** ($A = 60\text{ dB}$, banc principal validé),
   - **RII Butterworth au format SOS** (alternative temps réel / embarqué).
3. **Indicateurs & décision ([`detection.py`](detection.py))** :
   - Vérification de la conservation d'énergie via le **théorème de Parseval** (`verify_parseval`),
   - Extraction des indicateurs temporels par bande (`compute_band_metrics` : énergie, puissance, RMS, valeur crête, facteur de crête),
   - Calibration statistique des seuils $\mu + 3\sigma$ sur les 5 premières fenêtres saines de `Normal_1` (`calibrate_thresholds`),
   - Décision par bande et décision globale par logique **OU** sur `{BF, MF, HF}` (`classify_motor`).

> **Correction de cohérence appliquée** : `load_cwru_segments` dans `main.py` supporte désormais automatiquement les fichiers `.csv` de `signals_csv/` (en plus de `.mat`) et intègre la sélection exacte de la colonne `_DE_time` (`_select_de_key`), garantissant que `IR_014_1` utilise bien `X175_DE_time` ($381\,890$ échantillons, soit 7 fenêtres) et non `X217_DE_time`, en parfaite cohérence avec [`src/data_analysis.py`](src/data_analysis.py).

---

## 2. Validation numérique (Théorème de Parseval) et calibration des seuils

### Vérification de Parseval (`Normal_1`, fenêtre 0)
- $E_{\text{temps}} = \sum |x[n]|^2 = 203.3844$
- $E_{\text{fréq}} = \frac{1}{N} \sum |X[k]|^2 = 203.3844$
- **Erreur relative** : $2.79 \times 10^{-16}$ (précision machine double flottant, `< 1e-10`).

Cela valide numériquement le calcul de l'énergie, de la puissance moyenne et du RMS dans `detection.py`.

### Seuils de détection calibrés ($\mu + 3\sigma$ sur `Normal_1`, fenêtres 0 à 4)

| Bande | Kaiser — RMS sain ($\mu$) | Kaiser — Seuil ($\mu + 3\sigma$) | Butterworth — RMS sain ($\mu$) | Butterworth — Seuil ($\mu + 3\sigma$) |
| --- | ---: | ---: | ---: | ---: |
| **RAW** | 0.06517 | 0.06606 | 0.06517 | 0.06606 |
| **BF** ($20\text{–}500\text{ Hz}$) | 0.03260 | 0.03371 | 0.03290 | 0.03391 |
| **MF** ($500\text{–}4\,000\text{ Hz}$) | 0.03351 | 0.03441 | 0.03920 | 0.04006 |
| **HF** ($4\,000\text{–}12\,000\text{ Hz}$) | 0.04345 | 0.04464 | 0.04176 | 0.04280 |

**Observation clé sur la ligne de base** : le signal sain `Normal_1` est très stationnaire (les seuils ne dépassent la moyenne que de $+1.4\%$ à $+3.4\%$). On remarque déjà que le RMS sain en **MF** est **17 % plus élevé avec Butterworth** (`0.03920`) qu'avec Kaiser (`0.03351`), conséquence directe de la bande de transition plus large de Butterworth qui laisse déborder de l'énergie des bandes voisines (BF et HF) vers MF.

---

## 3. Résultats de détection sur le jeu de test (10 classes)

Le jeu de test comprend les **5 fenêtres restantes** de `Normal_1` (taux de fausses alarmes, FA) et **toutes les fenêtres disponibles** des 9 classes de défauts ($92$ fenêtres au total : $8 \times 10 + 7$ pour `IR_014_1` + $5$ pour `Normal_1`).

### 3.1 Méthode RIF Kaiser (`oaconvolve`, temps total : `1.71 s`)

| Classe | Fenêtres | Dét. RAW | Dét. BANDES | Ratio RAW | Ratio BF | Ratio MF | Ratio HF | Bandes en alarme (100 %) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `Normal_1` (FA) | 5 | **0.0 %** | **0.0 %** | 1.00 | 1.00 | 1.00 | 1.00 | Aucune |
| `Ball_007_1` | 10 | 100.0 % | 100.0 % | 2.15 | 0.62 | **4.10** | 0.31 | MF |
| `Ball_014_1` | 10 | 100.0 % | 100.0 % | 2.23 | 1.52 | **4.03** | 0.32 | BF, MF |
| `Ball_021_1` | 10 | 100.0 % | 100.0 % | 3.24 | 0.66 | **6.26** | 0.32 | MF |
| `IR_007_1` | 10 | 100.0 % | 100.0 % | 4.26 | 0.68 | **7.69** | 2.05 | MF, HF |
| `IR_014_1` | 7 | 100.0 % | 100.0 % | 4.00 | 0.76 | **7.73** | 0.33 | MF |
| `IR_021_1` | 10 | 100.0 % | 100.0 % | 9.33 | 1.88 | **18.04** | 0.42 | BF, MF |
| `OR_007_6_1` | 10 | 100.0 % | 100.0 % | 16.26 | 0.77 | **31.56** | 1.36 | MF, HF |
| `OR_014_6_1` | 10 | 100.0 % | 100.0 % | 2.10 | 0.65 | **4.00** | 0.27 | MF |
| `OR_021_6_1` | 10 | 100.0 % | 100.0 % | 9.50 | 1.69 | **18.30** | 1.01 | BF, MF *(HF : 40 %)* |

### 3.2 Méthode RII Butterworth SOS (`sosfilt`, temps total : `1.58 s`)

| Classe | Fenêtres | Dét. RAW | Dét. BANDES | Ratio RAW | Ratio BF | Ratio MF | Ratio HF | Bandes en alarme (100 %) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `Normal_1` (FA) | 5 | **0.0 %** | **0.0 %** | 1.00 | 1.00 | 1.00 | 1.00 | Aucune |
| `Ball_007_1` | 10 | 100.0 % | 100.0 % | 2.15 | 0.65 | **3.48** | 0.41 | MF |
| `Ball_014_1` | 10 | 100.0 % | 100.0 % | 2.23 | 1.52 | **3.45** | 0.35 | BF, MF |
| `Ball_021_1` | 10 | 100.0 % | 100.0 % | 3.24 | 0.66 | **5.34** | 0.37 | MF |
| `IR_007_1` | 10 | 100.0 % | 100.0 % | 4.26 | 0.78 | **6.56** | 2.41 | MF, HF |
| `IR_014_1` | 7 | 100.0 % | 100.0 % | 4.00 | 0.76 | **6.60** | 0.42 | MF |
| `IR_021_1` | 10 | 100.0 % | 100.0 % | 9.33 | 1.88 | **15.41** | 0.59 | BF, MF |
| `OR_007_6_1` | 10 | 100.0 % | 100.0 % | 16.26 | 0.82 | **26.35** | 3.78 | MF, HF |
| `OR_014_6_1` | 10 | 100.0 % | 100.0 % | 2.10 | 0.67 | **3.40** | 0.38 | MF |
| `OR_021_6_1` | 10 | 100.0 % | 100.0 % | 9.50 | 2.11 | **15.50** | 1.68 | BF, MF, HF |

---

## 4. Interprétation physique et mise en relation avec le projet

### 4.1 Pourquoi le filtrage multi-bandes (et en particulier MF) surpasse le signal brut (RAW)
Bien que `RAW` et `BANDES` atteignent tous deux **100 % de détection** et **0 % de fausses alarmes** sur le jeu CWRU (enregistré en laboratoire à faible bruit ambiant), la comparaison des ratios RMS révèle l'avantage décisif de la décomposition en bandes :

- Sur **toutes** les classes de défauts, le ratio $\text{RMS}_{\text{MF}} / \text{RMS}_{\text{normal}}$ est environ **2× supérieur** au ratio `RAW` (avec Kaiser : `4.00×` vs `2.10×` sur `OR_014_6_1` ; `4.10×` vs `2.15×` sur `Ball_007_1` ; `31.56×` vs `16.26×` sur `OR_007_6_1`).
- **Explication physique** : comme observé sur les spectres FFT dans `outputs/rapport_analyse_validation.md` (§5), les chocs périodiques provoqués par un défaut de roulement (bille, bague interne ou externe) excitent massivement les **résonances structurelles du palier dans la bande MF ($2\text{–}4\text{ kHz}$)**.
- En revanche, les bandes **BF** et **HF** présentent souvent un ratio inférieur à `1.0` (`0.27×` à `0.77×`), car le bruit de fond basse/haute fréquence de `Normal_1` y est légèrement supérieur à celui de certains enregistrements de défauts. Isoler **MF** élimine donc ce bruit non pertinent et **double la marge de détection**, ce qui rend le diagnostic beaucoup plus robuste en milieu industriel (où balourd, désalignement ou bruit électromagnétique polluent BF et HF).

### 4.2 Impact concret du choix du filtre : Kaiser vs Butterworth
Les résultats de `main.py` confirment expérimentalement les conclusions théoriques de l'analyse de Bode et d'isolation énergétique (`rapport_analyse_validation.md`, §2 et §5) :

1. **Sélectivité et fuites inter-bandes** :
   - **Kaiser** maintient un contraste MF supérieur sur 100 % des défauts (`4.00×` à `31.56×` contre `3.40×` à `26.35×` pour Butterworth, soit un gain de sensibilité d'environ **+15 % à +20 %**).
   - **Butterworth**, à cause de sa pente douce autour de $500\text{ Hz}$ et $4\,000\text{ Hz}$, laisse fuir l'énergie intense de MF vers HF et BF. Cela se voit de façon spectaculaire sur :
     - `OR_007_6_1` : ratio HF artificiellement gonflé à `3.78×` (Butterworth) contre `1.36×` (Kaiser),
     - `OR_021_6_1` : ratio HF à `1.68×` (100 % d'alarmes HF) contre `1.01×` (40 % d'alarmes HF) et ratio BF à `2.11×` contre `1.69×`.
2. **Compromis temps de calcul radicalement amélioré par `oaconvolve`** :
   - Dans `rapport_analyse_validation.md` (§7), Kaiser appliqué via `filtfilt` prenait `1531.7 ms` par fenêtre de 1 s (196× plus lent que Butterworth).
   - Dans `main.py`, la conception unique du banc (`build_filter_bank`) combinée à la convolution rapide par FFT *overlap-add* (`oaconvolve`) avec compensation exacte du retard de groupe $M = (L-1)/2$ ramène l'exécution complète des **97 fenêtres** à **`1.71 s` pour Kaiser** (~`17.6 ms/fenêtre`, soit un gain de vitesse d'environ **×87**) contre **`1.58 s` pour Butterworth**.
   - **Conclusion pratique** : pour un traitement par blocs de 1 s, **Kaiser + `oaconvolve`** offre désormais la même rapidité globale que Butterworth tout en conservant une phase strictement linéaire, une stabilité BIBO inconditionnelle et une isolation énergétique supérieure (`95.7 %` à `99.997 %`).

### 4.3 Potentiel inexploité des indicateurs de `detection.py` (Facteur de crête)
`compute_band_metrics` calcule déjà le **facteur de crête** ($\text{CF} = \text{Peak}/\text{RMS}$), bien que `classify_motor` ne l'utilise pas encore dans sa règle de décision. Pourtant, les valeurs moyennes mesurées sur le jeu de test montrent une forte complémentarité avec le RMS :

| Classe | Facteur de crête RAW | Facteur de crête MF (Kaiser) | Interprétation |
| --- | ---: | ---: | --- |
| `Normal_1` | 4.00 | 4.55 | Régime stationnaire quasi-gaussien |
| `Ball_014_1` | **10.39** | **10.57** | Chocs très impulsifs malgré un RMS modéré (`2.23×`) |
| `OR_021_6_1` | **10.19** | **10.03** | Impacts sévères de haute amplitude |
| `IR_014_1` | **9.76** | **9.43** | Forte impulsivité des chocs sur bague interne |
| `Ball_021_1` | **7.18** | **7.18** | Impulsivité marquée |

Le facteur de crête distingue nettement les défauts impulsifs (ex. `Ball_014_1`, `IR_014_1`) des défauts à énergie plus continue (ex. `OR_007_6_1` dont le RMS est maximal à `31.56×` mais le facteur de crête reste autour de `4.98`).

---

## 5. Limites actuelles et pistes d'amélioration

1. **Effectif réduit pour la calibration (`Normal_1`)** : seulement 5 fenêtres servent à estimer $\mu$ et $\sigma$ (et 5 fenêtres au test de fausses alarmes). Avec $n = 5$, l'incertitude sur $\sigma$ est non négligeable ; l'usage d'un intervalle de prédiction de Student ($t_{n-1}$) ou de fenêtres chevauchantes / plus courtes (ex. $0.25\text{ s}$ ou $0.5\text{ s}$) stabiliserait davantage la calibration.
2. **Détection binaire uniquement (`SAIN` / `DEFAUT`)** : `classify_motor` détecte la présence d'une anomalie mais ne différencie pas encore le **type de défaut** (Bille / Bague interne / Bague externe) ni sa **sévérité** ($0.007"$ / $0.014"$ / $0.021"$).
3. **Transition vers le diagnostic multi-classes** : les vecteurs de caractéristiques extraits par `detection.py` (`rms`, `peak`, `crest_factor`, ratios inter-bandes `BF/MF/HF` sous filtre Kaiser) constituent une base directe et propre pour entraîner un classifieur supervisé ou compléter l'analyse par spectre d'enveloppe (fréquences caractéristiques BPFO, BPFI, BSF).
