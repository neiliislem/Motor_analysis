# Tableau comparatif des 5 méthodes de filtrage (RIF vs RII)

## Synthèse globale

| Méthode | Type | Ordre (BF / MF / HF) | Atténuation min. gabarit (dB) | Atténuation min. ws (dB) | Respect gabarit (≥40 dB) | Linéarité de phase | Stabilité BIBO | Temps 3 bandes / 1s (ms) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Rectangulaire | RIF | BF:1080 / MF:216 / HF:86 | 20.0 | 11.8 | Non | Oui (exacte, sym.) | Oui (pôles en z=0) | 53.7 |
| Hann | RIF | BF:3720 / MF:744 / HF:298 | 55.2 | 16.2 | Oui | Oui (exacte, sym.) | Oui (pôles en z=0) | 1016.0 |
| Blackman | RIF | BF:6600 / MF:1320 / HF:528 | 83.0 | 23.5 | Oui | Oui (exacte, sym.) | Oui (pôles en z=0) | 4416.9 |
| Kaiser | RIF | BF:4352 / MF:872 / HF:350 | 65.5 | 18.9 | Oui | Oui (exacte, sym.) | Oui (pôles en z=0) | 1531.7 |
| Butterworth | RII (SOS) | BF:14 / MF:12 / HF:14 | 41.3 | 41.3 | Oui | Non (RII causal) | Oui (max\|p\|=0.999459) | 7.8 |

## Détail par bande (BF, MF, HF)

| Méthode | Type | Bande | Ordre | Nb coeffs | Ondulation BP (dB) | Atténuation hors bande gabarit (dB) | Atténuation hors bande ws (dB) | Respect gabarit (≥40 dB) | Linéarité phase | Écart-type retard groupe (éch.) | max \|p_i\| | Stabilité BIBO | Temps 3 bandes / 1s (ms) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| rectangulaire | RIF | BF | 1080 | 1081 | 1.8077 | 20.0 | 11.8 | Non | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 53.7 |
| rectangulaire | RIF | MF | 216 | 217 | 1.3306 | 21.2 | 21.3 | Non | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 53.7 |
| rectangulaire | RIF | HF | 86 | 87 | 1.2576 | 20.6 | 29.6 | Non | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 53.7 |
| hann | RIF | BF | 3720 | 3721 | 0.0249 | 55.5 | 16.2 | Oui | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 1016.0 |
| hann | RIF | MF | 744 | 745 | 0.0221 | 55.2 | 62.1 | Oui | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 1016.0 |
| hann | RIF | HF | 298 | 299 | 0.0217 | 55.2 | 92.6 | Oui | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 1016.0 |
| blackman | RIF | BF | 6600 | 6601 | 0.0011 | 83.1 | 23.5 | Oui | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 4416.9 |
| blackman | RIF | MF | 1320 | 1321 | 0.001 | 83.0 | 86.6 | Oui | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 4416.9 |
| blackman | RIF | HF | 528 | 529 | 0.001 | 83.0 | 115.2 | Oui | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 4416.9 |
| kaiser | RIF | BF | 4352 | 4353 | 0.0078 | 66.5 | 18.9 | Oui | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 1531.7 |
| kaiser | RIF | MF | 872 | 873 | 0.0087 | 65.7 | 66.7 | Oui | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 1531.7 |
| kaiser | RIF | HF | 350 | 351 | 0.009 | 65.5 | 74.4 | Oui | Oui (exacte, sym.) | 0.0 | 0.0 | Oui | 1531.7 |
| butterworth | RII (SOS) | BF | 14 | 42 | 0.476 | 44.0 | 44.0 | Oui | Non (RII causal) | 445.62 | 0.999459 | Oui | 7.8 |
| butterworth | RII (SOS) | MF | 12 | 36 | 0.4348 | 41.3 | 41.3 | Oui | Non (RII causal) | 18.12 | 0.986602 | Oui | 7.8 |
| butterworth | RII (SOS) | HF | 14 | 42 | 0.0806 | 46.7 | 46.7 | Oui | Non (RII causal) | 2.54 | 0.936843 | Oui | 7.8 |
