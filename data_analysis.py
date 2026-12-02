import numpy as np
from filtres import filtrer_3_bandes, design_rif_kaiser, appliquer_filtre, plot_3_bandes
import numpy as np

# data = np.loadtxt("signals_csv/B007_1_123.csv", delimiter=",")
data = np.loadtxt("signals_csv/Time_Normal_1_098.csv", delimiter=",", skiprows=1)
print(data)

# Exemple avec un signal factice (remplacez par le chargement de votre dataset)
# signal_brut = np.random.randn(48000)  # 1 seconde à 48 kHz
signal_brut = data[:, 0]
# 1. Filtrer directement les 3 bandes avec Kaiser (zéro-phase pour aligner les bandes)
bandes_kaiser = filtrer_3_bandes(signal_brut, methode="rectangulaire", zero_phase=True)
y_bf = bandes_kaiser["BF"]
y_mf = bandes_kaiser["MF"]
y_hf = bandes_kaiser["HF"]

# Afficher le résultat retourné
plot_3_bandes(bandes_kaiser, signal_brut=signal_brut, titre="Bandes Kaiser (zéro-phase)")

# 2. Comparer avec Butterworth sur le même signal
# bandes_butter = filtrer_3_bandes(signal_brut, methode="butterworth", zero_phase=False)

# # 3. Ou concevoir et appliquer un seul filtre spécifique (utile si vous traitez 100 fichiers en boucle)
# h_hf = design_rif_kaiser("HF")
# y_hf_seul = appliquer_filtre(signal_brut, h_hf, methode="kaiser", zero_phase=True)