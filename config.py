"""Configuration centrale du projet d'analyse vibratoire CWRU."""

from pathlib import Path

# Fréquence d'échantillonnage et longueur de segment (1 seconde)
FE = 48000
N_SAMPLES = 48000

# Bandes de fréquences et méthodes de filtrage (alignées avec filtres.py)
BANDES = ["BF", "MF", "HF"]
METHODES = ["rectangulaire", "hann", "blackman", "kaiser", "butterworth"]

# 10 classes CWRU (charge 1 HP, 48 kHz) -> nom de fichier (sans extension)
CLASSES = {
    "Normal_1": "Time_Normal_1_098",
    "Ball_007_1": "B007_1_123",
    "Ball_014_1": "B014_1_190",
    "Ball_021_1": "B021_1_227",
    "IR_007_1": "IR007_1_110",
    "IR_014_1": "IR014_1_175",
    "IR_021_1": "IR021_1_214",
    "OR_007_6_1": "OR007_6_1_136",
    "OR_014_6_1": "OR014_6_1_202",
    "OR_021_6_1": "OR021_6_1_239",
}

# Chemins du projet
BASE_DIR = Path(__file__).resolve().parent
DATA_CSV_DIR = BASE_DIR / "signals_csv"
DATA_MAT_DIR = BASE_DIR / "signals_mat"
OUTPUTS_DIR = BASE_DIR / "outputs"
