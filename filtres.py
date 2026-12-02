import numpy as np
from scipy.signal import (
    firwin,
    kaiserord,
    buttord,
    butter,
    lfilter,
    filtfilt,
    sosfilt,
    sosfiltfilt,
    freqz,
    sosfreqz,
)

from config import FE

# Paramètres du cahier des charges (fe = 48 kHz)

BANDES_RIF = {
    "BF": (20, 500, 40),       # (fc1, fc2, largeur de transition df)
    "MF": (500, 4000, 200),
    "HF": (4000, 12000, 500),
}

BANDES_BUTTER = {
    "BF": ([20, 500], [10, 1000]),       # (bande passante wp, bande atténuée ws)
    "MF": ([500, 4000], [250, 8000]),
    "HF": ([4000, 12000], [2000, 16000]),
}


# --- 1. Fonctions de conception des 5 filtres ---

def design_rif_rectangulaire(bande, fe=FE):
    fc1, fc2, df = BANDES_RIF[bande]
    N = int(round(0.9 * fe / df))
    if N % 2 != 0:
        N += 1
    return firwin(N + 1, [fc1, fc2], pass_zero=False, window="boxcar", fs=fe)


def design_rif_hann(bande, fe=FE):
    fc1, fc2, df = BANDES_RIF[bande]
    N = int(round(3.1 * fe / df))
    if N % 2 != 0:
        N += 1
    return firwin(N + 1, [fc1, fc2], pass_zero=False, window="hann", fs=fe)


def design_rif_blackman(bande, fe=FE):
    fc1, fc2, df = BANDES_RIF[bande]
    N = int(round(5.5 * fe / df))
    if N % 2 != 0:
        N += 1
    return firwin(N + 1, [fc1, fc2], pass_zero=False, window="blackman", fs=fe)


def design_rif_kaiser(bande, A=60, fe=FE):
    fc1, fc2, df = BANDES_RIF[bande]
    numtaps, beta = kaiserord(A, df / (fe / 2))
    if numtaps % 2 == 0:
        numtaps += 1
    return firwin(numtaps, [fc1, fc2], pass_zero=False, window=("kaiser", beta), fs=fe)


def design_rii_butterworth(bande, gpass=3, gstop=40, fe=FE):
    wp, ws = BANDES_BUTTER[bande]
    n, wn = buttord(wp, ws, gpass=gpass, gstop=gstop, fs=fe)
    return butter(n, wn, btype="bandpass", output="sos", fs=fe)


DESIGNERS = {
    "rectangulaire": design_rif_rectangulaire,
    "hann": design_rif_hann,
    "blackman": design_rif_blackman,
    "kaiser": design_rif_kaiser,
    "butterworth": design_rii_butterworth,
}


# --- 2. Fonctions d'application sur un signal réel ---

def appliquer_filtre(signal, coeffs, methode="kaiser", zero_phase=True):
    """Applique un filtre (RIF ou RII Butterworth) sur un signal 1D."""
    # Suppression de la composante continue (offset)
    x = signal - np.mean(signal)

    if methode == "butterworth":
        return sosfiltfilt(coeffs, x) if zero_phase else sosfilt(coeffs, x)
    else:
        return filtfilt(coeffs, 1.0, x) if zero_phase else lfilter(coeffs, 1.0, x)


def filtrer_3_bandes(signal, methode="kaiser", zero_phase=True, fe=FE):
    """
    Passe un signal dans les 3 bandes (BF, MF, HF) selon la méthode choisie.
    methodes disponibles : 'rectangulaire', 'hann', 'blackman', 'kaiser', 'butterworth'
    """
    if methode not in DESIGNERS:
        raise ValueError(f"Méthode inconnue : {methode}. Choisir parmi {list(DESIGNERS.keys())}")

    resultats = {}
    for bande in ["BF", "MF", "HF"]:
        coeffs = DESIGNERS[methode](bande, fe=fe)
        resultats[bande] = appliquer_filtre(signal, coeffs, methode=methode, zero_phase=zero_phase)

    return resultats


def plot_3_bandes(
    resultats,
    signal_brut=None,
    fe=FE,
    titre="Filtrage en 3 bandes (BF, MF, HF)",
    save_path=None,
    show=True,
):
    """Affiche dans le domaine temporel et fréquentiel le dictionnaire retourné par filtrer_3_bandes."""
    import matplotlib.pyplot as plt

    series = []
    if signal_brut is not None:
        series.append(("Signal brut", np.asarray(signal_brut)))
    for bande, y in resultats.items():
        series.append((bande, np.asarray(y)))

    if not series:
        raise ValueError("resultats est vide, rien à tracer.")

    n_rows = len(series)
    fig, axes = plt.subplots(n_rows, 2, figsize=(13, 2.8 * n_rows), squeeze=False)

    for row, (label, sig) in enumerate(series):
        n = len(sig)
        t = np.arange(n) / fe

        ax_t = axes[row, 0]
        ax_t.plot(t, sig, linewidth=0.6)
        ax_t.set_ylabel(label)
        ax_t.grid(True, alpha=0.3)
        if row == 0:
            ax_t.set_title("Domaine temporel")

        ax_f = axes[row, 1]
        sig_ac = sig - np.mean(sig)
        freqs = np.fft.rfftfreq(n, d=1.0 / fe)
        mag = np.abs(np.fft.rfft(sig_ac)) * (2.0 / n)
        ax_f.plot(freqs, mag, linewidth=0.7, color="tab:orange")
        ax_f.set_xlim(0, min(16000, fe / 2))
        ax_f.grid(True, alpha=0.3)
        if row == 0:
            ax_f.set_title("Spectre FFT")

    axes[-1, 0].set_xlabel("Temps (s)")
    axes[-1, 1].set_xlabel("Fréquence (Hz)")

    if titre:
        fig.suptitle(titre, fontsize=12, fontweight="bold")
    fig.tight_layout()

    if save_path is not None:
        fig.savefig(save_path, dpi=150)
    if show:
        plt.show()

    return fig, axes


def _reponse_frequentielle(coeffs, freqs, fe):
    """Calcule la réponse fréquentielle H(f) d'un filtre RIF (1D), RII SOS (2D) ou (b, a)."""
    if isinstance(coeffs, tuple) and len(coeffs) == 2:
        b, a = coeffs
        return freqz(b, a, worN=freqs, fs=fe)

    arr = np.asarray(coeffs)
    if arr.ndim == 2 and arr.shape[1] == 6:
        return sosfreqz(arr, worN=freqs, fs=fe)
    if arr.ndim == 1:
        return freqz(arr, 1.0, worN=freqs, fs=fe)

    raise ValueError(
        "Format de filtre non reconnu : fournir un tableau 1D (RIF), 2D SOS (RII) ou un tuple (b, a)."
    )


def plot_bode(
    filtres,
    fe=FE,
    f_min=None,
    f_max=None,
    n_points=4096,
    log_freq=True,
    unwrap_phase=True,
    db_min=-100.0,
    titre="Diagramme de Bode",
    save_path=None,
    show=True,
):
    """
    Trace le diagramme de Bode (gain en dB et phase en degrés) d'un ou plusieurs filtres.

    Paramètres
    ----------
    filtres : array, tuple (b, a), dict[str, filtre] ou str
        - Un filtre unique : tableau 1D (RIF), tableau 2D SOS (Butterworth) ou tuple (b, a).
        - Un dictionnaire {nom: coeffs} pour superposer plusieurs filtres.
        - Un nom de méthode ('rectangulaire', 'hann', 'blackman', 'kaiser', 'butterworth')
          pour tracer automatiquement les 3 bandes (BF, MF, HF).
    fe : float
        Fréquence d'échantillonnage en Hz (par défaut 48000 Hz).
    f_min, f_max : float | None
        Bornes de l'axe fréquentiel en Hz.
    n_points : int
        Nombre de points de fréquence évalués.
    log_freq : bool
        Échelle logarithmique en fréquence (True par défaut, standard pour Bode).
    unwrap_phase : bool
        Déroule la phase pour éviter les sauts de ±180° (True par défaut).
    db_min : float | None
        Plancher d'affichage du gain en dB (None pour échelle automatique).
    titre : str
        Titre global de la figure.
    save_path : str | Path | None
        Chemin optionnel pour sauvegarder la figure.
    show : bool
        Affiche la fenêtre matplotlib si True.
    """
    import matplotlib.pyplot as plt

    if isinstance(filtres, str):
        if filtres not in DESIGNERS:
            raise ValueError(
                f"Méthode inconnue : {filtres}. Choisir parmi {list(DESIGNERS.keys())}"
            )
        items = [(bande, DESIGNERS[filtres](bande, fe=fe)) for bande in ["BF", "MF", "HF"]]
        if titre == "Diagramme de Bode":
            titre = f"Diagramme de Bode - {filtres} (BF, MF, HF)"
    elif isinstance(filtres, dict):
        if not filtres:
            raise ValueError("Le dictionnaire de filtres est vide.")
        items = list(filtres.items())
    else:
        items = [("Filtre", filtres)]

    f_max = fe / 2 if f_max is None else min(float(f_max), fe / 2)
    f_min = (1.0 if log_freq else 0.0) if f_min is None else float(f_min)

    if log_freq and f_min <= 0:
        raise ValueError("f_min doit être strictement positif en échelle logarithmique.")
    if f_min >= f_max:
        raise ValueError("f_min doit être strictement inférieur à f_max.")

    include_end = f_max < fe / 2
    freqs = (
        np.geomspace(f_min, f_max, n_points, endpoint=include_end)
        if log_freq
        else np.linspace(f_min, f_max, n_points, endpoint=include_end)
    )

    fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    ax_gain, ax_phase = axes

    max_gain = -np.inf
    for label, coeffs in items:
        w, h = _reponse_frequentielle(coeffs, freqs, fe)
        gain_db = 20.0 * np.log10(np.maximum(np.abs(h), 1e-12))
        phase_rad = np.angle(h)
        phase_deg = np.degrees(np.unwrap(phase_rad)) if unwrap_phase else np.degrees(phase_rad)

        ax_gain.plot(w, gain_db, linewidth=1.2, label=label)
        ax_phase.plot(w, phase_deg, linewidth=1.2, label=label)
        max_gain = max(max_gain, float(np.max(gain_db)))

    ax_gain.axhline(0.0, color="black", linestyle=":", linewidth=0.7, alpha=0.5)
    ax_gain.axhline(-3.0, color="gray", linestyle="--", linewidth=0.9, label="-3 dB")
    if db_min is not None:
        ax_gain.set_ylim(db_min, max(5.0, max_gain + 5.0))
    ax_gain.set_ylabel("Gain (dB)")
    ax_gain.set_title("Réponse en amplitude (Gain)")
    ax_gain.grid(True, which="both", alpha=0.3)
    ax_gain.legend(loc="best")

    ax_phase.set_ylabel("Phase (degrés)")
    ax_phase.set_xlabel("Fréquence (Hz)")
    ax_phase.set_title("Réponse en phase")
    ax_phase.grid(True, which="both", alpha=0.3)
    if len(items) > 1:
        ax_phase.legend(loc="best")

    if log_freq:
        ax_phase.set_xscale("log")
    ax_phase.set_xlim(f_min, f_max)

    if titre:
        fig.suptitle(titre, fontsize=12, fontweight="bold")
    fig.tight_layout()

    if save_path is not None:
        fig.savefig(save_path, dpi=150)
    if show:
        plt.show()

    return fig, axes
