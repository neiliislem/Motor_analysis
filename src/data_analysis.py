"""
Analyse et validation des signaux CWRU et des bancs de filtres (RIF / RII).

Ce module centralise :
1. Le chargement des 10 classes CWRU (`load_cwru_signal`) aligné avec `config.py`.
2. La génération de tous les diagrammes de Bode via `filtres.plot_bode`.
3. L'analyse et le tracé des réponses impulsionnelles h[n] (RIF et RII SOS).
4. La carte des pôles et zéros (plan Z) et la vérification numérique de la stabilité BIBO.
5. L'analyse spectrale FFT bilatérale (fft + fftshift) avant/après filtrage 3 bandes.
6. L'illustration de l'effet du zero-padding sur la FFT.
7. La construction du tableau comparatif quantitatif RIF vs RII.
"""

from __future__ import annotations

import re
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.signal import freqz, sos2zpk, sosfilt, sosfreqz

# Permet l'exécution directe (`python src/data_analysis.py`) comme l'import en package
PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from config import (  # noqa: E402
    BANDES,
    CLASSES,
    DATA_CSV_DIR,
    DATA_MAT_DIR,
    FE,
    METHODES,
    N_SAMPLES,
    OUTPUTS_DIR,
)
from filtres import (  # noqa: E402
    BANDES_BUTTER,
    BANDES_RIF,
    DESIGNERS,
    filtrer_3_bandes,
    plot_bode,
)


# ---------------------------------------------------------------------------
# 1. Chargeur de données CWRU
# ---------------------------------------------------------------------------

def _select_de_key(keys: list[str], file_stem: str) -> str:
    """
    Sélectionne la clé Drive-End (`_DE_time`) dans un fichier CWRU.
    En présence de plusieurs clés `_DE_time` (cas connu de IR014_1_175),
    privilégie la clé contenant l'identifiant numérique du fichier (ex. X175_DE_time).
    """
    de_keys = [k for k in keys if str(k).endswith("_DE_time")]
    if not de_keys:
        raise KeyError(f"Aucune clé se terminant par '_DE_time' trouvée dans {file_stem} ({keys}).")

    if len(de_keys) == 1:
        return de_keys[0]

    # Recherche de l'identifiant numérique en fin de nom de fichier (ex. 175 dans IR014_1_175)
    match = re.search(r"(\d+)$", file_stem)
    if match:
        file_id = match.group(1)
        for key in de_keys:
            if f"X{file_id}_DE_time" == key or f"{file_id}_DE_time" in key:
                return key

    return de_keys[0]


def load_cwru_signal(
    class_name: str,
    segment_idx: int = 0,
    n_samples: int = N_SAMPLES,
) -> np.ndarray:
    """
    Charge un segment 1D centré (moyenne nulle) de `n_samples` échantillons
    (48 000 = 1 seconde à 48 kHz) pour une classe CWRU donnée.

    Supporte automatiquement les fichiers `.mat` (`signals_mat/`) et `.csv` (`signals_csv/`).
    """
    if class_name not in CLASSES:
        raise ValueError(
            f"Classe inconnue : '{class_name}'. Choisir parmi {list(CLASSES.keys())}"
        )
    if segment_idx < 0:
        raise ValueError("segment_idx doit être positif ou nul.")

    stem = CLASSES[class_name]
    mat_path = DATA_MAT_DIR / f"{stem}.mat"
    csv_path = DATA_CSV_DIR / f"{stem}.csv"

    if mat_path.is_file():
        mat_data = loadmat(mat_path)
        de_key = _select_de_key(list(mat_data.keys()), stem)
        raw = np.asarray(mat_data[de_key], dtype=np.float64).ravel()
    elif csv_path.is_file():
        header = pd.read_csv(csv_path, nrows=0).columns.tolist()
        de_key = _select_de_key(header, stem)
        series = pd.read_csv(csv_path, usecols=[de_key])[de_key].dropna()
        raw = series.to_numpy(dtype=np.float64).ravel()
    else:
        raise FileNotFoundError(
            f"Fichier introuvable pour '{class_name}' : ni {mat_path} ni {csv_path} n'existe."
        )

    raw = raw[np.isfinite(raw)]
    start = segment_idx * n_samples
    end = start + n_samples
    if end > len(raw):
        max_segments = len(raw) // n_samples
        raise ValueError(
            f"Segment {segment_idx} hors limites pour '{class_name}' "
            f"({len(raw)} échantillons disponibles, max segment_idx={max_segments - 1})."
        )

    segment = raw[start:end]
    segment = segment - np.mean(segment)
    return segment


def test_all_classes(segment_idx: int = 0) -> pd.DataFrame:
    """Teste load_cwru_signal sur les 10 classes CWRU et retourne un résumé statistique."""
    rows = []
    for cls in CLASSES:
        sig = load_cwru_signal(cls, segment_idx=segment_idx)
        assert sig.ndim == 1, f"{cls}: attendu 1D, obtenu {sig.ndim}D"
        assert len(sig) == N_SAMPLES, f"{cls}: attendu {N_SAMPLES}, obtenu {len(sig)}"
        assert np.all(np.isfinite(sig)), f"{cls}: valeurs non finies détectées"
        assert abs(float(np.mean(sig))) < 1e-12, f"{cls}: signal non centré (mean={np.mean(sig)})"
        rows.append(
            {
                "Classe": cls,
                "Fichier": CLASSES[cls],
                "N": len(sig),
                "Moyenne": float(np.mean(sig)),
                "RMS": float(np.sqrt(np.mean(sig**2))),
                "Pic (max|x|)": float(np.max(np.abs(sig))),
                "Écart-type": float(np.std(sig)),
            }
        )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# 2. Génération de tous les diagrammes de Bode (réutilisation de filtres.plot_bode)
# ---------------------------------------------------------------------------

def generate_all_bode_plots(output_dir: Path = OUTPUTS_DIR / "bode") -> list[Path]:
    """
    Génère et sauvegarde dans `output_dir` :
    - Les 5 diagrammes de Bode par méthode (3 bandes BF, MF, HF superposées).
    - Les 3 diagrammes de Bode comparatifs par bande (les 5 méthodes superposées).
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    saved: list[Path] = []

    # 2a. 5 méthodes individuelles (BF, MF, HF)
    for methode in METHODES:
        out_path = output_dir / f"bode_{methode}_3bandes.png"
        fig, _ = plot_bode(
            methode,
            fe=FE,
            titre=f"Diagramme de Bode — {methode.capitalize()} (BF, MF, HF)",
            save_path=out_path,
            show=False,
        )
        plt.close(fig)
        saved.append(out_path)

    # 2b. Comparaison des 5 méthodes bande par bande
    bande_bounds = {
        "BF": (5.0, 2500.0, "20 – 500 Hz"),
        "MF": (50.0, 16000.0, "500 – 4 000 Hz"),
        "HF": (500.0, 24000.0, "4 000 – 12 000 Hz"),
    }
    for bande in BANDES:
        f_min, f_max, label_freq = bande_bounds[bande]
        dict_5_filtres = {m.capitalize(): DESIGNERS[m](bande, fe=FE) for m in METHODES}
        out_path = output_dir / f"bode_comparaison_{bande}.png"
        fig, _ = plot_bode(
            dict_5_filtres,
            fe=FE,
            f_min=f_min,
            f_max=f_max,
            titre=f"Comparaison des 5 filtres — Bande {bande} ({label_freq})",
            save_path=out_path,
            show=False,
        )
        plt.close(fig)
        saved.append(out_path)

    return saved


# ---------------------------------------------------------------------------
# 3. Réponses impulsionnelles h[n]
# ---------------------------------------------------------------------------

def compute_impulse_response(methode: str, bande: str, fe: float = FE) -> tuple[np.ndarray, dict]:
    """
    Retourne la réponse impulsionnelle h[n] et ses métadonnées :
    - RIF : h[n] est directement le vecteur de coefficients retourné par DESIGNERS.
    - RII Butterworth (SOS) : réponse à une impulsion de Dirac delta[n] via sosfilt.
    """
    coeffs = DESIGNERS[methode](bande, fe=fe)
    if methode == "butterworth":
        # Horizon adapté à la constante de temps de chaque bande pour visualiser la décroissance
        n_iir_map = {"BF": 4800, "MF": 960, "HF": 320}
        n_iir = n_iir_map[bande]
        delta = np.zeros(n_iir, dtype=np.float64)
        delta[0] = 1.0
        h = sosfilt(coeffs, delta)
        meta = {
            "type": "RII (SOS)",
            "ordre": int(2 * coeffs.shape[0]),
            "n_sections": int(coeffs.shape[0]),
            "longueur_tracee": n_iir,
            "symetrie_err": float(np.max(np.abs(h - h[::-1]))),
        }
        return h, meta

    h = np.asarray(coeffs, dtype=np.float64)
    meta = {
        "type": "RIF",
        "ordre": int(len(h) - 1),
        "longueur": int(len(h)),
        "symetrie_err": float(np.max(np.abs(h - h[::-1]))),
    }
    return h, meta


def plot_impulse_responses(output_dir: Path = OUTPUTS_DIR / "impulsionnelle") -> list[Path]:
    """Trace les réponses impulsionnelles h[n] des 5 filtres pour chacune des 3 bandes."""
    output_dir.mkdir(parents=True, exist_ok=True)
    saved: list[Path] = []

    colors = {
        "rectangulaire": "tab:blue",
        "hann": "tab:orange",
        "blackman": "tab:green",
        "kaiser": "tab:red",
        "butterworth": "tab:purple",
    }

    for bande in BANDES:
        fc1, fc2, _ = BANDES_RIF[bande]
        fig, axes = plt.subplots(5, 1, figsize=(12, 11))

        for ax, methode in zip(axes, METHODES):
            h, meta = compute_impulse_response(methode, bande, fe=FE)
            n = np.arange(len(h))
            t_ms = n / FE * 1000.0

            ax.plot(n, h, linewidth=0.9, color=colors[methode])
            ax.axhline(0.0, color="black", linewidth=0.6, alpha=0.4)
            ax.grid(True, alpha=0.3)
            ax.set_ylabel("h[n]")

            if methode == "butterworth":
                info = (
                    f"Butterworth RII (SOS : {meta['n_sections']} sections, ordre {meta['ordre']}) — "
                    f"Causal, asymétrique, durée infinie décroissante (fenêtre {len(h)} éch. = {t_ms[-1]:.1f} ms)"
                )
            else:
                center = (len(h) - 1) / 2.0
                ax.axvline(center, color="gray", linestyle="--", linewidth=0.9, alpha=0.8)
                info = (
                    f"RIF {methode.capitalize()} — Ordre N={meta['ordre']} ({len(h)} coeffs, "
                    f"durée finie {t_ms[-1]:.1f} ms), causal & symétrique (centre n={center:.0f}, "
                    f"err. sym.={meta['symetrie_err']:.1e})"
                )

            ax.set_title(info, fontsize=9.5, loc="left")

        axes[-1].set_xlabel("Indice d'échantillon n (à fe = 48 kHz)")
        fig.suptitle(
            f"Réponses impulsionnelles h[n] — Bande {bande} ({fc1} – {fc2} Hz)",
            fontsize=12,
            fontweight="bold",
        )
        fig.tight_layout()

        out_path = output_dir / f"reponses_impulsionnelles_{bande}.png"
        fig.savefig(out_path, dpi=150)
        plt.close(fig)
        saved.append(out_path)

    return saved


# ---------------------------------------------------------------------------
# 4. Carte des pôles et zéros (plan Z) et stabilité BIBO
# ---------------------------------------------------------------------------

def _fir_zeros_trimmed(h: np.ndarray, rel_tol: float = 1e-10) -> np.ndarray:
    """Calcule les zéros d'un filtre RIF après suppression des bords quasi-nuls (fenêtres Hann/Blackman)."""
    thresh = rel_tol * np.max(np.abs(h))
    nz = np.where(np.abs(h) > thresh)[0]
    h_trim = h[nz[0] : nz[-1] + 1]
    return np.roots(h_trim)


def _draw_unit_circle(ax) -> None:
    theta = np.linspace(0, 2 * np.pi, 512)
    ax.plot(np.cos(theta), np.sin(theta), "k--", linewidth=1.0, alpha=0.7, label="Cercle unité |z| = 1")
    ax.axhline(0.0, color="gray", linewidth=0.6, alpha=0.4)
    ax.axvline(0.0, color="gray", linewidth=0.6, alpha=0.4)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, alpha=0.3)


def analyze_and_plot_poles_zeros(
    output_dir: Path = OUTPUTS_DIR / "plan_z",
) -> tuple[list[Path], pd.DataFrame]:
    """
    Trace la carte des pôles et zéros dans le plan Z et vérifie la stabilité BIBO :
    - Butterworth (SOS) sur BF, MF, HF (+ zoom près de z = 1 pour BF).
    - Les 4 filtres RIF sur HF (ordres 86 à 528, racines bien conditionnées + pôles multiples en z = 0).
    Retourne (fichiers_sauvegardés, DataFrame de stabilité BIBO).
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    saved: list[Path] = []
    stability_rows = []

    # 4a. Butterworth (SOS) sur les 3 bandes + zoom BF
    fig, axes = plt.subplots(1, 4, figsize=(17, 4.6))
    for idx, bande in enumerate(BANDES):
        sos = DESIGNERS["butterworth"](bande, fe=FE)
        z, p, _ = sos2zpk(sos)
        max_p = float(np.max(np.abs(p)))
        margin = 1.0 - max_p
        stable = bool(np.all(np.abs(p) < 1.0))

        stability_rows.append(
            {
                "Méthode": "butterworth",
                "Bande": bande,
                "Ordre": len(p),
                "Nb zéros": len(z),
                "Nb pôles": len(p),
                "max |p_i|": max_p,
                "Marge (1 - max|p|)": margin,
                "Stable BIBO": stable,
            }
        )

        ax = axes[idx]
        _draw_unit_circle(ax)
        ax.scatter(
            z.real,
            z.imag,
            marker="o",
            facecolors="none",
            edgecolors="tab:blue",
            s=45,
            linewidths=1.3,
            label=f"Zéros ({len(z)})",
            zorder=3,
        )
        ax.scatter(
            p.real,
            p.imag,
            marker="x",
            color="tab:red",
            s=55,
            linewidths=1.6,
            label=f"Pôles ({len(p)})",
            zorder=4,
        )
        ax.set_xlim(-1.35, 1.35)
        ax.set_ylim(-1.35, 1.35)
        ax.set_xlabel("Re(z)")
        if idx == 0:
            ax.set_ylabel("Im(z)")
        ax.set_title(
            f"Butterworth {bande} (ordre {len(p)})\n"
            f"max|p| = {max_p:.6f} < 1 ({'Stable' if stable else 'Instable'})",
            fontsize=9.5,
        )
        ax.legend(loc="lower left", fontsize=8)

        # Panneau 4 : zoom autour de z = 1 pour BF où max|p| = 0.999459
        if bande == "BF":
            ax_z = axes[3]
            _draw_unit_circle(ax_z)
            ax_z.scatter(
                p.real,
                p.imag,
                marker="x",
                color="tab:red",
                s=65,
                linewidths=1.8,
                label="Pôles BF",
                zorder=4,
            )
            ax_z.scatter(
                z.real,
                z.imag,
                marker="o",
                facecolors="none",
                edgecolors="tab:blue",
                s=55,
                linewidths=1.4,
                label="Zéros BF (z=1)",
                zorder=3,
            )
            ax_z.set_xlim(0.92, 1.015)
            ax_z.set_ylim(-0.08, 0.08)
            ax_z.set_xlabel("Re(z)")
            ax_z.set_title(
                f"Zoom BF près de z = 1\nMarge stabilité = {margin:.2e} (SOS indispensable)",
                fontsize=9.5,
            )
            ax_z.legend(loc="lower left", fontsize=8)

    fig.suptitle(
        "Carte des pôles et zéros (Plan Z) — Filtres RII Butterworth (format SOS)",
        fontsize=12,
        fontweight="bold",
    )
    fig.tight_layout()
    out_butter = output_dir / "plan_z_butterworth_3bandes.png"
    fig.savefig(out_butter, dpi=150)
    plt.close(fig)
    saved.append(out_butter)

    # 4b. Les 4 filtres RIF sur bande HF (calcul exact des zéros via np.roots)
    rif_methodes = ["rectangulaire", "hann", "kaiser", "blackman"]
    fig, axes = plt.subplots(2, 2, figsize=(11, 10))
    for ax, methode in zip(axes.ravel(), rif_methodes):
        for bande in BANDES:
            h_b = DESIGNERS[methode](bande, fe=FE)
            ordre_b = len(h_b) - 1
            stability_rows.append(
                {
                    "Méthode": methode,
                    "Bande": bande,
                    "Ordre": ordre_b,
                    "Nb zéros": ordre_b,
                    "Nb pôles": ordre_b,
                    "max |p_i|": 0.0,
                    "Marge (1 - max|p|)": 1.0,
                    "Stable BIBO": True,
                }
            )

        h_hf = DESIGNERS[methode]("HF", fe=FE)
        ordre_hf = len(h_hf) - 1
        zeros_hf = _fir_zeros_trimmed(h_hf)

        _draw_unit_circle(ax)
        ax.scatter(
            zeros_hf.real,
            zeros_hf.imag,
            marker="o",
            facecolors="none",
            edgecolors="tab:blue",
            s=18,
            linewidths=0.8,
            alpha=0.85,
            label=f"Zéros ({len(zeros_hf)})",
            zorder=3,
        )
        ax.scatter(
            [0.0],
            [0.0],
            marker="x",
            color="tab:red",
            s=110,
            linewidths=2.2,
            label=f"Pôle multiple en z=0 (×{ordre_hf})",
            zorder=5,
        )
        ax.set_xlim(-1.6, 1.6)
        ax.set_ylim(-1.6, 1.6)
        ax.set_xlabel("Re(z)")
        ax.set_ylabel("Im(z)")
        ax.set_title(
            f"RIF {methode.capitalize()} — Bande HF (ordre N={ordre_hf})\n"
            f"Tous les pôles en z = 0 ⇒ Stabilité BIBO garantie",
            fontsize=10,
        )
        ax.legend(loc="upper right", fontsize=8.5)

    fig.suptitle(
        "Carte des pôles et zéros (Plan Z) — Filtres RIF (bande HF, np.roots)",
        fontsize=12,
        fontweight="bold",
    )
    fig.tight_layout()
    out_rif = output_dir / "plan_z_rif_HF.png"
    fig.savefig(out_rif, dpi=150)
    plt.close(fig)
    saved.append(out_rif)

    return saved, pd.DataFrame(stability_rows)


# ---------------------------------------------------------------------------
# 5. Analyse spectrale FFT bilatérale (fft + fftshift) avant/après filtrage
# ---------------------------------------------------------------------------

def bilateral_fft(signal: np.ndarray, fe: float = FE) -> tuple[np.ndarray, np.ndarray]:
    """Calcule le spectre bilatéral centré sur 0 Hz via fft + fftshift."""
    sig = np.asarray(signal, dtype=np.float64)
    sig = sig - np.mean(sig)
    n = len(sig)
    freqs = np.fft.fftshift(np.fft.fftfreq(n, d=1.0 / fe))
    spectrum = np.fft.fftshift(np.fft.fft(sig))
    amplitude = np.abs(spectrum) / n
    return freqs, amplitude


def compute_inband_energy_ratio(signal: np.ndarray, fc1: float, fc2: float, fe: float = FE) -> float:
    """Calcule le pourcentage d'énergie spectrale contenu dans [fc1, fc2] (spectre bilatéral)."""
    freqs, amp = bilateral_fft(signal, fe=fe)
    power = amp**2
    total = float(np.sum(power))
    if total == 0.0:
        return 0.0
    in_band = (np.abs(freqs) >= fc1) & (np.abs(freqs) <= fc2)
    return 100.0 * float(np.sum(power[in_band])) / total


def plot_bilateral_fft_analysis(
    classes_to_plot: list[str] | None = None,
    methode: str = "kaiser",
    output_dir: Path = OUTPUTS_DIR / "fft",
    save_comparison: bool = True,
) -> tuple[list[Path], pd.DataFrame]:
    """
    Trace les spectres bilatéraux (fft + fftshift, centrés sur 0 Hz) avant et après
    filtrage en 3 bandes (BF, MF, HF) pour un signal sain et des signaux avec défaut.
    Quantifie également l'isolation énergétique dans chaque bande.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    if classes_to_plot is None:
        classes_to_plot = ["Normal_1", "IR_021_1", "Ball_021_1", "OR_021_6_1"]

    saved: list[Path] = []
    isolation_rows = []

    band_colors = {
        "Signal brut": "#1f77b4",
        "BF": "#2ca02c",
        "MF": "#ff7f0e",
        "HF": "#d62728",
    }

    for cls in classes_to_plot:
        x = load_cwru_signal(cls, segment_idx=0)
        bandes_res = filtrer_3_bandes(x, methode=methode, zero_phase=True, fe=FE)

        fig, axes = plt.subplots(4, 1, figsize=(13, 10), sharex=True)
        series = [
            ("Signal brut", x, None),
            ("BF", bandes_res["BF"], (20, 500)),
            ("MF", bandes_res["MF"], (500, 4000)),
            ("HF", bandes_res["HF"], (4000, 12000)),
        ]

        for ax, (label, sig, bounds) in zip(axes, series):
            freqs, amp = bilateral_fft(sig, fe=FE)
            freqs_khz = freqs / 1000.0
            ax.plot(freqs_khz, amp, linewidth=0.65, color=band_colors[label])
            ax.axvline(0.0, color="black", linestyle=":", linewidth=0.7, alpha=0.5)
            ax.grid(True, alpha=0.3)
            ax.set_ylabel("Amplitude |X(f)|/N")

            if bounds is not None:
                fc1, fc2 = bounds
                ratio = compute_inband_energy_ratio(sig, fc1, fc2, fe=FE)
                rms_val = float(np.sqrt(np.mean(sig**2)))
                isolation_rows.append(
                    {
                        "Classe": cls,
                        "Méthode": methode,
                        "Bande": label,
                        "Plage cible (Hz)": f"{fc1}–{fc2}",
                        "Énergie dans bande (%)": ratio,
                        "Fuite hors bande (%)": 100.0 - ratio,
                        "RMS bande": rms_val,
                    }
                )
                ax.axvspan(fc1 / 1000.0, fc2 / 1000.0, color=band_colors[label], alpha=0.10)
                ax.axvspan(-fc2 / 1000.0, -fc1 / 1000.0, color=band_colors[label], alpha=0.10)
                ax.set_title(
                    f"Bande {label} ({fc1} – {fc2} Hz) | Énergie dans bande : {ratio:.2f}% | RMS = {rms_val:.4f}",
                    fontsize=9.5,
                    loc="left",
                )
            else:
                rms_val = float(np.sqrt(np.mean(sig**2)))
                ax.set_title(
                    f"Signal brut centré ({cls}) | RMS = {rms_val:.4f}",
                    fontsize=9.5,
                    loc="left",
                )

        axes[-1].set_xlim(-16.0, 16.0)
        axes[-1].set_xlabel("Fréquence (kHz) — Spectre bilatéral centré sur 0 Hz (fft + fftshift)")
        fig.suptitle(
            f"Analyse spectrale FFT bilatérale avant/après filtrage ({methode.capitalize()}) — {cls}",
            fontsize=12,
            fontweight="bold",
        )
        fig.tight_layout()

        out_path = output_dir / f"fft_bilaterale_{methode}_{cls}.png"
        fig.savefig(out_path, dpi=150)
        plt.close(fig)
        saved.append(out_path)

    # Figure de synthèse : comparaison des classes (spectres bilatéraux bruts)
    if save_comparison:
        fig, axes = plt.subplots(len(classes_to_plot), 1, figsize=(13, 9.5), sharex=True)
        if len(classes_to_plot) == 1:
            axes = [axes]
        for ax, cls in zip(axes, classes_to_plot):
            x = load_cwru_signal(cls, segment_idx=0)
            freqs, amp = bilateral_fft(x, fe=FE)
            ax.plot(freqs / 1000.0, amp, linewidth=0.65)
            for b_name, (fc1, fc2, _) in BANDES_RIF.items():
                ax.axvspan(fc1 / 1000.0, fc2 / 1000.0, color=band_colors[b_name], alpha=0.08)
                ax.axvspan(-fc2 / 1000.0, -fc1 / 1000.0, color=band_colors[b_name], alpha=0.08)
            ax.axvline(0.0, color="black", linestyle=":", linewidth=0.7, alpha=0.5)
            ax.set_ylabel("|X(f)|/N")
            ax.set_title(f"{cls} (RMS = {np.sqrt(np.mean(x**2)):.4f})", fontsize=9.5, loc="left")
            ax.grid(True, alpha=0.3)

        axes[-1].set_xlim(-16.0, 16.0)
        axes[-1].set_xlabel("Fréquence (kHz) — Zones colorées : BF (vert), MF (orange), HF (rouge)")
        fig.suptitle(
            "Comparaison des spectres bilatéraux (Normal vs Défauts IR, Ball, OR)",
            fontsize=12,
            fontweight="bold",
        )
        fig.tight_layout()
        out_cmp = output_dir / "fft_bilaterale_comparaison_classes.png"
        fig.savefig(out_cmp, dpi=150)
        plt.close(fig)
        saved.append(out_cmp)

    return saved, pd.DataFrame(isolation_rows)


# ---------------------------------------------------------------------------
# 6. Effet du zero-padding sur la FFT
# ---------------------------------------------------------------------------

def plot_zero_padding_effect(
    class_name: str = "IR_021_1",
    n_short: int = 512,
    output_dir: Path = OUTPUTS_DIR / "fft",
) -> Path:
    """
    Illustre l'effet du zero-padding (N_fft = N, 2N, 4N, 8N) sur un court extrait
    d'un signal CWRU : lissage/interpolation de la courbe spectrale sans gain
    de résolution fréquentielle réelle (Delta_f = fe / N reste constant).
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    x_full = load_cwru_signal(class_name, segment_idx=0)
    x_short = x_full[:n_short] - np.mean(x_full[:n_short])
    df_real = FE / n_short

    factors = [1, 2, 4, 8]
    styles = {
        1: {"color": "tab:red", "marker": "o", "markersize": 4.5, "linestyle": "--", "linewidth": 1.1, "zorder": 5},
        2: {"color": "tab:orange", "marker": "s", "markersize": 2.8, "linestyle": "-.", "linewidth": 1.0, "zorder": 4},
        4: {"color": "tab:green", "marker": None, "linestyle": "-", "linewidth": 1.2, "zorder": 3},
        8: {"color": "tab:blue", "marker": None, "linestyle": "-", "linewidth": 1.6, "zorder": 2},
    }

    # Détection du pic dominant dans la zone MF/HF (500 - 12000 Hz) pour centrer le zoom
    n_ref = 8 * n_short
    f_ref = np.fft.rfftfreq(n_ref, d=1.0 / FE)
    mag_ref = np.abs(np.fft.rfft(x_short, n=n_ref)) / n_short
    mask_search = (f_ref >= 1000.0) & (f_ref <= 10000.0)
    f_peak = float(f_ref[mask_search][np.argmax(mag_ref[mask_search])])
    zoom_min = max(0.0, f_peak - 1200.0)
    zoom_max = min(FE / 2.0, f_peak + 1200.0)

    fig, (ax_full, ax_zoom) = plt.subplots(2, 1, figsize=(12, 8))

    for k in factors:
        n_fft = k * n_short
        freqs = np.fft.rfftfreq(n_fft, d=1.0 / FE)
        mag = np.abs(np.fft.rfft(x_short, n=n_fft)) / n_short
        df_bin = FE / n_fft
        label = f"N_fft = {k}N = {n_fft} (pas de grille = {df_bin:.1f} Hz)"
        st = styles[k]

        # Vue globale (sans marqueurs denses)
        ax_full.plot(
            freqs,
            mag,
            color=st["color"],
            linestyle=st["linestyle"],
            linewidth=st["linewidth"],
            label=label,
            zorder=st["zorder"],
        )

        # Vue zoomée autour du pic dominant (avec marqueurs pour N et 2N)
        zoom_mask = (freqs >= zoom_min) & (freqs <= zoom_max)
        plot_kwargs = {
            "color": st["color"],
            "linestyle": st["linestyle"],
            "linewidth": st["linewidth"],
            "label": label,
            "zorder": st["zorder"],
        }
        if st["marker"] is not None:
            plot_kwargs["marker"] = st["marker"]
            plot_kwargs["markersize"] = st["markersize"]
        ax_zoom.plot(freqs[zoom_mask], mag[zoom_mask], **plot_kwargs)

    ax_full.axvspan(zoom_min, zoom_max, color="gold", alpha=0.20, label="Zone zoomée")
    ax_full.set_xlim(0, 14000)
    ax_full.set_ylabel("Amplitude |X(f)| / N")
    ax_full.set_xlabel("Fréquence (Hz)")
    ax_full.set_title(
        f"Spectre complet — Extrait {class_name} de N = {n_short} échantillons "
        f"(durée = {n_short / FE * 1000:.2f} ms, résolution réelle Δf = fe/N = {df_real:.2f} Hz)",
        fontsize=10,
    )
    ax_full.grid(True, alpha=0.3)
    ax_full.legend(loc="upper right", fontsize=8.5)

    ax_zoom.set_xlim(zoom_min, zoom_max)
    ax_zoom.set_ylabel("Amplitude |X(f)| / N")
    ax_zoom.set_xlabel("Fréquence (Hz)")
    ax_zoom.set_title(
        f"Zoom autour du pic à {f_peak:.0f} Hz — Le zero-padding interpole la DTFT (lissage) "
        f"sans rétrécir les lobes principaux (Δf réelle inchangée = {df_real:.2f} Hz)",
        fontsize=10,
    )
    ax_zoom.grid(True, alpha=0.3)
    ax_zoom.legend(loc="upper right", fontsize=8.5)

    fig.suptitle(
        f"Effet du zero-padding sur la FFT (N = {n_short}, N_fft ∈ {{N, 2N, 4N, 8N}})",
        fontsize=12,
        fontweight="bold",
    )
    fig.tight_layout()

    out_path = output_dir / f"fft_zero_padding_{class_name}_N{n_short}.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


# ---------------------------------------------------------------------------
# 7. Tableau comparatif quantitatif RIF vs RII
# ---------------------------------------------------------------------------

def _df_to_markdown(df: pd.DataFrame) -> str:
    """Formate un DataFrame en tableau Markdown valide (échappe les '|' dans les cellules)."""
    def _esc(val) -> str:
        return str(val).replace("|", r"\|")

    headers = [_esc(c) for c in df.columns]
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    for _, row in df.iterrows():
        lines.append("| " + " | ".join(_esc(row[c]) for c in df.columns) + " |")
    return "\n".join(lines)


def build_comparison_table(
    output_dir: Path = OUTPUTS_DIR,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Évalue quantitativement les 5 méthodes sur les 3 bandes (BF, MF, HF) :
    - Ordre / nombre de coefficients
    - Respect du gabarit (atténuation minimale hors bande en dB, ondulation en bande passante)
    - Linéarité de phase (écart-type du retard de groupe en bande passante)
    - Stabilité BIBO (max |p_i|)
    - Temps de calcul sur 1 seconde (48 000 échantillons)
    Exporte les tableaux en CSV et Markdown dans `output_dir`.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    x_bench = load_cwru_signal("Normal_1", segment_idx=0)
    freqs_eval = np.geomspace(1.0, FE / 2.0, 8192, endpoint=False)

    detailed_rows = []

    for methode in METHODES:
        # Mesure du temps d'exécution pour filtrer 1 s (3 bandes, 5 répétitions -> médiane)
        times_ms = []
        for _ in range(5):
            t0 = time.perf_counter()
            filtrer_3_bandes(x_bench, methode=methode, zero_phase=True, fe=FE)
            times_ms.append((time.perf_counter() - t0) * 1000.0)
        runtime_ms = float(np.median(times_ms))

        for bande in BANDES:
            coeffs = DESIGNERS[methode](bande, fe=FE)
            fc1, fc2, df = BANDES_RIF[bande]
            wp, ws = BANDES_BUTTER[bande]

            if methode == "butterworth":
                w, h = sosfreqz(coeffs, worN=freqs_eval, fs=FE)
                _, p, _ = sos2zpk(coeffs)
                ordre = int(2 * coeffs.shape[0])
                n_coeffs = int(coeffs.size)
                max_p = float(np.max(np.abs(p)))
                stable = bool(np.all(np.abs(p) < 1.0))

                # Retard de groupe en bande passante via dérivée de la phase déroulée (-dphi/dw)
                pass_mask = (w >= fc1 * 1.15) & (w <= fc2 * 0.85)
                omega_pass = 2.0 * np.pi * w[pass_mask] / FE
                phi_pass = np.unwrap(np.angle(h[pass_mask]))
                gd_pass = -np.gradient(phi_pass, omega_pass)
                gd_std = float(np.std(gd_pass))
                phase_lin = "Non (RII causal)"
                # Bande atténuée du gabarit Butterworth (ws)
                stop_mask = (w <= ws[0]) | (w >= ws[1])
                gabarit_cible_db = 40.0
            else:
                w, h = freqz(coeffs, 1.0, worN=freqs_eval, fs=FE)
                ordre = int(len(coeffs) - 1)
                n_coeffs = int(len(coeffs))
                max_p = 0.0
                stable = True
                # Retard de groupe constant = N / 2 pour RIF symétrique
                pass_mask = (w >= fc1 + df) & (w <= fc2 - df)
                omega_pass = 2.0 * np.pi * w[pass_mask] / FE
                phi_pass = np.unwrap(np.angle(h[pass_mask]))
                gd_pass = -np.gradient(phi_pass, omega_pass)
                gd_std = float(np.std(gd_pass))
                phase_lin = "Oui (exacte, sym.)"
                # Bande atténuée du gabarit RIF : hors [fc1 - df, fc2 + df]
                stop_low = max(1.0, fc1 - df) if fc1 > df else 0.0
                stop_high = fc2 + df
                stop_mask = (w <= stop_low) | (w >= stop_high)
                gabarit_cible_db = 60.0 if methode == "kaiser" else 40.0

            gain_db = 20.0 * np.log10(np.maximum(np.abs(h), 1e-12))
            att_stop_db = float(-np.max(gain_db[stop_mask])) if np.any(stop_mask) else float("nan")
            ripple_pass_db = float(np.max(gain_db[pass_mask]) - np.min(gain_db[pass_mask]))
            # Vérification supplémentaire sur la bande atténuée commune ws (comparaison équitable)
            stop_common = (w <= ws[0]) | (w >= ws[1])
            att_common_db = float(-np.max(gain_db[stop_common]))

            detailed_rows.append(
                {
                    "Méthode": methode,
                    "Type": "RII (SOS)" if methode == "butterworth" else "RIF",
                    "Bande": bande,
                    "Ordre": ordre,
                    "Nb coeffs": n_coeffs,
                    "Ondulation BP (dB)": round(ripple_pass_db, 4),
                    "Atténuation hors bande gabarit (dB)": round(att_stop_db, 1),
                    "Atténuation hors bande ws (dB)": round(att_common_db, 1),
                    "Respect gabarit (≥40 dB)": "Oui" if att_stop_db >= 40.0 else "Non",
                    "Linéarité phase": phase_lin,
                    "Écart-type retard groupe (éch.)": round(gd_std, 2),
                    "max |p_i|": round(max_p, 6),
                    "Stabilité BIBO": "Oui" if stable else "Non",
                    "Temps 3 bandes / 1s (ms)": round(runtime_ms, 1),
                }
            )

    df_detail = pd.DataFrame(detailed_rows)

    # Tableau de synthèse (1 ligne par méthode)
    synth_rows = []
    for methode in METHODES:
        sub = df_detail[df_detail["Méthode"] == methode]
        ordres_str = " / ".join(
            f"{b}:{int(sub.loc[sub['Bande'] == b, 'Ordre'].iloc[0])}" for b in BANDES
        )
        att_min_gabarit = float(sub["Atténuation hors bande gabarit (dB)"].min())
        att_min_ws = float(sub["Atténuation hors bande ws (dB)"].min())
        max_p_all = float(sub["max |p_i|"].max())
        synth_rows.append(
            {
                "Méthode": methode.capitalize(),
                "Type": sub["Type"].iloc[0],
                "Ordre (BF / MF / HF)": ordres_str,
                "Atténuation min. gabarit (dB)": round(att_min_gabarit, 1),
                "Atténuation min. ws (dB)": round(att_min_ws, 1),
                "Respect gabarit (≥40 dB)": "Oui" if att_min_gabarit >= 40.0 else "Non",
                "Linéarité de phase": sub["Linéarité phase"].iloc[0],
                "Stabilité BIBO": f"Oui (max|p|={max_p_all:.6f})" if methode == "butterworth" else "Oui (pôles en z=0)",
                "Temps 3 bandes / 1s (ms)": sub["Temps 3 bandes / 1s (ms)"].iloc[0],
            }
        )
    df_synth = pd.DataFrame(synth_rows)

    df_detail.to_csv(output_dir / "tableau_comparatif_detaille.csv", index=False)
    df_synth.to_csv(output_dir / "tableau_comparatif_synthese.csv", index=False)

    md_lines = [
        "# Tableau comparatif des 5 méthodes de filtrage (RIF vs RII)",
        "",
        "## Synthèse globale",
        "",
        _df_to_markdown(df_synth),
        "",
        "## Détail par bande (BF, MF, HF)",
        "",
        _df_to_markdown(df_detail),
        "",
    ]
    (output_dir / "tableau_comparatif_filtres.md").write_text("\n".join(md_lines), encoding="utf-8")

    return df_detail, df_synth


# ---------------------------------------------------------------------------
# Pipeline complet
# ---------------------------------------------------------------------------

def run_full_validation() -> dict:
    """Exécute l'ensemble de la chaîne d'analyse et de validation dans outputs/."""
    OUTPUTS_DIR.mkdir(parents=True, exist_ok=True)

    print("=== 1. Test du chargeur CWRU sur les 10 classes ===")
    df_classes = test_all_classes(segment_idx=0)
    df_classes.to_csv(OUTPUTS_DIR / "resume_10_classes_cwru.csv", index=False)
    print(df_classes.to_string(index=False))

    print("\n=== 2. Génération de tous les diagrammes de Bode ===")
    bode_files = generate_all_bode_plots(OUTPUTS_DIR / "bode")
    print(f"{len(bode_files)} diagrammes de Bode sauvegardés dans {OUTPUTS_DIR / 'bode'}")

    print("\n=== 3. Tracé des réponses impulsionnelles h[n] ===")
    imp_files = plot_impulse_responses(OUTPUTS_DIR / "impulsionnelle")
    print(f"{len(imp_files)} figures impulsionnelles sauvegardées dans {OUTPUTS_DIR / 'impulsionnelle'}")

    print("\n=== 4. Carte des pôles/zéros (Plan Z) et stabilité BIBO ===")
    pz_files, df_stability = analyze_and_plot_poles_zeros(OUTPUTS_DIR / "plan_z")
    df_stability.to_csv(OUTPUTS_DIR / "stabilite_bibo.csv", index=False)
    print(df_stability[df_stability["Méthode"] == "butterworth"].to_string(index=False))

    print("\n=== 5. Analyse spectrale FFT bilatérale (fft + fftshift) ===")
    fft_files_k, df_iso_k = plot_bilateral_fft_analysis(
        methode="kaiser", output_dir=OUTPUTS_DIR / "fft"
    )
    fft_files_b, df_iso_b = plot_bilateral_fft_analysis(
        classes_to_plot=["Normal_1", "IR_021_1"],
        methode="butterworth",
        output_dir=OUTPUTS_DIR / "fft",
        save_comparison=False,
    )
    df_iso = pd.concat([df_iso_k, df_iso_b], ignore_index=True)
    df_iso.to_csv(OUTPUTS_DIR / "isolation_energie_bandes.csv", index=False)
    print(df_iso_k.to_string(index=False))

    print("\n=== 6. Illustration de l'effet du zero-padding ===")
    zp_file = plot_zero_padding_effect(
        class_name="IR_021_1", n_short=512, output_dir=OUTPUTS_DIR / "fft"
    )
    print(f"Figure zero-padding sauvegardée : {zp_file}")

    print("\n=== 7. Tableau comparatif RIF vs RII ===")
    df_detail, df_synth = build_comparison_table(OUTPUTS_DIR)
    print(df_synth.to_string(index=False))

    return {
        "classes": df_classes,
        "bode_files": bode_files,
        "imp_files": imp_files,
        "pz_files": pz_files,
        "stability": df_stability,
        "fft_files": fft_files_k + fft_files_b,
        "isolation": df_iso,
        "zp_file": zp_file,
        "detail": df_detail,
        "synth": df_synth,
    }


if __name__ == "__main__":
    plt.switch_backend("Agg")
    run_full_validation()
