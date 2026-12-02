import re
import time
import numpy as np
import pandas as pd
import scipy.io as sio
from scipy.signal import oaconvolve, sosfilt

from config import FE, N_SAMPLES, BANDES, CLASSES, DATA_CSV_DIR, DATA_MAT_DIR, BASE_DIR
from filtres import DESIGNERS
from detection import (
    compute_band_metrics,
    verify_parseval,
    calibrate_thresholds,
    classify_motor,
)

CALIBRATION_WINDOWS = 5


def _select_de_key(keys: list[str], file_stem: str) -> str:
    """Selects the Drive-End (_DE_time) channel matching the file's numeric ID."""
    de_keys = [k for k in keys if str(k).endswith("_DE_time")]
    if not de_keys:
        raise KeyError(f"No '_DE_time' key found in {file_stem} ({keys})")
    if len(de_keys) == 1:
        return de_keys[0]

    match = re.search(r"(\d+)$", file_stem)
    if match:
        file_id = match.group(1)
        for key in de_keys:
            if key == f"X{file_id}_DE_time" or f"{file_id}_DE_time" in key:
                return key
    return de_keys[0]


def load_cwru_segments(file_stem: str) -> list[np.ndarray]:
    mat_candidates = [
        DATA_MAT_DIR / f"{file_stem}.mat",
        BASE_DIR / f"{file_stem}.mat",
    ]
    mat_path = next((p for p in mat_candidates if p.is_file()), None)
    csv_path = DATA_CSV_DIR / f"{file_stem}.csv"

    if mat_path is not None:
        mat = sio.loadmat(mat_path)
        de_key = _select_de_key(list(mat.keys()), file_stem)
        raw_signal = np.asarray(mat[de_key], dtype=np.float64).ravel()
    elif csv_path.is_file():
        header = pd.read_csv(csv_path, nrows=0).columns.tolist()
        de_key = _select_de_key(header, file_stem)
        raw_signal = (
            pd.read_csv(csv_path, usecols=[de_key])[de_key]
            .dropna()
            .to_numpy(dtype=np.float64)
            .ravel()
        )
    else:
        raise FileNotFoundError(
            f"Missing {file_stem}.mat (in {DATA_MAT_DIR}) and {file_stem}.csv (in {DATA_CSV_DIR})"
        )

    raw_signal = raw_signal[np.isfinite(raw_signal)]
    n_windows = len(raw_signal) // N_SAMPLES
    return [
        raw_signal[i * N_SAMPLES : (i + 1) * N_SAMPLES]
        - np.mean(raw_signal[i * N_SAMPLES : (i + 1) * N_SAMPLES])
        for i in range(n_windows)
    ]


def build_filter_bank(methode: str) -> dict:
    """Designs BF, MF, HF ONCE instead of repeating inside every window loop."""
    return {bande: DESIGNERS[methode](bande, fe=FE) for bande in BANDES}


def fast_apply_bank(seg: np.ndarray, filter_bank: dict, methode: str) -> dict[str, np.ndarray]:
    """
    Applies filters 100x faster:
    - FIR: FFT overlap-add convolution (oaconvolve) + exact group delay compensation M = (L-1)//2
    - IIR: SOS direct filtering
    """
    x = seg - np.mean(seg)
    out = {}
    for bande, coeffs in filter_bank.items():
        if methode == "butterworth":
            out[bande] = sosfilt(coeffs, x)
        else:
            delay = (len(coeffs) - 1) // 2
            y_full = oaconvolve(x, coeffs, mode="full")
            out[bande] = y_full[delay : delay + len(x)]
    return out


def run_diagnostic(methode: str = "kaiser"):
    t0 = time.perf_counter()
    print(f"\n=======================================================")
    print(f" DIAGNOSTIC MULTI-BANDES CWRU | METHODE : {methode.upper()}")
    print(f"=======================================================")

    # 1. Design filters ONCE
    filter_bank = build_filter_bank(methode)

    # 2. Load all 10 classes
    dataset = {name: load_cwru_segments(stem) for name, stem in CLASSES.items()}

    # 3. Parseval verification
    p_res = verify_parseval(dataset["Normal_1"][0])
    print(f"Parseval (Normal_1 w0): E_t={p_res['energy_time']:.4f} | E_f={p_res['energy_freq']:.4f} | Err={p_res['relative_error']:.2e}")

    def evaluate_segment(seg: np.ndarray) -> dict:
        filtered = fast_apply_bank(seg, filter_bank, methode)
        metrics = {"RAW": compute_band_metrics(seg, FE)}
        for b in BANDES:
            metrics[b] = compute_band_metrics(filtered[b], FE)
        return metrics

    # 4. Calibrate on Normal_1 windows 0..4
    calib_metrics = [evaluate_segment(s) for s in dataset["Normal_1"][:CALIBRATION_WINDOWS]]
    thresholds, baseline_rms = calibrate_thresholds(calib_metrics, k_sigma=3.0)

    print("\nSeuils (mu + 3*sigma):")
    for b in ["RAW"] + BANDES:
        print(f"  {b:<4} | RMS sain = {baseline_rms[b]:.5f} | Seuil = {thresholds[b]:.5f}")

    # 5. Test set evaluation
    print("\nResultats sur le jeu de test:")
    header = (
        f"{'Classe':<16} | {'Fen':>3} | {'Det RAW':>8} | {'Det BANDES':>10} | "
        f"{'Ratio RAW':>9} | {'Ratio BF':>8} | {'Ratio MF':>8} | {'Ratio HF':>8}"
    )
    print(header)
    print("-" * len(header))

    for class_name, segments in dataset.items():
        is_healthy = class_name == "Normal_1"
        test_segs = segments[CALIBRATION_WINDOWS:] if is_healthy else segments
        n_win = len(test_segs)
        if n_win == 0:
            raise ValueError(f"No test windows available for {class_name}.")

        raw_alarms = 0
        band_alarms = 0
        ratios = {b: [] for b in ["RAW"] + BANDES}

        for seg in test_segs:
            m = evaluate_segment(seg)
            res = classify_motor(m, thresholds, baseline_rms)
            if res["RAW"]["is_fault"]:
                raw_alarms += 1
            if res["GLOBAL_BAND_DECISION"] == "DEFAUT":
                band_alarms += 1
            for b in ratios:
                ratios[b].append(res[b]["rms_ratio"])

        tag = " (FA)" if is_healthy else ""
        print(
            f"{class_name + tag:<16} | {n_win:>3} | {(raw_alarms / n_win) * 100:>7.1f}% | "
            f"{(band_alarms / n_win) * 100:>9.1f}% | {np.mean(ratios['RAW']):>9.2f} | "
            f"{np.mean(ratios['BF']):>8.2f} | {np.mean(ratios['MF']):>8.2f} | {np.mean(ratios['HF']):>8.2f}"
        )

    print(f"\nTermine en {time.perf_counter() - t0:.2f} secondes.")


if __name__ == "__main__":
    run_diagnostic(methode="kaiser")
    run_diagnostic(methode="butterworth")
