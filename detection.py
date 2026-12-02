import numpy as np


def compute_band_metrics(signal: np.ndarray, fs: float = 48000.0) -> dict[str, float]:
    """
    Computes time-domain indicators for a 1D signal segment (raw or filtered).
    """
    sig = np.asarray(signal, dtype=np.float64)
    N = len(sig)
    if N == 0:
        raise ValueError("Signal segment must not be empty.")

    energy = float(np.sum(sig ** 2))
    power = energy / N
    rms = float(np.sqrt(power))
    peak = float(np.max(np.abs(sig)))
    crest_factor = peak / rms if rms > 0 else 0.0

    return {
        "energy": energy,
        "power": power,
        "rms": rms,
        "peak": peak,
        "crest_factor": crest_factor,
    }


def verify_parseval(signal: np.ndarray) -> dict[str, float | bool]:
    """
    Verifies Parseval's Theorem: sum(|x[n]|^2) == (1/N) * sum(|X[k]|^2).
    Uses full FFT to avoid one-sided scaling ambiguity.
    """
    sig = np.asarray(signal, dtype=np.float64)
    N = len(sig)
    if N == 0:
        raise ValueError("Signal segment must not be empty.")

    energy_time = float(np.sum(np.abs(sig) ** 2))

    X = np.fft.fft(sig)
    energy_freq = float(np.sum(np.abs(X) ** 2) / N)

    rel_error = abs(energy_time - energy_freq) / energy_time if energy_time > 0 else 0.0

    return {
        "energy_time": energy_time,
        "energy_freq": energy_freq,
        "relative_error": rel_error,
        "is_valid": rel_error < 1e-10,
    }


def calibrate_thresholds(
    healthy_band_metrics: list[dict], k_sigma: float = 3.0
) -> tuple[dict[str, float], dict[str, float]]:
    """
    Computes detection thresholds (mean + k * std) for each band and raw signal
    from a list of metric dictionaries (e.g., segments 0 to 4 of Normal_1).
    """
    if not healthy_band_metrics:
        raise ValueError("healthy_band_metrics must contain at least one segment.")

    bands = healthy_band_metrics[0].keys()
    thresholds: dict[str, float] = {}
    baseline_rms: dict[str, float] = {}

    for band in bands:
        rms_values = np.array([seg[band]["rms"] for seg in healthy_band_metrics], dtype=np.float64)
        mean_rms = float(np.mean(rms_values))
        std_rms = float(np.std(rms_values, ddof=1)) if len(rms_values) > 1 else 0.0

        thresholds[band] = mean_rms + k_sigma * std_rms
        baseline_rms[band] = mean_rms

    return thresholds, baseline_rms

def classify_motor(segment_metrics: dict, thresholds: dict, baseline_rms: dict) -> dict:
    """
    Classifies a segment as SAIN (0) or DEFAUT (1) per band and globally.
    Also computes the RMS_band / RMS_normal ratio required for the report.
    """
    results = {}
    any_band_fault = False

    for band, metrics in segment_metrics.items():
        rms = metrics["rms"]
        is_fault = rms > thresholds[band]
        ratio = rms / baseline_rms[band] if baseline_rms[band] > 0 else 0.0
        
        results[band] = {
            "status": "DEFAUT" if is_fault else "SAIN",
            "is_fault": is_fault,
            "rms": rms,
            "threshold": thresholds[band],
            "rms_ratio": ratio
        }
        if band != "RAW" and is_fault:
            any_band_fault = True

    results["GLOBAL_BAND_DECISION"] = "DEFAUT" if any_band_fault else "SAIN"
    return results
