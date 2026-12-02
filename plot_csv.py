"""Load and plot a CWRU bearing CSV file."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import pandas as pd


def choose_csv_file(directory: Path) -> Path:
    """Prompt the user to select a CSV file from the given directory."""
    csv_files = sorted(directory.glob("*.csv"))
    if not csv_files:
        raise FileNotFoundError(f"No .csv files found in {directory}")

    print(f"Available CSV files in {directory}:")
    for idx, path in enumerate(csv_files, start=1):
        print(f"  [{idx}] {path.name}")

    while True:
        choice = input(f"\nSelect a file (1-{len(csv_files)}) or enter a path: ").strip()
        if choice.isdigit():
            idx = int(choice)
            if 1 <= idx <= len(csv_files):
                return csv_files[idx - 1]
        elif choice:
            candidate = Path(choice).expanduser()
            if not candidate.is_absolute():
                candidate = directory / candidate
            if candidate.is_file():
                return candidate
        print("Invalid selection. Please try again.")


def plot_csv(
    csv_path: Path,
    start: int = 0,
    limit: int | None = None,
    save_path: Path | None = None,
) -> None:
    """Load a CSV file and plot its time-series columns."""
    df = pd.read_csv(csv_path)
    if df.empty:
        raise ValueError(f"{csv_path.name} is empty.")

    end = None if limit is None else start + limit
    df_slice = df.iloc[start:end]

    # Separate constant metadata columns (e.g., RPM) from signal columns.
    signal_cols: list[str] = []
    metadata_parts: list[str] = []
    for col in df.columns:
        non_null = df[col].dropna()
        if non_null.nunique() <= 1:
            if not non_null.empty:
                metadata_parts.append(f"{col}: {non_null.iloc[0]}")
        else:
            signal_cols.append(col)

    if not signal_cols:
        signal_cols = list(df.columns)

    fig, axes = plt.subplots(
        nrows=len(signal_cols),
        ncols=1,
        figsize=(12, 3.2 * len(signal_cols)),
        sharex=True,
        squeeze=False,
    )

    for ax, col in zip(axes[:, 0], signal_cols):
        series = df_slice[col].dropna()
        ax.plot(series.index, series.values, linewidth=0.6)
        ax.set_ylabel(col)
        ax.grid(True, alpha=0.3)

    axes[-1, 0].set_xlabel("Sample Index")

    title = csv_path.name
    if metadata_parts:
        title += f" ({', '.join(metadata_parts)})"
    if start != 0 or limit is not None:
        actual_end = start + len(df_slice)
        title += f" [samples {start}:{actual_end}]"
    fig.suptitle(title, fontsize=12)
    fig.tight_layout()

    if save_path is not None:
        fig.savefig(save_path, dpi=150)
        print(f"Saved plot to {save_path}")
    else:
        plt.show()


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Load and plot a CWRU bearing CSV file.")
    parser.add_argument(
        "file",
        nargs="?",
        type=Path,
        help="Path to the CSV file. If omitted, an interactive menu is shown.",
    )
    parser.add_argument(
        "--start",
        type=int,
        default=0,
        help="Starting sample index to plot (default: 0).",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Maximum number of samples to plot (default: all).",
    )
    parser.add_argument(
        "--save",
        type=Path,
        default=None,
        help="Optional output image path (e.g., plot.png) instead of showing a window.",
    )
    return parser.parse_args(argv)


def main() -> int:
    args = parse_args()
    script_dir = Path(__file__).resolve().parent

    if args.file is not None:
        csv_path = args.file if args.file.is_absolute() else (Path.cwd() / args.file)
        if not csv_path.is_file():
            csv_path = script_dir / args.file
        if not csv_path.is_file():
            print(f"Error: File not found: {args.file}", file=sys.stderr)
            return 1
    else:
        csv_path = choose_csv_file(script_dir)

    plot_csv(csv_path, start=args.start, limit=args.limit, save_path=args.save)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
