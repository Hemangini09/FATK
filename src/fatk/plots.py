"""Plotting helpers for FATK reports."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_length_histogram(hist: list[int] | np.ndarray, path: str | Path, title: str) -> None:
    counts = np.asarray(hist, dtype=float)
    lengths = np.arange(counts.size)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(lengths, counts, color="#1f4e79", linewidth=1.2)
    ax.set_xlim(0, min(400, max(50, counts.size - 1)))
    ax.set_xlabel("Fragment length (bp)")
    ax.set_ylabel("Count")
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_motif_bars(frequencies: dict[str, float], path: str | Path, title: str, top_n: int = 20) -> None:
    items = sorted(frequencies.items(), key=lambda item: item[1], reverse=True)[:top_n]
    labels = [item[0] for item in items]
    values = [item[1] for item in items]
    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.bar(labels, values, color="#8c2d4a")
    ax.set_ylabel("Frequency")
    ax.set_title(title)
    ax.tick_params(axis="x", rotation=75)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_binned_ratios(table: pd.DataFrame, path: str | Path, title: str) -> None:
    fig, ax = plt.subplots(figsize=(10, 4.5))
    if table.empty:
        ax.set_title(title)
    else:
        y = table["ratio_gc_corrected"] if "ratio_gc_corrected" in table.columns else table["ratio"]
        ax.plot(np.arange(len(table)), y, color="#2f6f4e", linewidth=1.0)
        ax.set_xlabel("Genomic bin")
        ax.set_ylabel("Short/long ratio")
        ax.set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)
