"""Regenerate the pocket geometry figure from the same data as the CPU demo."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .demo import distance_change, example_frames, experiment


def draw(ax, frame, result, reference, title):
    # Centre each view without undoing the rotation. The descriptor uses 3D.
    xyz = frame.select(result.pocket)
    xy = xyz[:, :2] - (xyz[:, :2].max(axis=0) + xyz[:, :2].min(axis=0)) / 2
    a, b = xy[0], xy[-1]
    width = np.linalg.norm(xyz[0] - xyz[-1])
    teal, gold, ink = "#04796f", "#c45723", "#193653"
    ax.set(xlim=(-5.7, 5.7), ylim=(-5.3, 5.4), aspect="equal")
    ax.axis("off")
    ax.set_title(title, fontsize=14, fontweight="bold", color=ink, pad=2)
    ax.plot(*xy.T, lw=3, color="#8db9bc", zorder=1)
    ax.scatter(*xy[1:-1].T, s=190, c=teal, edgecolors="white", zorder=2)
    ax.scatter(*xy[[0, -1]].T, s=235, c=gold, edgecolors="white", zorder=3)
    ax.annotate("", xy=b, xytext=a, arrowprops=dict(
        arrowstyle="<->", color=gold, lw=1.5, shrinkA=10, shrinkB=10))
    ax.text(*((a + b) / 2), f"{width:.0f} Å", ha="center", va="center",
            color=gold, fontsize=12, fontweight="bold", bbox=dict(
                facecolor="white", edgecolor="none", pad=1.6))
    for point, rid in zip((a, b), (result.pocket.residue_ids[0], result.pocket.residue_ids[-1])):
        ax.text(*(point * 1.31), rid, color=ink, ha="center", va="center", fontsize=10)
    if reference is None:
        caption = "36 pair distances"
    else:
        caption = f"RMS change   {distance_change(reference, result):.3f} Å"
    ax.text(0, -4.95, caption, ha="center", color=ink, fontsize=11)


def main():
    frames = example_frames()
    results = experiment(frames)
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.15))
    fig.subplots_adjust(left=.02, right=.98, top=.84, bottom=.13, wspace=.06)
    titles = ("Reference", "Rotate and translate", "Open the pocket")
    for i, (ax, frame, result) in enumerate(zip(axes, frames, results)):
        draw(ax, frame, result, results[0] if i else None, titles[i])
    fig.text(.5, .035, "Synthetic coordinates   ·   Nine residues in every frame   ·   "
             "Views in 2D, distances in 3D", ha="center", fontsize=10, color="#49637a")
    output = Path(__file__).resolve().parents[1] / "figures" / "pocket-geometry.png"
    fig.savefig(output, dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
