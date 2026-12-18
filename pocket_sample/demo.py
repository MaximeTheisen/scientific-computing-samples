"""Does the pocket open, or does the whole frame just move?"""

import numpy as np
from scipy.spatial.distance import pdist

from .inference import Frame, PocketOnly, PocketVector
from .mapping import pockets_for_frame


def synthetic_frame(name, width, *, rotate=False):
    """One point per residue. The first and ninth points mark the mouth."""
    half = width / 2
    xyz = np.array([
        [-half, 3, 0], [-(half + 2) / 2, 1, .4], [-2, -1, -.2],
        [-1.5, -2.5, .2], [0, -3, 0], [1.5, -2.5, -.2],
        [2, -1, .2], [(half + 2) / 2, 1, -.4], [half, 3, 0],
        [0, -5, 0], [0, -7, 0],
    ])
    if rotate:
        # A rigid rotation about z and a translation of the entire frame.
        xyz = xyz @ np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]]) + [8, 1, -2]
    return Frame(name, xyz, tuple(f"{i}A" for i in range(10, 21)))


def detect(frame):
    """Simulate two changes of atom order and a surface selection."""
    # PDB row 10 is buried. Row 9 is on the surface but scores below 0.3.
    mol2_order = np.array([6, 5, 3, 9, 1, 0, 8, 7, 10, 4, 2])
    detector_order = np.array([2, 8, 10, 9, 0, 1, 4, 7, 6, 5, 3])
    scores = np.array([.7, .8, .1, .9, .8, .7, .8, .9, .7, .6])
    pockets = pockets_for_frame(
        frame.name, scores, np.argsort(mol2_order)[detector_order],
        detector_order != 10, frame.xyz[mol2_order], frame.xyz,
        frame.residue_ids, eps=2.5, min_samples=2,
    )
    if len(pockets) != 1:
        raise ValueError("Expected one connected pocket in the synthetic frame")
    return pockets[0]


def distance_encoder(coords):
    """Encode matched points by their pairwise distances in angstroms."""
    return np.stack([pdist(points) for points in coords])


def distance_change(reference: PocketVector, current: PocketVector) -> float:
    """RMS change over corresponding pairs, with one point per residue."""
    if reference.pocket.residue_ids != current.pocket.residue_ids:
        raise ValueError("Distance comparison requires matching residues")
    n = len(reference.pocket.residue_ids)
    shape = (n * (n - 1) // 2,)
    if n < 2 or reference.vector.shape != shape or current.vector.shape != shape:
        raise ValueError("Expected one distance per residue pair")
    return float(np.sqrt(np.mean((current.vector - reference.vector) ** 2)))


def example_frames():
    return [
        synthetic_frame("reference", 4),
        synthetic_frame("rigid motion", 4, rotate=True),
        synthetic_frame("opening", 8),
    ]


def experiment(frames):
    model = PocketOnly(distance_encoder)
    return model.forward_p_only([(f, detect(f)) for f in frames])


def main():
    vectors = experiment(example_frames())
    print("Synthetic pocket | change in pair distances relative to the first frame")
    for result in vectors:
        p = result.pocket
        delta = distance_change(vectors[0], result)
        print(f"{p.frame:12s}  {len(p.residue_ids)} residues  RMS change {delta:.3f} Å")


if __name__ == "__main__":
    main()
