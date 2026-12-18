"""Two atom orderings of one synthetic frame, with identical surface scores."""

import numpy as np

from .mapping import pockets_for_frame


def example(*, reordered=True):
    # Original PDB order. Residue numbers repeat across the two chains.
    pdb = np.array([
        [0, 0, 0], [1, 0, 0], [2, 0, 0],
        [9, 0, 0], [10, 0, 0], [30, 0, 0], [40, 0, 0],
    ])
    residues = ["7A", "7A", "8A", "7B", "8B", "9B", "10B"]
    if reordered:
        mol2 = pdb[[6, 3, 1, 5, 0, 4, 2]]
        atom_indices = [1, 2, 0, 3, 5, 4, 6]
    else:
        mol2 = pdb
        atom_indices = [3, 1, 6, 5, 4, 0, 2]

    # Both exports select PDB rows 3, 1, 5, 4, 0, 2 in that order.
    return pockets_for_frame(
        frame="frame-07",
        probs=[0.9, 0.6, 0.9, 0.7, 0.8, 0.7],
        atom_indices=atom_indices,
        surf_mask=[True, True, False, True, True, True, True],
        mol2_coords=mol2,
        pdb_coords=pdb,
        residue_ids=residues,
        eps=1.1,
        min_samples=2,
    )


def main():
    pockets = example()
    if pockets != example(reordered=False):
        raise RuntimeError("Reordering the MOL2 atoms changed the pockets")
    print("Both atom orderings give the same pockets.")
    for p in pockets:
        print(f"{p.frame}/{p.pocket_id}  rows={p.score_rows}  "
              f"residues={','.join(p.residue_ids)}  "
              f"mean score={p.mean_probability:.2f}")


if __name__ == "__main__":
    main()
