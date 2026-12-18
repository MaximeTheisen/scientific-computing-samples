# Which residue did GrASP score?

This sample is adapted from preprocessing code I wrote in collaboration with Alex Howarth at Transition Bio. His team's model, [TETHER](https://openreview.net/forum?id=y0XrjhWUCv), learns a shared representation of binding pockets and ligands. To use pockets detected in ligand-free molecular dynamics frames, I needed to recover the original residues from [GrASP](https://doi.org/10.1021/acs.jcim.3c01698) predictions.

GrASP scores surface atoms. The first score can belong to an atom halfway down the original PDB file. Even if the number of scores matches the number of surface atoms, a change in order can put a pocket on the wrong chain.

## One frame, two atom orders

From the repository root, after installing the [dependencies](../requirements.txt), run

```sh
python -m pocket_sample.demo
python -m unittest discover -s tests -p test_mapping.py -v
```

The [demo](demo.py) starts with seven synthetic atoms and six synthetic surface scores. It processes the same frame twice, changing the order of the MOL2 atoms and updating the index array to match. It checks that both runs agree before printing the pockets.

```text
Both atom orderings give the same pockets.
frame-07/0  rows=(1, 4, 5)  residues=7A,8A  mean score=0.70
frame-07/1  rows=(0, 3)  residues=7B,8B  mean score=0.80
```

Here is the complete mapping for the reordered input. Row numbers start at zero. `7B` means residue 7 on chain B.

| Score row | Score | MOL2 row | Original PDB row | Residue | Pocket |
| ---: | ---: | ---: | ---: | --- | --- |
| 0 | 0.9 | 1 | 3 | 7B | 1 |
| 1 | 0.6 | 2 | 1 | 7A | 0 |
| 2 | 0.9 | 3 | 5 | 9B | Noise |
| 3 | 0.7 | 5 | 4 | 8B | 1 |
| 4 | 0.8 | 4 | 0 | 7A | 0 |
| 5 | 0.7 | 6 | 2 | 8A | 0 |

Rows 0 and 2 have the same high score. Only row 0 has another selected atom nearby. Rows 1 and 4 map to two different atoms of the same residue, so the first pocket contains three atoms but only two residues.

## Follow the indices

In [`pockets_for_frame`](mapping.py), `atom_indices[surf_mask]` gives the MOL2 row for each score. MOL2 conversion can renumber residues, so a KD-tree lookup matches coordinates back to the original heavy atoms. After thresholding, DBSCAN groups the selected atoms in space. Its indices refer to the filtered array. The expression `pos_idx[cl]` recovers the original score rows for each group.

The demo uses a 1.1 Å neighbourhood and a minimum of two samples so that each cluster is easy to check by hand. The analysis defaults are 5 Å and five samples. Pockets are ordered by atom count. The mean score describes the selected atoms and gives no estimate of binding affinity.

This excerpt starts after GrASP inference and ends at residue assignment. It assumes coordinates in the same reference frame in angstroms, one-letter chain IDs and no insertion codes. The [tests](../tests/test_mapping.py) cover reordered atoms, duplicate assignments, distance ties and missing matches. A unique nearest match can still be wrong if the structures have moved relative to one another.
