# Did the pocket open, or did the whole protein move?

[![Three synthetic views of the same nine residues. Rotating the pocket preserves its 4 angstrom opening. Moving the two sides apart widens it to 8 angstroms.](../figures/pocket-geometry.png)](../figures/pocket-geometry.png)

In a collaboration with Alex Howarth at Transition Bio, I wanted to study transient pockets in molecular dynamics simulations of proteins without bound ligands. His team developed [TETHER](https://openreview.net/forum?id=y0XrjhWUCv), a contrastive model that learns a shared representation of pockets and ligands. In an apo frame, there is no ligand to mark the site or to pass to the model.

I used [GrASP](https://doi.org/10.1021/acs.jcim.3c01698) to identify candidate pockets and added a `forward_p_only()` path to call the pocket encoder independently. The two steps have different jobs. The detector tells us which residues make up a site. An encoder can capture how those residues are arranged, even when the list of residues stays exactly the same.

## Try it on three frames

From the repository root, install the [dependencies](../requirements.txt) and run

```sh
python -m pocket_sample.demo
```

```text
Synthetic pocket | change in pair distances relative to the first frame
reference     9 residues  RMS change 0.000 Å
rigid motion  9 residues  RMS change 0.000 Å
opening       9 residues  RMS change 1.176 Å
```

The [demo](demo.py) uses synthetic coordinates and surface scores. For this example I replaced the trained encoder with a simple calculation that can be checked by hand. Each residue contributes one point, so nine residues give 36 distinct pairs. The vector contains the 3D distance for each pair in a fixed residue order.

The middle frame rotates and translates the whole pocket. Every point moves, yet every pair distance stays the same. In the last frame, residues 10 and 18 on chain A move apart. Their separation increases by 4 Å. The smaller value of 1.176 Å is the root mean square change over **all 36 pairs**, including those that barely move.

These measurements describe the synthetic geometry only. The example runs without either trained model, research trajectories or proprietary results.

## Follow one pocket through the code

1. [`pockets_for_frame`](mapping.py) uses `atom_indices[surf_mask]` to recover each scored atom's MOL2 coordinates. Conversion can renumber residues, so a KD-tree matches the atoms to the original PDB frame. The coordinates must already share a reference frame and use angstroms.
2. DBSCAN groups nearby atoms above the score threshold. Its indices refer to a filtered array. `pos_idx[cl]` restores the original score rows for each pocket. The demo uses a 2.5 Å neighbourhood and two samples for its sparse geometry.
3. [`forward_p_only`](inference.py) gathers the selected residues from each source frame, calls a pocket encoder on the batch and keeps each vector with its frame and pocket ID. This is a standalone adaptation of the interface. The original implementation passed pocket graphs to TETHER. Here the encoder accepts coordinate arrays.
4. [`distance_change`](demo.py) compares frames only when their ordered residue IDs agree. A point on one side of a pocket must correspond to the same point in every frame. This simple descriptor assumes one point per residue and cannot compare arbitrary pockets.

## Checks

The [mapping tests](../tests/test_mapping.py) reproduce an easy mistake. Two chains have residues numbered 7 and 8, and the order of atoms changes between files. The number of scores still looks right. The tests check the chain assignments and original score rows, including when a high-scoring atom lies too far from its neighbours to belong to a pocket.

The [inference tests](../tests/test_pocket_inference.py) check the rigid motion, the opening, the batch order and the handling of missing or mismatched inputs. The [plot](plot_demo.py) uses the same frames and encoder as the command-line demo.

```sh
python -m unittest discover -s tests -v
python -m pocket_sample.plot_demo
```
