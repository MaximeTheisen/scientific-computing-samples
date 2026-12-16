# Scientific computing samples

Two questions from molecular simulation. How much of a cluster pattern survives outside a 2D projection? What can the bulk properties of a vesicle tell us about the polymers inside it?

| Example | Start with | Check |
| --- | --- | --- |
| [Protein conformations](#how-much-separation-survives-the-projection) | [Cluster evaluation](ensemble/evaluation.py) and [pairwise distances](ensemble/distances.py) | [A four-point counterexample](ensemble/demo.py) |
| [Polymer condensates](#what-stabilises-during-equilibration) | [GROMACS diagnostics](martini/plot_xvg.py) and [simulation parameters](martini/equil.mdp) | [Synthetic time series](tests/test_diagnostics.py) |

## Run locally

From the repository root in a fresh Python environment, run

```sh
python -m pip install -r requirements.txt
python -m ensemble.demo
python -m unittest discover -s tests -v
```

The demo and tests run on CPU without simulation files. The code here consists of selected research modules, a small teaching example and tests. The figures come from separate research runs. Their trajectories and simulation environments are outside the scope of this sample.

## How much separation survives the projection?

Two conformations with backbone angles of +179° and −179° are close in angle space. Treating angles as ordinary numbers puts them 358° apart. [Encoding each angle as sine and cosine](ensemble/features.py) preserves that proximity. The optional trajectory reader uses MDTraj.

After clustering, [evaluate_clustering](ensemble/evaluation.py) scores the same labels twice. One silhouette uses the embedding coordinates. The other uses pairwise distances between the original conformations. Higher values indicate better separation in the space being measured.

| Partition of 1,610 frames | Silhouette in 2D | Silhouette in backbone feature space |
| --- | ---: | ---: |
| t-SNE followed by k-means, k = 8 | 0.725 | 0.318 |
| UMAP followed by k-means, k = 8 | 0.567 | 0.163 |

Both projections make the groups appear more distinct. The scores were recomputed from saved labels, embeddings and a common distance matrix. They describe these particular runs. They cannot establish that the groups are kinetically stable states.

[<img src="figures/backbone-dihedrals.png" width="460" alt="Seven views of backbone conformations grouped by k-means, HDBSCAN, k-medoids or VAMPnet">](figures/backbone-dihedrals.png)

**Reading the figure.** The table corresponds to the top row. Each central scatter plot links clusters to representative conformations around the edge. Lower rows show alternative assignments on the same layouts. Colours identify clusters within a panel. Click the image to inspect the full figure.

**Try a limiting case.** The [demo](ensemble/demo.py) groups four corners of a rectangle by column and discards the vertical coordinate. The projected silhouette is 1.000, while the original score is −0.306. The [test](tests/test_projection.py) checks both against distances calculated by hand.

## What stabilises during equilibration?

[<img src="figures/vesicle.png" width="280" alt="Cutaway of a POPC vesicle enclosing red polyaspartate and yellow polylysine chains">](figures/vesicle.png)

The [VMD rendering script](martini/render_movie_prod.tcl) cuts away part of the POPC membrane to reveal 100 polyaspartate chains in red and 100 polylysine chains in yellow. Each chain has 100 residues.

During the last quarter of a 50 ns equilibration run, the mean temperature was 298.1 K, close to the [298.15 K set point](martini/equil.mdp). Stable temperature and density alone cannot establish that polymer rearrangement has stopped.

The [diagnostic plotter](martini/plot_xvg.py) reads GROMACS XVG traces, converts time units, centres moving averages and reports the mean and standard deviation of the final quarter of raw samples. With matching `equil_*.xvg` files in the working directory, run

```sh
python martini/plot_xvg.py --prefix equil --temperature-target 298.15 --pressure-target 1
```

[<img src="figures/uncoated.png" width="650" alt="Six panels showing structural and thermodynamic measurements for an uncoated polymer condensate">](figures/uncoated.png)

**Separate system without a membrane.** The radius of gyration decreases from about 15 to 12 nm over the displayed interval. This illustrates a structural measurement that complements bulk thermodynamic diagnostics. The panels span different time windows.

The polymer setup draws on the Marrink Lab’s [Polyply tutorial on liquid–liquid phase separation](https://github.com/marrink-lab/polyply_regression_tests/blob/main/examples/liquid_liquid_phase_separation/PolyplyTutorial.ipynb).
