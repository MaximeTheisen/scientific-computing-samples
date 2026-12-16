"""Evaluate a fixed partition in the original geometry and in a projection."""

import numpy as np
from sklearn.metrics import (
    silhouette_score, davies_bouldin_score, calinski_harabasz_score,
)


def evaluate_clustering(D, labels, embedding=None):
    """
    Application-agnostic clustering quality metrics.

    Returns dict with silhouette_hd (on D, Appadurai's high-dim score),
    silhouette_ld (on embedding if given), davies_bouldin,
    calinski_harabasz, n_clusters, n_noise, population_entropy
    (1.0 == perfectly balanced; low == a few clusters dominate).
    """
    out = {}
    mask = labels != -1  # ignore HDBSCAN noise in quality metrics
    uniq = np.unique(labels[mask])
    out["n_clusters"] = int(uniq.size)
    out["n_noise"] = int((labels == -1).sum())

    if uniq.size >= 2:
        out["silhouette_hd"] = float(
            silhouette_score(D[np.ix_(mask, mask)], labels[mask],
                             metric="precomputed"))
        if embedding is not None:
            out["silhouette_ld"] = float(
                silhouette_score(embedding[mask], labels[mask]))
            out["dual_product"] = out["silhouette_hd"] * out["silhouette_ld"]
        # DB / CH need a vector space; use embedding if available
        if embedding is not None:
            out["davies_bouldin"] = float(
                davies_bouldin_score(embedding[mask], labels[mask]))
            out["calinski_harabasz"] = float(
                calinski_harabasz_score(embedding[mask], labels[mask]))
    else:
        out["silhouette_hd"] = float("nan")

    # population balance
    counts = np.array([(labels[mask] == c).sum() for c in uniq], float)
    p = counts / counts.sum()
    H = -(p * np.log(p)).sum()
    out["population_entropy"] = float(H / np.log(len(p))) if len(p) > 1 else 0.0
    return out
