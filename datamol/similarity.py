from typing import List
from typing import Optional
from typing import Union
from typing import Any

import functools

import numpy as np
from sklearn.metrics import pairwise_distances_chunked
from scipy.spatial import distance

import datamol as dm


def _braycurtis_to_tanimoto(distances: np.ndarray) -> np.ndarray:
    # For nonnegative counts, B = sum(abs(a-b)) / sum(a+b) gives
    # 1 - sum(min(a,b)) / sum(max(a,b)) = 2B / (1 + B).
    # Two empty fingerprints give 0/0. Keep their Jaccard distance of zero.
    distances[np.isnan(distances)] = 0
    distances /= 1 + distances
    distances *= 2
    return distances


def pdist(
    mols: List[Union[str, dm.Mol]],
    n_jobs: Optional[int] = 1,
    squareform: bool = True,
    **fp_args: Any,
) -> np.ndarray:
    """Compute the pairwise tanimoto distance between the fingerprints of all the
    molecules in the input set.

    For `*-count` fingerprints, use one minus the sum of minima divided by
    the sum of maxima. Two all-zero fingerprints have distance zero.

    Args:
        mols: list of molecules
        n_jobs: Number of jobs for parallelization. Let to 1 for no
            parallelization. Set to -1 to use all available cores.
        squareform: Whether to return in square form (matrix) or in a condensed
            form (1D vector).
        **fp_args: list of args to pass to `to_fp()`.

    Returns:
        dist_mat
    """

    fps = dm.parallelized(
        functools.partial(dm.to_fp, as_array=True, **fp_args),
        mols,
        n_jobs=n_jobs,
    )

    if fp_args.get("fp_type", "").endswith("-count"):
        dist_mat = distance.pdist(np.asarray(fps, dtype=float), metric="braycurtis")
        dist_mat = _braycurtis_to_tanimoto(dist_mat)
    else:
        dist_mat = distance.pdist(np.asarray(fps), metric="jaccard")

    if squareform:
        dist_mat = distance.squareform(dist_mat, force="tomatrix")

    return dist_mat


def cdist(
    mols1: List[Union[str, dm.Mol]],
    mols2: List[Union[str, dm.Mol]],
    n_jobs: Optional[int] = 1,
    distances_chunk: bool = False,
    distances_chunk_memory: int = 1024,
    distances_n_jobs: int = -1,
    **fp_args: Any,
) -> np.ndarray:
    """Compute the tanimoto distance between the fingerprints of each pair of
    molecules of the two collections of inputs.

    For `*-count` fingerprints, use one minus the sum of minima divided by
    the sum of maxima. Two all-zero fingerprints have distance zero.

    Args:
        mols1: list of molecules.
        mols2: list of molecules.
        n_jobs: Number of jobs for fingerprint computation. Let to 1 for no
            parallelization. Set to -1 to use all available cores.
        distances_chunk: Whether to use chunked computation.
        distances_chunk_memory: Memory size in MB to use for chunked computation.
        distances_n_jobs: Number of jobs for parallelization.
        **fp_args: list of args to pass to `to_fp()`.

    Returns:
        distmat
    """

    fps1 = dm.parallelized(
        functools.partial(dm.to_fp, as_array=True, **fp_args),
        mols1,
        n_jobs=n_jobs,
    )

    fps2 = dm.parallelized(
        functools.partial(dm.to_fp, as_array=True, **fp_args),
        mols2,
        n_jobs=n_jobs,
    )

    is_count = fp_args.get("fp_type", "").endswith("-count")
    metric = "braycurtis" if is_count else "jaccard"
    dtype = float if is_count else bool
    fps1_array = np.asarray(fps1, dtype=dtype)
    fps2_array = np.asarray(fps2, dtype=dtype)

    if distances_chunk:
        distances = pairwise_distances_chunked(
            fps1_array,
            fps2_array,
            metric=metric,
            n_jobs=distances_n_jobs,
            working_memory=distances_chunk_memory,
        )
        distances_array = np.vstack(list(distances))
    else:
        distances_array = distance.cdist(fps1_array, fps2_array, metric=metric)

    if is_count:
        distances_array = _braycurtis_to_tanimoto(distances_array)

    return distances_array
