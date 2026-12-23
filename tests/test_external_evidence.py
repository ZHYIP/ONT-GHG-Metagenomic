"""validation/external_evidence: sample-size simulation."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "bin"), str(ROOT / "validation" / "scripts")]

import ghg_env_link  # noqa: E402
import spearman_sample_size as sss  # noqa: E402


def test_sample_size_uses_the_pipelines_spearman():
    # by hand: ranks 1 2 3 4 vs 1 2 4 3, sum of d^2 = 2, rho = 1 - 6 * 2 / (4 * 15) = 0.8
    x, y = np.array([[10.0, 20.0, 30.0, 40.0]]), np.array([[1.0, 2.0, 9.0, 5.0]])
    assert sss.spearman_rows(x, y).round(12).tolist() == [0.8]
    # a resample holds tied copies of a sample: same value as bin/ghg_env_link.py on the same draws
    rng = np.random.default_rng(3)
    x, y = rng.standard_normal(9), rng.standard_normal(9)
    draws = rng.integers(0, 9, (25, 9))
    counts = np.array([np.bincount(d, minlength=9) for d in draws])
    fast = sss.resampled_spearman(x, y, counts)
    one_group = pd.Series(["a"] * 9)
    slow = [ghg_env_link.spearman(pd.Series(x[d]), pd.Series(y[d]), one_group) for d in draws]
    assert np.allclose(fast, slow, atol=1e-12)
