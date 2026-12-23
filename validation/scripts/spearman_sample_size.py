#!/usr/bin/env python3
"""
How many samples does a Spearman criterion need? Prints the numbers of validation/external_evidence/README.md, section 2.

  interval   two measurements with a known true Spearman; the 95% percentile bootstrap interval that bin/ghg_env_link.py
             reports; how often the result is decisive (agreement: rho >= 0.80 and lower bound >= 0.60;
             disagreement: rho < 0.60 and upper bound < 0.80; thresholds of external_evidence in acceptance_criteria.yaml)
  power      how often a two-sided test at 0.05 finds a true correlation
  ceiling    best Spearman that two unbiased measurements can reach, from the true spread of log10 copies between samples,
             the qPCR error (log10) and the counted copies per sample (Poisson)

Needs numpy only; about 90 s on one core. Seed fixed, so the output is the same every time.
"""
import argparse

import numpy as np


def pairs(rho, n, m, rng):
    """m datasets of n samples from a bivariate normal whose population Spearman is rho."""
    r = 2 * np.sin(np.pi * rho / 6)
    x = rng.standard_normal((m, n))
    return x, r * x + np.sqrt(1 - r * r) * rng.standard_normal((m, n))


def spearman_rows(x, y):
    """Spearman of every row (no ties)."""
    a, b = (v.argsort(1).argsort(1) - (v.shape[1] - 1) / 2 for v in (x, y))
    return (a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1))


def resampled_spearman(x, y, counts):
    """Spearman of one dataset (no ties in x or y) under each resample. counts[b, i] = how often sample i was drawn in b."""
    centred = []
    for v in (x, y):
        order = np.argsort(v)
        c = counts[:, order]
        rank = np.empty(counts.shape)
        rank[:, order] = np.cumsum(c, 1) - (c - 1) / 2          # average rank of the c tied copies
        centred.append(rank - (counts.sum(1, keepdims=True) + 1) / 2)
    a, b = centred
    den = np.sqrt((counts * a * a).sum(1) * (counts * b * b).sum(1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return (counts * a * b).sum(1) / den


def interval_rows(ns, rhos, n_sets, n_boot, rng):
    for n in ns:
        for rho in rhos:
            x, y = pairs(rho, n, n_sets, rng)
            est = spearman_rows(x, y)
            ci = np.array([np.nanpercentile(resampled_spearman(x[i], y[i], rng.multinomial(n, np.full(n, 1 / n), n_boot)),
                                            [2.5, 97.5]) for i in range(n_sets)])
            yield (n, rho, np.median(ci[:, 0]), np.median(ci[:, 1]), ((est >= 0.8) & (ci[:, 0] >= 0.6)).mean(),
                   ((est < 0.6) & (ci[:, 1] < 0.8)).mean())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", type=int, default=600)
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    print("n\ttrue_rho\tci_low_median\tci_high_median\tdecisive_agreement\tdecisive_disagreement")
    for row in interval_rows((8, 12, 15, 20, 25, 30, 40), (0.4, 0.6, 0.8, 0.9), a.sets, a.boot, rng):
        print("%d\t%.1f\t%.2f\t%.2f\t%.2f\t%.2f" % row)

    rhos = (0.3, 0.4, 0.5, 0.6)
    print("\nn\t" + "\t".join(f"power_rho_{r}" for r in rhos))
    for n in (8, 12, 20, 30, 50, 100):
        crit = np.quantile(np.abs(spearman_rows(*pairs(0.0, n, 100 * a.sets, rng))), 0.95)
        print(f"{n}\t" + "\t".join(f"{(spearman_rows(*pairs(r, n, 30 * a.sets, rng)) >= crit).mean():.2f}" for r in rhos))

    print("\ntrue_sd_log10\tqpcr_error_log10\tcopies_counted\tbest_spearman")
    for sd in (0.2, 0.3, 0.4, 0.5, 0.7, 1.0):
        for copies in (3, 10, 30):
            truth = rng.normal(0, sd, (a.sets, 200))
            counted = rng.poisson(copies * 10 ** truth) + 1e-6 * rng.random(truth.shape)   # ties broken at random
            print(f"{sd}\t0.2\t{copies}\t{np.median(spearman_rows(truth + rng.normal(0, 0.2, truth.shape), counted)):.2f}")


if __name__ == "__main__":
    main()
