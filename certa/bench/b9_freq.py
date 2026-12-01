#!/usr/bin/env python3
"""B9 exploration: population haplotype-frequency priors for the copy-level EM.

The B5 EM (b5_em.py) initializes copy weights UNIFORM and learns them from the
sample (frequentist M-step). A population-frequency prior replaces this with a
Dirichlet regularizer toward known population haplotype frequencies f_i:

    weights_i  =  (n_i + alpha * f_i) / (N + alpha)

where n_i is the expected read count assigned to copy i. This is Bayesian EM.

What it can and cannot do (the Limit-6 ceiling):
  * For a read whose likelihood is INFORMATIVE (spans diagnostic sites), the
    posterior is dominated by the likelihood; the prior barely changes the call.
  * For a read whose likelihood is FLAT across copies (identical across copies —
    the fundamentally ambiguous class), the posterior equals the prior. A
    frequency prior then makes the Bayes-optimal MAP guess (the most frequent
    copy), raising expected accuracy from ~1/K (uniform) to f_max. It adds NO
    information: f_max is the Bayes-optimal bound, so the identifiability ceiling
    is NOT broken — the prior only realizes the best available guess.

This script implements the frequency-prior EM (scoring identical to b5_em.py) and
a synthetic benchmark that measures the gain and confirms the bound. The real-data
path (load the B5 catalog cache + a population frequency vector per locus, e.g.
from HPRC haplotype copy counts) is the documented follow-up; it needs population
haplotype data not present on the lab hosts.

  python3 b9_freq.py            # synthetic benchmark
"""
import argparse


def em(mmsets, profiles, pen_miss=0.5, pen_extra=0.5, ph_scale=0.5, ph_offset=-2.0,
       em_iters=8, freq_prior=None, alpha=0.0):
    """Copy-level EM (b5_em scoring) with an optional Dirichlet population prior.

    freq_prior: length K+1 probability vector over copies + phantom (sums to 1).
    alpha: prior strength (pseudo-count). alpha=0 -> standard uniform-init EM.
    Returns the (n_reads x K+1) posterior matrix.
    """
    import numpy as np
    K = len(profiles)
    coef = 1 + pen_miss + pen_extra
    lenD = [len(D) for D in profiles]
    if freq_prior is not None:
        fp = np.asarray(freq_prior, dtype=float)
        fp = fp / fp.sum()
        weights = fp.copy()
    else:
        fp = np.ones(K + 1) / (K + 1)
        weights = np.ones(K + 1) / (K + 1)
    assign = np.zeros((len(mmsets), K + 1))
    for it in range(em_iters):
        for ri, mm in enumerate(mmsets):
            scores = np.zeros(K + 1)
            lmm = len(mm)
            for ci in range(K):
                inter = len(mm & profiles[ci])
                scores[ci] = inter * coef - pen_miss * lenD[ci] - pen_extra * lmm
            scores[K] = ph_scale * lmm + ph_offset
            scores = scores - scores.max()
            like = np.exp(scores) * weights
            assign[ri] = like / like.sum()
        n = assign.sum(axis=0)
        weights = (n + alpha * fp) / (n.sum() + alpha)
    return assign


def accuracy(assign, truth):
    import numpy as np
    return float((assign.argmax(axis=1) == np.asarray(truth)).mean())


def benchmark(n=3000, seed=7):
    import numpy as np
    rng = np.random.default_rng(seed)
    print("=== B9 frequency-prior EM: synthetic benchmark ===\n")

    # (1) Fully-ambiguous locus: 3 IDENTICAL copy profiles (the Limit-6 ceiling case).
    #     Population frequencies skewed; the most frequent copy is NOT index 0.
    f = np.array([0.10, 0.20, 0.70, 0.0])  # copies 0,1,2 + phantom
    shared = frozenset(range(100, 110))
    profiles = [shared, shared, shared]
    truth = rng.choice(3, size=n, p=f[:3])
    mmsets = [shared for _ in range(n)]
    a_uni = em(mmsets, profiles, freq_prior=None, alpha=0.0)
    a_freq = em(mmsets, profiles, freq_prior=f, alpha=float(n))
    acc_uni, acc_freq = accuracy(a_uni, truth), accuracy(a_freq, truth)
    emp_fmax = np.bincount(truth, minlength=3).max() / n  # sample's most-frequent class (finite-sample bound)
    print("(1) fully-ambiguous locus (3 identical copies), f = [0.10, 0.20, 0.70]:")
    print(f"    uniform-init EM accuracy   = {acc_uni:.3f}  (MAP tie -> copy 0)")
    print(f"    frequency-prior EM accuracy = {acc_freq:.3f}  (MAP -> most frequent copy 2)")
    print(f"    Bayes-optimal bound: population f_max = {f[:3].max():.3f}, sample f_max = {emp_fmax:.3f}")
    print(f"    gain = {acc_freq - acc_uni:.3f}; ceiling intact (accuracy <= sample f_max): "
          f"{acc_freq <= emp_fmax + 1e-9}\n")

    # (2) Diagnostic locus: 3 DISTINCT profiles; reads match their origin uniquely.
    profiles = [frozenset(range(0, 10)), frozenset(range(100, 110)), frozenset(range(200, 210))]
    truth = rng.choice(3, size=n, p=f[:3])
    mmsets = [profiles[t] for t in truth]
    a_uni = em(mmsets, profiles, freq_prior=None, alpha=0.0)
    a_freq = em(mmsets, profiles, freq_prior=f, alpha=float(n))
    print("(2) diagnostic locus (3 distinct copies), same skewed f:")
    print(f"    uniform-init EM accuracy   = {accuracy(a_uni, truth):.3f}")
    print(f"    frequency-prior EM accuracy = {accuracy(a_freq, truth):.3f}  (prior does not hurt informative reads)\n")

    # (3) Mixed locus: half ambiguous, half diagnostic — gain scales with the ambiguous fraction.
    profiles = [shared, shared, frozenset(range(200, 210))]
    truth = rng.choice(3, size=n, p=f[:3])
    mmsets = []
    for t in truth:
        if t == 2:
            mmsets.append(profiles[2])
        else:
            mmsets.append(shared if rng.random() < 0.5 else profiles[t] | frozenset(range(300, 305)))
    a_uni = em(mmsets, profiles, freq_prior=None, alpha=0.0)
    a_freq = em(mmsets, profiles, freq_prior=f, alpha=float(n))
    print("(3) mixed locus (partial ambiguity):")
    print(f"    uniform-init EM accuracy   = {accuracy(a_uni, truth):.3f}")
    print(f"    frequency-prior EM accuracy = {accuracy(a_freq, truth):.3f}\n")

    print("Verdict: a population-frequency prior realizes the Bayes-optimal MAP guess on")
    print("likelihood-flat (ambiguous) reads, raising expected accuracy toward f_max; it adds")
    print("no information and cannot exceed f_max, so the Limit-6 identifiability ceiling holds.")
    print("Gain is bounded by (f_max - 1/K) x (ambiguous-read fraction) and is largest at shallow")
    print("coverage, where the sample cannot learn reliable weights (the FixItFelix regime).")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    benchmark(a.n, a.seed)


if __name__ == "__main__":
    main()
