"""Every arm against the PLA15 QM reference, with miel's Orb column beside it.

Reported as the standard three: a correlation, an interval with its resampling
unit, and R squared. Everything else stays in the table.

n = 15, so the interval is wide and that is the finding to read first. The
interaction energies span about 160 kcal/mol, which makes a high correlation easy
to obtain: a scorer that gets the big ones roughly right scores well here whether
or not it could rank a congeneric series. RMSE and bias are reported alongside
because on this benchmark, unlike an affinity ranking, the absolute value is the
quantity the reference actually is.
"""

import argparse, csv, sys
from pathlib import Path

import numpy as np

ARMS = [
    ("orb_energy_kcal_mol",   "miel OrbMol-v2, fake-neutral"),
    ("mace_asis_kcal_mol",    "MACE-OFF23, receptor as supplied"),
    ("mace_cut6_kcal_mol",    "MACE-OFF23, our 6 A cut"),
    ("uma_charged_kcal_mol",  "UMA, real formal charges"),
    ("uma_neutral_kcal_mol",  "UMA, forced neutral"),
    ("random_control",        "control"),
]
N_BOOT = 10000


def rank(xs):
    o = sorted(range(len(xs)), key=lambda i: xs[i]); out = [0.0]*len(xs); i = 0
    while i < len(o):
        j = i
        while j+1 < len(o) and xs[o[j+1]] == xs[o[i]]:
            j += 1
        for k in range(i, j+1):
            out[o[k]] = (i+j)/2.0 + 1.0
        i = j+1
    return out


def pearson(x, y):
    a = np.asarray(x, float) - np.mean(x); b = np.asarray(y, float) - np.mean(y)
    d = float(np.sqrt((a@a)*(b@b)))
    return float(a@b/d) if d > 1e-12 else float("nan")


def spearman(x, y):
    return pearson(rank(list(x)), rank(list(y)))


def boot(x, y, fn, seed=0, n=N_BOOT):
    rng = np.random.default_rng(seed); m = len(x); s = []
    for _ in range(n):
        i = rng.integers(0, m, m)
        v = fn([x[k] for k in i], [y[k] for k in i])
        if v == v:
            s.append(v)
    if len(s) < n//2:
        return None
    s.sort()
    return float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))


def perm_p(x, y, fn, seed=0, n=10000):
    """Exact-ish permutation p: how often does a shuffle beat the observed?

    Used rather than a table lookup because n = 15 and the energies are not
    normal; a parametric p on fifteen points assumes more than the data carries.
    """
    obs = abs(fn(x, y)); rng = np.random.default_rng(seed); yy = list(y); c = 0
    for _ in range(n):
        rng.shuffle(yy)
        if abs(fn(x, yy)) >= obs:
            c += 1
    return (c + 1) / (n + 1)


def selftest() -> int:
    ok = True
    rng = np.random.default_rng(0); n = 60
    x = list(rng.normal(0, 1, n)); y = [v*2 + 0.01 for v in x]
    r = spearman(x, y); p = perm_p(x, y, spearman, n=2000)
    print(f"  monotone pair            rho {r:+.3f}  p {p:.4f}  (rho ~ 1, p small)")
    if r < 0.99 or p > 0.01:
        print("    FAIL"); ok = False
    y = list(rng.normal(0, 1, n))
    r = spearman(x, y); p = perm_p(x, y, spearman, n=2000)
    print(f"  independent pair         rho {r:+.3f}  p {p:.4f}  (p must NOT be small)")
    if p < 0.05:
        print("    FAIL"); ok = False
    ci = boot(x, y, spearman, n=2000)
    print(f"  its interval             [{ci[0]:+.3f}, {ci[1]:+.3f}]  (must contain 0)")
    if not (ci[0] <= 0 <= ci[1]):
        print("    FAIL"); ok = False
    print("selftest PASS" if ok else "selftest FAIL")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scored"); ap.add_argument("--arms"); ap.add_argument("--report")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()

    lines = []
    def say(s):
        print(s); lines.append(s)

    rows = list(csv.DictReader(open(a.scored, newline="")))
    ref = [float(r["reference_energy_kcal_mol"]) for r in rows]
    say(f"{len(rows)} PLA15 systems. Reference spans {min(ref):.0f} to {max(ref):.0f} "
        f"kcal/mol, a range of {max(ref)-min(ref):.0f}.")
    say("Resampling unit is the system, and there are only 15, so every interval "
        "below is wide by construction.")
    say("")
    say(f"{'arm':34} {'rho':>6} {'95% CI':>18} {'p':>8} {'r^2':>6} "
        f"{'R2_cod':>7} {'RMSE':>7} {'bias':>7}")
    say("  r^2 is Pearson squared; R2_cod is 1 - SSres/SStot, which is what miel "
        "reports and which penalises the bias.")

    out = []
    for col, what in ARMS:
        v = [(float(r[col]), float(r["reference_energy_kcal_mol"]))
             for r in rows if r.get(col) not in ("", None)]
        if len(v) < 5:
            say(f"{what:34} {'too few rows':>6}"); continue
        x = [p[0] for p in v]; y = [p[1] for p in v]
        rho = spearman(x, y); ci = boot(x, y, spearman); p = perm_p(x, y, spearman)
        # TWO R squareds, because they are different quantities and miel reports
        # the second. Pearson squared ignores a systematic offset; the
        # coefficient of determination penalises it. On their Orb column they
        # differ by 0.09 and the gap is the -17.3 kcal/mol bias.
        # tests/test_miel_published.py pins both against their published values.
        r2 = pearson(x, y) ** 2
        yy = np.asarray(y, float); xx = np.asarray(x, float)
        r2_cod = float(1 - ((yy - xx) ** 2).sum() / ((yy - yy.mean()) ** 2).sum()) \
            if col != "random_control" else float("nan")
        # RMSE and bias are meaningless for the control, which is not an energy
        if col == "random_control":
            rmse = bias = float("nan")
        else:
            d = np.array(x) - np.array(y)
            rmse = float(np.sqrt((d**2).mean())); bias = float(d.mean())
        say(f"{what:34} {rho:>+6.3f} {f'[{ci[0]:+.2f}, {ci[1]:+.2f}]':>18} "
            f"{p:>8.4f} {r2:>6.3f} {r2_cod:>7.3f} {rmse:>7.1f} {bias:>+7.1f}")
        out.append({"arm": col, "what": what, "n": len(v), "spearman": rho,
                    "ci_lo": ci[0], "ci_hi": ci[1], "p_perm": p,
                    "r2_pearson_sq": r2, "r2_coeff_determination": r2_cod,
                    "rmse_kcal": rmse, "bias_kcal": bias})

    # ---- the two paired questions ------------------------------------------
    def paired(c1, c2, label, why):
        v = [(float(r[c1]), float(r[c2])) for r in rows
             if r.get(c1) not in ("", None) and r.get(c2) not in ("", None)]
        if len(v) < 5:
            return
        x = [p[0] for p in v]; y = [p[1] for p in v]
        rho = spearman(x, y); ci = boot(x, y, spearman)
        d = np.array(x) - np.array(y)
        say("")
        say(f"{label}: rho {rho:+.3f} [{ci[0]:+.2f}, {ci[1]:+.2f}], "
            f"median difference {np.median(d):+.1f} kcal/mol, "
            f"largest {np.abs(d).max():.1f}")
        say(f"  {why}")
        out.append({"arm": label, "what": why, "n": len(v), "spearman": rho,
                    "ci_lo": ci[0], "ci_hi": ci[1], "p_perm": float("nan"),
                    "r2_pearson_sq": pearson(x, y)**2,
                    "r2_coeff_determination": float("nan"),
                    "rmse_kcal": float("nan"),
                    "bias_kcal": float(np.median(d))})

    paired("uma_charged_kcal_mol", "uma_neutral_kcal_mol",
           "CHARGE: UMA charged against UMA neutral",
           "All 15 systems are charged, so this is the approximation "
           "miel_benchmarking had to make on every one of them.")
    paired("mace_cut6_kcal_mol", "mace_asis_kcal_mol",
           "TRUNCATION: our 6 A cut against the receptor as supplied",
           "These files are already active-site models, so a large difference "
           "here is our pipeline cutting something that mattered.")

    if out:
        with open(a.arms, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
        say(""); say(f"wrote {a.arms}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
