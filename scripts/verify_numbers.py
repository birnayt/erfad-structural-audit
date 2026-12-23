#!/usr/bin/env python3
"""Verify every headline metric, data table, and formatting constraint in this repository."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data"


def log_comb(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_2x2(a: int, b: int, c: int, d: int) -> float:
    r1, r2 = a + b, c + d
    c1, n = a + c, a + b + c + d
    prob = lambda x: math.exp(log_comb(r1, x) + log_comb(r2, c1 - x) - log_comb(n, c1))
    p0 = prob(a)
    return min(1.0, sum(prob(x) for x in range(max(0, c1 - r2), min(r1, c1) + 1) if prob(x) <= p0 + 1e-12))


def main() -> int:
    errors: list[str] = []

    def check(cond: bool, msg: str) -> None:
        if not cond:
            errors.append(msg)

    # 1. Active site conservation table
    df = pd.read_csv(DATA / "active_site_conservation.csv").set_index("pos")
    check(abs(df.loc[400, "euk_wt_pct"] - 91.9) < 0.05, "H400 euk_wt_pct mismatch")
    check(abs(df.loc[400, "mid_wt_pct"] - 82.9) < 0.05, "H400 mid_wt_pct mismatch")
    check(abs(df.loc[400, "pdb_wt_pct"] - 0.0) < 0.05, "H400 pdb_wt_pct mismatch")
    check(abs(df.loc[79, "euk_wt_pct"] - 88.5) < 0.05, "I79 euk_wt_pct mismatch")
    check(abs(df.loc[79, "pdb_wt_pct"] - 1.2) < 0.05, "I79 pdb_wt_pct mismatch")
    check(abs(df.loc[260, "euk_wt_pct"] - 97.8) < 0.05, "R260 euk_wt_pct mismatch")
    check(abs(df.loc[227, "euk_wt_pct"] - 97.7) < 0.05, "E227 euk_wt_pct mismatch")
    check(int(df.loc[336, "clade_met_cnt"]) == 0, "I336 clade_met_cnt != 0")
    check(int(df.loc[336, "pdb_met_cnt"]) == 22, "I336 pdb_met_cnt != 22")
    p_met = fisher_2x2(0, 221, 22, 58)
    check(abs(p_met - 1.98e-14) / 1.98e-14 < 0.02, f"I336 Met Fisher p mismatch: {p_met:.3e}")

    # 2. GTEx v8 54-tissue co-expression
    gtex = json.loads((DATA / "gtex_v8_expression.json").read_text())
    by_g: dict[str, dict[str, float]] = {}
    for row in gtex:
        by_g.setdefault(row["geneSymbol"], {})[row["tissueSiteDetailId"]] = float(row["median"])
    tissues = sorted(by_g["FOXRED2"].keys())
    check(len(tissues) == 54, f"Expected 54 GTEx tissues, got {len(tissues)}")
    vx = np.array([by_g["FOXRED2"][t] for t in tissues])
    vy = np.array([by_g["TXNDC16"][t] for t in tissues])
    r_lin = float(np.corrcoef(vx, vy)[0, 1])
    r_log = float(np.corrcoef(np.log1p(vx), np.log1p(vy))[0, 1])
    rk = lambda a: np.argsort(np.argsort(a))
    rho = float(np.corrcoef(rk(vx), rk(vy))[0, 1])
    check(abs(r_lin - 0.556) < 0.002, f"GTEx Pearson r mismatch: {r_lin:.4f}")
    check(abs(r_log - 0.634) < 0.002, f"GTEx log1p r mismatch: {r_log:.4f}")
    check(abs(rho - 0.506) < 0.002, f"GTEx Spearman rho mismatch: {rho:.4f}")

    # 3. Secretome table
    sec = pd.read_csv(DATA / "human_nterm_trp_secretome.csv")
    check(len(sec) == 49, f"Expected 49 mature N-term W proteins, got {len(sec)}")
    cleaved = sorted(sec[sec["is_cleaved_peptide_at_signal"] == True]["gene"].tolist())
    check(cleaved == ["NPB", "NPW", "POMC"], f"Unexpected cleaved W hormones: {cleaved}")

    # 4. Forbidden dash check across public text files
    bad_tokens = ["-" + "-", "\u2014", "\u2013"]
    for rel in ["README.md", "MANUSCRIPT.md", "CITATION.cff", "LICENSE", "scripts/make_figures.py", "scripts/verify_numbers.py"]:
        p = REPO / rel
        if not p.exists():
            errors.append(f"Missing required file: {rel}")
            continue
        txt = p.read_text()
        for tok in bad_tokens:
            if tok in txt:
                errors.append(f"Forbidden dash {tok!r} found in {rel}")

    # 5. Required figure assets
    for fn in ["fig1_active_site_conservation.png", "fig1_active_site_conservation.pdf", "fig2_mechanism_variants_gtex.png", "fig2_mechanism_variants_gtex.pdf"]:
        check((REPO / "figures" / fn).exists(), f"Missing figure {fn}")

    if errors:
        print("VERIFICATION FAILED:")
        for e in errors:
            print("  -", e)
        return 1
    print(f"ALL CHECKS PASSED: 0 errors, 0 forbidden dashes, GTEx r={r_lin:.3f} (log1p={r_log:.3f}, rho={rho:.3f}), I336 Met Fisher p={p_met:.2e}, 49 secretome hits ({cleaved}).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
