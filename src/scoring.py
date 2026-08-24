import numpy as np
import pandas as pd

DEFAULT_WEIGHTS = {
    "dyna1": 0.30,
    "pocket": 0.25,
    "md_score": 0.20,
    "mutation": 0.15,
    "network": 0.10,
}

def minmax(s):
    s = pd.to_numeric(s, errors="coerce")
    lo, hi = s.min(), s.max()
    if pd.isna(lo) or pd.isna(hi) or hi == lo:
        return pd.Series(np.zeros(len(s)), index=s.index)
    return (s-lo)/(hi-lo)

def compute_score(df, weights=None):
    weights = weights or DEFAULT_WEIGHTS
    out = df.copy()
    total_w = sum(max(float(v), 0) for v in weights.values()) or 1.0
    score = np.zeros(len(out), dtype=float)
    for col, w in weights.items():
        if col in out:
            vals = pd.to_numeric(out[col], errors="coerce").fillna(0).clip(0,1)
            score += vals.to_numpy() * max(float(w),0)
    out["druggability_score"] = np.clip(score/total_w,0,1)
    out["evidence_count"] = sum((pd.to_numeric(out.get(c,0), errors="coerce").fillna(0) >= .60).astype(int)
                                for c in weights if c in out)
    out["priority"] = pd.cut(
        out["druggability_score"],
        bins=[-1,.35,.55,.72,1.01],
        labels=["Low","Watch","High","Exceptional"]
    )
    return out

def candidate_regions(df, threshold=.60, max_gap=3, min_residues=4):
    d = df.sort_values(["chain","residue"]).copy()
    hits = d[d["druggability_score"] >= threshold].copy()
    regions = []
    if hits.empty:
        return pd.DataFrame(columns=["site","chain","start","end","n_residues","score","dynamics","pocket","md","mutation","network"])
    site_i = 0
    for chain, g in hits.groupby("chain"):
        current = []
        prev = None
        for _, row in g.iterrows():
            r = int(row.residue)
            if prev is None or r-prev <= max_gap:
                current.append(row)
            else:
                if len(current) >= min_residues:
                    site_i += 1
                    regions.append(_summarize(current, site_i, chain))
                current = [row]
            prev = r
        if len(current) >= min_residues:
            site_i += 1
            regions.append(_summarize(current, site_i, chain))
    return pd.DataFrame(regions).sort_values("score", ascending=False) if regions else pd.DataFrame()

def _summarize(rows, i, chain):
    g = pd.DataFrame(rows)
    return {
        "site": f"S{i}",
        "chain": chain,
        "start": int(g.residue.min()),
        "end": int(g.residue.max()),
        "n_residues": len(g),
        "score": g.druggability_score.mean(),
        "dynamics": g.dyna1.mean() if "dyna1" in g else np.nan,
        "pocket": g.pocket.mean() if "pocket" in g else np.nan,
        "md": g.md_score.mean() if "md_score" in g else np.nan,
        "mutation": g.mutation.mean() if "mutation" in g else np.nan,
        "network": g.network.mean() if "network" in g else np.nan,
    }
