import json, hashlib, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import streamlit as st
import plotly.express as px

from src.style import apply_style, hero
from src.demo import make_demo
from src.scoring import compute_score, candidate_regions, DEFAULT_WEIGHTS
from src.plots import residue_track, structure_scatter, evidence_radar, heatmap, correlation
from src.io_utils import parse_pdb_residues, fetch_pdb, fetch_alphafold, call_esmfold
from src.network import residue_network

st.set_page_config(page_title="DynAllosteric Discovery", page_icon="🧬", layout="wide")
apply_style()

if "data" not in st.session_state:
    st.session_state.data = make_demo()
if "pdb_text" not in st.session_state:
    st.session_state.pdb_text = None
if "mode" not in st.session_state:
    st.session_state.mode = "Demo"

with st.sidebar:
    st.markdown("## 🧬 DynAllosteric")
    st.caption("Dynamic & allosteric druggability explorer")
    st.session_state.mode = st.radio("Workspace", ["Demo","Real data"], index=0 if st.session_state.mode=="Demo" else 1)
    if st.session_state.mode == "Demo" and st.button("Reset demo dataset", use_container_width=True):
        st.session_state.data = make_demo()
        st.rerun()
    st.markdown("---")
    page = st.radio("Navigate", [
        "Executive dashboard",
        "Protein & structure",
        "Dynamics",
        "Pocket atlas",
        "Mutation lab",
        "Allosteric network",
        "Candidate ranking",
        "Export & reproducibility",
    ])
    st.markdown("---")
    st.caption("Research-use hypothesis generation, not a validated clinical or regulatory decision system.")

def weights_panel():
    with st.expander("Scoring weights", expanded=False):
        c1,c2,c3,c4,c5 = st.columns(5)
        vals = {}
        vals["dyna1"] = c1.slider("Dynamics",0.0,1.0,.30,.05)
        vals["pocket"] = c2.slider("Pocket",0.0,1.0,.25,.05)
        vals["md_score"] = c3.slider("MD",0.0,1.0,.20,.05)
        vals["mutation"] = c4.slider("Mutation",0.0,1.0,.15,.05)
        vals["network"] = c5.slider("Network",0.0,1.0,.10,.05)
    return vals

weights = weights_panel()
df = compute_score(st.session_state.data, weights)
st.session_state.data = df
regions = candidate_regions(df, threshold=.60)

if page == "Executive dashboard":
    hero("Dynamic druggability command center",
         "Prioritise residues and regions where conformational dynamics, pockets, MD behaviour, mutation sensitivity and allosteric-network evidence converge.",
         ["Dyna-1","MD","P2Rank/fpocket","Mutation","Allostery","3D"])
    c1,c2,c3,c4,c5 = st.columns(5)
    c1.metric("Residues", f"{len(df):,}")
    c2.metric("High-priority residues", int((df.druggability_score>=.60).sum()))
    c3.metric("Candidate regions", len(regions))
    c4.metric("Top score", f"{df.druggability_score.max():.3f}")
    c5.metric("Evidence ≥3", int((df.evidence_count>=3).sum()))

    left,right = st.columns([1.35,1])
    with left:
        st.plotly_chart(structure_scatter(df, "druggability_score", "3D integrated priority map"),
                        use_container_width=True)
    with right:
        st.plotly_chart(heatmap(df), use_container_width=True)
        st.plotly_chart(correlation(df), use_container_width=True)

    st.plotly_chart(residue_track(df, ["dyna1","pocket","md_score","mutation","network"],
                                  "Five evidence streams across the protein"), use_container_width=True)
    if not regions.empty:
        st.subheader("Top candidate regions")
        show = regions.copy()
        for c in ["score","dynamics","pocket","md","mutation","network"]:
            show[c] = show[c].map(lambda x: f"{x:.3f}")
        st.dataframe(show, use_container_width=True, hide_index=True)

elif page == "Protein & structure":
    hero("Protein & structure intake",
         "Start from an experimental structure, AlphaFold model, local ESMFold service, or a residue-level CSV.",
         ["PDB","AlphaFold DB","ESMFold hook","PDB upload"])
    tab1,tab2,tab3,tab4 = st.tabs(["Upload PDB","Fetch PDB","AlphaFold","ESMFold"])
    with tab1:
        f = st.file_uploader("Protein PDB", type=["pdb"])
        if f and st.button("Load uploaded structure"):
            content = f.getvalue()
            base = parse_pdb_residues(content)
            for c in ["dyna1","pocket","md_score","mutation","network","conservation"]:
                base[c] = 0.0
            st.session_state.data = base
            st.session_state.pdb_text = content.decode(errors="ignore")
            st.success(f"Loaded {len(base)} residues.")
            st.rerun()
    with tab2:
        pdbid = st.text_input("PDB ID", "1AKE")
        if st.button("Fetch from RCSB"):
            try:
                content = fetch_pdb(pdbid)
                base = parse_pdb_residues(content)
                for c in ["dyna1","pocket","md_score","mutation","network","conservation"]:
                    base[c] = 0.0
                st.session_state.data, st.session_state.pdb_text = base, content.decode(errors="ignore")
                st.success("Structure loaded.")
                st.rerun()
            except Exception as e:
                st.error(str(e))
    with tab3:
        uid = st.text_input("UniProt accession", "P00533")
        if st.button("Fetch AlphaFold model"):
            try:
                content = fetch_alphafold(uid)
                base = parse_pdb_residues(content)
                for c in ["dyna1","pocket","md_score","mutation","network","conservation"]:
                    base[c] = 0.0
                st.session_state.data, st.session_state.pdb_text = base, content.decode(errors="ignore")
                st.success("AlphaFold model loaded.")
                st.rerun()
            except Exception as e:
                st.error(str(e))
    with tab4:
        seq = st.text_area("Protein sequence", height=150)
        if st.button("Predict with configured ESMFold endpoint"):
            try:
                content = call_esmfold("".join(seq.split()).upper())
                base = parse_pdb_residues(content)
                for c in ["dyna1","pocket","md_score","mutation","network","conservation"]:
                    base[c] = 0.0
                st.session_state.data, st.session_state.pdb_text = base, content.decode(errors="ignore")
                st.success("ESMFold structure loaded.")
                st.rerun()
            except Exception as e:
                st.error(str(e))

    st.plotly_chart(structure_scatter(df, "druggability_score"), use_container_width=True)
    if st.session_state.pdb_text:
        st.caption("Interactive atom-level viewer")
        try:
            from src.pdb_view import show_pdb
            show_pdb(st.session_state.pdb_text)
        except Exception as e:
            st.info(f"3Dmol viewer unavailable: {e}")

elif page == "Dynamics":
    hero("Dynamics laboratory",
         "Combine Dyna-1 μs–ms exchange propensity with trajectory-derived flexibility instead of treating either as a complete description of motion.",
         ["μs–ms exchange","RMSF","Evidence overlay"])
    c1,c2,c3 = st.columns(3)
    c1.metric("Mean Dyna-1", f"{df.dyna1.mean():.3f}")
    c2.metric("Dynamic residues ≥0.6", int((df.dyna1>=.6).sum()))
    c3.metric("Median RMSF", f"{df.md_rmsf.median():.2f} Å" if "md_rmsf" in df else "N/A")
    st.plotly_chart(residue_track(df, ["dyna1","md_score"], "AI dynamics vs trajectory flexibility"),
                    use_container_width=True)
    st.plotly_chart(structure_scatter(df, "dyna1", "Dyna-1-like dynamics map"), use_container_width=True)
    st.subheader("Import real dynamics evidence")
    dyn = st.file_uploader("CSV with residue,dyna1 and/or md_rmsf,md_score", type=["csv"], key="dyn")
    if dyn:
        incoming = pd.read_csv(dyn)
        if "residue" in incoming:
            keys = ["chain","residue"] if "chain" in incoming and "chain" in df else ["residue"]
            keep = keys + [c for c in ["dyna1","md_rmsf","md_score"] if c in incoming]
            base = st.session_state.data.drop(columns=[c for c in keep if c not in keys and c in st.session_state.data])
            st.session_state.data = base.merge(incoming[keep], on=keys, how="left")
            st.success("Dynamics evidence merged.")
            st.rerun()
    with st.expander("Run local Dyna-1 adapter"):
        st.code("export DYNA1_REPO=/path/to/Dyna-1")
        st.write("The project includes `src/adapters.py::run_dyna1`, which calls the official repository CLI in its own environment.")
        st.info("For reproducibility, run Dyna-1 in its recommended environment, then import the residue-level output here.")

elif page == "Pocket atlas":
    hero("Pocket atlas",
         "Find regions where ligandable cavities overlap dynamic residues, a useful signature for transient or cryptic-site hypotheses.",
         ["P2Rank","fpocket","Cryptic pockets","Dynamic overlap"])
    df2 = df.copy()
    df2["dynamic_pocket"] = np.sqrt(df2.dyna1.clip(0,1)*df2.pocket.clip(0,1))
    c1,c2,c3 = st.columns(3)
    c1.metric("Pocket-positive ≥0.6", int((df2.pocket>=.6).sum()))
    c2.metric("Dynamic-pocket overlap ≥0.6", int((df2.dynamic_pocket>=.6).sum()))
    c3.metric("Best overlap", f"{df2.dynamic_pocket.max():.3f}")
    st.plotly_chart(residue_track(df2, ["pocket","dyna1","dynamic_pocket"],
                                  "Pocket × dynamics landscape"), use_container_width=True)
    st.plotly_chart(structure_scatter(df2, "dynamic_pocket", "3D dynamic-pocket overlap"),
                    use_container_width=True)
    pocket_file = st.file_uploader("Import pocket CSV, residue + pocket score", type=["csv"], key="pocket")
    if pocket_file:
        p = pd.read_csv(pocket_file)
        if "residue" in p and "pocket" in p:
            keys = ["chain","residue"] if "chain" in p and "chain" in df else ["residue"]
            base = st.session_state.data.drop(columns=["pocket"], errors="ignore")
            st.session_state.data = base.merge(p[keys+["pocket"]], on=keys, how="left")
            st.success("Pocket evidence merged.")
            st.rerun()
    with st.expander("Local pocket-tool adapters"):
        st.code("export P2RANK_BIN=prank\nexport FPOCKET_BIN=fpocket")
        st.write("`src/adapters.py` contains wrappers for P2Rank and fpocket. P2Rank outputs site centers, residues and calibrated pocket probabilities.")

elif page == "Mutation lab":
    hero("Mutation laboratory",
         "Prioritise mutations that perturb a dynamic/allosteric region, while keeping mutation evidence distinct from pocket and motion evidence.",
         ["DMS/FoldX/Rosetta import","Dynamic sensitivity","Mechanistic hypotheses"])
    dfm = df.copy()
    dfm["dynamic_mutation"] = np.sqrt(dfm.dyna1*dfm.mutation)
    c1,c2 = st.columns([1.2,1])
    with c1:
        fig = px.scatter(dfm, x="dyna1", y="mutation", color="druggability_score",
                         hover_data=["residue","resname","pocket","network"],
                         title="Dynamic propensity vs mutation sensitivity",
                         color_continuous_scale="Turbo", range_color=[0,1])
        fig.update_layout(height=480)
        st.plotly_chart(fig, use_container_width=True)
    with c2:
        top = dfm.nlargest(1,"dynamic_mutation").iloc[0]
        st.plotly_chart(evidence_radar(top), use_container_width=True)
        st.caption(f"Example high-convergence residue: {top.resname} {int(top.residue)}")
    st.plotly_chart(residue_track(dfm, ["mutation","dyna1","network"], "Mutation × dynamics × network"),
                    use_container_width=True)
    mfile = st.file_uploader("Import mutation/conservation CSV", type=["csv"], key="mut")
    if mfile:
        m = pd.read_csv(mfile)
        if "residue" in m:
            keys = ["chain","residue"] if "chain" in m and "chain" in df else ["residue"]
            value_cols = [c for c in ["mutation","conservation"] if c in m]
            base = st.session_state.data.drop(columns=value_cols, errors="ignore")
            st.session_state.data = base.merge(m[keys+value_cols], on=keys, how="left")
            st.success("Mutation evidence merged.")
            st.rerun()

elif page == "Allosteric network":
    hero("Allosteric communication network",
         "Build a residue-contact graph and highlight network-central residues that may transmit conformational information.",
         ["Contact network","Betweenness","Dynamic communication"])
    cutoff = st.slider("Cα contact cutoff, Å", 6.0, 14.0, 10.0, .5)
    G, netdf = residue_network(df, cutoff)
    st.session_state.data["network"] = netdf["network"].values
    df = compute_score(st.session_state.data, weights)
    c1,c2,c3 = st.columns(3)
    c1.metric("Network nodes", G.number_of_nodes())
    c2.metric("Contact edges", G.number_of_edges())
    c3.metric("Top-central residue", int(netdf.loc[netdf.network.idxmax(),"residue"]))
    st.plotly_chart(residue_track(netdf, ["network","dyna1","pocket"], "Network centrality and local evidence"),
                    use_container_width=True)
    st.plotly_chart(structure_scatter(netdf, "network", "3D allosteric-network centrality"),
                    use_container_width=True)

elif page == "Candidate ranking":
    hero("Candidate ranking",
         "Rank residues and contiguous candidate regions using adjustable, inspectable evidence weights.",
         ["Transparent score","Residue ranking","Site ranking"])
    threshold = st.slider("Candidate threshold",0.30,.90,.60,.01)
    ranked = compute_score(df,weights).sort_values("druggability_score",ascending=False)
    regs = candidate_regions(ranked, threshold=threshold)
    l,r = st.columns([1.25,1])
    with l:
        st.subheader("Top residues")
        cols = ["chain","residue","resname","druggability_score","evidence_count",
                "dyna1","pocket","md_score","mutation","network","priority"]
        st.dataframe(ranked[cols].head(50), use_container_width=True, hide_index=True,
                     column_config={"druggability_score":st.column_config.ProgressColumn("Integrated score",min_value=0,max_value=1)})
    with r:
        st.subheader("Top regions")
        if regs.empty:
            st.info("No contiguous region meets the current threshold.")
        else:
            st.dataframe(regs, use_container_width=True, hide_index=True)
            best = regs.iloc[0]
            subset = ranked[(ranked.chain==best.chain)&(ranked.residue.between(best.start,best.end))]
            st.plotly_chart(evidence_radar(subset.mean(numeric_only=True)), use_container_width=True)

elif page == "Export & reproducibility":
    hero("Export & reproducibility",
         "Export residue evidence, candidate sites and a machine-readable run manifest recording scoring assumptions.",
         ["CSV","JSON manifest","Audit-friendly"])
    final = compute_score(df,weights)
    regs = candidate_regions(final,.60)
    manifest = {
        "app":"DynAllosteric Discovery",
        "version":"0.1.0",
        "workspace":st.session_state.mode,
        "n_residues":len(final),
        "weights":weights,
        "candidate_threshold":0.60,
        "columns":list(final.columns),
        "warning":"Hypothesis-generation only. Scores require orthogonal validation."
    }
    st.download_button("Download residue evidence CSV", final.to_csv(index=False).encode(),
                       "dynallosteric_residue_evidence.csv","text/csv",use_container_width=True)
    st.download_button("Download candidate regions CSV", regs.to_csv(index=False).encode(),
                       "dynallosteric_candidate_regions.csv","text/csv",use_container_width=True)
    st.download_button("Download run manifest JSON", json.dumps(manifest,indent=2).encode(),
                       "dynallosteric_manifest.json","application/json",use_container_width=True)
    st.json(manifest)
