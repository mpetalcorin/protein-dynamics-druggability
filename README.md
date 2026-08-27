# DynAllosteric Discovery

A multi-page Streamlit application for prioritising dynamic, cryptic and allosteric druggable sites by integrating:

- Dyna-1 residue-level μs–ms dynamics probabilities
- Experimental or predicted protein structures
- Molecular-dynamics trajectory features
- P2Rank / fpocket pocket predictions
- Mutation-sensitivity evidence
- Residue-network / allosteric communication features
- Transparent multi-evidence druggability scoring

<img width="1448" height="1086" alt="Protein Dynamics Druggability" src="https://github.com/user-attachments/assets/7879c65a-5e1b-4621-99bd-754f55abc8e6" />

## Scientific intent

The app is a hypothesis-generation and prioritisation platform. It does **not** claim that a high score proves an allosteric site or a druggable pocket. High-ranking regions should be validated using orthogonal computation and experiment.

## What works immediately

The default **Demo mode** is self-contained. It creates a synthetic protein-like residue dataset with realistic-looking spatial, dynamics, pocket and mutation patterns so every dashboard page can be explored without GPU software.

## Optional real-data integrations

1. **Dyna-1**
   - Clone `https://github.com/WaymentSteeleLab/Dyna-1`
   - Create its recommended Python 3.11 environment and download the published model weights.
   - In the app, point `DYNA1_REPO` to the repository.
   - The adapter invokes the repository CLI and can ingest residue-level predictions.

2. **Structure**
   - Upload PDB/mmCIF-derived coordinates as a residue CSV or PDB file.
   - Fetch a PDB structure or AlphaFold DB model from the Structure page when internet access is available.
   - An optional generic `ESMFOLD_ENDPOINT` hook is included for a locally hosted ESMFold-compatible service.

3. **Molecular dynamics**
   - Upload topology + trajectory and install MDAnalysis.
   - The adapter computes Cα RMSF and a simple dynamic-correlation/network representation.
   - For production workflows, run GROMACS/AMBER/OpenMM externally and use this app for analysis and prioritisation.

4. **Pocket detection**
   - Install P2Rank (`prank`) and/or `fpocket`.
   - The app can call the command-line tools and parse their outputs.
   - You can also upload pocket CSV files from other methods.

5. **Mutation analysis**
   - Upload residue/mutation scores from FoldX, Rosetta, ESM-1v/ESM variants, DMS, or experimental mutagenesis.
   - The app treats these as evidence, not ground truth.

## Composite score

Default residue-level score:

`0.30 × dynamics + 0.25 × pocket + 0.20 × MD + 0.15 × mutation + 0.10 × network`

All terms are scaled 0–1. Weights are user-adjustable.

A site-level score aggregates neighbouring residues into candidate regions.

## Install

```bash
cd dynallosteric-discovery
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements.txt
streamlit run app.py
```

For MD trajectory analysis:

```bash
pip install -r requirements-md.txt
```

## Environment variables

```bash
export DYNA1_REPO=/absolute/path/to/Dyna-1
export P2RANK_BIN=prank
export FPOCKET_BIN=fpocket
export ESMFOLD_ENDPOINT=http://localhost:8000/predict
```

## Pages

- **Executive dashboard**: overall prioritisation and evidence concordance.
- **Protein & structure**: sequence/structure intake and 3D viewer.
- **Dynamics**: Dyna-1 and MD evidence.
- **Pocket atlas**: static, persistent and cryptic-site evidence.
- **Mutation lab**: mutation-sensitive dynamic residues.
- **Allosteric network**: residue communication graph.
- **Candidate ranking**: transparent residue/site scoring.
- **Export & reproducibility**: CSV/JSON/HTML-style data exports and run manifest.

## Suggested validation path

1. Dyna-1 predicts a dynamic region.
2. MD or experimental ensembles show conformational heterogeneity.
3. Pocket detection identifies a transient or persistent cavity.
4. Network analysis links it to a functional/orthosteric site.
5. Mutation analysis predicts functional sensitivity without catastrophic global destabilisation.
6. Docking / fragment screening tests ligandability.
7. NMR, HDX-MS, mutagenesis or biochemical assays validate mechanism.

## References

The app deliberately separates software implementation from scientific claims. Use the original publications and documentation for each method before interpreting results in a research programme.
