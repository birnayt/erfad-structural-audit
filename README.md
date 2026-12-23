# Structural, Evolutionary, and Secretome Audit of Human ERFAD (`FOXRED2`) and ERp90 (`TXNDC16`) as a Candidate Tryptophan 6-Brominase

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25575661.svg)](https://doi.org/10.5281/zenodo.25575661)

**Archived release:** [Zenodo (10.5281/zenodo.25575661)](https://doi.org/10.5281/zenodo.25575661).

**Author:** Lucas Farias Rodrigues ([ORCID 0009-0006-5816-4771](https://orcid.org/0009-0006-5816-4771))

An independent 3D structural, comparative evolutionary, transcriptomic, and secretome audit of [Claude Conjecture #292](https://conjectures.claude.com/genome-gazing/292) (*"Human ERFAD, a flavoprotein known for its role in protein degradation, may also brominate tryptophan"*).

This is a focused **structural audit brief and wet-lab experimental guide**, not a biochemical proof. Direct enzymatic reconstitution with purified protein and LC-MS remains necessary to test whether human ERFAD catalyzes tryptophan bromination directly.

## Key Findings

1. **Conserved 3D catalytic fold across 2+ billion years:** AlphaFold v6 human ERFAD (`Q8IWF2`, single rigid domain residues 27 to 623, global pLDDT `87.12`) superposes onto the bacterial tryptophan C5-brominase **DarH** (`A0A166ZN72`, pLDDT `93.00`) across **`454` C-alpha pairs at `1.22 A` RMSD (`TM-score = 0.879`)**. Experimental `FAD` transplanted from `4A9W` fits apo-ERFAD cleanly (median heavy-atom clearance `3.54 A`, only `1/53` atoms `< 2.0 A`).
2. **Brominase-clade catalytic chamber absent in non-halogenating Class B FMOs:** Across `221` Foldseek `AFDB50` structural homologs (`136` eukaryotic `FOXRED2` and `85` mid/bacterial `DarH`-like) versus `80` crystallized non-halogenating Class B FMOs and disulfide reductases (`PDB100`), `14` active-site residues within `8 A` of `FAD-C4a` are strongly enriched (`Fisher p < 1e-12`). Most notably, **`His400`** is conserved in `91.9%` of eukaryotic `FOXRED2` and `82.9%` of bacterial `DarH`-like homologs versus **`0.0%` (`0/72`)** in non-halogenating `PDB100` FMOs, alongside **`Ile79`** (`88.5%` vs `1.2%`), **`Ser80`** (`96.5%` vs `16.2%`), **`Trp99/Asn100`** (`96.5%` vs `11.2%/5.0%`), **`Phe398`** (`91.9%` vs `6.9%`), **`Arg260`** (`97.8%` vs `22.5%`), and **`Glu227`** (`97.7%` vs `47.5%`). Human `FOXRED1` (`Q96CU9`) lacks all of these motifs.
3. **2.6x tighter catalytic chamber and L-tryptophan fit:** Solvent-connected chamber volume within `12 A` of `FAD-C4a` (`1 A` grid, clearance `>= 3.2 A`) is **`155 A^3`** in human ERFAD and **`159 A^3`** in bacterial DarH (`200` vs `201 A^3` at `>= 3.0 A`), compared to `408 to 412 A^3` in canonical non-halogenating FMOs (`4A9W`, `4USR`). In the apo-NADP state, rigid L-tryptophan fits clash-free (`>= 2.80 A`, `60` poses) with **`Trp-C6` (`CH2`) positioned `4.45 A` from `FAD-C4a`**, contacting the `C338 to W341` wall (`W341` is the #1 cavity-lining residue).
4. **3D structural mechanisms of human 6-bromotryptophan GWAS variants and two unannotated ER disulfides:**
   - **`FOXRED2` `Ile336Met` (`rs146608926`, `P = 1e-16`):** Buried dual linchpin (`24` C-alpha neighbors, pLDDT `98.3`) packing at `2.78 to 4.13 A` onto the `216-VLIL-GRGNSA-xE227-T228` NADPH/catalytic-glutamate scaffold while anchoring the `C338 to W341` substrate wall. Methionine is strictly excluded (**`0/221 = 0.0%`**) across the ERFAD/OroF/DarH clade despite occurring in **`22/80` (`27.5%`)** of non-halogenating `PDB100` FMOs (`Fisher p = 1.98e-14`).
   - **`FOXRED2` `Val177Ile` (`rs9610522`):** Packs at `2.94 A` against an **unannotated ER-lumenal disulfide bond `Cys34-Cys175` (`2.03 A`)** locking the FAD Rossmann motif `G37-G42`. A second unannotated disulfide (**`Cys601-Cys615`, `2.05 A`**) stabilizes the ordered metazoan C-terminal cap (`480 to 623`, absent in bacterial DarH).
   - **`TXNDC16` (ERp90) `Ala180Gly/Asp` (`rs117463339`) and `Thr186Ser/Pro` (`rs141268117`):** Located `9.37 A` apart in Domain 1 (`IPR057642`, residues `131 to 250`, locked by `100%`-conserved `Cys216-Cys226`). `Ala180` is `95.0%` conserved and buried (`24` neighbors), whereas `Thr186` is surface-exposed (`15%` conserved).
5. **Metazoan co-evolution, GTEx v8 co-expression, and human N-terminal Trp secretome:** `TXNDC16` (`681/681`, `100.0%`) and `FOXRED2` (`608/622`, `97.7%`) are metazoan-restricted in UniProtKB and co-expressed across `54` GTEx v8 human tissues (`Pearson r = +0.556`, `log1p r = +0.634`, `Spearman rho = +0.506`), peaking in brain/hypothalamus and pituitary rather than whole blood (`0.39/1.11 TPM`). Across all `3,616` reviewed human signal-peptide proteins, only `49` expose a mature N-terminal `W` after signal cleavage (`5` ER-resident including `PRDX4`), and only **`3` cleaved peptide-hormone precursors** do so: **`NPB`** (proven C6-brominated in bovine hypothalamus), its paralog **`NPW`** (`WYK...`, top untested candidate), and **`POMC` (`NPP`)**.
6. **Explicit caveats:** `Lys77` is not universal across brominases (sponge `OroF`, GenBank `PX316405.1` / `YHI42577.1`, carries `Thr72`); bacterial `CzcO`-annotated homologs share the `16`-site chamber motif; and `2GV8` `NADPH` clashes with the closed `I79`/`F398` gate (`0.49 to 0.81 A`), implying conformational gate opening or a ping-pong cycle.

## Practical Value for Wet-Lab Validation

Attempting to express human ERFAD alone in reducing *E. coli* cytoplasm risks false-negative misfolding because of its two ER-lumenal disulfides (`Cys34-Cys175`, `Cys601-Cys615`), N-glycosylation (`N143`), and obligate metazoan co-evolution with ERp90 (`TXNDC16`). Expressing secreted/ER-lumenal **ERFAD + ERp90** in mammalian or oxidizing expression hosts and testing the rational mutant panel (**`H400A`, `E227Q`, `R260A`, `W341F`, `I336M`, `C34S/C175S`**, plus **`ERp90 A180D`**) against free L-tryptophan, **`NPB`**, **`NPW`**, and **`POMC/NPP`** with catalase/taurine controls directly resolves whether human ERFAD is a true tryptophan 6-brominase.

## Repository Contents

- [`MANUSCRIPT.md`](MANUSCRIPT.md) and [`MANUSCRIPT.pdf`](MANUSCRIPT.pdf): Complete technical audit brief with methods, tables, caveats, and wet-lab blueprint.
- [`figures/`](figures/): Publication-grade PNG and vector PDF figures (`fig1_active_site_conservation`, `fig2_mechanism_variants_gtex`).
- [`data/active_site_conservation.csv`](data/active_site_conservation.csv): Per-residue Foldseek structural conservation and two-sided Fisher exact p-values (`AFDB50` vs `PDB100`).
- [`data/human_nterm_trp_secretome.csv`](data/human_nterm_trp_secretome.csv): Complete list of `49` reviewed human signal-peptide proteins exposing mature N-terminal `W`.
- [`data/gtex_v8_expression.json`](data/gtex_v8_expression.json): GTEx v8 54-tissue median TPM expression for `FOXRED2`, `TXNDC16`, and comparator genes.
- [`data/structural_audit_summary.json`](data/structural_audit_summary.json): Machine-readable summary of all verified structural, docking, and phylogenetic metrics.
- [`scripts/make_figures.py`](scripts/make_figures.py) and [`scripts/verify_numbers.py`](scripts/verify_numbers.py): Reproducible figure generation and programmatic verification scripts.

## Quick Verification

```bash
pip install -r requirements.txt
python3 scripts/verify_numbers.py
python3 scripts/make_figures.py
```

## License

Code and scripts are released under the **MIT License**; manuscript, figures, and curated tables are released under **CC BY 4.0** (see [`LICENSE`](LICENSE)). Upstream database records retain their original terms (AlphaFold DB, UniProt, InterPro, Foldseek, RCSB PDB, Human Protein Atlas, GTEx, NCBI GenBank).
