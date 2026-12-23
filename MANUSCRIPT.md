# Independent 3D Structural, Evolutionary, and Secretome Audit of Human ERFAD (`FOXRED2`) and ERp90 (`TXNDC16`) as a Candidate Tryptophan 6-Brominase

**Author:** Lucas Farias Rodrigues ([ORCID 0009-0006-5816-4771](https://orcid.org/0009-0006-5816-4771))
**Correspondence:** `research@birnayt.com`
**Repository:** [github.com/birnayt/erfad-structural-audit](https://github.com/birnayt/erfad-structural-audit)
**Audited Hypothesis:** [Claude Conjecture #292 (v2)](https://conjectures.claude.com/genome-gazing/292)

## Abstract

Human blood contains endogenous 6-bromotryptophan, whose lower circulating concentration predicts chronic kidney disease (CKD) progression, yet no selective human tryptophan brominase has been biochemically demonstrated. Claude Conjecture #292 proposed that the endoplasmic reticulum (ER) flavoprotein ERFAD (`FOXRED2`, UniProt `Q8IWF2`) together with its binding partner ERp90 (`TXNDC16`, UniProt `Q9P2K2`) may catalyze tryptophan bromination, citing human metabolomic GWAS/burden associations, sequence similarity to the sponge pyrrole brominase OroF and bacterial darobactin tryptophan C5-brominase DarH, sea-snail dye-gland RNA enrichment, and germ-free mouse serum persistence. However, the original dossier contained no 3D structural active-site comparison, no structural variant mapping, no cofactor or pocket geometry audit, no phylogenetic co-occurrence analysis of ERFAD and ERp90, and no human proteome screen for candidate N-terminal tryptophan peptide substrates.

Here we report an independent orthogonal audit integrating AlphaFold DB v6 models, Foldseek structural searches (`AFDB50` and `PDB100`), experimental Class B flavin-containing monooxygenase (FMO) crystal structures from RCSB PDB, InterPro domain annotations, Ensembl VEP variant mappings, NCBI GenBank sponge cluster `PX316405.1`, GTEx v8 54-tissue expression, and UniProtKB reviewed human secretome records (`3,616` signal-peptide proteins). Human ERFAD (`27 to 623`, pLDDT `87.12`) and bacterial DarH (`A0A166ZN72`, pLDDT `93.00`) superpose across `454` C-alpha pairs at `1.22 A` RMSD (`TM-score = 0.879`), and experimental `FAD` (`4A9W`) fits apo-ERFAD with minimal clash (`1/53` atoms `< 2.0 A`). Across `221` structural homologs in the ERFAD/OroF/DarH clade versus `80` crystallized non-halogenating `PDB100` Class B FMOs and disulfide reductases, `14` active-site residues within `8 A` of `FAD-C4a` are strongly enriched (`Fisher p < 1e-12`), led by clade-exclusive **`His400`** (`91.9%` eukaryotic / `82.9%` bacterial clade vs **`0.0%` [`0/72`]** in non-halogenating `PDB100` FMOs), **`Ile79`** (`88.5%` vs `1.2%`), **`Ser80`** (`96.5%` vs `16.2%`), **`Trp99/Asn100`** (`96.5%` vs `11.2%/5.0%`), **`Phe398`** (`91.9%` vs `6.9%`), **`Arg260`** (`97.8%` vs `22.5%`), and **`Glu227`** (`97.7%` vs `47.5%`). Both ERFAD (`155 A^3`) and DarH (`159 A^3`) enclose a catalytic chamber `2.6x` tighter than canonical non-halogenating FMOs (`408 to 412 A^3`), accommodating rigid L-tryptophan in the apo-NADP state with `Trp-C6` (`CH2`) `4.45 A` from `FAD-C4a`.

All human 6-bromotryptophan GWAS missense variants map to concrete structural vulnerabilities: `FOXRED2` **`Ile336Met`** (`rs146608926`, CKD burden `P = 1e-16`) disrupts a deeply buried (`24` neighbors, pLDDT `98.3`) bridge packing at `2.78 to 4.13 A` onto the `216-VLIL-GRGNSA-xE227-T228` NADPH/catalytic-glutamate scaffold and anchoring the `C338 to W341` substrate-pocket wall, where methionine is completely excluded across the brominase clade (**`0/221 = 0.0%`**) despite being common (`22/80 = 27.5%`) in non-halogenating FMOs (`Fisher p = 1.98e-14`). `FOXRED2` **`Val177Ile`** (`rs9610522`) packs at `2.94 A` against an unannotated ER-lumenal disulfide **`Cys34-Cys175`** (`2.03 A`) locking the FAD Rossmann motif `G37-G42`, while a second unannotated disulfide (**`Cys601-Cys615`**, `2.05 A`) stabilizes an ordered metazoan C-terminal cap (`480 to 623`) absent in bacterial DarH. In `TXNDC16` (ERp90), `Ala180Gly/Asp` (`rs117463339`, `95.0%` conserved, buried) and `Thr186Ser/Pro` (`rs141268117`, `15.0%` conserved, surface-exposed) lie `9.37 A` apart inside Domain 1 (`131 to 250`). Both `TXNDC16` (`681/681`, `100.0%`) and `FOXRED2` (`608/622`, `97.7%`) are metazoan-restricted and co-expressed across `54` GTEx v8 tissues (`log1p r = +0.634`, `Spearman rho = +0.506`), peaking in brain and endocrine organs. Screening all `3,616` reviewed human signal-peptide proteins identifies `49` mature N-terminal tryptophan proteins and only `3` cleaved peptide-hormone precursors (`NPB`, its paralog `NPW`, and `POMC/NPP`). Crucially, we also document four caveats (`Lys77` is replaced by `Thr72` in sponge OroF; uncharacterized bacterial `CzcO` homologs share the `16`-site motif; rigid `2GV8` `NADPH` clashes with closed `I79`/`F398`; and structural competence cannot substitute for biochemical turnover) and provide a targeted wet-lab mutagenesis and expression blueprint.


## 1. Background and Scope of This Audit

Endogenous 6-bromotryptophan circulates in human blood, and lower serum levels independently predict progression of chronic kidney disease across multi-ethnic cohorts (Tin et al. 2018). Historically, mammalian bromination has been attributed to heme peroxidases such as peroxidasin (`PXDN`), eosinophil peroxidase (`EPX`), and myeloperoxidase (`MPO`) generating diffusible hypobromous acid (`HOBr`) (Cruz et al. 2024), even though mammalian neuropeptide B (`NPB`) purified from bovine hypothalamus carries a regioselective C6-brominated N-terminal tryptophan (Fujii et al. 2002; Tanaka et al. 2003).

In December 2026, Anthropic's Claude Conjectures catalog (Conjecture #292, v2) proposed that human **ERFAD** (*endoplasmic reticulum flavoprotein associated with degradation*, encoded by `FOXRED2`, UniProt `Q8IWF2`; Riemer et al. 2009) and its non-catalytic PDI-family partner **ERp90** (`TXNDC16`, UniProt `Q9P2K2`; Riemer et al. 2011) may constitute a human flavin-dependent tryptophan brominase. That hypothesis combined four lines of evidence: (1) rare protein-altering variants in `FOXRED2` (`-0.77 SD`, `P = 1e-16`, led by `Ile336Met`) and missense variants in `TXNDC16` (`-0.51` to `-1.18 SD`) strongly lower plasma 6-bromotryptophan in German CKD patients (Scherer et al. 2025) and Finnish men (Yin et al. 2022), whereas `PXDN`, `EPX`, and `MPO` show minimal or absent genetic effects; (2) two `PF13738` relatives are biochemically proven brominases: sponge **OroF** (pyrrole dibrominase; Kim et al. 2026) and marine bacterial **DarH** (darobactin tryptophan C5-brominase; Bohringer et al. 2023); (3) both `FOXRED2` (~300x) and `TXNDC16` (~200x) are strongly enriched in the brominated-dye gland of the sea snail *Dicathais orbita*; and (4) serum bromotryptophan persists in germ-free mice.

Because the original dossier performed **no 3D structural modeling, no active-site comparison against crystallized non-halogenating FMOs, no structural mapping of human GWAS variants, no cofactor/pocket geometry audit, and no human proteome substrate scan**, five concrete questions remained open:

1. Does human ERFAD retain the exact 3D catalytic fold and active-site geometry of DarH and OroF, or is it a structurally divergent reductase/pseudoenzyme?
2. Which specific active-site residues distinguish the ERFAD/OroF/DarH clade from canonical non-halogenating Class B FMOs, and is there an invariant catalytic lysine analogous to `Lys79` in `PF04820` halogenases (`RebH`/`PrnA`)?
3. How do the human 6-bromotryptophan GWAS missense variants (`FOXRED2` `Ile336Met`, `Val177Ile`; `TXNDC16` `Ala180Gly/Asp`, `Thr186Ser/Pro`, `Asp564Gly`) act in 3D?
4. Do `FOXRED2` and `TXNDC16` show evolutionary and human tissue co-expression consistent with an obligate metazoan ER complex, and what does ERFAD's ER architecture imply for recombinant protein expression?
5. Which human secreted or ER-resident proteins and cleaved peptide hormones expose an N-terminal tryptophan immediately after signal-peptide cleavage (like bovine `NPB`)?

This brief tests all five questions computationally using public primary structural, genomic, and transcriptomic databases.


## 2. Methods

### 2.1 Structures, Domain Analysis, and Structural Superposition

AlphaFold Protein Structure Database v6 models and Predicted Aligned Error (PAE) matrices were retrieved for human ERFAD (`AF-Q8IWF2-F1-model_v6.cif`, `684 aa`), human ERp90 (`AF-Q9P2K2-F1-model_v6.cif`, `825 aa`), and bacterial DarH (`AF-A0A166ZN72-F1-model_v6.cif`, `505 aa`). Global pLDDT breakdowns and rigid domain boundaries were computed with sliding-window PAE segmentation. Domain architectures and `PF13738` cross-references were retrieved from InterPro.

Experimental crystal structures of `PF13738` and Class B FMO holoenzymes were retrieved from RCSB PDB: `4USR` (*Pseudomonas stutzeri* FMO + `FAD`, `1.83 A`), `4A9W` (*Stenotrophomonas maltophilia* FMO + `FAD`, `2.72 A`), `3D1C` (*Staphylococcus aureus* putative FMO + `FAD`, `2.40 A`), `2GV8` (*Schizosaccharomyces pombe* FMO + `FAD` + `NADPH`, `2.10 A`), `2VQ7` (*Methylophaga* mFMO + `FAD` + `NADP+` + `Cl-`, `2.60 A`), `6XBB` (*Streptomyces sviceus* `SsDesB` + `FAD` + `NADP+`, `2.37 A`), and `2OA1` (`RebH` tryptophan 7-halogenase + `FAD` + `L-Trp` + `Cl-`, `2.15 A`, used for experimental L-tryptophan atomic geometry). Sponge **OroF** (`YHI42577.1`, `g31553`, `621 aa`, explicitly annotated `/note="oroF"`) and its tandem paralog (`YHI42576.1`, `g31552`, `694 aa`) were retrieved directly from NCBI GenBank `PX316405.1` (*Axinella corrugata* `oro` biosynthetic cluster; Lin 2025 / Kim et al. 2026).

Pairwise 3D superpositions were initialized on the conserved N-terminal FAD-binding Rossmann `GxGxx[G/A/S]` motif (`ERFAD G37-G42`, `DarH G11-G16`) and refined via iterative mutual-nearest-neighbor Kabsch alignment (`12.0` to `3.5 A` cutoffs), reporting aligned C-alpha pair counts (`< 4.0 A`), C-alpha RMSD, and length-normalized TM-score. Structural disulfide bonds were identified by exact `SG` to `SG` interatomic distances (`<= 2.2 A` observed; screened up to `5.0 A`).

### 2.2 Structural Homolog Conservation (`Foldseek`) and Exact Statistical Tests

Full 3D structure searches were executed via the Foldseek server against `afdb50` and `pdb100` for `AF-Q8IWF2-F1-model_v6.cif`, `AF-A0A166ZN72-F1-model_v6.cif`, and `AF-Q9P2K2-F1-model_v6.cif`. From the human ERFAD structural alignments, aligned target residues at `33` focal positions (active site within `8.0 A` of transplanted `4A9W` `FAD-C4a`, Rossmann motifs, disulfides, and GWAS sites) were stratified into three non-overlapping cohorts: (1) eukaryotic `FOXRED2` orthologs (`AFDB50`, `seqId >= 35%`, query coverage `>= 60%`, `N = 136`); (2) mid-divergence bacterial and invertebrate `DarH`-like homologs (`AFDB50`, `22% <= seqId < 35%`, `prob >= 0.99`, `alnLength >= 350`, `N = 85`); and (3) crystallized non-halogenating Class B FMOs and disulfide reductases (`PDB100`, `prob >= 0.99`, `alnLength >= 300`, top `80` non-redundant hits). Enrichment of wild-type identity (and strict exclusion of methionine at position `336`) in the combined ERFAD/OroF/DarH clade (`N <= 221`) versus `PDB100` controls (`N <= 80`) was evaluated by exact two-sided Fisher tests. Human `FOXRED1` (`Q96CU9`) served as a negative-control human FAD oxidoreductase.

### 2.3 Catalytic Cavity Volume, Cofactor Fit, and Rigid L-Tryptophan Steric Audit

Using `FAD` coordinates transplanted from `4A9W` (`TM = 0.777` to ERFAD) and native `FAD` in crystal structures, solvent-connected catalytic chamber volumes were measured on a `1.0 A` cubic voxel grid within `12.0 A` of `FAD-C4a` (`C4X`), requiring heavy-atom clearance `>= 3.2 A` (primary) or `>= 3.0 A` (docking grid) and 6-connected BFS reachability from seed voxels within `6.5 A` of `FAD-C4a`. Rigid steric fit of L-tryptophan (experimental heavy-atom coordinates from `2OA1`) was tested across `29,200` (ERFAD) and `26,400` (DarH) center-by-rotation poses (`400` Haar-uniform random rotations per sampled cavity center within `9.5 A` of `FAD-C4a`), measuring minimum heavy-atom clearance and `Trp-C6` (`CH2`) / `Trp-C5` (`CZ3`) distances to `FAD-C4a`. To evaluate ternary-complex compatibility in the closed apo-NADP conformation, `NADPH` (`NDP`) from `2GV8` was transplanted via structural alignment and inspected for atomic overlaps (`< 2.0 A`).

### 2.4 Variant Mapping, Phylogenetic Profiling, GTEx v8 Co-Expression, and Human Secretome Screen

All six human rsIDs cited in Conjecture #292 (`rs146608926`, `rs9610522`, `rs146532334`, `rs117463339`, `rs61744423`, `rs141268117`) were resolved through the Ensembl Variation and VEP REST APIs and mapped onto `AF-Q8IWF2` and `AF-Q9P2K2` with 3D burial (`10 A` C-alpha neighbor count), per-residue pLDDT, local heavy-atom contacts (`<= 4.5 A`), and ortholog conservation. Taxonomic distribution of `FOXRED2` and `TXNDC16` across Metazoa (`taxid 33208`), Bacteria (`2`), Fungi (`4751`), and Plants (`33090`) was queried in UniProtKB. Tissue expression across all `54` human tissues was retrieved from the GTEx Portal v2 API (`gtex_v8` median TPM) for `FOXRED2`, `TXNDC16`, `NPB`, `NPW`, `POMC`, `GAST`, `CHGA`, `PRDX4`, `PXDN`, `MPO`, and `EPX`, alongside Human Protein Atlas (HPA) annotations. Finally, all `3,616` reviewed human UniProtKB proteins containing an annotated `Signal` peptide (`taxonomy_id:9606 AND reviewed:true AND ft_signal:*`) were streamed and screened for an immediate mature N-terminal tryptophan (`W` at `signal_end + 1`) and cleaved mature `PEPTIDE` annotations starting with `W`.


## 3. Results

### 3.1 Human ERFAD and Bacterial Tryptophan Brominase DarH Share a `1.22 A` Core Fold and Two Unannotated ER Disulfides

AlphaFold DB v6 models for human ERFAD (`Q8IWF2`, global pLDDT `87.12`, `74.1%` Very High) and bacterial DarH (`A0A166ZN72`, global pLDDT `93.00`, `85.0%` Very High) each form a single rigid composite domain (`ERFAD 27 to 623`, `597 aa`; `DarH 1 to 442`, `442 aa`), whereas human ERp90 (`Q9P2K2`, global pLDDT `80.81`) folds into two flexibly hinged global domains (`Domain 1: 107 to 309`, covering `IPR057642` second Trx-like domain `131 to 250` and `IPR057645`; `Domain 2: 375 to 735`, covering canonical thioredoxin domain `394 to 493` lacking a `CXXC` motif plus a C-terminal helical domain `496 to 735`).

| Protein (Accession) | Source / Length | Global pLDDT (`% >= 90`) | Rigid Domain Layout | Superposition to Human ERFAD (`Q8IWF2`) |
| - | - | - | - | - |
| **Human ERFAD** (`Q8IWF2`) | AlphaFold DB v6 (`684 aa`) | `87.12` (`74.1%`) | 1 rigid domain (`27 to 623`) | Reference |
| **Bacterial DarH** (`A0A166ZN72`) | AlphaFold DB v6 (`505 aa`) | `93.00` (`85.0%`) | 1 rigid domain (`1 to 442`) | **`454` pairs, `1.22 A` RMSD, `TM = 0.879`** |
| **Human ERp90** (`Q9P2K2`) | AlphaFold DB v6 (`825 aa`) | `80.81` (`52.0%`) | 2 domains (`107 to 309`, `375 to 735`) | Non-CXXC PDI partner |
| **S. maltophilia FMO** (`4A9W`) | Crystal (`2.72 A`, `FAD`) | n/a | Class B FMO (`PF13738`) | `270` pairs, `1.55 A` RMSD, `TM = 0.777` |
| **P. stutzeri FMO** (`4USR`) | Crystal (`1.83 A`, `FAD`) | n/a | Class B FMO (`PF13738`) | `255` pairs, `1.71 A` RMSD, `TM = 0.675` |
| **S. aureus FMO** (`3D1C`) | Crystal (`2.40 A`, `FAD`) | n/a | Class B FMO (`PF13738`) | `216` pairs, `1.99 A` RMSD, `TM = 0.571` |
| **S. pombe FMO** (`2GV8`) | Crystal (`2.10 A`, `FAD+NDP`) | n/a | Class B FMO | `230` pairs, `2.05 A` RMSD, `TM = 0.490` |
| **Methylophaga mFMO** (`2VQ7`) | Crystal (`2.60 A`, `FAD+NAP+Cl`) | n/a | Class B FMO | `185` pairs, `2.28 A` RMSD, `TM = 0.384` |

*Table 1. Structural confidence, domain segmentation, and 3D superposition of bacterial DarH and crystallized Class B FMOs onto human ERFAD (`Q8IWF2`).*

Despite ~32% pairwise sequence identity across more than two billion years of divergence, human ERFAD and bacterial DarH share a virtually identical catalytic core (`454` aligned C-alpha atoms, **`1.22 A` RMSD**, **`TM-score = 0.879`**). Both carry the two canonical Class B FMO dinucleotide-binding Rossmann motifs: FAD-binding `GAGPAG` (`ERFAD 37 to 42`, `DarH 11 to 16`, `OroF 32 to 37 GAGPGG`) and NADPH-binding `G[R/K/H]GNSA` (`ERFAD 220 to 225 GRGNSA`, `DarH 187 to 192 GKGNSA`, `OroF 211 to 216 GRGNAG`, matching human `FMO3 191 to 196 GLGNSG`). Transplanting experimental `FAD` from `4A9W` (`TM = 0.777`) into unmodified apo-ERFAD yields a median minimum heavy-atom distance of `3.54 A` with only `1/53` atoms below `2.0 A` (`min = 1.95 A`), confirming a pre-organized holo-FAD pocket.

Inspecting all cysteine sulfur pairs (`SG` to `SG`) revealed **two unannotated ER-lumenal disulfide bonds in human ERFAD** (UniProt `Q8IWF2` currently lists zero disulfide annotations): **`Cys34-Cys175` (`2.03 A`)**, positioned three residues N-terminal to the FAD Rossmann motif `G37-G42` (conserved in `73.5%` / `86.4%` of eukaryotic `FOXRED2` and present in sponge `OroF` at `C29`, versus `0.0%` / `7.5%` in non-halogenating `PDB100` FMOs), and **`Cys601-Cys615` (`2.05 A`)**, which locks an ordered **metazoan-specific C-terminal cap domain (`480 to 623`, mean pLDDT `91.3`, `83.7%` / `86.7%` conserved)** absent from bacterial DarH (`505 aa`) and immediately preceding the disordered `KEEL` ER-retention tail (`624 to 684`, mean pLDDT `42.1`). Human ERp90 contains three conserved structural disulfides: `Cys84-Cys93` (`2.04 A`, `88.9%` conserved), `Cys216-Cys226` (`2.03 A`, `100.0%` conserved in Domain 1), and `Cys449-Cys456` (`2.03 A`, `96.2%` conserved, annotated in UniProt).

### 3.2 A Conserved Brominase-Clade Catalytic Chamber Absent in Non-Halogenating FMOs

Mapping every residue within `8.0 A` of the catalytic `FAD-C4a` hydroperoxyflavin center across human ERFAD, mouse/zebrafish `Foxred2`, sponge `OroF` (`YHI42577.1`), bacterial `DarH` (`A0A166ZN72`), and `221` Foldseek `AFDB50` homologs versus `80` crystallized non-halogenating Class B FMOs and disulfide reductases (`PDB100`) uncovered a striking **14-residue brominase-clade catalytic chamber** (Table 2; Figure 1A).

| ERFAD Residue | `d(FAD-C4a)` | Sponge `OroF` | Bacterial `DarH` | Euk `FOXRED2` (`N<=136`) | Mid/Bact Clade (`N<=85`) | `PDB100` Non-Hal FMOs (`N<=80`) | Exact Fisher `p` |
| - | - | - | - | - | - | - | - |
| **`H400`** | `7.75 A` | `H383` | `H344` | **`91.9%`** | **`82.9%`** | **`0.0%` (`0/72`)** | `3.66e-13` |
| **`I79`** | `3.40 A` | `I74` | `I53` | **`88.5%`** | **`78.9%`** | **`1.2%`** | `7.01e-13` |
| **`S80`** | `4.58 A` | `S75` | `S54` | **`96.5%`** | **`93.4%`** | `16.2%` | `6.29e-13` |
| **`L78`** | `5.00 A` | `L73` | `L52` | **`95.5%`** | **`92.1%`** | `17.5%` | `9.24e-13` |
| **`F398`** | `5.44 A` | `F381` | `F342` | **`91.9%`** | **`90.2%`** | `6.9%` | `2.84e-13` |
| **`F68` / `F69`** | `7.09 / 5.55 A` | `F63 / Y64` | `F42 / F43` | **`91.9% / 87.5%`** | **`86.8% / 89.5%`** | `3.8% / 3.8%` | `1.5e-12 / 7.0e-13` |
| **`P73`** | `5.92 A` | `P68` | `P47` | **`96.4%`** | **`98.7%`** | `17.5%` | `4.72e-13` |
| **`W99` / `N100`** | `7.64 / 6.77 A` | `W94 / N95` | `W73 / N74` | **`96.5% / 96.5%`** | **`91.0% / 87.2%`** | `11.2% / 5.0%` | `1.2e-12 / 4.8e-13` |
| **`N223` / `E227`** | `7.44 / 7.52 A` | `N214 / E218` | `N190 / E194` | **`97.7% / 97.7%`** | **`94.1% / 97.6%`** | `33.8% / 47.5%` | `4.9e-13 / 8.3e-13` |
| **`R260`** | `6.91 A` | `R251` | `R227` | **`97.8%`** | **`95.3%`** | `22.5%` | `3.61e-13` |
| **`I336` (GWAS)** | `12.1 A` | `L318` | `V282` | **`78.7% I` (`0% M`)** | **`75.3% I` (`0% M`)** | `27.5% I` (**`27.5% M`**) | **`1.98e-14`** (Met) |
| **`K77`** (variable) | `6.54 A` | `T72` | `K51` | `48.2% K` (`19% R, 15% T`) | `32.9% K` | `27.5% K` | `2.78e-02` |

*Table 2. Structural conservation of `FAD-C4a`-proximal residues and `Ile336` across Foldseek `AFDB50` homologs versus crystallized non-halogenating `PDB100` Class B FMOs and disulfide reductases.*

Four structural elements define this chamber: (1) an aromatic-proline roof (`F68-F69-xx-Y72-P73`) and `L78-I79-S80-I81` lid directly over `FAD-C4a` (`I79` at `3.40 A`), where `S80.OG` hydrogen-bonds `N100.ND2` (`3.80 A` in ERFAD, `3.70 A` in DarH) inside an invariant `W99-N100` dipeptide; (2) an invariant positive-negative electrostatic pair (`R260` at `6.91 A`, `E227` at `7.52 A`) suitable for bromide/oxyanion binding and acid-base catalysis; (3) the strictly clade-exclusive **`F398-I399-H400`** wall (`H400` at `91.9%`/`82.9%` versus **`0/72 = 0.0%`** in non-halogenating `PDB100` FMOs), embedded in a `14`-residue conserved segment (`ERFAD 392-RKSAGGFIHGFRYT-405` vs `OroF 375-KKSAGAFIHGFRYT-388`, `12/14` identical); and (4) the `C338-L339-G340-W341` pocket wall (`OroF C320-M321-G322-F323`, `DarH C284-S285-G286-F287`). In contrast, human `FOXRED1` (`Q96CU9`) lacks `LISI`, `WN`, and `F[I/V]H` completely.

Importantly, **`Lys77` is not universally conserved across brominases**: while human ERFAD (`K77`) and bacterial tryptophan brominase DarH (`K51`) share a lysine `6.54 A` from `FAD-C4a`, the biochemically verified sponge pyrrole brominase `OroF` carries **`Thr72`**, and eukaryotic `FOXRED2` homologs span `K` (`48.2%`), `R` (`19%`), `T` (`15%`), and `Q` (`8%`). Unlike classical two-component `PF04820` tryptophan halogenases (`RebH`/`PrnA`), where `Lys79` is invariant for chloramine/bromamine formation, `Lys77` in the `PF13738` clade acts as a variable substrate-tuning site, while `H400`, `R260`, `E227`, `S80-N100`, and `F398` form the invariant core.

![Figure 1: Brominase-clade catalytic chamber conservation, Ile336 methionine exclusion, and cavity confinement](figures/fig1_active_site_conservation.png)

*Figure 1. (A) Per-residue Foldseek structural conservation across eukaryotic `FOXRED2` (`N<=136`), mid/bacterial `DarH`-like (`N<=85`), and non-halogenating `PDB100` Class B FMOs/reductases (`N<=80`). (B) Strict exclusion of methionine at GWAS site `Ile336` (`0/221` vs `22/80`, `Fisher p = 1.98e-14`). (C) Solvent-connected chamber volume within `12 A` of `FAD-C4a` showing `2.6x` tighter confinement in human ERFAD (`155 A^3`) and bacterial DarH (`159 A^3`) relative to canonical non-halogenating FMOs (`408 to 412 A^3`).*

### 3.3 Catalytic Chamber Confinement, Rigid L-Tryptophan Fit, and Closed-State `NADPH` Gate Overlap

Measuring the solvent-connected cavity volume within `12.0 A` of `FAD-C4a` (`1.0 A` grid, heavy-atom clearance `>= 3.2 A`) yielded nearly identical, tightly enclosed pockets in **human ERFAD (`155 A^3`, `max radius 4.93 A`, `14` surface-exit voxels)** and **bacterial DarH (`159 A^3`, `max radius 4.86 A`, `18` exit voxels)**, which are **`2.6x` more confined** than canonical non-halogenating Class B FMOs (`4A9W`: `408 A^3`, `52` exit voxels; `4USR`: `412 A^3`, `48` exit voxels; `2GV8`: `247 A^3`, `32` exit voxels; Figure 1C). Tight chamber confinement matches the molecular volume of an indole/tryptophan ring (`~135 to 165 A^3`) and suppresses unproductive release of `HOBr` or `H2O2` into bulk solvent.

At a `3.0 A` docking clearance grid, ERFAD (`200 A^3`, `33` lining residues, led by **`W341`** with `7` cavity contacts, `L184`, `N223`, `I79`, `S80`, `F398`) and DarH (`201 A^3`, `30` lining residues, led by `N190` and **`F287`**, the structural equivalent of `W341`) both accommodated rigid L-tryptophan without steric clash (`>= 2.80 A` heavy-atom clearance: `60/29,200` poses in ERFAD; `107/26,400` in DarH). In the closest catalytically oriented pose (`>= 2.75 A` clearance), **`Trp-C6` (`CH2`) sat `4.45 A` from `FAD-C4a` in human ERFAD** (`Trp-C5` at `4.90 A`; neighbors `F398`, `I79`, `G257`, `V256`) and **`4.56 A` in DarH** (`Trp-C5` at `5.62 A`), while `Trp-NH2` directly contacted **`G340` (`2.8 A`), `W341` (`4.2 A`), `L339` (`4.4 A`), and `C338` (`4.8 A`)** in ERFAD (`G286`, `S285`, `C284` in DarH).

However, transplanting experimental `NADPH` (`NDP`) from `2GV8` into the unmodified apo-ERFAD model revealed a key mechanistic boundary: while the nicotinamide `C4N` hydride donor aligned `4.23 A` from `FAD N5`, `24/48` `NADPH` atoms overlapped rigid apo-ERFAD atoms `< 2.0 A`, most severely at **`I79` (`0.49 A`)** and **`F398` (`0.81 A`)**. Thus, ERFAD's AlphaFold structure captures a closed apo-NADP conformation; productive `FAD` reduction requires conformational opening of the `I79`/`F398` gate or domain-hinge rotation, followed by either `NADP+` release (ping-pong cycle) or side-pocket repositioning before tryptophan entry.

### 3.4 3D Structural Mechanisms of Human 6-Bromotryptophan GWAS Variants

Resolving all six human rsIDs linked to plasma 6-bromotryptophan in Scherer et al. (2025) and Yin et al. (2022) via Ensembl VEP and mapping them onto `AF-Q8IWF2` and `AF-Q9P2K2` revealed coherent 3D loss-of-function mechanisms (Table 3; Figure 2A).

| Gene (UniProt) | rsID | Protein Change | Ensembl VEP (SIFT / PolyPhen) | 3D Burial (`10 A` C-alpha) / pLDDT | Ortholog Conservation | Structural Mechanism |
| - | - | - | - | - | - | - |
| **`FOXRED2`** (`Q8IWF2`) | `rs146608926` | **`Ile336Met`** | deleterious / probably_damaging | `24` / `98.3` | `96% I/L/V`, **`0/221 Met`** | Dual bridge: packs at `2.78 to 4.13 A` onto `216-VLIL-GRGNSA-xE227-T228` and anchors `C338 to W341` pocket wall. |
| **`FOXRED2`** (`Q8IWF2`) | `rs9610522` | **`Val177Ile`** | tolerated / benign to possibly_damaging (splice region) | `22` / `98.2` | `43% V` (`52% V/I`) | Packs at `2.94 A` against ER disulfide `Cys34-Cys175` locking FAD motif `G37-G42`; also splice-region variant. |
| **`FOXRED2`** (`Q8IWF2`) | `rs146532334` | `5' UTR` (`MAF 1.37%`) | `5_prime_UTR_variant` | n/a | n/a | Regulatory / expression effect. |
| **`TXNDC16`** (`Q9P2K2`) | `rs117463339` | **`Ala180Gly/Asp`** | deleterious / probably_damaging | `24` / `95.8` | **`95.0% A` (`19/20`)** | Deeply buried core of Domain 1 (`131 to 250`, locked by `100%`-conserved `C216-C226`). |
| **`TXNDC16`** (`Q9P2K2`) | `rs141268117` | **`Thr186Ser/Pro`** | tolerated / benign (`MAF 0.12%`) | `12` / `93.9` | `15.0% T` | Surface-exposed (`9.37 A` from `Ala180` on same helix); candidate interface contact or LD proxy. |
| **`TXNDC16`** (`Q9P2K2`) | `rs61744423` | **`Asp564Gly`** | deleterious / possibly_damaging (`MAF 0.90%`) | `13` / `93.3` | `42.3% D` | Exposed C-terminal helical region in Domain 2 (`375 to 735`). |

*Table 3. 3D structural mapping of all six human 6-bromotryptophan-associated variants in `FOXRED2` (ERFAD) and `TXNDC16` (ERp90).*

The strongest single variant in the CKD exome burden test, **`FOXRED2` `Ile336Met` (`rs146608926`, `P = 1e-16`)**, sits `12.1 A` from `FAD` yet occupies a critical dual structural bridge: its beta-branched side chain packs at `2.78 A` (`L219`), `2.82 A` (`L217`), `3.42 A` (`I218`), `3.63 A` (`V216`), and `4.13 A` (`T228`) directly behind the `216-VLIL-GRGNSA-xE227-T228` NADPH/catalytic-glutamate loop while immediately preceding the `338-CLGW-341` substrate-pocket wall (`PYDRVIRCLGWNFDFS` in human ERFAD; `PYDVVLRCMGFKFDFS` in sponge OroF; `TYDHIVNCSGFKCNFD` in bacterial DarH). Strikingly, while non-halogenating `PDB100` FMOs freely tolerate methionine at this position (`22/80 = 27.5%`), **zero of `221` (`0.0%`) structurally aligned ERFAD/OroF/DarH homologs carry methionine** (`Fisher p = 1.98e-14`; Figure 1B).

In `TXNDC16` (ERp90), two of the three independent Finnish missense hits (`Ala180Gly/Asp` and `Thr186Ser/Pro`) cluster **`9.37 A` apart** on the same helix of Domain 1 (`IPR057642`, second Trx-like domain `131 to 250`). `Ala180` is `95.0%` conserved across `TXNDC16` orthologs (`19/20` `Ala`, `0` other amino acids) and deeply buried (`24` neighbors), indicating strong structural destabilization of Domain 1 upon substitution.

![Figure 2: ERFAD/ERp90 domain architecture, disulfides, GWAS variants, and 54-tissue GTEx v8 co-expression](figures/fig2_mechanism_variants_gtex.png)

*Figure 2. (A) Domain organization, unannotated ER disulfide bonds, catalytic motifs, and human 6-bromotryptophan GWAS variants in human ERFAD (`Q8IWF2`) and ERp90 (`Q9P2K2`). (B) GTEx v8 median TPM co-expression of `FOXRED2` and `TXNDC16` across all `54` human tissues (`Pearson r = +0.556`, `log1p r = +0.634`, `Spearman rho = +0.506`).*

### 3.5 Metazoan Co-Evolution, GTEx v8 Co-Expression, and Human N-Terminal Tryptophan Secretome

In UniProtKB, **`TXNDC16` is `100.0%` metazoan-restricted (`681/681`; `0` in bacteria, fungi, or plants)** and **`FOXRED2` is `97.7%` metazoan-restricted (`608/622`; `0` in bacteria, fungi, or plants)**, coinciding with acquisition of the ER signal peptide, the `Cys34-Cys175` disulfide, and the `Cys601-Cys615`-locked C-terminal cap (`480 to 623`) absent in bacterial DarH. Across all `54` human tissues in GTEx v8, `FOXRED2` (`53/54` tissues `>= 1 TPM`, median `7.40 TPM`) and `TXNDC16` (`54/54` tissues `>= 1 TPM`, median `6.16 TPM`) are significantly co-expressed (**`Pearson r = +0.556`**, **`log1p r = +0.634`**, **`Spearman rho = +0.506`**; Figure 2B). Expression peaks in **brain and endocrine/reproductive organs** (Cerebellar Hemisphere `21.68/16.78 TPM`, Frontal Cortex `19.27/7.53`, Ovary `18.18/15.30`, Hypothalamus `10.41/5.44`, Pituitary `7.82/7.91`, Adrenal `9.55/3.00`), stays moderate in Kidney Cortex (`3.11/1.68`), Kidney Medulla (`2.92/2.41`), and Liver (`3.16/1.66`), and is minimal in Whole Blood (`0.39/1.11`), whereas `FOXRED2` shows no correlation with `PXDN` (`r = -0.036`) or `MPO` (`r = -0.145`) (`EPX` is `< 1 TPM` in `51/54` tissues, median `0.20 TPM`).

To answer Conjecture #292 Follow-up Question #2 systematically, we streamed all **`3,616` reviewed human UniProtKB proteins with annotated signal peptides**. Exactly **`49` proteins** (`1.36%`; full table in `data/human_nterm_trp_secretome.csv`) expose a mature N-terminal tryptophan immediately after signal-peptide cleavage (`26` secreted, `5` ER-resident), and **only `3` cleaved peptide-hormone precursors** do so (Table 4).

| Gene | UniProt | Signal Cleavage | Mature N-Terminus | Compartment | Biological Relevance |
| - | - | - | - | - | - |
| **`NPB`** | `Q8NG41` | `1 to 24` | **`W25-YKPAAGHSS...`** | Secreted neuropeptide | **Positive control:** proven C6-brominated at `W1` in bovine hypothalamus (`NPB-23`/`NPB-29`). |
| **`NPW`** | `Q8N729` | `1 to 32` | **`W33-YKHVASPRY...`** | Secreted neuropeptide | **Top untested candidate:** paralogous ligand for GPR7/GPR8 (`NPBWR1/2`) sharing `WYK` N-terminus; co-expressed in Pituitary (`4.36 TPM`) and Liver (`5.96 TPM`, `rho = +0.382`). |
| **`POMC`** | `P01189` | `1 to 26` | **`W27-CLESSQCQD...`** | Secreted hormone (`NPP`) | Pituitary prohormone co-expressed with `FOXRED2` (`7.82 TPM`) and `TXNDC16` (`7.91 TPM`). |
| **`PRDX4`** | `Q13162` | `1 to 37` | **`W38-ETEERPRTR...`** | **ER lumen resident** | Resident ER peroxiredoxin sharing ERFAD/ERp90's exact compartment (plus `DNAJC1`, `SARAF`, `NRROS`, `TMT1A`). |

*Table 4. Top human N-terminal tryptophan substrate candidates from the `3,616`-protein reviewed human signal-peptide secretome (`6` additional internal cleaved peptides begin with `W` after prohormone convertase processing: `GAST` Gastrin-14, `CHGA` WE-14/WA-8, `KNG1` WGHE).*


## 4. Limitations, Skeptical Controls, and Alternative Hypotheses

1. **Bacterial `CzcO`-annotated homologs share the exact `16`-site catalytic signature:** Top bacterial Foldseek hits of DarH (e.g., *Pseudoalteromonas* `A0A2K9JW97`, *Acaryochloris* `A0A969CG34`, *Cylindrospermum* `A0A1Z4QHY1`) carry the identical `FFP[K/R/T]LISWNNER[I/L/V][F/W]FH` motif (`15/16` to `16/16` matches). Two explanations remain open: either a large, unrecognized trans-kingdom family of Class B FMO halogenases exists across bacteria and animals, or this chamber architecture is a broader flavin oxidoreductase scaffold capable of both halogenation and oxygenation/reduction (cf. ERFAD's reductive prodrug activation; Hunter et al. 2014).
2. **`Lys77` is variable rather than obligate:** Replacement of `K77`/`K51` by `Thr72` in proven sponge brominase `OroF` proves that Class B FMO brominases do not universally rely on a `PF04820`-style catalytic lysine.
3. **Closed-state `NADPH` gate overlap and unmodeled ERFAD-ERp90 interface:** Rigid docking of `2GV8` `NADPH` into apo-ERFAD clashes with `I79`/`F398`, and this audit evaluated monomers rather than an experimental or joint multimer holo-complex (`ERFAD + ERp90 + FAD + NADP+ + L-Trp`).
4. **Structural competence does not establish biochemical catalysis:** Direct enzymatic assays remain mandatory to distinguish direct tryptophan C6-bromination from an indirect ER redox/peroxide-relay role.


## 5. Actionable Wet-Lab Validation Blueprint

1. **Expression host warning (avoiding a predictable false negative):** Because human ERFAD contains two conserved ER-lumenal disulfides (`Cys34-Cys175` locking the FAD motif; `Cys601-Cys615` locking the C-terminal cap), an N-glycosylation site (`N143`), and obligate metazoan co-evolution with ERp90 (`TXNDC16`), expressing ERFAD alone in reducing *E. coli* cytoplasm risks misfolding and false-negative assays. Co-express secreted/ER-lumenal **ERFAD (`27 to 680`, lacking `KEEL`) + ERp90 (`TXNDC16`)** in mammalian (`Expi293`) or insect cells (or an oxidizing SHuffle/CyDisCo host as backup), verifying FAD occupancy spectrophotometrically (`375/450 nm`).
2. **Targeted active-site and GWAS mutagenesis panel:** Test **`H400A`** (clade-exclusive `92%` vs `0%` in non-halogenating FMOs), **`E227Q`** (invariant glutamate), **`R260A`** (putative bromide/oxyanion stabilizer), **`W341F`** (human-to-DarH/OroF pocket-wall swap), **`I336M`** (CKD GWAS loss-of-function control), and **`C34S/C175S`** (FAD-proximal disulfide disruption), paired with **`ERp90 A180D`** (`95%`-conserved Domain 1 GWAS hit).
3. **Substrate and mechanistic controls:** Assay `ERFAD +/- ERp90` with `FAD + NADPH + NaBr` (and `NaCl` selectivity control) against (a) free **L-tryptophan** (`6-Br-Trp` vs `5-Br-Trp` authentic standards by LC-MS/MS), (b) synthetic N-terminal **`NPB` (`WYKPAAGH...`)**, **`NPW` (`WYKHVASP...`)**, and **`POMC/NPP` (`WCLESSQC...`)** peptides, and (c) **`+/- catalase` and `+/- taurine` scavengers** to distinguish active-site regioselective bromination from free diffusible `HOBr`/`H2O2`.


## 6. References

1. Riemer J, Appenzeller-Herzog C, Johansson L, et al. A luminal flavoprotein in endoplasmic reticulum-associated degradation. *PNAS* 2009;106(35):14831-14836. DOI: `10.1073/pnas.0900742106`
2. Riemer J, Hansen HG, Appenzeller-Herzog C, Johansson L, Ellgaard L. Identification of the PDI-family member ERp90 as an interaction partner of ERFAD. *PLoS ONE* 2011;6(2):e17037. DOI: `10.1371/journal.pone.0017037`
3. Kim W, Lin Z, et al. An alkaloid biosynthetic gene bundle in animals. *J Am Chem Soc* 2026;148(2):2580-2589. DOI: `10.1021/jacs.5c18350` (GenBank `PX316405.1`)
4. Bohringer N, Kramer JC, de la Cruz M, et al. Genome- and metabolome-guided discovery of marine BamA inhibitors revealed a dedicated darobactin halogenase. *Cell Chem Biol* 2023;30(8):943-952. DOI: `10.1016/j.chembiol.2023.06.011`
5. Tin A, Nadkarni G, Evans AM, et al. Serum 6-bromotryptophan levels identified as a risk factor for CKD progression. *J Am Soc Nephrol* 2018;29(7):1939-1947. DOI: `10.1681/ASN.2017101064`
6. Scherer N, Fawcett KA, et al. Coupling metabolomics and exome sequencing reveals graded effects of rare damaging heterozygous variants on gene function and human traits. *Nat Genet* 2025;57:115-128. PMC: `PMC11735408`
7. Yin X, Chan LS, Bose D, et al. Genome-wide association studies of metabolites in Finnish men identify disease-relevant loci. *Nat Commun* 2022;13:1644. DOI: `10.1038/s41467-022-29143-5`
8. Fujii R, Yoshida H, Fukusumi S, et al. Identification of a neuropeptide modified with bromine as an endogenous ligand for GPR7. *J Biol Chem* 2002;277(37):34010-34016. DOI: `10.1074/jbc.M205883200`
9. Tanaka H, Yoshida T, Miyamoto N, et al. Characterization of a family of endogenous neuropeptide ligands for the G protein-coupled receptors GPR7 and GPR8. *PNAS* 2003;100(10):6251-6256. DOI: `10.1073/pnas.0837789100`
10. Hunter FW, Jaiswal JK, Hurley DG, et al. The flavoprotein FOXRED2 reductively activates nitro-chloromethylbenzindolines and other hypoxia-targeting prodrugs. *Biochem Pharmacol* 2014;89(2):224-235. DOI: `10.1016/j.bcp.2014.03.001`
11. Cruz LC, et al. Identification of tyrosine brominated extracellular matrix proteins in normal and fibrotic lung tissues. *Redox Biol* 2024;71:103102. DOI: `10.1016/j.redox.2024.103102`
12. Jumper J, Evans R, Pritzel A, et al. Highly accurate protein structure prediction with AlphaFold. *Nature* 2021;596:583-589. DOI: `10.1038/s41586-021-03819-2`
13. van Kempen M, Kim SS, Tumescheit C, et al. Fast and accurate protein structure search with Foldseek. *Nat Biotechnol* 2024;42:243-246. DOI: `10.1038/s41587-023-01773-0`
14. Alfieri A, Malito E, Orru R, Fraaije MW, Mattevi A. Revealing the moonlighting role of NADP in the structure of a flavin-containing monooxygenase. *PNAS* 2008;105(18):6572-6577. DOI: `10.1073/pnas.0800859105` (PDB `2VQ7`)
15. Eswaramoorthy S, Bonanno JB, Burley SK, Swaminathan S. Mechanism of action of a flavin-containing monooxygenase. *PNAS* 2006;103(26):9832-9837. DOI: `10.1073/pnas.0602398103` (PDB `2GV8`)
