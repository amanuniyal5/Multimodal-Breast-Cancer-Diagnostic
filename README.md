# Which Truth Does the Slide See?

**Auditing and benchmarking H&E foundation models for breast-cancer receptor status when IHC, RNA and protein disagree.**

Course project for *Topics in AI for Healthcare* (IIIT Hyderabad), built on the hospital project
**Kamineni: Multimodal Breast Cancer Diagnostic & Outcome Assistant**. All data are public (TCGA-BRCA); no Kamineni
data were used.

**Team:** Aman Uniyal · Aman Srivastava

| | |
|---|---|
| **Model checkpoints (Google Drive)** | <https://drive.google.com/drive/folders/1Zq8MD4-ml9FzNUWeWBauA5L2fliQMQg9?usp=sharing> |
| Final report | [`docs/FINAL_REPORT.md`](docs/FINAL_REPORT.md) (Word: `docs/FINAL_REPORT.docx`) |
| Final results, claims and tables | [`docs/FINAL_RESULTS.md`](docs/FINAL_RESULTS.md) |
| Detailed results with methods | [`docs/baseline_report.md`](docs/baseline_report.md) |
| Final presentation | [`slides/final_presentation.pptx`](slides/final_presentation.pptx) |
| Poster guide and Q&A | [`docs/POSTER_GUIDE.md`](docs/POSTER_GUIDE.md), [`docs/QA_SHEET.md`](docs/QA_SHEET.md) |
| Application | [`app/`](app/) (*ReceptorCheck*, Streamlit) |

---

## 1. The problem

ER, PR and HER2 status decide breast-cancer treatment. Clinically they are measured by **immunohistochemistry (IHC)**,
which disagrees with RNA- or DNA-level status in 5-17 % of TCGA-BRCA tumours. H&E deep-learning models are trained and
evaluated on whichever label a dataset provides, so it is unclear **which biological truth they actually learn**, and
whether the usual benchmarks measure the right thing.

**Research question.** When IHC, RNA and protein disagree, which one does an H&E foundation-model classifier follow, and
does the answer change between the FFPE diagnostic slide and the frozen slide cut next to the sequenced tissue?

**Extension (after the course feedback).** Turn that audit into an AI benchmark: do we need pathology foundation models
at all, does the encoder or the aggregation (MIL) method matter, what actually improves the model, how reliable are
benchmarks and single predictions, can we explain the predictions, and can it be used in an application?

Novelty type: a **new, stricter evaluation** of existing models (same patients, slides and folds, different reference
standards), plus a benchmark of modelling choices. No new architecture.

## 2. Data

| Data | What we used it for | Link |
|---|---|---|
| TCGA-BRCA (GDC Data Portal) | Cohort, slide inventory, clinical IHC (ER/PR/HER2, % stained, HER2 score, FISH) from the BCR Biotab files | <https://portal.gdc.cancer.gov/projects/TCGA-BRCA> (API: <https://api.gdc.cancer.gov>) |
| cBioPortal, TCGA PanCancer Atlas BRCA | PAM50 subtype, ESR1/PGR/ERBB2 RNA-seq (RSEM), ERBB2 copy number (GISTIC), RPPA protein, 50-gene PAM50 panel | <https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018> |
| NCI Imaging Data Commons (IDC) | Whole-slide images (DICOM) of the frozen TS/BS slides and some DX slides, downloaded from the public bucket | <https://portal.imaging.datacommons.cancer.gov/> (bucket `gs://idc-open-data`) |
| TRACE precomputed features | Patch and slide features of the FFPE diagnostic (DX) slides for 11 encoders | <https://huggingface.co/datasets/IUCompPath/TRACE> |

Cohort: **1,097 patients from 40 hospitals** (tissue-source sites); 1,055 with DX features; 1,515 frozen slides
extracted by us. Label definitions (frozen before the frozen-slide results):

- **IHC labels** from the clinical Biotab; **RNA labels** from a 2-component Gaussian mixture on log2 RSEM (cut-offs
  ESR1 10.17, PGR 8.58, ERBB2 15.14), checked with a prevalence-matched (PGR 6.95) and a confident-only cut-off.
- **HER2_STRICT** (IHC 3+ or FISH+ vs IHC 0/1+ or 2+ FISH−); HER2 amplification = GISTIC 2; protein = mixture on RPPA.
- Scripts: `scripts/fetch_metadata.py`, `scripts/build_labels.py` → `data/metadata/labels_patient.csv`. Details:
  [`docs/DATASET.md`](docs/DATASET.md).

## 3. Models and checkpoints

| Model | Role | Source |
|---|---|---|
| **UNI v1** | Main patch encoder (pre-specified primary model) | <https://huggingface.co/MahmoodLab/UNI> |
| **CONCH v1** | Replication encoder; zero-shot text prompts and concept scores | <https://huggingface.co/MahmoodLab/CONCH> |
| **TITAN** | Slide-level encoder baseline | <https://huggingface.co/MahmoodLab/TITAN> |
| UNI2-h, Prov-GigaPath (patch and slide), H-optimus-0, Hibou-L, CHIEF, CTransPath | 11-encoder benchmark (features from TRACE) | <https://huggingface.co/MahmoodLab/UNI2-h>, <https://huggingface.co/prov-gigapath/prov-gigapath>, <https://huggingface.co/bioptimus/H-optimus-0>, <https://huggingface.co/histai/hibou-L>, <https://github.com/hms-dbmi/CHIEF>, <https://github.com/Xiyue-Wang/TransPath> |
| ResNet-50 (ImageNet) | Non-pathology baseline | <https://huggingface.co/timm/resnet50.tv_in1k> |
| TRIDENT + HEST tissue segmenter | Tissue segmentation and patching of our own slides | <https://github.com/mahmoodlab/TRIDENT>, <https://huggingface.co/MahmoodLab/hest-tissue-seg> |

**Checkpoints folder:** <https://drive.google.com/drive/folders/1Zq8MD4-ml9FzNUWeWBauA5L2fliQMQg9?usp=sharing>. It holds
the pretrained weights the code loaded (UNI v1 snapshot `b55a5ec6`, CONCH v1 snapshot `f9ca9f87`, ResNet-50
`tv_in1k`, the TRIDENT segmenter `deeplabv3_seg_v4.ckpt` and its torchvision backbone). The classification heads
(logistic regression, ABMIL and the other MIL heads) are retrained inside every cross-validation fold and are not saved
as checkpoints; their out-of-fold predictions are committed under `results/`. UNI and CONCH are gated, non-commercial
models: request access on Hugging Face before use.

**Heads and evaluation.** Logistic regression (C = 0.01, class-balanced) on mean-pooled patch features; attention MIL
(ABMIL) on patch bags; for the benchmark also mean + SD / mean + max pooling, kNN, prototypes, CLAM-SB, TransMIL, DSMIL
and ACMIL. Every number uses **site-grouped 5-fold cross-validation** (a patient's hospital is never in training) from one
fixed split file (`data/splits/folds.csv`), 5 seeds (ABMIL 3). Statistics: DeLong (generalised to two labels on the same
patients) and paired bootstrap; patient-level consensus for discordant patients; Holm correction on the three primary
claims; equivalence tests, Bayes factors and McNemar where relevant.

## 4. Results

### Core study (which truth does the slide follow?)

- **ER follows RNA, not IHC.** The RNA-defined ER label is more predictable from H&E than the IHC label in all 5 models
  (ΔAUC +0.02 to +0.06; primary model +0.036, 95 % CI +0.007 to +0.065, Holm p = 0.042).
- **Discordant tumours side with RNA:** 34 : 20 on the FFPE slide (p = 0.076), 39 : 13 on the frozen slide cut next to
  the sequenced tissue (p = 0.0004). Calls follow the PAM50 subtype (Basal → ER−, Luminal A → ER+; HER2-enriched is the
  exception).
- **FFPE vs frozen makes no difference** (interaction 0.000, 95 % CI −0.024 to +0.024, n = 947; equivalent within
  ±0.05 AUC). Two frozen sections of one tumour agree well (ICC 0.87-0.89) but about 1 in 10 calls flips.
- **HER2** follows DNA amplification (42 : 18, p = 0.003); **PR** shows no reliable preference; **HER2-low** is at
  chance from H&E (0.42-0.54) while ERBB2 mRNA alone reaches 0.65-0.69.
- **Hospital leakage is real:** embeddings identify the hospital 82 % of the time, which is why every result is
  site-grouped.

### AI benchmark and improvements

- **Pathology foundation models are needed:** an ImageNet ResNet-50 is 0.11-0.18 AUC below UNI. But none of 11
  pathology encoders beats UNI v1 on ER (ceiling ≈ 0.87 with mean pooling).
- **Slide-level pretraining saves labels:** TITAN with 25 labelled patients matches UNI with about 150.
- **Aggregation is second-order:** CLAM, TransMIL, DSMIL and ACMIL do not beat ABMIL; mean + SD pooling matches ABMIL
  with no training (UNI 0.893 vs 0.891), replicated on CONCH.
- **Better labels beat bigger models:** soft labels from a latent-class (Dawid-Skene) model of IHC, RNA and protein
  improve ER by +0.015 to +0.028 AUC even when scored against IHC; regressing continuous ESR1 mRNA instead of a class
  helps H-optimus-0 (0.869 → 0.904). Fusion, multi-magnification, multi-task, DANN and noise-robust losses do not help.
- **Benchmarks depend on the reference label:** against a latent multi-test truth every model scores 0.03-0.05 AUC
  higher, and the top model of a 17-model leaderboard changes with the label in 57-91 % of bootstraps.
- **Leakage can be removed for free:** per-hospital feature standardisation drops hospital identification from ~96 % to
  below chance without losing AUC; adversarial training (DANN) does not.
- **Reliability:** calibration (ECE 0.094 → 0.048) and conformal prediction reach 90 % coverage overall but not per
  hospital (0.75-0.98); deferring the 20 % least confident cases raises ER accuracy 0.876 → 0.927; FFPE → frozen
  transfer keeps the ranking but breaks calibration (coverage 0.90 → 0.80).
- **Interpretability:** exact per-patch contribution maps of the linear probe; four MIL attention maps agree with them
  (Spearman 0.41-0.50) and 86 % of attention sits on tumour (`results/bench/x5/maps/`).

All numbers, CIs and caveats: [`docs/FINAL_RESULTS.md`](docs/FINAL_RESULTS.md) (claims P1-P3, secondary claims,
extensions E1-E15) and [`docs/baseline_report.md`](docs/baseline_report.md).

## 5. Application: ReceptorCheck

A Streamlit app over out-of-fold, out-of-hospital predictions (research demo, not a medical device). Pages: overview,
model inspector (one patient, 28 models), benchmark (with a live paired-bootstrap head-to-head), training choices,
reliability lab (live calibration, conformal and selective prediction), representations, and a clinical second-reader
view. For ER its retest flag finds IHC/RNA-discordant tumours with precision 0.46 against a 5.5 % base rate; HER2
failed its acceptance checks and is not offered.

```bash
pip install -r app/requirements.txt
python scripts/app_build_cases.py      # case bundles -> app/cases/ (needs data/features/uni_v1_20x_mean.npz)
streamlit run app/receptorcheck.py
```

## 6. Reproducing

Laptop (CPU, about 10 minutes, from the repo root):

```bash
pip install -r requirements.txt        # scikit-learn 1.9.1 is pinned
python scripts/build_labels.py         # -> data/metadata/labels_patient.csv + discordance audit
python scripts/fetch_titan.py          # -> data/features/titan_brca_20x.parquet (not committed)
python scripts/extended_titan.py       # TITAN 1a/1b/1d on the fixed splits -> results/extended_titan.csv
python scripts/sanity_check.py         # sanity checks on the committed result files
python scripts/final_tables.py         # rebuild tables T1-T5 in docs/FINAL_RESULTS.md
```

Patch features, frozen-slide extraction and MIL training need a GPU cluster (we used IIIT Hyderabad's Ada cluster,
RTX 2080 Ti, SLURM jobs in `jobs/`; see [`docs/ADA.md`](docs/ADA.md)). Features, slides and weights are not committed.

### Where every result comes from

| Result | File(s) | Script → job |
|---|---|---|
| Labels, cohort | `data/metadata/labels_patient.csv` | `scripts/fetch_metadata.py`, `scripts/build_labels.py` |
| Fixed site-grouped splits | `data/splits/folds.csv` | `scripts/make_splits.py` |
| TITAN baselines, robustness | `results/baseline_results.csv`, `results/extended_titan.csv`, `results/robustness_mean.csv` | `scripts/baseline_titan.py`, `extended_titan.py`, `robustness_mean.py` → `jobs/rerun_linear.sbatch` |
| DX patch features (UNI, CONCH) | not committed (`data/features/`) | `scripts/build_bags.py` → `jobs/uni_features.sbatch` |
| Mean-pool and ABMIL, 1a/1b/1d | `results/mil_{uni,conch}_v1_20x_fixedsplits*_{summary,oof}` | `scripts/train_mil.py` → `jobs/train_mil.sbatch`, `jobs/rerun_linear.sbatch` |
| DeLong 1a, combined 1b | `results/stats_delong_1a_final.csv`, `results/stats_combined_1b_final.csv` | `scripts/titan_oof.py`, `scripts/stats_delong_1b.py` |
| Discordant-case description | `results/er_discordant_*` | `scripts/describe_discordant.py` |
| Frozen-slide features | not committed (`data/features/frozen_uni_v1/`) | `scripts/make_frozen_manifest.py`, `make_idc_objects.py`, `extract_frozen.py` → `jobs/extract_frozen.sbatch` |
| Extraction equivalence (ours vs TRACE) | `results/equivalence_check.csv` | `scripts/equivalence_check.py` → `jobs/equivalence_check.sbatch` |
| 1c, 1e | `results/frozen_1c*`, `results/frozen_1e*` | `scripts/frozen_1c.py`, `frozen_1e.py` → `jobs/frozen_analysis.sbatch` |
| Attention maps and overlays | `results/attention/`, `results/attention_v2/`, `results/attention_overlay/` | `scripts/attention_maps.py`, `attention_overlay.py` |
| Final tables T1-T5, sanity checks | `docs/FINAL_RESULTS.md`, `results/final_tables.csv` | `scripts/final_tables.py`, `scripts/sanity_check.py` → `jobs/final_tables.sbatch` |
| Extended statistics (TOST, Bayes, McNemar, calibration) | `results/stats_ext_*` | `scripts/stats_extended.py` → `jobs/week3_stats.sbatch` |
| Zero-shot CONCH audit and concepts | `results/conch_zeroshot_*`, `results/conch_concepts_*` | `scripts/conch_zeroshot.py` → `jobs/conch_zeroshot.sbatch` |
| Frozen slides with ABMIL | `results/frozen_abmil_*` | `scripts/frozen_abmil.py` → `jobs/frozen_abmil.sbatch` |
| Benchmark harness, encoder registry | `scripts/bench/`, `configs/encoders.json` | (library) |
| Encoder benchmark, label efficiency, hospital ID | `results/bench/x1/`, `x1_subset/`, `x1_abmil/` | `scripts/trace_means.py`, `bench_encoders.py`, `bench_mil.py` → `jobs/trace_means.sbatch`, `bench_cpu.sbatch`, `x1_abmil_trace.sbatch` |
| Aggregation methods (UNI, CONCH) | `results/bench/x2/` | `scripts/mil_models.py`, `bench_mil.py`, `analyse_x2.py` → `jobs/bench_mil.sbatch` |
| mRNA regression, PAM50 panel | `results/bench/x3/`, `data/metadata/rna_panel.csv` | `scripts/bench_regression.py`, `fetch_rna_panel.py`, `bench_improve.py`, `bench_mil_ext.py --mode regress` |
| Fusion, calibration, multi-task, site standardisation, DANN, noisy labels, multi-magnification | `results/bench/x4/` | `scripts/bench_fusion.py`, `bench_improve.py`, `bench_mil_ext.py`, `analyse_ext.py` |
| Embeddings, CKA, concepts, maps, retrieval | `results/bench/x5/` | `scripts/embeddings.py`, `maps.py` → `jobs/trace_keep.sbatch`, `maps.sbatch` |
| Reliability (ensemble, conformal, selective prediction, MC-dropout) | `results/bench/x6/` | `scripts/bench_reliability.py`; `bench_mil_ext.py --mode reliab` |
| Latent class, IHC auditor, training label, leaderboard, FFPE ↔ frozen transfer | `results/week3/` | `scripts/week3_experiments.py`, `scripts/bench/latent.py`, `scripts/frozen_means.py` |
| ReceptorCheck and its evaluation | `app/`, `app/cases/`, `results/app_eval/` | `scripts/app_build_cases.py`, `app_evaluate.py` |

## 7. Repository layout

```
README.md               this file
docs/
  FINAL_REPORT.md/.docx final report
  FINAL_RESULTS.md      final tables, primary/secondary claims, multiple-testing note
  baseline_report.md    detailed results with methods, sanity checks and interpretation
  POSTER_GUIDE.md       poster explanation and script;  QA_SHEET.md  expected questions
  DATASET.md            dataset study;  PIPELINE_AND_MODELS.md, ADA.md, DESIGN_SPEC.md, PROJECT_PLAN.md
scripts/                all analysis code (scripts/bench/ = shared benchmark harness)
jobs/                   SLURM jobs for the GPU cluster
app/                    ReceptorCheck (Streamlit): AI-lab pages (app/ai_lab/) + clinical view, case bundles
configs/                encoder registry
data/metadata/          small TCGA metadata tables, frozen-slide manifest, IDC slide listing
data/splits/folds.csv   fixed site-grouped folds used by every experiment
results/                result tables, out-of-fold predictions, figures (features are not committed)
poster/                 showcase poster figures
slides/                 presentations (final: slides/final_presentation.pptx)
```

## 8. Limitations and licences

- One public cohort (TCGA-BRCA); small discordant groups (54 ER, 10 ER-low); RNA cut-offs are data-driven, not
  clinically validated; frozen encoders only (no fine-tuning); MIL heads with paper defaults; the latent-class model
  assumes independent test errors; ReceptorCheck is retrospective and research-only.
- TCGA, cBioPortal and IDC data are open access. TRACE features: licence not stated. UNI, CONCH and TITAN weights are
  CC-BY-NC-ND (gated, academic use only). **Never commit features, slides or weights to this repository.**
