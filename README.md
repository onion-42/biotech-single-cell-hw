# Homework: tertiary lymphoid structures (TLS) in single-cell and bulk RNA-seq

Deadline: December 6th 23:59 (Moscow time)
Where to hand in: https://t.me/nadjalukashevich

## What this homework is about

You take one public single-cell RNA-seq dataset through the whole analysis — quality control, normalization, batch correction, clustering, cell-type annotation, differential expression — and use it to answer a biological question: **are the cell types that build tertiary lymphoid structures (TLS) present in bladder tumors, and do they differ from inflamed bladder (cystitis)?** Then you analyse a bulk RNA-seq dataset where every tumor has a TLS label, and compare the two gene lists. Variant B adds two more data types: spatial transcriptomics with a pathologist's TLS annotation, and TCGA with survival.

The homework teaches the pipeline and, equally, how far a result can be trusted: 8 samples, a comparator that is not healthy tissue, a bulk dataset from another organ. The questions ask for these limits.

Write your answers in **Russian or English**, whichever you prefer. The language does not affect the grade.

## What a TLS is

Tertiary lymphoid structures are ectopic lymphoid organs that develop in non-lymphoid tissues at sites of chronic inflammation, including tumors. They exist in different maturation states; the most mature state has a germinal center. TLS presence correlates with clinical benefit in patients with cancer, which is why TLS are
studied as a prognostic and predictive factor (Sautès-Fridman et al. 2019, https://doi.org/10.1038/s41568-019-0144-6).

A TLS is built from several cell types. The notebooks give marker genes for each of them (section 0), copied from two open reviews (Chen et al. 2024, https://doi.org/10.3389/fimmu.2024.1369626; and https://doi.org/10.1038/s41392-024-01947-5):

| Cell type | Role in a TLS (short) |
|---|---|
| B cells, germinal-centre B cells | the B-cell follicle; the germinal centre marks a mature TLS |
| Follicular dendritic cells | the network inside the follicle |
| T follicular helper cells | help B cells in the follicle |
| Mature dendritic cells | present antigen in the T-cell zone |
| Plasma cells | antibody-producing cells that leave the follicle |
| High endothelial venules | vessels through which lymphocytes enter |

Two things follow for the analysis. First, TLS also form in chronic inflammation without a tumour, so cystitis is not a "TLS-free" control. Second, a TLS is a structure in space; dissociated single cells and bulk RNA only show its cell types and genes, not the structure itself.

## What the labels mean

The four datasets carry four **different** kinds of label. Do not treat them as the same thing.

| Dataset                     | Column              | Values                                            | Who made the call, and what it means                                                                                                                                                                                  |
| --------------------------- | ------------------- | ------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Single-cell (bladder)       | `condition`         | `tumor`, `cystitis`                               | the diagnosis of the sample. **There is no TLS label**: you estimate TLS cell types yourself from marker genes                                                                                                        |
| Bulk (pancreas)             | `tls`               | `rich`, `poor`                                    | the authors' call for the whole tumour on an H&E slide (Sawada et al. 2025)                                                                                                                                           |
| Spatial (breast), variant B | `pathologist_label` | `tls`, `aggregate`, `lymphocytes_present`, `none` | a pathologist's label for every Visium spot. `tls` = a tertiary lymphoid structure; `aggregate` = a lymphoid aggregate without a called follicle; `lymphocytes_present` = diffuse lymphocytes; `none` = none of these |
| TCGA, variant B             | `tls_he`            | `positive`, `negative`, empty                     | a pathologist's call for the patient on an H&E slide; empty = no pathologist call for this patient                                                                                                                    |
| прави                       |                     |                                                   |                                                                                                                                                                                                                       |

**The TCGA label in detail.** The source table (project https://github.com/onion-42/tls-spatial-bulk, file `data/bulk/labels_primary.tsv`) grades lymphoid aggregates (LA) on three levels:

| Grade | Meaning | `tls_he` in the homework |
|---|---|---|
| LA0 | lymphoid aggregates only, without high endothelial venules — not a TLS | `negative` |
| LA1 | immature TLS, no germinal centre | `positive` |
| LA2 | mature TLS with a germinal centre | `positive` |

The homework file keeps only `positive` / `negative`, and only calls made by pathologists. Labels predicted by a neural network on the slide images were removed, which is why about half of the LUAD patients have an empty `tls_he`.

**The TCGA label and the RNA-seq describe different pieces of tissue.** The pathologist looked at an H&E section;
the RNA was extracted from another part of the tumour block. TLS are small and unevenly spread, so the section
can contain a TLS that the RNA piece does not, and the other way round. Expect the histological label and the
expression of TLS genes to disagree substantially for many patients. This limits how well any RNA signature
can match `tls_he`, however good the signature is.

## The datasets

| Dataset | What it is about | In the homework |
|---|---|---|
| GEO GSE310802 — Péricart et al. 2026, https://doi.org/10.1158/2326-6066.CIR-26-0104 | scRNA-seq of the human bladder: 5 non-muscle-invasive bladder tumours (T1–T2 stage pT1, T3 pTa, T4–T5 pTis) and 3 cystitis samples (C1–C3). 10x Flex: a probe-based method that works on cells from FFPE blocks; 18 099 genes, no ribosomal genes | core: 3 750 cells per sample, raw counts |
| GEO GSE275766 — Sawada et al. 2025, https://doi.org/10.1038/s41590-025-02259-8 | bulk RNA-seq of pancreatic cancer (PDAC) from archived FFPE tumours, 6 TLS-rich and 6 TLS-poor. Only 26–34 % of the reads could be assigned to transcripts (degraded FFPE RNA) | core: gene-level counts, 12 samples |
| GEO GSE351843 + Zenodo record 18917100 | spatial transcriptomics (10x Visium CytAssist, FFPE) of primary breast cancer with a pathologist's annotation of every spot. **No paper yet** | variant B, module B2: 2 sections, 19 214 spots |
| TCGA (via UCSC Xena) | bulk RNA-seq and overall survival of four cancer types: lung adenocarcinoma (LUAD), basal-like breast cancer (BRCA), clear-cell kidney cancer (KIRC), melanoma (SKCM; mostly metastases) | variant B, module B4: 1 282 patients × 75 genes |

The files are small teaching subsets. For research, use the original records.

## Choose one variant

|                 | Variant A — without AI                                                                                          | Variant B — with AI                                                                       |
| --------------- | --------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------- |
| Notebook        | `hw_tls_core.ipynb`                                                                                             | `hw_tls_ai.ipynb`                                                                         |
| Content         | the core: sections 0–7                                                                                          | the same core + modules B2 (spatial), B4 (TCGA), B3 (own question); any two of the three required    |
| Time budget     | about 3 hours                                                                                                   | about 5 hours                                                                             |
| Code            | you write it yourself                                                                                           | any AI tool                                                                               |
| Written answers | yourself                                                                                                        | yourself or with AI                                                                       |
| You hand in     | the executed notebook                                                                                           | the executed notebook + export of your AI chats + `ai_log.md` (from `ai_log_template.md`) |
| Checked how     | answers go through an AI-text detector; a flagged answer could be asked to be  explained in the direct messages | `ai_log.md` is graded; the chat is read selectively                                       |

The core is identical in both notebooks.

## Variant A: the AI-text check

- Your written answers are checked with Pangram: https://www.pangram.com/
- You can check your own text there before you hand in (a free account gives a limited number of checks per day).
- A flagged answer does **not** lower the grade by itself. You could be asked to  explain it, however

## How to run

1. Open the notebook in Google Colab (File → Upload notebook) or locally (Python 3.10–3.12).
   Local environment: `pip install -r requirements.txt`.
2. Run section 0. The first cell installs the packages with `pip` (1–2 minutes in Colab) and the notebook downloads the data.
3. Put **your** seed from the course table into `SEED = ...` (https://docs.google.com/spreadsheets/d/1vX6hbsqt3URVVg53ahspU2-gf3ulMyY3BU9WRkPjnMY/edit?usp=sharing -- sheet "scRNA"). The seed selects your personal 80 % of the cells, so your numbers differ from other students' numbers.
4. Work from top to bottom. A `# TODO` cell says how many lines are expected. Cells after an unfinished `# TODO` fail —   that is expected.
5. Before you hand in: Runtime → Restart and run all, check that there is no error, save with outputs.

Resources: the whole core needs about 3 GB of memory and 3–4 minutes of computing on a laptop; the free Colab runtime (about 12 GB) is enough. No GPU is needed.

## Data

The data files are not part of the git repository (they are too large). They are attached to the release
`data-v1` of this repository:
https://github.com/onion-42/biotech-single-cell-hw/releases/tag/data-v1

**Automatic (default).** You do nothing. Section 0 of the notebook defines `fetch(name)`; the first time a file
is needed, it is downloaded into the folder `data/` next to the notebook. Later runs reuse the downloaded file.
In Google Colab the folder `data/` disappears when the runtime is reset, so the files are downloaded again (about 1 minute).

**By hand (if the automatic download fails, or to work offline).**

1. Open the release page (link above) and click each file under **Assets**, or run in a terminal:

   ```bash
   mkdir -p data && cd data
   BASE=https://github.com/onion-42/biotech-single-cell-hw/releases/download/data-v1
   for f in sc_main.h5ad bulk_counts.tsv.gz bulk_meta.tsv spatial.h5ad tcga_expr.tsv.gz tcga_clin.tsv; do
       curl -L -O "$BASE/$f"
   done
   ```

   Variant A needs only the first three files; `spatial.h5ad` and the two `tcga_*` files are for variant B.
2. Put the files into a folder named `data/` next to the notebook. In Colab: create `data/` in the file panel
   on the left and upload the files there.
3. If the files are in another folder, set the environment variable `HW_DATA_DIR` to that folder **before**
   you run section 0, for example in a cell at the very top: `import os; os.environ["HW_DATA_DIR"] = "/content/drive/MyDrive/hw_data"`.

Do not rename the files and do not unpack the `.gz` files.

| File | Size | Used in | Source |
|---|---|---|---|
| `sc_main.h5ad` | 153 MB | core | GEO GSE310802 (bladder, 10x Flex), 3 750 cells per sample, 8 samples |
| `bulk_counts.tsv.gz`, `bulk_meta.tsv` | 0.4 MB | core | GEO GSE275766 (pancreatic cancer, 6 TLS-rich and 6 TLS-poor) |
| `spatial.h5ad` | 107 MB | B2 | GEO GSE351843, 2 Visium sections + pathologist labels (Zenodo 18917100) |
| `tcga_expr.tsv.gz`, `tcga_clin.tsv` | 0.4 MB | B4 | TCGA LUAD, BRCA (basal-like), KIRC, SKCM: 1 282 patients × 75 genes |

## Questions

Ask in https://t.me/nadjalukashevich. A question about a failing cell: send the full error text and the number of the section.
