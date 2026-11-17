# Homework: tertiary lymphoid structures (TLS) in single-cell and bulk RNA-seq

Deadline: `[[TODO: deadline]]` · Weight in the course grade: `[[TODO: weight]]` · Where to hand in: `[[TODO: channel]]`

## Choose one variant

| | Variant A — without AI | Variant B — with AI |
|---|---|---|
| Notebook | `hw_tls_core.ipynb` | `hw_tls_ai.ipynb` |
| Content | the core: sections 0–7 | the same core + modules B2 (spatial), B4 (TCGA), B3 (own question); all three required |
| Time budget | about 3 hours | about 5 hours |
| Code | you write it yourself; no AI assistant, no AI code completion | any AI tool |
| Written answers | yourself | yourself |
| You hand in | the executed notebook | the executed notebook + export of your AI chats + `ai_log.md` (from `ai_log_template.md`) |
| Checked how | answers go through an AI-text detector; a flagged answer is explained orally | `ai_log.md` is graded; the chat is read selectively |

The core is identical in both notebooks.

## Variant A: the AI-text check

- Your written answers are checked with Pangram: https://www.pangram.com/
- You can check your own text there before you hand in (a free account gives a limited number of checks per day).
- A flagged answer does **not** lower the grade by itself. You explain that answer orally; the grade is lowered
  only if you cannot explain what you wrote.

## How to run

1. Open the notebook in Google Colab (File → Upload notebook) or locally (Python 3.10–3.12).
   Local environment: `pip install -r requirements.txt`.
2. Run section 0. The first cell installs the packages with `pip` (1–2 minutes in Colab) and the notebook
   downloads the data.
3. Put **your** seed from the course table into `SEED = ...` (`[[TODO: link to the seed table]]`). The seed
   selects your personal 80 % of the cells, so your numbers differ from other students' numbers.
4. Work from top to bottom. A `# TODO` cell says how many lines are expected. Cells after an unfinished `# TODO` fail —
   that is expected.
5. Before you hand in: Runtime → Restart and run all, check that there is no error, save with outputs.

Resources: the whole core needs about 3 GB of memory and 3–4 minutes of computing on a laptop; the free Colab
runtime (about 12 GB) is enough. No GPU is needed.

## Data

Downloaded by the notebook from the Zenodo record `[[TODO: Zenodo record URL]]`.
Working offline: download the files by hand into a folder and set the environment variable `HW_DATA_DIR` to it
(default folder: `data/` next to the notebook).

| File | Size | Used in | Source |
|---|---|---|---|
| `sc_main.h5ad` | 153 MB | core | GEO GSE310802 (bladder, 10x Flex), 3 750 cells per sample, 8 samples |
| `bulk_counts.tsv.gz`, `bulk_meta.tsv` | 0.4 MB | core | GEO GSE275766 (pancreatic cancer, 6 TLS-rich and 6 TLS-poor) |
| `spatial.h5ad` | 107 MB | B2 | GEO GSE351843, 2 Visium sections + pathologist labels (Zenodo 18917100) |
| `tcga_expr.tsv.gz`, `tcga_clin.tsv` | 0.4 MB | B4 | TCGA LUAD, BRCA (basal-like), KIRC, SKCM: 1 282 patients × 75 genes |

## Questions

Ask in `[[TODO: course chat]]`. A question about a failing cell: send the full error text and the number of the section.
