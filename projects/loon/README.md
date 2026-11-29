# projects/loon

Analysis code for the common loon (*Gavia immer*) gut microbiome, diet and viral screening study (Schade et al., submitted).

Sequence data: NCBI BioProject PRJNA1569682 (BioSamples SAMN65837323-SAMN65837400; SRA runs SRR42042088-SRR42042355).

## Which pipeline version this ran against

The generic pipeline for this study is the state frozen at the tag `v1-loon-tick` (15 June 2026), not the top level of this repository, which is the post-refactor v2 generic pipeline.

The scripts in this folder are copied from the study's working directory on the analysis server and are the record of what ran. Of the 146 scripts here:

- 48 match `v1-loon-tick` byte for byte.
- 7 were edited after the tag was made (most in June and July 2026, during manuscript revision): `09_plot_diversity.py`, `11c_annotate_diet_ecology.py`, `14b_plot_adeno_tree.py`, `17_plot_dietary_heatmap.py`, `make_enterococcus_figure.py`, `run_all_figures.py`, `sensitivity_test_16S_DvT.R`. Use these copies, not the tagged ones.
- The rest are study-specific and exist only here. They cover the disease-versus-trauma and ecological-season PERMANOVA models (`dvt_*`, `ecoseason_additive.R`), cohort and metadata construction (`build_*`, `add_*`, `cohort_counts.py`), prey and parasite tables (`build_prey_table.py`, `build_cytb_prey.py`, `parasites_by_*`), decontamination (`decontam/run_decontam.R`), and figure scripts (`loon_map_fig1.R`, `fig2_season_pcoa.py`, `make_fig4_pub.py`, `19_plot_18s_parasites_*.py`, `18_plot_ancombc.py`).

Some files are one-off checks or superseded versions kept for the record (`check_*`, `inspect_*`, `patch_*`, files ending `_v2`). They are not needed to reproduce the results.

## Layout

- `scripts/`: everything from the study's `scripts/` folder (the `_archive/` subfolder is excluded)
- `decontam/run_decontam.R`
- `blast/extract_asvs.py`
- `sprints/`: earlier working copies, kept for the record
- `pipeline.py`: the study-level entry point

## What is not here

Sequence reads are in the NCBI Sequence Read Archive under PRJNA1569682. Intermediate QIIME 2 artifacts and result tables are not included.
