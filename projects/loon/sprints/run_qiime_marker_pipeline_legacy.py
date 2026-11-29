## Reproducible QIIME2 pipeline runner

We run marker-level analyses using a parameterized Python runner:

- `scripts/run_qiime_marker_pipeline.py`

This script supports:
- optional control removal (ID list)
- alpha rarefaction
- core-metrics-phylogenetic
- optional alpha/beta statistical testing

Example (16S):
```bash
python scripts/run_qiime_marker_pipeline.py \
  --marker 16S \
  --table qiime2/dada2/table_16S.qza \
  --phylogeny qiime2/diversity/rooted-tree_16S.qza \
  --metadata metadata/qiime/metadata_16S.tsv \
  --controls-ids metadata/qiime/controls_16S_ids.txt \
  --sampling-depth 8000


---

### Next improvement (I’d do this soon)
Add a **`--config` YAML/JSON option** so the runner can load per-marker defaults (depths, controls, tree paths) without long CLI calls. But the script above is already a strong “master pipeline v1”.

If you tell me what you want as the default grouping column for stats (`Group`? `Cadaver Condition`? `Lung`/`Fecal`?), I’ll tweak the script so it auto-runs your standard stats set with consistent filenames.
