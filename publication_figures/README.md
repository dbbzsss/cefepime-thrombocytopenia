# Publication figures

`figures/` contains Figures 1–3 and S1–S5 in PDF, EPS and TIFF. `data/` contains the aggregate inputs. Input roles and checksums are listed in `FIGURE_RENDERER_INPUTS_MANIFEST.csv`; panel mappings are in `FIGURE_MANUSCRIPT_MAPPING.csv`.

From the repository root:

```bash
python -m pip install -r publication_figures/requirements.txt
python publication_figures/scripts/render_figures.py
python publication_figures/scripts/verify_figures.py
```

Use `--out` to choose a separate render directory and `--render-dir` to verify it. Generated figures may differ in layout from the submitted files. The verifier checks selected annotations, aggregate structure and submitted PDF hashes, not full visual equivalence.

The optional `scripts/rebuild_derived_inputs.py --source-dir PATH` prepares selected inputs from authorized aggregate analysis-result archives (not included). Rendering requires only the included inputs and does not refit models.
