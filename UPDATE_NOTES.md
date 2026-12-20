# Revision update (iMetaOmics IMO2-26-00458 → Correspondence resubmission)

New and updated files for the repository, matching the revised manuscript and supplement.
After pushing to GitHub, create a new release so Zenodo archives a new version
(cite the concept DOI 10.5281/zenodo.23809609, which always resolves to the latest version).

## scripts/ (new analyses added in the revision)

- `sample_level_battery.R` — sample-level GAM battery (12 habitats × 4 weighting schemes)
  + Mundlak within/between-study decomposition → `sample_level_battery.csv`, `mundlak_decomposition.csv`
- `sample_level_mixed.R`, `soil_samplelevel_diagnosis.R` — sample-level mixed-model diagnostics
- `mediation_sequences.R` — grid-level mediation sequences (before/after latitude coefficients, VIFs)
- `mediation_bootstrap.R` — nonlinear (GAM) bootstrap indirect effects, B = 500
- `mediation_points.R` — mediation point-estimate recomputation
- `figs_revision.py` — revised main Figures 1–2 and graphical abstract
- `figs_supp_corr.py` — new supplementary Figures S1 (phylum drivers) and S5 (mapping rate)
- `build_supp_corr.py` — builds the 18-table supplementary workbook
- `supp_doc_text_corr.py` + `build_supp_doc_corr.py` — supplementary document (Methods + Figures S1–S6)
- `manuscript_text_corr.py` + `build_manuscript_corr.py` — Correspondence main text + docx builder
- `letter_text_corr.py` + `build_letter_corr.py` — point-to-point response letter builder

## revision_outputs/ (canonical outputs of the new analyses)

Joint GAM (cross-habitat LRT, deviation smooths, soil difference smooth), exclusive soil labels,
spatial-autocorrelation sensitivity, mapping-rate distribution/strata/matched resampling,
catalog-bias adjustment with CIs, mediation sequences and bootstrap indirect effects,
cleaned phylum-driver table (+ zero-inflation sensitivity + 612-cell restriction check),
hemisphere/WGS stratified ratios, study-RE diagnostics, filtering funnel, exposure metrics,
and the sample-level battery + Mundlak decomposition.

Note: headline gradient metrics (p02) are unchanged from release v1.0.0 — the archived pipeline
(seed = 1) reproduces them exactly.
