Current PLOS Computational Biology manuscript workflow
======================================================

Active files
------------
- manuscript_plos_source.md: manuscript source of truth.
- manuscript_plos_computational_biology_step9_current.docx: canonical Step 9
  Word manuscript after a successful build.
- build_plos_docx.py: Markdown-to-Word builder with native Office Math.
- build_submission_package.py: positive-allowlist builder for the cover letter,
  upload files, manuscript-aligned S1 archive, checksums, and checklist.
- plos_figures/: numbered PNG and 300-dpi TIFF files.

Reproduce the active analyses from the repository root
------------------------------------------------------
    python -m pip install -r requirements-lock.txt
    python -m pip install -r manuscript/requirements.txt
    python analysis/run_experimental_observation_contract.py
    python analysis/run_hybrid_numerics_validation.py
    python analysis/run_electrochemical_boundedness_screen.py
    python analysis/run_electrochemical_perturbation_scenarios.py
    python analysis/run_biological_forcing_scenarios.py
    python analysis/run_event_resolved_bifurcation.py
    python analysis/run_model_discrimination_identifiability.py
    python analysis/run_energetic_state_reversal.py
    python figures/generate_electrochemical_replan.py
    python figures/generate_energetic_state_reversal_figures.py
    python analysis/build_manifest.py
    python -m pytest -q

Build outputs only after every analysis, figure, and test audit succeeds
----------------------------------------------------------------------
    python manuscript/build_plos_docx.py
    python manuscript/build_submission_package.py

The Word builder additionally requires Microsoft Office's MML2OMML transform.
It is not needed to reproduce the computational analyses or figure source data.

S1 inclusion boundary
---------------------
S1_Code_and_Data.zip contains only the reduced two-state electrochemical model,
its prospective one-state slow extension, the explicit experimental observation
contract, active analyses/tests, manuscript source, figure generators, and
manuscript-aligned JSON/CSV artifacts. The archived five-state geometry model,
its analyses, and its tests are excluded by a positive allowlist.

No primary biological dataset was fitted or analyzed. Synthetic parameter
recovery and controller discrimination test the computational workflow under
declared data-generating assumptions and are not empirical validation.

Before submission
-----------------
Resolve the corresponding-author email and ORCID identifiers; deposit the exact
manuscript-aligned release in a permanent versioned archive and insert its DOI;
confirm that the existing MIT code license is intended and approved by all
rights holders; and obtain all-author confirmation of metadata, funding,
competing interests, and contribution roles.
