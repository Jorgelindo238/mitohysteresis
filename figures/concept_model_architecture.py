"""Canonical entry point for the author-supplied Figure 2 architecture.

The supplied design is retained under ``figures/source`` and its notation is
reconciled with the frozen model by ``prepare_fig2_bis``.
"""

try:  # package execution: python -m figures.concept_model_architecture
    from .prepare_fig2_bis import build_figure, main
except ImportError:  # direct execution: python figures/concept_model_architecture.py
    from prepare_fig2_bis import build_figure, main

__all__ = ["build_figure", "main"]


if __name__ == "__main__":
    main()
