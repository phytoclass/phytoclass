"""phytoclass: phytoplankton class abundances from HPLC pigments.

Python port of the R package's variable projection solvers:
``fit_pigments``, ``fit_pigments_prior`` and ``simulated_annealing`` (alias
``simulated_annealing_new``), plus a
CHEMTAX-style ``chemtax`` for comparison.
"""
from .annealing import convergence_figure, phyto_figure, prior_trace_figure, simulated_annealing_new

#: Main function, as in the R package from 3.0.0.9000; ``simulated_annealing_new``
#: is kept as an alias. The original R algorithm (``simulated_annealing_old``) is
#: not ported.
simulated_annealing = simulated_annealing_new
from .chemtax import chemtax
from .clustering import cluster_markers
from .compare import compare_models
from .checks import (bounded_weights, default_min_max, load_Fm, load_Fp, load_min_max,
                     load_Sm, load_Sp, matrix_checks)
from .fit import fit_pigments, fit_pigments_prior
from .identifiability import trade_limits

__version__ = "3.0.0.9011"

__all__ = [
    "simulated_annealing", "simulated_annealing_new", "chemtax", "cluster_markers", "compare_models", "fit_pigments", "fit_pigments_prior", "matrix_checks",
    "bounded_weights", "default_min_max", "load_Fm", "load_Fp", "load_Sm", "load_Sp",
    "load_min_max", "phyto_figure", "prior_trace_figure", "convergence_figure", "trade_limits",
]
