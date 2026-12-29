# Transfer functions read by monofonIC

Outputs are stripped. Paths are those of the machine where the notebooks ran.

- `IC_FCT_generation_CLASS_v4.ipynb`: FCT. The production run uses `f_pbh = 1`.
  `Box` and `Grid` only enter the 2LPT feasibility check.
- `IC_FCT_grilla12_CLASS.ipynb`: the 12 models NB_1-6 and poisson_1-6.
- `IC_MURGIA_FCT_generation_v5.ipynb`, `-M3.ipynb`: the models of Murgia et al.
  (2019) with 10^2 and 10^3 M_sun; the second also writes the CDM file.
- `murgia_ics.py`, `Murgia.ipynb`: Poisson term from a CAMB run with CDM
  isocurvature, compared with their Fig. 1.

The FCT notebooks read a tabulated Poisson spectrum, `pkpbh.fct.2.2.dat`, which
is not included here.
