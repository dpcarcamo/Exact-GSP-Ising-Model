# Exact GSP Ising Model

MATLAB code for fitting and analyzing exact generalized series-parallel
(GSP) Ising models.

## Repository Layout

- `Analysis Code/` contains analysis scripts, figure scripts, model comparison
  scripts, and data-processing workflows.
- `Helper Function/` contains reusable MATLAB functions for entropy,
  correlations, inverse Ising fitting, tree/GSP graph construction, and
  thermodynamic calculations.
- `Sigma/` contains sigma-threshold comparison code.

## Using the MATLAB Code

Open MATLAB from the repository root, or add the helper folder before running
an analysis script:

```matlab
addpath('Helper Function')
```

Most analysis scripts also add the helper path themselves. Several scripts
expect external data/model files in sibling folders such as `Stringer Data/Data`,
`Stringer Data/Natimg2800`, or `Model Data`. Keep those large datasets outside
the git repository and update the paths in the relevant script if your local
folder layout differs.

Common entry points include:

- `Analysis Code/Data_Processing.m` for binarizing and preparing response data.
- `Analysis Code/Algorithm_Testing.m` for testing GSP/tree fitting behavior.
- `Analysis Code/Model_Accuracy.m` and `Analysis Code/Model_Comparisions.m` for
  comparing fitted models.
- `Analysis Code/figure_2.m` through `Analysis Code/figure6.m` for figure
  generation workflows.

The source code is committed as MATLAB files without modifying the original
implementation logic. Generated figures, autosaves, and large data files are not
intended to be committed.
