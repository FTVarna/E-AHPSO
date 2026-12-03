# E-AHPSO

Fevzi Tugrul Varna and Phil Husbands (2026). *In search of exploration and exploitation balance: E-AHPSO, a novel PSO-based ensemble algorithm*. Applied Soft Computing, 203, 116151. [Read the article](https://doi.org/10.1016/j.asoc.2026.116151).

## Quick start

Open the folder containing `E_AHPSO.m` and `ConstituentAlgorithms.m` in MATLAB. The implementation uses Statistics and Machine Learning Toolbox (`unifrnd`) and Communications Toolbox (`randsrc`).

Paste this example into the MATLAB Command Window to minimise the 10-dimensional Sphere function with 40 particles and a budget of 100 iterations.

```matlab
rng(1, 'twister');
objective = @(X, fId) sum(X.^2, 1).';

n = 40;
d = 10;
bounds = [-5, 5];
Tmax = 100;

GF = E_AHPSO(objective, 1, n, d, bounds, Tmax);
fprintf('Best fitness = %.8g\n', GF);
```

`GF` is the single scalar output. Smaller values are better, and the Sphere function has a known minimum of zero at the origin.

To use your own objective, supply a function handle that accepts `(X, fId)`. Each column of `X` is one candidate solution. Return one fitness value per column, including a scalar when the optimiser evaluates one particle. The function identifier `fId` lets one objective select among benchmark problems. The Sphere example ignores it.

## Abstract

> This paper proposes a novel PSO-based ensemble algorithm, E-AHPSO, utilising several previously published simpler off-the-shelf PSO variants collaborating with the recently published bio-inspired Altruistic Heterogeneous Particle Swarm Optimisation algorithm (AHPSO). The collaborating algorithms in the proposed method were selected from a pool of candidate algorithms after extensive preliminary experiments to determine the optimal combination and ordering of the constituent algorithms in the ensemble to best complement AHPSO. E-AHPSO incorporates the powerful exploration capabilities of AHPSO with the exploitation capabilities of the simpler PSO variants. As a result, the collaboration provides a highly effective general-purpose optimisation algorithm capable of tackling diverse problem types, complexities and sizes without parameter tuning. E-AHPSO was comprehensively tested using the CEC’13, CEC’14, CEC’17 and CEC’20 problem suites on dimensions 10, 30, 50, and 100 against 39 highly competitive comparator algorithms, consisting of 15 well-known PSO variants, 14 recent PSO variants (published after 2020), and 10 non-PSO variants including Differential Evolution variants (IEEE CEC competition winner L-SHADE, CoDE, and MTDE). The proposed algorithm ranked 1st on the 100-dimensional CEC’14 and CEC’17 problems against the 39 benchmarks. Moreover, E-AHPSO was ranked in the top 5 for all four test suites averaged across all dimensions. The novel algorithm performed consistently well across all problem types and dimensions. Analysis of E-AHPSO revealed that the convergence and population diversity patterns were comparable to or better than those of the top-performing comparator algorithms. Moreover, time complexity analysis showed that despite its effectiveness, E-AHPSO was more efficient than 64% of the benchmark algorithms on average (across all dimensions) and compared very favourably with the other high-performing algorithms.
