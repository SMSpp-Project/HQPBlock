# HQPBlock

[![Pipeline](https://gitlab.com/smspp/hqpblock/badges/develop/pipeline.svg)](https://gitlab.com/smspp/hqpblock/-/pipelines?ref=develop)
[![Release](https://gitlab.com/smspp/hqpblock/-/badges/release.svg)](https://gitlab.com/smspp/hqpblock/-/releases)
[![Doxygen](https://img.shields.io/badge/docs-Doxygen-blue)](https://smspp.gitlab.io/smspp-project/)
[![Sphinx](https://img.shields.io/badge/docs-Sphinx-blue)](https://smspp.gitlab.io/smspp-project/sphinx/api/HQPBlock/index.html)
[![Manual](https://img.shields.io/badge/docs-Manual-blue)](https://smspp.gitlab.io/smspp-project/manual/)
[![C++ Standard](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://en.cppreference.com/w/cpp/20)
[![License: LGPL v3](https://img.shields.io/badge/License-LGPL_v3-blue.svg)](https://www.gnu.org/licenses/lgpl-3.0)
[![Platforms](https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)](https://github.com/SMSpp-Project/smspp-project/actions/workflows/platforms.yml)

`HQPBlock` is a SMS++ :Block for the hierarchical (lexicographic)
Quadratic Programs of task-priority control, e.g., in the Model Predictive
Control of robots. Level p (p = 0 being the highest priority) has the tasks
`we_p (A_p x - b_p) = v_p` and `wi_p (C_p x - d_p) <= w_p`, with `w_p >= 0`,
and it minimizes `||v_p||^2 / 2 + ||w_p||^2 / 2` (plus, possibly, the
regularization `eps sum_j r_j (x_j - c_j)^2 / 2`, the weights `r_j` being 1
if not given) keeping the slacks of the higher levels
at their optimal values. Thus, an equality task of a higher level keeps its
optimal residual, and an inequality task is never violated more than at its
optimum. The hierarchy can also have hard rows `A_h x = b_h` and `C_h x <=
d_h`, which belong to no level and have no slack, i.e., every level is
solved on the set they define (e.g., the bounds on `x`), and convex
nonlinear ones: quadratic ones, with a `QuadFunction` or, as the sums of
exponentials and the p-norms, by the linear cuts of an outer approximation
that the Block separates at the current `x`, possibly in the lifted
formulation, with an auxiliary column for each term of a row and the cuts
of each term separately, from a few initial cuts and several cuts at a
time, and removing those that stay inactive, the violation of such a row
being relative to the largest of 1, its right-hand side, the magnitude of
its nonlinear part at `x` and the sum of the magnitudes of the terms of
its linear part; or, for a conic inner Solver (MOSEK, Clarabel), as the
`ConeConstraint` of the core, with no cut at all: a quadratic row in the
rotated second-order cone, through a factor of its `Q`, each term of a sum
of exponentials in the exponential cone and each term of a p-norm in the
power cone (or the whole row in the second-order cone for `p = 2`), a row
that only bounds a column of the objectives of the levels still to come
being relaxed until their turn. The linear hard inequality
rows can also be lazy, i.e., each one enters the model only once the
current `x` violates it, the most violated first, which pays when they are
many and few of them are active at the optimum (e.g., the dose of each
voxel below the maximum of its structure in a case of TROTS); the terms of
a violated sum-exp or p-norm row can bring in, in the same lazy way, the
linear rows that each of them implies alone (e.g., the dose of each voxel
of an LTCP constraint above the bound that its term implies), and in the
lifted formulation the cuts of a row can be those of its most violated
terms covering a given fraction of its excess, adapted to the progress
of the passes, with several tangents of each term at once and the terms
far below their mean share left in one aggregate cut. The margin left to an
inequality row when its slack is fixed can be relative to its excess (the
default), to its value, or to the value of which the row is the logarithm,
which with the LTCP of TROTS in the logarithmic form is the margin of the
two-phase epsilon-constraint method of Erasmus-iCycle.

The classical approach solves each level in the null space of the equality
tasks of the higher ones, and therefore it faces a different QP at each
level. In an `HQPBlock` all the levels are instead one model in the original
variables: the abstract representation has the `ColVariable` `x`, `v` and
`w`, a `FRowConstraint` with a `LinearFunction` for each row of each level,
and a `FRealObjective` with a `DQuadFunction`. Moving to the next level fixes
the slacks of the level just solved and changes some coefficients of the
`Objective`; a new step of the Model Predictive Control changes `b_p`, `d_p`,
`A_p` and `C_p`, and the data of the hard rows, through the methods of the
Block, which change the cuts of a nonlinear row into those of the new row
when this is exact and remove them otherwise, and change its cones in place. Since all these are
Modification of the same Block, a Solver that can re-optimize (typically an
active-set one) starts each solve from the previous solution.

`HQPSolver` solves the levels of an `HQPBlock` one after the other, each
with an inner Solver of its own attached to the same Block, so that the
inner Solver of a level starts from its solution of the same level in the
previous step. The inner Solver is any Solver of convex QPs with linear
constraints (in practice a :MILPSolver, such as `DAQPMILPSolver` or
`MOSEKMILPSolver`), taken from the factory by its name in the
`BlockSolverConfig` given by the parameter `strInnerBSC`, or by the one of
the filenames of `vstrInnerCfg` that `vintLevelBSCfg` gives to the level
(e.g., DAQP on the small levels and Gurobi on a large one, or
`HQPStageSolver` only on the levels where it applies). With
`intProxCenter` the center of the regularization follows the solution of the
previous level, and each level is then the problem of the null-space
approach with a regularized step. With `intRelaxLower` (the default)
the rows of the levels below the current one are relaxed and their slacks
fixed to 0; this keeps the Hessian positive definite if `eps > 0`, while the
rows left in the model with free slacks make it singular, which the inner
Solvers handle rather less accurately. With `intLevelScale` the `Objective`
of each level is multiplied by the inverse of its value (that of the same
level in the previous step, or of a first solve, or with 2 of the slacks
at the solution of the previous level), which changes no minimizer and
lets an inner Solver whose tolerances are absolute in practice (e.g., a
decomposition, on levels of values of 1e-6) see a level of value about 1.
With `intMergeZero` a level that was zero at the previous `compute()` (all
of its slacks within `dblMergeTol`) is not solved but merged into the next
one, its slacks fixed at 0 and its rows enforced, which is exact if it is
still zero and makes the next level infeasible otherwise, in which case
the cascade is solved anew. All that `HQPSolver` uses of the Block is in
the interface `HQPLevelBlock`, which `HQPBlock` implements and so does
`HQPDistBlock` (but for the merging of the levels). Each change of level
reaches the `Solver` as one `GroupModification`.

`HQPDAQPSolver`, built if [DAQP](https://github.com/darnstrom/daqp) is
found with the weights of its soft constraints (`daqp_set_soft_weights()`),
solves instead the whole hierarchy of an `HQPBlock` with linear hard rows by
the hierarchical mode of DAQP, which minimizes the violation of each level
in turn with those of the previous ones fixed; the regularization is
centered at 0, as `intProxCenter` 0 of `HQPSolver`. It keeps the workspace
of DAQP from a `compute()` to the next one: the right-hand sides are read
anew, only the rows whose coefficients have changed, which the `HQPBlock`
tells by an `HQPBlockMod`, are formed again, and each level starts from
its rows in the previous working set (`intWarmStart`). Its results are
those of `HQPSolver`, with the solution of the whole hierarchy as that of
every level, and no duals. The levels are solved as in `daqp_hiqp()` but
for the slack of an equality row, which is fixed on both sides up to the
primal tolerance of DAQP, as `HQPSolver` does, rather than only on the side
it violates. With `intEqReduction` 1 the equality rows of each level and
the hard ones are instead eliminated, with the coordinates they fix,
before the next level (Householder reflections with column pivoting, the
rows implied by the others left out), so that the working set of the next
levels does not carry them and DAQP does not cycle on it.

`HQPDistBlock` is the same hierarchy with its variables split among owners,
e.g., the robots of a multi-robot Model Predictive Control, so that it can
be solved by decomposition, with one of two structures chosen by
`set_structure()`. With `kConsensus`, the one of a Lagrangian decomposition,
each row gets an owner among those of its columns, and each
owner is a sub-Block, an `HQPBlock` with its own variables, a copy of each
variable of another owner that appears in one of its rows, and its rows;
the root has no variables, an empty `Objective` and the consensus rows that
make each copy equal to the variable it copies. The regularization of a
column is split among its copies, so that on the consensus the problem of
each level is exactly that of the centralized hierarchy, which a Solver of
the whole tree solves and a Lagrangian decomposition relaxes. Moving to the
next level first gives the copies the values of their owners and fixes
again the slacks of the levels already fixed at these values, so that every
level is feasible whatever the accuracy of a decomposition. With `kBenders`,
the one of a Benders decomposition, each owner has only its own variables
and the rows all of whose entries are in them, while each coupling row is
in the root, with its slack. Each variable of an equality coupling row has
a copy `y` in the root, equal to it by a row of the dynamic group `link` of
the sub-Block of its owner, and the `y` enter all the coupling rows; the
other variables of an inequality coupling row enter it through a variable
`t` for each owner, which bounds the part of the row in the variables of
that owner by a row of `link`. Again, the problem of each level is exactly
that of the centralized hierarchy, and moving to the next level puts the
`y`, the `t` and the free slacks of the root at the solution of the
previous one, where every row holds.

An `HQPBlock` can also carry the stage structure of an optimal control
problem over `N` stages (cf. `HQPBlock::StageData`): the stage `k` of each
column and whether it is a component of the input `u_k` or of the state
`s_k`, optionally the stage of each row, and the level whose equality rows
are the dynamics `s_{k+1} = A_k s_k + B_k u_k + c_k`. `HQPStageSolver`
solves one level of such an `HQPBlock`, e.g., as the inner Solver of each
level of an `HQPSolver`: each row is written on its stage through the
dynamics (with the previous input in the state, a row may also have entries
on `s_k` and `u_{k-1}`), and the level is an optimal control problem with
stage rows, which a primal active-set method solves starting from the
current point (in a cascade, the solution of the previous level), each
subproblem by a Riccati recursion with stage equalities and
constraints-to-go, whose rank-revealing reductions allow dependent rows,
in a time linear in `N`. It keeps its working set from a solve to the next
one, e.g., the same level in the next step of a Model Predictive Control,
and computes the dynamics again only when the coefficients of some row
change; a subproblem recomputes the recursion only from the last stage
whose rows or violated tasks have changed down to stage 0
(`intIncremental`), and its rank decisions are taken by QR factorizations
with column pivoting, with a singular value decomposition only where these
cannot prove the rank (`intRankQR`); after a step taken in full, the same
subproblem is not solved again to read its multipliers. The search along
the step takes the breakpoints from a heap; the residuals of the rows may
be updated along the steps rather than computed anew at each iteration
(`intResUpdate`), and the working set of the previous solve may be shifted
by one stage, as in the next step of a Model Predictive Control
(`intWarmStart` 2), and completed with the rows that its solution violates
(`intWarmRepair`); a warm start whose objective is above that of the
starting point is left. The recursion may be split by the subsystems of the
dynamics (`intSplit`, cf. `HQPBlock::get_subsystems()` and `StageEQP`): the
stages after the last one of a row coupling two subsystems run a recursion
for each of them, so that a change of the working set there recomputes one
subsystem only. It needs only Eigen.

An `HQPBlock` is serialized into and deserialized out of netCDF, with the
rows in compressed sparse row form and the stage structure, if any, in the
dimension `NumStages` and the variables `VarStage`, `VarState`, `EqStage`,
`IneqStage` and `DynamicsLevel` (cf. `HQPBlock::deserialize()`). The
script `tools/npz2nc4.py` converts a hierarchy given as a `.npz` file (keys
`A_<p>`, `b_<p>`, `C_<p>`, `d_<p>` and, optionally, `we_<p>`, `wi_<p>`) into
that format, with the stage structure if the file has it (keys `n_stages`,
`var_stage`, `var_state` and, optionally, `eq_stage`, `ineq_stage`,
`dynamics_level`). An
`HQPDistBlock` is the owners of the columns (and, optionally, of the rows)
together with the centralized `HQPBlock` in a group of its own (cf.
`HQPDistBlock::deserialize()`). The instances of `data/nc4` are some steps
of the radial switching scenario of the centralized hierarchical Model
Predictive Control of a team of robots of the
[HO-MPC package](https://github.com/ddebenedittis/hierarchical_optimization_mpc)
(D. De Benedittis, M. Garabini, L. Pallottino, "Managing Conflicting Tasks
in Heterogeneous Multi-Robot Systems Through Hierarchical Optimization",
IEEE Robotics and Automation Letters 10(6):5305-5312, 2025), with the
solution of each level of that implementation, written by
`tools/ho_mpc_radial.py` with the package and converted by
`tools/npz2nc4.py`: those of the control horizon 3 without the stage
structure, those of the control horizons 10, 20 and 50 (one of them with
the avoidance of the collisions at every stage) with it.

The unit test `test/test.cpp` needs the core library only. It checks the
methods of the Block (the sizes of the levels, the
abstract representation, the move from a level to the next one, the changes
of the data and the Modification they issue), the netCDF format and the
errors of the reader, on hierarchies with the degenerate parts of the format
(levels with no equalities or no inequalities, empty levels, rows with no
entries, weights different from 1), and those of `HQPDistBlock` (the owners
of the rows, the copies and the consensus rows, the slacks fixed again,
the changes of the data in and out of the pattern of a row), the stage
structure, the Riccati recursion of `HQPStageSolver` against the dense KKT
system on random problems with dependent rows, the same recursion split by
groups of components against it, and `HQPStageSolver` on
hierarchies whose values are known and, given instance files, on the
instances of `data/nc4` with the stage structure against their
solution. `HQPSolver`,
whose inner Solver comes
from another module, is tested by the suite
[`HQPBlock`](https://gitlab.com/smspp/tests/-/tree/develop/HQPBlock) of the
system tests of SMS++, which compares several inner Solvers and settings,
on the `HQPBlock` and on the `HQPDistBlock` of the same hierarchies, with an
independent implementation of the null-space approach, on random and
degenerate hierarchies and on the instances of `data/nc4`.


## Getting started

These instructions will let you build the `HQPBlock` module on
your system.

The channels that distribute SMS++ are listed in its [installation
guide](https://gitlab.com/smspp/smspp-project/-/wikis/Installing-SMS++); what
follows is about building the module yourself.

### Requirements

- The [SMS++ core library](https://gitlab.com/smspp/smspp) and its
  requirements.
- To use `HQPSolver`, a module providing its inner Solver, typically
  [MILPSolver](https://gitlab.com/smspp/milpsolver).
- Optionally, for `HQPDAQPSolver`, [DAQP](https://github.com/darnstrom/daqp)
  with `daqp_set_soft_weights()`, found in `DAQP_ROOT` (CMake, which
  skips it with `-DHQPBlock_USE_DAQP=OFF`) or in the `DAQP_ROOT` of
  `extlib/makefile-paths` (makefiles); with the shared libraries
  `HQPDAQPSolver` is in a plugin of its own, the only binary that links
  DAQP, loaded when a program asks the factory for it (with the makefiles,
  where the objects of the module go in its shared library), and with the
  static libraries, and with the makefiles of a program that links the
  objects of the module as they are, it is linked with the module. The
  instances of `data/nc4` are downloaded from the GitLab Package Registry
  by the system tests that read them.
- For the tools, Python with numpy and netCDF4 (`tools/npz2nc4.py`), and
  the HO-MPC package with its requirements (`tools/ho_mpc_radial.py`).

### Build and install with CMake

Configure and build the library with:

```sh
mkdir build
cd build
cmake ..
cmake --build .
```

The library has the same configuration options of
[SMS++](https://gitlab.com/smspp/smspp-project/-/wikis/Customize-the-configuration).

The option `HQPBlock_USE_DAQP` stays ON in the cache when DAQP is not
found, so that a later run builds `HQPDAQPSolver` once DAQP is installed;
what is built is listed by the property `HQPBlock_BACKENDS` of the target
`SMS++::HQPBlock` (`DAQP` or nothing), which a module reads with the
generator expression
`$<IN_LIST:DAQP,$<TARGET_PROPERTY:SMS++::HQPBlock,HQPBlock_BACKENDS>>`.

Optionally, install the library in the system with:

```sh
cmake --install .
```

### Usage with CMake

After the library is built, you can use it in your CMake project with:

```cmake
find_package(HQPBlock)
target_link_libraries(<my_target> SMS++::HQPBlock)
```

### Build and install with makefiles

Carefully hand-crafted makefiles have also been developed for those unwilling
to use CMake. Makefiles build the executable in-source (in the same directory
tree where the code is) as opposed to out-of-source (in the copy of the
directory tree constructed in the build/ folder) and therefore it is more
convenient when having to recompile often, such as when developing/debugging
a new module, as opposed to the compile-and-forget usage envisioned by CMake.

Each executable using `HQPBlock` has to include a "main makefile" of
the module, which typically is either [makefile-c](makefile-c) including all
necessary libraries comprised the "core SMS++" one, or
[makefile-s](makefile-s) including all necessary libraries but not the "core
SMS++" one (for the common case in which this is used together with other
modules that already include them). These in turn recursively include all the
required other makefiles, hence one should only need to edit the "main
makefile" for compilation type (C++ compiler and its options) and it all
should be good to go. In case some of the external libraries are not at their
default location, it should only be necessary to create the
`../extlib/makefile-paths` out of the `extlib/makefile-default-paths-*` for
your OS `*` and edit the relevant bits (commenting out all the rest).

Check the [SMS++ installation wiki](https://gitlab.com/smspp/smspp-project/-/wikis/Customize-the-configuration#location-of-external-libraries)
for further details.


## Getting help

If you need support, you want to submit bugs or propose a new feature, you
can [open a new issue](https://gitlab.com/smspp/hqpblock/-/issues/new).


## Contributing

Please read [CONTRIBUTING.md](CONTRIBUTING.md) for details on our code of
conduct, and the process for submitting merge requests to us.


## Authors

### Current Lead Authors

- **Antonio Frangioni**  
  Dipartimento di Informatica  
  Università di Pisa

- **Donato Meoli**  
  Dipartimento di Informatica  
  Università di Pisa

### Contributors


## License

This code is provided free of charge under the [GNU Lesser General Public
License version 3.0](https://opensource.org/licenses/lgpl-3.0.html) -
see the [LICENSE](LICENSE) file for details.


## Disclaimer

The code is currently provided free of charge under an open-source license.
As such, it is provided "*as is*", without any explicit or implicit warranty
that it will properly behave or it will suit your needs. The Authors of
the code cannot be considered liable, either directly or indirectly, for
any damage or loss that anybody could suffer for having used it. More
details about the non-warranty attached to this code are available in the
license description file.
