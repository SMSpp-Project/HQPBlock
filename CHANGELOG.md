# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- the property `HQPBlock_BACKENDS` of the target, exported with the
  package, lists the backends built (`DAQP` if `HQPDAQPSolver` is), for a
  generator expression that holds also in a module configured before
  `HQPBlock`; the option `HQPBlock_USE_DAQP` stays ON in the cache when
  DAQP is not found (so that a later run finds it once installed), the
  directories that the umbrella adds after `HQPBlock` see it OFF, and the
  configuration prints the backends built

- the Riccati recursion of `HQPStageSolver` can be split by the subsystems
  of the dynamics (`intSplit` 1, 0 by default): `HQPBlock::get_subsystems()`
  gives the connected components of the columns that the rows of the level
  of the dynamics link and the subsystem of each row, `intSplitGroup`
  groups them (`k > 0` consecutive ones, 1 by default, or 0 those that the
  same rows couple), and with `K_c` the last stage of a row coupling two
  groups among the hard rows and the tasks of the level, the stages after
  `K_c` run a recursion for each group and the stages up to `K_c` one on
  all the components, given the cost-to-go and the constraint-to-go of
  stage `K_c + 1` by the groups (a primal Schur complement on that state);
  with `intIncremental` a change of the working set at a stage after `K_c`
  recomputes only its group; the split recursion keeps all its storage
  from a solve to the next one (the work matrices, the factorizations,
  done in place as those of Eigen and with the same results, the blocks
  of the stages, the data of the groups and the multipliers of each
  stage), and its first solve at a level sizes it for the rows that the
  hard rows of the level can bring to each stage
  (`StageEQP::set_row_bounds()`, given by `HQPStageSolver`), so that the
  recursion of a subproblem after the first one of a level allocates no
  memory unless a stage needs a singular value decomposition or its
  reduced Hessian is singular; if `K_c >= N - 1`, or if there is one
  group, the recursion is the previous one, bit by bit, otherwise the
  solution is the same but for rounding, and
  `was_split()` and the log say whether it was split; the recursion is the
  class `StageEQP` of its own header `StageEQP.h`, with `piecewise_min()`,
  which `HQPStageSolver` keeps as `HQPStageSolver::StageEQP` and
  `HQPStageSolver::piecewise_min()`

- the nonlinear hard rows of an `HQPBlock` can be imposed as the
  `ConeConstraint` of the core, for an inner Solver that takes cones
  (MOSEK, Clarabel), with bits 8, 16 and 32 of the `static_constraints`
  `Configuration` of its `BlockConfig`: the quadratic rows in the rotated
  second-order cone (static group `"hard_rsoc"`), through a factor `L_i' L_i
  = Q_i` of their `Q` (its square root if diagonal, its eigenvectors
  otherwise, a row whose `Q` is not positive semidefinite being refused),
  the terms of the sum-exp rows in the exponential cone (`"hard_exp"`), and
  those of the p-norm rows in the power cone of `alpha = 1 / p`
  (`"hard_pow"`) or, for `p = 2`, the whole row in the second-order cone
  (`"hard_soc"`), these two on the auxiliary columns of the lifted
  formulation with its linear rows (two for each term if `p = 1`, which
  has no cone); no cut of these rows is ever separated, the setters of
  their data change the cones in place, `is_feasible()` checks them, and
  `is_cone()`, `get_cone_first()` and `get_rsoc_cones()`, ... give them;
  bits 16 and 32 are refused with bits 1 and 2 of `static_variables`, and
  bit 8 with bit 1 of `static_constraints` and bit 4 of `static_variables`;
  the cones and the linear rows of a row that is the epigraph of a column
  `x_j` (its linear part `- l x_j`, `l > 0`, `x_j` in no other hard row)
  are relaxed while the first level with `x_j` in its rows is off, since
  the row cuts nothing off then and its columns would grow with no bound,
  on which MOSEK stops (`MSK_RES_TRM_STALL` on Head-and-Neck_05 of TROTS)

- the implied rows of the terms of the sum-exp and p-norm hard rows of an
  `HQPBlock` (bit 64 of `static_constraints`, cone rows skipped): for a
  violated row, `generate_dynamic_constraints()` adds to the new dynamic
  group `"hard_implied"` the linear rows that each of its violated terms
  implies, `a_k' x <= log( u / c_k ) - b_k` for a sum-exp row with no
  linear part (exact), the tangent of `log( u - l' x )` at `x` otherwise,
  `+- s ( a_k' x + b_k ) + l' x <= u` for a p-norm row, the most violated
  first and as many as the cap of the lazy rows; the setters of the data
  shift the exact ones and remove the others, ageing removes the inactive
  ones, and `get_implied_rows()` gives them
- the 6th entry `theta` of the `dynamic_constraints` vector of an
  `HQPBlock`: in the lifted formulation, the cuts of the terms of a
  violated row are taken, the most violated first, until they cover the
  fraction `theta` of the excess of its terms, besides those violated
  beyond the tolerance (`0`, the default, as before)
- the entries 7 to 11 of the `dynamic_constraints` vector of an
  `HQPBlock` and its bits 4 and 8, for the lifted sum-exp and quadratic
  rows (the p-norm ones as before): `n_t` tangents of each term chosen
  at a call, at `z + j h` for `j = 0, -1, 1, -2, ...`, `h` given or, if
  `0`, `( 8 eps / phi'' )^( 1 / 2 )` with `eps` the tolerance of the term
  and `phi''` its second derivative (at most `1` for a sum-exp row); with
  bit 4, the terms become active once cut, a term not active is a
  candidate only if worth at least `mu` times the mean share of the room
  of the terms, and the others stay in one aggregate cut of the row, with
  the active terms in their columns and the tangents of the others in `x`
  (`is_active_term()`); with bit 8, `theta` is adaptive for each row,
  rising to `( 1 + theta ) / 2` when a call removes less than `kappa` of
  the excess of the terms and halving when the row has more than `gamma`
  cuts for each term (`get_cover_fraction()`); the defaults `n_t = 1`,
  `h = 0`, `mu = 1`, `kappa = 0.5`, `gamma = 4` and the two bits off give
  the separation as before
- `IneqTolForm`, the form of the margin of each inequality row of the
  levels of an `HQPBlock` when its slack is fixed (netCDF variable,
  `get_ineq_tol_form()`, `set_ineq_tol_form()`): `0` the margin `delta`
  of `dblSlackRelTol` on the excess (as before), `1` the margin `log( 1 +
  delta )` of a row on the logarithm of a value, i.e., the value within `1
  + delta` of its optimum, `2` the margin `delta` on the value of the row
  rather than on its excess; `HQPBlock::fixed_slack()` gives the slack, for
  `HQPDistBlock` too; `tools/trots2nc4.py --ltcp-log` writes the LTCP rows
  of a case of TROTS in the logarithmic form, an objective on the column
  `log t` with form 1, and `--tol-on-value` gives form 2 to the other
  tasks
- `HQPDAQPSolver`, built if DAQP is found with `daqp_set_soft_weights()`:
  it solves the whole hierarchy of an `HQPBlock` with linear hard rows
  level by level on one workspace of DAQP, as `daqp_hiqp()` does, keeps it
  from a `compute()` to the next one, forms again only the rows whose
  coefficients have changed and starts each level from its rows in the
  previous working set (`intWarmStart`); its results are those of an
  `HQPSolver` with `intProxCenter` 0, with the same solution at every level
  (the slack of an equality row is fixed on both sides, not only on the
  violated one as in `daqp_hiqp()`); a level that DAQP gives up as
  cycling is resumed with 10 and then 100 times as many cycles allowed;
  with `intEqReduction` 1 the equality rows of each level but the last
  and the hard ones are eliminated, with the coordinates they fix, by
  Householder reflections with column pivoting, those implied by the
  others left out, which keeps the working set of the next levels
  nondegenerate, and the bounds of the hard rows left are moved to the
  solution of the level where the reflections round it out of them, a
  hard row that they make zero being left out of the working set; its log
  gives the iterations of each level and how many times DAQP cycled on it
- `HQPBlockMod`, the physical `Modification` that an `HQPBlock` issues
  when the data of its linear rows change (`set_A()`, `set_b()`,
  `set_hard_C()`, ...), whatever its abstract representation, which may
  not show the change (no abstract constraints, lazy hard rows not in the
  model)
- the linear hard inequality rows of an `HQPBlock` can be lazy (bit 2 of
  the `static_constraints` `Configuration`, which can also be a
  `SimpleConfiguration< std::pair< int , int > >` giving how many rows at
  most enter at a time): `generate_dynamic_constraints()` adds to the new
  dynamic group `"hard_lazy"` the rows that the current `x` violates, the
  most violated first, `is_feasible()` checks the others on the data, and
  `set_hard_C()` and `set_hard_d()` remove them all; with bit 4 too, the
  rows with a single nonzero are rather bounds, the `BoxConstraint` of the
  static group `"hard_bounds"`, always in the model
- `dblSlackRelTol` of `HQPSolver`, and the argument `rel` of `next_level()`
  of `HQPLevelBlock`, `HQPBlock` and `HQPDistBlock`: the slacks of a level
  are fixed at `1 + rel` times their values, plus the absolute tolerance,
  so that the next levels keep it within a fraction of its excess, whatever
  its scale
- `intIncremental` and `intRankQR` of `HQPStageSolver`, 1 by default: a
  subproblem writes anew only the stages whose rows of the working set or
  violated tasks have changed and recomputes the Riccati recursion only
  from the last stage whose data have changed down to stage 0 (nothing if
  none has, also from a `compute()` to the next one), with the same result
  bit by bit, and the rank decisions of the recursion are taken by QR
  factorizations with column pivoting, with a singular value decomposition
  only where the QR factorization cannot prove the rank that the singular
  values give; `get_stage_steps()`, `get_num_qr()` and `get_num_svd()`
  count them, and the log of a `compute()` prints them
- `intResUpdate` of `HQPStageSolver`, 0 by default: with `k > 0` an
  iteration computes the products of the rows with the step once and
  updates the residuals of the tasks of the level and the slacks of the
  hard rows along the steps, computing them anew every `k` steps and where
  the multipliers are read; `get_num_refresh()` counts them
- `intWarmRepair` of `HQPStageSolver`, 0 by default: with `k > 0`, if the
  solution of the subproblem of the previous working set violates some
  rows, these enter it and the subproblem is solved again, up to `k`
  times, rather than the warm start being rejected (with `intWarmStart` 2,
  the attempt by index only); `warm_repaired()` says how many times, e.g.,
  a step of the radial Model Predictive Control with the horizon 10 takes
  11 iterations rather than 56
- `intWarmStart` 2 of `HQPStageSolver`: a `compute()` first tries the
  working set and the violated tasks of the previous one shifted by one
  stage, as in the next step of a Model Predictive Control, then by index;
  with `intLogVerb` 1 the log gives how much of them is in the final ones,
  by index and shifted, with 3 their rows; `warm_shifted()` says which
  one was taken
- `vstrInnerCfg` and `vintLevelBSCfg` of `HQPSolver`: the inner Solver of
  level `p` is taken from the `BlockSolverConfig` of the filename
  `vstrInnerCfg[ vintLevelBSCfg[ p ] ]`, that of `strInnerBSC` if there is
  none, and with `intOneInner` there is one inner Solver for each
  `BlockSolverConfig`; with both empty nothing changes
- the lifted formulation of the nonlinear hard rows of an `HQPBlock`
  (bits 1, 2 and 4 of the new `static_variables` `Configuration`, for the
  sum-exp, the p-norm and the quadratic rows with diagonal `Q`): a
  non-negative auxiliary column for each term in the static group
  `"lift"`, the row linear in them in the static group `"hard_lift"`, and
  the cuts of each term separately, which stay valid when the data change
- the initial cuts of the nonlinear hard rows (`static_constraints` as a
  `SimpleConfiguration< std::vector< int > >`, its third element `h`), a
  small outer approximation at a reference point that never ages
- `dynamic_constraints` as a `SimpleConfiguration< std::vector< double > >`
  with the tolerance, the bits, the number of cuts of a row at each call to
  `generate_dynamic_constraints()` (the most violated terms of a lifted row,
  the cut at the current `x` too for one in the space of `x`), the
  number of consecutive calls after which an inactive cut is removed (0,
  the default, none) and the tolerance of the lazy linear rows (that of
  the cuts by default), which an interior-point inner Solver needs larger
  than that of the cuts
- `cut_rows_hold()` of `HQPBlock`, whether the rows imposed by separation
  (the nonlinear ones by cuts, the lazy linear ones) hold at the current
  `x` within the tolerance of the separation, a violated row whose cuts at
  that `x` are all in the model holding
- `intLevelScale 2` of `HQPSolver`: the first time a level is solved, its
  `Objective` is scaled by the inverse of the value of the slacks of the
  levels up to it at the solution of the previous level, and the level is
  solved again only if its value is below a tenth of that, so that a level
  of large value is not solved unscaled (MOSEK stalled at level 4 of
  Head-and-Neck_05 of TROTS with the quadratic hard rows as cones, the
  cone of its quadratic `Objective` at a value of 1.3e5); with either value
  of `intLevelScale`, if the inner Solver fails when a level is solved
  again at its scale, the solution of the first solve is kept (MOSEK
  stalled solving level 0 of the same case again at value 1)
- the line of each level in the log of `HQPSolver` (`intLogVerb` > 0) gives
  also the iterations of the inner Solver and the seconds spent on the
  level and, on an `HQPBlock`, the passes of separation (the calls of
  `generate_dynamic_constraints()`, given by the new
  `get_num_separations()`) and the lazy hard rows and the cuts in the
  model at its end
- `intMergeZero` and `dblMergeTol` of `HQPSolver`, and `skip_level()` of
  `HQPLevelBlock` and `HQPBlock`: a level whose slacks were all within
  `dblMergeTol` at the previous `compute()` is not solved but merged into
  the next one, its slacks fixed at 0 and its rows enforced (1, the
  leading run of such levels; 2, all of them but the last level), and if
  the level solved after merged ones does not end with `kOK` the cascade
  is solved anew without merging

### Changed

- `HQPSolver` creates the inner `Solver` of a level, by the factory, out of
  the first `Solver` of its `BlockSolverConfig`, as the other `Solver` with
  an inner one do, where it took the first one in the factory: a `Solver`
  not in the build goes to the resolver of the core as any other name
  (with `SMSpp_RESOLVE` on, its module is built), and the exception of
  `Solver::new_Solver()` for one that is not there goes through, as in
  `BlockSolverConfig::apply()`, where before there was no inner `Solver`
  and `compute()` returned `kError`

- `HQPStageSolver` does not solve again the subproblem whose solution is
  the current point, after the check of the warm start or a step taken in
  full, when the violated tasks differ from those of the subproblem only
  by tasks whose residual there is within `dblFeasTol` (relative to
  `1 + |d|`): such a task is satisfied as an equality but for rounding, and
  its term changes the solution and the multipliers only by its residual;
  on the steps of the radial Model Predictive Control the subproblems
  solved with the warm start go from 180 to 150 on the 30 steps of 8
  robots with N = 3 (as many as from the solution of the level before), and
  from 977 to 959 on the 27 of 30 robots (2321 to 2265 over all the
  sequences, and on no step more), with the same values of the levels, the
  Doxygen of the class saying so

- `HQPStageSolver` does not solve again, after a step taken in full (no
  row blocks it, nor does the search stop before its end), the subproblem
  whose solution is the new point if the tasks violated there are those of
  the subproblem: the next iteration reads its multipliers as they are,
  where it solved the same subproblem again to find a null step (not with
  `intResUpdate`, which reads them on residuals computed anew); on the 27
  pairs of consecutive steps of the 30 robots of the radial Model
  Predictive Control the subproblems solved go from 1055 to 892 from the
  solution of the level before, from 1097 to 977 with the warm start by
  index, and from 1469 to 1293 on the 30 steps solved alone, with the same
  values of the levels; the unit test on consecutive steps prints the
  iterations of the warm starts with no bound among them, since a previous
  working set holding rows no longer active may make a warm start take
  more than the one from scratch, and the Doxygen of `intWarmRepair` says
  when the repair helps (the previous working set misses rows of the new
  optimum) and what it costs otherwise (2 subproblems for each row added
  that is not active there)

- the unit test on the instance files accepts a solution lexicographically
  better than the one that the file carries (the values of the levels
  equal up to the first one where they differ, and lower there) and says
  so, since that solution comes from the code that generated the file and
  may be suboptimal: on the steps 96, 97 and 194 of the 30 robots of the
  radial Model Predictive Control, the solver of the HO-MPC stops above
  the optimum of the last level, which `HQPStageSolver`, DAQP and MOSEK
  find

- the line that `HQPSolver` writes on the log for a level whose inner Solver
  fails is `level p status s stopped`, with the level and the status in
  the same columns as in the line of a level solved, rather than `level p
  stopped with status s`

- the warm start of `HQPStageSolver` (`intWarmStart` 1 and 2, also
  repaired by `intWarmRepair`) is left if the objective of the level at
  its solution is above that at the starting point (by more than 1e-12
  relative), unless the starting point violates some row: the rows of the
  previous working set that keep it above are not active at the optimum,
  and each one costs a step and a subproblem to leave the working set;
  e.g., on a level whose tasks hold at the solution of the level before,
  the center of the regularization, which then solves it, so that the step
  `radial8_N010_s041` of the radial Model Predictive Control reached from
  `radial8_N010_s040` takes 40 iterations rather than 56 (39 from
  scratch), and 8 rather than 24 with `intWarmRepair` 1; the unit test
  also solves each pair of consecutive steps from scratch, and this pair
  too
- the search along the step of `HQPStageSolver`
  (`HQPStageSolver::piecewise_min()`, now public) takes the breakpoints in
  order from a heap and updates the slope across them, in O(l + j log l)
  rather than O(j l) for l inequality tasks and j breakpoints passed, with
  the slope computed anew on the segment found and on the previous one,
  hence the same result as before

- `reset_levels()`, `next_level()` and `skip_level()` of `HQPBlock` issue
  their `Modification` on a channel of their own, so that a `Solver`
  receives each change of level as one `GroupModification`

- the violation of a nonlinear hard row `g_i( x ) = phi_i( x ) + l_i' x <=
  u_i` is relative to the scale `max{ 1 , |u_i| , |phi_i( x )| , |l_i|'
  |x| }` of the values it compares, in the separation, in `cut_rows_hold()`
  and in `is_feasible()` alike (`hard_row_violation()` of `HQPBlock`),
  rather than to `max{ 1 , |u_i| }`, which is 1 for the epigraph of a
  nonlinear objective (`u_i = 0`) whatever its scale; the tests do not
  change on a row whose values are all at most `max{ 1 , |u_i| }`, and a
  term of a lifted row is compared with its column relative to the larger
  of the two, and a row whose right-hand side is `+ infinity` is never
  violated

- the Doxygen of `HQPStageSolver` gives the sources of its method, the
  primal active-set method for convex QPs (Nocedal and Wright) and the
  Riccati recursion of a cost-to-go and of a constraint-to-go (Laine and
  Tomlin, Rao et al.), and says that the inequality tasks as least-squares
  terms with the exact search along the step are our construction; that of
  `intRelaxLower` of `HQPSolver` says why 1 is the default
- the makefiles declare `HQPDAQPSolver` by `SMSppSOplugin` of the core:
  wherever the objects of the module go in its shared library, each is a plugin
  of its own, linked to DAQP, which the library of the module and the programs
  that link it no longer are [see `lib/makefile-shared` of SMS++]

- with the shared libraries `HQPDAQPSolver` is in a plugin of its own [see
  `smspp_backend()` in `SMSppModule.cmake` of SMS++], the only binary that
  links DAQP, which a program loads when it asks the factory for it: the
  library of the module and the programs that link it no longer need
  DAQP

- a level of `HQPSolver` that its inner Solver ends with `kOK` while a row
  of the `HQPBlock` imposed by separation is violated (the loop of solves
  stopped by its cap on the passes) ends with `kStopIter` rather than `kOK`

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

### Fixed

- `HQPSolver` deletes the inner `Solver` of a level it has just made when
  its `ComputeConfig` or its `set_Block()` throws, which was leaked

- `HQPStageSolver::set_Block()` gives the lock of the `HQPBlock` back
  also when generating its abstract representation throws (by the
  `BlockLock` of SMS++)

- the separation of a lifted sum-exp or quadratic row takes the cut of a
  term at its value when the one at the room that the linear row leaves
  the term does not cut the point off: with that room far below the value
  of the term, the cut was where the term is flat, the same at each pass,
  and the separation stopped with the point still violating the row (the
  lifted formulation of the conic hierarchy of `batch-qcqp` with DAQP, its
  level 0 at 6.89 rather than 9.82 and level 1 infeasible)
- `HQPSolver`, `HQPDAQPSolver` and `HQPStageSolver` keep in view all the
  `set_par()` and `get_*_par()` of their base, by index and by name, which
  those they redefine hid when the class is the static type of the call
  (e.g., `set_par( "intMaxIter" , 5 )` did not compile); `HQPBlock` and
  `HQPDistBlock` keep in view `Block::load( const std::string & , char )`,
  which their `load()` from memory hid

- the separation of `HQPBlock` takes the cut at x when that at the boundary
  point is not finite (the search may end where the row is NaN), and a row
  whose cut is lost for not being finite no longer counts as having all
  its cuts in the model, so that `cut_rows_hold()` does not accept it
  violated; before, with one cut per call such a row got no cut at all

- `HQPDAQPSolver` fixes the slack of an equality row of a level solved up
  to the primal tolerance of DAQP on either side rather than at its value
  itself, at which, when the rows of the levels solved put x on the
  boundary of a hard row, DAQP could find the next level infeasible by
  rounding: so it did, with its arithmetic contracted into fused
  multiply-adds by clang on arm64, on the hard rows of the unit test

- the cut of Kelley or of Veinott of a quadratic hard row has the
  right-hand side of its linearization with every compiler: the gradient
  that the value of the row writes was read in the same expression, before
  it was written where the compiler evaluates from the right (e.g., MSVC);
  the unit test prints what differs when `HQPDAQPSolver` after changes
  of the data and a new one on the changed data disagree

- `tools/trots2nc4.py` reads a sparse matrix of zeros, which MATLAB stores
  without its data, weights 1 the maximum of a structure that gets no
  dose, and takes 0 as the sufficient value of a minimized gEUD that has
  none, as for the maximum of nonnegative doses (e.g., the case
  Head-and-Neck_05); a quadratic matrix whose smallest eigenvalue is below 0
  only by the rounding of the data (at most 1e-6 times the largest one, the
  smoothing terms of TROTS, singular, by some -1e-8) gets the diagonal
  shifted by twice that, so that MOSEK takes it

- `HQPSolver` with `intLevelScale` takes the value of each level from its
  `Objective` at the solution of the inner Solver rather than from the
  upper bound of the latter, which is not that value for a Solver that
  only bounds it (e.g., a `LagrangianDualSolver`, whose levels were then
  not scaled)

- the warm start of `HQPStageSolver` solves the subproblem of the previous
  working set and of the equality rows alone, rather than with the rows
  active at the starting point too, which are those of a point that is left
  and with the others may meet at no point: the warm start was then always
  rejected, e.g., a step of a Model Predictive Control of 8 robots solved
  again from its own working set took 693 iterations at level 4 instead
  of 1

## [0.2.0] - 2026-11-16

### Added

- the hard rows of `HQPBlock`, `A_h x = b_h` and `C_h x <= d_h`, outside
  the levels, with no slack and no weight, which every level keeps
  (`HardRows` in `load()`, the groups of rows `hard_eq` and `hard_ineq`,
  `set_hard_A()`, `set_hard_b()`, `set_hard_C()`, `set_hard_d()` by
  Modification, and the variables `HardEq*` and `HardIneq*` of the netCDF
  format); `HQPDistBlock` and `HQPStageSolver` refuse an `HQPBlock` with
  hard rows
- quadratic hard rows of `HQPBlock`, `1/2 x' Q_i x + c_i' x <= e_i` with
  `Q_i` positive semidefinite, which make each level a convex QCQP
  (`Q`, `Cq` and `eq` of `HardRows`, the group of rows `hard_quad` with a
  `QuadFunction` each, `set_hard_eq()` by Modification, and the variables
  `HardQuad*` of the netCDF format); `tools/trots2nc4.py` converts the
  convex quadratic cost-functions of TROTS (Type 2) into them, and
  `write_hqp()` of `tools/npz2nc4.py` writes them
- sum-exp and p-norm hard rows of `HQPBlock`, `sum_k c_ik exp( a_ik' x +
  b_ik ) + l_i' x <= u_i` and `s_i || A_i x + b_i ||_p_i + l_i' x <= u_i`
  (`SE`, `SEb`, `SEc`, `SEl`, `se`, `PN`, `PNb`, `PNp`, `PNs`, `PNl` and
  `pn` of `HardRows`, `set_hard_se()` and `set_hard_pn()`, and the
  variables `HardSumExp*` and `HardPNorm*` of the netCDF format), imposed
  by cuts only; `tools/trots2nc4.py` converts the LTCP (Type 4) and the
  convex gEUD (Type 3, a >= 1, minimised or bounded above) cost-functions
  of TROTS into them, and `write_hqp()` of `tools/npz2nc4.py` writes them
- the linear cuts of an outer approximation of the nonlinear hard rows of
  `HQPBlock`, which `generate_dynamic_constraints()` separates into the
  dynamic group `hard_cuts`: the linearization at the current `x`, or at
  the point where the segment from the last point that strictly satisfied
  the row crosses its boundary, optionally in the logarithmic form for the
  sum-exp rows, with the tolerance and the method from the
  `dynamic_constraints` of the `BlockConfig`; bit 1 of its
  `static_constraints` makes the quadratic hard rows cuts too, for the
  inner Solvers that take no quadratic rows, and `set_hard_eq()`,
  `set_hard_se()` and `set_hard_pn()` shift the cuts of the rows they
  change; a `:MILPSolver` with `intRelaxIntVars` 2 solves and separates
  in a loop
- `is_feasible()` of `HQPBlock`, on the hard rows of the data, the
  nonlinear ones computed by the Block whatever their abstract
  representation, or on the abstract representation, and
  `hard_row_value()`, the value and the gradient of a nonlinear hard row
- `intOneInner` of `HQPSolver`: a single inner Solver for all the levels,
  each one starting from the solution of the previous level, which is
  feasible for it, rather than one for each level starting from its
  solution of the same level in the previous `compute()`
- `tools/trots2nc4.py`, which converts the lexicographic problem of a case
  of TROTS, the Radiotherapy Optimisation Test Set, with linear
  cost-functions (all the proton cases) into the netCDF format of
  `HQPBlock`, the constraints and `x >= 0` as hard rows (as a level 0 with
  `--soft`), and its solution as the group `HQPPoint`; with `--weighted`,
  the weighted sum of the objectives of the case (structure `problem`), of
  which that solution is the optimum, as the Linear Program of an
  `AbstractBlock`
- `write_hqp()` of `tools/npz2nc4.py`, which writes an `HQPBlock` out of
  its matrices, dense or CSR, with its hard rows
- `set_hard_Cq()`, `set_hard_SEl()` and `set_hard_PNl()` of `HQPBlock`,
  which change the linear terms of the nonlinear hard rows, those of the
  `QuadFunction` of `hard_quad` and the coefficients of the cuts by
  Modification (the cuts of the logarithmic form of a sum-exp row are
  removed), and `set_hard_SEb()` and `set_hard_PNb()`, which change their
  vectors `b`, shifting the right-hand side of the cuts of a p-norm row
  and removing those of a sum-exp row
- `tools/speedcone.py`, which adds to an `HQPBlock` of the radial switching
  scenario a limit on the speed of each robot at each stage, as quadratic
  hard rows on new columns tied to the inputs by hard equality rows

### Fixed

- the slacks fixed by `HQPBlock::next_level()` at `w + tol`, which
  `set_slack_values()` overwrote with `w`, so that
  `HQPSolver::get_var_solution()` threw with `dblSlackTol > 0`: a fixed
  slack is now kept, also in `HQPDistBlock`
- `set_hard_eq()`, `set_hard_se()` and `set_hard_pn()` of `HQPBlock` given
  the vector of the `HardRows` of the `HQPBlock` itself

- the installed module `smspp.hqpblock` could not be imported, since its
  package gave the interface of the module the target of the library by its
  name in the build tree, which an installed package does not have

## [0.1.0] - 2026-11-03

### Added

- initial module skeleton generated from ModuleTemplate
- `HQPBlock`, the hierarchical (lexicographic) QP as one model in the
  original variables, with the methods that move it from a level to the next
  one and change its data by Modification, a weight for each variable in the
  regularization, whose constant is in the `Objective`, a dynamic group of
  rows `link` that an ancestor fills, and its netCDF format
- `HQPLevelBlock`, the interface of the levels of a hierarchical QP that
  `HQPSolver` uses, which `HQPBlock` and `HQPDistBlock` implement, with the
  scale of the whole `Objective` (`set_objective_scale()`), which changes no
  minimizer
- `HQPDistBlock`, the hierarchical QP split among owners of its columns (a
  sub-Block `HQPBlock` for each owner, with copies of the variables of the
  others in its rows, and the consensus rows in the root, with the
  structure `kConsensus`; the coupling rows in the root, with a copy in the
  root of each variable of an equality coupling row and the parts of the
  other variables in the sub-Blocks bounded by its variables, with
  `kBenders`, chosen by `set_structure()`), exactly the centralized
  hierarchy, so that it can be solved by decomposition, and its netCDF
  format; with `kBenders` the `Objective` of the root has all its
  Variable, and the root starts each level at the solution of the previous
  one
- `HQPSolver`, which solves the levels of an `HQPBlock` one after the other,
  each with an inner Solver of its own taken from the same
  `BlockSolverConfig`, so that an inner Solver that re-optimizes (e.g.,
  DAQP or qpOASES) starts each level from its solution of the same level in
  the previous `compute()`, e.g., the previous step of a Model Predictive
  Control; `get_elapsed_iterations()` sums their iterations, the inner
  Solvers get its log and, after an NBModification of the Block, are
  created anew; with `intLevelScale` the `Objective` of each level is
  multiplied by the inverse of its value, so that the inner Solver sees a
  level of value about 1
- `tools/npz2nc4.py`, from `.npz` to the netCDF format of `HQPBlock`
- `tools/ho_mpc_radial.py`, which writes as `.npz` the hierarchical QPs of
  the centralized Model Predictive Control of the radial switching scenario
  of the HO-MPC package, i.e., the instances of `data/nc4`
- the unit test of `HQPBlock` and `HQPDistBlock`, which needs the core
  library only: the methods of the Blocks and the Modification they issue,
  the netCDF format and its degenerate cases, checked without solving
- the stage structure of an optimal control problem in `HQPBlock`
  (`HQPBlock::StageData`, an optional argument of `load()`): the number of
  stages, the stage of each column and whether it is a state or an input,
  optionally the stage of each row, and the level of the dynamics, with
  their getters, in `print()` and in the netCDF format (`NumStages`,
  `VarStage`, `VarState`, `EqStage`, `IneqStage`, `DynamicsLevel`); a file
  without them is read as before; `get_objective_scale()`
- `HQPStageSolver`, a Solver of one level of an `HQPBlock` with the stage
  structure, e.g., the inner Solver of `HQPSolver`: a primal active-set
  method started at the current point of the `HQPBlock` (the solution of
  the previous level), whose subproblems are solved by a Riccati recursion
  with stage equalities and constraints-to-go, rank-revealing so that
  dependent rows are allowed, with the multipliers of the rows from a
  forward sweep; it keeps its working set from a `compute()` to the next
  one (`intWarmStart`), computes the dynamics and the rows on the stages
  anew only when the coefficients of some row change, and has the
  tolerances `dblRankTol`, `dblFeasTol` and `dblDualTol`
- `tools/ho_mpc_radial.py` takes the control horizon and the avoidance of
  the collisions at every stage, and writes the stage structure, which
  `tools/npz2nc4.py` converts; `data/nc4` (version 2026-10-31) has also
  steps of the control horizons 10, 20 and 50 with the stage structure
- the unit test checks the stage structure of `HQPBlock`, the recursion of
  `HQPStageSolver` against the dense KKT system on random problems with
  dependent rows, constraints-to-go, a free or empty initial state and
  stages with no input, the cascade of `HQPStageSolver` on hierarchies
  whose values are known, with dependent rows and on steps of Model
  Predictive Control, what it refuses, and, as the test
  `HQPBlock_unit_test_radial`, the instances of `data/nc4` with the stage
  structure against their solution

### Changed

- the README points to the installation guide of the wiki
  (Installing-SMS++) for the channels that distribute SMS++

### Fixed

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory
- `HQPSolver::compute()` is left unlocked when an inner Solver throws

[Unreleased]: https://gitlab.com/smspp/hqpblock/-/compare/0.2.0...develop
[0.2.0]: https://gitlab.com/smspp/hqpblock/-/compare/0.1.0...0.2.0
[0.1.0]: https://gitlab.com/smspp/hqpblock/-/tags/0.1.0
