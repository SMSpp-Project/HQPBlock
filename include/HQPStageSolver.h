/*--------------------------------------------------------------------------*/
/*------------------------- File HQPStageSolver.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class HQPStageSolver, a Solver for one level of an
 * HQPBlock with a stage structure, i.e., one level of the hierarchical
 * Model Predictive Control of a system with linear dynamics, which it
 * solves by a primal active-set method whose equality-constrained
 * subproblems are solved by a Riccati recursion with stage equalities.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __HQPStageSolver
 #define __HQPStageSolver
/* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <Eigen/Dense>

#include "HQPBlock.h"

#include "Solver.h"

#include "StageEQP.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup HQPStageSolver_CLASSES Classes in HQPStageSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS HQPStageSolver ---------------------------*/
/*--------------------------------------------------------------------------*/
/// a Solver for one level of an HQPBlock with a stage structure
/** The HQPStageSolver class implements the Solver interface for the
 * problem \f$ (L_p) \f$ of the current level \f$ p \f$ of an HQPBlock [see
 * HQPBlock.h and HQPBlock::get_level()] that has a stage structure [see
 * HQPBlock::StageData], e.g., as the inner Solver of each level of an
 * HQPSolver [see HQPSolver.h]. The columns are the inputs \f$ u_k \f$, \f$ k
 * = 0 , \ldots , N - 1 \f$, and the states \f$ s_k \f$, \f$ k = 0 , \ldots
 * , N \f$ (those of \f$ s_0 \f$ possibly none), and the equality rows of
 * the level \f$ D \f$ of the dynamics are \f$ s_{k+1} = A_k s_k + B_k u_k +
 * c_k \f$. With the state augmented by the previous input, \f$ x_k = ( s_k
 * , u_{k-1} ) \f$, they read
 *
 * \f[
 *   x_{k+1} = \hat A_k x_k + \hat B_k u_k + \hat c_k \;\;,\qquad
 *   \hat A_k = \begin{pmatrix} A_k & 0 \\ 0 & 0 \end{pmatrix} \;,\;
 *   \hat B_k = \begin{pmatrix} B_k \\ I \end{pmatrix} \;,\;
 *   \hat c_k = \begin{pmatrix} c_k \\ 0 \end{pmatrix} \;\;,
 * \f]
 *
 * and each row of stage \f$ k \f$, which may have entries on \f$ u_k \f$,
 * \f$ s_{k+1} \f$, \f$ s_k \f$ and \f$ u_{k-1} \f$ only, is written as
 * \f$ \delta^\top x_k + \eta^\top u_k + \kappa \f$ by substituting the
 * dynamics for \f$ s_{k+1} \f$, which is exact for every \f$ x \f$ that
 * satisfies them. At every level \f$ p > D \f$ the dynamics are hard
 * equalities, their slacks being fixed, and at level \f$ D \f$ their
 * slacks \f$ v \f$ are additional inputs, \f$ s_{k+1} = A_k s_k + B_k u_k
 * + c_k + ( W^e a )^{-1} v_k \f$ with \f$ a \f$ the coefficient of \f$
 * s_{k+1} \f$ in each row, whose cost is \f$ \tfrac{1}{2} \| v_k \|^2
 * \f$ (they are 0 at the optimum only without regularization or with \f$
 * c_k = 0 \f$); hence \f$ (L_p) \f$ is the optimal control problem
 *
 * \f[
 *   \min \Big\{ \, \sum_{k \leq N} \ell_k( x_k , u_k ) \;:\;
 *   x_{k+1} = \hat A_k x_k + \hat B_k u_k + \hat c_k \,,\;
 *   E_k z_k = e_k \,,\; F_k z_k \leq f_k \, \Big\}
 * \f]
 *
 * with \f$ z_k = ( x_k , u_k ) \f$, where \f$ E_k z_k = e_k \f$ are the
 * equality rows of stage \f$ k \f$ of the levels \f$ q < p \f$, with the
 * right-hand side moved by their optimal slack \f$ ( W^e_q )^{-1} v^*_q
 * \f$, \f$ F_k z_k \leq f_k \f$ their inequality rows, with the bound
 * moved by \f$ ( W^i_q )^{-1} w^*_q \f$, and \f$ \ell_k \f$ the
 * regularization of the columns of stage \f$ k \f$ plus the terms of the
 * tasks of level \f$ p \f$ of stage \f$ k \f$, \f$ \tfrac{1}{2} ( W^e (
 * A z - b ) )^2 \f$ for an equality one and \f$ \tfrac{1}{2} \max \{ 0 ,
 * W^i ( C z - d ) \}^2 \f$ for an inequality one; the levels below \f$ p
 * \f$ are left out, whatever the state of their rows.
 *
 * The problem is solved by a primal active-set method that starts from the
 * current \f$ x \f$ of the HQPBlock, which in a cascade is the solution of
 * level \f$ p - 1 \f$, feasible for \f$ (L_p) \f$, with the working set
 * \f$ \mathcal{W} \f$ of the inequality rows of the levels \f$ q < p \f$
 * that are active there (those that are violated are made active first by
 * projection steps). Each iteration solves, by the recursion of StageEQP,
 * the equality-constrained problem with the rows of \f$ \mathcal{W} \f$ as
 * equalities and the inequality tasks of level \f$ p \f$ that are violated
 * at the current point, \f$ \mathcal{V} \f$, as least-squares terms, and
 * then
 *
 * - if the current point is not its solution, moves towards it up to the
 *   minimum of the objective of \f$ (L_p) \f$ along the step (a convex
 *   piecewise quadratic function, whose breakpoints are where the
 *   inequality tasks of level \f$ p \f$ change sign) or up to the first
 *   row out of \f$ \mathcal{W} \f$ that blocks it, which enters \f$
 *   \mathcal{W} \f$; \f$ \mathcal{V} \f$ is then the set of the tasks that
 *   are violated at the new point, so that the step is that of a semismooth
 *   Newton method for the tasks of level \f$ p \f$; a step along which the
 *   objective does not decrease, which only the rounding of an
 *   ill-conditioned subproblem gives, is taken to its end or to the first
 *   blocking row, so that the multipliers are those of the point where
 *   they are read;
 *
 * - otherwise, the row of \f$ \mathcal{W} \f$ with the most negative
 *   multiplier (if below \f$ - \f$ dblDualTol) leaves \f$ \mathcal{W} \f$,
 *   and if there is none the point is optimal; after a step taken in full
 *   (no row blocks it, nor does the search stop before its end), the new
 *   point is the solution of the subproblem, and if the tasks violated
 *   there are those of \f$ \mathcal{V} \f$ the subproblem is not solved
 *   again: its multipliers are read as they are (but with intResUpdate,
 *   which reads them on the residuals computed anew); a task whose
 *   residual there is within dblFeasTol \f$ ( 1 + | d | ) \f$ does not
 *   count in this comparison, since it is satisfied as an equality but
 *   for rounding, which decides whether it is violated, and its term
 *   changes the solution and the multipliers only by its residual.
 *
 * A row blocks a step only if the whole step would violate it by more than
 * half of dblFeasTol, so that a row that depends on the working set, which
 * the step moves only by rounding, does not; the rows of the working set
 * are scaled to largest coefficient 1, and a subproblem whose solution
 * violates them by more than dblFeasTol is solved again with a larger
 * tolerance of the rank decisions [see dblRankTol].
 *
 * The method is the primal active-set method for convex QPs [see, e.g.,
 * J. Nocedal, S. J. Wright, "Numerical Optimization", 2nd ed., Springer,
 * 2006, chapter 16, doi 10.1007/978-0-387-40065-5], in which the rows of
 * the levels \f$ q < p \f$ are the constraints; the inequality tasks of
 * level \f$ p \f$ are rather least-squares terms of the objective, those of
 * \f$ \mathcal{V} \f$ in each subproblem, with the exact search along the
 * piecewise quadratic objective, which is our construction. The
 * subproblems are linear-quadratic optimal control problems with stage
 * equalities, solved by the Riccati recursion of a cost-to-go and of a
 * constraint-to-go [see StageEQP] as in [F. Laine, C. Tomlin, "Efficient
 * computation of feedback control for equality-constrained LQR", 2019
 * International Conference on Robotics and Automation (ICRA), 6748-6754,
 * 2019, doi 10.1109/ICRA.2019.8793566]; the recursion of a cost-to-go for
 * Model Predictive Control without stage equalities is that of [C. V. Rao,
 * S. J. Wright, J. B. Rawlings, "Application of interior-point methods to
 * model predictive control", Journal of Optimization Theory and
 * Applications 99(3), 723-757, 1998, doi 10.1023/A:1021711402723].
 *
 * The working set and \f$ \mathcal{V} \f$ of the last compute() are kept:
 * with intWarmStart == 1 the next compute() first solves the subproblem with
 * the equality rows and those of the previous working set \f$ \mathcal{W}'
 * \f$ (by their index in the HQPBlock) and with the previous \f$ \mathcal{V}
 * \f$, and starts from its solution if it satisfies all the rows, from its
 * starting point otherwise; e.g., the same level in the next step of a
 * Model Predictive Control. The rows active at the starting point are not
 * in this subproblem: they are active at a point that is left, and with
 * those of \f$ \mathcal{W}' \f$ they may meet at no point (the subproblem
 * is then inconsistent), while the method only needs a feasible point at
 * which the rows of its working set are active, as those of \f$
 * \mathcal{W}' \f$ are at the solution. With intWarmStart == 2 it first
 * tries them shifted by one stage, since stage \f$ k \f$ of a step of a Model
 * Predictive Control is stage \f$ k + 1 \f$ of the previous one: the \f$ \pi
 * \f$-th inequality row of level \f$ q \f$ of stage \f$ k \f$ takes the state
 * of the \f$ \pi \f$-th one of stage \f$ k + 1 \f$ if the two stages have as
 * many of them, and keeps its own otherwise (e.g., the rows of the last
 * stage); if this fails, it tries them by index as with 1. With
 * intWarmRepair == k > 0, if the solution of the subproblem by index is
 * not feasible but the subproblem is consistent, the rows that it violates
 * enter the working set and the subproblem is solved again, up to k times,
 * before the starting point is taken. This helps if \f$ \mathcal{W}'
 * \f$ misses rows of the new optimum, which the solution then violates; if
 * it rather holds rows that are no longer active there, which pull the
 * solution across other rows, the rows added are not active at the
 * optimum either, and each costs 2 subproblems to leave the working set,
 * so that the repaired start may take more iterations than the one from
 * the starting point. With intWarmStart == 2
 * only the attempt by index is repaired: the shifted one is taken only if
 * it needs no repair. A feasible solution of either attempt is not taken
 * if its objective is above that of the starting point (by more than
 * 1e-12 relative), unless the starting point violates some row: the method
 * only descends, and the rows of a working set that keeps it above are not
 * active at the optimum, each costing a step and a subproblem to leave the
 * working set (e.g., a level whose tasks hold at the starting point, the
 * solution of the level before and the center of the regularization in a
 * cascade, which is then the solution of the level too).
 *
 * The data are read through the methods of the HQPBlock (the matrices, the
 * right-hand sides, the weights, the regularization and its center, the
 * slacks of the higher levels at which they are fixed). The dynamics and
 * the rows written on the stages are computed the first time and again only
 * after a Modification that changes the coefficients of some row (e.g.,
 * HQPBlock::set_A()), or after an NBModification, while a change of the
 * right-hand sides only is read by the next compute(). The data of each
 * stage of the subproblem are written anew only when the rows of the
 * working set or the violated tasks of the stage change, and the recursion
 * is recomputed only from the largest stage whose data have changed down to
 * stage 0, also from a compute() to the next one [see intIncremental]; its
 * rank decisions are taken by QR factorizations with column pivoting,
 * which give the rank of the singular value decomposition or call it [see
 * intRankQR]. The search along the step finds the breakpoints in order
 * from a heap [see piecewise_min()], and the residuals of the rows may be
 * updated along the steps rather than computed anew [see intResUpdate].
 *
 * compute() throws std::invalid_argument if the Block is not an HQPBlock,
 * if it has no stage structure or it has hard rows [see
 * HQPBlock::HardRows], if the current level is above that of the
 * dynamics, if the rows of the level of the dynamics are not the dynamics
 * described in HQPBlock::StageData or one of them has weight 0, or if a row
 * of a level not below the current one has an entry out of \f$ u_k \f$,
 * \f$ s_{k+1} \f$, \f$ s_k \f$ and \f$ u_{k-1} \f$, \f$ k \f$ being its
 * stage. */

class HQPStageSolver : public Solver
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:
/*---------------------------- PUBLIC TYPES --------------------------------*/

 using Index = Block::Index;                ///< the index of Block
 using Vec_double = std::vector< double >;  ///< a vector of double

 using Mat = Eigen::MatrixXd;  ///< a dense matrix
 using Vec = Eigen::VectorXd;  ///< a dense vector

 /// public enum for the int parameters of HQPStageSolver
 enum int_par_type_HQPSS {
  intWarmStart = intLastAlgPar ,  ///< warm start from the previous compute()
  intIncremental ,  ///< recompute only the stages whose data changed
  intRankQR ,       ///< rank decisions by QR with column pivoting
  intResUpdate ,    ///< residuals of the rows updated along the steps
  intWarmRepair ,   ///< rows violated by the warm start added to it
  intSplit ,        ///< recursion split by the subsystems of the dynamics
  intSplitGroup ,   ///< how the subsystems are grouped into the split
  intLastHQPSSPar  ///< first allowed int parameter for derived classes
  };

 /// public enum for the double parameters of HQPStageSolver
 enum dbl_par_type_HQPSS {
  dblRankTol = dblLastAlgPar ,  ///< tolerance of the rank decisions
  dblFeasTol ,                  ///< tolerance on the rows
  dblDualTol ,                  ///< tolerance on the multipliers
  dblLastHQPSSPar  ///< first allowed double parameter for derived classes
  };

/*--------------------------------------------------------------------------*/
 /// the subproblems, solved by the Riccati recursion [see StageEQP.h]

 using StageEQP = SMSpp_di_unipi_it::StageEQP;

 /// the minimizer on [ 0 , T ] of a convex piecewise quadratic function
 /** The minimizer on \f$ [ 0 , T ] \f$ of a convex piecewise quadratic
  * function, as the search along a step needs it [see piecewise_min() in
  * StageEQP.h]. */

 static double piecewise_min( double a , double b , const Vec_double & w ,
			      const Vec_double & rho ,
			      const Vec_double & sigma , double T ) {
  return( SMSpp_di_unipi_it::piecewise_min( a , b , w , rho , sigma , T ) );
  }

/*---------------------- CONSTRUCTOR AND DESTRUCTOR ------------------------*/
 /// constructor: the HQPStageSolver has no Block

 HQPStageSolver( void ) : Solver() { }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// destructor: it does nothing

 ~HQPStageSolver() override = default;

/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
 /// sets the Block, which compute() requires to be an HQPBlock
 /** Sets the Block of the HQPStageSolver, forgetting the dynamics, the rows
  * written on the stages and the working set of the previous one, and,
  * if the Block is an HQPBlock whose Variable are not there, generates
  * its abstract representation (Variable, Constraint and Objective),
  * which compute() reads and in which get_var_solution() writes, under
  * its lock() if not owned already (std::runtime_error if it cannot be
  * locked). */

 void set_Block( Block * block ) override;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 using Solver::set_par;  // restore the hidden overloaded methods
 using Solver::get_int_par;
 using Solver::get_dbl_par;

 /// sets the int parameters of HQPStageSolver
 /** Sets the int parameters specific of HQPStageSolver:
  *
  * - intWarmStart [1]: 0, each compute() starts from the rows active at
  *   its starting point only; 1, it first tries the working set and the
  *   violated tasks of the previous compute(), by the index of the rows in
  *   the HQPBlock; 2, it first tries them shifted by one stage, then by
  *   index [see the general notes], and with intLogVerb >= 1 it prints how
  *   much of the working set and of \f$ \mathcal{V} \f$ of the previous
  *   compute() are in those of this one, by index and shifted, as \f$ |
  *   \mathcal{W} \cap \mathcal{W}' | / | \mathcal{W} \cup \mathcal{W}' | \f$
  *   ("same" the previous one \f$ \mathcal{W}' \f$ by index, "shifted" by
  *   the shift above, "moved" by the shift alone, without the rows that keep
  *   their own state); with 1 and 2, the solution of an attempt is taken
  *   if it satisfies all the rows and its objective is not above that of
  *   the starting point (with intLogVerb >= 2 the log says when it is);
  *   the other values are rejected;
  *
  * - intIncremental [1]: 0, each subproblem runs the recursion of StageEQP
  *   over all the stages; 1, only the stages whose data differ from those
  *   of the previous subproblem (by a row entering or leaving the working
  *   set, or a task entering or leaving \f$ \mathcal{V} \f$, or else) are
  *   written anew, and the recursion runs from the largest of them down to
  *   stage 0 [see StageEQP::incremental], also from a compute() to the
  *   next one, whose data are compared with those of the previous one; the
  *   result is the same, bit by bit;
  *
  * - intRankQR [1]: 0, the rank decisions of the recursion are taken by
  *   singular value decompositions; 1, by QR factorizations with column
  *   pivoting, a singular value decomposition being computed only when the
  *   QR factorization cannot prove that the rank is that of the singular
  *   values [see StageEQP::use_qr]; the solution is the same but for
  *   rounding;
  *
  * - intResUpdate [0]: 0, each iteration computes anew the residuals of the
  *   rows that it reads, \f$ e = A_p z - b_p \f$ and \f$ r = C_p z - d_p \f$
  *   of the tasks of the level and the slacks \f$ \varsigma = f - F z \f$
  *   of the hard rows, at the current point \f$ z \f$ and along the step
  *   \f$ \Delta z \f$, which takes about 7 products of a matrix of rows by
  *   a vector; \f$ k > 0 \f$, it computes once the products \f$ A_p \Delta
  *   z \f$, \f$ C_p \Delta z \f$ and \f$ F \Delta z \f$, which the test of
  *   the working set at \f$ z + \Delta z \f$, the blocking rows and the
  *   search along the step read together with the residuals kept, and after
  *   a step of length \f$ t \f$ it updates them as \f$ e \leftarrow e + t
  *   A_p \Delta z \f$, \f$ r \leftarrow r + t C_p \Delta z \f$, \f$
  *   \varsigma \leftarrow \varsigma - t F \Delta z \f$; they are computed
  *   anew every \f$ k \f$ steps and at each iteration that does not move,
  *   where the multipliers are read and the method may stop (and if the
  *   violated tasks are then not those of the subproblem, it is solved
  *   again), so that the optimality is decided on exact residuals; the
  *   rounding of the updates may change the steps on degenerate levels,
  *   and hence the iterations, not the solution but for rounding;
  *
  * - intWarmRepair [0]: 0, a warm start whose solution violates some row
  *   is rejected; \f$ k > 0 \f$, the rows that it violates enter the
  *   working set and the subproblem is solved again, up to \f$ k \f$
  *   times, the attempt by index only with intWarmStart == 2 [see the
  *   general notes], the repaired solution being taken under the same
  *   test of its objective as that of intWarmStart; each solve counts as
  *   an iteration, and with intLogVerb >= 1 the log says how many were
  *   taken; whether it saves iterations depends on the rows that the
  *   previous working set misses or holds too many [see the general
  *   notes], hence the default 0;
  *
  * - intSplit [0]: 0, the recursion runs on all the components of the
  *   stages together; 1, it is split by the subsystems of the dynamics
  *   [see HQPBlock::get_subsystems()], grouped as intSplitGroup says:
  *   with \f$ K_c \f$ the largest stage of a row whose entries are on two
  *   groups, among the hard rows and the tasks of the level (-1 if there
  *   is none), the stages after \f$ K_c \f$ run a recursion for each group
  *   and the stages up to \f$ K_c \f$ one on all the components [see
  *   StageEQP::set_split()], and with intIncremental == 1 a change of the
  *   working set on a stage after \f$ K_c \f$ recomputes only the group of
  *   the row; if \f$ K_c \geq N - 1 \f$, or if there is only one group,
  *   the recursion is that of 0, bit by bit [see was_split()]; the
  *   solution is the same but for rounding; the other values are
  *   rejected;
  *
  * - intSplitGroup [1]: with intSplit == 1, \f$ k > 0 \f$ puts each \f$ k
  *   \f$ consecutive subsystems (by their first column) into a group; 0
  *   puts into a group the subsystems that the same rows of all the levels
  *   couple (those whose entries are on more than one subsystem), each
  *   subsystem that no such row touches being a group of its own; the
  *   negative values are rejected;
  *
  * - intMaxIter [10000]: the maximum number of subproblems solved by a
  *   compute(), after which it stops with kStopIter;
  *
  * - intLogVerb [0]: if positive, a line for each compute() is printed on
  *   the log, if larger than 1 also one for each iteration, if larger than
  *   2 also one for each rank tolerance tried [see dblRankTol] and the
  *   rows of the working set and of \f$ \mathcal{V} \f$ at the end, by
  *   their index among the inequality rows of the HQPBlock. */

 void set_par( idx_type par , int value ) override;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the double parameters of HQPStageSolver
 /** Sets the double parameters specific of HQPStageSolver:
  *
  * - dblRankTol [0]: the relative tolerance \f$ \tau \f$ of the rank
  *   decisions of the recursion [see StageEQP], which takes the machine
  *   precision times the size of the matrix if larger (as it is for 0); a
  *   subproblem whose solution violates a row of the working set by more
  *   than dblFeasTol is solved again with \f$ 100 \tau \f$ (at least
  *   1e-14), up to 1e-6, since rows that are dependent but for rounding
  *   make it ill-conditioned;
  *
  * - dblFeasTol [1e-9]: a row \f$ a^\top x \leq f \f$ is active if \f$ f
  *   - a^\top x \leq \f$ dblFeasTol \f$ ( 1 + | f | ) \f$, and violated if
  *   \f$ a^\top x - f > \f$ dblFeasTol \f$ ( 1 + | f | ) \f$;
  *
  * - dblDualTol [1e-9]: a row of the working set leaves it if its
  *   multiplier is below \f$ - \f$ dblDualTol. */

 void set_par( idx_type par , double value ) override;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// receives a Modification of the HQPBlock
 /** Records whether the Modification changes the coefficients of some row
  * (a FunctionMod or a FunctionModVars, also inside a GroupModification),
  * or the whole HQPBlock (an NBModification, which also clears the working
  * set), and then the dynamics and the rows written on the stages are
  * computed anew by the next compute(); any other one is read from the
  * HQPBlock by the next compute(). */

 void add_Modification( sp_Mod & mod ) override;

/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
 /// solves the problem of the current level of the HQPBlock
 /** Solves \f$ (L_p) \f$ for the current level \f$ p \f$ of the HQPBlock
  * [see the general notes], returning kOK if optimal, kStopIter if
  * intMaxIter subproblems have been solved first, kError if the rows active
  * at the starting point cannot be satisfied (the projection steps fail)
  * and kBlockLocked if the Block cannot be read_lock()-ed. Throws
  * std::invalid_argument if the HQPBlock does not fit [see the general
  * notes]. */

 int compute( bool changedvars = true ) override;

/*---------------------- METHODS FOR READING RESULTS -----------------------*/
 /// returns the value of the Objective of the HQPBlock at the solution
 /** Returns the value of the Objective of the HQPBlock at the solution
  * found by the last compute() (+ infinity if none): the slacks of level
  * \f$ p \f$, those fixed of the higher levels and the regularization, all
  * multiplied by HQPBlock::get_objective_scale(). */

 [[nodiscard]] OFValue get_var_value( void ) override {
  return( f_has_sol ? f_value : Inf< OFValue >() );
  }

 /// returns get_var_value(), the solution being optimal

 [[nodiscard]] OFValue get_ub( void ) override { return( get_var_value() ); }

 /// returns get_var_value() if kOK, - infinity otherwise

 [[nodiscard]] OFValue get_lb( void ) override {
  return( f_status == kOK ? get_var_value() : -Inf< OFValue >() );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the last compute() found a solution

 [[nodiscard]] bool has_var_solution( void ) override { return( f_has_sol ); }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the solution into the HQPBlock
 /** Writes into the ColVariable of the HQPBlock the \f$ x \f$ of the last
  * solution and the slacks of its level at it, \f$ v_p = W^e_p ( A_p x -
  * b_p ) \f$ and \f$ w_p = \max \{ 0 , W^i_p ( C_p x - d_p ) \} \f$. */

 void get_var_solution( Configuration * solc = nullptr ) override;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of subproblems solved by the last compute()

 [[nodiscard]] long get_elapsed_iterations( void ) const override {
  return( f_iter );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the size of the working set at the end of the last compute()

 [[nodiscard]] Index get_num_working( void ) const { return( v_W.size() ); }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of violated tasks of the level at the solution

 [[nodiscard]] Index get_num_violated( void ) const { return( v_V.size() ); }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the largest inconsistency of the rows in the last compute()
 /** Returns the largest inconsistency of the rows [see StageEQP::solve()]
  * among the subproblems solved by the last compute(). */

 [[nodiscard]] double get_inconsistency( void ) const { return( f_incons ); }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the stages of the recursion done by the last compute()
 /** Returns the number of stages of the recursion of StageEQP (each with
  * two rank decisions, that of \f$ C_u \f$ and that of \f$ U_2^\top C_x
  * \f$; the one of \f$ x_0 \f$ included) done by the subproblems of the
  * last compute(), \f$ N + 2 \f$ for each subproblem with intIncremental
  * == 0 and intSplit == 0; with the split recursion, \f$ N - K_c \f$ for
  * each group plus \f$ K_c + 2 \f$ for the joint stages if \f$ K_c \geq 0
  * \f$, and \f$ N + 2 \f$ for each group otherwise [see get_num_qr() and
  * get_num_svd()]. */

 [[nodiscard]] long get_stage_steps( void ) const { return( f_steps ); }

 /// returns the QR factorizations computed by the last compute()

 [[nodiscard]] long get_num_qr( void ) const { return( f_n_qr ); }

 /// returns the singular value decompositions computed by the last compute()
 /** Returns the singular value decompositions computed by the last
  * compute(), those that replace a QR factorization that cannot prove the
  * rank with intRankQR == 1 [see set_par()]. */

 [[nodiscard]] long get_num_svd( void ) const { return( f_n_svd ); }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the last compute() started from the previous one
 /** Returns true if the last compute() started from the solution of the
  * subproblem of the working set of the previous one [see intWarmStart]. */

 [[nodiscard]] bool warm_started( void ) const { return( f_warm ); }

 /// returns true if that working set was shifted by one stage
 /** Returns true if the last compute() started from the solution of the
  * subproblem of the working set of the previous one shifted by one stage
  * [see intWarmStart]. */

 [[nodiscard]] bool warm_shifted( void ) const { return( f_shifted ); }

 /// returns the times that working set was repaired
 /** Returns the times that the working set of the previous one was solved
  * again with the rows that its solution violates, before the last
  * compute() started from the solution [see intWarmRepair], 0 if it did
  * not start from it. */

 [[nodiscard]] int warm_repaired( void ) const { return( f_repaired ); }

 /// returns true if the last compute() split the recursion
 /** Returns true if some subproblem of the last compute() split the
  * recursion by the subsystems of the dynamics [see intSplit], false if
  * all of them ran it on all the components together. */

 [[nodiscard]] bool was_split( void ) const { return( f_was_split ); }

 /// returns \f$ K_c + 1 \f$ of the last split subproblem, 0 if none

 [[nodiscard]] Index get_split_stage( void ) const { return( f_split_stage ); }

 /// returns the times the residuals were computed anew by the last compute()
 /** Returns the times the residuals of the rows were computed anew by the
  * last compute() with intResUpdate > 0 [see set_par()], 0 otherwise. */

 [[nodiscard]] long get_num_refresh( void ) const { return( f_n_refresh ); }

/*----------------- METHODS FOR HANDLING THE PARAMETERS --------------------*/
 /// returns the number of int parameters, those of Solver included

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastHQPSSPar ) );
  }

 /// returns the number of double parameters, those of Solver included

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastHQPSSPar ) );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the default value of the int parameter par [see set_par()]

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  if( ( par == intWarmStart ) || ( par == intIncremental ) ||
      ( par == intRankQR ) )
   return( 1 );
  if( par == intMaxIter )
   return( 10000 );
  if( ( par == intResUpdate ) || ( par == intWarmRepair ) ||
      ( par == intSplit ) )
   return( 0 );
  if( par == intSplitGroup )
   return( 1 );
  return( Solver::get_dflt_int_par( par ) );
  }

 /// returns the default value of the double parameter par

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  if( par == dblRankTol )
   return( 0 );
  if( ( par == dblFeasTol ) || ( par == dblDualTol ) )
   return( 1e-9 );
  return( Solver::get_dflt_dbl_par( par ) );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the current value of the int parameter par

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  if( par == intWarmStart )
   return( f_warm_start );
  if( par == intIncremental )
   return( f_incremental );
  if( par == intRankQR )
   return( f_rank_qr );
  if( par == intResUpdate )
   return( f_res_update );
  if( par == intWarmRepair )
   return( f_warm_repair );
  if( par == intSplit )
   return( f_split );
  if( par == intSplitGroup )
   return( f_split_group );
  if( par == intMaxIter )
   return( f_max_iter );
  if( par == intLogVerb )
   return( f_verb );
  return( Solver::get_int_par( par ) );
  }

 /// returns the current value of the double parameter par

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  if( par == dblRankTol )
   return( f_rank_tol );
  if( par == dblFeasTol )
   return( f_feas_tol );
  if( par == dblDualTol )
   return( f_dual_tol );
  return( Solver::get_dbl_par( par ) );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the index of the int parameter with the given name

 [[nodiscard]] idx_type
 int_par_str2idx( const std::string & name ) const override {
  if( name == "intWarmStart" )
   return( intWarmStart );
  if( name == "intIncremental" )
   return( intIncremental );
  if( name == "intRankQR" )
   return( intRankQR );
  if( name == "intResUpdate" )
   return( intResUpdate );
  if( name == "intWarmRepair" )
   return( intWarmRepair );
  if( name == "intSplit" )
   return( intSplit );
  if( name == "intSplitGroup" )
   return( intSplitGroup );
  return( Solver::int_par_str2idx( name ) );
  }

 /// returns the index of the double parameter with the given name

 [[nodiscard]] idx_type
 dbl_par_str2idx( const std::string & name ) const override {
  if( name == "dblRankTol" )
   return( dblRankTol );
  if( name == "dblFeasTol" )
   return( dblFeasTol );
  if( name == "dblDualTol" )
   return( dblDualTol );
  return( Solver::dbl_par_str2idx( name ) );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the name of the int parameter with the given index

 [[nodiscard]] const std::string &
 int_par_idx2str( idx_type idx ) const override {
  static const std::string pars[] = { "intWarmStart" , "intIncremental" ,
				      "intRankQR" , "intResUpdate" ,
				      "intWarmRepair" , "intSplit" ,
				      "intSplitGroup" };
  if( ( idx >= intWarmStart ) && ( idx < intLastHQPSSPar ) )
   return( pars[ idx - intWarmStart ] );
  return( Solver::int_par_idx2str( idx ) );
  }

 /// returns the name of the double parameter with the given index

 [[nodiscard]] const std::string &
 dbl_par_idx2str( idx_type idx ) const override {
  static const std::string pars[] = { "dblRankTol" , "dblFeasTol" ,
				      "dblDualTol" };
  if( ( idx >= dblRankTol ) && ( idx < dblLastHQPSSPar ) )
   return( pars[ idx - dblRankTol ] );
  return( Solver::dbl_par_idx2str( idx ) );
  }

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:
/*--------------------------- PROTECTED TYPES ------------------------------*/

 /// a row of the HQPBlock written on its stage
 /** A row \f$ a^\top x \f$ of the HQPBlock written on its stage \f$ k \f$
  * as \f$ \delta^\top x_k + \eta^\top u_k + \alpha^\top c_k \f$, \f$ \alpha
  * \f$ being its coefficients on \f$ s_{k+1} \f$, so that only \f$ c_k \f$
  * changes with the right-hand sides of the dynamics. */

 struct StageRow
 {
  Index stage = 0;           ///< the stage k of the row
  bool empty = true;         ///< the row has no entries
  bool fits = true;          ///< false if the row has entries out of its stage
  Eigen::RowVectorXd delta;  ///< the coefficients on x_k
  Eigen::RowVectorXd eta;    ///< the coefficients on u_k
  Eigen::RowVectorXd alpha;  ///< the coefficients on s_{k+1}
  };

/*-------------------------- PROTECTED METHODS -----------------------------*/

 /// computes the dynamics and the rows written on the stages
 /** Computes, from the stage structure and the matrices of the HQPBlock,
  * the sizes of the stages, the place of each column in them, the
  * dynamics and the rows of all the levels but that of the dynamics
  * written on their stages; throws std::invalid_argument if the level of
  * the dynamics does not fit [see the general notes]. */

 void build_stages( const HQPBlock & hb );

 /// the groups of the split recursion [see intSplit and intSplitGroup]
 void build_groups( const HQPBlock & hb );

 /// the split of the recursion of the current level, if intSplit
 void set_split( void );

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the row h of the matrix M on the stages
 /** Writes the row h of M (a row of the HQPBlock whose stage, if given, is
  * given_stage, otherwise the size of the stage structure) on its stage. */

 StageRow stage_row( const HQPBlock::SparseMatrix & M , Index h ,
		     Index given_stage ) const;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// brings the trajectory of the StageEQP to the vector of the n columns

 void to_columns( Vec & z ) const;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes stage k of the subproblem, touching it if it has changed
 /** Writes into the StageEQP the data of stage k of the subproblem with the
  * rows of the working set in v_eqp_rows[ k ] and the violated tasks in
  * v_st_viol[ k ], and touches it [see StageEQP::touch()] if they differ
  * from those that are there. */

 void write_stage( Index k );

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// solves the subproblem of the working set and of the violated tasks
 /** Fills the StageEQP with the subproblem of the working set (the rows of
  * v_hard whose flag in work is true, the equality ones always) and of the
  * violated tasks of the level (those whose flag in viol is true), solves
  * it and writes its solution in zbar; updates the inconsistency, the
  * iterations and the counts of the recursion; only the stages whose rows
  * or violated tasks differ from those of the previous subproblem are
  * written anew [see write_stage()], and all of them at the first one of
  * a compute(). If the solution violates a row of the working set by more
  * than dblFeasTol, as rows dependent but for rounding can make it do, it
  * is solved again with the tolerance of the rank decisions multiplied by
  * 100, up to 1e-6. If z and slk are given, the slack of a row at zbar is
  * that slk holds at z minus its product with zbar - z, which is written
  * in v_hs for all the hard rows. */

 void solve_eqp( const std::vector< char > & work ,
		 const std::vector< char > & viol , Vec & zbar ,
		 const Vec * z = nullptr , const Vec_double * slk = nullptr );

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the slack \f$ f - a^\top z \f$ of the hard row t at z

 [[nodiscard]] double hard_slack( Index t , const Vec & z ) const;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the value of the objective of the level at z, without the constant

 [[nodiscard]] double level_objective( const Vec & z ) const;

 /// the same, with e = A_p z - b_p and r = C_p z - d_p given

 [[nodiscard]] double level_objective( const Vec & z , const Vec_double & e ,
				       const Vec_double & r ) const;

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the rows that take the state of the rows in L shifted by one stage
 /** Returns, in increasing order, the inequality rows of the levels up to
  * the current one whose state in the shift by one stage [see
  * intWarmStart] is that of a row in L (their index among the inequality
  * rows of the HQPBlock); if moved, only those that take it from another
  * row. */

 [[nodiscard]] std::vector< Index >
 shift_rows( const std::vector< Index > & L , bool moved = false ) const;

/*--------------------------- PROTECTED FIELDS -----------------------------*/

 int f_warm_start = 1;      ///< intWarmStart
 int f_incremental = 1;     ///< intIncremental
 int f_rank_qr = 1;         ///< intRankQR
 int f_res_update = 0;      ///< intResUpdate
 int f_warm_repair = 0;     ///< intWarmRepair
 int f_split = 0;           ///< intSplit
 int f_split_group = 1;     ///< intSplitGroup
 int f_max_iter = 10000;    ///< intMaxIter
 int f_verb = 0;            ///< intLogVerb
 double f_rank_tol = 0;     ///< dblRankTol
 double f_feas_tol = 1e-9;  ///< dblFeasTol
 double f_dual_tol = 1e-9;  ///< dblDualTol

 bool f_rebuild = true;  ///< the stages are to be computed anew

 // the stage structure, computed by build_stages()
 Index f_N = 0;               ///< the number of stages
 Index f_dyn = 0;             ///< the level of the dynamics
 std::vector< Index > v_ns;   ///< the size of s_k, k = 0 .. N
 std::vector< Index > v_nu;   ///< the size of u_k, k = 0 .. N - 1
 std::vector< Index > v_pos;  ///< the place of each column in s_k, u_k
 std::vector< Mat > v_A;      ///< the A_k of the dynamics
 std::vector< Mat > v_B;      ///< the B_k of the dynamics
 /// for each component of each s_{k+1}, its row in the level of the dynamics
 std::vector< std::vector< Index > > v_dyn_row;
 /// for each component of each s_{k+1}, its coefficient in that row
 std::vector< std::vector< double > > v_dyn_piv;
 std::vector< StageRow > v_eq_rows;  ///< the equality rows on the stages
 std::vector< StageRow > v_in_rows;  ///< the inequality rows on the stages

 // the data of the current compute()
 const HQPBlock * f_hb = nullptr;  ///< the HQPBlock
 Index f_p = 0;                    ///< its current level
 std::vector< Vec > v_c;           ///< the c_k of the dynamics
 /// the 1 / ( W^e a ) of each row of the dynamics, a its pivot
 std::vector< Vec > v_dyn_inv;
 std::vector< Mat > v_Bhat;  ///< the B of the augmented dynamics

 /// a row of a level above the current one, as a hard row
 struct HardRow
 {
  bool eq;     ///< an equality row (always in the working set)
  Index q;     ///< its level
  Index h;     ///< its index among the rows of its kind of its level
  Index i;     ///< its index among the rows of its kind of all levels
  double rhs;  ///< its right-hand side, moved by its fixed slack
  };
 std::vector< HardRow > v_hard;   ///< the hard rows
 std::vector< Index > v_task_in;  ///< the inequality tasks of the level

 StageEQP f_eqp;  ///< the subproblem

 // the split recursion, computed by build_groups()
 bool f_groups_ok = false;  ///< the groups are those of the HQPBlock
 /// the group of each component of each x_k = ( s_k , u_{k-1} )
 std::vector< std::vector< Index > > v_gx;
 std::vector< std::vector< Index > > v_gu;  ///< that of each u_k
 /// for each row of each stage of the subproblem, its place in v_hard
 std::vector< std::vector< Index > > v_eqp_rows;
 /// for each row of each stage of the subproblem, the factor it is divided by
 std::vector< Vec_double > v_eqp_scale;

 // what each stage of the subproblem is made of, by stage
 std::vector< std::vector< Index > > v_st_cols;   ///< the columns
 std::vector< std::vector< Index > > v_st_eq;     ///< the equality tasks
 std::vector< std::vector< Index > > v_st_in;     ///< the inequality tasks
 std::vector< std::vector< Index > > v_st_hard;   ///< the hard rows
 std::vector< std::vector< Index > > v_st_viol;   ///< the violated tasks
 std::vector< char > v_st_stale;  ///< the stage is to be written anew

 // the results
 int f_status = kUnEval;  ///< the status of the last compute()
 bool f_has_sol = false;  ///< a solution is there
 bool f_warm = false;     ///< the last compute() started warm
 bool f_shifted = false;  ///< from the working set shifted by one stage
 int f_repaired = 0;      ///< times the working set was repaired
 bool f_was_split = false;  ///< some subproblem split the recursion
 Index f_split_stage = 0;   ///< the first stage split, J = K_c + 1
 long f_n_refresh = 0;    ///< the residuals computed anew in it
 long f_iter = 0;         ///< the subproblems solved in it
 double f_incons = 0;     ///< the largest inconsistency in it
 long f_steps = 0;        ///< the stages of the recursion done in it
 long f_n_qr = 0;         ///< the QR factorizations computed in it
 long f_n_svd = 0;        ///< the singular value decompositions in it
 double f_value = 0;      ///< the value of the Objective
 Vec f_z;                 ///< the solution
 Index f_sol_level = 0;   ///< the level of the solution

 // the working set and the violated tasks, kept from compute() to compute()
 Index f_ws_level = Inf< Index >();  ///< their level
 std::vector< Index > v_W;           ///< the inequality rows in it
 std::vector< Index > v_V;           ///< the violated tasks of the level

 /// for each hard row, its product with the step of the last subproblem
 Vec_double v_hs;

/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/

 private:
/*-------------------------- PRIVATE METHODS -------------------------------*/

 SMSpp_insert_in_factory_h;  // insert HQPStageSolver in the Solver factory

/*--------------------------------------------------------------------------*/

 };  // end( class( HQPStageSolver ) )

/** @} end( group( HQPStageSolver_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif /* HQPStageSolver.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File HQPStageSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
