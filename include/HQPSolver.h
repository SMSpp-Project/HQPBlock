/*--------------------------------------------------------------------------*/
/*--------------------------- File HQPSolver.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class HQPSolver, a Solver for the hierarchical
 * (lexicographic) Quadratic Program of an HQPBlock that solves its levels
 * one after the other with an inner Solver, moving from a level to the next
 * one by Modification of the same HQPBlock.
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

#ifndef __HQPSolver
 #define __HQPSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "BlockSolverConfig.h"

#include "HQPBlock.h"

#include "Solver.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup HQPSolver_CLASSES Classes in HQPSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS HQPSolver -----------------------------*/
/*--------------------------------------------------------------------------*/
/// a Solver for the hierarchical QP of an HQPBlock, level by level
/** The HQPSolver class implements the Solver interface for the hierarchical
 * (lexicographic) Quadratic Program of an HQPBlock [see HQPBlock.h]: the
 * levels \f$ p = 0 , \ldots , P - 1 \f$ are solved one after the other,
 * each \f$ (L_p) \f$ being
 *
 * \f[
 *   \min \Big\{ \, \tfrac{1}{2} \| v_p \|^2 + \tfrac{1}{2} \| w_p \|^2 +
 *         \tfrac{\varepsilon}{2} \| x - c_p \|^2 \;:\;
 *         v_q = v^*_q \,,\, w_q = w^*_q \;\; q < p \,,\;
 *         \mbox{the rows of all the levels} \, \Big\} \;\;,
 * \f]
 *
 * by an inner Solver attached to the same HQPBlock, a different one for
 * each level (or the same one for all of them, with intOneInner [see
 * set_par()]). The inner Solver is any Solver that can deal with a convex
 * QP with linear constraints (e.g., a :MILPSolver); all those of the levels
 * are created through the Solver factory out of the same BlockSolverConfig,
 * whose filename is the string parameter strInnerBSC [see set_par()], its
 * first Solver being used, together with its ComputeConfig, unless
 * vintLevelBSCfg gives level p a BlockSolverConfig of its own out of
 * vstrInnerCfg [see set_par( std::vector< int > )], e.g., to have a dense
 * active-set Solver on the small levels and another one on a large level,
 * or HQPStageSolver on the levels where it applies.
 * That of level 0 is created as soon as both the Block and its
 * BlockSolverConfig are there, that of level p > 0 the first time
 * compute() reaches level p, and it then loads the HQPBlock as it is.
 *
 * The inner Solvers are attached to the HQPBlock with set_Block() but not
 * registered to it: it is the HQPSolver, registered to the HQPBlock, that
 * receives the Modification of the HQPBlock and passes each of them on to
 * all the inner Solvers, so that each one, when it solves its level, has
 * the HQPBlock as it is then. A compute() is:
 *
 * - the HQPBlock is brought to the problem of level 0 [see
 *   HQPBlock::reset_levels()], with the rows of the lower levels enforced
 *   or relaxed according to intRelaxLower;
 *
 * - for each level p, the inner Solver of level p solves \f$ (L_p) \f$ and
 *   writes its solution into the HQPBlock, whose slacks of level p are then
 *   fixed at their values at that \f$ x \f$ and the slacks of level p + 1
 *   enter the Objective [see HQPBlock::next_level()].
 *
 * All the changes are Modification of the same HQPBlock, so an inner
 * Solver that re-optimizes (e.g., an active-set one, which keeps its
 * working set) starts the solve of its level from its solution of the same
 * level in the previous compute(), e.g., in a Model Predictive Control
 * scheme whose steps change \f$ b_p \f$, \f$ d_p \f$, \f$ A_p \f$ and
 * \f$ C_p \f$ with the methods of the HQPBlock: two consecutive steps have
 * close problems at the same level, while two levels of the same step have
 * different objectives and slacks fixed, but the solution of a level is
 * feasible for the next one, from which a single inner Solver for all the
 * levels (intOneInner) starts (with vintLevelBSCfg, from its solution of
 * the last level it has solved, which need not be feasible if another
 * inner Solver has solved the levels in between); the iterations of all
 * the inner Solvers in the last compute() are given by
 * get_elapsed_iterations().
 *
 * With intProxCenter == 1 the center of the regularization of the HQPBlock
 * is \f$ c_0 = 0 \f$ at level 0 and \f$ c_p = x^*_{p-1} \f$, the solution
 * of the previous level, afterwards: if \f$ \varepsilon > 0 \f$, each level
 * then gives the solution of the classical approach that solves level p in
 * the null space of the equality tasks of the higher levels, with the
 * regularization of the step from the previous solution [see HQPBlock.h].
 * With intProxCenter == 0 the center is 0 at all the levels.
 *
 * After compute() the solution of each level solved is available [see
 * get_level_x(), get_level_value(), get_level_v() and
 * get_level_w()], and the
 * HQPBlock is left in the state of the last level solved (its slacks of the
 * previous levels fixed), which the next compute() resets.
 *
 * All that the HQPSolver uses of the HQPBlock is in the interface
 * HQPLevelBlock, and the Block can be any :HQPLevelBlock: e.g., an
 * HQPDistBlock, where the hierarchy is split among sub-Blocks, one for each
 * robot of a multi-robot Model Predictive Control, and the inner Solver is
 * either one that solves the whole tree (e.g., a :MILPSolver) or one that
 * decomposes it (e.g., a LagrangianDualSolver).
 *
 * Besides its own parameters, the HQPSolver listens to intLogVerb: if
 * positive, a line for each level is printed on the log [see set_log()],
 * with its status, its value, the iterations of the inner Solver and the
 * seconds (wall clock) spent on it and, if the Block is an HQPBlock, the
 * passes of separation [see HQPBlock::get_num_separations()] and the lazy
 * hard rows and the cuts in the model at its end, and the implied rows of
 * the terms if it separates them [see HQPBlock::has_implied()]; the line
 * of a level whose inner Solver fails is "level p status s stopped", p
 * and s in the same columns as in the others. */

class HQPSolver : public Solver
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*---------------------------- PUBLIC TYPES --------------------------------*/

 using Vec_double = std::vector< double >;  ///< a vector of double

 /// public enum for the int parameters of HQPSolver
 enum int_par_type_HQPS {
  intProxCenter = intLastAlgPar ,  ///< center at the previous solution
  intRelaxLower ,                  ///< relax the rows of the lower levels
  intLevelScale ,                  ///< each level solved at value about 1
  intOneInner ,                    ///< one inner Solver for all the levels
  intMergeZero ,                   ///< merge the levels zero before
  intLastHQPSPar  ///< first allowed int parameter for derived classes
  };

 /// public enum for the double parameters of HQPSolver
 enum dbl_par_type_HQPS {
  dblSlackTol = dblLastAlgPar ,  ///< tolerance on the fixed w
  dblSlackRelTol ,               ///< relative tolerance on the fixed w
  dblMergeTol ,                  ///< the slacks of a level that is zero
  dblLastHQPSPar  ///< first allowed double parameter for derived classes
  };

 /// public enum for the string parameters of HQPSolver
 enum str_par_type_HQPS {
  strInnerBSC = strLastAlgPar ,  ///< BlockSolverConfig of the inner one
  strLastHQPSPar  ///< first allowed string parameter for derived classes
  };

 /// public enum for the vector-of-int parameters of HQPSolver
 enum vint_par_type_HQPS {
  vintLevelBSCfg = vintLastAlgPar ,
  ///< parameter for associating levels to BlockSolverConfig
  /**< The vector vintLevelBSCfg, if nonempty, maps the BlockSolverConfig
   * constructed with the filenames out of the parameter vstrInnerCfg [see]
   * into the levels of the hierarchy; see set_par( std::vector< int > )
   * for details. */

  vintLastHQPSPar  ///< first allowed vector-of-int parameter for derived
                   ///< classes
  };

 /// public enum for the vector-of-string parameters of HQPSolver
 enum vstr_par_type_HQPS {
  vstrInnerCfg = vstrLastAlgPar ,
  ///< parameter for "the cache of Configurations"

  vstrLastHQPSPar  ///< first allowed vector-of-string parameter for
                   ///< derived classes
  };

/*---------------------- CONSTRUCTOR AND DESTRUCTOR ------------------------*/
 /// constructor: the HQPSolver has no Block and no inner Solver

 HQPSolver( void ) : Solver() , f_bsc( nullptr ) , f_prox( 0 ) ,
  f_relax( 1 ) , f_scale( 0 ) , f_one( 0 ) , f_merge( 0 ) , f_verb( 0 ) ,
  f_tol( 0 ) , f_rel( 0 ) , f_mtol( 1e-9 ) ,
  f_status( kUnEval ) ,
  f_iter( 0 ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// destructor: deletes the inner Solver and the BlockSolverConfig

 ~HQPSolver() override;

/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
 /// sets the Block, which compute() requires to be an :HQPLevelBlock
 /** Sets the Block of the HQPSolver; if the BlockSolverConfig of the inner
  * Solver is known, the inner Solver is created and attached to it. */

 void set_Block( Block * block ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 using Solver::set_par;  // restore the hidden overloaded methods
 using Solver::get_int_par;
 using Solver::get_dbl_par;
 using Solver::get_str_par;
 using Solver::get_vint_par;
 using Solver::get_vstr_par;

 /// sets the int parameters of HQPSolver
 /** Sets the int parameters specific of HQPSolver:
  *
  * - intProxCenter [0]: if 1, the center of the regularization of the
  *   HQPBlock is moved to the solution of the previous level (and to 0 at
  *   level 0), if 0 it is 0 at all the levels;
  *
  * - intRelaxLower [1]: if 0, the rows of the levels below the
  *   current one are enforced, their slacks free and out of the Objective;
  *   if 1, they are relaxed and their slacks fixed to 0 [see
  *   HQPBlock::reset_levels()]; either way they constrain nothing and the
  *   solution is the same, but with 1 the slacks of the lower levels are
  *   fixed rather than free and, if \f$ \varepsilon > 0 \f$, the Hessian
  *   of \f$ (L_p) \f$ in the free columns is positive definite, which some
  *   inner Solvers require;
  *
  * - intLevelScale [0]: if 1, the Objective of level p is multiplied by
  *   \f$ 1 / f_p \f$ [see HQPLevelBlock::set_objective_scale()], \f$ f_p
  *   \f$ being the value of its Objective (the slacks and the
  *   regularization) at its solution, not a bound of the inner Solver, in
  *   the previous compute() or, the first time, the one found solving it
  *   unscaled, after which the level is solved again if \f$ f_p < 0.1
  *   \f$; if 2, the first time the level is rather scaled by \f$ 1 /
  *   \bar{f}_p \f$, \f$ \bar{f}_p \f$ being the value of the slacks
  *   of the levels up to p at the solution of the previous level, where
  *   level p starts [see HQPLevelBlock::level_slacks()], and solved again
  *   if \f$ f_p < \bar{f}_p / 10 \f$, so that a level of large value is
  *   not solved unscaled either (e.g., a conic inner Solver, which writes
  *   the quadratic Objective as a rotated cone \f$ ( \tau , 1/2 , \dots
  *   ) \f$, may stall on a value \f$ \tau \f$ of \f$ 10^5 \f$ that
  *   it solves at \f$ \tau \f$ about 1); if the inner Solver fails
  *   when a level is solved again, the solution of its first solve is
  *   kept; a level whose Objective is below 1e-10 is not scaled.
  *   Nothing changes but the scale of the value that the inner Solver
  *   sees, which is about 1, whence its tolerances, often absolute ones
  *   in practice (a value relative to max( 1 , | f | ), a feasibility
  *   tolerance), are relative to the level: e.g., a decomposition whose
  *   levels have values of 1e-6 otherwise stops at a gap of the order
  *   of the value itself;
  *
  * - intOneInner [0]: if 1, the inner Solver of level 0 solves all the
  *   levels, each one starting from the solution of the previous level,
  *   which is feasible for it since the slacks of that level are fixed at
  *   their values there; if 0, each level has an inner Solver of its own,
  *   which starts from its solution of the same level in the previous
  *   compute(). With vintLevelBSCfg [see set_par( std::vector< int > )],
  *   1 means one inner Solver for each BlockSolverConfig, that of the
  *   first level which has it, solving all the levels which have it, each
  *   one starting from its solution of the last level it has solved, which
  *   need not be feasible if another inner Solver has solved the levels in
  *   between;
  *
  * - intMergeZero [0]: if 1 or 2, a level q that was zero at the previous
  *   compute(), i.e., ended with kOK and all of its slacks within
  *   dblMergeTol, is not solved but merged into the next one, its slacks
  *   fixed at 0 (those of the inequality rows at dblSlackTol) and its rows
  *   enforced [see HQPLevelBlock::skip_level()]: if level q is zero over
  *   the solutions of the levels above, i.e., if they satisfy all of its
  *   tasks, the solutions of level q are exactly the points there that
  *   satisfy them, and level q + 1 over them is level q + 1 with the tasks
  *   of q as hard rows, which is infeasible if and only if level q is not
  *   zero; with 1 only the leading run of such levels is merged (e.g., the
  *   levels of the joint limits and of the collisions of a Model
  *   Predictive Control, zero at every step), with 2 every one but the
  *   last level. If the level solved after merged ones does not end with
  *   kOK, e.g., infeasible as a merged level is not zero any longer, the
  *   cascade is solved anew without merging in the same compute(). A
  *   merged level gets the status, and the solution, of the level it is
  *   merged into, and its slacks there. Nothing is merged at the first
  *   compute(), and nothing by a Block that does not support it. With
  *   \f$ \varepsilon > 0 \f$ a merged level has slacks exactly 0, while
  *   \f$ (L_q) \f$ may leave slacks of order \f$ \varepsilon \f$, so
  *   the solution may change by as much; with intProxCenter == 1 the next
  *   level has the center of the regularization at the solution of the
  *   last level solved. */

 void set_par( idx_type par , int value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the double parameters of HQPSolver
 /** Sets the double parameters specific of HQPSolver:
  *
  * - dblSlackTol [0]: the tolerance \f$ \tau \geq 0 \f$ added to the
  *   slacks \f$ w_p \f$ when they are fixed [see HQPBlock::next_level()];
  *
  * - dblSlackRelTol [0]: the relative tolerance \f$ \delta \geq 0 \f$
  *   by which the slacks \f$ w_p \f$ are multiplied, as \f$ 1 + \delta
  *   \f$, when they are fixed [see HQPBlock::next_level()], so that a
  *   level keeps the higher ones within a fraction \f$ \delta \f$ of their
  *   excess over the right-hand side, whatever their scale (e.g., 0.03, as
  *   the relaxation of 3% of the objectives already optimised in the
  *   lexicographic planning of radiotherapy). With \f$ \delta = \tau = 0
  *   \f$ the problem of the next level has no interior, which an interior
  *   point inner Solver may not cope with;
  *
  * - dblMergeTol [1e-9]: the largest absolute value of a slack of a
  *   level, at the previous compute(), by which intMergeZero takes the
  *   level as zero. */

 void set_par( idx_type par , double value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the string parameters of HQPSolver
 /** Sets the string parameters specific of HQPSolver:
  *
  * - strInnerBSC [""]: the name of the file out of which the
  *   BlockSolverConfig of the inner Solver is deserialized; the inner Solver
  *   is (re)created as soon as both it and the Block are there. */

 void set_par( idx_type par , std::string && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the vector-of-int parameters of HQPSolver
 /** Sets the vector-of-int parameters specific of HQPSolver:
  *
  * - vintLevelBSCfg [empty]: if non-empty(), this maps the
  *   BlockSolverConfig created according to vstrInnerCfg [see] into the
  *   levels of the hierarchy: vintLevelBSCfg[ p ] = k means that the inner
  *   Solver of level p is the first Solver of the BlockSolverConfig
  *   created using the k-th position in vstrInnerCfg, with its
  *   ComputeConfig. If k is not a valid position into
  *   vstrInnerCfg (it is negative or >= vstrInnerCfg.size()), or the
  *   corresponding Configuration is not a BlockSolverConfig, then the inner
  *   Solver of level p is that of strInnerBSC. The levels p >=
  *   vintLevelBSCfg.size() have the inner Solver of strInnerBSC, and the
  *   entries beyond the number of levels are ignored. If the value differs
  *   from the current one, the inner Solvers are dropped, and created anew
  *   as for strInnerBSC [see set_par( std::string )]; otherwise nothing
  *   happens, and each inner Solver keeps its state. */

 void set_par( idx_type par , std::vector< int > && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the vector-of-string parameters of HQPSolver
 /** Sets the vector-of-string parameters specific of HQPSolver:
  *
  * - vstrInnerCfg [empty]: if non-empty(), this has to contain a vector of
  *   filenames out of which a vector of Configuration is created; this is a
  *   "cache" of Configurations, whose BlockSolverConfig are given to the
  *   levels by vintLevelBSCfg [see set_par( std::vector< int > )]. A
  *   filename out of which no Configuration can be created makes it throw
  *   std::invalid_argument, as strInnerBSC does. If the value differs from
  *   the current one, the inner Solvers are dropped, and created anew as
  *   for strInnerBSC [see set_par( std::string )]; otherwise nothing
  *   happens, and each inner Solver keeps its state. */

 void set_par( idx_type par , std::vector< std::string > && value )
  override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// receives a Modification of the HQPBlock and passes it to the inner ones
 /** Passes the Modification to all the inner Solvers, but for an
  * NBModification of the HQPBlock: the HQPBlock has been (or is about to
  * be) built anew, so the inner Solvers are dropped at once, while what
  * they were built on may still be there [see HQPDistBlock::set_A()], and
  * created anew by the next compute(). */

 void add_Modification( sp_Mod & mod ) override {
  if( f_no_Mod )
   return;
  if( std::dynamic_pointer_cast< const NBModification >( mod ) &&
      ( mod->get_Block() == f_Block ) ) {
   drop_inner();
   return;
   }
  for( auto s : v_inner )
   if( s )
    s->add_Modification( mod );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the log, which is also that of the inner Solver of every level
 /** Sets the log of this HQPSolver and of the inner Solver of every level,
  * both those already there and those created afterwards [see
  * get_inner_Solver()]. */

 void set_log( std::ostream * log_stream = nullptr ) override {
  Solver::set_log( log_stream );
  for( auto s : v_inner )
   if( s )
    s->set_log( log_stream );
  }

/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
 /// solves the levels of the HQPBlock one after the other
 /** Solves the levels of the HQPBlock one after the other as described in
  * the general notes. Returns kOK if all the levels have been solved with
  * kOK, the first other status in [ kOK , kError ) returned by the inner
  * Solver if all the levels have been solved but some not with kOK, and
  * otherwise the status of the level where the process stopped (kError if
  * there is no HQPBlock or no inner Solver), the solutions of the levels
  * before that one being available. A level solved with kOK whose solution
  * violates a nonlinear hard row imposed by cuts, or a lazy linear hard
  * row or an implied row out of the model, beyond the tolerance of the
  * separation [see HQPBlock::cut_rows_hold()], e.g., because the loop of
  * solves of the inner Solver has stopped at its largest number of passes,
  * counts as solved with kStopIter. An exception thrown by an inner
  * Solver (e.g., one that does not apply to the HQPBlock) is passed on,
  * the HQPSolver being left unlocked. */

 int compute( bool changedvars = true ) override;

/*---------------------- METHODS FOR READING RESULTS -----------------------*/
 /// returns the value of the last level solved
 /** Returns \f$ \| v_p \|^2 / 2 + \| w_p \|^2 / 2 \f$ for the last level p
  * solved by the last compute() (+ infinity if none), the regularization
  * excluded. */

 [[nodiscard]] OFValue get_var_value( void ) override {
  return( v_val.empty() ? Inf< OFValue >() : v_val.back() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if at least level 0 has been solved

 [[nodiscard]] bool has_var_solution( void ) override {
  return( ! v_xl.empty() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the solution of the last level solved into the HQPBlock
 /** Writes into the ColVariable of the HQPBlock the \f$ x \f$ of the last
  * level solved and the slacks of all the levels solved. */

 void get_var_solution( Configuration * solc = nullptr ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of levels solved by the last compute()

 [[nodiscard]] Index get_num_solved_levels( void ) const {
  return( v_xl.size() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the status of the inner Solver at each level tried

 [[nodiscard]] const std::vector< int > & get_level_status( void ) const {
  return( v_stat );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the \f$ x \f$ of the solution of level p

 [[nodiscard]] const Vec_double & get_level_x( Index p ) const {
  return( v_xl.at( p ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns \f$ \| v_p \|^2 / 2 + \| w_p \|^2 / 2 \f$ at the solution of p

 [[nodiscard]] double get_level_value( Index p ) const {
  return( v_val.at( p ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the slacks \f$ v_p \f$ at the solution of level p
 /** Returns the slacks \f$ W^e_p ( A_p x - b_p ) \f$ of level p at the
  * \f$ x \f$ of the solution of level p, i.e., the values at which they are
  * fixed for the next levels. */

 [[nodiscard]] const Vec_double & get_level_v( Index p ) const {
  return( v_vl.at( p ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the slacks \f$ w_p \f$ at the solution of level p
 /** Returns the slacks \f$ \max \{ 0 , W^i_p ( C_p x - d_p ) \} \f$ of
  * level p at the \f$ x \f$ of the solution of level p, i.e., the values at
  * which they are fixed for the next levels (but for dblSlackTol). */

 [[nodiscard]] const Vec_double & get_level_w( Index p ) const {
  return( v_wl.at( p ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the iterations of the inner Solvers in the last compute()
 /** Returns the sum over the levels solved by the last compute() of the
  * get_elapsed_iterations() of the inner Solver of each level. */

 [[nodiscard]] long get_elapsed_iterations( void ) const override {
  return( f_iter );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the inner Solver of level p (nullptr if there is none)
 /** Returns the inner Solver of level p, nullptr if it has not been created
  * yet [see create_inner()] or, with intOneInner, if level p is solved by
  * that of a previous level; that of level 0 is there as soon as the
  * HQPSolver has both the Block and a BlockSolverConfig with a Solver [see
  * new_inner()]. */

 [[nodiscard]] Solver * get_inner_Solver( Index p = 0 ) const {
  return( p < v_inner.size() ? v_inner[ p ] : nullptr );
  }

/*----------------- METHODS FOR HANDLING THE PARAMETERS --------------------*/
 /// returns the number of int parameters, those of Solver included

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastHQPSPar ) );
  }

 /// returns the number of double parameters, those of Solver included

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastHQPSPar ) );
  }

 /// returns the number of string parameters, those of Solver included

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( idx_type( strLastHQPSPar ) );
  }

 /// returns the number of vector-of-int parameters (Solver's included)

 [[nodiscard]] idx_type get_num_vint_par( void ) const override {
  return( idx_type( vintLastHQPSPar ) );
  }

 /// returns the number of vector-of-string parameters (Solver's included)

 [[nodiscard]] idx_type get_num_vstr_par( void ) const override {
  return( idx_type( vstrLastHQPSPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the default value of the int parameter par [see set_par()]

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  if( par == intProxCenter )
   return( 0 );
  if( par == intRelaxLower )
   return( 1 );
  if( par == intLevelScale )
   return( 0 );
  if( par == intOneInner )
   return( 0 );
  if( par == intMergeZero )
   return( 0 );
  return( Solver::get_dflt_int_par( par ) );
  }

 /// returns the default value of the double parameter par

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  if( ( par == dblSlackTol ) || ( par == dblSlackRelTol ) )
   return( 0 );
  if( par == dblMergeTol )
   return( 1e-9 );
  return( Solver::get_dflt_dbl_par( par ) );
  }

 /// returns the default value of the string parameter par

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override {
  static const std::string empty;
  if( par == strInnerBSC )
   return( empty );
  return( Solver::get_dflt_str_par( par ) );
  }

 /// returns the default value of the vector-of-int parameter par

 [[nodiscard]] const std::vector< int > & get_dflt_vint_par( idx_type par )
  const override {
  static const std::vector< int > _empty;
  if( par == vintLevelBSCfg )
   return( _empty );
  return( Solver::get_dflt_vint_par( par ) );
  }

 /// returns the default value of the vector-of-string parameter par

 [[nodiscard]] const std::vector< std::string > & get_dflt_vstr_par(
                                             idx_type par ) const override {
  static const std::vector< std::string > _empty;
  if( par == vstrInnerCfg )
   return( _empty );
  return( Solver::get_dflt_vstr_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the current value of the int parameter par

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  if( par == intProxCenter )
   return( f_prox );
  if( par == intRelaxLower )
   return( f_relax );
  if( par == intLevelScale )
   return( f_scale );
  if( par == intOneInner )
   return( f_one );
  if( par == intMergeZero )
   return( f_merge );
  if( par == intLogVerb )
   return( f_verb );
  return( Solver::get_int_par( par ) );
  }

 /// returns the current value of the double parameter par

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  if( par == dblSlackTol )
   return( f_tol );
  if( par == dblSlackRelTol )
   return( f_rel );
  if( par == dblMergeTol )
   return( f_mtol );
  return( Solver::get_dbl_par( par ) );
  }

 /// returns the current value of the string parameter par

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override {
  if( par == strInnerBSC )
   return( f_bsc_name );
  return( Solver::get_str_par( par ) );
  }

 /// returns the current value of the vector-of-int parameter par

 [[nodiscard]] const std::vector< int > & get_vint_par( idx_type par )
  const override {
  if( par == vintLevelBSCfg )
   return( v_LevelBSCfg );
  return( Solver::get_vint_par( par ) );
  }

 /// returns the current value of the vector-of-string parameter par

 [[nodiscard]] const std::vector< std::string > & get_vstr_par( idx_type par )
  const override {
  if( par == vstrInnerCfg )
   return( v_FCfg );
  return( Solver::get_vstr_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the index of the int parameter with the given name

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  if( name == "intProxCenter" )
   return( intProxCenter );
  if( name == "intRelaxLower" )
   return( intRelaxLower );
  if( name == "intLevelScale" )
   return( intLevelScale );
  if( name == "intOneInner" )
   return( intOneInner );
  if( name == "intMergeZero" )
   return( intMergeZero );
  return( Solver::int_par_str2idx( name ) );
  }

 /// returns the index of the double parameter with the given name

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  if( name == "dblSlackTol" )
   return( dblSlackTol );
  if( name == "dblSlackRelTol" )
   return( dblSlackRelTol );
  if( name == "dblMergeTol" )
   return( dblMergeTol );
  return( Solver::dbl_par_str2idx( name ) );
  }

 /// returns the index of the string parameter with the given name

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override {
  if( name == "strInnerBSC" )
   return( strInnerBSC );
  return( Solver::str_par_str2idx( name ) );
  }

 /// returns the index of the vector-of-int parameter with the given name

 [[nodiscard]] idx_type vint_par_str2idx( const std::string & name )
  const override {
  if( name == "vintLevelBSCfg" )
   return( vintLevelBSCfg );
  return( Solver::vint_par_str2idx( name ) );
  }

 /// returns the index of the vector-of-string parameter with the given name

 [[nodiscard]] idx_type vstr_par_str2idx( const std::string & name )
  const override {
  if( name == "vstrInnerCfg" )
   return( vstrInnerCfg );
  return( Solver::vstr_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the name of the int parameter with the given index

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::string pars[] = { "intProxCenter" ,
                                      "intRelaxLower" ,
                                      "intLevelScale" ,
                                      "intOneInner" ,
                                      "intMergeZero" };
  if( ( idx >= intProxCenter ) && ( idx < intLastHQPSPar ) )
   return( pars[ idx - intProxCenter ] );
  return( Solver::int_par_idx2str( idx ) );
  }

 /// returns the name of the double parameter with the given index

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  static const std::string pars[] = { "dblSlackTol" , "dblSlackRelTol" ,
                                      "dblMergeTol" };
  if( ( idx >= dblSlackTol ) && ( idx < dblLastHQPSPar ) )
   return( pars[ idx - dblSlackTol ] );
  return( Solver::dbl_par_idx2str( idx ) );
  }

 /// returns the name of the string parameter with the given index

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override {
  static const std::string par = "strInnerBSC";
  if( idx == strInnerBSC )
   return( par );
  return( Solver::str_par_idx2str( idx ) );
  }

 /// returns the name of the vector-of-int parameter with the given index

 [[nodiscard]] const std::string & vint_par_idx2str( idx_type idx )
  const override {
  static const std::string _vintLevelBSCfg = "vintLevelBSCfg";
  if( idx == vintLevelBSCfg )
   return( _vintLevelBSCfg );
  return( Solver::vint_par_idx2str( idx ) );
  }

 /// returns the name of the vector-of-string parameter with the given index

 [[nodiscard]] const std::string & vstr_par_idx2str( idx_type idx )
  const override {
  static const std::string _vstrInnerCfg = "vstrInnerCfg";
  if( idx == vstrInnerCfg )
   return( _vstrInnerCfg );
  return( Solver::vstr_par_idx2str( idx ) );
  }

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/

 /// creates the inner Solver of level 0 [see new_inner()]
 /** Creates the inner Solver of level 0 with new_inner(), whose exceptions
  * go through; if it returns nullptr there is no inner Solver, and
  * compute() returns kError. */

 void create_inner( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the position in vstrInnerCfg of the BlockSolverConfig of p
 /** Returns the position k in vstrInnerCfg of the BlockSolverConfig of
  * level p [see set_par( std::vector< int > )], -1 if level p has that of
  * strInnerBSC. */

 [[nodiscard]] int level_BSCfg( Index p ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// creates the inner Solver of level p and attaches it
 /** Creates, through the Solver factory [see Solver::new_Solver()], the
  * first Solver of the BlockSolverConfig of level p [see level_BSCfg()],
  * configures it with its ComputeConfig, attaches it to the Block (without
  * registering it) and gives it the log of the HQPSolver, if any; returns
  * nullptr if there is no Block, no BlockSolverConfig or no Solver in it.
  * What Solver::new_Solver() throws goes through, e.g.,
  * std::invalid_argument if the Solver is not in the build (nor built by
  * the resolver of the core), as does what its constructor or its
  * ComputeConfig throw. */

 Solver * new_inner( Index p = 0 );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// detaches and deletes the inner Solvers, if any

 void drop_inner( void );

/*--------------------------- PROTECTED FIELDS -----------------------------*/

 std::string f_bsc_name;      ///< filename of the inner BlockSolverConfig
 BlockSolverConfig * f_bsc;   ///< the inner BlockSolverConfig
 std::vector< Solver * > v_inner;        ///< the inner Solver of each level

 std::vector< std::string > v_FCfg;      ///< vstrInnerCfg
 std::vector< Configuration * > v_Cfg;   ///< the "Configuration cache"
 std::vector< int > v_LevelBSCfg;        ///< vintLevelBSCfg

 int f_prox;                  ///< intProxCenter
 int f_relax;                 ///< intRelaxLower
 int f_scale;                 ///< intLevelScale
 int f_one;                   ///< intOneInner
 int f_merge;                 ///< intMergeZero
 int f_verb;                  ///< intLogVerb
 double f_tol;                ///< dblSlackTol
 double f_rel;                ///< dblSlackRelTol
 double f_mtol;               ///< dblMergeTol

 int f_status;                ///< status of the last compute()
 long f_iter;                 ///< iterations of the inner Solvers in it
 std::vector< int > v_stat;   ///< status of each level tried
 std::vector< Vec_double > v_xl;  ///< x of each level solved
 std::vector< Vec_double > v_vl;  ///< v of each level solved
 std::vector< Vec_double > v_wl;  ///< w of each level solved
 Vec_double v_val;            ///< value of each level solved
 Vec_double v_obj;            ///< its Objective, with intLevelScale
 Vec_double v_prev;           ///< that of the previous compute()

/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/

 private:

/*-------------------------- PRIVATE METHODS -------------------------------*/

 SMSpp_insert_in_factory_h;  // insert HQPSolver in the Solver factory

/*--------------------------------------------------------------------------*/

 };  // end( class( HQPSolver ) )

/** @} end( group( HQPSolver_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* HQPSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------------- End File HQPSolver.h ---------------------------*/
/*--------------------------------------------------------------------------*/
