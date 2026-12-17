/*--------------------------------------------------------------------------*/
/*------------------------- File HQPDAQPSolver.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class HQPDAQPSolver, a Solver for the whole
 * hierarchical (lexicographic) Quadratic Program of an HQPBlock by the
 * hierarchical mode of DAQP, which keeps its workspace from a compute() to
 * the next one and changes in it only what the data of the HQPBlock have
 * changed.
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

#ifndef __HQPDAQPSolver
 #define __HQPDAQPSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <memory>

#include "HQPSolver.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup HQPDAQPSolver_CLASSES Classes in HQPDAQPSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS HQPDAQPSolver ----------------------------*/
/*--------------------------------------------------------------------------*/
/// a Solver for the whole hierarchical QP of an HQPBlock by DAQP
/** The HQPDAQPSolver class solves the hierarchical (lexicographic) Quadratic
 * Program of an HQPBlock [see HQPBlock.h] as a whole, by the hierarchical
 * mode of the dual active-set method DAQP [see
 *
 *   D. Arnstrom, A. Bemporad, D. Axehill, "A dual active-set solver for
 *   embedded quadratic programming using recursive LDL^T updates", IEEE
 *   Transactions on Automatic Control 67(8):4362-4369, 2022, doi
 *   10.1109/TAC.2022.3176430],
 *
 * rather than level by level with an inner Solver as the HQPSolver it
 * derives from, whose interface it keeps for the results [see
 * get_level_value()]. DAQP is given, in this order, the hard rows of the
 * HQPBlock [see HQPBlock::HardRows], as the hard level of its hierarchy,
 * and then the rows of each level \f$ p \f$,
 *
 * \f[
 *   W^e_p A_p x = W^e_p b_p \;\;,\qquad W^i_p C_p x \leq W^i_p d_p \;\;,
 * \f]
 *
 * as a soft level, whose violation \f$ s \f$ costs \f$ \tfrac{1}{2} \| s
 * \|^2 \f$, together with the objective \f$ \tfrac{\varepsilon}{2} \sum_j
 * r_j x_j^2 \f$; DAQP then minimizes the violation of the rows of each
 * level in turn, the violations of the previous ones being fixed at their
 * optimum, i.e., each level is \f$ (L_p) \f$ of the HQPBlock with the center
 * of the regularization at 0, that of an HQPSolver with intProxCenter == 0
 * and either value of intRelaxLower. If \f$ \varepsilon = 0 \f$, the weight
 * of the regularization is rather dblZeroReg, DAQP requiring a positive
 * definite Hessian in its hierarchical mode.
 *
 * Only the data of the HQPBlock are read, through its methods, and not its
 * abstract representation: the state of its levels and its center of the
 * regularization, which an HQPSolver attached to the same HQPBlock moves,
 * are ignored, and its linear hard inequality rows are all given to DAQP,
 * whether they are in the abstract representation, lazy or bounds [see
 * HQPBlock::generate_abstract_constraints()]. The rows are dense in DAQP,
 * hence the HQPDAQPSolver is meant for hierarchies of moderate size, e.g.,
 * those of a Model Predictive Control.
 *
 * The workspace of DAQP is set up by the first compute() and kept: an
 * HQPBlockMod, which the HQPBlock issues when the data of its linear rows
 * change (e.g., HQPBlock::set_A()), makes the
 * next compute() compare the rows with those in the workspace and form
 * again only the rows that differ, \f$ M_i = a_i R^{-1} / \| a_i R^{-1} \|
 * \f$ with \f$ R^\top R \f$ the diagonal Hessian, rather than the whole
 * matrix of the dual; the right-hand sides are read anew by every compute(),
 * which costs a pass over the rows. The workspace is set up anew only if the
 * sizes, \f$ \varepsilon \f$ or the weights \f$ r_j \f$ change, or after an
 * NBModification. The rows in the working set at the end of a compute()
 * keep their mark in DAQP, and with intWarmStart == 1 the next compute()
 * starts the solve of each level with those of the level that are still
 * there; if a warm-started solve fails, it is repeated once from no working
 * set. The factorization of the working set is rebuilt by DAQP itself at
 * the start of each level.
 *
 * After compute() the results are those of an HQPSolver: the slacks and
 * the value of each level [see get_level_v(), get_level_w() and
 * get_level_value()], read from the bounds of its rows, which DAQP moves by
 * the slacks to fix them, i.e., at the solution of that level (at the
 * final one for a level after the last that DAQP solves, when no degree of
 * freedom is left), and get_level_x( p ), which for every level p is the
 * solution \f$ x \f$ of the whole hierarchy, the only one that DAQP gives;
 * get_var_solution() writes it in the HQPBlock with the slacks of all the
 * levels. DAQP gives no multipliers of the rows in its hierarchical mode,
 * hence there is no dual solution.
 *
 * The levels are solved on the workspace of DAQP by its own primitives
 * (daqp_ldp() on the rows up to the current level, the rows of the level
 * soft), as daqp_hiqp() does but for one thing: daqp_hiqp() fixes the slack
 * of an equality row only on the side that the row violates, i.e., \f$ 0
 * \leq v_i \leq v^*_i \f$, so that the next levels may still reduce it and
 * solve a relaxed hierarchy, while here both bounds of the row go to its
 * value, i.e., \f$ v_i = v^*_i \f$, exactly as in an HQPSolver; this also
 * keeps the equality rows of the hard rows and of the levels solved as
 * equalities in the working set.
 *
 * With intOptFace == 1 each level but the last is moreover reduced to its
 * optimal face before the next one. Let \f$ \hat{y}^q \f$ be an optimal
 * multiplier of level \f$ q \f$ without the regularization, i.e., its
 * slacks on the rows of the level (the multiplier of a row of the level
 * is its slack) and the multipliers of the hard rows and of the rows of
 * the levels above; since \f$ x \f$ is not in the objective of the level,
 * \f$ G^\top \hat{y}^q = 0 \f$ and \f$ \sum_i \hat{y}^q_i ( g_i x - r_i
 * ) = 0 \f$ for every \f$ x \f$, with \f$ g_i x \leq r_i \f$ the rows,
 * so that every row in the support of \f$ \hat{y}^q \f$ holds as an
 * equality on the whole set of the solutions of the level (complementarity
 * with every optimal \f$ x \f$ [see
 *
 *   O.L. Mangasarian, "A simple characterization of solution sets of
 *   convex programs", Operations Research Letters 7(1):21-26, 1988]),
 *
 * and that these rows are linearly dependent; left as inequalities, they
 * make the working set of the next levels degenerate, and their
 * multipliers unbounded along \f$ \hat{y}^q \f$, on which DAQP may cycle.
 * Hence the level is first solved again centered at its solution until
 * the steps are small (proximal point iterations, at most 20, until the
 * squared step is below \f$ 10^{-12} \f$ times the squared norm of the
 * center), whose limit solves it without the regularization and whose
 * multipliers are \f$ \hat{y}^q \f$; then the rows of the working set
 * that are equalities, the rows of the level whose slack, and the rows
 * above whose multiplier, exceeds dblFaceTol times the primal tolerance of
 * DAQP become equalities at the side where they are active, and they are
 * eliminated together with the coordinates they fix: with \f$ u = R x \f$
 * the variables of the dual of DAQP, each of them is taken by a Householder
 * reflection \f$ Q \f$ that zeros it but in one coordinate, applied to
 * \f$ u \f$ and to all the rows, \f$ u = Q [ y ; z ] \f$ with \f$ y \f$
 * fixed by the frozen rows, and the next levels are solved in \f$ z \f$
 * alone, since \f$ \| u \|^2 = \| y \|^2 + \| z \|^2 \f$. The rows are
 * taken in the order of a rank-revealing QR, by Householder reflections
 * with column pivoting [see
 *
 *   P. Businger, G.H. Golub, "Linear least squares solutions by Householder
 *   transformations", Numerische Mathematik 7:269-276, 1965],
 *
 * the hard equality rows first, and a row whose residual is at most \f$
 * 10^{-10} \f$ of its norm is implied by those before it and left out, so
 * that the working set of the next levels has no dependent rows. This is
 * what the hierarchical mode of DAQP [see
 *
 *   D. Arnstrom, G. Garofalo, "Prioritized constraints in
 *   optimization-based control", arXiv 2512.18458, 2025]
 *
 * does since its release 0.12, which is not required here: only the
 * primitives of DAQP that the HQPDAQPSolver uses anyway are, the rows
 * reduced being a copy of those of the workspace, which is given back at
 * the end of compute() with \f$ u \f$ mapped back by the reflections. The
 * fixed slacks are then those of each level without the regularization,
 * which differ by \f$ O( \varepsilon ) \f$ from those of \f$ ( L_p ) \f$
 * with \f$ \varepsilon > 0 \f$; with \f$ \varepsilon = 0 \f$ (dblZeroReg)
 * they are the exact ones. Also, the equality rows of a level are
 * immutable in the working set while the level is solved, as DAQP would
 * otherwise remove one whose multiplier has the sign of the other side and
 * add it back. The rows frozen in a compute() are mutable again at its end.
 *
 * compute() throws std::invalid_argument if the Block is not an HQPBlock
 * (e.g., an HQPDistBlock), if it has nonlinear hard rows or rows in its
 * group "link", if intProxCenter == 1, since the regularization of DAQP has
 * the same center at all the levels, or if dblSlackTol or dblSlackRelTol is
 * not 0, since DAQP fixes the slacks of a level exactly at their values;
 * the other parameters of HQPSolver that are about its inner Solvers
 * (strInnerBSC, vstrInnerCfg, vintLevelBSCfg, intOneInner, intLevelScale)
 * are ignored, and no inner Solver is ever created; so are intMergeZero and
 * dblMergeTol, as a level that is zero costs DAQP one iteration here. */

class HQPDAQPSolver : public HQPSolver
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*---------------------------- PUBLIC TYPES --------------------------------*/

 /// public enum for the int parameters of HQPDAQPSolver
 enum int_par_type_HQPDS {
  intWarmStart = intLastHQPSPar ,  ///< start from the previous working set
  intOptFace ,                     ///< the optimal face of each level
  intLastHQPDSPar  ///< first allowed int parameter for derived classes
  };

 /// public enum for the double parameters of HQPDAQPSolver
 enum dbl_par_type_HQPDS {
  dblDualTol = dblLastHQPSPar ,  ///< the dual tolerance of DAQP
  dblZeroReg ,                   ///< the regularization if eps is 0
  dblFaceTol ,                   ///< nonzero slacks and multipliers
  dblLastHQPDSPar  ///< first allowed double parameter for derived classes
  };

/*---------------------- CONSTRUCTOR AND DESTRUCTOR ------------------------*/
 /// constructor: the HQPDAQPSolver has no Block and no workspace

 HQPDAQPSolver( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// destructor: frees the workspace of DAQP, if any

 ~HQPDAQPSolver() override;

/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
 /// sets the Block, which compute() requires to be an HQPBlock
 /** Sets the Block of the HQPDAQPSolver, freeing the workspace of DAQP built
  * on the previous one, if any. */

 void set_Block( Block * block ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the int parameters of HQPDAQPSolver
 /** Sets the int parameters of HQPDAQPSolver, besides those of HQPSolver:
  *
  * - intWarmStart [1]: 1, each compute() starts the solve of each level
  *   from the rows of that level in the working set at the end of the
  *   previous one [see the general notes]; 0, from no working set;
  *
  * - intOptFace [0]: 1, each level but the last is reduced to its optimal
  *   face before the next one, the rows in the support of its multipliers
  *   frozen as equalities and the dependent ones eliminated [see the
  *   general notes]; 0, the rows of the levels solved stay as they are,
  *   with their slacks fixed;
  *
  * - intMaxIter [10000]: the maximum number of iterations of DAQP over all
  *   the levels in a compute(), the proximal ones of intOptFace included,
  *   after which it stops with kStopIter. */

 void set_par( idx_type par , int value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the double parameters of HQPDAQPSolver
 /** Sets the double parameters of HQPDAQPSolver, besides those of
  * HQPSolver:
  *
  * - dblFAccSol [1e-6]: the primal tolerance of DAQP relative to the norm
  *   of the rows, i.e., the largest violation of a row \f$ a_i x \leq b_i
  *   \f$ it accepts is about dblFAccSol \f$ \| a_i \| \f$, and so is the
  *   smallest slack of a level that is not taken as 0 [see primal_tol()];
  *
  * - dblDualTol [1e-12]: the dual tolerance of DAQP, i.e., the most
  *   negative multiplier of a row in the working set it accepts;
  *
  * - dblZeroReg [1e-8]: the weight of the regularization, in place of
  *   \f$ \varepsilon \f$, if \f$ \varepsilon = 0 \f$ [see the general
  *   notes];
  *
  * - dblFaceTol [10]: with intOptFace == 1, a slack of a row of a level or
  *   a multiplier of a row above it larger than dblFaceTol times the
  *   primal tolerance of DAQP [see primal_tol()] is nonzero, and the row
  *   is frozen as an equality (10 as in DAQP 0.12). */

 void set_par( idx_type par , double value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the string parameters: strInnerBSC is ignored
 /** Sets the string parameters of HQPSolver but strInnerBSC, which is
  * ignored, the HQPDAQPSolver having no inner Solver. */

 void set_par( idx_type par , std::string && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the vector-of-int parameters: vintLevelBSCfg is ignored
 /** Sets the vector-of-int parameters of HQPSolver but vintLevelBSCfg,
  * which is ignored, as strInnerBSC is. */

 void set_par( idx_type par , std::vector< int > && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the vector-of-string parameters: vstrInnerCfg is ignored
 /** Sets the vector-of-string parameters of HQPSolver but vstrInnerCfg,
  * which is ignored, as strInnerBSC is. */

 void set_par( idx_type par , std::vector< std::string > && value )
  override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// receives a Modification of the HQPBlock
 /** Records an HQPBlockMod, after which the next compute() compares the
  * rows with those in the workspace of DAQP, and an NBModification, after
  * which it sets the workspace up anew, also inside a GroupModification;
  * any other Modification concerns the abstract representation, which is
  * not used, or data that every compute() reads anew. */

 void add_Modification( sp_Mod & mod ) override;

/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
 /// solves the whole hierarchy of the HQPBlock by DAQP
 /** Solves the whole hierarchy of the HQPBlock as described in the general
  * notes. Returns kOK if DAQP has solved all the levels, kStopIter if it
  * has reached intMaxIter iterations, kInfeasible if the set-up of DAQP
  * finds the hard rows infeasible, kError if it has failed otherwise (also
  * on hard rows found infeasible by the solve, which DAQP does not tell
  * apart in its hierarchical mode) and kBlockLocked if the Block cannot be
  * read_lock()-ed; there is a solution only with kOK.
  * Throws std::invalid_argument if the HQPBlock does not fit [see the
  * general notes]. */

 int compute( bool changedvars = true ) override;

/*---------------------- METHODS FOR READING RESULTS -----------------------*/
 /// returns the number of rows formed again by the last compute()
 /** Returns the number of rows of DAQP whose part of the matrix of the dual
  * the last compute() has formed again, after a Modification of their
  * coefficients, or all of them if it has set the workspace up anew. */

 [[nodiscard]] Index get_num_changed_rows( void ) const {
  return( f_changed );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the last compute() started from a working set
 /** Returns true if the last compute() started from the working set of the
  * previous one, i.e., with intWarmStart == 1 and some rows of the levels
  * still marked as in the working set. */

 [[nodiscard]] bool warm_started( void ) const { return( f_warm ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the exit flag of DAQP in the last compute()

 [[nodiscard]] int get_exit_flag( void ) const { return( f_exitflag ); }

/*----------------- METHODS FOR HANDLING THE PARAMETERS --------------------*/
 /// returns the number of int parameters, those of HQPSolver included

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastHQPDSPar ) );
  }

 /// returns the number of double parameters, those of HQPSolver included

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastHQPDSPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the default value of the int parameter par [see set_par()]

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  if( par == intWarmStart )
   return( 1 );
  if( par == intOptFace )
   return( 0 );
  if( par == intMaxIter )
   return( 10000 );
  return( HQPSolver::get_dflt_int_par( par ) );
  }

 /// returns the default value of the double parameter par

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  if( par == dblFAccSol )
   return( 1e-6 );
  if( par == dblDualTol )
   return( 1e-12 );
  if( par == dblZeroReg )
   return( 1e-8 );
  if( par == dblFaceTol )
   return( 10 );
  return( HQPSolver::get_dflt_dbl_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the current value of the int parameter par

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  if( par == intWarmStart )
   return( f_warm_start );
  if( par == intOptFace )
   return( f_opt_face );
  if( par == intMaxIter )
   return( f_max_iter );
  return( HQPSolver::get_int_par( par ) );
  }

 /// returns the current value of the double parameter par

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  if( par == dblFAccSol )
   return( f_primal_tol );
  if( par == dblDualTol )
   return( f_dual_tol );
  if( par == dblZeroReg )
   return( f_zero_reg );
  if( par == dblFaceTol )
   return( f_face_tol );
  return( HQPSolver::get_dbl_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the index of the int parameter with the given name

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  if( name == "intWarmStart" )
   return( intWarmStart );
  if( name == "intOptFace" )
   return( intOptFace );
  return( HQPSolver::int_par_str2idx( name ) );
  }

 /// returns the index of the double parameter with the given name

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  if( name == "dblDualTol" )
   return( dblDualTol );
  if( name == "dblZeroReg" )
   return( dblZeroReg );
  if( name == "dblFaceTol" )
   return( dblFaceTol );
  return( HQPSolver::dbl_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 /// returns the name of the int parameter with the given index

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::string pars[] = { "intWarmStart" , "intOptFace" };
  if( ( idx >= intWarmStart ) && ( idx < intLastHQPDSPar ) )
   return( pars[ idx - intWarmStart ] );
  return( HQPSolver::int_par_idx2str( idx ) );
  }

 /// returns the name of the double parameter with the given index

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  static const std::string pars[] = { "dblDualTol" , "dblZeroReg" ,
                                      "dblFaceTol" };
  if( ( idx >= dblDualTol ) && ( idx < dblLastHQPDSPar ) )
   return( pars[ idx - dblDualTol ] );
  return( HQPSolver::dbl_par_idx2str( idx ) );
  }

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:

/*--------------------------- PROTECTED TYPES ------------------------------*/

 /// the workspace of DAQP and the data it is set up on
 struct DAQPData;

/*-------------------------- PROTECTED METHODS -----------------------------*/

 /// writes the rows, the right-hand sides and the Hessian of hb in f_daqp
 /** Writes in f_daqp the dense rows of DAQP out of the data of \p hb, if
  * \p rows, and their right-hand sides, and the diagonal of the Hessian;
  * returns the number of rows whose coefficients differ from those already
  * there, which are recorded in the DAQPData. */

 Index write_data( const HQPBlock & hb , bool rows );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the workspace of DAQP up on f_daqp, returns its exit flag

 int setup( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// solves the levels on the workspace of DAQP, returns its exit flag

 int solve_levels( int & iters );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the level of the rows up to end without the regularization
 /** Solves the LDP of the current level, whose rows end at \p end, again
  * centered at its solution until the steps are small (proximal point
  * iterations), adding their iterations to \p iters; returns true if they
  * have converged, i.e., if the multipliers in the workspace are those of
  * the level without the regularization [see intOptFace]. */

 bool proximal( int end , int & iters );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// freezes the rows \p cand as equalities, eliminating the dependent ones
 /** Makes each row of \p cand an immutable equality at the side where it is
  * active and eliminates those that are implied by the rows frozen so far
  * by a rank-revealing QR [see intOptFace]. */

 void freeze( const std::vector< int > & cand );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the primal tolerance of DAQP that gives dblFAccSol on the rows

 [[nodiscard]] double primal_tol( void ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// forms again the part of the matrix of the dual of the changed rows

 void update_rows( void );

/*--------------------------- PROTECTED FIELDS -----------------------------*/

 std::unique_ptr< DAQPData > f_daqp;  ///< the workspace of DAQP, if any

 int f_warm_start = 1;        ///< intWarmStart
 int f_opt_face = 0;          ///< intOptFace
 int f_max_iter = 10000;      ///< intMaxIter
 double f_primal_tol = 1e-6;  ///< dblFAccSol
 double f_dual_tol = 1e-12;   ///< dblDualTol
 double f_zero_reg = 1e-8;    ///< dblZeroReg
 double f_face_tol = 10;      ///< dblFaceTol

 bool f_rows_mod = true;      ///< some row may have changed
 bool f_rebuild = true;       ///< the workspace is to be set up anew
 bool f_warm = false;         ///< the last compute() was warm-started
 Index f_changed = 0;         ///< the rows formed again by it
 int f_exitflag = 0;          ///< the exit flag of DAQP in it

/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/

 private:

/*-------------------------- PRIVATE METHODS -------------------------------*/

 SMSpp_insert_in_factory_h;  // insert HQPDAQPSolver in the Solver factory

/*--------------------------------------------------------------------------*/

 };  // end( class( HQPDAQPSolver ) )

/** @} end( group( HQPDAQPSolver_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* HQPDAQPSolver.h included */

/*--------------------------------------------------------------------------*/
/*----------------------- End File HQPDAQPSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
