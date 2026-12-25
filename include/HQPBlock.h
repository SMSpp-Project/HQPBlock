/*--------------------------------------------------------------------------*/
/*---------------------------- File HQPBlock.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the *concrete* class HQPBlock, which implements the Block
 * concept [see Block.h] for a hierarchical (lexicographic) Quadratic
 * Program, i.e., a sequence of least-squares problems in the same variables
 * where each one is solved keeping all the previous ones at their optimum.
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

#ifndef __HQPBlock
 #define __HQPBlock
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <functional>

#include <memory>

#include <set>

#include <Eigen/Sparse>

#include "Block.h"

#include "ColVariable.h"

#include "ConeConstraint.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "QuadFunction.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup HQPBlock_CLASSES Classes in HQPBlock.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS HQPLevelBlock ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the levels of a hierarchical QP, whatever Block holds them
/** The HQPLevelBlock class is the interface through which a Solver of a
 * hierarchical (lexicographic) Quadratic Program [see HQPSolver] moves a
 * Block from a level to the next one and reads and writes its solution,
 * whatever the Block is: the HQPBlock, which is the whole hierarchy, and
 * the HQPDistBlock, where it is split among sub-Blocks. All is in terms of
 * the \f$ n \f$ variables \f$ x \f$ and of the slacks of the hierarchy [see
 * HQPBlock], whatever the abstract representation that holds them. */

class HQPLevelBlock : public Block
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*---------------------------- PUBLIC TYPES --------------------------------*/

 using Vec_double = std::vector< double >;  ///< a vector of double

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// constructor of HQPLevelBlock, taking a pointer to the father Block

 explicit HQPLevelBlock( Block * father = nullptr ) : Block( father ) {}

/*------------------------------ DESTRUCTOR --------------------------------*/
 /// destructor of HQPLevelBlock, does nothing

 virtual ~HQPLevelBlock() = default;

/*------------------------ Methods for the levels --------------------------*/
 /// returns the number \f$ n \f$ of variables

 [[nodiscard]] virtual Index get_num_var( void ) const = 0;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number \f$ P \f$ of levels

 [[nodiscard]] virtual Index get_num_levels( void ) const = 0;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// brings the abstract representation to the problem of level 0
 /** Brings the abstract representation to the problem of level 0, the rows
  * of the other levels relaxed if \p relax_lower [see
  * HQPBlock::reset_levels()]. */

 virtual void reset_levels( bool relax_lower = false ,
                            ModParam issueMod = eModBlck ) = 0;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// moves the abstract representation from level p to level p + 1
 /** Moves the abstract representation from the current level p to level
  * p + 1, the slacks of level p being fixed at their values at the current
  * \f$ x \f$, those of the inequality ones times 1 + \p rel plus \p tol
  * [see HQPBlock::next_level()]. */

 virtual void next_level( double tol = 0 , ModParam issueMod = eModBlck ,
                          double rel = 0 ) = 0;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// moves from level p to p + 1 with the slacks of p at 0, if supported
 /** Moves the abstract representation from the current level p to level
  * p + 1 as next_level() does, but with the slacks of level p fixed at 0,
  * those of the inequality rows at \p tol, rather than at their values at
  * the current \f$ x \f$, so that level p + 1 is solved with the tasks of
  * level p as hard rows [see HQPBlock::skip_level()]; returns false, and
  * does nothing, if this is not supported, as by default. */

 virtual bool skip_level( double tol = 0 , ModParam issueMod = eModBlck ) {
  return( false );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// computes the slacks of level p at the current \f$ x \f$
 /** Writes in \p v and \p w the slacks of level p at the current \f$ x \f$
  * [see get_x_values()] and returns the value \f$ \|v\|^2 / 2 + \|w\|^2 /
  * 2 \f$ of level p there [see HQPBlock::level_slacks()]. */

 virtual double level_slacks( Index p , Vec_double & v ,
                              Vec_double & w ) const = 0;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the center \f$ c \f$ of the regularization (empty means 0)

 virtual void set_center( const Vec_double & c ,
                          ModParam issueMod = eModBlck ) = 0;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// multiplies the whole Objective by \p s > 0
 /** Multiplies the whole Objective (the slacks, the regularization and its
  * constant) by \p s, which changes no minimizer of any level and only the
  * scale of its value, e.g., for an inner Solver whose tolerances are
  * absolute to see a level of value about 1 [see HQPSolver]; the values of
  * the levels [see level_slacks()] are not scaled. */

 virtual void set_objective_scale( double s ,
                                   ModParam issueMod = eModBlck ) = 0;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes in \p x the current values of the \f$ n \f$ variables

 virtual void get_x_values( Vec_double & x ) const = 0;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes \p x in the ColVariable of the \f$ n \f$ variables
 /** Writes \p x, of size \f$ n \f$, in the ColVariable that hold the \f$ n
  * \f$ variables, issuing no Modification. */

 virtual void set_x_values( const Vec_double & x ) = 0;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the slacks of level p in their ColVariable
 /** Writes \p v and \p w, of sizes \f$ m_p \f$ and \f$ l_p \f$, in the
  * ColVariable of the slacks of level p, issuing no Modification; a fixed
  * slack is not written and keeps the value it is fixed at, which for the
  * inequality rows of a fixed level includes the tolerance of
  * HQPBlock::next_level(). */

 virtual void set_slack_values( Index p , const Vec_double & v ,
                                const Vec_double & w ) = 0;

/*--------------------------------------------------------------------------*/

 };  // end( class( HQPLevelBlock ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS HQPBlock -----------------------------*/
/*--------------------------------------------------------------------------*/
/// implementation of the Block concept for a hierarchical QP
/** The HQPBlock class implements the Block concept [see Block.h] for a
 * hierarchical (lexicographic) Quadratic Program in \f$ n \f$ real
 * variables \f$ x \f$ with \f$ P \f$ levels (or tasks) \f$ p = 0 , \ldots ,
 * P - 1 \f$, level 0 having the highest priority. Level \f$ p \f$ has
 * \f$ m_p \geq 0 \f$ equality rows and \f$ l_p \geq 0 \f$ inequality rows
 *
 * \f[
 *   W^e_p ( A_p x - b_p ) = v_p \;\;,\qquad
 *   W^i_p ( C_p x - d_p ) \leq w_p \;\;,\qquad w_p \geq 0 \;\;,
 * \f]
 *
 * where \f$ A_p \in \mathbb{R}^{m_p \times n} \f$, \f$ b_p \in
 * \mathbb{R}^{m_p} \f$, \f$ C_p \in \mathbb{R}^{l_p \times n} \f$, \f$ d_p
 * \in \mathbb{R}^{l_p} \f$, \f$ W^e_p \f$ and \f$ W^i_p \f$ are diagonal
 * matrices of weights (the identity if not given), and \f$ v_p \in
 * \mathbb{R}^{m_p} \f$, \f$ w_p \in \mathbb{R}^{l_p} \f$ are the slacks of
 * the level. Denoting by \f$ ( v^*_q , w^*_q ) \f$ the optimal slacks of the
 * levels \f$ q < p \f$, level \f$ p \f$ is the problem
 *
 * \f[
 *   (L_p) \qquad \min \Big\{ \, \tfrac{1}{2} \| v_p \|^2 +
 *         \tfrac{1}{2} \| w_p \|^2 + \tfrac{\varepsilon}{2} \sum_j r_j
 *         ( x_j - c_j )^2 \;:\; v_q = v^*_q \,,\, w_q = w^*_q \;\; q < p
 *         \,,\; \mbox{the rows of all the levels} \, \Big\} \;\;,
 * \f]
 *
 * where \f$ \varepsilon \geq 0 \f$ is a regularization weight, \f$ r_j
 * > 0 \f$ that of variable j (1 if not given, e.g., less than 1 for a
 * variable that is one of several copies of the same one, as in an
 * HQPDistBlock) and \f$ c \f$ the center (0 if not given), which a Solver
 * can move, e.g., to the solution of the previous level, to get a proximal
 * term. Fixing \f$ v_q \f$
 * keeps \f$ A_q x \f$ at its optimal value, i.e., an equality task of a
 * higher level keeps its optimal residual, while fixing \f$ w_q \f$ gives
 * \f$ W^i_q ( C_q x - d_q ) \leq w^*_q \f$, i.e., an inequality task of a
 * higher level is never violated more than at its optimum. The optimal
 * slacks of each level are unique, while \f$ x \f$ is in general not (for
 * \f$ \varepsilon = 0 \f$), and with \f$ \varepsilon > 0 \f$ and \f$ c \f$
 * the solution of the previous level each \f$ (L_p) \f$ is, up to the
 * regularization of the slacks, the problem solved in the null space of the
 * equality tasks of the higher levels by the classical approach [see, e.g.,
 *
 *   O. Kanoun, F. Lamiraux, P.-B. Wieber, "Kinematic control of redundant
 *   manipulators: generalizing the task-priority framework to inequality
 *   task", IEEE Transactions on Robotics 27(4):785-792, 2011, doi
 *   10.1109/TRO.2011.2142450
 *
 * and
 *
 *   A. Escande, N. Mansard, P.-B. Wieber, "Hierarchical quadratic
 *   programming: Fast online humanoid-robot motion generation", The
 *   International Journal of Robotics Research 33(7):1006-1028, 2014, doi
 *   10.1177/0278364914521306].
 *
 * Unlike there, all the levels are the same problem in the original
 * variables: the abstract representation has the ColVariable \f$ x \f$
 * (free), \f$ v \f$ (free, one for each equality row of each level) and
 * \f$ w \f$ (non-negative, one for each inequality row), the FRowConstraint
 * with a LinearFunction
 *
 * \f[
 *   W^e_p A_p x - v_p = W^e_p b_p \;\;,\qquad
 *   W^i_p C_p x - w_p \leq W^i_p d_p
 * \f]
 *
 * for all the levels, always present, and an FRealObjective with a
 * DQuadFunction. Moving from a level to the next one is a matter of
 * Modification: the slacks of the level just solved are fixed at their
 * optimal values, and the slacks of the next level enter the Objective, so
 * that a Solver that can re-optimize (e.g., an active-set one) starts from
 * the solution of the previous level; see reset_levels() and next_level().
 * The slacks of the levels below the current one are free and out of the
 * Objective, so that their rows constrain nothing; alternatively, their
 * rows can be relaxed and their slacks fixed to 0 [see reset_levels()],
 * which gives a Hessian that is positive definite if \f$ \varepsilon > 0
 * \f$. The slacks of the levels above the current one stay in the Objective
 * with their coefficient \f$ 1 / 2 \f$, which, being them fixed, only adds a
 * constant to it (and keeps the Hessian non-singular on them).
 *
 * The hierarchy can also have hard rows
 *
 * \f[
 *   A_h x = b_h \;\;,\qquad C_h x \leq d_h
 * \f]
 *
 * [see HardRows], which belong to no level: they have no slack and they
 * are among the rows of all the levels, i.e., \f$ (L_0) \f$ is solved on
 * the set they define, which must be non-empty. Rows that are meant to be
 * satisfied exactly, e.g., the bounds on \f$ x \f$, are better given this
 * way than as a level 0 of value 0, whose slacks the Solver of each level
 * would carry as variables, fixed at their values, all along. The hard
 * inequality rows may also be convex quadratic ones, \f$ \tfrac{1}{2}
 * x^\top Q_i x + c_i^\top x \leq e_i \f$ [see HardRows], which make each
 * level a Quadratically Constrained QP, or convex conic ones, a weighted
 * sum of exponentials or a scaled p-norm of affine functions of \f$ x \f$
 * bounded from above [see HardRows]. The conic hard rows, and the quadratic
 * ones if the BlockConfig says so [see generate_abstract_constraints()],
 * are not in the abstract representation as such: the HQPBlock imposes
 * them by the linear cuts of an outer approximation, which it separates at
 * the current \f$ x \f$ [see generate_dynamic_constraints()] and a Solver
 * asks for in a loop of solves (e.g., a :MILPSolver with intRelaxIntVars ==
 * 2), each level being then a QP with linear rows only. The cuts are either
 * in the space of \f$ x \f$, one for each row, or, in the lifted
 * (extended) formulation that the BlockConfig may ask for [see
 * generate_abstract_variables()], one for each term of a separable row,
 * each term having its own auxiliary column. Alternatively, the
 * BlockConfig may ask for each kind of nonlinear hard row as the explicit
 * cones of ConeConstraint [see generate_abstract_constraints()]: a rotated
 * second-order cone for a quadratic row, and the lifted formulation of a
 * sum-exp or a p-norm row with an exponential or a power cone for each
 * term (a second-order cone for a 2-norm), which only the inner Solver that
 * take cones can solve, with no loop of solves for these rows.
 *
 * The data \f$ A_p \f$, \f$ b_p \f$, \f$ C_p \f$, \f$ d_p \f$ and the
 * weights can be changed with the methods of the class [see set_b() and the
 * others], which change the abstract representation by Modification, so
 * that, e.g., a new step of a Model Predictive Control scheme is a set of
 * Modification of the same Block rather than a new one; a change of the
 * linear rows is also told by a "physical" HQPBlockMod, for the Solver that
 * read the data rather than the abstract representation. The data is meant
 * to be changed only through these methods: a change made directly to the
 * abstract representation is not reflected in the data of the HQPBlock.
 *
 * Only the data is serialized [see deserialize()]: the current level, the
 * fixed slacks and the center of the regularization are a state of the
 * solution process, not of the model.
 *
 * The HQPBlock can also carry, optionally, the stage structure of an
 * optimal control problem over \f$ N \f$ stages [see StageData]: the stage
 * \f$ k \f$ of each column, and whether it is a component of the input
 * \f$ u_k \f$ (\f$ k < N \f$) or of the state \f$ s_k \f$ (\f$ k \leq N
 * \f$), the stage of each row (optionally) and the level whose equality
 * rows are the dynamics \f$ s_{k+1} = A_k s_k + B_k u_k + c_k \f$. The
 * HQPBlock does nothing with them but keep and serialize them, for a Solver
 * that exploits them [see HQPStageSolver]. */

class HQPBlock : public HQPLevelBlock
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*---------------------------- PUBLIC TYPES --------------------------------*/

 /// the row-major sparse matrix of the coefficients of a level
 using SparseMatrix = Eigen::SparseMatrix< double , Eigen::RowMajor >;

 /// the state of the slacks and of the rows of a level
 enum level_state {
  kFree = 0 ,  ///< the slacks are free and the rows enforced
  kFixed ,     ///< the slacks are fixed at their optimum, rows enforced
  kOff         ///< the slacks are fixed to 0 and the rows relaxed
  };

 /// the kind of a nonlinear hard row [see HardRows]
 enum hard_row_kind {
  kQuadRow = 0 ,  ///< a quadratic hard row
  kSumExpRow ,    ///< a sum-exp hard row
  kPNormRow       ///< a p-norm hard row
  };

 /// the stage structure of the hierarchy, if any
 /** The stage structure of an optimal control problem over \f$ N \f$
  * stages, \f$ N \f$ = num_stages being 0 if there is none (and then all
  * the rest empty):
  *
  * - var_stage[ j ] is the stage \f$ k \f$ of column j, and var_state[ j ]
  *   is 1 if column j is a component of the state \f$ s_k \f$ (\f$ k \leq N
  *   \f$), 0 if it is a component of the input \f$ u_k \f$ (\f$ k < N
  *   \f$); both have size \f$ n \f$;
  *
  * - eq_stage[ i ] and ineq_stage[ i ] are the stages of the equality and
  *   inequality rows of all the levels (in the order of get_b() and
  *   get_d()), each less than \f$ N \f$; either may be empty, the stage of
  *   a row being then the largest \f$ k \f$ such that the row has an entry
  *   on \f$ u_k \f$ or on \f$ s_{k+1} \f$;
  *
  * - dynamics_level is the level whose equality rows are the dynamics, one
  *   for each component of each \f$ s_{k+1} \f$, the row of which has an
  *   entry on it and on no other component of \f$ s_{k+1} \f$, the others
  *   being on \f$ s_k \f$ and \f$ u_k \f$. */

 struct StageData
 {
  StageData( void ) : num_stages( 0 ) , dynamics_level( 0 ) { }
  ///< constructor: no stage structure

  Index num_stages;                 ///< the number N of stages, 0 for none
  std::vector< Index > var_stage;   ///< the stage of each column
  std::vector< Index > var_state;   ///< 1 if a column is a state, else 0
  std::vector< Index > eq_stage;    ///< the stage of each equality row
  std::vector< Index > ineq_stage;  ///< the stage of each inequality row
  Index dynamics_level;             ///< the level of the dynamics
  };

 /// the independent subsystems of the dynamics [see get_subsystems()]
 struct Subsystems
 {
  Index num = 0;                    ///< the number of subsystems
  std::vector< Index > col;         ///< the subsystem of each column
  std::vector< Index > eq_owner;    ///< that of each equality row
  std::vector< Index > ineq_owner;  ///< that of each inequality row
  };

 /// the hard rows of the hierarchy, if any
 /** The hard rows \f$ A_h x = b_h \f$ and \f$ C_h x \leq d_h \f$, which
  * belong to no level and have no slack [see HQPBlock]: A is the \f$ m_h
  * \times n \f$ matrix \f$ A_h \f$ and b the vector \f$ b_h \f$, C and d
  * those of the inequality rows; a matrix with no rows (of any number of
  * columns) means no hard rows of that kind. There may also be quadratic
  * hard rows
  *
  * \f[
  *   \tfrac{1}{2} x^\top Q_i x + c_i^\top x \leq e_i \;\;,
  * \f]
  *
  * Q[ i ] being the symmetric \f$ n \times n \f$ matrix \f$ Q_i \f$, which
  * must be positive semidefinite for the levels to be convex (this is not
  * checked), the row i of Cq the vector \f$ c_i \f$ and eq[ i ] the
  * right-hand side \f$ e_i \f$; only the lower triangle of each \f$ Q_i
  * \f$ (diagonal included) is read. With quadratic hard rows each level is
  * a convex Quadratically Constrained QP, which only the inner Solver that
  * take quadratic rows can solve, unless the rows are given by cuts [see
  * generate_abstract_constraints()].
  *
  * There may also be convex "conic" hard rows, the sum-exp ones
  *
  * \f[
  *   \sum_k c_{ik} \exp( a_{ik}^\top x + b_{ik} ) + l_i^\top x \leq u_i
  * \f]
  *
  * SE[ i ] being the matrix whose row k is
  * \f$ a_{ik}^\top \f$ (n columns), SEb[ i ] the vector \f$ b_i \f$,
  * SEc[ i ] the weights \f$ c_{ik} > 0 \f$ (empty meaning all ones), the
  * row i of SEl the vector \f$ l_i \f$ and se[ i ] the right-hand side
  * \f$ u_i \f$, and the p-norm ones
  *
  * \f[
  *   s_i \| A_i x + b_i \|_{p_i} + l_i^\top x \leq u_i
  * \f]
  *
  * PN[ i ] being \f$ A_i \f$ (n columns), PNb[ i ] the vector \f$ b_i
  * \f$, PNp[ i ] the exponent \f$ p_i \geq 1 \f$ (finite), PNs the scales
  * \f$ s_i > 0 \f$ (empty meaning all ones), the row i of PNl the vector
  * \f$ l_i \f$ and pn[ i ] the right-hand side \f$ u_i \f$. These rows
  * are imposed by cuts [see generate_dynamic_constraints()] or by cones,
  * as the BlockConfig says [see generate_abstract_constraints()]. */

 struct HardRows
 {
  SparseMatrix A;  ///< the matrix of the hard equality rows
  Vec_double b;    ///< their right-hand sides
  SparseMatrix C;  ///< the matrix of the hard inequality rows
  Vec_double d;    ///< their right-hand sides
  std::vector< SparseMatrix > Q;  ///< the matrix of each quadratic hard row
  SparseMatrix Cq;  ///< the linear part of the quadratic hard rows
  Vec_double eq;    ///< their right-hand sides
  std::vector< SparseMatrix > SE;  ///< the matrix of each sum-exp hard row
  std::vector< Vec_double > SEb;   ///< the vector b of each one
  std::vector< Vec_double > SEc;   ///< the weights c of each one
  SparseMatrix SEl;  ///< the linear term of the sum-exp hard rows
  Vec_double se;     ///< their right-hand sides
  std::vector< SparseMatrix > PN;  ///< the matrix of each p-norm hard row
  std::vector< Vec_double > PNb;   ///< the vector b of each one
  Vec_double PNp;    ///< the exponent p of each one
  Vec_double PNs;    ///< the scale s of each one
  SparseMatrix PNl;  ///< the linear term of the p-norm hard rows
  Vec_double pn;     ///< their right-hand sides
  };

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// constructor of HQPBlock, taking a pointer to the father Block
 /** Constructor of HQPBlock. It accepts a pointer to the father Block
  * (defaulting to nullptr, both because the root Block has no father and so
  * that this can also be used as the void constructor required by the Block
  * factory). The HQPBlock is empty until load() or deserialize() is
  * called. */

 explicit HQPBlock( Block * father = nullptr )
  : HQPLevelBlock( father ) , f_n( 0 ) , f_eps( 0 ) , f_level( 0 ) ,
    f_relax_lower( false ) , AR( 0 ) {}

/*------------------------------ DESTRUCTOR --------------------------------*/
 /// destructor of HQPBlock

 virtual ~HQPBlock() { guts_of_destructor(); }

/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
 using HQPLevelBlock::load;  // restore the hidden overloaded methods

 /// loads the HQPBlock out of the data of its levels
 /** Loads the HQPBlock out of the number \p n of variables and of the data
  * of the levels, all the vectors having one element for each level (their
  * number being A.size()):
  *
  * - A[ p ] is the \f$ m_p \times n \f$ matrix \f$ A_p \f$ (with 0 rows if
  *   level p has no equality task), b[ p ] the vector \f$ b_p \f$;
  *
  * - C[ p ] is the \f$ l_p \times n \f$ matrix \f$ C_p \f$ (with 0 rows if
  *   level p has no inequality task), d[ p ] the vector \f$ d_p \f$;
  *
  * - we[ p ] and wi[ p ] are the diagonals of \f$ W^e_p \f$ and \f$ W^i_p
  *   \f$; either vector may be empty, and so any of its elements, meaning
  *   all ones;
  *
  * - eps is the weight \f$ \varepsilon \f$ of the regularization, and rw
  *   the weights \f$ r_j > 0 \f$ of the variables in it (empty meaning all
  *   ones);
  *
  * - stages is the stage structure [see StageData], none by default;
  *
  * - hard are the hard rows [see HardRows], none by default.
  *
  * As the && tell, the vectors become property of the HQPBlock. If the
  * abstract representation is there already it is constructed anew, and an
  * NBModification is issued. Exception is thrown if the sizes do not
  * agree. */

 void load( Index n , std::vector< SparseMatrix > && A ,
	    std::vector< Vec_double > && b , std::vector< SparseMatrix > && C ,
	    std::vector< Vec_double > && d ,
	    std::vector< Vec_double > && we = {} ,
	    std::vector< Vec_double > && wi = {} , double eps = 0 ,
	    Vec_double && rw = {} , StageData && stages = {} ,
	    HardRows && hard = {} );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// extends Block::deserialize( netCDF::NcGroup )
 /** Extends Block::deserialize( netCDF::NcGroup ) to the specific format of
  * an HQPBlock. Besides the mandatory "type" attribute of any :Block, the
  * group contains:
  *
  * - the dimension "NumVar", the number \f$ n \f$ of variables;
  *
  * - the dimension "NumLevels", the number \f$ P \f$ of levels;
  *
  * - the dimension "NumEqRows", the total number \f$ \sum_p m_p \f$ of
  *   equality rows, optional (0 if not there), and the variable "EqRows",
  *   of type netCDF::NcUint and indexed over "NumLevels", whose p-th entry
  *   is \f$ m_p \f$ (the rows are those of level 0 first, then those of
  *   level 1, ...), mandatory if NumEqRows > 0;
  *
  * - the dimension "NumEqElements", the number of non-zero entries of all
  *   the \f$ A_p \f$, and the variables "EqStart" (netCDF::NcUint, indexed
  *   over "NumEqRows"), "EqIndex" (netCDF::NcUint, indexed over
  *   "NumEqElements") and "EqValue" (netCDF::NcDouble, indexed over
  *   "NumEqElements"): the entries of row i are those in positions from
  *   EqStart[ i ] to EqStart[ i + 1 ] - 1 (to NumEqElements - 1 for the last
  *   row), EqIndex giving the column and EqValue the coefficient; a row with
  *   no entries is allowed, and all these are mandatory if NumEqRows > 0
  *   (NumEqElements may be 0);
  *
  * - the variable "EqRHS" (netCDF::NcDouble, indexed over "NumEqRows"), the
  *   vectors \f$ b_p \f$ one after the other, mandatory if NumEqRows > 0;
  *
  * - the variable "EqWeight" (netCDF::NcDouble, indexed over "NumEqRows"),
  *   the diagonals of the \f$ W^e_p \f$, optional (all ones if not there);
  *
  * - the dimensions "NumIneqRows" and "NumIneqElements" and the variables
  *   "IneqRows", "IneqStart", "IneqIndex", "IneqValue", "IneqRHS" and
  *   "IneqWeight", exactly as above for the \f$ C_p \f$, the \f$ d_p \f$ and
  *   the \f$ W^i_p \f$, and the variable "IneqTolForm" (netCDF::NcByte,
  *   indexed over "NumIneqRows"), the form 0, 1 or 2 of the margin of each
  *   inequality row [see fixed_slack()], optional (all 0 if not there);
  *
  * - the scalar variable "Regularization" (netCDF::NcDouble), the weight
  *   \f$ \varepsilon \f$, optional (0 if not there);
  *
  * - the variable "RegularizationWeight" (netCDF::NcDouble, indexed over
  *   "NumVar"), the weights \f$ r_j \f$, optional (all ones if not
  *   there);
  *
  * - the dimension "NumStages", the number \f$ N \f$ of stages of the stage
  *   structure [see StageData], optional (no stage structure if not there
  *   or 0), and, if it is there, the variables "VarStage" and "VarState"
  *   (netCDF::NcUint, indexed over "NumVar"), the stage of each column and
  *   1 if it is a state, 0 if an input, both mandatory, "EqStage" and
  *   "IneqStage" (netCDF::NcUint, indexed over "NumEqRows" and
  *   "NumIneqRows"), the stage of each row, optional, and the scalar
  *   variable "DynamicsLevel" (netCDF::NcUint), the level of the dynamics,
  *   optional (0 if not there);
  *
  * - the dimensions "NumHardEqRows" and "NumHardEqElements" and the
  *   variables "HardEqStart", "HardEqIndex", "HardEqValue" and "HardEqRHS",
  *   as those of the equality rows above for \f$ A_h \f$ and \f$ b_h \f$
  *   [see HardRows], and the same with "HardIneq" for \f$ C_h \f$ and \f$
  *   d_h \f$, all optional (no hard rows if not there); there are no
  *   variables "HardEqRows" and "HardIneqRows", the hard rows belonging to
  *   no level, nor weights;
  *
  * - the same with "HardQuad" for the linear part \f$ c_i \f$ and the
  *   right-hand sides \f$ e_i \f$ of the quadratic hard rows, and the
  *   dimension "NumHardQuadQElements" with the variables "HardQuadQRow",
  *   "HardQuadQI", "HardQuadQJ" (netCDF::NcUint) and "HardQuadQValue"
  *   (netCDF::NcDouble), indexed over it, each element being the entry \f$
  *   ( Q_i )_{jk} \f$ with \f$ j \geq k \f$ of the quadratic hard row \f$ i
  *   \f$, all optional (no quadratic hard rows if not there);
  *
  * - the same with "HardSumExp" for the linear terms \f$ l_i \f$ and the
  *   right-hand sides \f$ u_i \f$ of the sum-exp hard rows, and the same
  *   as for the rows of the levels with "HardSumExpTerm" for their terms,
  *   the hard rows taking the place of the levels: the variable
  *   "HardSumExpTermRows" (netCDF::NcUint, indexed over
  *   "NumHardSumExpRows") is the number of terms of each hard row, the
  *   dimensions "NumHardSumExpTermRows" and "NumHardSumExpTermElements" and
  *   the variables "HardSumExpTermStart", "HardSumExpTermIndex" and
  *   "HardSumExpTermValue" give the \f$ a_{ik} \f$, "HardSumExpTermRHS"
  *   the \f$ b_{ik} \f$ and "HardSumExpTermWeight" the \f$ c_{ik} \f$
  *   (optional, all ones if not there), all optional (no sum-exp hard rows
  *   if not there);
  *
  * - the same with "HardPNorm" and "HardPNormTerm" for the p-norm hard rows,
  *   with no "HardPNormTermWeight", and the variables "HardPNormP" and
  *   "HardPNormScale" (netCDF::NcDouble, indexed over "NumHardPNormRows"),
  *   the exponents \f$ p_i \f$ (mandatory if there are p-norm hard rows)
  *   and the scales \f$ s_i \f$ (optional, all ones if not there). */

 void deserialize( const netCDF::NcGroup & group ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// loads the HQPBlock out of an istream: not implemented
 /** No text format is defined for HQPBlock, the netCDF one being the
  * only one [see deserialize()]: the method throws. */

 void load( std::istream & input , char frmt = 0 ) override
 {
  throw( std::logic_error( "HQPBlock::load: no text format, use the "
                           "netCDF one" ) );
  }

/*---------------------- Methods for handling Variable ---------------------*/
 /// generates the ColVariable x, v and w of the HQPBlock
 /** Generates the static ColVariable of the HQPBlock, in this order: the
  * \f$ n \f$ free ColVariable \f$ x \f$ (named "x"), the free slacks \f$ v
  * \f$ of all the equality rows (named "v") and the non-negative slacks
  * \f$ w \f$ of all the inequality rows (named "w"), the slacks of level 0
  * first, then those of level 1, ..., and the non-negative auxiliary
  * columns of the lifted hard rows (named "lift"), if any.
  *
  * The static_variables Configuration (\p stvv, or that of the BlockConfig
  * if \p stvv is nullptr) is a SimpleConfiguration< int >, a set of bits
  * (0 if none) that asks for the lifted (extended) formulation of the
  * nonlinear hard rows [see HardRows]: bit 1 for the sum-exp rows, bit 2
  * for the p-norm rows and bit 4 for the quadratic rows whose \f$ Q_i \f$
  * is diagonal (the other quadratic rows are not lifted); with bit 4 all
  * the quadratic hard rows are imposed by cuts [see
  * generate_abstract_constraints()]. A lifted row has one auxiliary
  * column for each of its terms, and it becomes the linear rows
  *
  * \f[
  *   \sum_k s_{ik} + l_i^\top x \leq u_i \;\;,\qquad
  *   s_i t_i + l_i^\top x \leq u_i \;,\;\; \sum_k r_{ik} - t_i \leq 0
  *   \;\;,\qquad \sum_{j \in J_i} s_{ij} + c_i^\top x \leq e_i
  * \f]
  *
  * for a sum-exp, a p-norm and a quadratic row, \f$ J_i \f$ being the
  * columns with \f$ ( Q_i )_{jj} \neq 0 \f$, plus the convex rows of the
  * terms
  *
  * \f[
  *   s_{ik} \geq c_{ik} \exp( a_{ik}^\top x + b_{ik} ) \;\;,\qquad
  *   r_{ik} \geq | a_{ik}^\top x + b_{ik} |^{p_i} / t_i^{p_i - 1} \;\;,
  *   \qquad s_{ij} \geq \tfrac{1}{2} ( Q_i )_{jj} x_j^2 \;\;,
  * \f]
  *
  * the second one being the perspective of \f$ | z |^{p_i} \f$, which
  * are imposed by cuts, each in the space of its term [see
  * generate_dynamic_constraints()]; all the auxiliary columns are
  * non-negative, which the rows of the terms imply. Projected on \f$ x \f$,
  * the lifted rows are the rows of the data; the cuts of the terms give an
  * outer approximation that a cut in the space of \f$ x \f$ may need
  * exponentially many more rows to match, see
  *
  *   M. Lubin, E. Yamangil, R. Bent, J.P. Vielma, "Extended formulations in
  *   mixed-integer convex programming", IPCO 2016, LNCS 9682:102-113, doi
  *   10.1007/978-3-319-33461-5_9.
  *
  * The cone form of the sum-exp and of the p-norm rows [see
  * generate_abstract_constraints()] has the same auxiliary columns, all of
  * these rows being lifted, those with no term too, but those of a p-norm
  * row with \f$ p_i = 2 \f$, which has \f$ t_i \f$ only. It is asked
  * for by the bits 16 and 32 of the static_constraints Configuration of
  * the BlockConfig, which this method reads, so that one bit gives both
  * the columns and the cones; the bit 16 together with the bit 1 here, or
  * the bit 32 together with the bit 2, is refused (the
  * std::invalid_argument exception, before anything is generated), a kind
  * of row being either cones or cuts.
  *
  * The columns of row i of kind k are get_lift_terms( k , i ) in
  * get_lift_vars() from get_lift_first( k , i ) on, followed by \f$ t_i
  * \f$ for a p-norm row. */

 void generate_abstract_variables( Configuration * stvv = nullptr )
  override;

/*--------------------- Methods for handling Constraint --------------------*/
 /// generates the FRowConstraint of all the levels and the hard rows
 /** Generates the static FRowConstraint of the HQPBlock: those of the
  * equality rows (named "eq"), each one with a LinearFunction whose first
  * active Variable is its slack \f$ v_i \f$, those of the inequality rows
  * (named "ineq"), the first active Variable being \f$ w_i \f$, and those
  * of the hard equality and inequality rows (named "hard_eq" and
  * "hard_ineq"), whose LinearFunction has only \f$ x \f$, and those of the
  * quadratic hard rows (named "hard_quad"), each one with a QuadFunction
  * whose active Variable are the \f$ x_j \f$ with an entry in \f$ c_i \f$
  * or in \f$ Q_i \f$. The static_constraints Configuration (\p stcc,
  * or that of the BlockConfig if \p stcc is nullptr) is either a
  * SimpleConfiguration< int >, a set of bits, or a
  * SimpleConfiguration< std::pair< int , int > >, the bits and a number
  * \f$ k \geq 0 \f$, or a SimpleConfiguration< std::vector< int > >, the
  * bits, \f$ k \f$ and a number \f$ h \geq 0 \f$ of initial cuts (missing
  * entries being 0). With bit 1 set, "hard_quad" is empty and the
  * quadratic hard rows are imposed by cuts, as the sum-exp and the p-norm
  * ones always are (and as the quadratic ones are if they are lifted [see
  * generate_abstract_variables()]); with bit 2 set, "hard_ineq" is empty
  * and the linear hard inequality rows are lazy, i.e., each one enters the
  * model, as it is, only once it is found violated, at most \f$ k \f$ of
  * them at each call of generate_dynamic_constraints() (all the violated
  * ones if \f$ k = 0 \f$, the default); with bits 2 and 4 set, those of
  * them that have a single nonzero \f$ c \f$, in column \f$ j \f$, are
  * rather bounds on \f$ x_j \f$, \f$ x_j \leq d / c \f$ if \f$ c > 0
  * \f$ and \f$ x_j \geq d / c \f$ if \f$ c < 0 \f$, the tightest of each
  * kind on each \f$ x_j \f$ making a BoxConstraint of the static group
  * "hard_bounds", one for each \f$ x_j \f$ (\f$ - \infty \f$ and \f$ +
  * \infty \f$ if there are none), always in the model; bit 4 without bit
  * 2 is refused (the std::invalid_argument exception). The linear rows of
  * the lifted hard rows [see generate_abstract_variables()] make the
  * static group "hard_lift".
  *
  * The bits 8, 16 and 32 (none by default) ask for the quadratic, the
  * sum-exp and the p-norm hard rows, respectively, as cones [see
  * ConeConstraint], i.e., \f$ y = F x + g \in K \f$ (each cone in the
  * static group of its class, which is there only if it is not empty):
  *
  * - with bit 8, "hard_quad" is empty and each quadratic row is the
  *   RotatedSOConeConstraint (group "hard_rsoc")
  *   \f[
  *     ( e_i - c_i^\top x \,,\, 1 \,,\, L_i^\top x ) \;\;,\qquad
  *     2 ( e_i - c_i^\top x ) \geq \| L_i^\top x \|^2 = x^\top Q_i x
  *     \;\;,
  *   \f]
  *   where \f$ Q_i = L_i L_i^\top \f$ on the columns \f$ J_i \f$ of the
  *   entries of \f$ Q_i \f$: \f$ L_i^\top = \mathrm{diag}( ( Q_i
  *   )_{jj}^{1/2} ) \f$ if \f$ Q_i \f$ is diagonal, otherwise
  *   \f$ \lambda^{1/2} v^\top \f$ for each eigenpair \f$ ( \lambda , v )
  *   \f$ of \f$ Q_i \f$ on \f$ J_i \f$ with \f$ \lambda > \delta
  *   \lambda_{\max} \f$, \f$ \delta = 10^{-6} \f$, the row being
  *   refused (the std::invalid_argument exception) if an eigenvalue is
  *   below \f$ - \delta \lambda_{\max} \f$, i.e., if \f$ Q_i \f$ is not
  *   positive semidefinite; no auxiliary column is needed;
  *
  * - with bit 16, each sum-exp row is the linear row \f$ \sum_k s_{ik} +
  *   l_i^\top x \leq u_i \f$ of "hard_lift" [see
  *   generate_abstract_variables()] and, for each term, the
  *   ExponentialConeConstraint (group "hard_exp")
  *   \f[
  *     ( s_{ik} \,,\, 1 \,,\, a_{ik}^\top x + b_{ik} + \log c_{ik} )
  *     \;\;,\qquad s_{ik} \geq c_{ik} \exp( a_{ik}^\top x + b_{ik} )
  *     \;\;;
  *   \f]
  *
  * - with bit 32, each p-norm row is the linear rows \f$ s_i t_i +
  *   l_i^\top x \leq u_i \f$ and, if \f$ p_i \neq 2 \f$, \f$ \sum_k
  *   r_{ik} - t_i \leq 0 \f$ of "hard_lift" and, with \f$ z_{ik} =
  *   a_{ik}^\top x + b_{ik} \f$, for \f$ p_i > 1 \f$, \f$ p_i \neq 2
  *   \f$, the PowerConeConstraint of \f$ \alpha = 1 / p_i \f$ of each term
  *   (group "hard_pow")
  *   \f[
  *     ( r_{ik} \,,\, t_i \,,\, z_{ik} ) \;\;,\qquad
  *     r_{ik} \geq | z_{ik} |^{p_i} / t_i^{p_i - 1} \;\;,
  *   \f]
  *   for \f$ p_i = 2 \f$ the SOConeConstraint \f$ ( t_i \,,\, A_i x +
  *   b_i ) \f$ (group "hard_soc"), and for \f$ p_i = 1 \f$ the linear
  *   rows \f$ \pm z_{ik} - r_{ik} \leq 0 \f$ of "hard_lift", exact,
  *   with no cone.
  *
  * The bits 16 and 32 are read from the BlockConfig by
  * generate_abstract_variables(), which makes the auxiliary columns: those
  * of \p stcc must be the same, or the std::invalid_argument exception is
  * thrown. Also refused are bit 8 with bit 1, or with bit 4 of the
  * static_variables [see generate_abstract_variables()], a kind of row
  * being either cones or cuts. A row in the cone form is no business of
  * the separation [see generate_dynamic_constraints()], of the initial cuts
  * and of cut_rows_hold(): it is in the model, as the linear rows are, and
  * the inner Solver must take its cones, which only some do (e.g.,
  * MOSEKMILPSolver and ClarabelMILPSolver, the other :MILPSolver refusing
  * them); a Solver may also refuse quadratic rows together with cones, so
  * that with bit 16 or 32 the quadratic rows had better be cones or cuts
  * too.
  *
  * The bit 64 (not by default) asks for the implied rows of the terms of
  * the sum-exp and p-norm hard rows imposed by cuts, lazy as the linear
  * hard rows of bit 2 (and with the same \f$ k \f$): since the terms are
  * positive, \f$ \sum_k c_{ik} e^{z_{ik}} + l_i^\top x \leq u_i \f$, with
  * \f$ z_{ik} = a_{ik}^\top x + b_{ik} \f$, implies for each k
  *
  * \f[
  *   z_{ik} + \log c_{ik} \leq \log( u_i - l_i^\top x ) \;\;,
  * \f]
  *
  * the linear row \f$ a_{ik}^\top x \leq \log( u_i / c_{ik} ) - b_{ik} \f$
  * if \f$ l_i = 0 \f$, and \f$ s_i \| A_i x + b_i \|_{p_i} + l_i^\top x
  * \leq u_i \f$ implies \f$ \pm s_i z_{ik} + l_i^\top x \leq u_i \f$, as
  * \f$ \| \cdot \|_p \geq \| \cdot \|_\infty \f$ [see
  * generate_dynamic_constraints()]. They are necessary and not sufficient
  * (where they all hold, the nonlinear part of the row may still exceed
  * the room \f$ u_i - l_i^\top x \f$ by a factor up to \f$ m_i \f$ for a
  * sum-exp row and \f$ m_i^{1/p_i} \f$ for a p-norm row, \f$ m_i \f$ being
  * the number of terms), and cut off in a few passes the points far from
  * the row, e.g., where a dose is 0. A row in the cone form has none, nor
  * has a quadratic row. For a p-norm row that is not lifted, they are its
  * initial cuts below with \f$ w = \pm e_k \f$, which bit 64 adds one by
  * one, as they are violated, instead of all at once.
  *
  * Then come the dynamic groups: "link" [see get_link_rows()], empty,
  * "hard_cuts", the cuts of the nonlinear hard rows, "hard_lazy", the
  * lazy hard rows, empty, and "hard_implied", the implied rows of the
  * terms, empty [see generate_dynamic_constraints()].
  *
  * With \f$ h > 0 \f$, "hard_cuts" starts with the initial cuts, a few
  * cuts at points of the boundary of each row that are known without a
  * solution, which save the first solves of the loop; they are cuts as the
  * others, but they never age [see generate_dynamic_constraints()]. They
  * are, for each term of a lifted row, the tangents at the two ends of the
  * range of its argument that the right-hand side \f$ u \f$ allows to a
  * term alone, i.e., \f$ \bar{z} = \log( u / c_{ik} ) \f$ and \f$ \bar{z} =
  * \log( u / ( m_i c_{ik} ) ) \f$ for a sum-exp row of \f$ m_i \f$ terms
  * (if \f$ u > 0 \f$), \f$ \rho = \pm 1 \f$ for a p-norm row and \f$
  * \bar{x}_j = \pm ( 2 e_i / ( Q_i )_{jj} )^{1/2} \f$ for a quadratic row
  * (if \f$ e_i > 0 \f$). A quadratic row that is not lifted and whose \f$
  * Q_i \f$ is diagonal, on the columns \f$ J_i \f$, gets the cuts tangent
  * to the ellipsoid that it defines on the \f$ x_j \f$, \f$ j \in J_i \f$,
  * the other \f$ x \f$ being 0, at the \f$ h \f$ points of angles \f$ 2 \pi
  * q / h \f$ if \f$ | J_i | = 2 \f$, at the \f$ 2 | J_i | \f$ ends of the
  * axes otherwise; one that is not diagonal gets none. A p-norm row that is
  * not lifted gets the cuts \f$ s_i w^\top ( A_i x + b_i ) + l_i^\top x
  * \leq u_i \f$ for the \f$ w \f$ of the dual norm of the \f$ h \f$
  * directions of angles \f$ 2 \pi q / h \f$ if \f$ A_i \f$ has 2 rows,
  * \f$ w = \pm e_k \f$ otherwise; a sum-exp row that is not lifted gets
  * none. With \f$ h \f$ points on a circle, the polygon of the cuts is
  * within a relative \f$ 1 / \cos( \pi / h ) - 1 \f$ of the row. */

 void generate_abstract_constraints( Configuration * stcc = nullptr )
  override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// separates the cuts of the nonlinear hard rows at the current x
 /** Adds to the dynamic group "hard_cuts" a linear cut for each nonlinear
  * hard row \f$ g_i( x ) \leq u_i \f$ imposed by cuts, i.e., not by
  * cones [see generate_abstract_constraints()], that the current values of
  * the ColVariable \f$ x \f$ violate, i.e., such that \f$ ( g_i( x ) - u_i
  * ) / \sigma_i( x ) > \tau \f$, \f$ \sigma_i( x ) \f$ being the scale
  * of the row [see hard_row_violation()]. The cut is the linearization
  *
  * \f[
  *   \nabla g_i( \bar{x} )^\top x \leq u_i - g_i( \bar{x} ) +
  *   \nabla g_i( \bar{x} )^\top \bar{x}
  * \f]
  *
  * at a point \f$ \bar{x} \f$, valid since \f$ g_i \f$ is convex, divided by
  * \f$ \max\{ 1 , \| \nabla g_i( \bar{x} ) \|_\infty \} \f$ [see
  * hard_row_value()]. The point \f$ \bar{x} \f$ is \f$ x \f$, unless
  * the boundary point is asked for and row i has been found strictly
  * satisfied, \f$ g_i( x_0 ) < u_i \f$, at a previous call, \f$ x_0 \f$
  * being the last such point: then \f$ \bar{x} = x_0 + \lambda ( x - x_0
  * ) \f$ with \f$ \lambda \in ( 0 , 1 ] \f$ where the segment crosses the
  * boundary \f$ g_i = u_i \f$ (up to \f$ \tau \sigma_i( x ) \f$, by a
  * safeguarded regula falsi), whose cut is tangent to the set of
  * the row and still separates \f$ x \f$; if that cut is not finite
  * (e.g., \f$ g_i \f$ is NaN where the search ends), the cut is that at
  * \f$ x \f$. In the logarithmic form, a sum-exp row is linearized as
  *
  * \f[
  *   \log \sum_k c_{ik} \exp( a_{ik}^\top x + b_{ik} ) - \log( u_i -
  *   l_i^\top x ) \leq 0 \;\;,
  * \f]
  *
  * a convex function on \f$ u_i - l_i^\top x > 0 \f$, where the row holds,
  * whose gradient is bounded; this is done where \f$ u_i - l_i^\top
  * \bar{x} > 0 \f$, the cut being otherwise that of the row itself. A cut
  * with the same coefficients and right-hand side (up to 1e-9 relative) as
  * one of the same row already in the group is not added again, and no cut
  * is ever removed but by the ageing below and by set_hard_se(),
  * set_hard_SEl() and set_hard_SEb() [see there]; set_hard_eq(),
  * set_hard_pn(), set_hard_Cq(), set_hard_PNl() and set_hard_PNb() change
  * the cuts of the rows they change into cuts of the new rows. The cuts
  * are added by Block::add_dynamic_constraints() with eNoBlck.
  *
  * If the linear hard inequality rows are lazy [see
  * generate_abstract_constraints()], it also adds to the dynamic group
  * "hard_lazy" the rows \f$ c_i^\top x \leq d_i \f$ not in it yet that
  * the current \f$ x \f$ violates by more than \f$ \tau_L \max\{ 1 ,
  * | d_i | \} \f$ (\f$ \tau_L \f$ below), the \f$ k \f$ most violated
  * ones if they are more than \f$ k > 0 \f$; a lazy row is never
  * removed, but all are when set_hard_C() or set_hard_d() change the data,
  * and the next calls add again those that the new data have violated;
  * those that are bounds [see generate_abstract_constraints()] are not
  * separated.
  *
  * If the implied rows are asked for (bit 64 of static_constraints [see
  * generate_abstract_constraints()]), each sum-exp or p-norm row violated
  * as above gives the implied rows of its terms not in "hard_implied" yet
  * that \f$ x \f$ violates by more than \f$ \tau_L \f$, the violation of
  * term k being that of the row with term k alone, \f$ c_{ik} e^{z_{ik}}
  * + l_i^\top x - u_i \f$ (\f$ s_i | z_{ik} | + l_i^\top x - u_i \f$ for a
  * p-norm row), relative to \f$ \max\{ 1 , | u_i | , c_{ik} e^{z_{ik}} ,
  * | l_i |^\top | x | \} \f$, as in hard_row_violation() for a row of one
  * term; the \f$ k \f$ most violated ones enter, if they are more than
  * \f$ k > 0 \f$. The row is the linear one of generate_abstract_constraints()
  * if \f$ l_i = 0 \f$ (\f$ u_i > 0 \f$, else none) and for a p-norm row
  * (the sign of \f$ z_{ik} \f$), and, for a sum-exp row with \f$ l_i \neq
  * 0 \f$, the tangent at the current \f$ \bar{x} \f$ of the concave right-
  * hand side, \f$ \bar{u} = u_i - l_i^\top \bar{x} > 0 \f$,
  *
  * \f[
  *   a_{ik}^\top x + l_i^\top x / \bar{u} \leq \log \bar{u} + l_i^\top
  *   \bar{x} / \bar{u} - b_{ik} - \log c_{ik} \;\;,
  * \f]
  *
  * valid since it replaces a concave function with an overestimate; each
  * row is divided by \f$ \max\{ 1 , \| \cdot \|_\infty \} \f$ of its
  * coefficients. A term has at most one implied row (two for a p-norm row,
  * one for each sign) in the model; they age and are removed as the cuts
  * (\f$ a \f$ below), being mostly inactive at the optimum, and
  * set_hard_se(), set_hard_pn(), set_hard_SEb() and set_hard_PNb() shift
  * their right-hand sides where they stay valid, the others going [see
  * there].
  *
  * A lifted row [see generate_abstract_variables()] violated at \f$ x \f$
  * as above is cut in the space of its terms: at the current values of
  * \f$ x \f$ and of the auxiliary columns, a term is violated if the
  * value \f$ f \f$ of its right-hand side exceeds its column by more than
  * \f$ \tau \max\{ 1 , | f | , | s | \} \f$, \f$ s \f$ being the column,
  * and the most violated term always is; with \f$ \theta > 0 \f$ (below),
  * also the most violated terms whose violations \f$ f - s > 0 \f$ sum to
  * at least \f$ \theta \f$ times their sum \f$ E_i \f$ over all the terms
  * of the row are, so that each pass removes at least \f$ \theta \f$ of
  * the excess \f$ E_i \f$ at the current point, also when it is spread on
  * many terms each below the tolerance, which one at a time would take a
  * pass each. Each violated term gets the cut tangent to its row at the
  * current point, i.e., with \f$ z = a_{ik}^\top x + b_{ik} \f$,
  *
  * \f[
  *   s_{ik} \geq c_{ik} e^{\bar{z}} ( 1 + z - \bar{z} ) \;\;,\qquad
  *   r_{ik} \geq p_i \, \mathrm{sgn}( \rho ) | \rho |^{p_i - 1} z -
  *   ( p_i - 1 ) | \rho |^{p_i} t_i \;\;,\qquad
  *   s_{ij} \geq ( Q_i )_{jj} \bar{x}_j x_j - \tfrac{1}{2} ( Q_i )_{jj}
  *   \bar{x}_j^2 \;\;,
  * \f]
  *
  * at \f$ \bar{z} = z \f$, \f$ \rho = z / t_i \f$ and \f$ \bar{x}_j = x_j
  * \f$ (the second is valid for any \f$ \rho \f$ by Young's inequality,
  * and \f$ \rho \f$ is taken large enough to separate the point if \f$
  * t_i \leq 0 \f$), divided by \f$ \max\{ 1 , \| \cdot \|_\infty \} \f$ of
  * its coefficients. With the boundary point, \f$ \bar{z} \f$ and \f$ |
  * \bar{x}_j | \f$ are at most the values at which the term alone takes
  * all the room \f$ B \f$ that the linear row leaves it at the current
  * point (\f$ c_{ik} e^{\bar{z}} \leq B \f$, \f$ ( Q_i )_{jj} \bar{x}_j^2 /
  * 2 \leq B \f$, if \f$ B > 0 \f$): the cut still separates the point,
  * since its column is at most \f$ B \f$, and its coefficients stay
  * bounded; if it does not by more than the tolerance (a room \f$ B \f$
  * far below the value of the term puts \f$ \bar{z} \f$ where the term
  * is flat), the cut is taken at \f$ z \f$ instead. The cuts of the terms
  * do not depend on \f$ u_i \f$, \f$ l_i \f$ or \f$ c_i \f$, and they are
  * linear in \f$ b_{ik} \f$, so that they survive all the changes of the
  * data [see set_hard_se() and the others].
  *
  * A term of a sum-exp or quadratic row may get \f$ n_t > 1 \f$ tangents
  * at a call (below), at \f$ \bar{z} + j h \f$ (\f$ \bar{x}_j + j h \f$)
  * for \f$ j = 0 , -1 , 1 , -2 , \dots \f$, the negative \f$ j \f$
  * towards the smaller values of the term, i.e., an outer approximation
  * of the term by \f$ n_t \f$ pieces at once: \f$ h \f$ is given, or,
  * if 0, it is \f$ ( 8 \varepsilon / \phi'' )^{1/2} \f$, \f$ \phi'' =
  * c_{ik} e^{\bar{z}} \f$ (at most 1) or \f$ ( Q_i )_{jj} \f$ the second
  * derivative of the term and \f$ \varepsilon = \tau \max\{ 1 , | f | ,
  * | s | \} \f$ its tolerance, the step at which the gap between the term
  * and the larger of two tangents, at most \f$ \phi'' h^2 / 8 \f$, is
  * within the tolerance. The cuts in the space of the terms converge term
  * by term, and these take more of the curve of each term at each pass,
  * as a cone does in one row.
  *
  * With the aggregate (bit 4 of the method), the terms of a lifted
  * sum-exp or quadratic row are active, cut in the space of their
  * columns, once one of them is chosen as above, and a term not active
  * is a candidate only if \f$ f \geq \mu ( u_i - l_i^\top x ) / m_i \f$,
  * \f$ m_i \f$ the terms of the row, i.e., if it is worth at least \f$
  * \mu \f$ times the mean share of the room of the terms; the others,
  * the set \f$ N \f$, stay in \f$ x \f$ in one cut, that of the row with
  * the active terms in their columns, if violated beyond \f$ \tau \f$,
  *
  * \f[
  *   \sum_{k \notin N} s_{ik} + \sum_{k \in N} c_{ik} e^{\bar{z}_k +
  *   \delta} ( 1 + z_k - \bar{z}_k - \delta ) + l_i^\top x \leq u_i \;\;,
  * \f]
  *
  * \f$ \delta = 0 \f$, or, with the boundary point, \f$ \delta = \log( B
  * / G ) \f$ if \f$ B > 0 \f$ and \f$ G > B \f$, \f$ G \f$ the value of
  * the terms in \f$ N \f$ and \f$ B \f$ the room that the linear row
  * leaves them (and \f$ \bar{x}_j \f$ times \f$ ( B / G )^{1/2} \f$ for a
  * quadratic row), still at \f$ \delta = 0 \f$ if that does not cut the
  * point off beyond \f$ \tau \f$; it is valid for any \f$ N \f$, each
  * tangent being below its term, and so below its column, also when the
  * active terms grow. Its right-hand side shifts with \f$ u_i \f$, and it
  * goes when \f$ l_i \f$ or \f$ b_i \f$ change. The terms far below the
  * mean, which in a sum-exp row of many terms are most of them, take no
  * cut of their own, and the aggregate has no term close to a maximum of
  * them, which is what slows the cuts in \f$ x \f$ of the whole row.
  *
  * With \f$ \theta \f$ adaptive (bit 8 of the method), each lifted
  * sum-exp or quadratic row has its own \f$ \theta_i \f$, \f$ \theta \f$
  * at the first call that finds it violated: at each later one, \f$
  * \theta_i \f$ halves if the row has more than \f$ \gamma m_i \f$ cuts
  * (the initial ones excepted), else it becomes \f$ ( 1 + \theta_i ) / 2
  * \f$ if the excess \f$ E_i \f$ of the candidates is more than \f$ ( 1 -
  * \kappa ) \f$ times that of the call before, i.e., if a pass removed
  * less than \f$ \kappa \f$ of it, as the cut pools of the solvers of
  * mixed-integer nonlinear programs do [see get_cover_fraction()].
  *
  * The parameters come from \p dycc or, if it is not one of the following,
  * from the dynamic_constraints Configuration of the BlockConfig: a
  * SimpleConfiguration< double > is \f$ \tau \f$ (1e-9 if none), a
  * SimpleConfiguration< std::pair< double , int > > is \f$ \tau \f$ and
  * the bits of the method, 1 for the boundary point, 2 for the
  * logarithmic form of the sum-exp rows, 4 for the aggregate and 8 for
  * \f$ \theta \f$ adaptive (0 if none), and a
  * SimpleConfiguration< std::vector< double > > is \f$ \tau \f$, the bits,
  * a number \f$ q \geq 0 \f$, a number \f$ a \geq 0 \f$, a tolerance
  * \f$ \tau_L \geq 0 \f$, a fraction \f$ \theta \in [ 0 , 1 ] \f$, the
  * number \f$ n_t \geq 1 \f$ of the tangents of a term, their step \f$ h
  * \geq 0 \f$, the share \f$ \mu \geq 0 \f$ of the candidate terms, and
  * the \f$ \kappa \in [ 0 , 1 ] \f$ and \f$ \gamma \geq 0 \f$ of \f$
  * \theta \f$ adaptive (the missing entries taking these defaults, \f$ q =
  * 1 \f$, \f$ a = 0 \f$, \f$ \tau_L = \tau \f$, \f$ \theta = 0 \f$, \f$
  * n_t = 1 \f$, \f$ h = 0 \f$, \f$ \mu = 1 \f$, \f$ \kappa = 0.5 \f$ and
  * \f$ \gamma = 4 \f$, the last five since 0.9.0); the first two forms
  * have \f$ \tau_L = \tau \f$ and \f$ \theta = 0 \f$:
  *
  * - \f$ q \f$ is the largest number of cuts that a violated row gets at
  *   each call (all of them if \f$ q = 0 \f$): the \f$ q \f$ most violated
  *   terms of a lifted row, and, for a row that is not lifted and with the
  *   boundary point, also the cut at \f$ x \f$ besides that at the boundary
  *   point if \f$ q \neq 1 \f$;
  *
  * - \f$ a > 0 \f$ removes a cut that has not been active at the current
  *   point, i.e., whose slack exceeds \f$ \tau \max\{ 1 , | r | \} \f$, \f$
  *   r \f$ being its right-hand side (hence whose multiplier is 0), at
  *   \f$ a \f$ calls in a row, the initial cuts excepted [see
  *   generate_abstract_constraints()]; this is done only at a call that
  *   adds some cut, so that a removal never asks for a further solve by
  *   itself, and a removed cut comes back as any other if it is violated
  *   again. Removing the inactive cuts may make the loop of solves cycle,
  *   which is why it is off by default;
  *
  * - \f$ \tau_L \f$ is the tolerance of the lazy linear rows, which may
  *   be larger than the \f$ \tau \f$ of the cuts: an interior-point inner
  *   Solver leaves the rows violated by about its accuracy, and a lazy row
  *   so violated would enter the model a few at a time, while a cut that
  *   the inner Solver already has is not added again [see
  *   cut_rows_hold()], so that \f$ \tau \f$ may stay below it; it is
  *   also the tolerance of the implied rows;
  *
  * - \f$ \theta \f$ is the fraction of the excess of the terms of a lifted
  *   row that the cuts of a call cover, still at most \f$ q \f$ of them
  *   (0, the default, takes only the terms violated beyond \f$ \tau \f$);
  *   the cuts in the space of the terms converge term by term, see Lubin
  *   et al. in generate_abstract_variables(), and the boundary point is
  *   that of
  *
  *   J. Kronqvist, A. Lundell, T. Westerlund, "The extended supporting
  *   hyperplane algorithm for convex mixed-integer nonlinear programming",
  *   J. Global Optim. 64(2):249-272, 2016, doi 10.1007/s10898-015-0322-3.
  */

 void generate_dynamic_constraints( Configuration * dycc = nullptr )
  override;

/*---------------------- Methods for handling Objective --------------------*/
 /// generates the FRealObjective of the HQPBlock
 /** Generates the FRealObjective, a minimization one whose DQuadFunction
  * has as active Variable \f$ x \f$, then \f$ v \f$, then \f$ w \f$, in the
  * order of generate_abstract_variables(); the coefficients (linear and
  * quadratic) are those of the current level, i.e., \f$ ( - \varepsilon
  * r_j c_j , \varepsilon r_j / 2 ) \f$ for \f$ x_j \f$, \f$ ( 0 , 1 / 2 )
  * \f$ for the slacks in the Objective and \f$ ( 0 , 0 ) \f$ for the
  * others. */

 void generate_objective( Configuration * objc = nullptr ) override;

/*-------------- Methods for checking the state of the HQPBlock ------------*/
 /// returns true if any part of the abstract representation is there

 bool anyone_there( void ) const override
 {
  return( AR ? true : Block::anyone_there() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the current x satisfies the hard rows
 /** With \p useabstract == false, returns true if the current values of the
  * ColVariable \f$ x \f$ satisfy all the hard rows of the data, those of
  * the nonlinear ones being computed by the HQPBlock [see hard_row_value()]
  * whatever their abstract representation; the rows of the levels, which
  * have slacks, are not checked. With \p useabstract == true (and the
  * abstract representation there), it checks instead all the ColVariable
  * and all the FRowConstraint of the abstract representation, the cuts
  * included, and its ConeConstraint, if any [see
  * ConeConstraint::is_feasible()]. The tolerance comes from \p fsbc or, if
  * it is not one of the following, from the is_feasible Configuration of
  * the BlockConfig: a
  * SimpleConfiguration< double > is the largest violation of a row,
  * relative to \f$ \max\{ 1 , | r | \} \f$ for a linear row of
  * right-hand side \f$ r \f$, as RowConstraint::rel_viol(), and to the
  * scale \f$ \sigma_i( x ) \f$ of hard_row_violation() for a nonlinear
  * one, and a SimpleConfiguration< std::pair< double , int > > is that
  * and whether the violation is relative (non-zero) or absolute; if none,
  * Block::DefaultFeasTol, relative. */

 bool is_feasible( bool useabstract = false ,
                   Configuration * fsbc = nullptr ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the current x satisfies the separated rows
 /** Returns true if the current values of the ColVariable \f$ x \f$ satisfy
  * each nonlinear hard row imposed by cuts, \f$ g_i( x ) \leq u_i \f$, up to
  * the \f$ \tau \f$ of generate_dynamic_constraints() relative to the
  * scale \f$ \sigma_i( x ) \f$ of the row [see hard_row_violation()],
  * \f$ \tau \f$ coming from \p dycc as there, i.e., if a call of it would
  * add no cut for these rows; e.g., false after a loop of solves that has
  * stopped at its largest number of passes before the cuts converged. The
  * rule is that of the separation: a row violated beyond the tolerance
  * still holds if the last call of generate_dynamic_constraints() was at
  * this very \f$ x \f$ and each cut it gave for the row was finite and
  * already in the model [see known_cut()], since the violation is then the
  * accuracy of the inner Solver on cuts it has (e.g., the primal tolerance
  * of an active-set method above \f$ \tau \f$), which no cut can remove. With
  * the linear hard rows lazy, it also returns false if one of them that is
  * not in the model is violated beyond \f$ \tau_L \max\{ 1 , | d_h | \}
  * \f$, i.e., if the separation would add it; those in the model are the
  * inner Solver's, and so are the rows in the cone form [see
  * generate_abstract_constraints()], which are not checked. With the
  * implied rows, it also returns false if a nonlinear hard row violated
  * beyond \f$ \tau \f$ has an implied row not in the model violated
  * beyond \f$ \tau_L \f$, which the separation would add. */

 [[nodiscard]] bool cut_rows_hold( Configuration * dycc = nullptr ) const;

/*----------------------- Methods for reading the data ---------------------*/
 /// returns the number \f$ n \f$ of variables

 [[nodiscard]] Index get_num_var( void ) const override { return( f_n ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number \f$ P \f$ of levels

 [[nodiscard]] Index get_num_levels( void ) const override {
  return( v_A.size() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number \f$ m_p \f$ of equality rows of level p

 [[nodiscard]] Index get_num_eq_rows( Index p ) const {
  return( v_eq_start[ p + 1 ] - v_eq_start[ p ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number \f$ l_p \f$ of inequality rows of level p

 [[nodiscard]] Index get_num_ineq_rows( Index p ) const {
  return( v_in_start[ p + 1 ] - v_in_start[ p ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the index of the first equality row of level p among all
 /** Returns the index, among the equality rows of all the levels (hence
  * also among the ColVariable \f$ v \f$ and the FRowConstraint "eq"), of
  * the first equality row of level p; p == get_num_levels() is allowed,
  * giving the total number of equality rows. */

 [[nodiscard]] Index get_eq_start( Index p ) const {
  return( v_eq_start[ p ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the index of the first inequality row of level p among all

 [[nodiscard]] Index get_ineq_start( Index p ) const {
  return( v_in_start[ p ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the matrix \f$ A_p \f$

 [[nodiscard]] const SparseMatrix & get_A( Index p ) const {
  return( v_A[ p ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the matrix \f$ C_p \f$

 [[nodiscard]] const SparseMatrix & get_C( Index p ) const {
  return( v_C[ p ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns \f$ b \f$ of all levels, \f$ b_p \f$ from get_eq_start( p ) on

 [[nodiscard]] const Vec_double & get_b( void ) const { return( v_b ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns \f$ d \f$ of all levels, \f$ d_p \f$ from get_ineq_start( p ) on

 [[nodiscard]] const Vec_double & get_d( void ) const { return( v_d ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the diagonals of all the \f$ W^e_p \f$, as get_b()

 [[nodiscard]] const Vec_double & get_we( void ) const { return( v_we ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the diagonals of all the \f$ W^i_p \f$, as get_d()

 [[nodiscard]] const Vec_double & get_wi( void ) const { return( v_wi ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the form of the margin of each inequality row, as get_d()
 /** Returns the form (0, 1 or 2) of the margin by which next_level() fixes
  * the slack of each inequality row of the levels [see fixed_slack()], in
  * the order of get_d(); empty if all are 0. */

 [[nodiscard]] const std::vector< unsigned char > & get_ineq_tol_form(
                                                             void ) const {
  return( v_tol_form );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the form of the margin of each inequality row
 /** Sets the form (0, 1 or 2) of the margin of each inequality row of the
  * levels, in the order of get_d() [see fixed_slack()]; \p f must have
  * one entry for each row, or none (all 0), and the std::invalid_argument
  * exception is thrown otherwise or if an entry is larger than 2. No
  * Modification is issued: the form only acts at the next call of
  * next_level(). */

 void set_ineq_tol_form( std::vector< unsigned char > f );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the hard rows [see HardRows]

 [[nodiscard]] const HardRows & get_hard_rows( void ) const {
  return( f_hard );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the value at x of a nonlinear hard row, and its gradient
 /** Returns the value at \p x (of size \f$ n \f$) of the left-hand side
  * \f$ g_i \f$ of the nonlinear hard row i of kind \p k [see HardRows],
  * i.e., \f$ \tfrac{1}{2} x^\top Q_i x + c_i^\top x \f$, \f$ \sum_k
  * c_{ik} \exp( a_{ik}^\top x + b_{ik} ) + l_i^\top x \f$ or \f$ s_i \| z
  * \|_{p_i} + l_i^\top x \f$ with \f$ z = A_i x + b_i \f$, and, if \p g
  * is not nullptr, writes in it its gradient there, of a p-norm row \f$
  * s_i A_i^\top w + l_i \f$ with \f$ w \f$ in the unit ball of the dual
  * norm and \f$ w^\top z = \| z \|_{p_i} \f$ (\f$ w = 0 \f$ if \f$ z = 0
  * \f$, a subgradient). Throws std::invalid_argument if the row is not
  * there or \p x has the wrong size. */

 [[nodiscard]] double hard_row_value( hard_row_kind k , Index i ,
                                      const Vec_double & x ,
                                      Vec_double * g = nullptr ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the violation at x of a nonlinear hard row, relative to its scale
 /** Returns the violation at \p x of the nonlinear hard row i of kind \p k,
  * \f$ g_i( x ) = \varphi_i( x ) + l_i^\top x \leq u_i \f$ with \f$
  * \varphi_i \f$ its nonlinear part (\f$ \tfrac{1}{2} x^\top Q_i x \f$,
  * \f$ \sum_k c_{ik} \exp( a_{ik}^\top x + b_{ik} ) \f$ or \f$ s_i \|
  * A_i x + b_i \|_{p_i} \f$) and \f$ l_i \f$ its linear part [see
  * hard_row_value()], relative to the scale of the row at \p x:
  *
  * \f[
  *   \frac{ g_i( x ) - u_i }{ \sigma_i( x ) } \;\;,\qquad
  *   \sigma_i( x ) = \max\{ 1 \,,\, | u_i | \,,\, | \varphi_i( x ) |
  *   \,,\, | l_i |^\top | x | \} \;\;,
  * \f]
  *
  * positive if the row is violated; on an infinite scale, + infinity for
  * a positive violation and - infinity for a negative one (e.g., for
  * \f$ u_i = +\infty \f$, the row never being violated). The
  * violation \f$ \varphi_i( x ) + l_i^\top x - u_i \f$ is the difference
  * of the three quantities in \f$ \sigma_i \f$, and it is computed in
  * floating point with an error of the order of \f$ \epsilon \sigma_i( x )
  * \f$, \f$ \epsilon \f$ being the machine
  * precision (\f$ | l_i |^\top | x | \f$ rather than \f$ | l_i^\top x |
  * \f$ is the bound of the error of a dot product); and a row whose
  * right-hand side is 0, as the epigraph \f$ \varphi_i( x ) - t \leq 0
  * \f$ of a nonlinear objective, has no other scale than these. The
  * measure is that of ConeConstraint::relative_violation(), the violation
  * divided by \f$ \max\{ 1 , \| y \|_\infty \} \f$, \f$ y \f$ being
  * here the values that the row compares, and on a linear row (\f$
  * \varphi_i = 0 \f$) with \f$ | l_i |^\top | x | \leq \max\{ 1 , | u_i |
  * \} \f$ it is that of RowConstraint::rel_viol(); it does not change if
  * the row is multiplied by a positive factor, as long as \f$ \sigma_i( x
  * ) > 1 \f$, and below 1 it is the absolute violation, as in the core. It
  * is the one measure of the nonlinear hard rows in
  * generate_dynamic_constraints(), cut_rows_hold() and is_feasible() with
  * useabstract == false. If \p value and \p scale are not nullptr, \f$
  * g_i( x ) \f$ and \f$ \sigma_i( x ) \f$ are written in them. Throws
  * std::invalid_argument as hard_row_value(). */

 [[nodiscard]] double hard_row_violation( hard_row_kind k , Index i ,
                                          const Vec_double & x ,
                                          double * value = nullptr ,
                                          double * scale = nullptr ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the hierarchy has hard rows

 [[nodiscard]] bool has_hard_rows( void ) const {
  return( ! ( f_hard.b.empty() && f_hard.d.empty() && f_hard.eq.empty() &&
	      f_hard.se.empty() && f_hard.pn.empty() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the weight \f$ \varepsilon \f$ of the regularization

 [[nodiscard]] double get_regularization( void ) const { return( f_eps ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the weights \f$ r_j \f$ of the regularization (empty: all ones)

 [[nodiscard]] const Vec_double & get_regularization_weights( void ) const {
  return( v_rw );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the center \f$ c \f$ of the regularization (empty means 0)

 [[nodiscard]] const Vec_double & get_center( void ) const {
  return( v_center );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the factor of the whole Objective [see set_objective_scale()]

 [[nodiscard]] double get_objective_scale( void ) const { return( f_scale ); }

/*------------------- Methods for reading the stage data -------------------*/
 /// returns the number \f$ N \f$ of stages, 0 if there is no stage data

 [[nodiscard]] Index get_num_stages( void ) const {
  return( f_stages.num_stages );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the stage of each column (empty if there is no stage data)

 [[nodiscard]] const std::vector< Index > & get_var_stage( void ) const {
  return( f_stages.var_stage );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns 1 for each column that is a state, 0 for an input

 [[nodiscard]] const std::vector< Index > & get_var_state( void ) const {
  return( f_stages.var_state );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the stage of each equality row, as get_b() (empty: not given)

 [[nodiscard]] const std::vector< Index > & get_eq_stage( void ) const {
  return( f_stages.eq_stage );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the stage of each inequality row, as get_d() (empty: not given)

 [[nodiscard]] const std::vector< Index > & get_ineq_stage( void ) const {
  return( f_stages.ineq_stage );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the level whose equality rows are the dynamics

 [[nodiscard]] Index get_dynamics_level( void ) const {
  return( f_stages.dynamics_level );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the independent subsystems of the dynamics
 /** Returns the partition of the columns into the subsystems that the
  * dynamics does not link: two columns are in the same subsystem if an
  * equality row of the level of the dynamics has entries on both, and the
  * subsystems are the connected components of this relation, numbered by
  * their first column. The owner of each equality and inequality row of
  * all the levels, as get_b() and get_d(), is the subsystem of all its
  * entries, and Inf< Index >() if it has entries on more than one subsystem
  * (a coupling row) or none. Without stage data each column is a subsystem
  * of its own. The cost is linear in the entries of the rows; nothing is
  * kept from a call to the next. */

 [[nodiscard]] Subsystems get_subsystems( void ) const;

/*------------ Methods for reading the abstract representation -------------*/
 /// returns the ColVariable \f$ x \f$

 [[nodiscard]] const std::vector< ColVariable > & get_x( void ) const {
  return( v_x );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the slacks \f$ v \f$ of all the levels

 [[nodiscard]] const std::vector< ColVariable > & get_v( void ) const {
  return( v_v );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the slacks \f$ w \f$ of all the levels

 [[nodiscard]] const std::vector< ColVariable > & get_w( void ) const {
  return( v_w );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the FRowConstraint of the equality rows of all the levels

 [[nodiscard]] const std::vector< FRowConstraint > & get_eq( void ) const {
  return( v_eq );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the FRowConstraint of the inequality rows of all the levels

 [[nodiscard]] const std::vector< FRowConstraint > & get_ineq( void ) const
 {
  return( v_in );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the FRowConstraint of the hard equality rows

 [[nodiscard]] const std::vector< FRowConstraint > & get_hard_eq( void )
  const { return( v_heq ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the FRowConstraint of the hard inequality rows

 [[nodiscard]] const std::vector< FRowConstraint > & get_hard_ineq( void )
  const { return( v_hin ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the FRowConstraint of the quadratic hard rows

 [[nodiscard]] const std::vector< FRowConstraint > & get_hard_quad( void )
  const { return( v_hqd ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the quadratic hard rows are imposed by cuts
 /** Returns true if the quadratic hard rows are imposed by cuts rather than
  * by the FRowConstraint "hard_quad" [see generate_abstract_constraints()],
  * as decided when the Constraint are generated. */

 [[nodiscard]] bool has_quad_cuts( void ) const { return( f_quad_cuts ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the nonlinear hard row i of kind k is lifted
 /** Returns true if the nonlinear hard row i of kind \p k is in the lifted
  * formulation [see generate_abstract_variables()], as decided when the
  * Variable are generated. */

 [[nodiscard]] bool is_lifted( hard_row_kind k , Index i ) const {
  return( nl_row( k , i ) < v_lift_first.size() &&
          v_lift_first[ nl_row( k , i ) ] < Inf< Index >() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the auxiliary columns of the lifted rows (the group "lift")

 [[nodiscard]] const std::vector< ColVariable > & get_lift_vars( void )
  const { return( v_aux ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the linear rows of the lifted rows (the group "hard_lift")
 /** Returns the FRowConstraint of the static group "hard_lift", those of
  * each lifted row in the order of the nonlinear hard rows (the quadratic
  * ones first, then the sum-exp ones, then the p-norm ones), one for a
  * sum-exp or a quadratic row and two for a p-norm one [see
  * generate_abstract_variables()]; in the cone form [see
  * generate_abstract_constraints()], one for a p-norm row with \f$ p_i = 2
  * \f$, and, with \f$ p_i = 1 \f$, the two then \f$ z_{ik} - r_{ik} \leq
  * 0 \f$ and \f$ - z_{ik} - r_{ik} \leq 0 \f$ for each term. */

 [[nodiscard]] const std::vector< FRowConstraint > & get_lift_rows( void )
  const { return( v_lrow ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the first auxiliary column of the lifted row i of kind k
 /** Returns the position in get_lift_vars() of the first auxiliary column
  * of the lifted row i of kind \p k, which must be lifted [see
  * is_lifted()]. */

 [[nodiscard]] Index get_lift_first( hard_row_kind k , Index i ) const {
  return( v_lift_first[ nl_row( k , i ) ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the term h of the lifted row i of kind k is active
 /** Returns true if the term \p h of the lifted row i of kind \p k has
  * been cut in the space of its column since the abstract representation
  * was generated, i.e., if it is out of the aggregate of the terms (bit 4
  * of the method [see generate_dynamic_constraints()]); false for all the
  * terms if the aggregate has not been asked for. */

 [[nodiscard]] bool is_active_term( hard_row_kind k , Index i , Index h )
  const {
  const Index r = nl_row( k , i );
  return( ( r < v_active.size() ) && ( h < v_active[ r ].size() ) &&
          v_active[ r ][ h ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the fraction theta of the lifted row i of kind k
 /** Returns the fraction \f$ \theta \f$ of the excess of the terms of the
  * lifted row i of kind \p k that the last call of
  * generate_dynamic_constraints() covered, when \f$ \theta \f$ is adaptive
  * (bit 8 of the method [see there]); -1 if it is not, or if the row has
  * not been violated at a call yet. */

 [[nodiscard]] double get_cover_fraction( hard_row_kind k , Index i ) const
 {
  const Index r = nl_row( k , i );
  return( r < v_theta.size() ? v_theta[ r ] : -1 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the nonlinear hard rows of kind k are cones
 /** Returns true if the nonlinear hard rows of kind \p k are in the cone
  * form [see generate_abstract_constraints()], as decided when the
  * Constraint are generated (for the quadratic rows) and when the Variable
  * are (for the others); all the rows of a kind are, or none, and \p i is
  * only checked to be one of them. */

 [[nodiscard]] bool is_cone( hard_row_kind k , Index i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the first cone of the nonlinear hard row i of kind k
 /** Returns the position of the first ConeConstraint of the nonlinear hard
  * row i of kind \p k in the vector of its class, get_rsoc_cones() for a
  * quadratic row, get_exp_cones() for a sum-exp one, get_pow_cones() or
  * get_soc_cones() for a p-norm one with \f$ p_i \neq 2 \f$ or \f$ p_i =
  * 2 \f$, the cones of its terms following in order; Inf< Index >() if the
  * row has no cone, i.e., if it is not in the cone form, or if it has no
  * term, or if it is a p-norm row with \f$ p_i = 1 \f$. */

 [[nodiscard]] Index get_cone_first( hard_row_kind k , Index i ) const {
  const Index r = nl_row( k , i );
  return( r < v_cone_first.size() ? v_cone_first[ r ] : Inf< Index >() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the cones of the quadratic hard rows (the group "hard_rsoc")

 [[nodiscard]] const std::vector< RotatedSOConeConstraint > &
  get_rsoc_cones( void ) const { return( v_rsoc ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the cones of the sum-exp hard rows (the group "hard_exp")

 [[nodiscard]] const std::vector< ExponentialConeConstraint > &
  get_exp_cones( void ) const { return( v_exp ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the power cones of the p-norm hard rows (the group "hard_pow")

 [[nodiscard]] const std::vector< PowerConeConstraint > &
  get_pow_cones( void ) const { return( v_pow ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the second-order cones of the 2-norm rows (the group "hard_soc")

 [[nodiscard]] const std::vector< SOConeConstraint > &
  get_soc_cones( void ) const { return( v_soc ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of terms of the lifted row i of kind k
 /** Returns the number of terms, hence of auxiliary columns \f$ s_{ik} \f$
  * or \f$ r_{ik} \f$, of the lifted row i of kind \p k, which must be
  * lifted [see is_lifted()]; 0 for a p-norm row with \f$ p_i = 2 \f$ in
  * the cone form, which has \f$ t_i \f$ only [see
  * generate_abstract_variables()]. */

 [[nodiscard]] Index get_lift_terms( hard_row_kind k , Index i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the linear hard inequality rows are lazy
 /** Returns true if the linear hard inequality rows enter the model only
  * once violated, in the group "hard_lazy" [see
  * generate_abstract_constraints()], as decided when the Constraint are
  * generated. */

 [[nodiscard]] bool has_lazy_hard( void ) const { return( f_lazy_hard ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the rows of the dynamic group "hard_lazy"
 /** Returns the std::list of the FRowConstraint of the dynamic Constraint
  * group "hard_lazy", the lazy hard inequality rows found violated so far,
  * each one as it would be in "hard_ineq" [see
  * generate_dynamic_constraints()]; it is meant to be changed by the
  * HQPBlock only. */

 [[nodiscard]] const std::list< FRowConstraint > & get_lazy_rows( void )
  const { return( v_lazy ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the implied rows of the terms are separated
 /** Returns true if the implied rows of the terms of the nonlinear hard
  * rows are asked for (bit 64 of static_constraints [see
  * generate_abstract_constraints()]), as decided when the Constraint are
  * generated. */

 [[nodiscard]] bool has_implied( void ) const { return( f_impl ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the rows of the dynamic group "hard_implied"
 /** Returns the std::list of the FRowConstraint of the dynamic Constraint
  * group "hard_implied", the implied rows of the terms of the nonlinear
  * hard rows in the model [see generate_dynamic_constraints()]; it is
  * meant to be changed by the HQPBlock only. */

 [[nodiscard]] const std::list< FRowConstraint > & get_implied_rows( void )
  const { return( v_impl ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the BoxConstraint of the group "hard_bounds"
 /** Returns the BoxConstraint of the static group "hard_bounds", the bounds
  * on each \f$ x_j \f$ given by the lazy linear hard inequality rows with
  * a single nonzero, empty if they are not bounds [see
  * generate_abstract_constraints()]. */

 [[nodiscard]] const std::vector< BoxConstraint > & get_hard_bounds( void )
  const { return( v_hbox ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the rows of the dynamic group "hard_cuts"
 /** Returns the std::list of the FRowConstraint of the dynamic Constraint
  * group "hard_cuts", the cuts of the nonlinear hard rows, each one with a
  * LinearFunction on \f$ x \f$ and \f$ - \infty \f$ as left-hand side
  * [see generate_dynamic_constraints()]; it is meant to be changed by the
  * HQPBlock only. */

 [[nodiscard]] const std::list< FRowConstraint > & get_cut_rows( void )
  const { return( v_cuts ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of calls of generate_dynamic_constraints()
 /** Returns the number of calls of generate_dynamic_constraints() since the
  * HQPBlock was constructed, i.e., of the passes of separation of the inner
  * Solvers. */

 [[nodiscard]] std::size_t get_num_separations( void ) const {
  return( f_num_sep );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the rows of the dynamic group "link"
 /** Returns the std::list of the FRowConstraint of the dynamic Constraint
  * group "link" of the HQPBlock, which is there (empty) as soon as the
  * Constraint are, and which the HQPBlock never changes: it is for an
  * ancestor that links the HQPBlock with Variable of its own, e.g., an
  * HQPDistBlock, which adds rows to it with Block::add_dynamic_constraints()
  * and relaxes and enforces them itself. The levels have nothing to do with
  * them. */

 [[nodiscard]] std::list< FRowConstraint > & get_link_rows( void ) {
  return( v_link );
  }

/*--------------------- Methods for handling the levels --------------------*/
 /// returns the current level
 /** Returns the level whose problem \f$ (L_p) \f$ the abstract
  * representation currently encodes [see reset_levels() and
  * next_level()]. */

 [[nodiscard]] Index get_level( void ) const { return( f_level ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the state of the slacks and rows of level p

 [[nodiscard]] level_state get_level_state( Index p ) const {
  return( level_state( v_lvl_state[ p ] ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the rows of the levels below the current are relaxed

 [[nodiscard]] bool relaxes_lower( void ) const { return( f_relax_lower ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// brings the abstract representation to the problem of level 0
 /** Brings the abstract representation to \f$ (L_0) \f$: the slacks of
  * level 0 are free and in the Objective. If \p relax_lower == false, the
  * slacks of all the other levels are free and out of the Objective, their
  * rows being enforced (and constraining nothing); if relax_lower == true,
  * the rows of all the other levels are relaxed and their slacks fixed to 0,
  * in the Objective with coefficient \f$ 1 / 2 \f$. Only what differs from
  * the current state is changed, and the changes are issued as Modification
  * according to \p issueMod [see Observer::make_par()]. */

 void reset_levels( bool relax_lower = false ,
                    ModParam issueMod = eModBlck ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// moves the abstract representation from level p to level p + 1
 /** Moves the abstract representation from the current level p to level
  * p + 1, where p + 1 < get_num_levels() must hold. The slacks of level p
  * are fixed at the values they have at the current values of the
  * ColVariable \f$ x \f$, i.e.,
  *
  * \f[
  *   v_p = W^e_p ( A_p x - b_p ) \;\;,\qquad
  *   w_p = ( 1 + \delta ) \max \{ \, 0 \,,\, W^i_p ( C_p x - d_p ) \, \}
  *         + \tau \;\;,
  * \f]
  *
  * so that the solution of \f$ (L_p) \f$, if written in the ColVariable,
  * is exactly feasible for \f$ (L_{p+1}) \f$ (\f$ \tau \geq 0 \f$, given
  * by \p tol, and \f$ \delta \geq 0 \f$, given by \p rel, allow a
  * violation of the inequalities of level p in the next levels, absolute
  * and relative to the excess at the solution, respectively); then the
  * slacks of level p + 1 are made free (and its rows enforced, if they were
  * relaxed) and they enter the Objective. The changes are issued as
  * Modification according to \p issueMod.
  *
  * The formula above is the form 0 of the inequality rows, the default;
  * the form of each row is a datum of the model [see get_ineq_tol_form()
  * and fixed_slack()], which with \f$ \delta > 0 \f$ may put the relative
  * margin \f$ \delta \f$ on the value of the task rather than on its
  * excess. */

 void next_level( double tol = 0 , ModParam issueMod = eModBlck ,
                  double rel = 0 ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// moves from level p to p + 1 with the slacks of p at 0
 /** As next_level(), but the slacks of level p are fixed at \f$ v_p = 0
  * \f$ and \f$ w_p = \tau \f$, \f$ \tau \geq 0 \f$ given by \p tol,
  * whatever \f$ x \f$, i.e., the tasks of level p become hard rows of
  * level p + 1 (with the tolerance \f$ \tau \f$ on the inequalities); if
  * level p is zero over the solutions of the levels above, those of level
  * p + 1 are the same as after next_level(), else level p + 1 is
  * infeasible. Always returns true. */

 bool skip_level( double tol = 0 , ModParam issueMod = eModBlck ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the value at which next_level() fixes the slack of an inequality row
 /** Returns the value at which next_level() fixes the slack \f$ w = \omega
  * \max\{ 0 , c^\top x - d \} \f$ of an inequality row of weight \f$
  * \omega \f$ = \p omega and right-hand side \f$ d \f$ = \p d, whose
  * value at the solution of its level is \f$ w^* \f$ = \p w, by the form
  * \p form of the row [see get_ineq_tol_form()], \f$ \tau \f$ = \p tol and
  * \f$ \delta \f$ = \p rel:
  *
  * - form 0: \f$ ( 1 + \delta ) w^* + \tau \f$, the margin \f$ \delta \f$
  *   on the excess \f$ c^\top x - d \f$ of the task over \f$ d \f$;
  *
  * - form 1: \f$ w^* + \omega \log( 1 + \delta ) + \tau \f$, for a task
  *   \f$ \rho \leq \log s \f$ on the logarithm \f$ \rho = \log t \f$ of a
  *   function \f$ t \f$: then \f$ t \leq ( 1 + \delta ) t^* \f$;
  *
  * - form 2: \f$ w^* + \delta | w^* + \omega d | + \tau \f$, for a task
  *   \f$ t \leq s \f$ on a function \f$ t \f$ in its own scale: with
  *   \f$ t^* = w^* / \omega + d \f$, \f$ t \leq t^* + \delta | t^* | \f$;
  *
  * in all of them, \f$ \tau \f$ if \f$ w^* = 0 \f$, since then the task
  * holds at the solution and \f$ t^* \f$ is not known. The forms 1 and 2
  * give the bound \f$ \max\{ s , ( 1 + \delta ) t^* \} \f$ of the first
  * phase of the two-phase \f$ \varepsilon \f$-constraint method of
  * radiotherapy planning,
  *
  *   S. Breedveld, P.R.M. Storchi, B.J.M. Heijmen, "The equivalence of
  *   multi-criteria methods for radiotherapy plan optimization", Phys.
  *   Med. Biol. 54(23):7199-7209, 2009, doi 10.1088/0031-9155/54/23/011,
  *
  * which form 0 gives only if \f$ d = 0 \f$; with \f$ \delta = 0 \f$ the
  * three forms are the same. */

 static double fixed_slack( double w , double tol , double rel , int form ,
                            double omega , double d );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// computes the slacks of level p at the current values of x
 /** Writes in \p v and \p w the slacks \f$ W^e_p ( A_p x - b_p ) \f$ and
  * \f$ \max \{ 0 , W^i_p ( C_p x - d_p ) \} \f$ of level p at the current
  * values of the ColVariable \f$ x \f$, and returns the value \f$ \|v\|^2 /
  * 2 + \|w\|^2 / 2 \f$ of level p there. */

 double level_slacks( Index p , Vec_double & v ,
                      Vec_double & w ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// fixes again the slacks of a fixed level p at the current values of x
 /** Fixes again the slacks of level p, which must be fixed [see
  * level_state], at their values at the current values of the ColVariable
  * \f$ x \f$ [see level_slacks()], but each \f$ w \f$ only if this is
  * larger than the value it is fixed at, so that the current \f$ x \f$
  * satisfies the rows of level p; e.g., after the values of some of the
  * \f$ x \f$ have been changed from outside, as an HQPDistBlock does with
  * the copies of the variables of other sub-Blocks. Only the slacks whose
  * value changes are fixed again, by Modification according to \p
  * issueMod. */

 void refix_level( Index p , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes in \p x the current values of the ColVariable \f$ x \f$

 void get_x_values( Vec_double & x ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes \p x in the ColVariable \f$ x \f$, issuing no Modification

 void set_x_values( const Vec_double & x ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the slacks of level p in their ColVariable, with no Modification

 void set_slack_values( Index p , const Vec_double & v ,
                        const Vec_double & w ) override;

/*-------------------------- Methods for changing data ---------------------*/
 /// changes \f$ b_p \f$
 /** Changes the vector \f$ b_p \f$ of level p into \p b (whose size must
  * be \f$ m_p \f$), the right-hand sides of the equality rows of level p
  * changing by Modification according to \p issueMod. */

 void set_b( Index p , const Vec_double & b , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes \f$ d_p \f$, as set_b() does for \f$ b_p \f$

 void set_d( Index p , const Vec_double & d , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes \f$ A_p \f$
 /** Changes the matrix \f$ A_p \f$ of level p into \p A, which must have
  * the same size. The coefficients of the LinearFunction of each row change
  * by Modification according to \p issueMod: those of the entries already
  * there, also if they become 0, with one C05FunctionModLinSbst, and the new
  * entries are added to the LinearFunction (the pattern of a row only
  * grows). */

 void set_A( Index p , const SparseMatrix & A ,
             ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes \f$ C_p \f$, as set_A() does for \f$ A_p \f$

 void set_C( Index p , const SparseMatrix & C ,
             ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the diagonal of \f$ W^e_p \f$ (coefficients and right-hand sides)

 void set_we( Index p , const Vec_double & we ,
              ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the diagonal of \f$ W^i_p \f$ (coefficients and right-hand sides)

 void set_wi( Index p , const Vec_double & wi ,
              ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes \f$ b_h \f$ of the hard rows, as set_b() does for \f$ b_p \f$

 void set_hard_b( const Vec_double & b , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes \f$ d_h \f$ of the hard rows, as set_b() does for \f$ b_p \f$
 /** As said, but with lazy hard rows [see generate_abstract_constraints()]
  * all those in "hard_lazy" are rather removed, as by
  * Block::remove_dynamic_constraints() with \p issueMod, and the bounds
  * of "hard_bounds", if any, become those of the new data, by Modification
  * of those that change according to \p issueMod. */

 void set_hard_d( const Vec_double & d , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes \f$ A_h \f$ of the hard rows, as set_A() does for \f$ A_p \f$

 void set_hard_A( const SparseMatrix & A , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes \f$ C_h \f$ of the hard rows, as set_A() does for \f$ A_p \f$
 /** As said, but with lazy hard rows [see generate_abstract_constraints()]
  * all those in "hard_lazy" are rather removed, as by
  * Block::remove_dynamic_constraints() with \p issueMod, and the bounds
  * of "hard_bounds", if any, become those of the new data, by Modification
  * of those that change according to \p issueMod. */

 void set_hard_C( const SparseMatrix & C , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the right-hand sides \f$ e_i \f$ of the quadratic hard rows
 /** Changes the right-hand sides \f$ e_i \f$ of the quadratic hard rows into
  * \p e: those of the FRowConstraint "hard_quad" change, or, if the rows
  * are imposed by cuts, the right-hand sides of their cuts are shifted by
  * the change [see generate_dynamic_constraints()], each by Modification
  * according to \p issueMod; that of the linear row of a lifted row
  * changes instead [see generate_abstract_variables()], and in the cone
  * form [see generate_abstract_constraints()] the first entry \f$ e_i \f$
  * of the constant \f$ g \f$ of the cone of the row, by
  * ConeConstraint::set_constant_term() (a change of its sides). */

 void set_hard_eq( const Vec_double & e , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the right-hand sides \f$ u_i \f$ of the sum-exp hard rows
 /** Changes the right-hand sides \f$ u_i \f$ of the sum-exp hard rows into
  * \p u: the right-hand sides of their cuts are shifted by the change, by
  * \f$ \log( u'_i / u_i ) \f$ those of the logarithmic form of a row with
  * \f$ l_i = 0 \f$, each by Modification according to \p issueMod; the
  * cuts of the logarithmic form of a row with \f$ l_i \neq 0 \f$, or whose
  * new \f$ u_i \f$ is not positive, are removed instead, as by
  * Block::remove_dynamic_constraints() with \p issueMod. Of a lifted row,
  * the right-hand side of its linear row changes instead, the cuts of its
  * terms being independent of \f$ u_i \f$; so is a row in the cone form,
  * whose cones do not change. The implied rows of the terms of a row with
  * \f$ l_i = 0 \f$ [see generate_dynamic_constraints()] are shifted by
  * \f$ \log( u'_i / u_i ) \f$ if both are positive, and the others are
  * removed. */

 void set_hard_se( const Vec_double & u , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the right-hand sides \f$ u_i \f$ of the p-norm hard rows
 /** Changes the right-hand sides \f$ u_i \f$ of the p-norm hard rows into
  * \p u, the right-hand sides of their cuts and of the implied rows of
  * their terms [see generate_dynamic_constraints()] being shifted by the
  * change, each by Modification according to \p issueMod; that of the
  * linear row of a lifted row (also in the cone form) changes instead of
  * those of its cuts. */

 void set_hard_pn( const Vec_double & u , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the linear part \f$ c_i \f$ of the quadratic hard rows
 /** Changes the matrix Cq of the linear parts \f$ c_i \f$ of the quadratic
  * hard rows into \p Cq, which must have the same size: the linear
  * coefficients of the QuadFunction of the FRowConstraint "hard_quad"
  * change, the new entries being added to it, or, if the rows are imposed
  * by cuts, the change is added to the coefficients of their cuts, which
  * stay exact since their right-hand side does not depend on \f$ c_i \f$,
  * and are divided again by their largest coefficient [see
  * generate_dynamic_constraints()]; only the rows that change are touched,
  * by Modification according to \p issueMod. Of a lifted row, the
  * coefficients of its linear row change instead, the cuts of its terms
  * being independent of \f$ c_i \f$; the same holds for set_hard_SEl()
  * and set_hard_PNl(), also in the cone form [see
  * generate_abstract_constraints()]. In the cone form, the first row
  * \f$ - c_i^\top x \f$ of the cone of each quadratic row that changes is
  * written again by ConeConstraint::set_rows(), the new columns being first
  * added to it by ConeConstraint::add_variables(), by Modification
  * according to \p issueMod. */

 void set_hard_Cq( const SparseMatrix & Cq , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the linear terms \f$ l_i \f$ of the sum-exp hard rows
 /** Changes the matrix SEl of the linear terms \f$ l_i \f$ of the sum-exp
  * hard rows into \p L, which must have the same size, the change of each
  * row being added to the coefficients of its cuts as set_hard_Cq() does;
  * the cuts of the logarithmic form of a row that changes, and the implied
  * rows of its terms [see generate_dynamic_constraints()], are removed
  * instead, as by Block::remove_dynamic_constraints() with \p issueMod. */

 void set_hard_SEl( const SparseMatrix & L , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the linear terms \f$ l_i \f$ of the p-norm hard rows
 /** Changes the matrix PNl of the linear terms \f$ l_i \f$ of the p-norm
  * hard rows into \p L, which must have the same size, the change of each
  * row being added to the coefficients of its cuts as set_hard_Cq()
  * does; the implied rows of the terms of a row that changes [see
  * generate_dynamic_constraints()] are removed, as by
  * Block::remove_dynamic_constraints() with \p issueMod. */

 void set_hard_PNl( const SparseMatrix & L , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the vectors \f$ b_i \f$ of the sum-exp hard rows
 /** Changes the vectors \f$ b_i \f$ of the sum-exp hard rows into \p b,
  * of one vector per row, of one entry per row of its SE[ i ] (empty
  * meaning all 0); since a cut is not linear in \f$ b_i \f$, the cuts of
  * a row whose \f$ b_i \f$ changes are removed, as by
  * Block::remove_dynamic_constraints() with \p issueMod. The cut of a term
  * of a lifted row is linear in \f$ b_{ik} \f$ [see
  * generate_dynamic_constraints()]: its right-hand side is shifted
  * instead, by Modification according to \p issueMod, as for
  * set_hard_PNb(). In the cone form [see generate_abstract_constraints()],
  * the last entry \f$ b_{ik} + \log c_{ik} \f$ of the constant \f$ g \f$
  * of the cone of each term that changes is written again by
  * ConeConstraint::set_constant_term() (a change of its sides). The
  * implied row of term k [see generate_dynamic_constraints()] is linear in
  * \f$ b_{ik} \f$, the tangent too: its right-hand side is shifted by
  * \f$ b_{ik} - b'_{ik} \f$, scaled. */

 void set_hard_SEb( const std::vector< Vec_double > & b ,
                    ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the vectors \f$ b_i \f$ of the p-norm hard rows
 /** Changes the vectors \f$ b_i \f$ of the p-norm hard rows into \p b, as
  * set_hard_SEb() does for the sum-exp ones. The cut \f$ s_i w^\top ( A_i
  * x + b_i ) + l_i^\top x \leq u_i \f$ of a row [see
  * generate_dynamic_constraints()] stays valid with \f$ b'_i \f$ in place
  * of \f$ b_i \f$, since \f$ \| w \|_q \leq 1 \f$: its right-hand side
  * is shifted by \f$ s_i w^\top ( b_i - b'_i ) \f$, scaled, by
  * Modification according to \p issueMod. In the cone form [see
  * generate_abstract_constraints()], the entries of the constant \f$ g \f$
  * of the cones that are the \f$ b_{ik} \f$ that change are written again
  * by ConeConstraint::set_constant_term(), one call for the second-order
  * cone of a row with \f$ p_i = 2 \f$, one for the power cone of each
  * term otherwise, and the right-hand sides of the two linear rows of each
  * term change if \f$ p_i = 1 \f$. The implied rows \f$ \pm s_i z_{ik} +
  * l_i^\top x \leq u_i \f$ of term k are shifted by \f$ \pm s_i ( b_{ik} -
  * b'_{ik} ) \f$, scaled. */

 void set_hard_PNb( const std::vector< Vec_double > & b ,
                    ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the weight \f$ \varepsilon \f$ of the regularization

 void set_regularization( double eps , ModParam issueMod = eModBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the center \f$ c \f$ of the regularization
 /** Changes the center \f$ c \f$ of the regularization into \p c, whose
  * size must be \f$ n \f$ (or 0, meaning \f$ c = 0 \f$): the linear
  * coefficients \f$ - \varepsilon c \f$ of \f$ x \f$ in the Objective change
  * by Modification according to \p issueMod, and so does the constant
  * \f$ \varepsilon \sum_j r_j c_j^2 / 2 \f$ of the Objective, which is
  * therefore exactly that of \f$ (L_p) \f$, never negative. */

 void set_center( const Vec_double & c ,
                  ModParam issueMod = eModBlck ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// multiplies the whole Objective by \p s > 0 [see HQPLevelBlock]

 void set_objective_scale( double s ,
                           ModParam issueMod = eModBlck ) override;

/*----------------------- Methods for handling Solution --------------------*/
 /// returns a ColVariableSolution of the ColVariable of the HQPBlock
 /** Returns a ColVariableSolution of all the ColVariable of the HQPBlock
  * (\f$ x \f$ and the slacks), read from them if ! \p emptys; \p solc is
  * ignored. */

 Solution * get_Solution( Configuration * solc = nullptr ,
                          bool emptys = true ) override;

/*---------------------------- Methods for printing ------------------------*/
 /// prints the HQPBlock on an ostream with the given verbosity
 /** Prints the sizes of the HQPBlock and of its stage structure, if any,
  * and, if \p vlvl > 0, also its data, level by level, and the stage of
  * each column. */

 void print( std::ostream & output , char vlvl = 0 ) const override;

/*--------------------------- Methods for saving ---------------------------*/
 /// extends Block::serialize( netCDF::NcGroup )
 /** Extends Block::serialize( netCDF::NcGroup ) to the specific format of
  * an HQPBlock [see deserialize()]. The weights are written only if one is
  * not 1, the regularization only if it is not 0, the stage structure only
  * if there is one (the stages of the rows only if they were given). */

 void serialize( netCDF::NcGroup & group ) const override;

 using Block::serialize;  // the other versions, e.g., to a file

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/

 /// deletes the abstract representation, keeping the data

 void guts_of_destructor( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// checks the data of load() and makes it the data of the HQPBlock
 /** Checks the data of load() [see there], throwing std::invalid_argument
  * if the sizes do not agree, deletes the abstract representation, if any,
  * and makes the data that of the HQPBlock, whose levels are brought to the
  * state of level 0; the abstract representation is not generated. */

 void guts_of_load( Index n , std::vector< SparseMatrix > && A ,
		    std::vector< Vec_double > && b ,
		    std::vector< SparseMatrix > && C ,
		    std::vector< Vec_double > && d ,
		    std::vector< Vec_double > && we ,
		    std::vector< Vec_double > && wi , double eps ,
		    Vec_double && rw , StageData && stages ,
		    HardRows && hard );

 /// the constant \f$ \varepsilon \sum_j r_j c_j^2 / 2 \f$ of the Objective

 [[nodiscard]] double reg_constant( void ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the weight \f$ r_j \f$ of variable j in the regularization

 [[nodiscard]] double reg_weight( Index j ) const {
  return( v_rw.empty() ? 1.0 : v_rw[ j ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// throws std::invalid_argument, naming method, if p is not a level

 void check_level( Index p , const char * method ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// brings the rows of level p of one kind to the data
 /** Brings the coefficients and the right-hand sides of the rows of level
  * p, the equality ones if \p eq and the inequality ones otherwise, to the
  * data of the HQPBlock, \p M (if not nullptr) becoming first the matrix of
  * the level; only what changes is changed, by Modification according to
  * \p issueMod. */

 void set_rows( bool eq , Index p , const SparseMatrix * M ,
                ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// brings the hard rows of one kind to the data, as set_rows()

 void set_hard_rows( bool eq , const SparseMatrix * M , ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// brings M.rows() FRowConstraint to the rows of M
 /** Brings the FRowConstraint rows[ h ], h = 0 , ... , M.rows() - 1, to
  * the row h of \p M times the weight wgh[ h ] (1 if \p wgh is nullptr),
  * with right-hand side rhs[ h ] times the same weight, an equality one if
  * \p eq; cols[ h ] are the columns of the active Variable of its
  * LinearFunction from position \p off on, those before being the slack,
  * if any. Only what changes is changed, by Modification according to \p
  * issueMod. */

 void update_rows( bool eq , const SparseMatrix & M , FRowConstraint * rows ,
                   std::vector< Index > * cols , const double * rhs ,
                   const double * wgh , Index off , ModParam issueMod );

 /// brings the slacks and the rows of level p to the state s
 /** Brings the slacks and the rows of level p to the state \p s [see
  * level_state]: kFixed fixes the slacks at their values at the current x
  * [see level_slacks()], those of the inequality rows times 1 + \p rel
  * plus \p tol (if \p zero, at 0 those of the equality rows and at \p
  * tol those of the inequality ones), kOff fixes them to 0 and relaxes the
  * rows, kFree frees the slacks and enforces the rows; the changes are
  * issued as Modification according to \p issueMod. */

 void set_level_state( Index p , level_state s , double tol ,
                       ModParam issueMod , double rel = 0 ,
                       bool zero = false );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// opens the channel of a change of level, if Modification are issued
 /** Opens a channel nested in that of \p issueMod and returns \p issueMod
  * on it, so that all the Modification of a change of level (those of the
  * slacks, of the rows and of the Objective) reach a Solver as one
  * GroupModification, which it can process at once (e.g., all the bounds
  * of the slacks in one call of a MILPSolver); returns \p issueMod if no
  * Modification is issued. */

 ModParam open_level_channel( ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// closes the channel opened by open_level_channel()
 /** Closes the channel, whose GroupModification is shipped only if it holds
  * some Modification, so that a change of level that changes nothing (e.g.,
  * reset_levels() to the state the levels are in) issues nothing. */

 void close_level_channel( ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// puts the slacks of level p in the Objective (if in) or out of it
 /** Gives the slacks of level p the quadratic coefficient 1 / 2 in the
  * Objective if \p in, 0 otherwise, by Modification according to \p
  * issueMod. */

 void set_level_in_objective( Index p , bool in , ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the index of the row i of kind k among all the nonlinear hard rows
 /** The index of the row i of kind \p k among all the nonlinear hard rows,
  * the quadratic ones first, then the sum-exp ones, then the p-norm ones,
  * as in v_row_cuts and v_inner_pt. */

 [[nodiscard]] Index nl_row( hard_row_kind k , Index i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the number of the nonlinear hard rows of kind k

 [[nodiscard]] Index num_nl_rows( hard_row_kind k ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the right-hand side of the nonlinear hard row i of kind k

 [[nodiscard]] double nl_rhs( hard_row_kind k , Index i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the cut of the nonlinear hard row i of kind k at the point xf
 /** Writes in \p cf and \p rhs the cut of the row i of kind \p k at \p xf,
  * divided by \p scale [see generate_dynamic_constraints()], in the
  * logarithmic form if \p want_log, the row is a sum-exp one and \f$ u_i -
  * l_i^\top xf > 0 \f$, which \p is_log tells, and in \p mb the vector
  * \f$ s_i w \f$ of a p-norm row (empty for the other kinds) [see
  * CutRef]; returns false if the cut is not finite. */

 bool row_cut( hard_row_kind k , Index i , const Vec_double & xf ,
               bool want_log , LinearFunction::v_coeff_pair & cf ,
               double & rhs , double & scale , bool & is_log ,
               Vec_double & mb );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// true if a cut equal to ( cf , rhs ) is among those of the row r
 /** True if a cut equal to ( \p cf , \p rhs ), \p cf sorted by Variable,
  * is among those of the row \p r of the term \p term (Inf< Index >() for
  * the cuts in the space of x). */

 [[nodiscard]] bool known_cut( Index r , const LinearFunction::v_coeff_pair
                               & cf , double rhs ,
                               Index term = Inf< Index >() ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// shifts the cuts of the row i of kind k when its u goes from u0 to u1
 /** Shifts the right-hand sides of the cuts of the nonlinear hard row i of
  * kind \p k when its right-hand side goes from \p u0 to \p u1, or removes
  * those whose shift is not constant [see set_hard_se()], by Modification
  * according to \p issueMod. */

 void shift_cuts( hard_row_kind k , Index i , double u0 , double u1 ,
                  ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the value of the term h of the lifted row i of kind k
 /** Returns the value \f$ f \f$ of the right-hand side of the row of the
  * term h of the lifted row i of kind \p k [see
  * generate_abstract_variables()] at \p x and at the auxiliary columns \p
  * a (as get_lift_vars()), and writes in \p z its argument, \f$ z =
  * a_{ik}^\top x + b_{ik} \f$ or \f$ x_j \f$; for a p-norm row, \f$ +
  * \infty \f$ if \f$ t_i \leq 0 \f$ and \f$ z \neq 0 \f$. */

 [[nodiscard]] double term_value( hard_row_kind k , Index i , Index h ,
                                  const Vec_double & x ,
                                  const Vec_double & a , double & z ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the cut of the term h of the lifted row i of kind k at the point pt
 /** Writes in \p cf and \p rhs the cut of the term h of the lifted row i of
  * kind \p k tangent at \p pt, i.e., \f$ \bar{z} \f$, \f$ \rho \f$ or
  * \f$ \bar{x}_j \f$ [see generate_dynamic_constraints()], divided by \p
  * scale, and in \p alpha the coefficient of \f$ z \f$ in it before the
  * division; returns false if the cut is not finite. */

 bool term_cut( hard_row_kind k , Index i , Index h , double pt ,
                LinearFunction::v_coeff_pair & cf , double & rhs ,
                double & scale , double & alpha );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the step between the tangents of the term h of row i of kind k
 /** Returns \p h0 if positive, else the step \f$ ( 8 \varepsilon /
  * \phi''( pt ) )^{1/2} \f$ between two tangents of the term \p h of the
  * lifted sum-exp or quadratic row i of kind \p k at which the gap
  * between the term and the larger of the two is at most \p eps, \f$
  * \phi'' \f$ being its second derivative (\f$ c_{ik} e^{pt} \f$ or \f$
  * ( Q_i )_{jj} \f$), at most 1 for a sum-exp row; 0 if not finite. */

 [[nodiscard]] double tangent_step( hard_row_kind k , Index i , Index h ,
                                    double pt , double eps , double h0 )
  const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the aggregate cut of the terms not active of the lifted row i
 /** Puts in \p cf and \p rhs the aggregate cut of the lifted sum-exp or
  * quadratic row i of kind \p k at \p x [see
  * generate_dynamic_constraints()], with the columns of the active terms
  * and the tangents of the others at \f$ \bar{z} + sh \f$ (sum-exp) or
  * at \f$ sh \, \bar{x}_j \f$ (quadratic), divided by \f$ \max\{ 1 , \|
  * \cdot \|_\infty \} \f$ of its coefficients in x, the factor in \p
  * scale; false if not finite. */

 bool aggregate_cut( hard_row_kind k , Index i , const Vec_double & x ,
                     double sh , LinearFunction::v_coeff_pair & cf ,
                     double & rhs , double & scale );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// true if the nonlinear hard row r (as nl_row()) has an aggregate cut

 [[nodiscard]] bool has_aggregate( Index r ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the initial cuts of the nonlinear hard rows, in v_cuts
 /** Puts in v_cuts (before it becomes the group "hard_cuts") the \p h
  * initial cuts of each nonlinear hard row imposed by cuts [see
  * generate_abstract_constraints()]. */

 void initial_cuts( Index h );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the linear rows of the lifted rows, in v_lrow
 /** Builds the FRowConstraint of the linear rows of the lifted rows [see
  * generate_abstract_variables()] out of the data, with eNoMod. */

 void lift_rows( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the cones of the nonlinear hard rows in the cone form
 /** Builds the ConeConstraint of the nonlinear hard rows in the cone form
  * [see generate_abstract_constraints()] out of the data, with eNoMod,
  * \p Lt[ i ] being the matrix \f$ L_i^\top \f$ of the quadratic row i if
  * those are cones (\p Lt empty otherwise). */

 void cone_rows( const std::vector< SparseMatrix > & Lt );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// relaxes the epigraph rows of the levels still off
 /** Relaxes (and enforces again) the cones and the lifted rows of each
  * nonlinear hard row in the cone form that is the epigraph of a column
  * x_j, i.e., whose linear part is - l x_j with l > 0 and x_j in no other
  * hard row, according as the first level with x_j in its rows is kOff:
  * then x_j is in no row enforced, hence the hard row holds whatever the
  * other columns are and cuts nothing off, while x_j and the columns of its
  * cones grow with no bound and no cost, an unbounded set of optimal
  * solutions on which an interior point method may not converge (e.g.,
  * MOSEK stops on MSK_RES_TRM_STALL with the p-norm rows of the objectives
  * of the lower levels of a case of TROTS). The Modification are issued
  * according to \p issueMod. */

 void relax_epigraphs( ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes again the first row of the cone of the quadratic row i
 /** Writes again the row 0 of F of the cone of the quadratic hard row i,
  * i.e., \f$ - c_i^\top x \f$ with the current Cq, the columns not yet
  * active in it being added first, by Modification according to \p
  * issueMod. */

 void set_cone_linear( Index i , ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// a cut of a nonlinear hard row, as kept in v_row_cuts
 struct CutRef;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// calls f on each cut of the row i of kind k, removing those it refuses
 /** Calls \p f on each cut of the nonlinear hard row i of kind \p k, which
  * changes it by Modification according to \p issueMod and returns true,
  * or returns false and the cut is removed, as by
  * Block::remove_dynamic_constraints() with \p issueMod. */

 void edit_cuts( hard_row_kind k , Index i ,
                 const std::function< bool( CutRef & ) > & f ,
                 ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// changes the linear terms of the rows of kind k into L
 /** Changes the matrix of the linear terms of the nonlinear hard rows of
  * kind \p k into \p L, and the abstract representation of each row that
  * changes [see set_hard_Cq()]. */

 void set_linear_terms( hard_row_kind k , const SparseMatrix & L ,
                        ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the vectors b of the rows of matrices M, empty ones made all 0
 /** Returns \p b with each empty vector made all 0, throwing
  * std::invalid_argument, as by \p method, if a size does not agree with
  * \p M. */

 [[nodiscard]] std::vector< Vec_double > shifts_of(
                                     const std::vector< SparseMatrix > & M ,
                                     const std::vector< Vec_double > & b ,
                                     const char * method ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// brings v_row_cuts to the rows that are in v_cuts

 void sync_cuts( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// brings v_lazy_of to the rows that are in v_lazy

 void sync_lazy( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// adds to "hard_lazy" the violated lazy rows, at most k if k > 0

 void separate_lazy( const Vec_double & x , double tol );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// an implied row of a term that x violates, not in the model
 struct ImplCand
 {
  double viol;  ///< its relative violation
  Index r;      ///< the nonlinear row, in the order of nl_row()
  Index slot;   ///< k for term k of a sum-exp row, 2 k + ( z < 0 ) of a
                ///< p-norm one
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// appends to c the implied rows of row i of kind k violated beyond tol
 /** Appends to \p c the implied rows of the terms of the sum-exp or p-norm
  * row i of kind \p k that \p x violates by more than \p tol and that are
  * not in "hard_implied" [see generate_dynamic_constraints()]; returns
  * true if it appends any. */

 bool implied_violated( hard_row_kind k , Index i , const Vec_double & x ,
                        double tol , std::vector< ImplCand > & c ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the implied row of slot of row i of kind k at x, false if none
 /** Writes in \p cf and \p rhs the implied row of slot \p slot of the
  * sum-exp or p-norm row i of kind \p k (the tangent at \p x if the row is
  * a sum-exp one with \f$ l_i \neq 0 \f$), divided by \p scale, and in \p
  * exact whether it does not depend on \p x; false if there is none or it
  * is not finite. */

 bool implied_row( hard_row_kind k , Index i , Index slot ,
                   const Vec_double & x , LinearFunction::v_coeff_pair & cf ,
                   double & rhs , double & scale , bool & exact );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// ages the implied rows at x, the inactive ones by one call
 void age_implied( double tol );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// adds to "hard_implied" the k most violated rows of c (all if k = 0)
 /** Adds to "hard_implied" the implied rows of \p c, the \f$ k \f$ most
  * violated ones if they are more than \f$ k > 0 \f$, first removing those
  * that have aged at least \p age calls if \p age > 0; returns the number
  * of rows added. */

 std::size_t add_implied( std::vector< ImplCand > & c , const Vec_double & x ,
                          std::size_t age );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// calls f on each implied row of row i of kind k, removing those refused
 /** Calls \p f on each implied row of the nonlinear hard row i of kind
  * \p k, which changes it by Modification according to \p issueMod and
  * returns true, or returns false and the row is removed, as by
  * Block::remove_dynamic_constraints() with \p issueMod. */

 struct ImplRef;
 void edit_implied( hard_row_kind k , Index i ,
                    const std::function< bool( ImplRef & ) > & f ,
                    ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// removes from "hard_implied" the rows in gone, which have no ImplRef
 void drop_implied( const std::set< const FRowConstraint * > & gone ,
                    ModParam issueMod );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// brings v_impl_ref and v_impl_in to the rows that are in v_impl

 void sync_implied( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// brings the bounds of "hard_bounds" to the data, by Modification

 void set_hard_bounds( ModParam issueMod );

/*--------------------------- PROTECTED FIELDS -----------------------------*/

 Index f_n;                         ///< number of variables

 std::vector< SparseMatrix > v_A;   ///< the A_p
 std::vector< SparseMatrix > v_C;   ///< the C_p

 Vec_double v_b;                    ///< the b_p, one after the other
 Vec_double v_d;                    ///< the d_p, one after the other
 Vec_double v_we;                   ///< the weights of the equality rows
 Vec_double v_wi;                   ///< the weights of the inequality rows
 std::vector< unsigned char > v_tol_form;  ///< their forms, empty if all 0

 std::vector< Index > v_eq_start;   ///< first equality row of each level
 std::vector< Index > v_in_start;   ///< first inequality row of each level

 double f_eps;                      ///< weight of the regularization
 double f_scale = 1;                ///< factor of the whole Objective
 Vec_double v_rw;                   ///< weights of the variables in it
 Vec_double v_center;               ///< center of the regularization

 StageData f_stages;  ///< the stage structure, if any
 HardRows f_hard;     ///< the hard rows, if any

 std::vector< ColVariable > v_x;    ///< the variables x
 std::vector< ColVariable > v_v;    ///< the slacks of the equality rows
 std::vector< ColVariable > v_w;    ///< the slacks of the inequality rows

 std::vector< FRowConstraint > v_eq;  ///< the equality rows
 std::vector< FRowConstraint > v_in;  ///< the inequality rows
 std::vector< FRowConstraint > v_heq;  ///< the hard equality rows
 std::vector< FRowConstraint > v_hin;  ///< the hard inequality rows
 std::vector< FRowConstraint > v_hqd;  ///< the quadratic hard rows
 std::list< FRowConstraint > v_link;  ///< the rows of the group "link"
 std::list< FRowConstraint > v_cuts;  ///< the rows of the group "hard_cuts"
 std::list< FRowConstraint > v_lazy;  ///< the rows of the group "hard_lazy"
 std::list< FRowConstraint > v_impl;  ///< the rows of "hard_implied"
 std::vector< BoxConstraint > v_hbox;  ///< the bounds of "hard_bounds"

 /// an implied row of a term of a nonlinear hard row
 struct ImplRef
 {
  std::list< FRowConstraint >::iterator row;  ///< the row in v_impl
  const FRowConstraint * addr;  ///< its address
  Index r;       ///< the nonlinear row, in the order of nl_row()
  Index slot;    ///< as in ImplCand
  double scale;  ///< the factor its coefficients were divided by
  bool exact;    ///< false if a tangent at a point
  Index age = 0;  ///< the calls in a row at which it has been inactive
  };

 /// the implied rows in v_impl, in no order
 std::vector< ImplRef > v_impl_ref;

 /// for each nonlinear hard row, in the order of nl_row(), 1 for each
 /// slot with its implied row in v_impl (empty if none)
 std::vector< std::vector< char > > v_impl_in;

 bool f_impl = false;  ///< true if the implied rows are separated

 /// a cut of a nonlinear hard row
 struct CutRef
 {
  std::list< FRowConstraint >::iterator cut;  ///< the cut in v_cuts
  const FRowConstraint * row;  ///< its address
  double scale;  ///< the factor its coefficients were divided by
  bool log;      ///< true if of the logarithmic form of a sum-exp row
  Vec_double mb;  ///< s w of a p-norm row, the multiplier of b in the cut
  Index term = Inf< Index >();  ///< the term of a lifted row, if any
  Index age = 0;     ///< the calls in a row at which it has been inactive
  bool init = false;  ///< true if it is an initial cut, which never ages
  };

 /// the cuts of each nonlinear hard row, in the order of nl_row()
 std::vector< std::vector< CutRef > > v_row_cuts;

 /// for each nonlinear hard row, the last point where it was found
 /// strictly satisfied, nullptr if none, in the order of nl_row()
 std::vector< std::shared_ptr< const Vec_double > > v_inner_pt;

 /// the x of the last separation, and whether each nonlinear row was
 /// violated there with all its cuts already in the model
 Vec_double v_sep_x;
 std::vector< bool > v_sep_known;

 std::vector< ColVariable > v_aux;      ///< the columns of "lift"
 std::vector< FRowConstraint > v_lrow;  ///< the rows of "hard_lift"

 /// for each nonlinear hard row, in the order of nl_row(), its first
 /// column in v_aux, Inf< Index >() if it is not lifted
 std::vector< Index > v_lift_first;

 /// for each nonlinear hard row, in the order of nl_row(), its first row
 /// in v_lrow if it is lifted
 std::vector< Index > v_lift_row;

 /// for each nonlinear hard row, in the order of nl_row(), the column j of
 /// x of each term of a lifted quadratic row (empty for the others)
 std::vector< std::vector< Index > > v_lift_x;

 /// for each nonlinear hard row, in the order of nl_row(), whether each
 /// term of a lifted row is out of the aggregate (empty if no aggregate)
 std::vector< std::vector< char > > v_active;

 /// for each nonlinear hard row, in the order of nl_row(), the adaptive
 /// theta (-1 before the first call that violates it) and the excess of
 /// its terms at the last call
 Vec_double v_theta;
 Vec_double v_excess;

 int f_lift_bits = 0;  ///< the bits of the lifted formulation, if any

 /// the bits 8, 16 and 32 of the cone form, if any: 16 and 32 decided with
 /// the Variable, 8 with the Constraint
 int f_cone_bits = 0;

 std::vector< RotatedSOConeConstraint > v_rsoc;  ///< "hard_rsoc"
 std::vector< ExponentialConeConstraint > v_exp;  ///< "hard_exp"
 std::vector< PowerConeConstraint > v_pow;        ///< "hard_pow"
 std::vector< SOConeConstraint > v_soc;           ///< "hard_soc"

 /// for each nonlinear hard row, in the order of nl_row(), its first cone
 /// in the vector of its class, Inf< Index >() if none
 std::vector< Index > v_cone_first;

 /// for each nonlinear hard row, in the order of nl_row(), the first level
 /// with its epigraph column in its rows, Inf< Index >() if none or if it
 /// is not an epigraph row in the cone form [see relax_epigraphs()]
 std::vector< Index > v_epi_level;
 bool f_epi_known = false;  ///< true if v_epi_level is up to date

 bool f_quad_cuts = false;  ///< true if the quadratic hard rows are cuts
 bool f_lazy_hard = false;  ///< true if the linear hard rows are lazy
 Index f_lazy_max = 0;      ///< most lazy rows added at a call, 0 = all

 /// for each linear hard inequality row, its row in v_lazy if any
 std::vector< const FRowConstraint * > v_lazy_of;
 Index f_lazy_in = 0;       ///< number of non-nullptr in v_lazy_of
 std::size_t f_num_sep = 0;  ///< calls of generate_dynamic_constraints()

 /// for each linear hard inequality row, true if it is a bound
 std::vector< bool > v_is_bound;

 /// for each row, the columns of the active Variable of its LinearFunction
 /** For each row (the equality ones first, then the inequality ones), the
  * column of x of each active Variable of its LinearFunction after the
  * first one, which is the slack. */
 std::vector< std::vector< Index > > v_cols;

 /// for each hard row, the columns of the active Variable, as v_cols
 std::vector< std::vector< Index > > v_hcols;

 FRealObjective f_obj;              ///< the Objective

 Index f_level;                     ///< the current level
 bool f_relax_lower;                ///< rows of the lower levels relaxed
 std::vector< char > v_lvl_state;   ///< the level_state of each level
 std::vector< char > v_lvl_obj;     ///< slacks of each level in Objective
 GroupModification * f_lvl_group = nullptr;  ///< that of open_level_channel()

 unsigned char AR;     ///< bit-wise coded: what abstract is there

 static constexpr unsigned char HasVar = 1;
 ///< first bit of AR == 1 if the Variable have been constructed
 static constexpr unsigned char HasObj = 2;
 ///< second bit of AR == 1 if the Objective has been constructed
 static constexpr unsigned char HasCns = 4;
 ///< third bit of AR == 1 if the Constraint have been constructed

/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/

 private:

/*-------------------------- PRIVATE METHODS -------------------------------*/

 SMSpp_insert_in_factory_h;  // insert HQPBlock in the Block factory

/*--------------------------------------------------------------------------*/

 };  // end( class( HQPBlock ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS HQPBlockMod ----------------------------*/
/*--------------------------------------------------------------------------*/
/// a "physical" Modification of the linear rows of an HQPBlock
/** Derived class from Modification saying that the data of the linear rows
 * of an HQPBlock have changed, i.e., the matrix, the right-hand sides or
 * the weights of either the equality or the inequality rows of a level, or
 * those of the hard rows [see HQPBlock::set_A(), HQPBlock::set_hard_C(),
 * ...]. It is issued, if anyone listens, whatever the abstract
 * representation, since a change may not show in it: the abstract
 * constraints may not have been generated, and the lazy hard rows not in
 * the model only change the separation. */

class HQPBlockMod : public Modification
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*---------------------------- PUBLIC TYPES --------------------------------*/
 /// the rows that have changed

 enum HQPBlock_mod_type {
  eLevelRows = 0 ,  ///< the rows of a level
  eHardRows         ///< the hard rows
  };

/*---------------------- CONSTRUCTOR & DESTRUCTOR --------------------------*/
 /// constructor: the HQPBlock, the type, the level and the kind of rows

 HQPBlockMod( HQPBlock * fblock , int type , Block::Index p , bool eq )
  : Modification( eModPhys | eModCnsSide | eModCnsCoef | eEffAny ) ,
    f_Block( fblock ) , f_type( type ) , f_p( p ) , f_eq( eq ) {}

 virtual ~HQPBlockMod() = default;  ///< destructor, does nothing

/*-------------------- PUBLIC METHODS OF THE CLASS -------------------------*/

 /// the HQPBlock to which the HQPBlockMod refers

 Block * get_Block( void ) const override { return( f_Block ); }

 /// the type of the HQPBlockMod

 int type( void ) const { return( f_type ); }

 /// the level of the rows, if type() is eLevelRows

 Block::Index level( void ) const { return( f_p ); }

 /// true if the equality rows have changed, false if the inequality ones

 bool equality( void ) const { return( f_eq ); }

/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/

 protected:

 /// prints the HQPBlockMod

 void print( std::ostream & output ) const override {
  output << "HQPBlockMod[" << this << "]: "
         << ( f_eq ? "equality" : "inequality" ) << " rows of ";
  if( f_type == eHardRows )
   output << "the hard level";
  else
   output << "level " << f_p;
  }

/*--------------------- PROTECTED FIELDS OF THE CLASS ----------------------*/

 HQPBlock * f_Block;  ///< the HQPBlock
 int f_type;          ///< the type
 Block::Index f_p;    ///< the level
 bool f_eq;           ///< the equality rows, or the inequality ones

/*--------------------------------------------------------------------------*/

 };  // end( class( HQPBlockMod ) )

/** @} end( group( HQPBlock_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* HQPBlock.h included */

/*--------------------------------------------------------------------------*/
/*------------------------- End File HQPBlock.h ----------------------------*/
/*--------------------------------------------------------------------------*/
