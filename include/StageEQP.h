/*--------------------------------------------------------------------------*/
/*---------------------------- File StageEQP.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class StageEQP, an equality-constrained
 * linear-quadratic problem over N stages solved by a Riccati recursion with
 * stage equalities, possibly split by independent subsystems, and for
 * piecewise_min(), the minimizer of a convex piecewise quadratic function
 * of one variable; both are used by HQPStageSolver [see HQPStageSolver.h].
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

#ifndef __StageEQP
 #define __StageEQP
/* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <vector>

#include <Eigen/Dense>

#include "Block.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup StageEQP_CLASSES Classes in StageEQP.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS StageEQP ------------------------------*/
/*--------------------------------------------------------------------------*/
/// an equality-constrained linear-quadratic problem over N stages
/** The StageEQP class holds and solves the problem
 *
 * \f[
 *   \min \sum_{k < N} \Big( \tfrac{1}{2} x_k^\top Q_k x_k + u_k^\top S_k
 *   x_k + \tfrac{1}{2} u_k^\top R_k u_k + q_k^\top x_k + r_k^\top u_k
 *   \Big) + \tfrac{1}{2} x_N^\top Q_N x_N + q_N^\top x_N
 * \f]
 *
 * subject to \f$ x_{k+1} = A_k x_k + B_k u_k + c_k \f$ and \f$ G_k x_k +
 * H_k u_k = g_k \f$ for \f$ k < N \f$, and \f$ G_N x_N = g_N \f$, where
 * \f$ x_0 \f$ is free (its size may be 0) and all the sizes may change from
 * a stage to the next one. The rows may be dependent, also through the
 * dynamics, and solve() runs, backward from \f$ N \f$, the recursion of a
 * cost-to-go \f$ \tfrac{1}{2} x^\top P_k x + p_k^\top x \f$ and of a
 * constraint-to-go \f$ \Gamma_k x = \gamma_k \f$ (the rows that \f$ x_k \f$
 * must satisfy for the stages from \f$ k \f$ on to be feasible): at stage
 * \f$ k \f$, with \f$ P = P_{k+1} \f$ and \f$ \bar p = p_{k+1} + P c_k \f$,
 *
 * \f[
 *   Q_{xx} = Q_k + A_k^\top P A_k \,,\; Q_{uu} = R_k + B_k^\top P B_k
 *   \,,\; Q_{ux} = S_k + B_k^\top P A_k \,,\; q_x = q_k + A_k^\top \bar p
 *   \,,\; q_u = r_k + B_k^\top \bar p \;,
 * \f]
 *
 * the rows of stage \f$ k \f$ and those of \f$ \Gamma_{k+1} \f$ through
 * the dynamics are \f$ C_x x_k + C_u u_k = e \f$, with \f$ C_x = ( G_k ;
 * \Gamma_{k+1} A_k ) \f$, \f$ C_u = ( H_k ; \Gamma_{k+1} B_k ) \f$, \f$ e =
 * ( g_k ; \gamma_{k+1} - \Gamma_{k+1} c_k ) \f$, and the singular value
 * decomposition \f$ C_u = U_1 \Sigma_1 V_1^\top \f$, \f$ U = ( U_1 , U_2
 * ) \f$, \f$ V = ( V_1 , V_2 ) \f$, gives
 *
 * \f[
 *   u_k = K^c x_k + k^c + V_2 \zeta \;,\quad K^c = - V_1 \Sigma_1^{-1}
 *   U_1^\top C_x \;,\quad k^c = V_1 \Sigma_1^{-1} U_1^\top e \;,
 * \f]
 *
 * the rows \f$ U_2^\top C_x x_k = U_2^\top e \f$ being reduced to
 * independent ones, \f$ \Gamma_k = T_k U_2^\top C_x \f$, by a second
 * decomposition; minimizing over \f$ \zeta \f$, with \f$ Z = V_2^\top
 * Q_{uu} V_2 \f$,
 *
 * \f[
 *   K_k = K^c - V_2 Z^{-1} V_2^\top ( Q_{uu} K^c + Q_{ux} ) \;,\quad
 *   k_k = k^c - V_2 Z^{-1} V_2^\top ( Q_{uu} k^c + q_u ) \;,
 * \f]
 * \f[
 *   P_k = Q_{xx} + K_k^\top Q_{uu} K_k + K_k^\top Q_{ux} + Q_{ux}^\top K_k
 *   \;,\quad p_k = q_x + K_k^\top Q_{uu} k_k + K_k^\top q_u + Q_{ux}^\top
 *   k_k \;.
 * \f]
 *
 * A singular value is taken as 0 if it is below \f$ \tau \max \{
 * \sigma_1 , \| ( C_x , C_u ) \|_\infty \} \f$, \f$ \sigma_1 \f$ the
 * largest one of the matrix, the norm the largest absolute value of an
 * entry of the rows of the stage and \f$ \tau \f$ the largest of the
 * tolerance given to solve() and of the machine precision times the
 * largest size of the matrix. At stage 0, \f$ x_0 \f$ minimizes
 * \f$ \tfrac{1}{2} x^\top P_0 x + p_0^\top x \f$ on \f$ \Gamma_0 x =
 * \gamma_0 \f$, by the same decomposition, and a forward sweep gives the
 * trajectory. The multipliers of the rows follow from the stationarity
 * conditions: the costate of \f$ x_{k+1} \f$ is \f$ P_{k+1} x_{k+1} +
 * p_{k+1} + \Gamma_{k+1}^\top \nu_{k+1} \f$, and the multipliers \f$ \pi
 * \f$ of the rows \f$ C_x x_k + C_u u_k = e \f$, i.e., those of the rows
 * of stage \f$ k \f$ and \f$ \nu_{k+1} \f$, are, forward from the \f$ \nu_0
 * \f$ of stage 0,
 *
 * \f[
 *   \pi = - U_1 \Sigma_1^{-1} V_1^\top ( Q_{uu} u_k + Q_{ux} x_k + q_u )
 *   + U_2 T_k^\top \nu_k \;,
 * \f]
 *
 * with the sign of the Lagrangian \f$ f + \mu^\top ( G x + H u - g ) \f$;
 * the multipliers of dependent rows are those of minimum norm at each
 * stage. Each stage costs \f$ O( ( n_x + n_u + m_k )^3 ) \f$, the
 * constraint-to-go having at most \f$ n_x \f$ rows. A dependent row that is
 * not consistent with the others is dropped as well, and the largest
 * absolute value of the dropped combinations of the right-hand sides
 * (\f$ U_2^\top e \f$ beyond the rank of the second decomposition, and the
 * rows of \f$ \Gamma_0 \f$ if \f$ x_0 \f$ has size 0) is the inconsistency
 * of the rows.
 *
 * With use_qr, each decomposition is first a QR factorization with column
 * pivoting, \f$ M \Pi = Q R \f$, whose rank \f$ r \f$ is that of the
 * diagonal entries of \f$ R \f$ above \f$ \tau \max \{ | R_{11} | , s \}
 * \f$, \f$ s \f$ the norm above; the rank is that of the singular values
 * if \f$ \| R_{22} \|_F \f$ (the trailing block, \f$ \sigma_{r+1} \leq
 * \| R_{22} \|_2 \f$) is at most this bound and \f$ 1 / \| R_{11}^{-1}
 * \|_F \f$ (the leading \f$ r \times r \f$ block, \f$ \sigma_r \geq
 * \sigma_{\min}( R_{11} ) \f$) is above \f$ \tau \max \{ \| M \|_F , s
 * \} \f$, \f$ | R_{11} | \leq \sigma_1 \leq \| M \|_F \f$, and then
 * \f$ U = Q \f$, \f$ R_{22} \f$ is taken as 0 and \f$ \Sigma_1 \f$ is
 * replaced by a triangular \f$ L \f$ such that \f$ M = U_1 L V_1^\top
 * \f$ (\f$ L = R_{11} \f$ and \f$ V = \Pi \f$ if \f$ r \f$ is the
 * number of columns, otherwise \f$ L^\top \f$ the factor of the QR
 * factorization of \f$ ( R_{11} , R_{12} )^\top \f$, a complete
 * orthogonal decomposition); otherwise, the singular value decomposition
 * is computed. The formulae above hold with \f$ L^{-1} \f$ and \f$ L^{-\top}
 * \f$ in place of \f$ \Sigma_1^{-1} \f$, \f$ U_1 \f$, \f$ V_1 \f$ and
 * \f$ L \f$ spanning the same spaces.
 *
 * Since stage \f$ k \f$ only depends on its data and on what stage \f$ k
 * + 1 \f$ gives it (\f$ P_{k+1} \f$, \f$ p_{k+1} \f$, \f$ \Gamma_{k+1}
 * \f$, \f$ \gamma_{k+1} \f$), with incremental solve() recomputes the
 * recursion only from the largest stage touched since the previous one
 * [see touch()] down to stage 0, as in the modification of the Riccati
 * factorization of [I. Nielsen, D. Axehill, Low-rank modifications of
 * Riccati factorizations for model predictive control, IEEE Transactions
 * on Automatic Control 63(3), 872-879, 2018, section 4.4], and nothing if
 * no stage is touched and the tolerance and use_qr are those of the
 * previous one; the result is the same as from scratch, bit by bit.
 *
 * The recursion can be split by independent subsystems [see set_split()].
 * Let the components of each \f$ x_k \f$ and \f$ u_k \f$ be partitioned
 * into groups, and let the stages \f$ k \geq J \f$ be separable: \f$ A_k
 * \f$, \f$ B_k \f$, \f$ Q_k \f$, \f$ S_k \f$ and \f$ R_k \f$ have no entry
 * linking two groups and each row of \f$ ( G_k , H_k ) \f$ has entries on
 * one group only. Then the cost-to-go and the constraint-to-go of stage
 * \f$ J \f$ are separable too, \f$ P_J = \mathrm{diag}( P^b ) \f$, \f$
 * \Gamma_J = \mathrm{diag}( \Gamma^b ) \f$, and \f$ P^b \f$, \f$ p^b \f$,
 * \f$ \Gamma^b \f$, \f$ \gamma^b \f$ are those of the recursion of group
 * \f$ b \f$ alone over the stages \f$ J , \ldots , N \f$ (a combination of
 * rows of different groups that vanishes vanishes in each group). The
 * split recursion runs a chain for each group over these stages, then the
 * joint stages \f$ J - 1 , \ldots , 0 \f$ and \f$ x_0 \f$ on all the
 * components, with the cost-to-go and the constraint-to-go of stage \f$ J
 * \f$ given by the chains (\f$ \mathrm{diag}( \Gamma^b ) \f$ being the
 * constraint-to-go up to an invertible left factor, which changes the
 * multipliers \f$ \nu_J \f$ but not \f$ P \f$, \f$ p \f$, the solution and
 * the multipliers of the rows), then the forward sweep of the joint stages,
 * which gives \f$ x_J \f$ and \f$ \nu_J \f$, and that of each chain from
 * its part of them; with \f$ J = 0 \f$ each chain has its own \f$ x_0 \f$.
 * This is a primal Schur complement on the interface \f$ x_J \f$, which
 * the recursion of each chain gives with no factorization of its own. With
 * incremental, a chain is recomputed only from its largest stage whose data
 * have changed, the joint stages from their largest one touched or from
 * \f$ J - 1 \f$ if a chain is recomputed, and the forward sweep of a chain
 * runs only if the joint stages or the chain itself are recomputed; the
 * result is the same as from scratch, bit by bit. The rank decisions are
 * those of each chain, whose tolerance depends on its own sizes and
 * scale: on rows dependent but for rounding the dropped rows, and hence
 * the multipliers of dependent rows, may differ from those of the
 * recursion of all the components together, which is otherwise the same
 * but for rounding. The split recursion keeps all its storage (the work
 * matrices, the factorizations, done in place, the blocks of the stages and
 * the data of the chains) from a solve() to the next one, and the storage
 * only grows: given the bounds of the rows of the stages [see
 * set_row_bounds()], the first solve() after set_split() or
 * set_row_bounds() sizes it for all the working sets within them, so that
 * the next ones allocate no memory, unless a stage needs a singular value
 * decomposition or \f$ Z \f$ is singular; without the bounds, a solve()
 * allocates only where a size grows beyond those of the previous ones. The
 * multipliers mu[ k ] of each stage with a bound are taken from vectors of
 * each size up to it, kept by the stage and exchanged with mu[ k ] when its
 * rows change, so that they are not allocated either. */

class StageEQP
{
 public:
/*---------------------------- PUBLIC TYPES --------------------------------*/

 using Index = Block::Index;  ///< the index of Block

 using Mat = Eigen::MatrixXd;  ///< a dense matrix
 using Vec = Eigen::VectorXd;  ///< a dense vector

/*--------------------------- PUBLIC METHODS -------------------------------*/

 /// the number N of stages
 [[nodiscard]] Index num_stages( void ) const { return( A.size() ); }

 /// resizes the data to N stages, all the matrices and vectors empty
 /** Resizes the data to N stages, all the matrices and vectors empty, and
  * touches all of them. */

 void resize( Index N );

 /// records that the data of stage k (from 0 to N) have changed
 /** Records that some of \f$ A_k \f$, \f$ B_k \f$, \f$ c_k \f$, \f$ Q_k
  * \f$, \f$ S_k \f$, \f$ R_k \f$, \f$ q_k \f$, \f$ r_k \f$, \f$ G_k \f$,
  * \f$ H_k \f$ and \f$ g_k \f$ have changed, which an incremental solve()
  * needs to know. */

 void touch( Index k ) {
  if( k < v_dirty.size() )
   v_dirty[ k ] = 1;
  }

 /// splits the recursion by the groups of the components
 /** Asks solve() to split the recursion by groups [see the general notes]:
  * gx[ k ][ i ] is the group of the component i of \f$ x_k \f$ (k from 0
  * to N) and gu[ k ][ i ] that of the component i of \f$ u_k \f$ (k from
  * 0 to N - 1), the groups being numbered from 0, and the stages from J =
  * joint on must be separable by them. solve() takes the recursion of all
  * the components together, as without set_split(), if J >= N, if
  * there is only one group, or if the data of a stage from J on are not
  * separable [see last_split]; it throws std::invalid_argument if the sizes
  * of gx and gu are not those of the stages. If gx, gu and joint are those
  * already set nothing changes, otherwise the next solve() starts the split
  * recursion from scratch. */

 void set_split( Index joint , std::vector< std::vector< Index > > gx ,
		 std::vector< std::vector< Index > > gu );

 /// gives the bounds of the rows of the stages, which size the storage
 /** Gives the bounds of the rows of the stages for the next solves:
  * rows[ k ] for all the rows of \f$ G_k \f$, and grows[ k ][ b ] (if
  * grows[ k ] has an entry b) for those whose entries are on the group b
  * only, those with no entry being of the group 0. The first solve() of
  * the split recursion after them sizes its storage so that the next ones
  * allocate no memory while the rows are within the bounds [see the
  * general notes]; the bounds never change the results, and rows beyond
  * them only make the storage grow. If rows and grows are those already
  * given nothing changes. */

 void set_row_bounds( std::vector< Index > rows ,
		      std::vector< std::vector< Index > > grows );

 /// the recursion of all the components together, as before set_split()

 void clear_split( void );

 /// solves the problem, with tol the tolerance of the rank decisions
 /** Solves the problem, writing the trajectory in x and u and the
  * multipliers of the rows of each stage in mu, and returns the
  * inconsistency of the rows [see above]. The sizes must agree: \f$ A_k
  * \f$ is \f$ n_{k+1} \times n_k \f$, \f$ B_k \f$ is \f$ n_{k+1} \times
  * m_k \f$ and so on, and \f$ H_N \f$ is ignored. If \f$ Z \f$ is not
  * positive definite (e.g., no regularization), the solution of minimum
  * norm of its system is taken. The recursion is split by groups if
  * set_split() says so [see the general notes]. */

 double solve( double tol );

/*--------------------------- PUBLIC FIELDS --------------------------------*/

 std::vector< Mat > A , B , Q , S , R , G , H;  ///< the matrices
 std::vector< Vec > c , q , r , g;           ///< the vectors

 std::vector< Vec > x , u , mu;  ///< the solution and the multipliers

 Index dropped = 0;  ///< the dependent rows dropped by the last solve()
 Index to_go = 0;    ///< the rows of the constraints-to-go in it

 bool incremental = false;  ///< recompute only from the stages touched
 bool use_qr = true;        ///< rank decisions by QR, SVD if uncertain

 Index steps = 0;  ///< the stages of the recursion done by the last solve()
 Index n_qr = 0;   ///< the QR factorizations computed by it
 Index n_svd = 0;  ///< the singular value decompositions computed by it

 bool last_split = false;  ///< the last solve() split the recursion

/*-------------------------- PROTECTED PART --------------------------------*/

 protected:

 /// what the recursion keeps of each stage
 struct Stage
 {
  Mat K;          ///< the feedback
  Vec k;          ///< the feedforward
  Mat Quu , Qux;  ///< the Hessian blocks of the stage
  Vec qu;         ///< the gradient block in u
  Mat U , V;      ///< the orthogonal factors of the decomposition of C_u
  Vec sigma;      ///< its non-zero singular values (lkind 0)
  Mat L;          ///< its triangular factor (lkind 1 upper, 2 lower)
  Index rk = 0;   ///< its rank
  char lkind = 0;  ///< 0 SVD, 1 or 2 QR
  Mat T;          ///< the independent rows of U_2^T C_x
  Index m = 0;    ///< the number of rows of the stage

  // what the stage passes to the previous one, and its counts
  Mat P , Gam;           ///< the cost-to-go and the constraint-to-go
  Vec p , gam;           ///< their vectors
  double incons = 0;     ///< the inconsistency of its dropped rows
  Index dropped = 0;     ///< its dependent rows dropped
  Index to_go = 0;       ///< the rows of its constraint-to-go
  };

 /// a dense matrix, or a vector, whose storage only grows
 struct Buf
 {
  /// the storage, aligned as that of Eigen
  std::vector< double , Eigen::aligned_allocator< double > > b;
  Index nr = 0;  ///< the rows
  Index nc = 0;  ///< the columns

  /// the storage for n entries, kept
  void reserve( Index n ) {
   if( b.size() < std::size_t( n ) )
    b.resize( n );
   }

  /// the matrix of the given size
  Eigen::Map< Mat > set( Index rows , Index cols ) {
   reserve( rows * cols );
   nr = rows;
   nc = cols;
   return( map() );
   }

  /// the matrix
  Eigen::Map< Mat > map( void ) {
   return( Eigen::Map< Mat >( b.data() , nr , nc ) );
   }

  /// the matrix
  [[nodiscard]] Eigen::Map< const Mat > map( void ) const {
   return( Eigen::Map< const Mat >( b.data() , nr , nc ) );
   }

  /// the vector of all the entries
  [[nodiscard]] Eigen::Map< const Vec > vec( void ) const {
   return( Eigen::Map< const Vec >( b.data() , nr * nc ) );
   }

  [[nodiscard]] Index rows( void ) const { return( nr ); }  ///< the rows
  [[nodiscard]] Index cols( void ) const { return( nc ); }  ///< the columns
  };

 /// what the split recursion keeps of each stage, as Stage
 /** As Stage, the blocks whose sizes depend on the rows in storage that
  * only grows. */
 struct SplitStage
 {
  Mat K;          ///< the feedback
  Vec k;          ///< the feedforward
  Mat Quu , Qux;  ///< the Hessian blocks of the stage
  Vec qu;         ///< the gradient block in u
  Buf U;          ///< the orthogonal factor U of the decomposition of C_u
  Mat V;          ///< its orthogonal factor V
  Buf sigma;      ///< its non-zero singular values (lkind 0)
  Buf L;          ///< its triangular factor (lkind 1 upper, 2 lower)
  Index rk = 0;   ///< its rank
  char lkind = 0;  ///< 0 SVD, 1 or 2 QR
  Buf T;          ///< the independent rows of U_2^T C_x
  Index m = 0;    ///< the number of rows of the stage

  // what the stage passes to the previous one, and its counts
  Mat P;                 ///< the cost-to-go
  Buf Gam;               ///< the constraint-to-go
  Vec p;                 ///< the vector of the cost-to-go
  Buf gam;               ///< the vector of the constraint-to-go
  double incons = 0;     ///< the inconsistency of its dropped rows
  Index dropped = 0;     ///< its dependent rows dropped
  Index to_go = 0;       ///< the rows of its constraint-to-go
  };

 /// the data and the recursion of a group over the stages J .. N
 struct Chain
 {
  /// the place of its components of x_k, u_k and of its rows in the stage
  std::vector< std::vector< Index > > ix , iu , ir;
  std::vector< Mat > A , B , Q , S , R;  ///< its matrices
  std::vector< Buf > G , H;              ///< its matrices of the rows
  std::vector< Vec > c , q , r;          ///< its vectors
  std::vector< Buf > g;                  ///< its vectors of the rows
  std::vector< Vec > x , u;   ///< its solution
  std::vector< Buf > mu;      ///< its multipliers
  std::vector< SplitStage > st;  ///< its stages, and that of x_0 if J == 0
  std::vector< char > dirty;  ///< its stages whose data have changed
  };

 /// the recursion of all the components together
 double solve_stacked( double tol );

 /// the split recursion, false if the data are not separable
 bool solve_split( double tol , double & incons );

 /// writes the data of stage k into the chains, false if not separable
 bool split_stage( Index k , bool all );

 /// sizes the storage of the split recursion for the bounds of the rows
 void split_reserve( void );

 /// one step of the split recursion, from the packed data of the stage
 void split_step( SplitStage & st , const Eigen::Ref< const Mat > & Qx ,
		  const Eigen::Ref< const Mat > & Quu ,
		  const Eigen::Ref< const Mat > & Qq ,
		  const Eigen::Ref< const Mat > & Ce ,
		  const Eigen::Ref< const Mat > & Cu , double tol );

 /// the backward recursion of a chain (with its rows in Gb, Hb and gb), or
 /// of the joint stages (with Gb, Hb and gb null)
 void split_backward( SplitStage * st , Index n , Index top , const Mat * A ,
		      const Mat * B , const Vec * c , const Mat * Q ,
		      const Vec * q , const Mat * S , const Mat * R ,
		      const Vec * r , const Mat * G , const Mat * H ,
		      const Vec * g , const Buf * Gb , const Buf * Hb ,
		      const Buf * gb , bool last , double tol );

 /// the x_0 step of a chain, or of the joint stages, after stage 0
 void split_x0( SplitStage & s0 , SplitStage & sx , double tol );

 /// the decomposition of M into U, and V, L, ... into st if given; its rank
 Index split_reveal( const Eigen::Ref< const Mat > & M , double tol ,
		     double scale , Eigen::Ref< Mat > U , SplitStage * st );

 /// U = Q of the Householder vectors in the columns of F, with coefficients
 /// hc, as Eigen::HouseholderSequence::evalTo(), in the work matrices
 void split_house_q( Eigen::Ref< Mat > U , const Eigen::Ref< const Mat > & F ,
		     const Eigen::Ref< const Vec > & hc );

 /// mat -= V T V^T mat, the block of Householder vectors V, as
 /// Eigen::internal::apply_block_householder_on_the_left()
 void split_block_left( Eigen::Ref< Mat > mat ,
			const Eigen::Ref< const Mat > & V ,
			const Eigen::Ref< const Vec > & hc , bool forward );

 /// the multipliers pi of the rows of a stage, in a work matrix
 Eigen::Map< Mat > split_mult( const SplitStage & st ,
			       const Eigen::Ref< const Vec > & xk ,
			       const Eigen::Ref< const Vec > & uk ,
			       const Eigen::Ref< const Vec > & nu );

 /// mu[ k ] of size m, from the vectors kept by stage k if it can
 void mu_resize( Index k , Index m );

 /// the work matrices of the split recursion
 enum work_matrix { kAc = 0 , kPAb , kPB , kQx , kQuu , kQq , kCe , kCu ,
		    kW , kKK , kM2e , kU2 , kGG , kE2 , kH , kQV , kZ , kY ,
		    kPP , kRi , kHw , kXt , kZq , kTn , kPi , kGu , kWv ,
		    kNu , kNu1 , kF , kHc , kTmp , kNrmU , kNrmD , kHc2 ,
		    kTf , kTb , kTb2 , kLast };

 /// the work matrix i, of the given size, kept from a solve() to the next
 Eigen::Map< Mat > work( int i , Index rows , Index cols );

 std::vector< Stage > v_st;      ///< one for each stage, N + 1 for x_0
 std::vector< char > v_dirty;    ///< the stages touched, 0 .. N
 double f_tol = -1;              ///< the tolerance of the last solve()
 bool f_qr = true;               ///< use_qr in the last solve()

 // the split recursion
 Index f_joint = 0;  ///< the stages 0 .. f_joint - 1 are joint
 Index f_ng = 0;     ///< the number of groups
 Index f_nd = 0;     ///< the number of groups with some component
 std::vector< std::vector< Index > > v_gx;  ///< the group of each x_k
 std::vector< std::vector< Index > > v_gu;  ///< the group of each u_k
 bool f_split_ok = false;          ///< the chains are those of the data
 std::vector< Chain > v_ch;        ///< one for each group
 std::vector< SplitStage > v_jst;  ///< the joint stages, J, x_0
 std::vector< char > v_jdirty;     ///< the joint stages touched
 std::vector< Buf > v_nu;          ///< the multipliers of each chain's Gamma
 std::vector< char > v_ran;        ///< the chains recomputed by solve()

 std::vector< Index > v_rb;                 ///< the bound of the rows
 std::vector< std::vector< Index > > v_grb;  ///< and of those of a group
 bool f_reserved = false;  ///< the storage is sized for the bounds
 /// the vectors of each size that each stage keeps for mu[ k ]
 std::vector< std::vector< Vec > > v_mu_spare;

 std::vector< Buf > v_work;  ///< the work storage
 std::vector< int > v_perm;  ///< the column permutation of a QR
 std::vector< int > v_tr;    ///< its transpositions
 Vec f_none;  ///< an empty vector
 };

/*--------------------------------------------------------------------------*/
/*---------------------------- FUNCTIONS -----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the minimizer on [ 0 , T ] of a convex piecewise quadratic function
/** Returns the minimizer on \f$ [ 0 , T ] \f$ of the convex piecewise
 * quadratic function \f$ \Lambda \f$ whose derivative is
 *
 * \f[
 *   \Lambda'( t ) = b + a t + \sum_i w_i \sigma_i \max \{ 0 , \rho_i +
 *   \sigma_i t \} \;,
 * \f]
 *
 * with \f$ a \geq 0 \f$ and \f$ w \geq 0 \f$: e.g., the objective of a level
 * of a hierarchy along a step, whose inequality tasks are the terms.
 * \f$ \Lambda' \f$ is affine, \f$ \alpha + \beta t \f$, between the
 * breakpoints \f$ t_i = - \rho_i / \sigma_i \f$ in \f$ ( 0 , T ) \f$, which
 * are taken in increasing order from a heap: at \f$ t_i \f$ the term \f$ i
 * \f$ enters the sums \f$ \alpha = b + \sum_i w_i \rho_i \sigma_i \f$ and
 * \f$ \beta = a + \sum_i w_i \sigma_i^2 \f$ if \f$ \sigma_i > 0 \f$ and
 * leaves them otherwise, up to the first segment \f$ ( t_a , t_b ) \f$
 * with \f$ \alpha + \beta t_b \geq 0 \f$, whose minimizer is \f$ t_a \f$ if
 * \f$ \alpha + \beta t_a \geq 0 \f$ and \f$ - \alpha / \beta \f$ (within
 * the segment) otherwise. On that segment and on the previous one, \f$
 * \alpha \f$ and \f$ \beta \f$ are computed anew from all the terms that
 * are positive at the midpoint, and if these sums do not confirm the
 * segment the search moves on with them; hence the result is that of
 * computing them anew on every segment up to the first one where the
 * derivative becomes nonnegative, bit by bit, unless the rounding makes the
 * sign of \f$ \alpha + \beta t_b \f$ not monotone along the segments. The
 * cost is \f$ O( l + j \log l ) \f$, \f$ l \f$ the number of terms and \f$
 * j \f$ that of the breakpoints passed, rather than \f$ O( j l ) \f$. */

double piecewise_min( double a , double b , const std::vector< double > & w ,
		      const std::vector< double > & rho ,
		      const std::vector< double > & sigma , double T );

/** @} end( group( StageEQP_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif /* StageEQP.h included */

/*--------------------------------------------------------------------------*/
/*------------------------- End File StageEQP.h ----------------------------*/
/*--------------------------------------------------------------------------*/
