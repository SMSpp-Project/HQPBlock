/*--------------------------------------------------------------------------*/
/*------------------------------ File test.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of HQPBlock, which needs the core library only: what is
 * checked is what the Block itself does, on small hierarchies written here
 * whose degenerate parts are a level of equalities only, one of
 * inequalities only, an empty one, rows with no entries and weights
 * different from 1, and HQPStageSolver, the Solver of the module that
 * needs nothing else. The cases are:
 *
 * - load() and its errors (no variables, no levels, sizes that do not
 *   agree, a negative regularization), and the sizes and starts of the rows
 *   of each level;
 *
 * - the abstract representation: the ColVariable x, v and w, the row of
 *   each task with its slack as first active Variable, the coefficients and
 *   the right-hand sides weighted, and the Objective of level 0;
 *
 * - reset_levels() and next_level(): the state of each level, the slacks
 *   fixed at their values at the current x (times 1 + rel and plus the
 *   tolerance on the inequalities), the rows relaxed and the coefficients
 *   of the Objective, also for an abstract representation generated after
 *   the levels have been reset, and the errors of next_level();
 *
 * - the Modification issued by set_b(), set_d(), set_A() (in and out of
 *   the pattern of a row, an entry set to 0), set_C(), set_we(), set_wi(),
 *   set_regularization(), set_center(), reset_levels() and next_level(),
 *   counted by a FakeSolver: only what changes is issued, nothing with
 *   eNoMod, and a change made before the abstract representation is there
 *   is found in it once generated;
 *
 * - the netCDF format: the round trip of hierarchies with empty levels and
 *   empty rows, with no equality or no inequality rows at all and with no
 *   entries in any row, which of the optional variables are written, and
 *   the errors of deserialize() on a file whose rows do not add up, whose
 *   starts decrease or whose column index is out of range (which
 *   Block::deserialize() reports, giving no Block);
 *
 * - print(), whose lines are compared whole;
 *
 * - the hard rows: their FRowConstraint (no slack, never relaxed along
 *   the levels), the slacks and the Objective that they leave as they are,
 *   the Modification of set_hard_b(), set_hard_d(), set_hard_A() and
 *   set_hard_C(), the netCDF format, print(), the errors of load() and the
 *   HQPDistBlock that refuses them;
 *
 * - the quadratic hard rows: the value of their QuadFunction against that
 *   of the data at a few points, only the lower triangle of Q being kept,
 *   the Modification of set_hard_eq(), the netCDF format, print(), the
 *   errors of load() and the HQPDistBlock that refuses them;
 *
 * - the sum-exp and the p-norm hard rows: no FRowConstraint of their own
 *   but the empty group of the cuts, the value that the HQPBlock computes
 *   against that of the data at a few points (p = 1, 2 and 3), no
 *   Modification from set_hard_se() and set_hard_pn() with no cuts, the
 *   netCDF format, print(), the errors of load() and the HQPDistBlock that
 *   refuses them;
 *
 * - the cuts of the nonlinear hard rows, the quadratic ones as cuts too
 *   (static-cuts.txt): the gradients against central differences; Kelley
 *   (no cut where the rows hold, one per violated row, its coefficients the
 *   gradient divided by the largest one, separating the point by the
 *   violation and keeping a feasible one, one BlockModAdd, no cut twice);
 *   the right-hand sides shifted by set_hard_eq() and set_hard_pn(); the
 *   cuts at the boundary point (dynamic-boundary.txt), also in the
 *   logarithmic form of the sum-exp rows (dynamic-log.txt), tangent where
 *   the segment crosses the boundary, separating and valid on a grid of
 *   feasible points, and set_hard_se() shifting a cut of a row with l = 0
 *   and removing that of one with l != 0; the p-norm at z = 0;
 *   is_feasible() on the rows of the data and on the abstract
 *   representation, also with the quadratic rows not as cuts, which are
 *   not separated;
 *
 * - the nonlinear hard rows as cones (block-cones.txt,
 *   block-cone-quad.txt): the groups and the sizes of the cones, the factor
 *   of a Q that is not diagonal, each row holding iff its cones and its
 *   linear rows do on a grid with the exact auxiliary columns, no cut
 *   separated, the Modification of the setters, the cones after them
 *   against those of an HQPBlock of the new data, and the refusals of
 *   generate_abstract_variables() and generate_abstract_constraints() (a
 *   kind both cuts and cones, static-cones-cuts.txt, bits that differ, a Q
 *   that is not positive semidefinite), which generate nothing;
 *
 * - the violation of the nonlinear hard rows relative to their scale
 *   (dynamic-tol.txt, feasible-abs.txt, feasible-rel.txt): an epigraph
 *   row of scale 1000 violated by 1e-7 of it, infeasible to an absolute
 *   1e-6 and not cut, cut at 1e-5 of it, one of scale below 1 cut as by
 *   the absolute violation, and a lazy row within its own tolerance not
 *   separated, separated with the single one of dynamic-age.txt;
 *
 * - the weights of the variables in the regularization: their coefficients
 *   in the Objective, also after set_center() and set_regularization(),
 *   their netCDF variable and the errors of load();
 *
 * - refix_level(), which raises the inequality slacks of a fixed level and
 *   fixes again the equality ones, and get_Solution();
 *
 * - the HQPDistBlock of a small hierarchy split between 2 owners, with
 *   local rows, coupling rows (a tie of entries, an owner given), a row with
 *   no entries and a column copied by both owners: the owners of the rows,
 *   the columns and copies of each sub-Block, the consensus rows, the weights
 *   of the regularization, the rows of the sub-Blocks, the x and the slacks
 *   of the hierarchy against those of the HQPBlock of the same data, the
 *   copies brought to their owners and the slacks fixed again by
 *   next_level(), a change of the data in the pattern (Modification of the
 *   sub-Block) and out of it (an NBModification first, then the sub-Blocks
 *   anew), the netCDF format and the errors of load();
 *
 * - the same HQPDistBlock with the structure kBenders, read from
 *   structure-benders.txt: the coupling rows and their slacks in the root,
 *   the t, the y and the link rows of each owner, their relaxation and the
 *   slacks of the coupling rows along the levels, a change of the data in
 *   and out of the pattern of a coupling row (an inequality and an equality
 *   one), and the structure refused once the abstract representation is
 *   there.
 *
 * - the stage structure: load() and its errors, the getters, the netCDF
 *   format with and without the stages of the rows, a file without it,
 *   print() and the subsystems of the dynamics (get_subsystems());
 *
 * - the recursion of HQPStageSolver::StageEQP against the dense KKT system
 *   of the whole horizon on random problems: rows from 0 to more than the
 *   inputs at each stage (constraints-to-go), as many rows as inputs, rows
 *   dependent in a stage and through the dynamics, rows on x_0 and x_N, an
 *   x_0 of size 0, sizes that change along the stages, one stage, stages
 *   with no input, the size of the 8 robots of the radial scenario, an
 *   inconsistent dependent row (reported) and no regularization; the
 *   trajectory, the objective, the rows and the stationarity with the
 *   multipliers;
 *
 * - the recursion of StageEQP split by groups (set_split()) on random
 *   problems made of independent ones with their components shuffled, rows
 *   and costs coupling the groups up to each stage K_c, dependent and
 *   inconsistent rows: the same solution and multipliers as the recursion
 *   of all the components together, the rows and the stationarity, the
 *   latter bit by bit with one group, K_c >= N - 1 or a stage that is not
 *   separable, and the incremental split recursion the same as from
 *   scratch, bit by bit, after changes of single stages (rows removed and
 *   added, costs, the joint stages);
 *
 * - HQPStageSolver on the levels of hierarchies whose values are known (an
 *   integrator with input limits, smoothness and goals, with the stages of
 *   the rows derived and given; the initial state as a column; dependent
 *   rows of a task and of the levels above), on two steps of Model
 *   Predictive Control (set_b(), then set_A() on the dynamics) against a
 *   new HQPBlock, the warm start taking no more iterations than the cold
 *   one, what it refuses (no stage structure, a level above the dynamics,
 *   a row of the dynamics with two states of its stage, a row out of its
 *   given stage only at its level, a Block that is not an HQPBlock, wrong
 *   parameters) and the iteration limit; the same with the residuals of the
 *   rows updated along the steps (intResUpdate) and with the warm start
 *   shifted by one stage (intWarmStart 2); two integrators coupled at
 *   stage 0 and at the last one, each level solved from the same point with
 *   the recursion split by the subsystems (intSplit 1) and not, the same
 *   values, and bit by bit where it is not split;
 *
 * - HQPStageSolver::piecewise_min() against the search that computes the
 *   derivative anew on every segment, on random functions with coincident
 *   breakpoints, terms constant along the step and the minimizer at 0, at
 *   the end and inside: the same result, bit by bit;
 *
 * - HQPSolver with the Objective of each level at value about 1
 *   (intLevelScale, level-scale.txt) on the integrator, its inner Solver an
 *   HQPStageSolver whose upper bound is +inf (inner-bound.txt): the scale of
 *   each level in the second compute() is the inverse of the value of its
 *   Objective at the solution of the first one;
 *
 * - HQPDAQPSolver (daqp.txt), if DAQP is there: after a change of the
 *   matrix of a level that makes an empty row nonzero, of an equality task
 *   and of the hard inequality rows, also lazy and not in the model, the
 *   values of the levels and x of a second compute() are those of a new
 *   HQPDAQPSolver on a new HQPBlock with the changed data;
 *
 * - HQPDAQPSolver eliminating the equality rows (intEqReduction,
 *   daqp-eqred.txt) against one that does not (daqp.txt), also with
 *   equality rows dependent among them and on the hard ones, and after a
 *   change of their right-hand sides;
 *
 * - HQPSolver merging the levels zero at the previous compute() into the
 *   next one (intMergeZero, merge-zero.txt) on the integrator, also when a
 *   merged level is no longer zero and the cascade is solved anew;
 *
 * - with instance files as arguments, only HQPStageSolver on each of them,
 *   against the solution of each level that it carries, which the code
 *   that generated the file computed and which may be suboptimal: the
 *   values of the levels must agree with those there up to the first one
 *   where they differ, which must be lower (lexicographically better than
 *   the file, which is reported), also with the
 *   residuals updated along the steps (intResUpdate 50), with each level
 *   solved from the same point with the recursion split by the subsystems
 *   (intSplit 1) and not, bit by bit where it is not split, then again,
 *   each level starting from its own working set (at most 2 iterations
 *   per level), and on each pair of consecutive steps of the same run (the
 *   second one reached by Modification of the HQPBlock of the first one),
 *   with the warm start by index, shifted by one stage, with the residuals
 *   updated, with the warm start repaired once (intWarmRepair 1) and from
 *   scratch (intWarmStart 0), whose iterations are printed (no bound
 *   among them: a warm start whose previous working set holds rows no
 *   longer active may take more than the one from scratch).
 *
 * The HQPSolver with the inner Solvers of other modules is tested by the
 * suite HQPBlock of the system tests of SMS++.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <iostream>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include <netcdf>

#include "DQuadFunction.h"

#include "FakeSolver.h"

#include "HQPBlock.h"

#include "HQPDistBlock.h"

#include "HQPSolver.h"

#include "HQPStageSolver.h"

#include "ColVariableSolution.h"

#include "LinearFunction.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Mat = Eigen::MatrixXd;
using Vec = std::vector< double >;
using Index = Block::Index;

static int errors = 0;

#define CHECK( c ) \
 do { if( ! ( c ) ) { \
  std::cout << "  " << __FILE__ << ":" << __LINE__ << ": " #c " -> KO" \
            << std::endl; \
  ++errors; } } while( 0 )

/*--------------------------------------------------------------------------*/
// true if f() throws an E

template< class E >
static bool throws( const std::function< void( void ) > & f )
{
 try {
  f();
  }
 catch( const E & ) {
  return( true );
  }
 catch( ... ) {
  return( false );
  }
 return( false );
 }

/*--------------------------------------------------------------------------*/
// the data of a hierarchy, dense, to be loaded into an HQPBlock

struct Data {
 Index n = 0;
 std::vector< Mat > A , C;
 std::vector< Vec > b , d , we , wi;
 double eps = 0;
 HQPBlock::StageData st;
 Mat hA , hC;     ///< the hard rows (none if with no rows)
 Vec hb , hd;
 std::vector< Mat > hQ;  ///< the quadratic hard rows (none if heq empty)
 Mat hCq;
 Vec heq;
 std::vector< Mat > hSE;  ///< the sum-exp hard rows (none if hse empty)
 std::vector< Vec > hSEb , hSEc;
 Mat hSEl;
 Vec hse;
 std::vector< Mat > hPN;  ///< the p-norm hard rows (none if hpn empty)
 std::vector< Vec > hPNb;
 Vec hPNp , hPNs;
 Mat hPNl;
 Vec hpn;
 };

static HQPBlock::SparseMatrix sparse( const Mat & M )
{
 return( M.sparseView() );
 }

static void load( HQPBlock & block , const Data & D )
{
 std::vector< HQPBlock::SparseMatrix > A , C;
 for( const auto & M : D.A )
  A.push_back( sparse( M ) );
 for( const auto & M : D.C )
  C.push_back( sparse( M ) );
 auto b = D.b , d = D.d , we = D.we , wi = D.wi;
 auto st = D.st;
 HQPBlock::HardRows hr;
 if( D.hA.rows() || D.hb.size() ) {
  hr.A = sparse( D.hA );
  hr.b = D.hb;
  }
 if( D.hC.rows() || D.hd.size() ) {
  hr.C = sparse( D.hC );
  hr.d = D.hd;
  }
 if( D.heq.size() ) {
  for( const auto & Q : D.hQ )
   hr.Q.push_back( sparse( Q ) );
  hr.Cq = sparse( D.hCq );
  hr.eq = D.heq;
  }
 if( D.hse.size() ) {
  for( const auto & M : D.hSE )
   hr.SE.push_back( sparse( M ) );
  hr.SEb = D.hSEb;
  hr.SEc = D.hSEc;
  hr.SEl = sparse( D.hSEl );
  hr.se = D.hse;
  }
 if( D.hpn.size() ) {
  for( const auto & M : D.hPN )
   hr.PN.push_back( sparse( M ) );
  hr.PNb = D.hPNb;
  hr.PNp = D.hPNp;
  hr.PNs = D.hPNs;
  hr.PNl = sparse( D.hPNl );
  hr.pn = D.hpn;
  }
 block.load( D.n , std::move( A ) , std::move( b ) , std::move( C ) ,
	     std::move( d ) , std::move( we ) , std::move( wi ) , D.eps , {} ,
	     std::move( st ) , std::move( hr ) );
 }

/*--------------------------------------------------------------------------*/
// 3 variables, 4 levels: level 0 has two equalities, the second with no
// entries, and no inequality; level 1 has no equality and two inequalities,
// the first with no entries; level 2 is empty; level 3 has an equality of
// weight 2 and an inequality whose weight is not given (hence 1)

static Data edge_data( void )
{
 Data D;
 D.n = 3;
 D.eps = 0.5;
 Mat A0( 2 , 3 );
 A0 << 1 , -2 , 0 ,
       0 , 0 , 0;
 Mat C1( 2 , 3 );
 C1 << 0 , 0 , 0 ,
       0 , 3 , 1;
 Mat A3( 1 , 3 ) , C3( 1 , 3 );
 A3 << 1 , 1 , 1;
 C3 << -1 , 0 , 4;
 D.A = { A0 , Mat( 0 , 3 ) , Mat( 0 , 3 ) , A3 };
 D.b = { { 1 , 2 } , {} , {} , { 3 } };
 D.C = { Mat( 0 , 3 ) , C1 , Mat( 0 , 3 ) , C3 };
 D.d = { {} , { -1 , 2 } , {} , { 0.5 } };
 D.we = { {} , {} , {} , { 2 } };
 D.wi = { {} , {} , {} , {} };
 return( D );
 }

/*--------------------------------------------------------------------------*/
// one level of equalities, one of inequalities, no weights

static Data small_data( void )
{
 Data D;
 D.n = 2;
 Mat A0( 1 , 2 ) , C1( 2 , 2 );
 A0 << 1 , 1;
 C1 << 1 , 0 ,
       0 , -1;
 D.A = { A0 , Mat( 0 , 2 ) };
 D.b = { { 2 } , {} };
 D.C = { Mat( 0 , 2 ) , C1 };
 D.d = { {} , { 0.5 , 0 } };
 return( D );
 }

/*--------------------------------------------------------------------------*/
// the LinearFunction of the row i (among all) of an equality (eq) or
// inequality task

static const LinearFunction * row_function( const HQPBlock & block , bool eq ,
                                            Index i )
{
 const auto & row = eq ? block.get_eq()[ i ] : block.get_ineq()[ i ];
 return( static_cast< const LinearFunction * >(
          const_cast< FRowConstraint & >( row ).get_function() ) );
 }

/*--------------------------------------------------------------------------*/
// the row i (among all) of the kind eq agrees with the data of block: its
// slack first with coefficient -1, then the weighted entries of the row,
// and the weighted right-hand side

static bool row_agrees( const HQPBlock & block , bool eq , Index i )
{
 Index p = 0;
 while( ( eq ? block.get_eq_start( p + 1 ) : block.get_ineq_start( p + 1 ) )
        <= i )
  ++p;
 const Index h = i - ( eq ? block.get_eq_start( p )
                          : block.get_ineq_start( p ) );
 const double wg = eq ? block.get_we()[ i ] : block.get_wi()[ i ];
 const Mat M( eq ? block.get_A( p ) : block.get_C( p ) );
 const auto lf = row_function( block , eq , i );
 const auto & slack = eq ? block.get_v()[ i ] : block.get_w()[ i ];
 if( ( lf->get_active_var( 0 ) != & slack ) ||
     ( lf->get_coefficient( 0 ) != -1 ) )
  return( false );

 // the coefficient of x_j among the active Variable, 0 if not there
 Vec cf( block.get_num_var() , 0 );
 for( Index k = 1 ; k < lf->get_num_active_var() ; ++k ) {
  const auto x = static_cast< const ColVariable * >(
                                                 lf->get_active_var( k ) );
  const auto j = x - block.get_x().data();
  if( ( j < 0 ) || ( Index( j ) >= block.get_num_var() ) )
   return( false );
  cf[ j ] += lf->get_coefficient( k );
  }
 for( Index j = 0 ; j < block.get_num_var() ; ++j )
  if( cf[ j ] != wg * M( h , j ) )
   return( false );

 const auto & row = eq ? block.get_eq()[ i ] : block.get_ineq()[ i ];
 if( eq )
  return( ( row.get_lhs() == wg * block.get_b()[ i ] ) &&
          ( row.get_rhs() == wg * block.get_b()[ i ] ) );
 return( ( row.get_lhs() == -Inf< double >() ) &&
         ( row.get_rhs() == wg * block.get_d()[ i ] ) );
 }

/*--------------------------------------------------------------------------*/
// all the rows agree with the data

static bool rows_agree( const HQPBlock & block )
{
 for( Index i = 0 ; i < block.get_eq().size() ; ++i )
  if( ! row_agrees( block , true , i ) )
   return( false );
 for( Index i = 0 ; i < block.get_ineq().size() ; ++i )
  if( ! row_agrees( block , false , i ) )
   return( false );
 return( true );
 }

/*--------------------------------------------------------------------------*/
// the DQuadFunction of the Objective

static const DQuadFunction * objective( HQPBlock & block )
{
 return( static_cast< const DQuadFunction * >(
          static_cast< FRealObjective * >( block.get_objective() )->
          get_function() ) );
 }

/*--------------------------------------------------------------------------*/
// the Objective is that of the current state of the levels, times sc: (
// - eps c , eps / 2 ) on x, ( 0 , 1 / 2 ) on the slacks of the levels in
// it, given by in[ p ], ( 0 , 0 ) on the others, and the constant eps || c
// ||^2 / 2

static bool objective_agrees( HQPBlock & block ,
                              const std::vector< bool > & in ,
                              double sc = 1 )
{
 const auto f = objective( block );
 const Index n = block.get_num_var() , ne = block.get_eq().size();
 const double eps = block.get_regularization();
 const auto & c = block.get_center();
 if( f->get_num_active_var() != n + ne + block.get_ineq().size() )
  return( false );
 double c2 = 0;
 for( auto cj : c )
  c2 += cj * cj;
 if( std::abs( f->get_constant_term() - sc * eps * c2 / 2 ) > 1e-15 )
  return( false );
 for( Index j = 0 ; j < n ; ++j )
  if( ( f->get_active_var( j ) != & block.get_x()[ j ] ) ||
      ( f->get_linear_coefficient( j ) !=
        ( c.empty() ? 0.0 : - sc * eps * c[ j ] ) ) ||
      ( f->get_quadratic_coefficient( j ) != sc * eps / 2 ) )
   return( false );
 for( Index p = 0 ; p < block.get_num_levels() ; ++p ) {
  const double q = in[ p ] ? sc / 2 : 0.0;
  for( Index i = block.get_eq_start( p ) ; i < block.get_eq_start( p + 1 ) ;
       ++i )
   if( ( f->get_active_var( n + i ) != & block.get_v()[ i ] ) ||
       ( f->get_linear_coefficient( n + i ) != 0 ) ||
       ( f->get_quadratic_coefficient( n + i ) != q ) )
    return( false );
  for( Index i = block.get_ineq_start( p ) ;
       i < block.get_ineq_start( p + 1 ) ; ++i )
   if( ( f->get_active_var( n + ne + i ) != & block.get_w()[ i ] ) ||
       ( f->get_linear_coefficient( n + ne + i ) != 0 ) ||
       ( f->get_quadratic_coefficient( n + ne + i ) != q ) )
    return( false );
  }
 return( true );
 }

/*--------------------------------------------------------------------------*/
// the slacks of level p are fixed (at the values in v and w, if given) or
// free, and its rows relaxed or not

static bool level_is( const HQPBlock & block , Index p , bool fixed ,
                      bool relaxed , const Vec * v = nullptr ,
                      const Vec * w = nullptr )
{
 for( Index i = block.get_eq_start( p ) ; i < block.get_eq_start( p + 1 ) ;
      ++i ) {
  const auto & x = block.get_v()[ i ];
  if( ( x.is_fixed() != fixed ) ||
      ( block.get_eq()[ i ].is_relaxed() != relaxed ) )
   return( false );
  if( v && ( x.get_value() != ( *v )[ i - block.get_eq_start( p ) ] ) )
   return( false );
  }
 for( Index i = block.get_ineq_start( p ) ;
      i < block.get_ineq_start( p + 1 ) ; ++i ) {
  const auto & x = block.get_w()[ i ];
  if( ( x.is_fixed() != fixed ) ||
      ( block.get_ineq()[ i ].is_relaxed() != relaxed ) )
   return( false );
  if( w && ( x.get_value() != ( *w )[ i - block.get_ineq_start( p ) ] ) )
   return( false );
  }
 return( true );
 }

/*--------------------------------------------------------------------------*/

static void generate( HQPBlock & block )
{
 block.generate_abstract_variables();
 block.generate_abstract_constraints();
 block.generate_objective();
 }

/*--------------------------------------------------------------------------*/
// the x of the HQPBlock, writable

static std::vector< ColVariable > & x_of( HQPBlock & block )
{
 return( * block.get_static_variable_v< ColVariable >( "x" ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------------- TESTS ----------------------------------*/
/*--------------------------------------------------------------------------*/

static void test_load( void )
{
 std::cout << "load() and the sizes of the levels" << std::endl;
 const int e0 = errors;

 // the errors
 auto bad = []( const std::function< void( Data & ) > & change ) {
  Data D = edge_data();
  change( D );
  HQPBlock block;
  return( throws< std::invalid_argument >( [ & ]() { load( block , D ); } ) );
  };
 CHECK( bad( []( Data & D ) { D.n = 0; } ) );
 CHECK( bad( []( Data & D ) { D.A.clear(); D.b.clear(); D.C.clear();
                              D.d.clear(); D.we.clear(); D.wi.clear(); } ) );
 CHECK( bad( []( Data & D ) { D.b.pop_back(); } ) );
 CHECK( bad( []( Data & D ) { D.we.pop_back(); } ) );
 CHECK( bad( []( Data & D ) { D.A[ 3 ] = Mat::Zero( 1 , 4 ); } ) );
 CHECK( bad( []( Data & D ) { D.C[ 1 ] = Mat::Zero( 2 , 2 ); } ) );
 CHECK( bad( []( Data & D ) { D.b[ 0 ].push_back( 0 ); } ) );
 CHECK( bad( []( Data & D ) { D.d[ 3 ].clear(); } ) );
 CHECK( bad( []( Data & D ) { D.we[ 3 ] = { 1 , 1 }; } ) );
 CHECK( bad( []( Data & D ) { D.wi[ 1 ] = { 1 }; } ) );
 CHECK( bad( []( Data & D ) { D.eps = -1; } ) );
 CHECK( bad( []( Data & D ) { D.eps = std::nan( "" ); } ) );

 // the sizes
 HQPBlock block;
 load( block , edge_data() );
 CHECK( block.get_num_var() == 3 );
 CHECK( block.get_num_levels() == 4 );
 const Index m[] = { 2 , 0 , 0 , 1 } , l[] = { 0 , 2 , 0 , 1 };
 const Index es[] = { 0 , 2 , 2 , 2 , 3 } , is[] = { 0 , 0 , 2 , 2 , 3 };
 for( Index p = 0 ; p < 4 ; ++p ) {
  CHECK( block.get_num_eq_rows( p ) == m[ p ] );
  CHECK( block.get_num_ineq_rows( p ) == l[ p ] );
  }
 for( Index p = 0 ; p <= 4 ; ++p ) {
  CHECK( block.get_eq_start( p ) == es[ p ] );
  CHECK( block.get_ineq_start( p ) == is[ p ] );
  }
 CHECK( block.get_b() == Vec( { 1 , 2 , 3 } ) );
 CHECK( block.get_d() == Vec( { -1 , 2 , 0.5 } ) );
 CHECK( block.get_we() == Vec( { 1 , 1 , 2 } ) );
 CHECK( block.get_wi() == Vec( { 1 , 1 , 1 } ) );
 CHECK( block.get_regularization() == 0.5 );
 CHECK( block.get_center().empty() );
 CHECK( block.get_level() == 0 );
 CHECK( ! block.anyone_there() );

 // the weights may also be not given at all
 Data D = edge_data();
 D.we.clear();
 D.wi.clear();
 load( block , D );
 CHECK( block.get_we() == Vec( { 1 , 1 , 1 } ) );

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/

static void test_abstract( void )
{
 std::cout << "the abstract representation" << std::endl;
 const int e0 = errors;

 HQPBlock block;
 load( block , edge_data() );
 generate( block );
 CHECK( block.anyone_there() );
 CHECK( block.get_x().size() == 3 );
 CHECK( block.get_v().size() == 3 );
 CHECK( block.get_w().size() == 3 );
 CHECK( block.get_eq().size() == 3 );
 CHECK( block.get_ineq().size() == 3 );
 for( const auto & x : block.get_x() )
  CHECK( ( ! x.is_positive() ) && ( ! x.is_negative() ) &&
         ( ! x.is_fixed() ) );
 for( const auto & v : block.get_v() )
  CHECK( ( ! v.is_positive() ) && ( ! v.is_negative() ) &&
         ( ! v.is_fixed() ) );
 for( const auto & w : block.get_w() )
  CHECK( w.is_positive() && ( ! w.is_fixed() ) );
 CHECK( rows_agree( block ) );

 // the empty rows have the slack alone, the others one entry per non-zero
 const Index ne[] = { 3 , 1 , 4 } , ni[] = { 1 , 3 , 3 };
 for( Index i = 0 ; i < 3 ; ++i ) {
  CHECK( row_function( block , true , i )->get_num_active_var() == ne[ i ] );
  CHECK( row_function( block , false , i )->get_num_active_var() ==
         ni[ i ] );
  }
 // e.g., the row of weight 2: 2 x_0 + 2 x_1 + 2 x_2 - v_2 = 6
 CHECK( block.get_eq()[ 2 ].get_rhs() == 6 );
 CHECK( row_function( block , true , 2 )->get_coefficient( 1 ) == 2 );
 for( const auto & r : block.get_eq() )
  CHECK( ! r.is_relaxed() );
 for( const auto & r : block.get_ineq() )
  CHECK( ! r.is_relaxed() );

 CHECK( block.get_objective()->get_sense() == Objective::eMin );
 CHECK( objective_agrees( block , { true , false , false , false } ) );

 // generating it again changes nothing
 const auto f = objective( block );
 generate( block );
 CHECK( objective( block ) == f );

 // a center given before the generation is in the Objective
 HQPBlock other;
 load( other , edge_data() );
 other.set_center( { 1 , -2 , 4 } );
 generate( other );
 CHECK( objective_agrees( other , { true , false , false , false } ) );
 CHECK( objective( other )->get_linear_coefficient( 2 ) == -2 );

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/

static void test_levels( void )
{
 std::cout << "reset_levels() and next_level()" << std::endl;
 const int e0 = errors;

 HQPBlock block;
 load( block , edge_data() );

 // next_level() needs the Variable
 CHECK( throws< std::logic_error >( [ & ]() { block.next_level(); } ) );

 // the levels reset before the generation are found in it
 block.reset_levels( true );
 CHECK( block.relaxes_lower() );
 generate( block );
 CHECK( level_is( block , 0 , false , false ) );
 for( Index p = 1 ; p < 4 ; ++p ) {
  CHECK( block.get_level_state( p ) == HQPBlock::kOff );
  CHECK( level_is( block , p , true , true ) );
  }
 CHECK( objective_agrees( block , { true , true , true , true } ) );

 // a point x and the slacks of each level there
 auto & x = x_of( block );
 x[ 0 ].set_value( 2 );
 x[ 1 ].set_value( -1 );
 x[ 2 ].set_value( 1 );
 Vec v , w;
 // level 0: v = ( 2 + 2 - 1 , 0 - 2 ) = ( 3 , -2 ), no w
 CHECK( block.level_slacks( 0 , v , w ) == 6.5 );
 CHECK( ( v == Vec( { 3 , -2 } ) ) && w.empty() );
 // level 1: w = ( max( 0 , 0 + 1 ) , max( 0 , -3 + 1 - 2 ) ) = ( 1 , 0 )
 CHECK( block.level_slacks( 1 , v , w ) == 0.5 );
 CHECK( v.empty() && ( w == Vec( { 1 , 0 } ) ) );
 // level 2: nothing
 CHECK( block.level_slacks( 2 , v , w ) == 0 );
 CHECK( v.empty() && w.empty() );
 // level 3: v = 2 ( 2 - 3 ) = -2, w = max( 0 , -2 + 4 - 0.5 ) = 1.5
 CHECK( block.level_slacks( 3 , v , w ) == 3.125 );
 CHECK( ( v == Vec( { -2 } ) ) && ( w == Vec( { 1.5 } ) ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.level_slacks( 4 , v , w ); } ) );

 // from level 0 to 1: the slacks of 0 fixed at their values, level 1 free,
 // its rows enforced, and in the Objective
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.next_level( -1 ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.next_level( 0 , eModBlck , -1 ); } ) );
 block.next_level( 0.25 );
 CHECK( block.get_level() == 1 );
 const Vec v0 = { 3 , -2 };
 CHECK( block.get_level_state( 0 ) == HQPBlock::kFixed );
 CHECK( level_is( block , 0 , true , false , & v0 ) );
 CHECK( block.get_level_state( 1 ) == HQPBlock::kFree );
 CHECK( level_is( block , 1 , false , false ) );
 CHECK( level_is( block , 3 , true , true ) );
 CHECK( objective_agrees( block , { true , true , true , true } ) );

 // from 1 to 2: the w of level 1 times 1 + rel, plus the tolerance
 block.next_level( 0.25 , eModBlck , 0.5 );
 const Vec w1 = { 1.75 , 0.25 };
 CHECK( level_is( block , 1 , true , false , nullptr , & w1 ) );
 CHECK( level_is( block , 2 , false , false ) );

 // from 2 (empty) to 3, then no further
 block.next_level();
 CHECK( block.get_level() == 3 );
 CHECK( level_is( block , 3 , false , false ) );
 CHECK( throws< std::logic_error >( [ & ]() { block.next_level(); } ) );

 // back to level 0 with the rows of the lower levels enforced: all the
 // slacks free, only those of level 0 in the Objective
 block.reset_levels( false );
 CHECK( block.get_level() == 0 );
 CHECK( ! block.relaxes_lower() );
 for( Index p = 0 ; p < 4 ; ++p ) {
  CHECK( block.get_level_state( p ) == HQPBlock::kFree );
  CHECK( level_is( block , p , false , false ) );
  }
 CHECK( objective_agrees( block , { true , false , false , false } ) );

 // the slacks of the levels above the current one stay in the Objective
 block.next_level();
 block.next_level();
 CHECK( objective_agrees( block , { true , true , true , false } ) );

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// counts the Modification of each kind in the list of the FakeSolver, then
// empties it

struct ModCount {
 int rhs = 0;      // RowConstraintMod
 int relax = 0;    // ConstraintMod relaxing or enforcing a row
 int var = 0;      // VariableMod
 int coeff = 0;    // C05FunctionModLin, a change of coefficients of a row
 int added = 0;    // C05FunctionModVarsAddd, Variable added to a row
 int obj = 0;      // a change of the DQuadFunction of the Objective
 int other = 0;    // anything else
 int data = 0;     // HQPBlockMod, physical, not in total()

 [[nodiscard]] int total( void ) const {
  return( rhs + relax + var + coeff + added + obj + other );
  }
 };

static void count( const sp_Mod & m ,
                   const DQuadFunction * f , ModCount & c )
{
 if( auto g = std::dynamic_pointer_cast< GroupModification >( m ) ) {
  for( const auto & sm : g->sub_Modifications() )
   count( sm , f , c );
  return;
  }
 if( std::dynamic_pointer_cast< HQPBlockMod >( m ) )
  ++c.data;
 else if( std::dynamic_pointer_cast< RowConstraintMod >( m ) )
  ++c.rhs;
 else if( std::dynamic_pointer_cast< ConstraintMod >( m ) )
  ++c.relax;
 else if( std::dynamic_pointer_cast< VariableMod >( m ) )
  ++c.var;
 else if( auto fm = std::dynamic_pointer_cast< FunctionMod >( m ) ) {
  if( fm->function() == f )
   ++c.obj;
  else if( std::dynamic_pointer_cast< C05FunctionModLin >( m ) )
   ++c.coeff;
  else
   ++c.other;
  }
 else if( std::dynamic_pointer_cast< C05FunctionModVarsAddd >( m ) )
  ++c.added;
 else
  ++c.other;
 }

static ModCount count( FakeSolver * s , const DQuadFunction * f )
{
 ModCount c;
 auto & l = s->get_Modification_list();
 for( const auto & m : l )
  count( m , f , c );
 l.clear();
 return( c );
 }

/*--------------------------------------------------------------------------*/

static void test_modifications( void )
{
 std::cout << "the Modification of the changes of the data" << std::endl;
 const int e0 = errors;

 HQPBlock block;
 load( block , edge_data() );
 generate( block );
 auto s = new FakeSolver();
 block.register_Solver( s );
 const auto f = objective( block );
 ModCount c;

 // b: only the row that changes
 block.set_b( 0 , { 1 , 5 } );
 c = count( s , f );
 CHECK( ( c.rhs == 1 ) && ( c.total() == 1 ) );
 CHECK( block.get_b() == Vec( { 1 , 5 , 3 } ) );
 CHECK( rows_agree( block ) );
 block.set_b( 0 , { 1 , 5 } );
 CHECK( count( s , f ).total() == 0 );
 block.set_b( 3 , { 7 } , eNoMod );
 CHECK( count( s , f ).total() == 0 );
 CHECK( block.get_eq()[ 2 ].get_rhs() == 14 );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_b( 1 , { 1 } ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_b( 4 , {} ); } ) );

 // d, on the level with an empty row too
 block.set_d( 1 , { 0 , -1 } );
 c = count( s , f );
 CHECK( ( c.rhs == 2 ) && ( c.total() == 2 ) );
 CHECK( rows_agree( block ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_d( 2 , { 1 } ); } ) );

 // A: a coefficient in the pattern changed, an entry out of it added to the
 // empty row, which gets a new active Variable, and nothing else
 Mat A0( 2 , 3 );
 A0 << 1 , -3 , 0 ,
       0 , 0 , 4;
 block.set_A( 0 , sparse( A0 ) );
 c = count( s , f );
 CHECK( ( c.coeff == 1 ) && ( c.added == 1 ) && ( c.total() == 2 ) );
 CHECK( row_function( block , true , 1 )->get_num_active_var() == 2 );
 CHECK( rows_agree( block ) );
 // an entry set to 0 stays in the pattern, with coefficient 0
 A0( 0 , 0 ) = 0;
 block.set_A( 0 , sparse( A0 ) );
 c = count( s , f );
 CHECK( ( c.coeff == 1 ) && ( c.total() == 1 ) );
 CHECK( row_function( block , true , 0 )->get_num_active_var() == 3 );
 CHECK( Mat( block.get_A( 0 ) )( 0 , 0 ) == 0 );
 CHECK( rows_agree( block ) );
 // the same matrix again changes nothing
 block.set_A( 0 , sparse( A0 ) );
 CHECK( count( s , f ).total() == 0 );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_A( 0 , sparse( Mat::Zero( 1 , 3 ) ) ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_A( 0 , sparse( Mat::Zero( 2 , 2 ) ) ); } ) );

 // C, on the level with no equality
 Mat C1( 2 , 3 );
 C1 << 1 , 0 , 0 ,
       0 , 3 , 2;
 block.set_C( 1 , sparse( C1 ) );
 c = count( s , f );
 CHECK( ( c.coeff == 1 ) && ( c.added == 1 ) && ( c.total() == 2 ) );
 CHECK( rows_agree( block ) );

 // the weights: coefficients and right-hand sides of the rows
 block.set_we( 3 , { 3 } );
 c = count( s , f );
 CHECK( ( c.coeff == 1 ) && ( c.rhs == 1 ) && ( c.total() == 2 ) );
 CHECK( block.get_we() == Vec( { 1 , 1 , 3 } ) );
 CHECK( rows_agree( block ) );
 block.set_wi( 3 , { 0.5 } );
 c = count( s , f );
 CHECK( ( c.coeff == 1 ) && ( c.rhs == 1 ) && ( c.total() == 2 ) );
 CHECK( rows_agree( block ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_wi( 3 , {} ); } ) );

 // the regularization and its center: the coefficients of x
 block.set_regularization( 2 );
 c = count( s , f );
 CHECK( ( c.obj == 1 ) && ( c.total() == 1 ) );
 block.set_regularization( 2 );
 CHECK( count( s , f ).total() == 0 );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_regularization( -1 ); } ) );
 // the linear coefficients and the constant
 block.set_center( { 1 , 2 , 3 } );
 c = count( s , f );
 CHECK( ( c.obj == 2 ) && ( c.total() == 2 ) );
 CHECK( objective_agrees( block , { true , false , false , false } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_center( { 1 } ); } ) );
 block.set_center( {} );
 CHECK( count( s , f ).total() == 2 );
 CHECK( objective_agrees( block , { true , false , false , false } ) );
 // with no regularization the center changes nothing in the Objective
 block.set_regularization( 0 );
 count( s , f );
 block.set_center( { 1 , 1 , 1 } );
 CHECK( count( s , f ).total() == 0 );
 CHECK( objective_agrees( block , { true , false , false , false } ) );
 block.set_center( {} );

 // the levels: resetting to the state they are in issues nothing
 block.reset_levels( false );
 CHECK( count( s , f ).total() == 0 );
 // relaxing the lower levels: a slack fixed and a row relaxed for each row
 // of levels 1 to 3, and their slacks in the Objective (one Modification
 // for each kind of rows of a level that has some)
 block.reset_levels( true );
 c = count( s , f );
 CHECK( ( c.var == 4 ) && ( c.relax == 4 ) && ( c.obj == 3 ) &&
        ( c.total() == 11 ) );
 // to level 1: the two slacks of level 0 fixed, those of level 1 unfixed
 // and its rows enforced; its slacks are in the Objective already
 block.next_level();
 c = count( s , f );
 CHECK( ( c.var == 4 ) && ( c.relax == 2 ) && ( c.total() == 6 ) );
 // with eNoMod nothing is issued, and the state changes all the same
 block.next_level( 0 , eNoMod );
 CHECK( count( s , f ).total() == 0 );
 CHECK( block.get_level() == 2 );

 block.unregister_Solvers( true );

 // the changes made before the abstract representation is there are found
 // in it once generated
 HQPBlock late;
 load( late , edge_data() );
 late.set_b( 0 , { 4 , 4 } );
 late.set_d( 3 , { -2 } );
 late.set_A( 0 , sparse( A0 ) );
 late.set_C( 1 , sparse( C1 ) );
 late.set_we( 0 , { 2 , 3 } );
 late.set_wi( 1 , { 5 , 6 } );
 late.set_regularization( 4 );
 generate( late );
 CHECK( rows_agree( late ) );
 CHECK( objective_agrees( late , { true , false , false , false } ) );

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// the group of the HQPBlock in a file written by serialize()

static netCDF::NcGroup block_group( netCDF::NcFile & f )
{
 return( f.getGroups().begin()->second );
 }

/*--------------------------------------------------------------------------*/
// serialize() and deserialize() give back the same data, and the optional
// dimensions and variables written are the expected ones

static void round_trip( const std::string & name , const Data & D ,
                        bool eq , bool ineq , bool eqel , bool weight ,
                        bool reg )
{
 const int e0 = errors;
 HQPBlock block;
 load( block , D );
 const auto file = ( std::filesystem::temp_directory_path() /
                     "HQPBlock_unit_test.nc4" ).string();
 block.serialize( file , eBlockFile );

 {
  netCDF::NcFile f( file , netCDF::NcFile::read );
  auto g = block_group( f );
  CHECK( g.getDim( "NumEqRows" ).isNull() != eq );
  CHECK( g.getDim( "NumIneqRows" ).isNull() != ineq );
  CHECK( g.getDim( "NumEqElements" ).isNull() != eqel );
  CHECK( g.getVar( "EqWeight" ).isNull() != weight );
  CHECK( g.getVar( "Regularization" ).isNull() != reg );
  CHECK( g.getDim( "NumHardEqRows" ).isNull() &&
         g.getDim( "NumHardIneqRows" ).isNull() );
  }

 auto back = dynamic_cast< HQPBlock * >( Block::deserialize( file ) );
 std::filesystem::remove( file );
 CHECK( back );
 if( back ) {
  CHECK( back->get_num_var() == block.get_num_var() );
  CHECK( back->get_num_levels() == block.get_num_levels() );
  CHECK( back->get_b() == block.get_b() );
  CHECK( back->get_d() == block.get_d() );
  CHECK( back->get_we() == block.get_we() );
  CHECK( back->get_wi() == block.get_wi() );
  CHECK( back->get_regularization() == block.get_regularization() );
  for( Index p = 0 ; p <= block.get_num_levels() ; ++p ) {
   CHECK( back->get_eq_start( p ) == block.get_eq_start( p ) );
   CHECK( back->get_ineq_start( p ) == block.get_ineq_start( p ) );
   }
  for( Index p = 0 ; p < block.get_num_levels() ; ++p ) {
   CHECK( ( back->get_A( p ).rows() == block.get_A( p ).rows() ) &&
          ( back->get_A( p ).cols() == block.get_A( p ).cols() ) &&
          ( Mat( back->get_A( p ) ) == Mat( block.get_A( p ) ) ) );
   CHECK( ( back->get_C( p ).rows() == block.get_C( p ).rows() ) &&
          ( back->get_C( p ).cols() == block.get_C( p ).cols() ) &&
          ( Mat( back->get_C( p ) ) == Mat( block.get_C( p ) ) ) );
   }
  // and its abstract representation is that of the data
  generate( *back );
  CHECK( rows_agree( *back ) );
  delete back;
  }
 std::cout << " netCDF round trip of " << name
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// a file of D changed by chg() is refused by deserialize()

static void refused( const std::string & name , const Data & D ,
                     const std::function< void( netCDF::NcGroup & ) > & chg )
{
 const int e0 = errors;
 HQPBlock block;
 load( block , D );
 const auto file = ( std::filesystem::temp_directory_path() /
                     "HQPBlock_unit_test_bad.nc4" ).string();
 block.serialize( file , eBlockFile );
 {
  netCDF::NcFile f( file , netCDF::NcFile::write );
  auto g = block_group( f );
  chg( g );
  }
 // the reader throws, and Block::deserialize() reports it and gives nothing
 {
  netCDF::NcFile f( file , netCDF::NcFile::read );
  auto g = block_group( f );
  HQPBlock back;
  CHECK( throws< std::invalid_argument >( [ & ]() {
   back.deserialize( g ); } ) );
  }
 std::cout << "  ";
 auto back = Block::deserialize( file );
 CHECK( ! back );
 delete back;
 std::filesystem::remove( file );
 std::cout << " deserialize() refuses " << name
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/

static void test_netcdf( void )
{
 std::cout << "the netCDF format" << std::endl;

 // empty levels, empty rows, a weight not 1, a regularization
 round_trip( "the edge cases" , edge_data() , true , true , true , true ,
             true );

 // no inequality rows at all, no weight, no regularization
 Data noi = edge_data();
 noi.C = { Mat( 0 , 3 ) , Mat( 0 , 3 ) , Mat( 0 , 3 ) , Mat( 0 , 3 ) };
 noi.d = { {} , {} , {} , {} };
 noi.we.clear();
 noi.wi.clear();
 noi.eps = 0;
 round_trip( "no inequality rows" , noi , true , false , true , false ,
             false );

 // no equality rows at all
 Data noe = edge_data();
 noe.A = { Mat( 0 , 3 ) , Mat( 0 , 3 ) , Mat( 0 , 3 ) , Mat( 0 , 3 ) };
 noe.b = { {} , {} , {} , {} };
 noe.we.clear();
 round_trip( "no equality rows" , noe , false , true , false , false ,
             true );

 // equality rows with no entries at all: NumEqElements is not there
 Data noel = edge_data();
 noel.A = { Mat::Zero( 2 , 3 ) , Mat( 0 , 3 ) , Mat( 0 , 3 ) ,
            Mat::Zero( 1 , 3 ) };
 round_trip( "rows with no entries" , noel , true , true , false , true ,
             true );

 // a single level with a single variable and nothing else
 Data one;
 one.n = 1;
 one.A = { Mat( 0 , 1 ) };
 one.b = { {} };
 one.C = { Mat( 0 , 1 ) };
 one.d = { {} };
 round_trip( "a level with no rows" , one , false , false , false , false ,
             false );

 // the errors
 refused( "rows that do not add up" , edge_data() ,
          []( netCDF::NcGroup & g ) {
           const unsigned int r[] = { 1 , 0 , 0 , 1 };
           g.getVar( "EqRows" ).putVar( r ); } );
 refused( "decreasing starts" , edge_data() ,
          []( netCDF::NcGroup & g ) {
           const unsigned int s[] = { 0 , 2 , 1 };
           g.getVar( "IneqStart" ).putVar( s ); } );
 refused( "a column out of range" , edge_data() ,
          []( netCDF::NcGroup & g ) {
           const std::vector< size_t > at = { 0 };
           g.getVar( "EqIndex" ).putVar( at , 3u ); } );
 }

/*--------------------------------------------------------------------------*/

static void test_print( void )
{
 std::cout << "print()" << std::endl;
 const int e0 = errors;

 HQPBlock block;
 Data D = small_data();
 D.we = { { 2 } , {} };
 D.eps = 0.25;
 load( block , D );

 std::ostringstream s0 , s1;
 block.print( s0 );
 block.print( s1 , 1 );
 const std::string head =
  "HQPBlock with 2 variables and 2 levels, regularization 0.25\n"
  " level 0: 1 equality rows, 0 inequality rows\n";
 const std::string head1 = " level 1: 0 equality rows, 2 inequality rows\n";
 CHECK( s0.str() == head + head1 );
 CHECK( s1.str() == head + "  2 * ( 1 x_0 1 x_1 - v = 2 )\n" + head1 +
        "  1 * ( 1 x_0 - w <= 0.5 )\n"
        "  1 * ( -1 x_1 - w <= 0 )\n" );
 if( errors != e0 )
  std::cout << s1.str();

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }


/*--------------------------------------------------------------------------*/
// the hard row h of the kind eq agrees with the data of block: only x, with
// the entries of the row, and the right-hand side

static bool hard_row_agrees( const HQPBlock & block , bool eq , Index h )
{
 const auto & hr = block.get_hard_rows();
 const Mat M( eq ? hr.A : hr.C );
 const auto & row = eq ? block.get_hard_eq()[ h ]
                       : block.get_hard_ineq()[ h ];
 const auto lf = static_cast< const LinearFunction * >(
                  const_cast< FRowConstraint & >( row ).get_function() );
 Vec cf( block.get_num_var() , 0 );
 for( Index k = 0 ; k < lf->get_num_active_var() ; ++k ) {
  const auto x = static_cast< const ColVariable * >(
                                                 lf->get_active_var( k ) );
  const auto j = x - block.get_x().data();
  if( ( j < 0 ) || ( Index( j ) >= block.get_num_var() ) )
   return( false );
  cf[ j ] += lf->get_coefficient( k );
  }
 for( Index j = 0 ; j < block.get_num_var() ; ++j )
  if( cf[ j ] != M( h , j ) )
   return( false );
 if( row.is_relaxed() )
  return( false );
 if( eq )
  return( ( row.get_lhs() == hr.b[ h ] ) && ( row.get_rhs() == hr.b[ h ] ) );
 return( ( row.get_lhs() == -Inf< double >() ) &&
         ( row.get_rhs() == hr.d[ h ] ) );
 }

/*--------------------------------------------------------------------------*/
// all the hard rows agree with the data

static bool hard_rows_agree( const HQPBlock & block )
{
 for( Index h = 0 ; h < block.get_hard_eq().size() ; ++h )
  if( ! hard_row_agrees( block , true , h ) )
   return( false );
 for( Index h = 0 ; h < block.get_hard_ineq().size() ; ++h )
  if( ! hard_row_agrees( block , false , h ) )
   return( false );
 return( true );
 }

/*--------------------------------------------------------------------------*/
// small_data() with one hard equality and two hard inequalities, the second
// with no entries

static Data hard_data( void )
{
 Data D = small_data();
 D.hA = Mat( 1 , 2 );
 D.hA << 1 , -1;
 D.hb = { 0.5 };
 D.hC = Mat( 2 , 2 );
 D.hC << 2 , 0 ,
         0 , 0;
 D.hd = { 3 , 1 };
 return( D );
 }

/*--------------------------------------------------------------------------*/

static void test_hard_rows( void )
{
 std::cout << "the hard rows" << std::endl;
 int e0 = errors;

 // the abstract representation: the levels as without them
 HQPBlock block;
 load( block , hard_data() );
 CHECK( block.has_hard_rows() );
 generate( block );
 CHECK( ( block.get_hard_eq().size() == 1 ) &&
        ( block.get_hard_ineq().size() == 2 ) );
 CHECK( hard_rows_agree( block ) );
 CHECK( rows_agree( block ) );
 CHECK( ( block.get_v().size() == 1 ) && ( block.get_w().size() == 2 ) );
 CHECK( objective_agrees( block , { true , false } ) );
 CHECK( block.get_static_constraint_v< FRowConstraint >( "hard_eq" ) &&
        block.get_static_constraint_v< FRowConstraint >( "hard_ineq" ) );

 // never relaxed along the levels
 block.reset_levels( true );
 CHECK( hard_rows_agree( block ) );
 block.next_level();
 CHECK( hard_rows_agree( block ) );
 block.reset_levels( false );
 std::cout << " the FRowConstraint along the levels"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the Modification: only what changes
 e0 = errors;
 auto s = new FakeSolver();
 block.register_Solver( s );
 const auto f = objective( block );
 ModCount c;
 block.set_hard_b( { 0.5 } );
 CHECK( count( s , f ).total() == 0 );
 block.set_hard_b( { 1.5 } );
 c = count( s , f );
 CHECK( ( c.rhs == 1 ) && ( c.total() == 1 ) );
 block.set_hard_d( { 3 , 2 } );
 c = count( s , f );
 CHECK( ( c.rhs == 1 ) && ( c.total() == 1 ) );
 block.set_hard_d( { 4 , 2 } , eNoMod );
 CHECK( count( s , f ).total() == 0 );
 Mat C( 2 , 2 );
 C << 5 , 0 ,
      0 , 1;
 block.set_hard_C( sparse( C ) );
 c = count( s , f );
 CHECK( ( c.coeff == 1 ) && ( c.added == 1 ) && ( c.total() == 2 ) );
 Mat A( 1 , 2 );
 A << 1 , 0;
 block.set_hard_A( sparse( A ) );
 c = count( s , f );
 CHECK( ( c.coeff == 1 ) && ( c.total() == 1 ) );
 CHECK( hard_rows_agree( block ) );
 CHECK( block.get_hard_rows().b == Vec( { 1.5 } ) );
 CHECK( block.get_hard_rows().d == Vec( { 4 , 2 } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_hard_b( { 1 , 2 } ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_hard_C( sparse( Mat( 1 , 2 ) ) ); } ) );
 block.unregister_Solver( s );
 delete s;
 std::cout << " the Modification of the data"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the netCDF format
 e0 = errors;
 const auto file = ( std::filesystem::temp_directory_path() /
                     "HQPBlock_unit_test_hard.nc4" ).string();
 block.serialize( file , eBlockFile );
 {
  netCDF::NcFile nf( file , netCDF::NcFile::read );
  auto g = block_group( nf );
  CHECK( ( g.getDim( "NumHardEqRows" ).getSize() == 1 ) &&
         ( g.getDim( "NumHardIneqRows" ).getSize() == 2 ) );
  CHECK( g.getVar( "HardEqRows" ).isNull() &&
         g.getVar( "HardEqWeight" ).isNull() );
  }
 auto back = dynamic_cast< HQPBlock * >( Block::deserialize( file ) );
 std::filesystem::remove( file );
 CHECK( back );
 if( back ) {
  const auto & h = block.get_hard_rows() , & hb = back->get_hard_rows();
  CHECK( ( Mat( hb.A ) == Mat( h.A ) ) && ( Mat( hb.C ) == Mat( h.C ) ) &&
         ( hb.b == h.b ) && ( hb.d == h.d ) );
  CHECK( back->get_b() == block.get_b() );
  generate( *back );
  CHECK( hard_rows_agree( *back ) && rows_agree( *back ) );
  delete back;
  }
 std::cout << " the netCDF round trip"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // print()
 e0 = errors;
 {
  HQPBlock pb;
  load( pb , hard_data() );
  std::ostringstream s0 , s1;
  pb.print( s0 );
  pb.print( s1 , 1 );
  CHECK( s0.str().find( " hard rows: 1 equality, 2 inequality, 0 "
                       "quadratic\n" ) != std::string::npos );
  CHECK( s1.str().find( "   1 x_0 -1 x_1 = 0.5\n   2 x_0 <= 3\n   <= 1\n" )
         != std::string::npos );
  }
 std::cout << " print()" << ( errors == e0 ? " -> OK" : " -> KO" )
           << std::endl;

 // the errors of load(), and an empty matrix of any columns being none
 e0 = errors;
 {
  HQPBlock eb;
  Data D = hard_data();
  D.hA = Mat( 1 , 3 );
  D.hA.setZero();
  CHECK( throws< std::invalid_argument >( [ & ]() { load( eb , D ); } ) );
  D = hard_data();
  D.hd = { 3 };
  CHECK( throws< std::invalid_argument >( [ & ]() { load( eb , D ); } ) );
  D = small_data();
  D.hA = Mat( 0 , 7 );
  load( eb , D );
  CHECK( ( ! eb.has_hard_rows() ) && ( eb.get_hard_rows().A.cols() == 2 ) );
  }
 std::cout << " the errors of load()"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the HQPDistBlock does not split them
 e0 = errors;
 {
  HQPBlock central;
  load( central , hard_data() );
  HQPDistBlock dist;
  CHECK( throws< std::invalid_argument >( [ & ]() {
   dist.load( central , 2 , { 0 , 1 } ); } ) );
  }
 std::cout << " refused by HQPDistBlock"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/

static void test_reg_weights( void )
{
 std::cout << "the weights of the variables in the regularization"
           << std::endl;
 const int e0 = errors;

 Data D = small_data();
 D.eps = 0.5;
 HQPBlock block;
 {
  std::vector< HQPBlock::SparseMatrix > A , C;
  for( const auto & M : D.A ) A.push_back( sparse( M ) );
  for( const auto & M : D.C ) C.push_back( sparse( M ) );
  auto b = D.b , d = D.d;
  block.load( D.n , std::move( A ) , std::move( b ) , std::move( C ) ,
              std::move( d ) , {} , {} , D.eps , { 0.25 , 2 } );
  }
 generate( block );
 const auto f = objective( block );
 CHECK( f->get_quadratic_coefficient( 0 ) == 0.5 * 0.25 / 2 );
 CHECK( f->get_quadratic_coefficient( 1 ) == 0.5 * 2 / 2 );
 block.set_center( { 1 , -1 } );
 CHECK( f->get_linear_coefficient( 0 ) == - 0.5 * 0.25 );
 CHECK( f->get_linear_coefficient( 1 ) == 0.5 * 2 );
 block.set_regularization( 2 );
 CHECK( f->get_quadratic_coefficient( 0 ) == 2 * 0.25 / 2 );
 CHECK( f->get_linear_coefficient( 1 ) == 2 * 2 );

 // the netCDF variable, written only if a weight is not 1
 const auto file = ( std::filesystem::temp_directory_path() /
                     "HQPBlock_unit_test_rw.nc4" ).string();
 block.serialize( file , eBlockFile );
 {
  netCDF::NcFile nf( file , netCDF::NcFile::read );
  CHECK( ! block_group( nf ).getVar( "RegularizationWeight" ).isNull() );
  }
 auto back = dynamic_cast< HQPBlock * >( Block::deserialize( file ) );
 std::filesystem::remove( file );
 CHECK( back &&
        ( back->get_regularization_weights() == Vec( { 0.25 , 2 } ) ) );
 delete back;

 // the errors: wrong size, a weight that is not positive
 for( const Vec & rw : { Vec( { 1 } ) , Vec( { 1 , 0 } ) } ) {
  HQPBlock bad;
  std::vector< HQPBlock::SparseMatrix > A , C;
  for( const auto & M : D.A ) A.push_back( sparse( M ) );
  for( const auto & M : D.C ) C.push_back( sparse( M ) );
  auto b = D.b , d = D.d;
  auto w = rw;
  CHECK( throws< std::invalid_argument >( [ & ]() {
   bad.load( D.n , std::move( A ) , std::move( b ) , std::move( C ) ,
             std::move( d ) , {} , {} , 1 , std::move( w ) ); } ) );
  }

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/

static void test_refix( void )
{
 std::cout << "refix_level() and get_Solution()" << std::endl;
 const int e0 = errors;

 HQPBlock block;
 load( block , small_data() );
 generate( block );
 auto & x = x_of( block );
 block.reset_levels( true );
 CHECK( throws< std::logic_error >( [ & ]() { block.refix_level( 0 ); } ) );
 x[ 0 ].set_value( 1 );
 x[ 1 ].set_value( 0.5 );
 block.next_level();  // v_0 fixed at 1 + 0.5 - 2 = -0.5
 CHECK( block.get_v()[ 0 ].get_value() == -0.5 );

 // x moves: the fixed v_0 follows it
 x[ 0 ].set_value( 2 );
 block.refix_level( 0 );
 CHECK( block.get_v()[ 0 ].get_value() == 0.5 );
 CHECK( block.get_v()[ 0 ].is_fixed() );

 // get_Solution() reads x and the slacks, and writes them back
 auto sol = block.get_Solution( nullptr , false );
 CHECK( dynamic_cast< ColVariableSolution * >( sol ) );
 x[ 0 ].set_value( -7 );
 sol->write( & block );
 CHECK( x[ 0 ].get_value() == 2 );
 delete sol;

 // with a tolerance the w of a fixed level are fixed at w + tol, which
 // set_slack_values() keeps, as those fixed to 0 of a relaxed level, while
 // it writes the free slacks
 {
  HQPBlock tb;
  load( tb , edge_data() );
  generate( tb );
  tb.reset_levels( true );
  Vec v0 , w0;
  tb.level_slacks( 0 , v0 , w0 );
  CHECK( v0 == Vec( { -1 , -2 } ) );
  tb.set_slack_values( 0 , { 7 , 8 } , {} );
  CHECK( tb.get_v()[ 0 ].get_value() == 7 );
  tb.set_slack_values( 0 , v0 , w0 );
  tb.next_level();
  tb.next_level( 1e-5 );  // level 1, at x = 0: w = ( 1 , 0 )
  Vec v , w;
  tb.level_slacks( 1 , v , w );
  CHECK( w == Vec( { 1 , 0 } ) );
  CHECK( ( tb.get_w()[ 0 ].get_value() == 1 + 1e-5 ) &&
         ( tb.get_w()[ 1 ].get_value() == 1e-5 ) );
  CHECK( ! throws< std::exception >( [ & ]() {
   tb.set_slack_values( 0 , v0 , w0 );
   tb.set_slack_values( 1 , v , w );
   tb.set_slack_values( 3 , { 5 } , { 5 } );
   } ) );
  CHECK( ( tb.get_w()[ 0 ].get_value() == 1 + 1e-5 ) &&
         ( tb.get_w()[ 1 ].get_value() == 1e-5 ) &&
         ( tb.get_v()[ 2 ].get_value() == 0 ) &&
         ( tb.get_w()[ 2 ].get_value() == 0 ) );
  }

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// 5 columns, owners { 0 , 0 , 1 , 1 , 0 }, 4 levels:
// - level 0: x_0 + x_1 = 1 (local to 0), x_2 - x_3 = 0 (local to 1), and a
//   row with no entries (owned by 0);
// - level 1: x_1 + x_2 <= 0, a tie between 0 and 1 (owned by 0), and
//   x_0 + 2 x_2 + 3 x_3 <= 1 (2 entries of 1, owned by 1);
// - level 2: x_4 + x_3 = 2, a tie owned by 0 unless given otherwise;
// - level 3: empty, so that the coupling row of level 1 is fixed again.
// Owner 0 copies x_2 and x_3, owner 1 copies x_0; x_2 has mu = 1, x_0 too.

// the scale of the whole Objective, which leaves the values of the levels
// as they are

static void test_scale( void )
{
 std::cout << "scale of the Objective" << std::endl;
 const int e0 = errors;
 HQPBlock block;
 load( block , small_data() );
 // before the Objective is there, then on it
 block.set_objective_scale( 2 );
 generate( block );
 CHECK( objective_agrees( block , { true , false , false , false } , 2 ) );
 block.set_objective_scale( 1 );
 CHECK( objective_agrees( block , { true , false , false , false } ) );
 block.set_objective_scale( 2 );
 Vec c( block.get_num_var() , 0.5 );
 block.set_center( c );
 CHECK( objective_agrees( block , { true , false , false , false } , 2 ) );
 Vec v , w , v1 , w1;
 const double val = block.level_slacks( 0 , v , w );
 block.set_objective_scale( 1 );
 CHECK( block.level_slacks( 0 , v1 , w1 ) == val );
 CHECK( objective_agrees( block , { true , false , false , false } ) );
 for( double bad : { 0.0 , -1.0 , Inf< double >() } )
  CHECK( throws< std::invalid_argument >( [ & ]() {
          block.set_objective_scale( bad ); } ) );
 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/

static Data dist_data( void )
{
 Data D;
 D.n = 5;
 D.eps = 0.1;
 Mat A0( 3 , 5 ) , C1( 2 , 5 ) , A2( 1 , 5 );
 A0 << 1 , 1 , 0 , 0 , 0 ,
       0 , 0 , 1 , -1 , 0 ,
       0 , 0 , 0 , 0 , 0;
 C1 << 0 , 1 , 1 , 0 , 0 ,
       1 , 0 , 2 , 3 , 0;
 A2 << 0 , 0 , 0 , 1 , 1;
 D.A = { A0 , Mat( 0 , 5 ) , A2 , Mat( 0 , 5 ) };
 D.b = { { 1 , 0 , 0.5 } , {} , { 2 } , {} };
 D.C = { Mat( 0 , 5 ) , C1 , Mat( 0 , 5 ) , Mat( 0 , 5 ) };
 D.d = { {} , { 0 , 1 } , {} , {} };
 D.wi = { {} , { 1 , 2 } , {} , {} };
 return( D );
 }

/*--------------------------------------------------------------------------*/
// the LinearFunction of the k-th consensus row has the copy with 1 and the
// owner's variable with -1, both sides 0

static bool consensus_agrees( const HQPDistBlock & db )
{
 const auto & cons = db.get_consensus();
 Index k = 0;
 for( Index r = 0 ; r < db.get_num_robots() ; ++r ) {
  const auto & cols = db.get_robot_columns( r );
  for( Index h = db.get_num_own( r ) ; h < cols.size() ; ++h , ++k ) {
   if( k >= cons.size() )
    return( false );
   const auto j = cols[ h ];
   const auto o = db.get_column_owner()[ j ];
   const auto & oc = db.get_robot_columns( o );
   const Index ho = std::find( oc.begin() , oc.end() , j ) - oc.begin();
   auto lf = dynamic_cast< const LinearFunction * >(
                                             cons[ k ].get_function() );
   if( ( ! lf ) || ( lf->get_num_active_var() != 2 ) ||
       ( lf->get_active_var( 0 ) != & db.get_robot( r )->get_x()[ h ] ) ||
       ( lf->get_coefficient( 0 ) != 1 ) ||
       ( lf->get_active_var( 1 ) != & db.get_robot( o )->get_x()[ ho ] ) ||
       ( lf->get_coefficient( 1 ) != -1 ) ||
       ( cons[ k ].get_lhs() != 0 ) || ( cons[ k ].get_rhs() != 0 ) )
    return( false );
   }
  }
 return( k == cons.size() );
 }

/*--------------------------------------------------------------------------*/

static void test_dist( void )
{
 std::cout << "HQPDistBlock" << std::endl;
 const int e0 = errors;
 const Data D = dist_data();
 HQPBlock central;
 load( central , D );

 HQPDistBlock db;
 db.load( central , 2 , { 0 , 0 , 1 , 1 , 0 } );
 CHECK( db.get_num_robots() == 2 );
 CHECK( db.get_num_var() == 5 );
 CHECK( db.get_num_levels() == 4 );
 CHECK( db.get_eq_owner() == HQPDistBlock::Vec_Index( { 0 , 1 , 0 , 0 } ) );
 CHECK( db.get_ineq_owner() == HQPDistBlock::Vec_Index( { 0 , 1 } ) );
 CHECK( db.get_robot_columns( 0 ) ==
        HQPDistBlock::Vec_Index( { 0 , 1 , 4 , 2 , 3 } ) );
 CHECK( db.get_num_own( 0 ) == 3 );
 CHECK( db.get_robot_columns( 1 ) ==
        HQPDistBlock::Vec_Index( { 2 , 3 , 0 } ) );
 CHECK( db.get_num_own( 1 ) == 2 );
 // x_0 copied by 1, x_2 and x_3 by 0: weights 1/2 on them, 1 on the others
 CHECK( db.get_robot( 0 )->get_regularization_weights() ==
        Vec( { 0.5 , 1 , 1 , 0.5 , 0.5 } ) );
 CHECK( db.get_robot( 1 )->get_regularization_weights() ==
        Vec( { 0.5 , 0.5 , 0.5 } ) );
 // the rows of the sub-Blocks, level by level
 CHECK( ( db.get_robot( 0 )->get_num_eq_rows( 0 ) == 2 ) &&
        ( db.get_robot( 1 )->get_num_eq_rows( 0 ) == 1 ) &&
        ( db.get_robot( 0 )->get_num_ineq_rows( 1 ) == 1 ) &&
        ( db.get_robot( 1 )->get_num_ineq_rows( 1 ) == 1 ) &&
        ( db.get_robot( 0 )->get_num_eq_rows( 2 ) == 1 ) &&
        ( db.get_robot( 1 )->get_num_eq_rows( 2 ) == 0 ) );
 CHECK( db.get_robot( 1 )->get_wi() == Vec( { 2 } ) );
 CHECK( ( Mat( db.get_robot( 1 )->get_C( 1 ) ) ==
          ( Mat( 1 , 3 ) << 2 , 3 , 1 ).finished() ) );

 // the abstract representation: no Variable, the consensus rows, an empty
 // Objective
 db.generate_abstract_variables();
 db.generate_abstract_constraints();
 db.generate_objective();
 CHECK( db.get_static_variable_groups().empty() );
 CHECK( db.get_consensus().size() == 3 );
 CHECK( consensus_agrees( db ) );
 CHECK( db.get_objective() &&
        ( db.get_objective()->get_num_active_var() == 0 ) );

 // x and the slacks of the hierarchy are those of the HQPBlock at the same
 // x, whatever the copies are
 generate( central );
 const Vec xv = { 0.3 , -1 , 2 , 0.5 , 4 };
 db.set_x_values( xv );
 central.set_x_values( xv );
 Vec x;
 db.get_x_values( x );
 CHECK( x == xv );
 // the copy of x_2 in owner 0, moved away from it
 auto & cx = const_cast< ColVariable & >( db.get_robot( 0 )->get_x()[ 3 ] );
 CHECK( cx.get_value() == 2 );
 cx.set_value( 9 );
 for( Index p = 0 ; p < 4 ; ++p ) {
  Vec v , w , vc , wc;
  CHECK( db.level_slacks( p , v , w ) == central.level_slacks( p , vc , wc ) );
  CHECK( ( v == vc ) && ( w == wc ) );
  }

 // next_level(): the copies take the values of the owners, the distance is
 // recorded, and the slacks of the coupling rows are those at the owners
 auto s = new FakeSolver();
 db.register_Solver( s );
 db.reset_levels( true );
 db.next_level();
 CHECK( db.get_robot( 0 )->get_x()[ 3 ].get_value() == 2 );
 CHECK( db.get_consensus_residual( 0 ) == 7 );
 db.next_level();
 CHECK( db.get_level() == 2 );
 // owner 1 owns x_0 + 2 x_2 + 3 x_3 <= 1, weight 2: 2 ( 0.3 + 4 + 1.5 - 1 )
 CHECK( std::abs( db.get_robot( 1 )->get_w()[ 0 ].get_value() - 9.6 ) <
        1e-12 );
 // the owner moves x_0: the next level brings the copy of owner 1 to it,
 // and the slack of level 1 that 1 has fixed rises to 2 ( 2.3 + 5.5 - 1 )
 const_cast< ColVariable & >( db.get_robot( 0 )->get_x()[ 0 ] ).set_value(
                                                                         2.3 );
 db.next_level();
 CHECK( db.get_robot( 1 )->get_x()[ 2 ].get_value() == 2.3 );
 CHECK( std::abs( db.get_robot( 1 )->get_w()[ 0 ].get_value() - 13.6 ) <
        1e-12 );
 CHECK( db.get_robot( 1 )->get_w()[ 0 ].is_fixed() );
 CHECK( throws< std::logic_error >( [ & ]() { db.next_level(); } ) );

 // set_slack_values() writes each slack in the sub-Block that owns it
 db.reset_levels( false );
 db.set_slack_values( 0 , { 7 , 8 , 9 } , {} );
 CHECK( ( db.get_robot( 0 )->get_v()[ 0 ].get_value() == 7 ) &&
        ( db.get_robot( 1 )->get_v()[ 0 ].get_value() == 8 ) &&
        ( db.get_robot( 0 )->get_v()[ 1 ].get_value() == 9 ) );

 // a change in the pattern is a Modification of the sub-Block that owns
 // the row; one out of it (x_4 in x_2 - x_3 = 0, which 1 owns and still
 // owns after, without having x_4) builds the sub-Blocks anew, the
 // NBModification first
 s->get_Modification_list().clear();
 db.set_d( 1 , { 0 , 3 } );
 CHECK( db.get_robot( 1 )->get_d() == Vec( { 3 } ) );
 CHECK( ! s->get_Modification_list().empty() );
 CHECK( std::none_of( s->get_Modification_list().begin() ,
                      s->get_Modification_list().end() ,
                      []( const auto & m ) {
                       return( bool( std::dynamic_pointer_cast<
                                       const NBModification >( m ) ) ); } ) );
 s->get_Modification_list().clear();
 Mat A0 = D.A[ 0 ];
 A0( 1 , 4 ) = 5;
 db.set_A( 0 , sparse( A0 ) );
 CHECK( ( ! s->get_Modification_list().empty() ) &&
        std::dynamic_pointer_cast< const NBModification >(
                                 s->get_Modification_list().front() ) );
 CHECK( db.get_eq_owner()[ 1 ] == 1 );
 CHECK( db.get_robot_columns( 1 ) ==
        HQPDistBlock::Vec_Index( { 2 , 3 , 0 , 4 } ) );
 CHECK( consensus_agrees( db ) );
 db.unregister_Solvers( true );

 // the netCDF format: the owners of the rows only if given
 const auto file = ( std::filesystem::temp_directory_path() /
                     "HQPDistBlock_unit_test.nc4" ).string();
 for( bool given : { false , true } ) {
  HQPDistBlock dg;
  if( given )
   dg.load( central , 2 , { 0 , 0 , 1 , 1 , 0 } , { 0 , 1 , 0 , 1 } );
  else
   dg.load( central , 2 , { 0 , 0 , 1 , 1 , 0 } );
  dg.serialize( file , eBlockFile );
  {
   netCDF::NcFile nf( file , netCDF::NcFile::read );
   auto g = block_group( nf );
   CHECK( ! g.getVar( "ColumnOwner" ).isNull() );
   CHECK( g.getVar( "EqRowOwner" ).isNull() != given );
   CHECK( g.getVar( "IneqRowOwner" ).isNull() );
   CHECK( ! g.getGroup( "HQPBlock" ).isNull() );
   }
  auto back = dynamic_cast< HQPDistBlock * >( Block::deserialize( file ) );
  CHECK( back );
  if( back ) {
   CHECK( back->get_eq_owner() == dg.get_eq_owner() );
   CHECK( back->get_ineq_owner() == dg.get_ineq_owner() );
   for( Index r = 0 ; r < 2 ; ++r )
    CHECK( back->get_robot_columns( r ) == dg.get_robot_columns( r ) );
   CHECK( back->get_central().get_b() == central.get_b() );
   delete back;
   }
  // the given owners move the row of level 2 to 1
  if( given )
   CHECK( dg.get_robot( 1 )->get_num_eq_rows( 2 ) == 1 );
  }
 std::filesystem::remove( file );

 // the errors of load()
 HQPDistBlock bad;
 CHECK( throws< std::invalid_argument >( [ & ]() {
  bad.load( central , 2 , { 0 , 0 , 2 , 1 , 0 } ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  bad.load( central , 3 , { 0 , 0 , 1 , 1 , 0 } ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  bad.load( central , 2 , { 0 , 0 , 1 , 1 } ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  bad.load( central , 2 , { 0 , 0 , 1 , 1 , 0 } , { 1 , 1 , 0 , 1 } ); } ) );

 std::ostringstream os;
 db.print( os );
 CHECK( os.str().rfind( "HQPDistBlock with 2 sub-Blocks and 4 copies" , 0 )
        == 0 );

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }


/*--------------------------------------------------------------------------*/
// the coefficients of the active Variable of the LinearFunction of a row, in
// the order given, all and only

static bool row_is( const FRowConstraint & row ,
                    const std::vector< std::pair< const ColVariable * ,
                                                  double > > & cf ,
                    double lhs , double rhs )
{
 auto lf = dynamic_cast< const LinearFunction * >( row.get_function() );
 if( ( ! lf ) || ( lf->get_num_active_var() != cf.size() ) ||
     ( row.get_lhs() != lhs ) || ( row.get_rhs() != rhs ) )
  return( false );
 for( Index a = 0 ; a < cf.size() ; ++a )
  if( ( lf->get_active_var( a ) != cf[ a ].first ) ||
      ( lf->get_coefficient( a ) != cf[ a ].second ) )
   return( false );
 return( true );
 }

/*--------------------------------------------------------------------------*/

static void test_dist_benders( void )
{
 std::cout << "HQPDistBlock with the structure kBenders" << std::endl;
 const int e0 = errors;
 const Data D = dist_data();
 HQPBlock central;
 load( central , D );
 auto strc = Configuration::deserialize( "structure-benders.txt" );

 HQPDistBlock db;
 db.load( central , 2 , { 0 , 0 , 1 , 1 , 0 } );
 db.set_structure( strc );
 CHECK( db.get_structure() == HQPDistBlock::kBenders );
 // x_3 + x_4 = 2 (level 2), x_1 + x_2 <= 0 and x_0 + 2 x_2 + 3 x_3 <= 1
 // (level 1, weight 2) are the coupling rows, the equality one first
 CHECK( ( db.get_coupling_rows() ==
          std::vector< std::pair< bool , Index > >(
           { { true , 3 } , { false , 0 } , { false , 1 } } ) ) );
 CHECK( db.get_robot_columns( 0 ) ==
        HQPDistBlock::Vec_Index( { 0 , 1 , 4 } ) );
 CHECK( db.get_robot_columns( 1 ) == HQPDistBlock::Vec_Index( { 2 , 3 } ) );
 CHECK( ( db.get_robot( 0 )->get_num_eq_rows( 0 ) == 2 ) &&
        ( db.get_robot( 1 )->get_num_eq_rows( 0 ) == 1 ) &&
        ( db.get_robot( 0 )->get_num_ineq_rows( 1 ) == 0 ) &&
        ( db.get_robot( 1 )->get_num_ineq_rows( 1 ) == 0 ) &&
        ( db.get_robot( 0 )->get_num_eq_rows( 2 ) == 0 ) );
 CHECK( db.get_robot( 0 )->get_regularization_weights() ==
        Vec( { 1 , 1 , 1 } ) );

 db.generate_abstract_variables();
 db.generate_abstract_constraints();
 db.generate_objective();
 // the y of x_3 and x_4, the t of the inequality coupling rows in the
 // other columns: x_1 and x_2 of x_1 + x_2 <= 0, x_0 and x_2 of the other
 const auto & t = * db.get_static_variable_v< ColVariable >( "t" );
 const auto & sl = * db.get_static_variable_v< ColVariable >( "s" );
 const auto & y = * db.get_static_variable_v< ColVariable >( "y" );
 CHECK( ( t.size() == 4 ) && ( sl.size() == 3 ) && ( y.size() == 2 ) );
 CHECK( ( ! sl[ 0 ].is_positive() ) && sl[ 1 ].is_positive() );
 const auto & cr = * db.get_static_constraint_v< FRowConstraint >(
                                                               "coupling" );
 const double Inf_d = Inf< double >();
 CHECK( row_is( cr[ 0 ] , { { & sl[ 0 ] , -1 } , { & y[ 0 ] , 1 } ,
                            { & y[ 1 ] , 1 } } , 2 , 2 ) );
 CHECK( row_is( cr[ 2 ] , { { & sl[ 2 ] , -1 } , { & y[ 0 ] , 6 } ,
                            { & t[ 2 ] , 2 } , { & t[ 3 ] , 2 } } ,
                - Inf_d , 2 ) );
 // the parts of the inequality rows first, then the links of the y
 const auto & x0 = db.get_robot( 0 )->get_x();
 const auto & x1 = db.get_robot( 1 )->get_x();
 auto & l0 = db.get_robot( 0 )->get_link_rows();
 auto & l1 = db.get_robot( 1 )->get_link_rows();
 CHECK( ( l0.size() == 3 ) && ( l1.size() == 3 ) );
 CHECK( row_is( l0.front() , { { & x0[ 1 ] , 1 } , { & t[ 0 ] , -1 } } ,
                - Inf_d , 0 ) );
 CHECK( row_is( l0.back() , { { & x0[ 2 ] , 1 } , { & y[ 1 ] , -1 } } ,
                0 , 0 ) );
 CHECK( row_is( * std::next( l1.begin() ) ,
                { { & x1[ 0 ] , 2 } , { & t[ 3 ] , -1 } } , - Inf_d , 0 ) );
 CHECK( row_is( l1.back() , { { & x1[ 1 ] , 1 } , { & y[ 0 ] , -1 } } ,
                0 , 0 ) );
 // at level 0 the link rows of levels 1 and 2 are relaxed
 for( const auto & l : { & l0 , & l1 } )
  for( const auto & row : *l )
   CHECK( row.is_relaxed() );

 // the levels: relaxed and fixed to 0 below, then the rows of level 1
 auto s = new FakeSolver();
 db.register_Solver( s );
 db.reset_levels( true );
 CHECK( cr[ 1 ].is_relaxed() && sl[ 1 ].is_fixed() );
 db.set_x_values( { 0.3 , -1 , 2 , 0.5 , 4 } );
 db.next_level();
 CHECK( ( ! cr[ 1 ].is_relaxed() ) && ( ! sl[ 1 ].is_fixed() ) );
 CHECK( ! l0.front().is_relaxed() );
 // the y of x_4 is only in the row of level 2, that of x_3 also in level 1
 CHECK( l0.back().is_relaxed() && ( ! l1.back().is_relaxed() ) );
 db.next_level();
 // s_2 fixed at the residual at the x of the owners, 2 ( 0.3 + 4 + 1.5 - 1 )
 CHECK( sl[ 2 ].is_fixed() &&
        ( std::abs( sl[ 2 ].get_value() - 9.6 ) < 1e-12 ) );
 CHECK( ! l0.back().is_relaxed() );
 // the y have the values of the owners, the t those of their parts, i.e.,
 // their link rows hold at 0, and the free s_0 is the residual of its row,
 // 0.5 + 4 - 2
 CHECK( ( y[ 0 ].get_value() == 0.5 ) && ( y[ 1 ].get_value() == 4 ) );
 for( const auto & l : { & l0 , & l1 } )
  for( auto & row : *l ) {
   auto lf = static_cast< LinearFunction * >( row.get_function() );
   lf->compute( true );
   CHECK( std::abs( lf->get_value() ) < 1e-12 );
   }
 CHECK( ( ! sl[ 0 ].is_fixed() ) &&
        ( std::abs( sl[ 0 ].get_value() - 2.5 ) < 1e-12 ) );
 // the Objective of the root has all its Variable, t, s and y in this
 // order, the t and the y at 0 and the s of level 2 at 1 / 2; scaled by 2,
 // so are those of the root and of the owners
 const auto ro = static_cast< const DQuadFunction * >(
            static_cast< FRealObjective * >( db.get_objective() )->
            get_function() );
 CHECK( ( ro->get_num_active_var() == 9 ) &&
        ( ro->get_active_var( 0 ) == & t[ 0 ] ) &&
        ( ro->get_active_var( 4 ) == & sl[ 0 ] ) &&
        ( ro->get_active_var( 7 ) == & y[ 0 ] ) &&
        ( ro->get_quadratic_coefficient( 4 ) == 0.5 ) &&
        ( ro->get_quadratic_coefficient( 0 ) == 0 ) &&
        ( ro->get_quadratic_coefficient( 7 ) == 0 ) );
 const double q0 = objective( * db.get_robot( 0 ) )->
                                               get_quadratic_coefficient( 0 );
 db.set_objective_scale( 2 );
 CHECK( ( ro->get_quadratic_coefficient( 4 ) == 1 ) &&
        ( ro->get_quadratic_coefficient( 0 ) == 0 ) &&
        ( objective( * db.get_robot( 0 ) )->get_quadratic_coefficient( 0 ) ==
          2 * q0 ) );
 db.set_objective_scale( 1 );
 CHECK( ro->get_quadratic_coefficient( 4 ) == 0.5 );
 for( Index p = 0 ; p < 4 ; ++p ) {
  Vec v , w , vc , wc;
  generate( central );
  central.set_x_values( { 0.3 , -1 , 2 , 0.5 , 4 } );
  CHECK( db.level_slacks( p , v , w ) == central.level_slacks( p , vc , wc ) );
  }

 // a change in the pattern: the side of a coupling row and the coefficients
 // of a part of it, by Modification
 s->get_Modification_list().clear();
 db.set_d( 1 , { 0 , 3 } );
 CHECK( cr[ 2 ].get_rhs() == 6 );
 Mat C1 = D.C[ 1 ];
 C1( 1 , 2 ) = 5;
 C1( 1 , 3 ) = 4;
 db.set_C( 1 , sparse( C1 ) );
 CHECK( row_is( * std::next( l1.begin() ) ,
                { { & x1[ 0 ] , 5 } , { & t[ 3 ] , -1 } } , - Inf_d , 0 ) );
 CHECK( row_is( cr[ 2 ] , { { & sl[ 2 ] , -1 } , { & y[ 0 ] , 8 } ,
                            { & t[ 2 ] , 2 } , { & t[ 3 ] , 2 } } ,
                - Inf_d , 6 ) );
 // and the coefficients of an equality one, on the y
 Mat A2 = D.A[ 2 ];
 A2( 0 , 4 ) = 3;
 db.set_A( 2 , sparse( A2 ) );
 CHECK( row_is( cr[ 0 ] , { { & sl[ 0 ] , -1 } , { & y[ 0 ] , 1 } ,
                            { & y[ 1 ] , 3 } } , 2 , 2 ) );
 CHECK( std::none_of( s->get_Modification_list().begin() ,
                      s->get_Modification_list().end() ,
                      []( const auto & m ) {
                       return( bool( std::dynamic_pointer_cast<
                                       const NBModification >( m ) ) ); } ) );
 // out of it: x_4, which has a y, in x_1 + x_2 <= 0
 s->get_Modification_list().clear();
 C1( 0 , 4 ) = 1;
 db.set_C( 1 , sparse( C1 ) );
 CHECK( ( ! s->get_Modification_list().empty() ) &&
        std::dynamic_pointer_cast< const NBModification >(
                                 s->get_Modification_list().front() ) );
 CHECK( db.get_robot( 0 )->get_link_rows().size() == 3 );
 // and so does a column with no y in an equality one
 s->get_Modification_list().clear();
 A2( 0 , 2 ) = 1;
 db.set_A( 2 , sparse( A2 ) );
 CHECK( ( ! s->get_Modification_list().empty() ) &&
        std::dynamic_pointer_cast< const NBModification >(
                                 s->get_Modification_list().front() ) );
 CHECK( db.get_static_variable_v< ColVariable >( "y" )->size() == 3 );
 db.unregister_Solvers( true );

 // the structure cannot change once the abstract representation is there
 HQPDistBlock dc;
 dc.load( central , 2 , { 0 , 0 , 1 , 1 , 0 } );
 dc.generate_abstract_variables();
 CHECK( throws< std::logic_error >( [ & ]() { dc.set_structure( strc ); } ) );

 std::ostringstream os;
 db.print( os );
 CHECK( os.str().rfind( "HQPDistBlock with 2 sub-Blocks and 3 coupling rows" ,
                        0 ) == 0 );
 delete strc;

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
/*------------------------- THE STAGE STRUCTURE ----------------------------*/
/*--------------------------------------------------------------------------*/
// a single integrator over 2 stages, columns u_0 , u_1 , s_1 , s_2 (s_0 = 0
// is not a column): level 0 the dynamics s_{k+1} = s_k + u_k, level 1 the
// limits |u_k| <= 1, level 2 the smoothness |u_1 - u_0| <= 0.5 (a row of
// stage 1 on u_0), level 3 the goal s_2 = 5, which the limits keep at 2
// (value 9/2), level 4 s_1 = 0, which the goal keeps at 1 (value 1/2)

static Data integrator_data( void )
{
 Data D;
 D.n = 4;
 D.eps = 1e-10;
 Mat A0( 2 , 4 ) , C1( 4 , 4 ) , C2( 2 , 4 ) , A3( 1 , 4 ) , A4( 1 , 4 );
 A0 << -1 , 0 , 1 , 0 , 0 , -1 , -1 , 1;
 C1 << 1 , 0 , 0 , 0 , -1 , 0 , 0 , 0 , 0 , 1 , 0 , 0 , 0 , -1 , 0 , 0;
 C2 << -1 , 1 , 0 , 0 , 1 , -1 , 0 , 0;
 A3 << 0 , 0 , 0 , 1;
 A4 << 0 , 0 , 1 , 0;
 D.A = { A0 , Mat( 0 , 4 ) , Mat( 0 , 4 ) , A3 , A4 };
 D.b = { { 0 , 0 } , {} , {} , { 5 } , { 0 } };
 D.C = { Mat( 0 , 4 ) , C1 , C2 , Mat( 0 , 4 ) , Mat( 0 , 4 ) };
 D.d = { {} , { 1 , 1 , 1 , 1 } , { 0.5 , 0.5 } , {} , {} };
 D.st.num_stages = 2;
 D.st.var_stage = { 0 , 1 , 1 , 2 };
 D.st.var_state = { 0 , 0 , 1 , 1 };
 return( D );
 }

/*--------------------------------------------------------------------------*/
// two integrators as above, columns 0 .. 3 and 4 .. 7, with the goals s_2
// = 5 and 4 at level 3, level 4 s_1^a - s_1^b = 1/2 (a row of stage 0
// coupling them) and level 5 s_2^a + s_2^b = 0 (one of stage 1 = N - 1)

static Data twin_data( void )
{
 Data D;
 D.n = 8;
 D.eps = 1e-10;
 const Data I = integrator_data();
 auto twice = [ & ]( const Mat & M ) {
  Mat T = Mat::Zero( 2 * M.rows() , 8 );
  T.topLeftCorner( M.rows() , 4 ) = M;
  T.bottomRightCorner( M.rows() , 4 ) = M;
  return( T );
  };
 Mat A3 = Mat::Zero( 2 , 8 ) , A4 = Mat::Zero( 1 , 8 ) ,
     A5 = Mat::Zero( 1 , 8 );
 A3( 0 , 3 ) = A3( 1 , 7 ) = 1;
 A4( 0 , 2 ) = 1;
 A4( 0 , 6 ) = -1;
 A5( 0 , 3 ) = A5( 0 , 7 ) = 1;
 D.A = { twice( I.A[ 0 ] ) , Mat( 0 , 8 ) , Mat( 0 , 8 ) , A3 , A4 , A5 };
 D.b = { { 0 , 0 , 0 , 0 } , {} , {} , { 5 , 4 } , { 0.5 } , { 0 } };
 D.C = { Mat( 0 , 8 ) , twice( I.C[ 1 ] ) , twice( I.C[ 2 ] ) ,
	 Mat( 0 , 8 ) , Mat( 0 , 8 ) , Mat( 0 , 8 ) };
 D.d = { {} , { 1 , 1 , 1 , 1 , 1 , 1 , 1 , 1 } ,
	 { 0.5 , 0.5 , 0.5 , 0.5 } , {} , {} , {} };
 D.st.num_stages = 2;
 D.st.var_stage = { 0 , 1 , 1 , 2 , 0 , 1 , 1 , 2 };
 D.st.var_state = { 0 , 0 , 1 , 1 , 0 , 0 , 1 , 1 };
 return( D );
 }

/*--------------------------------------------------------------------------*/
// one stage with the initial state as a column, s_0 , u_0 , s_1: level 0
// the dynamics s_1 = s_0 + u_0, level 1 s_0 = 3 (a row of stage 0 on x_0
// only), level 2 |u_0| <= 1, level 3 s_1 = 0, which the others keep at 2
// (value 2)

static Data initial_state_data( void )
{
 Data D;
 D.n = 3;
 D.eps = 1e-10;
 Mat A0( 1 , 3 ) , A1( 1 , 3 ) , C2( 2 , 3 ) , A3( 1 , 3 );
 A0 << -1 , -1 , 1;
 A1 << 1 , 0 , 0;
 C2 << 0 , 1 , 0 , 0 , -1 , 0;
 A3 << 0 , 0 , 1;
 D.A = { A0 , A1 , Mat( 0 , 3 ) , A3 };
 D.b = { { 0 } , { 3 } , {} , { 0 } };
 D.C = { Mat( 0 , 3 ) , Mat( 0 , 3 ) , C2 , Mat( 0 , 3 ) };
 D.d = { {} , {} , { 1 , 1 } , {} };
 D.st.num_stages = 1;
 D.st.var_stage = { 0 , 0 , 1 };
 D.st.var_state = { 1 , 0 , 1 };
 return( D );
 }

/*--------------------------------------------------------------------------*/
// the levels of a hierarchy solved one after the other by an HQPStageSolver
// each, as HQPSolver does with intProxCenter 1 and intRelaxLower 1; the
// Solvers are registered to the HQPBlock, so that they see its
// Modification, and kept from a run to the next one

struct Cascade
{
 HQPBlock & block;
 std::vector< HQPStageSolver * > s;
 long iter = 0;   // the iterations of the last run()
 int status = 0;  // the first status not kOK, kOK if none
 int warm = 1;    // intWarmStart of the Solvers
 int res = 0;     // intResUpdate of the Solvers
 int repair = 0;  // intWarmRepair of the Solvers
 int split = 0;   // intSplit of the Solvers
 std::vector< HQPStageSolver * > t;  // the twins of run_twin()

 explicit Cascade( HQPBlock & b , int w = 1 , int r = 0 , int k = 0 )
  : block( b ) , warm( w ) , res( r ) , repair( k ) { }

 ~Cascade() { block.unregister_Solvers( true ); }

 HQPStageSolver * make( int sp ) {
  auto x = dynamic_cast< HQPStageSolver * >(
    Solver::new_Solver( "HQPStageSolver" ) );
  x->set_Block( &block );
  x->set_par( HQPStageSolver::intWarmStart , warm );
  x->set_par( HQPStageSolver::intResUpdate , res );
  x->set_par( HQPStageSolver::intWarmRepair , repair );
  x->set_par( HQPStageSolver::intSplit , sp );
  block.register_Solver( x );
  return( x );
  }

 HQPStageSolver * solver( Index p ) {
  while( s.size() <= p )
   s.push_back( make( split ) );
  return( s[ p ] );
  }

 // a level solved by a twin with intSplit 0 and by the Solver from the
 // same point: the largest difference of their x, whether they are the
 // same bit by bit, whether the Solver split the recursion, the iterations
 struct Twin
 {
  double dx = 0;
  bool same = true;
  bool split = false;
  long ti = 0 , si = 0;
  };

 // as run(), each level solved first by its twin
 std::vector< double > run_twin( std::vector< Twin > & tw ) {
  generate( block );
  block.reset_levels( true );
  block.set_center( {} );
  iter = 0;
  status = Solver::kOK;
  tw.clear();
  std::vector< double > val;
  for( Index p = 0 ; p < block.get_num_levels() ; ++p ) {
   while( t.size() <= p )
    t.push_back( make( 0 ) );
   Twin w;
   Vec xs , x0 , xv;
   block.get_x_values( xs );
   const int s0 = t[ p ]->compute();
   w.ti = t[ p ]->get_elapsed_iterations();
   t[ p ]->get_var_solution();
   block.get_x_values( x0 );
   block.set_x_values( xs );
   auto x = solver( p );
   const int st = x->compute();
   w.si = x->get_elapsed_iterations();
   w.split = x->was_split();
   iter += w.si;
   for( int r : { s0 , st } )
    if( ( r != Solver::kOK ) && ( status == Solver::kOK ) )
     status = r;
   x->get_var_solution();
   block.get_x_values( xv );
   for( Index j = 0 ; j < xv.size() ; ++j )
    w.dx = std::max( w.dx , std::abs( xv[ j ] - x0[ j ] ) );
   w.same = ! std::memcmp( xv.data() , x0.data() ,
			   sizeof( double ) * xv.size() );
   tw.push_back( w );
   Vec v , ws;
   val.push_back( block.level_slacks( p , v , ws ) );
   if( p + 1 < block.get_num_levels() ) {
    block.set_center( xv );
    block.next_level();
    }
   }
  return( val );
  }

 // the value of each level
 std::vector< double > run( void ) {
  generate( block );
  block.reset_levels( true );
  block.set_center( {} );
  iter = 0;
  status = Solver::kOK;
  std::vector< double > val;
  for( Index p = 0 ; p < block.get_num_levels() ; ++p ) {
   auto x = solver( p );
   const int st = x->compute();
   iter += x->get_elapsed_iterations();
   if( ( st != Solver::kOK ) && ( status == Solver::kOK ) )
    status = st;
   x->get_var_solution();
   Vec xv , v , w;
   block.get_x_values( xv );
   val.push_back( block.level_slacks( p , v , w ) );
   if( p + 1 < block.get_num_levels() ) {
    block.set_center( xv );
    block.next_level();
    }
   }
  return( val );
  }
 };

/*--------------------------------------------------------------------------*/
// the values of the levels are the expected ones, to tol

static bool values_are( const std::vector< double > & val ,
			const std::vector< double > & exp , double tol )
{
 if( val.size() != exp.size() )
  return( false );
 for( Index p = 0 ; p < val.size() ; ++p )
  if( std::abs( val[ p ] - exp[ p ] ) > tol * std::max( 1.0 , exp[ p ] ) ) {
   std::cout << "  level " << p << " value " << val[ p ] << " instead of "
	     << exp[ p ] << std::endl;
   return( false );
   }
 return( true );
 }

/*--------------------------------------------------------------------------*/
// the values of the levels against those at the solution that a file
// carries, computed by another code and possibly suboptimal: as
// values_are() up to the first level where they differ, which must be lower,
// i.e., lexicographically better than the file; better counts those

static bool values_not_worse( const std::vector< double > & val ,
			      const std::vector< double > & exp , double tol ,
			      int & better )
{
 if( val.size() != exp.size() )
  return( false );
 for( Index p = 0 ; p < val.size() ; ++p )
  if( std::abs( val[ p ] - exp[ p ] ) > tol * std::max( 1.0 , exp[ p ] ) ) {
   const bool ok = val[ p ] < exp[ p ];
   std::cout << "  level " << p << " value " << val[ p ]
	     << ( ok ? " below " : " instead of " ) << exp[ p ]
	     << ( ok ? " of the file, lexicographically better" : "" )
	     << std::endl;
   if( ok )
    ++better;
   return( ok );
   }
 return( true );
 }

/*--------------------------------------------------------------------------*/

static void test_stage_data( void )
{
 std::cout << "the stage structure of HQPBlock" << std::endl;
 const int e0 = errors;

 // the getters
 HQPBlock block;
 load( block , integrator_data() );
 CHECK( block.get_num_stages() == 2 );
 CHECK( block.get_var_stage() == std::vector< Index >( { 0 , 1 , 1 , 2 } ) );
 CHECK( block.get_var_state() == std::vector< Index >( { 0 , 0 , 1 , 1 } ) );
 CHECK( block.get_eq_stage().empty() && block.get_ineq_stage().empty() );
 CHECK( block.get_dynamics_level() == 0 );

 // the subsystems of the dynamics: one for the integrator, two for the
 // twins, whose rows of levels 4 and 5 couple them
 {
  auto sb = block.get_subsystems();
  CHECK( ( sb.num == 1 ) && ( sb.col == std::vector< Index >( 4 , 0 ) ) );
  HQPBlock tw;
  load( tw , twin_data() );
  sb = tw.get_subsystems();
  const Index I = Inf< Index >();
  CHECK( sb.num == 2 );
  CHECK( sb.col == std::vector< Index >( { 0 , 0 , 0 , 0 , 1 , 1 , 1 , 1 } ) );
  CHECK( sb.eq_owner ==
	 std::vector< Index >( { 0 , 0 , 1 , 1 , 0 , 1 , I , I } ) );
  CHECK( sb.ineq_owner == std::vector< Index >( { 0 , 0 , 0 , 0 , 1 , 1 ,
						  1 , 1 , 0 , 0 , 1 , 1 } ) );
  HQPBlock nb;
  load( nb , edge_data() );
  sb = nb.get_subsystems();
  CHECK( sb.num == nb.get_num_var() );
  }

 // no stage structure: an HQPBlock as before
 load( block , edge_data() );
 CHECK( block.get_num_stages() == 0 );
 CHECK( block.get_var_stage().empty() && block.get_var_state().empty() );

 // the errors of load()
 auto bad = []( const std::function< void( Data & ) > & change ) {
  Data D = integrator_data();
  change( D );
  HQPBlock b;
  return( throws< std::invalid_argument >( [ & ]() { load( b , D ); } ) );
  };
 CHECK( bad( []( Data & D ) { D.st.var_stage.pop_back(); } ) );
 CHECK( bad( []( Data & D ) { D.st.var_state.push_back( 0 ); } ) );
 CHECK( bad( []( Data & D ) { D.st.var_state[ 0 ] = 2; } ) );
 // an input of stage N, a state beyond N
 CHECK( bad( []( Data & D ) { D.st.var_stage[ 1 ] = 2; } ) );
 CHECK( bad( []( Data & D ) { D.st.var_stage[ 3 ] = 3; } ) );
 CHECK( bad( []( Data & D ) { D.st.eq_stage = { 0 , 0 }; } ) );
 CHECK( bad( []( Data & D ) { D.st.ineq_stage.assign( 6 , 2 ); } ) );
 CHECK( bad( []( Data & D ) { D.st.dynamics_level = 5; } ) );
 CHECK( bad( []( Data & D ) { D.st.num_stages = 0; } ) );
 CHECK( bad( []( Data & D ) {
  D.st = HQPBlock::StageData();
  D.st.dynamics_level = 1;
  } ) );
 CHECK( ! bad( []( Data & D ) { D.st.eq_stage = { 0 , 1 , 1 , 0 }; } ) );

 // the netCDF format: what is written, and the round trip
 const auto file =
   ( std::filesystem::temp_directory_path() / "HQPBlock_unit_test_stages.nc4" )
     .string();
 for( int given = 0 ; given < 2 ; ++given ) {
  Data D = integrator_data();
  if( given ) {
   D.st.eq_stage = { 0 , 1 , 1 , 0 };
   D.st.ineq_stage = { 0 , 0 , 1 , 1 , 1 , 1 };
   D.st.dynamics_level = 0;
   }
  load( block , D );
  block.serialize( file , eBlockFile );
  {
   netCDF::NcFile f( file , netCDF::NcFile::read );
   auto g = block_group( f );
   CHECK( g.getDim( "NumStages" ).getSize() == 2 );
   CHECK( ! g.getVar( "VarStage" ).isNull() );
   CHECK( ! g.getVar( "VarState" ).isNull() );
   CHECK( ! g.getVar( "DynamicsLevel" ).isNull() );
   CHECK( g.getVar( "EqStage" ).isNull() != bool( given ) );
   CHECK( g.getVar( "IneqStage" ).isNull() != bool( given ) );
   }
  auto back = dynamic_cast< HQPBlock * >( Block::deserialize( file ) );
  CHECK( back );
  if( back ) {
   CHECK( back->get_num_stages() == 2 );
   CHECK( back->get_var_stage() == block.get_var_stage() );
   CHECK( back->get_var_state() == block.get_var_state() );
   CHECK( back->get_eq_stage() == block.get_eq_stage() );
   CHECK( back->get_ineq_stage() == block.get_ineq_stage() );
   CHECK( back->get_dynamics_level() == 0 );
   delete back;
   }
  }

 // a file without stage data has none of these variables
 load( block , edge_data() );
 block.serialize( file , eBlockFile );
 {
  netCDF::NcFile f( file , netCDF::NcFile::read );
  auto g = block_group( f );
  CHECK( g.getDim( "NumStages" ).isNull() );
  CHECK( g.getVar( "VarStage" ).isNull() );
  CHECK( g.getVar( "DynamicsLevel" ).isNull() );
  }

 // VarState missing, or a wrong DynamicsLevel, is refused
 load( block , integrator_data() );
 block.serialize( file , eBlockFile );
 {
  netCDF::NcFile f( file , netCDF::NcFile::write );
  auto g = block_group( f );
  g.getVar( "DynamicsLevel" ).putVar( std::vector< size_t >() , 7u );
  }
 {
  netCDF::NcFile f( file , netCDF::NcFile::read );
  auto g = block_group( f );
  HQPBlock b;
  CHECK( throws< std::invalid_argument >( [ & ]() { b.deserialize( g ); } ) );
  }
 std::filesystem::remove( file );

 // print()
 std::ostringstream s0 , s1;
 block.print( s0 );
 block.print( s1 , 1 );
 CHECK( s0.str().find( " 2 stages, the dynamics at level 0\n" ) !=
	std::string::npos );
 CHECK( s1.str().find( "  stage of each column (s state, u input): u0 u1 "
		       "s1 s2\n" ) != std::string::npos );

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
/*---------------------- THE RECURSION OF StageEQP -------------------------*/
/*--------------------------------------------------------------------------*/

using EVec = Eigen::VectorXd;
using EQP = HQPStageSolver::StageEQP;

// the kinds of dependent rows of a random StageEQP
enum Dependent {
 kNone = 0 ,
 kInStage = 1 ,
 kThroughDynamics = 2 ,
 kInconsistent = 4
 };

/*--------------------------------------------------------------------------*/
// a random StageEQP with nx[ k ] states and nu[ k ] inputs at stage k,
// mrow[ k ] rows (k = 0 .. N, mrow[ N ] those on x_N), ntask task rows per
// stage in the cost and the regularization eps; the rows hold at a random
// trajectory (in xo and uo if given), unless kInconsistent, which moves one
// dependent row; the
// coefficients of the rows on x are multiplied by gs, so that the inputs
// they fix do not make the closed loop unstable

static EQP random_eqp( unsigned seed , const std::vector< Index > & nx ,
		       const std::vector< Index > & nu ,
		       const std::vector< Index > & mrow , Index ntask ,
		       double eps , int dep , double gs = 1 ,
		       std::vector< Eigen::VectorXd > * xo = nullptr ,
		       std::vector< Eigen::VectorXd > * uo = nullptr )
{
 std::mt19937 g( seed );
 std::normal_distribution< double > nd( 0 , 1 );
 auto rnd = [ & ]( Index r , Index c ) {
  Mat M( r , c );
  for( Index i = 0 ; i < r ; ++i )
   for( Index j = 0 ; j < c ; ++j )
    M( i , j ) = nd( g );
  return( M );
  };

 const Index N = nu.size();
 EQP e;
 e.resize( N );
 std::vector< EVec > xb( N + 1 ) , ub( N );
 xb[ 0 ] = rnd( nx[ 0 ] , 1 );
 for( Index k = 0 ; k < N ; ++k ) {
  e.A[ k ] =
    Mat::Identity( nx[ k + 1 ] , nx[ k ] ) + 0.05 * rnd( nx[ k + 1 ] ,
							 nx[ k ] );
  e.B[ k ] = rnd( nx[ k + 1 ] , nu[ k ] );
  e.c[ k ] = 0.1 * rnd( nx[ k + 1 ] , 1 );
  ub[ k ] = rnd( nu[ k ] , 1 );
  xb[ k + 1 ] = e.A[ k ] * xb[ k ] + e.B[ k ] * ub[ k ] + e.c[ k ];
  }
 for( Index k = 0 ; k <= N ; ++k ) {
  const Index m = ( k < N ) ? nu[ k ] : 0;
  const Mat T = rnd( ntask , nx[ k ] + m );
  const EVec t = rnd( ntask , 1 );
  const Mat Hs =
    T.transpose() * T + eps * Mat::Identity( nx[ k ] + m , nx[ k ] + m );
  const EVec hs = -T.transpose() * t;
  e.Q[ k ] = Hs.topLeftCorner( nx[ k ] , nx[ k ] );
  e.q[ k ] = hs.head( nx[ k ] );
  if( k < N ) {
   e.R[ k ] = Hs.bottomRightCorner( m , m );
   e.S[ k ] = Hs.bottomLeftCorner( m , nx[ k ] );
   e.r[ k ] = hs.tail( m );
   }
  e.G[ k ] = gs * rnd( mrow[ k ] , nx[ k ] );
  e.H[ k ] = rnd( mrow[ k ] , m );
  if( ( dep & kInStage ) && ( mrow[ k ] >= 2 ) ) {
   // a combination of the first two rows
   const Index r = e.G[ k ].rows();
   e.G[ k ].conservativeResize( r + 1 , Eigen::NoChange );
   e.H[ k ].conservativeResize( r + 1 , Eigen::NoChange );
   e.G[ k ].row( r ) = e.G[ k ].row( 0 ) + 2 * e.G[ k ].row( 1 );
   e.H[ k ].row( r ) = e.H[ k ].row( 0 ) + 2 * e.H[ k ].row( 1 );
   }
  e.g[ k ] = e.G[ k ] * xb[ k ];
  if( k < N )
   e.g[ k ] += e.H[ k ] * ub[ k ];
  }
 if( dep & kThroughDynamics )
  // a row of stage k + 1 on x_{k+1} only, written also at stage k
  for( Index k = 0 ; k + 1 < N ; k += 2 ) {
   if( ! nx[ k + 1 ] )
    continue;
   const Mat a = rnd( 1 , nx[ k + 1 ] );
   auto add = [ & ]( Index s , const Mat & Gr , const Mat & Hr , double v ) {
    const Index r = e.G[ s ].rows();
    e.G[ s ].conservativeResize( r + 1 , Eigen::NoChange );
    e.H[ s ].conservativeResize( r + 1 , Eigen::NoChange );
    e.g[ s ].conservativeResize( r + 1 );
    e.G[ s ].row( r ) = Gr;
    e.H[ s ].row( r ) = Hr;
    e.g[ s ]( r ) = v;
    };
   add( k + 1 , a , Mat::Zero( 1 , nu[ k + 1 ] ) , ( a * xb[ k + 1 ] )( 0 ) );
   add( k , a * e.A[ k ] , a * e.B[ k ] ,
	( a * ( xb[ k + 1 ] - e.c[ k ] ) )( 0 ) );
   }
 if( dep & kInconsistent )
  for( Index k = 0 ; k <= N ; ++k )
   if( e.g[ k ].size() > mrow[ k ] ) {
    e.g[ k ]( e.g[ k ].size() - 1 ) += 1e-3;
    break;
    }
 // the rows of x_N have no input
 e.H[ N ].resize( e.G[ N ].rows() , 0 );
 if( xo )
  *xo = xb;
 if( uo )
  *uo = ub;
 return( e );
 }

/*--------------------------------------------------------------------------*/
// the KKT system of the whole horizon, z = ( x_0 , u_0 , x_1 , ... , x_N ),
// solved by a complete orthogonal decomposition (dependent rows allowed);
// returns the trajectory

static void dense_kkt( const EQP & e , std::vector< EVec > & x ,
		       std::vector< EVec > & u )
{
 const Index N = e.num_stages();
 std::vector< Index > xi( N + 1 ) , ui( N );
 Index nz = 0 , m = 0;
 for( Index k = 0 ; k <= N ; ++k ) {
  xi[ k ] = nz;
  nz += e.Q[ k ].rows();
  if( k < N ) {
   ui[ k ] = nz;
   nz += e.R[ k ].rows();
   m += e.A[ k ].rows();
   }
  m += e.G[ k ].rows();
  }
 Mat K = Mat::Zero( nz + m , nz + m );
 EVec rhs = EVec::Zero( nz + m );
 Index row = nz;
 for( Index k = 0 ; k <= N ; ++k ) {
  const Index nx = e.Q[ k ].rows();
  K.block( xi[ k ] , xi[ k ] , nx , nx ) = e.Q[ k ];
  rhs.segment( xi[ k ] , nx ) = -e.q[ k ];
  auto put = [ & ]( Index r , Index c , const Mat & M ) {
   K.block( r , c , M.rows() , M.cols() ) = M;
   K.block( c , r , M.cols() , M.rows() ) = M.transpose();
   };
  if( k < N ) {
   const Index n_u = e.R[ k ].rows();
   K.block( ui[ k ] , ui[ k ] , n_u , n_u ) = e.R[ k ];
   K.block( ui[ k ] , xi[ k ] , n_u , nx ) = e.S[ k ];
   K.block( xi[ k ] , ui[ k ] , nx , n_u ) = e.S[ k ].transpose();
   rhs.segment( ui[ k ] , n_u ) = -e.r[ k ];
   const Index nd = e.A[ k ].rows();
   put( row , xi[ k + 1 ] , -Mat::Identity( nd , nd ) );
   put( row , xi[ k ] , e.A[ k ] );
   put( row , ui[ k ] , e.B[ k ] );
   rhs.segment( row , nd ) = -e.c[ k ];
   row += nd;
   }
  const Index mg = e.G[ k ].rows();
  if( mg ) {
   put( row , xi[ k ] , e.G[ k ] );
   if( k < N )
    put( row , ui[ k ] , e.H[ k ] );
   rhs.segment( row , mg ) = e.g[ k ];
   row += mg;
   }
  }
 const EVec sol =
   Eigen::CompleteOrthogonalDecomposition< Mat >( K ).solve( rhs );
 x.assign( N + 1 , EVec() );
 u.assign( N , EVec() );
 for( Index k = 0 ; k <= N ; ++k ) {
  x[ k ] = sol.segment( xi[ k ] , e.Q[ k ].rows() );
  if( k < N )
   u[ k ] = sol.segment( ui[ k ] , e.R[ k ].rows() );
  }
 }

/*--------------------------------------------------------------------------*/
// the objective of e at a trajectory

static double eqp_value( const EQP & e , const std::vector< EVec > & x ,
			 const std::vector< EVec > & u )
{
 const Index N = e.num_stages();
 double v = 0;
 for( Index k = 0 ; k <= N ; ++k ) {
  v += 0.5 * x[ k ].dot( e.Q[ k ] * x[ k ] ) + e.q[ k ].dot( x[ k ] );
  if( k < N )
   v += u[ k ].dot( e.S[ k ] * x[ k ] ) +
	0.5 * u[ k ].dot( e.R[ k ] * u[ k ] ) + e.r[ k ].dot( u[ k ] );
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/
// the largest residual of the dynamics and of the rows at the solution of e

static double eqp_residual( const EQP & e )
{
 const Index N = e.num_stages();
 double r = 0;
 for( Index k = 0 ; k <= N ; ++k ) {
  EVec g = e.G[ k ] * e.x[ k ] - e.g[ k ];
  if( k < N ) {
   g += e.H[ k ] * e.u[ k ];
   r = std::max(
     r ,
       ( e.A[ k ] * e.x[ k ] + e.B[ k ] * e.u[ k ] + e.c[ k ] - e.x[ k + 1 ] )
	  .lpNorm< Eigen::Infinity >() );
   }
  if( g.size() )
   r = std::max( r , g.lpNorm< Eigen::Infinity >() );
  }
 return( r );
 }

/*--------------------------------------------------------------------------*/
// the largest residual of the stationarity conditions with the multipliers
// of e: the costates backward from lambda_N, the conditions on each u_k and
// on the free x_0

static double eqp_stationarity( const EQP & e )
{
 const Index N = e.num_stages();
 EVec lam = e.Q[ N ] * e.x[ N ] + e.q[ N ] + e.G[ N ].transpose() * e.mu[ N ];
 double r = 0;
 for( Index k = N ; k-- > 0 ; ) {
  const EVec gu = e.R[ k ] * e.u[ k ] + e.S[ k ] * e.x[ k ] + e.r[ k ] +
		  e.B[ k ].transpose() * lam +
		  e.H[ k ].transpose() * e.mu[ k ];
  if( gu.size() )
   r = std::max( r , gu.lpNorm< Eigen::Infinity >() );
  lam = e.Q[ k ] * e.x[ k ] + e.S[ k ].transpose() * e.u[ k ] + e.q[ k ] +
	e.A[ k ].transpose() * lam + e.G[ k ].transpose() * e.mu[ k ];
  }
 if( lam.size() )
  r = std::max( r , lam.lpNorm< Eigen::Infinity >() );
 return( r );
 }

/*--------------------------------------------------------------------------*/
// the recursion against the dense KKT system on a random StageEQP: the same
// trajectory (to xtol, relative), objective, rows satisfied and multipliers
// satisfying the stationarity conditions (to the same); kInconsistent must
// be reported

static void eqp_case( const std::string & name , unsigned seed ,
		      const std::vector< Index > & nx ,
		      const std::vector< Index > & nu ,
		      const std::vector< Index > & mrow , Index ntask ,
		      double eps , int dep , double xtol = 1e-7 ,
		      double gs = 1 )
{
 const int e0 = errors;
 EQP e = random_eqp( seed , nx , nu , mrow , ntask , eps , dep , gs );
 const double incons = e.solve( 0 );
 if( dep & kInconsistent ) {
  CHECK( incons > 1e-5 );
  std::cout << " recursion, " << name << ": inconsistency " << incons
	    << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
  return;
  }

 std::vector< EVec > xk , uk;
 dense_kkt( e , xk , uk );
 double dx = 0 , sc = 1;
 for( Index k = 0 ; k < xk.size() ; ++k ) {
  if( xk[ k ].size() ) {
   dx = std::max( dx , ( e.x[ k ] - xk[ k ] ).lpNorm< Eigen::Infinity >() );
   sc = std::max( sc , xk[ k ].lpNorm< Eigen::Infinity >() );
   }
  if( ( k < uk.size() ) && uk[ k ].size() ) {
   dx = std::max( dx , ( e.u[ k ] - uk[ k ] ).lpNorm< Eigen::Infinity >() );
   sc = std::max( sc , uk[ k ].lpNorm< Eigen::Infinity >() );
   }
  }
 const double fr = eqp_value( e , e.x , e.u ) , fk = eqp_value( e , xk , uk );
 const double res = eqp_residual( e ) , sta = eqp_stationarity( e );
 CHECK( incons < 1e-9 );
 CHECK( dx <= xtol * sc );
 CHECK( std::abs( fr - fk ) <= 1e-9 * std::max( 1.0 , std::abs( fk ) ) );
 CHECK( res <= 1e-9 * sc );
 CHECK( sta <= xtol * sc );
 if( dep & ( kInStage | kThroughDynamics ) )
  CHECK( e.dropped > 0 );
 std::cout << " recursion, " << name << ": |x - KKT| " << dx << ", objective "
	   << fr << " vs " << fk << ", rows " << res << ", stationarity "
	   << sta << ", dropped " << e.dropped << ", to go " << e.to_go
	   << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/

static void test_recursion( void )
{
 std::cout << "the Riccati recursion of HQPStageSolver::StageEQP" << std::endl;
 auto rep = []( Index n , Index v ) {
  return( std::vector< Index >( n , v ) );
  };

 // the size of one robot of the radial scenario, 0 to 2 rows per stage
 std::vector< Index > m10( 11 );
 for( Index k = 0 ; k <= 10 ; ++k )
  m10[ k ] = k % 3;
 eqp_case( "one robot" , 1 , rep( 11 , 4 ) , rep( 10 , 2 ) , m10 , 2 , 1e-6 ,
	   kNone );

 // more rows than inputs: constraints-to-go at every stage
 eqp_case( "more rows than inputs" , 2 , rep( 9 , 4 ) , rep( 8 , 2 ) ,
	   { 3 , 0 , 3 , 1 , 3 , 0 , 3 , 0 , 1 } , 2 , 1e-6 , kNone );

 // as many rows as inputs: no freedom left in u
 eqp_case( "inputs fixed by the rows" , 3 , rep( 7 , 3 ) , rep( 6 , 2 ) ,
	   { 2 , 2 , 2 , 2 , 2 , 2 , 0 } , 1 , 1e-6 , kNone , 1e-7 , 0.1 );

 // dependent rows in a stage, and through the dynamics
 eqp_case( "dependent rows in a stage" , 4 , rep( 9 , 4 ) , rep( 8 , 2 ) ,
	   { 2 , 3 , 0 , 2 , 2 , 3 , 0 , 2 , 0 } , 2 , 1e-6 , kInStage );
 eqp_case( "rows dependent through the dynamics" , 5 , rep( 9 , 4 ) ,
	   rep( 8 , 2 ) ,
	   { 1 , 0 , 1 , 0 , 1 , 0 , 1 , 0 , 0 } , 2 , 1e-6 ,
      kThroughDynamics );
 eqp_case( "both" , 6 , rep( 9 , 4 ) , rep( 8 , 2 ) , { 2 , 2 , 2 , 2 , 2 , 2 ,
	   2 , 2 , 0 } ,
	   2 , 1e-6 , kInStage | kThroughDynamics );

 // rows on x_N, a free x_0 constrained by the rows of stage 0
 eqp_case( "rows on x_0 and x_N" , 7 , rep( 6 , 3 ) , rep( 5 , 1 ) ,
	   { 2 , 1 , 0 , 1 , 0 , 2 } , 1 , 1e-6 , kNone );

 // x_0 of size 0, as with no initial state among the columns, and sizes
 // that change along the stages
 eqp_case( "x_0 of size 0" , 8 , { 0 , 2 , 3 , 3 , 4 , 2 } , { 2 , 1 , 2 , 3 ,
	   1 } ,
	   { 1 , 0 , 2 , 1 , 3 , 1 } , 1 , 1e-6 , kNone );

 // a single stage, and stages with no input
 eqp_case( "one stage" , 9 , { 3 , 3 } , { 2 } , { 1 , 1 } , 2 , 1e-6 ,
	   kNone );
 eqp_case( "stages with no input" , 10 , rep( 5 , 2 ) , { 1 , 0 , 2 , 0 } ,
	   { 1 , 1 , 0 , 1 , 0 } , 2 , 1e-6 , kNone );

 // the size of the 8 robots of the radial scenario
 std::vector< Index > m8( 11 );
 for( Index k = 0 ; k <= 10 ; ++k )
  m8[ k ] = ( 5 * k ) % 17;
 m8[ 10 ] = 3;
 eqp_case( "eight robots" , 11 , rep( 11 , 32 ) , rep( 10 , 16 ) , m8 , 16 ,
	   1e-6 ,
	   kNone , 1e-3 );

 // a dependent row that is not consistent
 eqp_case( "an inconsistent row" , 12 , rep( 5 , 3 ) , rep( 4 , 2 ) ,
	   { 2 , 2 , 2 , 2 , 0 } , 1 , 1e-6 , kInStage | kInconsistent );

 // no regularization and one task row: Z singular, the minimum-norm step
 {
  const int e0 = errors;
  EQP e =
    random_eqp( 13 , rep( 5 , 3 ) , rep( 4 , 3 ) , { 1 , 0 , 1 , 0 , 0 } , 1 ,
		0 , kNone );
  e.solve( 0 );
  std::vector< EVec > xk , uk;
  dense_kkt( e , xk , uk );
  const double fr = eqp_value( e , e.x , e.u ) , fk = eqp_value( e , xk , uk );
  CHECK( eqp_residual( e ) <= 1e-8 );
  CHECK( fr <= fk + 1e-8 * std::max( 1.0 , std::abs( fk ) ) );
  std::cout << " recursion, no regularization: objective " << fr << " vs "
	    << fk << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
// the data of e in a new StageEQP

static EQP eqp_data( const EQP & e )
{
 EQP f;
 f.resize( e.num_stages() );
 f.A = e.A;
 f.B = e.B;
 f.c = e.c;
 f.Q = e.Q;
 f.S = e.S;
 f.R = e.R;
 f.q = e.q;
 f.r = e.r;
 f.G = e.G;
 f.H = e.H;
 f.g = e.g;
 return( f );
 }

/*--------------------------------------------------------------------------*/
// the vectors of a and b are the same, bit by bit

static bool same_bits( const std::vector< EVec > & a ,
		       const std::vector< EVec > & b )
{
 if( a.size() != b.size() )
  return( false );
 for( Index k = 0 ; k < a.size() ; ++k )
  if( ( a[ k ].size() != b[ k ].size() ) ||
      ( a[ k ].size() &&
	std::memcmp( a[ k ].data() , b[ k ].data() ,
		     sizeof( double ) * a[ k ].size() ) ) )
   return( false );
 return( true );
 }

/*--------------------------------------------------------------------------*/
// the largest difference of the vectors of a and b, and the largest
// absolute value in b

static double max_diff( const std::vector< EVec > & a ,
			const std::vector< EVec > & b , double & sc )
{
 double d = 0;
 for( Index k = 0 ; k < b.size() ; ++k )
  if( b[ k ].size() ) {
   d = std::max( d , ( a[ k ] - b[ k ] ).lpNorm< Eigen::Infinity >() );
   sc = std::max( sc , b[ k ].lpNorm< Eigen::Infinity >() );
   }
 return( d );
 }

/*--------------------------------------------------------------------------*/
// nb random StageEQP over N stages side by side, the components of each
// x_k and u_k and the rows of each stage shuffled, with 1 or 2 rows and a
// task coupling all of them at each stage up to Kc (none if Kc < 0), which
// hold at the trajectory; the group of each component in gx and gu

struct SplitEQP
{
 EQP e;
 std::vector< std::vector< Index > > gx , gu;
 };

static SplitEQP split_eqp( unsigned seed , Index nb , Index N , int Kc ,
			   int dep )
{
 std::mt19937 g( seed );
 std::normal_distribution< double > nd( 0 , 1 );
 auto shuffled = [ & ]( Index n ) {
  std::vector< Index > p( n );
  for( Index i = 0 ; i < n ; ++i )
   p[ i ] = i;
  std::shuffle( p.begin() , p.end() , g );
  return( p );
  };

 // the parts, and where each of their components goes
 std::vector< EQP > part;
 std::vector< std::vector< EVec > > xb( nb ) , ub( nb );
 std::vector< std::vector< Index > > ox( nb ) , ou( nb );
 std::vector< Index > nx( N + 1 , 0 ) , nu( N , 0 ) , nr( N + 1 , 0 );
 for( Index b = 0 ; b < nb ; ++b ) {
  // the states of a part keep their size, as those of a robot, but x_0
  // may have none: a state that changes its size makes rows on it at a
  // stage almost dependent at the earlier ones, through the A_k, and the
  // problem ill-conditioned
  std::vector< Index > px( N + 1 ) , pu( N ) , pm( N + 1 );
  const Index ns = 1 + g() % 4;
  for( Index k = 0 ; k <= N ; ++k ) {
   px[ k ] = ( k || ( g() % 3 ) ) ? ns : 0;
   pm[ k ] = g() % 3;
   if( k < N )
    pu[ k ] = g() % 3;
   }
  if( ( b == 0 ) && ( dep & kInStage ) )
   pm[ 1 ] = 2;  // a dependent row there
  const int db = ( b == 0 ) ? dep : ( dep & ~kInconsistent );
  part.push_back( random_eqp( g() , px , pu , pm , 1 + g() % 2 , 1e-4 , db ,
			      1 , &xb[ b ] , &ub[ b ] ) );
  ox[ b ].resize( N + 1 );
  ou[ b ].resize( N );
  for( Index k = 0 ; k <= N ; ++k ) {
   ox[ b ][ k ] = nx[ k ];
   nx[ k ] += px[ k ];
   nr[ k ] += part[ b ].G[ k ].rows();
   if( k < N ) {
    ou[ b ][ k ] = nu[ k ];
    nu[ k ] += pu[ k ];
    }
   }
  }
 std::vector< std::vector< Index > > sx( N + 1 ) , su( N ) , sr( N + 1 );
 for( Index k = 0 ; k <= N ; ++k ) {
  sx[ k ] = shuffled( nx[ k ] );
  sr[ k ] = shuffled( nr[ k ] );
  if( k < N )
   su[ k ] = shuffled( nu[ k ] );
  }

 SplitEQP sp;
 EQP & e = sp.e;
 e.resize( N );
 sp.gx.resize( N + 1 );
 sp.gu.resize( N );
 std::vector< EVec > X( N + 1 ) , U( N );
 for( Index k = 0 ; k <= N ; ++k ) {
  const Index m = k < N ? nu[ k ] : 0;
  e.Q[ k ] = Mat::Zero( nx[ k ] , nx[ k ] );
  e.q[ k ] = EVec::Zero( nx[ k ] );
  e.G[ k ] = Mat::Zero( nr[ k ] , nx[ k ] );
  e.H[ k ] = Mat::Zero( nr[ k ] , m );
  e.g[ k ] = EVec::Zero( nr[ k ] );
  X[ k ] = EVec::Zero( nx[ k ] );
  sp.gx[ k ].resize( nx[ k ] );
  if( k < N ) {
   e.A[ k ] = Mat::Zero( nx[ k + 1 ] , nx[ k ] );
   e.B[ k ] = Mat::Zero( nx[ k + 1 ] , m );
   e.c[ k ] = EVec::Zero( nx[ k + 1 ] );
   e.S[ k ] = Mat::Zero( m , nx[ k ] );
   e.R[ k ] = Mat::Zero( m , m );
   e.r[ k ] = EVec::Zero( m );
   U[ k ] = EVec::Zero( m );
   sp.gu[ k ].resize( m );
   }
  Index r0 = 0;
  for( Index b = 0 ; b < nb ; ++b ) {
   const EQP & f = part[ b ];
   auto ix = [ & ]( Index kk , Index i ) { return( sx[ kk ][ ox[ b ][ kk ] +
						      i ] ); };
   auto iu = [ & ]( Index i ) { return( su[ k ][ ou[ b ][ k ] + i ] ); };
   const Index fx = f.Q[ k ].rows() , fu = k < N ? f.R[ k ].rows() : 0;
   for( Index i = 0 ; i < fx ; ++i ) {
    sp.gx[ k ][ ix( k , i ) ] = b;
    X[ k ]( ix( k , i ) ) = xb[ b ][ k ]( i );
    e.q[ k ]( ix( k , i ) ) = f.q[ k ]( i );
    for( Index j = 0 ; j < fx ; ++j )
     e.Q[ k ]( ix( k , i ) , ix( k , j ) ) = f.Q[ k ]( i , j );
    }
   for( Index h = 0 ; h < Index( f.G[ k ].rows() ) ; ++h ) {
    const Index rr = sr[ k ][ r0 + h ];
    e.g[ k ]( rr ) = f.g[ k ]( h );
    for( Index i = 0 ; i < fx ; ++i )
     e.G[ k ]( rr , ix( k , i ) ) = f.G[ k ]( h , i );
    for( Index i = 0 ; i < fu ; ++i )
     e.H[ k ]( rr , iu( i ) ) = f.H[ k ]( h , i );
    }
   r0 += f.G[ k ].rows();
   if( k == N )
    continue;
   const Index f1 = f.A[ k ].rows();
   for( Index i = 0 ; i < fu ; ++i ) {
    sp.gu[ k ][ iu( i ) ] = b;
    U[ k ]( iu( i ) ) = ub[ b ][ k ]( i );
    e.r[ k ]( iu( i ) ) = f.r[ k ]( i );
    for( Index j = 0 ; j < fu ; ++j )
     e.R[ k ]( iu( i ) , iu( j ) ) = f.R[ k ]( i , j );
    for( Index j = 0 ; j < fx ; ++j )
     e.S[ k ]( iu( i ) , ix( k , j ) ) = f.S[ k ]( i , j );
    }
   for( Index i = 0 ; i < f1 ; ++i ) {
    e.c[ k ]( ix( k + 1 , i ) ) = f.c[ k ]( i );
    for( Index j = 0 ; j < fx ; ++j )
     e.A[ k ]( ix( k + 1 , i ) , ix( k , j ) ) = f.A[ k ]( i , j );
    for( Index j = 0 ; j < fu ; ++j )
     e.B[ k ]( ix( k + 1 , i ) , iu( j ) ) = f.B[ k ]( i , j );
    }
   }
  }

 // the rows and the tasks coupling the parts, up to stage Kc
 for( Index k = 0 ; int( k ) <= Kc ; ++k ) {
  const Index m = k < N ? nu[ k ] : 0 , nc = 1 + g() % 2 , r = nr[ k ];
  e.G[ k ].conservativeResize( r + nc , Eigen::NoChange );
  e.H[ k ].conservativeResize( r + nc , Eigen::NoChange );
  e.g[ k ].conservativeResize( r + nc );
  for( Index h = r ; h < r + nc ; ++h ) {
   for( Index i = 0 ; i < nx[ k ] ; ++i )
    e.G[ k ]( h , i ) = nd( g );
   for( Index i = 0 ; i < m ; ++i )
    e.H[ k ]( h , i ) = nd( g );
   e.g[ k ]( h ) = e.G[ k ].row( h ).dot( X[ k ] );
   if( m )
    e.g[ k ]( h ) += e.H[ k ].row( h ).dot( U[ k ] );
   }
  EVec a( nx[ k ] + m );
  for( Index i = 0 ; i < a.size() ; ++i )
   a( i ) = nd( g );
  const double t = nd( g );
  e.Q[ k ] += a.head( nx[ k ] ) * a.head( nx[ k ] ).transpose();
  e.q[ k ] -= t * a.head( nx[ k ] );
  if( m ) {
   e.R[ k ] += a.tail( m ) * a.tail( m ).transpose();
   e.S[ k ] += a.tail( m ) * a.head( nx[ k ] ).transpose();
   e.r[ k ] -= t * a.tail( m );
   }
  }
 return( sp );
 }

/*--------------------------------------------------------------------------*/

static void test_split_recursion( void )
{
 std::cout << "the recursion of StageEQP split by groups" << std::endl;
 std::mt19937 g( 2027 );
 std::normal_distribution< double > nd( 0 , 1 );
 const int e0 = errors;
 long n_split = 0 , n_stacked = 0 , n_inc = 0 , st_inc = 0 , st_scr = 0;
 double worst_x = 0 , worst_res = 0 , worst_sta = 0;
 const Index nbs[] = { 1 , 2 , 3 , 5 };
 const int cases = 1200;
 // rows that are dependent but for rounding (e.g., at a stage whose x_k
 // has no component in a part, its rows on u_k only) are dropped as such
 const double tol = 1e-10;
 for( int c = 0 ; c < cases ; ++c ) {
  const int e1 = errors;
  const Index nb = nbs[ c % 4 ] , N = 1 + g() % 8;
  const int Kc = int( g() % ( N + 2 ) ) - 1;
  const int dep = ( c % 11 == 10 ) ? ( kInStage | kInconsistent ) :
		  ( c % 5 == 4 ) ? ( kInStage | kThroughDynamics ) : kNone;
  const bool qr = ( c % 7 != 6 );
  SplitEQP sp = split_eqp( g() , nb , N , Kc , dep );
  double rx = 0 , rr = 0 , rs = 0 , rm = 0 , rt = 0;

  EQP es = eqp_data( sp.e ) , ep = eqp_data( sp.e );
  es.use_qr = ep.use_qr = qr;
  const double is = es.solve( tol );
  ep.set_split( Index( Kc + 1 ) , sp.gx , sp.gu );
  const double ip = ep.solve( tol );
  const bool split = ( nb > 1 ) && ( Index( Kc + 1 ) < N );
  CHECK( ep.last_split == split );
  if( ! split ) {
   ++n_stacked;
   CHECK( same_bits( ep.x , es.x ) && same_bits( ep.u , es.u ) &&
	  same_bits( ep.mu , es.mu ) );
   CHECK( ! std::memcmp( &is , &ip , sizeof( double ) ) );
   }
  else {
   ++n_split;
   if( dep & kInconsistent ) {
    CHECK( ( is > 1e-5 ) && ( ip > 1e-5 ) );
    }
   else {
    // against the dense KKT system, as accurate as the recursion of all
    // the components together, whose rank decisions on the rows of a part
    // are relative to the scale of all of them
    std::vector< EVec > xk , uk;
    dense_kkt( sp.e , xk , uk );
    double sc = 1;
    const double es_x = std::max( max_diff( es.x , xk , sc ) ,
				  max_diff( es.u , uk , sc ) );
    const double ep_x = std::max( max_diff( ep.x , xk , sc ) ,
				  max_diff( ep.u , uk , sc ) );
    const double res = eqp_residual( ep ) , sta = eqp_stationarity( ep );
    const double sts = eqp_stationarity( es );
    CHECK( ip < 1e-9 );
    CHECK( ep_x <= std::max( 1e-7 * sc , 10 * es_x ) );
    CHECK( res <= 1e-9 * sc );
    CHECK( sta <= std::max( 1e-7 * sc , 10 * sts ) );
    rx = ep_x / sc;
    rr = res / sc;
    rs = sta / sc;
    rm = es_x / sc;
    rt = sts / sc;
    worst_x = std::max( worst_x , rx );
    worst_res = std::max( worst_res , rr );
    worst_sta = std::max( worst_sta , rs );
    }

   // incremental, against the split recursion from scratch, after changes
   // of single stages: a cost, a row removed, a row of one group added, a
   // c_k, all the joint stages
   EQP ei = eqp_data( sp.e );
   ei.use_qr = qr;
   ei.incremental = true;
   ei.set_split( Index( Kc + 1 ) , sp.gx , sp.gu );
   ei.solve( tol );
   for( int t = 0 ; t < 6 ; ++t ) {
    const Index k = g() % ( N + 1 );
    const Index nx = ei.Q[ k ].rows() , m = ei.G[ k ].rows();
    switch( g() % 5 ) {
     case( 0 ):
      if( nx )
       ei.q[ k ]( g() % nx ) += nd( g );
      break;
     case( 1 ):
      if( m ) {
       const Index h = g() % m;
       auto drop = [ & ]( Mat & M ) {
	Mat T( M.rows() - 1 , M.cols() );
	T << M.topRows( h ) , M.bottomRows( M.rows() - h - 1 );
	M = T;
	};
       drop( ei.G[ k ] );
       drop( ei.H[ k ] );
       EVec v( m - 1 );
       v << ei.g[ k ].head( h ) , ei.g[ k ].tail( m - h - 1 );
       ei.g[ k ] = v;
       }
      break;
     case( 2 ): {
      const Index b = g() % nb;
      ei.G[ k ].conservativeResize( m + 1 , Eigen::NoChange );
      ei.H[ k ].conservativeResize( m + 1 , Eigen::NoChange );
      ei.g[ k ].conservativeResize( m + 1 );
      for( Index i = 0 ; i < nx ; ++i )
       ei.G[ k ]( m , i ) = ( sp.gx[ k ][ i ] == b ) ? nd( g ) : 0;
      for( Index i = 0 ; i < Index( ei.H[ k ].cols() ) ; ++i )
       ei.H[ k ]( m , i ) = ( sp.gu[ k ][ i ] == b ) ? nd( g ) : 0;
      ei.g[ k ]( m ) = nd( g );
      break;
      }
     case( 3 ):
      if( ( k < N ) && ei.c[ k ].size() )
       ei.c[ k ]( g() % ei.c[ k ].size() ) += nd( g );
      break;
     default:
      for( Index j = 0 ; int( j ) <= Kc ; ++j )
       ei.touch( j );
     }
    ei.touch( k );
    const double ii = ei.solve( tol );
    EQP ef = eqp_data( ei );
    ef.use_qr = qr;
    ef.set_split( Index( Kc + 1 ) , sp.gx , sp.gu );
    const double iff = ef.solve( tol );
    CHECK( ei.last_split == ef.last_split );
    CHECK( same_bits( ei.x , ef.x ) && same_bits( ei.u , ef.u ) &&
	   same_bits( ei.mu , ef.mu ) );
    CHECK( ! std::memcmp( &ii , &iff , sizeof( double ) ) );
    CHECK( ( ei.dropped == ef.dropped ) && ( ei.to_go == ef.to_go ) );
    ++n_inc;
    st_inc += ei.steps;
    st_scr += ef.steps;
    }
   }
  if( errors != e1 )
   std::cout << "  case " << c << ": " << nb << " groups, N = " << N
	     << ", K_c = " << Kc << ", dep " << dep << ", |x - KKT| " << rx
	     << " (not split " << rm << "), rows " << rr << ", stationarity "
	     << rs << " (not split " << rt << ") -> KO" << std::endl;
  }
 std::cout << " " << cases << " random cases, " << n_split << " split and "
	   << n_stacked << " not: |x - KKT| " << worst_x << ", rows " << worst_res
	   << ", stationarity " << worst_sta << " (relative); " << n_inc
	   << " incremental solves the same as from scratch, stages "
	   << st_inc << " vs " << st_scr
	   << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // a stage after K_c that is not separable: the recursion of all the
 // components together, bit by bit
 {
  const int e1 = errors;
  SplitEQP sp = split_eqp( 7 , 2 , 5 , 0 , kNone );
  EQP es = eqp_data( sp.e ) , ep = eqp_data( sp.e );
  Index i = 0 , j = 0;
  while( sp.gx[ 4 ][ i ] != 0 )
   ++i;
  while( sp.gx[ 3 ][ j ] != 1 )
   ++j;
  es.A[ 3 ]( i , j ) = ep.A[ 3 ]( i , j ) = 0.5;
  es.solve( 0 );
  ep.set_split( 1 , sp.gx , sp.gu );
  ep.solve( 0 );
  CHECK( ! ep.last_split );
  CHECK( same_bits( ep.x , es.x ) && same_bits( ep.u , es.u ) &&
	 same_bits( ep.mu , es.mu ) );
  // and the groups of wrong sizes
  auto gx = sp.gx;
  gx[ 2 ].pop_back();
  ep.set_split( 1 , gx , sp.gu );
  CHECK( throws< std::invalid_argument >( [ & ]() { ep.solve( 0 ); } ) );
  std::cout << " a stage after K_c linking the groups, groups of wrong "
	    << "sizes" << ( errors == e1 ? " -> OK" : " -> KO" ) << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
// the minimizer on [ 0 , T ] of the convex piecewise quadratic function
// whose derivative is b + a t + sum_i w_i max( 0 , rho_i + sigma_i t )
// sigma_i, with the derivative computed anew on every segment

static double piecewise_min_ref( double a , double b , const Vec & w ,
				 const Vec & rho , const Vec & sigma ,
				 double T )
{
 std::vector< double > bp;
 for( Index i = 0 ; i < rho.size() ; ++i )
  if( sigma[ i ] != 0 ) {
   const double t = -rho[ i ] / sigma[ i ];
   if( ( t > 0 ) && ( t < T ) )
    bp.push_back( t );
   }
 std::sort( bp.begin() , bp.end() );
 bp.push_back( T );

 double ta = 0;
 for( double tb : bp ) {
  if( tb <= ta )
   continue;
  const double tm = ( ta + tb ) / 2;
  double alpha = b , beta = a;
  for( Index i = 0 ; i < rho.size() ; ++i )
   if( rho[ i ] + sigma[ i ] * tm > 0 ) {
    alpha += w[ i ] * rho[ i ] * sigma[ i ];
    beta += w[ i ] * sigma[ i ] * sigma[ i ];
    }
  if( alpha + beta * tb >= 0 ) {
   if( alpha + beta * ta >= 0 )
    return( ta );
   return( std::clamp( -alpha / beta , ta , tb ) );
   }
  ta = tb;
  }
 return( T );
 }

/*--------------------------------------------------------------------------*/

static void test_piecewise_min( void )
{
 std::cout << "HQPStageSolver::piecewise_min" << std::endl;
 const int e0 = errors;
 std::mt19937 g( 2026 );
 std::uniform_real_distribution< double > U( -1 , 1 );
 long n_zero = 0 , n_end = 0 , n_in = 0 , n_diff = 0;
 const int cases = 20000;
 for( int c = 0 ; c < cases ; ++c ) {
  const Index l = g() % 60;
  Vec w( l ) , rho( l ) , sig( l );
  for( Index i = 0 ; i < l ; ++i ) {
   w[ i ] = ( g() % 5 == 0 ) ? 0 : std::abs( U( g ) ) * 10;
   rho[ i ] = U( g ) * 3;
   sig[ i ] = U( g ) * 3;
   switch( g() % 8 ) {
    case( 0 ):  // constant along the step
     sig[ i ] = 0;
     break;
    case( 1 ):  // zero at 0
     rho[ i ] = 0;
     break;
    case( 2 ):  // the breakpoint of an earlier term
     if( i > 0 ) {
      sig[ i ] = sig[ i - 1 ] * 2;
      rho[ i ] = rho[ i - 1 ] * 2;
      }
     break;
    case( 3 ):  // a breakpoint at a round value, repeated
     sig[ i ] = ( g() % 2 ) ? 0.5 : -0.5;
     rho[ i ] = -sig[ i ] * 0.25 * double( 1 + g() % 3 );
     break;
    default:
     break;
    }
   }
  const double a = ( g() % 4 == 0 ) ? 0 : std::abs( U( g ) );
  const double b = U( g ) * 20;
  const double T = ( g() % 10 == 0 ) ? 0 : std::abs( U( g ) ) * 2;
  const double t0 = piecewise_min_ref( a , b , w , rho , sig , T );
  const double t1 = HQPStageSolver::piecewise_min( a , b , w , rho , sig , T );
  if( std::memcmp( &t0 , &t1 , sizeof( double ) ) ) {
   if( ! n_diff )
    std::cout << "  case " << c << ": " << t1 << " instead of " << t0
	      << std::endl;
   ++n_diff;
   }
  if( t0 == 0 )
   ++n_zero;
  else
   if( t0 == T )
    ++n_end;
   else
    ++n_in;
  }
 CHECK( n_diff == 0 );
 CHECK( ( n_zero > 0 ) && ( n_end > 0 ) && ( n_in > 0 ) );
 std::cout << " " << cases << " random functions, minimizer at 0 " << n_zero
	   << ", at the end " << n_end << ", inside " << n_in
	   << ": the same bit by bit" << ( errors == e0 ? " -> OK" : " -> KO" )
	   << std::endl;
 }

/*--------------------------------------------------------------------------*/
/*------------------------- THE HQPStageSolver -----------------------------*/
/*--------------------------------------------------------------------------*/

static void test_stage_solver( void )
{
 std::cout << "HQPStageSolver" << std::endl;

 // the levels of the integrator, whose values are known; with the stages
 // of the rows given, the same; also with the residuals updated at each
 // step and with the warm start shifted
 for( int given = 0 ; given < 4 ; ++given ) {
  const int e0 = errors;
  Data D = integrator_data();
  if( given ) {
   D.st.eq_stage = { 0 , 1 , 1 , 0 };
   D.st.ineq_stage = { 0 , 0 , 1 , 1 , 1 , 1 };
   }
  HQPBlock block;
  load( block , D );
  Cascade cs( block , given == 3 ? 2 : 1 , given == 2 ? 1 : 0 );
  auto val = cs.run();
  if( given == 3 )  // again, from the previous compute()
   val = cs.run();
  CHECK( cs.status == Solver::kOK );
  CHECK( values_are( val , { 0 , 0 , 0 , 4.5 , 0.5 } , 1e-7 ) );
  Vec x;
  block.get_x_values( x );
  CHECK( std::abs( x[ 0 ] - 1 ) + std::abs( x[ 1 ] - 1 ) +
	   std::abs( x[ 2 ] - 1 ) + std::abs( x[ 3 ] - 2 ) <
	 1e-6 );
  std::cout << " the integrator"
	    << ( given == 1 ? ", stages of the rows given" :
		 given == 2 ? ", residuals updated" :
		 given == 3 ? ", warm start shifted" : "" )
	    << ": values 0, 0, 0, "
	    << "9/2, 1/2 in " << cs.iter << " iterations"
	    << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
  }

 // the initial state among the columns: x_0 is chosen too
 {
  const int e0 = errors;
  HQPBlock block;
  load( block , initial_state_data() );
  Cascade cs( block );
  const auto val = cs.run();
  CHECK( cs.status == Solver::kOK );
  CHECK( values_are( val , { 0 , 0 , 0 , 2 } , 1e-7 ) );
  std::cout << " the initial state as a column: values 0, 0, 0, 2"
	    << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
  }

 // dependent rows: two equal rows of the goal asking for 5 and 7 (their
 // mean, value (9 + 25) / 2), which the next levels keep as two dependent
 // hard rows, and the goal repeated in the last level
 {
  const int e0 = errors;
  Data D = integrator_data();
  Mat A3( 2 , 4 ) , A4( 2 , 4 );
  A3 << 0 , 0 , 0 , 1 , 0 , 0 , 0 , 1;
  A4 << 0 , 0 , 1 , 0 , 0 , 0 , 0 , 1;
  D.A[ 3 ] = A3;
  D.b[ 3 ] = { 5 , 7 };
  D.A[ 4 ] = A4;
  D.b[ 4 ] = { 0 , 5 };
  HQPBlock block;
  load( block , D );
  Cascade cs( block );
  const auto val = cs.run();
  CHECK( cs.status == Solver::kOK );
  CHECK( values_are( val , { 0 , 0 , 0 , 17 , 5 } , 1e-7 ) );
  std::cout << " dependent rows: values 0, 0, 0, 17, 5"
	    << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
  }

 // a step of Model Predictive Control: the goal moves (set_b(), the
 // dynamics kept) and then the dynamics change (set_A(), computed anew);
 // the warm start takes no more iterations than the cold one, and both agree
 // with a new Solver of the new data
 {
  const int e0 = errors;
  Data D = integrator_data();
  HQPBlock warm , cold , shift , upd;
  load( warm , D );
  load( cold , D );
  load( shift , D );
  load( upd , D );
  Cascade cw( warm ) , cc( cold ) , cs( shift , 2 ) , cu( upd , 1 , 1 );
  for( Index p = 0 ; p < warm.get_num_levels() ; ++p )
   cc.solver( p )->set_par( HQPStageSolver::intWarmStart , 0 );
  cw.run();
  cc.run();
  cs.run();
  cu.run();
  long iw = 0 , ic = 0;
  for( int k = 0 ; k < 2 ; ++k ) {
   for( HQPBlock * b : { &warm , &cold , &shift , &upd } )
    if( k == 0 )
     b->set_b( 3 , { 1.5 } );
    else {
     Mat A0( 2 , 4 );
     A0 << -0.5 , 0 , 1 , 0 , 0 , -0.5 , -1 , 1;
     b->set_A( 0 , sparse( A0 ) );
     }
   const auto vw = cw.run();
   iw += cw.iter;
   const auto vc = cc.run();
   ic += cc.iter;
   const auto vs = cs.run();
   const auto vu = cu.run();
   // a new HQPBlock with the new data
   HQPBlock fresh;
   Data F = D;
   F.b[ 3 ] = { 1.5 };
   if( k ) {
    F.A[ 0 ] << -0.5 , 0 , 1 , 0 , 0 , -0.5 , -1 , 1;
    }
   load( fresh , F );
   Cascade cf( fresh );
   const auto vf = cf.run();
   CHECK( ( cw.status == Solver::kOK ) && ( cc.status == Solver::kOK ) );
   CHECK( ( cs.status == Solver::kOK ) && ( cu.status == Solver::kOK ) );
   CHECK( values_are( vw , vf , 1e-9 ) );
   CHECK( values_are( vc , vf , 1e-9 ) );
   CHECK( values_are( vs , vf , 1e-9 ) );
   CHECK( values_are( vu , vf , 1e-9 ) );
   }
  CHECK( iw <= ic );
  std::cout << " two steps of Model Predictive Control: iterations warm " << iw
	    << ", cold " << ic << "; warm shifted and residuals updated agree"
	    << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
  }

 // two integrators: each level solved from the same point with the
 // recursion split by the subsystems and not, split but at level 5, whose
 // row couples them at stage N - 1, and there the same bit by bit; also
 // with the subsystems grouped by the rows coupling them, which are the
 // same for both (one group, never split)
 for( int grp : { 1 , 0 } ) {
  const int e0 = errors;
  HQPBlock block;
  load( block , twin_data() );
  Cascade cs( block );
  cs.split = 1;
  for( Index p = 0 ; p < block.get_num_levels() ; ++p )
   cs.solver( p )->set_par( HQPStageSolver::intSplitGroup , grp );
  std::vector< Cascade::Twin > tw;
  cs.run_twin( tw );
  CHECK( cs.status == Solver::kOK );
  std::cout << " two integrators, intSplitGroup " << grp << ":";
  for( Index p = 0 ; p < tw.size() ; ++p ) {
   CHECK( tw[ p ].split == ( grp && ( p < 5 ) ) );
   CHECK( tw[ p ].dx <= 1e-7 );
   if( ! tw[ p ].split )
    CHECK( tw[ p ].same );
   std::cout << " " << ( tw[ p ].split ? "s" : "n" ) << " " << tw[ p ].dx;
   }
  CHECK( cs.solver( 4 )->get_split_stage() == ( grp ? 1 : 0 ) );
  std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
  }

 // what does not fit, and the parameters
 {
  const int e0 = errors;
  auto refused = []( HQPBlock & block , Index level ) {
   Cascade cs( block );
   generate( block );
   block.reset_levels( true );
   for( Index p = 0 ; p < level ; ++p ) {
    cs.solver( p )->compute();
    cs.solver( p )->get_var_solution();
    block.next_level();
    }
   return( throws< std::invalid_argument >(
     [ & ]() { cs.solver( level )->compute(); } ) );
   };

  // no stage structure
  HQPBlock b0;
  load( b0 , small_data() );
  CHECK( refused( b0 , 0 ) );

  // a level above that of the dynamics
  Data D1 = integrator_data();
  std::swap( D1.A[ 0 ] , D1.A[ 3 ] );
  std::swap( D1.b[ 0 ] , D1.b[ 3 ] );
  D1.st.dynamics_level = 3;
  HQPBlock b1;
  load( b1 , D1 );
  CHECK( refused( b1 , 0 ) );

  // a row of the dynamics with two states of its stage
  Data D2 = integrator_data();
  D2.A[ 0 ]( 1 , 2 ) = 1;
  D2.A[ 0 ]( 0 , 3 ) = 1;
  HQPBlock b2;
  load( b2 , D2 );
  CHECK( refused( b2 , 0 ) );

  // a row out of its given stage (s_2 at stage 0): refused at its level,
  // not before
  Data D3 = integrator_data();
  D3.st.eq_stage = { 0 , 1 , 0 , 0 };
  HQPBlock b3;
  load( b3 , D3 );
  CHECK( ! refused( b3 , 2 ) );
  HQPBlock b4;
  load( b4 , D3 );
  CHECK( refused( b4 , 3 ) );

  // a Block that is not an HQPBlock
  HQPDistBlock db;
  db.load( b0 , 2 , { 0 , 1 } );
  HQPStageSolver s;
  s.set_Block( &db );
  CHECK( throws< std::invalid_argument >( [ & ]() { s.compute(); } ) );
  s.set_Block( nullptr );

  // the parameters
  CHECK( s.get_int_par( HQPStageSolver::intWarmStart ) == 1 );
  CHECK( s.get_int_par( Solver::intMaxIter ) == 10000 );
  CHECK( s.get_dbl_par( HQPStageSolver::dblRankTol ) == 0 );
  CHECK( s.int_par_str2idx( "intWarmStart" ) == HQPStageSolver::intWarmStart );
  CHECK( s.dbl_par_str2idx( "dblRankTol" ) == HQPStageSolver::dblRankTol );
  CHECK( s.dbl_par_idx2str( HQPStageSolver::dblDualTol ) == "dblDualTol" );
  CHECK( s.get_int_par( HQPStageSolver::intResUpdate ) == 0 );
  CHECK( s.int_par_str2idx( "intResUpdate" ) == HQPStageSolver::intResUpdate );
  CHECK( s.int_par_idx2str( HQPStageSolver::intResUpdate ) == "intResUpdate" );
  CHECK( s.get_int_par( HQPStageSolver::intWarmRepair ) == 0 );
  CHECK( s.int_par_str2idx( "intWarmRepair" ) ==
	 HQPStageSolver::intWarmRepair );
  CHECK( s.int_par_idx2str( HQPStageSolver::intWarmRepair ) ==
	 "intWarmRepair" );
  CHECK( s.get_int_par( HQPStageSolver::intSplit ) == 0 );
  CHECK( s.get_int_par( HQPStageSolver::intSplitGroup ) == 1 );
  CHECK( s.int_par_str2idx( "intSplit" ) == HQPStageSolver::intSplit );
  CHECK( s.int_par_idx2str( HQPStageSolver::intSplitGroup ) ==
	 "intSplitGroup" );
  CHECK( throws< std::invalid_argument >(
    [ & ]() { s.set_par( HQPStageSolver::intSplit , 2 ); } ) );
  CHECK( throws< std::invalid_argument >(
    [ & ]() { s.set_par( HQPStageSolver::intSplitGroup , -1 ); } ) );
  s.set_par( HQPStageSolver::intWarmStart , 2 );
  CHECK( s.get_int_par( HQPStageSolver::intWarmStart ) == 2 );
  CHECK( throws< std::invalid_argument >(
    [ & ]() { s.set_par( HQPStageSolver::intWarmStart , 3 ); } ) );
  CHECK( throws< std::invalid_argument >(
    [ & ]() { s.set_par( HQPStageSolver::intResUpdate , -1 ); } ) );
  CHECK( throws< std::invalid_argument >(
    [ & ]() { s.set_par( HQPStageSolver::intWarmRepair , -1 ); } ) );
  CHECK( throws< std::invalid_argument >(
    [ & ]() { s.set_par( HQPStageSolver::dblRankTol , -1.0 ); } ) );

  // an iteration limit stops a level before its optimum
  HQPBlock b5;
  load( b5 , integrator_data() );
  Cascade c5( b5 );
  for( Index p = 0 ; p < b5.get_num_levels() ; ++p )
   c5.solver( p )->set_par( Solver::intMaxIter , 1 );
  c5.run();
  CHECK( c5.status == Solver::kStopIter );

  std::cout << " what does not fit, the parameters and the iteration limit"
	    << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- THE INSTANCE FILES ----------------------------*/
/*--------------------------------------------------------------------------*/
// the levels of the HQPBlock of an instance file solved by HQPStageSolver,
// against those at the solution of each level that the file carries (the
// group HQPReference, written by the code that generated it), than which
// they must not be lexicographically worse [see values_not_worse()]

// the solution of each level that the file carries, and the values of the
// levels there

static Mat file_solution( const std::string & file , HQPBlock & block ,
			  std::vector< double > & ref )
{
 const Index P = block.get_num_levels() , n = block.get_num_var();
 Mat X( P , n );
 {
  netCDF::NcFile f( file , netCDF::NcFile::read );
  Eigen::Matrix< double , Eigen::Dynamic , Eigen::Dynamic ,
    Eigen::RowMajor > Xr(
    P , n );
  f.getGroup( "HQPReference" ).getVar( "X" ).getVar( Xr.data() );
  X = Xr;
  }

 ref.clear();
 for( Index p = 0 ; p < P ; ++p ) {
  Vec x( n );
  for( Index j = 0 ; j < n ; ++j )
   x[ j ] = X( p , j );
  generate( block );
  block.set_x_values( x );
  Vec v , w;
  ref.push_back( block.level_slacks( p , v , w ) );
  }
 return( X );
 }

/*--------------------------------------------------------------------------*/

static void test_file( const std::string & file )
{
 const int e0 = errors;
 const std::string nm = std::filesystem::path( file ).stem().string();
 auto block = dynamic_cast< HQPBlock * >( Block::deserialize( file ) );
 if( ! block ) {
  std::cout << " " << nm << ": cannot read the HQPBlock -> KO" << std::endl;
  ++errors;
  return;
  }
 CHECK( block->get_num_stages() > 0 );

 const Index P = block->get_num_levels() , n = block->get_num_var();
 std::vector< double > ref;
 const Mat X = file_solution( file , *block , ref );

 // as it is, and with the residuals updated along the steps
 for( int res : { 0 , 50 } ) {
  Cascade cs( *block , 1 , res );
  const auto val = cs.run();
  int better = 0;
  CHECK( cs.status == Solver::kOK );
  CHECK( values_not_worse( val , ref , 1e-5 , better ) );
  Vec x;
  block->get_x_values( x );
  double dx = 0;
  for( Index j = 0 ; j < n ; ++j )
   dx = std::max( dx , std::abs( x[ j ] - X( P - 1 , j ) ) );
  std::cout << " " << nm << ( res ? ", residuals updated" : "" ) << ": " << P
	    << " levels, " << n << " columns, " << block->get_num_stages()
	    << " stages, " << cs.iter << " iterations, |x - file| " << dx
	    << ", values";
  for( Index p = 0 ; p < P ; ++p )
   std::cout << " " << val[ p ] << " (" << ref[ p ] << ")";
  std::cout << ( better ? ", better than the file" : "" )
	    << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

  // solved again, each level starts from its own working set, which gives
  // its solution at once
  const int e1 = errors;
  const auto again = cs.run();
  CHECK( cs.status == Solver::kOK );
  CHECK( values_not_worse( again , ref , 1e-5 , better ) );
  for( Index p = 0 ; p < P ; ++p )
   CHECK( cs.solver( p )->warm_started() );
  CHECK( cs.iter <= long( 2 * P ) );
  std::cout << " " << nm << ( res ? ", residuals updated" : "" )
	    << ", solved again: " << cs.iter << " iterations"
	    << ( errors == e1 ? " -> OK" : " -> KO" ) << std::endl;
  }

 // each level from the same point with the recursion split by the
 // subsystems and not: the same values and x, bit by bit where not split
 {
  const int e1 = errors;
  Cascade cs( *block );
  cs.split = 1;
  std::vector< Cascade::Twin > tw;
  const auto val = cs.run_twin( tw );
  int better = 0;
  CHECK( cs.status == Solver::kOK );
  CHECK( values_not_worse( val , ref , 1e-5 , better ) );
  std::cout << " " << nm << ", recursion split, level: split, |x - not split|"
	    << ", iterations split (not split)";
  for( Index p = 0 ; p < tw.size() ; ++p ) {
   CHECK( tw[ p ].dx <= 1e-6 );
   if( ! tw[ p ].split )
    CHECK( tw[ p ].same );
   std::cout << " " << p << ": " << ( tw[ p ].split ? "s " : "n " )
	     << tw[ p ].dx << " " << tw[ p ].si << " (" << tw[ p ].ti << ")";
   }
  std::cout << ( better ? ", better than the file" : "" )
	    << ( errors == e1 ? " -> OK" : " -> KO" ) << std::endl;
  }
 delete block;
 }

/*--------------------------------------------------------------------------*/
// the step of the file next after the step of the file first, reached by
// Modification of the HQPBlock of first (the data of each level), with
// the warm start by index, shifted by one stage, with the residuals
// updated along the steps, with the warm start repaired once and from
// scratch, against the solution that next carries; the iterations of each
// are printed, with no bound among them

static void test_steps( const std::string & first , const std::string & next )
{
 const int e0 = errors;
 auto cur = dynamic_cast< HQPBlock * >( Block::deserialize( next ) );
 if( ! cur ) {
  std::cout << " " << next << ": cannot read the HQPBlock -> KO" << std::endl;
  ++errors;
  return;
  }
 std::vector< double > ref;
 file_solution( next , *cur , ref );

 std::cout << " " << std::filesystem::path( first ).stem().string() << " -> "
	   << std::filesystem::path( next ).stem().string()
	   << ": iterations by index, shifted, residuals updated, repaired, "
	   << "from scratch";
 for( int mode = 0 ; mode < 5 ; ++mode ) {
  auto block = dynamic_cast< HQPBlock * >( Block::deserialize( first ) );
  if( ! block ) {
   std::cout << " -> KO" << std::endl;
   ++errors;
   delete cur;
   return;
   }
  {
   Cascade cs( *block , mode == 1 ? 2 : ( mode == 4 ? 0 : 1 ) ,
	       mode == 2 ? 50 : 0 , mode == 3 ? 1 : 0 );
   cs.run();
   for( Index p = 0 ; p < cur->get_num_levels() ; ++p ) {
    const Index e = cur->get_eq_start( p ) , i = cur->get_ineq_start( p );
    const auto & b = cur->get_b();
    const auto & d = cur->get_d();
    block->set_b( p , Vec( b.begin() + e ,
			   b.begin() + e + cur->get_num_eq_rows( p ) ) );
    block->set_d( p , Vec( d.begin() + i ,
			   d.begin() + i + cur->get_num_ineq_rows( p ) ) );
    block->set_A( p , cur->get_A( p ) );
    block->set_C( p , cur->get_C( p ) );
    }
   const auto val = cs.run();
   int better = 0;
   CHECK( cs.status == Solver::kOK );
   CHECK( values_not_worse( val , ref , 1e-5 , better ) );
   std::cout << ( mode ? ", " : " " ) << cs.iter;
   }
  delete block;
  }
 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 delete cur;
 }

/*--------------------------------------------------------------------------*/
// small_data() with two quadratic hard rows: 1/2 x' Q0 x + x_0 - x_1 <= 3
// with a full symmetric Q0, and 1/2 x' Q1 x <= 1 with no linear part

static Data quad_data( void )
{
 Data D = small_data();
 Mat Q0( 2 , 2 ) , Q1( 2 , 2 );
 Q0 << 2 , 1 ,
       1 , 4;
 Q1 << 0 , 0 ,
       0 , 2;
 D.hQ = { Q0 , Q1 };
 D.hCq = Mat( 2 , 2 );
 D.hCq << 1 , -1 ,
          0 , 0;
 D.heq = { 3 , 1 };
 return( D );
 }

/*--------------------------------------------------------------------------*/
// the quadratic hard row i agrees with the data of D at the point x: the
// value of its QuadFunction and its sides

static bool quad_row_agrees( HQPBlock & block , const Data & D , Index i ,
                             const Vec & x )
{
 auto & bx = x_of( block );
 for( Index j = 0 ; j < x.size() ; ++j )
  bx[ j ].set_value( x[ j ] );
 auto & row = const_cast< FRowConstraint & >( block.get_hard_quad()[ i ] );
 auto f = static_cast< QuadFunction * >( row.get_function() );
 f->compute( true );
 double v = 0;
 for( Index j = 0 ; j < x.size() ; ++j ) {
  v += D.hCq( i , j ) * x[ j ];
  for( Index k = 0 ; k < x.size() ; ++k )
   v += D.hQ[ i ]( j , k ) * x[ j ] * x[ k ] / 2;
  }
 return( ( std::abs( f->get_value() - v ) <= 1e-12 * ( 1 + std::abs( v ) ) )
         && ( row.get_lhs() == -Inf< double >() ) &&
         ( row.get_rhs() == block.get_hard_rows().eq[ i ] ) &&
         ( ! row.is_relaxed() ) );
 }

/*--------------------------------------------------------------------------*/

static void test_quad_rows( void )
{
 std::cout << "the quadratic hard rows" << std::endl;
 int e0 = errors;

 // the abstract representation, at a few points
 const Data D = quad_data();
 HQPBlock block;
 load( block , D );
 CHECK( block.has_hard_rows() );
 generate( block );
 CHECK( block.get_hard_quad().size() == 2 );
 CHECK( block.get_hard_eq().empty() && block.get_hard_ineq().empty() );
 CHECK( block.get_static_constraint_v< FRowConstraint >( "hard_quad" ) );
 for( const Vec & x : { Vec( { 0 , 0 } ) , Vec( { 1 , -2 } ) ,
                        Vec( { -0.5 , 3 } ) } )
  for( Index i = 0 ; i < 2 ; ++i )
   CHECK( quad_row_agrees( block , D , i , x ) );
 // only the lower triangle is kept
 CHECK( ( block.get_hard_rows().Q[ 0 ].coeff( 0 , 1 ) == 0 ) &&
        ( block.get_hard_rows().Q[ 0 ].coeff( 1 , 0 ) == 1 ) );
 CHECK( rows_agree( block ) );
 block.reset_levels( true );
 block.next_level();
 CHECK( quad_row_agrees( block , D , 0 , Vec( { 1 , 1 } ) ) );
 block.reset_levels( false );
 std::cout << " the FRowConstraint" << ( errors == e0 ? " -> OK" : " -> KO" )
           << std::endl;

 // the Modification: only what changes
 e0 = errors;
 auto s = new FakeSolver();
 block.register_Solver( s );
 const auto f = objective( block );
 block.set_hard_eq( { 3 , 1 } );
 CHECK( count( s , f ).total() == 0 );
 block.set_hard_eq( { 3 , 2 } );
 ModCount c = count( s , f );
 CHECK( ( c.rhs == 1 ) && ( c.total() == 1 ) );
 block.set_hard_eq( { 5 , 2 } , eNoMod );
 CHECK( count( s , f ).total() == 0 );
 CHECK( block.get_hard_rows().eq == Vec( { 5 , 2 } ) );
 CHECK( block.get_hard_quad()[ 0 ].get_rhs() == 5 );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_hard_eq( { 1 } ); } ) );
 block.unregister_Solver( s );
 delete s;
 std::cout << " the Modification of the data"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the netCDF format
 e0 = errors;
 const auto file = ( std::filesystem::temp_directory_path() /
                     "HQPBlock_unit_test_quad.nc4" ).string();
 block.serialize( file , eBlockFile );
 {
  netCDF::NcFile nf( file , netCDF::NcFile::read );
  auto g = block_group( nf );
  CHECK( ( g.getDim( "NumHardQuadRows" ).getSize() == 2 ) &&
         ( g.getDim( "NumHardQuadQElements" ).getSize() == 4 ) );
  }
 auto back = dynamic_cast< HQPBlock * >( Block::deserialize( file ) );
 std::filesystem::remove( file );
 CHECK( back );
 if( back ) {
  const auto & h = block.get_hard_rows() , & hb = back->get_hard_rows();
  CHECK( ( hb.Q.size() == 2 ) && ( Mat( hb.Q[ 0 ] ) == Mat( h.Q[ 0 ] ) ) &&
         ( Mat( hb.Q[ 1 ] ) == Mat( h.Q[ 1 ] ) ) &&
         ( Mat( hb.Cq ) == Mat( h.Cq ) ) && ( hb.eq == h.eq ) );
  generate( *back );
  Data Db = D;
  Db.heq = { 5 , 2 };
  CHECK( quad_row_agrees( *back , Db , 0 , Vec( { 1 , -2 } ) ) );
  delete back;
  }
 std::cout << " the netCDF round trip"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // print(), the errors of load(), the HQPDistBlock
 e0 = errors;
 {
  std::ostringstream s0;
  HQPBlock pb;
  load( pb , quad_data() );
  pb.print( s0 );
  CHECK( s0.str().find( " hard rows: 0 equality, 0 inequality, 2 "
                        "quadratic\n" ) != std::string::npos );
  HQPBlock eb;
  Data E = quad_data();
  E.heq = { 3 };
  CHECK( throws< std::invalid_argument >( [ & ]() { load( eb , E ); } ) );
  E = quad_data();
  E.hQ[ 1 ] = Mat( 3 , 3 );
  E.hQ[ 1 ].setZero();
  CHECK( throws< std::invalid_argument >( [ & ]() { load( eb , E ); } ) );
  HQPDistBlock dist;
  CHECK( throws< std::invalid_argument >( [ & ]() {
   dist.load( pb , 2 , { 0 , 1 } ); } ) );
  }
 std::cout << " print(), load() and HQPDistBlock"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// small_data() with two sum-exp hard rows,
//   0.5 exp( x_0 - x_1 + 0.1 ) + 2 exp( 2 x_1 - 0.5 ) + x_1 <= 10 ,
//   exp( x_0 + x_1 ) <= 3 (its weight not given, hence 1) ,
// and three p-norm hard rows,
//   0.5 || ( x_0 , x_1 + 1 , x_0 + x_1 - 1 ) ||_3 - x_0 <= 4 ,
//   | 2 x_0 - x_1 + 0.5 | <= 1 (p = 1) and || x ||_2 <= 2

static Data conic_data( void )
{
 Data D = small_data();
 Mat S0( 2 , 2 ) , S1( 1 , 2 );
 S0 << 1 , -1 ,
       0 , 2;
 S1 << 1 , 1;
 D.hSE = { S0 , S1 };
 D.hSEb = { { 0.1 , -0.5 } , { 0 } };
 D.hSEc = { { 0.5 , 2 } , {} };
 D.hSEl = Mat( 2 , 2 );
 D.hSEl << 0 , 1 ,
           0 , 0;
 D.hse = { 10 , 3 };
 Mat P0( 3 , 2 ) , P1( 1 , 2 ) , P2( 2 , 2 );
 P0 << 1 , 0 ,
       0 , 1 ,
       1 , 1;
 P1 << 2 , -1;
 P2 << 1 , 0 ,
       0 , 1;
 D.hPN = { P0 , P1 , P2 };
 D.hPNb = { { 0 , 1 , -1 } , { 0.5 } , {} };
 D.hPNp = { 3 , 1 , 2 };
 D.hPNs = { 0.5 , 1 , 1 };
 D.hPNl = Mat( 3 , 2 );
 D.hPNl << -1 , 0 ,
           0 , 0 ,
           0 , 0;
 D.hpn = { 4 , 1 , 2 };
 return( D );
 }

/*--------------------------------------------------------------------------*/
// the value at x of the sum-exp (se) or p-norm hard row i of the data of
// D, computed here

static double conic_value( const Data & D , bool se , Index i ,
                           const Vec & x )
{
 const Mat & M = se ? D.hSE[ i ] : D.hPN[ i ];
 const Mat & L = se ? D.hSEl : D.hPNl;
 const Vec & b = se ? D.hSEb[ i ] : D.hPNb[ i ];
 double v = 0;
 for( Index j = 0 ; j < x.size() ; ++j )
  v += L( i , j ) * x[ j ];
 double nrm = 0;
 for( Index k = 0 ; k < Index( M.rows() ) ; ++k ) {
  double z = b.empty() ? 0 : b[ k ];
  for( Index j = 0 ; j < x.size() ; ++j )
   z += M( k , j ) * x[ j ];
  if( se )
   v += ( D.hSEc[ i ].empty() ? 1 : D.hSEc[ i ][ k ] ) * std::exp( z );
  else
   nrm += std::pow( std::abs( z ) , D.hPNp[ i ] );
  }
 if( ! se )
  v += D.hPNs[ i ] * std::pow( nrm , 1 / D.hPNp[ i ] );
 return( v );
 }

/*--------------------------------------------------------------------------*/
// the sum-exp (se) or p-norm hard row i of block agrees with the data of D
// at the point x: the value that the HQPBlock computes and the right-hand
// side

static bool conic_row_agrees( const HQPBlock & block , const Data & D ,
                              bool se , Index i , const Vec & x )
{
 const auto k = se ? HQPBlock::kSumExpRow : HQPBlock::kPNormRow;
 const double v = conic_value( D , se , i , x );
 const auto & h = block.get_hard_rows();
 return( ( std::abs( block.hard_row_value( k , i , x ) - v ) <=
           1e-12 * ( 1 + std::abs( v ) ) ) &&
         ( ( se ? h.se[ i ] : h.pn[ i ] ) ==
           ( se ? D.hse[ i ] : D.hpn[ i ] ) ) );
 }

/*--------------------------------------------------------------------------*/

static void test_conic_rows( void )
{
 std::cout << "the sum-exp and the p-norm hard rows" << std::endl;
 int e0 = errors;

 // the abstract representation, at a few points
 const Data D = conic_data();
 HQPBlock block;
 load( block , D );
 CHECK( block.has_hard_rows() );
 generate( block );
 // no FRowConstraint of their own, only the (empty) group of the cuts
 CHECK( block.get_hard_quad().empty() && block.get_hard_eq().empty() );
 CHECK( ! ( block.get_static_constraint_v< FRowConstraint >( "hard_sumexp" ) ||
           block.get_static_constraint_v< FRowConstraint >( "hard_pnorm" ) ) );
 CHECK( ( block.get_dynamic_constraint< FRowConstraint >( 0 ) ==
          & block.get_link_rows() ) &&
        ( block.get_dynamic_constraint< FRowConstraint >( "hard_cuts" ) ==
          & block.get_cut_rows() ) && block.get_cut_rows().empty() );
 // the weights not given are ones, as the scales and the b not given
 CHECK( ( block.get_hard_rows().SEc[ 1 ] == Vec( { 1 } ) ) &&
        ( block.get_hard_rows().PNb[ 2 ] == Vec( { 0 , 0 } ) ) );
 for( const Vec & x : { Vec( { 0 , 0 } ) , Vec( { 1 , -2 } ) ,
                        Vec( { -0.5 , 0.3 } ) } ) {
  for( Index i = 0 ; i < 2 ; ++i )
   CHECK( conic_row_agrees( block , D , true , i , x ) );
  for( Index i = 0 ; i < 3 ; ++i )
   CHECK( conic_row_agrees( block , D , false , i , x ) );
  }
 CHECK( rows_agree( block ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  (void) block.hard_row_value( HQPBlock::kSumExpRow , 2 , Vec( 2 , 0 ) ); } )
        && throws< std::invalid_argument >( [ & ]() {
  (void) block.hard_row_value( HQPBlock::kPNormRow , 0 , Vec( 3 , 0 ) ); } ) );
 std::cout << " the values of the rows"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the Modification: with no cuts, none
 e0 = errors;
 auto s = new FakeSolver();
 block.register_Solver( s );
 const auto f = objective( block );
 block.set_hard_se( { 10 , 5 } );
 block.set_hard_pn( { 3 , 1 , 1 } );
 CHECK( count( s , f ).total() == 0 );
 block.set_hard_se( { 7 , 5 } , eNoMod );
 block.set_hard_pn( { 3 , 2 , 1 } , eNoMod );
 CHECK( count( s , f ).total() == 0 );
 CHECK( ( block.get_hard_rows().se == Vec( { 7 , 5 } ) ) &&
        ( block.get_hard_rows().pn == Vec( { 3 , 2 , 1 } ) ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_hard_se( { 1 } ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_hard_pn( { 1 , 2 } ); } ) );
 block.unregister_Solver( s );
 delete s;
 std::cout << " the Modification of the data"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the netCDF format
 e0 = errors;
 const auto file = ( std::filesystem::temp_directory_path() /
                     "HQPBlock_unit_test_conic.nc4" ).string();
 block.serialize( file , eBlockFile );
 {
  netCDF::NcFile nf( file , netCDF::NcFile::read );
  auto g = block_group( nf );
  CHECK( ( g.getDim( "NumHardSumExpRows" ).getSize() == 2 ) &&
         ( g.getDim( "NumHardSumExpTermRows" ).getSize() == 3 ) &&
         ( g.getDim( "NumHardPNormRows" ).getSize() == 3 ) &&
         ( g.getDim( "NumHardPNormTermRows" ).getSize() == 6 ) );
  CHECK( ( ! g.getVar( "HardSumExpTermWeight" ).isNull() ) &&
         ( ! g.getVar( "HardPNormScale" ).isNull() ) &&
         ( ! g.getVar( "HardPNormP" ).isNull() ) &&
         g.getVar( "HardPNormTermWeight" ).isNull() );
  }
 auto back = dynamic_cast< HQPBlock * >( Block::deserialize( file ) );
 std::filesystem::remove( file );
 CHECK( back );
 if( back ) {
  const auto & h = block.get_hard_rows() , & hb = back->get_hard_rows();
  bool same = ( hb.SE.size() == 2 ) && ( hb.PN.size() == 3 ) &&
              ( Mat( hb.SEl ) == Mat( h.SEl ) ) && ( hb.se == h.se ) &&
              ( Mat( hb.PNl ) == Mat( h.PNl ) ) && ( hb.pn == h.pn ) &&
              ( hb.PNp == h.PNp ) && ( hb.PNs == h.PNs );
  for( Index i = 0 ; same && ( i < 2 ) ; ++i )
   same = ( Mat( hb.SE[ i ] ) == Mat( h.SE[ i ] ) ) &&
          ( hb.SEb[ i ] == h.SEb[ i ] ) && ( hb.SEc[ i ] == h.SEc[ i ] );
  for( Index i = 0 ; same && ( i < 3 ) ; ++i )
   same = ( Mat( hb.PN[ i ] ) == Mat( h.PN[ i ] ) ) &&
          ( hb.PNb[ i ] == h.PNb[ i ] );
  CHECK( same );
  generate( *back );
  Data Db = D;
  Db.hse = { 7 , 5 };
  Db.hpn = { 3 , 2 , 1 };
  CHECK( conic_row_agrees( *back , Db , true , 0 , Vec( { 1 , -2 } ) ) &&
         conic_row_agrees( *back , Db , false , 0 , Vec( { 1 , -2 } ) ) );
  delete back;
  }
 std::cout << " the netCDF round trip"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // print(), the errors of load(), the HQPDistBlock
 e0 = errors;
 {
  std::ostringstream s0;
  HQPBlock pb;
  load( pb , conic_data() );
  pb.print( s0 );
  CHECK( s0.str().find( " hard rows: 0 equality, 0 inequality, 0 "
                        "quadratic\n conic hard rows: 2 sum-exp, 3 "
                        "p-norm\n" ) != std::string::npos );
  HQPBlock eb;
  Data E = conic_data();          // a weight that is not positive
  E.hSEc[ 0 ] = { 0.5 , 0 };
  CHECK( throws< std::invalid_argument >( [ & ]() { load( eb , E ); } ) );
  E = conic_data();               // a matrix with 3 columns
  E.hSE[ 1 ] = Mat::Zero( 1 , 3 );
  CHECK( throws< std::invalid_argument >( [ & ]() { load( eb , E ); } ) );
  E = conic_data();               // a b of the wrong size
  E.hPNb[ 1 ] = { 1 , 2 };
  CHECK( throws< std::invalid_argument >( [ & ]() { load( eb , E ); } ) );
  E = conic_data();               // p < 1
  E.hPNp[ 2 ] = 0.5;
  CHECK( throws< std::invalid_argument >( [ & ]() { load( eb , E ); } ) );
  E = conic_data();               // a missing p
  E.hPNp = { 3 , 1 };
  CHECK( throws< std::invalid_argument >( [ & ]() { load( eb , E ); } ) );
  E = conic_data();               // the linear terms of the wrong size
  E.hSEl = Mat::Zero( 1 , 2 );
  CHECK( throws< std::invalid_argument >( [ & ]() { load( eb , E ); } ) );
  HQPDistBlock dist;
  CHECK( throws< std::invalid_argument >( [ & ]() {
   dist.load( pb , 2 , { 0 , 1 } ); } ) );
  }
 std::cout << " print(), load() and HQPDistBlock"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// conic_data() with the quadratic hard rows of quad_data(), all the
// nonlinear hard rows strictly satisfied at x = 0 and all but the first
// p-norm one violated at x = ( 3 , 2 )

static Data cut_data( void )
{
 Data D = conic_data();
 const Data Q = quad_data();
 D.hQ = Q.hQ;
 D.hCq = Q.hCq;
 D.heq = Q.heq;
 return( D );
 }

/*--------------------------------------------------------------------------*/
// the abstract representation of block, its Constraint with stcc

static void generate( HQPBlock & block , Configuration * stcc )
{
 block.generate_abstract_variables();
 block.generate_abstract_constraints( stcc );
 block.generate_objective();
 }

/*--------------------------------------------------------------------------*/
// the coefficients of the cut c on the x of block, dense

static Vec cut_coefficients( const HQPBlock & block ,
                             const FRowConstraint & c )
{
 Vec a( block.get_num_var() , 0 );
 const auto lf = static_cast< const LinearFunction * >( c.get_function() );
 for( const auto & [ var , cf ] : lf->get_v_var() )
  a[ static_cast< const ColVariable * >( var ) - block.get_x().data() ] += cf;
 return( a );
 }

/*--------------------------------------------------------------------------*/
// a' x - rhs for the cut c at x

static double cut_slack( const HQPBlock & block , const FRowConstraint & c ,
                         const Vec & x )
{
 const Vec a = cut_coefficients( block , c );
 double v = - c.get_rhs();
 for( Index j = 0 ; j < x.size() ; ++j )
  v += a[ j ] * x[ j ];
 return( v );
 }

/*--------------------------------------------------------------------------*/
// the row of kind k and index i, with the gradient of the HQPBlock, of the
// rows of cut_data(), in the order in which the cuts are separated

struct CutRow {
 HQPBlock::hard_row_kind k;
 Index i;
 };

static const std::vector< CutRow > violated = {
 { HQPBlock::kQuadRow , 0 } , { HQPBlock::kQuadRow , 1 } ,
 { HQPBlock::kSumExpRow , 0 } , { HQPBlock::kSumExpRow , 1 } ,
 { HQPBlock::kPNormRow , 1 } , { HQPBlock::kPNormRow , 2 } };

/*--------------------------------------------------------------------------*/
// writes x in the ColVariable of block and the slacks of each level at x,
// so that the rows of the levels hold

static void set_point( HQPBlock & block , const Vec & x )
{
 auto & bx = x_of( block );
 for( Index j = 0 ; j < x.size() ; ++j )
  bx[ j ].set_value( x[ j ] );
 for( Index p = 0 ; p < block.get_num_levels() ; ++p ) {
  Vec v , w;
  block.level_slacks( p , v , w );
  block.set_slack_values( p , v , w );
  }
 }

/*--------------------------------------------------------------------------*/
// the point x0 + t ( x - x0 ), t in ( 0 , 1 ) where the row k i of block
// crosses its boundary, by bisection, g( x0 ) < u < g( x ) being assumed

static Vec crossing( const HQPBlock & block , HQPBlock::hard_row_kind k ,
                     Index i , const Vec & x0 , const Vec & x )
{
 const auto & h = block.get_hard_rows();
 const double u = ( k == HQPBlock::kQuadRow ) ? h.eq[ i ] :
                  ( k == HQPBlock::kSumExpRow ) ? h.se[ i ] : h.pn[ i ];
 Vec y( x.size() );
 auto at = [ & ]( double t ) {
  for( Index j = 0 ; j < x.size() ; ++j )
   y[ j ] = x0[ j ] + t * ( x[ j ] - x0[ j ] );
  return( block.hard_row_value( k , i , y ) - u );
  };
 double lo = 0 , hi = 1;
 for( int it = 0 ; it < 100 ; ++it ) {
  const double t = ( lo + hi ) / 2;
  ( at( t ) > 0 ? hi : lo ) = t;
  }
 at( hi );
 return( y );
 }

/*--------------------------------------------------------------------------*/

static void test_cut_rows( void )
{
 std::cout << "the cuts of the nonlinear hard rows" << std::endl;
 int e0 = errors;
 const Data D = cut_data();
 const Vec x0( { 0 , 0 } ) , xv( { 3 , 2 } );

 // the gradient against central differences, at a few points, the value
 // against the data
 {
  HQPBlock block;
  load( block , D );
  const Index m[] = { 2 , 2 , 3 };
  for( const Vec & x : { Vec( { 0.3 , -0.7 } ) , Vec( { 1 , -2 } ) ,
                         Vec( { -0.5 , 0.3 } ) , xv } )
   for( int h = 0 ; h < 3 ; ++h )
    for( Index i = 0 ; i < m[ h ] ; ++i ) {
     const auto k = HQPBlock::hard_row_kind( h );
     Vec g;
     const double v = block.hard_row_value( k , i , x , & g );
     if( h )
      CHECK( std::abs( v - conic_value( D , h == 1 , i , x ) ) <=
             1e-12 * ( 1 + std::abs( v ) ) );
     for( Index j = 0 ; j < 2 ; ++j ) {
      Vec a = x , b = x;
      a[ j ] += 1e-6;
      b[ j ] -= 1e-6;
      const double fd = ( block.hard_row_value( k , i , a ) -
                          block.hard_row_value( k , i , b ) ) / 2e-6;
      CHECK( std::abs( fd - g[ j ] ) <= 1e-6 * ( 1 + std::abs( g[ j ] ) ) );
      }
     }
  }
 std::cout << " the gradients" << ( errors == e0 ? " -> OK" : " -> KO" )
           << std::endl;

 // Kelley: no cut at x0, one for each violated row at xv, which is its
 // linearization there divided by the largest coefficient, again none
 e0 = errors;
 auto stcc = Configuration::deserialize( "static-cuts.txt" );
 HQPBlock block;
 load( block , D );
 generate( block , stcc );
 CHECK( block.has_quad_cuts() && block.get_hard_quad().empty() );
 CHECK( block.get_dynamic_constraint< FRowConstraint >( 1 ) ==
        & block.get_cut_rows() );
 auto s = new FakeSolver();
 block.register_Solver( s );
 const auto f = objective( block );
 set_point( block , x0 );
 CHECK( block.is_feasible( false ) && block.is_feasible( true ) );
 block.generate_dynamic_constraints();
 CHECK( block.get_cut_rows().empty() && ( count( s , f ).total() == 0 ) );
 set_point( block , xv );
 // the rows of the levels and the cuts, none, hold, the hard rows do not
 CHECK( ( ! block.is_feasible( false ) ) && block.is_feasible( true ) );
 block.generate_dynamic_constraints();
 ModCount c = count( s , f );
 CHECK( ( block.get_cut_rows().size() == violated.size() ) &&
        ( c.other == 1 ) && ( c.total() == 1 ) );
 CHECK( ! block.is_feasible( true ) );
 {
  auto it = block.get_cut_rows().begin();
  for( const auto & [ k , i ] : violated ) {
   const auto & h = block.get_hard_rows();
   const double u = ( k == HQPBlock::kQuadRow ) ? h.eq[ i ] :
                    ( k == HQPBlock::kSumExpRow ) ? h.se[ i ] : h.pn[ i ];
   Vec g;
   const double v = block.hard_row_value( k , i , xv , & g );
   double sc = 1 , gx = 0;
   for( Index j = 0 ; j < 2 ; ++j ) {
    sc = std::max( sc , std::abs( g[ j ] ) );
    gx += g[ j ] * xv[ j ];
    }
   const Vec a = cut_coefficients( block , *it );
   for( Index j = 0 ; j < 2 ; ++j )
    CHECK( std::abs( a[ j ] - g[ j ] / sc ) <= 1e-12 );
   CHECK( std::abs( it->get_rhs() - ( u - v + gx ) / sc ) <=
          1e-12 * ( 1 + std::abs( it->get_rhs() ) ) );
   CHECK( it->get_lhs() == -Inf< double >() );
   // it separates xv by the violation, scaled, and keeps x0
   CHECK( std::abs( cut_slack( block , *it , xv ) - ( v - u ) / sc ) <=
          1e-9 * ( 1 + v ) );
   CHECK( cut_slack( block , *it , x0 ) <= 0 );
   ++it;
   }
  }
 block.generate_dynamic_constraints();
 CHECK( ( block.get_cut_rows().size() == violated.size() ) &&
        ( count( s , f ).total() == 0 ) );
 std::cout << " the cuts of Kelley, no cut twice"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // a change of the right-hand sides shifts the cuts of the row: the cut
 // still separates xv by the new violation, scaled
 e0 = errors;
 {
  const auto & cuts = block.get_cut_rows();
  const auto q0 = cuts.begin() , p2 = std::prev( cuts.end() );
  const double sq = ( block.hard_row_value( HQPBlock::kQuadRow , 0 , xv ) -
                      3 ) / cut_slack( block , *q0 , xv );
  const double sp = ( block.hard_row_value( HQPBlock::kPNormRow , 2 , xv ) -
                      2 ) / cut_slack( block , *p2 , xv );
  block.set_hard_eq( { 3.5 , 1 } );
  block.set_hard_pn( { 4 , 1 , 2.5 } );
  c = count( s , f );
  CHECK( ( c.rhs == 2 ) && ( c.total() == 2 ) );
  CHECK( std::abs( cut_slack( block , *q0 , xv ) - ( block.hard_row_value(
          HQPBlock::kQuadRow , 0 , xv ) - 3.5 ) / sq ) <= 1e-9 );
  CHECK( std::abs( cut_slack( block , *p2 , xv ) - ( block.hard_row_value(
          HQPBlock::kPNormRow , 2 , xv ) - 2.5 ) / sp ) <= 1e-9 );
  block.set_hard_eq( { 3 , 1 } , eNoMod );
  block.set_hard_pn( { 4 , 1 , 2 } , eNoMod );
  CHECK( count( s , f ).total() == 0 );
  CHECK( std::abs( cut_slack( block , *q0 , xv ) - ( block.hard_row_value(
          HQPBlock::kQuadRow , 0 , xv ) - 3 ) / sq ) <= 1e-9 );
  }
 block.unregister_Solver( s );
 std::cout << " the right-hand sides shifted"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // Veinott, with and without the logarithmic form of the sum-exp rows:
 // from x0, found strictly satisfying all the rows, each cut is tangent at
 // the point where the segment to xv crosses its boundary, it separates xv
 // and keeps x0
 e0 = errors;
 for( const char * file : { "dynamic-boundary.txt" , "dynamic-log.txt" } ) {
  auto dycc = Configuration::deserialize( file );
  HQPBlock vb;
  load( vb , D );
  generate( vb , stcc );
  set_point( vb , x0 );
  vb.generate_dynamic_constraints( dycc );
  CHECK( vb.get_cut_rows().empty() );
  set_point( vb , xv );
  vb.generate_dynamic_constraints( dycc );
  CHECK( vb.get_cut_rows().size() == violated.size() );
  auto it = vb.get_cut_rows().begin();
  for( const auto & [ k , i ] : violated ) {
   const Vec xf = crossing( vb , k , i , x0 , xv );
   CHECK( std::abs( cut_slack( vb , *it , xf ) ) <= 1e-6 );
   CHECK( cut_slack( vb , *it , xv ) > 1e-3 );
   CHECK( cut_slack( vb , *it , x0 ) < 0 );
   ++it;
   }

  // the cuts hold on a grid of the points where the rows hold
  bool valid = true;
  for( int a = -30 ; a <= 30 ; ++a )
   for( int b = -30 ; b <= 30 ; ++b ) {
    const Vec x( { a / 10.0 , b / 10.0 } );
    auto ct = vb.get_cut_rows().begin();
    for( const auto & [ k , i ] : violated ) {
     const auto & h = vb.get_hard_rows();
     const double u = ( k == HQPBlock::kQuadRow ) ? h.eq[ i ] :
                      ( k == HQPBlock::kSumExpRow ) ? h.se[ i ] : h.pn[ i ];
     if( ( vb.hard_row_value( k , i , x ) <= u ) &&
         ( cut_slack( vb , *ct , x ) > 1e-12 ) )
      valid = false;
     ++ct;
     }
    }
  CHECK( valid );

  // the logarithmic form: a new u of the sum-exp row 1 (l = 0) shifts its
  // cut by log( u' / u ), scaled, that of row 0 (l != 0) removes its cut
  if( std::string( file ) == "dynamic-log.txt" ) {
   auto sv = new FakeSolver();
   vb.register_Solver( sv );
   const auto fv = objective( vb );
   const auto se1 = std::next( vb.get_cut_rows().begin() , 3 );
   const double r1 = se1->get_rhs();
   const Vec a1 = cut_coefficients( vb , *se1 );
   vb.set_hard_se( { 12 , 6 } );
   c = count( sv , fv );
   CHECK( ( c.rhs == 1 ) && ( c.other == 1 ) && ( c.total() == 2 ) );
   CHECK( vb.get_cut_rows().size() == violated.size() - 1 );
   // the gradient of the logarithmic form of row 1 is ( 1 , 1 ), scale 1
   CHECK( ( std::abs( a1[ 0 ] - 1 ) <= 1e-12 ) &&
          ( std::abs( a1[ 1 ] - 1 ) <= 1e-12 ) &&
          ( std::abs( se1->get_rhs() - r1 - std::log( 2.0 ) ) <= 1e-12 ) );
   vb.unregister_Solver( sv );
   delete sv;
   }
  delete dycc;
  }
 std::cout << " the cuts at the boundary, the logarithmic form"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the p-norm at z = 0: || x ||_2 + x_0 <= -1, violated at x = 0, gets
 // the cut x_0 <= -1 (w = 0); the quadratic rows of an HQPBlock with no
 // static_constraints are not separated, but is_feasible() sees them
 e0 = errors;
 {
  Data Z = small_data();
  Z.hPN = { Mat::Identity( 2 , 2 ) };
  Z.hPNb = { {} };
  Z.hPNp = { 2 };
  Z.hPNs = { 1 };
  Z.hPNl = Mat( 1 , 2 );
  Z.hPNl << 1 , 0;
  Z.hpn = { -1 };
  HQPBlock zb;
  load( zb , Z );
  generate( zb );
  Vec g;
  CHECK( ( zb.hard_row_value( HQPBlock::kPNormRow , 0 , x0 , & g ) == 0 ) &&
         ( g == Vec( { 1 , 0 } ) ) );
  set_point( zb , x0 );
  CHECK( ! zb.is_feasible( false ) );
  zb.generate_dynamic_constraints();
  CHECK( zb.get_cut_rows().size() == 1 );
  if( zb.get_cut_rows().size() == 1 ) {
   const auto & cut = zb.get_cut_rows().front();
   CHECK( ( cut_coefficients( zb , cut ) == Vec( { 1 , 0 } ) ) &&
          ( cut.get_rhs() == -1 ) );
   }

  HQPBlock qb;
  load( qb , quad_data() );
  generate( qb );
  CHECK( ! qb.has_quad_cuts() );
  set_point( qb , xv );
  qb.generate_dynamic_constraints();
  CHECK( qb.get_cut_rows().empty() && ( ! qb.is_feasible( false ) ) &&
         ( ! qb.is_feasible( true ) ) );
  set_point( qb , x0 );
  CHECK( qb.is_feasible( false ) && qb.is_feasible( true ) );
  }
 std::cout << " the p-norm at z = 0, the quadratic rows not as cuts"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 delete s;
 delete stcc;
 }

/*--------------------------------------------------------------------------*/
// the cuts of block, in their order, agree with those of fresh, separated
// at the same point from the new data

static bool cuts_agree( const HQPBlock & block , const HQPBlock & fresh ,
                        Index first , Index num )
{
 if( ( block.get_cut_rows().size() < first + num ) ||
     ( fresh.get_cut_rows().size() < first + num ) )
  return( false );
 auto a = std::next( block.get_cut_rows().begin() , first );
 auto b = std::next( fresh.get_cut_rows().begin() , first );
 for( Index h = 0 ; h < num ; ++h , ++a , ++b ) {
  const Vec ca = cut_coefficients( block , *a ) ,
            cb = cut_coefficients( fresh , *b );
  for( Index j = 0 ; j < ca.size() ; ++j )
   if( std::abs( ca[ j ] - cb[ j ] ) > 1e-12 )
    return( false );
  if( std::abs( a->get_rhs() - b->get_rhs() ) >
      1e-12 * ( 1 + std::abs( b->get_rhs() ) ) )
   return( false );
  }
 return( true );
 }

/*--------------------------------------------------------------------------*/
// the cuts of block hold on a grid of the points where their rows hold,
// rows[ h ] being the row of the cut h

static bool cuts_valid( const HQPBlock & block ,
                        const std::vector< CutRow > & rows )
{
 if( block.get_cut_rows().size() != rows.size() )
  return( false );
 const auto & h = block.get_hard_rows();
 for( int a = -30 ; a <= 30 ; ++a )
  for( int b = -30 ; b <= 30 ; ++b ) {
   const Vec x( { a / 10.0 , b / 10.0 } );
   auto ct = block.get_cut_rows().begin();
   for( const auto & [ k , i ] : rows ) {
    const double u = ( k == HQPBlock::kQuadRow ) ? h.eq[ i ] :
                     ( k == HQPBlock::kSumExpRow ) ? h.se[ i ] : h.pn[ i ];
    if( ( block.hard_row_value( k , i , x ) <= u ) &&
        ( cut_slack( block , *ct , x ) > 1e-12 ) )
     return( false );
    ++ct;
    }
   }
 return( true );
 }

/*--------------------------------------------------------------------------*/
// true if each implied row of block holds at each point of a grid where all
// the sum-exp and p-norm hard rows hold

static bool implied_rows_valid( const HQPBlock & block )
{
 const auto & h = block.get_hard_rows();
 for( int a = -30 ; a <= 30 ; a += 2 )
  for( int b = -30 ; b <= 30 ; b += 2 ) {
   const Vec x( { a / 10.0 , b / 10.0 } );
   bool in = true;
   for( Index i = 0 ; in && ( i < h.se.size() ) ; ++i )
    in = ( block.hard_row_value( HQPBlock::kSumExpRow , i , x ) <=
           h.se[ i ] );
   for( Index i = 0 ; in && ( i < h.pn.size() ) ; ++i )
    in = ( block.hard_row_value( HQPBlock::kPNormRow , i , x ) <=
           h.pn[ i ] );
   if( ! in )
    continue;
   for( const auto & r : block.get_implied_rows() )
    if( cut_slack( block , r , x ) > 1e-9 * ( 1 + std::abs( r.get_rhs() ) ) )
     return( false );
   }
 return( true );
 }

/*--------------------------------------------------------------------------*/
// the implied row of block with coefficients a, nullptr if none

static const FRowConstraint * implied_with( const HQPBlock & block ,
                                            const Vec & a )
{
 for( const auto & r : block.get_implied_rows() )
  if( cut_coefficients( block , r ) == a )
   return( & r );
 return( nullptr );
 }

/*--------------------------------------------------------------------------*/
// the implied rows of the terms: none where the rows hold, those of the
// violated terms only, each once, valid, shifted or removed by the setters

static void test_implied_rows( void )
{
 std::cout << "the implied rows of the terms" << std::endl;
 int e0 = errors;
 const Data D = cut_data();
 const Vec x0( { 0 , 0 } ) , xv( { 3 , 2 } );
 auto stcc = Configuration::deserialize( "static-implied.txt" );
 auto all = Configuration::deserialize( "dynamic-all.txt" );

 // none at a point where the rows hold
 HQPBlock block;
 load( block , D );
 generate( block , stcc );
 CHECK( block.has_implied() && block.get_implied_rows().empty() );
 CHECK( block.get_dynamic_constraint< FRowConstraint >( "hard_implied" ) ==
        & block.get_implied_rows() );
 set_point( block , x0 );
 block.generate_dynamic_constraints( all );
 CHECK( block.get_implied_rows().empty() );

 // at ( 3 , 2 ): term 1 of the sum-exp row 0 (a tangent, l = ( 0 , 1 )),
 // the one term of the sum-exp row 1, x_0 + x_1 <= log 3, term 0 of the
 // p-norm rows 1, 2 x_0 - x_1 + 0.5 <= 1 divided by 2, and 2, x_0 <= 2;
 // each one cuts the point off and holds where the rows do
 set_point( block , xv );
 block.generate_dynamic_constraints( all );
 CHECK( block.get_implied_rows().size() == 4 );
 for( const auto & r : block.get_implied_rows() )
  CHECK( cut_slack( block , r , xv ) > 0 );
 CHECK( implied_rows_valid( block ) );
 {
  const auto r1 = implied_with( block , { 1 , 1 } );
  const auto r2 = implied_with( block , { 1 , -0.5 } );
  const auto r3 = implied_with( block , { 1 , 0 } );
  CHECK( r1 && ( std::abs( r1->get_rhs() - std::log( 3.0 ) ) <= 1e-12 ) );
  CHECK( r2 && ( std::abs( r2->get_rhs() - 0.25 ) <= 1e-12 ) );
  CHECK( r3 && ( r3->get_rhs() == 2 ) );
  // the tangent: ( 0 , 2 + 1 / 8 ) x <= log 8 + 2 / 8 + 0.5 - log 2,
  // divided by 2.125
  const auto r0 = implied_with( block , { 0 , 1 } );
  CHECK( r0 && ( std::abs( r0->get_rhs() -
                           ( std::log( 4.0 ) + 0.75 ) / 2.125 ) <= 1e-12 ) );
  }
 // nothing twice, and the rule of the separation holds
 block.generate_dynamic_constraints( all );
 CHECK( block.get_implied_rows().size() == 4 );
 CHECK( block.cut_rows_hold( all ) );
 std::cout << " the implied rows of the violated terms"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the changes of the data: u of the sum-exp row 0 removes its tangent,
 // u and b of the sum-exp row 1 and b of the p-norm row 2 shift theirs,
 // l of the p-norm row 2 and of the sum-exp row 1 removes theirs
 e0 = errors;
 {
  auto s = new FakeSolver();
  block.register_Solver( s );
  block.set_hard_se( { 11 , 3 } );
  CHECK( block.get_implied_rows().size() == 3 );
  block.set_hard_se( { 11 , 5 } );
  block.set_hard_SEb( { { 0.1 , -0.5 } , { 0.4 } } );
  block.set_hard_PNb( { { 0 , 1 , -1 } , { 0.5 } , { 0.1 , 0 } } );
  CHECK( block.get_implied_rows().size() == 3 );
  const auto r1 = implied_with( block , { 1 , 1 } );
  const auto r3 = implied_with( block , { 1 , 0 } );
  CHECK( r1 && ( std::abs( r1->get_rhs() - std::log( 5.0 ) + 0.4 ) <=
                 1e-12 ) );
  CHECK( r3 && ( std::abs( r3->get_rhs() - 1.9 ) <= 1e-12 ) );
  CHECK( implied_rows_valid( block ) );
  Mat L = D.hPNl;
  L( 2 , 1 ) = 0.5;
  block.set_hard_PNl( sparse( L ) );
  CHECK( ( block.get_implied_rows().size() == 2 ) &&
         ( ! implied_with( block , { 1 , 0 } ) ) );
  Mat M = D.hSEl;
  M( 1 , 0 ) = 0.5;
  block.set_hard_SEl( sparse( M ) );
  CHECK( ( block.get_implied_rows().size() == 1 ) &&
         ( ! implied_with( block , { 1 , 1 } ) ) );
  CHECK( implied_rows_valid( block ) );
  block.unregister_Solver( s );
  delete s;
  }
 std::cout << " the implied rows after the changes of the data"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 delete all;
 delete stcc;
 }

/*--------------------------------------------------------------------------*/
// 2 columns, 2 levels: level 0 the inequality rows 2 ( x_0 - 0.5 ) <= 0
// (weight 2) and - x_1 <= 0, level 1 x_0 + x_1 = 0

static Data tol_form_data( void )
{
 Data D;
 D.n = 2;
 Mat C0( 2 , 2 ) , A1( 1 , 2 );
 C0 << 1 , 0 ,
       0 , -1;
 A1 << 1 , 1;
 D.A = { Mat( 0 , 2 ) , A1 };
 D.b = { {} , { 0 } };
 D.C = { C0 , Mat( 0 , 2 ) };
 D.d = { { 0.5 , 0 } , {} };
 D.wi = { { 2 , 1 } , {} };
 return( D );
 }

/*--------------------------------------------------------------------------*/
// the slacks that next_level() fixes by the forms of the rows, the setter
// and the netCDF format of the forms

static void test_tol_forms( void )
{
 std::cout << "the forms of the margins of the inequality rows"
           << std::endl;
 const int e0 = errors;
 const Data D = tol_form_data();
 const double tau = 1e-5 , delta = 0.03;

 // at ( 1.5 , -1 ), w* = ( 2 , 1 ); form 0 by default, then forms 2 and 1
 for( int h = 0 ; h < 2 ; ++h ) {
  HQPBlock block;
  load( block , D );
  if( h )
   block.set_ineq_tol_form( { 2 , 1 } );
  generate( block );
  block.reset_levels();
  auto & x = x_of( block );
  x[ 0 ].set_value( 1.5 );
  x[ 1 ].set_value( -1 );
  block.next_level( tau , eModBlck , delta );
  const double w0 = block.get_w()[ 0 ].get_value();
  const double w1 = block.get_w()[ 1 ].get_value();
  if( h ) {
   // t_0 = x_0 at most 1.5 + 0.03 * 1.5, and log t_1 at most log( 1.03 )
   // above its value
   CHECK( std::abs( w0 - ( 2 + delta * 2 * 1.5 + tau ) ) <= 1e-15 );
   CHECK( std::abs( w1 - ( 1 + std::log( 1 + delta ) + tau ) ) <= 1e-15 );
   }
  else {
   CHECK( std::abs( w0 - ( ( 1 + delta ) * 2 + tau ) ) <= 1e-15 );
   CHECK( std::abs( w1 - ( ( 1 + delta ) * 1 + tau ) ) <= 1e-15 );
   }
  }

 // a row that holds is fixed at tau in all the forms, and with delta = 0
 // the forms are the same
 for( int f = 0 ; f < 3 ; ++f ) {
  CHECK( HQPBlock::fixed_slack( 0 , tau , delta , f , 2 , 0.5 ) == tau );
  CHECK( HQPBlock::fixed_slack( 2 , tau , 0 , f , 2 , 0.5 ) == 2 + tau );
  }

 // the setter refuses a wrong size or form, all 0 is no form
 {
  HQPBlock block;
  load( block , D );
  CHECK( throws< std::invalid_argument >( [ & ]() {
   block.set_ineq_tol_form( { 1 } ); } ) );
  CHECK( throws< std::invalid_argument >( [ & ]() {
   block.set_ineq_tol_form( { 0 , 3 } ); } ) );
  block.set_ineq_tol_form( { 0 , 0 } );
  CHECK( block.get_ineq_tol_form().empty() );
  }

 // the netCDF round trip keeps the forms, a form 3 is refused
 {
  HQPBlock block;
  load( block , D );
  block.set_ineq_tol_form( { 2 , 1 } );
  const auto file = ( std::filesystem::temp_directory_path() /
                      "HQPBlock_unit_test_forms.nc4" ).string();
  block.serialize( file , eBlockFile );
  auto back = dynamic_cast< HQPBlock * >( Block::deserialize( file ) );
  std::filesystem::remove( file );
  CHECK( back && ( back->get_ineq_tol_form() ==
                   std::vector< unsigned char >( { 2 , 1 } ) ) );
  delete back;
  }
 refused( "a form 3" , D , []( netCDF::NcGroup & g ) {
  const signed char f[] = { 3 , 0 };
  g.addVar( "IneqTolForm" , netCDF::NcByte() ,
            g.getDim( "NumIneqRows" ) ).putVar( f );
  } );

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// the lazy linear hard inequality rows: none in the model at first, the
// most violated one at each separation, none twice, all checked on the
// data by is_feasible(), all removed when their data change

static void test_lazy_rows( void )
{
 std::cout << "the lazy hard rows" << std::endl;
 int e0 = errors;

 // 2 x_0 <= 3 and x_1 <= 1, violated by 3 and 4 at ( 3 , 5 )
 Data D = hard_data();
 D.hC << 2 , 0 ,
         0 , 1;
 auto stcc = Configuration::deserialize( "static-lazy.txt" );
 HQPBlock block;
 load( block , D );
 generate( block , stcc );
 CHECK( block.has_lazy_hard() && block.get_hard_ineq().empty() &&
        block.get_lazy_rows().empty() && ( block.get_hard_eq().size() == 1 ) );
 CHECK( block.get_dynamic_constraint< FRowConstraint >( 2 ) ==
        & block.get_lazy_rows() );
 auto s = new FakeSolver();
 block.register_Solver( s );
 const auto f = objective( block );

 // none at a point where they hold
 set_point( block , Vec( { 1 , 0.5 } ) );
 block.generate_dynamic_constraints();
 CHECK( block.get_lazy_rows().empty() && ( count( s , f ).total() == 0 ) );

 // the row of x_1 first, then that of x_0, then none
 set_point( block , Vec( { 3 , 5 } ) );
 CHECK( ( ! block.is_feasible( false ) ) && ( ! block.is_feasible( true ) ) );
 // violated rows out of the model: the separation is not over
 CHECK( ! block.cut_rows_hold() );
 for( Index h : { 1 , 0 } ) {
  block.generate_dynamic_constraints();
  const ModCount c = count( s , f );
  CHECK( ( c.other == 1 ) && ( c.total() == 1 ) );
  const auto & row = block.get_lazy_rows().back();
  Vec a( 2 );
  for( Index j = 0 ; j < 2 ; ++j )
   a[ j ] = D.hC( h , j );
  CHECK( ( cut_coefficients( block , row ) == a ) &&
         ( row.get_rhs() == D.hd[ h ] ) &&
         ( row.get_lhs() == -Inf< double >() ) );
  }
 block.generate_dynamic_constraints();
 CHECK( ( block.get_lazy_rows().size() == 2 ) &&
        ( count( s , f ).total() == 0 ) );
 // both in the model: whether x satisfies them is up to the inner Solver
 CHECK( block.cut_rows_hold() );
 std::cout << " the most violated first, none twice"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // a change of d removes them all, the next separation adds the violated
 e0 = errors;
 block.set_hard_d( { 3 , 10 } );
 CHECK( block.get_lazy_rows().empty() && ( count( s , f ).other == 1 ) );
 block.generate_dynamic_constraints();
 CHECK( block.get_lazy_rows().size() == 1 );
 count( s , f );
 set_point( block , Vec( { 1 , 0.5 } ) );
 CHECK( block.is_feasible( false ) && block.is_feasible( true ) );
 std::cout << " the rows removed by a change of the data"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the rows with a single nonzero as bounds: x_0 <= 1.5 and x_1 <= 1,
 // never separated, which follow the data
 e0 = errors;
 {
  auto bcc = Configuration::deserialize( "static-bounds.txt" );
  HQPBlock bb;
  load( bb , D );
  generate( bb , bcc );
  const auto & bx = bb.get_hard_bounds();
  CHECK( ( bx.size() == 2 ) &&
         ( bb.get_static_constraint_v< BoxConstraint >( "hard_bounds" ) ==
           & bx ) );
  if( bx.size() == 2 )
   CHECK( ( bx[ 0 ].get_lhs() == -Inf< double >() ) &&
          ( bx[ 0 ].get_rhs() == 1.5 ) &&
          ( bx[ 1 ].get_lhs() == -Inf< double >() ) &&
          ( bx[ 1 ].get_rhs() == 1 ) );
  auto sb = new FakeSolver();
  bb.register_Solver( sb );
  const auto fb = objective( bb );
  set_point( bb , Vec( { 3 , 5 } ) );
  CHECK( ! bb.is_feasible( true ) );
  bb.generate_dynamic_constraints();
  CHECK( bb.get_lazy_rows().empty() && ( count( sb , fb ).total() == 0 ) );
  bb.set_hard_d( { 4 , 1 } );
  CHECK( ( count( sb , fb ).total() == 1 ) && ( bx[ 0 ].get_rhs() == 2 ) );
  bb.unregister_Solver( sb );
  delete sb;
  delete bcc;

  auto acc = Configuration::deserialize( "static-bounds-alone.txt" );
  HQPBlock ab;
  load( ab , D );
  CHECK( throws< std::invalid_argument >( [ & ]() {
   generate( ab , acc ); } ) );
  delete acc;
  }
 std::cout << " the rows with a single nonzero as bounds"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 block.unregister_Solver( s );
 delete s;
 delete stcc;
 }

/*--------------------------------------------------------------------------*/
// small_data() with the single sum-exp hard row c exp( x_0 ) - x_1 <= 0,
// the epigraph of c exp( x_0 ), whose right-hand side is 0 at any scale c

static Data epigraph_data( double c )
{
 Data D = small_data();
 Mat S( 1 , 2 );
 S << 1 , 0;
 D.hSE = { S };
 D.hSEb = { { 0 } };
 D.hSEc = { { c } };
 D.hSEl = Mat( 1 , 2 );
 D.hSEl << 0 , -1;
 D.hse = { 0 };
 return( D );
 }

/*--------------------------------------------------------------------------*/
// the violation of the nonlinear hard rows relative to their scale, with
// tau = 1e-6 for the cuts and tau_L = 1e-3 for the lazy rows
// (dynamic-tol.txt)

static void test_relative_violation( void )
{
 std::cout << "the violation of the hard rows relative to their scale"
           << std::endl;
 int e0 = errors;
 auto dycc = Configuration::deserialize( "dynamic-tol.txt" );
 auto fabs = Configuration::deserialize( "feasible-abs.txt" );
 auto frel = Configuration::deserialize( "feasible-rel.txt" );
 const auto k = HQPBlock::kSumExpRow;

 // 1000 exp( x_0 ) - x_1 <= 0 at ( 0 , 1000 - 1e-4 ): violated by 1e-4,
 // 1e-7 of its scale 1000, which an absolute 1e-6 would cut and the
 // relative one does not; at ( 0 , 1000 - 1e-2 ), 1e-5 of the scale, it
 // is cut
 {
  HQPBlock block;
  load( block , epigraph_data( 1000 ) );
  generate( block , nullptr );
  auto s = new FakeSolver();
  block.register_Solver( s );
  const Vec x( { 0 , 1000 - 1e-4 } );
  double v , sc;
  const double rv = block.hard_row_violation( k , 0 , x , & v , & sc );
  CHECK( ( std::abs( v - 1e-4 ) <= 1e-9 ) &&
         ( std::abs( sc - 1000 ) <= 1e-9 ) &&
         ( std::abs( rv - 1e-7 ) <= 1e-12 ) );
  set_point( block , x );
  CHECK( ( ! block.is_feasible( false , fabs ) ) &&
         block.is_feasible( false , frel ) );
  CHECK( block.cut_rows_hold( dycc ) );
  block.generate_dynamic_constraints( dycc );
  CHECK( block.get_cut_rows().empty() );
  set_point( block , Vec( { 0 , 1000 - 1e-2 } ) );
  CHECK( ! block.cut_rows_hold( dycc ) );
  block.generate_dynamic_constraints( dycc );
  CHECK( block.get_cut_rows().size() == 1 );
  block.unregister_Solver( s );
  delete s;
  }
 std::cout << " a row of scale 1000" << ( errors == e0 ? " -> OK" : " -> KO" )
           << std::endl;

 // 0.5 exp( x_0 ) - x_1 <= 0 at ( 0 , 0.5 - 2e-6 ): below 1 the scale is
 // 1, and the violation the absolute one, which is cut
 e0 = errors;
 {
  HQPBlock block;
  load( block , epigraph_data( 0.5 ) );
  generate( block , nullptr );
  auto s = new FakeSolver();
  block.register_Solver( s );
  const Vec x( { 0 , 0.5 - 2e-6 } );
  double sc;
  const double rv = block.hard_row_violation( k , 0 , x , nullptr , & sc );
  CHECK( ( sc == 1 ) && ( std::abs( rv - 2e-6 ) <= 1e-12 ) );
  set_point( block , x );
  CHECK( ( ! block.is_feasible( false , fabs ) ) &&
         ( ! block.is_feasible( false , frel ) ) );
  CHECK( ! block.cut_rows_hold( dycc ) );
  block.generate_dynamic_constraints( dycc );
  CHECK( block.get_cut_rows().size() == 1 );
  block.unregister_Solver( s );
  delete s;
  }
 std::cout << " a row of scale below 1"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // exp( x_0 ) - x_1 <= + infinity: the scale is infinite and the row is
 // never violated, its relative violation being - infinity
 e0 = errors;
 {
  Data D = epigraph_data( 1 );
  D.hse = { std::numeric_limits< double >::infinity() };
  HQPBlock block;
  load( block , D );
  generate( block , nullptr );
  auto s = new FakeSolver();
  block.register_Solver( s );
  const Vec x( { 0 , 0 } );
  const double rv = block.hard_row_violation( k , 0 , x );
  CHECK( std::isinf( rv ) && ( rv < 0 ) );
  set_point( block , x );
  CHECK( block.is_feasible( false , frel ) );
  CHECK( block.cut_rows_hold( dycc ) );
  block.generate_dynamic_constraints( dycc );
  CHECK( block.get_cut_rows().empty() );
  block.unregister_Solver( s );
  delete s;
  }
 std::cout << " a row of right-hand side + infinity"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the lazy row x_0 <= 3 violated by 3e-4, 1e-4 relative: within tau_L,
 // not separated, and separated with the single tolerance 1e-9 of
 // dynamic-age.txt
 e0 = errors;
 {
  Data D = hard_data();
  D.hC << 1 , 0 ,
          0 , 1;
  D.hd = { 3 , 10 };
  auto stcc = Configuration::deserialize( "static-lazy.txt" );
  auto age = Configuration::deserialize( "dynamic-age.txt" );
  HQPBlock block;
  load( block , D );
  generate( block , stcc );
  auto s = new FakeSolver();
  block.register_Solver( s );
  set_point( block , Vec( { 3 + 3e-4 , 0.5 } ) );
  CHECK( block.cut_rows_hold( dycc ) );
  block.generate_dynamic_constraints( dycc );
  CHECK( block.get_lazy_rows().empty() );
  CHECK( ! block.cut_rows_hold( age ) );
  block.generate_dynamic_constraints( age );
  CHECK( block.get_lazy_rows().size() == 1 );
  block.unregister_Solver( s );
  delete s;
  delete age;
  delete stcc;
  }
 std::cout << " the lazy rows at their own tolerance"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 delete frel;
 delete fabs;
 delete dycc;
 }

/*--------------------------------------------------------------------------*/
// the setters of the linear terms and of the shifts of the nonlinear hard
// rows, on their FRowConstraint and on their cuts

static void test_hard_setters( void )
{
 std::cout << "the setters of the nonlinear hard rows" << std::endl;
 int e0 = errors;

 // the linear part of the quadratic rows in their QuadFunction: row 0
 // changes a coefficient, row 1 gets x_0
 {
  Data D = quad_data();
  HQPBlock block;
  load( block , D );
  generate( block );
  auto s = new FakeSolver();
  block.register_Solver( s );
  const auto f = objective( block );
  block.set_hard_Cq( sparse( D.hCq ) );
  CHECK( count( s , f ).total() == 0 );
  D.hCq << 1 , 2 ,
           0.5 , 0;
  block.set_hard_Cq( sparse( D.hCq ) );
  ModCount c = count( s , f );
  CHECK( ( c.coeff == 1 ) && ( c.added == 1 ) && ( c.total() == 2 ) );
  for( const Vec & x : { Vec( { 0 , 0 } ) , Vec( { 1 , -2 } ) ,
                         Vec( { -0.5 , 3 } ) } )
   for( Index i = 0 ; i < 2 ; ++i )
    CHECK( quad_row_agrees( block , D , i , x ) );
  D.hCq( 0 , 0 ) = -1;
  block.set_hard_Cq( sparse( D.hCq ) , eNoMod );
  CHECK( count( s , f ).total() == 0 );
  CHECK( quad_row_agrees( block , D , 0 , Vec( { 1 , -2 } ) ) );
  block.set_hard_Cq( block.get_hard_rows().Cq );
  const Vec e = block.get_hard_rows().eq;
  block.set_hard_eq( block.get_hard_rows().eq );
  CHECK( ( count( s , f ).total() == 0 ) &&
         ( block.get_hard_rows().eq == e ) );
  CHECK( throws< std::invalid_argument >( [ & ]() {
   block.set_hard_Cq( sparse( Mat( 1 , 2 ) ) ); } ) );
  block.unregister_Solver( s );
  delete s;
  }
 std::cout << " the QuadFunction" << ( errors == e0 ? " -> OK" : " -> KO" )
           << std::endl;

 // the cuts of Kelley at xv: a change of the linear terms gives the cuts
 // that the new data give at xv, a change of b of a p-norm row shifts its
 // cut by s w'( b - b' ), scaled, one of b of a sum-exp row removes it
 e0 = errors;
 auto stcc = Configuration::deserialize( "static-cuts.txt" );
 const Vec x0( { 0 , 0 } ) , xv( { 3 , 2 } );
 Data D = cut_data();
 HQPBlock block;
 load( block , D );
 generate( block , stcc );
 set_point( block , xv );
 block.generate_dynamic_constraints();
 CHECK( block.get_cut_rows().size() == violated.size() );
 auto s = new FakeSolver();
 block.register_Solver( s );
 const auto f = objective( block );
 const auto fresh_agrees = [ & ]( Index first , Index num ) {
  HQPBlock fb;
  load( fb , D );
  generate( fb , stcc );
  set_point( fb , xv );
  fb.generate_dynamic_constraints();
  return( cuts_agree( block , fb , first , num ) );
  };

 // quadratic row 0: gradient ( 9 , 10 ) -> ( 9 , 13 ), scale 10 -> 13;
 // row 1: ( 0 , 4 ) -> ( 0.5 , 4 ), x_0 added, scale 4
 D.hCq << 1 , 2 ,
          0.5 , 0;
 block.set_hard_Cq( sparse( D.hCq ) );
 ModCount c = count( s , f );
 CHECK( ( c.coeff == 1 ) && ( c.rhs == 1 ) && ( c.added == 1 ) &&
        ( c.total() == 3 ) );
 CHECK( fresh_agrees( 0 , 6 ) );

 // p-norm row 1, | 2 x_0 - x_1 + 0.5 | + 0.5 x_0 <= 1
 D.hPNl( 1 , 0 ) = 0.5;
 block.set_hard_PNl( sparse( D.hPNl ) );
 c = count( s , f );
 CHECK( ( c.coeff == 1 ) && ( c.total() <= 2 ) );
 CHECK( fresh_agrees( 0 , 6 ) );

 // sum-exp row 1, exp( x_0 + x_1 ) + 0.2 x_1 <= 3
 D.hSEl( 1 , 1 ) = 0.2;
 block.set_hard_SEl( sparse( D.hSEl ) );
 c = count( s , f );
 CHECK( ( c.coeff == 1 ) && ( c.total() <= 2 ) );
 CHECK( fresh_agrees( 0 , 6 ) );
 CHECK( cuts_valid( block , violated ) );

 // p-norm row 2, || x + b ||_2 <= 2: w = ( 3 , 2 ) / sqrt( 13 ), scale 1
 const auto p2 = std::prev( block.get_cut_rows().end() );
 const double sl = cut_slack( block , *p2 , xv );
 block.set_hard_PNb( { D.hPNb[ 0 ] , D.hPNb[ 1 ] , { 0.3 , -0.2 } } );
 D.hPNb[ 2 ] = { 0.3 , -0.2 };
 c = count( s , f );
 CHECK( ( c.rhs == 1 ) && ( c.total() == 1 ) );
 CHECK( std::abs( cut_slack( block , *p2 , xv ) - sl -
                  0.5 / std::sqrt( 13.0 ) ) <= 1e-12 );
 CHECK( conic_row_agrees( block , D , false , 2 , xv ) );
 CHECK( cuts_valid( block , violated ) );
 block.set_hard_PNb( block.get_hard_rows().PNb );
 CHECK( count( s , f ).total() == 0 );

 // sum-exp row 0: its cut goes, the others stay
 block.set_hard_SEb( { { 0.2 , -0.5 } , {} } );
 D.hSEb[ 0 ] = { 0.2 , -0.5 };
 c = count( s , f );
 CHECK( ( c.other == 1 ) && ( c.total() == 1 ) );
 CHECK( block.get_cut_rows().size() == violated.size() - 1 );
 CHECK( conic_row_agrees( block , D , true , 0 , xv ) );
 CHECK( block.get_hard_rows().SEb[ 1 ] == Vec( { 0 } ) );
 std::vector< CutRow > left = violated;
 left.erase( left.begin() + 2 );
 CHECK( cuts_valid( block , left ) );

 // the new rows: x0 satisfies them and the cuts, xv neither
 set_point( block , x0 );
 CHECK( block.is_feasible( false ) && block.is_feasible( true ) );
 set_point( block , xv );
 CHECK( ( ! block.is_feasible( false ) ) && ( ! block.is_feasible( true ) ) );

 // a new separation at xv adds a cut for sum-exp row 0 and one for
 // p-norm row 2, whose shifted cut is not that of b' at xv; the cuts of
 // the changed linear terms are those of the new data there: none
 block.generate_dynamic_constraints();
 CHECK( block.get_cut_rows().size() == violated.size() + 1 );
 count( s , f );

 // no Modification with eNoMod, the errors of size
 D.hCq( 1 , 1 ) = 1;
 block.set_hard_Cq( sparse( D.hCq ) , eNoMod );
 block.set_hard_PNb( { {} , { 0.5 } , {} } , eNoMod );
 CHECK( count( s , f ).total() == 0 );
 CHECK( block.get_hard_rows().PNb[ 0 ] == Vec( { 0 , 0 , 0 } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_hard_PNb( { {} , {} } ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_hard_PNb( { {} , { 1 , 2 } , {} } ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_hard_SEb( { {} } ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_hard_SEl( sparse( Mat( 2 , 3 ) ) ); } ) );
 CHECK( throws< std::invalid_argument >( [ & ]() {
  block.set_hard_PNl( sparse( Mat( 2 , 2 ) ) ); } ) );
 block.unregister_Solver( s );
 delete s;
 std::cout << " the cuts of Kelley" << ( errors == e0 ? " -> OK" : " -> KO" )
           << std::endl;

 // the logarithmic form of the sum-exp rows: a new l of row 1 removes its
 // cut; before the abstract representation, only the data change
 e0 = errors;
 {
  auto dycc = Configuration::deserialize( "dynamic-log.txt" );
  const Data L = cut_data();
  HQPBlock lb;
  load( lb , L );
  generate( lb , stcc );
  set_point( lb , xv );
  lb.generate_dynamic_constraints( dycc );
  CHECK( lb.get_cut_rows().size() == violated.size() );
  auto sv = new FakeSolver();
  lb.register_Solver( sv );
  const auto fl = objective( lb );
  Mat SEl = L.hSEl;
  SEl( 1 , 0 ) = 0.1;
  lb.set_hard_SEl( sparse( SEl ) );
  ModCount cl = count( sv , fl );
  CHECK( ( cl.other == 1 ) && ( cl.total() == 1 ) );
  CHECK( lb.get_cut_rows().size() == violated.size() - 1 );
  lb.unregister_Solver( sv );
  delete sv;
  delete dycc;

  Data N = cut_data();
  HQPBlock nb;
  load( nb , N );
  N.hPNb[ 0 ] = { 1 , 0 , 0 };
  N.hSEl( 0 , 0 ) = 1;
  nb.set_hard_PNb( N.hPNb );
  nb.set_hard_SEl( sparse( N.hSEl ) );
  CHECK( conic_row_agrees( nb , N , false , 0 , xv ) &&
         conic_row_agrees( nb , N , true , 0 , xv ) );
  }
 std::cout << " the logarithmic form, no abstract representation"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 delete stcc;
 }

/*--------------------------------------------------------------------------*/
/*--------------------- THE SCALE OF THE LEVELS ----------------------------*/
/*--------------------------------------------------------------------------*/
// an HQPStageSolver whose upper bound is not the value of the level, as
// that of a Solver that only bounds it (e.g., a Lagrangian dual one), which
// records the scale of the Objective of the HQPBlock at each compute()

class BoundStageSolver : public HQPStageSolver
{
 public:

 int compute( bool changedvars = true ) override {
  scales.push_back( static_cast< HQPBlock * >( get_Block() )
		    ->get_objective_scale() );
  return( HQPStageSolver::compute( changedvars ) );
  }

 OFValue get_ub( void ) override { return( Inf< OFValue >() ); }

 static std::vector< double > scales;

 SMSpp_insert_in_factory_h;
 };

std::vector< double > BoundStageSolver::scales;

SMSpp_insert_in_factory_cpp_0( BoundStageSolver );

/*--------------------------------------------------------------------------*/
// HQPSolver with intLevelScale (level-scale.txt) on the integrator, whose
// inner Solver has no upper bound: the scale of each level is the inverse
// of the value of its Objective at the solution, i.e., that of its slacks
// (0, 0, 0, 9/2, 1/2) plus those of the fixed slacks of the levels above
// (9/2 for the last one), taken from the first compute() by the second
// one, which gives the same values

static void test_level_scale( void )
{
 std::cout << "HQPSolver with the scale of the levels" << std::endl;
 const int e0 = errors;

 HQPBlock block;
 load( block , integrator_data() );
 generate( block );
 auto c = Configuration::deserialize( "level-scale.txt" );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c );
 CHECK( bsc );
 if( ! bsc ) {
  delete c;
  return;
  }
 bsc->apply( &block );
 delete c;
 HQPSolver * s = nullptr;
 for( auto x : block.get_registered_solvers() )
  if( ( s = dynamic_cast< HQPSolver * >( x ) ) )
   break;
 CHECK( s );

 for( int run = 0 ; s && ( run < 2 ) ; ++run ) {
  BoundStageSolver::scales.clear();
  CHECK( s->compute() == Solver::kOK );
  std::vector< double > val;
  for( Index p = 0 ; p < s->get_num_solved_levels() ; ++p )
   val.push_back( s->get_level_value( p ) );
  CHECK( values_are( val , { 0 , 0 , 0 , 4.5 , 0.5 } , 1e-7 ) );
  const auto & sc = BoundStageSolver::scales;
  if( run ) {
   CHECK( sc.size() == 5 );
   CHECK( ( sc.size() == 5 ) && ( std::abs( sc[ 3 ] * 4.5 - 1 ) < 1e-6 ) &&
	  ( std::abs( sc[ 4 ] * 5 - 1 ) < 1e-6 ) );
   }
  }

 block.unregister_Solvers( true );
 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// the HQPSolver of the BlockSolverConfig in file (by default the
// HQPDAQPSolver of daqp.txt) attached to block (nullptr if none)

static HQPSolver * attach_daqp( HQPBlock & block ,
                                const char * file = "daqp.txt" )
{
 auto c = Configuration::deserialize( file );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c );
 CHECK( bsc );
 if( bsc )
  bsc->apply( & block );
 delete c;
 for( auto x : block.get_registered_solvers() )
  if( auto s = dynamic_cast< HQPSolver * >( x ) )
   return( s );
 return( nullptr );
 }

/*--------------------------------------------------------------------------*/
// true if s, after a compute(), has the values of the levels, up to vtol
// relative, and the x, up to the largest of vtol and 1e-6, of a new Solver
// of file (by default the HQPDAQPSolver of daqp.txt) on a new HQPBlock out
// of D (generated with stcc); if not, what differs is printed

static bool daqp_agrees( HQPSolver * s , const Data & D ,
                         Configuration * stcc = nullptr ,
                         const char * file = "daqp.txt" ,
                         double vtol = 1e-8 )
{
 HQPBlock block;
 load( block , D );
 generate( block , stcc );
 auto f = attach_daqp( block , file );
 if( ! f )
  return( false );
 const int sf = f->compute();
 const int ss = s->compute();
 bool ok = ( sf == Solver::kOK ) && ( ss == Solver::kOK ) &&
           ( f->get_num_solved_levels() == s->get_num_solved_levels() );
 for( Index p = 0 ; ok && ( p < f->get_num_solved_levels() ) ; ++p ) {
  const double v = f->get_level_value( p );
  ok = std::abs( s->get_level_value( p ) - v ) <=
       vtol * std::max( 1.0 , std::abs( v ) );
  }
 double dx = 0;
 if( ok ) {
  const Index P = f->get_num_solved_levels() - 1;
  const auto & x = f->get_level_x( P );
  const auto & y = s->get_level_x( P );
  for( Index j = 0 ; j < x.size() ; ++j )
   dx = std::max( dx , std::abs( x[ j ] - y[ j ] ) );
  ok = dx <= std::max( 1e-6 , vtol );
  }
 if( ! ok ) {
  std::cout << "  the new one: status " << sf << ", "
            << f->get_num_solved_levels() << " levels; the changed one: "
            << "status " << ss << ", " << s->get_num_solved_levels()
            << " levels; values";
  const Index P = std::min( f->get_num_solved_levels() ,
                            s->get_num_solved_levels() );
  std::cout << std::setprecision( 17 );
  for( Index p = 0 ; p < P ; ++p )
   std::cout << " " << f->get_level_value( p ) << " vs "
             << s->get_level_value( p );
  std::cout << std::setprecision( 6 ) << "; |x - y| " << dx << std::endl;
  }
 block.unregister_Solvers( true );
 return( ok );
 }

/*--------------------------------------------------------------------------*/
// HQPDAQPSolver (daqp.txt) after changes of the data, against a new one on
// the changed data: on the edge hierarchy, the empty inequality row of level
// 1 made nonzero and then empty again, and the empty row of the equality
// task of level 0 made nonzero; on the small hierarchy with the hard rows,
// the matrix of the hard inequality rows, also when they are lazy and none
// is in the model yet, i.e., when only the HQPBlockMod tells the change

static void test_daqp( void )
{
 std::cout << "HQPDAQPSolver after changes of the data" << std::endl;
 if( ! Solver::has_Solver( "HQPDAQPSolver" ) ) {
  std::cout << " -> skipped, no DAQP" << std::endl;
  return;
  }
 const int e0 = errors;

 {
  Data D = edge_data();
  HQPBlock block;
  load( block , D );
  generate( block );
  auto s = attach_daqp( block );
  CHECK( s );
  if( s ) {
   CHECK( daqp_agrees( s , D ) );
   D.C[ 1 ]( 0 , 0 ) = 1;
   block.set_C( 1 , sparse( D.C[ 1 ] ) );
   CHECK( daqp_agrees( s , D ) );
   D.A[ 0 ]( 1 , 1 ) = 1;
   D.A[ 0 ]( 1 , 2 ) = 1;
   block.set_A( 0 , sparse( D.A[ 0 ] ) );
   CHECK( daqp_agrees( s , D ) );
   D.C[ 1 ]( 0 , 0 ) = 0;
   block.set_C( 1 , sparse( D.C[ 1 ] ) );
   CHECK( daqp_agrees( s , D ) );
   }
  block.unregister_Solvers( true );
  }

 // x_1 <= 1 / 4 binding, x_0 - x_1 = 1 / 2 a hard equality
 Mat C( 2 , 2 );
 C << 2 , 0 ,
      0 , 4;
 for( int lazy = 0 ; lazy < 2 ; ++lazy ) {
  Data D = hard_data();
  auto stcc = lazy ? Configuration::deserialize( "static-lazy.txt" ) :
                     nullptr;
  HQPBlock block;
  load( block , D );
  generate( block , stcc );
  auto s = attach_daqp( block );
  CHECK( s );
  if( s ) {
   CHECK( daqp_agrees( s , D , stcc ) );
   CHECK( ( ! lazy ) || block.get_lazy_rows().empty() );
   D.hC = C;
   block.set_hard_C( sparse( C ) );
   CHECK( daqp_agrees( s , D , stcc ) );
   }
  block.unregister_Solvers( true );
  delete stcc;
  }

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// HQPDAQPSolver with intEqReduction (daqp-eqred.txt) against one without
// (daqp.txt) on the same data: the edge hierarchy, the small one with the
// hard rows, the integrator, and the hard rows with a level of two
// dependent equality rows, one of which is also a multiple of the hard
// equality row, which leave x_0 - x_1 = 1 / 2 and one degree of freedom;
// then after a change of the right-hand sides of the equality rows, which
// sets the workspace up anew; the values and x are held to 1e-5, as the one
// without fixes the slacks of the equality rows up to the primal tolerance
// of DAQP, by which the next levels may move them, rather than exactly

static void test_daqp_eqred( void )
{
 std::cout << "HQPDAQPSolver eliminating the equality rows" << std::endl;
 if( ! Solver::has_Solver( "HQPDAQPSolver" ) ) {
  std::cout << " -> skipped, no DAQP" << std::endl;
  return;
  }
 const int e0 = errors;

 Data dep = hard_data();
 dep.A[ 0 ].resize( 2 , 2 );
 dep.A[ 0 ] << 1 , -1 ,
               2 , -2;
 dep.b[ 0 ] = { 0.5 , 1 };
 Mat A1( 1 , 2 );
 A1 << 1 , 1;
 dep.A[ 1 ] = A1;
 dep.b[ 1 ] = { 1 };

 for( Data D : { edge_data() , hard_data() , integrator_data() , dep } ) {
  HQPBlock block;
  load( block , D );
  generate( block );
  auto s = attach_daqp( block , "daqp-eqred.txt" );
  CHECK( s );
  if( s ) {
   CHECK( daqp_agrees( s , D , nullptr , "daqp.txt" , 1e-5 ) );
   for( Index p = 0 ; p < D.b.size() ; ++p )
    if( ! D.b[ p ].empty() ) {
     for( auto & bi : D.b[ p ] )
      bi += 0.25;
     block.set_b( p , D.b[ p ] );
     }
   CHECK( daqp_agrees( s , D , nullptr , "daqp.txt" , 1e-5 ) );
   }
  block.unregister_Solvers( true );
  }

 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// HQPSolver with intMergeZero (merge-zero.txt) on the integrator: the
// second compute() merges levels 0 to 2, zero at the first one, into level
// 3, with the same values; then level 1 is made nonzero (x_0 >= 2 against
// x_0 <= 1), so that level 3 with the merged ones is infeasible and the
// cascade is solved anew, with the values of a new HQPSolver

static void test_merge_zero( void )
{
 std::cout << "HQPSolver merging the levels zero before" << std::endl;
 const int e0 = errors;

 Data D = integrator_data();
 HQPBlock block;
 load( block , D );
 generate( block );
 auto s = attach_daqp( block , "merge-zero.txt" );
 CHECK( s );
 for( int run = 0 ; s && ( run < 2 ) ; ++run ) {
  CHECK( s->compute() == Solver::kOK );
  std::vector< double > val;
  for( Index p = 0 ; p < s->get_num_solved_levels() ; ++p )
   val.push_back( s->get_level_value( p ) );
  CHECK( values_are( val , { 0 , 0 , 0 , 4.5 , 0.5 } , 1e-7 ) );
  }
 if( s ) {
  D.d[ 1 ] = { 1 , -2 , 1 , 1 };
  block.set_d( 1 , D.d[ 1 ] );
  CHECK( daqp_agrees( s , D , nullptr , "merge-zero.txt" , 1e-7 ) );
  }

 block.unregister_Solvers( true );
 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// the values of the auxiliary columns of the lifted rows of block at x
// that make each term hold with equality, t = || z ||_p for a p-norm row,
// which follows its get_lift_terms() columns (none for a 2-norm row in the
// cone form)

static Vec exact_aux( const HQPBlock & block , const Vec & x )
{
 Vec a( block.get_lift_vars().size() , 0 );
 const auto & h = block.get_hard_rows();
 const auto zk = []( const HQPBlock::SparseMatrix & M , const Vec & b ,
                     Index k , const Vec & x ) {
  double z = b[ k ];
  for( HQPBlock::SparseMatrix::InnerIterator it( M , k ) ; it ; ++it )
   z += it.value() * x[ it.col() ];
  return( z );
  };
 for( Index i = 0 ; i < h.eq.size() ; ++i )
  if( block.is_lifted( HQPBlock::kQuadRow , i ) ) {
   Index t = block.get_lift_first( HQPBlock::kQuadRow , i );
   for( Index j = 0 ; j < Index( h.Q[ i ].rows() ) ; ++j )
    if( h.Q[ i ].coeff( j , j ) != 0 )
     a[ t++ ] = h.Q[ i ].coeff( j , j ) * x[ j ] * x[ j ] / 2;
   }
 for( Index i = 0 ; i < h.se.size() ; ++i )
  if( block.is_lifted( HQPBlock::kSumExpRow , i ) ) {
   const Index f = block.get_lift_first( HQPBlock::kSumExpRow , i );
   for( Index k = 0 ; k < Index( h.SE[ i ].rows() ) ; ++k )
    a[ f + k ] = h.SEc[ i ][ k ] * std::exp( zk( h.SE[ i ] , h.SEb[ i ] , k ,
                                                 x ) );
   }
 for( Index i = 0 ; i < h.pn.size() ; ++i )
  if( block.is_lifted( HQPBlock::kPNormRow , i ) ) {
   const Index f = block.get_lift_first( HQPBlock::kPNormRow , i );
   const Index m = h.PN[ i ].rows();
   const Index nt = block.get_lift_terms( HQPBlock::kPNormRow , i );
   const double p = h.PNp[ i ];
   double t = 0;
   for( Index k = 0 ; k < m ; ++k )
    t += std::pow( std::abs( zk( h.PN[ i ] , h.PNb[ i ] , k , x ) ) , p );
   t = std::pow( t , 1 / p );
   a[ f + nt ] = t;
   for( Index k = 0 ; ( t > 0 ) && ( k < nt ) ; ++k ) {
    const double z = std::abs( zk( h.PN[ i ] , h.PNb[ i ] , k , x ) );
    a[ f + k ] = z * std::pow( z / t , p - 1 );
    }
   }
 return( a );
 }

/*--------------------------------------------------------------------------*/
// the activity minus the right-hand side of the row c of block at x and at
// the auxiliary columns a; in *aux (if not nullptr) whether it has one

static double lift_slack( const HQPBlock & block , const FRowConstraint & c ,
                          const Vec & x , const Vec & a ,
                          bool * aux = nullptr )
{
 const auto lf = static_cast< const LinearFunction * >( c.get_function() );
 const auto * bx = block.get_x().data();
 const auto * ba = block.get_lift_vars().data();
 double v = - c.get_rhs();
 if( aux )
  *aux = false;
 for( const auto & [ var , cf ] : lf->get_v_var() ) {
  const auto p = static_cast< const ColVariable * >( var );
  if( ( ! std::less<>()( p , bx ) ) && std::less<>()( p , bx + x.size() ) )
   v += cf * x[ p - bx ];
  else {
   v += cf * a[ p - ba ];
   if( aux )
    *aux = true;
   }
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/
// writes a in the auxiliary columns of block

static void set_aux( HQPBlock & block , const Vec & a )
{
 auto & ba = const_cast< std::vector< ColVariable > & >(
                                                    block.get_lift_vars() );
 for( Index j = 0 ; j < a.size() ; ++j )
  ba[ j ].set_value( a[ j ] );
 }

/*--------------------------------------------------------------------------*/
// true if every cut of block with an auxiliary column (a cut of a term)
// holds at each point of a grid with the exact auxiliary columns, and
// every other one where its row holds

static bool lifted_cuts_valid( const HQPBlock & block )
{
 for( int a = -30 ; a <= 30 ; a += 3 )
  for( int b = -30 ; b <= 30 ; b += 3 ) {
   const Vec x( { a / 10.0 , b / 10.0 } );
   const Vec ax = exact_aux( block , x );
   for( const auto & c : block.get_cut_rows() ) {
    bool aux;
    const double s = lift_slack( block , c , x , ax , & aux );
    if( aux && ( s > 1e-9 * ( 1 + std::abs( c.get_rhs() ) ) ) )
     return( false );
    }
   }
 return( true );
 }

/*--------------------------------------------------------------------------*/
// true if some cut of block has the auxiliary column j

static bool cut_on_aux( const HQPBlock & block , Index j )
{
 const auto * a = & block.get_lift_vars()[ j ];
 for( const auto & c : block.get_cut_rows() ) {
  const auto lf = static_cast< const LinearFunction * >( c.get_function() );
  for( const auto & vc : lf->get_v_var() )
   if( vc.first == a )
    return( true );
  }
 return( false );
 }

/*--------------------------------------------------------------------------*/
// the cuts of the terms of a lifted row cover the fraction theta of the
// excess of its terms, beyond those violated beyond the tolerance

static void test_cover( void )
{
 std::cout << "the cuts of the terms covering the excess" << std::endl;
 const int e0 = errors;
 const Data D = cut_data();
 const Vec xv( { 3 , 2 } );
 auto stcc = Configuration::deserialize( "static-cuts.txt" );
 auto stvv = Configuration::deserialize( "static-lift.txt" );

 // at ( 3 , 2 ), the terms of the lifted sum-exp row 0 are 1.502 and
 // 66.23; their columns 0.502 and 10 below leave both terms below the
 // tolerance 0.5 relative to them, the second, the most violated, is cut
 // always, and the first only if the cuts must cover more than 10 /
 // 10.502 of the excess
 for( int h = 0 ; h < 2 ; ++h ) {
  auto dycc = Configuration::deserialize( h ? "dynamic-cover-part.txt" :
                                              "dynamic-cover.txt" );
  HQPBlock lb;
  load( lb , D );
  lb.generate_abstract_variables( stvv );
  lb.generate_abstract_constraints( stcc );
  lb.generate_objective();
  set_point( lb , xv );
  Vec a = exact_aux( lb , xv );
  const Index f = lb.get_lift_first( HQPBlock::kSumExpRow , 0 );
  a[ f ] -= 0.502;
  a[ f + 1 ] -= 10;
  set_aux( lb , a );
  lb.generate_dynamic_constraints( dycc );
  CHECK( cut_on_aux( lb , f + 1 ) );
  CHECK( cut_on_aux( lb , f ) == ( h == 0 ) );
  delete dycc;
  }

 delete stvv;
 delete stcc;
 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// the cuts of block with the auxiliary column j, of coefficient negative
// (those of its term) or positive (the aggregates), as the coefficients
// of x and the right-hand side divided by the absolute value of that of j

struct AuxCut
{
 Vec g;       ///< the coefficients of x
 double rhs;  ///< the right-hand side
 };

static std::vector< AuxCut > aux_cuts( const HQPBlock & block , Index j ,
                                       bool term )
{
 std::vector< AuxCut > out;
 const auto * a = & block.get_lift_vars()[ j ];
 const auto * bx = block.get_x().data();
 const Index n = block.get_x().size();
 for( const auto & c : block.get_cut_rows() ) {
  const auto lf = static_cast< const LinearFunction * >( c.get_function() );
  double ca = 0;
  for( const auto & vc : lf->get_v_var() )
   if( vc.first == a )
    ca = vc.second;
  if( ( ca == 0 ) || ( ( ca < 0 ) != term ) )
   continue;
  AuxCut ac{ Vec( n , 0 ) , c.get_rhs() / std::abs( ca ) };
  for( const auto & vc : lf->get_v_var() ) {
   const auto p = static_cast< const ColVariable * >( vc.first );
   if( ( ! std::less<>()( p , bx ) ) && std::less<>()( p , bx + n ) )
    ac.g[ p - bx ] = vc.second / std::abs( ca );
   }
  out.push_back( std::move( ac ) );
  }
 return( out );
 }

/*--------------------------------------------------------------------------*/
// true if a and b are within 1e-9 relative to the larger

static bool near9( double a , double b )
{
 return( std::abs( a - b ) <= 1e-9 * std::max( { 1.0 , std::abs( a ) ,
                                                 std::abs( b ) } ) );
 }

/*--------------------------------------------------------------------------*/
// the tangents of the terms of a lifted row: n_t of them for each term at
// a call, at the points of the step of the tolerance, or of a given one

static void test_tangents( void )
{
 std::cout << "the tangents of the terms of a lifted row" << std::endl;
 const int e0 = errors;
 const Data D = cut_data();
 const Vec xv( { 3 , 2 } );
 auto stcc = Configuration::deserialize( "static-cuts.txt" );
 auto stvv = Configuration::deserialize( "static-lift.txt" );

 // at ( 3 , 2 ) the terms of the sum-exp row 0 are z = 1.1 and 3.5, and
 // the term of the quadratic row 1 is x_2 = 2, all violated with their
 // columns at 0; each gets its tangents at z + j h, j = 0 , - 1 , 1 , - 2
 // (the negative ones towards the smaller values of the term), with h =
 // ( 8 eps / phi'' )^( 1 / 2 ), eps = 1e-3 f, since f > 1, or h = 0.5:
 // each tangent is c e^p ( 1 + z - p ) (q p x - q p^2 / 2), from which p
 // is recovered and checked
 const Vec z0( { 1.1 , 3.5 } );
 for( int fixed = 0 ; fixed < 2 ; ++fixed ) {
  auto dycc = Configuration::deserialize( fixed ? "dynamic-tangents-h.txt" :
                                                  "dynamic-tangents.txt" );
  const Index nt = fixed ? 4 : 3;
  HQPBlock lb;
  load( lb , D );
  lb.generate_abstract_variables( stvv );
  lb.generate_abstract_constraints( stcc );
  lb.generate_objective();
  set_point( lb , xv );
  set_aux( lb , Vec( lb.get_lift_vars().size() , 0 ) );
  lb.generate_dynamic_constraints( dycc );
  const Index f = lb.get_lift_first( HQPBlock::kSumExpRow , 0 );
  for( Index t = 0 ; t < 2 ; ++t ) {
   const double c = D.hSEc[ 0 ][ t ] , b = D.hSEb[ 0 ][ t ];
   const Vec a( { D.hSE[ 0 ]( t , 0 ) , D.hSE[ 0 ]( t , 1 ) } );
   const double h = fixed ? 0.5 : std::sqrt( 8e-3 );
   const auto cuts = aux_cuts( lb , f + t , true );
   CHECK( cuts.size() == nt );
   Vec got , want;
   for( const auto & ac : cuts ) {
    // alpha a' x - s <= alpha ( p - 1 - b ), alpha = c e^p
    const Index j = ( a[ 0 ] != 0 ) ? 0 : 1;
    const double alpha = ac.g[ j ] / a[ j ];
    const double p = std::log( alpha / c );
    CHECK( near9( ac.g[ 1 - j ] , alpha * a[ 1 - j ] ) );
    CHECK( near9( ac.rhs , alpha * ( p - 1 - b ) ) );
    got.push_back( p );
    }
   for( Index j = 0 ; j < nt ; ++j )
    want.push_back( z0[ t ] + ( ( j % 2 ) ? -1.0 : 1.0 ) * ( ( j + 1 ) / 2 )
                    * h );
   std::sort( got.begin() , got.end() );
   std::sort( want.begin() , want.end() );
   for( Index j = 0 ; j < std::min( got.size() , want.size() ) ; ++j )
    CHECK( std::abs( got[ j ] - want[ j ] ) <= 1e-9 );
   }

  // the quadratic row 1: q = 2, x_2 = 2, f = 4, h = ( 8e-3 * 4 / 2 )^( 1 /
  // 2 ); the cut is q p x_2 - s <= q p^2 / 2
  {
   const Index fq = lb.get_lift_first( HQPBlock::kQuadRow , 1 );
   const double h = fixed ? 0.5 : std::sqrt( 8e-3 * 4 / 2 );
   const auto cuts = aux_cuts( lb , fq , true );
   CHECK( cuts.size() == nt );
   Vec got , want;
   for( const auto & ac : cuts ) {
    const double p = ac.g[ 1 ] / 2;
    CHECK( near9( ac.g[ 0 ] , 0 ) );
    CHECK( near9( ac.rhs , p * p ) );
    got.push_back( p );
    }
   for( Index j = 0 ; j < nt ; ++j )
    want.push_back( 2 + ( ( j % 2 ) ? -1.0 : 1.0 ) * ( ( j + 1 ) / 2 ) * h );
   std::sort( got.begin() , got.end() );
   std::sort( want.begin() , want.end() );
   for( Index j = 0 ; j < std::min( got.size() , want.size() ) ; ++j )
    CHECK( std::abs( got[ j ] - want[ j ] ) <= 1e-9 );
   }
  CHECK( lifted_cuts_valid( lb ) );
  delete dycc;
  }

 delete stvv;
 delete stcc;
 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// the aggregate of the terms not active of a lifted row

static void test_aggregate( void )
{
 std::cout << "the aggregate of the terms of a lifted row" << std::endl;
 const int e0 = errors;
 const Data D = cut_data();
 const Vec xv( { 3 , 2 } );
 auto stcc = Configuration::deserialize( "static-cuts.txt" );
 auto stvv = Configuration::deserialize( "static-lift.txt" );

 // at ( 3 , 2 ) the terms of the sum-exp row 0 (u = 10, l' x = 2, mean
 // share ( 10 - 2 ) / 2 = 4) are 1.502 and 66.23: the second is a
 // candidate and gets its cut, the first is not, and stays in the
 // aggregate, which, with the column of the second at s, is violated if
 // s + 1.502 + 2 > 10; at s = 9 it is at the current point,
 //
 //   s_1 + alpha ( x_1 - x_2 ) + x_2 <= 10 - alpha ( 1 + 0.1 - 1.1 ) ,
 //
 // alpha = 0.5 e^1.1, and at s = 7 at the boundary point, B = 1, with
 // alpha = B
 const double f0 = 0.5 * std::exp( 1.1 );
 for( int bd = 0 ; bd < 2 ; ++bd ) {
  auto dycc = Configuration::deserialize( bd ? "dynamic-aggregate-bd.txt" :
                                               "dynamic-aggregate.txt" );
  HQPBlock lb;
  load( lb , D );
  lb.generate_abstract_variables( stvv );
  lb.generate_abstract_constraints( stcc );
  lb.generate_objective();
  set_point( lb , xv );
  const Index f = lb.get_lift_first( HQPBlock::kSumExpRow , 0 );
  Vec a( lb.get_lift_vars().size() , 0 );
  a[ f + 1 ] = bd ? 7 : 9;
  set_aux( lb , a );
  lb.generate_dynamic_constraints( dycc );
  CHECK( lb.is_active_term( HQPBlock::kSumExpRow , 0 , 1 ) );
  CHECK( ! lb.is_active_term( HQPBlock::kSumExpRow , 0 , 0 ) );
  CHECK( aux_cuts( lb , f , true ).empty() );
  CHECK( aux_cuts( lb , f + 1 , true ).size() == 1 );
  const auto ag = aux_cuts( lb , f + 1 , false );
  CHECK( ag.size() == 1 );
  if( ag.size() == 1 ) {
   const double alpha = bd ? 1 : f0;
   const double dl = bd ? std::log( 1 / f0 ) : 0;
   CHECK( near9( ag[ 0 ].g[ 0 ] , alpha ) );
   CHECK( near9( ag[ 0 ].g[ 1 ] , 1 - alpha ) );
   // 10 - alpha ( 1 + b - p ), p = z + dl
   CHECK( near9( ag[ 0 ].rhs , 10 - alpha * ( 1 + 0.1 - 1.1 - dl ) ) );
   }
  // it separates the point, and holds where the row does
  for( const auto & c : lb.get_cut_rows() ) {
   bool aux;
   const double s = lift_slack( lb , c , xv , a , & aux );
   if( aux && ( ag.size() == 1 ) ) {
    const auto lf = static_cast< const LinearFunction * >(
                                                       c.get_function() );
    bool pos = false;
    for( const auto & vc : lf->get_v_var() )
     if( ( vc.first == & lb.get_lift_vars()[ f + 1 ] ) && ( vc.second > 0 ) )
      pos = true;
    if( pos )
     CHECK( s > 1e-6 );
    }
   }
  bool valid = true;
  for( int p = -30 ; p <= 30 ; p += 3 )
   for( int q = -30 ; q <= 30 ; q += 3 ) {
    const Vec x( { p / 10.0 , q / 10.0 } );
    if( lb.hard_row_value( HQPBlock::kSumExpRow , 0 , x ) > 10 )
     continue;
    const Vec ax = exact_aux( lb , x );
    for( const auto & c : lb.get_cut_rows() ) {
     const auto lf = static_cast< const LinearFunction * >(
                                                       c.get_function() );
     bool pos = false;
     for( const auto & vc : lf->get_v_var() )
      if( ( vc.first == & lb.get_lift_vars()[ f + 1 ] ) &&
          ( vc.second > 0 ) )
       pos = true;
     if( pos && ( lift_slack( lb , c , x , ax ) > 1e-9 * ( 1 +
                  std::abs( c.get_rhs() ) ) ) )
      valid = false;
     }
    }
  CHECK( valid );

  // u shifts its right-hand side, l takes it away
  if( ag.size() == 1 ) {
   auto s = new FakeSolver();
   lb.register_Solver( s );
   lb.set_hard_se( { 11 , 3 } );
   const auto ag1 = aux_cuts( lb , f + 1 , false );
   CHECK( ( ag1.size() == 1 ) && near9( ag1[ 0 ].rhs , ag[ 0 ].rhs + 1 ) );
   HQPBlock::SparseMatrix L( 2 , 2 );
   L.insert( 0 , 1 ) = 0.5;
   lb.set_hard_SEl( L );
   CHECK( aux_cuts( lb , f + 1 , false ).empty() );
   CHECK( aux_cuts( lb , f + 1 , true ).size() == 1 );
   lb.unregister_Solver( s );
   delete s;
   }
  delete dycc;
  }

 delete stvv;
 delete stcc;
 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// theta adaptive: it rises when a call does not halve the excess, and
// halves when the cuts are too many

static void test_adaptive_theta( void )
{
 std::cout << "theta adaptive" << std::endl;
 const int e0 = errors;
 const Data D = cut_data();
 const Vec xv( { 3 , 2 } );
 auto stcc = Configuration::deserialize( "static-cuts.txt" );
 auto stvv = Configuration::deserialize( "static-lift.txt" );
 auto up = Configuration::deserialize( "dynamic-adaptive.txt" );
 auto down = Configuration::deserialize( "dynamic-adaptive-few.txt" );

 HQPBlock lb;
 load( lb , D );
 lb.generate_abstract_variables( stvv );
 lb.generate_abstract_constraints( stcc );
 lb.generate_objective();
 set_point( lb , xv );
 set_aux( lb , Vec( lb.get_lift_vars().size() , 0 ) );
 const auto th = [ & ]() {
  return( lb.get_cover_fraction( HQPBlock::kSumExpRow , 0 ) );
  };
 CHECK( th() < 0 );
 // the first call takes 0.5, the second at the same point finds the same
 // excess, and raises it to 0.75; then the cuts are too many: 0.375
 lb.generate_dynamic_constraints( up );
 CHECK( th() == 0.5 );
 lb.generate_dynamic_constraints( up );
 CHECK( th() == 0.75 );
 lb.generate_dynamic_constraints( down );
 CHECK( th() == 0.375 );
 // not adaptive for a p-norm row
 CHECK( lb.get_cover_fraction( HQPBlock::kPNormRow , 0 ) < 0 );

 delete down;
 delete up;
 delete stvv;
 delete stcc;
 std::cout << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/
// the inner Solver of cut-stop.txt: each level is solved at point

class PointSolver : public Solver
{
 public:

 int compute( bool changedvars = true ) override { return( kOK ); }

 void get_var_solution( Configuration * solc = nullptr ) override {
  static_cast< HQPBlock * >( get_Block() )->set_x_values( point );
  }

 static Vec point;

 SMSpp_insert_in_factory_h;
 };

Vec PointSolver::point;

SMSpp_insert_in_factory_cpp_0( PointSolver );

/*--------------------------------------------------------------------------*/

static void test_lifted_cuts( void )
{
 std::cout << "the lifted rows, the initial cuts, the ageing" << std::endl;
 int e0 = errors;
 const Data D = cut_data();
 const Vec x0( { 0 , 0 } ) , xv( { 3 , 2 } );
 auto stcc = Configuration::deserialize( "static-cuts.txt" );
 auto stvv = Configuration::deserialize( "static-lift.txt" );
 auto all = Configuration::deserialize( "dynamic-all.txt" );

 // the columns and the rows: the quadratic row 1 (diagonal, one term),
 // the sum-exp rows (2 + 1 terms), the p-norm rows (3 + 1 + 2 terms and
 // their t); the quadratic row 0 is not diagonal, and stays in x
 HQPBlock lb;
 load( lb , D );
 lb.generate_abstract_variables( stvv );
 lb.generate_abstract_constraints( stcc );
 lb.generate_objective();
 CHECK( ( lb.get_lift_vars().size() == 13 ) &&
        ( lb.get_lift_rows().size() == 9 ) );
 CHECK( ( ! lb.is_lifted( HQPBlock::kQuadRow , 0 ) ) &&
        lb.is_lifted( HQPBlock::kQuadRow , 1 ) &&
        lb.is_lifted( HQPBlock::kSumExpRow , 1 ) &&
        lb.is_lifted( HQPBlock::kPNormRow , 2 ) );
 CHECK( lb.get_lift_terms( HQPBlock::kPNormRow , 0 ) == 3 );

 // with the exact auxiliary columns, the linear rows are the rows of the
 // data: they hold at x0, those of the violated rows do not at xv
 for( int h = 0 ; h < 2 ; ++h ) {
  const Vec & x = h ? xv : x0;
  const Vec a = exact_aux( lb , x );
  Index nv = 0;
  for( const auto & r : lb.get_lift_rows() )
   if( lift_slack( lb , r , x , a ) > 1e-9 )
    ++nv;
  CHECK( nv == ( h ? 5 : 0 ) );
  }
 std::cout << " the columns and the rows of the lifted formulation"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // at xv, the auxiliary columns at 0 but t = || z ||_p: each violated
 // lifted row gets the cuts of all its violated terms, each separates the
 // point, holds wherever its term does and is tight at the exact columns;
 // the quadratic row 0 gets its cut in x
 e0 = errors;
 set_point( lb , xv );
 Vec az( lb.get_lift_vars().size() , 0 );
 {
  const Vec ae = exact_aux( lb , xv );
  for( Index i = 0 ; i < D.hpn.size() ; ++i ) {
   const Index t = lb.get_lift_first( HQPBlock::kPNormRow , i ) +
                   lb.get_lift_terms( HQPBlock::kPNormRow , i );
   az[ t ] = ae[ t ];
   }
  }
 set_aux( lb , az );
 CHECK( ! lb.cut_rows_hold() );
 lb.generate_dynamic_constraints( all );
 Index nt = 0;
 for( const auto & c : lb.get_cut_rows() ) {
  bool aux;
  CHECK( lift_slack( lb , c , xv , az , & aux ) > 1e-6 );
  nt += aux;
  }
 CHECK( ( nt >= 5 ) && ( nt + 1 == lb.get_cut_rows().size() ) );
 CHECK( lifted_cuts_valid( lb ) );
 {
  const Vec ae = exact_aux( lb , xv );
  Index tight = 0;
  for( const auto & c : lb.get_cut_rows() ) {
   bool aux;
   if( std::abs( lift_slack( lb , c , xv , ae , & aux ) ) <= 1e-9 * ( 1 +
       std::abs( c.get_rhs() ) ) )
    tight += aux;
   }
  CHECK( tight == nt );
  }
 // nothing twice
 const Index nc = lb.get_cut_rows().size();
 lb.generate_dynamic_constraints( all );
 CHECK( lb.get_cut_rows().size() == nc );
 // xv violates the rows, but the last separation was there and all its
 // cuts are in: the rule of the separation, no failure
 CHECK( lb.cut_rows_hold( all ) );
 set_point( lb , x0 );
 CHECK( lb.cut_rows_hold() );
 std::cout << " the cuts of the terms" << ( errors == e0 ? " -> OK" :
                                             " -> KO" ) << std::endl;

 // the cuts of the terms survive the changes of the data: u and l change
 // the linear rows only, b shifts them, and they stay valid
 e0 = errors;
 {
  auto s = new FakeSolver();
  lb.register_Solver( s );
  lb.set_hard_se( { 11 , 3 } );
  lb.set_hard_PNb( { { 0.2 , 1 , -1 } , { 0.5 } , { 0.1 , 0 } } );
  lb.set_hard_SEb( { { 0.3 , -0.7 } , { 0.2 } } );
  CHECK( lb.get_cut_rows().size() == nc );
  CHECK( lifted_cuts_valid( lb ) );
  const auto & lr = lb.get_lift_rows();
  CHECK( lr[ 1 ].get_rhs() == 11 );
  lb.unregister_Solver( s );
  delete s;
  }
 std::cout << " the cuts of the terms after the changes of the data"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the initial cuts, in x (2 for the quadratic row 1, 6 + 2 + 8 for the
 // p-norm rows) and of the terms (2 for each, 1 for the sum-exp row with
 // one term): they hold where their rows do, x0 needs no more
 e0 = errors;
 auto stin = Configuration::deserialize( "static-init.txt" );
 for( int lift = 0 ; lift < 2 ; ++lift ) {
  HQPBlock ib;
  load( ib , D );
  ib.generate_abstract_variables( lift ? stvv : nullptr );
  ib.generate_abstract_constraints( stin );
  ib.generate_objective();
  CHECK( ib.get_cut_rows().size() == ( lift ? 19 : 18 ) );
  if( lift )
   CHECK( lifted_cuts_valid( ib ) );
  else {
   // where all the rows hold, so do the cuts
   bool valid = true;
   for( int a = -30 ; a <= 30 ; ++a )
    for( int b = -30 ; b <= 30 ; ++b ) {
     const Vec x( { a / 10.0 , b / 10.0 } );
     bool hold = true;
     for( Index i = 0 ; i < D.heq.size() ; ++i )
      hold &= ( ib.hard_row_value( HQPBlock::kQuadRow , i , x ) <=
                D.heq[ i ] );
     for( Index i = 0 ; i < D.hpn.size() ; ++i )
      hold &= ( ib.hard_row_value( HQPBlock::kPNormRow , i , x ) <=
                D.hpn[ i ] );
     for( const auto & c : ib.get_cut_rows() )
      if( hold && ( cut_slack( ib , c , x ) > 1e-9 ) )
       valid = false;
     }
   CHECK( valid );
   }
  set_point( ib , x0 );
  set_aux( ib , exact_aux( ib , x0 ) );
  ib.generate_dynamic_constraints( all );
  CHECK( ib.get_cut_rows().size() == ( lift ? 19 : 18 ) );
  }
 std::cout << " the initial cuts" << ( errors == e0 ? " -> OK" : " -> KO" )
           << std::endl;

 // two cuts at each call, at the boundary point and at the point
 e0 = errors;
 {
  auto both = Configuration::deserialize( "dynamic-both.txt" );
  HQPBlock bb;
  load( bb , D );
  generate( bb , stcc );
  set_point( bb , x0 );
  bb.generate_dynamic_constraints( both );
  set_point( bb , xv );
  bb.generate_dynamic_constraints( both );
  CHECK( bb.get_cut_rows().size() == 2 * violated.size() );
  for( const auto & c : bb.get_cut_rows() )
   CHECK( ( cut_slack( bb , c , xv ) > 1e-3 ) &&
          ( cut_slack( bb , c , x0 ) <= 0 ) );
  delete both;
  }
 std::cout << " two cuts of a row at a call"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the ageing: the cuts at xv are inactive at x0 (age 1, but no cut comes
 // there) and those inactive at xw go when the cuts of xw come, but the
 // initial ones
 e0 = errors;
 {
  auto age = Configuration::deserialize( "dynamic-age.txt" );
  HQPBlock ab;
  load( ab , D );
  generate( ab , stcc );
  set_point( ab , xv );
  ab.generate_dynamic_constraints( age );
  const Index n1 = ab.get_cut_rows().size();
  CHECK( n1 == violated.size() );
  set_point( ab , x0 );
  ab.generate_dynamic_constraints( age );
  CHECK( ab.get_cut_rows().size() == n1 );
  const Vec xw( { -3 , -2 } );
  std::set< const FRowConstraint * > gone;
  for( const auto & c : ab.get_cut_rows() )
   if( cut_slack( ab , c , xw ) < -1e-9 * ( 1 + std::abs( c.get_rhs() ) ) )
    gone.insert( & c );
  set_point( ab , xw );
  ab.generate_dynamic_constraints( age );
  CHECK( ! gone.empty() );
  for( const auto & c : ab.get_cut_rows() )
   CHECK( ! gone.count( & c ) );
  CHECK( ab.get_cut_rows().size() > n1 - gone.size() );

  HQPBlock ai;
  load( ai , D );
  generate( ai , stin );
  std::set< const FRowConstraint * > init;
  for( const auto & c : ai.get_cut_rows() )
   init.insert( & c );
  set_point( ai , xv );
  ai.generate_dynamic_constraints( age );
  set_point( ai , x0 );
  ai.generate_dynamic_constraints( age );
  set_point( ai , xw );
  ai.generate_dynamic_constraints( age );
  Index kept = 0;
  for( const auto & c : ai.get_cut_rows() )
   kept += init.count( & c );
  CHECK( ( kept == init.size() ) && ( ai.get_cut_rows().size() > kept ) );
  delete age;
  }
 std::cout << " the ageing of the cuts" << ( errors == e0 ? " -> OK" :
                                              " -> KO" ) << std::endl;

 // HQPSolver: a level at a point where the cuts have not converged is
 // solved with kStopIter, at one where they hold with kOK
 e0 = errors;
 {
  HQPBlock sb;
  load( sb , D );
  generate( sb , stcc );
  auto c = Configuration::deserialize( "cut-stop.txt" );
  auto bsc = dynamic_cast< BlockSolverConfig * >( c );
  CHECK( bsc );
  if( bsc ) {
   bsc->apply( &sb );
   HQPSolver * s = nullptr;
   for( auto x : sb.get_registered_solvers() )
    if( ( s = dynamic_cast< HQPSolver * >( x ) ) )
     break;
   CHECK( s );
   if( s ) {
    PointSolver::point = xv;
    CHECK( s->compute() == Solver::kStopIter );
    CHECK( s->get_num_solved_levels() == sb.get_num_levels() );
    for( auto st : s->get_level_status() )
     CHECK( st == Solver::kStopIter );
    PointSolver::point = x0;
    CHECK( s->compute() == Solver::kOK );
    }
   sb.unregister_Solvers( true );
   }
  delete c;
  }
 std::cout << " HQPSolver on cuts that have not converged"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 delete stin;
 delete all;
 delete stvv;
 delete stcc;
 }

/*--------------------------------------------------------------------------*/
// counts the Modification of the cones and of the rows in the list of the
// FakeSolver, then empties it

struct ConeCount {
 int cnst = 0;    // ConeConstraintMod of type eChgConst, a change of g
 Index nrows = 0;  // the entries of g that they change, in all
 int rows = 0;    // ConeConstraintMod of type eChgRows, a change of F
 int added = 0;   // ConeConstraintModVarsAddd, Variable added to a cone
 int rhs = 0;     // RowConstraintMod, a side of a linear row
 int other = 0;   // anything else
 };

static ConeCount cone_count( FakeSolver * s )
{
 ConeCount c;
 auto & l = s->get_Modification_list();
 for( const auto & m : l )
  if( std::dynamic_pointer_cast< ConeConstraintModVarsAddd >( m ) )
   ++c.added;
  else
   if( auto cm = std::dynamic_pointer_cast< ConeConstraintMod >( m ) ) {
    if( cm->type() == ConeConstraintMod::eChgConst ) {
     ++c.cnst;
     c.nrows += cm->rows().empty() ?
                cm->range().second - cm->range().first : cm->rows().size();
     }
    else
     if( cm->type() == ConeConstraintMod::eChgRows )
      ++c.rows;
     else
      ++c.other;
    }
   else
    if( std::dynamic_pointer_cast< RowConstraintMod >( m ) )
     ++c.rhs;
    else
     ++c.other;
 l.clear();
 return( c );
 }

/*--------------------------------------------------------------------------*/
// the HQPBlock of D with the BlockConfig of the file bcf, and its abstract
// representation

static void cone_block( HQPBlock & block , const Data & D ,
                        const std::string & bcf )
{
 load( block , D );
 block.set_BlockConfig( dynamic_cast< BlockConfig * >(
                                        Configuration::deserialize( bcf ) ) );
 generate( block );
 }

/*--------------------------------------------------------------------------*/
// the violation of the cone c at the current values of its Variable,
// relative to the largest entry of y = F x + g

static double cone_viol( const ConeConstraint & c )
{
 auto & cc = const_cast< ConeConstraint & >( c );
 cc.compute();
 return( cc.rel_viol() );
 }

/*--------------------------------------------------------------------------*/
// true if, at the points of a grid with the exact auxiliary columns, each
// cone of the sum-exp and p-norm rows of block holds, each linear row of
// "hard_lift" holds but the first one of a row, which holds iff the row of
// the data does, and each cone of a quadratic row holds iff the row of the
// data does (the points within 1e-6 of the boundary being skipped); lr[ r ]
// is the first linear row of the nonlinear row r, in the order of nl_row()

static bool cones_exact( HQPBlock & block , const std::vector< Index > & lr )
{
 const auto & h = block.get_hard_rows();
 const Index nq = h.eq.size() , ns = h.se.size();
 auto & bx = x_of( block );
 for( int a = -30 ; a <= 30 ; a += 6 )
  for( int b = -30 ; b <= 30 ; b += 6 ) {
   const Vec x( { a / 10.0 + 0.05 , b / 10.0 - 0.03 } );
   const Vec ax = exact_aux( block , x );
   for( Index j = 0 ; j < x.size() ; ++j )
    bx[ j ].set_value( x[ j ] );
   set_aux( block , ax );

   for( const auto & c : block.get_exp_cones() )
    if( cone_viol( c ) > 1e-9 )
     return( false );
   for( const auto & c : block.get_pow_cones() )
    if( cone_viol( c ) > 1e-9 )
     return( false );
   for( const auto & c : block.get_soc_cones() )
    if( cone_viol( c ) > 1e-9 )
     return( false );

   for( int kk = HQPBlock::kQuadRow ; kk <= HQPBlock::kPNormRow ; ++kk ) {
    const auto k = HQPBlock::hard_row_kind( kk );
    const Index nr = ( k == HQPBlock::kQuadRow ) ? nq :
                     ( k == HQPBlock::kSumExpRow ) ? ns : h.pn.size();
    for( Index i = 0 ; i < nr ; ++i ) {
     const double u = ( k == HQPBlock::kQuadRow ) ? h.eq[ i ] :
                      ( k == HQPBlock::kSumExpRow ) ? h.se[ i ] : h.pn[ i ];
     const double g = block.hard_row_value( k , i , x ) - u;
     if( std::abs( g ) < 1e-6 )
      continue;
     bool viol;
     if( k == HQPBlock::kQuadRow )
      viol = cone_viol( block.get_rsoc_cones()[
                        block.get_cone_first( k , i ) ] ) > 1e-12;
     else
      viol = lift_slack( block , block.get_lift_rows()[
                         lr[ ( k == HQPBlock::kSumExpRow ? nq : nq + ns ) +
                             i ] ] , x , ax ) > 1e-9;
     if( viol != ( g > 0 ) )
      return( false );
     }
    }
   std::vector< bool > first( block.get_lift_rows().size() , false );
   for( auto r : lr )
    if( r < first.size() )
     first[ r ] = true;
   for( Index r = 0 ; r < first.size() ; ++r )
    if( ( ! first[ r ] ) &&
        ( lift_slack( block , block.get_lift_rows()[ r ] , x , ax ) >
          1e-9 ) )
     return( false );
   }
 return( true );
 }

/*--------------------------------------------------------------------------*/

static void test_cone_rows( void )
{
 std::cout << "the nonlinear hard rows as cones" << std::endl;
 int e0 = errors;
 const Data D = cut_data();
 const Index Inf_i = Inf< Index >();

 // the groups: all the cones of the data of cut_data(), the quadratic
 // rows 0 (Q not diagonal, positive definite) and 1 (diagonal, rank 1),
 // the sum-exp rows (2 + 1 terms), the p-norm rows (p = 3, 1, 2 with 3, 1
 // and 2 terms); only the groups that are not empty are there
 HQPBlock cb;
 cone_block( cb , D , "block-cones.txt" );
 CHECK( cb.get_hard_quad().empty() && cb.get_cut_rows().empty() );
 CHECK( ( cb.get_rsoc_cones().size() == 2 ) &&
        ( cb.get_exp_cones().size() == 3 ) &&
        ( cb.get_pow_cones().size() == 3 ) &&
        ( cb.get_soc_cones().size() == 1 ) );
 CHECK( cb.get_static_constraint_v< RotatedSOConeConstraint >( "hard_rsoc" )
        && cb.get_static_constraint_v< ExponentialConeConstraint >(
                                                               "hard_exp" )
        && cb.get_static_constraint_v< PowerConeConstraint >( "hard_pow" )
        && cb.get_static_constraint_v< SOConeConstraint >( "hard_soc" ) );
 CHECK( cb.is_cone( HQPBlock::kQuadRow , 1 ) &&
        cb.is_cone( HQPBlock::kSumExpRow , 0 ) &&
        cb.is_cone( HQPBlock::kPNormRow , 2 ) &&
        ( ! cb.is_lifted( HQPBlock::kQuadRow , 0 ) ) &&
        cb.is_lifted( HQPBlock::kPNormRow , 2 ) );
 // the columns: 2 + 1 of the sum-exp rows, 3 + 1, 1 + 1 and 1 (t only)
 // of the p-norm ones; the linear rows: 1 + 1, 2, 2 + 2 and 1
 CHECK( ( cb.get_lift_vars().size() == 10 ) &&
        ( cb.get_lift_rows().size() == 9 ) &&
        ( cb.get_lift_terms( HQPBlock::kPNormRow , 2 ) == 0 ) &&
        ( cb.get_lift_terms( HQPBlock::kPNormRow , 1 ) == 1 ) );
 CHECK( ( cb.get_rsoc_cones()[ 0 ].get_dimension() == 4 ) &&
        ( cb.get_rsoc_cones()[ 1 ].get_dimension() == 3 ) &&
        ( cb.get_soc_cones()[ 0 ].get_dimension() == 3 ) &&
        ( cb.get_cone_first( HQPBlock::kPNormRow , 1 ) == Inf_i ) &&
        ( cb.get_cone_first( HQPBlock::kSumExpRow , 1 ) == 2 ) );
 CHECK( std::abs( cb.get_pow_cones()[ 0 ].get_alpha() - 1.0 / 3 ) < 1e-15 );
 HQPBlock qb;
 cone_block( qb , quad_data() , "block-cone-quad.txt" );
 CHECK( qb.get_static_constraint_v< RotatedSOConeConstraint >( "hard_rsoc" )
        && ( ! qb.get_static_constraint_v< ExponentialConeConstraint >(
                                                               "hard_exp" ) )
        && ( ! qb.get_static_constraint_v< SOConeConstraint >( "hard_soc" ) )
        && qb.get_lift_rows().empty() && qb.get_lift_vars().empty() );
 std::cout << " the cones and their groups" << ( errors == e0 ? " -> OK" :
                                                 " -> KO" ) << std::endl;

 // the factor of the Q not diagonal: at a few points, 2 y_0 y_1 - || w ||^2
 // = 2 ( e - c' x ) - x' Q x, i.e., || w ||^2 = x' Q x
 e0 = errors;
 {
  auto & bx = x_of( cb );
  const auto & c = cb.get_rsoc_cones()[ 0 ];
  std::vector< double > y( c.get_dimension() );
  for( const Vec & x : { Vec( { 1 , 2 } ) , Vec( { -0.5 , 3 } ) ,
                         Vec( { 2 , -1 } ) } ) {
   for( Index j = 0 ; j < x.size() ; ++j )
    bx[ j ].set_value( x[ j ] );
   c.evaluate( y.data() );
   double w2 = 0 , xqx = 0;
   for( Index r = 2 ; r < y.size() ; ++r )
    w2 += y[ r ] * y[ r ];
   for( Index j = 0 ; j < 2 ; ++j )
    for( Index k = 0 ; k < 2 ; ++k )
     xqx += D.hQ[ 0 ]( j , k ) * x[ j ] * x[ k ];
   double cx = 0;
   for( Index j = 0 ; j < 2 ; ++j )
    cx += D.hCq( 0 , j ) * x[ j ];
   CHECK( std::abs( w2 - xqx ) <= 1e-12 * ( 1 + xqx ) );
   CHECK( ( std::abs( y[ 0 ] - ( D.heq[ 0 ] - cx ) ) <= 1e-12 ) &&
          ( y[ 1 ] == 1 ) );
   }
 }
 std::cout << " the factor of a Q that is not diagonal"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // the epigraph row || ( x_0 , x_1 ) ||_3 - x_2 <= 0, x_2 being only in
 // the task x_2 <= 0 of level 1: its cone and its linear rows are relaxed
 // while level 1 is off, and only then; the rows of cut_data() are no
 // epigraph rows, and are never relaxed
 e0 = errors;
 {
  Data E;
  E.n = 3;
  Mat A0( 1 , 3 ) , C1( 1 , 3 ) , P( 2 , 3 );
  A0 << 1 , 1 , 0;
  C1 << 0 , 0 , 1;
  P << 1 , 0 , 0 ,
       0 , 1 , 0;
  E.A = { A0 , Mat( 0 , 3 ) };
  E.b = { { 2 } , {} };
  E.C = { Mat( 0 , 3 ) , C1 };
  E.d = { {} , { 0 } };
  E.hPN = { P };
  E.hPNb = { { 0 , 0 } };
  E.hPNp = { 3 };
  E.hPNs = { 1 };
  E.hPNl = Mat( 1 , 3 );
  E.hPNl << 0 , 0 , -1;
  E.hpn = { 0 };
  HQPBlock eb;
  cone_block( eb , E , "block-cones.txt" );
  const auto relaxed = [ & ]( const HQPBlock & blk ) {
   Index nr = 0;
   for( const auto & c : blk.get_pow_cones() )
    nr += c.is_relaxed();
   for( const auto & c : blk.get_lift_rows() )
    nr += c.is_relaxed();
   return( nr );
   };
  eb.reset_levels( true , eNoMod );
  CHECK( ( eb.get_pow_cones().size() == 2 ) && ( relaxed( eb ) == 4 ) );
  eb.next_level( 0 , eNoMod );
  CHECK( relaxed( eb ) == 0 );
  eb.reset_levels( true , eNoMod );
  CHECK( relaxed( eb ) == 4 );
  eb.reset_levels( false , eNoMod );
  CHECK( relaxed( eb ) == 0 );
  HQPBlock nb;
  cone_block( nb , D , "block-cones.txt" );
  nb.reset_levels( true , eNoMod );
  CHECK( relaxed( nb ) == 0 );
 }
 std::cout << " the epigraph rows relaxed while their level is off"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // each cone with the exact auxiliary columns: the first linear rows of
 // the sum-exp rows 0 and 1 and of the p-norm rows 0, 1 and 2 of
 // "hard_lift" are 0, 1, 2, 4 and 8 [see HQPBlock::get_lift_rows()]
 e0 = errors;
 const std::vector< Index > lr = { Inf_i , Inf_i , 0 , 1 , 2 , 4 , 8 };
 CHECK( cones_exact( cb , lr ) );
 std::cout << " each row holds iff its cones and its linear rows do"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // no cut, and cut_rows_hold() true, at a point that violates all the
 // rows, which are the inner Solver's
 e0 = errors;
 {
  set_point( cb , Vec( { 3 , 2 } ) );
  CHECK( ! cb.is_feasible() );
  auto all = Configuration::deserialize( "dynamic-all.txt" );
  cb.generate_dynamic_constraints( all );
  CHECK( cb.get_cut_rows().empty() && cb.cut_rows_hold( all ) );
  delete all;
  }
 std::cout << " no separation" << ( errors == e0 ? " -> OK" : " -> KO" )
           << std::endl;

 // the Modification of the setters: each changes only the cones and the
 // linear rows of the rows that change, and the cones are those of the
 // new data, as those of a new HQPBlock
 e0 = errors;
 {
  auto s = new FakeSolver();
  cb.register_Solver( s );
  ConeCount c;

  // e: the first entry of g of the cone of each row that changes
  cb.set_hard_eq( { 4 , 1 } );
  c = cone_count( s );
  CHECK( ( c.cnst == 1 ) && ( c.nrows == 1 ) && ( c.other == 0 ) &&
         ( c.rhs == 0 ) );
  CHECK( cb.get_rsoc_cones()[ 0 ].get_constant_term()[ 0 ] == 4 );

  // Cq: the row 0 of F of each cone that changes, with the column added
  // to the cone of row 1, which had no linear part
  auto Cq = cb.get_hard_rows().Cq;
  Cq.coeffRef( 0 , 0 ) = 2;
  Cq.coeffRef( 1 , 0 ) = -1;
  cb.set_hard_Cq( Cq );
  c = cone_count( s );
  CHECK( ( c.rows == 2 ) && ( c.added == 1 ) && ( c.cnst == 0 ) &&
         ( c.other == 0 ) );

  // u and l of a sum-exp or a p-norm row: its linear row only
  cb.set_hard_se( { 9 , 3 } );
  cb.set_hard_pn( { 4 , 1.5 , 2 } );
  c = cone_count( s );
  CHECK( ( c.rhs == 2 ) && ( c.cnst == 0 ) && ( c.rows == 0 ) &&
         ( c.added == 0 ) && ( c.other == 0 ) );
  auto L = cb.get_hard_rows().SEl;
  L.coeffRef( 1 , 0 ) = 0.5;
  cb.set_hard_SEl( L );
  c = cone_count( s );
  CHECK( ( c.cnst == 0 ) && ( c.rows == 0 ) && ( c.added == 0 ) &&
         ( c.rhs == 0 ) && ( c.other > 0 ) );

  // b: the entry of g of each term that changes, of the second-order cone
  // in one call, the two linear rows of a term of a 1-norm row
  cb.set_hard_SEb( { { 0.1 , 0.2 } , { 0 } } );
  c = cone_count( s );
  CHECK( ( c.cnst == 1 ) && ( c.nrows == 1 ) && ( c.other == 0 ) );
  CHECK( std::abs( cb.get_exp_cones()[ 1 ].get_constant_term()[ 2 ] -
                   ( 0.2 + std::log( 2.0 ) ) ) < 1e-15 );
  cb.set_hard_PNb( { { 0 , 2 , -1 } , { 1 } , { 1 , -1 } } );
  c = cone_count( s );
  CHECK( ( c.cnst == 2 ) && ( c.nrows == 3 ) && ( c.rhs == 2 ) &&
         ( c.other == 0 ) );
  CHECK( ( cb.get_pow_cones()[ 1 ].get_constant_term()[ 2 ] == 2 ) &&
         ( cb.get_soc_cones()[ 0 ].get_constant_term() ==
           Vec( { 0 , 1 , -1 } ) ) );
  cb.set_hard_PNb( cb.get_hard_rows().PNb );
  CHECK( cone_count( s ).cnst == 0 );

  // the same as an HQPBlock of the new data
  Data N = D;
  N.heq = { 4 , 1 };
  N.hCq( 0 , 0 ) = 2;
  N.hCq( 1 , 0 ) = -1;
  N.hse = { 9 , 3 };
  N.hpn = { 4 , 1.5 , 2 };
  N.hSEl( 1 , 0 ) = 0.5;
  N.hSEb = { { 0.1 , 0.2 } , { 0 } };
  N.hPNb = { { 0 , 2 , -1 } , { 1 } , { 1 , -1 } };
  HQPBlock nb;
  cone_block( nb , N , "block-cones.txt" );
  for( const Vec & x : { Vec( { 1 , 2 } ) , Vec( { -0.5 , 3 } ) ,
                         Vec( { 2 , -1 } ) } ) {
   const Vec ax = exact_aux( nb , x );
   for( auto * b : { & cb , & nb } ) {
    auto & bx = x_of( *b );
    for( Index j = 0 ; j < x.size() ; ++j )
     bx[ j ].set_value( x[ j ] );
    set_aux( *b , ax );
    }
   const auto agree = [ & ]( const auto & v1 , const auto & v2 ) {
    if( v1.size() != v2.size() )
     return( false );
    for( Index h = 0 ; h < v1.size() ; ++h ) {
     std::vector< double > y1( v1[ h ].get_dimension() ) ,
                           y2( v2[ h ].get_dimension() );
     if( y1.size() != y2.size() )
      return( false );
     v1[ h ].evaluate( y1.data() );
     v2[ h ].evaluate( y2.data() );
     for( Index r = 0 ; r < y1.size() ; ++r )
      if( std::abs( y1[ r ] - y2[ r ] ) > 1e-12 * ( 1 + std::abs( y2[ r ] ) ) )
       return( false );
     }
    return( true );
    };
   CHECK( agree( cb.get_rsoc_cones() , nb.get_rsoc_cones() ) &&
          agree( cb.get_exp_cones() , nb.get_exp_cones() ) &&
          agree( cb.get_pow_cones() , nb.get_pow_cones() ) &&
          agree( cb.get_soc_cones() , nb.get_soc_cones() ) );
   for( Index r = 0 ; r < nb.get_lift_rows().size() ; ++r )
    CHECK( std::abs( lift_slack( cb , cb.get_lift_rows()[ r ] , x , ax ) -
                     lift_slack( nb , nb.get_lift_rows()[ r ] , x , ax ) )
           <= 1e-12 );
   }
  CHECK( cones_exact( cb , lr ) );

  // nothing with eNoMod
  cb.set_hard_eq( { 3 , 1 } , eNoMod );
  cb.set_hard_PNb( { { 0 , 1 , -1 } , { 0.5 } , { 0 , 0 } } , eNoMod );
  CHECK( s->get_Modification_list().empty() );
  cb.unregister_Solvers( true );
  }
 std::cout << " the Modification of the changes of the data"
           << ( errors == e0 ? " -> OK" : " -> KO" ) << std::endl;

 // refused: a kind both cones and cuts, the bits of the Variable and of
 // the Constraint that differ, a Q that is not positive semidefinite;
 // nothing is generated
 e0 = errors;
 {
  auto stvv = Configuration::deserialize( "static-lift.txt" );
  auto stcc = Configuration::deserialize( "static-cuts.txt" );
  auto cuts = Configuration::deserialize( "static-cones-cuts.txt" );
  const auto fresh = [ & ]( HQPBlock & b , const Data & d ,
                            const std::string & bcf ) {
   load( b , d );
   b.set_BlockConfig( dynamic_cast< BlockConfig * >(
                                        Configuration::deserialize( bcf ) ) );
   };
  HQPBlock b1 , b2 , b3 , b4;
  fresh( b1 , D , "block-cones.txt" );  // 16 and 32 with 1 and 2
  CHECK( throws< std::invalid_argument >( [ & ]() {
          b1.generate_abstract_variables( stvv ); } ) );
  CHECK( b1.get_x().empty() );
  fresh( b2 , D , "block-cones.txt" );  // 8 with 1
  b2.generate_abstract_variables();
  CHECK( throws< std::invalid_argument >( [ & ]() {
          b2.generate_abstract_constraints( cuts ); } ) );
  CHECK( b2.get_eq().empty() && b2.get_rsoc_cones().empty() );
  fresh( b3 , D , "block-cones.txt" );  // 16 and 32 not in stcc
  b3.generate_abstract_variables();
  CHECK( throws< std::invalid_argument >( [ & ]() {
          b3.generate_abstract_constraints( stcc ); } ) );
  fresh( b4 , D , "block-cone-quad.txt" );  // 8 with 4 of static_variables
  b4.generate_abstract_variables( stvv );
  CHECK( throws< std::invalid_argument >( [ & ]() {
          b4.generate_abstract_constraints(); } ) );
  for( int h = 0 ; h < 2 ; ++h ) {
   Data Q = quad_data();
   Q.hQ[ 0 ] << 1 , 0 ,
                0 , -1;
   if( h )
    Q.hQ[ 0 ] << 1 , 2 ,
                 2 , 1;
   HQPBlock bq;
   fresh( bq , Q , "block-cone-quad.txt" );
   bq.generate_abstract_variables();
   CHECK( throws< std::invalid_argument >( [ & ]() {
           bq.generate_abstract_constraints(); } ) );
   CHECK( bq.get_eq().empty() && bq.get_rsoc_cones().empty() );
   }
  delete cuts;
  delete stcc;
  delete stvv;
  }
 std::cout << " the refused bits and Q" << ( errors == e0 ? " -> OK" :
                                             " -> KO" ) << std::endl;
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 // the instance files given, if any, and nothing else
 if( argc > 1 ) {
  std::cout << "HQPStageSolver on the instance files" << std::endl;
  for( int i = 1 ; i < argc ; ++i )
   test_file( argv[ i ] );
  // the pairs of consecutive steps of the same run, <run>_s<step>.nc4
  auto split = []( const std::string & f , std::string & run ) {
   const std::string nm = std::filesystem::path( f ).stem().string();
   const auto k = nm.rfind( "_s" );
   if( ( k == std::string::npos ) || ( k + 2 >= nm.size() ) ||
       ( nm.find_first_not_of( "0123456789" , k + 2 ) != std::string::npos ) )
    return( -1L );
   run = nm.substr( 0 , k );
   return( std::stol( nm.substr( k + 2 ) ) );
   };
  for( int i = 2 ; i < argc ; ++i ) {
   std::string r0 , r1;
   const long s0 = split( argv[ i - 1 ] , r0 ) , s1 = split( argv[ i ] , r1 );
   if( ( s0 >= 0 ) && ( r0 == r1 ) && ( s1 == s0 + 1 ) )
    test_steps( argv[ i - 1 ] , argv[ i ] );
   }
  std::cout << ( errors ? "HQPBlock: FAILED" : "HQPBlock: all tests passed" )
	    << std::endl;
  return( errors ? 1 : 0 );
  }

 test_load();
 test_abstract();
 test_levels();
 test_modifications();
 test_netcdf();
 test_print();
 test_hard_rows();
 test_quad_rows();
 test_conic_rows();
 test_cut_rows();
 test_lifted_cuts();
 test_cone_rows();
 test_lazy_rows();
 test_implied_rows();
 test_cover();
 test_tangents();
 test_aggregate();
 test_adaptive_theta();
 test_tol_forms();
 test_relative_violation();
 test_hard_setters();
 test_reg_weights();
 test_refix();
 test_scale();
 test_dist();
 test_dist_benders();
 test_stage_data();
 test_recursion();
 test_split_recursion();
 test_piecewise_min();
 test_stage_solver();
 test_level_scale();
 test_daqp();
 test_daqp_eqred();
 test_merge_zero();

 std::cout << ( errors ? "HQPBlock: FAILED" : "HQPBlock: all tests passed" )
           << std::endl;
 return( errors ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- End File test.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
