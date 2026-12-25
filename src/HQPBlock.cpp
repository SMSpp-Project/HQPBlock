/*--------------------------------------------------------------------------*/
/*--------------------------- File HQPBlock.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the HQPBlock class, which implements the Block concept
 * [see Block.h] for a hierarchical (lexicographic) Quadratic Program.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "HQPBlock.h"

#include <algorithm>

#include <cmath>

#include <initializer_list>

#include <limits>

#include <numeric>

#include <set>

#include <Eigen/Eigenvalues>

#include "ColVariableSolution.h"

#include "SMSnetCDF.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register HQPBlock in the Block factory

SMSpp_insert_in_factory_cpp_1( HQPBlock );

/*--------------------------------------------------------------------------*/
/*--------------------------- LOCAL FUNCTIONS ------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

// reads the rows of all the levels of one kind (equality or inequality) out
// of the netCDF group, as described in HQPBlock::deserialize(); if !
// levels, the hard rows of one kind, as the only level P = 1 with neither
// the variable of the rows of each level nor the weights

void read_rows( const netCDF::NcGroup & group , const std::string & pfx ,
                std::size_t n , std::size_t P ,
                std::vector< HQPBlock::SparseMatrix > & M ,
                std::vector< std::vector< double > > & rhs ,
                std::vector< std::vector< double > > & wgh ,
                bool levels = true )
{
 M.assign( P , HQPBlock::SparseMatrix() );
 rhs.assign( P , {} );
 wgh.assign( P , {} );

 std::size_t m = 0;
 ::deserialize_dim( group , "Num" + pfx + "Rows" , m );
 if( ! m ) {
  for( auto & Mp : M )
   Mp.resize( 0 , n );
  return;
  }

 std::vector< unsigned int > rows( 1 , m );
 if( levels )
  ::deserialize( group , pfx + "Rows" , P , rows , false );
 std::size_t nnz = 0;
 ::deserialize_dim( group , "Num" + pfx + "Elements" , nnz );
 std::vector< unsigned int > start , index;
 std::vector< double > value , r , w;
 ::deserialize( group , pfx + "Start" , m , start , false );
 if( nnz ) {
  ::deserialize( group , pfx + "Index" , nnz , index , false );
  ::deserialize( group , pfx + "Value" , nnz , value , false );
  }
 ::deserialize( group , pfx + "RHS" , m , r , false );
 if( levels )
  ::deserialize( group , pfx + "Weight" , m , w , true );

 if( std::accumulate( rows.begin() , rows.end() , std::size_t( 0 ) ) != m )
  throw( std::invalid_argument( "HQPBlock::deserialize: the sum of " + pfx +
                                "Rows is not Num" + pfx + "Rows" ) );

 for( std::size_t i = 0 , p = 0 , first = 0 ; p < P ; ++p ) {
  std::vector< Eigen::Triplet< double > > trp;
  for( std::size_t h = 0 ; h < rows[ p ] ; ++h , ++i ) {
   const std::size_t end = ( i + 1 < m ) ? start[ i + 1 ] : nnz;
   if( ( start[ i ] > end ) || ( end > nnz ) )
    throw( std::invalid_argument( "HQPBlock::deserialize: " + pfx +
                                  "Start is not non-decreasing" ) );
   for( std::size_t k = start[ i ] ; k < end ; ++k ) {
    if( index[ k ] >= n )
     throw( std::invalid_argument( "HQPBlock::deserialize: " + pfx +
                                   "Index out of NumVar" ) );
    trp.emplace_back( h , index[ k ] , value[ k ] );
    }
   }
  M[ p ].resize( rows[ p ] , n );
  M[ p ].setFromTriplets( trp.begin() , trp.end() );
  rhs[ p ].assign( r.begin() + first , r.begin() + first + rows[ p ] );
  if( ! w.empty() )
   wgh[ p ].assign( w.begin() + first , w.begin() + first + rows[ p ] );
  first += rows[ p ];
  }
 }

/*--------------------------------------------------------------------------*/
// writes the rows of all the levels of one kind (equality or inequality)
// into the netCDF group, as described in HQPBlock::deserialize(); with no
// levels, the hard rows of one kind (M of one element), with no variable of
// the rows of each level

void write_rows( netCDF::NcGroup & group , const std::string & pfx ,
                 const netCDF::NcDim * levels ,
                 const std::vector< HQPBlock::SparseMatrix > & M ,
                 const std::vector< double > & rhs ,
                 const std::vector< double > & wgh )
{
 if( rhs.empty() )
  return;

 std::vector< unsigned int > rows , start , index;
 std::vector< double > value;
 for( const auto & Mp : M ) {
  rows.push_back( Mp.rows() );
  for( Eigen::Index i = 0 ; i < Mp.rows() ; ++i ) {
   start.push_back( index.size() );
   for( HQPBlock::SparseMatrix::InnerIterator it( Mp , i ) ; it ; ++it ) {
    index.push_back( it.col() );
    value.push_back( it.value() );
    }
   }
  }

 auto dm = group.addDim( "Num" + pfx + "Rows" , rhs.size() );
 if( levels )
  group.addVar( pfx + "Rows" , netCDF::NcUint() , *levels ).putVar(
                                                               rows.data() );
 group.addVar( pfx + "Start" , netCDF::NcUint() , dm ).putVar(
                                                              start.data() );
 if( ! index.empty() ) {
  auto de = group.addDim( "Num" + pfx + "Elements" , index.size() );
  group.addVar( pfx + "Index" , netCDF::NcUint() , de ).putVar(
                                                              index.data() );
  group.addVar( pfx + "Value" , netCDF::NcDouble() , de ).putVar(
                                                              value.data() );
  }
 group.addVar( pfx + "RHS" , netCDF::NcDouble() , dm ).putVar( rhs.data() );
 if( std::any_of( wgh.begin() , wgh.end() ,
                  []( double x ) { return( x != 1 ); } ) )
  group.addVar( pfx + "Weight" , netCDF::NcDouble() , dm ).putVar(
                                                               wgh.data() );
 }

/*--------------------------------------------------------------------------*/
// checks the stage structure of a hierarchy of n variables, P levels, me
// equality and mi inequality rows, as described in HQPBlock::StageData

void check_stages( const HQPBlock::StageData & st , std::size_t n ,
		   std::size_t P , std::size_t me , std::size_t mi )
{
 auto fail = []( const std::string & what ) {
  throw( std::invalid_argument( "HQPBlock::guts_of_load: " + what ) );
  };

 const auto N = st.num_stages;
 if( ! N ) {
  if( ! ( st.var_stage.empty() && st.var_state.empty() &&
	  st.eq_stage.empty() && st.ineq_stage.empty() &&
	  ( st.dynamics_level == 0 ) ) )
   fail( "stage data with no stages" );
  return;
  }

 if( ( st.var_stage.size() != n ) || ( st.var_state.size() != n ) )
  fail( "VarStage or VarState has not n entries" );
 for( std::size_t j = 0 ; j < n ; ++j ) {
  if( st.var_state[ j ] > 1 )
   fail( "VarState of column " + std::to_string( j ) + " is not 0 or 1" );
  if( st.var_stage[ j ] + ( st.var_state[ j ] ? 0 : 1 ) > N )
   fail( "column " + std::to_string( j ) + " out of the stages" );
  }

 for( int k = 0 ; k < 2 ; ++k ) {
  const auto & rs = k ? st.ineq_stage : st.eq_stage;
  if( rs.empty() )
   continue;
  if( rs.size() != ( k ? mi : me ) )
   fail( std::string( k ? "IneqStage" : "EqStage" ) + " has not one entry "
						      "for each row" );
  if( std::any_of( rs.begin() , rs.end() ,
		   [ N ]( auto r ) { return( r >= N ); } ) )
   fail( std::string( k ? "IneqStage" : "EqStage" ) + " out of the "
						      "stages" );
  }

 if( st.dynamics_level >= P )
  fail( "DynamicsLevel is not a level" );
 }

/*--------------------------------------------------------------------------*/
// the nonlinear hard rows, on the matrices of HQPBlock::HardRows

using SpMat = Eigen::SparseMatrix< double , Eigen::RowMajor >;
using Vec_double = std::vector< double >;

// the product of the row i of M with x

double row_dot( const SpMat & M , Eigen::Index i , const Vec_double & x )
{
 double v = 0;
 for( SpMat::InnerIterator it( M , i ) ; it ; ++it )
  v += it.value() * x[ it.col() ];
 return( v );
 }

/*--------------------------------------------------------------------------*/
// | M_i | | x |, the scale of the product of the row i of M with x

double abs_row_dot( const SpMat & M , Eigen::Index i , const Vec_double & x )
{
 double v = 0;
 for( SpMat::InnerIterator it( M , i ) ; it ; ++it )
  v += std::abs( it.value() * x[ it.col() ] );
 return( v );
 }

/*--------------------------------------------------------------------------*/
// true if the row i of M has no nonzero, explicit zeros apart

bool zero_row( const SpMat & M , Eigen::Index i )
{
 for( SpMat::InnerIterator it( M , i ) ; it ; ++it )
  if( it.value() != 0 )
   return( false );
 return( true );
 }

/*--------------------------------------------------------------------------*/
// the scale max{ 1 , | s_1 | , ... } of a hard row whose violation is
// computed from the values s_h [see HQPBlock::hard_row_violation()]

double viol_scale( std::initializer_list< double > s )
{
 double sc = 1;
 for( auto v : s )
  sc = std::max( sc , std::abs( v ) );
 return( sc );
 }

/*--------------------------------------------------------------------------*/
// the violation viol of a hard row of scale sc relative to it, the one
// measure of all the tests of the hard rows; on an infinite scale, + or -
// infinity for a positive or negative viol (the latter, e.g., for a right-
// hand side + infinity, the row never being violated), as in
// ConeConstraint::relative_violation()

double relative_violation( double viol , double sc )
{
 if( std::isinf( sc ) ) {
  if( viol > 0 )
   return( std::numeric_limits< double >::infinity() );
  if( viol < 0 )
   return( - std::numeric_limits< double >::infinity() );
  }
 return( viol / sc );
 }

/*--------------------------------------------------------------------------*/
// g += a times the row i of M

void add_row( const SpMat & M , Eigen::Index i , double a , Vec_double & g )
{
 for( SpMat::InnerIterator it( M , i ) ; it ; ++it )
  g[ it.col() ] += a * it.value();
 }

/*--------------------------------------------------------------------------*/

double dot( const Vec_double & a , const Vec_double & b )
{
 return( std::inner_product( a.begin() , a.end() , b.begin() , 0.0 ) );
 }

/*--------------------------------------------------------------------------*/
// 1/2 x' Q x + c' x, c the row i of Cq and Q its lower triangle, and in *g
// (if not nullptr) its gradient Q x + c

double quad_value( const SpMat & Q , const SpMat & Cq , Eigen::Index i ,
		   const Vec_double & x , Vec_double * g )
{
 double v = row_dot( Cq , i , x );
 if( g ) {
  g->assign( x.size() , 0 );
  add_row( Cq , i , 1 , *g );
  }
 for( Eigen::Index j = 0 ; j < Q.rows() ; ++j )
  for( SpMat::InnerIterator it( Q , j ) ; it ; ++it ) {
   const Eigen::Index k = it.col();
   if( k == j ) {
    v += it.value() * x[ j ] * x[ j ] / 2;
    if( g )
     ( *g )[ j ] += it.value() * x[ j ];
    continue;
    }
   v += it.value() * x[ j ] * x[ k ];
   if( g ) {
    ( *g )[ j ] += it.value() * x[ k ];
    ( *g )[ k ] += it.value() * x[ j ];
    }
   }
 return( v );
 }

/*--------------------------------------------------------------------------*/
// log sum_k c_k exp( a_k' x + b_k ), a_k the rows of A, computed shifted by
// the largest term, and in *g (if not nullptr) its gradient A' sigma, sigma_k
// being the term k divided by the sum; - infinity if A has no rows

double lse_value( const SpMat & A , const Vec_double & b ,
                  const Vec_double & c , const Vec_double & x ,
                  Vec_double * g )
{
 if( g )
  g->assign( x.size() , 0 );
 const Eigen::Index K = A.rows();
 Vec_double t( K );
 double m = - std::numeric_limits< double >::infinity();
 for( Eigen::Index k = 0 ; k < K ; ++k ) {
  t[ k ] = row_dot( A , k , x ) + b[ k ] + std::log( c[ k ] );
  if( std::isnan( t[ k ] ) )
   return( t[ k ] );
  m = std::max( m , t[ k ] );
  }
 if( ! std::isfinite( m ) )
  return( m );

 double s = 0;
 for( auto & tk : t )
  s += ( tk = std::exp( tk - m ) );
 if( g )
  for( Eigen::Index k = 0 ; k < K ; ++k )
   add_row( A , k , t[ k ] / s , *g );
 return( m + std::log( s ) );
 }

/*--------------------------------------------------------------------------*/
// || z ||_p, z = A x + b and p >= 1 finite, computed scaled by the largest
// | z_k |, and in *g (if not nullptr) A' w and in *w (if not nullptr) w,
// the vector of the dual norm with w' z = || z ||_p, i.e., w_k = sign( z_k )
// ( | z_k | / || z ||_p )^( p - 1 ), and w = 0 if z = 0

double pnorm_value( const SpMat & A , const Vec_double & b , double p ,
		    const Vec_double & x , Vec_double * g , Vec_double * w )
{
 const Eigen::Index K = A.rows();
 if( g )
  g->assign( x.size() , 0 );
 if( w )
  w->assign( K , 0 );
 Vec_double z( K );
 double mz = 0;
 for( Eigen::Index k = 0 ; k < K ; ++k ) {
  z[ k ] = row_dot( A , k , x ) + b[ k ];
  if( std::isnan( z[ k ] ) )
   return( z[ k ] );
  mz = std::max( mz , std::abs( z[ k ] ) );
  }
 if( mz == 0 )
  return( 0 );

 double nrm = 0;
 if( p == 1 )
  for( auto zk : z )
   nrm += std::abs( zk );
 else {
  for( auto zk : z )
   nrm += std::pow( std::abs( zk ) / mz , p );
  nrm = mz * std::pow( nrm , 1 / p );
  }

 if( g || w )
  for( Eigen::Index k = 0 ; k < K ; ++k ) {
   if( z[ k ] == 0 )
    continue;
   const double wk = std::copysign( ( p == 1 ) ? 1.0 :
                                    std::pow( std::abs( z[ k ] ) / nrm ,
                                              p - 1 ) , z[ k ] );
   if( g )
    add_row( A , k , wk , *g );
   if( w )
    ( *w )[ k ] = wk;
   }
 return( nrm );
 }

/*--------------------------------------------------------------------------*/
// the end hi of a bracket [ lo , hi ] of the root in ( 0 , 1 ) of the convex
// phi, phi( 0 ) = f0 < 0 < phi( 1 ) = f1, with 0 <= phi( hi ) <= ftol, by
// regula falsi with the Illinois correction, bisecting when the step falls
// out of the bracket or phi is NaN (taken as positive); at most 200 steps

template< class F >
double boundary( const F & phi , double f0 , double f1 , double ftol )
{
 const double inf = std::numeric_limits< double >::infinity();
 double lo = 0 , hi = 1 , wlo = f0 , whi = f1 , fhi = f1;
 int side = 0;
 for( int it = 0 ; ( it < 200 ) && ( fhi > ftol ) && ( hi - lo > 1e-15 ) ;
      ++it ) {
  double t = ( lo * whi - hi * wlo ) / ( whi - wlo );
  if( ! ( ( t > lo ) && ( t < hi ) ) )
   t = ( lo + hi ) / 2;
  const double ft = phi( t );
  if( ! ( ft < 0 ) ) {
   hi = t;
   fhi = whi = std::isnan( ft ) ? inf : ft;
   if( side > 0 )
    wlo /= 2;
   side = 1;
   }
  else {
   lo = t;
   wlo = ft;
   if( side < 0 )
    whi /= 2;
   side = -1;
   }
  }
 return( hi );
 }

/*--------------------------------------------------------------------------*/
// the tolerance in the Configuration c, a SimpleConfiguration< double > or
// a SimpleConfiguration< std::pair< double , int > >, which also gives the
// int; false if c is neither

bool extract_pair( Configuration * c , double & tol , int & bits )
{
 if( auto tc = dynamic_cast< SimpleConfiguration< double > * >( c ) ) {
  tol = tc->f_value;
  return( true );
  }
 if( auto tc = dynamic_cast< SimpleConfiguration< std::pair< double ,
                                                  int > > * >( c ) ) {
  tol = tc->f_value.first;
  bits = tc->f_value.second;
  return( true );
  }
 return( false );
 }

/*--------------------------------------------------------------------------*/
// the parameters of the cuts in the Configuration c, as extract_pair() or a
// SimpleConfiguration< std::vector< double > >, which also gives the most
// cuts q of a row at a call, the age a of removal, the tolerance ltol of
// the lazy rows and the fraction theta of the excess of the terms covered
// [see HQPBlock::generate_dynamic_constraints()], and in m the entries
// after theta; false if c is none of them, std::invalid_argument naming
// the method who if q and a are not non-negative integers, ltol is
// negative, theta is not in [ 0 , 1 ] or an entry of m is out of its
// range; ltol is tol, theta is 0 and m is CutMore() if c does not give
// them

struct CutMore
{
 std::size_t ntan = 1;  ///< the tangents of a term at a call
 double h = 0;          ///< their step, 0 if from the tolerance
 double mu = 1;         ///< the share of a term to be out of the aggregate
 double kappa = 0.5;    ///< the decrease of the excess not raising theta
 double gamma = 4;      ///< the cuts for each term not lowering theta
 };

bool extract_cuts( Configuration * c , double & tol , int & bits ,
                   std::size_t & q , std::size_t & age , double & ltol ,
                   double & theta , const char * who ,
                   CutMore * m = nullptr )
{
 theta = 0;
 if( m )
  *m = CutMore();
 if( extract_pair( c , tol , bits ) ) {
  ltol = tol;
  return( true );
  }
 auto vc = dynamic_cast< SimpleConfiguration< std::vector< double > > * >( c );
 if( ! vc )
  return( false );
 const auto & v = vc->f_value;
 if( v.size() > 0 )
  tol = v[ 0 ];
 const auto bad = [ who ]( const char * what ) {
  return( std::invalid_argument( std::string( "HQPBlock::" ) + who + ": " +
                                 what ) );
  };
 for( std::size_t h = 1 ; h < std::min( v.size() , std::size_t( 4 ) ) ; ++h )
  if( ! ( ( v[ h ] >= 0 ) && ( v[ h ] == std::floor( v[ h ] ) ) ) )
   throw( bad( h == 1 ? "the bits are no non-negative integer" :
               h == 2 ? "the number of cuts is no non-negative integer" :
                        "the age is no non-negative integer" ) );
 if( v.size() > 1 )
  bits = int( v[ 1 ] );
 if( v.size() > 2 )
  q = std::size_t( v[ 2 ] );
 if( v.size() > 3 )
  age = std::size_t( v[ 3 ] );
 ltol = tol;
 if( v.size() > 4 ) {
  if( ! ( v[ 4 ] >= 0 ) )
   throw( bad( "the tolerance of the lazy rows is negative" ) );
  ltol = v[ 4 ];
  }
 if( v.size() > 5 ) {
  if( ! ( ( v[ 5 ] >= 0 ) && ( v[ 5 ] <= 1 ) ) )
   throw( bad( "the fraction of the excess is not in [ 0 , 1 ]" ) );
  theta = v[ 5 ];
  }
 if( v.size() > 6 ) {
  if( ! ( ( v[ 6 ] >= 1 ) && ( v[ 6 ] == std::floor( v[ 6 ] ) ) ) )
   throw( bad( "the number of tangents is no positive integer" ) );
  if( m )
   m->ntan = std::size_t( v[ 6 ] );
  }
 if( v.size() > 7 ) {
  if( ! ( v[ 7 ] >= 0 ) )
   throw( bad( "the step of the tangents is negative" ) );
  if( m )
   m->h = v[ 7 ];
  }
 if( v.size() > 8 ) {
  if( ! ( v[ 8 ] >= 0 ) )
   throw( bad( "the share of the active terms is negative" ) );
  if( m )
   m->mu = v[ 8 ];
  }
 if( v.size() > 9 ) {
  if( ! ( ( v[ 9 ] >= 0 ) && ( v[ 9 ] <= 1 ) ) )
   throw( bad( "the decrease of the excess is not in [ 0 , 1 ]" ) );
  if( m )
   m->kappa = v[ 9 ];
  }
 if( v.size() > 10 ) {
  if( ! ( v[ 10 ] >= 0 ) )
   throw( bad( "the cuts for each term are negative" ) );
  if( m )
   m->gamma = v[ 10 ];
  }
 return( true );
 }

/*--------------------------------------------------------------------------*/
// the cut g' x <= rhs on the columns x, divided by max{ 1 , || g ||_inf },
// in cf (by increasing column) and in rhs, the factor in scale; false if it
// is not finite

bool scale_cut( const Vec_double & g , double & rhs ,
                std::vector< ColVariable > & x ,
                LinearFunction::v_coeff_pair & cf , double & scale )
{
 if( ! std::isfinite( rhs ) )
  return( false );
 scale = 1;
 for( auto gj : g ) {
  if( ! std::isfinite( gj ) )
   return( false );
  scale = std::max( scale , std::abs( gj ) );
  }

 cf.clear();
 for( std::size_t j = 0 ; j < g.size() ; ++j )
  if( g[ j ] != 0 )
   cf.emplace_back( & x[ j ] , g[ j ] / scale );
 rhs /= scale;
 return( true );
 }

/*--------------------------------------------------------------------------*/
// true if the lower triangle Q is diagonal, the columns with a nonzero on
// the diagonal in J

bool diagonal( const SpMat & Q , std::vector< HQPBlock::Index > & J )
{
 J.clear();
 for( Eigen::Index j = 0 ; j < Q.rows() ; ++j )
  for( SpMat::InnerIterator it( Q , j ) ; it ; ++it )
   if( it.value() != 0 ) {
    if( it.col() != j )
     return( false );
    J.push_back( j );
    }
 return( true );
 }

/*--------------------------------------------------------------------------*/
// the bits of a static_constraints Configuration, of any of its shapes [see
// HQPBlock::generate_abstract_constraints()], 0 if it is none of them

int static_bits( Configuration * c )
{
 if( auto sci = dynamic_cast< SimpleConfiguration< int > * >( c ) )
  return( sci->f_value );
 if( auto scp = dynamic_cast< SimpleConfiguration< std::pair< int , int > >
                              * >( c ) )
  return( scp->f_value.first );
 if( auto scv = dynamic_cast< SimpleConfiguration< std::vector< int > > * >(
                                                                        c ) )
  return( scv->f_value.empty() ? 0 : scv->f_value[ 0 ] );
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
// in Lt the r x n matrix L' with L L' = Q, Q being given by its lower
// triangle, on the columns of the entries of Q: the square roots of the
// diagonal if Q is diagonal, otherwise sqrt( lambda ) v' for each
// eigenpair of Q on those columns with lambda > delta lambda_max; false if
// some eigenvalue (or entry of a diagonal Q) is below - delta lambda_max,
// i.e., if Q is not positive semidefinite

bool quad_factor( const SpMat & Q , SpMat & Lt )
{
 constexpr double delta = 1e-6;
 const Eigen::Index n = Q.cols();
 std::vector< Eigen::Triplet< double > > trp;
 Eigen::Index r = 0;
 std::vector< HQPBlock::Index > J;
 if( diagonal( Q , J ) ) {
  double lmax = 0;
  for( auto j : J )
   lmax = std::max( lmax , Q.coeff( j , j ) );
  for( auto j : J ) {
   const double q = Q.coeff( j , j );
   if( q < - delta * lmax )
    return( false );
   if( q > delta * lmax )
    trp.emplace_back( r++ , j , std::sqrt( q ) );
   }
  Lt.resize( r , n );
  Lt.setFromTriplets( trp.begin() , trp.end() );
  Lt.makeCompressed();
  return( true );
  }

 // the columns of the entries, and Q on them, dense and symmetric
 std::vector< Eigen::Index > pos( n , -1 );
 J.clear();
 const auto col = [ & ]( Eigen::Index j ) {
  if( pos[ j ] < 0 ) {
   pos[ j ] = J.size();
   J.push_back( j );
   }
  return( pos[ j ] );
  };
 for( Eigen::Index j = 0 ; j < Q.rows() ; ++j )
  for( SpMat::InnerIterator it( Q , j ) ; it ; ++it ) {
   col( j );
   col( it.col() );
   }
 const Eigen::Index m = J.size();
 Eigen::MatrixXd D = Eigen::MatrixXd::Zero( m , m );
 for( Eigen::Index j = 0 ; j < Q.rows() ; ++j )
  for( SpMat::InnerIterator it( Q , j ) ; it ; ++it ) {
   D( pos[ j ] , pos[ it.col() ] ) = it.value();
   D( pos[ it.col() ] , pos[ j ] ) = it.value();
   }

 Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd > es( D );
 if( es.info() != Eigen::Success )
  return( false );
 const auto & lam = es.eigenvalues();  // in increasing order
 const double lmax = std::max( 0.0 , lam( m - 1 ) );
 if( lam( 0 ) < - delta * lmax )
  return( false );
 for( Eigen::Index h = m ; h-- > 0 ; ) {
  if( ! ( lam( h ) > delta * lmax ) )
   break;
  const double s = std::sqrt( lam( h ) );
  for( Eigen::Index q = 0 ; q < m ; ++q )
   if( const double v = s * es.eigenvectors()( q , h ) ; v != 0 )
    trp.emplace_back( r , J[ q ] , v );
  ++r;
  }
 Lt.resize( r , n );
 Lt.setFromTriplets( trp.begin() , trp.end() );
 Lt.makeCompressed();
 return( true );
 }

/*--------------------------------------------------------------------------*/

}  // end( unnamed namespace )

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void HQPBlock::load( Index n , std::vector< SparseMatrix > && A ,
		     std::vector< Vec_double > && b ,
		     std::vector< SparseMatrix > && C ,
		     std::vector< Vec_double > && d ,
		     std::vector< Vec_double > && we ,
		     std::vector< Vec_double > && wi , double eps ,
		     Vec_double && rw , StageData && stages ,
		     HardRows && hard )
{
 guts_of_load( n , std::move( A ) , std::move( b ) , std::move( C ) ,
	       std::move( d ) , std::move( we ) , std::move( wi ) , eps ,
	       std::move( rw ) , std::move( stages ) , std::move( hard ) );

 // whoever is listening has to find the abstract representation there
 if( anyone_there() ) {
  generate_abstract_variables();
  generate_abstract_constraints();
  generate_objective();
  add_Modification( std::make_shared< NBModification >( this ) );
  }
 }  // end( HQPBlock::load( memory ) )

/*--------------------------------------------------------------------------*/

void HQPBlock::guts_of_load( Index n , std::vector< SparseMatrix > && A ,
			     std::vector< Vec_double > && b ,
			     std::vector< SparseMatrix > && C ,
			     std::vector< Vec_double > && d ,
			     std::vector< Vec_double > && we ,
			     std::vector< Vec_double > && wi , double eps ,
			     Vec_double && rw , StageData && stages ,
			     HardRows && hard )
{
 const Index P = A.size();
 if( ( ! n ) || ( ! P ) )
  throw( std::invalid_argument( "HQPBlock::guts_of_load: no variables or "
                                "no levels" ) );
 if( ( b.size() != P ) || ( C.size() != P ) || ( d.size() != P ) ||
     ( ( ! we.empty() ) && ( we.size() != P ) ) ||
     ( ( ! wi.empty() ) && ( wi.size() != P ) ) )
  throw( std::invalid_argument( "HQPBlock::guts_of_load: the vectors of "
                                "the levels have different sizes" ) );
 if( ! ( eps >= 0 ) )
  throw( std::invalid_argument( "HQPBlock::guts_of_load: negative "
                                "regularization" ) );
 if( ( ! rw.empty() ) && ( rw.size() != n ) )
  throw( std::invalid_argument( "HQPBlock::guts_of_load: wrong size of "
                                "the weights of the regularization" ) );
 if( std::any_of( rw.begin() , rw.end() ,
                  []( double r ) { return( ! ( r > 0 ) ); } ) )
  throw( std::invalid_argument( "HQPBlock::guts_of_load: a weight of the "
                                "regularization is not positive" ) );

 for( Index p = 0 ; p < P ; ++p ) {
  if( ( Index( A[ p ].cols() ) != n ) || ( Index( C[ p ].cols() ) != n ) )
   throw( std::invalid_argument( "HQPBlock::guts_of_load: A or C of level " +
                                 std::to_string( p ) + " has not n "
                                 "columns" ) );
  if( ( Index( A[ p ].rows() ) != b[ p ].size() ) ||
      ( Index( C[ p ].rows() ) != d[ p ].size() ) )
   throw( std::invalid_argument( "HQPBlock::guts_of_load: A and b, or C "
                                 "and d, of level " + std::to_string( p ) +
                                 " have different sizes" ) );
  if( ( ! we.empty() ) && ( ! we[ p ].empty() ) &&
      ( we[ p ].size() != b[ p ].size() ) )
   throw( std::invalid_argument( "HQPBlock::guts_of_load: wrong size of "
                                 "we of level " + std::to_string( p ) ) );
  if( ( ! wi.empty() ) && ( ! wi[ p ].empty() ) &&
      ( wi[ p ].size() != d[ p ].size() ) )
   throw( std::invalid_argument( "HQPBlock::guts_of_load: wrong size of "
                                 "wi of level " + std::to_string( p ) ) );
  }

 // the hard rows: a matrix of no rows is none, whatever its columns
 for( int k = 0 ; k < 2 ; ++k ) {
  auto & M = k ? hard.C : hard.A;
  const auto & r = k ? hard.d : hard.b;
  if( ! M.rows() )
   M.resize( 0 , n );
  if( ( Index( M.cols() ) != n ) || ( Index( M.rows() ) != r.size() ) )
   throw( std::invalid_argument( std::string( "HQPBlock::guts_of_load: "
                                 "the hard " ) + ( k ? "C and d" : "A and "
                                 "b" ) + " have wrong sizes" ) );
  M.makeCompressed();
  }

 // the quadratic hard rows: Q[ i ] is n x n, of which the lower triangle
 // is kept
 if( ! hard.Cq.rows() )
  hard.Cq.resize( 0 , n );
 if( ( Index( hard.Cq.cols() ) != n ) ||
     ( Index( hard.Cq.rows() ) != hard.eq.size() ) ||
     ( hard.Q.size() != hard.eq.size() ) )
  throw( std::invalid_argument( "HQPBlock::guts_of_load: the hard Q, Cq "
                                "and eq have wrong sizes" ) );
 hard.Cq.makeCompressed();
 for( auto & Qi : hard.Q ) {
  if( ( Index( Qi.rows() ) != n ) || ( Index( Qi.cols() ) != n ) )
   throw( std::invalid_argument( "HQPBlock::guts_of_load: a hard Q is not "
                                 "n x n" ) );
  Qi = SparseMatrix( Qi.triangularView< Eigen::Lower >() );
  Qi.makeCompressed();
  }

 // the sum-exp and the p-norm hard rows: each matrix has n columns, its b
 // (empty meaning all 0) and its c (empty meaning all ones) one entry per
 // row of it, and the linear terms are the rows of an n-column matrix
 const auto conic = [ n ]( std::vector< SparseMatrix > & M ,
			   std::vector< Vec_double > & B ,
			   std::vector< Vec_double > * W , SparseMatrix & L ,
			   const Vec_double & u , const char * nm ) {
  const std::string what = std::string( "HQPBlock::guts_of_load: the hard " )
                           + nm;
  const Index m = u.size();
  if( ! L.rows() )
   L.resize( 0 , n );
  if( B.empty() )
   B.resize( m );
  if( W && W->empty() )
   W->resize( m );
  if( ( Index( L.cols() ) != n ) || ( Index( L.rows() ) != m ) ||
      ( M.size() != m ) || ( B.size() != m ) || ( W && ( W->size() != m ) ) )
   throw( std::invalid_argument( what + " rows have wrong sizes" ) );
  L.makeCompressed();
  for( Index i = 0 ; i < m ; ++i ) {
   const Index r = M[ i ].rows();
   if( ! r )
    M[ i ].resize( 0 , n );
   if( Index( M[ i ].cols() ) != n )
    throw( std::invalid_argument( what + " matrix " + std::to_string( i ) +
                                  " has not n columns" ) );
   M[ i ].makeCompressed();
   if( B[ i ].empty() )
    B[ i ].assign( r , 0 );
   if( B[ i ].size() != r )
    throw( std::invalid_argument( what + " b " + std::to_string( i ) +
                                  " has wrong size" ) );
   if( ! W )
    continue;
   auto & w = ( *W )[ i ];
   if( w.empty() )
    w.assign( r , 1 );
   if( w.size() != r )
    throw( std::invalid_argument( what + " c " + std::to_string( i ) +
                                  " has wrong size" ) );
   for( auto c : w )
    if( ! ( c > 0 ) )
     throw( std::invalid_argument( what + " c " + std::to_string( i ) +
                                   " is not positive" ) );
   }
  };
 conic( hard.SE , hard.SEb , & hard.SEc , hard.SEl , hard.se , "sum-exp" );
 conic( hard.PN , hard.PNb , nullptr , hard.PNl , hard.pn , "p-norm" );
 if( hard.PNs.empty() )
  hard.PNs.assign( hard.pn.size() , 1 );
 if( ( hard.PNp.size() != hard.pn.size() ) ||
     ( hard.PNs.size() != hard.pn.size() ) )
  throw( std::invalid_argument( "HQPBlock::guts_of_load: the hard PNp or "
                                "PNs have wrong sizes" ) );
 for( Index i = 0 ; i < hard.pn.size() ; ++i )
  if( ( ! ( hard.PNp[ i ] >= 1 ) ) || ( ! std::isfinite( hard.PNp[ i ] ) ) ||
      ( ! ( hard.PNs[ i ] > 0 ) ) || ( ! std::isfinite( hard.PNs[ i ] ) ) )
   throw( std::invalid_argument( "HQPBlock::guts_of_load: the hard p-norm "
                                 "row " + std::to_string( i ) + " has not "
                                 "p >= 1 and s > 0" ) );

 Index me = 0 , mi = 0;
 for( Index p = 0 ; p < P ; ++p ) {
  me += b[ p ].size();
  mi += d[ p ].size();
  }
 check_stages( stages , n , P , me , mi );

 guts_of_destructor();

 f_n = n;
 f_stages = std::move( stages );
 f_hard = std::move( hard );
 f_eps = eps;
 v_rw = std::move( rw );
 v_center.clear();

 v_eq_start.assign( P + 1 , 0 );
 v_in_start.assign( P + 1 , 0 );
 v_b.clear();
 v_d.clear();
 v_we.clear();
 v_wi.clear();
 v_tol_form.clear();
 for( Index p = 0 ; p < P ; ++p ) {
  A[ p ].makeCompressed();
  C[ p ].makeCompressed();
  v_eq_start[ p + 1 ] = v_eq_start[ p ] + b[ p ].size();
  v_in_start[ p + 1 ] = v_in_start[ p ] + d[ p ].size();
  v_b.insert( v_b.end() , b[ p ].begin() , b[ p ].end() );
  v_d.insert( v_d.end() , d[ p ].begin() , d[ p ].end() );
  if( we.empty() || we[ p ].empty() )
   v_we.insert( v_we.end() , b[ p ].size() , 1.0 );
  else
   v_we.insert( v_we.end() , we[ p ].begin() , we[ p ].end() );
  if( wi.empty() || wi[ p ].empty() )
   v_wi.insert( v_wi.end() , d[ p ].size() , 1.0 );
  else
   v_wi.insert( v_wi.end() , wi[ p ].begin() , wi[ p ].end() );
  }
 v_A = std::move( A );
 v_C = std::move( C );

 // the abstract representation is that of level 0
 f_level = 0;
 f_relax_lower = false;
 v_lvl_state.assign( P , char( kFree ) );
 v_lvl_obj.assign( P , 0 );
 v_lvl_obj[ 0 ] = 1;

 }  // end( HQPBlock::guts_of_load )

/*--------------------------------------------------------------------------*/

void HQPBlock::deserialize( const netCDF::NcGroup & group )
{
 std::size_t n = 0 , P = 0;
 ::deserialize_dim( group , "NumVar" , n , false );
 ::deserialize_dim( group , "NumLevels" , P , false );

 std::vector< SparseMatrix > A , C;
 std::vector< Vec_double > b , d , we , wi;
 read_rows( group , "Eq" , n , P , A , b , we );
 read_rows( group , "Ineq" , n , P , C , d , wi );

 double eps = 0;
 ::deserialize( group , eps , "Regularization" , true );
 Vec_double rw;
 ::deserialize( group , "RegularizationWeight" , n , rw , true );

 StageData st;
 std::size_t N = 0;
 ::deserialize_dim( group , "NumStages" , N );
 if( N ) {
  std::size_t me = 0 , mi = 0;
  ::deserialize_dim( group , "NumEqRows" , me );
  ::deserialize_dim( group , "NumIneqRows" , mi );
  std::vector< unsigned int > vs , vt , es , is;
  ::deserialize( group , "VarStage" , n , vs , false );
  ::deserialize( group , "VarState" , n , vt , false );
  if( me )
   ::deserialize( group , "EqStage" , me , es , true );
  if( mi )
   ::deserialize( group , "IneqStage" , mi , is , true );
  unsigned int dl = 0;
  ::deserialize( group , dl , "DynamicsLevel" , true );
  st.num_stages = N;
  st.var_stage.assign( vs.begin() , vs.end() );
  st.var_state.assign( vt.begin() , vt.end() );
  st.eq_stage.assign( es.begin() , es.end() );
  st.ineq_stage.assign( is.begin() , is.end() );
  st.dynamics_level = dl;
  }

 HardRows hard;
 for( int k = 0 ; k < 2 ; ++k ) {
  std::vector< SparseMatrix > M;
  std::vector< Vec_double > r , w;
  read_rows( group , k ? "HardIneq" : "HardEq" , n , 1 , M , r , w ,
             false );
  ( k ? hard.C : hard.A ) = std::move( M[ 0 ] );
  ( k ? hard.d : hard.b ) = std::move( r[ 0 ] );
  }
 {
  std::vector< SparseMatrix > M;
  std::vector< Vec_double > r , w;
  read_rows( group , "HardQuad" , n , 1 , M , r , w , false );
  hard.Cq = std::move( M[ 0 ] );
  hard.eq = std::move( r[ 0 ] );
  const Index mq = hard.eq.size();
  std::size_t nq = 0;
  ::deserialize_dim( group , "NumHardQuadQElements" , nq );
  std::vector< unsigned int > qr , qi , qj;
  std::vector< double > qv;
  if( nq ) {
   ::deserialize( group , "HardQuadQRow" , nq , qr , false );
   ::deserialize( group , "HardQuadQI" , nq , qi , false );
   ::deserialize( group , "HardQuadQJ" , nq , qj , false );
   ::deserialize( group , "HardQuadQValue" , nq , qv , false );
   }
  std::vector< std::vector< Eigen::Triplet< double > > > trp( mq );
  for( std::size_t k = 0 ; k < nq ; ++k ) {
   if( ( qr[ k ] >= mq ) || ( qi[ k ] >= n ) || ( qj[ k ] > qi[ k ] ) )
    throw( std::invalid_argument( "HQPBlock::deserialize: an element of "
                                  "a hard Q out of range, or above the "
                                  "diagonal" ) );
   trp[ qr[ k ] ].emplace_back( qi[ k ] , qj[ k ] , qv[ k ] );
   }
  hard.Q.assign( mq , SparseMatrix( n , n ) );
  for( Index i = 0 ; i < mq ; ++i )
   hard.Q[ i ].setFromTriplets( trp[ i ].begin() , trp[ i ].end() );
  }
 {
  // the sum-exp and the p-norm hard rows: their linear terms, then their
  // terms, the hard rows taking the place of the levels
  std::vector< SparseMatrix > M;
  std::vector< Vec_double > r , w;
  read_rows( group , "HardSumExp" , n , 1 , M , r , w , false );
  hard.SEl = std::move( M[ 0 ] );
  hard.se = std::move( r[ 0 ] );
  if( ! hard.se.empty() )
   read_rows( group , "HardSumExpTerm" , n , hard.se.size() , hard.SE ,
              hard.SEb , hard.SEc );
  read_rows( group , "HardPNorm" , n , 1 , M , r , w , false );
  hard.PNl = std::move( M[ 0 ] );
  hard.pn = std::move( r[ 0 ] );
  if( const std::size_t np = hard.pn.size() ) {
   read_rows( group , "HardPNormTerm" , n , np , hard.PN , hard.PNb , w );
   ::deserialize( group , "HardPNormP" , np , hard.PNp , false );
   ::deserialize( group , "HardPNormScale" , np , hard.PNs , true );
   }
  }

 // the forms of the margins of the inequality rows
 std::size_t nin = 0;
 ::deserialize_dim( group , "NumIneqRows" , nin );
 std::vector< unsigned int > tf;
 if( nin )
  ::deserialize( group , "IneqTolForm" , nin , tf , true );

 // the NBModification is issued by Block::deserialize()
 guts_of_load( n , std::move( A ) , std::move( b ) , std::move( C ) ,
	       std::move( d ) , std::move( we ) , std::move( wi ) , eps ,
	       std::move( rw ) , std::move( st ) , std::move( hard ) );
 for( auto f : tf )
  if( f > 2 )
   throw( std::invalid_argument( "HQPBlock::deserialize: an IneqTolForm "
                                 "is not 0, 1 or 2" ) );
 set_ineq_tol_form( std::vector< unsigned char >( tf.begin() , tf.end() ) );

 // whoever is listening has to find the abstract representation there
 if( anyone_there() ) {
  generate_abstract_variables();
  generate_abstract_constraints();
  generate_objective();
  }

 Block::deserialize( group );

 }  // end( HQPBlock::deserialize )

/*--------------------------------------------------------------------------*/

void HQPBlock::serialize( netCDF::NcGroup & group ) const
{
 Block::serialize( group );

 auto dn = group.addDim( "NumVar" , f_n );
 auto dl = group.addDim( "NumLevels" , get_num_levels() );

 write_rows( group , "Eq" , & dl , v_A , v_b , v_we );
 write_rows( group , "Ineq" , & dl , v_C , v_d , v_wi );
 if( ! v_tol_form.empty() ) {
  std::vector< signed char > tf( v_tol_form.begin() , v_tol_form.end() );
  group.addVar( "IneqTolForm" , netCDF::NcByte() ,
                group.getDim( "NumIneqRows" ) ).putVar( tf.data() );
  }
 write_rows( group , "HardEq" , nullptr , { f_hard.A } , f_hard.b , {} );
 write_rows( group , "HardIneq" , nullptr , { f_hard.C } , f_hard.d , {} );
 write_rows( group , "HardQuad" , nullptr , { f_hard.Cq } , f_hard.eq , {} );
 {
  std::vector< unsigned int > qr , qi , qj;
  std::vector< double > qv;
  for( Index i = 0 ; i < f_hard.Q.size() ; ++i )
   for( Index j = 0 ; j < Index( f_hard.Q[ i ].rows() ) ; ++j )
    for( SparseMatrix::InnerIterator it( f_hard.Q[ i ] , j ) ; it ; ++it ) {
     qr.push_back( i );
     qi.push_back( j );
     qj.push_back( it.col() );
     qv.push_back( it.value() );
     }
  if( ! qv.empty() ) {
   auto dq = group.addDim( "NumHardQuadQElements" , qv.size() );
   group.addVar( "HardQuadQRow" , netCDF::NcUint() , dq ).putVar(
                                                               qr.data() );
   group.addVar( "HardQuadQI" , netCDF::NcUint() , dq ).putVar( qi.data() );
   group.addVar( "HardQuadQJ" , netCDF::NcUint() , dq ).putVar( qj.data() );
   group.addVar( "HardQuadQValue" , netCDF::NcDouble() , dq ).putVar(
                                                               qv.data() );
   }
  }
 write_rows( group , "HardSumExp" , nullptr , { f_hard.SEl } , f_hard.se ,
             {} );
 if( ! f_hard.se.empty() ) {
  const auto dr = group.getDim( "NumHardSumExpRows" );
  Vec_double b , c;
  for( Index i = 0 ; i < f_hard.se.size() ; ++i ) {
   b.insert( b.end() , f_hard.SEb[ i ].begin() , f_hard.SEb[ i ].end() );
   c.insert( c.end() , f_hard.SEc[ i ].begin() , f_hard.SEc[ i ].end() );
   }
  write_rows( group , "HardSumExpTerm" , & dr , f_hard.SE , b , c );
  }
 write_rows( group , "HardPNorm" , nullptr , { f_hard.PNl } , f_hard.pn ,
             {} );
 if( ! f_hard.pn.empty() ) {
  const auto dr = group.getDim( "NumHardPNormRows" );
  Vec_double b;
  for( const auto & bi : f_hard.PNb )
   b.insert( b.end() , bi.begin() , bi.end() );
  write_rows( group , "HardPNormTerm" , & dr , f_hard.PN , b , {} );
  group.addVar( "HardPNormP" , netCDF::NcDouble() , dr ).putVar(
                                                        f_hard.PNp.data() );
  if( std::any_of( f_hard.PNs.begin() , f_hard.PNs.end() ,
                   []( double x ) { return( x != 1 ); } ) )
   group.addVar( "HardPNormScale" , netCDF::NcDouble() , dr ).putVar(
                                                        f_hard.PNs.data() );
  }

 if( f_eps != 0 )
  group.addVar( "Regularization" , netCDF::NcDouble() ).putVar( &f_eps );

 if( std::any_of( v_rw.begin() , v_rw.end() ,
                  []( double r ) { return( r != 1 ); } ) )
  group.addVar( "RegularizationWeight" , netCDF::NcDouble() , dn ).putVar(
                                                               v_rw.data() );

 if( ! f_stages.num_stages )
  return;

 group.addDim( "NumStages" , f_stages.num_stages );
 auto put = [ & ]( const std::string & name , const netCDF::NcDim & dim ,
		   const std::vector< Index > & data ) {
  std::vector< unsigned int > u( data.begin() , data.end() );
  group.addVar( name , netCDF::NcUint() , dim ).putVar( u.data() );
  };
 put( "VarStage" , dn , f_stages.var_stage );
 put( "VarState" , dn , f_stages.var_state );
 if( ! f_stages.eq_stage.empty() )
  put( "EqStage" , group.getDim( "NumEqRows" ) , f_stages.eq_stage );
 if( ! f_stages.ineq_stage.empty() )
  put( "IneqStage" , group.getDim( "NumIneqRows" ) , f_stages.ineq_stage );
 const unsigned int dyn = f_stages.dynamics_level;
 group.addVar( "DynamicsLevel" , netCDF::NcUint() ).putVar( &dyn );

 }  // end( HQPBlock::serialize )

/*--------------------------------------------------------------------------*/
/*------------------- Methods for reading the stage data -------------------*/
/*--------------------------------------------------------------------------*/

HQPBlock::Subsystems HQPBlock::get_subsystems( void ) const
{
 Subsystems sb;
 const Index n = f_n;
 sb.col.resize( n );

 // the union-find of the columns over the rows of the dynamics
 std::vector< Index > up( n );
 for( Index j = 0 ; j < n ; ++j )
  up[ j ] = j;
 auto root = [ & ]( Index j ) {
  while( up[ j ] != j )
   j = up[ j ] = up[ up[ j ] ];
  return( j );
  };
 if( f_stages.num_stages && ( f_stages.dynamics_level < v_A.size() ) ) {
  const SparseMatrix & D = v_A[ f_stages.dynamics_level ];
  for( Eigen::Index h = 0 ; h < D.outerSize() ; ++h ) {
   Index r = Inf< Index >();
   for( SparseMatrix::InnerIterator it( D , h ) ; it ; ++it ) {
    const Index c = root( Index( it.col() ) );
    if( r == Inf< Index >() )
     r = c;
    else
     if( c != r ) {
      up[ std::max( c , r ) ] = std::min( c , r );
      r = std::min( c , r );
      }
    }
   }
  }

 // the subsystems, numbered by their first column
 std::vector< Index > id( n , Inf< Index >() );
 for( Index j = 0 ; j < n ; ++j ) {
  const Index r = root( j );
  if( id[ r ] == Inf< Index >() )
   id[ r ] = sb.num++;
  sb.col[ j ] = id[ r ];
  }

 // the owner of each row
 auto owners = [ & ]( const std::vector< SparseMatrix > & M ,
		      std::vector< Index > & own ) {
  for( const auto & Mp : M )
   for( Eigen::Index h = 0 ; h < Mp.outerSize() ; ++h ) {
    Index o = Inf< Index >();
    bool first = true;
    for( SparseMatrix::InnerIterator it( Mp , h ) ; it ; ++it ) {
     const Index b = sb.col[ it.col() ];
     if( first ) {
      o = b;
      first = false;
      }
     else
      if( b != o ) {
       o = Inf< Index >();
       break;
       }
     }
    own.push_back( o );
    }
  };
 owners( v_A , sb.eq_owner );
 owners( v_C , sb.ineq_owner );
 return( sb );

 }  // end( HQPBlock::get_subsystems )

/*--------------------------------------------------------------------------*/
/*-------------------- Methods for the abstract representation -------------*/
/*--------------------------------------------------------------------------*/

void HQPBlock::generate_abstract_variables( Configuration * stvv )
{
 if( AR & HasVar )  // the Variable are there already
  return;           // nothing to do

 if( ! f_n )
  return;

 // the static_variables: the bits of the lifted rows, 1 sum-exp, 2 p-norm,
 // 4 quadratic with diagonal Q; the bits 16 and 32 of the
 // static_constraints of the BlockConfig: the sum-exp and the p-norm rows
 // as cones, lifted too; all checked before anything is generated
 if( ( ! stvv ) && f_BlockConfig )
  stvv = f_BlockConfig->f_static_variables_Configuration;
 int lift = 0;
 if( auto sci = dynamic_cast< SimpleConfiguration< int > * >( stvv ) )
  lift = sci->f_value;
 const int cone = f_BlockConfig ?
  ( static_bits( f_BlockConfig->f_static_constraints_Configuration ) & 48 )
  : 0;
 if( ( cone & 16 ) && ( lift & 1 ) )
  throw( std::invalid_argument( "HQPBlock::generate_abstract_variables: "
                                "the sum-exp hard rows both as cones (bit "
                                "16) and as cuts (bit 1)" ) );
 if( ( cone & 32 ) && ( lift & 2 ) )
  throw( std::invalid_argument( "HQPBlock::generate_abstract_variables: "
                                "the p-norm hard rows both as cones (bit "
                                "32) and as cuts (bit 2)" ) );

 v_x = std::vector< ColVariable >( f_n );
 v_v = std::vector< ColVariable >( v_b.size() );
 v_w = std::vector< ColVariable >( v_d.size() );
 for( auto & w : v_w )
  w.set_type( ColVariable::kNonNegative , eNoMod );

 // the slacks of the levels that are not free are fixed (to 0, since there
 // is no solution yet to take their optimal value from)
 for( Index p = 0 ; p < get_num_levels() ; ++p )
  if( v_lvl_state[ p ] != kFree ) {
   for( Index i = v_eq_start[ p ] ; i < v_eq_start[ p + 1 ] ; ++i ) {
    v_v[ i ].set_value( 0 );
    v_v[ i ].is_fixed( true , eNoMod );
    }
   for( Index i = v_in_start[ p ] ; i < v_in_start[ p + 1 ] ; ++i ) {
    v_w[ i ].set_value( 0 );
    v_w[ i ].is_fixed( true , eNoMod );
    }
   }

 add_static_variable( v_x , "x" );
 add_static_variable( v_v , "v" );
 add_static_variable( v_w , "w" );

 f_lift_bits = lift;
 f_cone_bits = cone;

 const Index nnl = f_hard.eq.size() + f_hard.se.size() + f_hard.pn.size();
 v_lift_first.assign( nnl , Inf< Index >() );
 v_lift_row.assign( nnl , 0 );
 v_lift_x.assign( nnl , {} );
 Index na = 0;
 if( f_lift_bits & 4 )
  for( Index i = 0 ; i < f_hard.eq.size() ; ++i ) {
   std::vector< Index > J;
   if( diagonal( f_hard.Q[ i ] , J ) && ( ! J.empty() ) ) {
    v_lift_first[ nl_row( kQuadRow , i ) ] = na;
    na += J.size();
    v_lift_x[ nl_row( kQuadRow , i ) ] = std::move( J );
    }
   }
 if( ( f_lift_bits & 1 ) || ( f_cone_bits & 16 ) )
  for( Index i = 0 ; i < f_hard.se.size() ; ++i )
   if( f_hard.SE[ i ].rows() || ( f_cone_bits & 16 ) ) {
    v_lift_first[ nl_row( kSumExpRow , i ) ] = na;
    na += f_hard.SE[ i ].rows();
    }
 if( ( f_lift_bits & 2 ) || ( f_cone_bits & 32 ) )
  for( Index i = 0 ; i < f_hard.pn.size() ; ++i )
   if( f_hard.PN[ i ].rows() || ( f_cone_bits & 32 ) ) {
    v_lift_first[ nl_row( kPNormRow , i ) ] = na;
    na += get_lift_terms( kPNormRow , i ) + 1;  // the terms and t
    }
 v_aux = std::vector< ColVariable >( na );
 for( auto & a : v_aux )
  a.set_type( ColVariable::kNonNegative , eNoMod );
 if( na )
  add_static_variable( v_aux , "lift" );

 AR |= HasVar;

 }  // end( HQPBlock::generate_abstract_variables )

/*--------------------------------------------------------------------------*/

void HQPBlock::generate_abstract_constraints( Configuration * stcc )
{
 if( AR & HasCns )  // the Constraint are there already
  return;           // nothing to do

 if( ! f_n )
  return;

 generate_abstract_variables();

 // the static_constraints: bit 1 the quadratic hard rows are cuts, bit 2
 // the linear hard inequality rows are lazy, at most k added at a call,
 // bits 8, 16 and 32 the nonlinear hard rows as cones
 if( ( ! stcc ) && f_BlockConfig )
  stcc = f_BlockConfig->f_static_constraints_Configuration;
 const int bits = static_bits( stcc );
 int ninit = 0;
 f_lazy_max = 0;
 if( auto scp = dynamic_cast< SimpleConfiguration< std::pair< int , int > >
                              * >( stcc ) ) {
  if( scp->f_value.second < 0 )
   throw( std::invalid_argument( "HQPBlock::generate_abstract_constraints:"
                                 " negative number of lazy rows" ) );
  f_lazy_max = scp->f_value.second;
  }
 else
  if( auto scv = dynamic_cast< SimpleConfiguration< std::vector< int > >
                               * >( stcc ) ) {
   const auto & v = scv->f_value;
   if( ( v.size() > 1 ) && ( v[ 1 ] < 0 ) )
    throw( std::invalid_argument( "HQPBlock::generate_abstract_constraints"
                                  ": negative number of lazy rows" ) );
   if( ( v.size() > 2 ) && ( v[ 2 ] < 0 ) )
    throw( std::invalid_argument( "HQPBlock::generate_abstract_constraints"
                                  ": negative number of initial cuts" ) );
   if( v.size() > 1 )
    f_lazy_max = v[ 1 ];
   if( v.size() > 2 )
    ninit = v[ 2 ];
   }

 // the cone form: the bits 16 and 32 are those of the Variable, a kind of
 // row is either cones or cuts, and each quadratic row is factored, all
 // before anything is generated
 if( ( bits & 48 ) != ( f_cone_bits & 48 ) )
  throw( std::invalid_argument( "HQPBlock::generate_abstract_constraints:"
                                " the bits 16 and 32 differ from those of "
                                "the BlockConfig, with which the Variable "
                                "were generated" ) );
 if( ( bits & 8 ) && ( bits & 1 ) )
  throw( std::invalid_argument( "HQPBlock::generate_abstract_constraints:"
                                " the quadratic hard rows both as cones "
                                "(bit 8) and as cuts (bit 1)" ) );
 if( ( bits & 8 ) && ( f_lift_bits & 4 ) )
  throw( std::invalid_argument( "HQPBlock::generate_abstract_constraints:"
                                " the quadratic hard rows both as cones "
                                "(bit 8) and lifted (bit 4 of "
                                "static_variables)" ) );
 std::vector< SparseMatrix > Lt( ( bits & 8 ) ? f_hard.eq.size() : 0 );
 for( Index i = 0 ; i < Lt.size() ; ++i )
  if( ! quad_factor( f_hard.Q[ i ] , Lt[ i ] ) )
   throw( std::invalid_argument( "HQPBlock::generate_abstract_constraints:"
                                 " the Q of the quadratic hard row " +
                                 std::to_string( i ) + " is not positive "
                                 "semidefinite" ) );
 f_cone_bits = ( f_cone_bits & 48 ) | ( bits & 8 );

 f_quad_cuts = ( bits & 1 ) || ( f_lift_bits & 4 );
 f_lazy_hard = bits & 2;
 f_impl = bits & 64;
 if( ( bits & 4 ) && ( ! f_lazy_hard ) )
  throw( std::invalid_argument( "HQPBlock::generate_abstract_constraints:"
                                " bounds (bit 4) need lazy rows (bit 2)" ) );

 const Index ne = v_b.size();
 v_eq = std::vector< FRowConstraint >( ne );
 v_in = std::vector< FRowConstraint >( v_d.size() );
 v_cols.assign( ne + v_d.size() , {} );

 for( Index p = 0 ; p < get_num_levels() ; ++p ) {
  for( int k = 0 ; k < 2 ; ++k ) {
   const bool eq = ( k == 0 );
   const auto & M = eq ? v_A[ p ] : v_C[ p ];
   const Index first = eq ? v_eq_start[ p ] : v_in_start[ p ];
   for( Index h = 0 ; h < Index( M.rows() ) ; ++h ) {
    const Index i = first + h;
    const double wg = eq ? v_we[ i ] : v_wi[ i ];
    auto & cols = v_cols[ eq ? i : ne + i ];
    LinearFunction::v_coeff_pair cf;
    cf.reserve( M.row( h ).nonZeros() + 1 );
    cf.emplace_back( eq ? & v_v[ i ] : & v_w[ i ] , -1.0 );
    for( SparseMatrix::InnerIterator it( M , h ) ; it ; ++it ) {
     cf.emplace_back( & v_x[ it.col() ] , wg * it.value() );
     cols.push_back( it.col() );
     }
    auto & row = eq ? v_eq[ i ] : v_in[ i ];
    row.set_function( new LinearFunction( std::move( cf ) ) , eNoMod );
    if( eq )
     row.set_both( wg * v_b[ i ] , eNoMod );
    else {
     row.set_lhs( -Inf< double >() , eNoMod );
     row.set_rhs( wg * v_d[ i ] , eNoMod );
     }
    if( v_lvl_state[ p ] == kOff )
     row.relax( true , eNoMod );
    }
   }
  }

 // the hard rows, with no slack
 const Index nhe = f_hard.b.size();
 v_heq = std::vector< FRowConstraint >( nhe );
 v_hin = std::vector< FRowConstraint >( f_lazy_hard ? 0 : f_hard.d.size() );
 v_hcols.assign( nhe + v_hin.size() , {} );
 for( int k = 0 ; k < ( f_lazy_hard ? 1 : 2 ) ; ++k ) {
  const bool eq = ( k == 0 );
  const auto & M = eq ? f_hard.A : f_hard.C;
  for( Index h = 0 ; h < Index( M.rows() ) ; ++h ) {
   auto & cols = v_hcols[ eq ? h : nhe + h ];
   LinearFunction::v_coeff_pair cf;
   cf.reserve( M.row( h ).nonZeros() );
   for( SparseMatrix::InnerIterator it( M , h ) ; it ; ++it ) {
    cf.emplace_back( & v_x[ it.col() ] , it.value() );
    cols.push_back( it.col() );
    }
   auto & row = eq ? v_heq[ h ] : v_hin[ h ];
   row.set_function( new LinearFunction( std::move( cf ) ) , eNoMod );
   if( eq )
    row.set_both( f_hard.b[ h ] , eNoMod );
   else {
    row.set_lhs( -Inf< double >() , eNoMod );
    row.set_rhs( f_hard.d[ h ] , eNoMod );
    }
   }
  }

 add_static_constraint( v_eq , "eq" );
 add_static_constraint( v_in , "ineq" );
 // the quadratic hard rows, each with a QuadFunction on the x it touches:
 // 1/2 x' Q x has x_j^2 with Q_jj / 2 and x_j x_k (j > k) with Q_jk; none
 // if they are cuts
 v_hqd = std::vector< FRowConstraint >( ( f_quad_cuts || ( bits & 8 ) ) ? 0
                                        : f_hard.eq.size() );
 {
  std::vector< int > pos( f_n , -1 );
  for( Index i = 0 ; i < v_hqd.size() ; ++i ) {
   DQuadFunction::v_coeff_triple vt;
   std::vector< Index > used;
   auto act = [ & ]( Index j ) -> Index {
    if( pos[ j ] < 0 ) {
     pos[ j ] = vt.size();
     vt.emplace_back( & v_x[ j ] , 0.0 , 0.0 );
     used.push_back( j );
     }
    return( pos[ j ] );
    };
   for( SparseMatrix::InnerIterator it( f_hard.Cq , i ) ; it ; ++it ) {
    const Index a = act( it.col() );
    std::get< 1 >( vt[ a ] ) += it.value();
    }
   QuadFunction::v_off_diag_term od;
   const auto & Qi = f_hard.Q[ i ];
   for( Index j = 0 ; j < Index( Qi.rows() ) ; ++j )
    for( SparseMatrix::InnerIterator it( Qi , j ) ; it ; ++it ) {
     const Index a = act( j );
     const Index c = act( it.col() );
     if( Index( it.col() ) == j )
      std::get< 2 >( vt[ a ] ) += it.value() / 2;
     else
      od.emplace_back( std::max( a , c ) , std::min( a , c ) , it.value() );
     }
   for( auto j : used )
    pos[ j ] = -1;
   auto & row = v_hqd[ i ];
   row.set_function( new QuadFunction( std::move( vt ) , std::move( od ) ) ,
                     eNoMod );
   row.set_lhs( -Inf< double >() , eNoMod );
   row.set_rhs( f_hard.eq[ i ] , eNoMod );
   }
  }

 // the cuts of the nonlinear hard rows, none yet
 const Index nnl = f_hard.eq.size() + f_hard.se.size() + f_hard.pn.size();
 v_row_cuts.assign( nnl , {} );
 v_inner_pt.assign( nnl , nullptr );

 // the linear rows of the lifted rows, the cones, and the initial cuts
 lift_rows();
 cone_rows( Lt );
 if( ninit )
  initial_cuts( ninit );

 // the lazy hard rows and the implied rows, none yet
 v_lazy_of.assign( f_lazy_hard ? f_hard.d.size() : 0 , nullptr );
 f_lazy_in = 0;
 v_impl_ref.clear();
 v_impl_in.assign( f_impl ? nnl : 0 , {} );

 // the bounds, one BoxConstraint for each x_j, free until set_hard_bounds()
 v_is_bound.assign( f_lazy_hard ? f_hard.d.size() : 0 , false );
 v_hbox = std::vector< BoxConstraint >( ( bits & 4 ) ? f_n : 0 );
 for( Index j = 0 ; j < v_hbox.size() ; ++j ) {
  v_hbox[ j ].set_variable( & v_x[ j ] , eNoMod );
  v_hbox[ j ].set_lhs( -Inf< double >() , eNoMod );
  v_hbox[ j ].set_rhs( Inf< double >() , eNoMod );
  }
 if( ! v_hbox.empty() )
  set_hard_bounds( eNoMod );

 // the epigraph rows of the levels still off are relaxed
 f_epi_known = false;
 relax_epigraphs( eNoMod );

 add_static_constraint( v_heq , "hard_eq" );
 add_static_constraint( v_hin , "hard_ineq" );
 add_static_constraint( v_hqd , "hard_quad" );
 add_static_constraint( v_hbox , "hard_bounds" );
 if( ! v_lrow.empty() )
  add_static_constraint( v_lrow , "hard_lift" );
 // a group of cones only if not empty, which a RowConstraintSolution refuses
 if( ! v_rsoc.empty() )
  add_static_constraint( v_rsoc , "hard_rsoc" );
 if( ! v_exp.empty() )
  add_static_constraint( v_exp , "hard_exp" );
 if( ! v_pow.empty() )
  add_static_constraint( v_pow , "hard_pow" );
 if( ! v_soc.empty() )
  add_static_constraint( v_soc , "hard_soc" );
 add_dynamic_constraint( v_link , "link" );
 add_dynamic_constraint( v_cuts , "hard_cuts" );
 add_dynamic_constraint( v_lazy , "hard_lazy" );
 add_dynamic_constraint( v_impl , "hard_implied" );

 AR |= HasCns;

 }  // end( HQPBlock::generate_abstract_constraints )

/*--------------------------------------------------------------------------*/

void HQPBlock::generate_dynamic_constraints( Configuration * dycc )
{
 ++f_num_sep;
 if( ! ( AR & HasCns ) )
  return;

 double tol = 1e-9 , ltol = 1e-9 , theta = 0;
 int bits = 0;
 std::size_t maxc = 1 , age = 0;
 CutMore more;
 if( ( ! extract_cuts( dycc , tol , bits , maxc , age , ltol , theta ,
                       "generate_dynamic_constraints" , & more ) ) &&
     f_BlockConfig )
  extract_cuts( f_BlockConfig->f_dynamic_constraints_Configuration , tol ,
                bits , maxc , age , ltol , theta ,
                "generate_dynamic_constraints" , & more );
 if( v_active.size() != v_lift_first.size() ) {
  v_active.assign( v_lift_first.size() , {} );
  v_theta.assign( v_lift_first.size() , -1 );
  v_excess.assign( v_lift_first.size() , 0 );
  }

 sync_cuts();
 if( f_impl )
  sync_implied();
 Vec_double x;
 get_x_values( x );

 if( f_lazy_hard )
  separate_lazy( x , ltol );
 if( f_impl && age )
  age_implied( ltol );
 std::vector< ImplCand > icand;

 v_sep_x = x;
 v_sep_known.assign( v_row_cuts.size() , false );

 Vec_double av( v_aux.size() );
 for( Index j = 0 ; j < av.size() ; ++j )
  av[ j ] = v_aux[ j ].get_value();

 // the cuts not active at the current point age, the others are young
 if( age )
  for( auto & rc : v_row_cuts )
   for( auto & c : rc ) {
    if( c.init )
     continue;
    const double r = c.row->get_rhs();
    const auto lf = static_cast< const LinearFunction * >(
                                                     c.row->get_function() );
    double act = 0;
    for( const auto & vc : lf->get_v_var() )
     act += vc.second * vc.first->get_value();
    if( relative_violation( r - act , viol_scale( { r } ) ) > tol )
     ++c.age;
    else
     c.age = 0;
    }

 // the rows strictly satisfied at x share x as their point inside
 std::shared_ptr< const Vec_double > here;
 std::list< FRowConstraint > newcuts;
 std::vector< std::pair< Index , CutRef > > newrefs;
 const auto push = [ & ]( Index r , LinearFunction::v_coeff_pair && cf ,
                          double rhs , double scale , bool lg ,
                          Vec_double && mb , Index term ) {
  newcuts.emplace_back();
  auto & cut = newcuts.back();
  cut.set_lhs( -Inf< double >() , eNoMod );
  cut.set_rhs( rhs , eNoMod );
  cut.set_function( new LinearFunction( std::move( cf ) ) , eNoMod );
  CutRef ref{ std::prev( newcuts.end() ) , & cut , scale , lg ,
              std::move( mb ) };
  ref.term = term;
  newrefs.emplace_back( r , std::move( ref ) );
  };

 Vec_double xf , y( f_n );
 std::vector< std::pair< double , Index > > viol;
 for( int h = f_quad_cuts ? kQuadRow : kSumExpRow ; h <= kPNormRow ; ++h ) {
  const auto k = hard_row_kind( h );
  for( Index i = 0 ; i < num_nl_rows( k ) ; ++i ) {
   if( is_cone( k , i ) )  // in the model, not separated
    continue;
   const Index r = nl_row( k , i );
   const double u = nl_rhs( k , i );
   double val , sc;
   const double rv = hard_row_violation( k , i , x , & val , & sc );
   if( val < u ) {
    if( ! here )
     here = std::make_shared< const Vec_double >( x );
    v_inner_pt[ r ] = here;
    }
   if( ! ( rv > tol ) )
    continue;
   if( f_impl && ( k != kQuadRow ) )
    implied_violated( k , i , x , ltol , icand );
   const double ftol = tol * sc;  // that of the boundary point

   // violated, and no new cut for it: all of them are in the model,
   // unless one was lost for not being finite
   const auto n0 = newrefs.size();
   bool lost = false;
   const auto mark = [ & ]() {
    if( ( newrefs.size() == n0 ) && ( ! lost ) )
     v_sep_known[ r ] = true;
    };

   if( v_lift_first[ r ] < Inf< Index >() ) {
    // a lifted row: the most violated terms, each in its own space
    const Index first = v_lift_first[ r ];
    const Index nt = get_lift_terms( k , i );
    const auto & L = ( k == kQuadRow ) ? f_hard.Cq : f_hard.SEl;
    // the tangents, the aggregate and theta adaptive are not for the
    // p-norm rows, whose terms have two columns
    const bool one = ( k != kPNormRow );
    const bool agg = one && ( bits & 4 ) && ( nt > 0 );
    double sum = 0;  // the columns of the terms
    for( Index t = 0 ; t < nt ; ++t )
     sum += av[ first + t ];
    // with the aggregate, a term not active yet is a candidate only if it
    // is worth at least mu times the mean share of the room of the terms
    auto & act = v_active[ r ];
    Vec_double fv;
    double lx = 0 , thr = 0;
    if( agg ) {
     if( act.size() != nt )
      act.assign( nt , 0 );
     fv.resize( nt );
     lx = row_dot( L , i , x );
     thr = more.mu * ( u - lx ) / nt;
     }
    viol.clear();
    for( Index t = 0 ; t < nt ; ++t ) {
     double z;
     const double f = term_value( k , i , t , x , av , z );
     if( agg ) {
      fv[ t ] = f;
      if( ( ! act[ t ] ) && ( ! ( f >= thr ) ) )
       continue;
      }
     const double vt = f - av[ first + t ];
     if( vt > 0 )
      viol.emplace_back( vt , t );
     }
    std::sort( viol.begin() , viol.end() , std::greater<>() );
    // with theta, the first ncov, whose violations cover theta of the
    // excess of the terms; adaptive, theta of the row rises if the excess
    // has not decreased by kappa since the last call, and halves if the
    // row has more than gamma cuts for each term
    double th = theta;
    if( one && ( bits & 8 ) ) {
     double E = 0;
     for( const auto & vt : viol )
      E += vt.first;
     if( v_theta[ r ] < 0 )
      v_theta[ r ] = theta;
     if( v_excess[ r ] > 0 ) {
      Index nc = 0;
      for( const auto & c : v_row_cuts[ r ] )
       nc += ! c.init;
      if( nc > more.gamma * nt )
       v_theta[ r ] /= 2;
      else
       if( E > ( 1 - more.kappa ) * v_excess[ r ] )
        v_theta[ r ] += ( 1 - v_theta[ r ] ) / 2;
      }
     v_excess[ r ] = E;
     th = v_theta[ r ];
     }
    Index ncov = 1;
    if( th > 0 ) {
     double E = 0 , cov = 0;
     for( const auto & vt : viol )
      E += vt.first;
     ncov = 0;
     while( ( ncov < viol.size() ) && ( cov < th * E ) )
      cov += viol[ ncov++ ].first;
     }
    // the first always, the others if violated beyond the tolerance
    Index ns = std::min( Index( 1 ) , Index( viol.size() ) );
    for( Index s = 1 ; s < viol.size() ; ++s ) {
     if( s < ncov ) {
      viol[ ns++ ] = viol[ s ];
      continue;
      }
     const double a = av[ first + viol[ s ].second ];
     const double f = viol[ s ].first + a;
     if( ( ! std::isfinite( f ) ) ||
         ( relative_violation( viol[ s ].first ,
                               viol_scale( { f , a } ) ) > tol ) )
      viol[ ns++ ] = viol[ s ];
     }
    if( maxc && ( ns > maxc ) )
     ns = maxc;

    for( Index s = 0 ; s < ns ; ++s ) {
     const Index t = viol[ s ].second;
     if( agg )
      act[ t ] = 1;
     double z;
     const double f = term_value( k , i , t , x , av , z );
     double pt = z;
     if( k == kPNormRow ) {
      // rho = z / t, or, if t <= 0, large enough to separate the point
      const double p = f_hard.PNp[ i ];
      const double tt = av[ first + nt ];
      if( tt > 0 )
       pt = z / tt;
      else {
       double R = 1;
       if( p > 1 )
        R = std::max( 1.0 , std::pow( 2 * std::max( av[ first + t ] , 0.0 )
                                      / ( p * std::abs( z ) ) ,
                                      1 / ( p - 1 ) ) );
       pt = std::copysign( R , z );
       }
      }
     else
      if( bits & 1 ) {
       // the term at most takes the room B that the linear row leaves it
       const double B = u - row_dot( L , i , x ) - sum + av[ first + t ];
       if( ( B > 0 ) && ( f > B ) )
        pt = ( k == kSumExpRow ) ? z + std::log( B / f ) :
                                   z * std::sqrt( B / f );
       }

     LinearFunction::v_coeff_pair cf;
     double rhs = 0 , scale = 1 , alpha = 0;
     bool ok = term_cut( k , i , t , pt , cf , rhs , scale , alpha );

     // the cut at the room of the term, when it does not cut the point off
     // beyond the tolerance, as the term does (a room B far below the value
     // f of the term puts it where the term is flat), gives way to that at
     // z, which cuts it off by the violation of the term
     if( ok && ( pt != z ) && one ) {
      double act0 = - rhs;
      for( const auto & c : cf )
       act0 += c.second * c.first->get_value();
      if( ! ( relative_violation( act0 * scale ,
                                  viol_scale( { f , av[ first + t ] } ) ) >
              tol ) ) {
       pt = z;
       ok = term_cut( k , i , t , pt , cf , rhs , scale , alpha );
       }
      }
     if( ! ok ) {
      lost = true;
      continue;
      }
     if( ! known_cut( r , cf , rhs , t ) ) {
      Vec_double mb;
      if( k != kQuadRow )
       mb.assign( 1 , alpha );
      push( r , std::move( cf ) , rhs , scale , false , std::move( mb ) ,
            t );
      }
     if( ( ! one ) || ( more.ntan < 2 ) )
      continue;

     // the other tangents, at pt + j h, j = - 1 , + 1 , - 2 , ..., the
     // negative j towards the smaller values of the term
     const double h = tangent_step( k , i , t , pt ,
                                    tol * viol_scale( { f ,
                                                      av[ first + t ] } ) ,
                                    more.h );
     if( ! ( h > 0 ) )
      continue;
     const double dn = ( ( k == kQuadRow ) && ( pt < 0 ) ) ? 1 : -1;
     for( Index j = 1 ; j < more.ntan ; ++j ) {
      const double pj = pt + ( ( j % 2 ) ? dn : - dn ) * ( ( j + 1 ) / 2 ) *
                        h;
      if( ! term_cut( k , i , t , pj , cf , rhs , scale , alpha ) )
       continue;
      if( known_cut( r , cf , rhs , t ) )
       continue;
      Vec_double mb;
      if( k != kQuadRow )
       mb.assign( 1 , alpha );
      push( r , std::move( cf ) , rhs , scale , false , std::move( mb ) ,
            t );
      }
     }

    // the aggregate of the terms not active, if the row with them in x
    // and the others in their columns is violated
    if( agg ) {
     double sa = 0 , gn = 0;
     bool any = false;
     for( Index t = 0 ; t < nt ; ++t )
      if( act[ t ] )
       sa += av[ first + t ];
      else {
       gn += fv[ t ];
       any = true;
       }
     const double sc2 = viol_scale( { u , sa + gn ,
                                      abs_row_dot( L , i , x ) } );
     if( any && ( ! std::isfinite( gn ) ) )
      lost = true;
     if( any && std::isfinite( gn ) &&
         ( relative_violation( sa + gn + lx - u , sc2 ) > tol ) ) {
      // at the boundary point, the terms out scaled to the room B they
      // have, if it does not cut the point off beyond the tolerance
      const double B = u - lx - sa;
      double sh = ( k == kSumExpRow ) ? 0 : 1;
      if( ( bits & 1 ) && ( B > 0 ) && ( gn > B ) )
       sh = ( k == kSumExpRow ) ? std::log( B / gn ) : std::sqrt( B / gn );
      LinearFunction::v_coeff_pair cf;
      double rhs = 0 , scale = 1;
      bool ok = aggregate_cut( k , i , x , sh , cf , rhs , scale );
      if( ok && ( sh != ( ( k == kSumExpRow ) ? 0 : 1 ) ) ) {
       double act0 = - rhs;
       for( const auto & c : cf )
        act0 += c.second * c.first->get_value();
       if( ! ( relative_violation( act0 * scale , sc2 ) > tol ) )
        ok = aggregate_cut( k , i , x , ( k == kSumExpRow ) ? 0 : 1 , cf ,
                            rhs , scale );
       }
      if( ! ok )
       lost = true;
      else
       if( ! known_cut( r , cf , rhs ) )
        push( r , std::move( cf ) , rhs , scale , false , {} ,
              Inf< Index >() );
      }
     }
    mark();
    continue;
    }

   // Kelley at x, or Veinott between the point inside and x, or both
   xf = x;
   bool moved = false;
   if( ( bits & 1 ) && v_inner_pt[ r ] ) {
    const auto & x0 = *v_inner_pt[ r ];
    const double f0 = hard_row_value( k , i , x0 ) - u;
    if( f0 < 0 ) {
     const auto at = [ & ]( double t ) {
      for( Index j = 0 ; j < f_n ; ++j )
       y[ j ] = x0[ j ] + t * ( x[ j ] - x0[ j ] );
      };
     const double t = boundary( [ & ]( double lam ) {
                                 at( lam );
                                 return( hard_row_value( k , i , y ) - u );
                                 } , f0 , val - u , ftol );
     at( t );
     xf = y;
     moved = ( t < 1 );
     }
    }

   const int nc = ( moved && ( maxc != 1 ) ) ? 2 : 1;
   for( int c = 0 ; c < nc ; ++c ) {
    LinearFunction::v_coeff_pair cf;
    double rhs = 0 , scale = 1;
    bool lg = false;
    Vec_double mb;
    bool ok = row_cut( k , i , c ? x : xf , bits & 2 , cf , rhs , scale , lg ,
                       mb );
    if( ( ! ok ) && ( c == 0 ) && moved ) {
     // not finite at the boundary point: Kelley at x, valid by convexity
     ok = row_cut( k , i , x , bits & 2 , cf , rhs , scale , lg , mb );
     c = nc;
     }
    if( ! ok ) {
     lost = true;
     continue;
     }
    if( known_cut( r , cf , rhs ) )
     continue;
    push( r , std::move( cf ) , rhs , scale , lg , std::move( mb ) ,
          Inf< Index >() );
    }
   mark();
   }
  }

 if( ! icand.empty() )
  add_implied( icand , x , age );

 if( newcuts.empty() )
  return;

 // the cuts that have aged go, only when some cut comes
 if( age ) {
  std::vector< const FRowConstraint * > gone;
  for( auto & rc : v_row_cuts )
   rc.erase( std::remove_if( rc.begin() , rc.end() ,
                             [ & ]( const CutRef & c ) {
                              if( c.init || ( c.age < age ) )
                               return( false );
                              gone.push_back( &( *c.cut ) );
                              return( true );
                              } ) , rc.end() );
  if( ! gone.empty() ) {
   // remove_dynamic_constraints() wants them in the order of the list
   std::sort( gone.begin() , gone.end() );
   std::vector< std::list< FRowConstraint >::iterator > rmvd;
   for( auto it = v_cuts.begin() ; it != v_cuts.end() ; ++it )
    if( std::binary_search( gone.begin() , gone.end() , &( *it ) ) )
     rmvd.push_back( it );
   remove_dynamic_constraints( v_cuts , rmvd , eNoBlck );
   }
  }

 // the iterators stay valid through the splice into v_cuts
 add_dynamic_constraints( v_cuts , newcuts , eNoBlck );
 for( auto & [ r , ref ] : newrefs )
  v_row_cuts[ r ].push_back( std::move( ref ) );

 }  // end( HQPBlock::generate_dynamic_constraints )

/*--------------------------------------------------------------------------*/

double HQPBlock::hard_row_value( hard_row_kind k , Index i ,
                                 const Vec_double & x , Vec_double * g ) const
{
 if( i >= num_nl_rows( k ) )
  throw( std::invalid_argument( "HQPBlock::hard_row_value: row " +
                                std::to_string( i ) + " out of range" ) );
 if( x.size() != f_n )
  throw( std::invalid_argument( "HQPBlock::hard_row_value: wrong size" ) );

 if( k == kQuadRow )
  return( quad_value( f_hard.Q[ i ] , f_hard.Cq , i , x , g ) );

 if( k == kSumExpRow ) {
  const double S = std::exp( lse_value( f_hard.SE[ i ] , f_hard.SEb[ i ] ,
                                        f_hard.SEc[ i ] , x , g ) );
  if( g ) {
   for( auto & gj : *g )
    gj *= S;
   add_row( f_hard.SEl , i , 1 , *g );
   }
  return( S + row_dot( f_hard.SEl , i , x ) );
  }

 const double s = f_hard.PNs[ i ];
 const double nrm = pnorm_value( f_hard.PN[ i ] , f_hard.PNb[ i ] ,
                                 f_hard.PNp[ i ] , x , g , nullptr );
 if( g ) {
  for( auto & gj : *g )
   gj *= s;
  add_row( f_hard.PNl , i , 1 , *g );
  }
 return( s * nrm + row_dot( f_hard.PNl , i , x ) );

 }  // end( HQPBlock::hard_row_value )

/*--------------------------------------------------------------------------*/

double HQPBlock::hard_row_violation( hard_row_kind k , Index i ,
                                     const Vec_double & x , double * value ,
                                     double * scale ) const
{
 const double g = hard_row_value( k , i , x );
 const auto & L = ( k == kQuadRow ) ? f_hard.Cq :
                  ( k == kSumExpRow ) ? f_hard.SEl : f_hard.PNl;
 const double u = nl_rhs( k , i );
 const double phi = g - row_dot( L , i , x );
 const double lx = abs_row_dot( L , i , x );
 if( value )
  *value = g;
 const double sc = viol_scale( { u , phi , lx } );
 if( scale )
  *scale = sc;
 return( relative_violation( g - u , sc ) );

 }  // end( HQPBlock::hard_row_violation )

/*--------------------------------------------------------------------------*/

bool HQPBlock::is_feasible( bool useabstract , Configuration * fsbc )
{
 double tol = DefaultFeasTol;
 int rel = 1;
 if( ( ! extract_pair( fsbc , tol , rel ) ) && f_BlockConfig )
  extract_pair( f_BlockConfig->f_is_feasible_Configuration , tol , rel );

 // the violation of a linear row of right-hand side r is within the
 // tolerance
 const auto within = [ tol , rel ]( double viol , double r ) {
  return( ( rel ? relative_violation( viol , viol_scale( { r } ) ) : viol )
          <= tol );
  };

 if( useabstract && ( AR & HasCns ) ) {
  if( ! ( ColVariable::is_feasible( v_x , tol ) &&
          ColVariable::is_feasible( v_v , tol ) &&
          ColVariable::is_feasible( v_w , tol ) &&
          ColVariable::is_feasible( v_aux , tol ) &&
          RowConstraint::is_feasible( v_eq , tol , rel ) &&
          RowConstraint::is_feasible( v_in , tol , rel ) &&
          RowConstraint::is_feasible( v_heq , tol , rel ) &&
          RowConstraint::is_feasible( v_hin , tol , rel ) &&
          RowConstraint::is_feasible( v_hqd , tol , rel ) &&
          RowConstraint::is_feasible( v_lrow , tol , rel ) &&
          RowConstraint::is_feasible( v_link , tol , rel ) &&
          RowConstraint::is_feasible( v_cuts , tol , rel ) &&
          RowConstraint::is_feasible( v_lazy , tol , rel ) &&
          RowConstraint::is_feasible( v_impl , tol , rel ) &&
          RowConstraint::is_feasible( v_hbox , tol , rel ) &&
          ConeConstraint::is_feasible( v_rsoc , tol , rel ) &&
          ConeConstraint::is_feasible( v_exp , tol , rel ) &&
          ConeConstraint::is_feasible( v_pow , tol , rel ) &&
          ConeConstraint::is_feasible( v_soc , tol , rel ) ) )
   return( false );
  if( ! f_lazy_hard )
   return( true );

  // the lazy rows that are not in the model are checked on the data
  Vec_double x;
  get_x_values( x );
  for( Index h = 0 ; h < f_hard.d.size() ; ++h )
   if( ( ! v_lazy_of[ h ] ) &&
       ( ! within( row_dot( f_hard.C , h , x ) - f_hard.d[ h ] ,
                   f_hard.d[ h ] ) ) )
    return( false );
  return( true );
  }

 if( ! ( AR & HasVar ) )
  return( Block::is_feasible( useabstract , fsbc ) );

 Vec_double x;
 get_x_values( x );

 for( Index h = 0 ; h < f_hard.b.size() ; ++h )
  if( ! within( std::abs( row_dot( f_hard.A , h , x ) - f_hard.b[ h ] ) ,
                f_hard.b[ h ] ) )
   return( false );
 for( Index h = 0 ; h < f_hard.d.size() ; ++h )
  if( ! within( row_dot( f_hard.C , h , x ) - f_hard.d[ h ] ,
                f_hard.d[ h ] ) )
   return( false );
 for( int h = kQuadRow ; h <= kPNormRow ; ++h ) {
  const auto k = hard_row_kind( h );
  for( Index i = 0 ; i < num_nl_rows( k ) ; ++i ) {
   double val;
   const double rv = hard_row_violation( k , i , x , & val );
   if( ! ( ( rel ? rv : val - nl_rhs( k , i ) ) <= tol ) )
    return( false );
   }
  }

 return( Block::is_feasible( useabstract , fsbc ) );

 }  // end( HQPBlock::is_feasible )

/*--------------------------------------------------------------------------*/

bool HQPBlock::cut_rows_hold( Configuration * dycc ) const
{
 if( ! ( AR & HasCns ) )
  return( true );

 double tol = 1e-9 , ltol = 1e-9 , theta = 0;
 int bits = 0;
 std::size_t maxc = 1 , age = 0;
 if( ( ! extract_cuts( dycc , tol , bits , maxc , age , ltol , theta ,
                       "cut_rows_hold" ) ) && f_BlockConfig )
  extract_cuts( f_BlockConfig->f_dynamic_constraints_Configuration , tol ,
                bits , maxc , age , ltol , theta , "cut_rows_hold" );

 Vec_double x;
 get_x_values( x );

 // a lazy row out of the model and violated is one the separation adds
 if( f_lazy_hard ) {
  std::set< const FRowConstraint * > there;
  for( const auto & r : v_lazy )
   there.insert( & r );
  for( Index h = 0 ; h < f_hard.d.size() ; ++h ) {
   if( ( h < v_is_bound.size() && v_is_bound[ h ] ) ||
       ( h < v_lazy_of.size() && v_lazy_of[ h ] &&
         there.count( v_lazy_of[ h ] ) ) )
    continue;
   const double u = f_hard.d[ h ];
   if( relative_violation( row_dot( f_hard.C , h , x ) - u ,
                           viol_scale( { u } ) ) > ltol )
    return( false );
   }
  }

 for( int h = f_quad_cuts ? kQuadRow : kSumExpRow ; h <= kPNormRow ; ++h ) {
  const auto k = hard_row_kind( h );
  for( Index i = 0 ; i < num_nl_rows( k ) ; ++i ) {
   if( is_cone( k , i ) )  // the inner Solver's, as the linear rows
    continue;
   if( hard_row_violation( k , i , x ) <= tol )
    continue;
   // violated: not if an implied row of a term is violated out of the
   // model, and only if its cuts at this x are all in the model
   std::vector< ImplCand > ic;
   if( f_impl && ( k != kQuadRow ) &&
       implied_violated( k , i , x , ltol , ic ) )
    return( false );
   const Index r = nl_row( k , i );
   if( ! ( ( x == v_sep_x ) && ( r < v_sep_known.size() ) &&
           v_sep_known[ r ] ) )
    return( false );
   }
  }
 return( true );

 }  // end( HQPBlock::cut_rows_hold )

/*--------------------------------------------------------------------------*/

void HQPBlock::generate_objective( Configuration * objc )
{
 if( AR & HasObj )  // the Objective is there already
  return;           // nothing to do

 if( ! f_n )
  return;

 generate_abstract_variables();

 DQuadFunction::v_coeff_triple t;
 t.reserve( f_n + v_v.size() + v_w.size() );
 for( Index j = 0 ; j < f_n ; ++j )
  t.emplace_back( & v_x[ j ] , v_center.empty() ? 0.0 :
                  - f_scale * f_eps * reg_weight( j ) * v_center[ j ] ,
                  f_scale * f_eps * reg_weight( j ) / 2 );
 for( Index p = 0 ; p < get_num_levels() ; ++p )
  for( Index i = v_eq_start[ p ] ; i < v_eq_start[ p + 1 ] ; ++i )
   t.emplace_back( & v_v[ i ] , 0.0 , v_lvl_obj[ p ] ? f_scale / 2 : 0.0 );
 for( Index p = 0 ; p < get_num_levels() ; ++p )
  for( Index i = v_in_start[ p ] ; i < v_in_start[ p + 1 ] ; ++i )
   t.emplace_back( & v_w[ i ] , 0.0 , v_lvl_obj[ p ] ? f_scale / 2 : 0.0 );

 f_obj.set_function( new DQuadFunction( std::move( t ) , reg_constant() ) ,
                     eNoMod );
 f_obj.set_sense( Objective::eMin , eNoMod );
 set_objective( & f_obj , eNoMod );

 AR |= HasObj;

 }  // end( HQPBlock::generate_objective )

/*--------------------------------------------------------------------------*/
/*----------------------- Methods for handling the levels ------------------*/
/*--------------------------------------------------------------------------*/

void HQPBlock::reset_levels( bool relax_lower , ModParam issueMod )
{
 const Index P = get_num_levels();
 if( ! P )
  return;

 f_relax_lower = relax_lower;
 issueMod = open_level_channel( issueMod );
 for( Index q = 0 ; q < P ; ++q ) {
  const bool first = ( q == 0 );
  set_level_state( q , ( first || ! relax_lower ) ? kFree : kOff , 0 ,
                   issueMod );
  set_level_in_objective( q , first || relax_lower , issueMod );
  }
 close_level_channel( issueMod );
 f_level = 0;

 }  // end( HQPBlock::reset_levels )

/*--------------------------------------------------------------------------*/

void HQPBlock::next_level( double tol , ModParam issueMod , double rel )
{
 if( f_level + 1 >= get_num_levels() )
  throw( std::logic_error( "HQPBlock::next_level: the current level is the "
                           "last one" ) );
 if( ! ( AR & HasVar ) )
  throw( std::logic_error( "HQPBlock::next_level: the Variable are not "
                           "there" ) );
 if( ! ( tol >= 0 ) )
  throw( std::invalid_argument( "HQPBlock::next_level: negative "
                                "tolerance" ) );
 if( ! ( rel >= 0 ) )
  throw( std::invalid_argument( "HQPBlock::next_level: negative relative "
                                "tolerance" ) );

 issueMod = open_level_channel( issueMod );
 set_level_state( f_level , kFixed , tol , issueMod , rel );
 ++f_level;
 set_level_state( f_level , kFree , 0 , issueMod );
 set_level_in_objective( f_level , true , issueMod );
 close_level_channel( issueMod );

 }  // end( HQPBlock::next_level )

/*--------------------------------------------------------------------------*/

bool HQPBlock::skip_level( double tol , ModParam issueMod )
{
 if( f_level + 1 >= get_num_levels() )
  throw( std::logic_error( "HQPBlock::skip_level: the current level is the "
                           "last one" ) );
 if( ! ( AR & HasVar ) )
  throw( std::logic_error( "HQPBlock::skip_level: the Variable are not "
                           "there" ) );
 if( ! ( tol >= 0 ) )
  throw( std::invalid_argument( "HQPBlock::skip_level: negative "
                                "tolerance" ) );

 issueMod = open_level_channel( issueMod );
 set_level_state( f_level , kFixed , tol , issueMod , 0 , true );
 ++f_level;
 set_level_state( f_level , kFree , 0 , issueMod );
 set_level_in_objective( f_level , true , issueMod );
 close_level_channel( issueMod );
 return( true );

 }  // end( HQPBlock::skip_level )

/*--------------------------------------------------------------------------*/

double HQPBlock::level_slacks( Index p , Vec_double & v ,
                               Vec_double & w ) const
{
 check_level( p , "level_slacks" );
 if( ! ( AR & HasVar ) )
  throw( std::logic_error( "HQPBlock::level_slacks: the Variable are not "
                           "there" ) );

 double val = 0;
 const auto & A = v_A[ p ];
 v.resize( A.rows() );
 for( Eigen::Index h = 0 ; h < A.rows() ; ++h ) {
  const Index i = v_eq_start[ p ] + h;
  double ax = 0;
  for( SparseMatrix::InnerIterator it( A , h ) ; it ; ++it )
   ax += it.value() * v_x[ it.col() ].get_value();
  v[ h ] = v_we[ i ] * ( ax - v_b[ i ] );
  val += v[ h ] * v[ h ];
  }

 const auto & C = v_C[ p ];
 w.resize( C.rows() );
 for( Eigen::Index h = 0 ; h < C.rows() ; ++h ) {
  const Index i = v_in_start[ p ] + h;
  double cx = 0;
  for( SparseMatrix::InnerIterator it( C , h ) ; it ; ++it )
   cx += it.value() * v_x[ it.col() ].get_value();
  w[ h ] = std::max( 0.0 , v_wi[ i ] * ( cx - v_d[ i ] ) );
  val += w[ h ] * w[ h ];
  }

 return( val / 2 );

 }  // end( HQPBlock::level_slacks )

/*--------------------------------------------------------------------------*/

void HQPBlock::refix_level( Index p , ModParam issueMod )
{
 check_level( p , "refix_level" );
 if( v_lvl_state[ p ] != kFixed )
  throw( std::logic_error( "HQPBlock::refix_level: level " +
                           std::to_string( p ) + " is not fixed" ) );

 Vec_double v , w;
 level_slacks( p , v , w );

 auto refix = [ & ]( ColVariable & var , double val ) {
  if( var.get_value() == val )
   return;
  var.is_fixed( false , issueMod );
  var.set_value( val );
  var.is_fixed( true , issueMod );
  };

 for( Index h = 0 ; h < get_num_eq_rows( p ) ; ++h )
  refix( v_v[ v_eq_start[ p ] + h ] , v[ h ] );
 for( Index h = 0 ; h < get_num_ineq_rows( p ) ; ++h ) {
  auto & var = v_w[ v_in_start[ p ] + h ];
  refix( var , std::max( var.get_value() , w[ h ] ) );
  }
 }  // end( HQPBlock::refix_level )

/*--------------------------------------------------------------------------*/

void HQPBlock::get_x_values( Vec_double & x ) const
{
 x.resize( v_x.size() );
 for( Index j = 0 ; j < v_x.size() ; ++j )
  x[ j ] = v_x[ j ].get_value();
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_x_values( const Vec_double & x )
{
 if( x.size() != v_x.size() )
  throw( std::invalid_argument( "HQPBlock::set_x_values: wrong size" ) );
 for( Index j = 0 ; j < v_x.size() ; ++j )
  v_x[ j ].set_value( x[ j ] );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_slack_values( Index p , const Vec_double & v ,
                                 const Vec_double & w )
{
 check_level( p , "set_slack_values" );
 if( ( v.size() != get_num_eq_rows( p ) ) ||
     ( w.size() != get_num_ineq_rows( p ) ) )
  throw( std::invalid_argument( "HQPBlock::set_slack_values: wrong "
                                "size" ) );
 if( ! ( AR & HasVar ) )
  return;
 // a fixed slack keeps its value, that of fixed_slack() for a fixed level
 const auto put = []( ColVariable & var , double val ) {
  if( ! var.is_fixed() )
   var.set_value( val );
  };
 for( Index h = 0 ; h < v.size() ; ++h )
  put( v_v[ v_eq_start[ p ] + h ] , v[ h ] );
 for( Index h = 0 ; h < w.size() ; ++h )
  put( v_w[ v_in_start[ p ] + h ] , w[ h ] );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/

Solution * HQPBlock::get_Solution( Configuration * solc , bool emptys )
{
 auto sol = new ColVariableSolution;
 if( ! emptys )
  sol->read( this );
 return( sol );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- Methods for changing data ---------------------*/
/*--------------------------------------------------------------------------*/

void HQPBlock::set_b( Index p , const Vec_double & b , ModParam issueMod )
{
 check_level( p , "set_b" );
 if( b.size() != get_num_eq_rows( p ) )
  throw( std::invalid_argument( "HQPBlock::set_b: wrong size" ) );

 std::copy( b.begin() , b.end() , v_b.begin() + v_eq_start[ p ] );
 set_rows( true , p , nullptr , issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_d( Index p , const Vec_double & d , ModParam issueMod )
{
 check_level( p , "set_d" );
 if( d.size() != get_num_ineq_rows( p ) )
  throw( std::invalid_argument( "HQPBlock::set_d: wrong size" ) );

 std::copy( d.begin() , d.end() , v_d.begin() + v_in_start[ p ] );
 set_rows( false , p , nullptr , issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_A( Index p , const SparseMatrix & A , ModParam issueMod )
{
 check_level( p , "set_A" );
 if( ( A.rows() != v_A[ p ].rows() ) || ( A.cols() != v_A[ p ].cols() ) )
  throw( std::invalid_argument( "HQPBlock::set_A: wrong size" ) );

 set_rows( true , p , & A , issueMod );
 f_epi_known = false;
 relax_epigraphs( issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_C( Index p , const SparseMatrix & C , ModParam issueMod )
{
 check_level( p , "set_C" );
 if( ( C.rows() != v_C[ p ].rows() ) || ( C.cols() != v_C[ p ].cols() ) )
  throw( std::invalid_argument( "HQPBlock::set_C: wrong size" ) );

 set_rows( false , p , & C , issueMod );
 f_epi_known = false;
 relax_epigraphs( issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_we( Index p , const Vec_double & we , ModParam issueMod )
{
 check_level( p , "set_we" );
 if( we.size() != get_num_eq_rows( p ) )
  throw( std::invalid_argument( "HQPBlock::set_we: wrong size" ) );

 std::copy( we.begin() , we.end() , v_we.begin() + v_eq_start[ p ] );
 set_rows( true , p , nullptr , issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_wi( Index p , const Vec_double & wi , ModParam issueMod )
{
 check_level( p , "set_wi" );
 if( wi.size() != get_num_ineq_rows( p ) )
  throw( std::invalid_argument( "HQPBlock::set_wi: wrong size" ) );

 std::copy( wi.begin() , wi.end() , v_wi.begin() + v_in_start[ p ] );
 set_rows( false , p , nullptr , issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_b( const Vec_double & b , ModParam issueMod )
{
 if( b.size() != f_hard.b.size() )
  throw( std::invalid_argument( "HQPBlock::set_hard_b: wrong size" ) );

 f_hard.b = b;
 set_hard_rows( true , nullptr , issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_d( const Vec_double & d , ModParam issueMod )
{
 if( d.size() != f_hard.d.size() )
  throw( std::invalid_argument( "HQPBlock::set_hard_d: wrong size" ) );

 f_hard.d = d;
 set_hard_rows( false , nullptr , issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_A( const SparseMatrix & A , ModParam issueMod )
{
 if( ( A.rows() != f_hard.A.rows() ) || ( A.cols() != f_hard.A.cols() ) )
  throw( std::invalid_argument( "HQPBlock::set_hard_A: wrong size" ) );

 set_hard_rows( true , & A , issueMod );
 f_epi_known = false;
 relax_epigraphs( issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_C( const SparseMatrix & C , ModParam issueMod )
{
 if( ( C.rows() != f_hard.C.rows() ) || ( C.cols() != f_hard.C.cols() ) )
  throw( std::invalid_argument( "HQPBlock::set_hard_C: wrong size" ) );

 set_hard_rows( false , & C , issueMod );
 f_epi_known = false;
 relax_epigraphs( issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_eq( const Vec_double & e , ModParam issueMod )
{
 if( e.size() != f_hard.eq.size() )
  throw( std::invalid_argument( "HQPBlock::set_hard_eq: wrong size" ) );

 const Vec_double old = f_hard.eq;
 f_hard.eq = e;
 if( AR & HasCns )
  for( Index i = 0 ; i < e.size() ; ++i ) {
   if( ( i < v_hqd.size() ) && ( v_hqd[ i ].get_rhs() != e[ i ] ) )
    v_hqd[ i ].set_rhs( e[ i ] , issueMod );
   shift_cuts( kQuadRow , i , old[ i ] , e[ i ] , issueMod );
   }
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_se( const Vec_double & u , ModParam issueMod )
{
 if( u.size() != f_hard.se.size() )
  throw( std::invalid_argument( "HQPBlock::set_hard_se: wrong size" ) );

 const Vec_double old = f_hard.se;
 f_hard.se = u;
 if( AR & HasCns )
  for( Index i = 0 ; i < u.size() ; ++i ) {
   shift_cuts( kSumExpRow , i , old[ i ] , u[ i ] , issueMod );
   if( old[ i ] == u[ i ] )
    continue;
   // a_k' x <= log( u / c_k ) - b_k moves by log( u' / u )
   const bool pos = ( old[ i ] > 0 ) && ( u[ i ] > 0 );
   edit_implied( kSumExpRow , i , [ & ]( ImplRef & c ) {
                  if( ! ( c.exact && pos ) )
                   return( false );
                  c.row->set_rhs( c.row->get_rhs() +
                                  std::log( u[ i ] / old[ i ] ) / c.scale ,
                                  issueMod );
                  return( true );
                  } , issueMod );
   }
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_pn( const Vec_double & u , ModParam issueMod )
{
 if( u.size() != f_hard.pn.size() )
  throw( std::invalid_argument( "HQPBlock::set_hard_pn: wrong size" ) );

 const Vec_double old = f_hard.pn;
 f_hard.pn = u;
 if( AR & HasCns )
  for( Index i = 0 ; i < u.size() ; ++i ) {
   shift_cuts( kPNormRow , i , old[ i ] , u[ i ] , issueMod );
   if( old[ i ] == u[ i ] )
    continue;
   edit_implied( kPNormRow , i , [ & ]( ImplRef & c ) {
                  c.row->set_rhs( c.row->get_rhs() +
                                  ( u[ i ] - old[ i ] ) / c.scale ,
                                  issueMod );
                  return( true );
                  } , issueMod );
   }
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_Cq( const SparseMatrix & Cq , ModParam issueMod )
{
 if( ( Cq.rows() != f_hard.Cq.rows() ) || ( Cq.cols() != f_hard.Cq.cols() ) )
  throw( std::invalid_argument( "HQPBlock::set_hard_Cq: wrong size" ) );
 set_linear_terms( kQuadRow , Cq , issueMod );
 f_epi_known = false;
 relax_epigraphs( issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_SEl( const SparseMatrix & L , ModParam issueMod )
{
 if( ( L.rows() != f_hard.SEl.rows() ) || ( L.cols() != f_hard.SEl.cols() ) )
  throw( std::invalid_argument( "HQPBlock::set_hard_SEl: wrong size" ) );
 set_linear_terms( kSumExpRow , L , issueMod );
 f_epi_known = false;
 relax_epigraphs( issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_PNl( const SparseMatrix & L , ModParam issueMod )
{
 if( ( L.rows() != f_hard.PNl.rows() ) || ( L.cols() != f_hard.PNl.cols() ) )
  throw( std::invalid_argument( "HQPBlock::set_hard_PNl: wrong size" ) );
 set_linear_terms( kPNormRow , L , issueMod );
 f_epi_known = false;
 relax_epigraphs( issueMod );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_SEb( const std::vector< Vec_double > & b ,
                             ModParam issueMod )
{
 auto nb = shifts_of( f_hard.SE , b , "set_hard_SEb" );
 for( Index i = 0 ; i < nb.size() ; ++i ) {
  if( nb[ i ] == f_hard.SEb[ i ] )
   continue;
  Vec_double db( nb[ i ].size() );
  for( Index k = 0 ; k < db.size() ; ++k )
   db[ k ] = f_hard.SEb[ i ][ k ] - nb[ i ][ k ];
  f_hard.SEb[ i ] = std::move( nb[ i ] );
  if( ! ( AR & HasCns ) )
   continue;
  // in the cone form, the last entry b_ik + log c_ik of g of each term
  if( is_cone( kSumExpRow , i ) ) {
   const Index c0 = v_cone_first[ nl_row( kSumExpRow , i ) ];
   for( Index k = 0 ; k < db.size() ; ++k )
    if( db[ k ] != 0 ) {
     const double g2 = f_hard.SEb[ i ][ k ] +
                       std::log( f_hard.SEc[ i ][ k ] );
     v_exp[ c0 + k ].set_constant_term( { g2 } ,
                                        ConeConstraint::Range( 2 , 3 ) ,
                                        issueMod );
     }
   continue;
   }
  // the implied rows are linear in b_k, the tangents too
  edit_implied( kSumExpRow , i , [ & ]( ImplRef & c ) {
                 if( db[ c.slot ] != 0 )
                  c.row->set_rhs( c.row->get_rhs() + db[ c.slot ] / c.scale ,
                                  issueMod );
                 return( true );
                 } , issueMod );
  // the cuts are not linear in b: they go, but those of the terms of a
  // lifted row, which are shifted
  edit_cuts( kSumExpRow , i , [ & ]( CutRef & c ) {
              if( c.term == Inf< Index >() )
               return( false );
              const double d = c.mb[ 0 ] * db[ c.term ];
              if( d != 0 )
               c.cut->set_rhs( c.cut->get_rhs() + d / c.scale , issueMod );
              return( true );
              } , issueMod );
  }
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_PNb( const std::vector< Vec_double > & b ,
                             ModParam issueMod )
{
 auto nb = shifts_of( f_hard.PN , b , "set_hard_PNb" );
 for( Index i = 0 ; i < nb.size() ; ++i ) {
  if( nb[ i ] == f_hard.PNb[ i ] )
   continue;
  // s w'( A x + b ) + l' x <= u becomes s w'( A x + b' ) + l' x <= u
  Vec_double db( nb[ i ].size() );
  for( Index k = 0 ; k < db.size() ; ++k )
   db[ k ] = f_hard.PNb[ i ][ k ] - nb[ i ][ k ];
  f_hard.PNb[ i ] = std::move( nb[ i ] );
  if( ! ( AR & HasCns ) )
   continue;
  // in the cone form, the entries b_ik of g, or the right-hand sides of
  // the two linear rows of each term if p = 1
  if( is_cone( kPNormRow , i ) ) {
   const Index r = nl_row( kPNormRow , i );
   const Index c0 = v_cone_first[ r ];
   const double p = f_hard.PNp[ i ];
   const auto & b1 = f_hard.PNb[ i ];
   if( p == 1 ) {
    for( Index k = 0 ; k < db.size() ; ++k )
     if( db[ k ] != 0 ) {
      v_lrow[ v_lift_row[ r ] + 2 + 2 * k ].set_rhs( - b1[ k ] , issueMod );
      v_lrow[ v_lift_row[ r ] + 3 + 2 * k ].set_rhs( b1[ k ] , issueMod );
      }
    }
   else
    if( p == 2 ) {
     ConeConstraint::Subset rows;
     ConeConstraint::v_value_type val;
     for( Index k = 0 ; k < db.size() ; ++k )
      if( db[ k ] != 0 ) {
       rows.push_back( 1 + k );
       val.push_back( b1[ k ] );
       }
     if( ! rows.empty() )
      v_soc[ c0 ].set_constant_term( std::move( val ) , std::move( rows ) ,
                                     true , issueMod );
     }
    else
     for( Index k = 0 ; k < db.size() ; ++k )
      if( db[ k ] != 0 )
       v_pow[ c0 + k ].set_constant_term( { b1[ k ] } ,
                                          ConeConstraint::Range( 2 , 3 ) ,
                                          issueMod );
   continue;
   }
  // sg s ( a_k' x + b_k ) + l' x <= u moves by sg s ( b_k - b'_k )
  const double sc = f_hard.PNs[ i ];
  edit_implied( kPNormRow , i , [ & ]( ImplRef & c ) {
                 const double d = ( ( c.slot % 2 ) ? -sc : sc ) *
                                  db[ c.slot / 2 ];
                 if( d != 0 )
                  c.row->set_rhs( c.row->get_rhs() + d / c.scale ,
                                  issueMod );
                 return( true );
                 } , issueMod );
  edit_cuts( kPNormRow , i , [ & ]( CutRef & c ) {
              const double d = ( c.term == Inf< Index >() ) ?
                               dot( c.mb , db ) : c.mb[ 0 ] * db[ c.term ];
              if( d != 0 )
               c.cut->set_rhs( c.cut->get_rhs() + d / c.scale , issueMod );
              return( true );
              } , issueMod );
  }
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_regularization( double eps , ModParam issueMod )
{
 if( ! ( eps >= 0 ) )
  throw( std::invalid_argument( "HQPBlock::set_regularization: negative "
                                "regularization" ) );
 if( eps == f_eps )
  return;

 f_eps = eps;
 if( ! ( AR & HasObj ) )
  return;

 DQuadFunction::v_coeff quad( f_n ) , lin( f_n , 0 );
 for( Index j = 0 ; j < f_n ; ++j ) {
  quad[ j ] = f_scale * f_eps * reg_weight( j ) / 2;
  if( ! v_center.empty() )
   lin[ j ] = - f_scale * f_eps * reg_weight( j ) * v_center[ j ];
  }
 static_cast< DQuadFunction * >( f_obj.get_function() )->modify_terms(
       quad.cbegin() , lin.cbegin() , DQuadFunction::Range( 0 , f_n ) ,
       issueMod );
 auto f = static_cast< DQuadFunction * >( f_obj.get_function() );
 if( f->get_constant_term() != reg_constant() )
  f->set_constant_term( reg_constant() , issueMod );

 }  // end( HQPBlock::set_regularization )

/*--------------------------------------------------------------------------*/

void HQPBlock::set_center( const Vec_double & c , ModParam issueMod )
{
 if( ( ! c.empty() ) && ( c.size() != f_n ) )
  throw( std::invalid_argument( "HQPBlock::set_center: wrong size" ) );

 v_center = c;
 if( ( ! ( AR & HasObj ) ) || ( f_eps == 0 ) )
  return;

 DQuadFunction::v_coeff lin( f_n , 0 );
 if( ! v_center.empty() )
  for( Index j = 0 ; j < f_n ; ++j )
   lin[ j ] = - f_scale * f_eps * reg_weight( j ) * v_center[ j ];
 auto f = static_cast< DQuadFunction * >( f_obj.get_function() );
 f->modify_linear_coefficients( std::move( lin ) ,
                                DQuadFunction::Range( 0 , f_n ) , issueMod );
 if( f->get_constant_term() != reg_constant() )
  f->set_constant_term( reg_constant() , issueMod );

 }  // end( HQPBlock::set_center )

/*--------------------------------------------------------------------------*/

double HQPBlock::reg_constant( void ) const
{
 double c2 = 0;
 for( Index j = 0 ; j < v_center.size() ; ++j )
  c2 += reg_weight( j ) * v_center[ j ] * v_center[ j ];
 return( f_scale * f_eps * c2 / 2 );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_objective_scale( double s , ModParam issueMod )
{
 if( ! ( s > 0 ) || ( s == Inf< double >() ) )
  throw( std::invalid_argument( "HQPBlock::set_objective_scale: the scale "
                                "is not finite and positive" ) );
 if( s == f_scale )
  return;

 f_scale = s;
 if( ! ( AR & HasObj ) )
  return;

 // all the terms at once: x, then the slacks of each kind by level
 const Index ne = v_b.size() , ni = v_d.size();
 DQuadFunction::v_coeff quad( f_n + ne + ni , 0 ) , lin( f_n + ne + ni , 0 );
 for( Index j = 0 ; j < f_n ; ++j ) {
  quad[ j ] = f_scale * f_eps * reg_weight( j ) / 2;
  if( ! v_center.empty() )
   lin[ j ] = - f_scale * f_eps * reg_weight( j ) * v_center[ j ];
  }
 for( Index p = 0 ; p < get_num_levels() ; ++p ) {
  const double q = v_lvl_obj[ p ] ? f_scale / 2 : 0.0;
  for( Index i = v_eq_start[ p ] ; i < v_eq_start[ p + 1 ] ; ++i )
   quad[ f_n + i ] = q;
  for( Index i = v_in_start[ p ] ; i < v_in_start[ p + 1 ] ; ++i )
   quad[ f_n + ne + i ] = q;
  }
 auto f = static_cast< DQuadFunction * >( f_obj.get_function() );
 f->modify_terms( quad.cbegin() , lin.cbegin() ,
                  DQuadFunction::Range( 0 , f_n + ne + ni ) , issueMod );
 if( f->get_constant_term() != reg_constant() )
  f->set_constant_term( reg_constant() , issueMod );

 }  // end( HQPBlock::set_objective_scale )

/*--------------------------------------------------------------------------*/
/*---------------------------- Methods for printing ------------------------*/
/*--------------------------------------------------------------------------*/

void HQPBlock::print( std::ostream & output , char vlvl ) const
{
 output << "HQPBlock with " << f_n << " variables and " << get_num_levels()
        << " levels, regularization " << f_eps << std::endl;
 if( has_hard_rows() ) {
  output << " hard rows: " << f_hard.b.size() << " equality, "
         << f_hard.d.size() << " inequality, " << f_hard.eq.size()
         << " quadratic" << std::endl;
  if( ! ( f_hard.se.empty() && f_hard.pn.empty() ) )
   output << " conic hard rows: " << f_hard.se.size() << " sum-exp, "
          << f_hard.pn.size() << " p-norm" << std::endl;
  if( ! v_aux.empty() )
   output << " " << v_lrow.size() << " lifted rows, " << v_aux.size()
          << " auxiliary columns" << std::endl;
  if( ! ( v_rsoc.empty() && v_exp.empty() && v_pow.empty() &&
          v_soc.empty() ) )
   output << " cones of the nonlinear hard rows: " << v_rsoc.size()
          << " rotated second-order, " << v_exp.size() << " exponential, "
          << v_pow.size() << " power, " << v_soc.size() << " second-order"
          << std::endl;
  if( ! v_cuts.empty() )
   output << " " << v_cuts.size() << " cuts of the nonlinear hard rows"
          << std::endl;
  if( f_lazy_hard )
   output << " lazy hard inequality rows, " << v_lazy.size()
          << " in the model" << ( v_hbox.empty() ? "" : ", those with a "
                                  "single nonzero as bounds" ) << std::endl;
  if( f_impl )
   output << " implied rows of the terms, " << v_impl.size()
          << " in the model" << std::endl;
  for( int k = 0 ; ( vlvl > 0 ) && ( k < 2 ) ; ++k ) {
   const bool eq = ( k == 0 );
   const auto & M = eq ? f_hard.A : f_hard.C;
   for( Index h = 0 ; h < Index( M.rows() ) ; ++h ) {
    output << "  ";
    for( SparseMatrix::InnerIterator it( M , h ) ; it ; ++it )
     output << " " << it.value() << " x_" << it.col();
    output << ( eq ? " = " : " <= " )
           << ( eq ? f_hard.b[ h ] : f_hard.d[ h ] ) << std::endl;
    }
   }
  }
 if( f_stages.num_stages ) {
  output << " " << f_stages.num_stages << " stages, the dynamics at level "
	 << f_stages.dynamics_level << std::endl;
  if( vlvl > 0 ) {
   output << "  stage of each column (s state, u input):";
   for( Index j = 0 ; j < f_n ; ++j )
    output << " " << ( f_stages.var_state[ j ] ? "s" : "u" )
	   << f_stages.var_stage[ j ];
   output << std::endl;
   }
  }
 for( Index p = 0 ; p < get_num_levels() ; ++p ) {
  output << " level " << p << ": " << get_num_eq_rows( p )
         << " equality rows, " << get_num_ineq_rows( p )
         << " inequality rows" << std::endl;
  if( vlvl <= 0 )
   continue;
  for( int k = 0 ; k < 2 ; ++k ) {
   const bool eq = ( k == 0 );
   const auto & M = eq ? v_A[ p ] : v_C[ p ];
   const Index first = eq ? v_eq_start[ p ] : v_in_start[ p ];
   for( Index h = 0 ; h < Index( M.rows() ) ; ++h ) {
    const Index i = first + h;
    output << "  " << ( eq ? v_we[ i ] : v_wi[ i ] ) << " * (";
    for( SparseMatrix::InnerIterator it( M , h ) ; it ; ++it )
     output << " " << it.value() << " x_" << it.col();
    output << ( eq ? " - v = " : " - w <= " )
           << ( eq ? v_b[ i ] : v_d[ i ] ) << " )" << std::endl;
    }
   }
  }
 }  // end( HQPBlock::print )

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

void HQPBlock::guts_of_destructor( void )
{
 for( auto & row : v_eq )
  row.clear();
 for( auto & row : v_in )
  row.clear();
 for( auto & row : v_heq )
  row.clear();
 for( auto & row : v_hin )
  row.clear();
 for( auto & row : v_hqd )
  row.clear();
 for( auto & row : v_link )
  row.clear();
 for( auto & row : v_cuts )
  row.clear();
 for( auto & row : v_lazy )
  row.clear();
 for( auto & row : v_impl )
  row.clear();
 for( auto & row : v_hbox )
  row.clear();
 for( auto & row : v_lrow )
  row.clear();
 for( auto & c : v_rsoc )
  c.clear();
 for( auto & c : v_exp )
  c.clear();
 for( auto & c : v_pow )
  c.clear();
 for( auto & c : v_soc )
  c.clear();
 f_obj.clear();

 reset_static_constraints();
 reset_dynamic_constraints();
 reset_static_variables();
 reset_objective();

 v_eq.clear();
 v_in.clear();
 v_heq.clear();
 v_hin.clear();
 v_hqd.clear();
 v_link.clear();
 v_cuts.clear();
 v_lazy.clear();
 v_lazy_of.clear();
 f_lazy_in = 0;
 v_impl.clear();
 v_impl_ref.clear();
 v_impl_in.clear();
 v_hbox.clear();
 v_is_bound.clear();
 v_row_cuts.clear();
 v_inner_pt.clear();
 v_sep_x.clear();
 v_sep_known.clear();
 v_cols.clear();
 v_hcols.clear();
 v_x.clear();
 v_v.clear();
 v_w.clear();
 v_lrow.clear();
 v_aux.clear();
 v_lift_first.clear();
 v_lift_row.clear();
 v_lift_x.clear();
 v_active.clear();
 v_theta.clear();
 v_excess.clear();
 v_rsoc.clear();
 v_exp.clear();
 v_pow.clear();
 v_soc.clear();
 v_cone_first.clear();
 v_epi_level.clear();
 f_epi_known = false;
 f_cone_bits = 0;

 AR = 0;
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::check_level( Index p , const char * method ) const
{
 if( p >= get_num_levels() )
  throw( std::invalid_argument( std::string( "HQPBlock::" ) + method +
                                ": level " + std::to_string( p ) +
                                " out of range" ) );
 }

/*--------------------------------------------------------------------------*/
// the coefficients and the right-hand sides of the rows of level p (the
// equality ones if eq) are brought to the data, M (if not nullptr) becoming
// the new matrix of the level

void HQPBlock::set_rows( bool eq , Index p , const SparseMatrix * M ,
                         ModParam issueMod )
{
 auto & Mp = eq ? v_A[ p ] : v_C[ p ];
 if( M ) {
  Mp = *M;
  Mp.makeCompressed();
  }

 if( issue_pmod( issueMod ) )
  Block::add_Modification( std::make_shared< HQPBlockMod >(
   this , HQPBlockMod::eLevelRows , p , eq ) ,
  Observer::par2chnl( issueMod ) );

 if( ! ( AR & HasCns ) )
  return;

 const Index first = eq ? v_eq_start[ p ] : v_in_start[ p ];
 update_rows( eq , Mp , ( eq ? v_eq.data() : v_in.data() ) + first ,
              v_cols.data() + ( eq ? 0 : v_b.size() ) + first ,
              ( eq ? v_b.data() : v_d.data() ) + first ,
              ( eq ? v_we.data() : v_wi.data() ) + first , 1 , issueMod );

 }  // end( HQPBlock::set_rows )

/*--------------------------------------------------------------------------*/
// the coefficients and the right-hand sides of the hard rows (the equality
// ones if eq) are brought to the data, M (if not nullptr) becoming their
// new matrix

void HQPBlock::set_hard_rows( bool eq , const SparseMatrix * M ,
                              ModParam issueMod )
{
 auto & Mh = eq ? f_hard.A : f_hard.C;
 if( M ) {
  Mh = *M;
  Mh.makeCompressed();
  }

 if( issue_pmod( issueMod ) )
  Block::add_Modification( std::make_shared< HQPBlockMod >(
   this , HQPBlockMod::eHardRows , 0 , eq ) ,
  Observer::par2chnl( issueMod ) );

 if( ! ( AR & HasCns ) )
  return;

 // the lazy rows go, the next separations bring back the violated ones
 if( f_lazy_hard && ( ! eq ) ) {
  if( ! v_lazy.empty() )
   remove_dynamic_constraints( v_lazy , Subset() , false , issueMod );
  std::fill( v_lazy_of.begin() , v_lazy_of.end() , nullptr );
  f_lazy_in = 0;
  if( ! v_hbox.empty() )
   set_hard_bounds( issueMod );
  return;
  }

 update_rows( eq , Mh , eq ? v_heq.data() : v_hin.data() ,
              v_hcols.data() + ( eq ? 0 : f_hard.b.size() ) ,
              eq ? f_hard.b.data() : f_hard.d.data() , nullptr , 0 ,
              issueMod );

 }  // end( HQPBlock::set_hard_rows )

/*--------------------------------------------------------------------------*/

void HQPBlock::update_rows( bool eq , const SparseMatrix & M ,
                            FRowConstraint * rows ,
                            std::vector< Index > * cols , const double * rhs ,
                            const double * wgh , Index off ,
                            ModParam issueMod )
{
 std::vector< int > pos( f_n , -1 );

 for( Index h = 0 ; h < Index( M.rows() ) ; ++h ) {
  const double wg = wgh ? wgh[ h ] : 1.0;
  auto & row = rows[ h ];
  auto lf = static_cast< LinearFunction * >( row.get_function() );
  auto & cl = cols[ h ];

  // the new coefficient of each active Variable, the slack excluded
  Vec_double nc( cl.size() , 0 );
  for( Index k = 0 ; k < cl.size() ; ++k )
   pos[ cl[ k ] ] = k;
  LinearFunction::v_coeff_pair added;
  for( SparseMatrix::InnerIterator it( M , h ) ; it ; ++it )
   if( pos[ it.col() ] >= 0 )
    nc[ pos[ it.col() ] ] = wg * it.value();
   else
    added.emplace_back( & v_x[ it.col() ] , wg * it.value() );
  for( auto c : cl )
   pos[ c ] = -1;

  // only the coefficients that change are sent
  Vec_double chg;
  LinearFunction::Subset nms;
  for( Index k = 0 ; k < cl.size() ; ++k )
   if( lf->get_coefficient( k + off ) != nc[ k ] ) {
    chg.push_back( nc[ k ] );
    nms.push_back( k + off );
    }
  if( ! nms.empty() )
   lf->modify_coefficients( std::move( chg ) , std::move( nms ) , true ,
                            issueMod );

  if( ! added.empty() ) {
   for( const auto & a : added )
    cl.push_back( std::distance( v_x.data() , a.first ) );
   lf->add_variables( std::move( added ) , issueMod );
   }

  if( eq ) {
   if( row.get_rhs() != wg * rhs[ h ] )
    row.set_both( wg * rhs[ h ] , issueMod );
   }
  else
   if( row.get_rhs() != wg * rhs[ h ] )
    row.set_rhs( wg * rhs[ h ] , issueMod );
  }
 }  // end( HQPBlock::update_rows )

/*--------------------------------------------------------------------------*/

ModParam HQPBlock::open_level_channel( ModParam issueMod )
{
 f_lvl_group = nullptr;
 if( ( par2mod( issueMod ) == eNoMod ) || ( ! anyone_there() ) )
  return( issueMod );
 auto g = new GroupModification;
 const auto chnl = open_channel( par2chnl( issueMod ) , g );
 f_lvl_group = g;  // owned by the channel from now on
 return( make_par( par2mod( issueMod ) , chnl ) );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::close_level_channel( ModParam issueMod )
{
 if( ! f_lvl_group )
  return;
 // an empty GroupModification is discarded rather than shipped
 const bool empty = f_lvl_group->sub_Modifications().empty();
 f_lvl_group = nullptr;
 close_channel( par2chnl( issueMod ) , false , empty );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_level_state( Index p , level_state s , double tol ,
                                ModParam issueMod , double rel , bool zero )
{
 if( ( v_lvl_state[ p ] == s ) && ( s != kFixed ) )
  return;

 if( AR & HasVar ) {
  Vec_double v , w;
  if( ( s == kFixed ) && zero ) {
   v.assign( get_num_eq_rows( p ) , 0.0 );
   w.assign( get_num_ineq_rows( p ) , tol );
   }
  else
   if( s == kFixed ) {
    level_slacks( p , v , w );
    for( Index h = 0 ; h < w.size() ; ++h ) {
     const Index i = v_in_start[ p ] + h;
     w[ h ] = fixed_slack( w[ h ] , tol , rel ,
                           v_tol_form.empty() ? 0 : v_tol_form[ i ] ,
                           v_wi[ i ] , v_d[ i ] );
     }
    }

  auto fix = [ & ]( ColVariable & var , double val ) {
   if( s == kFree ) {
    if( var.is_fixed() )
     var.is_fixed( false , issueMod );
    return;
    }
   if( var.is_fixed() )
    var.is_fixed( false , issueMod );
   var.set_value( val );
   var.is_fixed( true , issueMod );
   };

  for( Index h = 0 ; h < get_num_eq_rows( p ) ; ++h )
   fix( v_v[ v_eq_start[ p ] + h ] , s == kFixed ? v[ h ] : 0.0 );
  for( Index h = 0 ; h < get_num_ineq_rows( p ) ; ++h )
   fix( v_w[ v_in_start[ p ] + h ] , s == kFixed ? w[ h ] : 0.0 );
  }

 if( AR & HasCns ) {
  const bool relax = ( s == kOff );
  for( Index i = v_eq_start[ p ] ; i < v_eq_start[ p + 1 ] ; ++i )
   if( v_eq[ i ].is_relaxed() != relax )
    v_eq[ i ].relax( relax , issueMod );
  for( Index i = v_in_start[ p ] ; i < v_in_start[ p + 1 ] ; ++i )
   if( v_in[ i ].is_relaxed() != relax )
    v_in[ i ].relax( relax , issueMod );
  }

 v_lvl_state[ p ] = char( s );
 relax_epigraphs( issueMod );

 }  // end( HQPBlock::set_level_state )

/*--------------------------------------------------------------------------*/

double HQPBlock::fixed_slack( double w , double tol , double rel , int form ,
                              double omega , double d )
{
 if( ! ( w > 0 ) )
  return( tol );
 if( form == 1 )  // t <= ( 1 + rel ) t* for rho = log t
  return( w + omega * std::log1p( rel ) + tol );
 if( form == 2 )  // t <= t* + rel | t* |, t* = w / omega + d
  return( w + rel * std::abs( w + omega * d ) + tol );
 return( ( 1 + rel ) * w + tol );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_ineq_tol_form( std::vector< unsigned char > f )
{
 if( ( ! f.empty() ) && ( f.size() != v_d.size() ) )
  throw( std::invalid_argument( "HQPBlock::set_ineq_tol_form: wrong "
                                "size" ) );
 for( auto fi : f )
  if( fi > 2 )
   throw( std::invalid_argument( "HQPBlock::set_ineq_tol_form: a form is "
                                 "not 0, 1 or 2" ) );
 if( std::all_of( f.begin() , f.end() , []( auto fi ) { return( ! fi ); } ) )
  f.clear();
 v_tol_form = std::move( f );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::set_level_in_objective( Index p , bool in , ModParam issueMod )
{
 if( bool( v_lvl_obj[ p ] ) == in )
  return;

 v_lvl_obj[ p ] = in;
 if( ! ( AR & HasObj ) )
  return;

 auto f = static_cast< DQuadFunction * >( f_obj.get_function() );
 const double q = in ? f_scale / 2 : 0.0;
 const Index ne = v_b.size();
 for( int k = 0 ; k < 2 ; ++k ) {
  const Index start = f_n + ( k ? ne + v_in_start[ p ] : v_eq_start[ p ] );
  const Index m = k ? get_num_ineq_rows( p ) : get_num_eq_rows( p );
  if( ! m )
   continue;
  DQuadFunction::v_coeff quad( m , q ) , lin( m , 0 );
  f->modify_terms( quad.cbegin() , lin.cbegin() ,
                   DQuadFunction::Range( start , start + m ) , issueMod );
  }
 }  // end( HQPBlock::set_level_in_objective )

/*--------------------------------------------------------------------------*/

HQPBlock::Index HQPBlock::nl_row( hard_row_kind k , Index i ) const
{
 if( k == kQuadRow )
  return( i );
 if( k == kSumExpRow )
  return( f_hard.eq.size() + i );
 return( f_hard.eq.size() + f_hard.se.size() + i );
 }

/*--------------------------------------------------------------------------*/

HQPBlock::Index HQPBlock::num_nl_rows( hard_row_kind k ) const
{
 if( k == kQuadRow )
  return( f_hard.eq.size() );
 return( k == kSumExpRow ? f_hard.se.size() : f_hard.pn.size() );
 }

/*--------------------------------------------------------------------------*/

double HQPBlock::nl_rhs( hard_row_kind k , Index i ) const
{
 if( k == kQuadRow )
  return( f_hard.eq[ i ] );
 return( k == kSumExpRow ? f_hard.se[ i ] : f_hard.pn[ i ] );
 }

/*--------------------------------------------------------------------------*/

bool HQPBlock::row_cut( hard_row_kind k , Index i , const Vec_double & xf ,
                        bool want_log , LinearFunction::v_coeff_pair & cf ,
                        double & rhs , double & scale , bool & is_log ,
                        Vec_double & mb )
{
 const double u = nl_rhs( k , i );
 Vec_double g;
 is_log = false;
 mb.clear();
 if( k == kPNormRow ) {
  // s w'( A x + b ) + l' x <= u, w that of the dual norm at xf
  const double s = f_hard.PNs[ i ];
  pnorm_value( f_hard.PN[ i ] , f_hard.PNb[ i ] , f_hard.PNp[ i ] , xf ,
               & g , & mb );
  for( auto & gj : g )
   gj *= s;
  for( auto & wk : mb )
   wk *= s;
  add_row( f_hard.PNl , i , 1 , g );
  rhs = u - dot( mb , f_hard.PNb[ i ] );
  }
 else
  if( k == kSumExpRow ) {
   const double lse = lse_value( f_hard.SE[ i ] , f_hard.SEb[ i ] ,
                                 f_hard.SEc[ i ] , xf , & g );
   const double lx = row_dot( f_hard.SEl , i , xf );
   if( want_log && ( u - lx > 0 ) && std::isfinite( lse ) ) {
    // log sum_k c_k exp( z_k ) - log( u - l' x ) <= 0
    is_log = true;
    add_row( f_hard.SEl , i , 1 / ( u - lx ) , g );
    rhs = dot( g , xf ) - lse + std::log( u - lx );
    }
   else {
    const double S = std::exp( lse );
    for( auto & gj : g )
     gj *= S;
    add_row( f_hard.SEl , i , 1 , g );
    rhs = u - S - lx + dot( g , xf );
    }
   }
  else {
   // g is written by quad_value() before dot() reads it
   const double q = quad_value( f_hard.Q[ i ] , f_hard.Cq , i , xf , & g );
   rhs = u - q + dot( g , xf );
   }

 return( scale_cut( g , rhs , v_x , cf , scale ) );

 }  // end( HQPBlock::row_cut )

/*--------------------------------------------------------------------------*/

HQPBlock::Index HQPBlock::get_lift_terms( hard_row_kind k , Index i ) const
{
 if( k == kQuadRow )
  return( v_lift_x[ nl_row( k , i ) ].size() );
 if( k == kSumExpRow )
  return( f_hard.SE[ i ].rows() );
 // a 2-norm row in the cone form has t only
 if( ( f_cone_bits & 32 ) && ( f_hard.PNp[ i ] == 2 ) )
  return( 0 );
 return( f_hard.PN[ i ].rows() );
 }

/*--------------------------------------------------------------------------*/

bool HQPBlock::is_cone( hard_row_kind k , Index i ) const
{
 if( i >= num_nl_rows( k ) )
  throw( std::invalid_argument( "HQPBlock::is_cone: row " +
                                std::to_string( i ) + " out of range" ) );
 return( f_cone_bits & ( ( k == kQuadRow ) ? 8 :
                         ( k == kSumExpRow ) ? 16 : 32 ) );
 }

/*--------------------------------------------------------------------------*/

double HQPBlock::term_value( hard_row_kind k , Index i , Index h ,
                             const Vec_double & x , const Vec_double & a ,
                             double & z ) const
{
 const Index r = nl_row( k , i );
 if( k == kQuadRow ) {
  const Index j = v_lift_x[ r ][ h ];
  z = x[ j ];
  return( f_hard.Q[ i ].coeff( j , j ) * z * z / 2 );
  }
 if( k == kSumExpRow ) {
  z = row_dot( f_hard.SE[ i ] , h , x ) + f_hard.SEb[ i ][ h ];
  return( f_hard.SEc[ i ][ h ] * std::exp( z ) );
  }
 // | z |^p / t^( p - 1 ), the perspective of | z |^p
 z = row_dot( f_hard.PN[ i ] , h , x ) + f_hard.PNb[ i ][ h ];
 if( z == 0 )
  return( 0 );
 const double t = a[ v_lift_first[ r ] + f_hard.PN[ i ].rows() ];
 if( ! ( t > 0 ) )
  return( Inf< double >() );
 return( std::abs( z ) * std::pow( std::abs( z ) / t , f_hard.PNp[ i ] - 1 ) );
 }

/*--------------------------------------------------------------------------*/

bool HQPBlock::term_cut( hard_row_kind k , Index i , Index h , double pt ,
                         LinearFunction::v_coeff_pair & cf , double & rhs ,
                         double & scale , double & alpha )
{
 const Index r = nl_row( k , i );
 const Index first = v_lift_first[ r ];
 cf.clear();
 if( k == kQuadRow ) {
  // s_j >= q xb x_j - q xb^2 / 2
  const Index j = v_lift_x[ r ][ h ];
  alpha = f_hard.Q[ i ].coeff( j , j ) * pt;
  if( alpha != 0 )
   cf.emplace_back( & v_x[ j ] , alpha );
  rhs = alpha * pt / 2;
  }
 else {
  const bool se = ( k == kSumExpRow );
  const auto & A = se ? f_hard.SE[ i ] : f_hard.PN[ i ];
  const double b = se ? f_hard.SEb[ i ][ h ] : f_hard.PNb[ i ][ h ];
  if( se ) {
   // s_k >= c e^zb ( 1 + z - zb )
   alpha = f_hard.SEc[ i ][ h ] * std::exp( pt );
   rhs = alpha * ( pt - 1 - b );
   }
  else {
   // r_k >= p sgn( rho ) | rho |^( p - 1 ) z - ( p - 1 ) | rho |^p t
   const double p = f_hard.PNp[ i ];
   const double ar = std::abs( pt );
   alpha = std::copysign( p * std::pow( ar , p - 1 ) , pt );
   const double beta = ( p - 1 ) * std::pow( ar , p );
   rhs = - alpha * b;
   if( beta != 0 )
    cf.emplace_back( & v_aux[ first + A.rows() ] , - beta );
   }
  for( SparseMatrix::InnerIterator it( A , h ) ; it ; ++it )
   if( alpha * it.value() != 0 )
    cf.emplace_back( & v_x[ it.col() ] , alpha * it.value() );
  }
 cf.emplace_back( & v_aux[ first + h ] , -1.0 );

 if( ! std::isfinite( rhs ) )
  return( false );
 scale = 1;
 for( const auto & c : cf ) {
  if( ! std::isfinite( c.second ) )
   return( false );
  scale = std::max( scale , std::abs( c.second ) );
  }
 for( auto & c : cf )
  c.second /= scale;
 rhs /= scale;
 std::sort( cf.begin() , cf.end() , []( const auto & a , const auto & b ) {
  return( std::less<>()( a.first , b.first ) );
  } );
 return( true );

 }  // end( HQPBlock::term_cut )

/*--------------------------------------------------------------------------*/

double HQPBlock::tangent_step( hard_row_kind k , Index i , Index h ,
                               double pt , double eps , double h0 ) const
{
 if( h0 > 0 )
  return( h0 );
 // the second derivative of the term at pt
 const double d2 = ( k == kSumExpRow ) ?
  f_hard.SEc[ i ][ h ] * std::exp( pt ) :
  f_hard.Q[ i ].coeff( v_lift_x[ nl_row( k , i ) ][ h ] ,
                       v_lift_x[ nl_row( k , i ) ][ h ] );
 double st = std::sqrt( 8 * eps / d2 );
 if( k == kSumExpRow )
  st = std::min( st , 1.0 );
 return( std::isfinite( st ) ? st : 0 );
 }

/*--------------------------------------------------------------------------*/

bool HQPBlock::aggregate_cut( hard_row_kind k , Index i ,
                              const Vec_double & x , double sh ,
                              LinearFunction::v_coeff_pair & cf ,
                              double & rhs , double & scale )
{
 const Index r = nl_row( k , i );
 const Index first = v_lift_first[ r ];
 const Index nt = get_lift_terms( k , i );
 const auto & act = v_active[ r ];
 Vec_double g( f_n , 0 );
 add_row( ( k == kQuadRow ) ? f_hard.Cq : f_hard.SEl , i , 1 , g );
 rhs = nl_rhs( k , i );
 for( Index t = 0 ; t < nt ; ++t ) {
  if( act[ t ] )
   continue;
  if( k == kSumExpRow ) {
   // c e^pt ( 1 + z - pt ), pt = zb + sh
   const double pt = row_dot( f_hard.SE[ i ] , t , x ) +
                     f_hard.SEb[ i ][ t ] + sh;
   const double alpha = f_hard.SEc[ i ][ t ] * std::exp( pt );
   add_row( f_hard.SE[ i ] , t , alpha , g );
   rhs -= alpha * ( 1 + f_hard.SEb[ i ][ t ] - pt );
   }
  else {
   // q pt x_j - q pt^2 / 2, pt = sh xb_j
   const Index j = v_lift_x[ r ][ t ];
   const double pt = sh * x[ j ];
   const double q = f_hard.Q[ i ].coeff( j , j );
   g[ j ] += q * pt;
   rhs += q * pt * pt / 2;
   }
  }
 if( ! scale_cut( g , rhs , v_x , cf , scale ) )
  return( false );
 for( Index t = 0 ; t < nt ; ++t )
  if( act[ t ] )
   cf.emplace_back( & v_aux[ first + t ] , 1 / scale );
 std::sort( cf.begin() , cf.end() , []( const auto & a , const auto & b ) {
  return( std::less<>()( a.first , b.first ) );
  } );
 return( true );

 }  // end( HQPBlock::aggregate_cut )

/*--------------------------------------------------------------------------*/

void HQPBlock::initial_cuts( Index h )
{
 const auto add = [ & ]( Index r , LinearFunction::v_coeff_pair && cf ,
                         double rhs , double scale , Vec_double && mb ,
                         Index term ) {
  if( known_cut( r , cf , rhs , term ) )
   return;
  v_cuts.emplace_back();
  auto & cut = v_cuts.back();
  cut.set_lhs( -Inf< double >() , eNoMod );
  cut.set_rhs( rhs , eNoMod );
  cut.set_function( new LinearFunction( std::move( cf ) ) , eNoMod );
  CutRef ref{ std::prev( v_cuts.end() ) , & cut , scale , false ,
              std::move( mb ) };
  ref.term = term;
  ref.init = true;
  v_row_cuts[ r ].push_back( std::move( ref ) );
  };
 constexpr double pi = 3.14159265358979323846;

 LinearFunction::v_coeff_pair cf;
 double rhs , scale , alpha;
 for( int kk = f_quad_cuts ? kQuadRow : kSumExpRow ; kk <= kPNormRow ;
      ++kk ) {
  const auto k = hard_row_kind( kk );
  for( Index i = 0 ; i < num_nl_rows( k ) ; ++i ) {
   if( is_cone( k , i ) )  // no cut
    continue;
   const Index r = nl_row( k , i );
   const double u = nl_rhs( k , i );

   if( v_lift_first[ r ] < Inf< Index >() ) {
    // the tangents at the ends of the range of each term
    const Index nt = get_lift_terms( k , i );
    for( Index t = 0 ; t < nt ; ++t ) {
     Vec_double pts;
     if( k == kPNormRow )
      pts = { 1.0 , -1.0 };
     else
      if( u > 0 ) {
       if( k == kQuadRow ) {
        const Index j = v_lift_x[ r ][ t ];
        const double xb = std::sqrt( 2 * u / f_hard.Q[ i ].coeff( j , j ) );
        pts = { xb , - xb };
        }
       else {
        const double c = f_hard.SEc[ i ][ t ];
        pts = { std::log( u / c ) };
        if( nt > 1 )
         pts.push_back( std::log( u / ( nt * c ) ) );
        }
       }
     for( auto pt : pts )
      if( term_cut( k , i , t , pt , cf , rhs , scale , alpha ) ) {
       Vec_double mb;
       if( k != kQuadRow )
        mb.assign( 1 , alpha );
       add( r , std::move( cf ) , rhs , scale , std::move( mb ) , t );
       }
     }
    continue;
    }

   if( k == kQuadRow ) {
    // the tangents to the ellipsoid on the x_j, j in J, the others 0
    std::vector< Index > J;
    if( ( ! diagonal( f_hard.Q[ i ] , J ) ) || J.empty() )
     continue;
    const Index nJ = J.size();
    Vec_double q( nJ ) , x0( nJ ) , rad( nJ );
    double R = u;
    for( Index s = 0 ; s < nJ ; ++s ) {
     q[ s ] = f_hard.Q[ i ].coeff( J[ s ] , J[ s ] );
     const double c = f_hard.Cq.coeff( i , J[ s ] );
     x0[ s ] = - c / q[ s ];
     R += c * c / ( 2 * q[ s ] );
     }
    if( ! ( R > 0 ) )
     continue;
    for( Index s = 0 ; s < nJ ; ++s )
     rad[ s ] = std::sqrt( 2 * R / q[ s ] );
    const Index np = ( nJ == 2 ) ? h : 2 * nJ;
    Vec_double xf( f_n , 0 );
    for( Index pp = 0 ; pp < np ; ++pp ) {
     Vec_double d( nJ , 0 );
     if( nJ == 2 ) {
      d[ 0 ] = std::cos( 2 * pi * pp / h );
      d[ 1 ] = std::sin( 2 * pi * pp / h );
      }
     else
      d[ pp / 2 ] = ( pp % 2 ) ? -1 : 1;
     for( Index s = 0 ; s < nJ ; ++s )
      xf[ J[ s ] ] = x0[ s ] + rad[ s ] * d[ s ];
     bool lg;
     Vec_double mb;
     if( row_cut( k , i , xf , false , cf , rhs , scale , lg , mb ) )
      add( r , std::move( cf ) , rhs , scale , {} , Inf< Index >() );
     }
    continue;
    }

   if( k == kPNormRow ) {
    // s w'( A x + b ) + l' x <= u for some w in the unit ball of the dual
    const auto & A = f_hard.PN[ i ];
    const Index m = A.rows();
    const double p = f_hard.PNp[ i ];
    const double sc = f_hard.PNs[ i ];
    const Index np = ( m == 2 ) ? h : 2 * m;
    for( Index pp = 0 ; pp < np ; ++pp ) {
     Vec_double w( m , 0 );
     if( m == 2 ) {
      const double d0 = std::cos( 2 * pi * pp / h );
      const double d1 = std::sin( 2 * pi * pp / h );
      const double nd = std::pow( std::pow( std::abs( d0 ) , p ) +
                                  std::pow( std::abs( d1 ) , p ) , 1 / p );
      w[ 0 ] = ( d0 == 0 ) ? 0 : std::copysign( std::pow( std::abs( d0 ) /
                                                          nd , p - 1 ) , d0 );
      w[ 1 ] = ( d1 == 0 ) ? 0 : std::copysign( std::pow( std::abs( d1 ) /
                                                          nd , p - 1 ) , d1 );
      }
     else
      w[ pp / 2 ] = ( pp % 2 ) ? -1 : 1;
     Vec_double g( f_n , 0 );
     for( Index s = 0 ; s < m ; ++s ) {
      add_row( A , s , sc * w[ s ] , g );
      w[ s ] *= sc;
      }
     add_row( f_hard.PNl , i , 1 , g );
     rhs = u - dot( w , f_hard.PNb[ i ] );
     if( scale_cut( g , rhs , v_x , cf , scale ) )
      add( r , std::move( cf ) , rhs , scale , std::move( w ) ,
           Inf< Index >() );
     }
    }
   // a sum-exp row that is not lifted gets none
   }
  }
 }  // end( HQPBlock::initial_cuts )

/*--------------------------------------------------------------------------*/

void HQPBlock::lift_rows( void )
{
 // one row for a quadratic or a sum-exp row, two for a p-norm one, but
 // one for a 2-norm one and 2 + 2 m for a 1-norm one in the cone form
 const Index nq = f_hard.eq.size() , ns = f_hard.se.size();
 const auto rows_of = [ & ]( Index r ) -> Index {
  if( r < nq + ns )
   return( 1 );
  const Index i = r - nq - ns;
  if( ! ( f_cone_bits & 32 ) )
   return( 2 );
  const double p = f_hard.PNp[ i ];
  return( ( p == 2 ) ? 1 : ( p == 1 ) ? 2 + 2 * f_hard.PN[ i ].rows() : 2 );
  };
 Index nr = 0;
 for( Index r = 0 ; r < v_lift_first.size() ; ++r )
  if( v_lift_first[ r ] < Inf< Index >() )
   nr += rows_of( r );
 v_lrow = std::vector< FRowConstraint >( nr );

 Index h = 0;
 for( int kk = kQuadRow ; kk <= kPNormRow ; ++kk ) {
  const auto k = hard_row_kind( kk );
  const auto & L = ( k == kQuadRow ) ? f_hard.Cq :
                   ( k == kSumExpRow ) ? f_hard.SEl : f_hard.PNl;
  for( Index i = 0 ; i < num_nl_rows( k ) ; ++i ) {
   const Index r = nl_row( k , i );
   const Index first = v_lift_first[ r ];
   if( first == Inf< Index >() )
    continue;
   const Index nt = get_lift_terms( k , i );

   // sum_k s_k + l' x <= u, or s t + l' x <= u
   LinearFunction::v_coeff_pair cf;
   if( k == kPNormRow )
    cf.emplace_back( & v_aux[ first + nt ] , f_hard.PNs[ i ] );
   else
    for( Index t = 0 ; t < nt ; ++t )
     cf.emplace_back( & v_aux[ first + t ] , 1.0 );
   for( SparseMatrix::InnerIterator it( L , i ) ; it ; ++it )
    cf.emplace_back( & v_x[ it.col() ] , it.value() );
   v_lift_row[ r ] = h;
   auto & row = v_lrow[ h++ ];
   row.set_function( new LinearFunction( std::move( cf ) ) , eNoMod );
   row.set_lhs( -Inf< double >() , eNoMod );
   row.set_rhs( nl_rhs( k , i ) , eNoMod );
   if( ( k != kPNormRow ) || ( rows_of( r ) == 1 ) )
    continue;

   // sum_k r_k - t <= 0
   LinearFunction::v_coeff_pair cr;
   for( Index t = 0 ; t < nt ; ++t )
    cr.emplace_back( & v_aux[ first + t ] , 1.0 );
   cr.emplace_back( & v_aux[ first + nt ] , -1.0 );
   auto & rt = v_lrow[ h++ ];
   rt.set_function( new LinearFunction( std::move( cr ) ) , eNoMod );
   rt.set_lhs( -Inf< double >() , eNoMod );
   rt.set_rhs( 0 , eNoMod );
   if( rows_of( r ) == 2 )
    continue;

   // a 1-norm row in the cone form: z_k - r_k <= 0 and - z_k - r_k <= 0,
   // i.e., a_k' x - r_k <= - b_k and - a_k' x - r_k <= b_k
   const auto & A = f_hard.PN[ i ];
   for( Index t = 0 ; t < nt ; ++t )
    for( double sg : { 1.0 , -1.0 } ) {
     LinearFunction::v_coeff_pair ca;
     ca.reserve( A.row( t ).nonZeros() + 1 );
     ca.emplace_back( & v_aux[ first + t ] , -1.0 );
     for( SparseMatrix::InnerIterator it( A , t ) ; it ; ++it )
      ca.emplace_back( & v_x[ it.col() ] , sg * it.value() );
     auto & ra = v_lrow[ h++ ];
     ra.set_function( new LinearFunction( std::move( ca ) ) , eNoMod );
     ra.set_lhs( -Inf< double >() , eNoMod );
     ra.set_rhs( - sg * f_hard.PNb[ i ][ t ] , eNoMod );
     }
   }
  }
 }  // end( HQPBlock::lift_rows )

/*--------------------------------------------------------------------------*/

void HQPBlock::cone_rows( const std::vector< SparseMatrix > & Lt )
{
 using v_var = ConeConstraint::v_var_type;
 using v_term = ConeConstraint::v_term_type;
 using v_value = ConeConstraint::v_value_type;

 const Index nq = f_hard.eq.size() , ns = f_hard.se.size();
 v_cone_first.assign( nq + ns + f_hard.pn.size() , Inf< Index >() );

 // the number of cones of each class: one for each quadratic row, one for
 // each term of a sum-exp row, of a p-norm row with p != 1, 2, and one for
 // each 2-norm row with some term
 Index ne = 0 , np = 0 , nc = 0;
 if( f_cone_bits & 16 )
  for( Index i = 0 ; i < ns ; ++i )
   ne += f_hard.SE[ i ].rows();
 if( f_cone_bits & 32 )
  for( Index i = 0 ; i < f_hard.pn.size() ; ++i ) {
   const double p = f_hard.PNp[ i ];
   if( p == 2 )
    nc += f_hard.PN[ i ].rows() ? 1 : 0;
   else
    if( p != 1 )
     np += f_hard.PN[ i ].rows();
   }
 v_rsoc = std::vector< RotatedSOConeConstraint >( Lt.size() );
 v_exp = std::vector< ExponentialConeConstraint >( ne );
 v_pow = std::vector< PowerConeConstraint >( np );
 v_soc = std::vector< SOConeConstraint >( nc );

 // the x of the row h of M among vars, each once, pos[ j ] being the index
 // of x_j in vars (-1 if not there), which unmark() resets for those from
 // position off on, the auxiliary columns being before them
 std::vector< int > pos( f_n , -1 );
 const auto mark = [ & ]( const SparseMatrix & M , Index h , v_var & vars ) {
  for( SparseMatrix::InnerIterator it( M , h ) ; it ; ++it )
   if( pos[ it.col() ] < 0 ) {
    pos[ it.col() ] = vars.size();
    vars.push_back( & v_x[ it.col() ] );
    }
  };
 const auto unmark = [ & ]( const v_var & vars , Index off ) {
  for( Index h = off ; h < vars.size() ; ++h )
   pos[ vars[ h ] - v_x.data() ] = -1;
  };
 // the Term of the row h of M, times a, in the row k of F
 const auto terms_of = [ & ]( const SparseMatrix & M , Index h , Index k ,
                              double a , v_term & terms ) {
  for( SparseMatrix::InnerIterator it( M , h ) ; it ; ++it )
   if( it.value() != 0 )
    terms.push_back( { k , Index( pos[ it.col() ] ) , a * it.value() } );
  };

 // quadratic row i: ( e_i - c_i' x , 1 , L_i' x ) in the rotated cone
 for( Index i = 0 ; i < Lt.size() ; ++i ) {
  v_var vars;
  v_term terms;
  mark( f_hard.Cq , i , vars );
  terms_of( f_hard.Cq , i , 0 , -1 , terms );
  const Index r = Lt[ i ].rows();
  for( Index h = 0 ; h < r ; ++h ) {
   mark( Lt[ i ] , h , vars );
   terms_of( Lt[ i ] , h , 2 + h , 1 , terms );
   }
  unmark( vars , 0 );
  v_value g( 2 + r , 0 );
  g[ 0 ] = f_hard.eq[ i ];
  g[ 1 ] = 1;
  v_rsoc[ i ].set_affine_map( std::move( vars ) , std::move( terms ) ,
                              2 + r , std::move( g ) , eNoMod );
  v_cone_first[ nl_row( kQuadRow , i ) ] = i;
  }

 // term k of sum-exp row i: ( s_ik , 1 , a_ik' x + b_ik + log c_ik ) in
 // the exponential cone
 Index c = 0;
 for( Index i = 0 ; ( f_cone_bits & 16 ) && ( i < ns ) ; ++i ) {
  const auto & A = f_hard.SE[ i ];
  const Index first = v_lift_first[ nl_row( kSumExpRow , i ) ];
  if( A.rows() )
   v_cone_first[ nl_row( kSumExpRow , i ) ] = c;
  for( Index k = 0 ; k < Index( A.rows() ) ; ++k , ++c ) {
   v_var vars = { & v_aux[ first + k ] };
   v_term terms = { { 0 , 0 , 1.0 } };
   mark( A , k , vars );
   terms_of( A , k , 2 , 1 , terms );
   unmark( vars , 1 );
   v_exp[ c ].set_affine_map( std::move( vars ) , std::move( terms ) , 3 ,
                              { 0 , 1 , f_hard.SEb[ i ][ k ] +
                                std::log( f_hard.SEc[ i ][ k ] ) } ,
                              eNoMod );
   }
  }

 // term k of p-norm row i: ( r_ik , t_i , a_ik' x + b_ik ) in the power
 // cone of alpha = 1 / p_i; all the terms ( t_i , A_i x + b_i ) in the
 // second-order cone if p_i = 2; no cone if p_i = 1
 c = 0;
 Index cs = 0;
 for( Index i = 0 ; ( f_cone_bits & 32 ) && ( i < f_hard.pn.size() ) ;
      ++i ) {
  const auto & A = f_hard.PN[ i ];
  const Index m = A.rows();
  const double p = f_hard.PNp[ i ];
  const Index r = nl_row( kPNormRow , i );
  const Index first = v_lift_first[ r ];
  if( ( ! m ) || ( p == 1 ) )
   continue;
  const Index nt = get_lift_terms( kPNormRow , i );
  if( p == 2 ) {
   v_var vars = { & v_aux[ first + nt ] };
   v_term terms = { { 0 , 0 , 1.0 } };
   for( Index k = 0 ; k < m ; ++k ) {
    mark( A , k , vars );
    terms_of( A , k , 1 + k , 1 , terms );
    }
   unmark( vars , 1 );
   v_value g( 1 + m , 0 );
   std::copy( f_hard.PNb[ i ].begin() , f_hard.PNb[ i ].end() ,
              g.begin() + 1 );
   v_cone_first[ r ] = cs;
   v_soc[ cs++ ].set_affine_map( std::move( vars ) , std::move( terms ) ,
                                 1 + m , std::move( g ) , eNoMod );
   continue;
   }
  v_cone_first[ r ] = c;
  for( Index k = 0 ; k < m ; ++k , ++c ) {
   v_var vars = { & v_aux[ first + k ] , & v_aux[ first + nt ] };
   v_term terms = { { 0 , 0 , 1.0 } , { 1 , 1 , 1.0 } };
   mark( A , k , vars );
   terms_of( A , k , 2 , 1 , terms );
   unmark( vars , 2 );
   v_pow[ c ].set_affine_map( std::move( vars ) , std::move( terms ) , 3 ,
                              { 0 , 0 , f_hard.PNb[ i ][ k ] } , eNoMod );
   v_pow[ c ].set_alpha( 1 / p , eNoMod );
   }
  }
 }  // end( HQPBlock::cone_rows )

/*--------------------------------------------------------------------------*/

void HQPBlock::relax_epigraphs( ModParam issueMod )
{
 // no cone, or not yet
 if( v_cone_first.empty() || ! ( f_cone_bits & 56 ) )
  return;

 const Index nnl = v_cone_first.size();
 if( ! f_epi_known ) {
  // the times each column is in the hard rows, the linear parts included
  std::vector< Index > cnt( f_n , 0 );
  const auto count = [ & ]( const SparseMatrix & M ) {
   for( Eigen::Index h = 0 ; h < M.outerSize() ; ++h )
    for( SparseMatrix::InnerIterator it( M , h ) ; it ; ++it )
     ++cnt[ it.col() ];
   };
  for( const auto * M : { & f_hard.A , & f_hard.C , & f_hard.Cq ,
                          & f_hard.SEl , & f_hard.PNl } )
   count( *M );
  for( const auto * v : { & f_hard.Q , & f_hard.SE , & f_hard.PN } )
   for( const auto & M : *v )
    count( M );

  // the first level with each column in its rows
  const Index P = get_num_levels();
  std::vector< Index > lvl( f_n , Inf< Index >() );
  for( Index p = P ; p-- > 0 ; )
   for( const auto * M : { & v_A[ p ] , & v_C[ p ] } )
    for( Eigen::Index h = 0 ; h < M->outerSize() ; ++h )
     for( SparseMatrix::InnerIterator it( *M , h ) ; it ; ++it )
      lvl[ it.col() ] = p;

  v_epi_level.assign( nnl , Inf< Index >() );
  for( int kk = kQuadRow ; kk <= kPNormRow ; ++kk ) {
   const auto k = hard_row_kind( kk );
   const auto & L = ( k == kQuadRow ) ? f_hard.Cq :
                    ( k == kSumExpRow ) ? f_hard.SEl : f_hard.PNl;
   for( Index i = 0 ; i < num_nl_rows( k ) ; ++i ) {
    if( ! is_cone( k , i ) )
     continue;
    SparseMatrix::InnerIterator it( L , i );
    if( ( ! it ) || ( it.value() >= 0 ) || ( cnt[ it.col() ] != 1 ) )
     continue;
    const Index j = it.col();
    if( ! ++it )
     v_epi_level[ nl_row( k , i ) ] = lvl[ j ];
    }
   }
  f_epi_known = true;
  }

 for( int kk = kQuadRow ; kk <= kPNormRow ; ++kk ) {
  const auto k = hard_row_kind( kk );
  for( Index i = 0 ; i < num_nl_rows( k ) ; ++i ) {
   const Index r = nl_row( k , i );
   if( ! is_cone( k , i ) )
    continue;
   const Index p = v_epi_level[ r ];
   const bool relax = ( p < get_num_levels() ) &&
                      ( v_lvl_state[ p ] == kOff );
   const auto set = [ relax , issueMod ]( Constraint & c ) {
    if( c.is_relaxed() != relax )
     c.relax( relax , issueMod );
    };

   // the cones: one for a quadratic or a 2-norm row, one for each term of
   // a sum-exp or of a p-norm row, none for a 1-norm row
   const Index c0 = v_cone_first[ r ];
   Index nlr = 1;
   if( k == kQuadRow )
    set( v_rsoc[ c0 ] );
   else
    if( k == kSumExpRow )
     for( Index t = 0 ; t < Index( f_hard.SE[ i ].rows() ) ; ++t )
      set( v_exp[ c0 + t ] );
    else {
     const double pp = f_hard.PNp[ i ];
     const Index m = f_hard.PN[ i ].rows();
     if( pp == 2 ) {
      if( c0 < Inf< Index >() )
       set( v_soc[ c0 ] );
      }
     else {
      nlr = ( pp == 1 ) ? 2 + 2 * m : 2;
      if( pp != 1 )
       for( Index t = 0 ; ( c0 < Inf< Index >() ) && ( t < m ) ; ++t )
        set( v_pow[ c0 + t ] );
      }
     }

   // the linear rows of the lifted row, if it is
   if( v_lift_first[ r ] < Inf< Index >() )
    for( Index h = 0 ; h < nlr ; ++h )
     set( v_lrow[ v_lift_row[ r ] + h ] );
   }
  }
 }  // end( HQPBlock::relax_epigraphs )

/*--------------------------------------------------------------------------*/

void HQPBlock::set_cone_linear( Index i , ModParam issueMod )
{
 auto & cone = v_rsoc[ v_cone_first[ nl_row( kQuadRow , i ) ] ];
 const auto & vars = cone.get_variables();

 // the index of each x_j among the active Variable, the new ones after
 std::vector< int > pos( f_n , -1 );
 for( Index h = 0 ; h < vars.size() ; ++h )
  pos[ vars[ h ] - v_x.data() ] = h;
 ConeConstraint::v_var_type added;
 ConeConstraint::v_term_type terms;
 for( SparseMatrix::InnerIterator it( f_hard.Cq , i ) ; it ; ++it ) {
  if( it.value() == 0 )
   continue;
  if( pos[ it.col() ] < 0 ) {
   pos[ it.col() ] = vars.size() + added.size();
   added.push_back( & v_x[ it.col() ] );
   }
  terms.push_back( { 0 , Index( pos[ it.col() ] ) , - it.value() } );
  }

 if( ! added.empty() )
  cone.add_variables( std::move( added ) , issueMod );
 cone.set_rows( std::move( terms ) , ConeConstraint::Range( 0 , 1 ) ,
                issueMod );

 }  // end( HQPBlock::set_cone_linear )

/*--------------------------------------------------------------------------*/

bool HQPBlock::known_cut( Index r , const LinearFunction::v_coeff_pair & cf ,
                          double rhs , Index term ) const
{
 const auto near = []( double a , double b ) {
  return( std::abs( a - b ) <= 1e-9 * std::max( 1.0 , std::abs( b ) ) );
  };

 for( const auto & c : v_row_cuts[ r ] ) {
  if( ( c.term != term ) || ( ! near( c.row->get_rhs() , rhs ) ) )
   continue;
  const auto lf = static_cast< const LinearFunction * >(
                                                     c.row->get_function() );
  if( lf->get_v_var().size() != cf.size() )
   continue;
  // cf is ordered as x, a cut changed by set_linear_terms() may be not
  const auto by_var = []( const auto & a , const auto & b ) {
   return( a.first < b.first );
   };
  LinearFunction::v_coeff_pair sorted;
  const auto * vp = & lf->get_v_var();
  if( ! std::is_sorted( vp->begin() , vp->end() , by_var ) ) {
   sorted = *vp;
   std::sort( sorted.begin() , sorted.end() , by_var );
   vp = & sorted;
   }
  const auto & v = *vp;
  bool same = true;
  for( Index h = 0 ; same && ( h < cf.size() ) ; ++h )
   same = ( v[ h ].first == cf[ h ].first ) &&
          near( v[ h ].second , cf[ h ].second );
  if( same )
   return( true );
  }
 return( false );

 }  // end( HQPBlock::known_cut )

/*--------------------------------------------------------------------------*/

void HQPBlock::shift_cuts( hard_row_kind k , Index i , double u0 , double u1 ,
                           ModParam issueMod )
{
 if( u0 == u1 )
  return;
 const Index r = nl_row( k , i );

 // a quadratic row in the cone form: the first entry e_i of g; a row in
 // the cone form has no cut, and tells nothing of the last separation
 const bool cone = is_cone( k , i );
 if( cone && ( k == kQuadRow ) ) {
  auto & rc = v_rsoc[ v_cone_first[ r ] ];
  rc.set_constant_term( { u1 } , ConeConstraint::Range( 0 , 1 ) ,
                        issueMod );
  return;
  }
 if( ! cone )
  v_sep_x.clear();

 // a lifted row: its linear row, the cuts of the terms do not depend on
 // u, the aggregates shift by u1 - u0
 if( v_lift_first[ r ] < Inf< Index >() ) {
  v_lrow[ v_lift_row[ r ] ].set_rhs( u1 , issueMod );
  if( has_aggregate( r ) )
   edit_cuts( k , i , [ & ]( CutRef & c ) {
               if( c.term == Inf< Index >() )
                c.cut->set_rhs( c.cut->get_rhs() + ( u1 - u0 ) / c.scale ,
                                issueMod );
               return( true );
               } , issueMod );
  return;
  }

 // the logarithmic form shifts by log( u1 / u0 ) only if l_i = 0
 bool l0 = true;
 if( k == kSumExpRow )
  for( SparseMatrix::InnerIterator it( f_hard.SEl , i ) ; it ; ++it )
   if( it.value() != 0 )
    l0 = false;

 edit_cuts( k , i , [ & ]( CutRef & c ) {
             double d = u1 - u0;
             if( c.log ) {
              if( ! ( l0 && ( u0 > 0 ) && ( u1 > 0 ) ) )
               return( false );
              d = std::log( u1 / u0 );
              }
             c.cut->set_rhs( c.cut->get_rhs() + d / c.scale , issueMod );
             return( true );
             } , issueMod );

 }  // end( HQPBlock::shift_cuts )

/*--------------------------------------------------------------------------*/

bool HQPBlock::has_aggregate( Index r ) const
{
 for( const auto & c : v_row_cuts[ r ] )
  if( c.term == Inf< Index >() )
   return( true );
 return( false );
 }

/*--------------------------------------------------------------------------*/

void HQPBlock::edit_cuts( hard_row_kind k , Index i ,
                          const std::function< bool( CutRef & ) > & f ,
                          ModParam issueMod )
{
 sync_cuts();
 v_sep_x.clear();  // the cuts change: the last separation tells nothing
 auto & rc = v_row_cuts[ nl_row( k , i ) ];
 std::vector< std::list< FRowConstraint >::iterator > rmvd;
 for( auto it = rc.begin() ; it != rc.end() ; )
  if( f( *it ) )
   ++it;
  else {
   rmvd.push_back( it->cut );
   it = rc.erase( it );
   }

 if( ! rmvd.empty() )
  remove_dynamic_constraints( v_cuts , rmvd , issueMod );

 }  // end( HQPBlock::edit_cuts )

/*--------------------------------------------------------------------------*/

void HQPBlock::set_linear_terms( hard_row_kind k , const SparseMatrix & L ,
                                 ModParam issueMod )
{
 auto & Lk = ( k == kQuadRow ) ? f_hard.Cq :
             ( k == kSumExpRow ) ? f_hard.SEl : f_hard.PNl;
 SparseMatrix L1 = L;  // L may be Lk itself
 L1.makeCompressed();
 SparseMatrix L0 = std::move( Lk );
 Lk = std::move( L1 );
 if( ! ( AR & HasCns ) )
  return;

 std::vector< int > pos( f_n , -1 );
 std::vector< std::pair< Index , double > > dl;
 for( Index i = 0 ; i < Index( Lk.rows() ) ; ++i ) {
  // the change l' - l of the row, by merging the two sorted rows
  dl.clear();
  SparseMatrix::InnerIterator a( L0 , i ) , b( Lk , i );
  while( a || b )
   if( b && ( ( ! a ) || ( b.col() < a.col() ) ) ) {
    dl.emplace_back( b.col() , b.value() );
    ++b;
    }
   else
    if( a && ( ( ! b ) || ( a.col() < b.col() ) ) ) {
     dl.emplace_back( a.col() , - a.value() );
     ++a;
     }
    else {
     dl.emplace_back( a.col() , b.value() - a.value() );
     ++a;
     ++b;
     }
  dl.erase( std::remove_if( dl.begin() , dl.end() , []( const auto & d ) {
             return( d.second == 0 ); } ) , dl.end() );
  if( dl.empty() )
   continue;

  // the implied rows of the terms go
  if( k != kQuadRow )
   edit_implied( k , i , []( ImplRef & ) { return( false ); } , issueMod );

  // a quadratic row in the cone form: the row 0 of its cone
  if( ( k == kQuadRow ) && is_cone( k , i ) ) {
   set_cone_linear( i , issueMod );
   continue;
   }

  // a lifted row: the x of its linear row, after the auxiliary columns
  const Index r = nl_row( k , i );
  if( v_lift_first[ r ] < Inf< Index >() ) {
   auto lf = static_cast< LinearFunction * >(
                               v_lrow[ v_lift_row[ r ] ].get_function() );
   const auto & vv = lf->get_v_var();
   const Index na = ( k == kPNormRow ) ? 1 : get_lift_terms( k , i );
   for( Index h = na ; h < vv.size() ; ++h )
    pos[ vv[ h ].first - v_x.data() ] = h;
   Vec_double chg;
   Subset nms;
   LinearFunction::v_coeff_pair added;
   for( const auto & [ j , d ] : dl )
    if( pos[ j ] >= 0 ) {
     nms.push_back( pos[ j ] );
     chg.push_back( lf->get_coefficient( pos[ j ] ) + d );
     }
    else
     added.emplace_back( & v_x[ j ] , d );
   for( Index h = na ; h < vv.size() ; ++h )
    pos[ vv[ h ].first - v_x.data() ] = -1;
   if( ! nms.empty() )
    lf->modify_coefficients( std::move( chg ) , std::move( nms ) , false ,
                             issueMod );
   if( ! added.empty() )
    lf->add_variables( std::move( added ) , issueMod );
   // the aggregates go
   if( has_aggregate( r ) )
    edit_cuts( k , i , []( CutRef & c ) {
                return( c.term != Inf< Index >() );
                } , issueMod );
   continue;
   }

  // the linear part of the QuadFunction
  if( ( k == kQuadRow ) && ( i < v_hqd.size() ) ) {
   auto qf = static_cast< QuadFunction * >( v_hqd[ i ].get_function() );
   const auto & vt = qf->get_v_var();
   for( Index h = 0 ; h < vt.size() ; ++h )
    pos[ std::get< 0 >( vt[ h ] ) - v_x.data() ] = h;
   Vec_double chg;
   Subset nms;
   DQuadFunction::v_coeff_triple added;
   for( const auto & [ j , d ] : dl )
    if( pos[ j ] >= 0 ) {
     nms.push_back( pos[ j ] );
     chg.push_back( qf->get_linear_coefficient( pos[ j ] ) + d );
     }
    else
     added.emplace_back( & v_x[ j ] , d , 0.0 );
   for( const auto & t : vt )
    pos[ std::get< 0 >( t ) - v_x.data() ] = -1;
   if( ! nms.empty() )
    qf->modify_linear_coefficients( std::move( chg ) , std::move( nms ) ,
                                    false , issueMod );
   if( ! added.empty() )
    qf->add_variables( std::move( added ) , {} , issueMod );
   }

  // the cuts take the change on their coefficients, their right-hand
  // side being independent of l, and are scaled again; the logarithmic
  // form of a sum-exp row is not linear in l: it goes
  edit_cuts( k , i , [ & ]( CutRef & c ) {
   if( c.log )
    return( false );
   auto lf = static_cast< LinearFunction * >( c.cut->get_function() );
   const auto & vv = lf->get_v_var();
   Vec_double g( vv.size() );
   for( Index h = 0 ; h < vv.size() ; ++h ) {
    pos[ vv[ h ].first - v_x.data() ] = h;
    g[ h ] = vv[ h ].second * c.scale;
    }
   LinearFunction::v_coeff_pair added;
   for( const auto & [ j , d ] : dl )
    if( pos[ j ] >= 0 )
     g[ pos[ j ] ] += d;
    else
     added.emplace_back( & v_x[ j ] , d );
   for( const auto & v : vv )
    pos[ v.first - v_x.data() ] = -1;
   double sc = 1;
   for( auto gj : g )
    sc = std::max( sc , std::abs( gj ) );
   for( const auto & a : added )
    sc = std::max( sc , std::abs( a.second ) );

   Vec_double chg;
   Subset nms;
   for( Index h = 0 ; h < g.size() ; ++h )
    if( lf->get_coefficient( h ) != g[ h ] / sc ) {
     chg.push_back( g[ h ] / sc );
     nms.push_back( h );
     }
   if( ! nms.empty() )
    lf->modify_coefficients( std::move( chg ) , std::move( nms ) , true ,
                             issueMod );
   if( ! added.empty() ) {
    for( auto & a : added )
     a.second /= sc;
    lf->add_variables( std::move( added ) , issueMod );
    }
   if( sc != c.scale ) {
    c.cut->set_rhs( c.cut->get_rhs() * c.scale / sc , issueMod );
    c.scale = sc;
    }
   return( true );
   } , issueMod );
  }
 }  // end( HQPBlock::set_linear_terms )

/*--------------------------------------------------------------------------*/

std::vector< HQPBlock::Vec_double > HQPBlock::shifts_of(
                                    const std::vector< SparseMatrix > & M ,
                                    const std::vector< Vec_double > & b ,
                                    const char * method ) const
{
 if( b.size() != M.size() )
  throw( std::invalid_argument( std::string( "HQPBlock::" ) + method +
                                ": wrong size" ) );
 auto nb = b;
 for( Index i = 0 ; i < nb.size() ; ++i ) {
  if( nb[ i ].empty() )
   nb[ i ].assign( M[ i ].rows() , 0 );
  if( nb[ i ].size() != Index( M[ i ].rows() ) )
   throw( std::invalid_argument( std::string( "HQPBlock::" ) + method +
                                 ": b " + std::to_string( i ) +
                                 " has wrong size" ) );
  }
 return( nb );

 }  // end( HQPBlock::shifts_of )

/*--------------------------------------------------------------------------*/

void HQPBlock::sync_cuts( void )
{
 std::size_t nc = 0;
 for( const auto & rc : v_row_cuts )
  nc += rc.size();
 if( nc == v_cuts.size() )
  return;

 std::set< const FRowConstraint * > there;
 for( const auto & c : v_cuts )
  there.insert( & c );
 for( auto & rc : v_row_cuts )
  rc.erase( std::remove_if( rc.begin() , rc.end() ,
                            [ & there ]( const CutRef & c ) {
                             return( ! there.count( c.row ) );
                             } ) , rc.end() );

 }  // end( HQPBlock::sync_cuts )

/*--------------------------------------------------------------------------*/

void HQPBlock::sync_lazy( void )
{
 if( f_lazy_in == v_lazy.size() )
  return;

 std::set< const FRowConstraint * > there;
 for( const auto & r : v_lazy )
  there.insert( & r );
 f_lazy_in = 0;
 for( auto & r : v_lazy_of )
  if( r ) {
   if( there.count( r ) )
    ++f_lazy_in;
   else
    r = nullptr;
   }

 }  // end( HQPBlock::sync_lazy )

/*--------------------------------------------------------------------------*/

void HQPBlock::separate_lazy( const Vec_double & x , double tol )
{
 sync_lazy();

 // the violated rows not in the model, by decreasing violation
 std::vector< std::pair< double , Index > > viol;
 for( Index h = 0 ; h < f_hard.d.size() ; ++h ) {
  if( v_lazy_of[ h ] || v_is_bound[ h ] )
   continue;
  const double u = f_hard.d[ h ];
  const double v = row_dot( f_hard.C , h , x ) - u;
  if( relative_violation( v , viol_scale( { u } ) ) > tol )
   viol.emplace_back( v , h );
  }
 if( viol.empty() )
  return;

 if( f_lazy_max && ( viol.size() > f_lazy_max ) ) {
  std::nth_element( viol.begin() , viol.begin() + f_lazy_max , viol.end() ,
                    std::greater<>() );
  viol.resize( f_lazy_max );
  }
 std::sort( viol.begin() , viol.end() ,
            []( const auto & a , const auto & b ) {
             return( a.second < b.second );
             } );

 std::list< FRowConstraint > rows;
 for( const auto & [ v , h ] : viol ) {
  LinearFunction::v_coeff_pair cf;
  cf.reserve( f_hard.C.row( h ).nonZeros() );
  for( SparseMatrix::InnerIterator it( f_hard.C , h ) ; it ; ++it )
   cf.emplace_back( & v_x[ it.col() ] , it.value() );
  rows.emplace_back();
  auto & row = rows.back();
  row.set_function( new LinearFunction( std::move( cf ) ) , eNoMod );
  row.set_lhs( -Inf< double >() , eNoMod );
  row.set_rhs( f_hard.d[ h ] , eNoMod );
  v_lazy_of[ h ] = & row;  // the address stays through the splice
  }
 f_lazy_in += rows.size();

 add_dynamic_constraints( v_lazy , rows , eNoBlck );

 }  // end( HQPBlock::separate_lazy )

/*--------------------------------------------------------------------------*/

bool HQPBlock::implied_violated( hard_row_kind k , Index i ,
                                 const Vec_double & x , double tol ,
                                 std::vector< ImplCand > & c ) const
{
 const bool se = ( k == kSumExpRow );
 const Index r = nl_row( k , i );
 const auto & A = se ? f_hard.SE[ i ] : f_hard.PN[ i ];
 const auto & b = se ? f_hard.SEb[ i ] : f_hard.PNb[ i ];
 const auto & L = se ? f_hard.SEl : f_hard.PNl;
 const double u = nl_rhs( k , i );
 const double lx = row_dot( L , i , x );
 const double alx = abs_row_dot( L , i , x );
 const auto & in = v_impl_in[ r ];
 const auto n0 = c.size();

 // term k alone: c_k e^z_k + l' x <= u, or s | z_k | + l' x <= u
 for( Index t = 0 ; t < Index( A.rows() ) ; ++t ) {
  const double z = row_dot( A , t , x ) + b[ t ];
  const double f = se ? f_hard.SEc[ i ][ t ] * std::exp( z ) :
                        f_hard.PNs[ i ] * std::abs( z );
  const Index slot = se ? t : 2 * t + ( z < 0 );
  if( ( ! in.empty() ) && in[ slot ] )
   continue;
  const double v = f + lx - u;
  if( ! ( v > 0 ) )
   continue;
  const double rv = std::isfinite( f ) ?
                    relative_violation( v , viol_scale( { u , f , alx } ) ) :
                    Inf< double >();
  if( rv > tol )
   c.push_back( { rv , r , slot } );
  }
 return( c.size() > n0 );

 }  // end( HQPBlock::implied_violated )

/*--------------------------------------------------------------------------*/

bool HQPBlock::implied_row( hard_row_kind k , Index i , Index slot ,
                            const Vec_double & x ,
                            LinearFunction::v_coeff_pair & cf , double & rhs ,
                            double & scale , bool & exact )
{
 const double u = nl_rhs( k , i );
 Vec_double g( f_n , 0 );
 exact = true;
 if( k == kSumExpRow ) {
  // a_k' x <= log( u / c_k ) - b_k if l = 0, else the tangent at x of
  // log( u - l' x ) on the right
  const double c = f_hard.SEc[ i ][ slot ];
  if( ! ( c > 0 ) )
   return( false );
  add_row( f_hard.SE[ i ] , slot , 1 , g );
  if( zero_row( f_hard.SEl , i ) ) {
   if( ! ( u > 0 ) )
    return( false );
   rhs = std::log( u / c ) - f_hard.SEb[ i ][ slot ];
   }
  else {
   const double lx = row_dot( f_hard.SEl , i , x );
   const double ub = u - lx;
   if( ! ( ub > 0 ) )
    return( false );
   add_row( f_hard.SEl , i , 1 / ub , g );
   rhs = std::log( ub ) + lx / ub - f_hard.SEb[ i ][ slot ] - std::log( c );
   exact = false;
   }
  }
 else {
  // sg s ( a_k' x + b_k ) + l' x <= u
  const Index t = slot / 2;
  const double sg = ( slot % 2 ) ? -1 : 1;
  const double s = f_hard.PNs[ i ];
  add_row( f_hard.PN[ i ] , t , sg * s , g );
  add_row( f_hard.PNl , i , 1 , g );
  rhs = u - sg * s * f_hard.PNb[ i ][ t ];
  }
 return( scale_cut( g , rhs , v_x , cf , scale ) );

 }  // end( HQPBlock::implied_row )

/*--------------------------------------------------------------------------*/

void HQPBlock::age_implied( double tol )
{
 for( auto & ir : v_impl_ref ) {
  const double r = ir.row->get_rhs();
  const auto lf = static_cast< const LinearFunction * >(
                                                   ir.row->get_function() );
  double act = 0;
  for( const auto & vc : lf->get_v_var() )
   act += vc.second * vc.first->get_value();
  if( relative_violation( r - act , viol_scale( { r } ) ) > tol )
   ++ir.age;
  else
   ir.age = 0;
  }
 }  // end( HQPBlock::age_implied )

/*--------------------------------------------------------------------------*/

std::size_t HQPBlock::add_implied( std::vector< ImplCand > & c ,
                                  const Vec_double & x , std::size_t age )
{
 const auto more = []( const ImplCand & a , const ImplCand & b ) {
  return( a.viol > b.viol );
  };
 if( f_lazy_max && ( c.size() > f_lazy_max ) ) {
  std::nth_element( c.begin() , c.begin() + f_lazy_max , c.end() , more );
  c.resize( f_lazy_max );
  }

 const Index nq = f_hard.eq.size() , ns = f_hard.se.size();
 std::list< FRowConstraint > rows;
 std::vector< ImplRef > refs;
 for( const auto & cd : c ) {
  const auto k = ( cd.r < nq + ns ) ? kSumExpRow : kPNormRow;
  const Index i = cd.r - nq - ( ( k == kSumExpRow ) ? 0 : ns );
  LinearFunction::v_coeff_pair cf;
  double rhs , scale;
  bool exact;
  if( ! implied_row( k , i , cd.slot , x , cf , rhs , scale , exact ) )
   continue;
  rows.emplace_back();
  auto & row = rows.back();
  row.set_function( new LinearFunction( std::move( cf ) ) , eNoMod );
  row.set_lhs( -Inf< double >() , eNoMod );
  row.set_rhs( rhs , eNoMod );
  refs.push_back( { std::prev( rows.end() ) , & row , cd.r , cd.slot ,
                    scale , exact } );
  }
 if( rows.empty() )
  return( 0 );

 // the rows that have aged go, only when some row comes
 if( age ) {
  std::set< const FRowConstraint * > gone;
  v_impl_ref.erase( std::remove_if( v_impl_ref.begin() , v_impl_ref.end() ,
                                    [ & ]( const ImplRef & ir ) {
                                     if( ir.age < age )
                                      return( false );
                                     gone.insert( ir.addr );
                                     v_impl_in[ ir.r ][ ir.slot ] = 0;
                                     return( true );
                                     } ) , v_impl_ref.end() );
  drop_implied( gone , eNoBlck );
  }

 // the iterators stay valid through the splice into v_impl
 const auto n = rows.size();
 add_dynamic_constraints( v_impl , rows , eNoBlck );
 for( auto & ir : refs ) {
  auto & in = v_impl_in[ ir.r ];
  if( in.empty() ) {
   const Index i = ir.r - nq - ( ( ir.r < nq + ns ) ? 0 : ns );
   in.assign( ( ir.r < nq + ns ) ? f_hard.SE[ i ].rows() :
                                   2 * f_hard.PN[ i ].rows() , 0 );
   }
  in[ ir.slot ] = 1;
  v_impl_ref.push_back( std::move( ir ) );
  }
 return( n );

 }  // end( HQPBlock::add_implied )

/*--------------------------------------------------------------------------*/

void HQPBlock::edit_implied( hard_row_kind k , Index i ,
                             const std::function< bool( ImplRef & ) > & f ,
                             ModParam issueMod )
{
 if( v_impl_ref.empty() && v_impl.empty() )
  return;
 sync_implied();
 const Index r = nl_row( k , i );
 std::set< const FRowConstraint * > gone;
 for( auto it = v_impl_ref.begin() ; it != v_impl_ref.end() ; )
  if( ( it->r != r ) || f( *it ) )
   ++it;
  else {
   gone.insert( it->addr );
   v_impl_in[ r ][ it->slot ] = 0;
   it = v_impl_ref.erase( it );
   }
 drop_implied( gone , issueMod );

 }  // end( HQPBlock::edit_implied )

/*--------------------------------------------------------------------------*/

void HQPBlock::drop_implied( const std::set< const FRowConstraint * > & gone ,
                             ModParam issueMod )
{
 if( gone.empty() )
  return;
 // remove_dynamic_constraints() wants them in the order of the list
 std::vector< std::list< FRowConstraint >::iterator > rmvd;
 for( auto it = v_impl.begin() ; it != v_impl.end() ; ++it )
  if( gone.count( &( *it ) ) )
   rmvd.push_back( it );
 remove_dynamic_constraints( v_impl , rmvd , issueMod );

 }  // end( HQPBlock::drop_implied )

/*--------------------------------------------------------------------------*/

void HQPBlock::sync_implied( void )
{
 if( v_impl_ref.size() == v_impl.size() )
  return;

 std::set< const FRowConstraint * > there;
 for( const auto & r : v_impl )
  there.insert( & r );
 v_impl_ref.erase( std::remove_if( v_impl_ref.begin() , v_impl_ref.end() ,
                                   [ & ]( const ImplRef & ir ) {
                                    if( there.count( ir.addr ) )
                                     return( false );
                                    v_impl_in[ ir.r ][ ir.slot ] = 0;
                                    return( true );
                                    } ) , v_impl_ref.end() );

 }  // end( HQPBlock::sync_implied )

/*--------------------------------------------------------------------------*/

void HQPBlock::set_hard_bounds( ModParam issueMod )
{
 Vec_double lb( f_n , -Inf< double >() ) , ub( f_n , Inf< double >() );
 for( Index h = 0 ; h < f_hard.d.size() ; ++h ) {
  v_is_bound[ h ] = ( f_hard.C.row( h ).nonZeros() == 1 );
  if( ! v_is_bound[ h ] )
   continue;
  SparseMatrix::InnerIterator it( f_hard.C , h );
  const double c = it.value();
  if( c == 0 ) {  // an explicit zero: a row like any other
   v_is_bound[ h ] = false;
   continue;
   }
  const Index j = it.col();
  const double r = f_hard.d[ h ] / c;
  if( c > 0 )
   ub[ j ] = std::min( ub[ j ] , r );
  else
   lb[ j ] = std::max( lb[ j ] , r );
  }

 for( Index j = 0 ; j < f_n ; ++j ) {
  auto & bx = v_hbox[ j ];
  if( bx.get_lhs() != lb[ j ] )
   bx.set_lhs( lb[ j ] , issueMod );
  if( bx.get_rhs() != ub[ j ] )
   bx.set_rhs( ub[ j ] , issueMod );
  }

 }  // end( HQPBlock::set_hard_bounds )

/*--------------------------------------------------------------------------*/
/*------------------------ End File HQPBlock.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
