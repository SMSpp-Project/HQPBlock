/*--------------------------------------------------------------------------*/
/*--------------------------- File StageEQP.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the StageEQP class, an equality-constrained
 * linear-quadratic problem over N stages, and of piecewise_min().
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

#include <algorithm>

#include <cstring>

#include <functional>

#include <limits>

#include <stdexcept>

#include <string>

#include <utility>

#include "StageEQP.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Mat = StageEQP::Mat;
using Vec = StageEQP::Vec;

/*--------------------------------------------------------------------------*/
/*--------------------------- LOCAL FUNCTIONS ------------------------------*/
/*--------------------------------------------------------------------------*/

namespace
{

using Index = Block::Index;

// the rank-revealing decomposition M = U_1 L V_1^T of an m x n matrix, U
// and V orthogonal, the rank being the number of singular values above
// tol times the largest of the largest one and scale (the size of the
// matrices M comes from); L = diag( s ) (kind 0) from the singular value
// decomposition, or triangular (kind 1 upper, 2 lower) from the QR
// factorization with column pivoting when it proves the same rank

struct RankRevealed
{
 Mat U , V;
 Vec s;
 Mat L;
 Index rank = 0;
 char kind = 0;
 };

// the tolerance of the rank decisions of an m x n matrix

double rank_tol( double tol , Index m , Index n )
{
 return( std::max( tol , std::numeric_limits< double >::epsilon() *
			 double( std::max( m , n ) ) ) );
 }

RankRevealed rank_svd( const Mat & M , double tol , double scale )
{
 RankRevealed d;
 const Index m = M.rows() , n = M.cols();
 Eigen::JacobiSVD< Mat > svd( M , Eigen::ComputeFullU | Eigen::ComputeFullV );
 d.U = svd.matrixU();
 d.V = svd.matrixV();
 const Vec & s = svd.singularValues();
 const double ref = rank_tol( tol , m , n ) * std::max( s( 0 ) , scale );
 if( s( 0 ) > 0 )
  while( ( d.rank < s.size() ) && ( s( d.rank ) > ref ) )
   ++d.rank;
 d.s = s.head( d.rank );
 return( d );
 }

// M Pi = Q R: the rank r is that of the diagonal of R above t max( |R_11| ,
// scale ), which is the rank of the singular values if sigma_{r+1} <=
// || R_22 ||_F is below it and sigma_r >= 1 / || R_11^{-1} ||_F above t
// max( || M ||_F , scale ), since |R_11| <= sigma_1 <= || M ||_F; false if
// it is not proven; V and L only if want_v

bool rank_qr( const Mat & M , double tol , double scale , bool want_v ,
	      RankRevealed & d )
{
 const Index m = M.rows() , n = M.cols() , mn = std::min( m , n );
 Eigen::ColPivHouseholderQR< Mat > qr( M );
 const Mat & F = qr.matrixQR();
 const double t = rank_tol( tol , m , n );
 const double lo = t * std::max( std::abs( F( 0 , 0 ) ) , scale );
 const double hi = t * std::max( M.norm() , scale );
 Index r = 0;
 while( ( r < mn ) && ( std::abs( F( r , r ) ) > lo ) )
  ++r;

 double tail = 0;
 for( Index i = r ; i < mn ; ++i )
  for( Index j = i ; j < n ; ++j )
   tail += F( i , j ) * F( i , j );
 if( std::sqrt( tail ) > lo )
  return( false );
 if( r ) {
  const Mat Ri = F.topLeftCorner( r , r ).triangularView< Eigen::Upper >()
		  .solve( Mat::Identity( r , r ) );
  if( ! ( 1 / Ri.norm() > hi ) )
   return( false );
  }

 d.rank = r;
 d.U = qr.householderQ();
 if( ! want_v )
  return( true );
 const Mat Pi = qr.colsPermutation().toDenseMatrix().cast< double >();
 if( r == n ) {
  d.V = Pi;
  d.L = F.topLeftCorner( r , r ).triangularView< Eigen::Upper >();
  d.kind = 1;
  return( true );
  }
 if( ! r ) {
  d.V = Pi;
  d.kind = 1;
  return( true );
  }
 // ( R_11 , R_12 )^T = Z ( S ; 0 ), so that M = U_1 S^T ( Pi Z_1 )^T
 Mat Xt = Mat::Zero( n , r );
 for( Index i = 0 ; i < r ; ++i )
  for( Index j = i ; j < n ; ++j )
   Xt( j , i ) = F( i , j );
 Eigen::HouseholderQR< Mat > hz( Xt );
 const Mat Z = hz.householderQ();
 d.V = Pi * Z;
 d.L = hz.matrixQR().topRows( r ).triangularView< Eigen::Upper >()
	 .transpose();
 d.kind = 2;
 return( true );
 }

// the decomposition of M, by QR if use_qr and it proves the rank, by the
// singular value decomposition otherwise; counts them

RankRevealed rank_reveal( const Mat & M , double tol , double scale ,
			  bool use_qr , bool want_v , Index & n_qr ,
			  Index & n_svd )
{
 const Index m = M.rows() , n = M.cols();
 if( ( ! m ) || ( ! n ) ) {
  RankRevealed d;
  d.U = Mat::Identity( m , m );
  d.V = Mat::Identity( n , n );
  return( d );
  }
 if( use_qr ) {
  RankRevealed d;
  ++n_qr;
  if( rank_qr( M , tol , scale , want_v , d ) )
   return( d );
  }
 ++n_svd;
 return( rank_svd( M , tol , scale ) );
 }

/*--------------------------------------------------------------------------*/
// the solution X of Z X = Y, Z symmetric positive semidefinite: by Cholesky
// if positive definite, the one of minimum norm otherwise

Mat psd_solve( const Mat & Z , const Mat & Y )
{
 Eigen::LLT< Mat > llt( Z );
 if( llt.info() == Eigen::Success )
  return( llt.solve( Y ) );
 Eigen::CompleteOrthogonalDecomposition< Mat > cod( Z );
 return( cod.solve( Y ) );
 }

/*--------------------------------------------------------------------------*/
// a and b are the same, bit by bit

bool same_bits( double a , double b )
{
 return( ! std::memcmp( &a , &b , sizeof( double ) ) );
 }

/*--------------------------------------------------------------------------*/
// D becomes the block of M of the rows ri and the columns ci; true if it
// has changed, bit by bit

bool put_block( Mat & D , const Mat & M , const std::vector< Index > & ri ,
		const std::vector< Index > & ci )
{
 bool chg = false;
 if( ( std::size_t( D.rows() ) != ri.size() ) ||
     ( std::size_t( D.cols() ) != ci.size() ) ) {
  D.resize( ri.size() , ci.size() );
  chg = true;
  }
 for( Index b = 0 ; b < ci.size() ; ++b )
  for( Index a = 0 ; a < ri.size() ; ++a ) {
   const double v = M( ri[ a ] , ci[ b ] );
   if( chg || ( ! same_bits( D( a , b ) , v ) ) ) {
    D( a , b ) = v;
    chg = true;
    }
   }
 return( chg );
 }

/*--------------------------------------------------------------------------*/
// d becomes the entries ri of v; true if it has changed, bit by bit

bool put_entries( Vec & d , const Vec & v , const std::vector< Index > & ri )
{
 bool chg = false;
 if( std::size_t( d.size() ) != ri.size() ) {
  d.resize( ri.size() );
  chg = true;
  }
 for( Index a = 0 ; a < ri.size() ; ++a )
  if( chg || ( ! same_bits( d( a ) , v( ri[ a ] ) ) ) ) {
   d( a ) = v( ri[ a ] );
   chg = true;
   }
 return( chg );
 }

/*--------------------------------------------------------------------------*/
// D, a matrix whose storage only grows, becomes the block of M of the rows
// ri and the columns *ci, or the entries ri of M if ci is nullptr; true if
// it has changed, bit by bit

template< class Buf , class Dense >
bool put_rows( Buf & D , const Dense & M , const std::vector< Index > & ri ,
	       const std::vector< Index > * ci )
{
 const Index nc = ci ? ci->size() : 1;
 bool chg = ( std::size_t( D.rows() ) != ri.size() ) || ( D.cols() != nc );
 auto Dm = D.set( ri.size() , nc );
 for( Index b = 0 ; b < nc ; ++b )
  for( Index a = 0 ; a < ri.size() ; ++a ) {
   const double v = ci ? M( ri[ a ] , ( *ci )[ b ] ) : M( ri[ a ] );
   if( chg || ( ! same_bits( Dm( a , b ) , v ) ) ) {
    Dm( a , b ) = v;
    chg = true;
    }
   }
 return( chg );
 }

}  // end( unnamed namespace )

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

double SMSpp_di_unipi_it::piecewise_min( double a , double b ,
					 const std::vector< double > & w ,
					 const std::vector< double > & rho ,
					 const std::vector< double > & sigma ,
					 double T )
{
 if( ! ( T > 0 ) )
  return( T );
 const Index l = rho.size();

 // the derivative alpha + beta t on ( ta , tb ) from all the terms positive
 // at the midpoint, and whether it is nonnegative at tb
 auto exact = [ & ]( double ta , double tb , double & alpha ,
		     double & beta ) {
  const double tm = ( ta + tb ) / 2;
  alpha = b;
  beta = a;
  for( Index i = 0 ; i < l ; ++i )
   if( rho[ i ] + sigma[ i ] * tm > 0 ) {
    alpha += w[ i ] * rho[ i ] * sigma[ i ];
    beta += w[ i ] * sigma[ i ] * sigma[ i ];
    }
  return( alpha + beta * tb >= 0 );
  };
 auto argmin = []( double ta , double tb , double alpha , double beta ) {
  if( alpha + beta * ta >= 0 )
   return( ta );
  return( std::clamp( -alpha / beta , ta , tb ) );
  };

 // the terms positive right after 0, and the heap of the breakpoints
 using Bp = std::pair< double , Index >;
 std::vector< Bp > bp;
 double alpha = b , beta = a;
 for( Index i = 0 ; i < l ; ++i ) {
  if( ( rho[ i ] > 0 ) || ( ( rho[ i ] == 0 ) && ( sigma[ i ] > 0 ) ) ) {
   alpha += w[ i ] * rho[ i ] * sigma[ i ];
   beta += w[ i ] * sigma[ i ] * sigma[ i ];
   }
  if( sigma[ i ] != 0 ) {
   const double t = -rho[ i ] / sigma[ i ];
   if( ( t > 0 ) && ( t < T ) )
    bp.emplace_back( t , i );
   }
  }
 std::make_heap( bp.begin() , bp.end() , std::greater< Bp >() );

 // the end of the segment starting at ta, after the terms that change sign
 // at ta have entered or left the sums
 auto next_end = [ & ]( double ta ) {
  while( ( ! bp.empty() ) && ( bp.front().first <= ta ) ) {
   const Index i = bp.front().second;
   std::pop_heap( bp.begin() , bp.end() , std::greater< Bp >() );
   bp.pop_back();
   const double da = w[ i ] * rho[ i ] * sigma[ i ];
   const double db = w[ i ] * sigma[ i ] * sigma[ i ];
   if( sigma[ i ] > 0 ) {
    alpha += da;
    beta += db;
    }
   else {
    alpha -= da;
    beta -= db;
    }
   }
  return( bp.empty() ? T : bp.front().first );
  };

 // the first segment where the running sums say that the derivative
 // becomes nonnegative, or the last one
 std::vector< double > ends{ 0 };
 for( ; ; ) {
  const double tb = next_end( ends.back() );
  ends.push_back( tb );
  if( ( alpha + beta * tb >= 0 ) || ( tb >= T ) )
   break;
  }

 // confirmed by the sums computed anew, going back while the previous
 // segment has the derivative nonnegative as well
 Index j = ends.size() - 2;
 double al , be;
 if( exact( ends[ j ] , ends[ j + 1 ] , al , be ) ) {
  while( j > 0 ) {
   double al2 , be2;
   if( ! exact( ends[ j - 1 ] , ends[ j ] , al2 , be2 ) )
    break;
   --j;
   al = al2;
   be = be2;
   }
  return( argmin( ends[ j ] , ends[ j + 1 ] , al , be ) );
  }

 // not confirmed: forward, with the sums computed anew on each segment
 for( double ta = ends.back() ; ta < T ; ) {
  const double tb = next_end( ta );
  if( exact( ta , tb , al , be ) )
   return( argmin( ta , tb , al , be ) );
  ta = tb;
  }
 return( T );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ StageEQP ----------------------------------*/
/*--------------------------------------------------------------------------*/

void StageEQP::resize( Index N )
{
 A.assign( N , Mat() );
 B.assign( N , Mat() );
 c.assign( N , Vec() );
 S.assign( N , Mat() );
 R.assign( N , Mat() );
 r.assign( N , Vec() );
 Q.assign( N + 1 , Mat() );
 q.assign( N + 1 , Vec() );
 G.assign( N + 1 , Mat() );
 H.assign( N + 1 , Mat() );
 g.assign( N + 1 , Vec() );
 v_dirty.assign( N + 1 , 1 );
 v_st.clear();
 f_split_ok = false;
 }

/*--------------------------------------------------------------------------*/

double StageEQP::solve( double tol )
{
 // the split recursion, if asked and if the data are separable
 if( ( f_nd > 1 ) && ( f_joint < num_stages() ) ) {
  steps = n_qr = n_svd = 0;
  double incons = 0;
  if( solve_split( tol , incons ) ) {
   last_split = true;
   return( incons );
   }
  v_st.clear();
  }
 last_split = false;
 f_split_ok = false;
 return( solve_stacked( tol ) );
 }

/*--------------------------------------------------------------------------*/

double StageEQP::solve_stacked( double tol )
{
 const Index N = num_stages();
 steps = n_qr = n_svd = 0;

 // the stages from top down to 0 are computed anew, all if not
 // incremental or if the tolerance or the decomposition has changed
 Index top = Inf< Index >();
 if( ( ! incremental ) || ( v_st.size() != N + 2 ) ||
     ( v_dirty.size() != N + 1 ) || ( tol != f_tol ) || ( use_qr != f_qr ) ) {
  v_st.assign( N + 2 , Stage() );
  top = N;
  }
 else
  for( Index k = N + 1 ; k-- > 0 ; )
   if( v_dirty[ k ] ) {
    top = k;
    break;
    }
 v_dirty.assign( N + 1 , 0 );
 f_tol = tol;
 f_qr = use_qr;

 auto totals = [ & ]() {
  double incons = 0;
  dropped = to_go = 0;
  for( const auto & st : v_st ) {
   incons = std::max( incons , st.incons );
   dropped += st.dropped;
   to_go += st.to_go;
   }
  return( incons );
  };
 if( top == Inf< Index >() )  // nothing has changed
  return( totals() );

 // one step of the recursion: the stage with the given blocks, the rows
 // C_x x + C_u u = e, and the cost-to-go and the constraint-to-go of the
 // next stage; P, p, Gam and gam of st become those of the stage
 auto step = [ & ]( Stage & st , const Mat & Qxx , const Mat & Quu ,
		    const Mat & Qux , const Vec & qx , const Vec & qu ,
		    const Mat & Cx , const Mat & Cu , const Vec & e ) {
  ++steps;
  st.incons = 0;
  const Index m = Cu.rows() , nu = Cu.cols();
  // the rows that are 0 on u, or 0 altogether, are so relative to the
  // whole of them
  double scale = 0;
  if( Cx.size() )
   scale = Cx.lpNorm< Eigen::Infinity >();
  if( Cu.size() )
   scale = std::max( scale , Cu.lpNorm< Eigen::Infinity >() );
  auto d = rank_reveal( Cu , tol , scale , use_qr , true , n_qr , n_svd );
  const Index rk = d.rank;
  const auto U1 = d.U.leftCols( rk );
  const auto U2 = d.U.rightCols( m - rk );
  const auto V1 = d.V.leftCols( rk );
  const auto V2 = d.V.rightCols( nu - rk );

  // u = Kc x + kc + V2 zeta, with L^{-1} = Sigma_1^{-1} or triangular
  Mat Kc;
  Vec kc;
  if( ! d.kind ) {
   const Vec sinv = d.s.cwiseInverse();
   Kc = -V1 * ( sinv.asDiagonal() * ( U1.transpose() * Cx ) );
   kc = V1 * ( sinv.asDiagonal() * ( U1.transpose() * e ) );
   }
  else {
   Mat W( rk , Cx.cols() + 1 );
   W.leftCols( Cx.cols() ) = U1.transpose() * Cx;
   W.col( Cx.cols() ) = U1.transpose() * e;
   if( rk && ( d.kind == 1 ) )
    d.L.triangularView< Eigen::Upper >().solveInPlace( W );
   else if( rk )
    d.L.triangularView< Eigen::Lower >().solveInPlace( W );
   Kc = -V1 * W.leftCols( Cx.cols() );
   kc = V1 * W.col( Cx.cols() );
   }

  // the rows not involving u, reduced to independent ones
  const Mat M2 = U2.transpose() * Cx;
  const Vec e2 = U2.transpose() * e;
  auto d2 = rank_reveal( M2 , tol , scale , use_qr , false , n_qr , n_svd );
  const Index r2 = d2.rank , m2 = M2.rows();
  st.T = d2.U.leftCols( r2 ).transpose();
  st.Gam = st.T * M2;
  st.gam = st.T * e2;
  if( r2 < m2 )
   st.incons =
     ( d2.U.rightCols( m2 - r2 ).transpose() * e2 ).cwiseAbs().maxCoeff();
  st.dropped = m2 - r2;
  st.to_go = r2;

  // minimization over zeta
  if( nu > rk ) {
   const Mat Z = V2.transpose() * Quu * V2;
   Mat Y( nu - rk , Kc.cols() + 1 );
   Y.leftCols( Kc.cols() ) = V2.transpose() * ( Quu * Kc + Qux );
   Y.col( Kc.cols() ) = V2.transpose() * ( Quu * kc + qu );
   const Mat X = psd_solve( Z , Y );
   st.K = Kc - V2 * X.leftCols( Kc.cols() );
   st.k = kc - V2 * X.col( Kc.cols() );
   }
  else {
   st.K = std::move( Kc );
   st.k = std::move( kc );
   }

  const Mat QuuK = Quu * st.K;
  st.P = Qxx + st.K.transpose() * QuuK + st.K.transpose() * Qux +
	 Qux.transpose() * st.K;
  st.P = ( st.P + st.P.transpose() ) / 2;
  st.p = qx + st.K.transpose() * ( Quu * st.k ) + st.K.transpose() * qu +
	 Qux.transpose() * st.k;

  st.Quu = Quu;
  st.Qux = Qux;
  st.qu = qu;
  st.U = std::move( d.U );
  st.V = std::move( d.V );
  st.sigma = std::move( d.s );
  st.L = std::move( d.L );
  st.rk = rk;
  st.lkind = d.kind;
  };

 // stage N: no input
 if( top == N ) {
  const Index nx = Q[ N ].rows();
  v_st[ N ].m = G[ N ].rows();
  step( v_st[ N ] , Q[ N ] , Mat( 0 , 0 ) , Mat( 0 , nx ) , q[ N ] , Vec( 0 ) ,
	G[ N ] ,
	Mat( G[ N ].rows() , 0 ) , g[ N ] );
  }

 for( Index k = std::min( top + 1 , N ) ; k-- > 0 ; ) {
  const Stage & nx = v_st[ k + 1 ];
  const Mat & P = nx.P , & Gam = nx.Gam;
  const Vec & p = nx.p , & gam = nx.gam;
  const Vec pb = p + P * c[ k ];
  const Mat PA = P * A[ k ] , PB = P * B[ k ];
  const Mat Qxx = Q[ k ] + A[ k ].transpose() * PA;
  const Mat Quu = R[ k ] + B[ k ].transpose() * PB;
  const Mat Qux = S[ k ] + B[ k ].transpose() * PA;
  const Vec qx = q[ k ] + A[ k ].transpose() * pb;
  const Vec qu = r[ k ] + B[ k ].transpose() * pb;

  const Index mk = G[ k ].rows() , rg = Gam.rows();
  Mat Cx( mk + rg , A[ k ].cols() ) , Cu( mk + rg , B[ k ].cols() );
  Vec e( mk + rg );
  Cx.topRows( mk ) = G[ k ];
  Cu.topRows( mk ) = H[ k ];
  e.head( mk ) = g[ k ];
  if( rg ) {
   Cx.bottomRows( rg ) = Gam * A[ k ];
   Cu.bottomRows( rg ) = Gam * B[ k ];
   e.tail( rg ) = gam - Gam * c[ k ];
   }
  v_st[ k ].m = mk;
  step( v_st[ k ] , Qxx , Quu , Qux , qx , qu , Cx , Cu , e );
  }

 // x_0 minimizes the cost-to-go on the constraint-to-go
 {
  const Mat P0 = v_st[ 0 ].P , G0 = v_st[ 0 ].Gam;
  const Vec p0 = v_st[ 0 ].p , g0 = v_st[ 0 ].gam;
  v_st[ N + 1 ].m = 0;
  step( v_st[ N + 1 ] , Mat( 0 , 0 ) , P0 , Mat( P0.rows() , 0 ) , Vec( 0 ) ,
	p0 ,
	Mat( G0.rows() , 0 ) , G0 , g0 );
  }

 // the multipliers pi of the rows C_x x + C_u u = e of a stage
 auto mult = []( const Stage & st , const Vec & xk , const Vec & uk ,
		 const Vec & nu ) {
  const Index rk = st.rk , m = st.U.rows();
  Vec pi = st.U.rightCols( m - rk ) * ( st.T.transpose() * nu );
  if( rk ) {
   const Vec gu = st.Quu * uk + st.Qux * xk + st.qu;
   if( ! st.lkind )
    pi -=
      st.U.leftCols( rk ) *
      ( ( st.V.leftCols( rk ).transpose() * gu ).cwiseQuotient( st.sigma ) );
   else {
    Vec w = st.V.leftCols( rk ).transpose() * gu;
    if( st.lkind == 1 )
     st.L.triangularView< Eigen::Upper >().transpose().solveInPlace( w );
    else
     st.L.triangularView< Eigen::Lower >().transpose().solveInPlace( w );
    pi -= st.U.leftCols( rk ) * w;
    }
   }
  return( pi );
  };

 // the forward sweep
 x.assign( N + 1 , Vec() );
 u.assign( N , Vec() );
 mu.assign( N + 1 , Vec() );
 x[ 0 ] = v_st[ N + 1 ].k;
 Vec nu = mult( v_st[ N + 1 ] , Vec( 0 ) , x[ 0 ] , Vec( 0 ) );
 for( Index k = 0 ; k < N ; ++k ) {
  const Stage & st = v_st[ k ];
  u[ k ] = st.K * x[ k ] + st.k;
  x[ k + 1 ] = A[ k ] * x[ k ] + B[ k ] * u[ k ] + c[ k ];
  const Vec pi = mult( st , x[ k ] , u[ k ] , nu );
  mu[ k ] = pi.head( st.m );
  nu = pi.tail( pi.size() - st.m );
  }
 mu[ N ] = mult( v_st[ N ] , x[ N ] , Vec( 0 ) , nu );

 return( totals() );

 }  // end( StageEQP::solve_stacked )

/*--------------------------------------------------------------------------*/
/*------------------------- THE SPLIT RECURSION ----------------------------*/
/*--------------------------------------------------------------------------*/

void StageEQP::set_split( Index joint ,
			  std::vector< std::vector< Index > > gx ,
			  std::vector< std::vector< Index > > gu )
{
 if( ( joint == f_joint ) && ( gx == v_gx ) && ( gu == v_gu ) )
  return;

 // the number of groups, and of those that have some component
 std::vector< char > has;
 for( const auto * gv : { &gx , &gu } )
  for( const auto & v : *gv )
   for( auto b : v ) {
    if( b >= has.size() )
     has.resize( b + 1 , 0 );
    has[ b ] = 1;
    }
 f_joint = joint;
 f_ng = has.size();
 f_nd = std::count( has.begin() , has.end() , 1 );
 v_gx = std::move( gx );
 v_gu = std::move( gu );
 f_split_ok = false;
 }

/*--------------------------------------------------------------------------*/

void StageEQP::set_row_bounds( std::vector< Index > rows ,
			       std::vector< std::vector< Index > > grows )
{
 if( ( rows == v_rb ) && ( grows == v_grb ) )
  return;
 v_rb = std::move( rows );
 v_grb = std::move( grows );
 f_reserved = false;
 }

/*--------------------------------------------------------------------------*/

void StageEQP::clear_split( void )
{
 f_joint = f_ng = f_nd = 0;
 v_gx.clear();
 v_gu.clear();
 v_ch.clear();
 v_jst.clear();
 v_rb.clear();
 v_grb.clear();
 v_mu_spare.clear();
 f_split_ok = false;
 f_reserved = false;
 }

/*--------------------------------------------------------------------------*/

Eigen::Map< StageEQP::Mat > StageEQP::work( int i , Index rows , Index cols )
{
 if( v_work.size() < std::size_t( kLast ) )
  v_work.resize( kLast );
 return( v_work[ i ].set( rows , cols ) );
 }

/*--------------------------------------------------------------------------*/

void StageEQP::split_reserve( void )
{
 const Index N = num_stages() , J = f_joint , n = N - J;
 auto rb = [ & ]( Index k ) {
  return( std::max( k < v_rb.size() ? v_rb[ k ] : Index( 0 ) ,
		    Index( G[ k ].rows() ) ) );
  };
 auto grb = [ & ]( Index k , Index b , Index now ) {
  return( std::max( ( k < v_grb.size() ) && ( b < v_grb[ k ].size() ) ?
		    v_grb[ k ][ b ] : Index( 0 ) , now ) );
  };

 // the storage of a step on mr rows, nu inputs, nx states and nx1 next
 // ones, and the largest of them
 Index mm = 0 , mi = 0 , mx = 0;
 auto stage = [ & ]( SplitStage & st , Index mr , Index nu , Index nx ,
		     Index nx1 ) {
  st.U.reserve( mr * mr );
  st.sigma.reserve( std::min( mr , nu ) );
  st.L.reserve( nu * nu );
  st.T.reserve( nx * mr );
  st.Gam.reserve( nx * nx );
  st.gam.reserve( nx );
  mm = std::max( mm , mr );
  mi = std::max( mi , nu );
  mx = std::max( { mx , nx , nx1 } );
  };

 // the chains: the rows of a stage of a group are within its bound, and
 // the constraint-to-go of the next stage has at most its states as rows
 for( Index b = 0 ; b < f_ng ; ++b ) {
  auto & ch = v_ch[ b ];
  for( Index j = 0 ; j <= n ; ++j ) {
   const Index k = J + j , nx = ch.ix[ j ].size();
   const Index nu = j < n ? ch.iu[ j ].size() : 0;
   const Index nx1 = j < n ? ch.ix[ j + 1 ].size() : 0;
   const Index r = grb( k , b , ch.ir[ j ].size() );
   ch.ir[ j ].reserve( r );
   ch.G[ j ].reserve( r * nx );
   ch.H[ j ].reserve( r * nu );
   ch.g[ j ].reserve( r );
   ch.mu[ j ].reserve( r );
   stage( ch.st[ j ] , r + nx1 , nu , nx , nx1 );
   }
  const Index n0 = ch.ix[ 0 ].size();
  if( ! J )
   stage( ch.st[ n + 1 ] , n0 , n0 , 0 , 0 );
  v_nu[ b ].reserve( n0 );
  }

 // the joint stages, J and x_0
 if( J ) {
  for( Index k = 0 ; k < J ; ++k )
   stage( v_jst[ k ] , rb( k ) + Q[ k + 1 ].rows() , R[ k ].rows() ,
	  Q[ k ].rows() , Q[ k + 1 ].rows() );
  const Index nI = Q[ J ].rows() , n0 = Q[ 0 ].rows();
  v_jst[ J ].Gam.reserve( nI * nI );
  v_jst[ J ].gam.reserve( nI );
  stage( v_jst[ J + 1 ] , n0 , n0 , 0 , 0 );
  }

 // the work matrices, for the largest step [see split_step()]
 const Index a = std::max( mi , mx ) , mw = std::max( mm , a );
 if( v_work.size() < std::size_t( kLast ) )
  v_work.resize( kLast );
 const std::pair< int , Index > ws[] = {
  { kAc , mx * ( mx + 1 ) } , { kPAb , mx * ( mx + 1 ) } , { kPB , mx * mi } ,
  { kQx , mx * ( mx + 1 ) } , { kQuu , mi * mi } , { kQq , mi * ( mx + 1 ) } ,
  { kCe , mm * ( mx + 1 ) } , { kCu , mm * a } , { kW , mi * ( mx + 1 ) } ,
  { kKK , mi * ( mx + 1 ) } , { kM2e , mm * ( mx + 1 ) } , { kU2 , mm * mm } ,
  { kGG , mx * ( mx + 1 ) } , { kE2 , mm } , { kH , mi * ( mx + 1 ) } ,
  { kQV , mi * mi } , { kZ , mi * mi } , { kY , mi * ( mx + 1 ) } ,
  { kPP , mx * ( mx + 1 ) } , { kRi , a * a } , { kHw , mw } ,
  { kXt , mi * mi } , { kZq , mi * mi } , { kTn , mm } , { kPi , mm } ,
  { kGu , mi } , { kWv , mi } , { kNu , mm } , { kNu1 , mm } ,
  { kF , mm * a } , { kHc , a } , { kTmp , a } , { kNrmU , a } ,
  { kNrmD , a } , { kHc2 , mi } , { kTf , 48 * 48 } , { kTb , 48 * mw } ,
  { kTb2 , 48 * mw } };
 for( const auto & w : ws )
  v_work[ w.first ].reserve( w.second );
 v_perm.reserve( a );
 v_tr.reserve( a );

 // the vectors that each stage keeps for mu[ k ], of each size up to its
 // bound but that of mu[ k ], which has none
 mu.resize( N + 1 );
 v_mu_spare.resize( N + 1 );
 for( Index k = 0 ; k <= N ; ++k ) {
  auto & sp = v_mu_spare[ k ];
  const Index cap = rb( k );
  sp.resize( cap + 1 );
  for( Index t = 0 ; t <= cap ; ++t ) {
   const Index want = ( t == Index( mu[ k ].size() ) ) ? 0 : t;
   if( Index( sp[ t ].size() ) != want )
    sp[ t ].resize( want );
   }
  }
 }

/*--------------------------------------------------------------------------*/

void StageEQP::mu_resize( Index k , Index m )
{
 const Index s = mu[ k ].size();
 if( s == m )
  return;
 if( k < v_mu_spare.size() ) {
  auto & sp = v_mu_spare[ k ];
  if( ( m < sp.size() ) && ( Index( sp[ m ].size() ) == m ) ) {
   std::swap( mu[ k ] , sp[ m ] );
   if( ( s < sp.size() ) && ( ! sp[ s ].size() ) )
    std::swap( sp[ m ] , sp[ s ] );
   else
    sp[ m ] = Vec();
   return;
   }
  }
 mu[ k ].resize( m );
 }

/*--------------------------------------------------------------------------*/
// as Eigen::internal::apply_block_householder_on_the_left(), on the work
// matrices: the same operations, bit by bit

void StageEQP::split_block_left( Eigen::Ref< Mat > mat ,
				 const Eigen::Ref< const Mat > & V ,
				 const Eigen::Ref< const Vec > & hc ,
				 bool forward )
{
 using RMat =
   Eigen::Matrix< double , Eigen::Dynamic , Eigen::Dynamic , Eigen::RowMajor >;
 const Index nb = V.cols() , nc = mat.cols();
 Eigen::Map< RMat > T( work( kTf , nb , nb ).data() , nb , nb );
 Eigen::internal::make_block_householder_triangular_factor( T , V , hc );
 const Eigen::TriangularView< const Eigen::Ref< const Mat > ,
			      Eigen::UnitLower > Vt( V );
 auto tmp = work( kTb , nb , nc );
 tmp.noalias() = Vt.adjoint() * mat;
 auto tmp2 = work( kTb2 , nb , nc );
 if( forward )
  tmp2.noalias() = T.triangularView< Eigen::Upper >() * tmp;
 else
  tmp2.noalias() = T.triangularView< Eigen::Upper >().adjoint() * tmp;
 mat.noalias() -= Vt * tmp2;
 }

/*--------------------------------------------------------------------------*/
// as Eigen::HouseholderSequence::evalTo(), by blocks of the reflectors as
// applyThisOnTheLeft() if they are more than 48

void StageEQP::split_house_q( Eigen::Ref< Mat > U ,
			      const Eigen::Ref< const Mat > & F ,
			      const Eigen::Ref< const Vec > & hc )
{
 const Index len = hc.size() , m = F.rows();
 auto hw = work( kHw , m , 1 );
 if( len <= 48 ) {
  Eigen::HouseholderSequence< Eigen::Ref< const Mat > ,
			      Eigen::Ref< const Vec > > hs( F , hc );
  hs.evalTo( U , hw );
  return;
  }
 U.setIdentity( m , m );
 const Index bsz = len < 96 ? ( len + 1 ) / 2 : 48;
 for( Index i = 0 ; i < len ; i += bsz ) {
  const Index end = len - i , k = end > bsz ? end - bsz : 0;
  split_block_left( U.block( k , k , m - k , m - k ) ,
		    F.block( k , k , m - k , end - k ) ,
		    hc.segment( k , end - k ) , true );
  }
 }

/*--------------------------------------------------------------------------*/

Block::Index StageEQP::split_reveal( const Eigen::Ref< const Mat > & M ,
				     double tol , double scale ,
				     Eigen::Ref< Mat > U , SplitStage * st )
{
 const Index m = M.rows() , n = M.cols();
 if( st ) {
  st->lkind = 0;
  st->sigma.set( 0 , 1 );
  }
 if( ( ! m ) || ( ! n ) ) {
  U.setIdentity();
  if( st )
   st->V.setIdentity( n , n );
  return( 0 );
  }

 // as rank_qr(), on the QR factorization with column pivoting done as
 // Eigen::ColPivHouseholderQR::computeInPlace(), in the work matrices
 if( use_qr ) {
  ++n_qr;
  const Index mn = std::min( m , n );
  auto F = work( kF , m , n );
  F = M;
  Eigen::Map< Vec > hc( work( kHc , mn , 1 ).data() , mn );
  Eigen::Map< Eigen::RowVectorXd > nu( work( kNrmU , 1 , n ).data() , n );
  Eigen::Map< Eigen::RowVectorXd > nd( work( kNrmD , 1 , n ).data() , n );
  double * const tmp = work( kTmp , n , 1 ).data();
  v_tr.resize( n );
  for( Index k = 0 ; k < n ; ++k ) {
   nd( k ) = F.col( k ).norm();
   nu( k ) = nd( k );
   }
  const double ndt = std::sqrt( std::numeric_limits< double >::epsilon() );
  for( Index k = 0 ; k < mn ; ++k ) {
   Index big;
   nu.tail( n - k ).maxCoeff( &big );
   big += k;
   v_tr[ k ] = int( big );
   if( k != big ) {
    F.col( k ).swap( F.col( big ) );
    std::swap( nu( k ) , nu( big ) );
    std::swap( nd( k ) , nd( big ) );
    }
   double beta;
   F.col( k ).tail( m - k ).makeHouseholderInPlace( hc( k ) , beta );
   F( k , k ) = beta;
   F.bottomRightCorner( m - k , n - k - 1 )
     .applyHouseholderOnTheLeft( F.col( k ).tail( m - k - 1 ) , hc( k ) ,
				 tmp + k + 1 );
   for( Index j = k + 1 ; j < n ; ++j )
    if( nu( j ) != 0 ) {
     double t = std::abs( F( k , j ) ) / nu( j );
     t = ( 1 + t ) * ( 1 - t );
     t = t < 0 ? 0 : t;
     const double t2 = t * Eigen::numext::abs2( nu( j ) / nd( j ) );
     if( t2 <= ndt ) {
      nd( j ) = F.col( j ).tail( m - k - 1 ).norm();
      nu( j ) = nd( j );
      }
     else
      nu( j ) *= std::sqrt( t );
     }
   }
  v_perm.resize( n );
  for( Index j = 0 ; j < n ; ++j )
   v_perm[ j ] = int( j );
  for( Index k = 0 ; k < mn ; ++k )
   std::swap( v_perm[ k ] , v_perm[ v_tr[ k ] ] );

  const double t = rank_tol( tol , m , n );
  const double lo = t * std::max( std::abs( F( 0 , 0 ) ) , scale );
  const double hi = t * std::max( M.norm() , scale );
  Index r = 0;
  while( ( r < mn ) && ( std::abs( F( r , r ) ) > lo ) )
   ++r;
  double tail = 0;
  for( Index i = r ; i < mn ; ++i )
   for( Index j = i ; j < n ; ++j )
    tail += F( i , j ) * F( i , j );
  bool ok = ! ( std::sqrt( tail ) > lo );
  if( ok && r ) {
   auto Ri = work( kRi , r , r );
   Ri.setIdentity();
   F.topLeftCorner( r , r ).triangularView< Eigen::Upper >()
     .solveInPlace( Ri );
   ok = ( 1 / Ri.norm() > hi );
   }
  if( ok ) {
   split_house_q( U , F , hc );
   if( ! st )
    return( r );
   if( ( r == n ) || ( ! r ) ) {
    st->V.setZero( n , n );
    for( Index j = 0 ; j < n ; ++j )
     st->V( v_perm[ j ] , j ) = 1;
    if( r )
     st->L.set( r , r ) =
       F.topLeftCorner( r , r ).triangularView< Eigen::Upper >();
    st->lkind = 1;
    return( r );
    }
   // ( R_11 , R_12 )^T = Z ( S ; 0 ), so that M = U_1 S^T ( Pi Z_1 )^T,
   // by the QR factorization of Eigen::HouseholderQR::computeInPlace()
   auto Xt = work( kXt , n , r );
   Xt.setZero();
   for( Index i = 0 ; i < r ; ++i )
    for( Index j = i ; j < n ; ++j )
     Xt( j , i ) = F( i , j );
   Eigen::Map< Vec > hz( work( kHc2 , r , 1 ).data() , r );
   double * const tz = work( kTmp , r , 1 ).data();
   const Index bsz = std::min( Index( 48 ) , r );
   for( Index k = 0 ; k < r ; k += bsz ) {
    const Index bs = std::min( r - k , bsz ) , tc = r - k - bs;
    auto A11_21 = Xt.block( k , k , n - k , bs );
    auto hs = hz.segment( k , bs );
    Eigen::internal::householder_qr_inplace_unblocked( A11_21 , hs , tz );
    if( tc )
     split_block_left( Xt.block( k , k + bs , n - k , tc ) , A11_21 , hs ,
		       false );
    }
   auto Zq = work( kZq , n , n );
   split_house_q( Zq , Xt , hz );
   st->V.resize( n , n );
   for( Index i = 0 ; i < n ; ++i )
    st->V.row( v_perm[ i ] ) = Zq.row( i );
   st->L.set( r , r ) = Xt.topRows( r ).triangularView< Eigen::Upper >()
			  .transpose();
   st->lkind = 2;
   return( r );
   }
  }

 // the singular value decomposition, which is rare
 ++n_svd;
 Eigen::JacobiSVD< Mat > svd( M , Eigen::ComputeFullU | Eigen::ComputeFullV );
 U = svd.matrixU();
 const Vec & s = svd.singularValues();
 const double ref = rank_tol( tol , m , n ) * std::max( s( 0 ) , scale );
 Index rank = 0;
 if( s( 0 ) > 0 )
  while( ( rank < s.size() ) && ( s( rank ) > ref ) )
   ++rank;
 if( st ) {
  st->V = svd.matrixV();
  st->sigma.set( rank , 1 ) = s.head( rank );
  }
 return( rank );
 }

/*--------------------------------------------------------------------------*/
// the step of solve_stacked() on the packed data Qx = ( Q_xx , q_x ), Quu,
// Qq = ( Q_ux , q_u ), Ce = ( C_x , e ) and Cu, in the work matrices

void StageEQP::split_step( SplitStage & st ,
			   const Eigen::Ref< const Mat > & Qx ,
			   const Eigen::Ref< const Mat > & Quu ,
			   const Eigen::Ref< const Mat > & Qq ,
			   const Eigen::Ref< const Mat > & Ce ,
			   const Eigen::Ref< const Mat > & Cu , double tol )
{
 ++steps;
 st.incons = 0;
 const Index m = Cu.rows() , nu = Cu.cols() , nx = Ce.cols() - 1;
 double scale = 0;
 if( m && nx )
  scale = Ce.leftCols( nx ).lpNorm< Eigen::Infinity >();
 if( Cu.size() )
  scale = std::max( scale , Cu.lpNorm< Eigen::Infinity >() );
 auto U = st.U.set( m , m );
 const Index rk = split_reveal( Cu , tol , scale , U , &st );
 st.rk = rk;
 const auto U1 = U.leftCols( rk );
 const auto U2 = U.rightCols( m - rk );
 const auto V1 = st.V.leftCols( rk );
 const auto V2 = st.V.rightCols( nu - rk );

 // ( K^c , k^c ) = V_1 L^{-1} U_1^T ( - C_x , e )
 auto W = work( kW , rk , nx + 1 );
 W.noalias() = U1.transpose() * Ce;
 if( rk ) {
  if( ! st.lkind ) {
   const auto sg = st.sigma.vec();
   for( Index i = 0 ; i < rk ; ++i )
    W.row( i ) *= 1 / sg( i );
   }
  else
   if( st.lkind == 1 )
    st.L.map().triangularView< Eigen::Upper >().solveInPlace( W );
   else
    st.L.map().triangularView< Eigen::Lower >().solveInPlace( W );
  }
 auto KK = work( kKK , nu , nx + 1 );
 KK.noalias() = V1 * W;
 KK.leftCols( nx ) *= -1;

 // the rows not involving u, reduced to independent ones
 const Index m2 = m - rk;
 auto M2e = work( kM2e , m2 , nx + 1 );
 M2e.noalias() = U2.transpose() * Ce;
 auto U2d = work( kU2 , m2 , m2 );
 const Index r2 = split_reveal( M2e.leftCols( nx ) , tol , scale , U2d ,
				nullptr );
 auto T = st.T.set( r2 , m2 );
 T = U2d.leftCols( r2 ).transpose();
 auto GG = work( kGG , r2 , nx + 1 );
 GG.noalias() = T * M2e;
 st.Gam.set( r2 , nx ) = GG.leftCols( nx );
 st.gam.set( r2 , 1 ) = GG.col( nx );
 if( r2 < m2 ) {
  auto E2 = work( kE2 , m2 - r2 , 1 );
  E2.noalias() = U2d.rightCols( m2 - r2 ).transpose() * M2e.col( nx );
  st.incons = E2.cwiseAbs().maxCoeff();
  }
 st.dropped = m2 - r2;
 st.to_go = r2;

 // minimization over zeta, with H = Q_uu ( K , k ) + ( Q_ux , q_u ); Z by
 // the Cholesky factorization of Eigen::LLT, done in place
 auto Hq = work( kH , nu , nx + 1 );
 Hq = Qq;
 Hq.noalias() += Quu * KK;
 if( nu > rk ) {
  const Index nz = nu - rk;
  auto QV = work( kQV , nu , nz );
  QV.noalias() = Quu * V2;
  auto Z = work( kZ , nz , nz );
  Z.noalias() = V2.transpose() * QV;
  auto X = work( kY , nz , nx + 1 );
  X.noalias() = V2.transpose() * Hq;
  if( Eigen::internal::llt_inplace< double , Eigen::Lower >::blocked( Z )
      == -1 ) {
   Z.triangularView< Eigen::Lower >().solveInPlace( X );
   Z.transpose().triangularView< Eigen::Upper >().solveInPlace( X );
   }
  else {  // the solution of minimum norm, which is rare
   Z.noalias() = V2.transpose() * QV;
   Eigen::CompleteOrthogonalDecomposition< Mat > cod( Z );
   const Mat Xs = cod.solve( Mat( X ) );
   X = Xs;
   }
  KK.noalias() -= V2 * X;
  Hq = Qq;
  Hq.noalias() += Quu * KK;
  }
 st.K = KK.leftCols( nx );
 st.k = KK.col( nx );

 // ( P , p ) = ( Q_xx , q_x ) + K^T H + Q_ux^T ( K , k )
 auto PP = work( kPP , nx , nx + 1 );
 PP = Qx;
 PP.noalias() += st.K.transpose() * Hq;
 PP.noalias() += Qq.leftCols( nx ).transpose() * KK;
 st.P = ( PP.leftCols( nx ) + PP.leftCols( nx ).transpose() ) / 2;
 st.p = PP.col( nx );

 st.Quu = Quu;
 st.Qux = Qq.leftCols( nx );
 st.qu = Qq.col( nx );
 }

/*--------------------------------------------------------------------------*/
// the stages from top down to 0 of a chain of n stages (its stage n being
// the last one, if last) or of the joint stages (stage n being given)

void StageEQP::split_backward( SplitStage * st , Index n , Index top ,
			       const Mat * A , const Mat * B , const Vec * c ,
			       const Mat * Q , const Vec * q , const Mat * S ,
			       const Mat * R , const Vec * r , const Mat * G ,
			       const Mat * H , const Vec * g , const Buf * Gb ,
			       const Buf * Hb , const Buf * gb , bool last ,
			       double tol )
{
 // the rows of stage k, in the chain or in the data
 auto Gk = [ & ]( Index k ) {
  return( Gb ? Gb[ k ].map() :
	       Eigen::Map< const Mat >( G[ k ].data() , G[ k ].rows() ,
					G[ k ].cols() ) );
  };
 auto Hk = [ & ]( Index k ) {
  return( Hb ? Hb[ k ].map() :
	       Eigen::Map< const Mat >( H[ k ].data() , H[ k ].rows() ,
					H[ k ].cols() ) );
  };
 auto gk = [ & ]( Index k ) {
  return( gb ? gb[ k ].vec() :
	       Eigen::Map< const Vec >( g[ k ].data() , g[ k ].size() ) );
  };

 if( last && ( top == n ) ) {
  const Index nx = Q[ n ].rows() , m = Gk( n ).rows();
  auto Qx = work( kQx , nx , nx + 1 );
  Qx.leftCols( nx ) = Q[ n ];
  Qx.col( nx ) = q[ n ];
  auto Ce = work( kCe , m , nx + 1 );
  Ce.leftCols( nx ) = Gk( n );
  Ce.col( nx ) = gk( n );
  st[ n ].m = m;
  split_step( st[ n ] , Qx , work( kQuu , 0 , 0 ) , work( kQq , 0 , nx + 1 ) ,
	      Ce , work( kCu , m , 0 ) , tol );
  }

 for( Index k = std::min( top + 1 , n ) ; k-- > 0 ; ) {
  const SplitStage & nxt = st[ k + 1 ];
  const Index n0 = A[ k ].cols() , n1 = A[ k ].rows() , nu = B[ k ].cols();
  const Index mk = Gk( k ).rows() , rg = nxt.Gam.rows();
  // ( A , c ), and P ( A , c ) + ( 0 , p )
  auto Ac = work( kAc , n1 , n0 + 1 );
  Ac.leftCols( n0 ) = A[ k ];
  Ac.col( n0 ) = c[ k ];
  auto PAb = work( kPAb , n1 , n0 + 1 );
  PAb.noalias() = nxt.P * Ac;
  PAb.col( n0 ) += nxt.p;
  auto PB = work( kPB , n1 , nu );
  PB.noalias() = nxt.P * B[ k ];

  auto Qx = work( kQx , n0 , n0 + 1 );
  Qx.leftCols( n0 ) = Q[ k ];
  Qx.col( n0 ) = q[ k ];
  Qx.noalias() += A[ k ].transpose() * PAb;
  auto Quu = work( kQuu , nu , nu );
  Quu = R[ k ];
  Quu.noalias() += B[ k ].transpose() * PB;
  auto Qq = work( kQq , nu , n0 + 1 );
  Qq.leftCols( n0 ) = S[ k ];
  Qq.col( n0 ) = r[ k ];
  Qq.noalias() += B[ k ].transpose() * PAb;

  auto Ce = work( kCe , mk + rg , n0 + 1 );
  auto Cu = work( kCu , mk + rg , nu );
  Ce.topLeftCorner( mk , n0 ) = Gk( k );
  Ce.col( n0 ).head( mk ) = gk( k );
  Cu.topRows( mk ) = Hk( k );
  if( rg ) {
   Ce.bottomRows( rg ).noalias() = nxt.Gam.map() * Ac;
   Ce.col( n0 ).tail( rg ) = nxt.gam.vec() - Ce.col( n0 ).tail( rg );
   Cu.bottomRows( rg ).noalias() = nxt.Gam.map() * B[ k ];
   }
  st[ k ].m = mk;
  split_step( st[ k ] , Qx , Quu , Qq , Ce , Cu , tol );
  }
 }

/*--------------------------------------------------------------------------*/
// x_0 minimizes the cost-to-go of s0 on its constraint-to-go

void StageEQP::split_x0( SplitStage & s0 , SplitStage & sx , double tol )
{
 const Index n0 = s0.P.rows() , m = s0.Gam.rows();
 auto Qq = work( kQq , n0 , 1 );
 Qq = s0.p;
 auto Ce = work( kCe , m , 1 );
 Ce = s0.gam.vec();
 sx.m = 0;
 split_step( sx , work( kQx , 0 , 1 ) , s0.P , Qq , Ce , s0.Gam.map() , tol );
 }

/*--------------------------------------------------------------------------*/
// the multipliers pi of the rows C_x x + C_u u = e of a stage, as in
// solve_stacked(), in the work matrix kPi

Eigen::Map< StageEQP::Mat >
StageEQP::split_mult( const SplitStage & st ,
		      const Eigen::Ref< const Vec > & xk ,
		      const Eigen::Ref< const Vec > & uk ,
		      const Eigen::Ref< const Vec > & nu )
{
 const Index rk = st.rk , m = st.U.rows();
 const auto U = st.U.map();
 auto tn = work( kTn , m - rk , 1 );
 tn.noalias() = st.T.map().transpose() * nu;
 auto pi = work( kPi , m , 1 );
 pi.noalias() = U.rightCols( m - rk ) * tn;
 if( rk ) {
  auto gu = work( kGu , st.Quu.rows() , 1 );
  gu.noalias() = st.Quu * uk;
  gu.noalias() += st.Qux * xk;
  gu += st.qu;
  auto w = work( kWv , rk , 1 );
  w.noalias() = st.V.leftCols( rk ).transpose() * gu;
  if( ! st.lkind )
   w.array() /= st.sigma.vec().array();
  else
   if( st.lkind == 1 ) {
    const auto Lu = st.L.map().triangularView< Eigen::Upper >();
    Lu.transpose().solveInPlace( w );
    }
   else {
    const auto Ll = st.L.map().triangularView< Eigen::Lower >();
    Ll.transpose().solveInPlace( w );
    }
  pi.noalias() -= U.leftCols( rk ) * w;
  }
 return( pi );
 }

/*--------------------------------------------------------------------------*/
// the data of stage k (from J on) into the chains, a chain whose data
// change (all of them if all) touched at it; false if a row of the stage
// has entries on two groups, or a matrix of the stage links two of them

bool StageEQP::split_stage( Index k , bool all )
{
 const Index N = num_stages() , j = k - f_joint;
 const auto & gx = v_gx[ k ];
 const Index nx = Q[ k ].rows() , m = G[ k ].rows();

 // the group of each row, that of its first entry (0 if it has none)
 for( auto & ch : v_ch )
  ch.ir[ j ].clear();
 for( Index h = 0 ; h < m ; ++h ) {
  Index grp = Inf< Index >();
  auto see = [ & ]( Index b ) {
   if( grp == Inf< Index >() )
    grp = b;
   return( b == grp );
   };
  for( Index l = 0 ; l < nx ; ++l )
   if( ( G[ k ]( h , l ) != 0 ) && ( ! see( gx[ l ] ) ) )
    return( false );
  if( k < N )
   for( Index l = 0 ; l < Index( H[ k ].cols() ) ; ++l )
    if( ( H[ k ]( h , l ) != 0 ) && ( ! see( v_gu[ k ][ l ] ) ) )
     return( false );
  v_ch[ grp == Inf< Index >() ? 0 : grp ].ir[ j ].push_back( h );
  }

 // no entry of the matrices links two groups
 auto apart = []( const Mat & M , const std::vector< Index > & gr ,
		  const std::vector< Index > & gc ) {
  for( Index l = 0 ; l < Index( M.cols() ) ; ++l )
   for( Index i = 0 ; i < Index( M.rows() ) ; ++i )
    if( ( M( i , l ) != 0 ) && ( gr[ i ] != gc[ l ] ) )
     return( false );
  return( true );
  };
 if( ! apart( Q[ k ] , gx , gx ) )
  return( false );
 if( k < N ) {
  const auto & gu = v_gu[ k ];
  const auto & gx1 = v_gx[ k + 1 ];
  if( ! ( apart( A[ k ] , gx1 , gx ) && apart( B[ k ] , gx1 , gu ) &&
	  apart( S[ k ] , gu , gx ) && apart( R[ k ] , gu , gu ) ) )
   return( false );
  }

 // the blocks of each chain, compared bit by bit with those it has
 for( auto & ch : v_ch ) {
  const auto & X = ch.ix[ j ];
  const auto & Rw = ch.ir[ j ];
  bool chg = all;
  chg |= put_block( ch.Q[ j ] , Q[ k ] , X , X );
  chg |= put_entries( ch.q[ j ] , q[ k ] , X );
  chg |= put_rows( ch.G[ j ] , G[ k ] , Rw , &X );
  chg |= put_rows( ch.g[ j ] , g[ k ] , Rw , nullptr );
  if( k < N ) {
   const auto & U = ch.iu[ j ];
   const auto & X1 = ch.ix[ j + 1 ];
   chg |= put_rows( ch.H[ j ] , H[ k ] , Rw , &U );
   chg |= put_block( ch.A[ j ] , A[ k ] , X1 , X );
   chg |= put_block( ch.B[ j ] , B[ k ] , X1 , U );
   chg |= put_entries( ch.c[ j ] , c[ k ] , X1 );
   chg |= put_block( ch.S[ j ] , S[ k ] , U , X );
   chg |= put_block( ch.R[ j ] , R[ k ] , U , U );
   chg |= put_entries( ch.r[ j ] , r[ k ] , U );
   }
  else
   if( Index( ch.H[ j ].rows() ) != Rw.size() )
    ch.H[ j ].set( Rw.size() , 0 );
  if( chg )
   ch.dirty[ j ] = 1;
  }
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool StageEQP::solve_split( double tol , double & incons )
{
 const Index N = num_stages() , J = f_joint , n = N - J;
 if( ( v_gx.size() != N + 1 ) || ( v_gu.size() != N ) )
  throw( std::invalid_argument( "StageEQP::solve: the groups are not of N "
				"stages" ) );
 for( Index k = 0 ; k <= N ; ++k )
  if( ( v_gx[ k ].size() != std::size_t( Q[ k ].rows() ) ) ||
      ( ( k < N ) &&
	( v_gu[ k ].size() != std::size_t( R[ k ].rows() ) ) ) )
   throw( std::invalid_argument( "StageEQP::solve: the groups of stage " +
				 std::to_string( k ) + " are not of its "
				 "size" ) );

 // the chains, and the joint stages, from scratch
 const bool full = ( ! incremental ) || ( ! f_split_ok ) || ( tol != f_tol ) ||
		   ( use_qr != f_qr ) || ( v_dirty.size() != N + 1 );
 if( ! f_split_ok ) {
  v_ch.assign( f_ng , Chain() );
  for( auto & ch : v_ch ) {
   ch.ix.assign( n + 1 , {} );
   ch.iu.assign( n , {} );
   ch.ir.assign( n + 1 , {} );
   for( auto * M : { &ch.A , &ch.B , &ch.S , &ch.R } )
    M->assign( n , Mat() );
   ch.Q.assign( n + 1 , Mat() );
   for( auto * M : { &ch.G , &ch.H , &ch.g , &ch.mu } )
    M->assign( n + 1 , Buf() );
   for( auto * v : { &ch.c , &ch.r , &ch.u } )
    v->assign( n , Vec() );
   for( auto * v : { &ch.q , &ch.x } )
    v->assign( n + 1 , Vec() );
   ch.st.assign( n + 1 + ( J ? 0 : 1 ) , SplitStage() );
   ch.dirty.assign( n + 1 , 1 );
   }
  for( Index j = 0 ; j <= n ; ++j ) {
   for( Index i = 0 ; i < v_gx[ J + j ].size() ; ++i )
    v_ch[ v_gx[ J + j ][ i ] ].ix[ j ].push_back( i );
   if( j < n )
    for( Index i = 0 ; i < v_gu[ J + j ].size() ; ++i )
     v_ch[ v_gu[ J + j ][ i ] ].iu[ j ].push_back( i );
   }
  v_jst.assign( J + 2 , SplitStage() );
  v_jdirty.assign( J , 1 );
  v_nu.assign( f_ng , Buf() );
  f_reserved = false;
  }
 for( Index k = J ; k <= N ; ++k )
  if( full || v_dirty[ k ] )
   if( ! split_stage( k , full ) )
    return( false );
 for( Index k = 0 ; k < J ; ++k )
  if( full || v_dirty[ k ] )
   v_jdirty[ k ] = 1;
 v_dirty.assign( N + 1 , 0 );
 f_tol = tol;
 f_qr = use_qr;
 f_split_ok = true;
 v_st.clear();  // the recursion of all the components is to be done anew
 if( ! f_reserved ) {
  split_reserve();
  f_reserved = true;
  }

 auto totals = [ & ]( void ) {
  incons = 0;
  dropped = to_go = 0;
  auto add = [ & ]( const SplitStage & st ) {
   incons = std::max( incons , st.incons );
   dropped += st.dropped;
   to_go += st.to_go;
   };
  for( const auto & st : v_jst )
   add( st );
  for( const auto & ch : v_ch )
   for( const auto & st : ch.st )
    add( st );
  };

 // the backward recursion of each chain from its largest stage touched,
 // with its x_0 if J == 0
 auto & ran = v_ran;
 ran.assign( f_ng , 0 );
 bool any = false;
 for( Index b = 0 ; b < f_ng ; ++b ) {
  auto & ch = v_ch[ b ];
  Index top = Inf< Index >();
  for( Index j = n + 1 ; j-- > 0 ; )
   if( ch.dirty[ j ] ) {
    top = j;
    break;
    }
  if( top == Inf< Index >() )
   continue;
  split_backward( ch.st.data() , n , top , ch.A.data() , ch.B.data() ,
		  ch.c.data() , ch.Q.data() , ch.q.data() , ch.S.data() ,
		  ch.R.data() , ch.r.data() , nullptr , nullptr , nullptr ,
		  ch.G.data() , ch.H.data() , ch.g.data() , true , tol );
  if( ! J )
   split_x0( ch.st[ 0 ] , ch.st[ n + 1 ] , tol );
  ch.dirty.assign( n + 1 , 0 );
  ran[ b ] = 1;
  any = true;
  }

 // the joint stages, from J - 1 if a chain has run, with the cost-to-go
 // and the constraint-to-go of stage J given by the chains
 bool joint = false;
 if( J ) {
  Index top = Inf< Index >();
  if( any )
   top = J - 1;
  else
   for( Index k = J ; k-- > 0 ; )
    if( v_jdirty[ k ] ) {
     top = k;
     break;
     }
  if( top != Inf< Index >() ) {
   if( any ) {
    SplitStage & tm = v_jst[ J ];
    const Index nI = Q[ J ].rows();
    Index nr = 0;
    for( const auto & ch : v_ch )
     nr += ch.st[ 0 ].Gam.rows();
    tm.P.setZero( nI , nI );
    tm.p.setZero( nI );
    auto TG = tm.Gam.set( nr , nI );
    TG.setZero();
    auto tg = tm.gam.set( nr , 1 );
    Index r0 = 0;
    for( const auto & ch : v_ch ) {
     const auto & I = ch.ix[ 0 ];
     const SplitStage & s0 = ch.st[ 0 ];
     const auto SG = s0.Gam.map();
     for( Index a = 0 ; a < I.size() ; ++a ) {
      tm.p( I[ a ] ) = s0.p( a );
      for( Index e = 0 ; e < I.size() ; ++e )
       tm.P( I[ a ] , I[ e ] ) = s0.P( a , e );
      }
     for( Index h = 0 ; h < Index( SG.rows() ) ; ++h ) {
      for( Index a = 0 ; a < I.size() ; ++a )
       TG( r0 + h , I[ a ] ) = SG( h , a );
      tg( r0 + h ) = s0.gam.b[ h ];
      }
     r0 += SG.rows();
     }
    }
   split_backward( v_jst.data() , J , top , A.data() , B.data() , c.data() ,
		   Q.data() , q.data() , S.data() , R.data() , r.data() ,
		   G.data() , H.data() , g.data() , nullptr , nullptr ,
		   nullptr , false , tol );
   split_x0( v_jst[ 0 ] , v_jst[ J + 1 ] , tol );
   v_jdirty.assign( J , 0 );
   joint = true;
   }
  }

 totals();
 if( ! ( any || joint ) )  // nothing has changed
  return( true );

 // the forward sweep of the joint stages, which gives x_J and the
 // multipliers of the constraint-to-go of each chain
 x.resize( N + 1 );
 u.resize( N );
 mu.resize( N + 1 );
 for( Index k = 0 ; k <= N ; ++k ) {
  x[ k ].resize( Q[ k ].rows() );
  mu_resize( k , G[ k ].rows() );
  if( k < N )
   u[ k ].resize( R[ k ].rows() );
  }
 if( joint ) {
  const SplitStage & sx = v_jst[ J + 1 ];
  x[ 0 ] = sx.k;
  Index nsz = 0;
  int cur = 0;
  {
   auto pi = split_mult( sx , f_none , x[ 0 ] , f_none );
   nsz = pi.rows();
   work( kNu , nsz , 1 ) = pi;
   }
  for( Index k = 0 ; k < J ; ++k ) {
   const SplitStage & st = v_jst[ k ];
   u[ k ].noalias() = st.K * x[ k ];
   u[ k ] += st.k;
   x[ k + 1 ].noalias() = A[ k ] * x[ k ];
   x[ k + 1 ].noalias() += B[ k ] * u[ k ];
   x[ k + 1 ] += c[ k ];
   auto pk =
     split_mult( st , x[ k ] , u[ k ] , work( kNu + cur , nsz , 1 ).col( 0 ) );
   mu[ k ] = pk.col( 0 ).head( st.m );
   nsz = pk.rows() - st.m;
   work( kNu + 1 - cur , nsz , 1 ) = pk.bottomRows( nsz );
   cur = 1 - cur;
   }
  const auto nu = work( kNu + cur , nsz , 1 );
  Index r0 = 0;
  for( Index b = 0 ; b < f_ng ; ++b ) {
   const Index nr = v_ch[ b ].st[ 0 ].Gam.rows();
   v_nu[ b ].set( nr , 1 ) = nu.col( 0 ).segment( r0 , nr );
   r0 += nr;
   }
  }

 // the forward sweep of each chain, from its part of x_J and of the
 // multipliers if J > 0, from its x_0 otherwise
 for( Index b = 0 ; b < f_ng ; ++b ) {
  if( ! ( joint || ran[ b ] ) )
   continue;
  auto & ch = v_ch[ b ];
  Index nsz = 0;
  int cur = 0;
  if( J ) {
   const auto & I = ch.ix[ 0 ];
   ch.x[ 0 ].resize( I.size() );
   for( Index a = 0 ; a < I.size() ; ++a )
    ch.x[ 0 ]( a ) = x[ J ]( I[ a ] );
   nsz = v_nu[ b ].rows();
   work( kNu , nsz , 1 ) = v_nu[ b ].map();
   }
  else {
   const SplitStage & sx = ch.st[ n + 1 ];
   ch.x[ 0 ] = sx.k;
   auto pi = split_mult( sx , f_none , ch.x[ 0 ] , f_none );
   nsz = pi.rows();
   work( kNu , nsz , 1 ) = pi;
   }
  for( Index j = 0 ; j < n ; ++j ) {
   const SplitStage & st = ch.st[ j ];
   ch.u[ j ].resize( st.K.rows() );
   ch.u[ j ].noalias() = st.K * ch.x[ j ];
   ch.u[ j ] += st.k;
   ch.x[ j + 1 ].resize( ch.A[ j ].rows() );
   ch.x[ j + 1 ].noalias() = ch.A[ j ] * ch.x[ j ];
   ch.x[ j + 1 ].noalias() += ch.B[ j ] * ch.u[ j ];
   ch.x[ j + 1 ] += ch.c[ j ];
   auto pk = split_mult( st , ch.x[ j ] , ch.u[ j ] ,
			 work( kNu + cur , nsz , 1 ).col( 0 ) );
   ch.mu[ j ].set( st.m , 1 ) = pk.col( 0 ).head( st.m );
   nsz = pk.rows() - st.m;
   work( kNu + 1 - cur , nsz , 1 ) = pk.bottomRows( nsz );
   cur = 1 - cur;
   }
  auto pk = split_mult( ch.st[ n ] , ch.x[ n ] , f_none ,
			work( kNu + cur , nsz , 1 ).col( 0 ) );
  ch.mu[ n ].set( pk.rows() , 1 ) = pk.col( 0 );
  }

 // all the chains into the trajectory and the multipliers
 for( const auto & ch : v_ch )
  for( Index j = 0 ; j <= n ; ++j ) {
   const Index k = J + j;
   for( Index a = 0 ; a < ch.ix[ j ].size() ; ++a )
    x[ k ]( ch.ix[ j ][ a ] ) = ch.x[ j ]( a );
   if( j < n )
    for( Index a = 0 ; a < ch.iu[ j ].size() ; ++a )
     u[ k ]( ch.iu[ j ][ a ] ) = ch.u[ j ]( a );
   for( Index a = 0 ; a < ch.ir[ j ].size() ; ++a )
    mu[ k ]( ch.ir[ j ][ a ] ) = ch.mu[ j ].b[ a ];
   }
 return( true );

 }  // end( StageEQP::solve_split )

/*--------------------------------------------------------------------------*/
/*------------------------- End File StageEQP.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
