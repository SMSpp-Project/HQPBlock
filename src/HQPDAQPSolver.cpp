/*--------------------------------------------------------------------------*/
/*------------------------ File HQPDAQPSolver.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the HQPDAQPSolver class, a Solver for the whole
 * hierarchical (lexicographic) Quadratic Program of an HQPBlock by the
 * hierarchical mode of DAQP.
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
#include <cmath>
#include <cstring>
#include <functional>
#include <iomanip>
#include <stdexcept>

#include <daqp/api.h>
#include <daqp/daqp.h>
#include <daqp/utils.h>

#include "HQPDAQPSolver.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register HQPDAQPSolver in the Solver factory

SMSpp_insert_in_factory_cpp_0( HQPDAQPSolver );

/*--------------------------------------------------------------------------*/
/*------------------------------- CONSTANTS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

// the state of a row in the face of the levels [see freeze()]
enum : char {
 kNone = 0 ,  // not frozen
 kFrozen ,    // frozen as an equality, in the working set
 kImplied ,   // frozen, implied by the others, out of the working set
 kSeed        // immutable for DAQP, its reflector taken first
 };

// a row whose residual on the rows frozen before it is at most this,
// relative to its norm, is implied by them (as DAQP 0.12 takes it)
constexpr double kDependent = 1e-10;

// the most proximal iterations of a level, and the relative squared step
// below which they have converged (as daqp_hiqp() of DAQP 0.12)
constexpr int kMaxProx = 20;
constexpr double kProxStep = 1e-12;

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*------------------------------ DAQPData ----------------------------------*/
/*--------------------------------------------------------------------------*/
// the rows of DAQP are the hard equality rows, the linear hard inequality
// rows and then, for each level, its equality and its inequality rows, all
// dense and row major; bp are the break points of the levels, the first
// being the end of the hard rows

struct HQPDAQPSolver::DAQPData
{
 DAQPData( void ) { daqp_default_settings( & settings ); }

 ~DAQPData() { free(); }

 /// frees the workspace, if any (the settings are those here)
 void free( void ) {
  if( ! has_work )
   return;
  work.settings = nullptr;
  free_daqp_workspace( & work );
  free_daqp_ldp( & work );
  has_work = false;
  }

 DAQPSettings settings;       ///< the settings of DAQP
 DAQPWorkspace work{};        ///< the workspace of DAQP
 DAQPProblem qp{};            ///< the problem it is set up on
 bool has_work = false;       ///< true if work is set up

 int n = 0;                   ///< the number of columns
 int m = 0;                   ///< the number of rows
 std::vector< int > bp;       ///< the break points of the levels
 std::vector< c_float > h;    ///< the diagonal of the Hessian
 std::vector< c_float > H;    ///< the Hessian, dense
 std::vector< c_float > A;    ///< the rows, dense
 std::vector< c_float > bu;   ///< their upper bounds
 std::vector< c_float > bl;   ///< their lower bounds
 std::vector< c_float > rho;  ///< the weights of the soft rows, all 1
 std::vector< char > zero;    ///< the rows that DAQP takes as empty
 std::vector< char > chg;     ///< the rows that have changed
 std::vector< c_float > row;  ///< a row being written
 std::vector< c_float > x;    ///< the solution

 std::vector< int > lit;      ///< the iterations of each level
 std::vector< int > lcyc;     ///< the cycles of DAQP of each level
 std::vector< char > fr;      ///< the state of each row in the face
 std::vector< c_float > V;    ///< the Householder vectors of the face
 std::vector< std::size_t > voff;  ///< where each one starts in V
 std::vector< c_float > tau;  ///< their factors 2 / || v ||^2
 std::vector< c_float > center;  ///< the center of proximal()
 std::vector< c_float > sl;   ///< the slack fixed of each row
 std::vector< c_float > Mh;   ///< the rows reduced by the eliminations
 std::vector< char > gone;    ///< the rows eliminated
 c_float * M0 = nullptr;      ///< the rows of the workspace
 c_float * u0 = nullptr;      ///< its u
 int n0 = 0;                  ///< its number of columns
 int nfixed = 0;              ///< the coordinates eliminated
 };

/*--------------------------------------------------------------------------*/
/*---------------------- CONSTRUCTOR AND DESTRUCTOR ------------------------*/
/*--------------------------------------------------------------------------*/

HQPDAQPSolver::HQPDAQPSolver( void ) : HQPSolver() ,
 f_daqp( std::make_unique< DAQPData >() ) {}

/*--------------------------------------------------------------------------*/

HQPDAQPSolver::~HQPDAQPSolver() = default;

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void HQPDAQPSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 HQPSolver::set_Block( block );
 f_daqp->free();
 f_rebuild = true;
 f_rows_mod = true;
 f_changed = 0;
 f_warm = false;
 f_exitflag = 0;
 }

/*--------------------------------------------------------------------------*/

void HQPDAQPSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intWarmStart ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument( "HQPDAQPSolver::set_par: intWarmStart "
                                  "is not 0 or 1" ) );
   f_warm_start = value;
   break;
  case( intOptFace ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument( "HQPDAQPSolver::set_par: intOptFace "
                                  "is not 0 or 1" ) );
   f_opt_face = value;
   break;
  case( intMaxIter ):
   f_max_iter = std::max( value , 1 );
   break;
  default:
   HQPSolver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void HQPDAQPSolver::set_par( idx_type par , double value )
{
 if( ( par != dblFAccSol ) && ( par != dblDualTol ) &&
     ( par != dblZeroReg ) && ( par != dblFaceTol ) ) {
  HQPSolver::set_par( par , value );
  return;
  }
 if( ! ( value >= 0 ) )
  throw( std::invalid_argument( "HQPDAQPSolver::set_par: negative " +
                                dbl_par_idx2str( par ) ) );
 if( par == dblFAccSol )
  f_primal_tol = value;
 else
  if( par == dblDualTol )
   f_dual_tol = value;
  else
   if( par == dblFaceTol )
    f_face_tol = value;
   else {
    if( ! ( value > 0 ) )
     throw( std::invalid_argument( "HQPDAQPSolver::set_par: dblZeroReg "
                                   "is not positive" ) );
    if( value != f_zero_reg )
     f_rebuild = true;
    f_zero_reg = value;
    }
 }

/*--------------------------------------------------------------------------*/

void HQPDAQPSolver::set_par( idx_type par , std::string && value )
{
 if( par != strInnerBSC )
  HQPSolver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

void HQPDAQPSolver::set_par( idx_type par , std::vector< int > && value )
{
 if( par != vintLevelBSCfg )
  HQPSolver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

void HQPDAQPSolver::set_par( idx_type par ,
                             std::vector< std::string > && value )
{
 if( par != vstrInnerCfg )
  HQPSolver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

void HQPDAQPSolver::add_Modification( sp_Mod & mod )
{
 if( f_no_Mod )
  return;

 std::function< void( const Modification * ) > scan =
  [ & ]( const Modification * m ) {
   if( dynamic_cast< const NBModification * >( m ) ) {
    f_rebuild = true;
    return;
    }
   if( auto g = dynamic_cast< const GroupModification * >( m ) ) {
    for( const auto & s : g->sub_Modifications() )
     scan( s.get() );
    return;
    }
   // the rows are formed again only after an HQPBlockMod; the rest of the
   // data is read anew by every compute(), and the abstract representation
   // is not used
   if( dynamic_cast< const HQPBlockMod * >( m ) )
    f_rows_mod = true;
   };

 scan( mod.get() );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

int HQPDAQPSolver::compute( bool changedvars )
{
 lock();

 v_stat.clear();
 v_xl.clear();
 v_vl.clear();
 v_wl.clear();
 v_val.clear();
 f_iter = 0;
 f_changed = 0;
 f_warm = false;
 f_exitflag = 0;
 f_status = kError;

 auto hb = dynamic_cast< HQPBlock * >( f_Block );
 if( ! hb ) {
  unlock();
  throw( std::invalid_argument( "HQPDAQPSolver::compute: the Block is not "
                                "an HQPBlock" ) );
  }

 const bool owned = hb->is_owned_by( f_id );
 if( ( ! owned ) && ( ! hb->read_lock() ) ) {
  unlock();
  return( f_status = kBlockLocked );
  }

 // the locks are released also when the HQPBlock does not fit
 struct Release
 {
  HQPDAQPSolver * s;
  HQPBlock * b;
  bool owned;
  ~Release() {
   if( ! owned )
    b->read_unlock();
   s->unlock();
   }
  } release{ this , hb , owned };

 const std::string where = "HQPDAQPSolver::compute: ";
 if( f_prox )
  throw( std::invalid_argument( where + "intProxCenter is 1" ) );
 if( ( f_tol != 0 ) || ( f_rel != 0 ) )
  throw( std::invalid_argument( where + "dblSlackTol or dblSlackRelTol is "
                                "not 0" ) );
 const auto & hr = hb->get_hard_rows();
 if( ! ( hr.eq.empty() && hr.se.empty() && hr.pn.empty() ) )
  throw( std::invalid_argument( where + "the HQPBlock has nonlinear hard "
                                "rows" ) );
 if( ! hb->get_link_rows().empty() )
  throw( std::invalid_argument( where + "the HQPBlock has rows in the "
                                "group link" ) );

 const Index P = hb->get_num_levels();
 if( ! P )
  return( f_status );

 auto & d = *f_daqp;

 // the data, and the workspace set up anew or only its changed rows formed
 // again
 const bool rows = f_rebuild || f_rows_mod || ( ! d.has_work );
 f_changed = write_data( *hb , rows );
 f_rows_mod = false;
 if( d.m && ( f_rebuild || ( ! d.has_work ) ) ) {
  f_changed = d.m;
  const int flag = setup();
  if( flag < 0 ) {
   f_exitflag = flag;
   f_status = ( flag == DAQP_EXIT_INFEASIBLE ) ? kInfeasible : kError;
   return( f_status );
   }
  }
 else
  if( f_changed )
   update_rows();
 f_rebuild = false;

 d.x.assign( d.n , 0 );
 int st = kOK;
 if( d.m ) {
  auto & w = d.work;
  d.settings.primal_tol = primal_tol();
  d.settings.dual_tol = f_dual_tol;
  d.settings.iter_limit = f_max_iter;

  // a warm-started solve that fails is repeated once from no working set
  for( bool cold = ! f_warm_start ; ; cold = true ) {
   if( cold ) {
    for( int i = 0 ; i < d.m ; ++i )
     if( ! ( w.sense[ i ] & DAQP_IMMUTABLE ) )
      w.sense[ i ] &= ~DAQP_ACTIVE;
    reset_daqp_workspace( & w );
    }
   bool warm = false;
   if( ! cold )
    for( int i = d.bp[ 0 ] ; i < d.m ; ++i )
     if( ( w.sense[ i ] & DAQP_ACTIVE ) &&
         ( ! ( w.sense[ i ] & DAQP_IMMUTABLE ) ) ) {
      warm = true;
      break;
      }

   // the right-hand sides, which the previous solve has moved by the
   // slacks of the levels; the hard rows marked active are activated
   // again if the working set is empty
   int flag = daqp_update_ldp( DAQP_UPDATE_d , & w , & d.qp );
   int it = 0;
   if( flag >= 0 ) {
    flag = solve_levels( it );
    f_iter += it;
    }
   f_exitflag = flag;
   f_warm = warm;
   if( flag > 0 )
    break;
   if( cold || ( ! warm ) ) {
    if( flag == DAQP_EXIT_ITERLIMIT )
     st = kStopIter;
    else
     st = ( flag == DAQP_EXIT_INFEASIBLE ) ? kInfeasible : kError;
    break;
    }
   }
  if( st == kOK )
   std::copy( w.x , w.x + d.n , d.x.begin() );
  }

 if( f_log && f_verb )
  *f_log << "HQPDAQPSolver: exit flag " << f_exitflag << ", "
         << f_iter << " iterations, " << f_changed << " rows formed again"
         << ( f_warm ? ", warm" : "" ) << std::endl;

 if( st != kOK )
  return( f_status = st );

 // the slacks of each level: DAQP fixes those of a level by moving the
 // bounds of its rows by them, whence they are read, at the solution of
 // that level; those of the rows that DAQP takes as empty, and of the
 // levels after the last one it has solved (if no degree of freedom is
 // left), are those at the solution, which is that of all the levels
 const Index n = hb->get_num_var();
 const Eigen::Map< const Eigen::VectorXd > xm( d.x.data() , n );
 const Vec_double x( d.x.begin() , d.x.end() );
 const auto & b = hb->get_b();
 const auto & dd = hb->get_d();
 const auto & we = hb->get_we();
 const auto & wi = hb->get_wi();
 const int reached = d.m ? d.work.m : 0;
 // the slack of a row of a solved level, how much its upper bound has moved
 // (both bounds of an equality row are at its value [see solve_levels()])
 const auto shifted = [ & ]( int i ) {
  if( f_opt_face )  // the bounds also moved by the eliminations
   return( d.sl[ i ] / d.work.scaling[ i ] );
  return( d.work.dupper[ i ] / d.work.scaling[ i ] - d.bu[ i ] );
  };
 for( Index p = 0 ; p < P ; ++p ) {
  const bool fixed = d.bp[ p + 1 ] <= reached;
  double val = 0;
  const Eigen::VectorXd ax = hb->get_A( p ) * xm;
  Vec_double v( ax.size() );
  for( Eigen::Index h = 0 ; h < ax.size() ; ++h ) {
   const Index i = hb->get_eq_start( p ) + h;
   const int r = d.bp[ p ] + int( h );
   v[ h ] = ( fixed && ! d.zero[ r ] ) ? shifted( r ) :
                                         we[ i ] * ( ax[ h ] - b[ i ] );
   val += v[ h ] * v[ h ];
   }
  const Eigen::VectorXd cx = hb->get_C( p ) * xm;
  Vec_double sw( cx.size() );
  for( Eigen::Index h = 0 ; h < cx.size() ; ++h ) {
   const Index i = hb->get_ineq_start( p ) + h;
   const int r = d.bp[ p ] + int( ax.size() + h );
   sw[ h ] = std::max( 0.0 , ( fixed && ! d.zero[ r ] ) ?
                       shifted( r ) :
                       wi[ i ] * ( cx[ h ] - dd[ i ] ) );
   val += sw[ h ] * sw[ h ];
   }
  v_val.push_back( val / 2 );
  v_vl.push_back( std::move( v ) );
  v_wl.push_back( std::move( sw ) );
  v_xl.push_back( x );
  v_stat.push_back( kOK );
  if( f_log && f_verb ) {
   *f_log << "HQPDAQPSolver: level " << std::setw( 3 ) << p << " value "
          << std::setprecision( 12 ) << v_val.back();
   if( p < d.lit.size() )
    *f_log << ", " << d.lit[ p ] << " iterations, " << d.lcyc[ p ]
           << " resumed after a cycle";
   *f_log << std::endl;
   }
  }

 return( f_status = kOK );

 }  // end( HQPDAQPSolver::compute )

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

Index HQPDAQPSolver::write_data( const HQPBlock & hb , bool rows )
{
 auto & d = *f_daqp;
 const auto & hr = hb.get_hard_rows();
 const Index P = hb.get_num_levels();
 const int n = int( hb.get_num_var() );

 // the break points, the first one after the hard rows
 std::vector< int > bp( P + 1 );
 bp[ 0 ] = int( hr.A.rows() + hr.C.rows() );
 for( Index p = 0 ; p < P ; ++p )
  bp[ p + 1 ] = bp[ p ] + int( hb.get_num_eq_rows( p ) +
                                hb.get_num_ineq_rows( p ) );
 const int m = bp.back();

 // the Hessian, eps r_j on the diagonal
 const double eps = ( hb.get_regularization() > 0 ) ?
                    hb.get_regularization() : f_zero_reg;
 const auto & rw = hb.get_regularization_weights();
 std::vector< c_float > h( n );
 for( int j = 0 ; j < n ; ++j )
  h[ j ] = eps * ( rw.empty() ? 1.0 : rw[ j ] );

 if( ( n != d.n ) || ( m != d.m ) || ( bp != d.bp ) || ( h != d.h ) ) {
  f_rebuild = true;
  d.n = n;
  d.m = m;
  d.bp = std::move( bp );
  d.h = std::move( h );
  d.H.assign( std::size_t( n ) * n , 0 );
  for( int j = 0 ; j < n ; ++j )
   d.H[ std::size_t( j ) * n + j ] = d.h[ j ];
  d.A.assign( std::size_t( m ) * n , 0 );
  d.bu.assign( m , 0 );
  d.bl.assign( m , 0 );
  d.zero.assign( m , 0 );
  d.chg.assign( m , 0 );
  d.rho.assign( m , 1 );
  d.row.assign( n , 0 );
  rows = true;
  }

 const c_float zero_tol = d.settings.zero_tol;
 Index changed = 0;
 int i = 0;

 // the row h of M times wgh as the row i, with bounds lo and up; a row
 // of a level that DAQP takes as empty is given no bounds, since its slack
 // is a constant that DAQP would rather find infeasible
 const auto put = [ & ]( const HQPBlock::SparseMatrix & M , Eigen::Index r ,
                         double wgh , c_float lo , c_float up , bool soft ) {
  if( rows ) {
   std::fill( d.row.begin() , d.row.end() , 0 );
   for( HQPBlock::SparseMatrix::InnerIterator it( M , r ) ; it ; ++it )
    d.row[ it.col() ] = wgh * it.value();
   c_float * a = d.A.data() + std::size_t( i ) * n;
   d.chg[ i ] = ( ! std::equal( d.row.begin() , d.row.end() , a ) ) ||
                f_rebuild;
   if( d.chg[ i ] ) {
    std::copy( d.row.begin() , d.row.end() , a );
    // the norm of the row in the metric of the Hessian, as DAQP takes it
    c_float s = 0;
    for( int j = 0 ; j < n ; ++j )
     s += a[ j ] * a[ j ] / d.h[ j ];
    d.zero[ i ] = ( s < zero_tol );
    ++changed;
    }
   }
  if( soft && d.zero[ i ] ) {
   lo = -DAQP_INF;
   up = DAQP_INF;
   }
  d.bl[ i ] = lo;
  d.bu[ i ] = up;
  ++i;
  };

 for( Eigen::Index r = 0 ; r < hr.A.rows() ; ++r )
  put( hr.A , r , 1 , hr.b[ r ] , hr.b[ r ] , false );
 for( Eigen::Index r = 0 ; r < hr.C.rows() ; ++r )
  put( hr.C , r , 1 , -DAQP_INF , hr.d[ r ] , false );

 const auto & b = hb.get_b();
 const auto & dd = hb.get_d();
 const auto & we = hb.get_we();
 const auto & wi = hb.get_wi();
 for( Index p = 0 ; p < P ; ++p ) {
  const auto & A = hb.get_A( p );
  for( Eigen::Index r = 0 ; r < A.rows() ; ++r ) {
   const Index k = hb.get_eq_start( p ) + r;
   put( A , r , we[ k ] , we[ k ] * b[ k ] , we[ k ] * b[ k ] , true );
   }
  const auto & C = hb.get_C( p );
  for( Eigen::Index r = 0 ; r < C.rows() ; ++r ) {
   const Index k = hb.get_ineq_start( p ) + r;
   put( C , r , wi[ k ] , -DAQP_INF , wi[ k ] * dd[ k ] , true );
   }
  }

 return( changed );

 }  // end( HQPDAQPSolver::write_data )

/*--------------------------------------------------------------------------*/

int HQPDAQPSolver::setup( void )
{
 auto & d = *f_daqp;
 d.free();

 d.qp = DAQPProblem{};
 d.qp.n = d.n;
 d.qp.m = d.m;
 d.qp.ms = 0;
 d.qp.H = d.H.data();
 d.qp.f = nullptr;
 d.qp.A = d.A.data();
 d.qp.bupper = d.bu.data();
 d.qp.blower = d.bl.data();
 d.qp.sense = nullptr;
 d.qp.break_points = d.bp.data();
 d.qp.nh = int( d.bp.size() );

 d.settings.primal_tol = primal_tol();
 d.settings.dual_tol = f_dual_tol;
 d.work = DAQPWorkspace{};
 d.work.settings = & d.settings;
 c_float setup_time = 0;
 const int flag = setup_daqp( & d.qp , & d.work , & setup_time );
 if( flag < 0 ) {
  d.work.settings = nullptr;
  free_daqp_workspace( & d.work );
  free_daqp_ldp( & d.work );
  return( flag );
  }
 d.has_work = true;

 // the violation s of a soft row costs s^2 / 2, as the slacks of a level
 if( ! daqp_set_soft_weights( & d.work , d.rho.data() , d.rho.data() ,
                              nullptr , nullptr ) ) {
  d.free();
  throw( std::logic_error( "HQPDAQPSolver::setup: DAQP is built without "
                           "the weights of the soft constraints" ) );
  }
 return( flag );

 }  // end( HQPDAQPSolver::setup )

/*--------------------------------------------------------------------------*/
// the hierarchy level by level on the workspace of DAQP, as daqp_hiqp() but
// for the slacks of the equality rows: after a level, both bounds of each
// of its equality rows go to its value, rather than only that of the side
// the row violates, so that its slack is fixed exactly, as in an HQPSolver,
// and the next levels cannot reduce it; each level starts from its rows
// marked active by the previous solve; with intOptFace, the rows of the
// optimal face of each level are frozen as equalities and eliminated
// together with the coordinates they fix [see freeze()]; returns the exit
// flag, with iters the iterations of all the levels

int HQPDAQPSolver::solve_levels( int & iters )
{
 auto & d = *f_daqp;
 DAQPWorkspace * work = & d.work;
 const int nh = int( d.bp.size() );
 const c_float tol = work->settings->primal_tol;
 iters = 0;
 d.lit.assign( nh - 1 , 0 );
 d.lcyc.assign( nh - 1 , 0 );
 d.fr.assign( d.m , kNone );
 d.sl.assign( d.m , 0 );
 d.tau.clear();
 d.voff.clear();
 d.V.clear();
 d.n0 = work->n;
 d.nfixed = 0;
 d.M0 = work->M;
 d.u0 = work->u;

 // the workspace back to the whole problem: the coordinates eliminated
 // mapped back, u = Q [ y ; z ] by the reflections in reverse, M and u
 // those of DAQP; the rows frozen here are mutable again, those
 // eliminated marked active for the next solve
 const auto thaw = [ & ]( int exitflag ) {
  const bool reduced = ( work->M != d.M0 );
  if( reduced ) {
   work->M = d.M0;
   work->u = d.u0;
   work->n = d.n0;
   for( int g = d.nfixed - 1 ; g >= 0 ; --g ) {
    const c_float * v = d.V.data() + d.voff[ g ];
    c_float * x = d.u0 + g;
    const int len = d.n0 - g;
    c_float dot = 0;
    for( int l = 0 ; l < len ; ++l )
     dot += v[ l ] * x[ l ];
    dot *= d.tau[ g ];
    for( int l = 0 ; l < len ; ++l )
     x[ l ] -= dot * v[ l ];
    }
   }
  for( int i = 0 ; i < d.m ; ++i )
   switch( d.fr[ i ] ) {
    case( kFrozen ):
     DAQP_SET_MUTABLE( i );
     DAQP_SET_ACTIVE( i );
     break;
    case( kImplied ):
     DAQP_SET_MUTABLE( i );
     break;
    case( kSeed ):
     DAQP_SET_ACTIVE( i );
    }
  if( reduced )  // the factorization is of the reduced rows
   reset_daqp_workspace( work );
  if( exitflag > 0 )
   ldp2qp_solution( work );
  work->state |= DAQP_UPDATE_d;  // the levels have moved d
  return( exitflag );
  };

 // the working set of the hard rows only
 int start = d.bp[ 0 ];
 int k = 0;
 while( ( k < work->n_active ) && ( work->WS[ k ] < start ) )
  ++k;
 if( k < work->n_active ) {
  work->m = start;
  reset_daqp_workspace( work );
  const int flag = daqp_activate_constraints( work );
  if( flag < 0 ) {
   work->m = d.m;
   return( flag );
   }
  }

 int exitflag = 0;
 int nfree = work->n;
 std::vector< int > ws , ord , cand;
 std::vector< c_float > lm;
 for( int h = 1 ; h < nh ; ++h ) {
  const int end = d.bp[ h ];
  const int it0 = iters;
  const int n = work->n;
  work->m = end;

  // the rows of the level, soft, those of the working set added; an empty
  // row keeps the mark of DAQP [see update_rows()]; an equality one is not
  // immutable, as DAQP makes it from its bounds, so that once its slack is
  // fixed it can leave the working set for a row of a lower level that it
  // makes dependent, rather than the lower level being found infeasible;
  // with intOptFace, where the dependent rows are eliminated [see
  // freeze()], it stays immutable, as DAQP would remove an equality row
  // whose multiplier has the sign of the other side and add it back
  for( int j = start ; j < end ; ++j ) {
   if( d.zero[ j ] )
    continue;
   work->sense[ j ] &= ~( DAQP_IMMUTABLE | DAQP_AUTO_EQUALITY );
   DAQP_SET_SOFT( j );
   if( f_opt_face && ( d.qp.blower[ j ] == d.qp.bupper[ j ] ) ) {
    work->sense[ j ] |= DAQP_ACTIVE | DAQP_IMMUTABLE;
    d.fr[ j ] = kFrozen;
    }
   if( DAQP_IS_ACTIVE( j ) ) {
    daqp_add_constraint( work , j , DAQP_IS_LOWER( j ) ? -1.0 : 1.0 );
    if( work->sing_ind != DAQP_EMPTY_IND ) {  // dependent: left out
     DAQP_SET_INACTIVE( j );
     DAQP_SET_MUTABLE( j );
     d.fr[ j ] = kNone;
     work->n_active--;
     work->sing_ind = DAQP_EMPTY_IND;
     if( work->reuse_ind > work->n_active )
      work->reuse_ind = work->n_active;
     }
    }
   }

  // a level that DAQP gives up as cycling is resumed from its working set
  // with 10 and then 100 times as many cycles allowed
  exitflag = daqp_ldp( work );
  iters += work->iterations;
  const int cycle_tol = work->settings->cycle_tol;
  for( int retry = 0 ; ( exitflag == DAQP_EXIT_CYCLE ) && ( retry < 2 ) ;
       ++retry ) {
   ++d.lcyc[ h - 1 ];
   work->settings->cycle_tol = 10 * std::max( work->settings->cycle_tol ,
                                              1 );
   exitflag = daqp_ldp( work );
   iters += work->iterations;
   }
  work->settings->cycle_tol = cycle_tol;

  // with intOptFace, the level without the regularization, whose
  // multipliers are those of the face [see proximal()]
  bool exact = false;
  if( f_opt_face && ( exitflag >= 0 ) && ( h < nh - 1 ) &&
      ( iters < work->settings->iter_limit ) )
   exact = proximal( end , iters );
  d.lit[ h - 1 ] = iters - it0;
  if( exitflag < 0 )
   break;
  if( iters >= work->settings->iter_limit ) {
   exitflag = DAQP_EXIT_ITERLIMIT;
   break;
   }

  // the slacks fixed: an inequality row at its violation, if any, an
  // equality row at its value M_i u on both sides; with intOptFace, the
  // rows of the face are gathered in cand: those of the level violated
  // and those of the levels above with a nonzero multiplier (both after
  // converged proximal iterations) and the equality rows of the level
  const c_float ftol = f_face_tol * tol;
  cand.clear();
  for( int i = 0 ; i < work->n_active ; ++i ) {
   const int id = work->WS[ i ];
   if( d.qp.blower[ id ] == d.qp.bupper[ id ] )
    continue;
   if( id < start ) {
    if( f_opt_face && exact && ( d.fr[ id ] == kNone ) &&
        ( ! DAQP_IS_IMMUTABLE( id ) ) &&
        ( std::abs( work->lam_star[ i ] ) > ftol ) )
     cand.push_back( id );
    continue;
    }
   const c_float sl = daqp_soft_slack( work , i );
   if( sl > tol ) {
    work->dupper[ id ] += sl;
    d.sl[ id ] = sl;
    }
   if( f_opt_face && exact && ( sl > ftol ) )
    cand.push_back( id );
   }
  for( int j = start ; j < end ; ++j )
   if( ( d.qp.blower[ j ] == d.qp.bupper[ j ] ) && ( ! d.zero[ j ] ) ) {
    const c_float * Mj = work->M + std::size_t( j ) * n;
    c_float val = 0;
    for( int l = 0 ; l < n ; ++l )
     val += Mj[ l ] * work->u[ l ];
    d.sl[ j ] = val - work->dupper[ j ];
    work->dupper[ j ] = work->dlower[ j ] = val;
    if( f_opt_face )
     cand.push_back( j );
    }

  for( int j = start ; j < end ; ++j )
   if( ! d.zero[ j ] )
    DAQP_SET_HARD( j );
  if( h == nh - 1 )
   break;

  // the rows of the face as equalities, eliminated with the coordinates
  // they fix; the working set keeps the other rows
  if( f_opt_face ) {
   freeze( cand );
   if( work->n == 0 )  // no degree of freedom left
    break;
   }

  // the working set again, now all hard: first the rows of the levels
  // above, which are independent, then those of this level as long as
  // they are independent of them, a dependent one left out (and mutable)
  // rather than a row above, which may be needed by the next levels
  ws.clear();
  lm.clear();
  for( int i = 0 ; i < work->n_active ; ++i )
   if( d.fr[ work->WS[ i ] ] == kNone ) {
    ws.push_back( work->WS[ i ] );
    lm.push_back( work->lam_star[ i ] );
    }
  ord.resize( ws.size() );
  for( std::size_t q = 0 ; q < ord.size() ; ++q )
   ord[ q ] = int( q );
  std::stable_partition( ord.begin() , ord.end() ,
                         [ & ]( int q ) { return( ws[ q ] < start ); } );
  reset_daqp_workspace( work );
  nfree = work->n;
  for( const int q : ord ) {
   const int id = ws[ q ];
   if( work->n_active >= work->n ) {
    work->sense[ id ] &= ~( DAQP_ACTIVE + DAQP_IMMUTABLE );
    continue;
    }
   daqp_add_constraint( work , id , lm[ q ] );
   if( work->sing_ind != DAQP_EMPTY_IND ) {
    daqp_remove_constraint( work , work->n_active - 1 );
    work->sing_ind = DAQP_EMPTY_IND;
    DAQP_SET_MUTABLE( id );
    }
   else
    if( DAQP_IS_IMMUTABLE( id ) )
     --nfree;
   }
  if( nfree <= 0 )  // no degree of freedom left
   break;
  start = end;
  }

 return( thaw( exitflag ) );

 }  // end( HQPDAQPSolver::solve_levels )

/*--------------------------------------------------------------------------*/
// the LDP of the current level, the rows up to end, solved again centered
// at its solution, d <- d - M u and u <- 0, until a step is small, as the
// proximal point method does: the limit is a solution of the level without
// the regularization, and the multipliers of the last solve are those of
// that level; at the end d and u are moved back; returns true if the steps
// have converged, false if no row of the level is violated (the
// multipliers then carry the regularization) or if they have not

bool HQPDAQPSolver::proximal( int end , int & iters )
{
 auto & d = *f_daqp;
 DAQPWorkspace * work = & d.work;
 const int n = work->n;
 const c_float tol = work->settings->primal_tol;
 auto & c = d.center;
 c.assign( n , 0 );

 // d <- d - sg M v on the rows up to end
 const auto shift = [ & ]( const c_float * v , c_float sg ) {
  for( int j = 0 ; j < end ; ++j ) {
   if( d.zero[ j ] )
    continue;
   const c_float * Mj = work->M + std::size_t( j ) * n;
   c_float val = 0;
   for( int l = 0 ; l < n ; ++l )
    val += Mj[ l ] * v[ l ];
   val *= sg;
   work->dupper[ j ] -= val;
   work->dlower[ j ] -= val;
   }
  work->reuse_ind = 0;  // the right-hand side of the working set changes
  };

 bool converged = false;
 c_float cn = 0;
 for( int it = 0 ; it < kMaxProx ; ++it ) {
  bool violated = false;
  for( int i = 0 ; i < work->n_active ; ++i )
   if( DAQP_IS_SOFT( work->WS[ i ] ) &&
       ( std::abs( daqp_soft_slack( work , i ) ) > tol ) ) {
    violated = true;
    break;
    }
  if( ! violated )
   break;
  shift( work->u , 1 );
  c_float un = 0;
  cn = 0;
  for( int l = 0 ; l < n ; ++l ) {
   un += work->u[ l ] * work->u[ l ];
   c[ l ] += work->u[ l ];
   cn += c[ l ] * c[ l ];
   work->u[ l ] = 0;
   }
  if( ( it > 0 ) && ( un <= kProxStep * cn ) ) {
   converged = true;
   break;
   }
  const int flag = daqp_ldp( work );
  iters += work->iterations;
  if( ( flag < 0 ) || ( iters >= work->settings->iter_limit ) ) {
   if( flag < 0 )
    std::fill( work->u , work->u + n , 0 );
   break;
   }
  }
 if( cn > 0 ) {
  shift( c.data() , -1 );
  for( int l = 0 ; l < n ; ++l )
   work->u[ l ] += c[ l ];
  }
 return( converged );

 }  // end( HQPDAQPSolver::proximal )

/*--------------------------------------------------------------------------*/
// the rows of cand, on the face of the level just solved, frozen as
// equalities at the side where they are active (their slack, if any,
// already in the bound) and eliminated, as daqp_hiqp() of DAQP 0.12 does,
// together with the immutable rows of DAQP in the working set (the hard
// equality rows): each one taken by a Householder reflection that zeros it
// but in one coordinate, applied to u and to the rows not eliminated,
// those of the workspace being copied in d.Mh the first time; among those
// of cand the row with the largest residual relative to its norm is taken
// first (column pivoting), and a row whose residual is at most kDependent
// of its norm is implied by those before; then the coordinates taken are
// fixed at their values in u, which go to the bounds of the rows, and the
// LDP is left in the others, ||u||^2 being ||y||^2 + ||z||^2; the rows
// eliminated are immutable and out of the working set, where DAQP never
// puts them

void HQPDAQPSolver::freeze( const std::vector< int > & cand )
{
 auto & d = *f_daqp;
 DAQPWorkspace * work = & d.work;
 const int nc = work->n;
 const int m = d.m;

 // the rows to eliminate, out of the working set: the immutable ones of
 // DAQP first, in their order, then those of cand
 std::vector< int > el;
 int nseed = 0;
 for( int i = 0 ; i < work->n_active ; ++i ) {
  const int id = work->WS[ i ];
  if( ( d.fr[ id ] == kNone ) && DAQP_IS_IMMUTABLE( id ) ) {
   d.fr[ id ] = kSeed;
   el.push_back( id );
   ++nseed;
   }
  }
 for( const int id : cand ) {
  if( DAQP_IS_ACTIVE( id ) && DAQP_IS_LOWER( id ) )
   work->dupper[ id ] = work->dlower[ id ];
  else
   work->dlower[ id ] = work->dupper[ id ];
  DAQP_SET_IMMUTABLE( id );
  d.fr[ id ] = kFrozen;
  el.push_back( id );
  }
 if( el.empty() )
  return;
 for( const int id : el )
  DAQP_SET_INACTIVE( id );

 if( work->M == d.M0 ) {  // the first elimination: the rows copied
  d.Mh.assign( work->M , work->M + std::size_t( m ) * nc );
  work->M = d.Mh.data();
  d.gone.assign( m , 0 );
  }
 c_float * M = work->M;
 const auto row = [ & ]( int r ) { return( M + std::size_t( r ) * nc ); };
 const auto tail = [ & ]( const c_float * a , int p ) {
  c_float s = 0;
  for( int l = p ; l < nc ; ++l )
   s += a[ l ] * a[ l ];
  return( s );
  };
 const c_float dep = kDependent * kDependent;
 std::vector< c_float > nrm( el.size() );
 for( std::size_t q = 0 ; q < el.size() ; ++q )
  nrm[ q ] = tail( row( el[ q ] ) , 0 );

 int p = 0;
 for( ; p < nc ; ++p ) {
  // the next row: the first seed left, else the best one of cand
  int best = -1;
  c_float bval = 0;
  for( std::size_t q = 0 ; q < el.size() ; ++q ) {
   if( d.gone[ el[ q ] ] )
    continue;
   const c_float rel = nrm[ q ] > 0 ? tail( row( el[ q ] ) , p ) / nrm[ q ]
                                    : 0;
   if( int( q ) < nseed ) {
    if( rel <= dep ) {  // implied
     d.gone[ el[ q ] ] = 1;
     continue;
     }
    best = int( q );
    bval = rel;
    break;
    }
   if( rel > bval ) {
    bval = rel;
    best = int( q );
    }
   }
  if( ( best < 0 ) || ( bval <= dep ) )
   break;
  d.gone[ el[ best ] ] = 1;

  // the reflection of coordinate nfixed + p, on [ p , nc )
  const c_float * a = row( el[ best ] );
  const int len = nc - p;
  const c_float s = std::sqrt( tail( a , p ) );
  d.voff.push_back( d.V.size() );
  d.V.resize( d.V.size() + len );
  c_float * v = d.V.data() + d.voff.back();
  v[ 0 ] = a[ p ] > 0 ? a[ p ] + s : a[ p ] - s;
  for( int l = p + 1 ; l < nc ; ++l )
   v[ l - p ] = a[ l ];
  const c_float t = 1 / ( s * ( s + std::abs( a[ p ] ) ) );
  d.tau.push_back( t );
  const auto reflect = [ & ]( c_float * x ) {
   c_float dot = 0;
   for( int l = 0 ; l < len ; ++l )
    dot += v[ l ] * x[ l ];
   dot *= t;
   for( int l = 0 ; l < len ; ++l )
    x[ l ] -= dot * v[ l ];
   };
  reflect( work->u + p );
  for( int r = 0 ; r < m ; ++r )
   if( ! d.gone[ r ] )
    reflect( row( r ) + p );
  }

 // those of cand left are implied by the others
 for( std::size_t q = nseed ; q < el.size() ; ++q )
  if( ! d.gone[ el[ q ] ] ) {
   d.gone[ el[ q ] ] = 1;
   d.fr[ el[ q ] ] = kImplied;
   }
 if( p == 0 )
  return;

 // the coordinates [ 0 , p ) fixed at u, the bounds moved by their part of
 // each row, the rows on the others
 const int nz = nc - p;
 for( int r = 0 ; r < m ; ++r ) {
  c_float * a = row( r );
  c_float sh = 0;
  for( int l = 0 ; l < p ; ++l )
   sh += a[ l ] * work->u[ l ];
  work->dupper[ r ] -= sh;
  work->dlower[ r ] -= sh;
  std::memmove( M + std::size_t( r ) * nz , a + p , nz * sizeof( c_float ) );
  }
 work->u += p;
 work->n = nz;
 d.nfixed += p;

 }  // end( HQPDAQPSolver::freeze )

/*--------------------------------------------------------------------------*/
// DAQP takes its tolerance on the rows normalized in the metric of the
// Hessian, a_i R^{-1} / || a_i R^{-1} ||, i.e., on the violation of row i
// divided by || a_i R^{-1} ||, which is at most || a_i || / sqrt( min_j h_j
// ): dblFAccSol times sqrt( min_j h_j ) bounds the violation of each row by
// dblFAccSol times its norm, whatever the weight of the regularization

double HQPDAQPSolver::primal_tol( void ) const
{
 const auto & h = f_daqp->h;
 if( h.empty() )
  return( f_primal_tol );
 return( f_primal_tol * std::sqrt( *std::min_element( h.begin() ,
                                                      h.end() ) ) );
 }

/*--------------------------------------------------------------------------*/
// the rows of M of the changed rows formed again as DAQP forms them, M_i =
// a_i R^{-1} normalized, a row that DAQP takes as empty being ignored as it
// does; the working set is emptied, since its factorization may involve
// them, and the marks of the rows in it are kept for the next solve

void HQPDAQPSolver::update_rows( void )
{
 auto & d = *f_daqp;
 auto & w = d.work;
 if( ! w.RinvD ) {  // the Hessian not diagonal, the whole matrix
  daqp_update_ldp( DAQP_UPDATE_M , & w , & d.qp );
  return;
  }

 const int n = d.n;
 for( int i = 0 ; i < d.m ; ++i ) {
  if( ! d.chg[ i ] )
   continue;
  const c_float * a = d.A.data() + std::size_t( i ) * n;
  c_float * Mi = w.M + std::size_t( i ) * n;
  c_float s = 0;
  for( int j = 0 ; j < n ; ++j ) {
   Mi[ j ] = a[ j ] * w.RinvD[ j ];
   s += Mi[ j ] * Mi[ j ];
   }
  // an empty row is ignored by DAQP, marked as it marks them
#ifdef DAQP_ZERO_ROW
   const bool was_empty = w.sense[ i ] & DAQP_ZERO_ROW;
#else
   const bool was_empty = ( w.sense[ i ] == DAQP_IMMUTABLE );
#endif
  if( s < w.settings->zero_tol ) {
   w.scaling[ i ] = 1;
   if( ! was_empty )
#ifdef DAQP_ZERO_ROW
     w.sense[ i ] = DAQP_ZERO_ROW_MARK( w.sense[ i ] );
#else
     w.sense[ i ] = DAQP_IMMUTABLE;
#endif
   continue;
   }
  const c_float sc = 1 / std::sqrt( s );
  for( int j = 0 ; j < n ; ++j )
   Mi[ j ] *= sc;
  w.scaling[ i ] = sc;
  if( was_empty )  // daqp_update_ldp() marks it again from its bounds
#ifdef DAQP_ZERO_ROW
    w.sense[ i ] = DAQP_ZERO_ROW_SENSE( w.sense[ i ] );
#else
    w.sense[ i ] = 0;
#endif
  }
 reset_daqp_workspace( & w );

 }  // end( HQPDAQPSolver::update_rows )

/*--------------------------------------------------------------------------*/
/*----------------------- End File HQPDAQPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
