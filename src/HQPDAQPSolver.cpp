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
     ( par != dblZeroReg ) ) {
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
 // (the bounds of an equality row are around its value [see
 // solve_levels()], whence their middle)
 const auto shifted = [ & ]( int i ) {
  const c_float u = ( d.bl[ i ] == d.bu[ i ] ) ?
                    ( d.work.dupper[ i ] + d.work.dlower[ i ] ) / 2 :
                    d.work.dupper[ i ];
  return( u / d.work.scaling[ i ] - d.bu[ i ] );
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
  if( f_log && f_verb )
   *f_log << "HQPDAQPSolver: level " << std::setw( 3 ) << p << " value "
          << std::setprecision( 12 ) << v_val.back() << std::endl;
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
// of its equality rows go to its value up to the primal tolerance, rather
// than only that of the side the row violates, so that its slack is fixed,
// as in an HQPSolver, and the next levels cannot reduce it; each level
// starts from its rows marked active by the previous solve; returns the
// exit flag, with iters the iterations of all the levels

int HQPDAQPSolver::solve_levels( int & iters )
{
 auto & d = *f_daqp;
 DAQPWorkspace * work = & d.work;
 const int n = work->n;
 const int nh = int( d.bp.size() );
 const c_float tol = work->settings->primal_tol;
 iters = 0;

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
 int nfree = n;
 std::vector< int > ws , ord;
 std::vector< c_float > lm;
 for( int h = 1 ; h < nh ; ++h ) {
  const int end = d.bp[ h ];
  work->m = end;

  // the rows of the level, soft, those of the working set added; an empty
  // row keeps the mark of DAQP [see update_rows()]; an equality one is not
  // immutable, as DAQP makes it from its bounds, so that once its slack is
  // fixed it can leave the working set for a row of a lower level that it
  // makes dependent, rather than the lower level being found infeasible
  for( int j = start ; j < end ; ++j ) {
   if( d.zero[ j ] )
    continue;
   work->sense[ j ] &= ~( DAQP_IMMUTABLE | DAQP_AUTO_EQUALITY );
   DAQP_SET_SOFT( j );
   if( DAQP_IS_ACTIVE( j ) ) {
    daqp_add_constraint( work , j , DAQP_IS_LOWER( j ) ? -1.0 : 1.0 );
    if( work->sing_ind != DAQP_EMPTY_IND ) {  // dependent: left out
     DAQP_SET_INACTIVE( j );
     DAQP_SET_MUTABLE( j );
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
   work->settings->cycle_tol = 10 * std::max( work->settings->cycle_tol ,
                                              1 );
   exitflag = daqp_ldp( work );
   iters += work->iterations;
   }
  work->settings->cycle_tol = cycle_tol;
  if( exitflag < 0 )
   break;
  if( iters >= work->settings->iter_limit ) {
   exitflag = DAQP_EXIT_ITERLIMIT;
   break;
   }

  // the slacks fixed: an inequality row at its violation, if any, an
  // equality row at its value M_i u on both sides, up to the primal
  // tolerance, without which the rows that put x on the boundary of a hard
  // row may make the next level infeasible by the rounding of DAQP
  for( int i = 0 ; i < work->n_active ; ++i ) {
   const int id = work->WS[ i ];
   if( ( id < start ) || ( d.qp.blower[ id ] == d.qp.bupper[ id ] ) )
    continue;
   const c_float sl = daqp_soft_slack( work , i );
   if( sl > tol )
    work->dupper[ id ] += sl;
   }
  for( int j = start ; j < end ; ++j )
   if( ( d.qp.blower[ j ] == d.qp.bupper[ j ] ) && ( ! d.zero[ j ] ) ) {
    const c_float * Mj = work->M + std::size_t( j ) * n;
    c_float val = 0;
    for( int l = 0 ; l < n ; ++l )
     val += Mj[ l ] * work->u[ l ];
    work->dupper[ j ] = val + tol;
    work->dlower[ j ] = val - tol;
    }

  for( int j = start ; j < end ; ++j )
   if( ! d.zero[ j ] )
    DAQP_SET_HARD( j );
  if( h == nh - 1 )
   break;

  // the working set again, now all hard: first the rows of the levels
  // above, which are independent, then those of this level as long as
  // they are independent of them, a dependent one left out (and mutable)
  // rather than a row above, which may be needed by the next levels
  ws.assign( work->WS , work->WS + work->n_active );
  lm.assign( work->lam_star , work->lam_star + work->n_active );
  ord.resize( ws.size() );
  for( std::size_t q = 0 ; q < ord.size() ; ++q )
   ord[ q ] = int( q );
  std::stable_partition( ord.begin() , ord.end() ,
                         [ & ]( int q ) { return( ws[ q ] < start ); } );
  reset_daqp_workspace( work );
  nfree = n;
  for( const int q : ord ) {
   const int id = ws[ q ];
   if( work->n_active >= n ) {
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

 if( exitflag > 0 )
  ldp2qp_solution( work );
 work->state |= DAQP_UPDATE_d;  // the levels have moved d
 return( exitflag );

 }  // end( HQPDAQPSolver::solve_levels )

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
