/*--------------------------------------------------------------------------*/
/*-------------------------- File HQPSolver.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the HQPSolver class, a Solver for the hierarchical
 * (lexicographic) Quadratic Program of an HQPBlock.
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
#include <chrono>
#include <cmath>
#include <iomanip>
#include <memory>

#include "HQPSolver.h"
#include "Objective.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register HQPSolver in the Solver factory

SMSpp_insert_in_factory_cpp_0( HQPSolver );

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

// the value of the Objective of b and of its sub-Blocks at the values of
// their Variable, each weighted as a Solver attached to b weights it [see
// Block::get_objective_weight()], w being the weight of b
double objective_value( Block * b , double w = 1 )
{
 double v = 0;
 if( auto ro = dynamic_cast< RealObjective * >( b->get_objective() ) ) {
  ro->compute();
  v = w * ro->value();
  }
 for( auto sb : b->get_nested_Blocks() )
  v += objective_value( sb , w * sb->get_objective_weight() );
 return( v );
 }

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*---------------------- CONSTRUCTOR AND DESTRUCTOR ------------------------*/
/*--------------------------------------------------------------------------*/

HQPSolver::~HQPSolver()
{
 drop_inner();
 delete f_bsc;
 for( auto el : v_Cfg )
  delete el;
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void HQPSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 drop_inner();
 Solver::set_Block( block );
 v_stat.clear();
 v_xl.clear();
 v_vl.clear();
 v_wl.clear();
 v_val.clear();
 f_status = kUnEval;

 if( f_Block )
  create_inner();
 }

/*--------------------------------------------------------------------------*/

void HQPSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intProxCenter ):
   f_prox = value ? 1 : 0;
   break;
  case( intRelaxLower ):
   f_relax = value ? 1 : 0;
   break;
  case( intLevelScale ):
   f_scale = ( value == 2 ) ? 2 : ( value ? 1 : 0 );
   break;
  case( intOneInner ):
   f_one = value ? 1 : 0;
   break;
  case( intMergeZero ):
   if( ( value < 0 ) || ( value > 2 ) )
    throw( std::invalid_argument( "HQPSolver::set_par: intMergeZero "
                                  "must be 0, 1 or 2" ) );
   f_merge = value;
   break;
  case( intLogVerb ):
   f_verb = value;
   break;
  default:
   Solver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void HQPSolver::set_par( idx_type par , double value )
{
 if( ( par != dblSlackTol ) && ( par != dblSlackRelTol ) &&
     ( par != dblMergeTol ) ) {
  Solver::set_par( par , value );
  return;
  }
 if( ! ( value >= 0 ) )
  throw( std::invalid_argument( "HQPSolver::set_par: negative " +
                                dbl_par_idx2str( par ) ) );
 if( par == dblMergeTol )
  f_mtol = value;
 else
  ( par == dblSlackTol ? f_tol : f_rel ) = value;
 }

/*--------------------------------------------------------------------------*/

void HQPSolver::set_par( idx_type par , std::string && value )
{
 if( par != strInnerBSC ) {
  Solver::set_par( par , std::move( value ) );
  return;
  }

 BlockSolverConfig * cfg = nullptr;
 if( ! value.empty() ) {
  auto c = Configuration::deserialize( value );
  cfg = dynamic_cast< BlockSolverConfig * >( c );
  if( ! cfg ) {
   delete c;
   throw( std::invalid_argument( "HQPSolver::set_par: unable to create a "
                                 "BlockSolverConfig out of " + value ) );
   }
  }

 drop_inner();
 delete f_bsc;
 f_bsc = cfg;
 f_bsc_name = std::move( value );

 if( f_Block )
  create_inner();
 }

/*--------------------------------------------------------------------------*/

void HQPSolver::set_par( idx_type par , std::vector< int > && value )
{
 if( par != vintLevelBSCfg ) {
  Solver::set_par( par , std::move( value ) );
  return;
  }

 if( value == v_LevelBSCfg )  // the inner Solvers keep their state
  return;

 drop_inner();
 v_LevelBSCfg = std::move( value );

 if( f_Block )
  create_inner();
 }

/*--------------------------------------------------------------------------*/

void HQPSolver::set_par( idx_type par , std::vector< std::string > && value )
{
 if( par != vstrInnerCfg ) {
  Solver::set_par( par , std::move( value ) );
  return;
  }

 if( value == v_FCfg )  // the inner Solvers keep their state
  return;

 std::vector< Configuration * > cfg( value.size() , nullptr );
 for( Index i = 0 ; i < cfg.size() ; ++i )
  if( ! ( cfg[ i ] = Configuration::deserialize( value[ i ] ) ) ) {
   for( auto el : cfg )
    delete el;
   throw( std::invalid_argument( "HQPSolver::set_par: unable to create a "
                                 "Configuration out of " + value[ i ] ) );
   }

 drop_inner();
 for( auto el : v_Cfg )
  delete el;
 v_Cfg = std::move( cfg );
 v_FCfg = std::move( value );

 if( f_Block )
  create_inner();
 }

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

int HQPSolver::compute( bool changedvars )
{
 lock();

 // the lock is released also when an inner Solver throws
 struct Release
 {
  HQPSolver * s;
  ~Release() { s->unlock(); }
  } release{ this };

 // the levels zero at the previous compute(), all of their slacks within
 // dblMergeTol, which intMergeZero merges into the next ones
 std::vector< char > was_zero;
 if( f_merge )
  for( std::size_t p = 0 ; p < v_vl.size() ; ++p ) {
   double mx = 0;
   for( double v : v_vl[ p ] )
    mx = std::max( mx , std::abs( v ) );
   for( double w : v_wl[ p ] )
    mx = std::max( mx , w );
   was_zero.push_back( ( p < v_stat.size() ) && ( v_stat[ p ] == kOK ) &&
                       ( mx <= f_mtol ) );
   }

 v_prev = std::move( v_obj );

 // the inner Solvers dropped by an NBModification are created anew
 if( v_inner.empty() )
  create_inner();

 auto hb = dynamic_cast< HQPLevelBlock * >( f_Block );
 if( ( ! hb ) || v_inner.empty() || ( ! hb->get_num_levels() ) ) {
  v_stat.clear();
  v_xl.clear();
  v_vl.clear();
  v_wl.clear();
  v_obj.clear();
  v_val.clear();
  return( f_status = kError );
  }

 // the Block is lock()-ed only while it is changed, since the inner Solver
 // has to read_lock() it in its compute()
 const bool owned = hb->is_owned_by( f_id );
 auto lock_block = [ & ]() {
  if( ( ! owned ) && ( ! hb->lock( f_id ) ) )
   throw( std::runtime_error( "HQPSolver::compute: unable to lock the "
                              "Block" ) );
  };
 auto unlock_block = [ & ]() {
  if( ! owned )
   hb->unlock( f_id );
  };

 const int verb = f_verb;
 const Index P = hb->get_num_levels();

 f_iter = 0;
 auto hq = dynamic_cast< HQPBlock * >( hb );
 bool merge = ! was_zero.empty();
 for( bool redo = true ; redo ; merge = false ) {
  redo = false;
  v_stat.clear();
  v_xl.clear();
  v_vl.clear();
  v_wl.clear();
  v_obj.clear();
  v_val.clear();

  lock_block();
  hb->reset_levels( f_relax );
  hb->set_center( {} );
  unlock_block();

  // the levels merged into the next one to be solved: with intMergeZero,
  // a level zero at the previous compute() (all of them with 2, those of
  // the leading run with 1), not the last one, is not solved, its slacks
  // fixed at 0 (and its rows enforced) in the next level [see
  // HQPLevelBlock::skip_level()]; if the next level then fails, e.g.,
  // infeasible as the merged level is not zero any longer, the cascade is
  // solved anew without merging
  std::vector< Index > pend;
  Index nmerged = 0;

  f_status = kOK;
  for( Index p = 0 ; p < P ; ++p ) {
   if( merge && ( p + 1 < P ) && ( p < was_zero.size() ) && was_zero[ p ] &&
       ( ( f_merge == 2 ) || ( p == nmerged ) ) ) {
    lock_block();
    const bool skipped = hb->skip_level( f_tol , eModBlck );
    unlock_block();
    if( skipped ) {
     pend.push_back( p );
     ++nmerged;
     if( f_log && verb )
      *f_log << "HQPSolver: level " << std::setw( 3 ) << p
             << " merged into the next one" << std::endl;
     continue;
     }
    merge = false;  // not supported by the Block
    }

   const auto start = std::chrono::steady_clock::now();
   const auto iter0 = f_iter;
   const auto sep0 = hq ? hq->get_num_separations() : 0;

   // the inner Solver of a level is created the first time the level is
   // solved, and it loads the HQPBlock as it is then; with intOneInner,
   // that of the first level with the same BlockSolverConfig solves all
   // the levels that have it
   Index k = p;
   if( f_one ) {
    const int c = level_BSCfg( p );
    k = 0;
    while( level_BSCfg( k ) != c )
     ++k;
    }
   if( v_inner.size() <= p )
    v_inner.resize( p + 1 , nullptr );
   if( ! v_inner[ k ] )
    v_inner[ k ] = new_inner( k );

   auto inner = v_inner[ k ];
   if( ! inner ) {
    v_stat.push_back( kError );
    f_status = kError;
    if( f_log && verb )
     *f_log << "HQPSolver: level " << p << " has no inner Solver"
            << std::endl;
    break;
    }

   // the scale of the level, from the value of its Objective (the slacks
   // and the regularization) in the previous compute(), computed at the
   // solution rather than asked to the inner Solver, whose bounds may be
   // something else (e.g., those of the dual of a Lagrangian one)
   const auto scale_of = []( double v ) {
    return( ( v > 1e-10 ) && ( v < Inf< double >() ) ? 1 / v : 1.0 );
    };
   const bool known = ( p < v_prev.size() );
   double scale = 1;
   if( f_scale ) {
    lock_block();
    if( known )
     scale = scale_of( v_prev[ p ] );
    else
     if( f_scale == 2 ) {
      // the value of the slacks of the levels up to p at the current x,
      // that of the previous level, at which level p starts
      double v0 = 0;
      Vec_double v , w;
      for( Index q = 0 ; q <= p ; ++q )
       v0 += hb->level_slacks( q , v , w );
      scale = scale_of( v0 );
      }
    hb->set_objective_scale( scale );
    unlock_block();
    }

   int st = inner->compute();
   f_iter += inner->get_elapsed_iterations();

   // the first time, a level whose value is below a tenth of that at which
   // it has been scaled is solved again at its scale, starting from the
   // solution just found, which is kept if the inner Solver fails there
   const auto solved = [ & ]( int s ) {
    return( ( s >= kOK ) && ( s < kError ) && inner->has_var_solution() );
    };
   bool kept = false;
   if( f_scale && ( ! known ) && solved( st ) ) {
    lock_block();
    inner->get_var_solution();
    const double v = objective_value( hb ) / scale;
    Vec_double x0;
    hb->get_x_values( x0 );
    unlock_block();
    if( scale_of( v ) > 10 * scale ) {
     scale = scale_of( v );
     lock_block();
     hb->set_objective_scale( scale );
     unlock_block();
     const int st0 = st;
     st = inner->compute();
     f_iter += inner->get_elapsed_iterations();
     if( ! solved( st ) ) {
      if( f_log && verb )
       *f_log << "HQPSolver: level " << p << " solved again at its scale "
              << "with status " << st << ", the first solution kept"
              << std::endl;
      st = st0;
      kept = true;
      lock_block();
      hb->set_x_values( x0 );
      unlock_block();
      }
     }
    }
   if( ( ! pend.empty() ) && ( ( st != kOK ) || ( ( ! kept ) &&
                                                  ( ! solved( st ) ) ) ) ) {
    if( f_log && verb )
     *f_log << "HQPSolver: level " << p << " with the merged ones stopped "
            << "with status " << st << ", the cascade anew" << std::endl;
    redo = true;
    break;
    }
   for( std::size_t q = 0 ; q < pend.size() ; ++q )
    v_stat.push_back( st );
   v_stat.push_back( st );
   if( ( ! kept ) && ( ! solved( st ) ) )
   {
    f_status = ( ( st >= kOK ) && ( st < kError ) ) ? kError : st;
    if( f_log && verb )
     *f_log << "HQPSolver: level " << std::setw( 3 ) << p << " status "
            << std::setw( 3 ) << st << " stopped" << std::endl;
    break;
    }
   if( ( st != kOK ) && ( f_status == kOK ) )
    f_status = st;

   lock_block();
   if( ! kept )
    inner->get_var_solution();

   // a loop of cuts stopped before the cuts converged is no solution
   if( hq && ( st == kOK ) && ( ! hq->cut_rows_hold() ) ) {
    v_stat.back() = st = kStopIter;
    if( f_status == kOK )
     f_status = kStopIter;
    if( f_log && verb )
     *f_log << "HQPSolver: level " << p << ": the cuts of the nonlinear "
            << "hard rows have not converged" << std::endl;
    }

   Vec_double x;
   hb->get_x_values( x );
   Vec_double v , w;
   for( const Index q : pend ) {  // the merged levels, at the same x
    if( f_scale )
     v_obj.push_back( 0 );
    v_val.push_back( hb->level_slacks( q , v , w ) );
    v_vl.push_back( std::move( v ) );
    v_wl.push_back( std::move( w ) );
    v_xl.push_back( x );
    }
   pend.clear();

   if( f_scale )
    v_obj.push_back( objective_value( hb ) / scale );
   v_val.push_back( hb->level_slacks( p , v , w ) );
   v_vl.push_back( std::move( v ) );
   v_wl.push_back( std::move( w ) );

   if( f_log && verb ) {
    *f_log << "HQPSolver: level " << std::setw( 3 ) << p << " status "
           << std::setw( 3 ) << st << " value " << std::setprecision( 12 )
           << v_val.back() << " iter " << f_iter - iter0;
    if( hq )
     *f_log << " passes " << hq->get_num_separations() - sep0 << " lazy "
            << hq->get_lazy_rows().size() << " cuts "
            << hq->get_cut_rows().size();
    if( hq && hq->has_implied() )
     *f_log << " implied " << hq->get_implied_rows().size();
    const std::chrono::duration< double > t =
     std::chrono::steady_clock::now() - start;
    *f_log << " time " << t.count() << std::endl;
    }

   if( p + 1 < P ) {
    if( f_prox )
     hb->set_center( x );
    hb->next_level( f_tol , eModBlck , f_rel );
    }
   v_xl.push_back( std::move( x ) );
   unlock_block();
   }
  }  // end( for( redo ) )

 if( f_scale ) {
  lock_block();
  hb->set_objective_scale( 1 );
  unlock_block();
  }

 return( f_status );

 }  // end( HQPSolver::compute )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

void HQPSolver::get_var_solution( Configuration * solc )
{
 auto hb = dynamic_cast< HQPLevelBlock * >( f_Block );
 if( ( ! hb ) || v_xl.empty() )
  return;

 // a fixed slack only takes the value it is fixed at
 hb->set_x_values( v_xl.back() );
 for( Index p = 0 ; p < v_xl.size() ; ++p )
  hb->set_slack_values( p , v_vl[ p ] , v_wl[ p ] );
 }  // end( HQPSolver::get_var_solution )

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/
// the inner Solver of level 0; those of the other levels are created by
// compute()

void HQPSolver::create_inner( void )
{
 if( auto s = new_inner() )
  v_inner.push_back( s );
 }

/*--------------------------------------------------------------------------*/

int HQPSolver::level_BSCfg( Index p ) const
{
 if( ( p < v_LevelBSCfg.size() ) && ( v_LevelBSCfg[ p ] >= 0 ) &&
     ( v_LevelBSCfg[ p ] < int( v_Cfg.size() ) ) )
  if( dynamic_cast< BlockSolverConfig * >( v_Cfg[ v_LevelBSCfg[ p ] ] ) )
   return( v_LevelBSCfg[ p ] );
 return( -1 );
 }

/*--------------------------------------------------------------------------*/
// the first Solver of the BlockSolverConfig of level p that is in the
// factory, or else the first that the resolver builds [see
// SMSpp_first_available()], with its ComputeConfig (if any), attached to
// the Block; nullptr if there is none

Solver * HQPSolver::new_inner( Index p )
{
 const int k = level_BSCfg( p );
 auto bsc = k < 0 ? f_bsc : static_cast< BlockSolverConfig * >( v_Cfg[ k ] );
 if( ! ( f_Block && bsc ) )
  return( nullptr );

 const auto & names = bsc->get_SolverNames();
 const auto & cfgs = bsc->get_SolverConfigs();
 const auto i = SMSpp_first_available( names , Solver::has_Solver );
 if( i >= names.size() )
  return( nullptr );
 // deleted if anything throws before it is returned
 std::unique_ptr< Solver > s( Solver::new_Solver( names[ i ] ) );
 if( ( i < cfgs.size() ) && cfgs[ i ] )
  s->set_ComputeConfig( cfgs[ i ] );
 s->set_Block( f_Block );
 // after the ComputeConfig, which may create Solvers of its own that the
 // log is passed to (e.g., the inner Solver of a LagrangianDualSolver)
 if( f_log )
  s->set_log( f_log );
 return( s.release() );
 }

/*--------------------------------------------------------------------------*/

void HQPSolver::drop_inner( void )
{
 for( auto s : v_inner ) {
  if( ! s )
   continue;
  s->set_Block( nullptr );
  delete s;
  }
 v_inner.clear();
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File HQPSolver.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
