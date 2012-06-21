MODULE YOMSSA


#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M,parameter:: maxscans=4
character*20 C_SSA_type
character*80 C_logfile
character*80 C_namlis
character*80 C_fg_fields
character*80 C_orography
character*80 C_persistence
character*80 C_climate
character*80 C_cmafile_in
character*80 C_cmafile_out
character*80 C_reference
character*80 C_output_field
character*80 C_fdb_output
character*80 C_plotdata
character*4 CNMEXP
INTEGER_M :: Ngrib_debug
INTEGER_M :: Ngrib_encode_bits
INTEGER_M :: model_id
INTEGER_M :: Nreject_limits(7)
INTEGER_M :: NANTIM
INTEGER_M :: NANDAT
INTEGER_M :: NANCLASS
INTEGER_M :: NANTYPE
INTEGER_M :: nmaxscan
INTEGER_M :: N_OISET
INTEGER_M :: NTBMAR
INTEGER_M :: NTFMAR
logical L_expanded_grid
logical L_use_sdepth_obs
logical L_use_sfall_obs
logical L_use_t2m_obs
logical L_use_rh2m_obs
logical L_use_obs
logical L_use_fg_field
logical L_plotfields
logical L_plotobs
logical L_fdb
logical L_debug
logical L_use_melting
logical L_field_print
logical LSMASK_from_climate
logical L_use_reference
logical L_feedback
logical L_snow_analysis
logical L_t2m_analysis
logical L_rh2m_analysis
logical L_sst_analysis
logical L_geo
logical L_makeice
logical L_OI
logical L_SNOW_DEPTH_ANA
logical L_USE_SNOW_CLIMATE
REAL_B :: OBNLAT
REAL_B :: OBSLAT
REAL_B :: OBWLON
REAL_B :: OBELON
REAL_B :: RMIN_period
REAL_B :: RMAX_period
REAL_B :: RDINLAT
REAL_B :: RDISLAT
REAL_B :: RDIWLON
REAL_B :: RDIELON
REAL_B :: RDINCNLAT
REAL_B :: RDINCSLAT
REAL_B :: RDINCWLON
REAL_B :: RDINCELON
REAL_B :: RDINCTOL
REAL_B :: RH2M_MIN
REAL_B :: RH2M_MAX
REAL_B :: SCAN_RAD_2M(maxscans)
REAL_B :: sigmaB
REAL_B :: sigmaO
REAL_B :: Tol_T
REAL_B :: Tol_RH
END MODULE YOMSSA
