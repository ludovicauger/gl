SUBROUTINE setcomssa

#include "tsmbkind.h"

USE YOMIODSSA
USE YOMSSA
USE YOMSUR   , ONLY : NSNWSC   ,RMSNWS   ,RMXHDS   ,NSNDSC   ,&
            &RMSNDS   ,RMXHDF   ,RMXHSG   ,NSNFSC   ,RMSNFS   ,&
            &NMXSUR   ,NMXDEP   ,NOPASS   ,RDUMPF   ,NOSMOT
use yomnumc
USE COMPHY
USE COMANA   , ONLY : LSNWFG
USE YOMOBSSTAT, ONLY : JP_CDTOC
use yomiod, only : nin, nout, namlis, nstderr
use yomcmhdr, only : NCDTOC
use yomct0, only : NCYCLE
use yomsst, only : lssmidata,lsstnmc,lfgcheck1,licenmc


IMPLICIT NONE


!**** SUBROUTINE SETCOM - DEFINE GENERAL COMMON VARIABLES

!     SAMI SAARINEN   ECMWF    29/11/95 (revised for snow analysis and F90)


!     PURPOSE
!     -------

!        DEFINE COMMON VARIABLES FOR SNOW ANALYSIS

!**   INTERFACE
!     ---------

!        SETCOM IS CALLED FROM SUBROUTINE AASSA

!     METHOD
!     ------

!       COMMON VARIABLES FOR SNOW ANALYSIS ARE DEFINED.


!-----------------------------------------------------------------------


#include "mp.h"


!-----------------------------------------------------------------------

! === END OF INTERFACE BLOCK ===
REAL_B :: ZGWOSW, ZDEN
logical LL_read_namelist
logical LL_INCREMENTAL_RUN
logical LL_CANARI_RUN
INTEGER_M :: j


!-----------------------------------------------------------------------


call SUINOUT              ! From OBSPROC

NDEVNULL = 60 ! /dev/null
!     NULOUT = 0    ! stderr
NULOUT = 6
!     NSTDERR = NULOUT
NSTDERR = 0
NAMLIS = 4    ! NAMELIST ("fort.4" )
NIN    = 5    ! stdin
!     NOUT   = 6    ! stdout
NOUT   = 9
NIOPLOT = 24
NIOCMA  = -1  ! via PBOPEN
NIOGEO  = 25

NTBMAR = NMDI
NTFMAR = NMDI

C_SSA_type    = 'NOT DEF.'

C_logfile     = '-'
C_namlis      = 'NAMLIS'
C_fg_fields   = 'FG_FIELDS'
C_orography   = 'OROGRAPHY'
C_persistence = 'PERSISTENCE'
C_climate     = 'CLIMATE'
C_cmafile_in  = 'CMA.in'
C_cmafile_out = 'CMA.out'
C_fdb_output  = 'FDB_OUTPUT'
C_output_field= 'PLOTFIELDS'
C_plotdata    = 'PLOTDATA'
Ngrib_debug   = 0
L_expanded_grid = .FALSE.

L_snow_analysis = .FALSE.
L_t2m_analysis  = .FALSE.
L_rh2m_analysis = .FALSE.
L_SNOW_DEPTH_ANA = .TRUE.
L_USE_SNOW_CLIMATE = .FALSE.

L_geo = .TRUE.

OBNLAT =  90
OBSLAT = -90
OBWLON =-180
OBELON = 180

Nreject_limits(:) = 0
Nreject_limits(1) = 1
Nreject_limits(7) = 1

NANDAT = 0
NANTIM = 0
NANCLASS = 1 ! Operations "od"
NANTYPE  = 5 ! 3D-var
CNMEXP='    '
RMIN_period =  0
RMAX_period = 24

nmaxscan = 1
N_OISET = 50

Ngrib_encode_bits = 16
model_id = 0 ! Means: Don't alter the value of KSEC1(3) already in GRIB-file

!--   After 29/1/1998, modules are present, so why not do it correctly:
model_id = NCYCLE ! From IFS module/yomct0.F

RH2M_MIN = _ZERO_
RH2M_MAX = 100.5_JPRB
SCAN_RAD_2M(1) = 700000
SCAN_RAD_2M(2) = 500000
SCAN_RAD_2M(3) = 300000
SCAN_RAD_2M(4) = 100000

L_use_sdepth_obs = .TRUE.
L_use_sfall_obs = .TRUE.
L_use_t2m_obs = .TRUE.
L_use_rh2m_obs = .TRUE.
L_use_obs = .TRUE.
L_use_fg_field = .FALSE.
L_fdb = .TRUE.
L_plotfields = .FALSE.
L_plotobs = .FALSE.
L_debug = .FALSE.
L_use_melting = .TRUE.
L_feedback = .FALSE.

L_field_print = .FALSE.
RDINLAT=-1
RDISLAT=1
RDIWLON=1
RDIELON=-1

RDINCNLAT=90
RDINCSLAT=-90
RDINCWLON=-180
RDINCELON=180
RDINCTOL=0
RDINCTOL=abs(huge(RDINCTOL))

LSMASK_from_climate = .FALSE.

L_use_reference = .FALSE.
C_reference = '/dev/null'

L_OI = .false.
L_makeice = .true.

sigmaB = -1
sigmaO = -1
Tol_T  = 3._JPRB
Tol_RH = 3._JPRB

lssmidata = .true.
lsstnmc = .true.
lfgcheck1 = .true.
licenmc = .false.



!*       1.       COMPHY - PHYSICAL CONSTANTS
!                 ---------------------------

!*          1.1   PI AND DEGREE/RADIAN CONVERSION
110 CONTINUE
r_RPI=_TWO_*ASIN(_ONE_)
RTWOPI=r_RPI*_TWO_
RPIO2=r_RPI/_TWO_
RDIANS=r_RPI/180._JPRB
RDTODG=_ONE_/RDIANS
!--      rdtodg = 57.2957795100000D0

!*          1.2   RADIUS AND ANGULAR VELOCITY OF EARTH, ACCELERATION
!                 DUE TO GRAVITY
120 CONTINUE
r_REARTH=6.371E6_JPRB
r_OMEGA=.7292E-4_JPRB
G=9.80665_JPRB

!*          1.3   GAS CONSTANT AND SPECIFIC HEAT OF DRY AIR AND
!                 WATER VAPOUR
130 CONTINUE
RD=287.05_JPRB
RV=461.51_JPRB
CPD=1005.46_JPRB
CPV=1869.46_JPRB
VTMPC1=RV/RD-_ONE_
VTMPC2=CPV/CPD-_ONE_
RGOR=G/RD

!*          1.3.1 LAPSE RATE

131 CONTINUE
RLAPSE=0.0065_JPRB

!*          1.4   SATURATION VAPOUR PRESSURE CONSTANTS
140 CONTINUE
TMELT=273.16_JPRB
C1ES=610.78_JPRB
C2ES=C1ES*RD/RV
C3LES=17.269_JPRB
C3IES=21.875_JPRB
C4LES=35.86_JPRB
C4IES=7.66_JPRB

!*          1.5   RATIO OF GEOSTROPHIC TO SURFACE WIND OVER SEA,
!                 DENSITY OF AIR
150 CONTINUE
ZGWOSW=1.25_JPRB
ZDEN=0.11_JPRB
RCONST=ZGWOSW*ZDEN*r_OMEGA*_TWO_

!*          1.6   SIN AND COS OF ANGLE BETWEEN ACTUAL AND GEOSTROPHIC
!                 WINDS
160 CONTINUE
r_RSINAG=0.34_JPRB
r_RCOSAG=0.94_JPRB

!*          1.7   CONVERT FROM CENTIGRADE TO KELVIN AND MB TO PASCALS
170 CONTINUE
r_RKELVN=273.16_JPRB
RPSCAL=100._JPRB

!*          1.8   TIME CONSTANTS
180 CONTINUE
RYDAYS=365.2425_JPRB
RHRDAY=24._JPRB
RMINHR=60._JPRB
RHOUR=_ONE_/RMINHR
RHR03=180._JPRB

!*          1.9   SURFACE AND P.B.L CONSTANTS
190 CONTINUE

!--      CALL SUVDF
!--      CALL INIVDFS

RHOH2O=1000._JPRB
WSMAX=0.02_JPRB
WLMAX=0.0002_JPRB
CVLT=4._JPRB
RCIP    = 0.25_JPRB
RLAMDA  = 1.E-7_JPRB
RGAMA   = 1.E-10_JPRB
VORMIN  =  50._JPRB* 50
VORMAX  = 750._JPRB*750
RD1     = 0.072_JPRB
RD2     = 6._JPRB*RD1
RD3     = 6._JPRB*RD1
EPSF    = 0.1_JPRB
RCS     = 0.15_JPRB
RCD     = 0.70_JPRB
RCC     = 0.15_JPRB
WCR     = 0.6_JPRB*WSMAX
WPWP    = 0.3_JPRB*WSMAX
!*
!-----------------------------------------------------------------------

!        16.      SURFACE ANALYSIS PARAMETERS
!                 ---------------------------

1600 CONTINUE

!*          16.1  MAX. NO. OF SURFACE ANALYSIS REPORTS PER LAT. BAND
!                 AND MAX. NO. OF DATA PER MODEL ROW

1610 CONTINUE
NMXSUR   =   1000
NMXDEP   =    300

!*          16.3  NO. OF SUCCESSIVE CORRECTION SCANS AND ITS DISTANCES
!                 (SNOW ANALYSIS) AND MAX HEIGHT DIFFERENCE

1630 CONTINUE

!*          16.31 SNOW ANALYSIS WITH NO FIRST GUESS

1631 CONTINUE
NSNWSC   =      1
RMSNWS(1)= 333000._JPRB
RMSNWS(2)= 250000._JPRB
RMSNWS(3)= 200000._JPRB
RMXHDS   =    500._JPRB

!*          16.32 SNOW ANALYSIS WITH FIRST GUESS

1632 CONTINUE
NSNDSC   =      1
RMSNDS(1)= 250000._JPRB
RMSNDS(2)= 200000._JPRB
RMSNDS(3)= 150000._JPRB
RMXHSG   =    300._JPRB

NSNFSC   =      1
RMSNFS(1)= 250000._JPRB
RMSNFS(2)= 200000._JPRB
RMSNFS(3)= 150000._JPRB
RMXHDF   =    500._JPRB


LSNWFG=.TRUE.

!*          1.3   SMOOTHING CHARACTERISTICS

1730 CONTINUE
NOPASS      =   1
RDUMPF      =   _HALF_
NOSMOT      =   2


!*          2.0   INITIALIZE OBSPROC COMMONS AND MAKE CERTAIN VARIABLES
!                 IN OBSPROC CONSISTENT WITH THE SNOW DEFINITIONS


#ifdef INCLUDED
LL_read_namelist = .FALSE.
call SUNUMC(NOUT, LL_read_namelist) ! From OBSPROC

call SETCOMCM(NOUT)     ! From OBSPROC

call SUCMOCTP(NOUT)     ! From OBSPROC

LL_INCREMENTAL_RUN = .true.
LL_CANARI_RUN      = .false.
call SUCMA(LL_INCREMENTAL_RUN, LL_CANARI_RUN, NMDI) ! From OBSPROC
#endif

RPI       = r_RPI
REARTH    = r_REARTH
OMEGA     = r_OMEGA
RSINAG    = r_RSINAG
RCOSAG    = r_RCOSAG
RKELVN    = r_RKELVN
RADIANS   =   RDIANS

if (NCDTOC > JP_CDTOC) then
  write(nstderr,*)'*** Error in SETCOMSSA: NCDTOC > JP_CDTOC'
  write(nstderr,*)'  NCDTOC = ',NCDTOC,', JP_CDTOC = ',JP_CDTOC
  call endrun
endif


!**   Initialize shared memory procs (if applicable)


!disable    call mp_set_slave_stacksize(16 * 1024 * 1024) ! Slave stack size in bytes (here 16MB)

mpcom_nproc  = 1
!disable    mpcom_nproc  = mp_numthreads()

mpcom_myproc = 1
mpcom_is_master = .TRUE.
mpcom_master_proc = mpcom_myproc

if (mpcom_nproc > 1) then
!disabledoacross  mp_schedtype=interleave, chunk=1
!disable       do j=1,mpcom_nproc
!disable          mpcom_myproc = mp_my_threadnum() + 1
!disable          mpcom_is_master = (mp_is_master() == 1)
!disable          if (mpcom_is_master) mpcom_master_proc = mpcom_myproc
!disable          mpcom_pid(mpcom_myproc) = getpid()
!disable       enddo
else
  mpcom_myproc = 1
  mpcom_is_master = .TRUE.
  mpcom_master_proc = mpcom_myproc
!disable       mpcom_pid(mpcom_myproc) = getpid()
endif

END SUBROUTINE setcomssa
