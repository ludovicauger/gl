MODULE YOMFPG

USE PARKIND1, ONLY : JPIM, JPRB
USE PARFPOS,  ONLY : JPOSDOM, JPOSGL, JPOSLE

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! NFPSIZEG : number of points in each complete subdomain.

!*    Defining the output possibly transformed geometry
!     When not precised variables are DM-global for distributed memory.
!     Abbreviation DM-ARR stands for "DM distribution for arrival geometry"
!     Abbreviation DM-DEP stands for "DM distribution for departure geometry"

!========== FOR ALL KINDS OF OUTPUT (SUB)DOMAINS =========

! NFPMAX      : (global) truncation order
! NFPLEV      : (global) number of levels
! FPVALH      : (global) "A" coefficients of vertical system
! FPVBH       : (global) "B" coefficients of vertical system
! RFPLA       : (local)  latitudes of the output points (DM-ARR)
! RFPLO       : (local)  longitudes of the output points (DM-ARR)
! RFPLA_DEP   : (local)  latitudes of the output points (DM-DEP)
! RFPLO_DEP   : (local)  longitudes of the output points (DM-DEP)
! RFPGMS_DEP  : (local)  output geographic resolution = "rfpms"/"rfpgm" (DM-DEP)
! RFPGM       : (local)  map factor (DM-ARR)
! RFPNORX     : (local)  meridional/along X component of compass matrix (DM-ARR)
! RFPNORY     : (local)  longitudinal/along Y component of compass matrix (DM-ARR)
! NFPNUMD_DEP : (local)  subdomain index of the output points (DM-DEP)
! NFPRGPG     : (global) total number of points in output
! NFPRGPG_DEP : (global) total number of points where to interpolate
! NFPRGPL     : (local)  total number of output points where to interpolate (DM-ARR)
! NFPRGPLX    : (global) maximum value of NFPRGPL among all processors (DM-ARR)
! NFPRGPL_DEP : (local)  total number of output points where to interpolate (DM-DEP)
! NFPRGPLX_DEP: (global) maximum value of NFPRGPL among all processors (DM-DEP)
! LFPNEWGRID  : .TRUE. if the input and the output grids (CORE only LAM !) are different
! LFPNEWSPEC  : .TRUE. if the input and the output specta (truncations + linearity) are different
! LFPEZO      : .TRUE. if an extension zone should be computed (but it does not tell how nor why)
! LHPOS       : .TRUE. if any horizontal gridpoint post-processing (core or E-zone)
! LFPOSBUF    : .TRUE. if the horizontal gridpoint buffers should be shaped for post-processing
!               (otherwise they are shaped like the modeln meaning for LAM that the E-zone is included)
! LFPOSHOR    : .TRUE. for actual horizontal interpolations and not sampling only
! LFPOSVER    : .TRUE. if pp on a set of model levels identical to
!               the departure one (i.e. NFPLEV=NFLEVG, FPVALH=VAH, FPVBH=VBH). 
! NFPDISTRIB  : (global) : additional transposition between departure geometry and arrival geometry in FULL-POS.
!             : = 0 : no transposition
!             : = 1 : basic transposition for gridoint outputs only
!             : = 2 : advanced transposition for compatibility with spectral transforms
! NFPTRANS    : Number of spectral transforms in output resolutions
! NFPGRID     : Number of grids without spectral transforms in output resolutions
! LFPMASKG    : Mask for output domain (global)
! LFPMASKL    : Mask for output domain (DM-ARR)
! NUMPROCFP    : gives process which is responsible for horizontal interpolation point. (DM-ARR).
! NUMPROCFP_DEP: gives process which is responsible for horizontal interpolation point. (DM-DEP)
! NFPFFTW     : = 0 if FFT992 should be used for the corresponding subdomain
!               = 1 if FFTW   should be used for the corresponding subdomain

!========== FOR GAUSSIAN GRID AS OUTPUT ONLY =============

! FPMUCEN : MU OF THE POLE OF INTEREST
! FPLOCEN : LONGITUDE OF THE POLE OF INTEREST
! NFPHTYP : 0 = regular grid
!         : 1 = number of points proportional to sqrt(1-mu**2)
!         : 2 = number of points read on namelist namfpg
! FPNLGINC: increment to get non-linear grid
! NFPRGRI : nunber of active points on a parallel
! FPSTRET : STRETCHING FACTOR
! NFPTTYP : 1 = POLE OF STRETCHING, POLE OF THE COLLOCATION GRID
!             AT THE NORTHERN POLE OF THE REAL EARTH.
!           2 = POLE OF STRETCHING, POLE OF THE COLLOCATION GRID
!             ANYWHERE ON THE REAL EARTH.

!========== FOR ALADIN SUBDOMAIN AS OUTPUT ONLY =============

! NMFPMAX: Truncation in y
! LFPMAP : .T./.F. if the domain is defined through its coordinates/wavelengths
! FPLX   : wavelength in x
! FPLY   : wavelength in y
! FPLON0 : LA0 geographic longitude of ref. for the projection !
! FPLAT0 : FI0 geographic latitude of ref. for the projection  !  IN DEGREES !!!
! LFPMRT : If .T. in Mercator case => use of Rotated/Tilted option
! FPRPK  : K projection parameter and definition

INTEGER(KIND=JPIM) :: NFPMAX(JPOSDOM)
INTEGER(KIND=JPIM) :: NFPFFTW(JPOSDOM)
INTEGER(KIND=JPIM) :: NFPRGRI(JPOSGL)
REAL(KIND=JPRB) :: FPVALH(0:JPOSLE)
REAL(KIND=JPRB) :: FPVBH(0:JPOSLE)

REAL(KIND=JPRB),ALLOCATABLE:: RFPLA(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPLO(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPLA_DEP(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPLO_DEP(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPGMS_DEP(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPGM(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPNORX(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFPNORY(:)
LOGICAL, ALLOCATABLE:: LFPMASKL(:)
LOGICAL, ALLOCATABLE:: LFPMASKG(:)
INTEGER(KIND=JPIM) :: NFPLEV
INTEGER(KIND=JPIM), TARGET :: NFPRGPG
INTEGER(KIND=JPIM), TARGET :: NFPRGPG_DEP
INTEGER(KIND=JPIM), TARGET :: NFPRGPL
INTEGER(KIND=JPIM), TARGET :: NFPRGPLX
INTEGER(KIND=JPIM), TARGET :: NFPRGPL_DEP
INTEGER(KIND=JPIM), TARGET :: NFPRGPLX_DEP
INTEGER(KIND=JPIM) :: NFPHTYP
INTEGER(KIND=JPIM) :: NFPTTYP
INTEGER(KIND=JPIM) :: NMFPMAX
REAL(KIND=JPRB) :: FPMUCEN
REAL(KIND=JPRB) :: FPLOCEN
REAL(KIND=JPRB) :: FPSTRET
REAL(KIND=JPRB) :: FPLX
REAL(KIND=JPRB) :: FPLY
REAL(KIND=JPRB) :: FPLON0
REAL(KIND=JPRB) :: FPLAT0
REAL(KIND=JPRB) :: FPRPK
REAL(KIND=JPRB) :: FPNLGINC
LOGICAL :: LFPMAP
LOGICAL :: LFPMRT
LOGICAL :: LFPOSHOR
LOGICAL :: LFPOSVER
LOGICAL :: LFPEZO
LOGICAL :: LFPOSBUF
LOGICAL :: LFPNEWGRID
LOGICAL :: LFPNEWSPEC
LOGICAL :: LHPOS
INTEGER(KIND=JPIM) :: NFPDISTRIB
INTEGER(KIND=JPIM) :: NFPTRANS
INTEGER(KIND=JPIM) :: NFPGRID
INTEGER(KIND=JPIM),ALLOCATABLE:: NFPNUMD_DEP(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NUMPROCFP(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NUMPROCFP_DEP(:)

INTEGER(KIND=JPIM),ALLOCATABLE :: NFPSIZEG(:)

!     ------------------------------------------------------------------
END MODULE YOMFPG
