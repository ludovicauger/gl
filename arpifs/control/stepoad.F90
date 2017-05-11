SUBROUTINE STEPOAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CDCONF,YDVARBC,YDGOM5,YDGOM)

!**** *STEPOAD*  - Controls adjoint integration at lowest level

!     Purpose.
!     --------
!     Controls the adjoint integration.

!**   Interface.
!     ----------
!        *CALL* *STEPOAD(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF             (in)
!   1   : configuration of IOPACK          IO handling
!   2+3 : configuration of (E)TRANSINVHAD  inverse transforms
!   4   : configuration of SCAN2MAD        grid point computations   (under SCAN2M*)
!   6   : configuration of OBS             comparison to observations(under SCAN2M*)
!   7   : configuration of ECOUPL1AD       coupling for LAM models
!   8   : configuration of (E)TRANSDIRHAD  direct transforms
!   9   : configuration of (E)SPC..AD      spectral space computations

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

! Modifications
! -------------
!   J.Vivoda : 03-2002  PC schemes for NH dynamics (LPC_XXXX keys)
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   K. Yessad (Sep 2010): organigramme simplification.
!   K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!   K. Yessad (Dec 2011): various contributions.
!   F. Vana  28-Nov-2013 : Redesigned trajectory handling
!   K. Yessad (July 2014): Move some variables.
!   F. Vana  05-Mar-2015  Support for single precision
!   A. Geer  27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!   O. Marsden  Aug 2016 Removed explicit YDSPEC argument, replaced by that in YFIELDS
!      R. El khatib 22-Feb-2016 NSTEP passed to opdis

! End Modifications
!------------------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE MTRAJ_MOD          , ONLY : MTRAJ
USE PARKIND1           , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LR2D, LOPDIS, LELAM
USE YOMCT2             , ONLY : NSTOP2
USE YOMCT3             , ONLY : NSTEP
USE YOMLUN             , ONLY : NULOUT
USE YOMTIM             , ONLY : RSTART, RVSTART, RTIMEF
USE YOMLCZ             , ONLY : LFORCE, YSPFORCE
USE ELBC0A_MOD         , ONLY : NECRIPL, NECOAD, LUNBC
USE YOMTRAJ            , ONLY : TRAJEC
USE VARBC_CLASS        , ONLY : CLASS_VARBC
USE SUPERGOM_CLASS     , ONLY : CLASS_SUPERGOM
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE CONTROL_VECTORS

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for IOPACK  
TYPE(FIELDS)        , INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         , INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         , INTENT(INOUT) :: YDMODEL
CHARACTER(LEN=9)    , INTENT(IN)    :: CDCONF 
TYPE(CLASS_VARBC)   , INTENT(INOUT), OPTIONAL  :: YDVARBC
TYPE(CLASS_SUPERGOM), INTENT(IN),    OPTIONAL :: YDGOM5
TYPE(CLASS_SUPERGOM), INTENT(INOUT), OPTIONAL :: YDGOM

!     ------------------------------------------------------------------
TYPE(CONTROL_VECTOR) :: YL_ZVAGR
CHARACTER(LEN=1)   :: CLCONF_TRANSDIR
INTEGER(KIND=JPIM) :: IJUM, ISTEP, IACCPER, IKSTEPACC, IBL, IEND

LOGICAL :: LLCPL        ! do coupling in LAM models
LOGICAL :: LL_TST_GPGFL ! do timestepping on grid-point GFL

REAL(KIND=JPRB) :: ZJUM
REAL(KIND=JPRD) :: ZCT, ZVT, ZWT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "cainin.intfb.h"
#include "ecoupl1ad.intfb.h"
#include "ecoupl2ad.intfb.h"
#include "espcmad.intfb.h"
#include "etransdirhad.intfb.h"
#include "etransinvhad.intfb.h"
#include "iopack.intfb.h"
#include "opdis.intfb.h"
#include "scan2mad.intfb.h"
#include "spcmad.intfb.h"
#include "spc2mad.intfb.h"
#include "transdirhad.intfb.h"
#include "transinvhad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPOAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, YDGMV5=>YDMTRAJ%YRGMV5, YDSPEC=>YDFIELDS%YRSPEC, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, &
 & YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,YDRIP=>YDMODEL%YRML_GCONF%YRRIP,YDPHY2=>YDMODEL%YRML_PHY_MF%YRPHY2)

ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & LEGBRAD=>YDEPHY%LEGBRAD, NPRACCL=>YDEPHY%NPRACCL, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & NSTART=>YDRIP%NSTART, NSTOP=>YDRIP%NSTOP, TDT=>YDRIP%TDT, &
 & TSPHY=>YDPHY2%TSPHY)
!     ------------------------------------------------------------------

!*       0.    VARIOUS INITIALIZATIONS
!              -----------------------

! Timestepping on grid-point GFL is done when both:
! - grid-point calculations are required
! - direct spectral transforms are required
LL_TST_GPGFL=(CDCONF(7:8) /= '00')

CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
ZCT=ZCT-RSTART
ZVT=ZVT-RVSTART
ZWT=ZWT-RTIMEF
RSTART=RSTART+ZCT
RVSTART=RVSTART+ZVT
RTIMEF=RTIMEF+ZWT
ZJUM=10._JPRB**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1),JPRB)))+1)
IJUM=NINT(MAX(ZJUM/100._JPRB,1.0_JPRB))
IF(NSTEP-NSTART <= 10.OR.MOD(NSTEP,IJUM) == 0)THEN
  WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOAD '',A9)') NSTEP,CDCONF
ENDIF
IF (LOPDIS) THEN
  CALL OPDIS(CDCONF,'STEPOAD ',ZCT,ZVT,ZWT,RSTART,RTIMEF,NSTEP)
ENDIF

!        0.1   Define configurations for coupling LBC in LAM

IF (LELAM) THEN
  LLCPL = (YDMODEL%YRML_LC%YRELBC0B%LECOBI.AND.NECRIPL == 1) .AND.((&
   & CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.&
   & CDCONF(6:6) == '1').AND.CDCONF(5:5) == '0') .AND.(NECOAD < 0)  
ELSE
  LLCPL=.FALSE.
ENDIF

!     ------------------------------------------------------------------

!*       1.    READ TRAJECTORY (NOT NORMALLY DONE HERE ANY LONGER).
!              ----------------------------------------------------

IF(CDCONF(1:1) /= '0')THEN
  CALL IOPACK(YDGEOMETRY,YDFIELDS,YDGFL5,YDMODEL,CDCONF(1:1),PTRAJEC=TRAJEC(NSTEP))
ENDIF
!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF(CDCONF(9:9) /= '0')THEN

  IF (LELAM) THEN
    IF (LR2D) THEN
      CALL ABOR1('STEPOAD : ESPC2MAD DOES NOT EXIST')
    ELSE
      CALL ESPCMAD(YDGEOMETRY,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_DYN%YREDYN,YDMODEL%YRML_GCONF,CDCONF(9:9),YDLAP,YDGEOMETRY%YRELAP, YDSPEC)
    ENDIF
  ELSE
    IF (LR2D) THEN
      CALL SPC2MAD(YDGEOMETRY,YDRIP,YDMODEL%YRML_DYN%YRDYN,CDCONF(9:9),YDSPEC)
    ELSE
      CALL SPCMAD(YDGEOMETRY,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN%YRDYN,CDCONF(9:9),YDSPEC)
    ENDIF
    IF(LFORCE) THEN 
      IF(.NOT.PRESENT(YDVARBC)) CALL ABOR1('STEPOAD : YDVARBC MISSING')
      IF(NSTEP==NSTOP2-1) YSPFORCE=0.0_JPRB
      CALL ALLOCATE_CTLVEC(YL_ZVAGR)
      CALL CAININ(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVAGR,YDVARBC)
      YSPFORCE%DATA = TDT * YL_ZVAGR%DATA + YSPFORCE%DATA
      CALL DEALLOCATE_CTLVEC(YL_ZVAGR)
    ENDIF 
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(7:8) /= '00')THEN
  CLCONF_TRANSDIR=CDCONF(8:8)
  IF (LELAM) THEN
    CALL ETRANSDIRHAD(YDGEOMETRY,YDGFL,YDGMV,YDMODEL%YRML_GCONF,CLCONF_TRANSDIR, YDSPEC)
    IF (LLCPL) THEN
      IF(LUNBC) CALL ECOUPL2AD(YDGEOMETRY,YDGFL,YDGMV,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_DYN%YREDYN,YDMODEL%YRML_GCONF)
      CALL ECOUPL1AD(YDGEOMETRY,YDGFL,YDGMV,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_DYN%YREDYN,YDMODEL%YRML_GCONF)
    ENDIF
  ELSE
    CALL TRANSDIRHAD(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CLCONF_TRANSDIR,YDMODEL%YRML_GCONF%YRDIMF%NFTHER,YDSPEC)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------
! Moved to CNT4AD
!     ------------------------------------------------------------------

!*       3.   GRIDPOINT COMPUTATIONS.
!             -----------------------

IF(CDCONF(3:8) /= '000000') THEN

  !    Reshuffle cumulative quantities in trajectory variables
  !    to provide AD model by relevant value at relevant time slot
  IF (LEGBRAD  .AND. TRAJEC(NSTOP)%LEGBRAD_RESH) THEN
!cdir novector
    DO ISTEP=0,NSTOP-1  ! physics never goes to NSTOP
      ! Determine time step of end of precipitation accumulation period
      ! Accumulation period number
      IACCPER=INT(TSPHY*ISTEP/NPRACCL)+1
      ! Model time step corresponding to end of accumulation period
      IKSTEPACC=NINT(NPRACCL/TSPHY)*IACCPER-1
      ! Get final accumulated precipitation from TL trajectory for use 
      ! at each adjoint time step.
      IF (ISTEP /= IKSTEPACC) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(IBL,IEND)
        DO IBL=1,NGPBLKS 
          IEND=MIN (NPROMA, NGPTOT-(IBL-1)*NPROMA)
          TRAJEC(ISTEP)%PHYS_TLAD(IBL)%GBRAD_RR(1:IEND)=&
            & TRAJEC(IKSTEPACC)%PHYS_TLAD(IBL)%GBRAD_RR(1:IEND)
        ENDDO
!$OMP END PARALLEL DO
      ENDIF
    ENDDO
    ! Set mark to confirm the reshuffeling is completed 
    TRAJEC(0:NSTOP)%LEGBRAD_RESH=.FALSE.
  ENDIF

  CALL SCAN2MAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDGOM5,YDGOM,CDCONF,LL_TST_GPGFL,TRAJEC(NSTEP))
ENDIF

!     ------------------------------------------------------------------
!*       2.    INVERSE TRANSFORMS.
!              -------------------

IF(CDCONF(2:2) /= '0')THEN
  IF (LELAM) THEN
    CALL ETRANSINVHAD(YDGEOMETRY,YDGFL,YDGMV,YDMODEL%YRML_GCONF,CDCONF, YDSPEC)
  ELSE
    CALL TRANSINVHAD(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,YDMODEL%YRML_GCONF,CDCONF,YDSPEC)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STEPOAD',1,ZHOOK_HANDLE)
END SUBROUTINE STEPOAD
