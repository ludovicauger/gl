SUBROUTINE STEPOAD_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,PTRAJEC_OOPS,CDCONF,YDVARBC)

!**** *STEPOAD_OOPS*  - Controls adjoint integration at lowest level

!     Purpose.
!     --------
!     Controls the adjoint integration.

!**   Interface.
!     ----------
!        *CALL* *STEPOAD_OOPS(CDCONF)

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
!   O. Marsden  06-2016: Abbreviated version of STEPOAD for OOPS
! End Modifications
!------------------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE MTRAJ_MOD          , ONLY : MTRAJ
USE PARKIND1           , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LR2D, LOPDIS, LELAM, LSPRT
USE YOMCT3             , ONLY : NSTEP
USE YOMLUN             , ONLY : NULOUT
USE YOMTIM             , ONLY : RSTART, RVSTART, RTIMEF
USE YOMLCZ             , ONLY : LFORCE, YSPFORCE
USE VARBC_CLASS        , ONLY : CLASS_VARBC
USE YOMTRAJ_OOPS       , ONLY : TRAJ_TYPE_OOPS
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE CONTROL_VECTORS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)       ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)         ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)          ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)          ,INTENT(INOUT) :: YDMODEL
TYPE(TRAJ_TYPE_OOPS) ,INTENT(IN)    :: PTRAJEC_OOPS
CHARACTER(LEN=9)     ,INTENT(IN)    :: CDCONF
TYPE(CLASS_VARBC)    ,INTENT(INOUT) :: YDVARBC

!     ------------------------------------------------------------------
TYPE(CONTROL_VECTOR) :: YL_ZVAGR
CHARACTER(LEN=1)   :: CLCONF_TRANSDIR
INTEGER(KIND=JPIM) :: IJUM, ISTEP, IACCPER, IKSTEPACC, IBL, ICEND, JKGLO

LOGICAL :: LLCPL        ! do coupling in LAM models
LOGICAL :: LL_TST_GPGFL ! do timestepping on grid-point GFL

REAL(KIND=JPRB) :: ZJUM
REAL(KIND=JPRD) :: ZCT, ZVT, ZWT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "cainin.intfb.h"
#include "opdis.intfb.h"
#include "scan2mad_oops.intfb.h"
#include "spcmad.intfb.h"
#include "spnorm.intfb.h"
#include "gpnorm_gmv.intfb.h"
#include "gpnorm_gfl.intfb.h"
#include "spc2mad.intfb.h"
#include "transdirhad.intfb.h"
#include "transinvhad.intfb.h"
#include "ctvtotad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPOAD_OOPS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDSPEC=>YDFIELDS%YRSPEC, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, &
 & YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,YDRIP=>YDMODEL%YRML_GCONF%YRRIP, &
 & YGFL=>YDMODEL%YRML_GCONF%YGFL, YDPHY2=>YDMODEL%YRML_PHY_MF%YRPHY2)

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
  CALL ABOR1("STEPOAD_OOPS not yet coded for LELAM")
ELSE
  LLCPL=.FALSE.
ENDIF


!*       3.2 CONVERSION OF TTx ARRAY FROM 'TV' TO T

IF (LSPRT) THEN
  CALL GSTATS(1047,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IBL,ICEND)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    CALL CTVTOTAD(YDGEOMETRY,YDMODEL%YRML_DYN%YRDYN,1,ICEND,&
     & YDFIELDS%YRGMV%GMV(:,:,YDFIELDS%YRGMV%YT0%MT,IBL),YDFIELDS%YRGFL%GFL(:,:,YGFL%YQ%MP,IBL),&
     & YDMTRAJ%YRGMV5%GMV5(:,:,YDMTRAJ%YRGMV5%YT5%MT,IBL),YDMTRAJ%YRGFL5%GFL5(:,:,YGFL%YQ%MP5,IBL))
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1047,1)
ENDIF


!     ------------------------------------------------------------------
!*       2.    INVERSE TRANSFORMS.
!              -------------------

WRITE(NULOUT,*)'GP Beginning of STEPOAD'
CALL GPNORM_GMV(YDGEOMETRY,YDFIELDS%YRGMV)
CALL GPNORM_GFL(YDGEOMETRY,YDFIELDS%YRGFL)

IF(CDCONF(2:2) /= '0')THEN
  IF (LELAM) THEN
    CALL ABOR1("At the risk of repeating myself ...")
  ELSE
    CALL TRANSINVHAD(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,YDMODEL%YRML_GCONF,CDCONF,YDSPEC)
  ENDIF
ENDIF

WRITE(NULOUT,*)'SPECTRAL Beginning of STEPOAD'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSPEC)

DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
! IF( .NOT. LGRADSP ) THEN
    YDFIELDS%YRGMV%GMV(:,:,1:YDFIELDS%YRGMV%YT0%NDIM,IBL)=0.0_JPRB
! ELSE
!   YDFIELDS%YRGMV%GMV(:,:,1:YDFIELDS%YRGMV%YT0%NDIM-2,IBL)=0.0_JPRB
!   IF (NSTEP == NSTOP-1) YDFIELDS%YRGMV%GMV(:,:,YDFIELDS%YRGMV%YT0%NDIM-1:YDFIELDS%YRGMV%YT0%NDIM,IBL)=0.0_JPRB
! ENDIF
  YDFIELDS%YRGMV%GMVS(:,1:YDFIELDS%YRGMV%YT0%NDIMS,IBL)=0.0_JPRB
ENDDO



!     ------------------------------------------------------------------
!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

IF(CDCONF(9:9) /= '0')THEN

  IF (LELAM) THEN
    CALL ABOR1("STEPOAD_OOPS not yet coded for LELAM")
  ELSE
    IF (LR2D) THEN
      CALL SPC2MAD(YDGEOMETRY,YDRIP,YDMODEL%YRML_DYN%YRDYN,CDCONF(9:9),YDSPEC)
    ELSE
      CALL SPCMAD(YDGEOMETRY,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN%YRDYN,CDCONF(9:9),YDSPEC)
    ENDIF
    IF(LFORCE) THEN
      IF(NSTEP==YDRIP%NSTOP-1) YSPFORCE=0.0_JPRB
      CALL ALLOCATE_CTLVEC(YL_ZVAGR)
      CALL CAININ(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVAGR,YDVARBC)
      YSPFORCE%DATA = TDT * YL_ZVAGR%DATA + YSPFORCE%DATA
      CALL DEALLOCATE_CTLVEC(YL_ZVAGR)
    ENDIF
  ENDIF
ENDIF
WRITE(NULOUT,*)'SPECTRAL STEPOAD after SPCMAD'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDSPEC)

!     ------------------------------------------------------------------
!*       8.    DIRECT TRANSFORMS.
!              ------------------

IF(CDCONF(7:8) /= '00')THEN
  CLCONF_TRANSDIR=CDCONF(8:8)
  IF (LELAM) THEN
    CALL ABOR1("We've already told you, this ain't done yet!")
  ELSE
    CALL TRANSDIRHAD(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CLCONF_TRANSDIR,YDMODEL%YRML_GCONF%YRDIMF%NFTHER,YDSPEC)
  ENDIF
ENDIF


!     ------------------------------------------------------------------
!*       3.   GRIDPOINT COMPUTATIONS.
!             -----------------------

WRITE(NULOUT,*)'GP STEPOAD before SCAN2MAD_OOPS'
CALL GPNORM_GMV(YDGEOMETRY,YDFIELDS%YRGMV)
CALL GPNORM_GFL(YDGEOMETRY,YDFIELDS%YRGFL)
IF(CDCONF(3:8) /= '000000') THEN
  CALL SCAN2MAD_OOPS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CDCONF,LL_TST_GPGFL,PTRAJEC_OOPS)
ENDIF

WRITE(NULOUT,*)'GP END of STEPOAD'
CALL GPNORM_GMV(YDGEOMETRY,YDFIELDS%YRGMV)
CALL GPNORM_GFL(YDGEOMETRY,YDFIELDS%YRGFL)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STEPOAD_OOPS',1,ZHOOK_HANDLE)
END SUBROUTINE STEPOAD_OOPS
