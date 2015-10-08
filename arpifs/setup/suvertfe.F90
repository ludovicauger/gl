SUBROUTINE SUVERTFE(YDDIMV)

!**** *SUVERTFE*  - Setup VERTical Finite Element scheme

!     Purpose.
!     --------
!           Call of initialisation routines for the different 
!           versions of the vertical finite element scheme

!**   Interface.
!     ----------

!     *CALL* SUVERTFE

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!        see below

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mariano Hortal ECMWF
!      Original : 2000-05

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      K.Yessad and J.Vivoda: 28-08-2007 Set-up VFE for NH model.
!      N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!      J. Vivoda (Oct 2013): new options for VFE-NH
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPRB ,JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMMP0   , ONLY : NPRINTLEV, LOUTPUT
USE YOMLUN   , ONLY : NULERR
USE YOMCVER  , ONLY : LVERTFE, NVSCH, LVFE_INT_ECMWF, NVFE_ORDER
USE YOMVERT  , ONLY : YRVETA, YRVFE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB)    :: ZETAF_OUT(YDDIMV%NFLEVG+1)
REAL(KIND=JPRB)    :: ZETAH_OUT(0:YDDIMV%NFLEVG)
REAL(KIND=JPRB)    :: ZETAB(0:YDDIMV%NFLEVG+1)

INTEGER(KIND=JPIM) :: IORDER
INTEGER(KIND=JPIM) :: ITYPE(YDDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: ITYPEB(0:YDDIMV%NFLEVG+1)

CHARACTER(LEN=15)  :: CLTAG

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "sunh_vertfe1d.intfb.h"
#include "sunh_vertfe1dd.intfb.h"
#include "sunh_vertfe3d.intfb.h"
#include "sunh_vertfe3dbc.intfb.h"
#include "sunh_vertfe3dd.intfb.h"
#include "suvertfe1.intfb.h"
#include "suvertfe3.intfb.h"
#include "suvertfe3d.intfb.h"
#include "suvertfeb.intfb.h"
#include "suvfe_testoper.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUVERTFE',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)

!     ------------------------------------------------------------------

IF(LVERTFE) THEN
  IF(NVSCH == 1) THEN

    ! setup linear finite element scheme
    CALL SUVERTFE1(YDDIMV)
    IF (LNHDYN) THEN
      CALL SUNH_VERTFE1D(YDDIMV)
      ! ----- SUNH_VERTFE1DBC not yet coded ----------------------
      ! CALL SUNH_VERTFE1DBC
      ! Provisionally RDERB=RDERI with additional zeroed columns.
      YRVFE%RDERB(1:NFLEVG,1)=0.0_JPRB
      YRVFE%RDERB(1:NFLEVG,2:NFLEVG+1)=YRVFE%RDERI(1:NFLEVG,1:NFLEVG)
      YRVFE%RDERB(1:NFLEVG,NFLEVG+2)=0.0_JPRB
      ! ----------------------------------------------------------
      CALL SUNH_VERTFE1DD(YDDIMV)
    ENDIF

  ELSEIF(NVSCH == 3 .AND. LVFE_INT_ECMWF) THEN

    ! setup cubic finite element scheme
    CALL SUVERTFE3(YDDIMV)
    IF (LNHDYN) THEN
      CALL SUNH_VERTFE3D(YDDIMV)
      CALL SUNH_VERTFE3DBC(YDDIMV)
      CALL SUNH_VERTFE3DD(YDDIMV)
    ELSE
      CALL SUVERTFE3D(YDDIMV)
    ENDIF

  ELSEIF(.NOT.LVFE_INT_ECMWF) THEN

    ! setup B-spline finite element scheme

    ! - Preliminary calculations:

    IORDER=NVFE_ORDER
    ITYPE(:)=0
    ZETAB(0         ) = 0.0_JPRB
    ZETAB(1:NFLEVG  ) = YRVETA%VFE_ETAF(1:NFLEVG)
    ZETAB(  NFLEVG+1) = 1.0_JPRB

    ZETAF_OUT(1:NFLEVG) = YRVETA%VFE_ETAF(1:NFLEVG)
    ZETAF_OUT(NFLEVG+1) = 1.0_JPRB
    ZETAH_OUT(0:NFLEVG) = YRVETA%VFE_ETAH(0:NFLEVG)

    ! - RINTE and RINTBF11:

    CALL SUVERTFEB(YDDIMV,-1,0,NFLEVG,ZETAB(1:NFLEVG),ITYPE,NFLEVG+1,ZETAF_OUT,&
     & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,1,0,YRVFE%RINTE)
    IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
      CLTAG="RINTE"
      CALL SUVFE_TESTOPER(CLTAG,-1,NFLEVG,ZETAB(1:NFLEVG),ITYPE,NFLEVG+1,&
       & ZETAF_OUT,0.0_JPRB,1.0_JPRB,YRVFE%RINTE)
    ENDIF

    ITYPEB(0)          = 1
    ITYPEB(1:NFLEVG  ) = 0
    ITYPEB(  NFLEVG+1) = 1
    CALL SUVERTFEB(YDDIMV,-1,0,NFLEVG+2,ZETAB,ITYPEB,NFLEVG+1,ZETAF_OUT,&
     & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,1,0,YRVFE%RINTBF11)
    IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
      CLTAG="RINTBF11"
      CALL SUVFE_TESTOPER(CLTAG,-1,NFLEVG+2,ZETAB,ITYPEB,NFLEVG+1,&
       & ZETAF_OUT,0.0_JPRB,1.0_JPRB,YRVFE%RINTBF11)
    ENDIF

    ! - first order derivative: RDERI, RDERBF00, RDERBF01, RDERBH00 :

    CALL SUVERTFEB(YDDIMV,1,0,NFLEVG,ZETAB(1:NFLEVG),ITYPE,NFLEVG,ZETAF_OUT(1:NFLEVG),&
     & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,YRVFE%RDERI)
    IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
      CLTAG="RDERI"
      CALL SUVFE_TESTOPER(CLTAG,1,NFLEVG,ZETAB(1:NFLEVG),ITYPE,NFLEVG,&
       & ZETAF_OUT(1:NFLEVG),0.0_JPRB,1.0_JPRB,YRVFE%RDERI)
    ENDIF

    IF (LNHDYN) THEN

      ITYPEB(0:NFLEVG+1) = 0
      CALL SUVERTFEB(YDDIMV,1,0,NFLEVG+2,ZETAB,ITYPEB,NFLEVG,ZETAF_OUT(1:NFLEVG),&
       & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,YRVFE%RDERBF00)
      IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
        CLTAG="RDERBF00"
        CALL SUVFE_TESTOPER(CLTAG,1,NFLEVG+2,ZETAB,ITYPEB,NFLEVG,&
         & ZETAF_OUT(1:NFLEVG),0.0_JPRB,1.0_JPRB,YRVFE%RDERBF00)
      ENDIF

      YRVFE%RDERB = YRVFE%RDERBF00

      ITYPEB(0:NFLEVG  ) = 0
      ITYPEB(  NFLEVG+1) = 1 ! derivative at model surface prescribed
      CALL SUVERTFEB(YDDIMV,1,0,NFLEVG+2,ZETAB,ITYPEB,NFLEVG,ZETAF_OUT(1:NFLEVG),&
       & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,YRVFE%RDERBF01)
      IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
        CLTAG="RDERBF01"
        CALL SUVFE_TESTOPER(CLTAG,1,NFLEVG+2,ZETAB,ITYPEB,NFLEVG,&
         & ZETAF_OUT(1:NFLEVG),0.0_JPRB,1.0_JPRB,YRVFE%RDERBF01)
      ENDIF

      ITYPEB(0:NFLEVG+1) = 0
      CALL SUVERTFEB(YDDIMV,1,0,NFLEVG+2,ZETAB,ITYPEB,NFLEVG+1,ZETAH_OUT(0:NFLEVG),&
       & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,YRVFE%RDERBH00)
      IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
        CLTAG="RDERBH00"
        CALL SUVFE_TESTOPER(CLTAG,1,NFLEVG+2,ZETAB,ITYPEB,NFLEVG+1,&
         & ZETAH_OUT(0:NFLEVG),0.0_JPRB,1.0_JPRB,YRVFE%RDERBH00)
      ENDIF

    ENDIF

    ! - second order derivative: RDDERI, RDDERBF01:
    IF( LNHDYN )THEN
      CALL SUVERTFEB(YDDIMV,2,0,NFLEVG,ZETAB(1:NFLEVG),ITYPE,NFLEVG,ZETAF_OUT(1:NFLEVG),&
       & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,YRVFE%RDDERI)
      IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
        CLTAG="RDDERI"
        CALL SUVFE_TESTOPER(CLTAG,2,NFLEVG,ZETAB(1:NFLEVG),ITYPE,NFLEVG,&
         & ZETAF_OUT(1:NFLEVG),0.0_JPRB,1.0_JPRB,YRVFE%RDDERI)
      ENDIF

      ITYPEB(0:NFLEVG  ) = 0
      ITYPEB(  NFLEVG+1) = 1 ! derivative at model surface prescribed
      CALL SUVERTFEB(YDDIMV,2,0,NFLEVG+2,ZETAB,ITYPEB,NFLEVG,ZETAF_OUT(1:NFLEVG),&
       & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,YRVFE%RDDERBF01)
      IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
        CLTAG="RDDERBF01"
        CALL SUVFE_TESTOPER(CLTAG,2,NFLEVG+2,ZETAB,ITYPEB,NFLEVG,&
         & ZETAF_OUT(1:NFLEVG),0.0_JPRB,1.0_JPRB,YRVFE%RDDERBF01)
      ENDIF
    ENDIF

  ELSE
    WRITE(NULERR,*) ' SUVERTFE: INVALID VALUE OF NVSCH: ',NVSCH
  ENDIF
ELSE
  CALL ABOR1(' IN SUVERTFE LVERTFE SHOULD BE TRUE')
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVERTFE',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERTFE
