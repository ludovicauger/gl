SUBROUTINE SUVERTFE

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
!      P. Smolikova and J. Vivoda (Oct 2013): new options for VFE-NH
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB ,JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMLUN   , ONLY : NULERR
USE YOMCVER  , ONLY : LVERTFE, NVSCH, LVFE_INT_ECMWF, NVFE_ORDER
USE YOMDIMV  , ONLY : NFLEVG
USE YOMVERTFE, ONLY : RINTE, RDERB, RDERI, RDDERI, RINTBF11, RDERBF00, RDERBF01, RDERBH00, RDDERBF01
USE YOMVERT  , ONLY : YRVETA

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZETAF_OUT(NFLEVG+1)
REAL(KIND=JPRB) :: ZETAH_OUT(0:NFLEVG)
INTEGER(KIND=JPIM) :: IORDER
INTEGER(KIND=JPIM) :: ITYPE(NFLEVG)
INTEGER(KIND=JPIM) :: ITYPEB(0:NFLEVG+1)
REAL(KIND=JPRB)    :: ZETAB(0:NFLEVG+1)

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

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUVERTFE',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF(LVERTFE) THEN
  IF(NVSCH == 1) THEN

    ! setup linear finite element scheme
    CALL SUVERTFE1
    IF (LNHDYN) THEN
      CALL SUNH_VERTFE1D
      ! ----- SUNH_VERTFE1DBC not yet coded ----------------------
      ! CALL SUNH_VERTFE1DBC
      ! Provisionally RDERB=RDERI with additional zeroed columns.
      RDERB(1:NFLEVG,1)=0.0_JPRB
      RDERB(1:NFLEVG,2:NFLEVG+1)=RDERI(1:NFLEVG,1:NFLEVG)
      RDERB(1:NFLEVG,NFLEVG+2)=0.0_JPRB
      ! ----------------------------------------------------------
      CALL SUNH_VERTFE1DD
    ENDIF

  ELSEIF(NVSCH == 3 .AND. LVFE_INT_ECMWF) THEN

    ! setup cubic finite element scheme
    CALL SUVERTFE3
    IF (LNHDYN) THEN
      CALL SUNH_VERTFE3D
      CALL SUNH_VERTFE3DBC
      CALL SUNH_VERTFE3DD
    ELSE
      CALL SUVERTFE3D
    ENDIF

  ELSEIF(NVSCH == 3 .AND. .NOT.LVFE_INT_ECMWF) THEN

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

    CALL SUVERTFEB(-1,0,NFLEVG,ZETAB(1:NFLEVG),ITYPE,NFLEVG+1,ZETAF_OUT,&
     & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,1,0,RINTE)

    ITYPEB(0)          = 1
    ITYPEB(1:NFLEVG  ) = 0
    ITYPEB(  NFLEVG+1) = 1
    CALL SUVERTFEB(-1,0,NFLEVG+2,ZETAB,ITYPEB,NFLEVG+1,ZETAF_OUT,&
     & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,1,0,RINTBF11)

    ! - first order derivative: RDERI, RDERBF00, RDERBF01, RDERBH00 :

    CALL SUVERTFEB(1,0,NFLEVG,ZETAB(1:NFLEVG),ITYPE,NFLEVG,ZETAF_OUT(1:NFLEVG),&
     & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,RDERI)

    IF (LNHDYN) THEN

      ITYPEB(0:NFLEVG+1) = 0
      CALL SUVERTFEB(1,0,NFLEVG+2,ZETAB,ITYPEB,NFLEVG,ZETAF_OUT(1:NFLEVG),&
       & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,RDERBF00)

      RDERB = RDERBF00

      ITYPEB(0:NFLEVG  ) = 0
      ITYPEB(  NFLEVG+1) = 1 ! derivative at model surface prescribed
      CALL SUVERTFEB(1,0,NFLEVG+2,ZETAB,ITYPEB,NFLEVG,ZETAF_OUT(1:NFLEVG),&
       & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,RDERBF01)

      ITYPEB(0:NFLEVG+1) = 0
      CALL SUVERTFEB(1,0,NFLEVG+2,ZETAB,ITYPEB,NFLEVG+1,ZETAH_OUT(0:NFLEVG),&
       & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,RDERBH00)

    ENDIF

    ! - second order derivative: RDDERI, RDDERBF01:
    IF( LNHDYN )THEN
      CALL SUVERTFEB(2,0,NFLEVG,ZETAB(1:NFLEVG),ITYPE,NFLEVG,ZETAF_OUT(1:NFLEVG),&
       & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,RDDERI)

      ITYPEB(0:NFLEVG  ) = 0
      ITYPEB(  NFLEVG+1) = 1 ! derivative at model surface prescribed
      CALL SUVERTFEB(2,0,NFLEVG+2,ZETAB,ITYPEB,NFLEVG,ZETAF_OUT(1:NFLEVG),&
       & 0.0_JPRB,1.0_JPRB,IORDER,IORDER,0,0,0,0,RDDERBF01)
    ENDIF

  ELSE
    WRITE(NULERR,*) ' SUVERTFE: INVALID VALUE OF NVSCH: ',NVSCH
  ENDIF
ELSE
  CALL ABOR1(' IN SUVERTFE LVERTFE SHOULD BE TRUE')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUVERTFE',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERTFE
