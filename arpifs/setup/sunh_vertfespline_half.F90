SUBROUTINE SUNH_VERTFESPLINE_HALF(YDGEOMETRY)

!**** *SUNH_VERTFESPLINE_HALF*  - Setup in Non-Hydrostatic model for
!                            VERTical Finite Element scheme with SPLINEs
!                            of general order for variables on HALF levels

!     Purpose.
!     --------
!       Initialisation routine for the vertical finite element scheme
!       with general order B-splines.

!**   Interface.
!     ----------
!       *CALL* SUNH_VERTFESPLINE_HALF

!     Explicit arguments :
!     --------------------
!       None

!     Implicit arguments :
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!       see below

!     Reference.
!     ----------
!       ALADIN-NH documentation.

!     Author.
!     -------
!       Petra Smolikova (CHMI) after suvertfeb.
!       Original : 2017-09

!     Modifications.
!     --------------
!   J. Vivoda and P. Smolikova (Sep 2017): new options for VFE-NH
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMCVER  , ONLY : LVFE_FIX_ORDER, NVFE_ORDER, NVFE_DERBC
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB)    :: ZETAH(0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)    :: ZETAF(0:YDGEOMETRY%YRDIMV%NFLEVG+1)

INTEGER(KIND=JPIM) :: IT_IN(0:YDGEOMETRY%YRDIMV%NFLEVG+1)
INTEGER(KIND=JPIM) :: IT_OUT(0:YDGEOMETRY%YRDIMV%NFLEVG+1)
INTEGER(KIND=JPIM) :: ITBC_IN (2), IBBC_IN (2)
INTEGER(KIND=JPIM) :: ITBC_OUT(2), IBBC_OUT(2)
INTEGER(KIND=JPIM) :: IORDER

LOGICAL            :: LLIO, LCOMPD

CHARACTER(LEN=15)  :: CLTAG

!     ------------------------------------------------------------------

#include "suvertfeb.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUNH_VERTFESPLINE_HALF',0,ZHOOK_HANDLE)
ASSOCIATE(YDVETA=>YDGEOMETRY%YRVETA,YDVFE=>YDGEOMETRY%YRVFE,YDDIMV=>YDGEOMETRY%YRDIMV)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

! this is switch for consistency of input assumptions and output values
! for example: when we assume zero derivative at the top
! we then assume also zero value in output of derivative operator
! (this is mandatory in IMPLICIT operators, while in exlicit operators
! not, because we assume general derivative on input)
LLIO = .TRUE.

! setup B-spline finite element scheme

! - Preliminary calculations:

LCOMPD = (NVFE_DERBC<2)
IORDER=NVFE_ORDER

ZETAF(0         ) = 0.0_JPRB
ZETAF(1:NFLEVG  ) = YDVETA%VFE_ETAF(1:NFLEVG)
ZETAF(  NFLEVG+1) = 1.0_JPRB

ZETAH(0:NFLEVG)   = YDVETA%VFE_ETAH(0:NFLEVG)

IF (LNHDYN) THEN

  WRITE(NULOUT,*) "SUVERTFE RDERBH00"
! -----------------------------------
  CLTAG = "RDERBH00"

  IT_IN       = 0
  IT_OUT      = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & 1,NFLEVG+2,ZETAF,IT_IN, &
   & NFLEVG+1,ZETAH,IT_OUT(0:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERBH00)

  WRITE(NULOUT,*) "SUVERTFE RDERBH01"
! -----------------------------------
  CLTAG = "RDERBH01"

  IT_IN              = 0
  IT_IN (  NFLEVG+1) = 1
  IT_OUT             = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
  IF(LLIO)THEN
    IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0
  ELSE
    IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0
  ENDIF

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & .FALSE.,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & 1,NFLEVG+2,ZETAF,IT_IN, &
   & NFLEVG+1,ZETAH,IT_OUT(0:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERBH01)

  IF (NVFE_DERBC==2) THEN

    WRITE(NULOUT,*) "SUVERTFE RDERBH01_IMPL"
  ! ----------------------------------------
    CLTAG = "RDERBH01_IMPL"

    IT_IN              = 0
    IT_OUT             = 0
    ITBC_IN (1) = 1 ; ITBC_IN (2) = 0
    IBBC_IN (1) = 0 ; IBBC_IN (2) = 1
    ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0
 
    CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
     & .FALSE.,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
     & 1,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
     & NFLEVG+1,ZETAH,IT_OUT(0:NFLEVG), &
     & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERBH01_IMPL)

  ENDIF

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUNH_VERTFESPLINE_HALF',1,ZHOOK_HANDLE)
END SUBROUTINE SUNH_VERTFESPLINE_HALF
