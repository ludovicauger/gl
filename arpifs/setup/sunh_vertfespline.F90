SUBROUTINE SUNH_VERTFESPLINE(YDGEOMETRY)

!**** *SUNH_VERTFESPLINE*  - Setup in Non-Hydrostatic model for
!                            VERTical Finite Element scheme with SPLINEs
!                            of general order

!     Purpose.
!     --------
!       Initialisation routine for the vertical finite element scheme
!       with general order B-splines.

!**   Interface.
!     ----------
!       *CALL* SUNH_VERTFESPLINE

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
USE PARKIND1 , ONLY : JPRB ,JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMCVER  , ONLY : LVFE_FIX_ORDER, NVFE_ORDER, NVFE_INTBC, NVFE_DERBC
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IT_IN(0:YDGEOMETRY%YRDIMV%NFLEVG+1)
INTEGER(KIND=JPIM) :: IT_OUT(0:YDGEOMETRY%YRDIMV%NFLEVG+1)
INTEGER(KIND=JPIM) :: ITBC_IN (2), IBBC_IN (2)
INTEGER(KIND=JPIM) :: ITBC_OUT(2), IBBC_OUT(2)
INTEGER(KIND=JPIM) :: IORDER
REAL(KIND=JPRB)    :: ZETAF (0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB)    :: ZETAB(0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

LOGICAL            :: LLIO, LCOMPD, LCOMPI

CHARACTER(LEN=15)  :: CLTAG

!     ------------------------------------------------------------------

#include "suvertfeb.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUNH_VERTFESPLINE',0,ZHOOK_HANDLE)
ASSOCIATE(YDVETA=>YDGEOMETRY%YRVETA,YDVFE=>YDGEOMETRY%YRVFE,YDDIMV=>YDGEOMETRY%YRDIMV)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

! this is switch for consistency of input assumptions and output values
! for example: when we assume zero derivative at the top
! we then assume also zero value in output of derivative operator
! (this is mandatory in IMPLICIT operators, while in exlicit operators not)
LLIO    = .TRUE.

!  1. Preliminary calculations:
!  ----------------------------

LCOMPD = (NVFE_DERBC<2)
LCOMPI = (NVFE_INTBC<2)
IORDER = NVFE_ORDER

ZETAF(0         ) = 0.0_JPRB
ZETAF(1:NFLEVG  ) = YDVETA%VFE_ETAF(1:NFLEVG)
ZETAF(  NFLEVG+1) = 1.0_JPRB

!*  2. Integral operators
!   ---------------------

WRITE(NULOUT,*) "SUVERTFE RINTE"
!-------------------------------
CLTAG = "RINTE"

IT_IN       = 0
IT_OUT      = 0

IF (NVFE_DERBC==0.OR.NVFE_INTBC==1) THEN
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
ELSE
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 1
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 1
ENDIF
ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
 & LCOMPI,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
 & -1,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
 & NFLEVG+1,ZETAF(1:NFLEVG+1),IT_OUT(1:NFLEVG+1), &
 & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RINTE)

WRITE(NULOUT,*) "SUVERTFE RINTBF11"
!----------------------------------
CLTAG = "RINTBF11"

IT_IN              = 0
IT_IN (0         ) = 1
IT_IN (  NFLEVG+1) = 1
IT_OUT             = 0
ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
IBBC_IN (1) = 0 ; IBBC_IN (2) = 0

IF (LCOMPI) THEN
  ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0
ELSE
  ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 1
ENDIF

CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
 & LCOMPI,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
 & -1,NFLEVG+2,ZETAF,IT_IN, & 
 & NFLEVG+1,ZETAF(1:NFLEVG+1),IT_OUT(1:NFLEVG+1), &
 & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RINTBF11)

IF (NVFE_INTBC==2) THEN

  WRITE(NULOUT,*) "SUVERTFE RINTBF11_IMPL"
  !---------------------------------------
  CLTAG = "RINTBF11_IMPL"

  IT_IN       = 0
  IT_OUT      = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 1
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 1
  ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & .FALSE.,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & -1,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
   & NFLEVG+1,ZETAF(1:NFLEVG+1),IT_OUT(1:NFLEVG+1), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RINTBF11_IMPL)

ENDIF

!*  3. First order derivative operators.
!   ------------------------------------

IT_IN       = 0
IT_OUT      = 0
ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

WRITE(NULOUT,*) "SUVERTFE RDERI"
! ------------------------------
CLTAG = "RDERI"

CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
 & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
 & 1,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
 & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
 & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERI)

IF (LNHDYN) THEN

  WRITE(NULOUT,*) "SUVERTFE RDERBF00"
! -----------------------------------
  CLTAG = "RDERBF00"

  IT_IN       = 0
  IT_OUT      = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & 1,NFLEVG+2,ZETAF,IT_IN, &
   & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERBF00)

  YDVFE%RDERB = YDVFE%RDERBF00

  WRITE(NULOUT,*) "SUVERTFE RDERBF01"
! -----------------------------------
  CLTAG = "RDERBF01"

  IT_IN              = 0
  IT_IN (  NFLEVG+1) = 1 
  IT_OUT             = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0

  IF (NVFE_DERBC==0.OR.NVFE_DERBC==1) THEN
    IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0
  ELSE
    IF(LLIO)THEN
      IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0
    ELSE
      IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0
    ENDIF
  ENDIF

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & 1,NFLEVG+2,ZETAF,IT_IN, &
   & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERBF01)

  WRITE(NULOUT,*) "SUVERTFE RDERBF10"
! -----------------------------------
  CLTAG = "RDERBF10"

  IT_IN              = 0
  IT_IN (0         ) = 1
  IT_OUT             = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  IF(LLIO)THEN
      ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
  ELSE
      ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
  ENDIF
  IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & 1,NFLEVG+2,ZETAF,IT_IN, &
   & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERBF10)

  WRITE(NULOUT,*) "SUVERTFE RDERBF11"
! -----------------------------------
  CLTAG = "RDERBF11"

  IT_IN              = 0
  IT_IN (0         ) = 1
  IT_IN (  NFLEVG+1) = 1 
  IT_OUT             = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  IF(LLIO)THEN
    ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0
  ELSE
    ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0
  ENDIF

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & 1,NFLEVG+2,ZETAF,IT_IN, &
   & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERBF11)

  IF (NVFE_DERBC==2) THEN

    WRITE(NULOUT,*) "SUVERTFE RDERBF01_IMPL"
  ! ----------------------------------------
    CLTAG = "RDERBF01_IMPL"

    IT_IN       = 0
    IT_OUT      = 0

    ITBC_IN (1) = 1 ; ITBC_IN (2) = 0
    IBBC_IN (1) = 0 ; IBBC_IN (2) = 1
    ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0

    CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
     & .FALSE.,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
     & 1,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
     & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
     & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERBF01_IMPL)

    WRITE(NULOUT,*) "SUVERTFE RDERBF10_IMPL"
  ! ----------------------------------------
    CLTAG = "RDERBF10_IMPL"

    IT_IN       = 0
    IT_OUT      = 0

    ITBC_IN (1) = 0 ; ITBC_IN (2) = 1
    IBBC_IN (1) = 1 ; IBBC_IN (2) = 0
    ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

    CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
     & .FALSE.,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
     & 1,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
     & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
     & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERBF10_IMPL)

    WRITE(NULOUT,*) "SUVERTFE RDERBF11_IMPL"
  ! ----------------------------------------
    CLTAG = "RDERBF11_IMPL"

    IT_IN       = 0
    IT_OUT      = 0

    ITBC_IN (1) = 0 ; ITBC_IN (2) = 1
    IBBC_IN (1) = 0 ; IBBC_IN (2) = 1
    ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0

    CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
     & .FALSE.,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
     & 1,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
     & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
     & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERBF11_IMPL)

  ENDIF

!*  4. Second order derivative operators
!   -----------------------------------

  WRITE(NULOUT,*) "SUVERTFE RDDERI"
! ---------------------------------
  CLTAG = "RDDERI"

  IT_IN       = 0
  IT_OUT      = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & 2,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
   & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDDERI)

  WRITE(NULOUT,*) "SUVERTFE RDDERBF01"
! ------------------------------------
  CLTAG = "RDDERBF01"

  IT_IN              = 0
  IT_IN (  NFLEVG+1) = 1
  IT_OUT             = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0

  IF (NVFE_DERBC==0.OR.NVFE_DERBC==1) THEN
    IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0
  ELSE
    IF(LLIO)THEN
      IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0
    ELSE
      IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0
    ENDIF
  ENDIF

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & 2,NFLEVG+2,ZETAF,IT_IN, &
   & NFLEVG, ZETAF(1:NFLEVG), IT_OUT(1:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDDERBF01)

  WRITE(NULOUT,*) "SUVERTFE RDDERBF11"
! ------------------------------------
  CLTAG = "RDDERBF11"

  IT_IN              = 0
  IT_IN (0         ) = 2
  IT_IN (  NFLEVG+1) = 2 
  IT_OUT             = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0

  IF(LLIO)THEN
    ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0
  ELSE
    ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0
  ENDIF

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & 2,NFLEVG+2,ZETAF,IT_IN, &
   & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDDERBF11)

  IF (NVFE_DERBC==2) THEN

    WRITE(NULOUT,*) "SUVERTFE RDDERBF01_IMPL"
  ! -----------------------------------------
    CLTAG = "RDDERBF01_IMPL"

    IT_IN       = 0
    IT_OUT      = 0
    ITBC_IN (1) = 1 ; ITBC_IN (2) = 0
    IBBC_IN (1) = 0 ; IBBC_IN (2) = 1

    ! WARNING - incompatible assumptions with eplicit operator and LLIO=.true.
    ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0

    CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
     & .FALSE.,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
     & 2,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
     & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
     & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDDERBF01_IMPL)

    WRITE(NULOUT,*) "SUVERTFE RDDERBF10_IMPL"
  ! -----------------------------------------
    CLTAG = "RDDERBF10_IMPL"

    IT_IN       = 0
    IT_OUT      = 0
    ITBC_IN (1) = 0 ; ITBC_IN (2) = 1
    IBBC_IN (1) = 1 ; IBBC_IN (2) = 0

    ! WARNING - incompatible assumptions with eplicit operator and LLIO=.true.
    ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

    CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
     & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
     & 2,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
     & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
     & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDDERBF10_IMPL)

    WRITE(NULOUT,*) "SUVERTFE RDDERBF11_IMPL"
  ! -----------------------------------------
    CLTAG = "RDDERBF11_IMPL"

    IT_IN       = 0
    IT_OUT      = 0
    ITBC_IN (1) = 0 ; ITBC_IN (2) = 1
    IBBC_IN (1) = 0 ; IBBC_IN (2) = 1

    ! WARNING - incompatible assumptions with eplicit operator and LLIO=.true.
    ITBC_OUT(1) = 1 ; ITBC_OUT(2) = 0
    IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0

    CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
     & LCOMPD,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
     & 2,NFLEVG,ZETAF(1:NFLEVG),IT_IN(1:NFLEVG), &
     & NFLEVG,ZETAF(1:NFLEVG),IT_OUT(1:NFLEVG), &
     & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDDERBF11_IMPL)

  ENDIF
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUNH_VERTFESPLINE',1,ZHOOK_HANDLE)
END SUBROUTINE SUNH_VERTFESPLINE
