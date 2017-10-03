SUBROUTINE SUNH_VERTFESPLINE_INV(YDGEOMETRY)

!**** *SUNH_VERTFESPLINE_INV*  - Setup in Non-Hydrostatic model for
!                            VERTical Finite Element scheme with SPLINEs
!                            of general order - INVertible operators for
!                            the transformations d -> gw -> d

!     Purpose.
!     --------
!       Initialisation routine for the vertical finite element scheme
!       with general order B-splines.

!**   Interface.
!     ----------
!       *CALL* SUNH_VERTFESPLINE_INV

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
USE PARKIND1 , ONLY : JPIM ,JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVER  , ONLY : LVFE_GW, LVFE_GW_HALF, LVFE_FIX_ORDER, LVFE_VERBOSE
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB)    :: ZETAH(0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)    :: ZETAF(0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB)    :: ZID(YDGEOMETRY%YRDIMV%NFLEVG+1,YDGEOMETRY%YRDIMV%NFLEVG+1)

INTEGER(KIND=JPIM) :: IT_IN(0:YDGEOMETRY%YRDIMV%NFLEVG+1)
INTEGER(KIND=JPIM) :: IT_OUT(0:YDGEOMETRY%YRDIMV%NFLEVG+1)
INTEGER(KIND=JPIM) :: ITBC_IN (2), IBBC_IN (2)
INTEGER(KIND=JPIM) :: ITBC_OUT(2), IBBC_OUT(2)
INTEGER(KIND=JPIM) :: I, J

CHARACTER(LEN=15)  :: CLTAG

!     ------------------------------------------------------------------

#include "suvertfeb.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUNH_VERTFESPLINE_INV',0,ZHOOK_HANDLE)
ASSOCIATE(YDVETA=>YDGEOMETRY%YRVETA,YDVFE=>YDGEOMETRY%YRVFE,YDDIMV=>YDGEOMETRY%YRDIMV)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

! - Preliminary calculations:

ZETAF(0         ) = 0.0_JPRB
ZETAF(1:NFLEVG  ) = YDVETA%VFE_ETAF(1:NFLEVG)
ZETAF(  NFLEVG+1) = 1.0_JPRB

ZETAH(0:NFLEVG)   = YDVETA%VFE_ETAH(0:NFLEVG)

IF (LVFE_GW) THEN

  WRITE(NULOUT,*) "SUVERTFE RDERGW"
! ---------------------------------
  CLTAG = "RDERGW"

  IT_IN       = 0
  IT_OUT      = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 1 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & .FALSE.,.FALSE.,.FALSE.,.FALSE., &
   & 1,NFLEVG+1,ZETAF(0:NFLEVG),IT_IN (0:NFLEVG), &
   & NFLEVG+1,ZETAF(0:NFLEVG),IT_OUT(0:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERGW)

  WRITE(NULOUT,*) "SUVERTFE RINTGW"
! ---------------------------------
  CLTAG = "RINTGW"

  IT_IN       = 0
  IT_OUT      = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & .FALSE.,.TRUE.,.FALSE.,.FALSE., &
   & -1,NFLEVG+1,ZETAF(0:NFLEVG),IT_IN (0:NFLEVG), &
   & NFLEVG+1,ZETAF(0:NFLEVG),IT_OUT(0:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RINTGW)

  YDVFE%RINTGW = -YDVFE%RINTGW

  ! check invertibility
  ZID = MATMUL(YDVFE%RDERGW,YDVFE%RINTGW)

  IF (LVFE_VERBOSE) THEN
    DO J = 1, 10
      WRITE(NULOUT,'("(VFE INVERTIBILITY) ",10(1X,F10.6))') (ZID(I,J),I=1,10)
    ENDDO
  ENDIF

  WRITE(NULOUT,*) "SUVERTFE RINTBF00"
! -----------------------------------
  CLTAG = "RINTBF00"

  IT_IN              = 0
  IT_OUT             = 0
  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & .FALSE.,.FALSE.,.FALSE.,LVFE_FIX_ORDER, &
   & -1,NFLEVG+2,ZETAF,IT_IN, & 
   & NFLEVG+1,ZETAF(1:NFLEVG+1),IT_OUT(1:NFLEVG+1), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RINTBF00)

ELSEIF (LVFE_GW_HALF) THEN

  WRITE(NULOUT,*) "SUVERTFE RDERGW"
! ---------------------------------
  CLTAG = "RDERGW"

  IT_IN              = 0
  IT_OUT             = 0

  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 1 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 0 ; IBBC_OUT(2) = 0

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & .FALSE.,.FALSE.,.FALSE.,.FALSE., &
   & 1,NFLEVG+1,ZETAH,IT_IN(0:NFLEVG), &
   & NFLEVG+1,ZETAF(0:NFLEVG),IT_OUT(0:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RDERGW)

  WRITE(NULOUT,*) "SUVERTFE RINTGW"
! ---------------------------------
  CLTAG = "RINTGW"

  IT_IN              = 0
  IT_OUT             = 0

  ITBC_IN (1) = 0 ; ITBC_IN (2) = 0
  IBBC_IN (1) = 0 ; IBBC_IN (2) = 0
  ITBC_OUT(1) = 0 ; ITBC_OUT(2) = 0
  IBBC_OUT(1) = 1 ; IBBC_OUT(2) = 0

  CALL SUVERTFEB(YDVETA,YDDIMV,YDVFE,CLTAG, &
   & .FALSE.,.TRUE.,.FALSE.,.FALSE., &
   & -1,NFLEVG+1,ZETAF(0:NFLEVG),IT_IN(0:NFLEVG), &
   & NFLEVG+1,ZETAH,IT_OUT(0:NFLEVG), &
   & ITBC_IN,IBBC_IN,ITBC_OUT,IBBC_OUT,YDVFE%RINTGW)

  YDVFE%RINTGW = - YDVFE%RINTGW

  ! check invertibility
  ZID = MATMUL(YDVFE%RDERGW,YDVFE%RINTGW)

  IF (LVFE_VERBOSE) THEN
    DO J = 1, 10
      WRITE(NULOUT,'("(VFE INVERTIBILITY) ",10(1X,F10.6))') (ZID(I,J),I=1,10)
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUNH_VERTFESPLINE_INV',1,ZHOOK_HANDLE)
END SUBROUTINE SUNH_VERTFESPLINE_INV
