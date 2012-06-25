SUBROUTINE SUPPVI

!**** *SUPPVI*  - Initialize variables used in the vertical interpolator
!                 (for example FULL-POS vertical interpolator or observation
!                 vertical interpolator).

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!       *CALL* *SUPPVI

!        EXPLICIT ARGUMENTS
!        ------------------

!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        K. Yessad (Aug 2009)

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   
USE YOMPPVI  , ONLY : LESCALE  ,LRPPUV_CSTEXT,LRPPUV_CALLITPQ
USE YOMCT0   , ONLY : LFPART2  ,LOLDPP
USE YOMCT0B  , ONLY : LECMWF

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPPVI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1. SET DEFAULT VALUES
!           ------------------

LESCALE=.NOT.LECMWF
LRPPUV_CSTEXT=LOLDPP .AND. LECMWF .AND. LFPART2
LRPPUV_CALLITPQ=LOLDPP.AND.((LECMWF.AND..NOT.LFPART2) .OR. .NOT.LECMWF)

!     ------------------------------------------------------------------

!*       2. PRINT OUT FINAL VALUES
!           ----------------------

WRITE(UNIT=NULOUT,FMT='('' MODULE YOMPPVI'')')
WRITE(UNIT=NULOUT,FMT='('' LESCALE = '',L2,&
 & '' LRPPUV_CSTEXT = '',L2,'' LRPPUV_CALLITPQ = '',L2)')&
 & LESCALE,LRPPUV_CSTEXT,LRPPUV_CALLITPQ

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUPPVI',1,ZHOOK_HANDLE)
END SUBROUTINE SUPPVI
