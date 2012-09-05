SUBROUTINE IFSODBDDR2S(KCMDDR2)

!**** SUBROUTINE IFSODBDDR2S - SHORT MODIFICATION OF ODB SECOND DDR

!        D. VASILJEVIC     ECMWF    30/08/1994

!     PURPOSE
!     -------

!        ODB SECOND DDR SHORT MODIFICATION

!**   INTERFACE
!     ---------

!        CALL IFSODBDDR2S(KCMDDR2)
!           KCMDDR2 =

!        IFSODBDDR2S IS CALLED BY OBADAT

!     METHOD
!     ------

!        ODB SECOND DDR IS MODIFIED

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCMA   , ONLY : NMXDCL
USE YOMCMDDR
USE YOMLUN   , ONLY : NULOUT

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KCMDDR2(NMXDCL) ! Argument NOT used

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('IFSODBDDR2S',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

WRITE (NULOUT,'('' IFSODBDDR2S; NOTHING TO MODIFY FOR NOW '')')
CALL FLUSH(NULOUT)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('IFSODBDDR2S',1,ZHOOK_HANDLE)
END SUBROUTINE IFSODBDDR2S
