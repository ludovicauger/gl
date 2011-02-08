SUBROUTINE AROINI_MFSHAL
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!**** *AROINI_MFSHAL*   - 
!     Purpose.
!     --------
!           Call Méso-NH routine INI_CMFSHALL 
!              (setup of constants for Mass Flux scheme of Pergaud et al)
!
!**   Interface.
!     ----------
!        *CALL* *AROINI_MFSHAL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation AROME 

!     Author.
!     -------
!        S. Malardel

!     Modifications.
!     --------------
!        Original : 07-10-30
!     ------------------------------------------------------------------

USE MODI_INI_CMFSHALL

IMPLICIT NONE
!     ------------------------------------------------------------------

!         1. Set implicit default values for MODD_CMFSHALL

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROINI_MFSHAL',0,ZHOOK_HANDLE)
CALL INI_CMFSHALL

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AROINI_MFSHAL',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE AROINI_MFSHAL
