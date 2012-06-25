SUBROUTINE SU3YOM

!**** *SU3YOM*  - INITIALIZE LEVEL 3 COMMON

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SU3YOM

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        K. Yessad (Jan 2010): remove useless variables.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LFPART2
USE YOMCT3   , ONLY : NSTEP

!      -----------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SU3YOM',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS.
!              ---------------------------

IF (.NOT.LFPART2) THEN
  NSTEP=-999
ENDIF

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU3YOM',1,ZHOOK_HANDLE)
END SUBROUTINE SU3YOM
