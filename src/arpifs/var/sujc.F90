SUBROUTINE SUJC(YDDIMF)

!**** *SUJC*   - Routine to initialize cost function common - YOMCOSJC
!*               weak constraint

!     Purpose.
!     --------
!           Initialize YOMCOSJC
!**   Interface.
!     ----------
!        *CALL* *SUJC

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMCOSJC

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
!      Jean-Noel Thepaut  *ECMWF*  91-02-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : TDIMF
USE YOMCOSJC , ONLY : FJCCOST, RINCLJC

IMPLICIT NONE

TYPE(TDIMF),INTENT(INOUT):: YDDIMF
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!      -----------------------------------------------------------

!*       1.    RESET COST FUNCTION to 0.
!              -------------------------

IF (LHOOK) CALL DR_HOOK('SUJC',0,ZHOOK_HANDLE)
ASSOCIATE(NF3D=>YDDIMF%NF3D)
FJCCOST(:,:)=0.0_JPRB

!      -----------------------------------------------------------

!*       2.    CONTROL OF THE COST FUNCTION
!              ----------------------------

RINCLJC(:)=0.0_JPRB

!      -----------------------------------------------------------

!*       3.    Modify default settings for constraints.
!        ----------------------------------------------

!*    3.1   VORTICITY

RINCLJC(1)=1._JPRB

!*    3.2   DIVERGENCE

RINCLJC(2)=1._JPRB

!*    3.3   TEMPERATURE

RINCLJC(3)=1._JPRB

!*    3.6   SURFACE PRESSURE

RINCLJC(NF3D+1)=1.0_JPRB

!      -----------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUJC',1,ZHOOK_HANDLE)
END SUBROUTINE SUJC
