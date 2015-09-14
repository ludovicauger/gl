SUBROUTINE SUJR(YDMP)

!**** *SUJR* - Routine to initialize cost function common - YOMCOSJR

!     Purpose.
!     --------
!           Initialize YOMCOSJR

!**   Interface.
!     ----------

!        *CALL* *SUJR

!        Explicit arguments :
!        --------------------
!           NONE

!        Implicit arguments :
!        --------------------
!        COMMON YOMCOSJR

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
!      DRASKO VASILJEVIC *ECMWF*  90-11-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      V. Guidard    01-Apr-2004 bugfix on FUVB
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMMP    , ONLY : TMP
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
USE YEMCOSJR , ONLY : FUVB     ,FUVBSEL
!!USE YOM_YGFL , ONLY : YGFL

IMPLICIT NONE

TYPE(TMP)  , INTENT(INOUT) :: YDMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!      -----------------------------------------------------------

!*       1.    RESET REFERENCE COST FUNCTION TO 0.
!              -----------------------------------

IF (LHOOK) CALL DR_HOOK('SUJR',0,ZHOOK_HANDLE)
ASSOCIATE(NPSP=>YDMP%NPSP)
FSPALT(:,:,:)=0.0_JPRB
IF (NPSP == 1) FSPSUR(:,:)=0.0_JPRB

IF (LELAM) FUVB(:,:)=0.0_JPRB

!      -----------------------------------------------------------

!*       2.    CONTROL OF COST-FUNCTION.
!              -------------------------

!*          2.35  U AND V

FALTSEL(:,1:2)=1.0_JPRB

!*          2.37  T

FALTSEL(:,3)=1.0_JPRB

!*          2.38  Q

FALTSEL(:,4)=1.0_JPRB

!*          2.39  O3

!!IF (YGFL%YO3%LSPJB) FALTSEL(:,5)=1.0_JPRB

!*          2.40 Mean wind in case of ALADIN

IF (LELAM) FUVBSEL(1:2)=1.0_JPRB

!*          2.41  PS

FSURSEL(:)=1.0_JPRB

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUJR',1,ZHOOK_HANDLE)
END SUBROUTINE SUJR

