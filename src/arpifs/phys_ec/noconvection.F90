SUBROUTINE NOCONVECTION(KDIM, &
 ! Output quantities
 &  FLUX, LLKEYS, PDIAG, AUXL )

!**** *NOCONVECTION* - Routine called when convection is bypassed

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions

!     ==== Input/Output ====
! FLUX         : Derived variable for fluxes
! LLKEYS       : Derived variable with keys
! PDIAG        : Derived variable for diagnostic quantities
! AUXL         : Derived variables for local auxiliary quantities

!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 2012-11-22  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM ,   JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, AUX_DIAG_TYPE, AUX_DIAG_LOCAL_TYPE, &
  &  KEYS_LOCAL_TYPE, FLUX_TYPE
USE YOEPHY   , ONLY : LEPCLD

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (KEYS_LOCAL_TYPE)         , INTENT(INOUT) :: LLKEYS
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JK, JL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('NOCONVECTION',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*         1.     NECESSARY COMPUTATIONS IF CONVECTION IS BY-PASSSED


DO JK=0,KDIM%KLEV
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    FLUX%PDIFCS(JL,JK)=0.0_JPRB
    FLUX%PDIFCQ(JL,JK)=0.0_JPRB
    FLUX%PFHPCL(JL,JK)=0.0_JPRB
    FLUX%PFHPCN(JL,JK)=0.0_JPRB
    FLUX%PFPLCL(JL,JK)=0.0_JPRB
    FLUX%PFPLCN(JL,JK)=0.0_JPRB
    FLUX%PSTRCU(JL,JK)=0.0_JPRB
    FLUX%PSTRCV(JL,JK)=0.0_JPRB
  ENDDO
ENDDO
IF(LEPCLD) THEN
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    LLKEYS%LLCUM(JL)=.FALSE.
    LLKEYS%LLSC (JL)=.FALSE.
  ENDDO
  DO JK=1,KDIM%KLEV
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      PDIAG%PMFD (JL,JK)=0.0_JPRB
      PDIAG%PMFU (JL,JK)=0.0_JPRB
      AUXL%ZLU  (JL,JK)=0.0_JPRB
      AUXL%ZLUDE(JL,JK)=0.0_JPRB
    ENDDO
  ENDDO
  DO JK=0,KDIM%KLEV
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      FLUX%PFCCQL(JL,JK)=0.0_JPRB
      FLUX%PFCCQN(JL,JK)=0.0_JPRB
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('NOCONVECTION',1,ZHOOK_HANDLE)
END SUBROUTINE NOCONVECTION
