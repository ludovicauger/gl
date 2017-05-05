!     ######spl
SUBROUTINE ARO_STARTBU( KIDIA, KFDIA, KRR,KSV,PRHODJ,&
                        & PRUS,PRVS,PRWS,PRTHS,PRRS,PRTKES,PRSVS,YDDDH, YDLDDH, YDMDDH)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!     Purpose.
!     --------
!            Prepare budget arrays at the start of budget calculations.

!**   Interface.
!     ----------
!        *CALL* *AROINI_BUDGET

!        Explicit arguments :
!        --------------------
!       None

!        Implicit arguments :
!        --------------------
!       None

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!
!     Author.
!     -------
!        T. Kovacic

!     Modifications.
!     --------------
!        Original :    05-05-06
!        19-Sept-08: O.Riviere Removal of unecessary part for new diagnostic data flow
!
!     ------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_BUDGET
USE MODI_BUDGET
USE DDH_MIX     , ONLY  : TYP_DDH
USE YOMLDDH     , ONLY  : TLDDH
USE YOMMDDH     , ONLY  : TMDDH
!
IMPLICIT NONE
!
!*       0.1   declarations of argument
!
INTEGER,                  INTENT(IN)  :: KIDIA
INTEGER,                  INTENT(IN)  :: KFDIA
INTEGER,                  INTENT(IN)  :: KRR     ! Number of moist variables
INTEGER,                  INTENT(IN)  :: KSV     ! Number of Scalar Variables
!
REAL, DIMENSION(:,:,:),   INTENT(IN)  :: PRHODJ         ! (Rho) dry * Jacobian
!
REAL, DIMENSION(:,:,:),   INTENT(IN) :: PRUS, PRVS, PRWS         ! Source
REAL, DIMENSION(:,:,:),   INTENT(IN) :: PRTHS, PRTKES            !   -
REAL, DIMENSION(:,:,:,:), INTENT(IN) :: PRRS, PRSVS              !  terms

TYPE(TYP_DDH)        , INTENT(INOUT) :: YDDDH
TYPE(TLDDH)        , INTENT(IN) :: YDLDDH
TYPE(TMDDH)        , INTENT(IN) :: YDMDDH
!
!
!*       0.2   Declarations of local variables :
!



!
    REAL(KIND=JPRB) :: ZHOOK_HANDLE
    IF (LHOOK) CALL DR_HOOK('ARO_STARTBU',0,ZHOOK_HANDLE)
    IF (LBUDGET_U)   CALL BUDGET (PRUS(:,:,:)*PRHODJ(:,:,:),1,'INIF_BU_RU',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_V)   CALL BUDGET (PRVS(:,:,:)*PRHODJ(:,:,:),2,'INIF_BU_RV',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_W)   CALL BUDGET (PRWS(:,:,:)*PRHODJ(:,:,:),3,'INIF_BU_RW',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_TH)  CALL BUDGET (PRTHS(:,:,:)*PRHODJ(:,:,:),4,'INIF_BU_RTH',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_TKE) CALL BUDGET (PRTKES(:,:,:)*PRHODJ(:,:,:),5,'INIF_BU_RTKE',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_RV)  CALL BUDGET (PRRS(:,:,:,1)*PRHODJ(:,:,:),6,'INIF_BU_RRV',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_RC)  CALL BUDGET (PRRS(:,:,:,2)*PRHODJ(:,:,:),7,'INIF_BU_RRC',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_RR)  CALL BUDGET (PRRS(:,:,:,3)*PRHODJ(:,:,:),8,'INIF_BU_RRR',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_RI)  CALL BUDGET (PRRS(:,:,:,4)*PRHODJ(:,:,:),9,'INIF_BU_RRI',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_RS)  CALL BUDGET (PRRS(:,:,:,5)*PRHODJ(:,:,:),10,'INIF_BU_RRS',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_RG)  CALL BUDGET (PRRS(:,:,:,6)*PRHODJ(:,:,:),11,'INIF_BU_RRG',YDDDH, YDLDDH, YDMDDH)
    IF (LBUDGET_RH)  CALL BUDGET (PRRS(:,:,:,7)*PRHODJ(:,:,:),12,'INIF_BU_RRH',YDDDH, YDLDDH, YDMDDH)
!

IF (LHOOK) CALL DR_HOOK('ARO_STARTBU',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_STARTBU
