SUBROUTINE ACCNEMOFLUX( KSTGLO, KIDIA, KFDIA, &
     & PTAUX_OCE, PTAUY_OCE, PTAUX_ICE, PTAUY_ICE, &
     & PSSR_OCE, PSSR_ICE, &
     & PSNSR_OCE, PSNSR_ICE,PDQDT_ICE, &
     & PEVAP_TOT, PEVAP_ICE, PPRCP_LIQ, PPRCP_SOL, &
     & PFWRO1, PFWROD )
!
!**** *ACCNEMOFLUX*  - Accumulate flux data to be sent to the ocean and sea ice models
!
!     Purpose.
!     --------
!       Accumulate flux data to be sent to the ocean and sea ice models
!
!**   Interface.
!     ----------
!       *CALL*  *ACCNEMOFLUX(PTAUX_OCE,PTAUY_OCE,PTAUX_ICE,PTAUY_ICE, &
!         & PPMINE_OCE,PPMINE_ICE,PSNOW_FALL,PSNOW_EVAP,PSSR_OCE,PSNSR_OCE, &
!         & PDQDT_OCE,PTREF_OCE,PSSR_ICE,PSNSR_ICE,PDQDT_ICE,PTREF_ICE, &
!         & PFWRO1,PFWROD)
!
!     Input:
!     -----
!
!     Output:
!     ------
!
!     Method:
!     ------
!       
!     Externals:
!     ---------
!
!     Reference:
!     ---------
!
!     Author:
!     -------
!       C. A. Severijns, KNMI, 24-Jan-2008 (for ECEARTH-R0)
!
!     Modifications.
!     --------------
!       Klaus Wyser, SMHI, 28-Jan-2010 (for EC-EARTH v.3)
!       Linus Magnusson, ECMWF, Added to IFS
!
!     -----------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMCC   , ONLY : TAUX_OCE, TAUY_OCE, TAUX_ICE, TAUY_ICE, &
   & QS___OCE, QS___ICE, QNS__OCE, QNS__ICE, DQDT_ICE, &
   & EVAP_TOT, EVAP_ICE, PRCP_LIQ, PRCP_SOL, &
   & RUNOFF, LNEMOCOUP, LCOUPSIM

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSTGLO, KIDIA, KFDIA
REAL(KIND=JPRB),INTENT(IN), DIMENSION(KIDIA:KFDIA) :: &
     & PTAUX_OCE, PTAUY_OCE, PTAUX_ICE, PTAUY_ICE, &
     & PSSR_OCE, PSSR_ICE, &
     & PSNSR_OCE, PSNSR_ICE,PDQDT_ICE, &
     & PEVAP_TOT, PEVAP_ICE, PPRCP_LIQ, PPRCP_SOL, &
     & PFWRO1, PFWROD 


REAL(KIND=JPRB)    :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IST,IEND

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ACCNEMOFLUX',0,ZHOOK_HANDLE)

IF ((.NOT.LCOUPSIM).OR.LNEMOCOUP) THEN

   IST  = KSTGLO - 1 + KIDIA
   IEND = KSTGLO - 1 + KFDIA
   TAUX_OCE (IST:IEND) = TAUX_OCE (IST:IEND) + PTAUX_OCE (:)
   TAUY_OCE (IST:IEND) = TAUY_OCE (IST:IEND) + PTAUY_OCE (:)
   TAUX_ICE (IST:IEND) = TAUX_ICE (IST:IEND) + PTAUX_ICE (:)
   TAUY_ICE (IST:IEND) = TAUY_ICE (IST:IEND) + PTAUY_ICE (:)
   QS___OCE (IST:IEND) = QS___OCE (IST:IEND) + PSSR_OCE (:)
   QS___ICE (IST:IEND) = QS___ICE (IST:IEND) + PSSR_ICE (:)
   QNS__OCE (IST:IEND) = QNS__OCE (IST:IEND) + PSNSR_OCE (:)
   QNS__ICE (IST:IEND) = QNS__ICE (IST:IEND) + PSNSR_ICE (:)
   DQDT_ICE (IST:IEND) = DQDT_ICE (IST:IEND) + PDQDT_ICE (:)
   EVAP_TOT (IST:IEND) = EVAP_TOT (IST:IEND) + PEVAP_TOT (:)
   EVAP_ICE (IST:IEND) = EVAP_ICE (IST:IEND) + PEVAP_ICE (:)
   PRCP_LIQ (IST:IEND) = PRCP_LIQ (IST:IEND) + PPRCP_LIQ (:)
   PRCP_SOL (IST:IEND) = PRCP_SOL (IST:IEND) + PPRCP_SOL (:)
   RUNOFF (IST:IEND) = RUNOFF (IST:IEND) + PFWRO1 (:) + PFWROD (:)

ENDIF

IF (LHOOK) CALL DR_HOOK('ACCNEMOFLUX',1,ZHOOK_HANDLE)

END SUBROUTINE ACCNEMOFLUX
