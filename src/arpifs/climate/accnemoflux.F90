SUBROUTINE ACCNEMOFLUX( YDMCC,KSTGLO, KIDIA, KFDIA, &
     & PTAUX_OCE, PTAUY_OCE, PTAUX_ICE, PTAUY_ICE, &
     & PSSR_OCE, PSSR_ICE, &
     & PSNSR_OCE, PSNSR_ICE,PDQDT_ICE, &
     & PEVAP_TOT, PEVAP_ICE, PPRCP_LIQ, PPRCP_SOL, &
     & PFWRO1, PFWROD, PTCC, PLCC )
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
!         & PFWRO1,PFWROD,PTCC,PLCC)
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
!     F. Vana  05-Mar-2015  Support for single precision
!
!     -----------------------------------------------------------
USE PARKIND1  ,ONLY : JPRD, JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMCC   , ONLY : TMCC

IMPLICIT NONE

TYPE(TMCC)         ,INTENT(INOUT):: YDMCC
INTEGER(KIND=JPIM), INTENT(IN) :: KSTGLO, KIDIA, KFDIA
REAL(KIND=JPRB),INTENT(IN), DIMENSION(KIDIA:KFDIA) :: &
     & PTAUX_OCE, PTAUY_OCE, PTAUX_ICE, PTAUY_ICE, &
     & PSSR_OCE, PSSR_ICE, &
     & PSNSR_OCE, PSNSR_ICE,PDQDT_ICE, &
     & PEVAP_TOT, PEVAP_ICE, PPRCP_LIQ, PPRCP_SOL, &
     & PFWRO1, PFWROD, PTCC, PLCC


REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ACCNEMOFLUX',0,ZHOOK_HANDLE)

CALL ABOR1('ACCNEMOFLUX IS OBSOLETE AND SHOULD NOT BE CALLED')

IF (LHOOK) CALL DR_HOOK('ACCNEMOFLUX',1,ZHOOK_HANDLE)

END SUBROUTINE ACCNEMOFLUX
