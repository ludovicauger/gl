SUBROUTINE SUGCO0

!**** *SUGCO0 * - ROUTINE TO RESET TO 0 THE COUPLED FIELDS

!     PURPOSE.
!     --------
!        RESET YOMGCO ARRAY TO 0

!**   INTERFACE.
!     ----------
!        *CALL* *SUGCO0*

!     EXPLICIT ARGUMENTS :  NONE
!     --------------------

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGCO

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "IN CORE MODEL"

!     AUTHOR.
!     -------
!      C. DREVETON D'APRES SUGFU0 (25.05.92)

!     Modifications:
!     --------------
!      Modified 03-04-22 by P. Marquet (Cloud Forcing diag. in CUMCODM)
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,&
 & FHUMS    ,RUIST    ,FCHLL    ,FCHLN    ,FCHSS    ,&
 & FHUML    ,FHUMN    ,FRLDS    ,QWPRO    ,TMAX2    ,&
 & TMIN2    ,HSNOW    ,TSUR2    ,TSTS     ,TSFL     ,&
 & XPUQ     ,XPVQ     ,FCRFTH   ,FCRFSO

USE YOMMCC   , ONLY : LMCCDYNSEAICE, &
  & TAUX_OCE, TAUY_OCE, TAUX_ICE, TAUY_ICE, &
  & QS___OCE, QS___ICE, QNS__OCE, QNS__ICE, DQDT_ICE, &
  & EVAP_TOT, EVAP_ICE, PRCP_LIQ, PRCP_SOL, &
  & RUNOFF, OCERUNOFF

IMPLICIT NONE

!      ----------------------------------------------------------------

!*       1.    SET YOMGCO TO 0.
!              ---------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SUGCO0',0,ZHOOK_HANDLE)
FCHAS=0._JPRB
FRSOS=0._JPRB
FHUMS=0._JPRB
FCHLL=0._JPRB
FCHLN=0._JPRB
FCHSS=0._JPRB

STRSU=0._JPRB
STRSV=0._JPRB
RUIST=0._JPRB
FHUML=0._JPRB
FHUMN=0._JPRB
FRLDS=0._JPRB
QWPRO=0._JPRB
TMAX2=-1000._JPRB
TMIN2=1000._JPRB
HSNOW=0._JPRB
TSUR2=0._JPRB
TSTS =0._JPRB
TSFL =0._JPRB
XPUQ =0._JPRB
XPVQ =0._JPRB
FCRFTH=0._JPRB
FCRFSO=0._JPRB

IF(LMCCDYNSEAICE) THEN
  ! Reset to zero
  TAUX_OCE(:)=0.0_JPRB
  TAUY_OCE(:)=0.0_JPRB
  TAUX_ICE(:)=0.0_JPRB
  TAUY_ICE(:)=0.0_JPRB
  QS___OCE(:)=0.0_JPRB
  QS___ICE(:)=0.0_JPRB
  QNS__OCE(:)=0.0_JPRB
  QNS__ICE(:)=0.0_JPRB
  DQDT_ICE(:)=0.0_JPRB
  EVAP_TOT(:)=0.0_JPRB
  EVAP_ICE(:)=0.0_JPRB
  PRCP_LIQ(:)=0.0_JPRB
  PRCP_SOL(:)=0.0_JPRB
  RUNOFF(:)=0.0_JPRB
  OCERUNOFF(:)=0.0_JPRB
ENDIF

IF (LHOOK) CALL DR_HOOK('SUGCO0',1,ZHOOK_HANDLE)
END SUBROUTINE SUGCO0
