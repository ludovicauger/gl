SUBROUTINE SEKF_GAIN(KL,KBLOCK,KOBS,KVAR,POERR,PBACK,POBS,PMOD,POCGR,PINC,PCANER)

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMLUN    ,ONLY : NULOUT

USE YOMSEKF   ,ONLY : NREF_BLOCK, NREF_GP

#ifdef DOC

!**** *SEKF_GAIN*  - Compute Kalman Gain

!     Input parameters.
!     -----------------

!     KL         :  Grid point index within NPROMA chunk
!     KBLOCK     :  NPROMA chunk index
!     KOBS       :  number of observations
!     KVAR       :  number of control variables
!     POERR      :  observation errors
!     PBACK      :  background error covariance matrix
!     POBS       :  observations
!     PMOD       :  modeled first guess
!     POCGR      :  linearized observation operator H

!     Output parameters.
!     -----------------

!     PINC       :  soil mositure analysis increments
!     PCANER     :  updated analysis error

!     Purpose.
!     --------
!     (1) Compute the gain matrix K for the SEKF soil moisture analysis

!**   Interface.
!     ----------
!        *CALL* *SEKF_GAIN(...)

!     Explicit arguments :	   None
!     --------------------

!     Implicit arguments :      None
!     --------------------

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
!        M. Drusch  *ECMWF*

!     Modifications.
!     --------------
!
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL(KIND=JPRB)     ::  ZHOOK_HANDLE

INTEGER(KIND=JPIM), INTENT(IN)  ::  KVAR
INTEGER(KIND=JPIM), INTENT(IN)  ::  KOBS
INTEGER(KIND=JPIM), INTENT(IN)  ::  KL
INTEGER(KIND=JPIM), INTENT(IN)  ::  KBLOCK

REAL(KIND=JPRB), INTENT(IN)     ::  POCGR(KOBS,KVAR)
REAL(KIND=JPRB), INTENT(IN)     ::  PBACK(KVAR,KVAR)
REAL(KIND=JPRB), INTENT(IN)     ::  POERR(KOBS)
REAL(KIND=JPRB), INTENT(IN)     ::  POBS(KOBS)
REAL(KIND=JPRB), INTENT(IN)     ::  PMOD(KOBS)

REAL(KIND=JPRB), INTENT(OUT)    ::  PINC(KVAR)
REAL(KIND=JPRB), INTENT(INOUT)  ::  PCANER(KVAR,KVAR)

REAL(KIND=JPRB)     ::  ZOERR_I(KOBS,KOBS)
REAL(KIND=JPRB)     ::  ZBACK_I(KOBS,KOBS)
REAL(KIND=JPRB)     ::  ZMAT(KVAR,KOBS)
REAL(KIND=JPRB)     ::  ZMAT1(KOBS)
REAL(KIND=JPRB)     ::  ZMAT2(KVAR)
REAL(KIND=JPRB)     ::  ZMAT3(KVAR,KOBS)
REAL(KIND=JPRB)     ::  ZKMAT(KVAR,KOBS)
REAL(KIND=JPRB)     ::  ZAERRM(KVAR,KVAR)
REAL(KIND=JPRB)     ::  ZMMO(KOBS)
REAL(KIND=JPRB)     ::  ZINC2(KVAR)

INTEGER(KIND=JPIM)  ::  J1, J2, J3

#include "sekf_matinv.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SEKF_GAIN',0,ZHOOK_HANDLE)

!*    1.0 Initialize dummy matrices and PINC
!     --------------------------------------

DO J1 = 1,KVAR
  DO J2 = 1,KOBS
    ZMAT(J1,J2) = 0.0
    ZMAT3(J1,J2) = 0.0
    ZKMAT(J1,J2) = 0.0
  ENDDO
  PINC(J1) = 0.0
  ZINC2(J1) = 0.0
  ZMAT2(J1) = 0.0
ENDDO
DO J1 = 1,KOBS
  ZMAT1 = 0.0
ENDDO
DO J1 = 1,KVAR
  DO J2 = 1,KVAR
    ZAERRM(J1,J2) = 0.0
  ENDDO
ENDDO

!*    2.0 Invert error matrices R and B
!     ---------------------------------

DO J1 = 1,KOBS
  DO J2 = 1,KOBS
    ZOERR_I(J1,J2) = 0.0_JPRB
  ENDDO
  ZOERR_I(J1,J1) = POERR(J1)
ENDDO
CALL SEKF_MATINV(ZOERR_I)

DO J1 = 1,KVAR
  DO J2 = 1,KVAR
    ZBACK_I(J1,J2) = PBACK(J1,J2)
  ENDDO
ENDDO

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN
  WRITE(NULOUT,*) 'Background error B ... (NVAR*NVAR):'
  DO J1 = 1,KVAR
    WRITE(NULOUT,*) (ZBACK_I(J1,J2),J2=1,KVAR)
  ENDDO
ENDIF

CALL SEKF_MATINV(ZBACK_I)

!*    3.0 Compute [Ht*(R-1)*H + (B-1)]-1
!     ----------------------------------

DO J1 = 1,KVAR
  DO J2 = 1,KOBS
    DO J3 = 1,KOBS
      ZMAT(J1,J2) = ZMAT(J1,J2) + POCGR(J3,J1)*ZOERR_I(J3,J2)
    ENDDO
  ENDDO
ENDDO

DO J1 = 1,KVAR
  DO J2 = 1,KVAR
    DO J3 = 1,KOBS
      ZAERRM(J1,J2) = ZAERRM(J1,J2) + ZMAT(J1,J3)*POCGR(J3,J2)
    ENDDO
  ENDDO
ENDDO

DO J1 = 1,KVAR
  DO J2 = 1,KVAR
    ZAERRM(J1,J2) = ZAERRM(J1,J2) + ZBACK_I(J1,J2)
  ENDDO
ENDDO
CALL SEKF_MATINV(ZAERRM)

PCANER(:,:) = ZAERRM(:,:)

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN
  WRITE(NULOUT,*) '[Ht*(R-1)*H + (B-1)]-1 (NVAR*NVAR):'
  DO J1 = 1,KVAR
    WRITE(NULOUT,*) (ZAERRM(J1,J2),J2=1,KVAR)
  ENDDO
ENDIF

!*    4.0 Compute gain K
!     ---------------------------------------------

DO J1 = 1,KVAR
  DO J2 = 1,KOBS
    DO J3 = 1,KOBS
      ZMAT3(J1,J2) = ZMAT3(J1,J2) + ZOERR_I(J2,J3) * POCGR(J3,J1)
    ENDDO
  ENDDO
ENDDO

DO J1 = 1,KOBS
  DO J2 = 1,KVAR
    DO J3 = 1,KVAR
      ZKMAT(J2,J1) = ZKMAT(J2,J1) + ZAERRM(J2,J3) * ZMAT3(J3,J1)
    ENDDO
  ENDDO
ENDDO

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN
  WRITE(NULOUT,*) 'Kalman Gain G (NVAR*NOBS):'
  DO J2 = 1,KVAR
    WRITE(NULOUT,'(6(1x,f12.8))') (ZKMAT(J2,J1),J1=1,KOBS)
  ENDDO
ENDIF

!*    5.0 Compute y - H*xb / observation - forecast
!     ---------------------------------------------

DO J1 = 1,KOBS
  ZMMO(J1) = POBS(J1) - PMOD(J1)
ENDDO

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN
  WRITE(NULOUT,*) 'y - H*xb / observation - forecast (KOBS):'
  WRITE(NULOUT,'(6(1x,f12.8))') (ZMMO(J1),J1=1,KOBS)
ENDIF

!*    6.0 Compute analysis increments (SCM set up)
!     --------------------------------------------

DO J1 = 1,KOBS
  DO J2 = 1,KOBS
      ZMAT1(J1) = ZMAT1(J1) + ZMMO(J2) * ZOERR_I(J1,J2)
  ENDDO
ENDDO

DO J1 = 1,KVAR
  DO J2 = 1,KOBS
      ZMAT2(J1) = ZMAT2(J1) + ZMAT1(J2) * POCGR(J2,J1)
  ENDDO
ENDDO

DO J1 = 1,KVAR
  DO J2 = 1,KVAR
      PINC(J1) = PINC(J1) + ZAERRM(J1,J2) * ZMAT2(J2)
  ENDDO
ENDDO

!*    7.0 Compute analysis increments from gain matrix
!     ------------------------------------------------

DO J1 = 1,KVAR
  DO J2 = 1,KOBS
    ZINC2(J1) = ZINC2(J1) + ZKMAT(J1,J2) * ZMMO(J2)
  ENDDO
ENDDO

IF (KL==NREF_GP .AND. KBLOCK==NREF_BLOCK) THEN
  WRITE(NULOUT,*) 'Soil moisture increments (ZINC2):'
  WRITE(NULOUT,*) (ZINC2(J1),J1=1,KVAR)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SEKF_GAIN',1,ZHOOK_HANDLE)
END SUBROUTINE SEKF_GAIN
