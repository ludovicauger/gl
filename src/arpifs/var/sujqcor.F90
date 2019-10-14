SUBROUTINE SUJQCOR(YDLAP,KLEV,KSMAX,PCOV,PVCORIN,PVCOR,PHCOR,CDVAR)

!     Purpose.
!     --------
!       Compute vertical and horizontal model error covariances
!       from input data.
!       Adapted from SUJBCOR.

!     Author.
!     -------
!       Yannick Tremolet

!     Modifications.
!     --------------
!       Original  : 12-May-2004
!     K.Yessad   : Nov 2006  Check that the matrix entering EIGENMD is positive
!       definite.
! ------------------------------------------------------------------

USE YOMLAP   , ONLY : TLAP
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR

! ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLAP)        , INTENT(IN)           :: YDLAP
INTEGER(KIND=JPIM), INTENT(IN)           :: KLEV, KSMAX
REAL(KIND=JPRB)   , INTENT(IN)           :: PCOV   (KLEV,KLEV,0:KSMAX)
REAL(KIND=JPRB)   , INTENT(OUT)          :: PVCORIN(KLEV,KLEV,0:KSMAX)
REAL(KIND=JPRB)   , INTENT(OUT)          :: PVCOR  (KLEV,KLEV,0:KSMAX)
REAL(KIND=JPRB)   , INTENT(OUT)          :: PHCOR(KLEV,0:KSMAX)
CHARACTER(LEN=*)  , INTENT(IN), OPTIONAL :: CDVAR

! ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZCOR(KLEV,KLEV), ZTCOV(KLEV,KLEV)
REAL(KIND=JPRB) :: ZEIGVECS(KLEV,KLEV), ZEIGVALS(KLEV)
REAL(KIND=JPRB) :: ZTCOR(KLEV,KLEV), ZSPLSC(KLEV)

INTEGER(KIND=JPIM) :: JL, JK, JN
REAL(KIND=JPRB) :: ZZ, ZN
LOGICAL :: LLEVI,LLEVN,LLEVZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "eigenmd.intfb.h"
#include "multvdv.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJQCOR',0,ZHOOK_HANDLE)
ASSOCIATE(RLAPDI=>YDLAP%RLAPDI)
! ------------------------------------------------------------------

! 1. Compute the vertical correlation matrices

! This could be distributed in the same way as spectral wavenumbers
! if it becomes expensive. YT.

CALL GSTATS(1456,0)

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JN,JK,JL,ZCOR,ZEIGVECS,ZEIGVALS,LLEVI,LLEVN,LLEVZ)
DO JN=0,KSMAX
! Normalize covariances
  DO JK=1,KLEV
    DO JL=1,KLEV
      ZCOR(JL,JK) = PCOV(JL,JK,JN)/SQRT(PCOV(JL,JL,JN)*PCOV(JK,JK,JN))
    ENDDO
  ENDDO

! Compute eigenvalues and eigenvectors of inverse correlation matrices
  CALL EIGENMD(ZCOR,ZEIGVECS,ZEIGVALS,KLEV,LLEVI,LLEVN,LLEVZ)
  IF (LLEVI) THEN
    WRITE(NULERR,*) ' SUJQCOR: ZCOR has at least one not real eigenvalue.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVN) THEN
    WRITE(NULERR,*) ' SUJQCOR: ZCOR has at least one real eigenvalue < 0.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVZ) THEN
    WRITE(NULERR,*) ' SUJQCOR: ZCOR has at least one real eigenvalue = 0.'
    WRITE(NULERR,*) ' for total wavenumber =',JN
  ENDIF
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL FLUSH(NULERR)
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL ABOR1(' SUJQCOR: ABOR1 nr 1a')
  ZEIGVALS(:)=SQRT(ZEIGVALS(:))

! Form inverse square root of correlation matrices and inverse
  CALL MULTVDV(ZEIGVECS,ZEIGVALS,PVCORIN(:,:,JN))
  ZEIGVALS(:)=1.0_JPRB/ZEIGVALS(:)
  CALL MULTVDV(ZEIGVECS,ZEIGVALS,PVCOR  (:,:,JN))
ENDDO
!$OMP END PARALLEL DO

! ------------------------------------------------------------------

! 2. Compute the horizontal correlation matrices

! Extract the horizontal variance spectra, level by level

ZTCOV(:,:)=PCOV(:,:,0)
DO JN=1,KSMAX
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JK,JL)
  DO JK=1,KLEV
    DO JL=1,KLEV
      ZTCOV(JL,JK) = ZTCOV(JL,JK) + PCOV(JL,JK,JN)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDDO

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JN,JL)
DO JN=0,KSMAX
  DO JL=1,KLEV
    PHCOR(JL,JN) = PCOV(JL,JL,JN) / ZTCOV(JL,JL)
  ENDDO
ENDDO
!$OMP END PARALLEL DO

! Form inverse square root of the horizontal correlation
! spectra - remember the 2n+1 factor !

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JN,ZN,JL)
DO JN=0,KSMAX
  ZN=SQRT(REAL(2*JN+1,JPRB))
  DO JL=1,KLEV
    PHCOR(JL,JN) = ZN / SQRT(PHCOR(JL,JN))
  ENDDO
ENDDO
!$OMP END PARALLEL DO

! ------------------------------------------------------------------
! 3. Diagnostics

IF (PRESENT(CDVAR)) THEN

! Print implied vertical correlations
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JK,JL)
  DO JK=1,KLEV
    DO JL=1,KLEV
      ZTCOR(JL,JK)=ZTCOV(JL,JK)/SQRT(ZTCOV(JL,JL)*ZTCOV(JK,JK))
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

  WRITE(NULOUT,*)' Diagnostics of the average vertical correlations:'
  WRITE(NULOUT,*)CDVAR,' correlations (*100)'
  WRITE(NULOUT,832)(JL, JL=1,KLEV)
  DO JK=1,KLEV
    WRITE(NULOUT,831)(NINT(100._JPRB*ZTCOR(JL,JK)),JL=1,KLEV)
  ENDDO
  831 FORMAT(1X,100I3)
  832 FORMAT(/1X,100I3)

! Print implied horizontal correlation structures
!   Warning: this will make sense only if FGSCNM contains Ch^-1/2, not Ch
!   Print actual length scale of spectrally fitted
!   correlation function. L**2=-2*F(0)/Laplace(F)(0)
!   (The '2' should be there in the 2D-case (Daley p.110)

  WRITE(NULOUT,*)' Diagnostics of the horizontal correlations :'
  ZSPLSC(:)=0.0
  DO JN=0,KSMAX
    ZZ=RLAPDI(JN)*REAL(2*JN+1,JPRB)
    DO JL=1,KLEV
      ZSPLSC(JL)=ZSPLSC(JL)+ZZ/(PHCOR(JL,JN)**2)  
    ENDDO
  ENDDO
  ZSPLSC(:)=SQRT( -2.0_JPRB/ ZSPLSC(:) )
  WRITE(NULOUT,*)CDVAR,' correlation length scales (km):'
  WRITE(NULOUT,FMT='(1X,100F8.1)')ZSPLSC(1:KLEV)/1000.0_JPRB
ENDIF
CALL GSTATS(1456,1)

! ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUJQCOR',1,ZHOOK_HANDLE)
END SUBROUTINE SUJQCOR
