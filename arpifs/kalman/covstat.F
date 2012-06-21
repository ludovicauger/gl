      SUBROUTINE COVSTAT

!**** *COVSTAT*  - Emulate operational method for first-guess error

!     Purpose.
!     --------
!           Degradated Kalman prediction step

!**   Interface.
!     ----------
!        *CALL* *COVSTAT

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : trajectory (on disk or in memory) for CNT3TL/CNT3AD
!        input/output : RCOVK matrix with amplified variances

!     Method.
!     -------
!         Like operational OI: multiply standard errors by
!         climatological coefficients, while the correlations
!         are unchanged.

!     Externals.
!     ----------
!        None.

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-09-10 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,RCOVK
      USE YOMDYN   , ONLY : TSTEP
      USE YOMKAL   , ONLY : ERRDYN
      USE YOMCST   , ONLY : RDAY

      IMPLICIT LOGICAL(L)

!*    1. Computations.
!        -------------

      WRITE(NULOUT,*) 'The spectral std errors grow according to '
      WRITE(NULOUT,*) 'error param ERRDYN (YOMKAL)'
      WRITE(NULOUT,*) 'The correlations are not changed.'

      ZTIM=TSTEP*(NSTOP2-NSTAR2)
      ZGRON=EXP(2.*ZTIM*ERRDYN*RDAY)
      DO J1=1,NVADIM
        DO J2=1,NVADIM
          RCOVK(J1,J2)=RCOVK(J1,J2)*ZGRON
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE COVSTAT
