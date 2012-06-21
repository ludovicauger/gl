      SUBROUTINE COVERMO

!**** *COVERMO*  - Add the model error statistics to the cov matrix

!     Purpose.
!     --------
!           Model error effect on the Kalman filter

!**   Interface.
!     ----------
!        *CALL* *COVERMO

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : model state in VBZG, parameters in YOMKAL
!        input/output : RCOVK matrix is updated

!     Method.
!     -------
!       This one is silly, I know. It is even absurd for a rest-state
!       trajectory.
!           Hypothesis :
!         The error is proportional to model energy, grows exponentially,
!         is spectrally uncorrelated and its growth rate is a function
!         of wavenumber only.
!         The fraction of the model energy entering in the error is given
!         by the coefficient ERRMOD.
!         Its growth rate (inverse of the e-folding time, in days-1)
!         is given by ERRLARG,NCUTERR and ERRSMAL.
!         Errors may be much larger than model energy at small scales
!         because of upscale turbulent energy cascade (Leith,1972).
!         The resulting matrix is assumed to be diagonal in spectral space.
!         Consequently, squared error is added to the diagonal of RCOVK.
!         This can only increase its positiveness.

!     Externals.
!     ----------
!        SPNORM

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

      USE YOMDIM   , ONLY : NSMAX
      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,VBZX     ,VBZG     ,RCOVK
      USE YOMDYN   , ONLY : TSTEP
      USE YOMKAL   , ONLY : ERRMOD   ,ERRSMAL  ,NCUTERR
      USE YOMCST   , ONLY : RDAY
      USE YOMLAP   , ONLY : NASN0
      USE YOMCAIN  , ONLY : CAIN

      IMPLICIT LOGICAL(L)

!*    1. Compute the error over the prediction cycle.
!        --------------------------------------------

      ZTIM=TSTEP*(NSTOP2-NSTAR2)
      DO JN=0,NSMAX
        IF (JN.LE.NCUTERR) THEN
          ZGRORAT=ERRSMAL
        ELSE
          ZGRORAT=ERRSMAL*EXP(ERRSMAL*LOG(REAL(JN-NCUTERR)))
        ENDIF
        ZAMPERR=EXP(ZTIM*ZGRORAT*RDAY)
        DO JM=-JN,JN
          VBZX(NASN0(JN)+JM)=VBZG(NASN0(JN)+JM)*ERRMOD*ZAMPERR
        ENDDO
      ENDDO

!*    2. Check its spectrum
!        ------------------

      WRITE(NULOUT,*) 'SPECTRUM OF THE ADDED STANDARD ERROR:'
      CALL CAIN (VBZX)
      CALL SPNORM(0)

!*    3. Add the error matrix
!        --------------------

      DO J1=1,NVADIM
        RCOVK(J1,J1)=RCOVK(J1,J1)+VBZX(J1)*VBZX(J1)
      ENDDO

      RETURN
      END SUBROUTINE COVERMO
