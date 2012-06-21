      SUBROUTINE COV2

!**** *COV2*  - Controls the covariances transport at level 2

!     Purpose.
!     --------
!           Controls the covariances transport at level 2

!**   Interface.
!     ----------
!        *CALL* *COV2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Parameters in common YOMKAL

!     Method.
!     -------
!        (See documentation)
!        1. Initialize first covariance matrix
!        2. Loop on interruptions defined by NFRKAL,NKALTS,NKALTY
!        3. Compute trajectory
!        4. Integrate in time the covariance matrix
!        5. Process the next interruption

!     Externals.
!     ----------
!        SUTRAJ,SUCOV,COVEVO
!        COVANA,COVIO,COVCOR,COVDIA,COVDBG,COVNOLI

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 87-10-15 Mats Hamrud and Philippe Courtier
!        Modified   91-xx-xx First working version by Pierre Gauthier
!        Modified   92-09-07 Rewriting by Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
      USE YOMDYN   , ONLY : TSTEP
      USE YOMKAL   , ONLY : NSTOPKF  ,NEVOCOV  ,NFRKAL   ,NKALTS   ,
     &            NKALTY   ,NKALTIM  ,NKALDT
      USE YOMKAP   , ONLY : NPARLOC

      IMPLICIT LOGICAL(L)

!*    1. Initializations.
!        ----------------

      LLEXTRA=.FALSE.
      LLEND=.FALSE.
      NKALDT=1
!           ALLOCATE EXTRA SPACE FOR TRAJECTORY
      CALL SUALLT
!           OPEN ASCII OUTPUT FIELDS FILE
      OPEN(NULUSR3,FILE='KALOUT')

      WRITE(NULOUT,*) 'START OF COV2 : CONTROL OF THE KALMAN FILTER'
      WRITE(NULOUT,*) '    All diagnostics are sent to file KALOUT'
      WRITE(NULOUT,*) '1. INITIALIZATION OF THE COVARIANCE MATRIX'
      CALL SUCOV


!*    2. Management of the time, loop start
!        ----------------------------------

      NKALTIM=0
      IPTRKAL=0
      WRITE(NULOUT,*) 'KALMAN FILTER TIMESTEP=',NKALTIM
      WRITE(NULOUT,*) ' Filter time (seconds) = ',NKALTIM*TSTEP
      WRITE(NULOUT,*) ' Filter time (hours) = ',NKALTIM*TSTEP/3600.

!        Here starts the loop

222   CONTINUE

!     Compute the length NKALDT of the prediction step
!       = remaining time until next interruption
!      IPTRKAL if non zero points to the former interruption
      IF (NKALTS(0).EQ.0) THEN
        NKALDT=NFRKAL
      ELSE
        IF (IPTRKAL.EQ.0) THEN
          NKALDT=NFRKAL*NKALTS(1)
        ELSE
          IF (IPTRKAL.LT.NKALTS(0)) THEN
            NKALDT=NFRKAL*(NKALTS(IPTRKAL+1)-NKALTS(IPTRKAL))
          ELSE
            NKALDT=NSTOPKF-NKALTIM
            LLEND=.TRUE.
          ENDIF
        ENDIF
      ENDIF
      IF (NKALTIM+NKALDT.GT.NSTOPKF) THEN
        NKALDT=NSTOPKF-NKALTIM
        WRITE(NULOUT,*) '***WARNING : TOO LONG LAST PREDICTION STEP'
        WRITE(NULOUT,*) '             HAS BEEN TRUNCATED AT NSTOPKF'
        LLEND=.TRUE.
      ENDIF
      WRITE(NULOUT,*)'--------------------------------------------'
      WRITE(NULOUT,*) 'PREDICTION STEP : LENGTH (TSTEPS) = ',NKALDT
      IF (LLEND) WRITE(NULOUT,*) 'THIS IS THE LAST STEP...'


!*    3. Prediction step of the E.K.F. trajectory
!        ----------------------------------------

      IF(NKALDT.GT.0) THEN
!       Stick to start of YOMSPT to avoid memory waste
!        (assumes NKALDT is less than NSTOP)
        NSTAR2=0
        NSTOP2=NKALDT
!       if LLEXTRA, then a trajectory has been read and it is not yet
!       exhausted, otherwise it is necessary to compute it
        IF (.NOT.LLEXTRA) CALL SUTRAJ
      ENDIF


!*    4. Prediction step of the Kalman Filter covariances
!        ------------------------------------------------

      IF ((NKALDT.GT.0).AND.(NEVOCOV.NE.0)) THEN
        CALL COVEVO
!       the trajectory must now be reinitialized for the next prediction
        LLEXTRA=.FALSE.
      ENDIF

!     4.9 Time advance
!         ------------
      IF(NKALTS(0).NE.0) IPTRKAL=IPTRKAL+1
      NKALTIM=NKALTIM+NKALDT
      WRITE(NULOUT,*) 'KALMAN FILTER TIMESTEP=',NKALTIM
      WRITE(NULOUT,*) ' Filter time (seconds) = ',NKALTIM*TSTEP
      WRITE(NULOUT,*) ' Filter time (hours) = ',NKALTIM*TSTEP/3600.

!*    5. Analysis/diagnostic step of the Kalman Filter
!        ---------------------------------------------

!       LLEND=.TRUE. means there is a break independently of NKALTS
      IF (.NOT.LLEND) THEN
!        IPTRKAL if nonzero is the interruption to process
        IF ((NKALTS(0).EQ.0).OR.(NFRKAL.EQ.0)) THEN
          ITYPKAL=NKALTY(0)
        ELSE
          ITYPKAL=NKALTY(IPTRKAL)
        ENDIF
        WRITE(NULOUT,*)'--------------------------------------------'
        WRITE(NULOUT,*)'*  PROCESSING INTERRUPTION NO.',IPTRKAL
        WRITE(NULOUT,*)'*  OF TYPE NKALTY = ',ITYPKAL
        WRITE(NULOUT,*)'--------------------------------------------'
!        Analysis
        IF (ITYPKAL.EQ.1) CALL COVANA
!        Non-Linearities parameterization
        IF (ITYPKAL.EQ.2) CALL COVNOLI
!        I/O of Kalman data
        IF ((ITYPKAL.GE.11).AND.(ITYPKAL.LE.29)) CALL COVIO(ITYPKAL)
!        If a trajectory has been read, tell it to SUTRAJ
        IF (ITYPKAL.EQ.24) LLEXTRA=.TRUE.
!        Sample some correlations
        IF (ITYPKAL.EQ.31) CALL COVCOR
!        Global matrix diagnostics
        IF (ITYPKAL.EQ.32) CALL COVDIA
!        Local covariance prediction
        IF ((ITYPKAL.EQ.41).AND.(NPARLOC.NE.0)) CALL COVPROJ
!        Debugging-oriented package
        IF (ITYPKAL.EQ.99) CALL COVDBG
      ENDIF
      WRITE(NULOUT,*) ' '


!*    6. Management of the time, loop end
!        --------------------------------

      IF (.NOT.LLEND) GOTO 222
      CLOSE(NULUSR3)
      WRITE(NULOUT,*) ' END OF THE KALMAN FILTER JOB.'

      RETURN
      END SUBROUTINE COV2
