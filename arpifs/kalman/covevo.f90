      SUBROUTINE COVEVO

!**** *COVEVO*  - Time integration of the covariance matrix

!     Purpose.
!     --------
!           Kalman-type prediction step

!**   Interface.
!     ----------
!        *CALL* *COVEVO

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : trajectory (on disk or in memory) for CNT3TL/CNT3AD
!        input/output : RCOVK matrix is updated according to the dynamics

!     Method.
!     -------
!        Depending on NEVOCOV configuration switch:
!         1. Brute force integration of lines and columns with CNT3TL
!         2. Build the explicit resolvent matrix and multiply Po
!         3. Like operational OI: multiply standard errors by
!            climatological coefficients
!         4. Improved parameterization of error growth
!         5. Bandwise approximation of the adjoint resolvent
!         6. Monte Carlo run on the covariance matrix
!         7. Monte Carlo run with largest eigvects of the tangent linear
!               ...
!         9. Add parameterization of model error afterwards

!     Externals.
!     ----------
!        COVSTAT,COVPARA,COVLOC,COVMOCA,COVUNST,COVERMO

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
      USE YOMCT1   , ONLY : N1HIS
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR5
      USE YOMCVA   , ONLY : NVADIM   ,VBZX     ,RCOVK
      USE YOMKAL   , ONLY : NEVOCOV  ,ERRLARG  ,NCUTERR
      USE YOMCAIN  , ONLY : CAIN     ,CAININ

      IMPLICIT LOGICAL(L)

!*    1. Initializations.
!        ----------------

      WRITE(NULOUT,*) 'PREDICTION STEP OF THE COVARIANCE MATRIX'
      N1HIS=0

!*    2. Brute-force method with heavy CPU: =2*NVADIM*CNT3TL
!        ---------------------------------------------------

      IF (NEVOCOV.EQ.1) THEN
        WRITE(NULOUT,*) ' BRUTE-FORCE METHOD : INTEGRATE ALL LINES AND'
        WRITE(NULOUT,*) ' COLUMNS WITH THE TANGENT LINEAR CNT3TL'
        WRITE(NULOUT,*)'NVADIM*2=',NVADIM*2,' T.L. INTEGRATIONS WILL BE'
        WRITE(NULOUT,*) 'PERFORMED.'
        WRITE(NULOUT,*) 'The output will be trashed into NULUSR5 during'
        WRITE(NULOUT,*) 'the integrations.'

!        2.1 Column integrations RCOVK=CNT3TL.RCOVK

        WRITE(NULOUT,*) ' '
        WRITE(NULOUT,*) 'COLUMN INTEGRATIONS:'
        DO J1=1,NVADIM
          IF ((10*(J1/10).EQ.J1).OR.(J1.LT.5).OR.(J1.GT.NVADIM-5))
     &     WRITE(NULOUT,*) '   Integration no.',J1
          DO J2=1,NVADIM
            VBZX(J2)=RCOVK(J2,J1)
          ENDDO
          CALL CAIN (VBZX)
          IULOUT=NULOUT
          NULOUT=NULUSR5
          CALL CNT3TL
          REWIND(NULUSR5)
          NULOUT=IULOUT
          CALL CAININ (VBZX)
          DO J2=1,NVADIM
            RCOVK(J2,J1)=VBZX(J2)
          ENDDO
        ENDDO

!        2.2 Line integrations (RCOVK)T=CNT3TL.(RCOVK)T

        WRITE(NULOUT,*) ' '
        WRITE(NULOUT,*) 'LINE INTEGRATIONS:'
        DO J1=1,NVADIM
          IF ((10*(J1/10).EQ.J1).OR.(J1.LT.5).OR.(J1.GT.NVADIM-5))
     &     WRITE(NULOUT,*) '   Integration no.',J1
          DO J2=1,NVADIM
            VBZX(J2)=RCOVK(J1,J2)
          ENDDO
          CALL CAIN (VBZX)
          IULOUT=NULOUT
          NULOUT=NULUSR5
          CALL CNT3TL
          REWIND(NULUSR5)
          NULOUT=IULOUT
          CALL CAININ (VBZX)
          DO J2=1,NVADIM
            RCOVK(J1,J2)=VBZX(J2)
          ENDDO
        ENDDO
        WRITE(NULOUT,*) 'MATRIX INTEGRATION OK.'
      ENDIF

!*    3. Method of explicit resolvent: CPU=NVADIM*CNT3TL
!        -----------------------------------------------

      IF (NEVOCOV.EQ.2) THEN
        WRITE(NULOUT,*) ' EXPLICIT RESOLVENT METHOD : BUILD THE MATRIX'
        WRITE(NULOUT,*) ' OF CNT3TL (SIZE NVADIM*NVADIM) AND MULTIPLY.'
!       The actual computation is in a subroutine to keep the definition
!       of the large resolvent matrix optional
        CALL COVEXPL
        WRITE(NULOUT,*) 'MATRIX INTEGRATION OK.'
      ENDIF

!*    4. Method of exponential variance growth
!        -------------------------------------

      IF (NEVOCOV.EQ.3) THEN
        WRITE(NULOUT,*) ' SIMPLE VARIANCE GROWTH METHOD :'
        CALL COVSTAT
      ENDIF

!*    5. Method of exponential variance growth
!        -------------------------------------

      IF (NEVOCOV.EQ.4) THEN
        WRITE(NULOUT,*) ' ELABORATE VARIANCE GROWTH METHOD '
        CALL COVPARA
      ENDIF

!*    6. Bandwise approximation method
!        -----------------------------

      IF (NEVOCOV.EQ.5) THEN
        WRITE(NULOUT,*) ' BANDWISE RESOLVENT APPROXIMATION METHOD'
        CALL COVLOC
      ENDIF

!*    7. Approximation by largest variances
!        ----------------------------------

      IF (NEVOCOV.EQ.6) THEN
        WRITE(NULOUT,*) ' LARGEST VARIANCES APPROXIMATION METHOD'
        CALL COVMOCA
      ENDIF

!*    8. Approximation by unstable eigenvectors
!        --------------------------------------

      IF (NEVOCOV.EQ.7) THEN
        WRITE(NULOUT,*) ' UNSTABLE MANIFOLD APPROXIMATION METHOD'
        CALL COVUNST
      ENDIF

!*    9. Model error at the end of prediction cycle
!        ------------------------------------------

      IF ((ERRLARG.EQ.0.).AND.(NCUTERR.EQ.NSMAX)) THEN
        WRITE(NULOUT,*) 'NO MODEL ERROR IS ADDED.'
      ELSE
        WRITE(NULOUT,*)'ADDING MODEL ERROR AT THE END OF PREDICTION'
        CALL COVERMO
      ENDIF

      RETURN
      END SUBROUTINE COVEVO
