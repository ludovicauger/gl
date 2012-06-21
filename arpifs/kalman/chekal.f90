      SUBROUTINE CHEKAL

!**** *CHEKAL*  - Check input parameters for the Kalman filter

!     Purpose.
!     --------
!        Initialization.

!**   Interface.
!     ----------
!        *CALL* *CHEKAL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Input : common YOMKAL

!     Method.
!     -------
!        check parameters

!     Externals.
!     ----------
!        ABORT

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Meteo-France/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *METEO-FRANCE* 29 sept 1992

!     Modifications.
!     --------------
!        None
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NSMAX
      USE YOMCVA   , ONLY : NVADIM
      USE YOMCT0   , ONLY : NSTOP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMKAL   , ONLY : NEVOCOV  ,NSUCOV   ,NANALY   ,NCORREL  ,
     &            NCORDIA  ,ERRMOD   ,RADINIT  ,ERRSINI  ,ERRZNOR  ,
     &            ERRZSOU  ,ERRTROP  ,ERREQUA  ,ERREDEQ  ,NCUTERR  ,
     &            NGROUP   ,NFITVAR  ,NCARLO   ,NLANCZ   ,NFRKAL   ,
     &            NKALTS   ,NKALTY   ,ALACORR  ,THRESCO  ,NLTRA

      IMPLICIT LOGICAL (L)
!     ------------------------------------------------------------------

!*       1.    Check YOMKAL
!              -----------
!         Forecast control
      IF ((NEVOCOV.LT.0).OR.(NEVOCOV.GT.2)) THEN
        CALL ABOR1('KALMAN PREDIC. CONFIG NEVOCOV IS NOT SUPPORTED')
      ENDIF
      IF ((NEVOCOV.EQ.5).AND.((NGROUP.LT.1).OR.(NGROUP.GT.1))) THEN
        CALL ABOR1('KALMAN PARAM NGROUP IS OUT OF RANGE')
      ENDIF
      IF ((NEVOCOV.EQ.6).AND.(NCARLO.LT.1)) THEN
        CALL ABOR1('KALMAN PARAM NCARLO IS OUT OF RANGE')
      ENDIF
      IF ((NEVOCOV.EQ.7).AND.(NLANCZ.LT.NCARLO)) THEN
        CALL ABOR1('KALMAN PARAM NLANCZ IS TOO SMALL')
      ENDIF
      IF (ERRMOD.LT.0.) THEN
        CALL ABOR1('KALMAN PARAM ERRMOD IS NEGATIVE')
      ENDIF
      IF (ERRMOD.GT.1.) THEN
        CALL ABOR1('KALMAN PARAM ERRMOD IS SILLY')
      ENDIF
      IF(ABS(NCUTERR).GT.NSMAX) NCUTERR=NSMAX
      IF (NCUTERR.LT.0) THEN
        CALL ABOR1('KALMAN PARAM NCUTERR IS NEGATIVE')
      ENDIF
!         Covariance setup control
      IF ((NSUCOV.LT.0).OR.(NSUCOV.GT.3)) THEN
        CALL ABOR1('KALMAN SETUP CONFIG NSUCOV IS NOT SUPPORTED')
      ENDIF
      IF ((NSUCOV.LE.2).AND.(RADINIT.LE.1.E-10)) THEN
        CALL ABOR1('KALMAN RADIUS RADINIT IS TOO SMALL')
      ENDIF
      IF ((NSUCOV.EQ.1).AND.(ERRSINI.LT.1.E-15)) THEN
        CALL ABOR1('KALMAN STD.DEV ERRSINI IS TOO SMALL')
      ENDIF
      IF ((NSUCOV.EQ.1).AND.(ERRZNOR.LT.1.E-10)) THEN
        CALL ABOR1('KALMAN STD.DEV ERRZNOR IS TOO SMALL')
      ENDIF
      IF ((NSUCOV.EQ.1).AND.(ERRZSOU.LT.1.E-10)) THEN
        CALL ABOR1('KALMAN STD.DEV ERRZSOU IS TOO SMALL')
      ENDIF
      IF ((NSUCOV.EQ.1).AND.((ERRTROP.LT.0.).OR.(ERRTROP.GT.90.))) THEN
        CALL ABOR1('KALMAN LATITUDE ERRTROP IS SILLY')
      ENDIF
      IF ((NSUCOV.EQ.1).AND.((ERREQUA.LT.0.).OR.
     &(ERREQUA.GT.90.).OR.(ERREQUA.GT.ERRTROP))) THEN
        CALL ABOR1('KALMAN LATITUDE ERREQUA IS SILLY')
      ENDIF
      IF ((ERREDEQ.LT.0.).OR.(ERREDEQ.GT.1.)) THEN
        CALL ABOR1('KALMAN ERROR FACTOR AT EQUATOR ERREDEQ IS SILLY')
      ENDIF
      IF (NFITVAR.LT.1)THEN
        CALL ABOR1('KALMAN NUMBER OF ITER. NFITVAR MUST BE POSITIVE')
      ENDIF
!         Interruptions control
      IF (NFRKAL.LT.1) THEN
        CALL ABOR1('KALMAN PARAM NFRKAL MUST BE POSITIVE (TSTEP UNITS)')
      ENDIF
      NKALTS(0)=ABS(NKALTS(0))
      IF (NKALTS(0).GT.100) THEN
        CALL ABOR1('KALMAN PARAM NKALTS(0) MUST BE LESS THAN 100')
      ENDIF
      IF (NKALTS(0).GT.0) THEN
        JJ=0
        DO JK=1,NKALTS(0)
          JDTIM=NFRKAL*(NKALTS(JK)-JJ)
          JJ=NKALTS(JK)
          IF (JDTIM.LT.0) THEN
            WRITE(NULOUT,*) 'ERROR AT NKALTS(',JK,')'
            CALL ABOR1('KALMAN LIST NKALTS MUST BE INCREASING')
          ENDIF
          IF (JDTIM.GT.NSTOP) THEN
            WRITE(NULOUT,*) 'ERROR AT NKALTS(',JK,')'
            CALL ABOR1('KALMAN PREDIC. STEPS MUST BE SHORTER THAN 
     &       NSTOP')
          ENDIF
        ENDDO
        IF ((NKALTY(JJ).NE.0).AND.(NKALTY(JJ).NE.1).AND.
     &      (NKALTY(JJ).NE.2).AND.
     &      (NKALTY(JJ).NE.11).AND.(NKALTY(JJ).NE.12).AND.
     &      (NKALTY(JJ).NE.13).AND.(NKALTY(JJ).NE.14).AND.
     &      (NKALTY(JJ).NE.21).AND.
     &      (NKALTY(JJ).NE.22).AND.(NKALTY(JJ).NE.23).AND.
     &      (NKALTY(JJ).NE.24).AND.(NKALTY(JJ).NE.31).AND.
     &      (NKALTY(JJ).NE.32).AND.(NKALTY(JJ).NE.41).AND.
     &      (NKALTY(JJ).NE.99)) THEN
          WRITE(NULOUT,*) 'ERROR AT NKALTY(',JK,')=',NKALTY(JK)
          CALL ABOR1('KALMAN INTERRUPT CONFIG NKALTY IS NOT SUPPORTED')
        ENDIF
      ELSE
        IF ((NKALTY(0).LT.0).OR.(NKALTY(0).GT.10)) THEN
          WRITE(NULOUT,*) 'ERROR AT NKALTY(',0,')'
          CALL ABOR1('KALMAN INTERRUP.CONF.NKALTY(0) IS NOT SUPPORTED')
        ENDIF
      ENDIF
!        Configuration of analysis
      IF ((NANALY.LT.0).OR.(NANALY.GT.4)) THEN
        CALL ABOR1('KALMAN ANALYSIS CONFIG NANALY IS NOT SUPPORTED')
      ENDIF
      IF ((NLTRA.LT.1).OR.(NLTRA.GT.NVADIM)) THEN
        CALL ABOR1('KALMAN ANALYSIS PARAM NLTRA IS SILLY')
      ENDIF
!       Parameters of correlation sampling
      IF (NCORREL.LT.0) THEN
        CALL ABOR1('KALMAN PARAM NCORREL MUST BE POSITIVE')
      ENDIF
      IF (NCORREL.GT.100) THEN
        CALL ABOR1('KALMAN PARAM NCORREL MUST BE LESS THAN 100')
      ENDIF
      IF (NCORREL.GT.0) THEN
        DO JJ=1,NCORREL
          IF (ABS(ALACORR(JJ)).GT.90.) THEN
            CALL ABOR1('KALMAN PARAM ALACORR IS SILLY (DEGREES)')
          ENDIF
        ENDDO
      ENDIF
!       Parameters of global correlation diagnostics
      IF ((NCORDIA.LT.0).OR.(NCORDIA.GT.8)) THEN
        CALL ABOR1('KALMAN DIAG CONFIG NCORDIA IS NOT SUPPORTED')
      ENDIF
      IF ((THRESCO.LT.0.).OR.(THRESCO.GT.1.)) THEN
        CALL ABOR1('KALMAN CORREL THRESHOLD THRESCO IS SILLY')
      ENDIF

      WRITE(NULOUT,*) 'THE PARAMETERS HAVE BEEN SUCCESSFULLY CHECKED'
      WRITE(NULOUT,*) 'BY ROUTINE CHEKAL.'
      WRITE(NULOUT,*) '-----------------------------------------------'

      RETURN
      END SUBROUTINE CHEKAL
