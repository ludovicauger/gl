      SUBROUTINE COVANA

!**** *COVANA*  - Control of the analysis

!     Purpose.
!     --------
!           Kalman analysis step

!**   Interface.
!     ----------
!        *CALL* *COVANA

!     Explicit arguments :
!     --------------------
!        None.

!     Implicit arguments :
!     --------------------
!        NANALY (input) : configuration of the analysis

!     Method.
!     -------
!        According to NANALY :
!        0 : No analysis
!        1 : Kalman Filter analysis
!        2 : Emulation of operational OI
!        3 : Read an obs file, write its useful part only

!     Externals.
!     ----------
!        COVANKA,COVANOI

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-09-14 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMKAL   , ONLY : NANALY

      IMPLICIT LOGICAL(L)

!*    1. Initializations.
!        ----------------

      WRITE(NULOUT,*) 'KALMAN FILTER ANALYSIS STEP :'
      IF (NANALY.EQ.0) THEN
        WRITE(NULOUT,*) 'NO ANALYSIS IS PERFORMED.'
      ENDIF

!*    2. Kalman Filter analysis
!        ----------------------

      IF (NANALY.EQ.1) THEN
        WRITE(NULOUT,*) ' UPDATE MODEL STATE AND COVARIANCES.'
        CALL COVANKA
      ENDIF

!*    3. Emulation of Canari
!        -------------------

      IF (NANALY.EQ.2) THEN
        WRITE(NULOUT,*) ' EMULATION OF OPERATIONAL O.I.'
        CALL COVANOI
      ENDIF

!*    4. Utility : build a small obs file
!        --------------------------------

      IF (NANALY.EQ.3) THEN
        WRITE(NULOUT,*) ' EXTRACTION OF A SMALL OBS FILE'
        CALL COVSMOB
      ENDIF

!*    5. Covariance gain equation
!        ------------------------

      IF (NANALY.EQ.4) THEN
        WRITE(NULOUT,*) ' ANALYSIS GAIN FOR THE COVARIANCES ONLY'
        CALL COVGACO
      ENDIF

      RETURN
      END SUBROUTINE COVANA
