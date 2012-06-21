      SUBROUTINE COV1

!**** *COV1*  - Controls the Kalman filter job at level 1.

!     Purpose.
!     --------
!           Controls the job at level 1.
!           Time transport of the covariances matrix

!**   Interface.
!     ----------
!        *CALL* *COV1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.     SU1YOM - initialize level 1 commons
!     ----------     SUFKAL - initialize Kalman filter parameters
!                    COV2   - level 2 control routine of Kalman filter job
!                    SUPM3D - General Setup of 3D LPM
!                    PM3D   - 3D local predictability model


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified   92-09-03 Call to SUFKAL by Francois Bouttier
!        Modified   93-06-02 Local predictability configurations
!        Modified : 94-09-30 3D Local predictability configuration
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF
      USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    Initialize YOMCT1.
!              ------------------

      CALL SU1YOM
      N1POS=0
      N1GDI=0
      N1SDI=0
!     ------------------------------------------------------------------

!*       2.    Initialize YOMKAL and YOMKAP.
!              -----------------------------

      IF (NCONF.EQ.351) THEN
        CALL SUPM3A
        CALL SUPM3B
      ELSE
        CALL SUFKAL
        CALL SUFKAP
      ENDIF
!     ------------------------------------------------------------------

!*       3.    Call level 2 control routine.
!              -----------------------------

      IF (NCONF.EQ.351) THEN
        WRITE(NULOUT,*) '3D local predictability model '
        CALL PM3D
      ELSEIF (NCONF.EQ.322) THEN
        WRITE(NULOUT,*) 'KALMAN FILTER WITH VORTICITY EQUATION MODEL'
        CALL COV2
      ELSEIF ((NCONF.EQ.371).OR.(NCONF.EQ.372)
     & .OR.(NCONF.EQ.373)) THEN
        WRITE(NULOUT,*) 'LOCAL PREDICTABILITY MODEL'
        CALL LOC2
      ELSE
        WRITE(NULOUT,*) '***ERROR COV1 : NCONF=',NCONF
        CALL ABOR1('SORRY, CONFIGURATION NOT IMPLEMENTED.')
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE COV1
