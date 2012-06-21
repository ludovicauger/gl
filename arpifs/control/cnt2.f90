      SUBROUTINE CNT2

!**** *CNT2*  -  Controls integration job at level 2.

!     Purpose.
!     --------
!           Controls integration job at level 2.

!**   Interface.
!     ----------
!        *CALL* *CNT2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    SU2YOM - initialize level 2 commons
!     ----------    CNT3   - controls direct integration on level 3

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 91-09-25 Jean-Noel THEPAUT. cleaning of TL and AD.
!        Modified : 96-09-25 Florence Rabier. allocation for nconf=801
!        Modified : 98-08    Thierry Bergot. allocation for nconf=601 
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF    ,LELAM

      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------

!*       1.    Initialization.
!              ---------------


!*       1.1   Initialize YOMCT2.

      CALL SU2YOM

!*       1.2   ALLOCATE EXTRA SPACE FOR TRAJECTORY.

      IF(NCONF/100.EQ.1.OR.NCONF.EQ.801.OR.NCONF.EQ.601) THEN
        CALL SUALLT
        IF (LELAM) CALL SUELLT
      ENDIF
!     ------------------------------------------------------------------

!*       2.    Call level 3 control routine.
!              -----------------------------

      CALL CNT3

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CNT2
