      SUBROUTINE SUSCRE0

!**** *SUSCRE0*  -  Setup screening commons on level 0

!     Purpose.
!     --------
!           Setup screening commons

!**   Interface.
!     ----------
!        *CALL* *SUSCRE0

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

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
!        Heikki Jarvinen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-03-15
!        Modified : 
!     ------------------------------------------------------------------


      USE YOMSCREE , ONLY : ND1DQS   ,NDFLMX   ,NDFLMN   ,NA1DQS
      USE YOMLEVSE , ONLY : NSTDPL
      USE YOMALIM  , ONLY : NFLLIM
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*       1.    INITIALIZE ALL DIMENSIONS NEEDED FOR ALLOCATION
!              -----------------------------------------------

!           1.1   NUMBER OF STANDARD (MANDATORY) PRESSURE LEVELS

      NSTDPL = 15

!     ------------------------------------------------------------------

!*       2.    INITIALIZE NUMERIC CONSTANTS
!              ----------------------------

!           2.1   MAXIMUM AND MINUMUM VALUES OF A DATUM FLAG

      NDFLMX = 3
      NDFLMN = 0

!*          2.2  FLAG LIMITS

      NFLLIM(0:3) = (/0,1,2,3/)

!     ------------------------------------------------------------------

!*       3.    ALLOCATE/INITIALIZE AN ARRAY FOR 1DVAR QUALITY STATISTICS
!              ---------------------------------------------------------

!           3.1   ARRAY LENGTH

      ND1DQS = 1000

!           3.2   ALLOCATE THE ARRAY

      ALLOCATE(NA1DQS(ND1DQS))
      WRITE(NULOUT,9990) 'NA1DQS   ',SIZE(NA1DQS   ),SHAPE(NA1DQS   )
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!           3.3   INITIALIZE THE ARRAY

      NA1DQS(:) = 0

!     ------------------------------------------------------------------

!*       4.    RETURN
!              ------

      RETURN
      END SUBROUTINE SUSCRE0
