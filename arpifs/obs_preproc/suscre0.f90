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
!     Erik Andersson 971017 : Move setting of CAMBPL to this routine
!     Per Unden      971030 : Add 925 standard level
!     ------------------------------------------------------------------


      USE YOMSCREE , ONLY : NAMBPL   ,ND1DQI   ,ND1DQS   ,NDFLMX
     &                     ,NDFLMN   ,NA1DQS   ,CA1DQS   ,CAMBPL
      USE YOMLEVSE , ONLY : NSTDPL
      USE YOMALIM  , ONLY : NFLLIM
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LSCREEN
      USE YOMCOSJO , ONLY : LTC

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*       1.    INITIALIZE ALL DIMENSIONS NEEDED FOR ALLOCATION
!              -----------------------------------------------

!           1.1   NUMBER OF STANDARD (MANDATORY) PRESSURE LEVELS

      NSTDPL = 16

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

      IF(LSCREEN) THEN

!           3.1   ARRAY LENGTH

        ND1DQI = 20
        ND1DQS = 1000

!           3.2   ALLOCATE THE ARRAYS

        ALLOCATE(NA1DQS(ND1DQI,ND1DQS))
        WRITE(NULOUT,9990) 'NA1DQS   ',SIZE(NA1DQS   ),SHAPE(NA1DQS   )
        ALLOCATE(CA1DQS(ND1DQI))
        WRITE(NULOUT,9990) 'CA1DQS   ',SIZE(CA1DQS   ),SHAPE(CA1DQS   )

!           3.3   INITIALIZE THE ARRAYS

        CA1DQS(:) = ' missing'
        NA1DQS(:,:) = 0
      ELSE
        ND1DQI = 0
        ND1DQS = 0
      ENDIF

!     ------------------------------------------------------------------

!*       4.    INITIALIZE CHARACTER CONSTANTS
!              ------------------------------

!           4.1   LIST OF AMBIGUOUS MOVING PLATFORMS
!                 NEEDED FOR TIME CORRELATED DATA, AS WELL AS SCREENING

      IF(LSCREEN .OR. LTC) THEN
        NAMBPL = 8
        ALLOCATE(CAMBPL(NAMBPL))
        WRITE(NULOUT,9990) 'CAMBPL   ',SIZE(CAMBPL   ),SHAPE(CAMBPL   )
        CAMBPL(1) = '    SHIP'
        CAMBPL(2) = '    BOUY'
        CAMBPL(3) = '    PLAT'
        CAMBPL(4) = '     XXX'
        CAMBPL(5) = '    XXXX'
        CAMBPL(6) = '     ///'
        CAMBPL(7) = '    ////'
        CAMBPL(8) = '    RIGG'
      ELSE
        NAMBPL = 0
      ENDIF

!     ------------------------------------------------------------------

!*       5.    RETURN
!              ------

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
      RETURN
      END SUBROUTINE SUSCRE0
