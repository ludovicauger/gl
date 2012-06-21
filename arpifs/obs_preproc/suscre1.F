      SUBROUTINE SUSCRE1

!**** *SUSCRE1*  -  Setup screening commons on level 1

!     Purpose.
!     --------
!           Setup screening commons

!**   Interface.
!     ----------
!        *CALL* *SUSCRE1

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

!        SUALSCRE - ALLOCATE TABLES FOR SCREENING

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


      USE YOMSCREE , ONLY : NIDAIR   ,NGLSYN   ,NGLSHI   ,NGLAIR   ,
     &            NGLDRI   ,NGLTOV   ,NGLSSM   ,NCDYTL   ,NCDSTL   ,
     &            NCDATL   ,NCDDTL   ,NCDTTL   ,NCDITL   ,NAMBPL   ,
     &            NRDBRR   ,NRDBRD   ,NREVTOT  ,NDEVTOT  ,NDOBVA   ,
     &            NDEPEX   ,NDEPNE   ,CAMBPL
      USE YOMLEVSE , ONLY : NLLNVA   ,NLLNDA   ,N2MUPNT  ,N2MVPNT  ,
     &            N2MTPNT  ,N2MRPNT  ,NUPNT    ,NVPNT    ,NZPNT    ,
     &            NTPNT    ,NRPNT    ,RSTDPL

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*       1.    INITIALIZE ALL DIMENSIONS NEEDED FOR ALLOCATION
!              -----------------------------------------------

!           1.1   LEVEL SELECTION TABLES

      NLLNVA  =   9
      NLLNDA  = 200

!           1.3   LIST OF AMBIGUOUS MOVING PLATFORMS

      NAMBPL = 8

!     ------------------------------------------------------------------

!*       2.    ALLOCATE TABLES FOR SCREENING
!              -----------------------------

      CALL SUALSCRE

!     ------------------------------------------------------------------

!*       3.    INITIALIZE NUMERIC CONSTANTS
!              ----------------------------

!           3.1   STANDARD (MANDATORY) PRESSURE LEVELS (IN PASCALS)

      RSTDPL ( 1) =   1000.
      RSTDPL ( 2) =   2000.
      RSTDPL ( 3) =   3000.
      RSTDPL ( 4) =   5000.
      RSTDPL ( 5) =   7000.
      RSTDPL ( 6) =  10000.
      RSTDPL ( 7) =  15000.
      RSTDPL ( 8) =  20000.
      RSTDPL ( 9) =  25000.
      RSTDPL (10) =  30000.
      RSTDPL (11) =  40000.
      RSTDPL (12) =  50000.
      RSTDPL (13) =  70000.
      RSTDPL (14) =  85000.
      RSTDPL (15) = 100000.

!           3.2   LEVEL SELECTION

      N2MUPNT =   1
      N2MVPNT =   2
      N2MTPNT =   3
      N2MRPNT =   4
      NUPNT   =   5
      NVPNT   =   6
      NZPNT   =   7
      NTPNT   =   8
      NRPNT   =   9

!     ------------------------------------------------------------------

!*       4.    INITIALIZE CHARACTER CONSTANTS
!              ------------------------------

!           4.1   LIST OF AMBIGUOUS MOVING PLATFORMS

      CAMBPL(1) = '  5RSHIP'
      CAMBPL(2) = '  5RBOUY'
      CAMBPL(3) = '  5RPLAT'
      CAMBPL(4) = '   5RXXX'
      CAMBPL(5) = '  5RXXXX'
      CAMBPL(6) = '   5R///'
      CAMBPL(7) = '  5R////'
      CAMBPL(8) = '  5RRIGG'

!     ------------------------------------------------------------------

!*       5.    INITIALIZE LOGICAL VARIABLES
!              ----------------------------

!     ------------------------------------------------------------------

!*       6.    INITIALIZE TABLES AND COUNTERS FOR SCREENING
!              --------------------------------------------

!*          6.1   NUMBER OF DIFFERENT REPORTS IN IDENTIFICATION TABLES

      NIDAIR = 0

!*          6.2   NUMBER OF REPORTS IN GLOBAL MOVING PLATFORM ARRAYS

      NGLSYN = 0
      NGLSHI = 0
      NGLAIR = 0
      NGLDRI = 0
      NGLTOV = 0
      NGLSSM = 0

!*          6.3   NUMBER OF ITEMS PER REPORT IN TIME-LOCATION ARRAYS

!*             6.3.1   SYNOPTIC REPORTS

      NCDYTL = 15

!*             6.3.2   SHIPS

      NCDSTL = 13

!*             6.3.3   AIREPS

      NCDATL = 13

!*             6.3.4   DRIBUS

      NCDDTL = 13

!*             6.3.5   TOVS REPORTS

      NCDTTL = 13

!*          6.7   NUMBER OF ITEMS PER REPORT IN SSMI TIME-LOCATION ARRAY

      NCDITL = 13

!*          6.4   RDB-FLAGGED REPORTS/DATUMS

      DO J1 = 1, 10
        DO J2 = 1,  5
          NRDBRR(J1,J2) = 0
          NRDBRD(J1,J2) = 0
        ENDDO
      ENDDO

!*          6.5   REPORTS/DATUM EVENTS

      DO J1 = 1, 10
        DO J2 = 1, 32
          NREVTOT(J1,J2) = 0
          NDEVTOT(J1,J2) = 0
        ENDDO
      ENDDO

!*          6.6   NUMBER OF VARIABLES IN DIFFERENT OBSERVATION TYPES

      DO J1 = 1, 10
        DO J2 = 1, 130
          NDOBVA(J1,J2) = 0
          NDEPEX(J1,J2) = 0  ! F.G. DEPARTURE EXISTS
          NDEPNE(J1,J2) = 0  ! F.G. DEPARTURE DOES NOT EXIST
        ENDDO
      ENDDO
!*
!     ------------------------------------------------------------------

!*       7.    RETURN
!              ------

      RETURN
      END SUBROUTINE SUSCRE1
