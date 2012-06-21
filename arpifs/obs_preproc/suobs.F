      SUBROUTINE SUOBS

!**** SUBROUTINE SUOBS - SET-UP OBSERVATION PROCESSING

!          D. VASILJEVIC     ECMWF          24/1/1990

!*    METHOD
!     ------

!        ALL NECESSARY FORMATRS ARE SET FIRST, AND THEN THE READ
!     OF DATA IN MEMORY IS DONE.

!*    EXTERNALS
!     ---------

!        SUOBS IS CALLED BY SUBROUTINE CVA1

!*    EXTERNALS
!     ---------

!        DEFRUN  - DEFINE RUN CONTROL PARAMETERS
!        SUVNMB  - VARIABLES' NUMBERS
!        SUALIM  - ANALYSIS LIMITS
!        SUANCT  - ANALYSIS NUMERICAL CONSTANTS
!        SUOTCT  - OBSERVATION/CODE TYPES
!        PREAMB  - RUN DESCRIPTION
!        IYMD2C  - YYYYMMDD to Centurey Date (ECLIB)
!        SUERCOOB- OBSERVATION ERROR CORRELATIONS
!        DEPERERR- DEFINE OBS. PERSISTENCE ERRORS (COH-Lib)
!        SUOBA   - READ OBSERVATIONS INTO MEMORY
!        SUSTDO  - SET OBS SDT ERRORS
!        SURAD   - SPECIAL SET UPS FOR RADIANCES

!*    MODIFICATIONS
!     -------------
!        Ph. Caille    04/96 :  CMA files new format
!        F.  Veerse 04/11/97 :  SURAD called by CANARI
!        F.  Veerse 17/11/97 :  Correct the call to SUVNMB

!     ------------------------------------------------------------------

      USE PARCMA   , ONLY : JPMXVAR
      USE YOMDIMO  , ONLY : NOBTOV
      USE YOMCMA   , ONLY : NMXVAR
      USE YOMOBS   , ONLY : NSUSDO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LCANARI
      USE YOMANA   , ONLY : NANDAT
      USE YOMCST   , ONLY : RPI      ,RG

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------

!        1.       PRE-SET OBSERVATION PROCESSING
!                 ------------------------------
      WRITE(NULOUT,'('' ENTER SUOBS '')')

!*       1.0  set-up analysis constants

      CALL SUANCT

!*       1.1   define run

      CALL DEFRUN

!*       1.2   define formats/constants/limits etc.

!*       1.2.1  set-up obs. (cma) array variables' numbers

      IOLD_NMXVAR = NMXVAR
      NMXVAR      = JPMXVAR

      CALL SUVNMB(NULOUT)

      NMXVAR      = IOLD_NMXVAR

!*       1.2.3  set-up observation flag constants

      CALL SUSCRE0

!*       1.3   set-up observaton error corr.

      CALL SUERCOOB

!*       1.3.1     DEFINE OBS. PERSISTENCE ERRORS

      ZHOUPDAY=24.
      IANCDY=IYMD2C(NANDAT)
      ZDAYPYEA=365.25
      CALL DEPERERR(ZHOUPDAY,RPI,IANCDY,ZDAYPYEA,RG)

!*       1.4      PRINT RUN DESCRIPTION

      CALL PREAMB

!     ------------------------------------------------------------------

!        2.       GET OBSERVATIONS INTO MEMORY
!                 ----------------------------

      CALL SUOBA

!*       2.1   MODIFICATION OF THE OBS. ERROR VARIANCES

      IF ( NSUSDO.NE.0 ) CALL SUSTDO

!     ------------------------------------------------------------------

!        3.       SPECIAL SET UPS FOR RADIANCES
!                 -----------------------------

      IF ( NOBTOV.NE.0 ) CALL SURAD

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUOBS
