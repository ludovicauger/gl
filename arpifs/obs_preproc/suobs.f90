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

!        SUANCT  - ANALYSIS NUMERICAL CONSTANTS
!        DEFRUN  - DEFINE RUN CONTROL PARAMETERS
!        SUVNMB  - VARIABLES' NUMBERS
!        SUSCRE0 - SET UP SCREENING
!        SUOBSORT- SET UP ROBSERVATION SORTING
!        DEPERERR- DEFINE OBS. PERSISTENCE ERRORS (COH-Lib)
!        PREAMB  - RUN DESCRIPTION
!        IYMD2CD - YYYYMMDD to Centurey Date (ECLIB)
!        SUOBA   - READ OBSERVATIONS INTO MEMORY
!        OBATABS - OBSERVATION TABLES
!        SUSTDO  - SET OBS SDT ERRORS
!        SURAD   - SPECIAL SET UPS FOR TOVS RADIANCES
!        SUERCOOB- R/S VERTICAL OBSERVATION ERROR CORRELATIONS
!        SETTC   - SYNOP/DRIBU TEMPORAL CORRELATION
!        SETAUSC - AIREP SPATIAL CORRELATION-U
!        SETATSC - AIREP SPATIAL CORRELATION-T

!*    MODIFICATIONS
!     -------------
!     Ph. Caille   960401 : CMA files new format
!     E. Andersson 971104 : Time correlation of SYNOP/DRIBU
!     E. Andersson 971106 : Space correlation of AIREP
!     F.  Veerse 04/11/97 : SURAD called by CANARI
!     F.  Veerse 17/11/97 : Correct the call to SUVNMB
!     JN Thepaut 980826   : Move call to mkglobstab to SUOBS

!     ------------------------------------------------------------------

      USE PARCMA   , ONLY : JPMXVAR
      USE YOMDIMO  , ONLY : NOBTOV   ,NACTIM
      USE YOMCMA   , ONLY : NMXVAR   ,LECFIO
      USE YOMOBS   , ONLY : NSUSDO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LCANARI  ,NCONF    ,LMESSP
      USE YOMANA   , ONLY : NANDAT
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMVAR   , ONLY : LBGOBS
      USE YOMCOSJO , ONLY : LTC      ,LAUSC    ,LATSC    ,LRSVCZ
      USE YOMECTAB , ONLY : NTSLPT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,
     &            NTSLTOVOFF,NTSLNTV  ,NTSLNTVOFF,NTSLSCA  ,NTSLSCAOFF,
     &            NTSLOTNO

      IMPLICIT NONE

      INTEGER IOLD_NMXVAR,IANCDY
     &       ,IADDR,IOBTOT,IOFFTOT,IOBTOV,IOFFTOV
     &       ,IOBNTV,IOFFNTV,IOBSCA,IOFFSCA
     &       ,JTSLOT
      REAL ZHOUPDAY,ZDAYPYEA
      INTEGER IYMD2CD,IRET

!     ------------------------------------------------------------------
!*       1.       PRE-SET OBSERVATION PROCESSING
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

!*       1.2.4  initialize obs. sorting interface

      IF (.NOT.LCANARI) CALL SUOBSORT
      NMXVAR      = IOLD_NMXVAR

!*       1.3   define obs. persistence errors

      ZHOUPDAY=24.
      IANCDY=IYMD2CD(NANDAT,IRET)
      IF(IRET.NE.0) CALL ABOR1('SUOBS:CALL TO IYMD2CD FAILED')
      ZDAYPYEA=365.25
      CALL DEPERERR(ZHOUPDAY,RPI,IANCDY,ZDAYPYEA,RG)

!*       1.4      PRINT RUN DESCRIPTION

      CALL PREAMB

!     ------------------------------------------------------------------
!*       2.       GET OBSERVATIONS INTO MEMORY
!                 ----------------------------

      CALL SUOBA

!*       2.1   OBSERVATION POINTER TABLES
!*             WITH LMESSP=.TRUE. (AND NO CMA-I/O) IT SHOULD BE
!*             SUFFICIENT TO DO THIS ONCE ONLY! THE CALLS TO OBATABS
!*             FROM OBSVAD AND EVCOST MAY BE UN-NECESSARY.

      DO JTSLOT=1,NACTIM
        NTSLOTNO=JTSLOT
        IADDR   = NTSLPT(NTSLOTNO)
        IOBTOT  = NTSLTOB(NTSLOTNO)
        IOFFTOT = NTSLTOBOFF(NTSLOTNO)
        IOBTOV  = NTSLTOV(NTSLOTNO)
        IOFFTOV = NTSLTOVOFF(NTSLOTNO)
        IOBNTV  = NTSLNTV(NTSLOTNO)
        IOFFNTV = NTSLNTVOFF(NTSLOTNO)
        IOBSCA  = NTSLSCA(NTSLOTNO)
        IOFFSCA = NTSLSCAOFF(NTSLOTNO)
        IF(IOBTOT.NE.0) THEN
          CALL OBATABS(IADDR,IOBTOT,IOBTOV,IOBNTV,IOBSCA,
     &                 IOFFTOT,IOFFTOV,IOFFNTV,IOFFSCA)
        ENDIF
      ENDDO

!*       2.2   CREATE GLOBAL OBSERVATION TABLES

      IF ( LMESSP .AND. LECFIO ) CALL MKGLOBSTAB

!*       2.3   MODIFICATION OF THE OBS. ERROR VARIANCES

      IF(NSUSDO.NE.0) CALL SUSTDO

!     ------------------------------------------------------------------
!*       3.       SPECIAL SET UPS FOR RADIANCES
!                 -----------------------------

      IF(NOBTOV.NE.0 .OR. LBGOBS) CALL SURAD

!     ------------------------------------------------------------------
!*       4.       SET UPS FOR OBSERVATION ERROR CORRELATION
!                 -----------------------------------------

!*       4.1   Set-up radiosonde vertical observaton error corr.

      IF(LRSVCZ) CALL SUERCOOB

!*       4.2   Set-up time correlation of SYNOP/DRIBU

      IF(NCONF/100.EQ.1 .AND. NACTIM.GT.1) THEN
        IF(LTC) CALL SETTC
      ELSE
        LTC=.FALSE.
      ENDIF

!*       4.3   Set-up spatial correlation of AIREP

      IF(NCONF/100.EQ.1) THEN
        IF(LAUSC) CALL SETAUSC
        IF(LATSC) CALL SETATSC
      ELSE
        LAUSC=.FALSE.
        LATSC=.FALSE.
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUOBS
