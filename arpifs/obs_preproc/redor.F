      SUBROUTINE REDOR(KSET,KOBS,KOBTYP)

!**** SUBROUTINE REDOR - FIND REDUNDANT REPORTS OF GIVEN TYPE FROM OTHER SETS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        FIND REDUNDANT REPORTS OF GIVEN TYPE FROM OTHER SETS

!**   INTERFACE
!     ---------

!        CALL REDOR(KSET,KOBS,LDREDUN)
!     WHERE KSET   = NUMBER OF CURRENT OBSERVATION SET
!           KOBS   = POSITION OF REFERENCE REPORT IN KSET
!           KOBTYP = THE GIVEN TYPE OF OBSERVATION

!        REDOR IS CALLED BY SUBROUTINE REDUN

!*    METHOD
!     ------

!        LOOP OVER ALL THE SETS, AND FIND COLLOCATED REPORTS OF WITH
!     THE SAME STATION ID AND OF THE GIVEN OBSERVATION TYPE.
!     REFERENCE REPORT IS USUALLY A TEMP AND THOSE SEARCED FOR ARE
!     TEMP/PILOT REPORTS.

!     REFERENCE REPORT A TEMP:

!     * TEMP REPORT FROM SAME TIME WINDOW:
!       - TAKE INTO ACCOUNT IN THE LEVEL SELECTION

!     * PILOT REPORT FROM SAME TIME WINDOW:
!       - TAKE INTO ACCOUNT IN THE LEVEL SELECTION

!*    EXTERNALS
!     ---------

!        GERSTA - GET REPORT STATUS
!        CHRSTA - CHANGE REPORT STATUS
!        CHREVE - CHANGE REPORT EVENT
!        STORD  - STORE DATUM POINTERS INTO LEVEL TABLES
!        REFTIM - GET REFERENCE TIME

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMONM   ,NCMOTP   ,NCMDAT   ,
     &            NCMETM   ,NCMSID   ,NCMTLA   ,NCMTLO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBSET , ONLY : MABNOB
      USE YOMCOCTP , ONLY : NTEMP    ,NPILOT
      USE YOMANA   , ONLY : NANDAT   ,NANTIM
      USE YOMANCS  , ONLY : RDEGREES
      USE YOMSCC   , ONLY : LSCDPR
      USE YOMSCREE , ONLY : NGLSYN   ,RGLSYN   ,RDISTR
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC

      IMPLICIT LOGICAL(L)

      CHARACTER (LEN=8) CLRFID, CLSTID
      CHARACTER (LEN=5) CLRFTYP,CLOBTYP
      LOGICAL LLPRINT

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INITIALIZE LOCAL PRINTING SWITCH

      LLPRINT = .FALSE.

!*          1.1   FIND OUT OBSERVATION POINTER TO REFERENCE REPORT

      IABNOB  = MABNOB(KOBS,KSET)
      IREFPO  = MOBPNT(IABNOB)
!*
!           1.2   COLLECT HEADER INFORMATION OF REFERENCE REPORT

      CALL RTOC(ROBSAR(IREFPO+NCMSID),CLRFID,8)
      READ(CLRFID(1:8),'(A8)') ZREFID
      IRFTYP = INTREA(ROBSAR(IREFPO+NCMOTP))
      IRFONM = INTREA(ROBSAR(IREFPO+NCMONM))
      IRFRLN = INTREA(ROBSAR(IREFPO+NCMRLN))
      ZRFLAT =        ROBSAR(IREFPO+NCMTLA)
      ZRFLON =        ROBSAR(IREFPO+NCMTLO)
!*
!     ------------------------------------------------------------------

!        2.       SEARCH FOR THE DESIRED SEQUENCE OF STATION IDS
!                 ----------------------------------------------

!*          2.0   INITIALIZE

      ISTA = 1
      IEND = 0

!*          2.1   LOOP OVER THE GLOBAL ARRAY

      SEQUENCE_BEGIN_LOOP: DO JSTA = 1, NGLSYN

!*          2.2   START OF THE SEQUENCE

        IF(RGLSYN(10,JSTA).EQ.ZREFID) THEN
          ISTA = JSTA
          IEND = JSTA

!*          2.3   END OF THE SEQUENCE

          SEQUENCE_END_LOOP: DO JEND = ISTA+1, NGLSYN
            IF(RGLSYN(10,JEND).EQ.ZREFID) THEN
              IEND = JEND
            ELSE
              EXIT SEQUENCE_BEGIN_LOOP
            ENDIF
          ENDDO SEQUENCE_END_LOOP
        ENDIF
      ENDDO SEQUENCE_BEGIN_LOOP
!*
!     ------------------------------------------------------------------

!        3.       STUDY THE GLOBAL "SYNOPTIC" TIME-LOCATION ARRAY
!                 -----------------------------------------------
!*
!           3.1   START THE LOOP

      GLOBAL_LOOP: DO JOBS = ISTA, IEND

!*          3.2   OBSERVATION TYPE

        IOBTYP = INTREA(RGLSYN( 6,JOBS))
        IF(IOBTYP.NE.KOBTYP) CYCLE GLOBAL_LOOP

!*          3.3   CHECK WHETHER REPORT STILL ACTIVE

        IF(RGLSYN( 3,JOBS) .EQ. 1.) CYCLE GLOBAL_LOOP

!           3.4   LATITUDE, LONGITUDE

        ZOBLAT = RGLSYN( 4,JOBS)
        IF(ZRFLAT.NE.ZOBLAT) CYCLE GLOBAL_LOOP
        ZOBLON = RGLSYN( 5,JOBS)
        IF(ZRFLON.NE.ZOBLON) CYCLE GLOBAL_LOOP
!*
!           3.5   UNIQUE OBSERVATION SEQUENCE NUMBER

        ICMONM = INTREA(RGLSYN(11,JOBS))
        IF(IRFONM.EQ.ICMONM) CYCLE GLOBAL_LOOP
!*
!           3.6   STATION ID

        WRITE(CLSTID(1:8),'(A8)') RGLSYN(10,JOBS)
        IF(CLRFID.NE.CLSTID) CYCLE GLOBAL_LOOP
!*
!     ------------------------------------------------------------------

!        4.       COMPARE OBSERVATIONS
!                 --------------------

!*          4.0   INITIALIZE

        IOWNER = INTREA(RGLSYN( 1,JOBS))
        ICURPO = INTREA(RGLSYN( 2,JOBS))
        IGLOPO = INTREA(RGLSYN(15,JOBS))
!*
!           4.1   CHECK THE UNIQUE OBSERVATION SEQUENCE NUMBER

        IONM1 = INTREA(RGLSYN(11,JOBS))
        IF(IOWNER.EQ.NPRCIDS(MYPROC)) THEN
          IONM2 = INTREA(ROBSAR(ICURPO+NCMONM))
        ELSE
          IONM2 = INTREA(RDISTR(IGLOPO+NCMONM))
        ENDIF
        IF(IONM1.NE.IONM2) THEN
          WRITE(NULOUT,'('' LOGICAL ERROR (1) IN REDOR '')')
          WRITE(NULOUT,'('' - OBS. SEQUENCE NO.'',2I8)') IONM1,IONM2
          WRITE(NULOUT,'('' - OBS. POINTERS '',2I8)') ICURPO,IGLOPO
          DO J = 1, 50
            WRITE(NULOUT,*) ' @@REP ',MYPROC,J,
     &                        ROBSAR(ICURPO+J),RDISTR(IGLOPO+J)
          ENDDO
          CALL FLUSH(NULOUT)
          CALL ABOR1(' REDOR: LOGICAL ERROR (1) ')
        ENDIF

!*          4.2   TEMP  VS. TEMP  CASE : TAKE TEMP  INTO LEVEL SELECTION
!                 TEMP  VS. PILOT CASE : TAKE PILOT INTO LEVEL SELECTION
!                 PILOT VS. TEMP  CASE : TAKE PILOT INTO LEVEL SELECTION
!                 PILOT VS. PILOT CASE : TAKE PILOT INTO LEVEL SELECTION

        IF((IRFTYP.EQ.NTEMP  .AND. IOBTYP.EQ.NTEMP )  .OR.
     &     (IRFTYP.EQ.NTEMP  .AND. IOBTYP.EQ.NPILOT)  .OR.
     &     (IRFTYP.EQ.NPILOT .AND. IOBTYP.EQ.NTEMP )  .OR.
     &     (IRFTYP.EQ.NPILOT .AND. IOBTYP.EQ.NPILOT)) THEN

          IF(IOWNER.EQ.NPRCIDS(MYPROC)) THEN
            LLOCAL = .TRUE.
            IREPLN = INTREA(ROBSAR(ICURPO+NCMRLN))
            CALL STORD(ROBSAR(ICURPO+1),IREPLN,LLOCAL,ICURPO)
          ELSE
            LLOCAL = .FALSE.
            IREPLN = INTREA(RDISTR(IGLOPO+NCMRLN))
            CALL STORD(RDISTR(IGLOPO+1),IREPLN,LLOCAL,IGLOPO)
          ENDIF
          LLPRINT = .TRUE.

!*          4.3   UNKNOWN CASE

        ELSE
          WRITE(UNIT=NULOUT,FMT='('' LOGICAL ERROR (2) IN REDOR '')')
          CALL ABOR1(' REDOR: LOGICAL ERROR (2) ')
        ENDIF

!*          4.4   PRINT WHILE TESTING

        IF(LSCDPR .AND. LLPRINT) THEN
          CLRFTYP = 'UNKNW'
          CLOBTYP = 'UNKNW'
          IF(IRFTYP.EQ.NTEMP ) CLRFTYP = ' TEMP'
          IF(IRFTYP.EQ.NPILOT) CLRFTYP = 'PILOT'
          IF(IOBTYP.EQ.NTEMP ) CLOBTYP = ' TEMP'
          IF(IOBTYP.EQ.NPILOT) CLOBTYP = 'PILOT'
          IRFDAT = INTREA(ROBSAR(IREFPO+NCMDAT))
          IRFETM = INTREA(ROBSAR(IREFPO+NCMETM))
          IOBDAT = INTREA(RGLSYN( 8,JOBS))
          IOBETM = INTREA(RGLSYN( 9,JOBS))
          CALL REFTIM(IRFDAT,IRFETM,IRF)
          CALL REFTIM(IOBDAT,IOBETM,ICU)
          CALL REFTIM(NANDAT,NANTIM,IAN)
          WRITE(NULOUT,'('' REDUNDANT(1) '',A5,''/'',A5,
     &          '' PAIR. ID '',A8,'' AT '',2(F7.2,1X),
     &          '' AN-TIME '',I8,1X,I6,'' REF: DT '',I4,
     &          '' OBS: DT '',I4)')
     &          CLRFTYP,CLOBTYP,CLSTID,ZOBLAT*RDEGREES,
     &          ZOBLON*RDEGREES,NANDAT,NANTIM,(IRF-IAN),(ICU-IAN)
          LLPRINT = .FALSE.
        ENDIF

!     ------------------------------------------------------------------

!        5.       CLOSE THE LOOP OVER ...
!                 -----------------------

!*          5.1   ... THE OBSERVATIONS

      ENDDO GLOBAL_LOOP
!*
!     ------------------------------------------------------------------

!        6.       RETURN
!                 ------
      RETURN
      END SUBROUTINE REDOR
