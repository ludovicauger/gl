      SUBROUTINE REDSM

!**** SUBROUTINE REDSM - FIND SYNOP MASS OBSERVATIONS REDUNDANT TO TEMP

!          HEIKKI JARVINEN   ECMWF          31/DEC/1996

!*    PURPOSE
!     -------

!        FIND SYNOP MASS OBSERVATIONS REDUNDANT TO TEMP

!**   INTERFACE
!     ---------

!        CALL REDSM

!        REDSM IS CALLED BY SUBROUTINE REDUN

!*    METHOD
!     ------

!        LOOP OVER THE GLOBAL ARRAYS OF SYNOPTIC REPORTS AND FIND THE
!     TEMP-SYNOP PAIRS WHERE THE TEMP REPORT IS OWNED BY ANYONE A COPY
!     IS IN RDISTR-FILE), AND THE SYNOP REPORT IS AT THE LOCAL
!     PROCESSOR. ALL THIS IS DUE TO THE FACT THAT WE CANNOT RELY ON
!     HAVING ALL THE REPORTS FROM THE SAME STATION ON SAME PROCESSOR
!     (ESPECIALLY IN 4D-VAR WHERE THE SCREENING IS DONE IN 3D-VAR MANNER.

!     REFERENCE REPORT A TEMP:

!     * SYNOP REPORT:
!       - MASS OBSERVATION IS REDUNDANT FOR TEMP MASS OBSERVATION,
!         IF TEMP DATUM BELOW (SYNOP DATUM PRESSURE - 50hPa)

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


      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMDAT   ,NCMETM
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCOCTP , ONLY : NSYNOP   ,NTEMP
      USE YOMANA   , ONLY : NANDAT   ,NANTIM
      USE YOMANCS  , ONLY : RDEGREES
      USE YOMSCC   , ONLY : LSCDPR
      USE YOMSCREE , ONLY : NGLSYN   ,RGLSYN   ,RDISTR
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL(L)


      INTEGER IRSTA(4)
      CHARACTER (LEN=8) CLRFID, CLSTID
      CHARACTER (LEN=5) CLRFTYP,CLOBTYP

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------
!*
!           1.1   START THE OUTER LOOP

      OUTER_LOOP: DO JREF = 1, NGLSYN

!*          1.2   OBSERVATION TYPE: ONLY TEMP ALLOWED

        IRFTYP = INTREA(RGLSYN( 6,JREF))
        IF(IRFTYP.NE.NTEMP) CYCLE OUTER_LOOP
!*
!           1.3   COLLECT HEADER INFORMATION OF REFERENCE REPORT

        IOWNTE = INTREA(RGLSYN( 1,JREF))
        ZRFLAT = RGLSYN( 4,JREF)
        ZRFLON = RGLSYN( 5,JREF)
        WRITE(CLRFID(1:8),'(A8)') RGLSYN(10,JREF)
!*
!     ------------------------------------------------------------------

!        2.       SEARCH FOR CO-LOCATED SYNOP OBSERVATIONS
!                 ----------------------------------------
!*
!           2.1   START THE INNER LOOP

        GLOBAL_LOOP: DO JOBS = 1, NGLSYN

!*          2.2   OBSERVATION TYPE

          IOBTYP = INTREA(RGLSYN( 6,JOBS))
          IF(IOBTYP.NE.NSYNOP) CYCLE GLOBAL_LOOP

!*          2.3   CHECK WHETHER REPORT STILL ACTIVE
!                 - cannot be checked as different processors
!                   have done different decisions. Just do it
!                   for all synop reports!

!*          2.4   OWNER OF THE REPORT

          IOWNSY = INTREA(RGLSYN( 1,JOBS))
          IF(IOWNSY.NE.MYPROC) CYCLE GLOBAL_LOOP

!           2.5   LATITUDE, LONGITUDE

          ZOBLAT = RGLSYN( 4,JOBS)
          IF(ZRFLAT.NE.ZOBLAT) CYCLE GLOBAL_LOOP
          ZOBLON = RGLSYN( 5,JOBS)
          IF(ZRFLON.NE.ZOBLON) CYCLE GLOBAL_LOOP
!*
!           2.6   STATION ID

          WRITE(CLSTID(1:8),'(A8)') RGLSYN(10,JOBS)
          IF(CLRFID.NE.CLSTID) CYCLE GLOBAL_LOOP
!*
!     ------------------------------------------------------------------

!        3.       COMPARE OBSERVATIONS
!                 --------------------

!*          3.0   INITIALIZE POINTERS TO SYNOP REPORT

          ISYNPO = INTREA(RGLSYN( 2,JOBS))
          ISYNLN = INTREA(ROBSAR(ISYNPO+NCMRLN))

!*          3.1   INITIALIZE POINTERS TO TEMP  REPORT

          IF(IOWNTE.EQ.MYPROC) THEN
            ITEMPO = INTREA(RGLSYN( 2,JREF))
            ITEMLN = INTREA(ROBSAR(ITEMPO+NCMRLN))
            CALL REDTS(ROBSAR(ITEMPO+1),ITEMLN,ROBSAR(ISYNPO+1),ISYNLN)
          ELSE
            ITEMPO = INTREA(RGLSYN(15,JREF))
            ITEMLN = INTREA(RDISTR(ITEMPO+NCMRLN))
            CALL REDTS(RDISTR(ITEMPO+1),ITEMLN,ROBSAR(ISYNPO+1),ISYNLN)
          ENDIF

!*          3.2   INFORM

          IF(LSCDPR) THEN
            CLRFTYP = ' TEMP'
            CLOBTYP = 'SYNOP'
            IF(IOWNTE.EQ.MYPROC) THEN
              ITEMPO = INTREA(RGLSYN( 2,JREF))
              IRFDAT = INTREA(ROBSAR(ITEMPO+NCMDAT))
              IRFETM = INTREA(ROBSAR(ITEMPO+NCMETM))
            ELSE
              ITEMPO = INTREA(RGLSYN(15,JREF))
              IRFDAT = INTREA(RDISTR(ITEMPO+NCMDAT))
              IRFETM = INTREA(RDISTR(ITEMPO+NCMETM))
            ENDIF
            IOBDAT = INTREA(RGLSYN( 8,JOBS))
            IOBETM = INTREA(RGLSYN( 9,JOBS))
            CALL REFTIM(IRFDAT,IRFETM,IRF)
            CALL REFTIM(IOBDAT,IOBETM,ICU)
            CALL REFTIM(NANDAT,NANTIM,IAN)
            WRITE(NULOUT,'('' REDUNDANT(2) '',A5,''/'',A5,
     &       '' PAIR. ID '',A8,'' AT '',2(F7.2,1X),
     &       '' AN-TIME '',I8,1X,I6,'' REF: DT '',I4,
     &       '' OBS: DT '',I4)')
     &       CLRFTYP,CLOBTYP,CLSTID,ZOBLAT*RDEGREES,
     &       ZOBLON*RDEGREES,NANDAT,NANTIM,(IRF-IAN),(ICU-IAN)
          ENDIF

!     ------------------------------------------------------------------

!        4.       CLOSE THE LOOP OVER ...
!                 -----------------------

!*          4.1   ... THE OBSERVATIONS

        ENDDO GLOBAL_LOOP

!*          4.1   ... THE OBSERVATIONS

      ENDDO OUTER_LOOP
!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------
      RETURN
      END SUBROUTINE REDSM
