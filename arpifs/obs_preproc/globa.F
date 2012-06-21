      SUBROUTINE GLOBA

!**** SUBROUTINE GLOBA - MAKE GLOBAL ARRAYS FOR SELECTED PLATFORMS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        MAKE THE GLOBAL TIME-LOCATION ARRAYS OF SELECTED PLATFORMS
!     TO FACILITATE THE REDUNDANCY CHECKING OF OBSERVATIONS IN A WAY
!     THAT DOES NOT RELY ON HAVING REPORTS FROM THE SAME PLATFORM ON
!     THE SAME PROCESSOR.
!     CURRENTLY, INTO THESE GLOBAL ARRAYS ARE PUT SYNOP/AIREP/DRIBU/
!     TEMP/PILOT/SATEM/PAOB - REPORTS.  THIS ARRAY ONLY CONTAINS THE
!     MINIMUM NECESSARY INFORMATION FOR DATA THINNING AND REDUNDANCY
!     CHECKING AS IT IS COMMUNICATED AMONG THE PROCESSORS. THE ARRAYS
!     ARE ALSO SORTED IN INCREASING ORDER OF THE UNIQUE SEQUENCE
!     NUMBER OF THE REPORT. OTHERWISE IT ISN'T POSSIBLE TO REPRODUCE
!     THE RESULT OF THINNING WITH A DIFFERENT COMPUTER CONFIGURATION.

!*    INTERFACE
!     ---------

!     ***CALL GLOBA

!        GLOBA IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson 970108 - Prepare for RTOVS
!     Rose Munro 980206 - Exclude Meteosat from thinning on the 
!                         basis of sat id (changed in two obs loops)
!     Sami Saarinen 980224 - Calls to the new (multi-)keysort added
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : LMESSP
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMHLN   ,NCMONM   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMSID   ,
     &            NCMLAT   ,NCMLON   ,NCMTLA   ,NCMTLO   ,NCDTBP   ,
     &            NCDTOC   ,NCMDPT   ,NCMSLC   ,NCMLSQ   ,NCMORNO  ,
     &            NCMPNAS  ,NCMTOS
      USE YOMCMBDY , ONLY : NCMPPP
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB   ,NSETOT
      USE YOMOBS   , ONLY : LMFSCREEN
      USE YOMCOCTP , ONLY : NSYNOP   ,NSHSCD   ,NABSCD   ,NSHRED   ,
     &            NATSHS   ,NAIREP   ,
     &            NSATOB   ,NDRIBU   ,NTEMP    ,NPILOT   ,
     &            NSATEM   ,NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,
     &            NGTHRB   ,NSTMCD
      USE YOMANCS  , ONLY : NMDI
      USE YOMSCC   , ONLY : LSCDPR
      USE YOMSCREE , ONLY : NGLSYN   ,NGLSHI   ,NGLAIR   ,NGLDRI   ,
     &            NGLTOV   ,NGLSSM   ,NGLSAT   ,
     &            NCDYTL   ,NCDSTL   ,NCDATL   ,NCDDTL   ,NCDTTL   ,
     &            NCDITL   ,NCDWTL   ,
     &            MIDAIR   ,MIDNAI   ,
     &            RGLSYN   ,RGLSHI   ,RGLAIR   ,RGLDRI   ,RGLTOV   ,
     &            RGLSSM   ,RGLSAT   ,CIDAIR
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE ecsort   , ONLY : keysort

      IMPLICIT LOGICAL(L)

      integer iret, isize, mkey(2)
      INTEGER IRSTA(4), IGLSUM(7)
      CHARACTER(LEN=8) CLSTID

#include "fcobs.h"

      INTERFACE GLOBAL
#include "int_global.h"
#include "real_global.h"
      END INTERFACE
      INTERFACE COLLECT
#include "int_collect.h"
#include "real_collect.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       0.       INITIALIZE
!                 ----------
!*
!           0.1   INFORM

      WRITE(NULOUT,'('' *** COMPOSE GLOBAL TIME-LOCATION ARRAYS *'')')
!*
!           0.2   NUMBER OF REPORTS IN GLOBAL TIME-LOCATION ARRAYS

      IGLSYN = 0
      IGLSHI = 0
      IGLAIR = 0
      IGLDRI = 0
      IGLTOV = 0
      IGLSSM = 0
      IGLSAT = 0
      IGLSUM(:) = 0

!     ------------------------------------------------------------------

!*       1.       CALCULATE THE LENGTHS OF THE GLOBAL ARRAYS
!                 ------------------------------------------
!*
!           1.1   LOOP OVER THE SETS

      SET_LOOP1: DO JSET = 1, NSETOT
!*
!           1.2   SELECT OBSERVATION TYPES


        IOBTYP = MOD(MTYPOB(JSET),100)
        IF(IOBTYP.NE.NSYNOP .AND. IOBTYP.NE.NAIREP .AND.
     &     IOBTYP.NE.NSATOB .AND.
     &     IOBTYP.NE.NDRIBU .AND. IOBTYP.NE.NTEMP  .AND.
     &     IOBTYP.NE.NPILOT .AND. IOBTYP.NE.NSATEM .AND.
     &     IOBTYP.NE.NPAOB) CYCLE SET_LOOP1
!*
!           1.3   LOOP OVER THE OBSERVATIONS

        OBS_LOOP1: DO JOBS = 1, MLNSET(JSET)

!*          1.4   FIND OUT OBSERVATION POINTER

          IABNOB = MABNOB(JOBS,JSET)
          ICURPO = MOBPNT(IABNOB)
          ICMRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
          ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
          ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)

!*          1.5   ACCEPT ACTIVE REPORTS ONLY

          CALL GERSTA(ROBSAR(ICURPO+1),ICMRLN,INSTA,IRSTA)
          IF(IRSTA(2).EQ.1 .OR. IRSTA(3).EQ.1 .OR. IRSTA(4).EQ.1) THEN
            CYCLE OBS_LOOP1
          ENDIF

!*          1.6   ACCEPT ONLY REPORTS CONTAINING ACTIVE DATA

          CALL GENADA(ROBSAR(ICURPO+1),ICMRLN,INOACD)
          IF(INOACD.EQ.0) THEN
            CYCLE OBS_LOOP1
          ENDIF

!*          1.7   "SYNOPTIC" (SYNOP/TEMP/PILOT/PAOB) REPORTS

          IF(IOBTYP.EQ.NSYNOP .OR.
     &       IOBTYP.EQ.NTEMP  .OR.
     &       IOBTYP.EQ.NPILOT .OR.
     &       IOBTYP.EQ.NPAOB) THEN
            IGLSYN = IGLSYN + 1

!*          1.8   SHIP SYNOP REPORTS. UPDATE COUNTERS.

            IF(IOBTYP.EQ.NSYNOP) THEN
              IF(ICDTYP.EQ.NSHSCD .OR. ICDTYP.EQ.NABSCD  .OR.
     &           ICDTYP.EQ.NSHRED .OR. ICDTYP.EQ.NATSHS) THEN
                IGLSHI = IGLSHI + 1
              ENDIF
            ENDIF

!*          1.9   AIREP REPORTS

          ELSEIF(IOBTYP.EQ.NAIREP) THEN
            IGLAIR = IGLAIR + 1

!*          1.10   DRIBU REPORTS

          ELSEIF(IOBTYP.EQ.NDRIBU) THEN
            IGLDRI = IGLDRI + 1

!*          1.11  SATEM REPORTS. 120KM SATEM AND CLEAR RADIANCE OBS.

          ELSEIF(IOBTYP.EQ.NSATEM .AND. 
     &     (ICDTYP.EQ.NGTHR1.OR.ICDTYP.EQ.NGTHR2.OR.
     &      ICDTYP.EQ.NGTHRB.OR.ICDTYP.EQ.NSTMCD)) THEN

!*          1.11.1 GET SAT ID

            CALL RTOC(ROBSAR(ICURPO+NCMSID),CLSTID,8)

!*          1.11.2 EXCLUDE METEOSAT DATA FROM THINNING 

            IF ((CLSTID == "      52").OR.(CLSTID == "      53")
     &      .OR.(CLSTID == "      54"))    CYCLE OBS_LOOP1

            IGLTOV = IGLTOV + 1

!*          1.12  SSMI REPORTS.

          ELSEIF(IOBTYP.EQ.NSATEM .AND. ICDTYP.EQ.NSSMI) THEN
            IGLSSM = IGLSSM + 1

!*          1.13  SATOB REPORTS.

          ELSEIF(IOBTYP.EQ.NSATOB) THEN
            IGLSAT = IGLSAT + 1

!*          1.14  UNKNOWN OBSERVATION TYPE.

          ELSE
            WRITE(NULERR,'('' ERROR IN GLOBA. OBS. TYPE '',I2)') IOBTYP
            CALL ABOR1('GLOBA: ERROR')
          ENDIF

!*          1.15   CLOSE THE LOOP OVER CURRENT SET

        ENDDO OBS_LOOP1

!*          1.16   CLOSE THE LOOP OVER THE SETS

      ENDDO SET_LOOP1
!*
!     ------------------------------------------------------------------

!        2.       ALLOCATE THE GLOBAL ARRAYS
!                 --------------------------

!*          2.0   INFORM LOCAL NUMBER OF PLATFORMS

      IF(LSCDPR) THEN
        WRITE(NULOUT,'('' *** LOCAL ARRAY: NO. REPORTS'')')
        WRITE(NULOUT,'(''     - SYNOPTIC   '',1X,I8)') IGLSYN
        WRITE(NULOUT,'(''     - SHIP       '',1X,I8)') IGLSHI
        WRITE(NULOUT,'(''     - AIREP      '',1X,I8)') IGLAIR
        WRITE(NULOUT,'(''     - DRIBU      '',1X,I8)') IGLDRI
        WRITE(NULOUT,'(''     - TOVS       '',1X,I8)') IGLTOV
        WRITE(NULOUT,'(''     - SSMI       '',1X,I8)') IGLSSM
        WRITE(NULOUT,'(''     - SATOB      '',1X,I8)') IGLSAT
      ENDIF

!*          2.1   STORE NUMBERS OF REPORTS LOCALLY

      ILOSYN = IGLSYN
      ILOSHI = IGLSHI
      ILOAIR = IGLAIR
      ILODRI = IGLDRI
      ILOTOV = IGLTOV
      ILOSSM = IGLSSM
      ILOSAT = IGLSAT

!*          2.2   SUM GLOBALLY THE ARRAY LENGTHS

      IF(LMESSP) THEN
        IGLSUM(1) = IGLSYN
        IGLSUM(2) = IGLSHI
        IGLSUM(3) = IGLAIR
        IGLSUM(4) = IGLDRI
        IGLSUM(5) = IGLTOV
        IGLSUM(6) = IGLSSM
        IGLSUM(7) = IGLSAT

        CALL GLOBAL('SUM',NULOUT,IGLSUM,SIZE(IGLSUM),-1)

        IGLSYN = IGLSUM(1)
        IGLSHI = IGLSUM(2)
        IGLAIR = IGLSUM(3)
        IGLDRI = IGLSUM(4)
        IGLTOV = IGLSUM(5)
        IGLSSM = IGLSUM(6)
        IGLSAT = IGLSUM(7)
      ENDIF

!*          2.3   SETUP SOME DIMENSIONS

!*             2.3.1   NUMBER OF REPORTS IN GLOBAL ARRAYS

      NGLSYN = IGLSYN  ! SYNOPTIC
      NGLSHI = IGLSHI  ! SHIP
      NGLAIR = IGLAIR  ! AIREP
      NGLDRI = IGLDRI  ! DRIBU
      NGLTOV = IGLTOV  ! TOVS
      NGLSSM = IGLSSM  ! SSMI
      NGLSAT = IGLSAT  ! SATOB

!*             2.3.2   INFORM GLOBAL NUMBER OF PLATFORMS

      IF(LSCDPR) THEN
        WRITE(NULOUT,'('' *** GLOBAL ARRAY: NO. REPORTS'')')
        WRITE(NULOUT,'(''     - SYNOPTIC   '',1X,I8)') NGLSYN
        WRITE(NULOUT,'(''     - SHIP       '',1X,I8)') NGLSHI
        WRITE(NULOUT,'(''     - AIREP      '',1X,I8)') NGLAIR
        WRITE(NULOUT,'(''     - DRIBU      '',1X,I8)') NGLDRI
        WRITE(NULOUT,'(''     - TOVS       '',1X,I8)') NGLTOV
        WRITE(NULOUT,'(''     - SSMI       '',1X,I8)') NGLSSM
        WRITE(NULOUT,'(''     - SATOB      '',1X,I8)') NGLSAT
      ENDIF
!*
!              2.3.3   INITIALIZE NUMBER OF REPORTS IN GLOBAL ARRAYS

      IGLSYN = 0
      IGLSHI = 0
      IGLAIR = 0
      IGLDRI = 0
      IGLTOV = 0
      IGLSSM = 0
      IGLSAT = 0

!*          2.4   ALLOCATE THE GLOBAL ARRAYS

!*             2.4.1   AIREP IDENTIFICATION TABLES

      ALLOCATE(MIDAIR(NGLAIR))
      WRITE(NULOUT,9990) 'MIDAIR   ',SIZE(MIDAIR   ),SHAPE(MIDAIR   )

!*             2.4.2   NUMBER OF AIREP REPORTS FOR EACH IDENTIFIER

      ALLOCATE(MIDNAI(NGLAIR))
      WRITE(NULOUT,9990) 'MIDNAI   ',SIZE(MIDNAI   ),SHAPE(MIDNAI   )

!*             2.4.3   CHARACTER ID. TABLES FOR AIREP REPORTS

      ALLOCATE(CIDAIR(NGLAIR))
      WRITE(NULOUT,9990) 'CIDAIR   ',SIZE(CIDAIR   ),SHAPE(CIDAIR   )

!*             2.4.4   GLOBAL TIME-LOCATION ARRAYS OF SELECTED PLATFORMS

      ALLOCATE(RGLSYN(NCDYTL,NGLSYN))
      WRITE(NULOUT,9990) 'RGLSYN   ',SIZE(RGLSYN   ),SHAPE(RGLSYN   )

      ALLOCATE(RGLSHI(NCDSTL,NGLSHI))
      WRITE(NULOUT,9990) 'RGLSHI   ',SIZE(RGLSHI   ),SHAPE(RGLSHI   )

      ALLOCATE(RGLAIR(NCDATL,NGLAIR))
      WRITE(NULOUT,9990) 'RGLAIR   ',SIZE(RGLAIR   ),SHAPE(RGLAIR   )

      ALLOCATE(RGLDRI(NCDDTL,NGLDRI))
      WRITE(NULOUT,9990) 'RGLDRI   ',SIZE(RGLDRI   ),SHAPE(RGLDRI   )

      ALLOCATE(RGLTOV(NCDTTL,NGLTOV))
      WRITE(NULOUT,9990) 'RGLTOV   ',SIZE(RGLTOV   ),SHAPE(RGLTOV   )

      ALLOCATE(RGLSSM(NCDITL,NGLSSM))
      WRITE(NULOUT,9990) 'RGLSSM   ',SIZE(RGLSSM   ),SHAPE(RGLSSM   )

      ALLOCATE(RGLSAT(NCDWTL,NGLSAT))
      WRITE(NULOUT,9990) 'RGLSAT   ',SIZE(RGLSAT   ),SHAPE(RGLSAT   )

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!*          2.5   INITIALIZE THE GLOBAL ARRAYS

      MIDAIR(:) = 0
      MIDNAI(:) = 0
      CIDAIR(:) = '        '
      RGLSYN(:,:) = 0.
      RGLSHI(:,:) = 0.
      RGLAIR(:,:) = 0.
      RGLDRI(:,:) = 0.
      RGLTOV(:,:) = 0.
      RGLSSM(:,:) = 0.
      RGLSAT(:,:) = 0.

!*
!     ------------------------------------------------------------------

!        3.       FILL THE GLOBAL ARRAYS
!                 ----------------------
!*
!           3.0   LOOP OVER THE SETS

      SET_LOOP2: DO JSET = 1, NSETOT
!*
!           3.1   SELECT OBSERVATION TYPES


        IOBTYP = MOD(MTYPOB(JSET),100)
        IF(IOBTYP.NE.NSYNOP .AND. IOBTYP.NE.NAIREP .AND.
     &     IOBTYP.NE.NSATOB .AND.
     &     IOBTYP.NE.NDRIBU .AND. IOBTYP.NE.NTEMP  .AND.
     &     IOBTYP.NE.NPILOT .AND. IOBTYP.NE.NSATEM .AND.
     &     IOBTYP.NE.NPAOB) CYCLE SET_LOOP2
!*
!           3.2   LOOP OVER THE OBSERVATIONS

        OBS_LOOP2: DO JOBS = 1, MLNSET(JSET)

!*          3.3   FIND OUT OBSERVATION POINTER

          IABNOB = MABNOB(JOBS,JSET)
          ICURPO = MOBPNT(IABNOB)
          ICMRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
          ICMHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
          ICMONM = INTREA(ROBSAR(ICURPO+NCMONM))
          ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
          ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)
          CALL RTOC(ROBSAR(ICURPO+NCMSID),CLSTID,8)

!*          3.4   ACCEPT ACTIVE REPORTS ONLY

          CALL GERSTA(ROBSAR(ICURPO+1),ICMRLN,INSTA,IRSTA)
          IF(IRSTA(2).EQ.1 .OR. IRSTA(3).EQ.1 .OR. IRSTA(4).EQ.1) THEN
            CYCLE OBS_LOOP2
          ENDIF

!*          3.5   ACCEPT ONLY REPORTS CONTAINING ACTIVE DATA

          CALL GENADA(ROBSAR(ICURPO+1),ICMRLN,INOACD)
          IF(INOACD.EQ.0) THEN
            CYCLE OBS_LOOP2
          ENDIF

!*          3.6   SYNOPTIC REPORTS FOR REDUNDANCY CHECKING

          IF(IOBTYP.EQ.NSYNOP .OR.
     &       IOBTYP.EQ.NTEMP  .OR.
     &       IOBTYP.EQ.NPILOT .OR.
     &       IOBTYP.EQ.NPAOB) THEN

!*             3.6.0   UPDATE COUNTER

            IGLSYN = IGLSYN + 1
!*
!              3.6.1   OWNER PROCESSOR ID

            RGLSYN( 1,IGLSYN) = REAINT(NPRCIDS(MYPROC))
!*
!              3.6.2   POINTER TO REPORT IN LOCAL ROBSAR

            RGLSYN( 2,IGLSYN) = REAINT(ICURPO)
!*
!              3.6.3   REPORT STATUS WORD. (0 = ACTIVE, 1 = REJECTED)

            RGLSYN( 3,IGLSYN) = 0.
!*
!              3.6.4   LATITUDE

            RGLSYN( 4,IGLSYN) = ROBSAR(ICURPO+NCMTLA)
!*
!              3.6.5   LONGITUDE

            RGLSYN( 5,IGLSYN) = ROBSAR(ICURPO+NCMTLO)
!*
!              3.6.6   OBSERVATION TYPE

            RGLSYN( 6,IGLSYN) = REAINT(IOBTYP)
!*
!              3.6.7   OBSERVATION CHARACTERISTICS

            RGLSYN( 7,IGLSYN) = REAINT(ICMOCH)
!*
!              3.6.8   DATE

            RGLSYN( 8,IGLSYN) = ROBSAR(ICURPO+NCMDAT)
!*
!              3.6.9   TIME

            RGLSYN( 9,IGLSYN) = ROBSAR(ICURPO+NCMETM)
!*
!              3.6.10  STATION IDENTIFIER

            READ(CLSTID(1:8),'(A8)') RGLSYN(10,IGLSYN)
!*
!              3.6.11  UNIQUE OBSERVATION SEQUENCE NUMBER

            RGLSYN(11,IGLSYN) = REAINT(ICMONM)
!*
!              3.6.12  NUMBER OF ACTIVE DATA IN THE REPORT

            RGLSYN(12,IGLSYN) = REAINT(INOACD)
!*
!              3.6.13  NUMBER OF LEVELS IN THE REPORT

            RGLSYN(13,IGLSYN) = ROBSAR(ICURPO+NCMNLV)
!*
!              3.6.14  LENGTH OF THE REPORT

            RGLSYN(14,IGLSYN) = REAINT(ICMRLN)
!*
!              3.6.15  POINTER IN THE RDISTR- ARRAY (TO BE FILLED LATER)

            RGLSYN(15,IGLSYN) = REAINT(NMDI)

!*          3.7   SHIP SYNOP REPORTS (SAME POINTERS AS IN DRIBUS)

            IF(IOBTYP.EQ.NSYNOP) THEN
              IF(ICDTYP.EQ.NSHSCD .OR. ICDTYP.EQ.NABSCD  .OR.
     &           ICDTYP.EQ.NSHRED .OR. ICDTYP.EQ.NATSHS) THEN

!*             3.7.0   UPDATE COUNTER

                IGLSHI = IGLSHI + 1
!*
!              3.7.1   OWNER PROCESSOR ID

                RGLSHI( 1,IGLSHI) = REAINT(NPRCIDS(MYPROC))
!*
!              3.7.2   POINTER TO REPORT IN LOCAL ROBSAR

                RGLSHI( 2,IGLSHI) = REAINT(ICURPO)
!*
!              3.7.3   REPORT STATUS WORD. (0 = ACTIVE, 1 = REJECTED)

                RGLSHI( 3,IGLSHI) = 0.
!*
!              3.7.4   LATITUDE

                RGLSHI( 4,IGLSHI) = ROBSAR(ICURPO+NCMTLA)
!*
!              3.7.5   LONGITUDE

                RGLSHI( 5,IGLSHI) = ROBSAR(ICURPO+NCMTLO)
!*
!              3.7.6   OBSERVATION TYPE

                RGLSHI( 6,IGLSHI) = REAINT(IOBTYP)
!*
!              3.7.7   OBSERVATION CHARACTERISTICS

                RGLSHI( 7,IGLSHI) = REAINT(ICMOCH)
!*
!              3.7.8   DATE

                RGLSHI( 8,IGLSHI) = ROBSAR(ICURPO+NCMDAT)
!*
!              3.7.9   TIME

                RGLSHI( 9,IGLSHI) = ROBSAR(ICURPO+NCMETM)
!*
!              3.7.10  STATION IDENTIFIER

                READ(CLSTID(1:8),'(A8)') RGLSHI(10,IGLSHI)
!*
!              3.7.11  UNIQUE OBSERVATION SEQUENCE NUMBER

                RGLSHI(11,IGLSHI) = REAINT(ICMONM)
!*
!              3.7.12  NUMBER OF ACTIVE DATA IN THE REPORT

                RGLSHI(12,IGLSHI) = REAINT(INOACD)
!*
!              3.7.13  NUMBER OF LEVELS IN THE REPORT

                RGLSHI(13,IGLSHI) = ROBSAR(ICURPO+NCMNLV)

              ENDIF
            ENDIF

!*          3.8   AIREP REPORTS (SAME POINTERS AS IN DRIBUS, BUT MORE)

          ELSEIF(IOBTYP.EQ.NAIREP) THEN

!*             3.8.0   UPDATE COUNTER

            IGLAIR = IGLAIR + 1
!*
!              3.8.1   OWNER PROCESSOR ID

            RGLAIR( 1,IGLAIR) = REAINT(NPRCIDS(MYPROC))
!*
!              3.8.2   POINTER TO REPORT IN LOCAL ROBSAR

            RGLAIR( 2,IGLAIR) = REAINT(ICURPO)
!*
!              3.8.3   REPORT STATUS WORD. (0 = ACTIVE, 1 = REJECTED)

            RGLAIR( 3,IGLAIR) = 0.
!*
!              3.8.4   LATITUDE

            RGLAIR( 4,IGLAIR) = ROBSAR(ICURPO+NCMTLA)
!*
!              3.8.5   LONGITUDE

            RGLAIR( 5,IGLAIR) = ROBSAR(ICURPO+NCMTLO)
!*
!              3.8.6   OBSERVATION TYPE

            RGLAIR( 6,IGLAIR) = REAINT(IOBTYP)
!*
!              3.8.7   OBSERVATION CHARACTERISTICS

            RGLAIR( 7,IGLAIR) = REAINT(ICMOCH)
!*
!              3.8.8   DATE

            RGLAIR( 8,IGLAIR) = ROBSAR(ICURPO+NCMDAT)
!*
!              3.8.9   TIME

            RGLAIR( 9,IGLAIR) = ROBSAR(ICURPO+NCMETM)
!*
!              3.8.10  STATION IDENTIFIER

            READ(CLSTID(1:8),'(A8)') RGLAIR(10,IGLAIR)
!*
!              3.8.11  UNIQUE OBSERVATION SEQUENCE NUMBER

            RGLAIR(11,IGLAIR) = REAINT(ICMONM)
!*
!              3.8.12  NUMBER OF ACTIVE DATA IN THE REPORT

            RGLAIR(12,IGLAIR) = REAINT(INOACD)
!*
!              3.8.13  PRESSURE OF THE FIRST ACTIVE DATUM

            RGLAIR(13,IGLAIR) = ROBSAR(ICURPO+ICMHLN+NCMPPP)

!*          3.9   DRIBU REPORTS (SAME POINTERS AS IN SHIP SYNOPS)

          ELSEIF(IOBTYP.EQ.NDRIBU) THEN

!*             3.9.0   UPDATE COUNTER

            IGLDRI = IGLDRI + 1
!*
!              3.9.1   OWNER PROCESSOR ID

            RGLDRI( 1,IGLDRI) = REAINT(NPRCIDS(MYPROC))
!*
!              3.9.2   POINTER TO REPORT IN LOCAL ROBSAR

            RGLDRI( 2,IGLDRI) = REAINT(ICURPO)
!*
!              3.9.3   REPORT STATUS WORD. (0 = ACTIVE, 1 = REJECTED)

            RGLDRI( 3,IGLDRI) = 0.
!*
!              3.9.4   LATITUDE

            RGLDRI( 4,IGLDRI) = ROBSAR(ICURPO+NCMTLA)
!*
!              3.9.5   LONGITUDE

            RGLDRI( 5,IGLDRI) = ROBSAR(ICURPO+NCMTLO)
!*
!              3.9.6   OBSERVATION TYPE

            RGLDRI( 6,IGLDRI) = REAINT(IOBTYP)
!*
!              3.9.7   OBSERVATION CHARACTERISTICS

            RGLDRI( 7,IGLDRI) = REAINT(ICMOCH)
!*
!              3.9.8   DATE

            RGLDRI( 8,IGLDRI) = ROBSAR(ICURPO+NCMDAT)
!*
!              3.9.9   TIME

            RGLDRI( 9,IGLDRI) = ROBSAR(ICURPO+NCMETM)
!*
!              3.9.10  STATION IDENTIFIER

            READ(CLSTID(1:8),'(A8)') RGLDRI(10,IGLDRI)
!*
!              3.9.11  UNIQUE OBSERVATION SEQUENCE NUMBER

            RGLDRI(11,IGLDRI) = REAINT(ICMONM)
!*
!              3.9.12  NUMBER OF ACTIVE DATA IN THE REPORT

            RGLDRI(12,IGLDRI) = REAINT(INOACD)
!*
!              3.9.13  NUMBER OF LEVELS IN THE REPORT

            RGLDRI(13,IGLDRI) = ROBSAR(ICURPO+NCMNLV)

!*          3.10  SATEM REPORTS. 120KM SATEM AND CLEAR RADIANCE OBS.

          ELSEIF(IOBTYP.EQ.NSATEM .AND.
     &           (ICDTYP.EQ.NGTHR1 .OR. ICDTYP.EQ.NGTHR2 .OR. 
     &            ICDTYP.EQ.NGTHRB .OR. ICDTYP.EQ.NSTMCD)) THEN
!*
!*             3.10.0.1 GET SAT ID

            CALL RTOC(ROBSAR(ICURPO+NCMSID),CLSTID,8)

!*             3.10.0.2 EXCLUDE METEOSAT DATA FROM THINNING 

            IF ((CLSTID == "      52").OR.(CLSTID == "      53")
     &      .OR.(CLSTID == "      54"))    CYCLE OBS_LOOP2

!              3.10.0.3  UPDATE COUNTER

            IGLTOV = IGLTOV + 1
!*
!              3.10.1  OWNER PROCESSOR ID

            RGLTOV( 1,IGLTOV) = REAINT(NPRCIDS(MYPROC))
!*
!              3.10.2  POINTER TO REPORT IN LOCAL ROBSAR

            RGLTOV( 2,IGLTOV) = REAINT(ICURPO)
!*
!              3.10.3  REPORT STATUS WORD. (0 = ACTIVE, 1 = REJECTED)

            RGLTOV( 3,IGLTOV) = 0.
!*
!              3.10.4  LATITUDE

            IF ( LMFSCREEN ) THEN
              RGLTOV( 4,IGLTOV) = ROBSAR(ICURPO+NCMLAT)
            ELSE
              RGLTOV( 4,IGLTOV) = ROBSAR(ICURPO+NCMTLA)
            ENDIF
!*
!              3.10.5  LONGITUDE

            IF ( LMFSCREEN ) THEN
              RGLTOV( 5,IGLTOV) = ROBSAR(ICURPO+NCMLON)
            ELSE
              RGLTOV( 5,IGLTOV) = ROBSAR(ICURPO+NCMTLO)
            ENDIF
!*
!              3.10.6  SATELLITE DATA PROCESSING TECHNIQUE USED

            RGLTOV( 6,IGLTOV) = ROBSAR(ICURPO+NCMFHL+NCMDPT)
!*
!              3.10.7  SATELLITE LOCATION COUNTER

            RGLTOV( 7,IGLTOV) = ROBSAR(ICURPO+NCMFHL+NCMSLC)
!*
!              3.10.8  LAND/SEA QUALIFIER

            RGLTOV( 8,IGLTOV) = ROBSAR(ICURPO+NCMFHL+NCMLSQ)
!*
!              3.10.9  OBSERVATION DATE

            RGLTOV( 9,IGLTOV) = ROBSAR(ICURPO+NCMDAT)
!*
!              3.10.10 OBSERVATION TIME

            RGLTOV(10,IGLTOV) = ROBSAR(ICURPO+NCMETM)
!*
!              3.10.11 NUMBER OF ACTIVE DATA IN THE REPORT

            RGLTOV(11,IGLTOV) = REAINT(INOACD)
!*
!              3.10.12 NUMBER OF LEVELS IN THE REPORT

            RGLTOV(12,IGLTOV) = ROBSAR(ICURPO+NCMNLV)
!*
!              3.10.13  UNIQUE OBSERVATION SEQUENCE NUMBER

            RGLTOV(13,IGLTOV) = REAINT(ICMONM)

!*          3.11  SSMI REPORTS.

          ELSEIF(IOBTYP.EQ.NSATEM .AND. ICDTYP.EQ.NSSMI) THEN
!*
!              3.11.0  UPDATE COUNTER

            IGLSSM = IGLSSM + 1
!*
!              3.11.1  OWNER PROCESSOR ID

            RGLSSM( 1,IGLSSM) = REAINT(NPRCIDS(MYPROC))
!*
!              3.11.2  POINTER TO REPORT IN LOCAL ROBSAR

            RGLSSM( 2,IGLSSM) = REAINT(ICURPO)
!*
!              3.11.3  REPORT STATUS WORD. (0 = ACTIVE, 1 = REJECTED)

            RGLSSM( 3,IGLSSM) = 0.0
!*
!              3.11.4  LATITUDE

            RGLSSM( 4,IGLSSM) = ROBSAR(ICURPO+NCMTLA)
!*
!              3.11.5  LONGITUDE

            RGLSSM( 5,IGLSSM) = ROBSAR(ICURPO+NCMTLO)
!*
!              3.11.6  TYPE OF SURFACE

            RGLSSM( 6,IGLSSM) = ROBSAR(ICURPO+NCMFHL+NCMTOS)
!*
!              3.11.7  POSITION NUMBER ALONG SCAN

            RGLSSM( 7,IGLSSM) = ROBSAR(ICURPO+NCMFHL+NCMPNAS)
!*
!              3.11.8  ORBIT NO.

            RGLSSM( 8,IGLSSM) = ROBSAR(ICURPO+NCMFHL+NCMORNO)
!*
!              3.11.9  OBSERVATION DATE

            RGLSSM( 9,IGLSSM) = ROBSAR(ICURPO+NCMDAT)
!*
!              3.11.10 OBSERVATION TIME

            RGLSSM(10,IGLSSM) = ROBSAR(ICURPO+NCMETM)
!*
!              3.11.11 NUMBER OF ACTIVE DATA IN THE REPORT

            RGLSSM(11,IGLSSM) = REAINT(INOACD)
!*
!              3.11.12 NUMBER OF LEVELS IN THE REPORT

            RGLSSM(12,IGLSSM) = ROBSAR(ICURPO+NCMNLV)
!*
!              3.11.13  UNIQUE OBSERVATION SEQUENCE NUMBER

            RGLSSM(13,IGLSSM) = REAINT(ICMONM)

!*          3.12  SATOB REPORTS

          ELSEIF(IOBTYP.EQ.NSATOB) THEN

!*             3.12.0   UPDATE COUNTER

            IGLSAT = IGLSAT + 1
!*
!              3.12.1   OWNER PROCESSOR ID

            RGLSAT( 1,IGLSAT) = REAINT(NPRCIDS(MYPROC))
!*
!              3.12.2   POINTER TO REPORT IN LOCAL ROBSAR

            RGLSAT( 2,IGLSAT) = REAINT(ICURPO)
!*
!              3.12.3   REPORT STATUS WORD. (0 = ACTIVE, 1 = REJECTED)

            RGLSAT( 3,IGLSAT) = 0.
!*
!              3.12.4   LATITUDE

            RGLSAT( 4,IGLSAT) = ROBSAR(ICURPO+NCMTLA)
!*
!              3.12.5   LONGITUDE

            RGLSAT( 5,IGLSAT) = ROBSAR(ICURPO+NCMTLO)
!*
!              3.12.6   OBSERVATION TYPE

            RGLSAT( 6,IGLSAT) = REAINT(IOBTYP)
!*
!              3.12.7   OBSERVATION CHARACTERISTICS

            RGLSAT( 7,IGLSAT) = REAINT(ICMOCH)
!*
!              3.12.8   DATE

            RGLSAT( 8,IGLSAT) = ROBSAR(ICURPO+NCMDAT)
!*
!              3.12.9   TIME

            RGLSAT( 9,IGLSAT) = ROBSAR(ICURPO+NCMETM)
!*
!              3.12.10  STATION IDENTIFIER

            READ(CLSTID(1:8),'(A8)') RGLSAT(10,IGLSAT)
!*
!              3.12.11  UNIQUE OBSERVATION SEQUENCE NUMBER

            RGLSAT(11,IGLSAT) = REAINT(ICMONM)
!*
!              3.12.12  NUMBER OF ACTIVE DATA IN THE REPORT

            RGLSAT(12,IGLSAT) = REAINT(INOACD)
!*
!              3.12.13  PRESSURE OF THE FIRST ACTIVE DATUM

            RGLSAT(13,IGLSAT) = ROBSAR(ICURPO+ICMHLN+NCMPPP)

!*          3.13  UNKNOWN OBSERVATION TYPE

          ELSE
            WRITE(NULERR,'('' ERROR IN GLOBA. IOBTYP = '',I2)') IOBTYP
            CALL ABOR1('GLOBA: ERROR 2')
          ENDIF

!*          3.14   CLOSE THE LOOP OVER CURRENT SET

        ENDDO OBS_LOOP2

!*          3.15   CLOSE THE LOOP OVER THE SETS

      ENDDO SET_LOOP2

!*          3.16   JUST TEST THE DIMENSIONS

      IF(ILOSYN.NE.IGLSYN .OR.
     &   ILOSHI.NE.IGLSHI .OR. ILOAIR.NE.IGLAIR .OR.
     &   ILODRI.NE.IGLDRI .OR. ILOTOV.NE.IGLTOV .OR.
     &   ILOSSM.NE.IGLSSM .OR. ILOSAT.NE.IGLSAT) THEN
        WRITE(NULERR,'('' ERROR (1) IN GLOBA '')')
        WRITE(NULERR,'('' - SYNOPTIC REPS '',2(1X,I6))') ILOSYN,IGLSYN
        WRITE(NULERR,'('' - SHIP SYNOPS   '',2(1X,I6))') ILOSHI,IGLSHI
        WRITE(NULERR,'('' - AIREPS        '',2(1X,I6))') ILOAIR,IGLAIR
        WRITE(NULERR,'('' - DRIBUS        '',2(1X,I6))') ILODRI,IGLDRI
        WRITE(NULERR,'('' - TOVS          '',2(1X,I6))') ILOTOV,IGLTOV
        WRITE(NULERR,'('' - SSMI          '',2(1X,I6))') ILOSSM,IGLSSM
        WRITE(NULERR,'('' - SATOB         '',2(1X,I6))') ILOSAT,IGLSAT
        CALL ABOR1('GLOBA: ERROR DIMENSIONS')
      ENDIF

!*          3.17   COMMUNICATE GLOBAL TIME-LOCATION ARRAYS

      IF(LMESSP) THEN
        IF(SIZE(RGLSYN).GT.0) THEN
          ISYN_OUT = IGLSYN
          CALL COLLECT(NULOUT,
     &      RGLSYN,SIZE(RGLSYN,DIM=1),SIZE(RGLSYN,DIM=2),0,
     &      ISYN_OUT,-1)
        ENDIF
        IF(SIZE(RGLSHI).GT.0) THEN
          ISHI_OUT = IGLSHI
          CALL COLLECT(NULOUT,
     &      RGLSHI,SIZE(RGLSHI,DIM=1),SIZE(RGLSHI,DIM=2),0,
     &      ISHI_OUT,-1)
        ENDIF
        IF(SIZE(RGLAIR).GT.0) THEN
          IAIR_OUT = IGLAIR
          CALL COLLECT(NULOUT,
     &      RGLAIR,SIZE(RGLAIR,DIM=1),SIZE(RGLAIR,DIM=2),0,
     &      IAIR_OUT,-1)
        ENDIF
        IF(SIZE(RGLDRI).GT.0) THEN
          IDRI_OUT = IGLDRI
          CALL COLLECT(NULOUT,
     &      RGLDRI,SIZE(RGLDRI,DIM=1),SIZE(RGLDRI,DIM=2),0,
     &      IDRI_OUT,-1)
        ENDIF
        IF(SIZE(RGLTOV).GT.0) THEN
          ITOV_OUT = IGLTOV
          CALL COLLECT(NULOUT,
     &      RGLTOV,SIZE(RGLTOV,DIM=1),SIZE(RGLTOV,DIM=2),0,
     &      ITOV_OUT,-1)
        ENDIF
        IF(SIZE(RGLSSM).GT.0) THEN
          ISSM_OUT = IGLSSM
          CALL COLLECT(NULOUT,
     &      RGLSSM,SIZE(RGLSSM,DIM=1),SIZE(RGLSSM,DIM=2),0,
     &      ISSM_OUT,-1)
        ENDIF
        IF(SIZE(RGLSAT).GT.0) THEN
          ISAT_OUT = IGLSAT
          CALL COLLECT(NULOUT,
     &      RGLSAT,SIZE(RGLSAT,DIM=1),SIZE(RGLSAT,DIM=2),0,
     &      ISAT_OUT,-1)
        ENDIF
      ENDIF

!*          3.18   SORT USING UNIQUE OBSERVATION SEQUENCE NUMBER & STAT. ID

!*             3.18.1   GLOBAL TIME-LOCATION ARRAY FOR SYNOPTIC REPS

      mkey(1) = 10
      mkey(2) = 11
      isize = SIZE(RGLSYN,DIM=2)
      CALL KEYSORT(iret, RGLSYN, isize,
     &             multikey=mkey, transposed=.TRUE.)

!*             3.18.2   GLOBAL TIME-LOCATION ARRAY FOR SHIPS

      mkey(1) = 10
      mkey(2) = 11
      isize = SIZE(RGLSHI,DIM=2)
      CALL KEYSORT(iret, RGLSHI, isize,
     &             multikey=mkey, transposed=.TRUE.)

!*             3.18.3   GLOBAL TIME-LOCATION ARRAY FOR AIREPS

      IKEY = 11
      isize = SIZE(RGLAIR,DIM=2)
      CALL KEYSORT(iret, RGLAIR, isize,
     &             key=IKEY, transposed=.TRUE.)

!*             3.18.4   GLOBAL TIME-LOCATION ARRAY FOR DRIBUS

      mkey(1) = 10
      mkey(2) = 11
      isize = SIZE(RGLDRI,DIM=2)
      CALL KEYSORT(iret, RGLDRI, isize,
     &             multikey=mkey, transposed=.TRUE.)

!*             3.18.5   GLOBAL TIME-LOCATION ARRAY FOR TOVS

      IKEY = 13
      isize = SIZE(RGLTOV,DIM=2)
      CALL KEYSORT(iret, RGLTOV, isize,
     &             key=IKEY, transposed=.TRUE.)

!*             3.18.6   GLOBAL TIME-LOCATION ARRAY FOR SSMI

      IKEY = 13
      isize = SIZE(RGLSSM,DIM=2)
      CALL KEYSORT(iret, RGLSSM, isize,
     &             key=IKEY, transposed=.TRUE.)

!*             3.18.7   GLOBAL TIME-LOCATION ARRAY FOR SATOB

      IKEY = 11
      isize = SIZE(RGLSAT,DIM=2)
      CALL KEYSORT(iret, RGLSAT, isize,
     &             key=IKEY, transposed=.TRUE.)

!*
!     ------------------------------------------------------------------

!        4.       INFORM
!                 ------

      IF(LSCDPR) THEN
        WRITE(NULOUT,'('' *** GLOBAL ARRAYS OF MOVING '',
     &                 ''PLATFORMS FORMED '')')
        WRITE(NULOUT,'(''     - NUMBER OF '')')
        WRITE(NULOUT,'(''       SYNOPTIC REPORTS '',I6)') NGLSYN
        WRITE(NULOUT,'(''       SHIP SYNOPS      '',I6)') NGLSHI
        WRITE(NULOUT,'(''       AIREPS           '',I6)') NGLAIR
        WRITE(NULOUT,'(''       DRIBUS           '',I6)') NGLDRI
        WRITE(NULOUT,'(''       TOVS             '',I6)') NGLTOV
        WRITE(NULOUT,'(''       SSMI             '',I6)') NGLSSM
        WRITE(NULOUT,'(''       SATOB            '',I6)') NGLSAT
      ENDIF
!*
!     ------------------------------------------------------------------

!        5.      RETURN
!                ------
      RETURN
      END SUBROUTINE GLOBA
