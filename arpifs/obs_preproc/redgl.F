      SUBROUTINE REDGL(LDSHIP,LDDRIBU)

!**** SUBROUTINE REDGL - FIND REDUNDANT SHIP/DRIBU REPORTS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        FIND REDUNDANT SHIP/DRIBU REPORTS WITH AID OF THE GLOBAL
!     TIME-LOCATION ARRAYS OF MOVING PLATFORMS (SHIP SYNOPS AND DRIBUS).
!     AIREPS ARE SEPARATELY HANDLED IN MOVPL.

!**   INTERFACE
!     ---------

!        CALL REDGL(LDSHIP,LDDRIBU)
!     WHERE LDSHIP  = REMOVE REDUNDANCIES AMONG SHIP SYNOPS
!           LDDRIBU = REMOVE REDUNDANCIES AMONG DRIBUS

!        REDGL IS CALLED BY SUBROUTINE REDUN (ONCE FOR BOTH OBS. TYPES)

!*    METHOD
!     ------

!        REDUNDANT REPORTS ARE SEARCED FOR. FOR MOST OBSERVATION TYPES
!     THEY ARE SEARCHED FROM THE OBSERVATIONS THAT ARE PRESENT IN THE
!     PROCESSOR, I.E. FROM THE LOCAL CMA. USUALLY FOR THESE "STATIC"
!     PLATFORMS ONLY THE REPORT CLOSEST TO THE ANALYSIS TIME IS RETAINED
!     AND THE REST ARE REDUNDANT. FOR SHIP SYNOPS AND DRIBUS GLOBAL ARRAYS
!     OF MOVING PLATFORMS ARE USED. IN THOSE CASES, THE SEARCH WILL BE
!     CONCENTRATED ON A ONE BY ONE DEGREE BOX AND WITHIN THAT BOX ONLY THE
!     REPORT CLOSEST TO THE ANALYSIS TIME IS RETAINED.

!*    EXTERNALS
!     ---------

!        REFTIM - GET REFERENCE TIME
!        REJMV  - REJECT A MOVING PLATFORM
!        GENADA - GET NUMBER OF ACTIVE DATA (FROM ROBSAR)
!        GENADA - GET NUMBER OF ACTIVE DATA (FROM GLOBAL ARRAY)

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC   ,NINSTBP  ,NINSTOC
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMANA   , ONLY : NANDAT   ,NANTIM
      USE YOMANCS  , ONLY : RDEGREES
      USE YOMSCC   , ONLY : LSCDPR
      USE YOMSCREE , ONLY : NGLSHI   ,NGLDRI   ,NAMBPL   ,RGLSHI   ,
     &            RGLDRI   ,CAMBPL
      USE YOMTHLIM , ONLY : RSHIDIS
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL(L)


      CHARACTER (LEN=8) CLRFID, CLSTID
      CHARACTER (LEN=5) CLOBTYP
      LOGICAL LDSHIP,LDDRIBU
      LOGICAL LLSHIP,LLDRIBU,LLEXIT_INNER_LOOP

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.1   LOGICAL VARIABLES

      LLSHIP  = .FALSE.
      LLDRIBU = .FALSE.
      LLPRINT = .FALSE.
      LLEXIT_INNER_LOOP = .FALSE.
!*
!           1.2   INITIALIZE LOOP CONTROL
!*
!              1.2.1   SHIP SYNOP

      IF(LDSHIP .AND. .NOT.LDDRIBU) THEN
        INSTA  = 1
        INEND  = NGLSHI
        LLSHIP = .TRUE.
!*
!              1.2.2   DRIBU

      ELSEIF(LDDRIBU .AND. .NOT.LDSHIP) THEN
        INSTA   = 1
        INEND   = NGLDRI
        LLDRIBU = .TRUE.
!*
!              1.2.3   SOMETHING IS NOT QUITE RIGHT

      ELSE
        WRITE(NULERR,'('' UNEXPECTED COMBINATION IN REDGL '')')
        CALL ABOR1('REDGL:UNEXPECTED COMBINATION')
      ENDIF
!*
!*             1.2.4   GET THE REFERENCE TIME FOR ANALYSIS TIME

      CALL REFTIM(NANDAT,NANTIM,IAN)
!*
!     ------------------------------------------------------------------

!        2.       STUDY THE GLOBAL TIME-LOCATION ARRAY
!                 ------------------------------------
!*
!           2.1   START THE OUTER LOOP

      OUTER_LOOP: DO JREF = INSTA, INEND-1

!*             2.1.1   ACTIVE REPORT

        IF(LLSHIP) THEN
          IF(RGLSHI( 3,JREF).EQ.1.0) CYCLE OUTER_LOOP
        ELSEIF(LLDRIBU) THEN
          IF(RGLDRI( 3,JREF).EQ.1.0) CYCLE OUTER_LOOP
        ENDIF

!*             2.1.2   PICK UP REFERENCE REPORT INFO

        IF(LLSHIP) THEN
          IRFOWN = INTREA(RGLSHI( 1,JREF))
          IREFPO = INTREA(RGLSHI( 2,JREF))
          ZRFLAT =        RGLSHI( 4,JREF)
          ZRFLON =        RGLSHI( 5,JREF)
          IRFOTP = INTREA(RGLSHI( 6,JREF))
          IRFOCH = INTREA(RGLSHI( 7,JREF))
          IRFDAT = INTREA(RGLSHI( 8,JREF))
          IRFETM = INTREA(RGLSHI( 9,JREF))
          IRFONM = INTREA(RGLSHI(11,JREF))
          IACD1  = INTREA(RGLSHI(12,JREF))
          WRITE(CLRFID(1:8),'(A8)') RGLSHI(10,JREF)
        ELSEIF(LLDRIBU) THEN
          IRFOWN = INTREA(RGLDRI( 1,JREF))
          IREFPO = INTREA(RGLDRI( 2,JREF))
          ZRFLAT =        RGLDRI( 4,JREF)
          ZRFLON =        RGLDRI( 5,JREF)
          IRFOTP = INTREA(RGLDRI( 6,JREF))
          IRFOCH = INTREA(RGLDRI( 7,JREF))
          IRFDAT = INTREA(RGLDRI( 8,JREF))
          IRFETM = INTREA(RGLDRI( 9,JREF))
          IRFONM = INTREA(RGLDRI(11,JREF))
          IACD1  = INTREA(RGLDRI(12,JREF))
          WRITE(CLRFID(1:8),'(A8)') RGLDRI(10,JREF)
        ENDIF
        IRFCTP = IBITS(IRFOCH,NCDTBP,NCDTOC)
        IRFITP = IBITS(IRFOCH,NINSTBP,NINSTOC)
!*
!*             2.1.2   GET THE REFERENCE TIME FOR REFERENCE REPORT

        CALL REFTIM(IRFDAT,IRFETM,IRF)
!*
!           2.2   START THE INNER LOOP

        INNER_LOOP: DO JOBS = JREF+1, INEND

!           2.3   COLLECT AND TEST HEADER INFORMATION

!*             2.3.1   ACTIVE REPORT

          IF(LLSHIP) THEN
            IF(RGLSHI( 3,JOBS).EQ.1.0) CYCLE INNER_LOOP
          ELSEIF(LLDRIBU) THEN
            IF(RGLDRI( 3,JOBS).EQ.1.0) CYCLE INNER_LOOP
          ENDIF

!*             2.3.2   OBSERVATION TYPE (TRIVIAL)

          IF(LLSHIP) THEN
            IOBTYP = INTREA(RGLSHI( 6,JOBS))
          ELSEIF(LLDRIBU) THEN
            IOBTYP = INTREA(RGLDRI( 6,JOBS))
          ENDIF
          IF(IRFOTP.NE.IOBTYP) CYCLE INNER_LOOP
!*
!              2.3.3   DISTANCE BETWEEN REPORTS: WITHIN RSHIDIS (111km)

          IF(LLSHIP) THEN
            ZOBLAT = RGLSHI( 4,JOBS)
            ZOBLON = RGLSHI( 5,JOBS)
          ELSEIF(LLDRIBU) THEN
            ZOBLAT = RGLDRI( 4,JOBS)
            ZOBLON = RGLDRI( 5,JOBS)
          ENDIF
          CALL GCDIS(ZRFLAT,ZRFLON,ZOBLAT,ZOBLON,ZDIST)
          IF(ZDIST.GT.RSHIDIS) CYCLE INNER_LOOP

!*             2.3.4   CODE AND INSTRUMENT TYPE

          IF(LLSHIP) THEN
            ICMOCH = INTREA(RGLSHI( 7,JOBS))
          ELSEIF(LLDRIBU) THEN
            ICMOCH = INTREA(RGLDRI( 7,JOBS))
          ENDIF
          IOBCTP = IBITS(ICMOCH,NCDTBP,NCDTOC)
          IF(IRFCTP.NE.IOBCTP) CYCLE INNER_LOOP
          IOBITP = IBITS(ICMOCH,NINSTBP,NINSTOC)
          IF(IRFITP.NE.IOBITP) CYCLE INNER_LOOP
!*
!              2.3.5   UNIQUE OBSERVATION SEQUENCE NUMBER
!                      - GLOBAL ARRAY HAS A DUPLICATE OF REF. REPORT

          IF(LLSHIP) THEN
            ICMONM = INTREA(RGLSHI(11,JOBS))
          ELSEIF(LLDRIBU) THEN
            ICMONM = INTREA(RGLDRI(11,JOBS))
          ENDIF
          IF(IRFONM.EQ.ICMONM) THEN
            WRITE(NULERR,'('' DUPLICATED SEQUENCE NUMBER '',
     &       2(I8,1X))') IRFONM,ICMONM
            CALL ABOR1('REDGL: DUPLICATED SEQUENCE NUMBER')
          ENDIF

!*             2.3.6   STATION ID

          IF(LLSHIP) THEN
            WRITE(CLSTID(1:8),'(A8)') RGLSHI(10,JOBS)
          ELSEIF(LLDRIBU) THEN
            WRITE(CLSTID(1:8),'(A8)') RGLDRI(10,JOBS)
          ENDIF
          IF(CLRFID.NE.CLSTID) CYCLE INNER_LOOP
!*
!              2.3.7   LIST OF AMBIGUOUS PLATFORMS
!                      - IGNORE REDUNDANCY CHECK FOR THOSE

          IF(LLSHIP) THEN
            DO J = 1, NAMBPL
              IF(CLSTID.EQ.CAMBPL(J)) CYCLE INNER_LOOP
            ENDDO
          ENDIF
!*
!              2.3.8   DATE/TIME/OWNER PE/POINTER TO LOCAL CMA

          IF(LLSHIP) THEN
            IOBDAT = INTREA(RGLSHI( 8,JOBS))
            IOBETM = INTREA(RGLSHI( 9,JOBS))
            IOWNER = INTREA(RGLSHI( 1,JOBS))
            ICURPO = INTREA(RGLSHI( 2,JOBS))
          ELSEIF(LLDRIBU) THEN
            IOBDAT = INTREA(RGLDRI( 8,JOBS))
            IOBETM = INTREA(RGLDRI( 9,JOBS))
            IOWNER = INTREA(RGLDRI( 1,JOBS))
            ICURPO = INTREA(RGLDRI( 2,JOBS))
          ENDIF
!*
!     ------------------------------------------------------------------

!        3.       FIND OUT THE OBSERVATION WITH HIGHER PRIORITY
!                 ---------------------------------------------
!*
!           3.0   GET THE REFERENCE TIME

          CALL REFTIM(IOBDAT,IOBETM,ICU)
!*
!           3.1   GET THE NUMBER OF ACTIVE DATA IN REPORT

          IF(LLSHIP) THEN
            IACD2 = INTREA(RGLSHI(12,JOBS))
          ELSEIF(LLDRIBU) THEN
            IACD2 = INTREA(RGLDRI(12,JOBS))
          ENDIF
!*
!           3.2   COMPOSE THE PRIORITY FIGURES

          IPR1 = 1000*ABS(IRF-IAN) + 10*(99-IACD1)
          IPR2 = 1000*ABS(ICU-IAN) + 10*(99-IACD2)
          IF(IRFONM.GT.ICMONM) IPR1 = IPR1 + 1
          IF(IRFONM.LT.ICMONM) IPR2 = IPR2 + 1
!*
!           3.3   SELECT THE ONE WITH LOWER PRIORITY FIGURE

          IF(IPR1.LT.IPR2) THEN
            IF(IOWNER.EQ.MYPROC) THEN
              CALL REJMV(ICURPO,IOBTYP,ICMONM)
              LLPRINT = .TRUE.
            ENDIF
            IF(LLSHIP) THEN
              RGLSHI( 3,JOBS) = 1.0
            ELSEIF(LLDRIBU) THEN
              RGLDRI( 3,JOBS) = 1.0
            ENDIF
          ELSE
            IF(IRFOWN.EQ.MYPROC) THEN
              CALL REJMV(IREFPO,IRFOTP,IRFONM)
              LLPRINT = .TRUE.
            ENDIF
            IF(LLSHIP) THEN
              RGLSHI( 3,JREF) = 1.0
            ELSEIF(LLDRIBU) THEN
              RGLDRI( 3,JREF) = 1.0
            ENDIF
            LLEXIT_INNER_LOOP = .TRUE.
          ENDIF

!*          3.4   PRINT WHILE TESTING

          IF(LSCDPR .AND. LLPRINT) THEN
            IF(LLSHIP ) CLOBTYP = ' SHIP'
            IF(LLDRIBU) CLOBTYP = 'DRIBU'
            WRITE(NULOUT,'('' REDUNDANT '',A5,'' ID '',A8,'' AT '',
     &       2(F7.2,1X),'' AN-TIME '',I8,1X,I6,'' REF: DT/NDATA '',
     &       I4,''/'',I1,'' OBS: DT/NDATA '',I4,''/'',I1)')
     &       CLOBTYP,CLSTID,ZOBLAT*RDEGREES,ZOBLON*RDEGREES,
     &       NANDAT,NANTIM,(IRF-IAN),IACD1,(ICU-IAN),IACD2
            LLPRINT = .FALSE.
          ENDIF
          IF(LLEXIT_INNER_LOOP) THEN
            LLEXIT_INNER_LOOP = .FALSE.
            EXIT INNER_LOOP
          ENDIF

!     ------------------------------------------------------------------

!        4.       CLOSE THE LOOPS
!                 ---------------

        ENDDO INNER_LOOP

      ENDDO OUTER_LOOP
!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------
      RETURN
      END SUBROUTINE REDGL
