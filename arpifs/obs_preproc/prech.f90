      SUBROUTINE PRECH(KSET)

!**** SUBROUTINE PRECH - PRELIMINARY CHECKS OF DATUMS/REPORTS ARE PERFORMED

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        SEVERAL PRELIMINARY DATA CHECK ARE PERFORMED. REPORTS/DATUMS ARE
!     REJECTED ACCORDINGLY.
!        - CHECK THE REPORT DATA BASE FLAGS FOR REPORT/DATUM
!        - ASSIGN THE MODEL OROGRAPHY TO THE REPORT HEADER
!        - CHECK MISSING STATION ALTITUDE
!        - CHECK NUMBER OF BODY ENTRIES (IF EMPTY REPORT)
!        - CHECK THAT THERE IS A VERTICAL COORDINATE
!        - CHECK FOR CORRECT REPORTING PRACTICE (SYNOP/TEMP/PILOT)
!        - INCREASE OBSERVATION ERROR DUE TO EXTRAPOLATION (SYNOP
!          GEOPOTENTIAL AND SURFACE PRESSURE)

!**   INTERFACE
!     ---------

!     ***CALL*PRECH(KSET)
!     WHERE KOBS = NUMBER OF THE OBSERVATION SET

!        PRECH IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!        CHRSTA - CHANGE REPORT STATUS
!        CHREVE - CHANGE (ADD) REPORT EVENT
!        CHDSTA - CHANGE DATUM STATUS
!        CHDEVE - CHANGE (ADD) DATUM EVENT
!        REPRA  - CHECK REPORTING PRACTICE FOR SYNOP/TEMP/PILOT
!        ADDOER - INCRESE OBSERVATION ERROR FOR SYNOP GEOPOTENTIAL

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOCH   ,
     &            NCMNLV   ,NCMALT   ,NCMMOR   ,NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMVAR   ,NCMOMF   ,
     &            NCMFOE   ,NCMOER
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RG
      USE YOMOBS   , ONLY : LMFSCRE
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSYNOP   ,NTEMP    ,NPILOT   ,NSHSCD   ,
     &                      NATSHS
      USE YOMANCS  , ONLY : RMDI
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCTOBS , ONLY : ECOROG
      USE YOMNMEV  , ONLY : NR1EVENT ,ND1EVENT
      USE YOMSCC   , ONLY : LSRERUN

      IMPLICIT LOGICAL(L)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INFORM

      IF(KSET.EQ.1)
     &   WRITE(NULOUT,'('' *** PRELIMINARY CHECK OF OBSERVATIONS '')')

!*          1.1   OBSERVATION TYPE

      IOBTYP = MOD(MTYPOB(KSET),100)
!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER THE SET, REPORT BY REPORT
!                 -----------------------------------

      OBS_LOOP: DO JOBS = 1, MLNSET(KSET)

!*          2.1   FIND OUT OBSERVATION POINTER, ETC.

        IABNOB = MABNOB(JOBS,KSET)
        IPOSM  = MAPOMM(IABNOB)
        ICURPO = MOBPNT(IABNOB)
        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        ICDTYP = IBITS(ICMOCH, NCDTBP, NCDTOC)
        IRLN   = INTREA(ROBSAR(ICURPO+NCMRLN))
!*
!           2.2   ASSIGN THE MODEL OROGRAPHY TO THE REPORT HEADER

        ROBSAR(ICURPO+NCMMOR) = ECOROG(IABNOB)/RG
!*
!           2.3   CHECK FOR STATION ALTITUDE IN SYNOP/TEMP/PILOT REPORTS

        ZSTALT = ROBSAR(ICURPO+NCMALT)
        IF(ZSTALT.EQ.RMDI) THEN
          IF(IOBTYP.EQ.NSYNOP .OR.
     &       IOBTYP.EQ.NTEMP  .OR.
     &       IOBTYP.EQ.NPILOT     ) THEN
            IF ( IOBTYP.EQ.NSYNOP .AND. LMFSCRE(NSYNOP) .AND.
     &           ( ICDTYP.EQ.NSHSCD .OR. ICDTYP.EQ.NATSHS )   ) THEN
!             no rejection
            ELSE
              CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,  '  REJECT')
              CALL CHREVE(ROBSAR(ICURPO+1),IRLN,NR1EVENT(13))
            ENDIF
          ENDIF
        ENDIF
!*
!           2.4   CHECK FOR NUMBER OF BODY ENTRIES (IF EMPTY REPORT)

        INLV = INTREA(ROBSAR(ICURPO+NCMNLV))
        IF(INLV.EQ.0) THEN
          CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,  '  REJECT')
          CALL CHREVE(ROBSAR(ICURPO+1),IRLN,NR1EVENT( 1))
          CYCLE OBS_LOOP
        ENDIF
!*
!     ------------------------------------------------------------------

!        3.       LOOP OVER THE REPORT, DATUM BY DATUM
!                 ------------------------------------

!*          3.1   START THE LOOP

        IHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
        IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
        IPOS = ICURPO + IHLN

        DATUM_LOOP: DO JNLV = 1, INLV
          ILEV = IPOS+(JNLV-1)*IBLN
!*
!           3.2   CHECK THAT THERE IS A VERTICAL COORDINATE

          ZCMPPP = ROBSAR(ILEV+NCMPPP)
          IF(ZCMPPP.EQ.RMDI) THEN
            CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,JNLV,  '  REJECT')
            CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,JNLV,ND1EVENT( 1))
          ENDIF
!*
!           3.3   CHECK THAT THERE IS AN OBSERVED VARIABLE

          ZCMVAR = ROBSAR(ILEV+NCMVAR)
          IF(ZCMVAR.EQ.RMDI) THEN
            CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,JNLV,  '  REJECT')
            CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,JNLV,ND1EVENT( 2))
          ENDIF
!*
!           3.4   CHECK THAT THERE IS A FIRST GUESS DEPARTURE

          ZCMOMF = ROBSAR(ILEV+NCMOMF)
          IF(ZCMOMF.EQ.RMDI) THEN
            CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,JNLV,  '  REJECT')
            CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,JNLV,ND1EVENT( 3))
          ENDIF
!*
!           3.5   CHECK THAT THERE IS AN OBSERVATION ERROR

          ZCMOER = ROBSAR(ILEV+NCMOER)
          IF(ZCMOER.EQ.RMDI) THEN
            CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,JNLV,  '  REJECT')
            CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,JNLV,ND1EVENT(12))
          ENDIF
!*
!           3.6   CHECK THAT THERE IS A FINAL OBSERVATION ERROR

          ZCMFOE = ROBSAR(ILEV+NCMFOE)
          IF(ZCMFOE.EQ.RMDI) THEN
            CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,JNLV,  '  REJECT')
            CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,JNLV,ND1EVENT(12))
          ENDIF
!*
!           3.7   CHECK REPORTING PRACTICE FOR SYNOP/TEMP/PILOT

          IF(IOBTYP.EQ.NSYNOP .OR. IOBTYP.EQ.NTEMP .OR.
     &       IOBTYP.EQ.NPILOT) THEN
            CALL REPRA(ICURPO,ILEV,IPOSM)
          ENDIF
!*
!           3.8   INCREASE OBS.ERROR FOR SYNOP GEOPOTENTIALS

          IVAR = INTREA(ROBSAR(ILEV+NCMVNM))
          IF(IOBTYP.EQ.NSYNOP .AND. .NOT.LSRERUN .AND.
     &       (IVAR.EQ.NVNUMB( 3) .OR. IVAR.EQ.NVNUMB(47))) THEN
            CALL ADDOER(ICURPO,ILEV,IPOSM)
          ENDIF
!*
!     ------------------------------------------------------------------

!        4.       CLOSE THE LOOP OVER ...
!                 -----------------------
!*
!           4.1   ... THE REPORT

        ENDDO DATUM_LOOP
!*
!           4.2   ... THE SET OF OBSERVATIONS

      ENDDO OBS_LOOP
!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PRECH
