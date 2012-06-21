      SUBROUTINE SCAQC

!**** SUBROUTINE SCAQC - GLOBAL SCATTEROMETER QUALITY CONTROL

!          HEIKKI JARVINEN   ECMWF          15/SEP/1997

!*    PURPOSE
!     -------

!        CHECK THE "AVERAGE DISTANCE TO THE CONE" FOR THE SCATTEROMETER
!     DATA.

!*    INTERFACE
!     ---------

!     ***CALL SCAQC

!        SCAQC IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : LMESSP
      USE YOMMUL   , ONLY : N
      USE YOMMVO   , ONLY : GSCTS
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMHLN   ,NCMBLN   ,
     &            NCMNLV   ,NCMSCCNO ,NCMSCPFL
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMRBLN  ,NCMSCIRF
      USE YOMNMEV  , ONLY : NR1EVENT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB   ,NSETOT
      USE YOMCOCTP , ONLY : NSCATT
      USE YOMANCS  , ONLY : RMDI
      USE YOMTHLIM , ONLY : RSCATLI  ,RSCAFAC  ,NSCADIS  ,NSCAMIN  ,
     &            RSCADIS

      IMPLICIT LOGICAL(L)

      INTEGER IRSTA(4)
      REAL RGLNUM(NSCADIS), RGLDIS(NSCADIS)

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

      WRITE(NULOUT,'('' *** PERFORM GLOBAL SCATT QUALITY CONTROL '')')
!*
!           0.2   INITIALIZE

      RGLNUM(:) = 0
      RGLDIS(:) = 0

!     ------------------------------------------------------------------

!*       1.       CALCULATE THE DISTANCE LOCALLY
!                 ------------------------------
!*
!           1.1   LOOP OVER THE SETS

      SET_LOOP1: DO JSET = 1, NSETOT
!*
!           1.2   SELECT THE OBSERVATION TYPE

        IOBTYP = MOD(MTYPOB(JSET),100)
        IF(IOBTYP.NE.NSCATT) CYCLE SET_LOOP1
!*
!           1.3   LOOP OVER THE OBSERVATIONS

        OBS_LOOP1: DO JOBS = 1, MLNSET(JSET)

!*          1.4   FIND OUT OBSERVATION POINTER

          IABNOB = MABNOB(JOBS,JSET)
          ICURPO = MOBPNT(IABNOB)
          ICMRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
          ICELLN = INTREA(ROBSAR(ICURPO+NCMFHL+NCMSCCNO))
          IPRFLG = INTREA(ROBSAR(ICURPO+NCMFHL+NCMSCPFL))
          IPOSM  = MAPOMM(IABNOB)
          ZTS    = GSCTS (IPOSM)

!*          1.5   SELECT THE REPORT

          CALL GERSTA(ROBSAR(ICURPO+1),ICMRLN,INSTA,IRSTA)
          IF(IRSTA(2).EQ.1.OR.IRSTA(3).EQ.1.OR.IRSTA(4).EQ.1)THEN
            CYCLE OBS_LOOP1
          ENDIF
          IF(ZTS.LT.RSCATLI)CYCLE OBS_LOOP1

!*          1.6   PICK UP THE FIRST RESIDUAL 

          ZDISTF=RMDI
          ICMHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
          ICMBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
          ICMNLV = INTREA(ROBSAR(ICURPO+NCMNLV))
          REP_LOOP1: DO J = 1, ICMNLV
            ILEV = ICURPO+ICMHLN+(J-1)*ICMBLN
            IVNM = INTREA(ROBSAR(ILEV+NCMVNM))
            ZDISTF = ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMSCIRF)
            IF(ZDISTF.NE.RMDI)EXIT REP_LOOP1
          ENDDO REP_LOOP1

!*          1.7   ADD THE DISTANCE

          IF(ZDISTF.EQ.RMDI) CYCLE OBS_LOOP1
          ZDISTF = SQRT(ZDISTF)
          RGLNUM(ICELLN) = RGLNUM(ICELLN) + 1.
          RGLDIS(ICELLN) = RGLDIS(ICELLN) + ZDISTF

!*          1.8   CLOSE THE LOOP OVER CURRENT SET

        ENDDO OBS_LOOP1

!*          1.9   CLOSE THE LOOP OVER THE SETS

      ENDDO SET_LOOP1
!*
!     ------------------------------------------------------------------

!        2.       SUM GLOBALLY AND CHECK
!                 ----------------------

!*          2.1   SUM GLOBALLY

      IF(LMESSP) THEN
        CALL GLOBAL('SUM',NULOUT,RGLNUM,SIZE(RGLNUM),-1)
        CALL GLOBAL('SUM',NULOUT,RGLDIS,SIZE(RGLDIS),-1)
      ENDIF

!*          2.2   INFORM AND TEST THE AVERAGE DISTANCE

      LLREJ = .FALSE.
      ZSUM  = 0.
      WRITE(NULOUT,'('' *** GLOBAL SCATT QUALITY CONTROL         '')')
      WRITE(NULOUT,
     &  '(''     CELL NO.  N.OBS.  AV.DIST.  MAX.DIST. QC.LIMIT '')')
      DO J = 1, NSCADIS
      IF(MOD(J-3,4).EQ.0)THEN 
        ZAVD = 0.
        IF(RGLNUM(J).GT.0) ZAVD = RGLDIS(J)/RGLNUM(J)
        ZLIM = RSCAFAC*RSCADIS(J)
        ZSUM = ZSUM + RGLNUM(J)
        IF(ZAVD.GT.ZLIM .AND. RGLNUM(J).GT.NSCAMIN) THEN
          LLREJ = .TRUE.
        ENDIF
        IF(LLREJ) THEN
          WRITE(NULOUT,'(4X,I8,1X,I7,2X,2(F8.2,3X),L2)')
     &          J,INT(RGLNUM(J)),ZAVD,ZLIM,LLREJ
        ELSE
          WRITE(NULOUT,'(4X,I8,1X,I7,2X,2(F8.2,2X))')
     &          J,INT(RGLNUM(J)),ZAVD,ZLIM
        ENDIF
      ENDIF
      ENDDO
      WRITE(NULOUT,'(''     TOTAL OF '',I10,
     &               '' SCATT REPORTS USED IN THE Q.C. '')') INT(ZSUM)
!*
!           2.3   IF DISTANCE IS EXCESSIVE, THEN REJECT ALL SCATT DATA

      IF(.NOT.LLREJ) THEN
        WRITE(NULOUT,'(''     SCATT DATA PASSED THE GLOBAL CHECK '')')
        GOTO 3
      ELSE
        WRITE(NULOUT,'(''     SCATT DATA FAILED THE GLOBAL CHECK '')')
      ENDIF
!*
!           2.4   LOOP OVER THE SETS

      SET_LOOP2: DO JSET = 1, NSETOT
!*
!           2.5   SELECT THE OBSERVATION TYPE

        IOBTYP = MOD(MTYPOB(JSET),100)
        IF(IOBTYP.NE.NSCATT) CYCLE SET_LOOP2
!*
!           2.6   LOOP OVER THE OBSERVATIONS

        OBS_LOOP2: DO JOBS = 1, MLNSET(JSET)

!*          2.7   FIND OUT OBSERVATION POINTER AND REJECT

          IABNOB = MABNOB(JOBS,JSET)
          ICURPO = MOBPNT(IABNOB)
          ICMRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
          CALL CHRSTA(ROBSAR(ICURPO+1),ICMRLN,'  REJECT')
          CALL CHREVE(ROBSAR(ICURPO+1),ICMRLN,NR1EVENT(16))

!*          2.8   CLOSE THE LOOP OVER CURRENT SET

        ENDDO OBS_LOOP2

!*          2.9   CLOSE THE LOOP OVER THE SETS

      ENDDO SET_LOOP2
!*
!     ------------------------------------------------------------------

!        3.      RETURN
!                ------
 3    CONTINUE
      RETURN
      END SUBROUTINE SCAQC
