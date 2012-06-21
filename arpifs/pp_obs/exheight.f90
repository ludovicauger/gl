      SUBROUTINE EXHEIGHT(KDIM1,KDIM2,KOBS,KSET,KVNM,KCOUNT
     &                   ,KPOS,PHEIGH,POROG)

!**** EXHEIGHT - TO EXTRACT OBSERVED HEIGHT LEVELS

!     D. VASILJEVIC          ECMWF           93-05-19

!     PURPOSE
!     -------

!        EXHEIGHT EXTRACTS HEIGHT FOR A GIVEN OBSERVATION FOR A RE-
!     QUIRED OBSERVED PRESSURE.

!**   INTERFACE
!     ---------

!        CALL EXHEIGHT(KDIM1,KDIM2,KOBS,KSET,KVNM,KCOUNT,KPOS,PRESO)
!     WHERE KDIM1  : FIRST DIMENSION
!           KDIM2  : SECOND DIMENSION
!           KOBS   : A GIVEN OBSERVATION IN THE OBS. SET
!           KSET   : OBS. SET NUMBER
!           KVNM   : VARIABLE NUMBER
!           KCOUNT : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           KPOS   : POSITION OF THE OBS. PARAMETER
!           PHEIGH : OBSERVED HEIGHT
!           POROG  : MODEL OROGRAPHY

!**   METHOD
!     ------

!        A SEARCH TO A REPORT FOR A REQIRED OBS. PARAMETER.

!**   MODIFICATIONS
!     -------------

!     Heikki Jarvinen 95/09/15 - New CMA- file format
!                  Patrick Moll    96/08/28 - new cleaning of obs
!     Erik Andersson  97/02/19 - Pass dimensions as arguments

!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RG
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP
      USE YOMOBSET , ONLY : MABNOB
      USE YOMLUN   , ONLY : NULERR
      USE YOMOBS   , ONLY : LOBCLN

      IMPLICIT LOGICAL(L)
      REAL
     & PHEIGH (KDIM1,KDIM2)
      INTEGER
     & KPOS   (KDIM1,KDIM2),KCOUNT(KDIM1)
!*
#include "fcobs.h"
!     ------------------------------------------------------------------

!           1.    EXTRACT PRESSURES
!                 -----------------

!           1.0   HEIGHT LIMIT

      ZZZLIM = 200.*RG
      ZOROG  = POROG

!*          1.1   GET SOME INFORMATIONS

      IABNOB = MABNOB(KOBS,KSET)
      ICURPO = MOBPNT(IABNOB)
      IRLN   = INTREA(ROBSAR(ICURPO+NCMRLN))
      ICMHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
      IBODLN = INTREA(ROBSAR(ICURPO+NCMBLN))

!*          1.2   LOOP OVER THE REPORT

      BODY_LOOP: DO J=ICURPO+ICMHLN,ICURPO+IRLN-1,IBODLN

        IF(LOBCLN)THEN
          CALL FLGOBA(J,LLOK)
          IF(.NOT.LLOK) CYCLE BODY_LOOP
        ENDIF

        IVNM = INTREA(ROBSAR(J+NCMVNM))

        IF(IVNM.EQ.KVNM)          THEN

!*          1.2.0 CHECK OROGRAPHY MISMATCH

!        ZDIF   = ABS(ROBSAR(J+NCMPPP)-ZOROG)
!        IF(ZDIF.GT.ZZZLIM) CYCLE BODY_LOOP

!*          1.2.1 SET COUNTERS/POINTERS

          KCOUNT(KOBS)=KCOUNT(KOBS)+1
          IF(KCOUNT(KOBS).GT.KDIM2)    THEN
            WRITE(NULERR,'('' *** ERROR IN EXHEIGHT'')')
            WRITE(NULERR,'('' KSET  ='',I10,'' KOBS  ='',I10)') KSET,
     &       KOBS
            WRITE(NULERR,'('' KCOUNT='',I10,'' KDIM2='',I10)')
     &       KCOUNT(KOBS),KDIM2
            CALL ABOR1('EXHEIGHT: DIMENSION ERROR')
          ENDIF
          KPOS  (KOBS,KCOUNT(KOBS)) = J
          PHEIGH(KOBS,KCOUNT(KOBS)) = ROBSAR(J+NCMPPP)
        ENDIF
      ENDDO BODY_LOOP
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE EXHEIGHT
