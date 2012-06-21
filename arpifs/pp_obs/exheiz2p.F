      SUBROUTINE EXHEIZ2P(CDACT,KDIM1,KDIM2,KOBS,KSET,KCOUNT
     &                   ,KPOS,PHEIGH)

!**** EXHEIZ2P - EXTRACT OBSERVATION LEVEL IF GIVEN IN HEIGHT

!     HEIKKI JARVINEN        ECMWF           15/8/95

!     PURPOSE
!     -------

!        EXHEIZ2P EXTRACTS OBSERVATION LEVEL IF GIVEN IN HEIGHT.  THAT
!     IS USED WHEN CHANGING THE VERTICAL COORDINATE FROM Z TO P.  THE
!     FIRST GUESS PRESSURE CORRESPONDING TO THE HEIGHT IS INSERTED TO
!     CMA (OVERWRITES THE HEIGHT).

!**   INTERFACE
!     ---------

!        CALL EXHEIZ2P(CDACT,KDIM1,KDIM2,KOBS,KSET,KCOUNT,KPOS,PHEIGH)
!     WHERE CDACT  : 'GET' - EXTRACT HEIGHT, 'PUT' - INSERT PRESSURE
!           KDIM1  : FIRST DIMENSION
!           KDIM2  : SECOND DIMENSION
!           KOBS   : A GIVEN OBSERVATION IN THE OBS. SET
!           KSET   : OBS. SET NUMBER
!           KCOUNT : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           KPOS   : POSITION OF THE OBS. PARAMETER
!           PHEIGH : VERTICAL COORDINATE
!                    - IF 'GET' PHEIGH IS HEIGHT   OF OBSERVATION
!                    - IF 'PUT' PHEIGH IS PRESSURE OF OBSERVATION

!**   METHOD
!     ------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVCO   ,NCMESQN  ,NCMPPP
      USE YOMOBSET , ONLY : MABNOB
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMLUN   , ONLY : NULERR
      USE YOMNMEV  , ONLY : ND1EVENT

      IMPLICIT LOGICAL(L)

      REAL    PHEIGH (KDIM1,KDIM2)
      INTEGER KPOS   (KDIM1,KDIM2) ,KCOUNT(KDIM1)
      CHARACTER*3 CDACT
!*
#include "fcobs.h"
!     ------------------------------------------------------------------

!           1.       EXTRACT PRESSURES
!                    -----------------

!*             1.0   GET REPORT INFORMATION

      IABNOB = MABNOB(KOBS,KSET)
      ICURPO = MOBPNT(IABNOB)
      IRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
      IHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
      IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))

!*             1.1   LOOP OVER THE REPORT

      REPORT_LOOP: DO J=ICURPO+IHLN,ICURPO+IRLN-1,IBLN

!*                1.1.1  Z-COORDINATE BUT NO PS OBSERVATION

        IVCO = INTREA(ROBSAR(J+NCMVCO))
        IVNM = INTREA(ROBSAR(J+NCMVNM))

!*                1.1.2  SET COUNTERS/POINTERS

        IF(IVCO.EQ.2 .AND. IVNM.NE.NVNUMB(47)) THEN
          KCOUNT(KOBS)=KCOUNT(KOBS)+1
          IF(KCOUNT(KOBS).GT.KDIM2)    THEN
            WRITE(NULERR,'('' *** ERROR IN EXHEIZ2P'')')
            WRITE(NULERR,'('' KSET  ='',I10,'' KOBS  ='',I10)')
     &                                 KSET,KOBS
            WRITE(NULERR,'('' KCOUNT='',I10,'' KDIM2='',I10)')
     &                        KCOUNT(KOBS),KDIM2
            CALL ABOR1('EXHEIZ2P: DIMENSION ERROR')
          ENDIF
          IF(CDACT.EQ.'GET') THEN
            KPOS  (KOBS,KCOUNT(KOBS)) = J
            PHEIGH(KOBS,KCOUNT(KOBS)) = ROBSAR(J+NCMPPP)
          ELSEIF(CDACT.EQ.'PUT') THEN
            ISQN = INTREA(ROBSAR(J+NCMESQN))
            ROBSAR(J+NCMVCO) = REAINT(1)
            ROBSAR(J+NCMPPP) = MAX(1.0,PHEIGH(KOBS,KCOUNT(KOBS)))
            CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(23))
          ENDIF
        ENDIF
      ENDDO REPORT_LOOP
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE EXHEIZ2P

