      SUBROUTINE FIRST(KSET)

!**** SUBROUTINE FIRST - CONTROL FIRST GUESS CHECK DECISIONS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        CONTROL FIRST GUESS CHECK DECISIONS

!**   INTERFACE
!     ---------

!     ***CALL*FIRST(KSET)
!     WHERE KOBS = NUMBER OF THE OBSERVATION SET

!        FIRST IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!        FIRST GUESS CHECK IS PERFORMED DIFFERENTLY FOR WIND OBSERVATIONS
!     AND FOR ALL THE OTHER OBSERVED VARIABLES. OBSERVATION TYPES ARE
!     TREATED SOMEWHAT DIFFERENTLY INSIDE THE SUBROUTINES FGWND AND FGCHK.

!*    EXTERNALS
!     ---------

!        FGWND  - FIRST GUESS CHECK FOR U/V/U10/V10M
!        FGCHK  - FIRST GUESS CHECK FOR Z/PS/DZ/T/T2M/Q/RH/RH2M

!**   MODIFICATIONS
!     -------------
!     Erik Andersson 980612: BgQC for radiances

!     ------------------------------------------------------------------


      USE PARDIMO  , ONLY : JPNUMV
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMNLV
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMESQN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMSCC   , ONLY : LSCDPR

      IMPLICIT LOGICAL(L)


      INTEGER IVRBLS(JPNUMV)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INFORM

      IF(KSET.EQ.1)
     &WRITE(NULOUT,'('' *** FIRST GUESS CHECK '')')

!*          1.1   OBSERVATION TYPE

      IOBTYP  = MOD(MTYPOB(KSET),100)
      LLNOTFND = .FALSE.
      DO JV = 1, JPNUMV
        IVRBLS(JV) = 0
      ENDDO
!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER THE SET, REPORT BY REPORT
!                 -----------------------------------

      OBS_LOOP: DO JOBS = 1,MLNSET(KSET)

!*          2.1   FIND OUT OBSERVATION POINTER AND HEADER INFO

        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)
        ICMRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
        ICMHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
        IBODLN = INTREA(ROBSAR(ICURPO+NCMBLN))
        ICMNLV = INTREA(ROBSAR(ICURPO+NCMNLV))

!*          2.2   LOOP OVER THE REPORT

        DAT_LOOP: DO JNLV = 1, ICMNLV
          ILEV = ICURPO+ICMHLN+(JNLV-1)*IBODLN

!*          2.3   WHICH VARIABLE

          ICMVNM = INTREA(ROBSAR(ILEV+NCMVNM))
          ISQN   = INTREA(ROBSAR(ILEV+NCMESQN))
!*
!     ------------------------------------------------------------------

!        3.       F.G. CHECK FOR DIFFERENT VARIABLES
!                 ----------------------------------

!*          3.1   FIRST GUESS CHECK FOR U/V, U10M/V10M AND AMBIG U/V
!                 - BOTH COMPONENTS ARE CHECKED AT THE SAME TIME

          IF(ICMVNM.EQ.NVNUMB( 1) .OR. ICMVNM.EQ.NVNUMB(56) .OR.
     &       ICMVNM.EQ.NVNUMB(62)) THEN
            CALL FGWND(KSET,JOBS,ROBSAR(ICURPO+1),ICMRLN,ISQN)
          ELSEIF(ICMVNM.EQ.NVNUMB( 2) .OR. ICMVNM.EQ.NVNUMB(57) .OR.
     &            ICMVNM.EQ.NVNUMB(61)) THEN
            CONTINUE
!*
!           3.2   FIRST GUESS CHECK FOR Z/PS/DZ/T/T2M/Q/RH/RH2M/RAD

          ELSEIF(ICMVNM.EQ.NVNUMB( 3) .OR. ICMVNM.EQ.NVNUMB(47)  .OR.
     &            ICMVNM.EQ.NVNUMB( 4) .OR. ICMVNM.EQ.NVNUMB( 8) .OR.
     &            ICMVNM.EQ.NVNUMB(10) .OR. ICMVNM.EQ.NVNUMB(63) .OR.
     &            ICMVNM.EQ.NVNUMB( 5) .OR. ICMVNM.EQ.NVNUMB( 7) .OR.
     &            ICMVNM.EQ.NVNUMB(50)) THEN
            CALL FGCHK(ROBSAR(ICURPO+1),ICMRLN,ISQN)
!*
!           3.3   VARIABLE MISSING FROM FIRST GUESS CHECK

          ELSE
            DO JV = 1, JPNUMV
              IF(NVNUMB(JV).EQ.ICMVNM) THEN
                IVRBLS(JV) = 1
                LLNOTFND = .TRUE.
              ENDIF
            ENDDO
          ENDIF
!*
!     ------------------------------------------------------------------

!        4.       CLOSE THE LOOP ...
!                 ------------------

!*          4.1   ... OVER THE REPORT

        ENDDO DAT_LOOP

!*          4.2   ... OVER THE CMA

      ENDDO OBS_LOOP

!*          4.3   PRINT LIST OF VARIABLES MISSING FROM F.G. CHECK

      IF(LSCDPR .AND. LLNOTFND) THEN
        WRITE(*,*) ' IN FIRST: NO FIRST GUESS CHECK FOR VARIABLES: '
        DO JV = 1, JPNUMV
          IF(IVRBLS(JV).NE.0) WRITE(*,*) '           - ', NVNUMB(JV)
        ENDDO
      ENDIF
!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------
      RETURN
      END SUBROUTINE FIRST
