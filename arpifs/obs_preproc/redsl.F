      SUBROUTINE REDSL

!**** SUBROUTINE REDSL - REMOVE REDUNDANT SURFACE LEVELS FROM TEMP/PILOT

!          HEIKKI JARVINEN   ECMWF          15/JUN/1996

!*    PURPOSE
!     -------

!        SEARCH FOR REDUNDANT (OR DUPLICATED) SURFACE LEVELS THAT MAY APPEAR
!     APPEAR IN MULTILEVEL REPORTS (TEMP/PILOT). JUST DO IT FOR THE LOCAL CMA
!     WITHIN THE SAME PROCESSOR.

!**   INTERFACE
!     ---------

!        *CALL*REDSL*

!        REDSL IS CALLED BY SUBROUTINE MISCE

!*    METHOD
!     ------

!        LOOP OVER ALL THE SETS, AND IF IT CONTAINS TEMP/PILOT REPORTS THEN
!     LOOP OVER THE REPORT AND SEARCH FO RDEDUNDANT SURFACE LEVELS. REJECT ALL
!     BUT THE FIRST ENCOUNTERED.

!*    EXTERNALS
!     ---------

!        GEDSTA - GET DATUM STATUS
!        CHDSTA - CHANGE DATUM STATUS
!        CHDEVE - CHANGE DATUM EVENT

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMNLV   ,
     &            NCMSID   ,NCMTLA   ,NCMTLO
      USE YOMCMBDY , ONLY : NCMVNM
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB   ,NSETOT
      USE YOMCOCTP , ONLY : NTEMP    ,NPILOT
      USE YOMANCS  , ONLY : RDEGREES
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMSCC   , ONLY : LSCDPR
      USE YOMNMEV  , ONLY : ND1EVENT

      IMPLICIT LOGICAL(L)


      CHARACTER (LEN=8) CLSTID
      CHARACTER (LEN=5) CLOBTYP
      INTEGER IDSTA(4)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------
!*
!           1.0   INFORM

      WRITE(NULOUT,'('' *** REMOVE REDUNDANT SURFACE LEVELS '')')
!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER TEMP/PILOT SETS
!                 -------------------------
!*
!           2.0   LOOP OVER ALL THE SETS

      SET_LOOP: DO JSET = 1, NSETOT

        IOBTYP = MOD(MTYPOB(JSET),100)
        IF(IOBTYP.NE.NTEMP .AND. IOBTYP.NE.NPILOT) CYCLE SET_LOOP
!*
!           2.1   LOOP OVER ALL THE OBSERVATIONS

        OBS_LOOP: DO JOBS = 1, MLNSET(JSET)

!*          2.2   FIND OUT OBSERVATION POINTER AND HEADER LENGTH

          IABNOB = MABNOB(JOBS,JSET)
          ICURPO = MOBPNT(IABNOB)
          IRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
          IHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
          IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
          INLV = INTREA(ROBSAR(ICURPO+NCMNLV))

!*          2.3   INITIALIZE THE LOGICAL VARIABLES

          LLRH2M = .FALSE.
          LLT2M  = .FALSE.
          LLTD2M = .FALSE.
          LLU10M = .FALSE.
          LLV10M = .FALSE.
!*
!           2.4   LOOP OVER THE REPORT

          DAT_LOOP: DO JLEV = 1, INLV
            ILEV = ICURPO+IHLN+(JLEV-1)*IBLN
            IVNM = INTREA(ROBSAR(ILEV+NCMVNM))
!*
!           2.5   CHECK FOR DATUM STATUS (PAS/REJ/BLA)

            CALL GEDSTA(ROBSAR(ICURPO+1),IRLN,JLEV,ICOUNT,IDSTA)
            IF(IDSTA(2).EQ.1 .OR. IDSTA(3).EQ.1 .OR. IDSTA(4).EQ.1) THEN
              CYCLE DAT_LOOP
            ENDIF
!*
!           2.6   CHECK FOR VARIABLE NAMES

            LLREJECT = .FALSE.
            IF(IVNM.EQ.NVNUMB( 7)) THEN
              IF(LLRH2M) LLREJECT = .TRUE.
              LLRH2M = .TRUE.
            ELSEIF(IVNM.EQ.NVNUMB(10)) THEN
              IF(LLT2M) LLREJECT = .TRUE.
              LLT2M = .TRUE.
            ELSEIF(IVNM.EQ.NVNUMB(11)) THEN
              IF(LLTD2M) LLREJECT = .TRUE.
              LLTD2M = .TRUE.
            ELSEIF(IVNM.EQ.NVNUMB(56)) THEN
              IF(LLU10M) LLREJECT = .TRUE.
              LLU10M = .TRUE.
            ELSEIF(IVNM.EQ.NVNUMB(57)) THEN
              IF(LLV10M) LLREJECT = .TRUE.
              LLV10M = .TRUE.
            ENDIF
!*
!           2.7   REJECT IF NECESSARY

            IF(LLREJECT) THEN
              CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,JLEV,  '  REJECT')
              CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,JLEV,ND1EVENT(19))
            ENDIF
!*
!           2.8   PRINT WHILE TESTING

            IF(LSCDPR .AND. LLREJECT) THEN
              ZLAT = ROBSAR(ICURPO+NCMTLA)
              ZLON = ROBSAR(ICURPO+NCMTLO)
              CALL RTOC(ROBSAR(ICURPO+NCMSID),CLSTID,8)
              IF(IOBTYP.EQ.NTEMP ) CLOBTYP = '    TEMP'
              IF(IOBTYP.EQ.NPILOT) CLOBTYP = '   PILOT'
              WRITE(NULOUT,'('' REDUNDANT SFC-LEVEL IN '',A5,'' 
     &         STATION '',
     &         A8,'' AT '',2(F8.2,1X),'' FOR VARIABLE '',I4)')
     &         CLOBTYP,CLSTID,ZLAT*RDEGREES,ZLON*RDEGREES,IVNM
              LLREJECT = .FALSE.
            ENDIF

!*
!           2.9   CLOSE THE LOOP OVER ...

!                    ... THE CURRENT REPORT

          ENDDO DAT_LOOP

!                    ... THE OBSERVATIONS

        ENDDO OBS_LOOP

!                    ... THE SETS

      ENDDO SET_LOOP
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE REDSL
