      SUBROUTINE FLGTST

!**** SUBROUTINE FLGTST - TRANSFORM DATUM/REPORT FLAG INFORMATION TO STATUS

!          HEIKKI JARVINEN   ECMWF          15/NOV/1995

!*    PURPOSE
!     -------

!        IN THE IFS OBSERVATION SCREENING, THE DATUM/REPORT FLAGS ARE
!     SET IN VARIOUS CHECKS, LIKE PRE-CHECK, BLACKLISTING AND FIRST GUESS
!     CHECKS. DATUM/REPORT STATUS WORD IS LEFT UNTOUCHED IN THOSE ROUTINES.
!     AFTER THESE CHECKS AND BEFORE ANY REDUNDANCY CHECKS ARE PERFORMED,
!     ALL THE FLAG INFORMATION, TOGETHER WITH THE RDB-FLAGS (REPORT
!     DATA BASE), IS USED TO MODIFY THE DATUM/REPORT STATUS WORD. FLGTST
!     WILL, IN OTHER WORDS, TRANSFORM DATUM/REPORT FLAG INFORMATION TO
!     A STATUS.

!**   INTERFACE
!     ---------

!     ***CALL FLGTST

!        FLGTST IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!        CRACK THE FLAG WORDS AND MAKE DECISIONS ABOUT THE DATUM/REPORT
!     STATUS.

!*    EXTERNALS
!     ---------

!        RDBFLR - GET THE (MAXIMUM) RDB-FLAG FOR REPORT
!        CHRSTA - CHANGE REPORT STATUS
!        CHREVE - CHANGE (ADD) REPORT EVENT
!        RDBFLD - GET THE (MAXIMUM) RDB-FLAG FOR DATUM
!        FLGDMX - GET THE MAXIMUM DATUM FLAG
!        FLGDCO - PERFORM COMBINED FLAGGING
!        CHDSTA - CHANGE DATUM STATUS
!        CHDEVE - CHANGE (ADD) DATUM EVENT
!        GENADA - GET THE NUMBER OF ACTIVE DATA IN THE REPORT

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,
     &                      NCMBRL   ,NCMOTP   ,NCMOCH   ,NCMNLV   ,
     &                      NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMESQN  ,NCMRBLN  ,
     &                      NCMTELID ,NCMPILID ,NTLIDBP  ,NTCPABP  ,
     &                      NTCPAOC  ,NTAPABP  ,NTAPAOC  ,NPLIDBP  ,
     &                      NPCPABP  ,NPCPAOC  ,NPAPABP  ,NPAPAOC
      USE YOMOBSET , ONLY : MLNSET   ,MABNOB   ,NSETOT
      USE YOMCOCTP , ONLY : NTEMP    ,NPILOT
      USE YOMALIM  , ONLY : NFLLIM
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNMEV  , ONLY : NR1EVENT ,ND1EVENT

      IMPLICIT LOGICAL(L)


      INTEGER IFLAGS(5)

#include "fcobs.h"

!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!     ------------------------------------------------------------------

!        2.       START THE MAIN LOOPS
!                 --------------------

!*          2.1   LOOP OVER THE SETS

      SET_LOOP: DO JSET = 1, NSETOT

!*          2.2   LOOP OVER ALL THE OBSERVATIONS

        OBS_LOOP: DO JOBS = 1, MLNSET(JSET)

!*          2.3   FIND OUT OBSERVATION POINTER, ETC.

          IABNOB = MABNOB(JOBS,JSET)
          ICURPO = MOBPNT(IABNOB)
          IOBTYP = INTREA(ROBSAR(ICURPO+NCMOTP))
          ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
          ICDTYP = IBITS(ICMOCH, NCDTBP, NCDTOC)
          IRLN   = INTREA(ROBSAR(ICURPO+NCMRLN))

!     ------------------------------------------------------------------

!        3.       REPORT FLAGS
!                 ------------

!*          3.1   GET THE RDB-FLAGS FOR REPORT

          CALL RDBFLR(ICURPO,IRDBMXR,IFRLAT,IFRLON,IFRDAT,IFRTIM,IFRALT)

!*             3.1.1   RDB-FLAG LIMIT FOR LATITUDE IS TWO

          IF(IFRLAT.GE.NFLLIM(2)) THEN
            CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,'  REJECT')
            CALL CHREVE(ROBSAR(ICURPO+1),IRLN,NR1EVENT(4))
          ENDIF

!*             3.1.2   RDB-FLAG LIMIT FOR LONGITUDE IS TWO

          IF(IFRLON.GE.NFLLIM(2)) THEN
            CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,'  REJECT')
            CALL CHREVE(ROBSAR(ICURPO+1),IRLN,NR1EVENT(4))
          ENDIF

!*             3.1.3   RDB-FLAG LIMIT FOR DATE IS TWO

          IF(IFRDAT.GE.NFLLIM(2)) THEN
            CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,'  REJECT')
            CALL CHREVE(ROBSAR(ICURPO+1),IRLN,NR1EVENT(4))
          ENDIF

!*             3.1.4   RDB-FLAG LIMIT FOR TIME IS TWO

          IF(IFRTIM.GE.NFLLIM(2)) THEN
            CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,'  REJECT')
            CALL CHREVE(ROBSAR(ICURPO+1),IRLN,NR1EVENT(4))
          ENDIF

!*             3.1.5   RDB-FLAG FOR ALTITUDE IS NOT CONSIDERED


!*          3.2   NUMBER OF BODY ENTRIES (IF EMPTY REPORT)

          INLV = INTREA(ROBSAR(ICURPO+NCMNLV))
          IF(INLV.EQ.0) THEN
            CYCLE OBS_LOOP
          ENDIF
!*
!     ------------------------------------------------------------------

!        4.       DATUM FLAGS
!                 -----------

!*          4.1   START THE LOOP OVER ALL THE DATA

          IHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
          IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
          IBFL = INTREA(ROBSAR(ICURPO+NCMBFL))
          IBRL = INTREA(ROBSAR(ICURPO+NCMBRL))
          DAT_LOOP: DO JNLV = 1, INLV
            IPOS = ICURPO + IHLN + (JNLV-1)*IBLN
            IVNM = INTREA(ROBSAR(IPOS+NCMVNM))
            ISQN = INTREA(ROBSAR(IPOS+NCMESQN))
            IAPART = 0
            ICPART = 0
!*
!           4.2   GET THE (MAXIMUM) RDB-FLAG FOR DATUM

            CALL RDBFLD(IPOS,IRDBMXD,IFDPRE,IFDVAR)
!*
!           4.3   GET THE MAXIMUM DATUM FLAG

            CALL FLGDMX(ROBSAR(ICURPO+1),IRLN,ISQN,IDFLMX,IFLAGS)
!*
!           4.4   PERFORM COMBINED FLAGGING (T TO RH/Q)

            CALL FLGDCO(ICURPO,IPOS,ISQN,IRDBMXD,IDFLMX,IFLAGS)
!*
!           4.5   GET THE TEMP/PILOT LEVEL IDENTIFIER (A/C PART)

            IF(IOBTYP.EQ.NTEMP) THEN
              ILEVID = INTREA(ROBSAR(IPOS+IBFL+IBRL+NCMTELID))
              IAPART = IBITS(ILEVID,NTLIDBP+NTAPABP,NTAPAOC)
              ICPART = IBITS(ILEVID,NTLIDBP+NTCPABP,NTCPAOC)
            ELSEIF(IOBTYP.EQ.NPILOT) THEN
              ILEVID = INTREA(ROBSAR(IPOS+IBFL+IBRL+NCMPILID))
              IAPART = IBITS(ILEVID,NPLIDBP+NPAPABP,NPAPAOC)
              ICPART = IBITS(ILEVID,NPLIDBP+NPCPABP,NPCPAOC)
            ENDIF

!           4.6   GET DATUM STATUS FROM RDB-FLAG INFORMATION

!*             4.6.1   MAX RDB-FLAG 3 :: ALL DATA REJECTED

            IF(IRDBMXD.EQ.NFLLIM(3)) THEN
              CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
              CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(4))

!*             4.6.2   MAX RDB-FLAG 2 :: ALL NON-STD-LEVEL DATA REJECTED

            ELSEIF(IRDBMXD.EQ.NFLLIM(2)) THEN
              IF(IAPART.EQ.0 .AND. ICPART.EQ.0) THEN
                CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
                CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(4))
              ENDIF
            ENDIF

!*             4.6.3   RDB PRESSURE FLAG 1,2 OR 3 :: SELECTED DATA REJECTED

            IF(IFDPRE.GE.NFLLIM(1)) THEN
              IF(IVNM.NE.NVNUMB(12) .AND. 
     &         IVNM.NE.NVNUMB(25) .AND.
     &         IVNM.NE.NVNUMB(46)      ) THEN
                CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
                CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(4))
              ENDIF
            ENDIF
!*
!           4.7   GET DATUM STATUS FROM DATUM FLAG INFORMATION
!                 - CONSIDER FIRST GUESS AND DEPARTURE FLAGS ONLY

!              4.7.1   DATUM FLAG 3 :: ALL DATA REJECTED

            IF(IFLAGS(2).EQ.NFLLIM(3) .OR. IFLAGS(3).EQ.NFLLIM(3)) THEN
              CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
!*
!              4.7.2   DATUM FLAG 2 :: ALL NON-STANDARD-LEVEL DATA REJECTED

            ELSEIF(IFLAGS(2).EQ.NFLLIM(2) .OR.
     &       IFLAGS(3).EQ.NFLLIM(2)    ) THEN
              IF(IAPART.EQ.0 .AND. ICPART.EQ.0) THEN
                CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
              ENDIF
            ENDIF
!*
!     ------------------------------------------------------------------

!        5.       CLOSE THE LOOP OVER ...
!                 -----------------------
!*
!           4.1   ... THE REPORT

          ENDDO DAT_LOOP

!*          4.2   CHECK WHETHER ANY ACTIVE DATA IS LEFT

          CALL GENADA(ROBSAR(ICURPO+1),IRLN,INACD)
          IF(INACD.EQ.0) THEN
            CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,  '  REJECT')
            CALL CHREVE(ROBSAR(ICURPO+1),IRLN,NR1EVENT( 2))
          ENDIF
!*
!           4.3   ... THE OBSERVATIONS IN JSET

        ENDDO OBS_LOOP
!*
!           4.4   ... THE SETS

      ENDDO SET_LOOP
!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------

      RETURN
      END SUBROUTINE FLGTST

