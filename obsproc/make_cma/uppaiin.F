      SUBROUTINE UPPAIIN(KN,
     &                   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   KFLPOS,KSBPOS,KLIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE UPPAIIN - PROCESS INPUT UPPER AIR OBS.

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT UPPER AIR OBS.

!**   INTERFACE
!     ---------

!        CALL UPPAIIN(KN,
!                     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
!                     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
!                     KFLPOS,KSBPOS,KLIM,
!                     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
!                     LDMESAGE,LDTAKEN,
!                     PREPORT,KREPORT,KREPLEN,KREPSQN,
!                     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
!                     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
!                                                       KBODYETL )
!     WHERE:
!            KN      = BUFR REPORT NO.
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR SUB-TYPE
!            KBOTSQNO= BUFR OBS. TYPE SQ. NO.
!            KBCDSQNO= BUFR SUB-TYPE SQ. NO.
!            KCOBTYP = CMA OBS. TYPE
!            KCCDTYP = CMA CODE TYPE
!            KCOTSQNO= CMA OBS. TYPE SQ. NO.
!            KCCDSQNO= CMA CODE TYPE SQ. NO.
!            KFLPOS  = BUFR FLAG POSITIONS
!            KSBPOS  = BUFR SUBSTITUTION VALUES POSITIONS
!            KLIM    = REPORT'S LENGTH
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  = EXPANDED CHARACTER VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            LDMESAGE= OUTPUT MESSAGE SWITCH
!            LDTAKEN = BUFR REPORT TAKEN (CMA REPORT CREATED) SWITCH
!            PREPORT = CMA REPORT
!            KREPORT = CMA REPORT
!            KREPLEN = CMA REPORT LENGTH
!            KREPSQN = CMA REPORT SEQUENCE NO.
!            PHEADER = CMA REPORT HEADER
!            KHEADER = CMA REPORT HEADER
!            KHEADERL= CMA HEADER LENGTH
!            KHEADFL = CMA HEADER FIXED PART LENGTH
!            KHEADOL = CMA HEADER OPTIONAL PART LENGTH
!            PBODYE  = CMA REPORT BODY ENTRY
!            KBODYE  = CMA REPORT BODY ENTRY
!            KBODYEL = CMA BODY ENTRY LENGTH
!            KBODYEFL= CMA BODY ENTRY FIXED PART LENGTH
!            KBODYERL= CMA BODY ENTRY RUN DEPAENDENT PART LENGTH
!            KBODYETL= CMA BODY ENTRY TYPE DEPAENDENT PART LENGTH

!        UPPAIIN IS CALLED BY SUBROUTINE OBSCREEN

!     METHOD
!     ------

!        BRANCH OFF TO A REQUIRED OBS. TYPE PROCESSING.


!     EXTERNALS
!     ---------

!        LANTEIN  - PROCESS LAND TEMP OBS.
!        SHPTEIN  - PROCESS SHIP TEMP OBS.
!        DROTEIN  - PROCESS DROP TEMP OBS.
!        MOBTEIN  - PROCESS MOBILE TEMP OBS.
!        LANPIIN  - PROCESS LAND PILOT OBS.
!        SHPPIIN  - PROCESS SHIP PILOT OBS.
!        WINPRIN  - PROCESS WIND PROF. OBS.

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
      USE COMBUFR  , ONLY : NPELEM
      USE YOMBOCTP , ONLY : NBUSSTPI ,NBUSSTPS ,NBUSSTWP ,NBUSSTTS ,
     &            NBUSSTTD ,NBUSSTTM ,NBUSSTTE

#include "implic.h"
      CHARACTER*(*)
     & CDNAMES(NPELEM     )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM     )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (KDIM1,KDIM2)


!-----------------------------------------------------------------------

      REAL
     & PVALUES(KDIM1,KDIM2)

     & ,PREPORT(NMXCRL     ) , PHEADER(NMXHEL     ) , PBODYE(NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NMXCRL     ) , KHEADER(NMXHEL     ) , KBODYE(NMXBEL)

     & ,KFLPOS (KDIM1,KDIM2) , KSBPOS (KDIM1,KDIM2)

!-----------------------------------------------------------------------

!*

!        0.             PRESET
!                       ------

!*
!-----------------------------------------------------------------------

!        1.             BRANCH OF FOR TEMPS/PILOTS
!                       --------------------------


!*          1.1         TEMPS

      IF(KBCDTYP.EQ.NBUSSTTE.OR.
     &   KBCDTYP.EQ.NBUSSTTS.OR.
     &   KBCDTYP.EQ.NBUSSTTD.OR.
     &   KBCDTYP.EQ.NBUSSTTM    )         THEN

!*          1.1.1       LAND TEMPS

        IF(KBCDTYP.EQ.NBUSSTTE)             THEN
          CALL LANTEIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.1.2       SHIP TEMPS

        ELSEIF(KBCDTYP.EQ.NBUSSTTS)             THEN
          CALL SHPTEIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.1.3       DROP TEMPS

        ELSEIF(KBCDTYP.EQ.NBUSSTTD)             THEN
          CALL DROTEIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.1.4       MOBILE TEMPS

        ELSEIF(KBCDTYP.EQ.NBUSSTTM)             THEN
          CALL MOBTEIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )
        ENDIF

!*          1.2         PILOTS

      ELSEIF(KBCDTYP.EQ.NBUSSTPI.OR.
     &        KBCDTYP.EQ.NBUSSTPS.OR.
     &        KBCDTYP.EQ.NBUSSTWP    )             THEN

!*          1.2.1       LAND PILOTS

        IF(KBCDTYP.EQ.NBUSSTPI)             THEN
          CALL LANPIIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.2.2       SHIP PILOTS

        ELSEIF(KBCDTYP.EQ.NBUSSTPS)        THEN
          CALL SHPPIIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.2.3       WIND PROFILERS

        ELSEIF(KBCDTYP.EQ.NBUSSTWP)        THEN
          CALL WINPRIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE UPPAIIN
