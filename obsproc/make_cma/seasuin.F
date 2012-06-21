      SUBROUTINE SEASUIN(KN,
     &                   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   KFLPOS,KSBPOS,KLIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE SEASUIN - PROCESS INPUT SEA SURFACE OBS.

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT SEA SURFACE OBS.

!**   INTERFACE
!     ---------

!        CALL SEASUIN(KN,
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

!        SEASUIN IS CALLED BY SUBROUTINE OBSCREEN

!     METHOD
!     ------

!        THE CMA SHIP/DRIBU RECORD IS BUILT UP FROM THE EXPANDED BUFR
!     ARRAYS.

!     EXTERNALS
!     ---------

!        DRIBUIN  - PROCSESS DRIBUS
!        SHIPSIN  - PROCSESS SHIPS
!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPELEM
      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMBOCTP , ONLY : NBSSSTD1 ,NBSSSTD2 ,NBSSSTD3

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

#include "stmfun.h"
!*

!        0.             PRESET
!                       ------

!*
!-----------------------------------------------------------------------

!        1.             BRANCH OF FOR DRIBUS/SHIPS
!                       --------------------------


!*          1.1         DRIBUS

      IF(KBCDTYP.EQ.NBSSSTD1.OR.
     &   KBCDTYP.EQ.NBSSSTD2.OR.
     &   KBCDTYP.EQ.NBSSSTD3    )         THEN
        CALL DRIBUIN(KN,
     &   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &   KFLPOS,KSBPOS,KLIM,
     &   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &   LDMESAGE,LDTAKEN,
     &   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &   KBODYETL )

!*          1.2         SHIPS

      ELSE
        CALL SHIPSIN(KN,
     &   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &   KFLPOS,KSBPOS,KLIM,
     &   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &   LDMESAGE,LDTAKEN,
     &   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &   KBODYETL )
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SEASUIN
