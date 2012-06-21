      SUBROUTINE SATSOIN(KN,
     &                   KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &                   KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &                   KFLPOS,KSBPOS,KLIM,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   LDMESAGE,LDTAKEN,
     &                   PREPORT,KREPORT,KREPLEN,KREPSQN,
     &                   PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &                   PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &                                                     KBODYETL )

!**** SUBROUTINE SATSOIN - PROCESS INPUT SATELLITE OBS.

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PROCESS INPUT SATELLITE OBS.

!**   INTERFACE
!     ---------

!        CALL SATSOIN(KN,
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

!        SATSOIN IS CALLED BY SUBROUTINE OBSCREEN

!     METHOD
!     ------

!        BRANCH OFF TO A REQUIRED TYPE PROCESSING.


!     EXTERNALS
!     ---------

!        HIRTOIN  - PROCSESS HIGH RESOLUTIN TOVS
!        PWCTSIN  - SATEM/TOVS PWCs
!        LLTTSIN  - SATEM/TOVS LOW LEVEL TEMPERATURES
!        HLTTSIN  - SATEM/TOVS HIGH LEVEL TEMPERATURES
!        MERTSIN  - MERGED SATEM/TOVS

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXBEL   ,NMXHEL   ,NMXCRL
      USE COMBUFR  , ONLY : NPELEM
      USE YOMBOCTP , ONLY : NBSSTHT1 ,NBSSTHT2 ,NBSSTHT3 ,NBSSTSLT ,
     &            NBSSTSPW ,NBSSTSHT ,NBSSTSME ,NBSSTTLT ,NBSSTTPW ,
     &            NBSSTTHT ,NBSSTTME
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC

#include "implic.h"

!-----------------------------------------------------------------------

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

!        1.             BRANCH OF FOR HIGH RES. TOVS/SATEMS
!                       -----------------------------------


!*          1.1         HIGH RESOLUTION TOVS

      IF(KBCDTYP.EQ.NBSSTHT1.OR.
     &   KBCDTYP.EQ.NBSSTHT2.OR.
     &   KBCDTYP.EQ.NBSSTHT3.OR.
     &   KBCDTYP.EQ.NBSSTTLT.OR.
     &   KBCDTYP.EQ.NBSSTTPW.OR.
     &   KBCDTYP.EQ.NBSSTTHT.OR.
     &   KBCDTYP.EQ.NBSSTTME    )         THEN

!*          1.1.1       RADINACES

        IF(KBCDTYP.EQ.NBSSTHT1.OR.
     &   KBCDTYP.EQ.NBSSTHT2.OR.
     &   KBCDTYP.EQ.NBSSTHT3    )         THEN
          CALL HIRTOIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.1.2       LOW LEVEL TEMPERATURES

        ELSEIF(KBCDTYP.EQ.NBSSTTLT)        THEN
          CALL LLTTSIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.1.3       PWC

        ELSEIF(KBCDTYP.EQ.NBSSTTPW)        THEN
          CALL PWCTSIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.1.4       HIGH LEVEL TEMPERATURES

        ELSEIF(KBCDTYP.EQ.NBSSTTHT)        THEN
          CALL HLTTSIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.1.5       MERGED

        ELSEIF(KBCDTYP.EQ.NBSSTTME)        THEN
          CALL MERTSIN(KN,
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

!*          1.2         SATEMS

      ELSEIF(KBCDTYP.EQ.NBSSTSLT.OR.
     &        KBCDTYP.EQ.NBSSTSPW.OR.
     &        KBCDTYP.EQ.NBSSTSHT.OR.
     &        KBCDTYP.EQ.NBSSTSME    )    THEN

!*          1.2.2       LOW LEVEL TEMPERATURES

        IF(KBCDTYP.EQ.NBSSTSLT)             THEN
          CALL LLTTSIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.2.3       PWC

        ELSEIF(KBCDTYP.EQ.NBSSTSPW)        THEN
          CALL PWCTSIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.2.4       HIGH LEVEL TEMPERATURES

        ELSEIF(KBCDTYP.EQ.NBSSTSHT)        THEN
          CALL HLTTSIN(KN,
     &     KBOBTYP,KBCDTYP,KBOTSQNO,KBCDSQNO,
     &     KCOBTYP,KCCDTYP,KCOBSQNO,KCCDSQNO,
     &     KFLPOS,KSBPOS,KLIM,
     &     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &     LDMESAGE,LDTAKEN,
     &     PREPORT,KREPORT,KREPLEN,KREPSQN,
     &     PHEADER,KHEADER,KHEADERL,KHEADFL ,KHEADOL ,
     &     PBODYE ,KBODYE ,KBODYEL ,KBODYEFL,KBODYERL,
     &     KBODYETL )

!*          1.2.5       MERGED

        ELSEIF(KBCDTYP.EQ.NBSSTSME)        THEN
          CALL MERTSIN(KN,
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
      END SUBROUTINE SATSOIN
