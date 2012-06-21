      SUBROUTINE DATESFD(PCENTRE,PAPLIC,
     &                   PCMAREP,KCMAREP,LDNWBITM,
     &                   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &                   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &                   LDPSVAR,LDPSPRE,KPPOS)

!**** SUBROUTINE DATESFD - CONSTRUCT BUFR FOR 3D/4D VAR ANAL. DATUM Q/C,
!                          FLAGS, STATUS, EVENTS AND DIFFERENCES

!        D. VASILJEVIC   ECMWF     01/2/93

!     PURPOSE
!     -------

!        CONSTRUCT BUFR DESCRIPTORS AND VALUES FOR 3D/4D VAR ANAL.
!     DATUM QUALITY CONTROL FLAGS, STATUS, EVENTS AND DIFFERENCES
!     THROUGH ITRERATIONS

!**   INTERFACE
!     ---------

!        CALL DATESFD(PCENTRE,PAPLIC,
!                     PCMAREP,KCMAREP,
!                     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
!                     KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
!                     LDPSVAR,LDPSPRE,KPPOS)

!     WHERE:
!           PCENTRE         = ORIGINATING CENTRE  
!           PAPLIC          = GENERAL APPLICATION
!           PCMAREP         = CMA REPORT
!           KCMAREP         = CMA REPORT
!           LDNWBITM        = NEW BIT MAP SWITCH
!           KTDLSTO(KTDLEN) = ARRAY OF BUFR DESCRIPTORS
!           KTDPOS          = CURRENT POSITION IN KTDLSTO
!           PVALO(KVLEN)    = ARRAY OF BUFR VALUES
!           KVPOS           = CURRENT POSITION IN PVALO
!           KAPOS(KAVAR)    = ARRAY OF POINTERS TO COF/CMA VARIABLES
!           LDDELAY         = .TRUE. IF BUFR DESCRIPTORS INCLUDE A
!                             DELAYED DESCRIPTOR REPLICATION FACTOR,
!                             INSTEAD OF AN EXPLICIT NUMBER OF FIELDS
!           KDATA(KDLEN)    = ARRAY OF DELAYED DATA DESCRIPTOR FACTORS
!                             (NEEDED BY BUFR ENCODING SOFTWARE)
!           KDPOS           = CURRENT POSITION IN KDATA
!           LDPSVAR         = .TRUE. IF Ps A GENUINE ANALYSIS VARIABLE
!           LDPSPRE         = .TRUE. IF Ps PRESENT
!           KPPOS           = POSITION OF PRESSURE BODY

!        DATESFD IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE BUFR DESCRIPTORS AND VALUES FOR THE 3D/4D VAR ANAL.
!     QUALITY CONTROL, DATUM EVENTS AND DIFFERENCES THROUGH ITERATIONS
!     ARE ADDED TO ARRAYS KTDLSTO AND PVALO RESPECTIVELY, AND THE
!     ARRAY POSITION POINTERS ARE UPDATED.


!     EXTERNALS
!     ---------

!        DATUMEST- DATUM ERROR STATISTICS
!        DATFLAGS- DATUM FLAGS (OLD STYLE)
!        DATUMFLG- DATUM FLAGS (NEW STYLE)
!        DATEVST - DATUM EVENTS, STATUS (OLD STYLE)
!        DATUMEVS- DATUM EVENTS (NEW STYLE)
!        DATUMSTA- DATUM STATUS (NEW STYLE)
!        QCCON12 - QC CONSTANTS 1 AND 2
!        FGNSDEV - FIRST GUESS DEPARTURES
!        INCNSDEV- INCREMENTAL DEPARTURES
!        STDNSDEV- STANDARD DEPARTURES

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMFDBAC , ONLY : LFBDFLAG ,LFBDFGFL ,LFBDANFL ,LFBDBLFL ,
     &            LFBDDEFL ,LFBDFIFL ,LFBDEVST ,LFBDEVE1 ,LFBDBLEV ,
     &            LFBDEVE2 ,LFBDSTAT ,LFBDQCCO ,LFBDDEPT ,LFBDFGDE ,
     &            LFBDANDE ,LFBDUIDE ,LFBDUHDE ,LFBDULID ,LFBDULFD ,
     &            LFBDSIDE ,LFBDFIDE ,LNEWSFES ,LFBDERRS ,LFBDFIER ,
     &            LFBDOBER ,LFBDPEER ,LFBDREER ,LFBDFGER
      USE YOMGLP   , ONLY : LINCREM
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PVALO  (KVLEN )

     & ,PCMAREP(NMXCRL)

!-----------------------------------------------------------------------

      INTEGER
     & KTDLSTO(KTDLEN)   ,   KAPOS(KAVAR)   ,   KDATA(KDLEN)

     & ,KCMAREP(NMXCRL)

!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.             INITIALISE PROCESSING
!                       ---------------------


!*          1.1         NEW BIT MAP SWITCH

      LLNWBITM = .TRUE.
!*
!-----------------------------------------------------------------------

!        2.             3D/4D VAR ANAL. QUALITY CONTROL FLAGS
!                       -------------------------------------

      IF(LFBDFLAG)        THEN

!*          2.0         PRESET APPLICATION

        IF(PAPLIC.EQ.61)      THEN
          ZAPLFGFL = 62.
          ZAPLANFL = 63.
          ZAPLFLG  = 62.
        ELSE
          ZAPLFGFL = 66.
          ZAPLANFL = 67.
          ZAPLFLG  = 66.
        ENDIF

!*          2.1         OLD STYLE FLAG/EVENT/STATUS FEEDBACK

        IF(.NOT.LNEWSFES)   THEN

!*          2.1.1       CROSS-CHECK SWITCHES

          IF(.NOT.LFBDFGFL.AND.
     &     .NOT.LFBDANFL     )          THEN
            WRITE(NOUT,'(''0ERROR IN DATESFD'')')
            WRITE(NOUT,'('' FEEDBACK OF DATUM FLAGS ASKED FOR'')')
            WRITE(NOUT,'('' BUT FEEDBACK FOR FG AND AN FLAGS'',
     &       '' SWITCHED OFF'')')
            CALL ENDRUN
          ENDIF

!*          2.1.2       ANALYSIS FLAGS

          CALL DATFLAGS(PCENTRE,PAPLIC,ZAPLFGFL,ZAPLANFL,LLNWBITM,
     &     PCMAREP,KCMAREP,
     &     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &     KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &     LDPSVAR,LDPSPRE,KPPOS)

!*          2.2         NEW STYLE FLAG/EVENT/STATUS FEEDBACK

        ELSE

!*          2.2.1       CROSS-CHECK SWITCHES

          IF(.NOT.LFBDFGFL.AND.
     &     .NOT.LFBDBLFL.AND.
     &     .NOT.LFBDDEFL.AND.
     &     .NOT.LFBDFIFL.AND.
     &     .NOT.LFBDANFL     )          THEN
            WRITE(NOUT,'(''0ERROR IN DATESFD'')')
            WRITE(NOUT,'('' FEEDBACK OF DATUM FLAGS ASKED'')')
            WRITE(NOUT,'('' BUT FEEDBACK FOR FG, AN, BL, DE'',
     &       '' AND FI FLAGS SWITCHED OFF'')')
            CALL ENDRUN
          ENDIF

!*          2.2.2       FLAGS

          CALL DATUMFLG(PCENTRE,PAPLIC,ZAPLFLG,LLNWBITM,
     &     PCMAREP,KCMAREP,
     &     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &     KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &     LDPSVAR,LDPSPRE,KPPOS)
        ENDIF

!*          2.3         SET NEW BIT MAP SWITCH TO FALSE

        LLNWBITM = .FALSE.
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             3D/4D VAR ANAL. EVENTS/STATUS
!                       -----------------------------


      IF(LFBDEVST)        THEN

!*          3.0         PRESET APPLICATION

        IF(PAPLIC.EQ.61)      THEN
          ZAPLEVE1 = 63.
          ZAPLEVE2 = 63.
          ZAPLBLEV = 63.
          ZAPLSTAT = 63.
        ELSE
          ZAPLEVE1 = 67.
          ZAPLEVE2 = 67.
          ZAPLBLEV = 67.
          ZAPLSTAT = 67.
        ENDIF

!*          3.1         OLD STYLE FLAG/EVENT/STATUS FEEDBACK

        IF(.NOT.LNEWSFES)   THEN

!*          3.1.1       CROSS-CHECK SWITCHES

          IF(.NOT.LFBDEVE1.AND.
     &     .NOT.LFBDEVE2.AND.
     &     .NOT.LFBDSTAT     )         THEN
            WRITE(NOUT,'(''0ERROR IN DATESFD'')')
            WRITE(NOUT,'('' FEEDBACK OF DATUM EVENTS/STATUS'',
     &       '' ASKED FOR'')')
            WRITE(NOUT,'('' BUT FEEDBACK FOR EVENTS 1/2'',
     &       '' AND STATUS SWITCHED OFF'')')
            CALL ENDRUN
          ENDIF

!*          3.1.2       DATUM EVENTS, STATUS

          CALL DATEVST(PCENTRE,
     &     PAPLIC,ZAPLEVE1,ZAPLEVE2,ZAPLSTAT,LLNWBITM,
     &     PCMAREP,KCMAREP,
     &     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &     KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &     LDPSVAR,LDPSPRE,KPPOS)

!*          3.2         NEW STYLE FLAG/EVENT/STATUS FEEDBACK

        ELSE

!*          3.2.1       CROSS-CHECK SWITCHES

          IF(.NOT.LFBDEVE1.AND.
     &     .NOT.LFBDBLEV.AND.
     &     .NOT.LFBDEVE2.AND.
     &     .NOT.LFBDSTAT     )         THEN
            WRITE(NOUT,'(''0ERROR IN DATESFD'')')
            WRITE(NOUT,'('' FEEDBACK OF DATUM EVENTS/STATUS'',
     &       '' ASKED FOR'')')
            WRITE(NOUT,'('' BUT FEEDBACK FOR EVENTS 1/2/BL'',
     &       '' AND STATUS SWITCHED OFF'')')
            CALL ENDRUN
          ENDIF

!*          3.2.2       DATUM EVENTS:
!                       1. ENENTS (1)
!                       2. BLACK LIST EVENTS
!                       3. EVENTS (2)

          CALL DATUMEVS(PCENTRE,
     &     PAPLIC,ZAPLEVE1,ZAPLEVE2,ZAPLBLEV,LLNWBITM,
     &     PCMAREP,KCMAREP,
     &     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &     KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &     LDPSVAR,LDPSPRE,KPPOS)

!*          3.2.3       DATUM STATUS

          CALL DATUMSTA(PCENTRE,
     &     PAPLIC,ZAPLSTAT,LLNWBITM,
     &     PCMAREP,KCMAREP,
     &     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &     KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &     LDPSVAR,LDPSPRE,KPPOS)
        ENDIF

!*          3.3         SET NEW BIT MAP SWITCH TO FALSE

        LLNWBITM = .FALSE.
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.             3D/4D VAR ANAL. QUALITY CONTROL CONSTANTS
!                       -----------------------------------------

      IF(LFBDQCCO)        THEN

!*          4.0         PRESET APPLICATION

        IF(PAPLIC.EQ.61)      THEN
          ZAPLQCCO = 62.
        ELSE
          ZAPLQCCO = 66.
        ENDIF

!*          4.1         QC CONSTANTS 1 AND 2 FEEDBACK

        CALL QCCON12(PCENTRE,PAPLIC,ZAPLQCCO,LLNWBITM,
     &   PCMAREP,KCMAREP,
     &   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &   LDPSVAR,LDPSPRE,KPPOS)

!*          4.2         SET NEW BIT MAP SWITCH TO FALSE

        LLNWBITM = .FALSE.
      ENDIF
!*
!-----------------------------------------------------------------------

!        5.             3D/4D VAR ANAL. ERROR STATISTICS
!                       --------------------------------

      IF(LFBDERRS)        THEN

!*          5.0         PRESET APPLICATION

        ZAPLFIER = 35.
        ZAPLOBER = 33.
        ZAPLPEER = 34.
        ZAPLREER = 36.
        ZAPLFGER = 32.

!*          5.1         DATUM ERROR STATISTICS


!*          5.1.1       CROSS-CHECK SWITCHES

        IF(.NOT.LFBDFIER.AND.
     &   .NOT.LFBDOBER.AND.
     &   .NOT.LFBDPEER.AND.
     &   .NOT.LFBDREER.AND.
     &   .NOT.LFBDFGER     )          THEN
          WRITE(NOUT,'(''0ERROR IN DATESFD'')')
          WRITE(NOUT,'('' FEEDBACK OF DATUM ERROR STATISTICS'',
     &     '' ASKED, '')')
          WRITE(NOUT,'('' BUT FEEDBACK FOR FINAL, OBS.,'',
     &     '' PERS., REPR. AND FG ERRORS'',
     &     '' SWITCHED OFF'')')
          CALL ENDRUN
        ENDIF

!*          5.1.2       STATISTICS

        CALL DATUMEST(PCENTRE ,PAPLIC  ,
     &   ZAPLFIER,ZAPLOBER,ZAPLPEER,ZAPLREER,ZAPLFGER,
     &   LLNWBITM,
     &   PCMAREP ,KCMAREP ,
     &   KTDLSTO ,KTDLEN  ,KTDPOS  ,PVALO   ,KVLEN,KVPOS,
     &   KAPOS   ,KAVAR   ,LDDELAY ,KDATA   ,KDLEN,KDPOS,
     &   LDPSVAR ,LDPSPRE ,KPPOS                         )

!*          5.2         SET NEW BIT MAP SWITCH TO FALSE

        LLNWBITM = .FALSE.
      ENDIF
!*
!-----------------------------------------------------------------------

!        6.             DIFFERENCE STATISTICS
!                       ---------------------


!*          6.1         ALL DIFFERENCES

      IF(LFBDDEPT)        THEN

!*          6.1.0       CROSS-CHECK

        IF(.NOT.LFBDFGDE.AND.
     &   .NOT.LFBDANDE     )          THEN
          WRITE(NOUT,'(''0ERROR IN DATESFD'')')
          WRITE(NOUT,'('' FEEDBACK OF DATUM DEP. ASKED FOR'')')
          WRITE(NOUT,'('' BUT FEEDBACK FOR FG AND AN DEP.'',
     &     '' SWITCHED OFF'')')
          CALL ENDRUN
        ENDIF

!*          6.2         FG DEPARTURE

        IF(LFBDFGDE)     THEN

!*          6.2.1       APPLICATION

          IF(PAPLIC.EQ.61)    THEN
            ZAPLDEPT = 32.
          ELSE
            ZAPLDEPT = 32.
          ENDIF

!*          6.2.2       DEPARTURE FEEDBACK

          CALL FGNSDEV(PCENTRE,PAPLIC,ZAPLDEPT,LLNWBITM,
     &     PCMAREP,KCMAREP,
     &     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &     KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &     LDPSVAR,LDPSPRE,KPPOS)
        ENDIF  

!*          6.3         OTHER DEPARTURE

        IF(LFBDANDE)        THEN

!*          6.3.1       CROSS CHECK

          IF(.NOT.LFBDUIDE.AND.
     &     .NOT.LFBDUHDE.AND.
     &     .NOT.LFBDULID.AND.
     &     .NOT.LFBDULFD.AND.
     &     .NOT.LFBDFIDE.AND.
     &     .NOT.LFBDSIDE    )      THEN
            WRITE(NOUT,'(''0ERROR IN DATESFD'')')
            WRITE(NOUT,'('' FEEDBACK OF DATUM DIFFERENCES'',
     &       '' ASKED FOR,'')')
            WRITE(NOUT,'('' BUT ALL SWITCHES ARE OFF'')')
            CALL ENDRUN
          ENDIF

!*          6.3.2       APPLICATION

          IF(PAPLIC.EQ.61)    THEN
            ZAPLDEPT = 33.
          ELSE
            ZAPLDEPT = 33.
          ENDIF

!*          6.3.3       INCREMENTAL RUN

          IF(LINCREM)     THEN
            CALL INCNSDEV(PCENTRE,PAPLIC,ZAPLDEPT,LLNWBITM,
     &       PCMAREP,KCMAREP,
     &       KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &       KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &       LDPSVAR,LDPSPRE,KPPOS)

!*          6.3.4       STANDARD RUN

          ELSE
            CALL STDNSDEV(PCENTRE,PAPLIC,ZAPLDEPT,LLNWBITM,
     &       PCMAREP,KCMAREP,
     &       KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &       KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &       LDPSVAR,LDPSPRE,KPPOS)
          ENDIF
        ENDIF

!*          6.4         SET NEW BIT MAP SWITCH TO FALSE

        LLNWBITM = .FALSE.
      ENDIF
!*
!-----------------------------------------------------------------------

!        7.             REASSIGN BIT MAP SWITCH
!                       -----------------------

    
      LDNWBITM = LLNWBITM
!*
!-----------------------------------------------------------------------

!        8.             RETURN
!                       ------

      RETURN
      END SUBROUTINE DATESFD
