      SUBROUTINE DATUMEVS(PCENTRE,
     &                    PAPLIC,PAPLEVE1,PAPLEVE2,PAPLBLEV,LDNWBITM,
     &                    PCMAREP,KCMAREP,
     &                    KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &                    KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &                    LDPSVAR,LDPSPRE,KPPOS)

!**** SUBROUTINE DATUMEVS - CONSTRUCT BUFR FOR 3D/4D VAR ANAL. DATUM
!                           EVENTS

!        D. VASILJEVIC   ECMWF     01/2/93

!     PURPOSE
!     -------

!        CONSTRUCT BUFR DESCRIPTORS AND VALUES FOR 3D/4D VAR ANAL.
!     DATUM EVENTS.

!**   INTERFACE
!     ---------

!        CALL DATUMEVS(PCENTRE,
!                      PAPLIC,PAPLEVE1,PAPLEVE2,PAPLBLEV,LDNWBITM,
!                      PCMAREP,KCMAREP,
!                      KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
!                      KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
!                      LDPSVAR,LDPSPRE,KPPOS)

!     WHERE:
!           PCENTRE  = ORIGINATING CENTRE
!           PAPLIC   = GENEARAL APPLICATION
!           PAPLEVE1 = DATUM EVENTS 1 APPLICATION
!           PAPLEVE2 = DATUM EVENTS 2 APPLICATION
!           PAPLBLEV = DATUM BLACK LIST EVENTS APPLICATION
!           PCMAREP  = CMA REPORT
!           KCMAREP  = CMA REPORT
!           KTDLSTO  = ARRAY OF BUFR DESCRIPTORS
!           KTDLEN   = LEN. OF KTDLSTO
!           KTDPOS   = CURRENT POSITION IN KTDLSTO
!           PVALO    = ARRAY OF BUFR VALUES
!           PVALO    = LEN. OF PVALO
!           KVPOS    = CURRENT POSITION IN PVALO
!           KAPOS    = ARRAY OF POINTERS TO CMA VARIABLES
!           KAVAR    = LEN. OF KAPOS
!           LDDELAY  = .TRUE. IF BUFR DESCRIPTORS INCLUDE A
!                      DELAYED DESCRIPTOR REPLICACTION FACTOR,
!                      INSTEAD OF AN EXPLICIT NUMBER OF FIELDS
!           KDATA    = ARRAY OF DELAYED DATA DECRIPTOR FACTORS
!                      (NEEDED BY BUFR ENCODING SOFTWARE)
!           KDLEN    = LEN. OF KDATA
!           KDPOS    = CURRENT POSITION IN KDATA
!           LDPSVAR  = .TRUE. IF Ps A GENUINE ANALASIS VARIABLE
!           KPPOS    = POSITION OF PRESSURE BODY

!        DATUMEVS IS CALLED BY SUBROUTINE DATESFD

!     METHOD
!     ------

!        THE BUFR DESCRIPTORS AND VALUES FOR THE 3D/4D VAR ANAL.
!     DATUM EVENTS ARE ADDED TO ARRAYS KTDLSTO AND PVALO RESPECTIVELY,
!     AND THE ARRAY POSITION POINTERS ARE UPDATED.

!        BUFR ANALYSIS DATUM STATUS LOOK LIKE:

!        EVENTS 1 (TBALE 033236):
!        ------------------------
!        BIT  
!             1- 3 - NOT DEFINED YET
!                4 - VARIATIONAL QC PERFORMED
!                5 - DATUM REJECTED DUE TO REJECTED REPORT
!                6 - COMBINED FLAGGING
!                7 - DATUM REJECTED THROUGH THE NAMELIST
!                8 - VERTICAL COORDINATE CHANGED FROM Z TO P
!                9 - VERTICAL CONSISTENCY CHECK
!               10 - LEVEL SELECTION
!               11 - MULTI LEVEL CHECK
!               12 - TOO MANY SURFACE DATA/LEVELS
!               13 - DUPLICATED DATUM/LEVEL
!               14 - NOT AN ANALYSIS VARIABLE
!               15 - REPORT OVER SEA
!               16 - REPORT OVER LAND
!               17 - REDUNDANT LEVEL
!               18 - REDUNDANT DATUM
!               19 - TOO BIG OBSERVATION ERROR
!               20 - TOO BIG DEPARTURE IN ASSIMILATION
!               21 - TOO BIG FIRST GUESS DEPARTURE
!               22 - REFERENCE LEVEL POSITION OUT OF RANGE
!               23 - VERTICAL POSITION OUT OF RANGE
!               24 - BAD REPORTING PRACTICE
!               25 - ACTIVATED BY WHITELIST
!               26 - ACTIVATED DUE TO RDB FLAG
!               27 - REJECTED DUE TO RDB FLAG
!               28 - MISSING FIRST GUESS VALUE
!               29 - MISSING OBSERVED VALUE
!               30 - MISSING VERTICAL COORDINATE

!        EVENTS 2:
!        ---------
!        SYNOP (TABLE 033237)
!        BIT  
!             1-30 - NOT DEFINED YET
!        AIREP (TABLE 033238)
!        BIT  
!             1-30 - NOT DEFINED YET
!        SATOB (TABLE 033239)
!        BIT  
!             1-30 - NOT DEFINED YET
!        DRIBU (TABLE 033240)
!        BIT  
!             1-30 - NOT DEFINED YET
!        TEMP  (TABLE 033243)
!        BIT  
!             1-29 - NOT DEFINED YET
!               30 - BIAS CORRECTED VALUE
!        PILOT (TABLE 033244)
!        BIT  
!             1-30 - NOT DEFINED YET
!        SATEM (TABLE 033245)
!        BIT  
!             1-26 - NOT DEFINED YET
!               27 - CHANNAL NOT USED IN ANALYSIS
!               28 - LAYER FORMED BY SUMMING UP
!               29 - LAYER FORMED BY THINNING UP
!               30 - NOT PREDEFINED LAYER
!        PAOB  (TABLE 033246)
!        BIT  
!             1-30 - NOT DEFINED YET
!        SCAT  (TABLE 033247)
!        BIT  
!             1-30 - NOT DEFINED YET
!        R.RAD (TABLE 033248)
!        BIT  
!             1-30 - NOT DEFINED YET

!        BLACKLIST EVENTS 1 (TABLE 033249):
!        ----------------------------------
!        BIT  
!             1-29 - NOT DEFINED YET
!               30 - PRESSURE BLACKLISTED

!        HERE BIT NUMBER REFERS TO BUFR TYPE BITS, IE BIT 1 IS
!     THE LEFTMOST BIT. ALL CMA DEFINITIONS HAVE BIT 0 AS THE
!     RIGHTMOST BIT.

!        IF LDDELAY=.TRUE., THE REPLICATION FACTORS 101jjj AND 101ggg
!     ARE REPLACED BY EXTENDED DELAYED DESCRIPTOR REPLICATION FACTORS.

!        IF KAPOS(J)=NMDX, THEN MISSING DATA INDICATORS SHOULD BE
!     SUPPLIED IN THE PVALO ARRAY. THIS CONSTRUCTION IS USED TO KEEP
!     REPORTS WHICH WILL BE COMPRESSED (EG TOVS) A CONSTANT LENGTH.

!     EXTERNALS
!     ---------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMCMHDR , ONLY : NCMOTP   ,NCMOCH   ,NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMDEV1  ,NCMDBLE  ,NCMRBLN  ,
     &            NCMDEV2
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,
     &            NRARAD
      USE YOMFDBAC , ONLY : LFBDEVE1 ,LFBDBLEV ,LFBDEVE2 ,LNBUFRTB ,
     &            LBITSHIF
      USE YOMNMEV  , ONLY : NMXDEV1  ,NMXDEV2  ,NMXDBLE
      USE YOMNUMC  , ONLY : NMDX     ,NBITS    ,RADIANS  ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDB     ,EPSMAC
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


!*          1.0         LOCAL BIT MAP SWITCH

      LLNWBITM = LDNWBITM

!*          1.1         COUNT HOW MANY ANALYSIS VARIABLES ARE IN CMA

      IDPR=0
      DO J=1,KAVAR
        IF(KAPOS(J).GT.0) IDPR = IDPR + 1
      ENDDO

!*          1.2         SPECIAL CASE IF PRESSURE IS AN ANALYSIS VAR.

      IF(LDPSVAR)                         THEN
        IF(LDPSPRE.AND.KPPOS.NE.0)          THEN
          IDPR  = IDPR  + 1
          IAVAR = KAVAR + 1
        ELSE
          IAVAR = KAVAR
        ENDIF
      ELSE
        IAVAR = KAVAR
      ENDIF

!*          1.3         OBS./CODE TYPE

      IOFF   = NCMFBL + NCMRBLN
      IOBTYP = KCMAREP(NCMOTP)
      ICDTYP = IBITS(KCMAREP(NCMOCH),NCDTBP,       NCDTOC )
      CALL CMOCTMAP('CODETOSQ',NOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)
!*
!-----------------------------------------------------------------------

!        2.             3D/4D VAR ANAL. DATUM EVENTS 1
!                       ------------------------------


      IF(.NOT.LFBDEVE1)                            GO TO 3

!*          2.1         QC

      KTDPOS          = KTDPOS + 1
      KTDLSTO(KTDPOS) = 222000
      KVPOS           = KVPOS  + 1
      PVALO  (KVPOS ) = RMDB

!*          2.2         BACKWARD REFERENCE BIT MAP

      KTDPOS          = KTDPOS + 1
      KVPOS           = KVPOS  + 1

!*          2.2.1       CANCEL IT

      IF(LLNWBITM)                             THEN
        KTDLSTO(KTDPOS) = 236000
        PVALO  (KVPOS ) = RMDB

!*          2.2.2       USE PREVIOUSLY DEFINED ONE

      ELSE
        KTDLSTO(KTDPOS) = 237000
        PVALO  (KVPOS ) = RMDB
      ENDIF

!*          2.3         DESCRIPTORS/VALUES FOR NEW BIT MAP CASE

      IF(LLNWBITM)                             THEN
        IF(.NOT.LDDELAY)                         THEN

!*          2.3.1       DESCRIPTORS FOR EXPLICIT REPLICATION FACTORS

          WRITE(CLDESC,'(''101'',I3.3)') IAVAR
          READ (CLDESC,'(I6.6)')         IAUXDES
          KTDLSTO(KTDPOS+ 1) = IAUXDES
          KTDLSTO(KTDPOS+ 2) = 031031
          KTDLSTO(KTDPOS+ 3) = 001031
          KTDLSTO(KTDPOS+ 4) = 001032
          WRITE(CLDESC,'(''101'',I3.3)') IDPR
          READ (CLDESC,'(I6.6)')         IAUXDPR
          KTDLSTO(KTDPOS+ 5) = IAUXDPR
          IF(LNBUFRTB)    THEN
            KTDLSTO(KTDPOS+ 6) = 033236
          ELSE
            KTDLSTO(KTDPOS+ 6) = 033202
          ENDIF
          KTDPOS             = KTDPOS + 6

!*          2.3.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          2.3.2.1     DATA PRESENT INDICATORS

          IF(LDPSVAR)                      THEN
            IF(LDPSPRE.AND.KPPOS.NE.0)       THEN
              KVPOS        = KVPOS + 1
              PVALO(KVPOS) = 0.
            ENDIF
          ENDIF
          DO JVAR=1,KAVAR
            IF(KAPOS(JVAR).EQ.0)             THEN
              PVALO(KVPOS+JVAR)=1.
            ELSE
              PVALO(KVPOS+JVAR)=0.
            ENDIF
          ENDDO
          KVPOS = KVPOS + KAVAR

!*          2.3.2.2     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          2.3.2.3     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLEVE1

!*          2.3.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 101000
          KTDLSTO(KTDPOS+ 2) = 031002
          KTDLSTO(KTDPOS+ 3) = 031031
          KTDLSTO(KTDPOS+ 4) = 001031
          KTDLSTO(KTDPOS+ 5) = 001032
          KTDLSTO(KTDPOS+ 6) = 101000
          KTDLSTO(KTDPOS+ 7) = 031002
          IF(LNBUFRTB)    THEN
            KTDLSTO(KTDPOS+ 8) = 033236
          ELSE
            KTDLSTO(KTDPOS+ 8) = 033202
          ENDIF
          KTDPOS             = KTDPOS + 8

!*          2.3.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          2.3.4.1     DELAYED REPLICATION FACTOR

          KVPOS             =  KVPOS+1
          PVALO(KVPOS)      =  IAVAR
          KDPOS             =  KDPOS+1
          KDATA(KDPOS)      =  IAVAR

!*          2.3.4.2     DATA PRESENT INDICATORS

          IF(LDPSVAR)                      THEN
            IF(LDPSPRE.AND.KPPOS.NE.0)       THEN
              KVPOS        = KVPOS + 1
              PVALO(KVPOS) = 0.
            ENDIF
          ENDIF
          DO JVAR=1,KAVAR
            IF(KAPOS(JVAR).EQ.0)             THEN
              PVALO(KVPOS+JVAR)=1.
            ELSE
              PVALO(KVPOS+JVAR)=0.
            ENDIF
          ENDDO
          KVPOS = KVPOS + KAVAR

!*          2.3.4.3     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          2.3.4.4     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLEVE1

!*          2.3.4.5     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF

!*          2.4         DESCRIPTORS/VALUES FOR PREV. DEFINED BIT MAP

      ELSE

!*          2.4.1       DESCRIPTORS FOR EXPLICIT REPLICATION FACTORS

        IF(.NOT.LDDELAY)                         THEN
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          WRITE(CLDESC,'(''101'',I3.3)') IDPR
          READ (CLDESC,'(I6.6)')         IAUXDPR
          KTDLSTO(KTDPOS+ 3) = IAUXDPR
          IF(LNBUFRTB)    THEN
            KTDLSTO(KTDPOS+ 4) = 033236
          ELSE  
            KTDLSTO(KTDPOS+ 4) = 033202
          ENDIF
          KTDPOS             = KTDPOS + 4

!*          2.4.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          2.4.2.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          2.4.2.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLEVE1

!*          2.4.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          KTDLSTO(KTDPOS+ 3) = 101000
          KTDLSTO(KTDPOS+ 4) = 031002
          IF(LNBUFRTB)    THEN
            KTDLSTO(KTDPOS+ 5) = 033236
          ELSE
            KTDLSTO(KTDPOS+ 5) = 033202
          ENDIF
          KTDPOS             = KTDPOS + 5

!*          2.4.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          2.4.4.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          2.4.4.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLEVE1

!*          2.4.4.3     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF
      ENDIF

!*          2.5         DATUM EVENTS (1)


!*          2.5.1       EVENTS IF PRESSURE AN ANALYSIS VARIABLE

      IF(LDPSVAR)                   THEN
        IF(LDPSPRE.AND.KPPOS.NE.0)    THEN
          IDAEV1P      = KPPOS + NCMDEV1
          IDATEV1I     = KCMAREP(IDAEV1P)
          IF(IDATEV1I.GT.NBITS (NMXDEV1)) THEN
            WRITE(NOUT,'(''0ERROR IN DATUMEVS'')')
            WRITE(NOUT,'('' DATUM EVENT 1 VALUES TOO BIG'')')
            CALL ENDRUN
          ENDIF
          IDATEV1O     = 0
          IF(LBITSHIF)   THEN
            IDATEV1O  = INSERT(IDATEV1O,IDATEV1I,1)
          ELSE  
            IDATEV1O  = IDATEV1I
          ENDIF
          KVPOS        = KVPOS + 1
          PVALO(KVPOS) = IDATEV1O
        ENDIF
      ENDIF

!*          2.5.2       EVENTS FOR NON PRESSURE ANALYSIS VARIABLE


!*          2.5.2.1     LOOP OVER NON-PRESSURE ANALYSIS VARIABLES

      DO JVAR=1,KAVAR

!*          2.5.2.2     VARIABLE NOT PRESENT

        IF(KAPOS(JVAR).EQ.NMDX) THEN
          PVALO(KVPOS+1)=RMDB
          KVPOS=KVPOS+1

!*          2.5.2.3     VARIABLE PRESENT

        ELSEIF(KAPOS(JVAR).NE.0) THEN
          IDAEV1P      = KAPOS(JVAR) + NCMDEV1
          IDATEV1I     = KCMAREP(IDAEV1P)
          IF(IDATEV1I.GT.NBITS (NMXDEV1)) THEN
            WRITE(NOUT,'(''0ERROR IN DATUMEVS'')')
            WRITE(NOUT,'('' DATUM EVENT 1 VALUES TOO BIG'')')
            CALL ENDRUN
          ENDIF
          IDATEV1O     = 0
          IF(LBITSHIF)   THEN
            IDATEV1O  = INSERT(IDATEV1O,IDATEV1I,1)
          ELSE
            IDATEV1O  = IDATEV1I
          ENDIF
          KVPOS        = KVPOS+1
          PVALO(KVPOS) = IDATEV1O
        ENDIF

!*          2.5.2.4     CLOSE THE LOOP

      ENDDO

!*          2.6         SET LOCAL BIT MAP SWITCH TO FALSE ANYWAY

      LLNWBITM = .FALSE.
!*
!-----------------------------------------------------------------------

!        3.             3D/4D VAR ANAL. BLACK LIST EVENTS
!                       ---------------------------------


 3    CONTINUE
      IF(.NOT.LFBDBLEV)                            GO TO 4

!*          3.1         QC

      KTDPOS          = KTDPOS + 1
      KTDLSTO(KTDPOS) = 222000
      KVPOS           = KVPOS  + 1
      PVALO  (KVPOS ) = RMDB

!*          3.2         BACKWARD REFERENCE BIT MAP

      KTDPOS          = KTDPOS + 1
      KVPOS           = KVPOS  + 1

!*          3.2.1       CANCEL IT

      IF(LLNWBITM)                             THEN
        KTDLSTO(KTDPOS) = 236000
        PVALO  (KVPOS ) = RMDB

!*          3.2.2       USE PREVIOUSLY DEFINED ONE

      ELSE
        KTDLSTO(KTDPOS) = 237000
        PVALO  (KVPOS ) = RMDB
      ENDIF

!*          3.3         DESCRIPTORS/VALUES FOR NEW BIT MAP CASE

      IF(LLNWBITM)                             THEN
        IF(.NOT.LDDELAY)                         THEN

!*          3.3.1       DESCRIPTORS FOR EXPLICIT REPLICATION FACTORS

          WRITE(CLDESC,'(''101'',I3.3)') IAVAR
          READ (CLDESC,'(I6.6)')         IAUXDES
          KTDLSTO(KTDPOS+ 1) = IAUXDES
          KTDLSTO(KTDPOS+ 2) = 031031
          KTDLSTO(KTDPOS+ 3) = 001031
          KTDLSTO(KTDPOS+ 4) = 001032
          WRITE(CLDESC,'(''101'',I3.3)') IDPR
          READ (CLDESC,'(I6.6)')         IAUXDPR
          KTDLSTO(KTDPOS+ 5) = IAUXDPR
          IF(LNBUFRTB)    THEN
            KTDLSTO(KTDPOS+ 6) = 033249
          ELSE
            KTDLSTO(KTDPOS+ 6) = 033202
          ENDIF
          KTDPOS             = KTDPOS + 6

!*          3.3.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          3.3.2.1     DATA PRESENT INDICATORS

          IF(LDPSVAR)                      THEN
            IF(LDPSPRE.AND.KPPOS.NE.0)       THEN
              KVPOS        = KVPOS + 1
              PVALO(KVPOS) = 0.
            ENDIF
          ENDIF
          DO JVAR=1,KAVAR
            IF(KAPOS(JVAR).EQ.0)             THEN
              PVALO(KVPOS+JVAR)=1.
            ELSE
              PVALO(KVPOS+JVAR)=0.
            ENDIF
          ENDDO
          KVPOS = KVPOS + KAVAR

!*          3.3.2.2     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          3.3.2.3     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLBLEV

!*          3.3.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 101000
          KTDLSTO(KTDPOS+ 2) = 031002
          KTDLSTO(KTDPOS+ 3) = 031031
          KTDLSTO(KTDPOS+ 4) = 001031
          KTDLSTO(KTDPOS+ 5) = 001032
          KTDLSTO(KTDPOS+ 6) = 101000
          KTDLSTO(KTDPOS+ 7) = 031002
          IF(LNBUFRTB)    THEN
            KTDLSTO(KTDPOS+ 8) = 033249
          ELSE
            KTDLSTO(KTDPOS+ 8) = 033202
          ENDIF
          KTDPOS             = KTDPOS + 8

!*          3.3.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          3.3.4.1     DELAYED REPLICATION FACTOR

          KVPOS             =  KVPOS+1
          PVALO(KVPOS)      =  IAVAR
          KDPOS             =  KDPOS+1
          KDATA(KDPOS)      =  IAVAR

!*          3.3.4.2     DATA PRESENT INDICATORS

          IF(LDPSVAR)                      THEN
            IF(LDPSPRE.AND.KPPOS.NE.0)       THEN
              KVPOS        = KVPOS + 1
              PVALO(KVPOS) = 0.
            ENDIF
          ENDIF
          DO JVAR=1,KAVAR
            IF(KAPOS(JVAR).EQ.0)             THEN
              PVALO(KVPOS+JVAR)=1.
            ELSE
              PVALO(KVPOS+JVAR)=0.
            ENDIF
          ENDDO
          KVPOS = KVPOS + KAVAR

!*          3.3.4.3     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          3.3.4.4     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLBLEV

!*          3.3.4.5     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF

!*          3.4         DESCRIPTORS/VALUES FOR PREV. DEFINED BIT MAP

      ELSE

!*          3.4.1       DESCRIPTORS FOR EXPLICIT REPLICATION FACTORS

        IF(.NOT.LDDELAY)                         THEN
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          WRITE(CLDESC,'(''101'',I3.3)') IDPR
          READ (CLDESC,'(I6.6)')         IAUXDPR
          KTDLSTO(KTDPOS+ 3) = IAUXDPR
          IF(LNBUFRTB)    THEN
            KTDLSTO(KTDPOS+ 4) = 033249
          ELSE
            KTDLSTO(KTDPOS+ 4) = 033202
          ENDIF
          KTDPOS             = KTDPOS + 4

!*          3.4.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          3.4.2.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          3.4.2.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLBLEV

!*          3.4.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          KTDLSTO(KTDPOS+ 3) = 101000
          KTDLSTO(KTDPOS+ 4) = 031002
          IF(LNBUFRTB)    THEN
            KTDLSTO(KTDPOS+ 5) = 033249
          ELSE
            KTDLSTO(KTDPOS+ 5) = 033202
          ENDIF
          KTDPOS             = KTDPOS + 5

!*          3.4.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          3.4.4.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          3.4.4.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLBLEV

!*          3.4.4.3     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF
      ENDIF

!*          3.5         DATUM BLACK LIST EVENTS


!*          3.5.1       EVENTS IF PRESSURE AN ANALYSIS VARIABLE

      IF(LDPSVAR)                   THEN
        IF(LDPSPRE.AND.KPPOS.NE.0)    THEN
          IDABLEP  = KPPOS + NCMDBLE
          IDATBLEI = KCMAREP(IDABLEP)
          IF(IDATBLEI.GT.NBITS (NMXDBLE)) THEN
            WRITE(NOUT,'(''0ERROR IN DATUMEVS'')')
            WRITE(NOUT,'('' DATUM BL EVENT VALUES TOO BIG'')')
            CALL ENDRUN
          ENDIF
          IDATBLEO = 0
          IF(LBITSHIF)   THEN
            IDATBLEO  = INSERT(IDATBLEO,IDATBLEI,1)
          ELSE
            IDATBLEO  = IDATBLEI
          ENDIF
          KVPOS        = KVPOS + 1
          PVALO(KVPOS) = IDATBLEO
        ENDIF
      ENDIF

!*          3.5.2       EVENTS FOR NON PRESSURE ANALYSIS VARIABLE


!*          3.5.2.1     LOOP OVER NON-PRESSURE ANALYSIS VARIABLES

      DO JVAR=1,KAVAR

!*          3.5.2.2     VARIABLE NOT PRESENT

        IF(KAPOS(JVAR).EQ.NMDX) THEN
          PVALO(KVPOS+1)=RMDB
          KVPOS=KVPOS+1

!*          3.5.2.3     VARIABLE PRESENT

        ELSEIF(KAPOS(JVAR).NE.0) THEN
          IDABLEP  = KAPOS(JVAR) + NCMDBLE
          IDATBLEI = KCMAREP(IDABLEP)
          IF(IDATBLEI.GT.NBITS (NMXDBLE)) THEN
            WRITE(NOUT,'(''0ERROR IN DATUMEVS'')')
            WRITE(NOUT,'('' DATUM BL EVENT VALUES TOO BIG'')')
            CALL ENDRUN
          ENDIF
          IDATBLEO = 0
          IF(LBITSHIF)   THEN
            IDATBLEO  = INSERT(IDATBLEO,IDATBLEI,1)
          ELSE
            IDATBLEO  = IDATBLEI
          ENDIF
          KVPOS        = KVPOS+1
          PVALO(KVPOS) = IDATBLEO
        ENDIF

!*          3.5.2.4     CLOSE THE LOOP

      ENDDO

!*          3.6         SET LOCAL BIT MAP SWITCH TO FALSE ANYWAY

      LLNWBITM = .FALSE.
!*
!-----------------------------------------------------------------------

!        4.             3D/4D VAR ANAL. DATUM EVENTS 2
!                       ------------------------------


 4    CONTINUE
      IF(.NOT.LFBDEVE2)                            GO TO 5

!*          4.0         BUFR TABLE

      IBUFRTB = 0
      IF(     IOBTYP.EQ.NSYNOP)    THEN
        IBUFRTB = 033237
      ELSEIF(IOBTYP.EQ.NAIREP)    THEN
        IBUFRTB = 033238
      ELSEIF(IOBTYP.EQ.NSATOB)    THEN
        IBUFRTB = 033239
      ELSEIF(IOBTYP.EQ.NDRIBU)    THEN
        IBUFRTB = 033240
      ELSEIF(IOBTYP.EQ.NTEMP )    THEN
        IBUFRTB = 033243
      ELSEIF(IOBTYP.EQ.NPILOT)    THEN
        IBUFRTB = 033244
      ELSEIF(IOBTYP.EQ.NSATEM)    THEN
        IBUFRTB = 033245
      ELSEIF(IOBTYP.EQ.NPAOB )    THEN
        IBUFRTB = 033246
      ELSEIF(IOBTYP.EQ.NSCATT)    THEN
        IBUFRTB = 033247
      ELSEIF(IOBTYP.EQ.NRARAD)    THEN
        IBUFRTB = 033248
      ENDIF

!*          4.1         QC

      KTDPOS          = KTDPOS + 1
      KTDLSTO(KTDPOS) = 222000
      KVPOS           = KVPOS  + 1
      PVALO  (KVPOS ) = RMDB

!*          4.2         BACKWARD REFERENCE BIT MAP

      KTDPOS          = KTDPOS + 1
      KVPOS           = KVPOS  + 1

!*          4.2.1       CANCEL IT

      IF(LLNWBITM)                             THEN
        KTDLSTO(KTDPOS) = 236000
        PVALO  (KVPOS ) = RMDB

!*          4.2.2       USE PREVIOUSLY DEFINED ONE

      ELSE
        KTDLSTO(KTDPOS) = 237000
        PVALO  (KVPOS ) = RMDB
      ENDIF

!*          4.3         DESCRIPTORS/VALUES FOR NEW BIT MAP CASE

      IF(LLNWBITM)                             THEN
        IF(.NOT.LDDELAY)                         THEN

!*          4.3.1       DESCRIPTORS FOR EXPLICIT REPLICATION FACTORS

          WRITE(CLDESC,'(''101'',I3.3)') IAVAR
          READ (CLDESC,'(I6.6)')         IAUXDES
          KTDLSTO(KTDPOS+ 1) = IAUXDES
          KTDLSTO(KTDPOS+ 2) = 031031
          KTDLSTO(KTDPOS+ 3) = 001031
          KTDLSTO(KTDPOS+ 4) = 001032
          WRITE(CLDESC,'(''101'',I3.3)') IDPR
          READ (CLDESC,'(I6.6)')         IAUXDPR
          KTDLSTO(KTDPOS+ 5) = IAUXDPR
          IF(LNBUFRTB)     THEN
            KTDLSTO(KTDPOS+ 6) = IBUFRTB
          ELSE
            KTDLSTO(KTDPOS+ 6) = 033203
          ENDIF
          KTDPOS             = KTDPOS + 6

!*          4.3.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          4.3.2.1     DATA PRESENT INDICATORS

          IF(LDPSVAR)                      THEN
            IF(LDPSPRE.AND.KPPOS.NE.0)       THEN
              KVPOS        = KVPOS + 1
              PVALO(KVPOS) = 0.
            ENDIF
          ENDIF
          DO JVAR=1,KAVAR
            IF(KAPOS(JVAR).EQ.0)             THEN
              PVALO(KVPOS+JVAR)=1.
            ELSE
              PVALO(KVPOS+JVAR)=0.
            ENDIF
          ENDDO
          KVPOS = KVPOS + KAVAR

!*          4.3.2.2     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          4.3.2.3     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLEVE2

!*          4.3.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 101000
          KTDLSTO(KTDPOS+ 2) = 031002
          KTDLSTO(KTDPOS+ 3) = 031031
          KTDLSTO(KTDPOS+ 4) = 001031
          KTDLSTO(KTDPOS+ 5) = 001032
          KTDLSTO(KTDPOS+ 6) = 101000
          KTDLSTO(KTDPOS+ 7) = 031002
          IF(LNBUFRTB)     THEN
            KTDLSTO(KTDPOS+ 8) = IBUFRTB
          ELSE
            KTDLSTO(KTDPOS+ 8) = 033203
          ENDIF
          KTDPOS             = KTDPOS + 8

!*          4.3.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          4.3.4.1     DELAYED REPLICATION FACTOR

          KVPOS             =  KVPOS+1
          PVALO(KVPOS)      =  IAVAR
          KDPOS             =  KDPOS+1
          KDATA(KDPOS)      =  IAVAR

!*          4.3.4.2     DATA PRESENT INDICATORS

          IF(LDPSVAR)                      THEN
            IF(LDPSPRE.AND.KPPOS.NE.0)       THEN
              KVPOS        = KVPOS + 1
              PVALO(KVPOS) = 0.
            ENDIF
          ENDIF
          DO JVAR=1,KAVAR
            IF(KAPOS(JVAR).EQ.0)             THEN
              PVALO(KVPOS+JVAR)=1.
            ELSE
              PVALO(KVPOS+JVAR)=0.
            ENDIF
          ENDDO
          KVPOS = KVPOS + KAVAR

!*          4.3.4.3     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          4.3.4.4     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLEVE2

!*          4.3.4.5     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF

!*          4.4         DESCRIPTORS/VALUES FOR PREV. DEFINED BIT MAP

      ELSE

!*          4.4.1       DESCRIPTORS FOR EXPLICIT REPLICATION FACTORS

        IF(.NOT.LDDELAY)                         THEN
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          WRITE(CLDESC,'(''101'',I3.3)') IDPR
          READ (CLDESC,'(I6.6)')         IAUXDPR
          KTDLSTO(KTDPOS+ 3) = IAUXDPR
          IF(LNBUFRTB)     THEN
            KTDLSTO(KTDPOS+ 4) = IBUFRTB
          ELSE
            KTDLSTO(KTDPOS+ 4) = 033203
          ENDIF
          KTDPOS             = KTDPOS + 4

!*          4.4.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          4.4.2.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          4.4.2.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLEVE2

!*          4.4.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          KTDLSTO(KTDPOS+ 3) = 101000
          KTDLSTO(KTDPOS+ 4) = 031002
          IF(LNBUFRTB)     THEN
            KTDLSTO(KTDPOS+ 5) = IBUFRTB
          ELSE
            KTDLSTO(KTDPOS+ 5) = 033203
          ENDIF  
          KTDPOS             = KTDPOS + 5

!*          4.4.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          4.4.4.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          4.4.4.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLEVE2

!*          4.4.4.3     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF
      ENDIF

!*          4.5         DATUM EVENTS (2)


!*          4.5.1       EVENTS IF PRESSURE AN ANALYSIS VARIABLE

      IF(LDPSVAR)                   THEN
        IF(LDPSPRE.AND.KPPOS.NE.0)    THEN
          IDATE2P      = KPPOS + IOFF + NCMDEV2(ICDSQNO,IOTSQNO)
          IDATEV2I     = KCMAREP(IDATE2P)
          IF(IDATEV2I.GT.NBITS (NMXDEV2)) THEN
            WRITE(NOUT,'(''0ERROR IN DATUMEVS'')')
            WRITE(NOUT,'('' DATUM EVENT 2 VALUES TOO BIG'')')
            CALL ENDRUN
          ENDIF
          IDATEV2O     = 0
          IF(LBITSHIF)   THEN
            IDATEV2O  = INSERT(IDATEV2O,IDATEV2I,1)
          ELSE
            IDATEV2O  = IDATEV2I
          ENDIF  
          KVPOS        = KVPOS + 1
          PVALO(KVPOS) = IDATEV2O
        ENDIF
      ENDIF

!*          4.5.2       EVENTS FOR NON PRESSURE ANALYSIS VARIABLE


!*          4.5.2.1     LOOP OVER NON-PRESSURE ANALYSIS VARIABLES

      DO JVAR=1,KAVAR

!*          4.5.2.2     VARIABLE NOT PRESENT

        IF(KAPOS(JVAR).EQ.NMDX) THEN
          PVALO(KVPOS+1)=RMDB
          KVPOS=KVPOS+1

!*          4.5.2.3     VARIABLE PRESENT

        ELSEIF(KAPOS(JVAR).NE.0) THEN
          IDATE2P      = KAPOS(JVAR) + IOFF + NCMDEV2(ICDSQNO,IOTSQNO)
          IDATEV2I     = KCMAREP(IDATE2P)
          IF(IDATEV2I.GT.NBITS (NMXDEV2)) THEN
            WRITE(NOUT,'(''0ERROR IN DATUMEVS'')')
            WRITE(NOUT,'('' DATUM EVENT 2 VALUES TOO BIG'')')
            CALL ENDRUN
          ENDIF
          IDATEV2O     = 0
          IF(LBITSHIF)   THEN
            IDATEV2O  = INSERT(IDATEV2O,IDATEV2I,1)
          ELSE
            IDATEV2O  = IDATEV2I
          ENDIF
          KVPOS        = KVPOS+1
          PVALO(KVPOS) = IDATEV2O
        ENDIF

!*          4.5.2.4     CLOSE THE LOOP

      ENDDO

!*          4.6         SET LOCAL BIT MAP SWITCH TO FALSE ANYWAY

      LLNWBITM = .FALSE.
!*
!-----------------------------------------------------------------------

!        5.             UPDATE BIT MAP SWITCH
!                       ---------------------

 5    CONTINUE
      LDNWBITM = LLNWBITM
!*
!-----------------------------------------------------------------------

!        6.             RETURN
!                       ------

      RETURN
      END SUBROUTINE DATUMEVS
