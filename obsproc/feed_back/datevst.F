      SUBROUTINE DATEVST(PCENTRE,
     &                   PAPLIC,PAPLEVE1,PAPLEVE2,PAPLSTAT,LDNWBITM,
     &                   PCMAREP,KCMAREP,
     &                   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &                   KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &                   LDPSVAR,LDPSPRE,KPPOS)

!**** SUBROUTINE DATEVST - CONSTRUCT BUFR FOR 3D/4D VAR ANAL. DATUM
!                          STATUS AND EVENTS

!        D. VASILJEVIC   ECMWF     01/2/93

!     PURPOSE
!     -------

!        CONSTRUCT BUFR DESCRIPTORS AND VALUES FOR 3D/4D VAR ANAL.
!     DATUM STATUS AND EVENTS.

!**   INTERFACE
!     ---------

!        CALL DATEVST(PCENTRE,
!                     PAPLIC,PAPLEVE1,PAPLEVE2,PAPLSTAT,LDNWBITM,
!                     PCMAREP,KCMAREP,
!                     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
!                     KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
!                     LDPSVAR,LDPSPRE,KPPOS)

!     WHERE:
!           PCENTRE  = ORIGINATING CENTRE
!           PAPLIC   = GENEARAL APPLICATION
!           PAPLEVE1 = DATUM EVENTS 1 APPLICATION
!           PAPLEVE2 = DATUM EVENTS 2 APPLICATION
!           PAPLSTAT = DATUM STATUS APPLICATION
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

!        DATEVST IS CALLED BY SUBROUTINE DATESFD

!     METHOD
!     ------

!        THE BUFR DESCRIPTORS AND VALUES FOR THE 3D/4D VAR ANAL.
!     DATUM EVENTS AND STATUS ARE ADDED TO ARRAYS KTDLSTO AND PVALO
!     RESPECTIVELY, AND THE ARRAY POSITION POINTERS ARE UPDATED.

!        THE BUFR DESCRIPTORS LOOK LIKE:

!                       (3D/4D VAR QUALITY CONTROL)

!              DOES NOT EXIST YET

!                       (3D/4D VAR ANAL. DATUM EVENT FLAGS (1))

!              DOES NOT EXIST YET

!                       (3D/4D VAR ANAL. DATUM EVENT FLAGS (2))

!              DOES NOT EXIST YET

!                       (3D/4D VAR ANAL. DATUM STATUS FLAGS)

!              DOES NOT EXIST YET

!                       (ITERATION I DIFFERENCE STATISTICS)

!              225000   DIFFERENCE STATISTICAL VALUES FOLLOW
!              236000
!              101jjj   REPLICATE 1 DESCRIPTOR jjj TIMES, WHERE jjj IS
!                       THE NUMBER OF DIFFERENCE VALUES
!              031031
!              001031   GENERATING CENTRE
!              033211
!              101ggg   REPLICATE 1 DESCRIPTOR ggg TIMES, WHERE ggg IS
!                       THE NUMBER OF DIFFERENCE VALUES
!              225255   DIFFERENCE STATISTICAL VALUES MARKER OPERATOR


!        IF LDDELAY=.TRUE., THE REPLICATION FACTORS 101jjj AND 101ggg
!     ARE REPLACED BY EXTENDED DELAYED DESCRIPTOR REPLICATION FACTORS.

!        IF KAPOS(J)=NMDX, THEN MISSING DATA INDICATORS SHOULD BE
!     SUPPLIED IN THE PVALO ARRAY. THIS CONSTRUCTION IS USED TO KEEP
!     REPORTS WHICH WILL BE COMPRESSED (EG TOVS) A CONSTANT LENGTH.
!                       BIT 1-5  - UNDEFINED
!                           6    - PWC OVER LAND, OR PWC FROM REPORT
!                                  WITHOUT THICKNESS
!                           7    - PWC BOGUS LAYER NOT CREATED
!                           8    - PWC BOGUS LAYER
!                           9    - TOO MANY SURFACE LEVELS
!                           10   - FORCED HUMIDITY VALUE
!                           11   - DUPLICATE SATEM THICKNESS
!                           12   - HUMIDITY OVER ALLOWED LEVEL
!                           13   - NOT ANALYSIS VARIABLE
!                           14   - LAYER CREATED BY THINNING DOWN
!                           15   - LAYER CREATED BY SUMMING UP
!                           16   - BAD REPORTING PRACTICE
!                           17   - ERROR IN MEAN SEA LEVEL PRESSURE
!                           18   - REDUNDANT SHIP/DRIBU
!                           19   - MULTI-LEVEL CHECK
!                           20   - NOT ANALYSIS LAYER
!                           21   - REFERENCE LEVEL PRESSURE VALUE TOO
!                                  HIGH
!                           22   - PRESSURE VALUE TOO HIGH
!                           23   - SCALE NORMALISED ERROR TOO BIG
!                           24   - SCALE NORMALISED DEPARTURE TOO BIG
!                           25   - FIRST GUESS VALUE MISSING
!                           26   - PRESSURE MISSING
!                           27   - REDUNDANT LEVEL (TEMP/PILOT)
!                           28   - REDUNDANT LEVEL IN REPORT
!                           29   - 10M SYNOP, TEMP OR PILOT WIND OVER
!                                  LAND
!                           30   - PRESSURE > 100MB FOR LAND SATEM
!                           31   - MISSING

!                       (HERE BIT NUMBER REFERS TO BUFR TYPE BITS, IE
!                       BIT 1 IS THE LEFTMOST BIT. ALL COF DEFINITIONS
!                       AND STATEMENT FUNCTIONS HAVE BIT 0 AS THE
!                       RIGHTMOST BIT)

!                       BIT 1-10 - UNDEFINED
!                           11   - MISSING
!                       BIT 1-8  - UNDEFINED
!                           9    - SUBSTITUTED VALUE (NOT BIAS
!                                  CORRECTION)
!                           10   - BIAS CORRECTION
!                           11   - BLACKLIST
!                           12   - DATUM USED IN SUPER-OB
!                           13   - OI DATA CHECKING DONE
!                           14-15- WIND DIRECTION FLAG
!                           16-17- STAGE WHERE FINAL CHECKING IS DONE
!                           18   - DATUM REJECTED
!                           19   - DATUM PASSIVE
!                           20   - DATUM ACTIVE
!                           21   - MISSING

!     EXTERNALS
!     ---------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMCMBDY , ONLY : NCMDSTA  ,NCMDEV1  ,NCMDACBP ,NCMDACOC ,
     &            NCMDPABP ,NCMDPAOC ,NCMDREBP ,NCMDREOC ,NCMDBLBP ,
     &            NCMDBLOC
      USE YOMFDBAC , ONLY : LFBDEVE1 ,LFBDEVE2 ,LFBDSTAT
      USE YOMNUMC  , ONLY : NMDX     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDB     ,EPSMAC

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
          KTDLSTO(KTDPOS+ 6) = 033202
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
          KTDLSTO(KTDPOS+ 8) = 033202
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
          KTDLSTO(KTDPOS+ 4) = 033202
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
          KTDLSTO(KTDPOS+ 5) = 033202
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
          IDATEV1=KCMAREP(KPPOS+NCMDEV1)
          KVPOS  = KVPOS + 1
          PVALO(KVPOS) = IDATEV1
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
          IDATEV1=KCMAREP(KAPOS(JVAR)+NCMDEV1)
          KVPOS=KVPOS+1
          PVALO(KVPOS)=IDATEV1
        ENDIF

!*          2.5.2.4     CLOSE THE LOOP

      ENDDO

!*          2.6         SET LOCAL BIT MAP SWITCH TO FALSE ANYWAY

      LLNWBITM = .FALSE.
!*
!-----------------------------------------------------------------------

!        3.             3D/4D VAR ANAL. DATUM EVENTS 2
!                       ------------------------------


 3    CONTINUE
      IF(.NOT.LFBDEVE2)                            GO TO 4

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
          KTDLSTO(KTDPOS+ 6) = 033203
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
          PVALO(KVPOS)   = PAPLEVE2

!*          3.3.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 101000
          KTDLSTO(KTDPOS+ 2) = 031002
          KTDLSTO(KTDPOS+ 3) = 031031
          KTDLSTO(KTDPOS+ 4) = 001031
          KTDLSTO(KTDPOS+ 5) = 001032
          KTDLSTO(KTDPOS+ 6) = 101000
          KTDLSTO(KTDPOS+ 7) = 031002
          KTDLSTO(KTDPOS+ 8) = 033203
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
          PVALO(KVPOS)   = PAPLEVE2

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
          KTDLSTO(KTDPOS+ 4) = 033203
          KTDPOS             = KTDPOS + 4

!*          3.4.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          3.4.2.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          3.4.2.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLEVE2

!*          3.4.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          KTDLSTO(KTDPOS+ 3) = 101000
          KTDLSTO(KTDPOS+ 4) = 031002
          KTDLSTO(KTDPOS+ 5) = 033203
          KTDPOS             = KTDPOS + 5

!*          3.4.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          3.4.4.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          3.4.4.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLEVE2

!*          3.4.4.3     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF
      ENDIF

!*          3.5         DATUM EVENTS (2)


!*          3.5.1       EVENTS IF PRESSURE AN ANALYSIS VARIABLE

      IF(LDPSVAR)                   THEN
        IF(LDPSPRE.AND.KPPOS.NE.0)    THEN
          IDATEV2=0
          KVPOS  = KVPOS + 1
          PVALO(KVPOS) = IDATEV2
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
          IDATEV2=0
          KVPOS=KVPOS+1
          PVALO(KVPOS)=IDATEV2
        ENDIF

!*          3.5.2.4     CLOSE THE LOOP

      ENDDO

!*          3.6         SET LOCAL BIT MAP SWITCH TO FALSE ANYWAY

      LLNWBITM = .FALSE.
!*
!-----------------------------------------------------------------------

!        4.             3D/4D VAR ANAL. DATUM STATUS
!                       ----------------------------


 4    CONTINUE
      IF(.NOT.LFBDSTAT)                            GO TO 5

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
          KTDLSTO(KTDPOS+ 6) = 033204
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
          PVALO(KVPOS)   = PAPLSTAT

!*          4.3.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 101000
          KTDLSTO(KTDPOS+ 2) = 031002
          KTDLSTO(KTDPOS+ 3) = 031031
          KTDLSTO(KTDPOS+ 4) = 001031
          KTDLSTO(KTDPOS+ 5) = 001032
          KTDLSTO(KTDPOS+ 6) = 101000
          KTDLSTO(KTDPOS+ 7) = 031002
          KTDLSTO(KTDPOS+ 8) = 033204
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
          PVALO(KVPOS)   = PAPLSTAT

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
          KTDLSTO(KTDPOS+ 4) = 033204
          KTDPOS             = KTDPOS + 4

!*          4.4.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          4.4.2.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          4.4.2.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLSTAT

!*          4.4.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          KTDLSTO(KTDPOS+ 3) = 101000
          KTDLSTO(KTDPOS+ 4) = 031002
          KTDLSTO(KTDPOS+ 5) = 033204
          KTDPOS             = KTDPOS + 5

!*          4.4.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          4.4.4.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          4.4.4.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLSTAT

!*          4.4.4.3     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF
      ENDIF

!*          4.5         DATUM STATUS


!*          4.5.1       STATUS IF PRESSURE AN ANALYSIS VARIABLE

      IF(LDPSVAR)                   THEN
        IF(LDPSPRE.AND.KPPOS.NE.0)    THEN
          IDATST = 0
          KVPOS  = KVPOS + 1
          PVALO(KVPOS) = IDATST
        ENDIF
      ENDIF

!*          4.5.2       FLAGS FOR NON PRESSURE ANALYSIS VARIABLE


!*          2.5.2.1     LOOP OVER NON-PRESSURE ANALYSIS VARIABLES

      DO JVAR=1,KAVAR

!*          4.5.2.2     VARIABLE NOT PRESENT

        IF(KAPOS(JVAR).EQ.NMDX) THEN
          PVALO(KVPOS+1)=RMDB
          KVPOS=KVPOS+1

!*          4.5.2.3     VARIABLE PRESENT

        ELSEIF(KAPOS(JVAR).NE.0) THEN
          IDATST  = 0

          ISTATUS = KCMAREP(KAPOS(JVAR)+NCMDSTA)

          IDACT   = IBITS(ISTATUS,NCMDACBP,NCMDACOC)
          IDPAS   = IBITS(ISTATUS,NCMDPABP,NCMDPAOC)
          IDREJ   = IBITS(ISTATUS,NCMDREBP,NCMDREOC)
          IDBLK   = IBITS(ISTATUS,NCMDBLBP,NCMDBLOC)

          ISTAGE  = 0

          IDIFLG  = 0
          ICHECK  = 0
          ISUPOB  = 0

          IBIAS   = 0
          ISUBST  = 0

          IDATST  = 0
          IDACBBP = 1
          IDATST=INSERT(IDATST,IDACT ,IDACBBP)
          IDPSBBP = 2
          IDATST=INSERT(IDATST,IDPAS ,IDPSBBP)
          IDRJBBP = 3
          IDATST=INSERT(IDATST,IDREJ ,IDRJBBP)
          IDSTBBP = 4
          IDATST=INSERT(IDATST,ISTAGE,IDSTBBP)
          IDDFBBP = 6
          IDATST=INSERT(IDATST,IDIFLG,IDDFBBP)
          IDDCBBP = 8
          IDATST=INSERT(IDATST,ICHECK,IDDCBBP)
          IDSOBBP = 9
          IDATST=INSERT(IDATST,ISUPOB,IDSOBBP)
          IDBLBBP =10
          IDATST=INSERT(IDATST,IDBLK ,IDBLBBP)
          IDBIBBP =11
          IDATST=INSERT(IDATST,IBIAS ,IDBIBBP)
          IDSUBBP =12
          IDATST=INSERT(IDATST,ISUBST,IDSUBBP)
          KVPOS=KVPOS+1
!        PVALO(KVPOS)=IDATST
          PVALO(KVPOS)=0
        ENDIF

!*          4.5.2.4     CLOSE THE LOOP

      ENDDO

!*          4.6         SET LOCAL BIT MAP SWITCH TO FALSE ANYWAY

      LLNWBITM = .FALSE.
!*
!-----------------------------------------------------------------------

!        5.             RETURN
!                       ------

 5    CONTINUE
      RETURN
      END SUBROUTINE DATEVST
