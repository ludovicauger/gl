      SUBROUTINE PRESSMIDF(PCENTRE,PAPLIC,PAPLDEPT,LDNWBITM,
     &                     PCMAREP,KCMAREP,KPOINTDE,
     &                     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,
     &                     KVPOS,KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS)

!**** SUBROUTINE PRESSMIDF - CONSTRUCT BUFR FOR 3D/4D VAR PRESAT
!                            DIFFERENCES

!        D. VASILJEVIC   ECMWF     01/2/93

!     PURPOSE
!     -------

!        CONSTRUCT BUFR DESCRIPTORS AND VALUES FOR 3D/4D VAR PRESAT
!     DIFFERENCES

!**   INTERFACE
!     ---------

!        CALL PRESSMIDF(PCENTRE,PAPLIC,PAPLDEPT,LDNWBITM,
!                       PCMAREP,KCMAREP,KPOINTDE,
!                       KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,
!                       KVPOS,KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS)

!     WHERE:
!           PCENTRE = ORIGINATING CENTRE
!           PAPLIC  = GENERAL APPLICATION
!           PAPLDEPT= DIFFERENCES APPLICATION CODE
!           LDNWBITM= NEW BIT MAP SWITCH
!           PCMAREP = CMA REPORT
!           KCMAREP = CMA REPORT
!           KPOINTDE= PRESAT DIFFERENCE POINTER
!           KTDLSTO = ARRAY OF BUFR DESCRIPTORS
!           KTDLEN  = LENGTH OF KTDLSTO
!           KTDPOS  = CURRENT POSITION IN KTDLSTO
!           PVALO   = ARRAY OF BUFR VALUES
!           KVLEN   = LENGTH OF PVALO  
!           KVPOS   = CURRENT POSITION IN PVALO
!           KAPOS   = ARRAY OF POINTERS TO COF/CMA VARIABLES
!           KAVAR   = NO. OF ANALYSIS VARIABLES
!           LDDELAY = .TRUE. IF BUFR DESCRIPTORS INCLUDE A
!                     DELAYED DESCRIPTOR REPLICACTION FACTOR,
!                     INSTEAD OF AN EXPLICIT NUMBER OF FIELDS
!           KDATA   = ARRAY OF DELAYED DATA DECRIPTOR FACTORS
!           KDLEN   = LENGTH OF KDATA
!                     (NEEDED BY BUFR ENCODING SOFTWARE)
!           KDPOS   = CURRENT POSITION IN KDATA

!     PRESSMIDF IS CALLED BY SUBROUTINE DATESFD

!     METHOD
!     ------

!        THE BUFR DESCRIPTORS AND VALUES FOR THE 3D/4D VAR ANAL.
!     DIFFERENCES THROUGH ITERATIONS ARE ADDED TO ARRAYS KTDLSTO AND
!     PVALO RESPECTIVELY, AND THE ARRAY POSITION POINTERS ARE UPDATED.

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
!              033210
!              033211
!              101ggg   REPLICATE 1 DESCRIPTOR ggg TIMES, WHERE ggg IS
!                       THE NUMBER OF DIFFERENCE VALUES
!              225255   DIFFERENCE STATISTICAL VALUES MARKER OPERATOR


!        IF LDDELAY=.TRUE., THE REPLICATION FACTORS 101jjj AND 101ggg
!     ARE REPLACED BY EXTENDED DELAYED DESCRIPTOR REPLICATION FACTORS.

!        IF KAPOS(J)=NMDX, THEN MISSING DATA INDICATORS SHOULD BE
!     SUPPLIED IN THE PVALO ARRAY. THIS CONSTRUCTION IS USED TO KEEP
!     REPORTS WHICH WILL BE COMPRESSED (EG TOVS) A CONSTANT LENGTH.

!     EXTERNALS
!     ---------

!        LOCATE  - LOCATE MEMORY MANAGER SPACE

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMNUMC  , ONLY : NMDX     ,RADIANS  ,RG       ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDB     ,RMDI     ,EPSMAC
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

      IDPR = 0
      DO J = 1,KAVAR
        IF(KAPOS(J).GT.0) IDPR = IDPR + 1
      ENDDO

!*          1.2         SPECIAL CASE IF PRESSURE IS AN ANALYSIS VAR.

      IAVAR = KAVAR
!*
!-----------------------------------------------------------------------

!        2.             DIFFERENCE STATISTICS
!                       ---------------------


!*          2.1         PRESET 

      IPOINTDE = KPOINTDE
!*
!-----------------------------------------------------------------------

!        3.             BUFR DESCRIPTORS/VALUES FOR FG DIFFERENCES
!                       ------------------------------------------


!*          3.1         DIFFERENCES

      KTDPOS          = KTDPOS + 1
      KTDLSTO(KTDPOS) = 225000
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

      IF(LLNWBITM) THEN
        IF(.NOT.LDDELAY)        THEN

!*          3.3.1       DESCRIPTORS FOR EXPLICIT REPLICATION FACTORS

          WRITE(CLDESC,'(''101'',I3.3)') IAVAR
          READ (CLDESC,'(I6.6)')         IAUXDES
          KTDLSTO(KTDPOS+ 1) = IAUXDES
          KTDLSTO(KTDPOS+ 2) = 031031
          KTDLSTO(KTDPOS+ 3) = 001031
          KTDLSTO(KTDPOS+ 4) = 001032
          KTDLSTO(KTDPOS+ 5) = 008024
          WRITE(CLDESC,'(''101'',I3.3)') IDPR
          READ (CLDESC,'(I6.6)')         IAUXDPR
          KTDLSTO(KTDPOS+ 6) = IAUXDPR
          KTDLSTO(KTDPOS+ 7) = 225255
          KTDPOS             = KTDPOS + 7

!*          3.3.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          3.3.2.1     DATA PRESENT INDICATORS

          DO JVAR=1,KAVAR
            IF(KAPOS(JVAR).EQ.0)               THEN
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
          PVALO(KVPOS)   = PAPLIC
          PVALO(KVPOS+1) = PAPLDEPT
          KVPOS          = KVPOS + 1

!*          3.3.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1)=101000
          KTDLSTO(KTDPOS+ 2)=031002
          KTDLSTO(KTDPOS+ 3)=031031
          KTDLSTO(KTDPOS+ 4)=001031
          KTDLSTO(KTDPOS+ 5)=001032
          KTDLSTO(KTDPOS+ 6)=008024
          KTDLSTO(KTDPOS+ 7)=101000
          KTDLSTO(KTDPOS+ 8)=031002
          KTDLSTO(KTDPOS+ 9)=225255
          KTDPOS=KTDPOS+9 

!*          3.3.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          3.3.4.1     DELAYED REPLICATION FACTOR

          KVPOS             =  KVPOS+1
          PVALO(KVPOS)      =  IAVAR
          KDPOS             =  KDPOS+1
          KDATA(KDPOS)      =  IAVAR

!*          3.3.4.2     DATA PRESENT INDICATORS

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
          PVALO(KVPOS)   = PAPLIC
          PVALO(KVPOS+1) = PAPLDEPT
          KVPOS          = KVPOS + 1

!*          3.3.4.5     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF

!*          3.3.5       SET LOCAL BIT MAP SWITCH TO FALSE ANYWAY

        LLNWBITM = .FALSE.

!*          3.4         DESCRIPTORS/VALUES FOR PREV. DEFINED BIT MAP

      ELSE

!*          3.4.1       DESCRIPTORS FOR EXPLICIT REPLICATION FACTORS

        IF(.NOT.LDDELAY)                         THEN
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          KTDLSTO(KTDPOS+ 3) = 008024
          WRITE(CLDESC,'(''101'',I3.3)') IDPR
          READ (CLDESC,'(I6.6)')         IAUXDPR
          KTDLSTO(KTDPOS+ 4) = IAUXDPR
          KTDLSTO(KTDPOS+ 5) = 225255
          KTDPOS             = KTDPOS + 5

!*          3.4.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          3.4.2.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          3.4.2.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLIC
          PVALO(KVPOS+1) = PAPLDEPT
          KVPOS          = KVPOS + 1

!*          3.4.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          KTDLSTO(KTDPOS+ 3) = 008024
          KTDLSTO(KTDPOS+ 4) = 101000
          KTDLSTO(KTDPOS+ 5) = 031002
          KTDLSTO(KTDPOS+ 6) = 225255
          KTDPOS             = KTDPOS + 6

!*          3.4.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          3.4.4.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          3.4.4.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLIC
          PVALO(KVPOS+1) = PAPLDEPT
          KVPOS          = KVPOS + 1

!*          3.4.4.3     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF
      ENDIF

!*          3.5         PRESAT DIFFERENCE STATS.

!*          3.5.1       LOOP OVER ANALYSIS VARIABLES

      DO JVAR=1,KAVAR

!*          3.5.1.1     VARIABLE NOT PRESENT

        IF(KAPOS(JVAR).EQ.NMDX)   THEN
          KVPOS        = KVPOS+1
          PVALO(KVPOS) = RMDB

!*          3.5.1.2     VARIABLE PRESENT

        ELSEIF(KAPOS(JVAR).NE.0) THEN
          KVPOS = KVPOS+1
          IF(PCMAREP(KAPOS(JVAR)+IPOINTDE).NE.RMDI)           THEN
            PVALO(KVPOS) = PCMAREP(KAPOS(JVAR)+IPOINTDE)
          ELSE
            PVALO(KVPOS) = RMDB
          ENDIF
        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRESSMIDF'')')
          WRITE(NOUT,'('' NOT KNOWN POINTER'')')
          CALL ENDRUN
        ENDIF

!*          3.5.1.3     CLOSE THE LOOP

      ENDDO
!*
!-----------------------------------------------------------------------

!        4.             RESET BIT MAP SWITCH
!                       --------------------

      LDNWBITM = LLNWBITM
!*
!-----------------------------------------------------------------------

!        5.             RETURN
!                       ------

      RETURN
      END SUBROUTINE PRESSMIDF
