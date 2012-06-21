      SUBROUTINE QCCON12N(PCENTRE,PAPLIC,PAPLQCC,LDNWBITM,
     &                    PCMAREP,KCMAREP,
     &                    KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
     &                    KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &                    LDPSVAR,LDPSPRE,KPPOS)

!**** SUBROUTINE QCCON12N - CONSTRUCT BUFR FOR 3D/4D VAR ANAL. DATUM Q/C
!                           CONSTANTS 1 AND 2

!        D. VASILJEVIC   ECMWF     01/2/93

!     PURPOSE
!     -------

!        CONSTRUCT BUFR DESCRIPTORS AND VALUES FOR 3D/4D VAR ANAL.
!     DATUM QUALITY CONTROL ONSTANTS 1 AND 2

!**   INTERFACE
!     ---------

!        CALL QCCON12N(PCENTRE,PAPLIC,PAPLQCC,LDNWBITM,
!                      PCMAREP,KCMAREP,
!                      KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS,
!                      KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
!                      LDPSVAR,LDPSPRE,KPPOS)

!     WHERE:
!           PCENTRE  = ORIGINATING CENTRE
!           PAPLIC   = GENERAL APPLICATION
!           PAPLQCC  = ANALYSIS QC CONSTANTS 1 AND 2
!           LDNWBITM = NEW BIT MAP SWITCH
!           PCMAREP  = CMA REPORT
!           KCMAREP  = CMA REPORT
!           KTDLSTO  = ARRAY OF BUFR DESCRIPTORS
!           KTDLEN   = LEN. OF KTDLSTO
!           KTDPOS   = CURRENT POSITION IN KTDLSTO
!           PVALO    = ARRAY OF BUFR VALUES
!           KVLEN    = LEN. OF PVALO
!           KVPOS    = CURRENT POSITION IN PVALO
!           KAPOS    = ARRAY OF POINTERS TO COF/CMA VARIABLES
!           KAVAR    = LEN. OF KAPOS
!           LDDELAY  = .TRUE. IF BUFR DESCRIPTORS INCLUDE A
!                       DELAYED DESCRIPTOR REPLICACTION FACTOR,
!                      INSTEAD OF AN EXPLICIT NUMBER OF FIELDS
!           KDATA    = ARRAY OF DELAYED DATA DECRIPTOR FACTORS
!           KDLEN    = LEN. OF KDATA
!                      (NEEDED BY BUFR ENCODING SOFTWARE)
!           KDPOS    = CURRENT POSITION IN KDATA
!           LDPSVAR  = .TRUE. IF Ps A GENUINE ANALASIS VARIABLE
!           KPPOS    = POSITION OF PRESSURE BODY

!        QCCON12N IS CALLED BY SUBROUTINE QCCON12

!     METHOD
!     ------

!        THE BUFR DESCRIPTORS AND VALUES FOR THE 3D/4D VAR ANAL.
!     QUALITY CONTROL FLAGS ARE ADDED TO ARRAYS KTDLSTO AND PVALO
!     RESPECTIVELY, AND THE ARRAY POSITION POINTERS ARE UPDATED.

!        THE BUFR DESCRIPTORS LOOK LIKE:

!              DOES NOT EXIST YET


!        IF LDDELAY=.TRUE., THE REPLICATION FACTORS 101jjj AND 101ggg
!     ARE REPLACED BY EXTENDED DELAYED DESCRIPTOR REPLICATION FACTORS.

!        IF KAPOS(J)=NMDX, THEN MISSING DATA INDICATORS SHOULD BE
!     SUPPLIED IN THE PVALO ARRAY. THIS CONSTRUCTION IS USED TO KEEP
!     REPORTS WHICH WILL BE COMPRESSED (EG TOVS) A CONSTANT LENGTH.

!     EXTERNALS
!     ---------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMCMBDY , ONLY : NCMFGC1  ,NCMFGC2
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

!        2.             BUFR DESCRIPTORS/VALUES FOR ANAL. QC CONSTANTS
!                       ----------------------------------------------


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
          KTDLSTO(KTDPOS+ 6) = 033250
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
          PVALO(KVPOS)   = PAPLIC

!*          2.3.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 101000
          KTDLSTO(KTDPOS+ 2) = 031002
          KTDLSTO(KTDPOS+ 3) = 031031
          KTDLSTO(KTDPOS+ 4) = 001031
          KTDLSTO(KTDPOS+ 5) = 001032
          KTDLSTO(KTDPOS+ 6) = 101000
          KTDLSTO(KTDPOS+ 7) = 031002
          KTDLSTO(KTDPOS+ 8) = 033250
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
          PVALO(KVPOS)   = PAPLIC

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
          KTDLSTO(KTDPOS+ 4) = 033250
          KTDPOS             = KTDPOS + 4

!*          2.4.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          2.4.2.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          2.4.2.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLIC

!*          2.4.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          KTDLSTO(KTDPOS+ 3) = 101000
          KTDLSTO(KTDPOS+ 4) = 031002
          KTDLSTO(KTDPOS+ 5) = 033250
          KTDPOS             = KTDPOS + 5

!*          2.4.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          2.4.4.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          2.4.4.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLIC

!*          2.4.4.3     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF
      ENDIF

!*          2.5         ANALYSIS QC CONSTANT 1


!*          2.5.1       QC CONSTATNTS IF PRESSURE AN ANALYSIS VARIABLE

      IF(LDPSVAR)                   THEN
        IF(LDPSPRE.AND.KPPOS.NE.0)    THEN
          ZQCCO1       = PCMAREP(KPPOS+NCMFGC1)
          KVPOS        = KVPOS + 1
          PVALO(KVPOS) = ZQCCO1
        ENDIF
      ENDIF

!*          2.5.2       QC CONSTATNTS FOR NON PRESSURE ANAL. VARIABLE


!*          2.5.2.1     LOOP OVER NON-PRESSURE ANALYSIS VARIABLES

      DO JVAR=1,KAVAR

!*          2.5.2.2     VARIABLE NOT PRESENT

        IF(KAPOS(JVAR).EQ.NMDX)         THEN
          KVPOS        = KVPOS + 1
          PVALO(KVPOS) = RMDB

!*          2.5.2.3     VARIABLE PRESENT

        ELSEIF(KAPOS(JVAR).NE.0)       THEN
          ZQCCO1       = PCMAREP(KAPOS(JVAR)+NCMFGC1)
          KVPOS        = KVPOS + 1
          PVALO(KVPOS) = ZQCCO1
        ENDIF

!*          2.5.2.4     CLOSE THE LOOP

      ENDDO

!*          2.6         SET LOCAL BIT MAP SWITCH TO FALSE ANYWAY

      LLNWBITM = .FALSE.
!*
!-----------------------------------------------------------------------

!        3.             BUFR DESCRIPTORS/VALUES FOR ANAL. QC CONSTANTS
!                       ----------------------------------------------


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
          KTDLSTO(KTDPOS+ 6) = 033251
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
          PVALO(KVPOS)   = PAPLIC

!*          3.3.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 101000
          KTDLSTO(KTDPOS+ 2) = 031002
          KTDLSTO(KTDPOS+ 3) = 031031
          KTDLSTO(KTDPOS+ 4) = 001031
          KTDLSTO(KTDPOS+ 5) = 001032
          KTDLSTO(KTDPOS+ 6) = 101000
          KTDLSTO(KTDPOS+ 7) = 031002
          KTDLSTO(KTDPOS+ 8) = 033251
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
          PVALO(KVPOS)   = PAPLIC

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
          KTDLSTO(KTDPOS+ 4) = 033251
          KTDPOS             = KTDPOS + 4

!*          3.4.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          3.4.2.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          3.4.2.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLIC

!*          3.4.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

        ELSE
          KTDLSTO(KTDPOS+ 1) = 001031
          KTDLSTO(KTDPOS+ 2) = 001032
          KTDLSTO(KTDPOS+ 3) = 101000
          KTDLSTO(KTDPOS+ 4) = 031002
          KTDLSTO(KTDPOS+ 5) = 033251
          KTDPOS             = KTDPOS + 5

!*          3.4.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          3.4.4.1     GENERATING CENTRE

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PCENTRE

!*          3.4.4.2     GENERATING APPLICATION

          KVPOS          = KVPOS + 1
          PVALO(KVPOS)   = PAPLIC

!*          3.4.4.3     DELAYED REPLICATION FACTOR

          KVPOS         = KVPOS + 1
          PVALO(KVPOS)  = IDPR
          KDPOS         = KDPOS + 1
          KDATA(KDPOS)  = IDPR
        ENDIF
      ENDIF

!*          3.5         ANALYSIS QC CONSTANT 2


!*          3.5.1       QC CONSTATNTS IF PRESSURE AN ANALYSIS VARIABLE

      IF(LDPSVAR)                   THEN
        IF(LDPSPRE.AND.KPPOS.NE.0)    THEN
          ZQCCO2       = PCMAREP(KPPOS+NCMFGC2)
          KVPOS        = KVPOS + 1
          PVALO(KVPOS) = ZQCCO2
        ENDIF
      ENDIF

!*          3.5.2       QC CONSTATNTS FOR NON PRESSURE ANAL. VARIABLE


!*          3.5.2.1     LOOP OVER NON-PRESSURE ANALYSIS VARIABLES

      DO JVAR=1,KAVAR

!*          3.5.2.2     VARIABLE NOT PRESENT

        IF(KAPOS(JVAR).EQ.NMDX)         THEN
          KVPOS        = KVPOS + 1
          PVALO(KVPOS) = RMDB

!*          3.5.2.3     VARIABLE PRESENT

        ELSEIF(KAPOS(JVAR).NE.0)       THEN
          ZQCCO2       = PCMAREP(KAPOS(JVAR)+NCMFGC2)
          KVPOS        = KVPOS + 1
          PVALO(KVPOS) = ZQCCO2
        ENDIF

!*          3.5.2.4     CLOSE THE LOOP

      ENDDO

!*          3.6         SET LOCAL BIT MAP SWITCH TO FALSE ANYWAY

      LLNWBITM = .FALSE.
!*
!-----------------------------------------------------------------------

!        4.             UPDATE BIT MAP SWITCH
!                       ---------------------

      LDNWBITM = LLNWBITM
!*
!-----------------------------------------------------------------------

!        5.             RETURN
!                       ------

      RETURN
      END SUBROUTINE QCCON12N
