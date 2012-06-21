      SUBROUTINE INCNSDEV(PCENTRE,PAPLIC,PAPLDEPT,LDNWBITM,
     &                    PCMAREP,KCMAREP,
     &                    KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,
     &                    KVPOS,KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
     &                    LDPSVAR,LDPSPRE,KPPOS)

!**** SUBROUTINE INCNSDEV - CONSTRUCT BUFR DATUM DIFFERENCES

!        D. VASILJEVIC   ECMWF     01/2/93

!     PURPOSE
!     -------

!        CONSTRUCT BUFR DESCRIPTORS AND VALUES FOR 3D/4D VAR ANAL.
!     DIFFERENCES THROUGH UPDATES/ITRERATIONS

!**   INTERFACE
!     ---------

!        CALL INCNSDEV(PCENTRE,PAPLIC,PAPLDEPT,LDNWBITM,
!                      PCMAREP,KCMAREP,
!                      KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,
!                      KVPOS,KAPOS,KAVAR,LDDELAY,KDATA,KDLEN,KDPOS,
!                      LDPSVAR,LDPSPRE,KPPOS)

!     WHERE:
!           PCENTRE = ORIGINATING CENTRE
!           PAPLIC  = GENERAL APPLICATION
!           PAPLDEPT= ANALYSIS DIFFERENCES APPLICATION
!           LDNWBITM= NEW BIT MAP SWITCH
!           PCMAREP = CMA REPORT
!           KCMAREP = CMA REPORT
!           KTDLSTO = ARRAY OF BUFR UNEXPANDED DESCRIPTORS
!           KTDLEN  = LENGTH OF KTDLSTO
!           KTDPOS  = CURRENT POSITION IN KTDLSTO
!           PVALO   = ARRAY OF BUFR VALUES
!           KVLEN   = LENGTH OF BUFR VALUES ARRAY
!           KVPOS   = CURRENT POSITION IN PVALO
!           KAPOS   = ARRAY OF POINTERS TO CMA VARIABLES
!           KAVAR   = NO. OF ANALYSIS VARIABLES
!           LDDELAY = .TRUE. IF BUFR DESCRIPTORS INCLUDE A
!                     DELAYED DESCRIPTOR REPLICACTION FACTOR,
!                     INSTEAD OF AN EXPLICIT NUMBER OF FIELDS
!           KDATA   = ARRAY OF DELAYED DATA DECRIPTOR FACTORS
!           KDLEN   = LENGTH OF KDATA ARRAY
!                     (NEEDED BY BUFR ENCODING SOFTWARE)
!           KDPOS   = CURRENT POSITION IN KDATA
!           LDPSVAR = .TRUE. IF Ps A GENUINE ANALASIS VARIABLE
!           KPPOS   = POSITION OF PRESSURE BODY

!     INCNSDEV IS CALLED BY SUBROUTINE VAQDEV

!     METHOD
!     ------

!        THE BUFR DESCRIPTORS AND VALUES FOR THE 3D/4D VAR ANAL.
!     DIFFERENCES THROUGH UPDATES AND ITERATIONS ARE ADDED TO ARRAYS
!     KTDLSTO AND PVALO RESPECTIVELY, AND THE ARRAY POSITION POINTERS
!     ARE UPDATED.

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
!        ENDRUN  - TERMINATE RUN

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL   ,NDEPLISL ,NDEPLIST ,NODEPT   ,
     &            NRESUPD
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMVAR   ,NCMOMN   ,
     &            NCMOER   ,NCMIOM0  ,NCMIFC1  ,NCMIFC2  ,NCMIOMN  ,
     &            NCMIOMSN
      USE YOMFDBAC , ONLY : LFBDUIDE ,LFBDUHDE ,LFBDULID ,LFBDULFD ,
     &            LFBDSIDE ,LFBDFIDE ,LEMULDEP
      USE YOMVNMB  , ONLY : NVNUMB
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

!*          1.3         FOR HUMIDITY DATA CHECK LIMITS

      ZRHVMAX =  127.
      ZRHDMAX =  127.
      ZRHDMIN = -127.
!*
!-----------------------------------------------------------------------

!        2.             DIFFERENCE STATISTICS
!                       ---------------------


!*          2.0         PRESET LOOP OVER UPDATES

      INOUPD = NRESUPD + 1
      ISTUPD =  1
      IENUPD = INOUPD

!*          2.1         LOOP OVER UPDATES

      DO JUPD = ISTUPD , IENUPD

!*          2.1.1       PREPARE LOOP OVER DIFFERENCES

        ISTART = 0
        ISTADF = -3 
        IENDDF = NODEPT
        ZUPTYP = REAL(JUPD)
        ZDFTYP = 999.
        ICMDIF = NCMOMN

!*          2.2         LOOP OVER DIFFERENCES

        DO JDIF=ISTADF,IENDDF

!*          2.2.1       FINAL FINAL DEPARTURE

          IF(JUPD.EQ.IENUPD)        THEN
            IF(LFBDFIDE)              THEN
              ICMDIF = NCMOMN
              ZDFTYP = 999.  
              ZUPTYP =   9.
            ELSE
              GO TO 410
            ENDIF
          ELSE
            IF(JDIF.LE.0)         THEN

!*          2.2.2       INITIAL UPDATE DEPARTURE

              IF(JDIF.EQ.-3)        THEN
                IF(LFBDUIDE)          THEN
                  ICMDIF = NCMFBL + NCMIOM0 (JUPD)
                  ZDFTYP = 0.  
                ELSE
                  GO TO 410
                ENDIF

!*          2.2.3       UPDATE FC1 DEPARTURE

              ELSEIF(JDIF.EQ.-2)   THEN
                IF(LFBDUHDE)          THEN
                  ICMDIF = NCMFBL + NCMIFC1 (JUPD)
                  ZDFTYP = 1001.  
                ELSE
                  GO TO 410
                ENDIF

!*          2.2.4       UPDATE FC2 DEPARTURE

              ELSEIF(JDIF.EQ.-1)   THEN
                IF(LFBDULID)          THEN
                  ICMDIF = NCMFBL + NCMIFC2 (JUPD)
                  ZDFTYP = 1002.  
                ELSE
                  GO TO 410
                ENDIF

!*          2.2.5       UPDATE FINAL DEPARTURE

              ELSEIF(JDIF.EQ. 0)   THEN
                IF(LFBDULFD)          THEN
                  ICMDIF = NCMFBL + NCMIOMN (JUPD)
                  ZDFTYP = 999.
                ELSE
                  GO TO 410
                ENDIF
              ENDIF

!*          2.2.6       SIMULATION DEPARTURES

            ELSEIF(JDIF.GT.0.AND.JDIF.LE.NODEPT) THEN
              IF(LFBDSIDE)          THEN
                DO JDEP = ISTART,NDEPLISL
                  IF(NDEPLIST(JDEP).EQ.1)      THEN
                    ICMDIF =  NCMIOMSN(JDIF,JUPD)
                    ZDFTYP =  REAL(JDEP)
                    ISTART =  JDEP + 1
                    GO TO 3
                  ENDIF
                ENDDO
                GO TO 4
              ELSE
                GO TO 410
              ENDIF
            ELSE
              WRITE(NOUT,'(''0ERROR IN SUBROUTINE INCNSDEV'')')
              WRITE(NOUT,'('' UNKNOWN DEPARTURE TYPE:'',I5)') JDIF
              CALL ENDRUN
            ENDIF
          ENDIF
!*
!-----------------------------------------------------------------------

!        3.             BUFR DESCRIPTORS/VALUES FOR DIFFERENCES
!                       ---------------------------------------

 3        CONTINUE

!*          3.1         QC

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

          IF(LLNWBITM)        THEN
            IF(.NOT.LDDELAY)    THEN

!*          3.3.1       DESCRIPTORS FOR EXPLICIT REPLICATION FACTORS

              WRITE(CLDESC,'(''101'',I3.3)') IAVAR
              READ (CLDESC,'(I6.6)')         IAUXDES
              KTDLSTO(KTDPOS+ 1) = IAUXDES
              KTDLSTO(KTDPOS+ 2) = 031031
              KTDLSTO(KTDPOS+ 3) = 001031
              KTDLSTO(KTDPOS+ 4) = 001032
              KTDLSTO(KTDPOS+ 5) = 008024
              KTDLSTO(KTDPOS+ 6) = 033210
              KTDLSTO(KTDPOS+ 7) = 033211
              WRITE(CLDESC,'(''101'',I3.3)') IDPR
              READ (CLDESC,'(I6.6)')         IAUXDPR
              KTDLSTO(KTDPOS+ 8) = IAUXDPR
              KTDLSTO(KTDPOS+ 9) = 225255
              KTDPOS             = KTDPOS + 9

!*          3.3.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          3.3.2.1     DATA PRESENT INDICATORS

              IF(LDPSVAR)                      THEN
                IF(LDPSPRE.AND.KPPOS.NE.0)       THEN
                  KVPOS        = KVPOS + 1
                  PVALO(KVPOS) = 0.
                ENDIF
              ENDIF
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
              PVALO(KVPOS+2) = ZUPTYP
              PVALO(KVPOS+3) = ZDFTYP
              KVPOS          = KVPOS + 3

!*          3.3.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

            ELSE
              KTDLSTO(KTDPOS+ 1)=101000
              KTDLSTO(KTDPOS+ 2)=031002
              KTDLSTO(KTDPOS+ 3)=031031
              KTDLSTO(KTDPOS+ 4)=001031
              KTDLSTO(KTDPOS+ 5)=001032
              KTDLSTO(KTDPOS+ 6)=008024
              KTDLSTO(KTDPOS+ 7)=033210
              KTDLSTO(KTDPOS+ 8)=033211
              KTDLSTO(KTDPOS+ 9)=101000
              KTDLSTO(KTDPOS+10)=031002
              KTDLSTO(KTDPOS+11)=225255
              KTDPOS=KTDPOS+11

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
              PVALO(KVPOS+1) = PAPLDEPT
              PVALO(KVPOS+2) = ZUPTYP
              PVALO(KVPOS+3) = ZDFTYP
              KVPOS          = KVPOS + 3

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
              KTDLSTO(KTDPOS+ 4) = 033210
              KTDLSTO(KTDPOS+ 5) = 033211
              WRITE(CLDESC,'(''101'',I3.3)') IDPR
              READ (CLDESC,'(I6.6)')         IAUXDPR
              KTDLSTO(KTDPOS+ 6) = IAUXDPR
              KTDLSTO(KTDPOS+ 7) = 225255
              KTDPOS             = KTDPOS + 7

!*          3.4.2       VALUES FOR EXPLICIT REPLICATION FACTORS


!*          3.4.2.1     GENERATING CENTRE

              KVPOS          = KVPOS + 1
              PVALO(KVPOS)   = PCENTRE

!*          3.4.2.2     GENERATING APPLICATION

              KVPOS          = KVPOS + 1
              PVALO(KVPOS)   = PAPLIC
              PVALO(KVPOS+1) = PAPLDEPT
              PVALO(KVPOS+2) = ZUPTYP
              PVALO(KVPOS+3) = ZDFTYP
              KVPOS          = KVPOS + 3

!*          3.4.3       DESCRIPTORS FOR DELAYED REPLICATION FACTOR

            ELSE
              KTDLSTO(KTDPOS+ 1) = 001031
              KTDLSTO(KTDPOS+ 2) = 001032
              KTDLSTO(KTDPOS+ 3) = 008024
              KTDLSTO(KTDPOS+ 4) = 033210
              KTDLSTO(KTDPOS+ 5) = 033211
              KTDLSTO(KTDPOS+ 6) = 101000
              KTDLSTO(KTDPOS+ 7) = 031002
              KTDLSTO(KTDPOS+ 8) = 225255
              KTDPOS             = KTDPOS + 8

!*          3.4.4       VALUES FOR DELAYED REPLICATION FACTOR


!*          3.4.4.1     GENERATING CENTRE

              KVPOS          = KVPOS + 1
              PVALO(KVPOS)   = PCENTRE

!*          3.4.4.2     GENERATING APPLICATION

              KVPOS          = KVPOS + 1
              PVALO(KVPOS)   = PAPLIC
              PVALO(KVPOS+1) = PAPLDEPT
              PVALO(KVPOS+2) = ZUPTYP
              PVALO(KVPOS+3) = ZDFTYP
              KVPOS          = KVPOS + 3

!*          3.4.4.3     DELAYED REPLICATION FACTOR

              KVPOS         = KVPOS + 1
              PVALO(KVPOS)  = IDPR
              KDPOS         = KDPOS + 1
              KDATA(KDPOS)  = IDPR
            ENDIF
          ENDIF

!*          3.5         DIFFERENCE STATS.

          ZHTMAX=102800.

!*          3.5.1       STATS. IF PRESSURE AN ANALYSIS VARIABLE

          IF(LDPSVAR)                   THEN
            IF(LDPSPRE.AND.KPPOS.NE.0)    THEN
              IF(LEMULDEP)                  THEN
                IF(PCMAREP(KPPOS+NCMOER).NE.RMDI)      THEN
                  PVALO(KVPOS+1) = PCMAREP(KPPOS+NCMOER)
                ELSEIF(PCMAREP(KPPOS+NCMVAR).NE.RMDI) THEN
                  PVALO(KVPOS+1) = PCMAREP(KPPOS+NCMVAR) / 100.
                ELSE
                  PVALO(KVPOS+1) = PCMAREP(KPPOS+ICMDIF)
                ENDIF
              ELSE
                PVALO(KVPOS+1) = PCMAREP(KPPOS+ICMDIF)
              ENDIF
              KVPOS          = KVPOS + 1
            ENDIF
          ENDIF

!*          3.5.2       STATS. FOR NON PRESSURE ANALYSIS VARIABLE


!*          3.5.2.1     LOOP OVER NON-PRESSURE ANALYSIS VARIABLES

          DO JVAR=1,KAVAR

!*          3.5.2.2     VARIABLE NOT PRESENT

            IF(KAPOS(JVAR).EQ.NMDX)   THEN
              KVPOS        = KVPOS+1
              PVALO(KVPOS) = RMDB

!*          3.5.2.3     VARIABLE PRESENT

            ELSEIF(KAPOS(JVAR).NE.0) THEN
              KVPOS = KVPOS+1

              IF(KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB( 1).OR.
     &         KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB( 2).OR.
     &         KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB(56).OR.
     &         KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB(57).OR.
     &         KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB(61).OR.
     &         KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB(62)    ) THEN
                IF(LEMULDEP)                                      THEN
                  IF(PCMAREP(KAPOS(JVAR)+NCMOER).NE.RMDI)           THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMOER)
                  ELSEIF(PCMAREP(KAPOS(JVAR)+NCMVAR).NE.RMDI)      THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMVAR) / 10.
                  ELSE
                    ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                  ENDIF
                ELSE 
                  ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                ENDIF
                GO TO 35231
              ENDIF

              IF(KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB( 3))     THEN
                IF(LEMULDEP)                                      THEN
                  IF(PCMAREP(KAPOS(JVAR)+NCMOER).NE.RMDI)           THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMOER)
                  ELSEIF(PCMAREP(KAPOS(JVAR)+NCMVAR).NE.RMDI)      THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMVAR) / 100.
                  ELSE
                    ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                  ENDIF
                ELSE 
                  ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                ENDIF
                IF(ZVALO.NE.RMDI)                                 THEN
                  ZVALO = ZVALO / RG
                  ZVALO = MIN(ZVALO,ZHTMAX/2.)
                ENDIF
                GO TO 35231
              ENDIF

              IF(KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB( 4)    )   THEN
                IF(LEMULDEP)                  THEN
                  IF(PCMAREP(KAPOS(JVAR)+NCMOER).NE.RMDI) THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMOER)
                  ELSEIF(PCMAREP(KAPOS(JVAR)+NCMVAR).NE.RMDI) THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMVAR) / 100.
                  ELSE
                    ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                  ENDIF
                ELSE 
                  ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                ENDIF
                IF(ZVALO.NE.RMDI)                                   THEN
                  ZVALO = ZVALO / RG
                ENDIF
                GO TO 35231
              ENDIF

              IF(KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB( 5).OR.
     &         KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB( 7)    )   THEN
                IF(LEMULDEP)                  THEN
                  IF(PCMAREP(KAPOS(JVAR)+NCMOER).NE.RMDI) THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMOER)
                  ELSEIF(PCMAREP(KAPOS(JVAR)+NCMVAR).NE.RMDI) THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMVAR) / 10.
                  ELSE
                    ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                  ENDIF
                ELSE 
                  ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                ENDIF
                IF(ZVALO.NE.RMDI)   THEN
                  ZVALO = MAX(MIN(ZVALO*100.,ZRHDMAX),ZRHDMIN)
                ENDIF
                GO TO 35231
              ENDIF

              IF(KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB( 6)    )   THEN
                IF(LEMULDEP)                  THEN
                  IF(PCMAREP(KAPOS(JVAR)+NCMOER).NE.RMDI) THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMOER)
                  ELSEIF(PCMAREP(KAPOS(JVAR)+NCMVAR).NE.RMDI) THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMVAR) / 10.
                  ELSE
                    ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                  ENDIF
                ELSE 
                  ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                ENDIF
!           IF(ZVALO.NE.RMDI)                                   THEN
!              ZVALO = ZVALO * 0.001
!           ENDIF
                GO TO 35231
              ENDIF

              IF(KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB( 8).OR.
     &         KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB(10).OR.
     &         KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB(50)    )  THEN
                IF(LEMULDEP)                  THEN
                  IF(PCMAREP(KAPOS(JVAR)+NCMOER).NE.RMDI) THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMOER)
                  ELSEIF(PCMAREP(KAPOS(JVAR)+NCMVAR).NE.RMDI) THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMVAR) / 100.
                  ELSE
                    ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                  ENDIF
                ELSE 
                  ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                ENDIF
                GO TO 35231
              ENDIF

              IF(KCMAREP(KAPOS(JVAR)+NCMVNM).EQ.NVNUMB(53))      THEN
                IF(LEMULDEP)                  THEN
                  IF(PCMAREP(KAPOS(JVAR)+NCMOER).NE.RMDI) THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMOER)
                  ELSEIF(PCMAREP(KAPOS(JVAR)+NCMVAR).NE.RMDI) THEN
                    ZVALO = PCMAREP(KAPOS(JVAR)+NCMVAR) / 10.
                  ELSE
                    ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                  ENDIF
                ELSE
                  ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                  IF(ZVALO.NE.RMDI)                            THEN  
                    ZVALO = 10.*LOG10( ZVALO )
                  ENDIF
                ENDIF
                GO TO 35231
              ENDIF

! CAN NOT REMEMBER WHAT THIS IS FOR (????), HENCE COMMENT OUT

!        IF(JVAR.EQ.3)                                       THEN
!           ZVALO = RMDI
!           GO TO 35231
!        ENDIF

              IF(LEMULDEP)                  THEN
                IF(PCMAREP(KAPOS(JVAR)+NCMOER).NE.RMDI) THEN
                  ZVALO = PCMAREP(KAPOS(JVAR)+NCMOER)
                ELSEIF(PCMAREP(KAPOS(JVAR)+NCMVAR).NE.RMDI) THEN
                  ZVALO = PCMAREP(KAPOS(JVAR)+NCMVAR) / 10.
                ELSE
                  ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
                ENDIF
              ELSE 
                ZVALO = PCMAREP(KAPOS(JVAR)+ICMDIF)
              ENDIF

35231         CONTINUE

              IF(LEMULDEP)                              THEN
                IF(ZVALO.NE.RMDI)                         THEN
                  IF(     ICMDIF.EQ.NCMOMN)                 THEN
                    ZVALO = ZVALO
                  ELSEIF(ICMDIF.EQ.NCMFBL+NCMIOM0 (     JUPD))  THEN
                    ZVALO = ZVALO * 1.15
                  ELSEIF(ICMDIF.EQ.NCMFBL+NCMIFC1 (     JUPD))  THEN
                    ZVALO = ZVALO * 1.15
                  ELSEIF(ICMDIF.EQ.NCMFBL+NCMIFC2 (     JUPD))  THEN
                    ZVALO = ZVALO * 1.10
                  ELSEIF(ICMDIF.EQ.NCMFBL+NCMIOMN (     JUPD))  THEN
                    ZVALO = ZVALO * 1.10
                  ELSEIF(ICMDIF.EQ.       NCMIOMSN(JDIF,JUPD))  THEN
                    ZVALO = ZVALO * 1.05
                  ENDIF
                ENDIF
              ENDIF
              PVALO(KVPOS)=ZVALO
            ENDIF

!*          3.5.2.4     CLOSE THE LOOP

          ENDDO

!*          3.6         CHECK IF "LAST" UPDATE

          IF(JUPD.EQ.IENUPD)                         GO TO 420
!*
!-----------------------------------------------------------------------

!        4.             CLOSE DIFFERENCE/UPDATES LOOPS
!                       ------------------------------

 4        CONTINUE

!*          4.1         CLOSE ITERATION LOOP

  410     continue
        ENDDO

!*          4.2         CLOSE UPDATE LOOP

  420   continue
      ENDDO
!*
!-----------------------------------------------------------------------

!        5.             RETURN
!                       ------

      RETURN
      END SUBROUTINE INCNSDEV
