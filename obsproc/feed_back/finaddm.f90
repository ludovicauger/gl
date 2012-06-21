      SUBROUTINE FINADDM(CDTYPE,PCMAREP,KCMAREP,
     &                   KTDLSTO,KTDLSTOL,KTDLENO,
     &                   PVALO,KVALOL,KVLENO,
     &                   KPOS,KPOSLN,KDPOS,
     &                   KAVAR,KLVPOS,
     &                   KDATA,KDATAL,
     &                   PCENTRE,PAPLIC,
     &                   LDEMPTY)

!**** SUBROUTINE FINADDM - FIND MULTILEVEL VARIABLE POSITIONS IN CMA

!        D. VASILEVIC    ECMWF     02/02/93

!     PURPOSE
!     -------

!        FIND OUT RELEVANT POSITIONS FOR MULTI LEVEL VARIABLES AND
!     ADD THEM TO BUFR.

!**   INTERFACE
!     ---------

!        CALL FINADDM(CDTYPE,PCMAREP,KCMAREP,
!                     KTDLSTO,KTDLSTOL,KTDLENO,
!                     PVALO,KVALOL,KVLENO,
!                     KPOS,KPOSLN,KDPOS,
!                     KAVAR,KLVPOS,
!                     KDATA,KDATAL,
!                     PCENTRE,PAPLIC,
!                     LDEMPTY)
!     WHERE:
!            CDTYPE  = OBSERVATION TYPE
!            PCMAREP = CMA REPORT  
!            KCMAREP = CMA REPORT  
!            KTDLSTO = LIST OF BUFR DESCRIPTORS
!            KTDLSTOL= LEN. OF KTDLSTO
!            KTDLENO = CURRENT LEN. OF KTDLSTO
!            PVALO   = LIST OF VALUES
!            KVALOL  = LEN. OF PVALO
!            KVLENO  = CURRENT LEN. OF PVALO
!            KPOS    = ARRAY TO STORE POSITIONS
!            KPOSLN  = KPOS LEN.
!            KDPOS   =
!            KAVAR   = NO. OF ANALYSED VARIABLES
!            KLVPOS  =
!            KDATA   =
!            KDATAL  =
!            PCENTRE = ORIGINATING CENTRE
!            PAPLIC  = APPLICATION CODE
!            LDEMPTY = FOR EMPTY REPORTS

!        FINADDM IS CALLED BY SUBROUTINES TEMPOUT AND PILOTOUT

!     METHOD
!     ------


!     EXTERNALS
!     ---------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMSID
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVCO   ,NCMFLG   ,NCMPPP   ,
     &            NCMVAR   ,NCMTELID ,NTLIDBP  ,NTLIDOC
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : RG       ,RMDB     ,RMDI     ,EPSMAC
      USE YOMNMCOD , ONLY : NPRESVC
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDTYPE
!*
!-----------------------------------------------------------------------

      REAL
     & PCMAREP(NMXCRL  )

     & ,PVALO  (KVALOL  )

!-----------------------------------------------------------------------

      INTEGER
     & KPOS   (KPOSLN  )

     & ,KCMAREP(NMXCRL  )

     & ,KDATA  (KDATAL  )

     & ,KTDLSTO(KTDLSTOL)
!*
!-----------------------------------------------------------------------

!        1.             FIND OUT MULTI-LEVEL REPORT VARIABLE POSITIONS
!                       ----------------------------------------------

      ZHTMAX = 102800. * RG

!*          1.0   CHECK FOR OBS. TYPE

      IF(CDTYPE.EQ.'TEMP'.OR.
     &   CDTYPE.EQ.'PILOT'   )       GO TO 110
      WRITE(NOUT,'('' OBS. TYPE NOT KNOWN; TYPE= '',A)') CDTYPE
      CALL ENDRUN

!*          1.1   ADD BUFR DESCRIPTORS

 110  CONTINUE
      KTDLSTO(KTDLENO+1)=235000
      KTDLSTO(KTDLENO+2)=001031
      KTDLSTO(KTDLENO+3)=001032
      IF(CDTYPE.EQ.'TEMP')              THEN
        KTDLSTO(KTDLENO+4)=112000
      ELSEIF(CDTYPE.EQ.'PILOT')        THEN
        KTDLSTO(KTDLENO+4)=105000
      ENDIF
      KTDLSTO(KTDLENO+5)=031001
      KDPOS=KDPOS+1
      IDLYD=KDPOS
      KTDLSTO(KTDLENO+6)=007004
      KTDLSTO(KTDLENO+7)=008001
      KTDLSTO(KTDLENO+8)=011003
      KTDLSTO(KTDLENO+9)=011004
      KTDLSTO(KTDLENO+10)=010195
      IF(CDTYPE.EQ.'TEMP')              THEN
        KTDLSTO(KTDLENO+11)=012001
        KTDLSTO(KTDLENO+12)=013193
!         KTDLSTO(KTDLENO+13)=013001    ! Mod by R. Saunders
!         KTDLENO=KTDLENO+13
        KTDLSTO(KTDLENO+13)=201135
        KTDLSTO(KTDLENO+14)=202130
        KTDLSTO(KTDLENO+15)=013001
        KTDLSTO(KTDLENO+16)=202000
        KTDLSTO(KTDLENO+17)=201000
        KTDLENO=KTDLENO+17
      ELSEIF(CDTYPE.EQ.'PILOT')        THEN
        KTDLENO=KTDLENO+10
      ENDIF

!*          1.2   CANCEL BACKWARD DATA REFERENCE, GENERATING
!                 CENTRE AND APPLICATION, DELAYED DESCRIPTOR
!                 REPLICATION FACTOR

      PVALO(KVLENO+1) = RMDB
      PVALO(KVLENO+2) = PCENTRE
      PVALO(KVLENO+3) = PAPLIC
      IDLYV           = KVLENO + 4
      KVLENO          = KVLENO + 4

!*          1.3   PRESET KPOS, WHICH WILL CONTAIN POINTERS TO THE
!                 POSITION IN THE COF OF THE ANALYSIS VARIABLES
      DO J=1,KPOSLN
        KPOS(J) = 0
      ENDDO

      KLVPOS = 0
      ILEV   = 0

      IRPLEN = KCMAREP(NCMRLN)
      IARPOS = KCMAREP(NCMHLN)
      IARSKI = KCMAREP(NCMBLN)
      IVARWR = NCMVAR
      IPPPWR = NCMPPP
      IFLGWR = NCMFLG
      ISIDWR = NCMSID
      IVNMWR = NCMVNM

      ZRHVMAX =  127.
      ZRHDMAX =  127.
      ZRHDMIN = -127.

      IVERCO  = NPRESVC

!*          1.4   LOOP OVER LEVELS. IF AT LEAST 1 VARIABLE IS
!                 FOUND AT ANY LEVEL, INCLUDE ALL THE VARIABLES
!                 WITH MISSING DATA INDICATORS IF NECESSARY

 140  CONTINUE
      ILEV   = ILEV+1
      INDLEV = IBITS(KCMAREP(IARPOS+NCMTELID),NTLIDBP,NTLIDOC)
      IDPR   = 0
      ZPRES  = PCMAREP(IARPOS+IPPPWR)

!*          1.4.1 SEE WHAT IS THE VERTICAL COORDINATE

      IF(KCMAREP(IARPOS+NCMVCO).NE.IVERCO)      THEN
        IVERCO = KCMAREP(IARPOS+NCMVCO)
      ENDIF

!*          1.5   LOOK FOR U, V, HEIGHT, TEMPERATURE AND
!                 RELATIVE HUMIDITY OR 2M RELATIVE HUMIDITY AT
!                 CURRENT LEVEL

!                 SCALE RELATIVE HUMIDITY VALUES. BUFR FIELD IS %,
!                 WHILE CMA VALUES ARE IN RANGE (0,1)

 150  CONTINUE

!*          1.5.1 U

      IF(KCMAREP(IARPOS+IVNMWR).EQ.NVNUMB(  1).OR.
     &   KCMAREP(IARPOS+IVNMWR).EQ.NVNUMB( 56)    )      THEN
        KPOS(KLVPOS+3) = IARPOS
        IDPR           = IDPR + 1

!*          1.5.2 V

      ELSEIF(KCMAREP(IARPOS+IVNMWR).EQ.NVNUMB(  2).OR.
     &        KCMAREP(IARPOS+IVNMWR).EQ.NVNUMB( 57)    ) THEN
        KPOS(KLVPOS+4) = IARPOS
        IDPR           = IDPR + 1

!*          1.5.3 Z

      ELSEIF(KCMAREP(IARPOS+IVNMWR).EQ.NVNUMB(  3)    ) THEN
        KPOS(KLVPOS+5) = IARPOS
        IDPR           = IDPR + 1
        IF(PCMAREP(IARPOS+IVARWR).NE.RMDI) THEN
          IF(PCMAREP(IARPOS+IVARWR).GT.ZHTMAX) THEN
            WRITE(NOUT,'('' !!! BAD TEMP !!'')')
            WRITE(NOUT,'('' STATION ID = '',A8)')    KCMAREP(ISIDWR)
            WRITE(NOUT,'('' PRESSURE   = '',E13.6)') ZPRES
            WRITE(NOUT,'('' HEIGHT     = '',E13.6)') 
     &       PCMAREP(IARPOS+IVARWR)

            PCMAREP(IARPOS+IVARWR) =
     &       MIN(PCMAREP(IARPOS+IVARWR),ZHTMAX)
          ENDIF
        ENDIF

!*          1.5.4 T

      ELSEIF(KCMAREP(IARPOS+IVNMWR).EQ.NVNUMB(  8).OR.
     &        KCMAREP(IARPOS+IVNMWR).EQ.NVNUMB( 10)    ) THEN
        KPOS(KLVPOS+6) = IARPOS
        IDPR           = IDPR + 1

!*          1.5.5 RH

      ELSEIF(KCMAREP(IARPOS+IVNMWR).EQ.NVNUMB(  5).OR.
     &        KCMAREP(IARPOS+IVNMWR).EQ.NVNUMB(  7)    ) THEN
        KPOS(KLVPOS+7) = IARPOS
        IDPR           = IDPR + 1
        IF(PCMAREP(IARPOS+IVARWR).NE.RMDI)     THEN
          PCMAREP(IARPOS+IVARWR) =
     &     MIN(PCMAREP(IARPOS+IVARWR)*100.,ZRHVMAX)
        ENDIF

!*         1.5.6 Q

      ELSEIF(KCMAREP(IARPOS+IVNMWR).EQ.NVNUMB( 63)    ) THEN
        KPOS(KLVPOS+8) = IARPOS
        IDPR           = IDPR + 1
      ENDIF

      IARPOS = IARPOS + IARSKI
      IF(IARPOS.GE.IRPLEN)                                  GO TO 160
      IF(ABS(ZPRES-PCMAREP(IARPOS+IPPPWR)).LT.EPSMAC .AND.
     &   IDPR.LT.KAVAR                                    ) GO TO 150

!*          1.6   SKIP EMPTY LEVELS. IF ALL LEVELS ARE EMPTY,
!                 REMOVE THIS SECTION OF THE REPORT

 160  CONTINUE
      IF(IDPR.EQ.0)           THEN
        IF(IARPOS.LT.IRPLEN)    THEN
          ILEV = ILEV - 1
          GO TO 140
        ENDIF

        IF(ILEV.EQ.1)                 THEN
          IF(CDTYPE.EQ.'TEMP')           THEN      
            KTDLENO=KTDLENO-13
          ELSEIF(CDTYPE.EQ.'PILOT')     THEN
            KTDLENO=KTDLENO-10
          ENDIF
          KDPOS   = KDPOS -1
          KVLENO  = KVLENO-4
          LDEMPTY = .TRUE.
          GO TO 2
        ELSE
          GO TO 190
        ENDIF
      ENDIF

!*          1.7   VERITCAL COORDINATE (PRESSURE/HEIGHT) AND
!                 VERTICAL SOUNDING SIGNIFICANCE

      IF(IVERCO.EQ.NPRESVC)       THEN
        PVALO(KVLENO+1  )   = ZPRES
      ELSE
        IARPOS = IARPOS - IARSKI
        PVALO(KVLENO+1  )   = RMDB
        IF(PCMAREP(IARPOS+IPPPWR).NE.RMDI)      THEN
          IF(PCMAREP(IARPOS+IPPPWR).GT.ZHTMAX)    THEN
            WRITE(NOUT,'('' !!! BAD TEMP !!'')')
            WRITE(NOUT,'('' STATION ID = '',A8)')    KCMAREP(ISIDWR)
            WRITE(NOUT,'('' HEIGHT     = '',E13.6)')
     &       PCMAREP(IARPOS+IPPPWR)

            PCMAREP(IARPOS+IPPPWR) =
     &       MIN(PCMAREP(IARPOS+IPPPWR),ZHTMAX)
          ENDIF
!           PVALO(KVLENO+2+3)   = PCMAREP(IARPOS+IPPPWR) / RG
          KPOS (KLVPOS+2+3)   = IARPOS
          IARPOS = IARPOS + IARSKI
        ELSE
          PVALO(KVLENO+2+3)   = RMDB
        ENDIF
      ENDIF
      CALL VERTSIG(CDTYPE,INDLEV,IVSS)
      PVALO(KVLENO+2) = IVSS

!*          1.8   U, V, HEIGHT, TEMPERATURE, RELATIVE HUMIDITY (AND
!                 Q)

      DO JVAR=1,KAVAR
        IF(KPOS(KLVPOS+2+JVAR).NE.0) THEN
          IF(JVAR.EQ.3)                THEN
            IF(IVERCO.EQ.NPRESVC)        THEN
              IF(PCMAREP(KPOS(KLVPOS+2+JVAR)+IVARWR).NE.RMDI) THEN
                PVALO(KVLENO+2+JVAR) =
     &           PCMAREP(KPOS(KLVPOS+2+JVAR)+IVARWR) / RG
              ELSE
                PVALO(KVLENO+2+JVAR) = RMDB
              ENDIF
            ELSE
              IF(PCMAREP(KPOS(KLVPOS+2+JVAR)+IPPPWR).NE.RMDI) THEN
                PVALO(KVLENO+2+JVAR) =
     &           PCMAREP(KPOS(KLVPOS+2+JVAR)+IPPPWR) / RG
              ELSE
                PVALO(KVLENO+2+JVAR) = RMDB
              ENDIF
            ENDIF
          ELSE
            PVALO(KVLENO+2+JVAR) = PCMAREP(KPOS(KLVPOS+2+JVAR)+IVARWR)
          ENDIF
        ELSE
          PVALO(KVLENO+2+JVAR) = RMDB
        ENDIF
      ENDDO

      KVLENO = KVLENO + KAVAR + 2
      KLVPOS = KLVPOS + KAVAR + 2
      IF(IARPOS.LT.IRPLEN)                  GO TO 140

!*          1.9   SUPPLY VALUES FOR DELAYED DATA DESCRIPTORS

 190  CONTINUE
      KDATA(IDLYD) = ILEV
      PVALO(IDLYV) = ILEV
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

 2    CONTINUE
      RETURN
      END SUBROUTINE FINADDM

