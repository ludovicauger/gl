      SUBROUTINE TOVSTHPW(LDTAKEN,
     &                    KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &                    KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                    KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                    PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &                    KDIM1,KDIM2,KVLENO,
     &                    PCMAREP,KCMAREP                         )

!**** SUBROUTINE TOVSTHPW - PROCESS TOVS (RADIANCE PART)

!        D. VASILJEVIC     ECMWF     18/4/95

!     PURPOSE
!     -------

!        PROCESS TOVS (THICKNESS/PWC) TO PRODUCE BUFR FEEDBACK RECORD

!**   INTERFACE
!     ---------

!        CALL TOVSTHPW(LDTAKEN,
!                      KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
!                      KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
!                      KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
!                      KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
!                      PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
!                      KDIM1,KDIM2,KVLENO,
!                      PCMAREP,KCMAREP                         )
!     WHERE:
!            LDTAKEN = REPORT TAKEN SWITCH
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR SUB TYPE
!            KCOBTYP = CMA OBS. TYPE
!            KCCDTYP = CMA CODE TYPE
!            KSUP    = BUFR SUP. ARRAY
!            KSEC0   = BUFR SECTION 0
!            KSEC1   = BUFR SECTION 1
!            KSEC2   = BUFR SECTION 2
!            KSEC3   = BUFR SECTION 3
!            KSEC4   = BUFR SECTION 4
!            KEY     = BUFR KEY
!            KTDLSTI = INPUT NON EXPANDED BUFR DESCRIPTORS
!            KTDLENI = LEN. OF KTDLSTI
!            KTDEXPI = INPUT EXPANDED BUFR DESCRIPTORS
!            KTDEXLI = LEN. OF KTDEXPI
!            KTDLSTO = OUTPUT NON EXPANDED BUFR DESCRIPTORS
!            KTDLENO = LEN. OF KTDLSTO
!            KTDEXPO = OUTPUT EXPANDED BUFR DESCRIPTORS
!            KTDEXLO = LEN. OF KTDEXPO
!            PVALUES = EXPANDED BUFR VALUES
!            CDNAMES = EXPANDED BUFR NAMES
!            CDUNITS = EXPANDED BUFR UNITS
!            CDVALS  = EXPANDED BUFR CHARACTER VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            KVLENO  = VALUES ARRAY LEN.
!            PCMAREP = CMA REPORT
!            KCMAREP = CMA REPORT

!        TOVSTHPW IS CALLED BY SUBROUTINE HRESTOUT

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR TOVS THICKNESS/PWC
!     FEEDBACK TOVS RECORD IS BUILT UP FROM THE CMA REPORT.
!        IN ORDER TO PACK MANY REPORTS INTO A SINGLE BUFR RECORD, THEY
!     MUST ALL BE THE SAME LENGTH. ACCORDINGLY, WHENEVER THERE IS A DATA
!     PRESENT INDICATOR ARRAY, ALL VALUES ARE DEFINED TO BE PRESENT,
!     AND THE MISSING DATA INDICATOR IS SUPPLIED WHERE NECESSARY.


!     EXTERNALS
!     ---------

!        ENDRUN  - ERROR EXIT ROUTINE
!        CMOCTMAP- MAP CMA OBS./CODE TYPES TO SQ. NO.
!        SRGEVENT- GET EVENT
!        DATESFD - VARIATIONAL ANALYSIS QC INFO. AND DIFFERENCESE

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,
     &            NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,
     &            NPDREP
      USE YOMCMA   , ONLY : NMXCRL
      USE YOMLVLY  , ONLY : NOTHLAY  ,NOPWLAY
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDX     ,RADIANS  ,RDEGREE  ,RG       ,
     &            RTT      ,R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,RTWAT    ,RTICE    ,RMDB     ,RMDI     ,
     &            EPSMAC
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMLAT   ,
     &            NCMLON
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMPPP   ,NCMPRL   ,
     &            NCMVAR   ,NCMRBLN  ,NCMDEV2
      USE YOMGLP   , ONLY : L3DVAR
      USE YOMNMEV  , ONLY : ND2EVENT
      USE YOMIOD   , ONLY : NOUT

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
     & PVALUES(NPVALS     )

     & ,PCMAREP(NMXCRL     )

!-----------------------------------------------------------------------

      INTEGER
     & KSUP    (NPSUP        ) , KSEC0  (NPSEC0       ) , KSEC1 (NPSEC1)
     & ,KSEC2   (NPSEC2       ) , KSEC3  (NPSEC3       ) , 
     &  KSEC4 (NPSEC4)
     & ,KEY     (NPKEY        )

     & ,KTDLSTI (NPELEM       ) , KTDEXPI(NPELEM       )
     & ,KTDLSTO (NPELEM       ) , KTDEXPO(NPELEM       )

     & ,KDATA   (NPDREP       )

     & ,KCMAREP (NMXCRL       )

     & ,IPOS    (           54)

     & ,ITHPOS  (           15),  IPWPOS (            3)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!        1.             PRESET
!                       ------


!*          1.1         PRESET LOCAL VARIABLES

      ZLAT     = PCMAREP(NCMLAT)*RDEGREE
      ZLON     = PCMAREP(NCMLON)*RDEGREE

      CALL CMOCTMAP('CODETOSQ',NOUT,KCOBTYP,KCCDTYP,ICOBSQNO,ICCDSQNO)
      IPODEV2= NCMFBL+NCMRBLN+NCMDEV2(ICCDSQNO,ICOBSQNO)

!*          1.2         VARIOUS PRESETS


!*          1.2.1       ORIGINATING CENTRE AND APPLICATION

      ZCENTRE= 98.
      IF(L3DVAR)       THEN
        ZAPLIC = 61.
      ELSE
        ZAPLIC = 65.
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             SAVE VALUES FROM ORIGINAL BUFR REPORT
!                       -------------------------------------


!*          2.1         DELAYED DESCRIPTOR REPLICATION FACTORS
!                       FROM THE ORIGINAL EXPANDED BUFR REPORT

      IDPOS = 0
!*
!-----------------------------------------------------------------------

!        3.             3D/4D VARIATIONAL ANALYSIS BUFR FEEDBACK
!                       ----------------------------------------
!                       REPORT CREATION
!                       ---------------


!*          3.2         ANALYSIS VARIABLE(S)


!*          3.2.1       CHECK IF BODY PRESENT (SHORT CMA REPORT)

      IRPLEN = KCMAREP(NCMRLN)
      IF(IRPLEN.EQ.KCMAREP(NCMHLN))                  THEN
        WRITE(NOUT,'(''0SUBROUTINE TOVSTHPW:'')')
        WRITE(NOUT,'('' EMPTY (NO BODY) CMA REPORT'')')
        WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
        WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
        WRITE(NOUT,'('' BUFR/CMA TYPE: '',2I10)')
     &                  KBOBTYP,KCOBTYP
        WRITE(NOUT,'('' BUFR/CMA SUB/CODE TYPE: '',2I10)')
     &                  KBCDTYP,KCCDTYP
      ENDIF

!*          3.2.2       SEE IF THICKNESS/PWC PRESENT

      ICOUNTT  = 0
      ICOUNPWC = 0
      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  4))      THEN
          ICOUNTT  = ICOUNTT  + 1
        ELSEIF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  6)) THEN
          ICOUNPWC = ICOUNPWC + 1
        ENDIF
      ENDDO

!*          3.2.3       ADD BUFR DESCRIPTORS

      KTDLSTO(KTDLENO+ 1) = 235000
      KTDLSTO(KTDLENO+ 2) = 001031
      KTDLSTO(KTDLENO+ 3) = 001032
!     KTDLSTO(KTDLENO+ 4) = 103015
      WRITE(CLDESC,'(''103'',I3.3)') NOTHLAY
      READ (CLDESC,'(I6.6)')         IAUXTHL
      KTDLSTO(KTDLENO+ 4) = IAUXTHL
      KTDLSTO(KTDLENO+ 5) = 007004
      KTDLSTO(KTDLENO+ 6) = 007004
      KTDLSTO(KTDLENO+ 7) = 010195
!     KTDLSTO(KTDLENO+ 8) = 103003
      WRITE(CLDESC,'(''107'',I3.3)') NOPWLAY
      READ (CLDESC,'(I6.6)')         IAUXPWL
      KTDLSTO(KTDLENO+ 8) = IAUXPWL
      KTDLSTO(KTDLENO+ 9) = 007004
      KTDLSTO(KTDLENO+10) = 007004
      KTDLSTO(KTDLENO+11) = 201135
      KTDLSTO(KTDLENO+12) = 202130
      KTDLSTO(KTDLENO+13) = 013016
      KTDLSTO(KTDLENO+14) = 202000
      KTDLSTO(KTDLENO+15) = 201000
      KTDLENO=KTDLENO + 15

!*          3.2.4       CANCEL BACKWARD DATA REFERENCE, GENERATING
!                       CENTRE AND APPLICATION
      PVALUES(KVLENO+1) = RMDB
      PVALUES(KVLENO+2) = ZCENTRE
      PVALUES(KVLENO+3) = ZAPLIC
      KVLENO=KVLENO+3

!*          3.2.5       THICKNESS/PWC EXTRACTION

      ITHLAY  = NOTHLAY
      IPWCLAY = NOPWLAY
      ITCOUNT =  0
      IPWCOUNT=  0

!*          3.2.5.1     LOOP OVER REPORT

      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  4))      THEN
          IEVENTVL = 0
          IEVENTNO = ND2EVENT( 1,ICOBSQNO)
          CALL SRGEVENT('GET E',KCMAREP(J+IPODEV2),IEVENTNO,IEVENTVL)
          IF(IEVENTVL.EQ.0.AND.
     &     PCMAREP(J+NCMVAR).NE.RMDI)    THEN
            ITCOUNT = ITCOUNT+1
          ELSE
            GO TO 32511  
          ENDIF
          IF(ITCOUNT .GT.ITHLAY)   THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE TOVSTHPW'')')
            WRITE(NOUT,'('' TOO MANY THICKNESS LAYERS'')')
            WRITE(NOUT,'('' ITHLAY   = '',I10)')   ITHLAY
            WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
            WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
            CALL ENDRUN
          ELSE
            ITHPOS(ITCOUNT) = J
          ENDIF
        ELSEIF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  6)) THEN
          IF(PCMAREP(J+NCMVAR).NE.RMDI)    THEN
            IPWCOUNT=IPWCOUNT+1
          ELSE
            GO TO 32511  
          ENDIF
          IF(IPWCOUNT .GT.IPWCLAY)   THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE TOVSTHPW'')')
            WRITE(NOUT,'('' TOO MANY PWC LAYERS'')')
            WRITE(NOUT,'('' IPWCOUNT = '',I10)')   IPWCLAY
            WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
            WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
            CALL ENDRUN
          ELSE
            IPWPOS(IPWCOUNT) = J
          ENDIF
        ENDIF
32511   continue
      ENDDO

!*          3.2.5.2     STORE (TOP/BOTTOM PRESSURE) THICKNESSES

      DO J=1,ITHLAY
        IF(J.LE.ITCOUNT) THEN
          PVALUES(KVLENO+1)=PCMAREP(ITHPOS(J)+NCMPPP)
          PVALUES(KVLENO+2)=PCMAREP(ITHPOS(J)+NCMPRL)
          PVALUES(KVLENO+3)=PCMAREP(ITHPOS(J)+NCMVAR) / RG
        ELSE
          PVALUES(KVLENO+1)=RMDB
          PVALUES(KVLENO+2)=RMDB
          PVALUES(KVLENO+3)=RMDB
        ENDIF
        KVLENO=KVLENO + 3
      ENDDO

!*          3.2.5.3     STORE (TOP/BOTTOM PRESSURE) PWC

      DO J=1,IPWCLAY
        IF(J.LE.IPWCOUNT) THEN
          PVALUES(KVLENO+1)=PCMAREP(IPWPOS(J)+NCMPPP)
          PVALUES(KVLENO+2)=PCMAREP(IPWPOS(J)+NCMPRL)
          PVALUES(KVLENO+3)=PCMAREP(IPWPOS(J)+NCMVAR)
        ELSE
          PVALUES(KVLENO+1)=RMDB
          PVALUES(KVLENO+2)=RMDB
          PVALUES(KVLENO+3)=RMDB
        ENDIF
        KVLENO=KVLENO + 3
      ENDDO

!*          3.3         DATUM QUALITY CONTROL, EVENTS AND DIFFERENCES


!*          3.3.1       CONSTRUCT DATA PRESENT/POINTER ARRAY FOR
!                       ANALYSIS VARIABLES. FOR CHANNELS WHICH ARE
!                       MISSING, SUPPLY THE POSITIVE INTEGER MISSING
!                       DATA INDICATOR, NMDX. WITHIN SUBROUTINE DATESFD,
!                       THESE FIELDS WILL BE RETAINED, BUT WITH MISSING
!                       DATA INDICATORS. THE RECORDS WILL THEN BE A
!                       CONSTANT LENGTH, READY FOR BUFR COMPRESSION

      ILVPOS = (ITHLAY+IPWCLAY)*3
      DO J=1,ILVPOS
        IPOS(J) = 0
      ENDDO

      DO J=1,ITCOUNT
        IPOS(3*J) = ITHPOS(J)
      ENDDO

      DO J=ITCOUNT+1,ITHLAY
        IPOS(3*J)=NMDX
      ENDDO

      DO J=1,IPWCOUNT
        IPOS(3*(ITHLAY+J))=IPWPOS(J)
      ENDDO

      DO J=IPWCOUNT+1,IPWCLAY
        IPOS(3*(ITHLAY+J))=NMDX
      ENDDO

      LLDELAY = .FALSE.
      IDPOS   = 1
      LLPSVAR =.FALSE.
      LLPSPRE =.FALSE.
      IPPOS   = 0
      LLNWBITM=.TRUE.
      CALL DATESFD(ZCENTRE,ZAPLIC,
     &             PCMAREP,KCMAREP,LLNWBITM,
     &             KTDLSTO,NPELEM,KTDLENO,PVALUES,NPVALS,KVLENO,
     &             IPOS,ILVPOS,LLDELAY,KDATA,NPDREP,IDPOS,
     &             LLPSVAR,LLPSPRE,IPPOS)
      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!         4.            RETURN
!                       ------

      RETURN
      END SUBROUTINE TOVSTHPW
