      SUBROUTINE PWCOUT  (LDTAKEN,KPWCLAY,
     &                    KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &                    KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                    KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                    PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &                    KDIM1,KDIM2,KVLENO,
     &                    PCMAREP,KCMAREP                         )

!**** SUBROUTINE PWCOUT- PROCESS TOVS (RADIANCE PART)

!        D. VASILJEVIC     ECMWF     18/4/95

!     PURPOSE
!     -------

!        PROCESS TOVS (THICKNESS/PWC) TO PRODUCE BUFR FEEDBACK RECORD

!**   INTERFACE
!     ---------

!        CALL PWCOUT  (LDTAKEN,KPWCLAY,
!                      KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
!                      KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
!                      KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
!                      KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
!                      PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
!                      KDIM1,KDIM2,KVLENO,
!                      PCMAREP,KCMAREP                         )
!     WHERE:
!            LDTAKEN = REPORT TAKEN SWITCH
!            KPWCLAY = NO. OF PWC LAYERS  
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

!        PWCOUT IS CALLED BY SUBROUTINES: HRESTOUT AND TOSAOUT

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR TOVS PWC FEEDBACK
!     RECORD IS BUILT UP FROM THE CMA REPORT.
!        IN ORDER TO PACK MANY REPORTS INTO A SINGLE BUFR RECORD, THEY
!     MUST ALL BE THE SAME LENGTH. ACCORDINGLY, WHENEVER THERE IS A DATA
!     PRESENT INDICATOR ARRAY, ALL VALUES ARE DEFINED TO BE PRESENT,
!     AND THE MISSING DATA INDICATOR IS SUPPLIED WHERE NECESSARY.


!     EXTERNALS
!     ---------

!        ENDRUN  - ERROR EXIT ROUTINE
!        DATESFD - VARIATIONAL ANALYSIS QC INFO. AND DIFFERENCESE

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,
     &            NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,
     &            NPDREP
      USE YOMCMA   , ONLY : NMXCRL
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDX     ,RADIANS  ,RDEGREE  ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDB     ,EPSMAC
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMLAT   ,
     &            NCMLON
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL   ,NCMVAR
      USE YOMGLP   , ONLY : L3DVAR
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDNAMES(NPELEM)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM)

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

     & ,IPOS    (            9)

     & ,IPWPOS  (            3)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!        1.             PRESET
!                       ------


!*          1.1         PRESET LOCAL VARIABLES

      ZLAT     = PCMAREP(NCMLAT)*RDEGREE
      ZLON     = PCMAREP(NCMLON)*RDEGREE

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
!     IF(IRPLEN.EQ.KCMAREP(NCMHLN))                  THEN
!        WRITE(NOUT,'(''0SUBROUTINE PWCOUT:'')')
!        WRITE(NOUT,'('' EMPTY (NO BODY) CMA REPORT'')')
!        WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
!        WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
!     ENDIF

!*          3.2.2       SEE IF PWC PRESENT

      ICOUNPWC = 0
      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  6)) THEN
          ICOUNPWC = ICOUNPWC + 1
        ENDIF
      ENDDO

!*          3.2.3       ADD BUFR DESCRIPTORS

      KTDLSTO(KTDLENO+ 1) = 235000
      KTDLSTO(KTDLENO+ 2) = 001031
      KTDLSTO(KTDLENO+ 3) = 001032
      WRITE(CLDESC,'(''107'',I3.3)') KPWCLAY
      READ (CLDESC,'(I6.6)')         IAUXLAY
      KTDLSTO(KTDLENO+ 4) = IAUXLAY
      KTDLSTO(KTDLENO+ 5) = 007004
      KTDLSTO(KTDLENO+ 6) = 007004
      KTDLSTO(KTDLENO+ 7) = 201135
      KTDLSTO(KTDLENO+ 8) = 202130
      KTDLSTO(KTDLENO+ 9) = 013016
      KTDLSTO(KTDLENO+10) = 202000
      KTDLSTO(KTDLENO+11) = 201000
      KTDLENO=KTDLENO + 11

!*          3.2.4       CANCEL BACKWARD DATA REFERENCE, GENERATING
!                       CENTRE AND APPLICATION
      PVALUES(KVLENO+1) = RMDB
      PVALUES(KVLENO+2) = ZCENTRE
      PVALUES(KVLENO+3) = ZAPLIC
      KVLENO=KVLENO+3

!*          3.2.5       THICKNESS/PWC EXTRACTION

      IPWCOUNT=  0

!*          3.2.5.1     LOOP OVER REPORT

      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  6)) THEN
          IPWCOUNT=IPWCOUNT+1
          IF(IPWCOUNT .GT.KPWCLAY)   THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE PWCOUT'')')
            WRITE(NOUT,'('' TOO MANY PWC LAYERS'')')
            WRITE(NOUT,'('' IPWCOUNT = '',I10)')   KPWCLAY
            WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
            WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
            CALL ENDRUN
          ELSE
            IPWPOS(IPWCOUNT) = J
          ENDIF
        ENDIF
      ENDDO

!*          3.2.5.2     STORE (TOP/BOTTOM PRESSURE) PWC

      DO J=1,KPWCLAY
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

!*          3.3         DATUM ERROR STATISTICS, QUALITY CONTROL,
!                       EVENTS AND DIFFERENCES



!*          3.3.1       CONSTRUCT DATA PRESENT/POINTER ARRAY FOR
!                       ANALYSIS VARIABLES. FOR CHANNELS WHICH ARE
!                       MISSING, SUPPLY THE POSITIVE INTEGER MISSING
!                       DATA INDICATOR, NMDX. WITHIN SUBROUTINE DATESFD,
!                       THESE FIELDS WILL BE RETAINED, BUT WITH MISSING
!                       DATA INDICATORS. THE RECORDS WILL THEN BE A
!                       CONSTANT LENGTH, READY FOR BUFR COMPRESSION

      ILVPOS = KPWCLAY*3
      DO J=1,ILVPOS
        IPOS(J) = 0
      ENDDO

      DO J=1,IPWCOUNT
        IPOS(3*J) = IPWPOS(J)
      ENDDO

      DO J=IPWCOUNT+1,KPWCLAY
        IPOS(3*J) = NMDX
      ENDDO

      LLDELAY = .FALSE.
      IDPOS   = 1
      LLPSVAR =.FALSE.
      LLPSPRE =.FALSE.
      IPPOS   = 0
      LLNWBITM= .TRUE.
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
      END SUBROUTINE PWCOUT
