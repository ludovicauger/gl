      SUBROUTINE SCATSOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY, 
     &                    KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                    KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                    PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &                    KDIM1,KDIM2,KVLENO,
     &                    PCMAREP,KCMAREP                         )

!**** SUBROUTINE SCATSOUT - PROCESS OUTPUT CMA SCAT. REPORT

!        D. VASILJEVIC     ECMWF     27/10/94

!     PURPOSE
!     -------

!        PROCESS OUTPUT CMA SCAT. REPORT

!**   INTERFACE
!     ---------

!        CALL SCATSOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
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
!            KVLENO  = VALUES ARRAY LEN
!            PCMAREP = CMA REPORT
!            KCMAREP = CMA REPORT

!        SCATSOUT IS CALLED BY SUBROUTINE SCANCMA

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR FEEDBACK SCAT. RECORD 
!     IS BUILT UP FROM THE CMA REPORT.


!     EXTERNALS
!     ---------

!        REPEVST  - REPORT EVENTS/STATUS
!        FINSINP  - FIND SINGLE LEVEL CMA REPORT ANAL. VARIABLES POS.
!        ADDAVAR  - ADD ANALYSIS VARIABLES ONTO BUFR FEEDBACK REPORT
!        DATESFD  - VARIATIONAL ANALYSIS QC INFO. AND DIFFERENCESE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,
     &            NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,
     &            NPDREP
      USE YOMCMA   , ONLY : NMXCRL
      USE YOMNUMC  , ONLY : NMDX     ,RADIANS  ,RDEGREE  ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDB     ,RMDI     ,EPSMAC
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMLAT   ,
     &            NCMLON
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVAR
      USE YOMGLP   , ONLY : L3DVAR
      USE YOMFDBAC , ONLY : LFBREVST ,LFBREVE1 ,LFBREVE2 ,LFBRSTAT ,
     &            LPRESCFB
      USE YOMVNMB  , ONLY : NVNUMB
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

     & ,IPOS    (            7)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             PRESET
!                       ------


!*          1.1         PRESET LOCAL VARIABLES

      ZLAT     = PCMAREP(NCMLAT)*RDEGREE
      ZLON     = PCMAREP(NCMLON)*RDEGREE

!*          1.2         VARIOUS PRESETS


!*          1.2.1       NO. ANALYSIS VARIABLES

      IAVAR  = 7

!*          1.2.2       POSITION ARRAY LEN.

      IPOSLN = 7
      DO J0 = 1 , IPOSLN
        IPOS(J0) = NMDX
      ENDDO

!*          1.2.3       ORIGINATING CENTRE AND APPLICATION

      ZCENTRE= 98.
      IF(L3DVAR)       THEN
        ZAPLIC=61.
      ELSE
        ZAPLIC=65.
      ENDIF

!*          1.2.4       NO. OF: SIGMA 0, WIND COMPONENTS

      INOSI0 = 3
      INOWIN = 2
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


!*          3.0         "PRESCAT" FEEDBACK

      IF(LPRESCFB)               THEN
        CALL PRESCAFB(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &   KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &   KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &   PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &   KDIM1,KDIM2,KVLENO,
     &   PCMAREP,KCMAREP                         )
        LDTAKEN = .TRUE.
      ENDIF

!*          3.1         ANALYSIS REPORT EVENTS AND STATUS

      IF(LFBREVST.AND.
     &   (LFBREVE1.OR.
     &    LFBREVE2.OR.
     &    LFBRSTAT    ))    THEN

!*          3.1.1       APPLICATION

        IF(L3DVAR)       THEN
          ZAPLEVST = 60.
        ELSE
          ZAPLEVST = 64.
        ENDIF

!*          3.1.2       FEEDBACK

        CALL REPEVST(ZCENTRE,ZAPLIC,ZAPLEVST,
     &   PCMAREP,KCMAREP,
     &   KTDLSTO,NPELEM,KTDLENO,PVALUES,NPVALS,KVLENO)
        LDTAKEN = .TRUE.
      ENDIF

!*          3.2         ANALYSIS VARIABLES


!*          3.2.1       CHECK IF BODY PRESENT (SHORT CMA REPORT)

      IRPLEN = KCMAREP(NCMRLN)
!     IF(IRPLEN.EQ.KCMAREP(NCMHLN))                  THEN
!        WRITE(NOUT,'(''0SUBROUTINE SCATSOUT:'')')
!        WRITE(NOUT,'('' EMPTY (NO BODY) CMA REPORT'')')
!        WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
!        WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
!     ENDIF

!*          3.2.2       SEE IF VARIABLES PRESENT

      IS0COUNT=0
      IUCOUNT =0
      IVCOUNT =0
      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 53))      THEN
          IS0COUNT = IS0COUNT + 1
        ENDIF
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 61))      THEN
          IVCOUNT  = IVCOUNT + 1
        ENDIF
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 62))      THEN
          IUCOUNT  = IUCOUNT + 1
        ENDIF
      ENDDO
      IF(IS0COUNT.GT.INOSI0)                    THEN
        WRITE(NOUT,'(''0SUBROUTINE SCATSOUT:'')')
        WRITE(NOUT,'('' TOO MANY SIGMA 0 '')')
        WRITE(NOUT,'('' INOSI0  = '',I10)') INOSI0
        WRITE(NOUT,'('' IS0COUNT= '',I10)') IS0COUNT
        CALL ENDRUN
      ENDIF        
      IF(IUCOUNT .GT.INOWIN)                    THEN
        WRITE(NOUT,'(''0SUBROUTINE SCATSOUT:'')')
        WRITE(NOUT,'('' TOO MANY U COMPONENTS '')')
        WRITE(NOUT,'('' INOWIN  = '',I10)') INOWIN
        WRITE(NOUT,'('' IUCOUNT = '',I10)') IUCOUNT
        CALL ENDRUN
      ENDIF        
      IF(IVCOUNT .GT.INOWIN)                    THEN
        WRITE(NOUT,'(''0SUBROUTINE SCATSOUT:'')')
        WRITE(NOUT,'('' TOO MANY V COMPONENTS '')')
        WRITE(NOUT,'('' INOWIN  = '',I10)') INOWIN
        WRITE(NOUT,'('' IVCOUNT = '',I10)') IVCOUNT
        CALL ENDRUN
      ENDIF        
      IF(IUCOUNT .NE.IVCOUNT)                   THEN
        WRITE(NOUT,'(''0SUBROUTINE SCATSOUT:'')')
        WRITE(NOUT,'('' NOT THE SAME NO. OF WIND COMPONENTS '')')
        WRITE(NOUT,'('' INOWIN  = '',I10)') INOWIN
        WRITE(NOUT,'('' IUCOUNT = '',I10)') IUCOUNT
        WRITE(NOUT,'('' IVCOUNT = '',I10)') IVCOUNT
        CALL ENDRUN
      ENDIF        

!*          3.2.3       SEE IF CMA REPORT CONTAINS ANY
!                       VARIABLES
!     IF(IS0COUNT.EQ.0.AND.
!    1   IUCOUNT .EQ.0.AND.
!    2   IVCOUNT .EQ.0.    )                    THEN
!        WRITE(NOUT,'(''0SUBROUTINE SCATSOUT:'')')
!        WRITE(NOUT,'('' CMA REPORT DOES NOT CONTAIN ANY VARIABLES'')')
!        WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
!        WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
!        GO TO 4
!     ENDIF

!*          3.2.4       ADD IT TO BUFR FEEDBACK REPORT

      KTDLSTO(KTDLENO+ 1)=235000
      KTDLSTO(KTDLENO+ 2)=001031
      KTDLSTO(KTDLENO+ 3)=001032
      KTDLSTO(KTDLENO+ 4)=101003
      KTDLSTO(KTDLENO+ 5)=021192
      KTDLSTO(KTDLENO+ 6)=102002
      KTDLSTO(KTDLENO+ 7)=011192
      KTDLSTO(KTDLENO+ 8)=011193
      KTDLENO=KTDLENO+8

      PVALUES(KVLENO+1) = RMDB
      PVALUES(KVLENO+2) = ZCENTRE
      PVALUES(KVLENO+3) = ZAPLIC
      KVLENO=KVLENO+3

!*          3.2.5       SIGMA 0 EXTRACTION

      IS0COUNT=0
      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 53))      THEN
          IS0COUNT = IS0COUNT + 1
          IPOS (IS0COUNT) = J
        ENDIF
      ENDDO

!*          3.2.6       WIND COMPONENTS EXTRACTION

      IUCOUNT=0
      IVCOUNT=0
      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 61))      THEN
          IVCOUNT = IVCOUNT + 1
          IPOS (INOSI0+IUCOUNT+IVCOUNT) = J
        ELSEIF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 62)) THEN
          IUCOUNT = IUCOUNT + 1
          IPOS (INOSI0+IVCOUNT+IUCOUNT)= J
        ENDIF
      ENDDO

!*          3.2.7       STORE SIGMA0 AND WINDS

      DO JVA = 1 , IAVAR
        IF(IPOS(JVA).NE.NMDX)                        THEN 
          ZVALUE = PCMAREP(IPOS(JVA)+NCMVAR)
          IF(KCMAREP(IPOS(JVA)+NCMVNM).EQ.NVNUMB( 53)) THEN
            IF(ZVALUE.NE.RMDI)                           THEN
              ZVALUE = 10.*LOG10(ZVALUE)
            ENDIF
          ENDIF
          PVALUES(KVLENO+1) = ZVALUE
        ELSE
          PVALUES(KVLENO+1) = RMDB
        ENDIF
        KVLENO = KVLENO + 1
      ENDDO

!*          3.3         DATUM QUALITY CONTROL, EVENTS AND DIFFERENCES


!*          3.3.1       CONSTRUCT THE BUFR DESCRIPTORS AND VALUES FOR
!                       3D/4D ANALYSIS DATUM:
!                       1. ERROR STATISTICS
!                       2. QUALITY CONTROL
!                       3. DATUM EVENTS
!                       4. DIFFERENCES

      LLDELAY = .FALSE.
      IDPOS   = 1
      LLPSVAR = .FALSE.
      LLPSPRE =.FALSE.
      IPPOS   = 0
      LLNWBITM= .TRUE.
      CALL DATESFD(ZCENTRE,ZAPLIC,
     &             PCMAREP,KCMAREP,LLNWBITM,
     &             KTDLSTO,NPELEM,KTDLENO,PVALUES,NPVALS,KVLENO,
     &             IPOS,IAVAR,LLDELAY,KDATA,NPDREP,IDPOS,
     &             LLPSVAR,LLPSPRE,IPPOS)
      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!         4.            RETURN
!                       ------

 4    CONTINUE
      RETURN
      END SUBROUTINE SCATSOUT
