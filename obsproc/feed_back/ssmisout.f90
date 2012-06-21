      SUBROUTINE SSMISOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY, 
     &                    KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                    KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                    PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &                    KDIM1,KDIM2,KVLENO,
     &                    PCMAREP,KCMAREP                         )

!**** SUBROUTINE SSMISOUT - PROCESS OUTPUT CMA SSMI REPORT

!        D. VASILJEVIC     ECMWF     27/10/94

!     PURPOSE
!     -------

!        PROCESS OUTPUT CMA SSMI REPORT

!**   INTERFACE
!     ---------

!        CALL SSMISOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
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

!        SSMISOUT IS CALLED BY SUBROUTINE SCANCMA

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR FEEDBACK SSMI RECORD 
!     IS BUILT UP FROM THE CMA REPORT.


!     EXTERNALS
!     ---------

!        PRSSMIFB - PRESSMI FEEDBACK
!        REPEVST  - REPORT EVENTS/STATUS
!        DATESFD  - VARIATIONAL ANALYSIS QC INFO. AND DIFFERENCESE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,
     &            NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,
     &            NPDREP
      USE YOMCMA   , ONLY : NMXCRL   ,NMXSSMCH
      USE YOMNUMC  , ONLY : NMDX     ,RADIANS  ,RDEGREE  ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDB     ,EPSMAC
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMLAT   ,
     &            NCMLON
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVAR   ,NCMFBL   ,NCMRBLN  ,
     &            NCMSSRB  ,NCMSSRDE
      USE YOMGLP   , ONLY : L3DVAR
      USE YOMFDBAC , ONLY : LFBREVST ,LFBREVE1 ,LFBREVE2 ,LFBRSTAT ,
     &            LPRESSFB ,LNEWSTSPD,LPRESSFD ,LPRESSBI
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

     & ,IPOS    (NMXSSMCH     )

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             PRESET
!                       ------


!*          1.1         LOCAL VARIABLES

      ZLAT     = PCMAREP(NCMLAT)*RDEGREE
      ZLON     = PCMAREP(NCMLON)*RDEGREE

!*          1.2         ORIGINATING CENTRE AND APPLICATION

      ZCENTRE= 98.
      IF(L3DVAR)       THEN
        ZAPLIC=61.
      ELSE
        ZAPLIC=65.
      ENDIF

!*          1.3         DESCRIPTOR

      WRITE(CLDESC1,'(''101'',I3.3)') NMXSSMCH
      READ (CLDESC1,'(I6.6)')         IAUXDES1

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


!*          3.0         "PRESSMI" FEEDBACK

      IF(LPRESSFB)               THEN
        CALL PRSSMIFB(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &   KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &   KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &   PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &   KDIM1,KDIM2,KVLENO,
     &   PCMAREP,KCMAREP                         )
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

!*          3.1.3       REPORT DONE SWITCH

        LDTAKEN = .TRUE.
      ENDIF

!*          3.2         ANALYSIS VARIABLES

      IRPLEN = KCMAREP(NCMRLN)

!*          3.2.1       BRIGHTNESS TEMPERATURES


!*          3.2.1.0     NO. ANALYSIS VARIABLES AND POSITION ARRAY LEN.

      IAVAR  = NMXSSMCH
      IPOSLN = NMXSSMCH
      DO J0 = 1 , IPOSLN
        IPOS(J0) = NMDX
      ENDDO

!*          3.2.1.1     COUNT AND CROSS-CHECK THEM

      ICOUNBT =0
      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 50))      THEN
          ICOUNBT  = ICOUNBT + 1
        ENDIF
      ENDDO

      IF(ICOUNBT.GT.IAVAR)    THEN
        WRITE(NOUT,'(''0ERROR SUBROUTINE SSMISOUT'')')
        WRITE(NOUT,'('' TOO MANY BRIGHTNESS TEMPERATURES'')')
        CALL ENDRUN
      ENDIF

!*          3.2.1.2     BUFR FEEDBACK REPORT DESCRIPTORS AND
!                       SOME VALUES

      KTDLSTO(KTDLENO+ 1)=235000
      KTDLSTO(KTDLENO+ 2)=001031
      KTDLSTO(KTDLENO+ 3)=001032
      KTDLSTO(KTDLENO+ 4)=IAUXDES1
!     KTDLSTO(KTDLENO+ 4)=101007
      KTDLSTO(KTDLENO+ 5)=012062
      KTDLENO=KTDLENO+5

      PVALUES(KVLENO+1) = RMDB
      PVALUES(KVLENO+2) = ZCENTRE
      PVALUES(KVLENO+3) = ZAPLIC
      KVLENO=KVLENO+3

!*          3.2.1.3     BRIGHTNESS TEMPERATURES EXTRACTION

      IBTCOUNT=0
      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 50))      THEN
          IBTCOUNT = IBTCOUNT + 1
          IPOS (IBTCOUNT) = J
        ENDIF
      ENDDO

!*          3.2.1.4     ADD BRIGHTNESS TEMPERATURESS

      DO JVA = 1 , IAVAR
        IF(IPOS(JVA).NE.NMDX)                        THEN 
          ZVALUE = PCMAREP(IPOS(JVA)+NCMVAR)
          PVALUES(KVLENO+1) = ZVALUE
        ELSE
          PVALUES(KVLENO+1) = RMDB
        ENDIF
        KVLENO = KVLENO + 1
      ENDDO

!*          3.2.1.5     DATUM QC, EVENTS, DIFFERENCES AND ERRORS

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

!*          3.2.1.6     NEW STYLE PRESSMI DIFFERENCES

      IF(LPRESSFB.AND.LNEWSTSPD)   THEN
        IF(LPRESSBI.OR.LPRESSFD)     THEN

!*          3.2.1.6.1   DEVIATIONS

          DO JPDIF = 1 , 2

!*          3.2.1.6.1.1 'FINAL' DEPARTURE

            IF(JPDIF.EQ.          1)     THEN
              IF(LPRESSFD)                  THEN
                ZPRESAPL = 80.
                IPOINTDE = NCMFBL + NCMRBLN + NCMSSRDE
              ELSE
                GO TO 32161
              ENDIF

!*          3.2.1.6.1.2 ESTIMATED STD


            ELSEIF(JPDIF.EQ.     2)     THEN
              IF(LPRESSBI)                 THEN
                ZPRESAPL = 82.
                IPOINTDE = NCMFBL + NCMRBLN + NCMSSRB
              ELSE
                GO TO 32161
              ENDIF
            ENDIF

!*          3.2.1.6.1.3 DO IT

            ZAPLDEPT = 32.
            LLDELAY  = .FALSE.
            IDPOS    = 1
            CALL PRESSMIDF(ZCENTRE,ZPRESAPL,ZAPLDEPT,LLNWBITM,
     &          PCMAREP,KCMAREP,IPOINTDE,
     &          KTDLSTO,NPELEM,KTDLENO,PVALUES,NPVALS,
     &          KVLENO,IPOS,IAVAR,LLDELAY,KDATA,NPDREP,IDPOS  )

!*          3.2.1.6.1.4 CLOSE THE LOOP

32161     CONTINUE
          ENDDO
        ENDIF
      ENDIF

!*          3.2.2       OTHER VARIABLES (PWC, WIND SPEED, CLOUD LIQUID
!                       WATER)


!*          3.2.2.0     NO. ANALYSIS VARIABLES AND POSITION ARRAY LEN.

      IAVAR  = 3
      IPOSLN = 3
      DO J0 = 1 , IPOSLN
        IPOS(J0) = NMDX
      ENDDO

!*          3.2.2.1     COUNT AND CROSS-CHECK  THEM

      ICOUNPW =0
      ICOUNWS =0
      ICOUNCL =0
      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  6))      THEN
          ICOUNPW  = ICOUNPW + 1
        ELSEIF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 60)) THEN
          ICOUNCL  = ICOUNCL + 1
        ELSEIF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 49)) THEN
          ICOUNWS  = ICOUNWS + 1
        ENDIF
      ENDDO

      ITOTVAR = ICOUNPW + ICOUNWS + ICOUNCL
      IF(ITOTVAR.GT.IAVAR)    THEN
        WRITE(NOUT,'(''0ERROR SUBROUTINE SSMISOUT'')')
        WRITE(NOUT,'('' TOO MANY VARIABLES'')')
        CALL ENDRUN
      ENDIF
      IF(ICOUNPW.GT.1)    THEN
        WRITE(NOUT,'(''0ERROR SUBROUTINE SSMISOUT'')')
        WRITE(NOUT,'('' TOO MANY PWC VARIABLES'')')
        CALL ENDRUN
      ENDIF
      IF(ICOUNWS.GT.1)    THEN
        WRITE(NOUT,'(''0ERROR SUBROUTINE SSMISOUT'')')
        WRITE(NOUT,'('' TOO MANY WIND SPEED VARIABLES'')')
        CALL ENDRUN
      ENDIF
      IF(ICOUNCL.GT.1)    THEN
        WRITE(NOUT,'(''0ERROR SUBROUTINE SSMISOUT'')')
        WRITE(NOUT,'('' TOO MANY CLOUD LIQUID WATAR VARIABLES'')')
        CALL ENDRUN
      ENDIF

!*          3.2.2.2     BUFR FEEDBACK REPORT DESCRIPTORS AND
!                       SOME VALUES

      KTDLSTO(KTDLENO+ 1)=235000
      KTDLSTO(KTDLENO+ 2)=001031
      KTDLSTO(KTDLENO+ 3)=001032
      KTDLSTO(KTDLENO+ 4)=201141
      KTDLSTO(KTDLENO+ 5)=202132
      KTDLSTO(KTDLENO+ 6)=013016
      KTDLSTO(KTDLENO+ 7)=202000
      KTDLSTO(KTDLENO+ 8)=201000
      KTDLSTO(KTDLENO+ 9)=013205
      KTDLSTO(KTDLENO+10)=011012
      KTDLENO=KTDLENO+10

      PVALUES(KVLENO+1) = RMDB
      PVALUES(KVLENO+2) = ZCENTRE
      PVALUES(KVLENO+3) = ZAPLIC
      KVLENO=KVLENO+3

!*          3.2.2.3     VARIABLE EXTRACTION

      DO J = KCMAREP(NCMHLN),IRPLEN-1,KCMAREP(NCMBLN )
        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  6))      THEN
          IPOS (1) = J
        ELSEIF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 60)) THEN
          IPOS (2) = J
        ELSEIF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 49)) THEN
          IPOS (3) = J
        ENDIF
      ENDDO

!*          3.2.2.4     ADD THEM

      DO JVA = 1 , IAVAR
        IF(IPOS(JVA).NE.NMDX)                        THEN 
          ZVALUE = PCMAREP(IPOS(JVA)+NCMVAR)
          PVALUES(KVLENO+1) = ZVALUE
        ELSE
          PVALUES(KVLENO+1) = RMDB
        ENDIF
        KVLENO = KVLENO + 1
      ENDDO

!*          3.2.2.5     DATUM QC, EVENTS, DIFFERENCES AND ERRORS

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

!*          3.2.3       REPORT DONE SWITCH

      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!         4.            RETURN
!                       ------

      RETURN
      END SUBROUTINE SSMISOUT
