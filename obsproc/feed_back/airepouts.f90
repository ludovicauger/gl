      SUBROUTINE AIREPOUTS(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &                     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY, 
     &                     KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                     KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                     PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &                     KDIM1,KDIM2,KVLENO,
     &                     PCMAREP,KCMAREP                         )

!**** SUBROUTINE AIREPOUTS - PROCESS OUTPUT CMA AIREP REPORT

!        D. VASILJEVIC     ECMWF     27/10/94

!     PURPOSE
!     -------

!        PROCESS OUTPUT AIREP REPORT

!**   INTERFACE
!     ---------

!        CALL AIREPOUTS(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
!                       KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY, 
!                       KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
!                       KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
!                       PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
!                       KDIM1,KDIM2,KVLENO,
!                       PCMAREP,KCMAREP                         )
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

!        AIREPOUTS IS CALLED BY SUBROUTINE AIREPOUT

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, HE BUFR FEEDBACK AIREP RECORD 
!     IS BUILT UP FROM THE CMA REPORT.


!     EXTERNALS
!     ---------

!        REPEVST  - REPORT EVENTS/STATUS
!        FINSINP  - FIND SINGLE LEVEL CMA REPORT ANAL. VARIABLES POS.
!        ADDAVAR  - ADD ANALYSIS VARIABLES ONTO BUFR FEEDBACK REPORT
!        DATESFD  - VARIATIONAL ANALYSIS QC INFO. AND DIFFERENCES

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,
     &            NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,
     &            NPDREP
      USE YOMCMA   , ONLY : NMXCRL
      USE YOMNUMC  , ONLY : RDEGREE  ,NMDX     ,RMDB     ,RMDI     ,
     &            RG
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMLAT   ,NCMLON   ,
     &            NCMBLN
      USE YOMCMBDY , ONLY : NCMVCO   ,NCMPPP   ,NCMVNM   ,NCMVAR
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNMCOD , ONLY : NHEIGVC
      USE YOMGLP   , ONLY : L3DVAR
      USE YOMFDBAC , ONLY : LFBREVST ,LFBREVE1 ,LFBREVE2 ,LFBRSTAT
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

     & ,IPOS    (            4)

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

      IAVAR  = 4

!*          1.2.2       POSITION ARRAY LEN.

      IPOSLN = 4

!*          1.2.3       ORIGINATING CENTRE AND APPLICATION

      ZCENTRE= 98.
      IF(L3DVAR)       THEN
        ZAPLIC=61.
      ELSE
        ZAPLIC=65.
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
!        WRITE(NOUT,'(''0SUBROUTINE AIREPOUTS:'')')
!        WRITE(NOUT,'('' EMPTY (NO BODY) CMA REPORT'')')
!        WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
!        WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
!       GO TO 4
!     ENDIF

!*          3.2.2       FIND VARIABLE POSITIONS IN CMA REPORT

      IDPR    = 0
      LLPSPRE = .FALSE.
!     CALL FINSINP(PCMAREP,KCMAREP,LLPSPRE,IPPOS,
!    &             IPOS,IPOSLN,IDPR)
!
      IPPOS   = NMDX
!
      IPOS(1) = NMDX
      IPOS(2) = NMDX
      IPOS(3) = NMDX
      IPOS(4) = NMDX
!
      IPPPPOS = 0
!
      IPZZPOS = 0
      IPUUPOS = 0
      IPVVPOS = 0
      IPTTPOS = 0
!
      ISTART = KCMAREP(NCMHLN)
      IEND   = KCMAREP(NCMRLN) - 1
      ISKIP  = MAX(1,KCMAREP(NCMBLN))
      DO J=ISTART,IEND,ISKIP

!*          3.2.2.1     U COMPONENT

        IF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  1)    ) THEN
          IPOS(1) = J
          IDPR    = IDPR+1
          IPUUPOS = J

!*          3.2.2.2     V COMPONENT

        ELSEIF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  2)) THEN
          IPOS(2) = J
          IDPR    = IDPR+1
          IPVVPOS = J

!*          3.2.2.3     Z

        ELSEIF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  3)) THEN
          IPOS(3) = J
          IDPR    = IDPR+1
          IPZZPOS = J

!*          3.2.2.4     T

        ELSEIF(KCMAREP(J+NCMVNM).EQ.NVNUMB(  8)) THEN
          IPOS(4) = J
          IDPR    = IDPR+1
          IPTTPOS = J
        ENDIF
      ENDDO

!*          3.2.2.5     DECIDE WHICH PRESSURE TO TAKE

      LLPSPRE = .FALSE.  
      IF(    IPZZPOS.NE.0)      THEN
        IPPOS = IPZZPOS
      ELSEIF(IPUUPOS.NE.0)      THEN
        IPPOS = IPUUPOS
      ELSEIF(IPVVPOS.NE.0)      THEN
        IPPOS = IPVVPOS
      ELSEIF(IPTTPOS.NE.0)      THEN
        IPPOS = IPTTPOS
      ENDIF

!*          3.2.3       IF THE CMA REPORT DOES NOT CONTAIN ANY
!                       VARIABLES, SKIP IT

!     IF(IDPR.EQ.0)                                  THEN
!        WRITE(NOUT,'(''0SUBROUTINE AIREPOUTS:'')')
!        WRITE(NOUT,'('' CMA REPORT DOES NOT CONTAIN ANY VARIABLES'')')
!        WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
!        WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
!       GO TO 4
!     ENDIF

!*          3.2.4       ADD IT TO BUFR FEEDBACK REPORT

!     CALL ADDAVAR('AIREP',PCMAREP,KCMAREP,LLPSPRE,
!    &             KTDLSTO,NPELEM,KTDLENO,KTDEXPI,KTDEXLI,
!    &             PVALUES,NPVALS,KVLENO,
!    &             IPOS,IPOSLN,IPPOS,
!    &             IAVAR,
!    &             ZCENTRE,ZAPLIC              )

!*          3.2.4.1     INCREASE NO. OF ANALYSIS VARS BY ONE (DUE TO P)

      IAVARA = IAVAR + 1

!*          3.2.4.2     BUFR DESCRIPTORS

      KTDLSTO(KTDLENO+1)=235000
      KTDLSTO(KTDLENO+2)=001031
      KTDLSTO(KTDLENO+3)=001032
      KTDLSTO(KTDLENO+4)=007004
      KTDLSTO(KTDLENO+5)=011003
      KTDLSTO(KTDLENO+6)=011004
      KTDLSTO(KTDLENO+7)=010195
      KTDLSTO(KTDLENO+8)=012001
      KTDLENO=KTDLENO+IAVARA+3

!*          3.2.4.3     CANCEL BACKWARD DATA REFERENCE, GENERATING
!                       CENTRE AND APPLICATION

      PVALUES(KVLENO+1)=RMDB
      PVALUES(KVLENO+2)=ZCENTRE
      PVALUES(KVLENO+3)=ZAPLIC

!*          3.2.4.4     PRESSURE, U, V, HEIGHT, TEMPERATURE

      IOFFSET    = 4

!*          3.2.4.4.1   PRESSURE

      IF(IPPOS.NE.0.AND.
     &   IPPOS.NE.NMDX  )           THEN
        ZPRESAU = PCMAREP(IPPOS+NCMPPP)
        IF(ZPRESAU.EQ.RMDI)             THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE AIREPOUTS'')')
          WRITE(NOUT,'('' PRESSURE (VERTICAL REFERENCE NOT'',
     &     '' AVAILABLE'')')
          CALL ENDRUN
        ENDIF
!!!!!! FUDGE IT FOR HEIGHT AS VERTICAL COORDINATE (FOR NOW)
        IF(KCMAREP(IPPOS+NCMVCO).EQ.NHEIGVC)   THEN
          ZHEAUX = PCMAREP(IPPOS+NCMPPP)
          CALL Z2PICAO(ZHEAUX,ZPRESAU)
          ZPRESAU = ZPRESAU * 100.
          PVALUES(KVLENO+IOFFSET+3) = ZHEAUX
          IPOS(3) = NMDX
        ENDIF
        PVALUES(KVLENO+IOFFSET  ) = ZPRESAU
      ELSE
        PVALUES(KVLENO+IOFFSET  ) = RMDB
      ENDIF

!*          3.2.4.4.2   U (JVAR=1),
!                       V (     2),
!                       Z (     3),
!                       T (     4),

      DO JVAR=1,IAVAR
        IF(IPOS(JVAR).NE.0.AND.
     &     IPOS(JVAR).NE.NMDX) THEN
          ZVALO = PCMAREP(IPOS(JVAR)+NCMVAR)
          IF(KCMAREP(IPOS(JVAR)+NCMVNM).EQ.NVNUMB(  3)) THEN
            IF(ZVALO.NE.RMDI)                                    THEN
              ZVALO = ZVALO / RG
            ENDIF
          ENDIF
          PVALUES(KVLENO+IOFFSET+JVAR) = ZVALO
        ELSE
          PVALUES(KVLENO+IOFFSET+JVAR) = RMDB
        ENDIF
      ENDDO

!*          3.2.4.4.3   UPDATE LEVEL NO.
 
      KVLENO=KVLENO+IAVAR+IOFFSET
      LDTAKEN = .TRUE.

!*          3.3         DATUM QUALITY CONTROL, EVENTS AND DIFFERENCES


!*          3.3.1       CONSTRUCT THE BUFR DESCRIPTORS AND VALUES FOR
!                       3D/4D ANALYSIS DATUM:
!                       1. ERROR STATISTICS
!                       2. QUALITY CONTROL
!                       3. EVENTS
!                       4. DIFFERENCES

      LLDELAY = .FALSE.
      IDPOS   = 1
      LLPSVAR = .FALSE.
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
      END SUBROUTINE AIREPOUTS
