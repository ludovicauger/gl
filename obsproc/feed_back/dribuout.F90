SUBROUTINE DRIBUOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
                    &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
                    &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
                    &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
                    &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
                    &KDIM1,KDIM2,KVLENO,&
                    &PCMAREP,KCMAREP                         )

!**** SUBROUTINE DRIBUOUT - PROCESS OUTPUT CMA DRIBU REPORT

!        D. VASILJEVIC     ECMWF     27/10/94

!     PURPOSE
!     -------

!        PROCESS OUTPUT DRIBU REPORT

!**   INTERFACE
!     ---------

!        CALL DRIBUOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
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

!        DRIBUOUT IS CALLED BY SUBROUTINE SCANCMA

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR FEEDBACK DRIBU RECORD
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


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,&
            &NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,&
            &NPDREP
USE YOMCMA   , ONLY : NMXCRL
USE YOMNUMC  , ONLY : RADIANS  ,RDEGREE  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,EPSMAC
USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMLAT   ,NCMLON
USE YOMGLP   , ONLY : L3DVAR
USE YOMFDBAC , ONLY : LFBREVST ,LFBREVE1 ,LFBREVE2 ,LFBRSTAT
USE YOMIOD   , ONLY : NOUT


!-----------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBCDTYP
INTEGER_M :: KBOBTYP
INTEGER_M :: KCCDTYP
INTEGER_M :: KCOBTYP
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KTDEXLI
INTEGER_M :: KTDEXLO
INTEGER_M :: KTDLENI
INTEGER_M :: KTDLENO
INTEGER_M :: KVLENO

!     DUMMY LOGICAL SCALARS
LOGICAL LDTAKEN

CHARACTER*(*)CDNAMES(NPELEM)

!-----------------------------------------------------------------------

CHARACTER*(*)CDUNITS(NPELEM)

!-----------------------------------------------------------------------

CHARACTER*(*)CDVALS (KDIM1,KDIM2)


!-----------------------------------------------------------------------

REAL_B ::PVALUES(KDIM1      ),PCMAREP(NMXCRL     )


!-----------------------------------------------------------------------

INTEGER_M ::&
 &KSUP    (NPSUP        ) , KSEC0  (NPSEC0       ) , KSEC1 (NPSEC1)&
 &,KSEC2   (NPSEC2       ) , KSEC3  (NPSEC3       ) , &
  &KSEC4 (NPSEC4)&
 &,KEY     (NPKEY        )&

 &,KTDLSTI (NPELEM       ) , KTDEXPI(NPELEM       )&
 &,KTDLSTO (NPELEM       ) , KTDEXPO(NPELEM       )&

 &,KDATA   (NPDREP       )&

 &,KCMAREP (NMXCRL       )&

 &,IPOS    (            5)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAVAR, IDPOS, IDPR, IPOSLN, IPPOS, IRPLEN, KBP, KVAL, KVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDELAY, LLNWBITM, LLPSPRE, LLPSVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZAPLEVST, ZAPLIC, ZCENTRE, ZLAT, ZLON

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM



!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             PRESET
!                       ------


!*          1.1         PRESET LOCAL VARIABLES

ZLAT     = PCMAREP(NCMLAT)*RDEGREE
ZLON     = PCMAREP(NCMLON)*RDEGREE

!*          1.2         VARIOUS PRESETS


!*          1.2.1       NO. OF ANALYSIS VARIABLES

IAVAR  = 4

!*          1.2.2       POS. ARRAY LEN.

IPOSLN = 5

!*          1.2.3       ORIGINATING CENTRE AND APPLICATION

ZCENTRE= 98._JPRB
IF(L3DVAR)       THEN
  ZAPLIC = 61._JPRB
ELSE
  ZAPLIC = 65._JPRB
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


!*          3.1         ANALYSIS REPORT FLAGS, EVENTS AND STATUS

IF(LFBREVST.AND.(LFBREVE1.OR.LFBREVE2.OR.LFBRSTAT    ))    THEN

!*          3.1.1       APPLICATION CODE

  IF(L3DVAR)       THEN
    ZAPLEVST = 60._JPRB
  ELSE
    ZAPLEVST = 64._JPRB
  ENDIF

!*          3.1.2       FEEDBACK

  CALL REPEVST(ZCENTRE,ZAPLIC,ZAPLEVST,&
   &PCMAREP,KCMAREP,&
   &KTDLSTO,NPELEM,KTDLENO,PVALUES,NPVALS,KVLENO)
  LDTAKEN = .TRUE.
ENDIF

!*          3.2         ANALYSIS VARIABLES


!*          3.2.1       CHECK IF BODY PRESENT (SHORT CMA REPORT)

IRPLEN = KCMAREP(NCMRLN)
IF(IRPLEN == KCMAREP(NCMHLN))                  THEN
!        WRITE(NOUT,'(''0SUBROUTINE DRIBUOUT:'')')
!        WRITE(NOUT,'('' EMPTY (NO BODY) CMA REPORT'')')
!        WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
!        WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
  GO TO 4
ENDIF

!*          3.2.2       FIND VARIABLE POSITIONS IN CMA REPORT

IDPR    = 0
LLPSPRE = .TRUE.
CALL FINSINP(PCMAREP,KCMAREP,LLPSPRE,IPPOS,IPOS,IPOSLN,IDPR)

!*          3.2.3       IF THE CMA REPORT DOES NOT CONTAIN ANY
!                       VARIABLES, SKIP IT
IF(IDPR == 0)                                  THEN
!        WRITE(NOUT,'(''0SUBROUTINE DRIBUOUT:'')')
!        WRITE(NOUT,'('' CMA REPORT DOES NOT CONTAIN ANY VARIABLES'')')
!        WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
!        WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
  GO TO 4
ENDIF

!*          3.2.4       ADD IT TO BUFR FEEDBACK REPORT

CALL ADDAVAR('DRIBU',PCMAREP,KCMAREP,LLPSPRE,&
             &KTDLSTO,NPELEM,KTDLENO,KTDEXPI,KTDEXLI,&
             &PVALUES,NPVALS,KVLENO,&
             &IPOS,IPOSLN,IPPOS,&
             &IAVAR,&
             &ZCENTRE,ZAPLIC              )
LDTAKEN = .TRUE.

!*          3.3         DATUM QUALITY CONTROL, EVENTS AND DIFFERENCES


!*          3.3.1       CONSTRUCT THE BUFR DESCRIPTORS AND VALUES FOR
!                       3D/4D ANALYSIS DATUM
!                       1. ERROR STATISTICS
!                       2. QUALITY CONTROL
!                       3. EVENTS
!                       4. DIFFERENCES

LLDELAY= .FALSE.
IDPOS  = 1
LLPSVAR = .TRUE.
LLNWBITM= .TRUE.
CALL DATESFD(ZCENTRE,ZAPLIC,&
             &PCMAREP,KCMAREP,LLNWBITM,&
             &KTDLSTO,NPELEM,KTDLENO,PVALUES,NPVALS,KVLENO,&
             &IPOS,IAVAR,LLDELAY,KDATA,NPDREP,IDPOS,&
             &LLPSVAR,LLPSPRE,IPPOS)
LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!         4.            RETURN
!                       ------

4 CONTINUE
RETURN
END SUBROUTINE DRIBUOUT
