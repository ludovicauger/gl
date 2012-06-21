SUBROUTINE PILOTOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
                    &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
                    &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
                    &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
                    &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
                    &KDIM1,KDIM2,KVLENO,&
                    &PCMAREP,KCMAREP                         )

!**** SUBROUTINE PILOTOUT - PROCESS OUTPUT CMA PILOT REPORT

!        D. VASILJEVIC     ECMWF     27/10/94

!     PURPOSE
!     -------

!        PROCESS OUTPUT PILOT REPORT

!**   INTERFACE
!     ---------

!        CALL PILOTOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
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
!            KTDLSTI = NON EXPANDED BUFR DESCRIPTORS
!            KTDLENI = LEN. OF KTDLST
!            KTDEXPI = EXPANDED BUFR DESCRIPTORS
!            KTDEXLI = LEN. OF KTDEXP
!            KTDLSTO = NON EXPANDED BUFR DESCRIPTORS
!            KTDLENO = LEN. OF KTDLST
!            KTDEXPO = EXPANDED BUFR DESCRIPTORS
!            KTDEXLO = LEN. OF KTDEXP
!            PVALUES = EXPANDED BUFR VALUES
!            CDNAMES = EXPANDED BUFR NAMES
!            CDUNITS = EXPANDED BUFR UNITS
!            CDVALS  = EXPANDED BUFR CHARACTER VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            KVLENO  = VALUES ARRAY LEN.
!            PCMAREP = CMA REPORT
!            KCMAREP = CMA REPORT

!        PILOTOUT IS CALLED BY SUBROUTINE SCANCMA

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR FEEDBACK PILOT RECORD
!     IS BUILT UP FROM THE CMA REPORT.


!     EXTERNALS
!     ---------

!        REPEVST  - REPORT EVENTS/STATUS
!        FINADDM  - FIND/ADD CMA REPORT ANAL. VARIABLES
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

REAL_B ::PVALUES(NPVALS     ),PCMAREP(NMXCRL     )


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

!    1,IPOS    (       JPELEM)
!-   change it to automatic array  
 &,IPOS    (       NPELEM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAVAR, IDPOS, ILVPOS, IPOSLN, IPPOS, IRPLEN, J, KBP, KVAL, KVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDELAY, LLEMPTY, LLNWBITM, LLPSPRE, LLPSVAR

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


!*          1.2.1       NO. ANALYSIS VARIABLES

IAVAR  = 3

!*          1.2.2       PSOITION ARRAY LEN.

IPOSLN = NPELEM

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
DO J=1,KTDEXLI
  IF(KTDEXPI(J) == 031001.OR.KTDEXPI(J) == 031002    ) THEN
    IDPOS = IDPOS + 1
    KDATA(IDPOS) = NINT(PVALUES(J))
  ENDIF
ENDDO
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
!        WRITE(NOUT,'(''0SUBROUTINE PILOTOUT:'')')
!        WRITE(NOUT,'('' EMPTY (NO BODY) CMA REPORT'')')
!        WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
!        WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
  GO TO 4
ENDIF

!*          3.2.2       FIND/ADD IT TO BUFR FEEDBACK REPORT

LLEMPTY = .FALSE.
CALL FINADDM('PILOT',PCMAREP,KCMAREP,&
             &KTDLSTO,NPELEM,KTDLENO,&
             &PVALUES,NPVALS,KVLENO,&
             &IPOS,IPOSLN,IDPOS,&
             &IAVAR,ILVPOS,&
             &KDATA,NPDREP,&
             &ZCENTRE,ZAPLIC,&
             &LLEMPTY                )
IF(LLEMPTY)                                    THEN
!        WRITE(NOUT,'(''0SUBROUTINE PILOTOUT:'')')
!        WRITE(NOUT,'('' CMA REPORT DOES NOT CONTAIN ANY VARIABLES'')')
!        WRITE(NOUT,'('' LATITUDE = '',F10.2)') ZLAT
!        WRITE(NOUT,'('' LONGITUDE= '',F10.2)') ZLON
  GO TO 4
ELSE
  LDTAKEN = .TRUE.
ENDIF

!*          3.3         DATUM QUALITY CONTROL, EVENTS AND DIFFERENCES


!*          3.3.1       CONSTRUCT THE BUFR DESCRIPTORS AND VALUES FOR
!                       3D/4D ANALYSIS DATUM:
!                       1. ERROR STATISTICS
!                       2. QUALITY CONTROL
!                       3. DATUM EVENTS
!                       4. DIFFERENCES

LLDELAY = .TRUE.
IPPOS   = 0
LLPSVAR = .FALSE.
LLPSPRE = .FALSE.
LLNWBITM= .TRUE.
CALL DATESFD(ZCENTRE,ZAPLIC,&
             &PCMAREP,KCMAREP,LLNWBITM,&
             &KTDLSTO,NPELEM,KTDLENO,PVALUES,NPVALS,KVLENO,&
             &IPOS,ILVPOS,LLDELAY,KDATA,NPDREP,IDPOS,&
             &LLPSVAR,LLPSPRE,IPPOS)
LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!         4.            RETURN
!                       ------

4 CONTINUE
RETURN
END SUBROUTINE PILOTOUT
