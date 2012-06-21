SUBROUTINE SATOBOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
                    &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
                    &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
                    &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
                    &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
                    &KDIM1,KDIM2,KVLENO,&
                    &PCMAREP,KCMAREP                         )

!**** SUBROUTINE SATOBOUT - PROCESS OUTPUT CMA SATOB REPORT

!        D. VASILJEVIC     ECMWF     27/10/94

!     PURPOSE
!     -------

!        PROCESS OUTPUT SATOB REPORT

!**   INTERFACE
!     ---------

!        CALL SATOBOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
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

!        SATOBOUT IS CALLED BY SUBROUTINE SCANCMA

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR FEEDBACK SATOB RECORD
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
USE YOMFDBAC , ONLY : LSATOBSQ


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

 &,KCMAREP (NMXCRL       )

!     LOCAL INTEGER SCALARS
INTEGER_M :: KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: EPSMAC, PCONF, PDD, PFF, PTARG, R2ES, R3IES,&
          &R3LES, R4IES, R4LES, RADIANS, RTICE, RTT, &
          &RTWAT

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

!        1.             BRANCH OFF
!                       ----------


!*          1.1         SQUARE REPORTS

IF(LSATOBSQ)  THEN
  CALL SATOBOUTS(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
   &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
   &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
   &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
   &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
   &KDIM1,KDIM2,KVLENO,&
   &PCMAREP,KCMAREP                         )

!*          1.2         NORMAL REPORTS

ELSE
  CALL SATOBOUTN(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
   &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
   &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
   &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
   &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
   &KDIM1,KDIM2,KVLENO,&
   &PCMAREP,KCMAREP                         )
ENDIF
!*
!-----------------------------------------------------------------------

!         2.            RETURN
!                       ------

RETURN
END SUBROUTINE SATOBOUT
