SUBROUTINE TOSAOUT (LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
                    &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
                    &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
                    &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
                    &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
                    &KDIM1,KDIM2,KVLENO,&
                    &PCMAREP,KCMAREP                         )

!**** SUBROUTINE TOSAOUT  - PROCESS OUTPUT HIGH RESOLUTION TOVS REPORT

!        D. VASILJEVIC     ECMWF     27/10/94

!     PURPOSE
!     -------

!        PROCESS OUTPUT TOVS/SATEM REPORT

!**   INTERFACE
!     ---------

!        CALL TOSAOUT (LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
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

!        HRTOVOUT IS CALLED BY SUBROUTINE SCANCMA

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR FEEDBACK TOVS
!     RECORD IS BUILT UP FROM THE CMA REPORT.

!     EXTERNALS
!     ---------

!        REPEVST  - REPORT EVENTS/STATUS
!        THICKOUT - THICKNESS FEEDBACK
!        PWCOUT   - PWC FEEDBACK
!        TOVSTHPW - THICKNESS/PWC FEEDBACK

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,&
            &NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,&
            &NPDREP
USE YOMCMA   , ONLY : NMXCRL
USE YOMBOCTP , ONLY : NBSSTSLT ,NBSSTSPW ,NBSSTSHT ,NBSSTSME ,&
            &NBSSTTLT ,NBSSTTPW ,NBSSTTHT ,NBSSTTME
USE YOMNUMC  , ONLY : RADIANS  ,RDEGREE  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,EPSMAC
USE YOMCMHDR , ONLY : NCMLAT   ,NCMLON
USE YOMGLP   , ONLY : L3DVAR
USE YOMFDBAC , ONLY : LFBREVST ,LFBREVE1 ,LFBREVE2 ,LFBRSTAT ,LTHPWTOG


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
INTEGER_M :: IPWCLAY, ITHLAY, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZAPLEVST, ZAPLIC, ZCENTRE, ZLAT, ZLON






!-----------------------------------------------------------------------

#include "stmfun2.h"
!*

!        1.             PRESET
!                       ------


!*          1.1         PRESET LOCAL VARIABLES

ZLAT     = PCMAREP(NCMLAT)*RDEGREE
ZLON     = PCMAREP(NCMLON)*RDEGREE

!*          1.2         VARIOUS PRESETS


!*          1.2.1       ORIGINATING CENTRE AND APPLICATION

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

!*          3.2         THICKNESS FEEDBACK

IF(KBCDTYP == NBSSTSLT.OR.&
   &KBCDTYP == NBSSTSHT.OR.&
   &KBCDTYP == NBSSTTLT.OR.&
   &KBCDTYP == NBSSTTHT    )        THEN

!*          3.2.1       LOW LEVELS

  IF(KBCDTYP == NBSSTSLT.OR.KBCDTYP == NBSSTTLT    )        THEN
    ITHLAY =  9

!*          3.2.2       HIGH LEVELS

  ELSEIF(KBCDTYP == NBSSTSHT.OR.KBCDTYP == NBSSTTHT    )   THEN
    ITHLAY =  6
  ENDIF

!*          3.2.3       FEEDBACK

  CALL THICKOUT(LDTAKEN,ITHLAY,&
   &KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
   &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
   &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
   &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
   &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
   &KDIM1,KDIM2,KVLENO,&
   &PCMAREP,KCMAREP                         )

!*          3.3         PWC FEEDBACK

ELSEIF(KBCDTYP == NBSSTSPW.OR.KBCDTYP == NBSSTTPW    )   THEN

!*          3.3.1       PWC REPORTS

  IF(KBCDTYP == NBSSTSPW.OR.KBCDTYP == NBSSTTPW    )        THEN
    IPWCLAY = 3
  ENDIF

!*          3.3.2       FEEDBACK

  CALL PWCOUT  (LDTAKEN,IPWCLAY,&
   &KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
   &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
   &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
   &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
   &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
   &KDIM1,KDIM2,KVLENO,&
   &PCMAREP,KCMAREP                         )

!*          3.4         THICKNESS/PWC FEEDBACK

ELSEIF(KBCDTYP == NBSSTSME.OR.KBCDTYP == NBSSTTME    )        THEN

!*          3.4.1       FEED THEM BACK TOGATHER

  IF(LTHPWTOG)          THEN
    CALL TOVSTHPW(LDTAKEN,&
     &KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
     &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
     &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
     &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
     &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
     &KDIM1,KDIM2,KVLENO,&
     &PCMAREP,KCMAREP                        )

!*          3.4.2       FEED THEM BACK ONE BY ONE

  ELSE

!*          3.4.2.1     THICKNESS FEEDBACK

    ITHLAY = 14
    CALL THICKOUT(LDTAKEN,ITHLAY,&
     &KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
     &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
     &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
     &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
     &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
     &KDIM1,KDIM2,KVLENO,&
     &PCMAREP,KCMAREP                        )

!*          3.4.2.2     PWC FEEDBACK

    IPWCLAY = 3
    CALL PWCOUT  (LDTAKEN,IPWCLAY,&
     &KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
     &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,&
     &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
     &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
     &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
     &KDIM1,KDIM2,KVLENO,&
     &PCMAREP,KCMAREP                        )
  ENDIF
ENDIF
!*
!-----------------------------------------------------------------------

!         4.            RETURN
!                       ------

RETURN
END SUBROUTINE TOSAOUT
