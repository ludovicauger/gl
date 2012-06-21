SUBROUTINE AIREPOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
                    &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY, &
                    &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
                    &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
                    &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
                    &KDIM1,KDIM2,KVLENO,&
                    &PCMAREP,KCMAREP                         )

!**** SUBROUTINE AIREPOUT - PROCESS OUTPUT CMA AIREP REPORT

!        D. VASILJEVIC     ECMWF     27/10/94

!     PURPOSE
!     -------

!        PROCESS OUTPUT AIREP REPORT

!**   INTERFACE
!     ---------

!        CALL AIREPOUT(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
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

!        AIREPOUT IS CALLED BY SUBROUTINE SCANCMA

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


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,&
            &NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,&
            &NPDREP
USE YOMCMA   , ONLY : NMXCRL
USE YOMFDBAC , ONLY : LAIREPSQ
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBCDTYP
INTEGER(KIND=JPIM) :: KBOBTYP
INTEGER(KIND=JPIM) :: KCCDTYP
INTEGER(KIND=JPIM) :: KCOBTYP
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KTDEXLI
INTEGER(KIND=JPIM) :: KTDEXLO
INTEGER(KIND=JPIM) :: KTDLENI
INTEGER(KIND=JPIM) :: KTDLENO
INTEGER(KIND=JPIM) :: KVLENO

!     DUMMY LOGICAL SCALARS
LOGICAL LDTAKEN

CHARACTER*(*)CDNAMES(NPELEM)

!-----------------------------------------------------------------------

CHARACTER*(*)CDUNITS(NPELEM)

!-----------------------------------------------------------------------

CHARACTER*(*)CDVALS (KDIM1,KDIM2)


!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::PVALUES(NPVALS     ),PCMAREP(NMXCRL     )



!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::&

 &KSUP    (NPSUP        ) , KSEC0  (NPSEC0       ) , KSEC1 (NPSEC1)&
 &,KSEC2   (NPSEC2       ) , KSEC3  (NPSEC3       ) , &
  &KSEC4 (NPSEC4)&
 &,KEY     (NPKEY        )&

 &,KTDLSTI (NPELEM       ) , KTDEXPI(NPELEM       )&
 &,KTDLSTO (NPELEM       ) , KTDEXPO(NPELEM       )&

 &,KDATA   (NPDREP       )&

 &,KCMAREP (NMXCRL       )

!-----------------------------------------------------------------------

!*

!        1.             BRANCH OFF
!                       ----------



!*          1.1         SQUARE REPORT

IF(LAIREPSQ)  THEN
  CALL AIREPOUTS(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
   &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY, &
   &KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,&
   &KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,&
   &PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,&
   &KDIM1,KDIM2,KVLENO,&
   &PCMAREP,KCMAREP                         )

!*          1.2         NORMAL REPORT

ELSE
  CALL AIREPOUTN(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,&
   &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY, &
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
END SUBROUTINE AIREPOUT
