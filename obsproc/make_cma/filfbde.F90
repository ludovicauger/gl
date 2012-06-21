SUBROUTINE FILFBDE(KBODYE,PBODYE,&
                   &KVNM  ,KVCT  ,&
                   &PVCR1 ,PVCR2 ,&
                   &PVAL  ,POMAN ,POMFG,&
                   &PFOERR,POERR ,PRERR,PPERR,PFGERR,&
                   &KPVFLG,KANFLG,KDST ,KDEV1,&
                   &PFGCC1,PFGCC2,&
                   &KENTSN                             )

!**** SUBROUTINE FILFBDE - FILL UP BODY ENTRY 

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE VALUES INTO A BODY ENTRY ARRAY

!**   INTERFACE
!     ---------

!        CALL FILFBDE(KBODYE,PBODYE,
!                     KVNM  ,KVCT  ,
!                     PVCR1 ,PVCR2 ,
!                     PVAL  ,POMAN ,POMFG,
!                     PFOERR,POERR ,PRERR,PPERR,PFGERR,
!                     KPFLG ,KVFLG ,KDST ,KDEV1,
!                     PFGCC1,PFGCC2                    )
!     WHERE:
!           KBODYE = CMA BODY ENTRY
!           PBODYE = CMA BODY ENTRY
!           KVNM   = VARIABLE NUMBER
!           KVCT   = TYPE OF VERTICAL COORDINATE
!           PVCR1  = VERTICAL COORDINATE REFERENCE 1
!           PVCR2  = VERTICAL COORDINATE REFERENCE 2
!           PVAL   = OBSERVED VALUE
!           POMAN  = OBSERVED MINUS ANLAYSED VALUE
!           POMFG  = OBSERVED MINUS FIRST GUESS VALUE
!           PFOERR = FINAL OBSERVATION ERROR
!           POERR  = OBSERVATION ERROR
!           PRERR  = REPRESENTATIVNESS ERROR
!           PPERERR= PERSISTENCE ERROR
!           PFGERR = FIRST GUESS ERROR
!           KPVFLG = PRESSURE/VARIABLE FLAG
!           KANFLG = ANALYSIS FLAG
!           KDST   = DATUM STATUS
!           KDEV1  = DATUM STATUS
!           PFGCC1 = FIRST GUESS CHECK CONSTANT 1
!           PFGCC2 = FIRST GUESS CHECK CONSTANT 2
!           KENTSQ = BODY ENTRY SQ. NO.

!        FILFBDE IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE APPROPIRIATE WORDS OF A BODY ENTRY ARE FILLED UP.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : NMXBEL
USE YOMCMBDY , ONLY : NCMVNM   ,NCMVCO   ,NCMRDFL  ,NCMFLG   ,&
            &NCMDSTA  ,NCMDEV1  ,NCMESQN  ,NCMPPP   ,NCMPRL   ,&
            &NCMVAR   ,NCMOMN   ,NCMOMF   ,NCMFOE   ,NCMOER   ,&
            &NCMRER   ,NCMPER   ,NCMFGE   ,NCMFGC1  ,NCMFGC2


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KANFLG
INTEGER(KIND=JPIM) :: KDEV1
INTEGER(KIND=JPIM) :: KDST
INTEGER(KIND=JPIM) :: KENTSN
INTEGER(KIND=JPIM) :: KPVFLG
INTEGER(KIND=JPIM) :: KVCT
INTEGER(KIND=JPIM) :: KVNM

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PFGCC1
REAL(KIND=JPRB) :: PFGCC2
REAL(KIND=JPRB) :: PFGERR
REAL(KIND=JPRB) :: PFOERR
REAL(KIND=JPRB) :: POERR
REAL(KIND=JPRB) :: POMAN
REAL(KIND=JPRB) :: POMFG
REAL(KIND=JPRB) :: PPERR
REAL(KIND=JPRB) :: PRERR
REAL(KIND=JPRB) :: PVAL
REAL(KIND=JPRB) :: PVCR1
REAL(KIND=JPRB) :: PVCR2

REAL(KIND=JPRB) ::PBODYE (NMXBEL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KBODYE (NMXBEL)

!-----------------------------------------------------------------------

!*

!        1.             OBSERVATION BODY ENTRY CREATION 
!                       -------------------------------
!                              (FIXED PART)
!                              ------------


!*          1.1         VARIABLE NUMBER

KBODYE(NCMVNM ) = KVNM

!*          1.2         TYPE OF VERTICAL COORDINATE

KBODYE(NCMVCO ) = KVCT

!*          1.3         VERTICAL COORDINATE REFERENCE 1

PBODYE(NCMPPP ) = PVCR1

!*          1.4         VERTICAL COORDINATE REFERENCE 2

PBODYE(NCMPRL ) = PVCR2

!*          1.5         OBSERVED VALUE

PBODYE(NCMVAR ) = PVAL

!*          1.6         OBSERVED MINUS ANALYSED VALUE

PBODYE(NCMOMN ) = POMAN

!*          1.7         OBSERVED MINUS FIRST GUESS VALUE

PBODYE(NCMOMF ) = POMFG

!*          1.8         FINAL OBSERVATION ERROR

PBODYE(NCMFOE ) = PFOERR

!*          1.9         OBSERVATION ERROR

PBODYE(NCMOER ) = POERR

!*          1.10        REPRESENTATIVNESS ERROR

PBODYE(NCMRER ) = PRERR

!*          1.11        PERSISTENCE ERROR

PBODYE(NCMPER ) = PPERR

!*          1.12        FIRST GUESS ERROR

PBODYE(NCMFGE ) = PFGERR

!*          1.13        PRESSURE AND VARIABLE FLAGS

KBODYE(NCMRDFL) = KPVFLG

!*          1.14        ANALYSIS FLAGS

KBODYE(NCMFLG ) = KANFLG

!*          1.15        STATUS

KBODYE(NCMDSTA) = KDST

!*          1.16        GENERAL EVENTS

KBODYE(NCMDEV1) = KDEV1

!*          1.17        BLACKLIST EVENTS (DEFAULT KEPT)


!*          1.18        FIRST GUESS CHECK CONSTANT 1

PBODYE(NCMFGC1) = PFGCC1

!*          1.19        FIRST GUESS CHECK CONSTANT 2

PBODYE(NCMFGC2) = PFGCC2

!*          1.20        BODY ENTRY SQ. NO.

KBODYE(NCMESQN) = KENTSN
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE FILFBDE
