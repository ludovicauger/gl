SUBROUTINE RAD1COHD(KOBTYP ,KCDTYP  ,KOBSQNO ,KCDSQNO,&
                    &KHEADER,PHEADER ,KHEADERL,&
                    &KINSPEC,KREVENT2,&
                    &PSSI   ,PSCL    ,PFOV    ,PSTH    ,PSAZ   ,&
                    &PSAB   ,PSOZ    ,PSOB   )

!**** SUBROUTINE RAD1COHD - FILL UP CMA'S RADIANCE 1C LEVEL/GEOS
!                           REPORT HEADER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA RADIANCE 1C LEVEL/GEOS REPORT'S HEADER VALUES.

!**   INTERFACE
!     ---------

!        CALL RAD1COHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,
!                      KHEADER ,PHEADER ,KHEADERL,
!                      KINSPEC ,KREVENT2,
!                      PSSI   ,PSCL    ,PFOV    ,PSTH    ,PSAZ   ,
!                      PSAB   ,PSOZ    ,PSOB   )

!     WHERE:
!           KOBTYP  = OBS. TYPE
!           KCDTYP  = CODE TYPE
!           KOBSQNO = OBS. TYPE SQ. NO.
!           KCDSQNO = CODE TYPE SQ. NO.
!           KHEADER = REPORT'S HEADER ARRAY
!           PHEADER = REPORT'S HEADER ARRAY
!           KHEADERL= REPORT'S HEADER ARRAY LENGTH
!           KINSPEC = INSTRUMENT SPECIFICATION
!           KREVENT2= REP. EVENTS (PART 2)
!           PSSI    = SATELLITE SENSOR INDICATOR
!           PSCL    = SCAN LINE NUMBER                        
!           PFOV    = FIELD OF VIEW                           
!           PSTH    = STATION HEIGHT              
!           PSAZ    = SATELLITE ZENITH ANGLE
!           PSAB    = SATELLITE BEARING 
!           PSOZ    = SOLAR ZENITH ANGLE   
!           PSOB    = SOLAR BEARING  

!        RAD1COHD IS CALLED BY SUBROUTINE HIRATOIN

!     METHOD
!     ------

!        THE APPROPIRIATE WORDS OF A HEADER ARE FILLED UP.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : LATOVOH  ,LATPASS
USE YOMCMHDR , ONLY : NCMFHL   ,NCMINS   ,NCMREV2  ,NCMSSIA  ,&
            &NCMSCLA  ,NCMFOVA  ,NCMSTHA  ,NCMSAZA  ,NCMSABA  ,&
            &NCMSOZA  ,NCMSOBA  ,NCMCLCA  ,NCMVS3A  ,NCMLSQA  ,&
            &NCMHLSA  ,NCMSKTA  ,NCMPP2A  ,NCMVS4A
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KCDSQNO
INTEGER(KIND=JPIM) :: KCDTYP
INTEGER(KIND=JPIM) :: KHEADERL
INTEGER(KIND=JPIM) :: KINSPEC
INTEGER(KIND=JPIM) :: KOBSQNO
INTEGER(KIND=JPIM) :: KOBTYP
INTEGER(KIND=JPIM) :: KREVENT2

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PFOV
REAL(KIND=JPRB) :: PSAB
REAL(KIND=JPRB) :: PSAZ
REAL(KIND=JPRB) :: PSCL
REAL(KIND=JPRB) :: PSOB
REAL(KIND=JPRB) :: PSOZ
REAL(KIND=JPRB) :: PSSI
REAL(KIND=JPRB) :: PSTH

REAL(KIND=JPRB) ::PHEADER(KHEADERL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KHEADER(KHEADERL)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IINSWR, IOFF, IREV2WR, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             LEVEL 1C/GEOS RADIANCE OBSERVATION HEADER
!                       -----------------------------------------
!                       (OPT. PART)
!                       ----------

IOFF                  = NCMFHL

!*          1.1         INSTRUMENT SPECIFICATION

IINSWR                = IOFF + NCMINS(KCDSQNO,KOBSQNO)
KHEADER(IINSWR )      = KINSPEC

!*          1.2         REPORT's EVENTS 2

IREV2WR               = IOFF + NCMREV2(KCDSQNO,KOBSQNO)
KHEADER(IREV2WR)      = KREVENT2

!*          1.3         PASSED ON PARAMETERS

IF(LATOVOH)        THEN
  IF(LATPASS)        THEN

!*          1.3.1       SATELLITE SENSOR INDICATOR

    PHEADER(IOFF+NCMSSIA) = PSSI

!*          1.3.2       SCAN LINE NUMBER                          

    PHEADER(IOFF+NCMSCLA) = PSCL

!*          1.3.3       FIELD OF VIEW                              

    PHEADER(IOFF+NCMFOVA) = PFOV

!*          1.3.4       STATION HEIGHT            

    PHEADER(IOFF+NCMSTHA) = PSTH

!*          1.3.5       SATELLITE ZENITH ANGLE 

    PHEADER(IOFF+NCMSAZA) = PSAZ

!*          1.3.6       SATELLITE BEARING / AZIMUTH

    PHEADER(IOFF+NCMSABA) = PSAB

!*          1.3.7       SOLAR ZENITH ANGLE     

    PHEADER(IOFF+NCMSOZA) = PSOZ

!*          1.3.8       SOLAR BEARING / AZIMUTH

    PHEADER(IOFF+NCMSOBA) = PSOB

  ENDIF

!*          1.4         THE TEST TO BE ADDED (IF ANY) AT RUN TIME

ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE RAD1COHD
