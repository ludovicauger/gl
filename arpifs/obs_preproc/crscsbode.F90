SUBROUTINE CRSCBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                   &KPOINT  ,&
                   &KDATEV2 ,&
                   &PBEAZAN ,PBEINAN ,PKP     ,&
                   &PINREFS ,PINRESS ,PDIRSKIL           )

!**** SUBROUTINE CRSCBODE - BODY ENTRY (SCAT DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR SCAT DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRSCBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,
!                      KPOINT  ,
!                      KDATEV2 ,
!                      PCHCEFR ,PCHBAWI ,PANTPO            )
!     WHERE:
!            KOBTYP  = OBS. TYPY
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPY SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            KPOINT  = BODY ENTRY POINTER
!            KDATEV2 = DATUM EVENTS (PART 2)
!            PCHCEFR = FREQUENCY
!            PCHBAWI = BANDWIDTH
!            PANTPO  = POLARISATION

!        CRSCBODE IS CALLED BY SUBROUTINE SCATBE

!     METHOD
!     ------

!        SOME CMA BODY ENTRY INFO. ARE STORED AT THEIR PLACES.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCOCTP , ONLY : NSATEM   ,NSCATT
USE YOMDB
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCDSQNO
INTEGER_M :: KCDTYP
INTEGER_M :: KDATEV2
INTEGER_M :: KOBSQNO
INTEGER_M :: KOBTYP
INTEGER_M :: KPOINT

!     LOCAL INTEGER SCALARS
INTEGER_M :: IPOS


!     DUMMY REAL SCALARS
REAL_B :: PBEAZAN
REAL_B :: PBEINAN
REAL_B :: PKP
REAL_B :: PINREFS
REAL_B :: PINRESS
REAL_B :: PDIRSKIL

!-----------------------------------------------------------------------
#include "openmp_obs.h"

!*

!        1.             CREATE A BODY ENTRY (SCAT DEPENDENT PART)
!                       ------------------------------------------


!*          1.1         GET A BODY ENTRY POSITION
 
IPOS = KPOINT



!*          1.2         SCAT

IF(KOBTYP == NSATEM .AND. KCDTYP == NSCATT)      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

  MOBODY(IPOS,MDBDEV2) = KDATEV2


!*          1.2.2       BEAM AZIMUTH ANGLE

  ROBODY(IPOS,MDBSCBAA) = PBEAZAN

!*          1.2.3       BEAM INCIDENCE ANGLE

  ROBODY(IPOS,MDBSCBIA) = PBEINAN

!*          1.2.4       Kp (INSTRUMENT NOISE)

  ROBODY(IPOS,MDBSCKP ) = PKP

!*          1.2.5       INVERSION RESIDUAL OF FIRST SOLUTION

  ROBODY(IPOS,MDBSCIRF) = PINREFS

!*          1.2.6       INVERSION RESIDUAL OF SECOND SOLUTION

  ROBODY(IPOS,MDBSCIRS) = PINRESS

!*          1.2.7       DIRECTIONAL SKILL

  ROBODY(IPOS,MDBSCDIS) = PDIRSKIL

!*          1.3         UNKNOWN OBS. TYPE

ELSE
  WRITE(NULOUT,'(''0ERROR IN SUBROUTINE CRSCBODE'')')
  WRITE(NULOUT,'('' OBS. OR CODE TYPE NOT SCAT:'',2(I10,1x))') &
       &KOBTYP,KCDTYP
  CALL ABOR1('SUBROUTINE CRSCBODE')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE CRSCBODE
