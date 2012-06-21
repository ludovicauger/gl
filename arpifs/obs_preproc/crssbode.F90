SUBROUTINE CRSSBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                   &KPOINT  ,&
                   &KDATEV2 ,&
                   &PCHCEFR ,PCHBAWI ,PANTPO             )

!**** SUBROUTINE CRSSBODE - BODY ENTRY (SSMI DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR SSMI DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRSSBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,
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

!        CRSSBODE IS CALLED BY SUBROUTINE SSMIBE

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

USE YOMCOCTP , ONLY : NSATEM   ,NSSMI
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
REAL_B :: PCHCEFR
REAL_B :: PCHBAWI
REAL_B :: PANTPO

!-----------------------------------------------------------------------
#include "openmp_obs.h"

!*

!        1.             CREATE A BODY ENTRY (SSMI DEPENDENT PART)
!                       ------------------------------------------


!*          1.1         GET A BODY ENTRY POSITION
 
IPOS = KPOINT



!*          1.2         SSMI

IF(KOBTYP == NSATEM .AND. KCDTYP == NSSMI )      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

  MOBODY(IPOS,MDBDEV2) = KDATEV2

!*          1.2.2       FREQUENCY

  ROBODY(IPOS,MDBSSCCF) = PCHCEFR

!*          1.2.3       BANDWIDTH

  ROBODY(IPOS,MDBSSCBW)= PCHBAWI

!*          1.2.4       POLARISATION

  ROBODY(IPOS,MDBSSANP)= PANTPO

!*          1.3         UNKNOWN OBS. TYPE

ELSE
  WRITE(NULOUT,'(''0ERROR IN SUBROUTINE CRSSBODE'')')
  WRITE(NULOUT,'('' OBS. OR CODE TYPE NOT SSMI:'',2(I10,1x))') &
       &KOBTYP,KCDTYP
  CALL ABOR1('SUBROUTINE CRSSBODE')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE CRSSBODE
