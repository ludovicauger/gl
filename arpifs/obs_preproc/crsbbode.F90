SUBROUTINE CRSBBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                   &KPOINT  ,&
                   &KDATEV2                              )

!**** SUBROUTINE CRSBBODE - BODY ENTRY (SATOB DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR SATOB DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRSBBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,
!                      KPOINT  ,
!                      KDATEV2                             )
!     WHERE:
!            KOBTYP  = OBS. TYPY
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPY SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            KPOINT  = BODY ENTRY POINTER
!            KDATEV2 = DATUM EVENTS (PART 2)

!        CRSBBODE IS CALLED BY SUBROUTINE SATOBBE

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

USE YOMCOCTP , ONLY : NSATOB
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


!-----------------------------------------------------------------------
#include "openmp_obs.h"

!*

!        1.             CREATE A BODY ENTRY (SATOB DEPENDENT PART)
!                       ------------------------------------------


!*          1.1         GET A BODY ENTRY POSITION
 
IPOS = KPOINT



!*          1.2         SATOB

IF(KOBTYP == NSATOB)      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

  MOBODY(IPOS,MDBDEV2) = KDATEV2

!*          1.3         UNKNOWN OBS. TYPE

ELSE
  WRITE(NULOUT,'(''0ERROR IN SUBROUTINE CRSBBODE'')')
  WRITE(NULOUT,'('' OBS. TYPE NOT SATOB:'',I10)') KOBTYP
  CALL ABOR1('SUBROUTINE CRSBBODE')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE CRSBBODE
