SUBROUTINE CRPIBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                   &KPOINT  ,&
                   &KDATEV2 ,&
                   &KLEVID                                       )

!**** SUBROUTINE CRPIBODE - BODY ENTRY (PILOT DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR PILOT DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRPIBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,
!                      KPOINT  ,
!                      KDATEV2                             )
!     WHERE:
!            KOBTYP  = OBS. TYPY
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPY SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            KPOINT  = BODY ENTRY POINTER
!            KDATEV2 = DATUM EVENTS (PART 2)

!        CRPIBODE IS CALLED BY SUBROUTINE PILOTBE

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

USE YOMCOCTP , ONLY : NPILOT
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
INTEGER_M :: KLEVID

!     LOCAL INTEGER SCALARS
INTEGER_M :: IPOS


!-----------------------------------------------------------------------
#include "openmp_obs.h"

!*

!        1.             CREATE A BODY ENTRY (PILOT DEPENDENT PART)
!                       ------------------------------------------


!*          1.1         GET A BODY ENTRY POSITION
 
IPOS = KPOINT



!*          1.2         PILOT

IF(KOBTYP == NPILOT)      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

  MOBODY(IPOS,MDBDEV2) = KDATEV2

!*          1.2.2       LEVEL ID

  MOBODY(IPOS,MDBPILID)= KLEVID

!*          1.3         UNKNOWN OBS. TYPE

ELSE
  WRITE(NULOUT,'(''0ERROR IN SUBROUTINE CRPIBODE'')')
  WRITE(NULOUT,'('' OBS. TYPE NOT PILOT:'',I10)') KOBTYP
  CALL FLUSH(NULOUT)
  CALL ABOR1('SUBROUTINE CRPIBODE')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE CRPIBODE
