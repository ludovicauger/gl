SUBROUTINE CRDRBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
 & KPOINT  ,&
 & KDATEV2                                      )  

!**** SUBROUTINE CRDRBODE - BODY ENTRY (DRIBU DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR DRIBU DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRDRBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,
!                      KPOINT  ,
!                      KDATEV2                             )
!     WHERE:
!            KOBTYP  = OBS. TYPY
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPY SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            KPOINT  = BODY ENTRY POINTER
!            KDATEV2 = DATUM EVENTS (PART 2)

!        CRDRBODE IS CALLED BY SUBROUTINE DRIBUBE

!     METHOD
!     ------

!        SOME CMA BODY ENTRY INFO. ARE STORED AT THEIR PLACES.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCOCTP , ONLY : NDRIBU
USE YOMDB
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBTYP 
INTEGER(KIND=JPIM)               :: KCDTYP ! Argument NOT used
INTEGER(KIND=JPIM)               :: KOBSQNO ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCDSQNO ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KPOINT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDATEV2 
INTEGER(KIND=JPIM) :: IPOS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!-----------------------------------------------------------------------
#include "openmp_obs.h"

!*

!        1.             CREATE A BODY ENTRY (DRIBU DEPENDENT PART)
!                       ------------------------------------------

!*          1.1         GET A BODY ENTRY POSITION
 
IF (LHOOK) CALL DR_HOOK('CRDRBODE',0,ZHOOK_HANDLE)
IPOS = KPOINT

!*          1.2         DRIBU

IF(KOBTYP == NDRIBU)      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

  ROBODY(IPOS,MDBDEV2) = KDATEV2

!*          1.3         UNKNOWN OBS. TYPE

ELSE
  WRITE(NULOUT,'(''0ERROR IN SUBROUTINE CRDRBODE'')')
  WRITE(NULOUT,'('' OBS. TYPE NOT DRIBU:'',I10)') KOBTYP
  CALL ABOR1('SUBROUTINE CRDRBODE')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

IF (LHOOK) CALL DR_HOOK('CRDRBODE',1,ZHOOK_HANDLE)
END SUBROUTINE CRDRBODE
