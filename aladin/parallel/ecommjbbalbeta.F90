SUBROUTINE ECOMMJBBALBETA(YDGEOMETRY,PSCORI_R,PSCORI_I)

!   *ECOMMJBBALBETA* Communicates GSA data
!    --------------

!    Interface.   CALL ECOMMJBBALBETA(..)
!     ----------

!    Purpose.  Communicates f(JM=0,JN) to other processors
!    -------

!    Author.   Rachida El Ouaraini & Loik Berre, November 2003
!    ------
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!    --------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMTAG   , ONLY : MTAGFCE
USE YOMMP0   , ONLY : MYSETW
USE MPL_MODULE

!    --------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCORI_R(-YDGEOMETRY%YRDIM%NSMAX:YDGEOMETRY%YRDIM%NSMAX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCORI_I(-YDGEOMETRY%YRDIM%NSMAX:YDGEOMETRY%YRDIM%NSMAX) 

!    --------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZBUF(:)
INTEGER(KIND=JPIM) :: IBFLENR, IOFF, ISEND,ISZR, ISZI, ITAG1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    --------------------------------------------------------------

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

!    --------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECOMMJBBALBETA',0,ZHOOK_HANDLE)

ASSOCIATE(NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NPROCM=>YDGEOMETRY%YRMP%NPROCM)
!    --------------------------------------------------------------

IBFLENR=2*(2*NSMAX+1)
ALLOCATE(ZBUF(IBFLENR))

ISZR = SIZE(PSCORI_R)
ISZI = SIZE(PSCORI_I)
ITAG1 = MTAGFCE+2

IF (MYSETW == NPROCM(0)) THEN

  IOFF = 0
  ZBUF(IOFF+1:IOFF+ISZR) = PSCORI_R(:)
  IOFF = IOFF+ISZR
  ZBUF(IOFF+1:IOFF+ISZI) = PSCORI_I(:)
  IOFF = IOFF+ISZI

  IF(IOFF /= IBFLENR) THEN
    WRITE(NULOUT,*)' ECOMMJBBALBETA: IOFF /= IBFLENR ',IOFF,IBFLENR
    CALL ABOR1('ECOMMJBBALBETA: IOFF /= IBFLENR ')
  ENDIF

ENDIF

CALL SET2PE(ISEND,0,0,NPROCM(0),1)
CALL MPL_BROADCAST(ZBUF(1:IBFLENR),KROOT=ISEND,KTAG=ITAG1, &
 & CDSTRING='ECOMMJBBALBETA:')  

IF (MYSETW /= NPROCM(0)) THEN
  IOFF = 0
  PSCORI_R(:) = ZBUF(IOFF+1:IOFF+ISZR)
  IOFF = IOFF+ISZR
  PSCORI_I(:) =ZBUF(IOFF+1:IOFF+ISZI)
  IOFF = IOFF+ISZI
ENDIF

!    --------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ECOMMJBBALBETA',1,ZHOOK_HANDLE)
END SUBROUTINE ECOMMJBBALBETA
