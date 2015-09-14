SUBROUTINE SP2LNSP(YDGEOMETRY,PSPEC)

!**** *SP2LNSP* -Transform spectral surface pressure into spectral Ln(Ps)

!     Purpose.
!     --------
!       Transform spectral surface pressure into spectral Ln(Ps)

!**   Interface.
!     ----------
!        *CALL* *SP2LNSP(...)*

!        Explicit arguments :
!        --------------------
!           PSPEC    : spectral input/output array

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.  INV_TRANS, DIR_TRANS - transforms (TRANS lib)
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 02-02-19
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : MYSETV

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPEC(YDGEOMETRY%YRDIM%NSPEC2) 
INTEGER(KIND=JPIM) :: ILF, J
INTEGER(KIND=JPIM) :: IVSETSC(1)

REAL(KIND=JPRB) :: ZREEL(YDGEOMETRY%YRGEM%NGPTOT,1,1), ZSPEC(1,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "inv_trans.h"
#include "dir_trans.h"

IF (LHOOK) CALL DR_HOOK('SP2LNSP',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NRESOL=>YDDIM%NRESOL, NSPEC2=>YDDIM%NSPEC2, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & NBSETSP=>YDMP%NBSETSP)
IVSETSC(1) = NBSETSP

IF(NBSETSP == MYSETV) THEN
  ILF = 1
  DO J=1,NSPEC2
    ZSPEC(1,J)=PSPEC(J)
  ENDDO
ELSE
  ILF = 0
ENDIF

! All processors performs transforms because they all get gridpoints
CALL INV_TRANS(PSPSCALAR=ZSPEC(1:ILF,:),KRESOL=NRESOL,KPROMA=NGPTOT,KVSETSC=IVSETSC,&
 & PGP=ZREEL)  
DO J=1,NGPTOT
  ZREEL(J,1,1)=LOG(ZREEL(J,1,1))
ENDDO
CALL DIR_TRANS(PSPSCALAR=ZSPEC(1:ILF,:),KRESOL=NRESOL,KPROMA=NGPTOT,KVSETSC=IVSETSC,&
 & PGP=ZREEL)  

IF(NBSETSP == MYSETV) THEN
  DO J=1,NSPEC2
    PSPEC(J)=ZSPEC(1,J)
  ENDDO
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SP2LNSP',1,ZHOOK_HANDLE)
END SUBROUTINE SP2LNSP
