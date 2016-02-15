SUBROUTINE ESP2LNSP(YDGEOMETRY,PSPEC)

!**** *ESP2LNSP* -Transform spectral surface pressure into spectral Ln(Ps)

!     Purpose.
!     --------
!       Transform spectral surface pressure into spectral Ln(Ps)

!**   Interface.
!     ----------
!        *CALL* *ESP2LNSP(...)*

!        Explicit arguments :
!        --------------------
!           PSPEC    : spectral input/output array

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.  EINV_TRANS, EDIR_TRANS - transforms (TRANS lib)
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
!        A.Bogatchev 15-04-2013 MYSETV => YOMMP0
!        B. Bochenek (Apr 2015): Phasing: move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : MYSETV

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPEC(YDGEOMETRY%YRDIM%NSPEC2) 
INTEGER(KIND=JPIM) :: ILF, J
INTEGER(KIND=JPIM) :: IVSETSC(1)

REAL(KIND=JPRB) :: ZREEL(YDGEOMETRY%YRGEM%NGPTOT,1,1), ZSPEC(1,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "einv_trans.h"
#include "edir_trans.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESP2LNSP',0,ZHOOK_HANDLE)

ASSOCIATE(NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, NRESOL=>YDGEOMETRY%YRDIM%NRESOL, &
 & NBSETSP=>YDGEOMETRY%YRMP%NBSETSP )
!     ------------------------------------------------------------------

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
CALL EINV_TRANS(PSPSCALAR=ZSPEC(1:ILF,:),KRESOL=NRESOL,KPROMA=NGPTOT,KVSETSC=IVSETSC,&
 & PGP=ZREEL)  
DO J=1,NGPTOT
  ZREEL(J,1,1)=LOG(ZREEL(J,1,1))
ENDDO
CALL EDIR_TRANS(PSPSCALAR=ZSPEC(1:ILF,:),KRESOL=NRESOL,KPROMA=NGPTOT,KVSETSC=IVSETSC,&
 & PGP=ZREEL)  

IF(NBSETSP == MYSETV) THEN
  DO J=1,NSPEC2
    PSPEC(J)=ZSPEC(1,J)
  ENDDO
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESP2LNSP',1,ZHOOK_HANDLE)
END SUBROUTINE ESP2LNSP
