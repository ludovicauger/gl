SUBROUTINE SP2LNSP(PSPEC)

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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2 
USE YOMGEM   , ONLY : NGPTOT
USE YOMMP    , ONLY : MYSETV   ,NBSETSP


IMPLICIT NONE


REAL_B, INTENT(INOUT) :: PSPEC(NSPEC2)

INTEGER_M :: ILF
INTEGER_M :: IVSETSC(1)

REAL_B :: ZREEL(NGPTOT,1,1), ZSPEC(1,NSPEC2)


INTERFACE
#include "inv_trans.h"
#include "dir_trans.h"
END INTERFACE


IVSETSC(1) = NBSETSP

IF(NBSETSP == MYSETV) THEN
  ILF = 1
  ZSPEC(1,:)=PSPEC(:)
ELSE
  ILF = 0
ENDIF

CALL INV_TRANS(PSPSCALAR=ZSPEC(1:ILF,:),KPROMA=NGPTOT,KVSETSC=IVSETSC,&
 &PGP=ZREEL)
ZREEL(:,:,:)=LOG(ZREEL(:,:,:))
CALL DIR_TRANS(PSPSCALAR=ZSPEC(1:ILF,:),KPROMA=NGPTOT,KVSETSC=IVSETSC,&
 &PGP=ZREEL)

IF(NBSETSP == MYSETV) THEN
  PSPEC(:)=ZSPEC(1,:)
ENDIF


RETURN
END SUBROUTINE SP2LNSP
