SUBROUTINE EUVGEOVD(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2  
USE YOMGEM   , ONLY : NGPTOT  
USE YOMGC    , ONLY : GM

#ifdef DOC

!**** *EUVGEOVD*  - Compute spectral Vor, Div & real mean wind
!                   from spectral Vor, Div & real mean wind.
!                   WARNING : in output, PU,PV are changed into reduced wind !
!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EUVGEOVD(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)

!        Explicit arguments :
!        --------------------
!           KFLSUR : overdimension for levels
!           KLEV   : actual number of levels
!           PVOR   : Vorticity
!           PDIV   : Divergence
!           PMEANU : Mean U
!           PMEANV : Mean V
!           PU     : Geographical wind along X axis
!           PV     : Geographical wind along Y axis


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30 from espuvvd etc.
!                   01-03-11 G. Radnoti transpack+remove LMESSP
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(IN) :: KFLSUR, KLEV
REAL_B, INTENT(INOUT) :: PU(KFLSUR,NSPEC2), PV(KFLSUR,NSPEC2)
REAL_B, INTENT(OUT)   :: PVOR(KFLSUR,NSPEC2), PDIV(KFLSUR,NSPEC2)
REAL_B, INTENT(OUT)   :: PMEANU(KFLSUR), PMEANV(KFLSUR)


! === END OF INTERFACE BLOCK ===
REAL_B, ALLOCATABLE :: ZUR(:,:),ZVR(:,:),ZUVR(:,:,:),ZSPEC(:,:)
REAL_B, ALLOCATABLE :: ZSPVOR(:,:),ZSPDIV(:,:)
REAL_B, ALLOCATABLE :: ZFFTUV(:,:), ZFFTVD(:,:)
REAL_B, ALLOCATABLE :: ZMEANU(:),ZMEANV(:)
!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, ILED, IM, IU, IV, IVOR, JGL, JLEV, JLON, JMLOC


INTERFACE
#include "edir_trans.h"
END INTERFACE
!      -----------------------------------------------------------

!*       1.    DIVIDE WIND BY MAP FACTOR
!              -------------------------

ALLOCATE(ZSPEC(KFLSUR,NSPEC2))
ALLOCATE(ZUR(NGPTOT,KLEV))
ALLOCATE(ZVR(NGPTOT,KLEV))
ALLOCATE(ZUVR(NGPTOT,2*KLEV,1))
ALLOCATE(ZSPVOR(KLEV,NSPEC2))
ALLOCATE(ZSPDIV(KLEV,NSPEC2))
ALLOCATE(ZMEANU(KLEV))
ALLOCATE(ZMEANV(KLEV))
ZSPEC(:,:)=PU(:,:) ! copy to avoid an explicit interface
CALL ESPEREE(KFLSUR,KLEV,ZSPEC,ZUR)
DO JLEV = 1,KLEV
    ZUR(1:NGPTOT,JLEV) = ZUR(1:NGPTOT,JLEV)/GM(1:NGPTOT)
ENDDO
ZSPEC(:,:)=PV(:,:) ! copy to avoid an explicit interface
CALL ESPEREE(KFLSUR,KLEV,ZSPEC,ZVR)
DO JLEV = 1,KLEV
    ZVR(1:NGPTOT,JLEV) = ZVR(1:NGPTOT,JLEV)/GM(1:NGPTOT)
ENDDO
DO JLEV = 1,KLEV
    ZUVR(1:NGPTOT,JLEV,1) = ZUR(1:NGPTOT,JLEV)
    ZUVR(1:NGPTOT,KLEV+JLEV,1) = ZVR(1:NGPTOT,JLEV)
ENDDO
CALL EREESPE(KFLSUR,KLEV,ZSPEC,ZUR)
PU(:,:)=ZSPEC(:,:) ! copy to avoid an explicit interface
CALL EREESPE(KFLSUR,KLEV,ZSPEC,ZVR)
PV(:,:)=ZSPEC(:,:) ! copy to avoid an explicit interface
CALL EDIR_TRANS(PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,KPROMA=NGPTOT,PGP=ZUVR,PMEANU=ZMEANU,PMEANV=ZMEANV)
PVOR(1:KLEV,:)=ZSPVOR
PDIV(1:KLEV,:)=ZSPDIV
PMEANU(1:KLEV)=ZMEANU
PMEANV(1:KLEV)=ZMEANV
DEALLOCATE(ZSPEC)
DEALLOCATE(ZSPVOR)
DEALLOCATE(ZSPDIV)
DEALLOCATE(ZUR)
DEALLOCATE(ZVR)
DEALLOCATE(ZUVR)
DEALLOCATE(ZMEANU)
DEALLOCATE(ZMEANV)
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EUVGEOVD
