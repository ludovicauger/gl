SUBROUTINE BALSTCALCPVAD(JM,KSTA,KEND,KSPEC2V,PSPVORG,PSPDIVG,PSPTG,PSPQG,&
& PSPO3G,PSPSPG)

!     PURPOSE.
!     --------

!     compute gradients with respect to balanced vorticity (z),
!     unbalanced temperature and surface pressure, unbalanced div
!     optionally moisture, ozone from unbalanced parts, balanced vorticity and 
!     vertical motion from gradients with respect to vorticity, divergence,
!     temperature and surface
!     pressure
!     Adjoint of balstatpv

!     Input :
!     -----
!     spvor,spdiv,spt,spsp,spq,spo3   gradients with respect to basic fields

!     Output :   gradients with respect to
!        spvor             balanced vorticity, 
!        spt               unbalanced temperature
!        spsp              unbalanced ps
!        spq               unbalanced q 
!        spo3              unbalanced o3 

!     Author : M.Cullen ECMWF Mar 01
!     ------

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,NPTRSVF 
USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR  ,NSMAX   ,NSPEC2  ,LSPO3, LSPQ
USE YOMLAP   , ONLY : NVALUE ,RLAPDI ,RLAPIN
USE YOMSP    , ONLY : SPVOR, SPDIV  ,SPT  ,SPQ ,SPO3   ,SPSP
USE YOMJG    , ONLY : SIBI
USE YOMJGPV  , ONLY : DMAT,QMAT,QUMAT,O3MAT,OUMAT
USE YOMDYN   , ONLY : SIB ,SIMO ,SIMI ,SIVP, SIRDEL, SILNPR   
USE YOMCST   , ONLY : ROMEGA

IMPLICIT NONE
!     DUMMY INTEGER SCALARS
INTEGER_M :: KSPEC2V
INTEGER_M,INTENT(IN) :: JM,KSTA,KEND
REAL_B,INTENT(INOUT) :: PSPVORG(:,:)
REAL_B,INTENT(INOUT) :: PSPDIVG(:,:)
REAL_B,INTENT(INOUT) :: PSPTG  (:,:)
REAL_B,INTENT(INOUT) :: PSPQG  (:,:)
REAL_B,INTENT(INOUT) :: PSPO3G  (:,:)
REAL_B,INTENT(INOUT) :: PSPSPG (:)

END SUBROUTINE BALSTCALCPVAD
