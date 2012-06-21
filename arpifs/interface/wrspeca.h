SUBROUTINE WRSPECA(KUNIT,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,PSPSV,&
                  &PSPSP,PSPOR,PSPSPD,PSPSVD,PSPVDAUX,PSPO3,&
                  &PSPUB,PSPVB,PSP5SP)



#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NSCRTCH
USE YOMOP    , ONLY : CNMCA
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFPASS   ,NFLSUR   ,NSPEC2G  ,&
           &NSPEC2   ,LSPQ     ,LSPL     ,LSPI     ,LSPA     ,LSPO3    ,&
           &NSEFRE   ,NS3D
USE YOMLAP   , ONLY : NVALUE   ,RLAPIN   ,RLAPDI
USE YOMCT0   , ONLY : NPROC    ,LNHDYN   ,LELAM    ,NPRTRV   ,NCONF    ,&
           &NPRTRW
USE YOMDYN   , ONLY : SIDELP
USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NSTROUT  ,NPTRLL   ,NBSETLEV ,&
           &NBSETSP  ,MYSETW   ,MYLEVS
USE YOMMPG   , ONLY : NPOSSP
USE YOMAFN   , ONLY : TFP_SP   ,TFP_FIS  ,TFP_T    ,TFP_Q    ,TFP_W    ,&
           &TFP_S    ,TFP_SCVA ,TFP_PSI  ,TFP_KHI  ,TFP_PD   ,TFP_VD   ,&
           &TFP_O3MX
USE YOMVAR   , ONLY : LTWGRA
USE YOMSENS  , ONLY : LGRVOL
USE YOMGEM   , ONLY : NGPTOT   ,VP00

#ifdef DOC

!**** *WRSPECA*  - Write the spectral fields to FA (Arpege or Aladin)

!     Purpose.
!     --------
!         Write the spectral fields of the model to ARPEGE ALADIN file.

!**   Interface.
!     ----------
!        *CALL* *WRSPECA(.....)*

!        Explicit arguments :
!        --------------------
!        KUNIT : file logical unit number
!        PSPVOR etc. - spectral fields

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABOR1
!        FANOUV
!        FAIRNO
!        FAISAN
!        FACOND
!        SPREORD
!        DIWRSPE0
!        SUMPIOH

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Stjepan IVATEK-SAHDAN and Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 01-04-17 from suspeca
!        Modified 02-03-08 C. Fischer - rescaling of new NH variables
!     ----------------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KUNIT
REAL_B,    INTENT(IN) :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B,    INTENT(IN) :: PSPT  (:,:),PSPQ  (:,:)
REAL_B,    INTENT(IN) :: PSPW  (:,:),PSPS  (:,:)
REAL_B,    INTENT(IN) :: PSPSPD(:,:),PSPSVD(:,:)
REAL_B,    INTENT(IN) :: PSPVDAUX(:,:)
REAL_B,    INTENT(IN) :: PSPSV (:,:,:)
REAL_B,    INTENT(IN) :: PSPO3 (:,:)
REAL_B,    INTENT(IN) :: PSPSP (:),PSPOR(:),PSP5SP(:)
REAL_B,    INTENT(IN) :: PSPUB (:),PSPVB(:)

END SUBROUTINE WRSPECA
