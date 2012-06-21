SUBROUTINE ETRANSINV_MDL(PSPVOR,PSPDIV,PSPMEANU,PSPMEANV,PSPSP,PSPHV,PSPGFL,&
 & PGMV,PGMVS,PGFL,PSPVDAUX,LDERR)  

!**** *ETRANSINV_MDL * - Inverse transforms for model

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL ETRANSINV_MDL(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PSPVOR - spectral vorticity
!        PSPDIV - spectral divergence
!        PSPSP  - spectral surface pressure
!        PSPHV  - spectral thermodynamic variables
!        PSPGFL - spectral GFL variables
!        PGMV   - GMV gridpoint
!        PGMVS  - GMV single level gridpoint
!        PGFL   - GFL gridpoint
!        LDERR  - TRUE if derivatives required
!        LDFSCOMP - true if "scientific" computations in fourier space req.

!        Called by TRANSINVH

!     Externals.
!     ----------
!     INV_TRANS - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        R. El Khatib 02-09-05 : Fix for passive scalars.
!     Modified : 02-09-30 P. Smolikova (PGPAUX transf. for d4 in NH)
!                   03-09-30 Y. Seity and G. Radnoti (phasing for AL27)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY :  NSPEC2 , LVOR   ,LUVDER ,NPROMA
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : YT0,YAUX
USE YOMAUX   , ONLY : LVDAUX

IMPLICIT NONE

REAL(KIND=JPRB)                  :: PSPVOR(:,:) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSPDIV(:,:) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSPMEANU(:) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSPMEANV(:) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSP(:) 
REAL(KIND=JPRB)                  :: PSPHV(:,:,:) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PSPGFL(:,:,:) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGMV(:,:,:,:) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGMVS(:,:,:) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGFL(:,:,:,:) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN)    :: PSPVDAUX(:,:,:) 
LOGICAL           ,INTENT(IN)    :: LDERR 
! === END OF INTERFACE BLOCK ===

REAL(KIND=JPRB) :: ZSP(1,NSPEC2)
INTEGER(KIND=JPIM) :: IST,IOFF,IDIM3,ISTGMV,IENGMV,IDIMGMVS,ISTUV,IENUV
INTEGER(KIND=JPIM) :: IVSETSC(1)
LOGICAL :: LLUVDER,LLVOR,LLSCDERS,LLDIVGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE


INTERFACE
#include "einv_trans.h"
END INTERFACE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSINV_MDL',0,ZHOOK_HANDLE)
LLUVDER  = LUVDER .AND. LDERR
LLVOR    = LVOR   .AND. LDERR
LLSCDERS = LDERR
LLDIVGP  = LDERR

IVSETSC(1) = NBSETSP

CALL GSTATS(1909,0)
IF(NBSETSP == MYSETV) THEN
  IST = 1
  ZSP(IST,:) = PSPSP(:)
ELSE
  IST = 0
ENDIF
CALL GSTATS(1909,1)
ISTGMV = YT0%NDIMUV+1
IENGMV = YT0%NDIM
IDIMGMVS = YT0%NDIMS
ISTUV = 1
IENUV = YT0%NDIMUV
IF(.NOT. LLSCDERS) THEN
  IENGMV = MAX(ISTGMV,ISTGMV-1+(IENGMV-ISTGMV+1)/3)
  IDIMGMVS = MAX(1,IDIMGMVS/3)
  ISTUV = YT0%MU
  IENUV = YT0%MV
ENDIF
IF(YGFL%NUMSPFLDS>0) THEN
  IOFF = YGFL%NUMFLDS-YGFL%NUMSPFLDS
  IDIM3 = YGFL%NUMSPFLDS
  IF (LLSCDERS) IDIM3 = IDIM3*3
  CALL EINV_TRANS(&
   & PSPVOR=PSPVOR,PSPDIV=PSPDIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=PSPHV,&
   & PSPSC3B=PSPGFL, &
   & LDSCDERS=LLSCDERS,LDVORGP=LLVOR,LDDIVGP=LLDIVGP,LDUVDER=LLUVDER,&
   & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
   & KVSETSC3A=NBSETLEV,KVSETSC3B=NBSETLEV,&
   & PGPUV=PGMV(:,:,ISTUV:IENUV,:),PGP2=PGMVS(:,1:IDIMGMVS,:),&
   & PGP3A=PGMV(:,:,ISTGMV:IENGMV,:),&
   & PGP3B=PGFL(:,:,IOFF+1:IOFF+IDIM3,:),PMEANU=PSPMEANU,PMEANV=PSPMEANV)  
ELSE
  CALL EINV_TRANS(PSPVOR=PSPVOR,PSPDIV=PSPDIV,PSPSC2=ZSP(1:1,:),PSPSC3A=PSPHV,&
   & LDSCDERS=LLSCDERS,LDVORGP=LLVOR,LDDIVGP=LLDIVGP,LDUVDER=LLUVDER,&
   & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
   & KVSETSC3A=NBSETLEV,&
   & PGPUV=PGMV(:,:,ISTUV:IENUV,:),PGP2=PGMVS(:,1:IDIMGMVS,:),&
   & PGP3A=PGMV(:,:,ISTGMV:IENGMV,:),PMEANU=PSPMEANU,PMEANV=PSPMEANV)  
ENDIF

IF  (.NOT.LVDAUX.AND.PRESENT(PSPVDAUX)) THEN
  CALL ABOR1('ETRANSINV_MDL: YAUX AND PSPVDAUX USED ONLY TOGETHER')
ENDIF
IF (PRESENT(PSPVDAUX)) THEN
  ISTGMV=YAUX%MSVDAUX
  IENGMV=ISTGMV+YAUX%NDIM-1

  CALL EINV_TRANS(PSPSC3A=PSPVDAUX,LDSCDERS=LLSCDERS,&
   & KPROMA=NPROMA,KVSETSC3A=NBSETLEV,PGP3A=PGMV(:,:,ISTGMV:IENGMV,:))  
ENDIF
IF (LHOOK) CALL DR_HOOK('ETRANSINV_MDL',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

END SUBROUTINE ETRANSINV_MDL
