SUBROUTINE ETRANSINV_MDLAD(PSPVOR,PSPDIV,PSPSP,PSPHV,PSPGFL,&
 &PGMV,PGMVS,PGFL,LDERR,PSPMEANU,PSPMEANV)

!**** *TRANSINV_MDLAD * - Inverse transforms for model (adjoint)

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL ETRANSINV_MDLAD(...)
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

!        Called by TRANSINVHAD


!     Externals.
!     ----------
!     INV_TRANSAD - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        Modified : 03-08-01 M.Hamrud - GFL introduction
!	 C. Soci : 03-06-02 pruning

!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL ,NFTHER ,NSPEC2 ,NFLEVG, &
                     &LVOR   ,LUVDER ,LADER  ,NPROMA
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : YT0

IMPLICIT NONE

REAL_B :: PSPVOR(:,:) ,PSPDIV(:,:)
REAL_B :: PSPHV(:,:,:)
REAL_B :: PSPGFL(:,:,:)
REAL_B :: PSPSP(:)
REAL_B :: PGMV(:,:,:,:)
REAL_B :: PGMVS(:,:,:)
REAL_B :: PGFL(:,:,:,:)
REAL_B :: PSPMEANU(:),PSPMEANV(:)

LOGICAL :: LDERR

! === END OF INTERFACE BLOCK ===

REAL_B :: ZSP(1,NSPEC2)
INTEGER_M :: IST,ISTG,IDIM2,IOFF,IDIM3,ISTGMV,IENGMV,IDIMGMVS,ISTUV,IENUV
INTEGER_M :: IVSETSC(1)
LOGICAL :: LLUVDER,LLVOR,LLSCDERS,LLDIVGP

EXTERNAL FSPGLH

INTERFACE
#include "einv_transad.h"
END INTERFACE

!     ------------------------------------------------------------------

LLUVDER  = LUVDER .AND. LDERR
LLVOR    = LVOR   .AND. LDERR
LLSCDERS = LDERR
LLDIVGP  = LDERR

IVSETSC(1) = NBSETSP

IF(NBSETSP == MYSETV) THEN
  IST = 1
  ZSP(IST,:) = PSPSP(:)
ELSE
  IST = 0
ENDIF

ISTGMV=YT0%NDIMUV+1
IENGMV=YT0%NDIM
IDIMGMVS=YT0%NDIMS
ISTUV=1
IENUV=YT0%NDIMUV
IF(.NOT.LLSCDERS) THEN
  IENGMV=ISTGMV-1+(IENGMV-ISTGMV+1)/3
  IDIMGMVS=IDIMGMVS/3
  ISTUV=YT0%MU
  IENUV=YT0%MV
ENDIF

IF(YGFL%NUMSPFLDS>0) THEN
  IOFF=YGFL%NUMFLDS-YGFL%NUMSPFLDS
  IDIM3=YGFL%NUMSPFLDS
  IF(LLSCDERS) IDIM3=IDIM3*3
  CALL EINV_TRANSAD(&
   & PSPVOR=PSPVOR,PSPDIV=PSPDIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=PSPHV,&
   & PSPSC3B=PSPGFL, &
   & LDSCDERS=LLSCDERS,LDVORGP=LLVOR,LDDIVGP=LLDIVGP,LDUVDER=LLUVDER,&
   & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
   & KVSETSC3A=NBSETLEV,KVSETSC3B=NBSETLEV,&
   & PGPUV=PGMV(:,:,ISTUV:IENUV,:),PGP2=PGMVS(:,1:IDIMGMVS,:),&
   & PGP3A=PGMV(:,:,ISTGMV:IENGMV,:),&
   & PGP3B=PGFL(:,:,IOFF+1:IOFF+IDIM3,:),PMEANU=PSPMEANU,PMEANV=PSPMEANV)
ELSE
  CALL EINV_TRANSAD(&
   & PSPVOR=PSPVOR,PSPDIV=PSPDIV,PSPSC2=ZSP(1:1,:),PSPSC3A=PSPHV,&
   & LDSCDERS=LLSCDERS,LDVORGP=LLVOR,LDDIVGP=LLDIVGP,LDUVDER=LLUVDER,&
   & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
   & KVSETSC3A=NBSETLEV,&
   & PGPUV=PGMV(:,:,ISTUV:IENUV,:),PGP2=PGMVS(:,1:IDIMGMVS,:),&
   & PGP3A=PGMV(:,:,ISTGMV:IENGMV,:),PMEANU=PSPMEANU,PMEANV=PSPMEANV)
ENDIF


IF(NBSETSP == MYSETV) THEN
  PSPSP(:) = ZSP(IST,:)
ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE ETRANSINV_MDLAD
