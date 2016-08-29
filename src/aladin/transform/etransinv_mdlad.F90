SUBROUTINE ETRANSINV_MDLAD(YDGEOMETRY,YDGMV,PSPVOR,PSPDIV,PSPSP,PSPHV,PSPGFL,&
 & PGMV,PGMVS,PGFL,LDERR,PSPMEANU,PSPMEANV)  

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
!     C. Soci : 03-06-02 pruning
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 phasing for AL29
!        A,Bogatchev 14-04-2013 coherence with modified modules
!        B. Bochenek (Apr 2015): Phasing: update
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMF  , ONLY : YRDIMF
USE YOMMP0   , ONLY : MYSETV
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
REAL(KIND=JPRB),INTENT(OUT)   :: PSPVOR(:,:)
REAL(KIND=JPRB),INTENT(OUT)   :: PSPDIV(:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPSP(:) 
REAL(KIND=JPRB),INTENT(OUT)   :: PSPHV(:,:,:)
REAL(KIND=JPRB),INTENT(OUT)   :: PSPGFL(:,:,:)
REAL(KIND=JPRB),INTENT(IN)    :: PGMV(:,:,:,:)
REAL(KIND=JPRB),INTENT(IN)    :: PGMVS(:,:,:)
REAL(KIND=JPRB),INTENT(IN)    :: PGFL(:,:,:,:)
LOGICAL        ,INTENT(IN)    :: LDERR 
REAL(KIND=JPRB),INTENT(OUT)   :: PSPMEANU(:)
REAL(KIND=JPRB),INTENT(OUT)   :: PSPMEANV(:)
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZSP(1,YDGEOMETRY%YRDIM%NSPEC2)
INTEGER(KIND=JPIM) :: IST,IOFF,IDIM3,ISTGMV,IENGMV,IDIMGMVS,ISTUV,IENUV
INTEGER(KIND=JPIM) :: IVSETSC(1)
LOGICAL :: LLUVDER,LLVOR,LLSCDERS,LLDIVGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "einv_transad.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINV_MDLAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE( &
 & YT0=>YDGMV%YT0, NRESOL=>YDDIM%NRESOL, &
 & LVOR=>YRDIMF%LVOR, LUVDER=>YRDIMF%LUVDER, &
 & NSPEC2=>YDDIM%NSPEC2, NPROMA=>YDDIM%NPROMA, &
 & NBSETLEV=>YDMP%NBSETLEV, NBSETSP=>YDMP%NBSETSP)
!     ------------------------------------------------------------------

LLUVDER  = LUVDER .AND. LDERR
LLVOR    = LVOR   .AND. LDERR
LLSCDERS = LDERR
LLDIVGP  = LDERR

IVSETSC(1) = NBSETSP

CALL GSTATS(1900,0)
IF(NBSETSP == MYSETV) THEN
  IST = 1
  ZSP(IST,:) = PSPSP(:)
ELSE
  IST = 0
ENDIF
CALL GSTATS(1900,1)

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
   & KRESOL=NRESOL,KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
   & KVSETSC3A=NBSETLEV,KVSETSC3B=NBSETLEV,&
   & PGPUV=PGMV(:,:,ISTUV:IENUV,:),PGP2=PGMVS(:,1:IDIMGMVS,:),&
   & PGP3A=PGMV(:,:,ISTGMV:IENGMV,:),&
   & PGP3B=PGFL(:,:,IOFF+1:IOFF+IDIM3,:),PMEANU=PSPMEANU,PMEANV=PSPMEANV)  
ELSE
  CALL EINV_TRANSAD(&
   & PSPVOR=PSPVOR,PSPDIV=PSPDIV,PSPSC2=ZSP(1:1,:),PSPSC3A=PSPHV,&
   & LDSCDERS=LLSCDERS,LDVORGP=LLVOR,LDDIVGP=LLDIVGP,LDUVDER=LLUVDER,&
   & KRESOL=NRESOL,KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
   & KVSETSC3A=NBSETLEV,&
   & PGPUV=PGMV(:,:,ISTUV:IENUV,:),PGP2=PGMVS(:,1:IDIMGMVS,:),&
   & PGP3A=PGMV(:,:,ISTGMV:IENGMV,:),PMEANU=PSPMEANU,PMEANV=PSPMEANV)  
ENDIF

CALL GSTATS(1901,0)
IF(NBSETSP == MYSETV) THEN
  PSPSP(:) = ZSP(IST,:)
ENDIF
CALL GSTATS(1901,1)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ETRANSINV_MDLAD',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINV_MDLAD
