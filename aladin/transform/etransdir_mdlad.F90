SUBROUTINE ETRANSDIR_MDLAD(CDCONF)

!**** *ETRANSDIR_MDLAD * - Direct transforms for model (adjoint)

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL ETRANSDIR_MDLAD(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        CDCONF - configuration of work

!     Externals.
!     ----------
!     DIR_TRANSAD - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        Modified : Y. Seity and G. Radnoti 03-09-30 phasing with cy27
!                            remove call Ini1scan2m
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 phasing for AL29
!        K. Yessad (Aug 2009): cleaning
!        B. Bochenek 15-04-2013 - Phasing cy40, coherence with modified modules
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : YRDIM
USE YOMDIMF  , ONLY : NFTHER
USE YOMMP    , ONLY : YRMP
USE YOMMP0   , ONLY : MYSETV
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSP,  SPGFL,SPA3,SPUB      ,SPVB
USE YOMGFL   , ONLY : GFLT1
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : GMVT1,GMVT1S,YT1

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1),INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

REAL(KIND=JPRB)    :: ZSP(1,YRDIM%NSPEC2)
INTEGER(KIND=JPIM) :: IVSETSC(1)
INTEGER(KIND=JPIM) :: IST,IOFF,IDIM3
LOGICAL :: LLOK, LLG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "edir_transad.h"

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NSPEC2=>YRDIM%NSPEC2, NPROMA=>YRDIM%NPROMA, &
 & NBSETLEV=>YRMP%NBSETLEV, NBSETSP=>YRMP%NBSETSP)
IF (LHOOK) CALL DR_HOOK('ETRANSDIR_MDLAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLOK=CDCONF == 'A'.OR.CDCONF == 'G'
IF(.NOT.LLOK)THEN
  CALL ABOR1('TRANSDIR_MDLAD - UNKNOWN CONFIGURATION ')
ENDIF
LLG=CDCONF == 'G'

IVSETSC(1) = NBSETSP
IF(NBSETSP == MYSETV) THEN
  IST = 1
ELSE
  IST = 0
ENDIF

CALL GSTATS(1862,0)
IF(NBSETSP == MYSETV) THEN
  ZSP(IST,:) = SPSP(:)
ENDIF
CALL GSTATS(1862,1)

IF(YGFL%NUMSPFLDS1>0) THEN
  IOFF=YGFL%NUMFLDS1-YGFL%NUMSPFLDS1
  IDIM3=YGFL%NUMSPFLDS1
ENDIF

IF(LLG) THEN
! Configuration where grid-point VOR,DIV transformed to spectral (for Jb calc.)
  IF(YGFL%NUMSPFLDS1>0) THEN
    CALL EDIR_TRANSAD(PSPSC2=ZSP(1:IST,:),PSPSC3A=SPA3(:,:,1:2+NFTHER),&
     & PSPSC3B=SPGFL, &
     & KPROMA=NPROMA,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,KVSETSC3B=NBSETLEV,&
     & PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,1:YT1%NDIM,:),PGP3B=GFLT1(:,:,IOFF+1:IOFF+IDIM3,:))  
  ELSE
    CALL EDIR_TRANSAD(PSPSC2=ZSP(1:IST,:),PSPSC3A=SPA3(:,:,1:2+NFTHER),&
     & KPROMA=NPROMA,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,&
     & PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,1:YT1%NDIM,:))  
  ENDIF
ELSE
  IF(YGFL%NUMSPFLDS1>0) THEN
    CALL EDIR_TRANSAD(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=zsp(1:IST,:),PSPSC3A=SPHV,&
     & PSPSC3B=SPGFL, &
     & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,KVSETSC3B=NBSETLEV,&
     & PGPUV=GMVT1(:,:,1:2,:),PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,3:YT1%NDIM,:),PGP3B=GFLT1(:,:,IOFF+1:IOFF+IDIM3,:),&
     & PMEANU=SPUB,PMEANV=SPVB)  
  ELSE
    CALL EDIR_TRANSAD(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=SPHV,&
     & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,&
     & PGPUV=GMVT1(:,:,1:2,:),PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,3:YT1%NDIM,:),PMEANU=SPUB,PMEANV=SPVB)  
  ENDIF
ENDIF

CALL GSTATS(1867,0)
IF(NBSETSP == MYSETV) THEN
  SPSP(:) = ZSP(IST,:)
ENDIF
CALL GSTATS(1867,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIR_MDLAD',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE ETRANSDIR_MDLAD
