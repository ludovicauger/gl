SUBROUTINE ETRANSDIR_MDLAD(CDCONF)

!**** *TRANSDIR_MDLAD * - Direct transforms for model (adjoint)

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL ETRANSDIR_MDLAD(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        CDCONF - configuration of work

!        Called by TRANSDIRHAD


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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LELAM
USE YOMDIM   , ONLY : NFTHER ,NSPEC2 , NPROMA,NUMP
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSP,  SPGFL,SPA3,SPUB      ,SPVB
USE YOMGFL   , ONLY : GFLT1
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : GMVT1,GMVT1S,YT1
USE YOMLAP   , ONLY : MYMS	,NASM0
USE YEMLAP   , ONLY : NESM0

IMPLICIT NONE

CHARACTER*1 CDCONF


REAL_B    :: ZSP(1,NSPEC2)
INTEGER_M :: IVSETSC(1)
INTEGER_M :: IST,IOFF,IDIM3
!     LOCAL LOGICAL SCALARS
LOGICAL :: LLOK, LLG

INTERFACE
#include "edir_transad.h"
END INTERFACE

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


IF(NBSETSP == MYSETV) THEN
  ZSP(IST,:) = SPSP(:)
ENDIF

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

IF(NBSETSP == MYSETV) THEN
  SPSP(:) = ZSP(IST,:)
ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE ETRANSDIR_MDLAD




