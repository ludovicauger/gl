SUBROUTINE TRANSDIR_MDLAD(CDCONF)

!**** *TRANSDIR_MDLAD * - Direct transforms for model (adjoint)

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL TRANSDIR_MDLAD(...)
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
!        Modified : 03-08-01 M.Hamrud - GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFTHER ,NSPEC2 , NPROMA
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSP,  SPGFL,SPA3
USE YOMGFL   , ONLY : GFLT1
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : GMVT1,GMVT1S,YT1

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1),INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

REAL(KIND=JPRB)    :: ZSP(1,NSPEC2)
INTEGER(KIND=JPIM) :: IVSETSC(1)
INTEGER(KIND=JPIM) :: IST,IOFF,IDIM3
LOGICAL :: LLOK, LLG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "dir_transad.h"
END INTERFACE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSDIR_MDLAD',0,ZHOOK_HANDLE)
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

CALL GSTATS(1872,0)
IF(NBSETSP == MYSETV) THEN
  ZSP(IST,:) = SPSP(:)
ENDIF
CALL GSTATS(1872,1)

IF(YGFL%NUMSPFLDS1>0) THEN
  IOFF=YGFL%NUMFLDS1-YGFL%NUMSPFLDS1
  IDIM3=YGFL%NUMSPFLDS1
ENDIF

IF(LLG) THEN
! Configuration where grid-point VOR,DIV transformed to spectral (for Jb calc.)
  IF(YGFL%NUMSPFLDS1>0) THEN
    CALL DIR_TRANSAD(PSPSC2=ZSP(1:IST,:),PSPSC3A=SPA3(:,:,1:2+NFTHER),&
     & PSPSC3B=SPGFL, &
     & KPROMA=NPROMA,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,KVSETSC3B=NBSETLEV,&
     & PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,1:YT1%NDIM,:),PGP3B=GFLT1(:,:,IOFF+1:IOFF+IDIM3,:))  
  ELSE
    CALL DIR_TRANSAD(PSPSC2=ZSP(1:IST,:),PSPSC3A=SPA3(:,:,1:2+NFTHER),&
     & KPROMA=NPROMA,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,&
     & PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,1:YT1%NDIM,:))  
  ENDIF
ELSE
  IF(YGFL%NUMSPFLDS1>0) THEN
    CALL DIR_TRANSAD(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=zsp(1:IST,:),PSPSC3A=SPHV,&
     & PSPSC3B=SPGFL, &
     & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,KVSETSC3B=NBSETLEV,&
     & PGPUV=GMVT1(:,:,1:2,:),PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,3:YT1%NDIM,:),PGP3B=GFLT1(:,:,IOFF+1:IOFF+IDIM3,:))  
  ELSE
    CALL DIR_TRANSAD(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=SPHV,&
     & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,&
     & PGPUV=GMVT1(:,:,1:2,:),PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,3:YT1%NDIM,:))  
  ENDIF
ENDIF

CALL GSTATS(1823,0)
IF(NBSETSP == MYSETV) THEN
  SPSP(:) = ZSP(IST,:)
ENDIF
CALL GSTATS(1823,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSDIR_MDLAD',1,ZHOOK_HANDLE)
END SUBROUTINE TRANSDIR_MDLAD
