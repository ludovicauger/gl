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

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : NFTHER
USE YOMMP0   , ONLY : MYSETV
USE YOMMP    , ONLY : YRMP
USE YOMSP    , ONLY : SPVOR, SPDIV, SPHV, SPSP, SPGFL, SPA3, SPVOR_FLT, SPDIV_FLT  
USE YOMGFL   , ONLY : GFLT1
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : GMV, GMVT1, GMVT1S, YT0, YT1
USE YOMDYNA   ,ONLY : LGRADSP
USE YOMGEM   , ONLY : YRGEM
!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1),INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

REAL(KIND=JPRB)    :: ZSP(1,YRDIM%NSPEC2)
INTEGER(KIND=JPIM) :: IVSETSC(1)
INTEGER(KIND=JPIM) :: IST,IOFF,IDIM3
LOGICAL :: LLOK, LLG
REAL(KIND=JPRB), ALLOCATABLE :: ZGRAD(:,:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JKGLO, JLEV, IBL, JROF, ICEND
!     ------------------------------------------------------------------

#include "dir_transad.h"

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NSPEC2=>YRDIM%NSPEC2, NPROMA=>YRDIM%NPROMA, NGPBLKS=>YRDIM%NGPBLKS, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & NBSETLEV=>YRMP%NBSETLEV, NBSETSP=>YRMP%NBSETSP)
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

  IF( LGRADSP ) THEN
    ALLOCATE(ZGRAD(NPROMA,NFLEVG,2,NGPBLKS))
    ZGRAD(:,:,:,:)=0.0_JPRB
    CALL DIR_TRANSAD(PSPVOR=SPVOR_FLT,PSPDIV=SPDIV_FLT,KVSETUV=NBSETLEV,&
     &KPROMA=NPROMA,PGPUV=ZGRAD)
    !$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
    !$OMP& PRIVATE (JKGLO,IBL,ICEND) &
    !$OMP& PRIVATE (JROF,JLEV)
    DO JKGLO=1,NGPTOT,NPROMA
      IBL=(JKGLO-1)/NPROMA+1
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      DO JLEV=1,NFLEVG
        DO JROF=1,ICEND
          ! store the difference unfiltered-filtered rhs
          GMV(JROF,JLEV,YT0%MSGRTL,IBL) = GMV(JROF,JLEV,YT0%MSGRTL,IBL)+ZGRAD(JROF,JLEV,1,IBL)
          GMV(JROF,JLEV,YT0%MSGRTM,IBL) = GMV(JROF,JLEV,YT0%MSGRTM,IBL)+ZGRAD(JROF,JLEV,2,IBL)
        ENDDO
      ENDDO
    ENDDO
    !$OMP END PARALLEL DO
    DEALLOCATE(ZGRAD)
  ENDIF

  IF(YGFL%NUMSPFLDS1>0) THEN
    CALL DIR_TRANSAD(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=SPHV,&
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
END ASSOCIATE
END SUBROUTINE TRANSDIR_MDLAD
