SUBROUTINE ETRANSDIR_MDL(CDCONF)

!**** *ETRANSDIR_MDL * - Direct transforms for model

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL ETRANSDIR_MDL(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        CDCONF - configuration of work

!        Called by TRANSDIRH

!     Externals.
!     ----------
!     DIR_TRANS - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!     Modified : 02-09-30 P. Smolikova (EBIPAUX called for biperiodic. if d4 in NH)
!     R. El Khatib 03-05-07 Conf 'U' where geographical wind is transformed the reduced
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        Y. Seity and G. Radnoti 03-09-29 phasing for AL27 (new data flow) 
!        G. Hello 03-11 bug correction for auxillary variable (LVDAUX)
!        O. Spaniel Oct-2004 phasing for AL29
!        R. Brozkova Jul-2005 VDAUX structure => standard GMV structures:
!                             cleaning the specific VDAUX structure
!        K. Yessad (Aug 2009): cleaning
!        B. Bochenek 15-04-2013 - Phasing cy40, coherence with modified modules
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM    ,ONLY : NSPEC2 , NPROMA
USE YOMDIMF   ,ONLY : NFTHER
USE YOMDIMV   ,ONLY : NFLEVL ,NFLSUR
USE YOMMP     ,ONLY : NBSETLEV,NBSETSP
USE YOMMP0    ,ONLY : MYSETV
USE YOMSP     ,ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSP ,SPGFL ,  SPA3,&
       &SPUB      ,SPVB   ,SPVOR_FLT,SPDIV_FLT,  SPUB_FLT, SPVB_FLT
USE YOMGFL    ,ONLY : GFLT1
USE YOM_YGFL  ,ONLY : YGFL
USE YOMGMV    ,ONLY : GMV,GMVT1,GMVT1S,YT0,YT1
USE YOMDYNDIFF  , ONLY : LGRADSP

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1),INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

REAL(KIND=JPRB),       ALLOCATABLE :: ZSPU(:,:), ZSPV(:,:)
REAL(KIND=JPRB)    :: ZSP(1,NSPEC2)
INTEGER(KIND=JPIM) :: IVSETSC(1)
INTEGER(KIND=JPIM) :: IST,IOFF,IDIM3,IDIMT1
LOGICAL :: LLOK, LLG, LLU
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "edir_trans.h"

#include "abor1.intfb.h"
#include "euvgeovd.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIR_MDL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLOK = CDCONF == 'A'.OR.CDCONF == 'G'.OR.CDCONF == 'U'
IF(.NOT. LLOK)THEN
  CALL ABOR1('TRANSDIR_MDL - UNKNOWN CONFIGURATION ')
ENDIF
LLG = CDCONF == 'G'
LLU = CDCONF == 'U'

IVSETSC(1) = NBSETSP
IF(NBSETSP == MYSETV) THEN
  IST = 1
ELSE
  IST = 0
ENDIF

IF(YGFL%NUMSPFLDS1 > 0) THEN
  IOFF  = YGFL%NUMFLDS1-YGFL%NUMSPFLDS1
  IDIM3 = YGFL%NUMSPFLDS1
ENDIF

IDIMT1=YT1%NDIM

IF(LLG.OR.LLU) THEN
! Configuration where grid-point VOR,DIV transformed to spectral (for Jb calc.)
  IF(YGFL%NUMSPFLDS1>0) THEN
    CALL EDIR_TRANS(PSPSC2=ZSP(1:IST,:),PSPSC3A=SPA3(:,:,1:2+NFTHER),&
     & PSPSC3B=SPGFL, &
     & KPROMA=NPROMA,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,KVSETSC3B=NBSETLEV,&
     & PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,1:IDIMT1,:),PGP3B=GFLT1(:,:,IOFF+1:IOFF+IDIM3,:))  
  ELSE
    CALL EDIR_TRANS(PSPSC2=ZSP(1:IST,:),PSPSC3A=SPA3(:,:,1:2+NFTHER),&
     & KPROMA=NPROMA,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,&
     & PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,1:IDIMT1,:))  
  ENDIF
ELSEIF(YT1%NDIM>2) THEN

  IF( LGRADSP ) THEN
    CALL EDIR_TRANS(PSPVOR=SPVOR_FLT,PSPDIV=SPDIV_FLT, &
     & KVSETUV=NBSETLEV,KPROMA=NPROMA,&
     & PGPUV=GMV(:,:,YT0%MSGRTL:YT0%MSGRTM,:),&
     & PMEANU=SPUB_FLT,PMEANV=SPVB_FLT)
  ENDIF

! Normal configuration (u,v grid-point to vor,div spectral)
  IF(YGFL%NUMSPFLDS1>0) THEN
    CALL EDIR_TRANS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=SPHV,&
     & PSPSC3B=SPGFL, &
     & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,KVSETSC3B=NBSETLEV,&
     & PGPUV=GMVT1(:,:,1:2,:),PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,3:IDIMT1,:),PGP3B=GFLT1(:,:,IOFF+1:IOFF+IDIM3,:),&
     & PMEANU=SPUB,PMEANV=SPVB)  
  ELSE
    CALL EDIR_TRANS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=SPHV,&
     & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3A=NBSETLEV,&
     & PGPUV=GMVT1(:,:,1:2,:),PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,3:IDIMT1,:),PMEANU=SPUB,PMEANV=SPVB)
  ENDIF
ELSE
  IF( LGRADSP ) THEN
    CALL EDIR_TRANS(PSPVOR=SPVOR_FLT,PSPDIV=SPDIV_FLT,KVSETUV=NBSETLEV,&
     & KPROMA=NPROMA,PGPUV=GMV(:,:,YT0%MSGRTL:YT0%MSGRTM,:),&
     & PMEANU=SPUB_FLT,PMEANV=SPVB_FLT)
  ENDIF
! Normal configuration (u,v grid-point to vor,div spectral)
  IF(YGFL%NUMSPFLDS1>0) THEN
    CALL EDIR_TRANS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=ZSP(1:IST,:),&
     & PSPSC3B=SPGFL, &
     & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
     & KVSETSC3B=NBSETLEV,&
     & PGPUV=GMVT1(:,:,1:2,:),PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PGP3A=GMVT1(:,:,3:IDIMT1,:),PGP3B=GFLT1(:,:,IOFF+1:IOFF+IDIM3,:),&
     & PMEANU=SPUB,PMEANV=SPVB)
  ELSE
    CALL EDIR_TRANS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=ZSP(1:IST,:),&
     & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
     & PGPUV=GMVT1(:,:,1:2,:),PGP2=GMVT1S(:,1:YT1%NDIMS,:),&
     & PMEANU=SPUB,PMEANV=SPVB)
  ENDIF
ENDIF

IST=1
 
IF(NFLEVL > 0 .AND. LLU) THEN
  ALLOCATE(ZSPU(NFLSUR,NSPEC2))
  ALLOCATE(ZSPV(NFLSUR,NSPEC2))
  ! For this specific case we use YT1%MU. An other solution 
  ! would have been to use SPVOR and SPDIV
  ZSPU(1:NFLEVL,:) = SPA3(1:NFLEVL,:,YT1%MU)
  ZSPV(1:NFLEVL,:) = SPA3(1:NFLEVL,:,YT1%MV)
  CALL EUVGEOVD(ZSPU,ZSPV,SPVOR,SPDIV,SPUB,SPVB)
  DEALLOCATE(ZSPU)
  DEALLOCATE(ZSPV)
ENDIF

CALL GSTATS(1859,0)
IF(NBSETSP == MYSETV) THEN
  SPSP(:) = ZSP(IST,:)
ENDIF
CALL GSTATS(1859,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIR_MDL',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSDIR_MDL
