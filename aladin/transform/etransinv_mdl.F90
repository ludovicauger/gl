SUBROUTINE ETRANSINV_MDL(PSPVOR,PSPDIV,PSPMEANU,PSPMEANV,PSPSP,PSPSV,&
		       &PSPHV,PGP,PSPVDAUX,PGPAUX,LDERR)

!**** *ETRANSINV_MDL * - Inverse transforms for model

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINV_MDL(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PSPVOR - spectral vorticity
!        PSPDIV - spectral divergence
!        PSPSP  - spectral surface pressure
!        PSPSV  - spectral passive scalar variables
!        PSPHV  - spectral thermodynamic variables
!        PGP    - gridpoint fields
!        PSPVDAUX - auxiliary sp variable for vert.div.in NH 
!                (optional argument)
!        PGPAUX - auxiliary gridpoint fields (optional argument)
!        LDERR  - TRUE if derivatives required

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
!        Modified : 02-09-30 P. Smolikova (PGPAUX transf. for d4 in NH)

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL ,NFTHER ,NFPASS ,NSPEC2 ,NFLEVG, &
                     &LVOR   ,LUVDER ,LADER  ,NPROMA
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV
USE YOMAUX   , ONLY : NFVDAUX

IMPLICIT NONE

REAL_B :: PSPVOR(:,:) ,PSPDIV(:,:)
REAL_B :: PSPMEANU(:),PSPMEANV(:)
REAL_B :: PSPSV(:,:,:),PSPHV(:,:,:)
REAL_B :: PSPSP(:)

REAL_B :: PGP(:,:,:)
REAL_B ,OPTIONAL ,INTENT(IN)  :: PSPVDAUX(:,:)
REAL_B ,OPTIONAL ,INTENT(OUT) :: PGPAUX(:,:,:)

LOGICAL :: LDERR

! === END OF INTERFACE BLOCK ===

INTEGER_M :: IST,JJ,ISTG
LOGICAL :: LLUVDER,LLVOR,LLSCDERS,LLDIVGP

REAL_B,ALLOCATABLE :: ZSP(:,:)
INTEGER_M,ALLOCATABLE :: IVSETSC(:) ! V-set for spectral scalar fields

EXTERNAL FSPGLH

INTERFACE
#include "einv_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

ALLOCATE(ZSP(NFLEVL*(NFTHER+NFPASS)+1,NSPEC2))
ALLOCATE(IVSETSC(NFLEVG*(NFTHER+NFPASS)+1))

LLUVDER  = LUVDER .AND. LDERR
LLVOR    = LVOR   .AND. LDERR
LLSCDERS = LDERR
LLDIVGP  = LDERR

! We have to join up all the spectral scalar fields before calling INV_TRANS
! for efficiency

IST = 1
IF(NBSETSP == MYSETV) THEN
  ZSP(IST,:) = PSPSP(:)
  IST = IST+1
ENDIF
IVSETSC(1) = NBSETSP
ISTG=2
DO JJ=1,NFPASS
  ZSP(IST:IST+NFLEVL-1,:) = PSPSV(1:NFLEVL,:,JJ)
  IVSETSC(ISTG:ISTG+NFLEVG-1) = NBSETLEV(1:NFLEVG)
  IST = IST+NFLEVL
  ISTG = ISTG+NFLEVG
ENDDO
DO JJ=1,NFTHER
  ZSP(IST:IST+NFLEVL-1,:) = PSPHV(1:NFLEVL,:,JJ)
  IVSETSC(ISTG:ISTG+NFLEVG-1) = NBSETLEV(1:NFLEVG)
  IST = IST+NFLEVL
  ISTG = ISTG+NFLEVG
ENDDO

IST = IST-1
ISTG = ISTG-1

IF (LLSCDERS) THEN
    CALL EINV_TRANS(PSPVOR=PSPVOR,PSPDIV=PSPDIV,PSPSCALAR=ZSP(1:IST,:),&
                   LDSCDERS=LLSCDERS,LDVORGP=LLVOR,LDDIVGP=LLDIVGP,&
                   LDUVDER=LLUVDER,&
                   KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC=IVSETSC(1:ISTG),&
                   PGP=PGP,PMEANU=PSPMEANU,PMEANV=PSPMEANV)
ELSE
    CALL EINV_TRANS(PSPVOR=PSPVOR,PSPDIV=PSPDIV,PSPSCALAR=ZSP(1:IST,:),&
                   LDVORGP=LLVOR,LDDIVGP=LLDIVGP,LDUVDER=LLUVDER,&
                   KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC=IVSETSC(1:ISTG),&
                   PGP=PGP,PMEANU=PSPMEANU,PMEANV=PSPMEANV)
ENDIF

DEALLOCATE(ZSP)
DEALLOCATE(IVSETSC)

IF ((PRESENT(PGPAUX).AND..NOT.PRESENT(PSPVDAUX)).OR. &
  & (.NOT.PRESENT(PGPAUX).AND.PRESENT(PSPVDAUX))) THEN
  CALL ABOR1('ETRANSINV_MDL: PGPAUX AND PSPVDAUX USED ONLY TOGETHER')
ENDIF
IF (PRESENT(PGPAUX)) THEN
  ALLOCATE(ZSP(NFLEVL*NFVDAUX,NSPEC2))
  ALLOCATE(IVSETSC(NFVDAUX*NFLEVG))

  IST = 1
  ISTG = 1
  DO JJ=1,NFVDAUX
    ZSP(IST:IST+NFLEVL-1,:) = PSPVDAUX(1:NFLEVL,:)
    IVSETSC(ISTG:ISTG+NFLEVG-1) = NBSETLEV(1:NFLEVG)
    IST = IST+NFLEVL
    ISTG = ISTG+NFLEVG
  ENDDO
  IST = IST-1
  ISTG = ISTG-1

  IF (LLSCDERS) THEN
    CALL EINV_TRANS(PSPSCALAR=ZSP(1:IST,:),LDSCDERS=LLSCDERS,&
                   KPROMA=NPROMA,KVSETSC=IVSETSC(1:ISTG),PGP=PGPAUX)
  ELSE
    CALL EINV_TRANS(PSPSCALAR=ZSP(1:IST,:),KPROMA=NPROMA,&
		   &KVSETSC=IVSETSC(1:ISTG),PGP=PGPAUX)
  ENDIF

  DEALLOCATE(ZSP)
  DEALLOCATE(IVSETSC)
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE ETRANSINV_MDL
