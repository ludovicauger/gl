SUBROUTINE ETRANSINV_FP(PGP)

!**** *ETRANSINV_FP * - Inverse transforms for model

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINV_FP(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PGP    - gridpoint fields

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
!    R. El Khatib : 01-03-28 optimisation
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSDYN
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMFPSP  , ONLY : SPAFP    ,SPBFP
USE YOMDIM   , ONLY : NSPEC2   ,NPROMA
USE YOMFPC   , ONLY : NFPDOM
USE YEMSP    , ONLY : SPUB     ,SPVB

IMPLICIT NONE
REAL_B :: PGP(:,:,:)

! === END OF INTERFACE BLOCK ===

INTEGER_M :: J, INC

REAL_B, ALLOCATABLE :: ZSPSCA(:,:), ZSPVOR(:,:), ZSPDIV(:,:)
REAL_B, ALLOCATABLE :: ZMEANU(:), ZMEANV(:)

INTEGER_M, ALLOCATABLE :: IVSETSC(:), IVSETVD(:)

INTEGER_M :: IDIMSCA  ! Number of scalar fields for the spectral transforms
INTEGER_M :: IDIMGT0  ! Number of fields in output gridpoint array
INTEGER_M :: IDIMVD   ! Number of vorticity/divergence fields for the spectral direct transforms
INTEGER_M :: IVOR     ! last pointer of vorticity fields in ZSPVOR
INTEGER_M :: IDIV     ! last pointer of divergence fields in ZSPDIV
INTEGER_M :: ISCA     ! last pointer of scalar fields in ZSPSCA
INTEGER_M :: ISPA     ! last pointer of divergence fields in SPAFP
INTEGER_M :: ISPB     ! last pointer of scalar fields in SPBFP
INTEGER_M :: IMNU     ! last pointer of mean U in SPUB
INTEGER_M :: IMNV     ! last pointer of mean V in SPVB

INTERFACE
#include "einv_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

!    1. Count fields

IDIMGT0=0
IDIMSCA=0
DO J=1,JPOSDYN
  INC=1+QFPTYPE%IDIL(J)*(NFPDOM-1)
! later :
! INC=0
! DO  JLEV=1, QFPTYPE%ILEV(J)
!   INC  = INC  + (1+QFPTYPE%IDIL(J)*(QFPTYPE%IDOM(JLEV,J)-1))
! ENDDO
  IDIMSCA = IDIMSCA + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*INC*&
   &MIN(1,MAX(QFPTYPE%ILEI(J)+1,0))
  IDIMGT0 = IDIMGT0 + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*INC
ENDDO
IF (MOD(IDIMGT0-IDIMSCA,2) /= 0) THEN
  CALL ABOR1('TRANSINV_FP : INTERNAL ERROR ON IDIMGT0-IDIMSCA => SEE SUVPOS')
ELSE
  IDIMVD=(IDIMGT0-IDIMSCA)/2
ENDIF

!    2. Allocation & setups

ALLOCATE(ZSPVOR(IDIMVD,NSPEC2))
ALLOCATE(ZSPDIV(IDIMVD,NSPEC2))
ALLOCATE(ZSPSCA(IDIMSCA,NSPEC2))
ALLOCATE(IVSETSC(IDIMSCA))
ALLOCATE(IVSETVD(IDIMVD))
ALLOCATE(ZMEANU(IDIMVD))
ALLOCATE(ZMEANV(IDIMVD))

IF (IDIMSCA > 0) THEN
  IVSETSC(:)=1 ! temporary
ENDIF
IF (IDIMVD > 0) THEN
  IVSETVD(:)=1 ! temporary
ENDIF

!    3. Transfer from the post-processing spectral arrays

IVOR=1
IDIV=1
ISCA=1
ISPA=1
ISPB=1
IMNU=1
IMNV=1
DO J=1,JPOSDYN
  IF (QFPTYPE%LL(J) .AND. (QFPTYPE%IFIT(J) == 1)) THEN
    INC=QFPTYPE%ILEV(J)*(1+QFPTYPE%IDIL(J)*(NFPDOM-1))
! later :
! INC=0
! DO  JLEV=1, QFPTYPE%ILEV(J)
!   INC  = INC  + (1+QFPTYPE%IDIL(J)*(QFPTYPE%IDOM(JLEV,J)-1))
! ENDDO
    IF (QFPTYPE%ILEI(J) >= 0) THEN
!     Scalar
      IF (QFPTYPE%IDIL(J) == 0) THEN
        ZSPSCA(ISCA:ISCA+INC-1,:)=SPAFP(ISPA:ISPA+INC-1,:)
        ISPA=ISPA+INC
      ELSE
        ZSPSCA(ISCA:ISCA+INC-1,:)=SPBFP(ISPB:ISPB+INC-1,:)
        ISPB=ISPB+INC
      ENDIF
      ISCA=ISCA+INC
    ELSEIF(QFPTYPE%ILEI(J)== -1) THEN
!     "Vor" to be transformed into (U,V) => treated at the same time as "Div" for (U,V)
      CYCLE
    ELSEIF(QFPTYPE%ILEI(J) == -2) THEN
!     "Div" to be transform into (U,V) => treat Vor as well
      IF (QFPTYPE%IDIL(-QFPTYPE%ILED(J)) == 0) THEN
        ZSPVOR(IVOR:IVOR+INC-1,:)=SPAFP(ISPA:ISPA+INC-1,:)
        ISPA=ISPA+INC
      ELSE
        ZSPVOR(IVOR:IVOR+INC-1,:)=SPBFP(ISPB:ISPB+INC-1,:)
        ISPB=ISPB+INC
      ENDIF
      ZMEANU(IVOR:IVOR+INC-1)=SPUB(IMNU:IMNU+INC-1)
      IMNU=IMNU+INC
      IVOR=IVOR+INC
      IF (QFPTYPE%IDIL(J) == 0) THEN
        ZSPDIV(IDIV:IDIV+INC-1,:)=SPAFP(ISPA:ISPA+INC-1,:)
        ISPA=ISPA+INC
      ELSE
        ZSPDIV(IDIV:IDIV+INC-1,:)=SPBFP(ISPB:ISPB+INC-1,:)
        ISPB=ISPB+INC
      ENDIF
      ZMEANV(IDIV:IDIV+INC-1)=SPVB(IMNV:IMNV+INC-1)
      IMNV=IMNV+INC
      IDIV=IDIV+INC
    ENDIF
  ENDIF
ENDDO

!    4. Spectral transforms

IF (IDIMSCA > 0 .AND. IDIMVD > 0) THEN
  CALL EINV_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),PSPSCALAR=ZSPSCA(:,:),&
   &KPROMA=NPROMA,KVSETUV=IVSETVD(:),KVSETSC=IVSETSC(:),PGP=PGP(:,:,:),&
   &PMEANU=ZMEANU(:),PMEANV=ZMEANV(:))
ELSEIF (IDIMSCA > 0 ) THEN
  CALL EINV_TRANS(PSPSCALAR=ZSPSCA(:,:),KPROMA=NPROMA,KVSETSC=IVSETSC(:),&
   &PGP=PGP(:,:,:))
ELSEIF (IDIMVD > 0) THEN
  CALL EINV_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),KPROMA=NPROMA,&
   &KVSETUV=IVSETVD(:),PGP=PGP(:,:,:),PMEANU=ZMEANU(:),PMEANV=ZMEANV(:))
ELSE
  CALL ABOR1('ETRANSINV_FP : NO FIELDS TO TRANSFORM')
ENDIF

!    5. Deallocations

DEALLOCATE(ZSPVOR)
DEALLOCATE(ZSPDIV)
DEALLOCATE(ZSPSCA)
DEALLOCATE(IVSETSC)
DEALLOCATE(IVSETVD)
DEALLOCATE(ZMEANU)
DEALLOCATE(ZMEANV)

!     ------------------------------------------------------------------

RETURN

END SUBROUTINE ETRANSINV_FP
