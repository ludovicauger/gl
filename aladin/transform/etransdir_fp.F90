SUBROUTINE ETRANSDIR_FP(PGP)

!**** *ETRANSDIR_FP * - Direct transforms for Full-Pos

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL TRANSDIR_FP(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PGP    - gridpoint fields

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
!    R. El Khatib : 01-03-28 More appropriate ordering
!     ------------------------------------------------------------------

#include "tsmbkind.h"
USE PARFPOS  , ONLY : JPOSDYN
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMFPSP  , ONLY : SPAFP    ,SPDFP
USE YOMDIM   , ONLY : NSPEC2   ,NPROMA
USE YEMSP    , ONLY : SPUB     ,SPVB

IMPLICIT NONE



REAL_B :: PGP(:,:,:)

! === END OF INTERFACE BLOCK ===

INTEGER_M :: J, JF, JSP, INC

REAL_B, ALLOCATABLE :: ZSPSCA(:,:), ZSPVOR(:,:), ZSPDIV(:,:)
REAL_B, ALLOCATABLE :: ZMEANU(:), ZMEANV(:)

INTEGER_M, ALLOCATABLE :: IVSETSC(:), IVSETVD(:)

INTEGER_M :: IDIMSCA  ! Number of scalar fields for the spectral transforms
INTEGER_M :: IDIMGT1  ! Number of fields in input gridpoint array
INTEGER_M :: IDIMVD   ! Number of vorticity/divergence fields for the spectral direct transforms (even number)
INTEGER_M :: IVOR     ! last pointer of vorticity fields in ZSPVOR
INTEGER_M :: IDIV     ! last pointer of divergence fields in ZSPDIV
INTEGER_M :: ISCA     ! last pointer of scalar fields in ZSPSCA
INTEGER_M :: ISPA     ! last pointer of divergence fields in SPAFP
INTEGER_M :: ISPD     ! last pointer of scalar fields in SPDFP
INTEGER_M :: IMNU     ! last pointer of mean U
INTEGER_M :: IMNV     ! last pointer of mean V


INTERFACE
#include "edir_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

!    1. Count fields

IDIMGT1=0
IDIMSCA=0
DO J=1,JPOSDYN
  IDIMSCA = IDIMSCA + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*QFPTYPE%ISKP(J)*&
   &MAX(0,(1-ABS(QFPTYPE%ILED(J))))
  IDIMGT1 = IDIMGT1 + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*QFPTYPE%ISKP(J)
ENDDO
IF (MOD(IDIMGT1-IDIMSCA,2) /= 0) THEN
  CALL ABOR1('TRANSINV_FP : INTERNAL ERROR ON IDIMGT1-IDIMSCA => SEE SUVPOS')
ELSE
  IDIMVD=(IDIMGT1-IDIMSCA)/2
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

!    3. Spectral transforms

IF (IDIMSCA > 0 .AND. IDIMVD > 0) THEN
  CALL EDIR_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),PSPSCALAR=ZSPSCA(:,:),&
   &KPROMA=NPROMA,KVSETUV=IVSETVD(:),KVSETSC=IVSETSC(:),PGP=PGP(:,:,:),&
   &PMEANU=ZMEANU(:),PMEANV=ZMEANV(:))
ELSEIF (IDIMSCA > 0 ) THEN
  CALL EDIR_TRANS(PSPSCALAR=ZSPSCA(:,:),KPROMA=NPROMA,KVSETSC=IVSETSC(:),&
   &PGP=PGP(:,:,:))
ELSEIF (IDIMVD > 0) THEN
  CALL EDIR_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),KPROMA=NPROMA,&
   &KVSETUV=IVSETVD(:),PGP=PGP(:,:,:),PMEANU=ZMEANU(:),PMEANV=ZMEANV(:))
ELSE
  CALL ABOR1('ETRANSDIR_FP : NO FIELDS TO TRANSFORM')
ENDIF

!    4. Transfer to the post-processing spectral arrays

IVOR=1
IDIV=1
ISCA=1
ISPA=1
ISPD=1
IMNU=1
IMNV=1
DO J=1,JPOSDYN
  IF (QFPTYPE%LL(J) .AND. (QFPTYPE%IFIT(J) == 1)) THEN
    INC=QFPTYPE%ILEV(J)
    IF (QFPTYPE%ILED(J) == 0) THEN
!     Scalar
      IF (QFPTYPE%IDIL(J) == 0) THEN
        SPAFP(ISPA:ISPA+INC-1,:)=ZSPSCA(ISCA:ISCA+INC-1,:)
        ISPA=ISPA+INC
      ELSE
        SPDFP(ISPD:ISPD+INC-1,:)=ZSPSCA(ISCA:ISCA+INC-1,:)
        ISPD=ISPD+INC
      ENDIF
      ISCA=ISCA+INC
    ELSEIF(QFPTYPE%ILED(J)==1) THEN
!     Single "U" as vorticity here => will be treated at the same time as "V"/Div
      CYCLE
    ELSEIF(QFPTYPE%ILED(J) < 0) THEN
!     Single "V" as divergence here => treat "U"/vor as well
      IF (QFPTYPE%IDIL(-QFPTYPE%ILED(J)) == 0) THEN
        SPAFP(ISPA:ISPA+INC-1,:)=ZSPVOR(IVOR:IVOR+INC-1,:)
        ISPA=ISPA+INC
      ELSE
        SPDFP(ISPD:ISPD+INC-1,:)=ZSPVOR(IVOR:IVOR+INC-1,:)
        ISPD=ISPD+INC
      ENDIF
      SPUB(IMNU:IMNU+INC-1)=ZMEANU(IVOR:IVOR+INC-1)
      IMNU=IMNU+INC
      IVOR=IVOR+INC
      IF (QFPTYPE%IDIL(J) == 0) THEN
        SPAFP(ISPA:ISPA+INC-1,:)=ZSPDIV(IDIV:IDIV+INC-1,:)
        ISPA=ISPA+INC
      ELSE
        SPDFP(ISPD:ISPD+INC-1,:)=ZSPDIV(IDIV:IDIV+INC-1,:)
        ISPD=ISPD+INC
      ENDIF
      SPVB(IMNV:IMNV+INC-1)=ZMEANV(IDIV:IDIV+INC-1)
      IMNV=IMNV+INC 
      IDIV=IDIV+INC
    ELSEIF(QFPTYPE%ILED(J)==2) THEN
!     Pair (Vor,Div) => select Vor
      IF (QFPTYPE%IDIL(J) == 0) THEN
        SPAFP(ISPA:ISPA+INC-1,:)=ZSPVOR(IVOR:IVOR+INC-1,:)
        ISPA=ISPA+INC
      ELSE
        SPDFP(ISPD:ISPD+INC-1,:)=ZSPVOR(IVOR:IVOR+INC-1,:)
        ISPD=ISPD+INC
      ENDIF
      IVOR=IVOR+INC
      IDIV=IDIV+INC
    ELSEIF(QFPTYPE%ILED(J)==3) THEN
!     Pair (Vor,Div) => select Div
      IF (QFPTYPE%IDIL(J) == 0) THEN
        SPAFP(ISPA:ISPA+INC-1,:)=ZSPDIV(IDIV:IDIV+INC-1,:)
        ISPA=ISPA+INC
      ELSE
        SPDFP(ISPD:ISPD+INC-1,:)=ZSPDIV(IDIV:IDIV+INC-1,:)
        ISPD=ISPD+INC
      ENDIF
      IDIV=IDIV+INC
      IVOR=IVOR+INC
    ENDIF
  ENDIF
ENDDO

!    6. Deallocations

DEALLOCATE(ZSPVOR)
DEALLOCATE(ZSPDIV)
DEALLOCATE(ZSPSCA)
DEALLOCATE(IVSETSC)
DEALLOCATE(IVSETVD)
DEALLOCATE(ZMEANU)
DEALLOCATE(ZMEANV)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ETRANSDIR_FP


