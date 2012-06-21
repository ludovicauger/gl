SUBROUTINE TRANSINV_FP(PGP)

!**** *TRANSINV_FP * - Inverse transforms for model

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
!    R. El Khatib : 01-03-07 Fix
!    R. El Khatib : 01-03-28 optimisation
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN
USE YOMFPSP  , ONLY : SPBFP
USE YOMDIM   , ONLY : NSPEC2   ,NPROMA
USE YOMFPDIM , ONLY : NFPISCA  ,NFPIVEC  ,NFPISCAG ,NFPIVECG
USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : MYSETV

IMPLICIT NONE
REAL_B :: PGP(:,:,:)

! === END OF INTERFACE BLOCK ===

INTEGER_M :: J, INC, IJ, IPSCA, IPVEC, JLEV

REAL_B :: ZSPSCA(NFPISCA,NSPEC2)
REAL_B :: ZSPVOR(NFPIVEC,NSPEC2), ZSPDIV(NFPIVEC,NSPEC2)

INTEGER_M :: IVSETSC(NFPISCAG), IVSETVD(NFPIVECG)

INTEGER_M :: IVOR     ! last pointer of vorticity fields in ZSPVOR
INTEGER_M :: IDIV     ! last pointer of divergence fields in ZSPDIV
INTEGER_M :: ISCA     ! last pointer of scalar fields in ZSPSCA
INTEGER_M :: ISPB     ! last pointer of scalar fields in SPBFP

INTERFACE
#include "inv_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

!    2. Setups

IF (NPRTRV == 1) THEN
  IVSETSC(:)=1
  IVSETVD(:)=1
ELSE
  IPSCA=1
  IPVEC=1
  DO J=1,NFPOSDYN
    IJ=NFPTRDYN(J)
    IF (QFPTYPE%IFIT(IJ) == 1) THEN
      DO JLEV=1,QFPTYPE%ILEV(IJ)
        INC=QFPTYPE%ISPD(JLEV,IJ)
        IF (QFPTYPE%ILEI(IJ) >= 0) THEN
          IVSETSC(IPSCA:IPSCA+INC-1)=QFPTYPE%ISET(JLEV,IJ)
          IPSCA=IPSCA+INC
        ELSEIF(QFPTYPE%ILEI(IJ)== -1) THEN
!         "Vor/Div" to be transformed into (U,V)
          IVSETVD(IPVEC:IPVEC+INC-1)=QFPTYPE%ISET(JLEV,IJ)
          IPVEC=IPVEC+INC
        ENDIF
      ENDDO
    ENDIF
  ENDDO
  IF (IPSCA-1 /= NFPISCAG) CALL ABOR1('TRANSINV_FP : INTERNAL ERROR IPSCA')
  IF (IPVEC-1 /= NFPIVECG) CALL ABOR1('TRANSINV_FP : INTERNAL ERROR IPVEC')
ENDIF

!    3. Transfer from the post-processing spectral arrays

IVOR=1
IDIV=1
ISCA=1
ISPB=1
DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  IF (QFPTYPE%IFIT(IJ) == 1) THEN
    IF (QFPTYPE%ILEI(IJ) >= 0) THEN
!     Scalar ; nothing to do
      DO JLEV=1, QFPTYPE%ILEV(IJ)
        INC=QFPTYPE%ISPD(JLEV,IJ)
        IF (MYSETV == QFPTYPE%ISET(JLEV,IJ)) THEN
          ZSPSCA(ISCA:ISCA+INC-1,:)=SPBFP(ISPB:ISPB+INC-1,:)
          ISPB=ISPB+INC
          ISCA=ISCA+INC
        ENDIF
      ENDDO
    ELSEIF(QFPTYPE%ILEI(IJ)== -1) THEN
!     "Vor/Div" to be transformed into (U,V)
      DO JLEV=1, QFPTYPE%ILEV(IJ)
        INC=QFPTYPE%ISPD(JLEV,IJ)
        IF (MYSETV == QFPTYPE%ISET(JLEV,IJ)) THEN
          ZSPVOR(IVOR:IVOR+INC-1,:)=SPBFP(ISPB:ISPB+INC-1,:)
          ISPB=ISPB+INC
          IVOR=IVOR+INC
        ENDIF
      ENDDO 
      DO JLEV=1, QFPTYPE%ILEV(IJ)
        INC=QFPTYPE%ISPD(JLEV,IJ)
        IF (MYSETV == QFPTYPE%ISET(JLEV,IJ)) THEN
          ZSPDIV(IDIV:IDIV+INC-1,:)=SPBFP(ISPB:ISPB+INC-1,:)
          ISPB=ISPB+INC
          IDIV=IDIV+INC
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDDO
IF (ISCA-1 /= NFPISCA) CALL ABOR1('TRANSINV_FP : INTERNAL ERROR ISCA')
IF (IDIV+IVOR-2 /= 2*NFPIVEC) CALL ABOR1('TRANSINV_FP : INTERNAL ERROR IDIV+IVOR')
IF (ISPB-1 /= NFPISCA+2*NFPIVEC) CALL ABOR1('TRANSINV_FP : INTERNAL ERROR ISPB')

!    4. Spectral transforms

IF (NFPISCAG > 0 .AND. NFPIVECG > 0) THEN
  CALL INV_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),PSPSCALAR=ZSPSCA(:,:),&
   &KPROMA=NPROMA,KVSETUV=IVSETVD(:),KVSETSC=IVSETSC(:),PGP=PGP(:,:,:))
ELSEIF (NFPIVECG > 0 .AND. NFPISCAG == 0) THEN
  CALL INV_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),KPROMA=NPROMA,&
   &KVSETUV=IVSETVD(:),PGP=PGP(:,:,:))
ELSEIF (NFPISCAG > 0 .AND. NFPIVECG == 0) THEN
  CALL INV_TRANS(PSPSCALAR=ZSPSCA(:,:),KPROMA=NPROMA,KVSETSC=IVSETSC(:),&
   &PGP=PGP(:,:,:))
ENDIF

!     ------------------------------------------------------------------

RETURN

END SUBROUTINE TRANSINV_FP
