SUBROUTINE FPTSA_INV(PSCA,PVOR,PDIV,PUMEAN,PVMEAN)

!**** *FPTSA_INV * - Full-Pos Transfer Spectral Array - Inverse

!     Purpose
!     -------
!       To transfer the post-processing spectral array into the spectral
!       transforms arrays.

!**   Interface.  CALL FPTSA_INV(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PSCA   : scalar fields
!        PVOR   : vorticity fields
!        PDIV   : divergence fields
!        PUMEAN : U - mean wind (for LAM)
!        PVMEAN : V - mean wind (for LAM)

!     Externals.
!     ----------
!        None.

!     Reference.
!     ----------
!        Fullpos technical & users guide.

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*


!     Modifications.
!     --------------
!        Original : 03-02-11 From TRANSINV_FP
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN ,MYSFSET
USE YOMFPSP  , ONLY : SPBFP    ,UMEAN    ,VMEAN
USE YOMDIM   , ONLY : NSPEC2
USE YOMFPDIM , ONLY : NFPISCA  ,NFPIVEC  ,NFPUVMN
USE YOMCT0   , ONLY : LALLOPR
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

REAL_B, INTENT(OUT) :: PSCA(:,:)
REAL_B, INTENT(OUT) :: PVOR(:,:)
REAL_B, INTENT(OUT) :: PDIV(:,:)

REAL_B, INTENT (OUT), OPTIONAL :: PUMEAN(:), PVMEAN(:)

INTEGER_M :: J, INC, IJ, JLEV, JS, JF

INTEGER_M :: IVOR     ! last pointer of vorticity fields in PVOR
INTEGER_M :: IDIV     ! last pointer of divergence fields in PDIV
INTEGER_M :: ISCA     ! last pointer of scalar fields in PSCA
INTEGER_M :: ISPB     ! last pointer of scalar fields in SPBFP
INTEGER_M :: IMNU     ! last pointer of mean U
INTEGER_M :: IMNV     ! last pointer of mean V

LOGICAL :: LLAM       ! .TRUE. if limited area model

CHARACTER(LEN=33) :: CLFMT='(1X,''ARRAY '',A10,'' DEALLOCATED '')'

!     ------------------------------------------------------------------

!      1. Select model

LLAM=PRESENT(PUMEAN).AND.PRESENT(PVMEAN)

!      2. Fill from spectral post-processing arrays

IVOR=1
IDIV=1
ISCA=1
ISPB=1
IMNU=1
IMNV=1
DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  IF (QFPTYPE%ISF(IJ) >= 1) THEN
    SELECT CASE (QFPTYPE%ILED(IJ))
      CASE (1)
!       U  => put Vor
        DO JLEV=1, QFPTYPE%ILEV(IJ)
          IF (QFPTYPE%ISET(JLEV,IJ)==MYSFSET) THEN
            INC=QFPTYPE%ISPD(JLEV,IJ)
            DO JF=0,INC-1
              DO JS=1,NSPEC2 
                PVOR(IVOR+JF,JS)=SPBFP(ISPB+JF,JS)
              ENDDO
            ENDDO
            ISPB=ISPB+INC
            IF (LLAM) THEN
              PUMEAN(IVOR:IVOR+INC-1)=UMEAN(IMNU:IMNU+INC-1)
              IMNU=IMNU+INC
            ENDIF
            IVOR=IVOR+INC
          ENDIF
        ENDDO
      CASE (:-1)
!       V => put Div
        DO JLEV=1, QFPTYPE%ILEV(IJ)
          IF (QFPTYPE%ISET(JLEV,IJ)==MYSFSET) THEN
            INC=QFPTYPE%ISPD(JLEV,IJ)
            DO JF=0,INC-1
              DO JS=1,NSPEC2
                PDIV(IDIV+JF,JS)=SPBFP(ISPB+JF,JS)
              ENDDO
            ENDDO
            ISPB=ISPB+INC
            IF (LLAM) THEN
              PVMEAN(IDIV:IDIV+INC-1)=VMEAN(IMNV:IMNV+INC-1)
              IMNV=IMNV+INC
            ENDIF
            IDIV=IDIV+INC
          ENDIF
        ENDDO
      CASE (0,2,3)
!       "Scalar"
        DO JLEV=1, QFPTYPE%ILEV(IJ)
          IF (QFPTYPE%ISET(JLEV,IJ)==MYSFSET) THEN
            INC=QFPTYPE%ISPD(JLEV,IJ)
            DO JF=0,INC-1
              DO JS=1,NSPEC2
                PSCA(ISCA+JF,JS)=SPBFP(ISPB+JF,JS)
              ENDDO
            ENDDO 
            ISPB=ISPB+INC
            ISCA=ISCA+INC
          ENDIF
        ENDDO
    END SELECT
  ENDIF
ENDDO
IF (ISCA-1 /= NFPISCA) CALL ABOR1('FPTSA_INV : INTERNAL ERROR ISCA')
IF (IDIV+IVOR-2 /= 2*NFPIVEC) CALL ABOR1('FPTSA_INV : INTERNAL ERROR IDIV+IVOR')
IF (ISPB-1 /= NFPISCA+2*NFPIVEC) CALL ABOR1('FPTSA_INV : INTERNAL ERROR ISPB')
IF (LLAM) THEN
  IF (IMNU+IMNV-2 /= 2*NFPUVMN) CALL ABOR1 &
   & ('FPTSA_INV : INTERNAL ERROR IMNU/IMNV')
ENDIF

!      3. Deallocate spectral post-processing arrays

DEALLOCATE(SPBFP)
IF (LALLOPR) WRITE(NULOUT,CLFMT) 'SPBFP    '
IF (LLAM) THEN
  DEALLOCATE(UMEAN,VMEAN)
  IF (LALLOPR) WRITE(NULOUT,CLFMT) 'UMEAN    '
  IF (LALLOPR) WRITE(NULOUT,CLFMT) 'VMEAN    '
ENDIF

!     ------------------------------------------------------------------

RETURN

END SUBROUTINE FPTSA_INV
