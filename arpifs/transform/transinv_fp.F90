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

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMFPSP  , ONLY : SPAFP    ,SPBFP
USE YOMFPC   , ONLY : NFPDOM
USE YOMFP4   , ONLY : NSPAFP   ,NSPBFP   ,NGT0FPB  ,NGT03FP
USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVABSV ,NLEVVORT ,LFIT3
USE YOMDIM   , ONLY : NPROMA   ,NSPEC2

IMPLICIT NONE
REAL_B :: PGP(:,:,:)

! === END OF INTERFACE BLOCK ===

INTEGER_M :: IFIELDS, IFIRST,ILAST,ISPA2FP, ISPA3FP,IST,JJ
REAL_B :: ZSP(NSPAFP+NSPBFP,NSPEC2)

INTERFACE
#include "inv_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

ISPA2FP = NGT0FPB-NGT03FP
ISPA3FP = NSPAFP-ISPA2FP

! No provision yet for vertical distribution of spectral fields
IF (NLEVUMOM > 0.AND.LFIT3) THEN
  IFIELDS = ISPA3FP-2*NLEVUMOM
ELSE
  IFIELDS = ISPA3FP
ENDIF
IFIRST = ISPA3FP-IFIELDS+1
ILAST  = ISPA3FP

IST = 1
IF (IFIELDS > 0) THEN
  ZSP(IST:IST+IFIELDS-1,:) = SPAFP(IFIRST:ILAST,:)
  IST = IST+IFIELDS
ENDIF
IF (NSPBFP > 0) THEN
  ZSP(IST:IST+NSPBFP-1,:) = SPBFP(:,:)
  IST = IST+NSPBFP
ENDIF
IF(ISPA2FP > 0) THEN
  IFIRST=NSPAFP-ISPA2FP+1
  ILAST=NSPAFP
  ZSP(IST:IST+ISPA2FP-1,:) = SPAFP(IFIRST:ILAST,:)
  IST = IST+ISPA2FP
ENDIF
IST = IST-1

IF (NLEVUMOM > 0.AND.LFIT3) THEN
  IF (IST > 0) THEN
    CALL INV_TRANS(PSPVOR=SPAFP(1:NLEVUMOM,:),&
     &PSPDIV=SPAFP(NLEVUMOM+1:2*NLEVUMOM,:),PSPSCALAR=ZSP(1:IST,:),&
     KPROMA=NPROMA,PGP=PGP)
  ELSE
    CALL INV_TRANS(PSPVOR=SPAFP(1:NLEVUMOM,:),&
     &PSPDIV=SPAFP(NLEVUMOM+1:2*NLEVUMOM,:),&
     KPROMA=NPROMA,PGP=PGP)
  ENDIF
ELSE
  IF (IST > 0) THEN
    CALL INV_TRANS(PSPSCALAR=ZSP(1:IST,:),KPROMA=NPROMA,PGP=PGP)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN

END SUBROUTINE TRANSINV_FP

