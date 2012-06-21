SUBROUTINE GP_OFFSETS (KVOR, KDIV, KT, KQ, KO3, KSV, KSP)

!**** *GP_OFFSETS* offsets into the gridpoint arrays for transinv_wavelet

!     PURPOSE.
!     --------

!        Calculate offsets into gridpoint arrays for transinv_wavelet etc.

!**   INTERFACE.
!     ----------

!        CALL GP_OFFSETS (KVOR, KDIV, KT, KQ, KO3, KSV, KSP)

!            KVOR    -   index of start of vorticity fields
!            KDIV    -   index of start of divergence fields
!            KT      -   index of start of temperature fields
!            KQ      -   index of start of humidity fields
!            KO3     -   index of start of ozone fields
!            KSV     -   index of start of passive tracer fields
!            KSP     -   index of start of surface pressure field

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        Mike Fisher   *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL 2001-08-17

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM , ONLY : NUNDEFLD, NFTHER, LSPT, LSPQ, LSPO3, NFD2D, NFLEVG, NFPASS
USE YOMCVA , ONLY : NVA3D, NVA2D

IMPLICIT NONE

INTEGER_M, INTENT(OUT) :: KVOR, KDIV, KT, KQ, KO3, KSV, KSP

INTEGER_M :: I, ISPVOR, ISPDIV, ISPT, ISPQ, ISPO3, ISPSV, ISPSP, IUNDEF

!     ------------------------------------------------------------------

IUNDEF=-1

!     First locate the fields in SPA3 and SPA2

ISPVOR = 1
ISPDIV = 2

I=2
IF (LSPT) THEN
  I=I+1
  ISPT   = I
ELSE
  ISPT   = IUNDEF
ENDIF

IF (LSPQ) THEN
  I=I+1
  ISPQ   = I
ELSE
  ISPQ   = IUNDEF
ENDIF

IF (LSPO3) THEN
  I=I+1
  ISPO3   = I
ELSE
  ISPO3   = IUNDEF
ENDIF

IF (NFPASS>0) THEN
  ISPSV  = 2+NFTHER+1
ELSE
  ISPSV  = IUNDEF
ENDIF

IF(NFD2D > 0) THEN
  ISPSP  = 1
ELSE
  ISPSP  = IUNDEF
ENDIF

!     Now match up the upper air fields with the NVA3D

I=1
IF (ISPVOR==IUNDEF) THEN
  KVOR = NUNDEFLD
ELSE
  IF (NVA3D(ISPVOR)==1) THEN
    KVOR = I
    I=I+NFLEVG
  ELSE
    KVOR = NUNDEFLD
  ENDIF
ENDIF

IF (ISPDIV==IUNDEF) THEN
  KDIV = NUNDEFLD
ELSE
  IF (NVA3D(ISPDIV)==1) THEN
    KDIV = I
    I=I+NFLEVG
  ELSE
    KDIV = NUNDEFLD
  ENDIF
ENDIF

IF (ISPT==IUNDEF) THEN
  KT = NUNDEFLD
ELSE
  IF (NVA3D(ISPT)==1) THEN
    KT = I
    I=I+NFLEVG
  ELSE
    KT = NUNDEFLD
  ENDIF
ENDIF

IF (ISPQ==IUNDEF) THEN
  KQ = NUNDEFLD
ELSE
  IF (NVA3D(ISPT)==1) THEN
    KQ = I
    I=I+NFLEVG
  ELSE
    KQ = NUNDEFLD
  ENDIF
ENDIF

IF (ISPO3==IUNDEF) THEN
  KO3 = NUNDEFLD
ELSE
  IF (NVA3D(ISPO3)==1) THEN
    KO3 = I
    I=I+NFLEVG
  ELSE
    KO3 = NUNDEFLD
  ENDIF
ENDIF

IF (ISPSV==IUNDEF) THEN
  KSV = NUNDEFLD
ELSE
  IF (NVA3D(ISPSV)==1) THEN
    KSV = I
    I=I+NFLEVG
  ELSE
    KSV = NUNDEFLD
  ENDIF
ENDIF

!     Now match up the surface fields with the NVA2D

IF (ISPSP==IUNDEF) THEN
  KSP = NUNDEFLD
ELSE
  IF (NVA2D(ISPSP)==1) THEN
    KSP = I
    I=I+1
  ELSE
    KSP = NUNDEFLD
  ENDIF
ENDIF

END SUBROUTINE GP_OFFSETS
