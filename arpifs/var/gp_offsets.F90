SUBROUTINE GP_OFFSETS (KVOR, KDIV, KT, KQ, KO3, KSP)

!**** *GP_OFFSETS* offsets into the gridpoint arrays for transinv_wavelet

!     PURPOSE.
!     --------

!        Calculate offsets into gridpoint arrays for transinv_wavelet etc.

!**   INTERFACE.
!     ----------

!        CALL GP_OFFSETS (KVOR, KDIV, KT, KQ, KO3, KSP)

!            KVOR    -   index of start of vorticity fields
!            KDIV    -   index of start of divergence fields
!            KT      -   index of start of temperature fields
!            KQ      -   index of start of humidity fields
!            KO3     -   index of start of ozone fields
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM , ONLY : NUNDEFLD, LSPT, NFD2D, NFLEVG
USE YOMCVA , ONLY : NVA3SP, NVA2D
USE YOM_YGFL , ONLY : YQ, YO3

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(OUT)   :: KVOR 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KDIV 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KT 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KQ 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KO3 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSP 
INTEGER(KIND=JPIM) :: I, ISPVOR, ISPDIV, ISPT, ISPQ, ISPO3, ISPSP, IUNDEF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_OFFSETS',0,ZHOOK_HANDLE)
IUNDEF=-1

!     First locate the fields in SPA3JB and SPA2JB

ISPVOR = 1
ISPDIV = 2

I=2
IF (LSPT) THEN
  I=I+1
  ISPT   = I
ELSE
  ISPT   = IUNDEF
ENDIF

IF (YQ%LSPJB) THEN
  I=I+1
  ISPQ   = I
ELSE
  ISPQ   = IUNDEF
ENDIF

IF (YO3%LSPJB) THEN
  I=I+1
  ISPO3   = I
ELSE
  ISPO3   = IUNDEF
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
  IF (NVA3SP>=ISPVOR) THEN
    KVOR = I
    I=I+NFLEVG
  ELSE
    KVOR = NUNDEFLD
  ENDIF
ENDIF

IF (ISPDIV==IUNDEF) THEN
  KDIV = NUNDEFLD
ELSE
  IF (NVA3SP>=ISPDIV) THEN
    KDIV = I
    I=I+NFLEVG
  ELSE
    KDIV = NUNDEFLD
  ENDIF
ENDIF

IF (ISPT==IUNDEF) THEN
  KT = NUNDEFLD
ELSE
  IF (NVA3SP>=ISPT) THEN
    KT = I
    I=I+NFLEVG
  ELSE
    KT = NUNDEFLD
  ENDIF
ENDIF

IF (ISPQ==IUNDEF) THEN
  KQ = NUNDEFLD
ELSE
  IF (NVA3SP>=ISPQ) THEN
    KQ = I
    I=I+NFLEVG
  ELSE
    KQ = NUNDEFLD
  ENDIF
ENDIF

IF (ISPO3==IUNDEF) THEN
  KO3 = NUNDEFLD
ELSE
  IF (NVA3SP>=ISPO3) THEN
    KO3 = I
    I=I+NFLEVG
  ELSE
    KO3 = NUNDEFLD
  ENDIF
ENDIF

!     Now match up the surface fields with the NVA2D

IF (ISPSP==IUNDEF) THEN
  KSP = NUNDEFLD
ELSE
  IF (NVA2D>=ISPSP) THEN
    KSP = I
    I=I+1
  ELSE
    KSP = NUNDEFLD
  ENDIF
ENDIF
IF (LHOOK) CALL DR_HOOK('GP_OFFSETS',1,ZHOOK_HANDLE)

END SUBROUTINE GP_OFFSETS
