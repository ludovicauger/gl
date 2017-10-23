SUBROUTINE FPMODCFU(YDCFU,KFPCOD,KFLEVG,KFLD,KFLDPTR)

!**** *FPMODCFU*  - Preliminary modification of cumulated fluxes 
!                   for Post-Processing
!     PURPOSE.
!     --------
!        To prepare input fields before horizontal interpolations

!**   INTERFACE.
!     ----------
!       *CALL* *FPMODCFU*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KFPCOD    - Fullpos fields code
!        KFLEVG    - number of vertical levels in the model
!        KFLD      - number of fields to modify
!        KFLDPTR   - array of field pointers for extraction

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-08-06
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Seity      15-Jan-2007 add Graupel and Hail
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMAFN   , ONLY : GFP_CLSP ,GFP_CCP  ,GFP_CLSS ,GFP_CCSF,&
                    &  GFP_CLSG ,GFP_CCSG ,GFP_CLSH ,GFP_CCSH
USE YOMCFU   , ONLY : TCFU

IMPLICIT NONE

TYPE(TCFU)        , INTENT(IN)  :: YDCFU
INTEGER(KIND=JPIM), INTENT(IN)  :: KFPCOD(:)
INTEGER(KIND=JPIM), INTENT(IN)  :: KFLEVG
INTEGER(KIND=JPIM), INTENT(OUT) :: KFLD
INTEGER(KIND=JPIM), INTENT(OUT) :: KFLDPTR(YDCFU%NFDCFU)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*    1. FIND FIELDS TO MODIFY 
!        ---------------------

IF (LHOOK) CALL DR_HOOK('FPMODCFU',0,ZHOOK_HANDLE)
ASSOCIATE(LTFPLC=>YDCFU%LTFPLC, LTFPLS=>YDCFU%LTFPLS, NFDCFU=>YDCFU%NFDCFU, &
MFPLCL=>YDCFU%YCFUPT%MFPLCL   ,MFPLSL=>YDCFU%YCFUPT%MFPLSL   ,MFPLCN=>YDCFU%YCFUPT%MFPLCN   ,MFPLSN=>YDCFU%YCFUPT%MFPLSN,  &
 & MFPLCG=>YDCFU%YCFUPT%MFPLCG   ,MFPLSG=>YDCFU%YCFUPT%MFPLSG   ,MFPLCH=>YDCFU%YCFUPT%MFPLCH   ,MFPLSH=>YDCFU%YCFUPT%MFPLSH)

KFLD=0
IF (ANY(KFPCOD(:)==GFP_CLSP%ICOD)) THEN   ! Large scale rain
  KFLD=KFLD+1
  IF (LTFPLS)THEN
    KFLDPTR(KFLD)=KFLEVG+MFPLSL
  ELSE
    KFLDPTR(KFLD)=MFPLSL
  ENDIF
ENDIF
IF (ANY(KFPCOD(:)==GFP_CCP%ICOD))  THEN    ! Convective rain
  KFLD=KFLD+1
  IF (LTFPLC)THEN
    KFLDPTR(KFLD)=KFLEVG+MFPLCL
  ELSE
    KFLDPTR(KFLD)=MFPLCL
  ENDIF
ENDIF
IF (ANY(KFPCOD(:)==GFP_CLSS%ICOD)) THEN   ! Large Scale Snow fall
  KFLD=KFLD+1
  IF (LTFPLS)THEN
    KFLDPTR(KFLD)=KFLEVG+MFPLSN
  ELSE
    KFLDPTR(KFLD)=MFPLSN
  ENDIF
ENDIF
IF (ANY(KFPCOD(:)==GFP_CCSF%ICOD)) THEN   ! Convective  Snow fall
  KFLD=KFLD+1
  IF (LTFPLC)THEN
    KFLDPTR(KFLD)=KFLEVG+MFPLCN
  ELSE
    KFLDPTR(KFLD)=MFPLCN
  ENDIF
ENDIF
IF (ANY(KFPCOD(:)==GFP_CLSG%ICOD)) THEN   ! Large Scale Graupel fall
  KFLD=KFLD+1
  IF (LTFPLS)THEN
    KFLDPTR(KFLD)=KFLEVG+MFPLSG
  ELSE
    KFLDPTR(KFLD)=MFPLSG
  ENDIF
ENDIF
IF (ANY(KFPCOD(:)==GFP_CCSG%ICOD)) THEN   ! Convective  Graupel fall
  KFLD=KFLD+1
  IF (LTFPLC)THEN
    KFLDPTR(KFLD)=KFLEVG+MFPLCG
  ELSE
    KFLDPTR(KFLD)=MFPLCG
  ENDIF
ENDIF
IF (ANY(KFPCOD(:)==GFP_CLSH%ICOD)) THEN   ! Large Scale Hail fall
  KFLD=KFLD+1
  IF (LTFPLS)THEN
    KFLDPTR(KFLD)=KFLEVG+MFPLSH
  ELSE
    KFLDPTR(KFLD)=MFPLSH
  ENDIF
ENDIF
IF (ANY(KFPCOD(:)==GFP_CCSH%ICOD)) THEN   ! Convective  Hail fall
  KFLD=KFLD+1
  IF (LTFPLC)THEN
    KFLDPTR(KFLD)=KFLEVG+MFPLCH
  ELSE
    KFLDPTR(KFLD)=MFPLCH
  ENDIF
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPMODCFU',1,ZHOOK_HANDLE)
END SUBROUTINE FPMODCFU
