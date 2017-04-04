SUBROUTINE FPMODXFU(YDXFU,KFLD,KFLDPTR)

!**** *FPMODXFU*  - Preliminary modification of instantaneous fluxes 
!                   for Post-Processing
!     PURPOSE.
!     --------
!        To prepare input fields before horizontal interpolations

!**   INTERFACE.
!     ----------
!       *CALL* *FPMODXFU*

!        EXPLICIT ARGUMENTS
!        --------------------
!           None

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
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Seity      15-Jan-2007 add Graupel and Hail
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMAFN   , ONLY : GFP_XLSP ,GFP_XCP  ,GFP_XLSS ,GFP_XCSF,&
                    &  GFP_XLSG ,GFP_XCSG ,GFP_XLSH ,GFP_XCSH
USE PTRFP4   , ONLY : YRQGFP
USE YOMXFU   , ONLY : TXFU
USE PTRXFU   , ONLY : MXPLCL   ,MXPLSL   ,MXPLCN   ,MXPLSN,&
                     &  MXPLCG   ,MXPLSG   ,MXPLCH   ,MXPLSH    

IMPLICIT NONE

TYPE(TXFU)         ,INTENT(INOUT):: YDXFU
INTEGER(KIND=JPIM), INTENT(OUT) :: KFLD
INTEGER(KIND=JPIM), INTENT(OUT) :: KFLDPTR(YDXFU%NFDXFU)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*    1. FIND FIELDS TO MODIFY 
!        ---------------------

IF (LHOOK) CALL DR_HOOK('FPMODXFU',0,ZHOOK_HANDLE)
ASSOCIATE(NFDXFU=>YDXFU%NFDXFU)
KFLD=0
IF (ANY(YRQGFP%ICOD(:)==GFP_XLSP%ICOD)) THEN   ! Large scale rain
  KFLD=KFLD+1
  KFLDPTR(KFLD)=MXPLSL
ENDIF
IF (ANY(YRQGFP%ICOD(:)==GFP_XCP%ICOD)) THEN    ! Convective rain
  KFLD=KFLD+1
  KFLDPTR(KFLD)=MXPLCL
ENDIF
IF (ANY(YRQGFP%ICOD(:)==GFP_XLSS%ICOD)) THEN   ! Large Scale Snow fall
  KFLD=KFLD+1
  KFLDPTR(KFLD)=MXPLSN
ENDIF
IF (ANY(YRQGFP%ICOD(:)==GFP_XCSF%ICOD)) THEN   ! Convective  Snow fall
  KFLD=KFLD+1
  KFLDPTR(KFLD)=MXPLCN
ENDIF
IF (ANY(YRQGFP%ICOD(:)==GFP_XLSG%ICOD)) THEN   ! Large Scale Graupel fall
  KFLD=KFLD+1
  KFLDPTR(KFLD)=MXPLSG
ENDIF
IF (ANY(YRQGFP%ICOD(:)==GFP_XCSG%ICOD)) THEN   ! Convective  Graupel fall
  KFLD=KFLD+1
  KFLDPTR(KFLD)=MXPLCG
ENDIF
IF (ANY(YRQGFP%ICOD(:)==GFP_XLSH%ICOD)) THEN   ! Large Scale Hail fall
  KFLD=KFLD+1
  KFLDPTR(KFLD)=MXPLSH
ENDIF
IF (ANY(YRQGFP%ICOD(:)==GFP_XCSH%ICOD)) THEN   ! Convective  Hail fall
  KFLD=KFLD+1
  KFLDPTR(KFLD)=MXPLCH
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPMODXFU',1,ZHOOK_HANDLE)
END SUBROUTINE FPMODXFU
