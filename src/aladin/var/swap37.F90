SUBROUTINE SWAP37
!
!**** *SWAP37* - ROUTINE TO SWAP SP3 AND SP7 SPECTRAL ARRAYS
!
!     PURPOSE.
!     --------
!
!**   INTERFACE.
!     ----------
!        *CALL* *SWAP37*
!        IMPLICIT ARGUMENTS :  SP7Ax and SPAx
!        --------------------
!     METHOD.
!     -------
!     EXTERNALS.
!     ----------
!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!     AUTHOR.
!     -------
!        Liviu DRAGULANESCU  (based on SWAP73)
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 97-05-16
!    R. El Khatib : 04-04-30 Aladin only
!    B. Chapnik : 22-mar-06 phase w/ 30R2   
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFD2D    ,NSPEC2   ,NS3D
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPA1
USE YOMSPJB  , ONLY : SP7A3    ,SP7A2    ,SP7A1

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: Z(NSPEC2)
REAL(KIND=JPRB) :: Z1(NFLEVG,2)

INTEGER(KIND=JPIM) :: J, JLEV, JVAR

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SWAP37',0,ZHOOK_HANDLE)

!*    1.    COPY SP7Ax INTO SPAx.
!           ---------------------

DO JVAR=1,NS3D
  DO JLEV=1,NFLEVL
    Z(:)         =SP7A3 (JLEV,:,JVAR)
    SP7A3 (JLEV,:,JVAR)=SPA3(JLEV,:,JVAR)
    SPA3(JLEV,:,JVAR)  =Z(:)
  ENDDO
ENDDO
DO JVAR=1,NFD2D
  Z(:)          =SP7A2 (:,JVAR)
  SP7A2 (:,JVAR)=SPA2(:,JVAR)
  SPA2(:,JVAR)  =Z(:)
ENDDO
DO J=1,2
  DO JLEV=1,NFLEVG
    Z1(JLEV,J)      =SP7A1(JLEV,J)
    SP7A1(JLEV,J)   =SPA1(JLEV,J)
    SPA1(JLEV,J)    =Z1(JLEV,J)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('SWAP37',1,ZHOOK_HANDLE)

END SUBROUTINE SWAP37
