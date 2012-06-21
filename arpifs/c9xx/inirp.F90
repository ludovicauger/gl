SUBROUTINE INIRP(PREL,KPDG)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCLA   , ONLY : FENVA    ,FENVP    ,NDIAOR   ,LNEWORO3
USE YOMDIM   , ONLY : NDGLG    ,NSEFRE   ,NSPEC2   ,NSMAX
USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NGPTOT   ,RNLGINC
USE YOMLAP   , ONLY : NSPINDX  ,NASN0
USE PTRSPOR  , ONLY : XENM     ,XPDE

#ifdef DOC
!**** *INIRP*

!     PURPOSE.
!     --------
!      Computes in case of modified envelope :
!       - spectral orography without any envelope (XENM)
!       - the corresponding weights in the cost function (XPDE)

!     INTERFACE.
!     ----------
!     CALL INIRP(PREL,KPDG)
!         PREL : Grid-point orography (Input)
!         KPDG : Size of the field    (Input)
!         Output in PTRSPOR

!     METHOD.
!     -------
!     AUTHOR.
!     -------
!      P.Marguinaud,Y.Moudden 99-06-22 

!     MODIFICATIONS.
!     --------------
!     D. Giard  99-07-21 impact of grid type
!     D. Giard  99-11-17 new spectral transforms
!     D. Giard  00-09-15 message passing
!     D. Giard  00-12-05 new definition of grid type
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPDG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(KPDG) 
INTEGER(KIND=JPIM) :: ID, INDIC, J, JJ, JM, JN, JS

REAL(KIND=JPRB) :: ZXENM(NSPEC2), ZREL(NGPTOT)
REAL(KIND=JPRB) :: ZGRID
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "reespe.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INIRP',0,ZHOOK_HANDLE)
ID= 1

IF (LNEWORO3) THEN

! Type of grid : 3.0 quadratic, 2.5 semi-linear, 2.0 linear
  ZGRID= RNLGINC + 2.0_JPRB

! Weights as a function of the total wavenumber
  DO JN=0,NSMAX
    DO JM=-JN,JN
      XPDE(NASN0(JN)+JM)=FENVP*ZGRID/((REAL(JN,JPRB)+.5)**FENVA)
    ENDDO
  ENDDO

ENDIF

IF (LNEWORO3 .OR. NDIAOR >= 1 ) THEN

! Spectral components of the mean orography
  INDIC=0
  DO JJ=1,NDGLG
    DO J=1,NLOENG(JJ)
      INDIC=INDIC+1
      ZREL(J+NSTAGP(JJ)-ID)=PREL(INDIC)
    ENDDO
  ENDDO
  
  CALL REESPE(1,1,ZXENM,ZREL)
  
  DO JS=1,NSEFRE
    XENM(JS)=ZXENM(NSPINDX(JS))
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('INIRP',1,ZHOOK_HANDLE)
END SUBROUTINE INIRP
