SUBROUTINE EINIRP(PREL,KPDG)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCLA  , ONLY : FENVA   ,FENVP   ,NDIAOR  ,LNEWORO3 
USE YOMDIM  , ONLY : NDGLG   ,NDLON   ,NSEFRE  ,NSPEC2  ,NMSMAX
USE YOMGEM  , ONLY : NTSTAGP ,NGPTOT  ,RNLGINC
USE YOMLAP  , ONLY : NSPINDX 
USE YEMLAP  , ONLY : NESM0   ,NCPL4M 
USE PTRSPOR , ONLY : XENM    ,XPDE

#ifdef DOC
!**** *EINIRP*

!     PURPOSE.
!     --------
!      Computes in case of modified envelope :
!       - spectral orography without any envelope (XENM)
!       - the corresponding weights in the cost function (XPDE)

!     INTERFACE.
!     ----------
!     CALL EINIRP(PREL,KPDG)
!         PREL : Grid-point orography (Input)
!         KPDG : Size of the field    (Input)
!         Output in PTRSPOR

!     METHOD.
!     -------
!     AUTHOR.
!     -------
!      V. Ivanovici  99-09-21 from INIRP 

!     MODIFICATIONS.
!     --------------
!     D. Giard  00-09-15 message passing
!     D. Giard  00-12-05 new definition of grid type
!    R. El Khatib : 01-12-06 Cleaning sm variables
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPDG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(KPDG) 
REAL(KIND=JPRB) :: ZXENM(NSPEC2), ZREL(NGPTOT)
INTEGER(KIND=JPIM) :: IADL(NDGLG)

REAL(KIND=JPRB) :: ZGRID

INTEGER(KIND=JPIM) ::  IN, INU, IR, J, JJ, JM, JN, JS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ereespe.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EINIRP',0,ZHOOK_HANDLE)
IADL(1:NDGLG)=NTSTAGP(1:NDGLG)-1

IF (LNEWORO3) THEN

! Type of grid : 3.0 quadratic, 2.5 semi-linear, 2.0 linear
  ZGRID= RNLGINC + 2.0_JPRB

! Weights as a function of the radial wavenumber
  DO JN=0,NMSMAX
    INU=0 
    IN=0
    DO JM=0,NCPL4M(JN)-1
      IF (INU > 3) THEN
        INU=0
        IN=IN+1
      ENDIF
      INU=INU+1
      IR=IN*IN+JN*JN
      XPDE(NESM0(JN)+JM)=FENVP*ZGRID/((SQRT(REAL(IR,JPRB))+.5)**FENVA)
    ENDDO
  ENDDO

ENDIF

IF (LNEWORO3 .OR. NDIAOR >= 1 ) THEN

! Spectral components of the mean orography
  DO JJ=1,NDGLG
    DO J=1,NDLON
      ZREL(J+IADL(JJ))=PREL((JJ-1)*NDLON+J)
    ENDDO
  ENDDO
  
  CALL EREESPE(1,1,ZXENM,ZREL)
  
  DO JS=1,NSEFRE
    XENM(JS)=ZXENM(NSPINDX(JS))
  ENDDO
  
ENDIF

IF (LHOOK) CALL DR_HOOK('EINIRP',1,ZHOOK_HANDLE)
END SUBROUTINE EINIRP

