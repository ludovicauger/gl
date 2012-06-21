SUBROUTINE EINIRP(PREL,KPDG)

#include "tsmbkind.h"

USE YOMCLA  , ONLY : FENVA   ,FENVP   ,NDIAOR  ,LNEWORO3 
USE YOMDIM  , ONLY : NDGL    ,NDLON   ,NSEFRE  ,NSPEC2  ,NMSMAX
USE YOMGEM  , ONLY : NLOEN   ,NSTAGP  ,NBDYSZ
USE YOMLAP  , ONLY : NSPINDX ,NASN0
USE YEMLAP  , ONLY : NESM0   ,NCPL4M 
USE PTRSPOR , ONLY : XENM    ,XPDE
USE YOMCT0   , ONLY : LMESSP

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

#endif

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KPDG

!     DUMMY REAL ARRAYS
REAL_B :: PREL(KPDG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ID, INDIC, IN, INU, IR, J, JJ, JM, JN, JS

!     LOCAL REAL ARRAYS
REAL_B :: ZXENM(NSPEC2), ZREL(NBDYSZ)
REAL_B :: ZGRID

CHARACTER CLNOMC*16,CLNOMF*10,CLPREF(0:9)*8,CLSUFF(0:9)*12
LOGICAL LLBIP(8),LLWRI(8)

!     ------------------------------------------------------------------

IF (LMESSP) THEN
  ID= 1
ELSE
  ID= 0
ENDIF

IF (LNEWORO3) THEN

! Type of grid : 3.0 quadratic, 2.5 semi-linear, 2.0 linear
  ZGRID=REAL(NDLON,JPRB)/REAL(NMSMAX+1,JPRB)
  ZGRID=NINT(_TWO_*ZGRID)/_TWO_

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
  DO JJ=1,NDGL
    DO J=1,NDLON
      ZREL(J+NSTAGP(JJ)-ID)=PREL((JJ-1)*NDLON+J)
    ENDDO
  ENDDO
  
  CALL EREESPE(1,1,ZXENM,ZREL)
  
  DO JS=1,NSEFRE
    XENM(JS)=ZXENM(NSPINDX(JS))
  ENDDO
  
ENDIF

RETURN
END SUBROUTINE EINIRP


