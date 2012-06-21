SUBROUTINE INIRP(PREL,KPDG)

#include "tsmbkind.h"

USE YOMCLA   , ONLY : FENVA    ,FENVP
USE YOMDIM   , ONLY : NDGL     ,NSEFRE   ,NSPEC2   ,NSMAX
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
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

#endif

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KPDG

!     DUMMY REAL ARRAYS
REAL_B :: PREL(KPDG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGRID, INDIC, J, JJ, JM, JN, JS

!     LOCAL REAL ARRAYS
REAL_B :: ZXENM(NSPEC2), ZREL(NBDYSZ)

!     ------------------------------------------------------------------

IGRID=2*NDGL/(NSMAX+1)

DO JN=0,NSMAX
  DO JM=-JN,JN
    XPDE(NASN0(JN)+JM)=FENVP*FLOAT(IGRID)/((JN+.5)**FENVA)
  ENDDO
ENDDO

INDIC=0
DO JJ=1,NDGL
  DO J=1,NLOEN(JJ)
    INDIC=INDIC+1
    ZREL(J+NSTAGP(JJ))=PREL(INDIC)
  ENDDO
ENDDO

CALL REESPESM(1,1,ZXENM,ZREL)

DO JS=1,NSEFRE
  XENM(JS)=ZXENM(NSPINDX(JS))
ENDDO

RETURN
END SUBROUTINE INIRP


