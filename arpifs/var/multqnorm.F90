SUBROUTINE MULTQNORM(PSPA3,PSPA2,PSPA1)

#ifdef DOC
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *MULTQNORM

!        Explicit arguments :
!        --------------------
!        PSPA3, PSPA2 and PSPA1: difference between the DFI-filtered
!     ----------

!     Reference.
!     ----------
!     Author.
!     -------
!        P. Gauthier   *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 98-10-21
!     ------------------------------------------------------------------
#endif
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL, NFD2D, NFLSUR, NSPEC2, NS3D,NUMP,NSMAX
USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETV   ,NBSETSP
USE YOMLAP   , ONLY : NASM0, MYMS

USE YOMJCDFI   , ONLY : QNORM1, QNORM2, QNORM3


IMPLICIT NONE

REAL_B :: PSPA3(NFLSUR,NSPEC2,NS3D), PSPA2(NSPEC2,NFD2D), PSPA1(NFLEVL,2)

!     Local variables

INTEGER_M :: JM,IM,JF,JK,JIR,JN,INM, JMLOC
REAL_B :: ZFM

!     3D fields

DO JMLOC = 1, NUMP
  IM = MYMS(JMLOC)
  ZFM = _ONE_
  DO JN = IM, NSMAX
    DO JIR = 0, MIN(1,IM)
      INM = NASM0(IM) + (JN-IM)*2 + JIR
      DO JF = 1, NS3D
        DO JK = 1, NFLEVL
          PSPA3(JK,INM,JF) = ZFM*QNORM3(JK,JN,JF)*PSPA3(JK,INM,JF)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDDO

!     2D fields

IF (MYSETV  ==  NBSETSP) THEN
  DO JMLOC = 1, NUMP
    IM = MYMS(JMLOC)
    ZFM = _ONE_ 
    DO JN = IM, NSMAX
      DO JIR = 0, MIN(1,IM)
        INM = NASM0(IM) + (JN-IM)*2 + JIR
        DO JF = 1, NFD2D
          PSPA2(INM,JF) = ZFM*QNORM2(JN,JF)*PSPA2(INM,JF)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDIF

!     1D fields (For ALADIN only)

IF (LELAM) THEN
  DO JK=1,NFLEVL
    PSPA1(JK,1) = QNORM1(JK,1)*PSPA1(JK,1)
    PSPA1(JK,2) = QNORM1(JK,2)*PSPA1(JK,2)
  ENDDO
ENDIF

RETURN
END SUBROUTINE MULTQNORM
