SUBROUTINE EVJCDFI(KULOUT)
#ifdef DOC
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *EVJCDFI

!        Explicit arguments :
!        --------------------
!        KULOUT:  logical unit used for output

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

USE YOMDIM  , ONLY:  NFD2D, NFLSUR, NFLEVL,NSPEC2, NS3D, NSMAX, LSPQ, NUMP
USE YOMCT0   , ONLY : LELAM
USE YOMLAP   , ONLY : NASM0, RLAPIN, MYMS
USE YOMMP    , ONLY : MYSETB   ,NBSETSP
USE YOMGEM   , ONLY : VALH, VBH, VP00
USE YOMDYN   , ONLY : SIDELP,SITR
USE YOMCST   , ONLY : RCPD, RLVTT
USE YOMVAR   , ONLY : ALPHAG

USE YOMJCDFI  , ONLY: RACCSPA3, RACCSPA2, RACCSPA1 &
     &, RSTOSPA3, RSTOSPA2, RSTOSPA1 &
     &, QNORM3, QNORM2, QNORM1 &
     &, RSUMJCDFI

USE YOMSP    , ONLY: SPA3, SPA2, SPVOR, SPDIV, SPT, SPQ
USE YEMSP    , ONLY: SPA1

!     Local arrays


IMPLICIT NONE

INTEGER_M :: KULOUT

!     Local variables

REAL_B :: ZJCDFI3(NFLEVL,NS3D), ZJCDFI2(NFD2D), ZJCDFI1(NFLEVL)
INTEGER_M :: J, JF, JK, JMLOC, IM, JN, INM, JIR, JM
REAL_B :: ZFM, ZTOTALJCDFI, ZALPHAG


!     1. Computing the departure from the filtered state at time NSTDFI
!     .  and store the result in YOMSP

WRITE(KULOUT, 9000)NSPEC2,ALPHAG
9000 FORMAT(//,4X,'EVJCDFI2- Evaluation of the Jc cost function when'&
     &,' the digital filter is used',4x,' NSPEC2 = ',I8 &
     &,3X,'ALPHAG = ',G12.6)

IF (LELAM) THEN
  DO JK=1,NFLEVL
    RSTOSPA1(JK,1) = ALPHAG*(RSTOSPA1(JK,1) - RACCSPA1(JK,1))
    RSTOSPA1(JK,2) = ALPHAG*( RSTOSPA1(JK,2) - RACCSPA1(JK,2))
  ENDDO
ENDIF

IF (MYSETB  ==  NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      RSTOSPA2(J,JF)= ALPHAG*(RSTOSPA2(J,JF) - RACCSPA2(J,JF))
    ENDDO
  ENDDO
ENDIF

DO JF=1,NS3D
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      RSTOSPA3(JK,J,JF) = ALPHAG*(RSTOSPA3(JK,J,JF)- RACCSPA3(JK,J,JF))
    ENDDO
  ENDDO
ENDDO

!     2. Computing Jc (energy norm)


!     3D/2D contributions

DO JMLOC = 1, NUMP
  ZJCDFI3 (:,:) = _ZERO_
  ZJCDFI2 (:)   = _ZERO_
  ZJCDFI1 (:)   = _ZERO_
  IM = MYMS(JMLOC)
  ZFM = _ONE_ + REAL(MIN(1,IM),JPRB)
  DO JN = IM, NSMAX
    DO JIR = 0, MIN(1,IM)
      INM = NASM0(IM) + (JN-IM)*2 + JIR
      DO JF = 1, NS3D
        DO JK = 1, NFLEVL
          ZJCDFI3(JK,JF) = ZJCDFI3(JK,JF)&
           &+ ZFM*QNORM3(JK,JN,JF)*RSTOSPA3(JK,INM,JF)**2
        ENDDO
      ENDDO
      DO JF = 1, NFD2D
        ZJCDFI2(JF) = ZJCDFI2(JF)&
           &+ ZFM*QNORM2(JN,JF)*RSTOSPA2(INM,JF)**2
      ENDDO
    ENDDO
  ENDDO

  RSUMJCDFI(JMLOC) = (SUM(ZJCDFI3(:,:)) + SUM(ZJCDFI2(:)))/ALPHAG
ENDDO

ZTOTALJCDFI = SUM(RSUMJCDFI(:))

WRITE(KULOUT,*) '        On this CPU: Value of the '&
     &,'Jc-DFI/ALPHAG cost function = ',ZTOTALJCDFI/ALPHAG

CALL MULTQNORM(RSTOSPA3,RSTOSPA2,RSTOSPA1)

RETURN
END SUBROUTINE EVJCDFI
