SUBROUTINE SUQNORM(PQNORM1,PQNORM2,PQNORM3)
#ifdef DOC
!     Purpose.
!     --------
!               Define the metric for digital filter Jc
!
!**   Interface.
!     ----------
!        *CALL* *SUQNORM

!      Explicit arguments :
!      --------------------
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

USE YOMDIM   , ONLY : NFLEVL, NFD2D, NFLSUR, NSPEC2, NS3D, NSMAX, LSPT
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETB, NBSETSP, MYLEVS

USE YOMLAP   , ONLY : NASM0, RLAPIN, MYMS
USE YOMDYN   , ONLY : SIDELP,SITR,SIRPRG,SIRPRN
USE YOMCST   , ONLY : RCPD, RLVTT
USE YOMLCZ   , ONLY : COEQTERM
USE YOMSP    , ONLY : SPA3, SPA2, SPA1
USE YOMGEM   , ONLY : VALH, VBH, VP00
USE YOMJCDFI , ONLY : LDIVONLY
USE YOM_YGFL , ONLY : YQ


IMPLICIT NONE


REAL_B :: PQNORM3(NFLSUR,0:NSMAX,NS3D),PQNORM2(0:NSMAX,NFD2D)&
     &,PQNORM1(NFLEVL,2)

!     Local variables

INTEGER_M :: JLEV, ILEV, JN, JF, JK
REAL_B :: ZT, ZHU, ZPP

WRITE(NULOUT,9001)'SUQNORM- Initializing the inner product'&
     &,'used to define the Jc based on the DFI'
9001 FORMAT(//,12X,A,1X,A)

PQNORM3(:,:,:) = _ZERO_
PQNORM2(:,:)   = _ZERO_
PQNORM1(:,:)   = _ZERO_

!     Defining the Q-norm used for the digital filter

DO JN = 0, NSMAX
  DO JLEV = 1,NFLEVL
    ILEV = MYLEVS(JLEV)
    ZT   = RCPD*SIDELP(ILEV)/(SITR*_TWO_)
    ZHU  = COEQTERM*((RLVTT**2)/(RCPD*SITR))*SIDELP(ILEV)/_TWO_
    PQNORM3(JLEV,JN,2) = -RLAPIN(JN)*SIDELP(ILEV)/_TWO_
    IF (.NOT.LDIVONLY) THEN
      PQNORM3(JLEV,JN,1) = -RLAPIN(JN)*SIDELP(ILEV)/_TWO_
      IF(LSPT) THEN
        PQNORM3(JLEV,JN,3) = ZT
      ENDIF
      IF(YQ%LSP) THEN
        PQNORM3(JLEV,JN,4) = ZHU
      ENDIF
    ENDIF
  ENDDO
ENDDO
!
!     Surface pressure component
!
IF (.NOT.LDIVONLY) THEN
  DO JN = 0, NSMAX
    PQNORM2(JN,1) = SIRPRG/SIRPRN/_TWO_
  ENDDO
ENDIF
!
JLEV = NFLEVL/2
ILEV = MYLEVS(JLEV)
ZPP    = (VALH(ILEV) +VBH(ILEV))*VP00/100._JPRB
WRITE(NULOUT,9003)JLEV,ILEV,ZPP
9003 FORMAT(//,'SUQNORM- printing the coefficients of the norm'&
     &,4x,'No. of local level: ',I2,3X,'No. of global level: ',I2 &
     &,'Approximate pressure at that level. p = ',F6.1,' hPa'&
     &,/2x,'n',6x,'Vorticity',3x,'Divergence',3x,'Temperature',3x &
     &,'Humidity')
DO JN = 0, NSMAX
  IF(YQ%LSP) THEN
    WRITE(NULOUT,9004) JN, PQNORM3(JLEV,JN,1),PQNORM3(JLEV,JN,2)&
     &,PQNORM3(JLEV,JN,3),PQNORM3(JLEV,JN,4)
  ELSE
    WRITE(NULOUT,9002) JN, PQNORM3(JLEV,JN,1),PQNORM3(JLEV,JN,2)&
     &,PQNORM3(JLEV,JN,3)
  ENDIF
ENDDO
9002 FORMAT(1X,I3,3X,3(4X,G12.6))
9004 FORMAT(1X,I3,3X,4(4X,G12.6))

RETURN
END SUBROUTINE SUQNORM
