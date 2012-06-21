SUBROUTINE SUBMAT

!**** *SUBMAT*  Initialize vertical structure matrix

!     Purpose.
!     --------
!           Initialize vertical structure matrix used for semi-implicit
!         scheme and the normal mode initialization.

!**   Interface.
!     ----------
!        *CALL* *SUBMAT

!        Explicit arguments :  None
!        --------------------
!        Implicit arguments :
!        --------------------
!           Matrix SIB in YOMDYN
!     Method.
!     -------
!        See documentation

!     Externals.    SIGAM - gamma operator of the semi-implicit
!     ----------    SITNU - tau and nu operators of the semi-implicit

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMDYN   , ONLY : SIB


IMPLICIT NONE


!     ZD   : DIVERGENCE ARRAY
!     ZT   : TEMPERATURE ARRAY
!     ZSP  : SURFACE PRESSURE ARRAY

REAL_B :: ZD(NFLEVG,NFLEVG)
REAL_B :: ZT(NFLEVG,NFLEVG)
REAL_B :: ZSP(NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON

!      ----------------------------------------------------------------

!*       1.    INITIALIZE.
!              -----------

DO JLEV=1,NFLEVG
  DO JLON=1,NFLEVG
    ZD(JLON,JLEV)=_ONE_-MIN(ABS(REAL(JLON-JLEV,JPRB)),_ONE_)
  ENDDO
ENDDO

!      ---------------------------------------------------------------

!*       2.    COMPUTES THE MATRIX.
!              --------------------

CALL SITNU(1,NFLEVG,ZD,ZT,ZSP,NFLEVG)
CALL SIGAM(1,NFLEVG,ZD,ZT,ZSP,NFLEVG)
!      ----------------------------------------------------------------

!*       3.    STORAGE OF MATRIX.
!              ------------------

DO JLEV=1,NFLEVG
  DO JLON=1,NFLEVG
    SIB(JLON,JLEV)=ZD(JLON,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUBMAT
