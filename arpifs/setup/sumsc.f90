SUBROUTINE SUMSC(KULOUT)


#include "tsmbkind.h"
#include "hugekind.h"

USE YOMMSC   , ONLY : NINTLEN  ,NREALEN  ,NLOGLEN  ,NDBLLEN

#ifdef DOC

!**** *SUMSC * - Routine to initialize machine specific constants

!     Purpose.
!     --------
!           Initialize machine (compiler) constants

!**   Interface.
!     ----------
!        *CALL* *SUMSC(KULOUT)

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------
!        COMMON YOMMSC

!     Method.
!     -------
!        See documentation

!     Externals. N_PRECISION - returns number of bytes occupied by
!     ---------- variable of the type of its argument

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-20
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: N_PRECISION



!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT


REAL_B :: ZZ(2)
INTEGER_M :: II(2)
REAL_H :: DL(2)

!      1. INITIALIZE LENGHTS (IN BYTES) OF DIFFERENT TYPES

ZZ(:) = _ONE_
II(:) = 1
DL(:) = 1.0D+00
NINTLEN = N_PRECISION(II)
NREALEN = N_PRECISION(ZZ)
NLOGLEN = 8
NDBLLEN = N_PRECISION(DL)
WRITE(KULOUT,'(4(1X,A,I3))')&
 &'NINTLEN=',NINTLEN,'NREALEN=',NREALEN,&
 &'NLOGLEN=',NLOGLEN,'NDBLLEN=',NDBLLEN

RETURN
END SUBROUTINE SUMSC






