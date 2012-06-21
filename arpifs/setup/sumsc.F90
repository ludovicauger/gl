SUBROUTINE SUMSC(KULOUT)


#include "tsmbkind.h"
#include "hugekind.h"

USE YOMMSC   , ONLY : NINTLEN  ,NREALEN  ,NLOGLEN  ,NDBLLEN ,&
   & N_REAL_B_KIND ,N_REAL_H_KIND ,N_DEFAULT_REAL_KIND ,N_DOUBLE_KIND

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
REAL              Z_DEFAULT_REAL      ! NB: intentionally not REAL_B
DOUBLE PRECISION  DL_DOUBLE_PRECISION ! NB: intentionally not REAL_H

!      1. INITIALIZE LENGHTS (IN BYTES) OF DIFFERENT TYPES

ZZ(:) = _ONE_
II(:) = 1
DL(:) = 1.0D+00
NINTLEN = N_PRECISION(II)
NREALEN = N_PRECISION(ZZ)
NLOGLEN = 8
NDBLLEN = N_PRECISION(DL)
N_REAL_B_KIND       = KIND(ZZ(1))
N_REAL_H_KIND       = KIND(DL(1))
N_DEFAULT_REAL_KIND = KIND(Z_DEFAULT_REAL)
N_DOUBLE_KIND       = KIND(DL_DOUBLE_PRECISION)

WRITE(KULOUT,'(8(1X,A,I3))')&
 &'NINTLEN=',NINTLEN,'NREALEN=',NREALEN,&
 &'NLOGLEN=',NLOGLEN,'NDBLLEN=',NDBLLEN,&
 &'N_REAL_B_KIND=',N_REAL_B_KIND,'N_REAL_H_KIND=',N_REAL_H_KIND,&
 &'N_DEFAULT_REAL_KIND=',N_DEFAULT_REAL_KIND,'N_DOUBLE_KIND=',N_DOUBLE_KIND

RETURN
END SUBROUTINE SUMSC
