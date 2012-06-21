SUBROUTINE COVREAD(KLUN)

!***  *COVREAD* reads and decompacts covariance matrix RCOVK

!     Purpose.
!     --------
!           Initialize the Kalman filter

!**   Interface.
!     ----------
!        *CALL* *COVREAD(KLUN:input)

!     Explicit arguments :
!     --------------------
!        KLUN logical unit

!     Implicit arguments :
!     --------------------
!        output : matrix RCOVK (YOMCVA)

!     Method.
!     -------
!       Restore a symmetric matrix from a vector containing the lines
!       below the diagonal. This saves disk space roughly by a factor 2.

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 91-11-06 Francois Bouttier
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCVA   , ONLY : NVADIM   ,RCOVK


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLUN


REAL_B :: ZHALF((NVADIM*(NVADIM+1))/2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IPTR, J1, J2

!     ------------------------------------------------------------------

!*    1. Read compact covariance vector
!        ------------------------------

WRITE(NULOUT,*) 'READING COMPACT MATRIX FROM UNIT ',KLUN
READ(KLUN) ZHALF

!*    2. Decompact ZHALF into RCOVK symmetric matrix
!     ----------------------------------------------


WRITE(NULOUT,*) 'DECOMPACTING READ VECTOR INTO RCOVK'
IPTR=1
DO J1=1,NVADIM
  DO J2=1,J1
    RCOVK(J1,J2)=ZHALF(IPTR)
    RCOVK(J2,J1)=ZHALF(IPTR)
    IPTR=IPTR+1
  ENDDO
ENDDO

RETURN
END SUBROUTINE COVREAD
