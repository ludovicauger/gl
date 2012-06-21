SUBROUTINE COVWRIT(KLUN)

!***  *COVWRIT* compacts and writes covariance matrix RCOVK on disk

!     Purpose.
!     --------
!        Output of the Kalman filter

!**   Interface.
!     ----------
!        *CALL* *COVWRIT(KLUN:input)

!     Explicit arguments :
!     --------------------
!        KLUN : logical unit

!     Implicit arguments :
!     --------------------
!        input : RCOVK matrix (YOMCVA)
!        output : data file on unit KLUN

!     Method.
!     -------
!     Store one after another the lines of the symmetric coefficients
!     below or on the diagonal into a single vector.
!     This saves disk space by a factor of roughly 2.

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

!*    1. Compact the matrix
!        -------------------

WRITE(NULOUT,*) 'COMPACTING RCOVK INTO 1-D ARRAY'
IPTR=1
DO J1=1,NVADIM
  DO J2=1,J1
    ZHALF(IPTR)=(RCOVK(J1,J2)+RCOVK(J2,J1))/_TWO_
    IPTR=IPTR+1
  ENDDO
ENDDO

!*    3. Write the compacted matrix
!        --------------------------

WRITE(NULOUT,*) 'WRITING THE VECTOR TO UNIT KLUN=',KLUN
WRITE(KLUN) ZHALF

RETURN
END SUBROUTINE COVWRIT
