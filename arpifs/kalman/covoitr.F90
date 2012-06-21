SUBROUTINE COVOITR(KLUN1,KLUN2,KNBLIN,KNBCOL,KLENBUF)

!**** *COVOITR*  - Transpose a matrix on disk

!     Purpose.
!     --------
!           run the Kalman filter in pseudo-operational mode

!**   Interface.
!     ----------
!        *CALL* *COVOITR(KLUN1,KLUN2,KNBLIN,KNBCOL,KLENBUF)

!     Explicit arguments :
!     --------------------
!        KLUN1  unit of the input matrix
!        KLUN2  unit of the output matrix
!        KNBLIN number of lines in the input matrix
!        KNBCOL number of columns in the input matrix
!        KLENBUF workspace dimensioning (intermediate matrix has size
!                    KLENBUFxKNBLIN)

!     Implicit arguments :
!     --------------------
!        None.

!     Method.
!     -------
!        1. Loop on KLENBUF columns at once
!        2. Scan all lines of KLUN1 to get the submatrix coefficients
!        3. Write the columns on KLUN2

!     Externals.
!     ----------
!        None.

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-01-19 Francois Bouttier
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENBUF
INTEGER_M :: KLUN1
INTEGER_M :: KLUN2
INTEGER_M :: KNBCOL
INTEGER_M :: KNBLIN


REAL_B :: ZBUF(KNBLIN,KLENBUF),ZLIN(KNBCOL),ZCOL(KNBLIN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOC, ILEN, IOFFSET, JBLK, JJ, JK

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLBUG


!*    1. Loop on column blocks
!        ---------------------

LLBUG=.FALSE.
IBLOC=INT((KNBCOL-1)/KLENBUF+1)
WRITE(NULOUT,*) 'Transposition on disk of ',&
 &KNBLIN,'x',KNBCOL,' matrix as ',IBLOC,' blocks'
DO JBLK=1,IBLOC
  IOFFSET=(JBLK-1)*KLENBUF
  ILEN=KLENBUF
  IF(JBLK == IBLOC) ILEN=KNBCOL-IOFFSET+1
  IF(LLBUG) WRITE(NULOUT,*) ' Block no.',JBLK,' length=',ILEN,&
   &' offset=',IOFFSET
  CALL FLUSH(NULOUT)

!*    2. Fill the work matrix line by line
!        ---------------------------------

  REWIND(KLUN1)
  DO JJ=1,KNBLIN
    READ(KLUN1) ZLIN
    DO JK=1,ILEN
      ZBUF(JJ,JK)=ZLIN(IOFFSET+JK)
    ENDDO
  ENDDO

!*    3. Write its columns in control variable space
!        -------------------------------------------

  DO JK=1,ILEN
    DO JJ=1,KNBLIN
      ZCOL(JJ)=ZBUF(JJ,JK)
    ENDDO
    WRITE(KLUN2) ZCOL
  ENDDO

ENDDO

RETURN
END SUBROUTINE COVOITR
