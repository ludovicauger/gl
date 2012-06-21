SUBROUTINE ELDIRM(CDCONF,PLPBUF,KLENB,KWORK)

!**** *ELDIRM* - Multi-tasking interface to ELDIR.

!     Purpose.
!     --------
!        Multi tasking interface (also calls ELDIR single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *ELDIRM(CDCONF,PLPBUF,KLENB,KWORK)

!        Explicit arguments :
!        --------------------
!                              CDCONF: configuration
!                              KWORK : size of the work array for FFT99
!                              PLPBUF: IO buffer
!                              KLENB : first dimension of IO buffer


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.  ELDIR - Direct Fourier Tranform
!     ----------  INCINT - increment integer under lock

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-04-07
!        Checked  : 95-06-06  F90-LD
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NUMP
USE YOMLAP   , ONLY : MYMS
USE YOMMUL   , ONLY : M
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KWORK



REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
REAL_B :: ZBUF(KLENB,NDGL)
CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOUNT, IM



!     ------------------------------------------------------------------

!*       1.    LOOP OVER MERIDIONAL WAVENUMBER M
!              ---------------------------------

DO
  ICOUNT=INCINT(M,1)
  IF(ICOUNT > NUMP) EXIT
  IM=MYMS(ICOUNT)
  CALL ELDIR(CDCONF,KWORK,IM,ICOUNT,PLPBUF,KLENB,ZBUF)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ELDIRM
