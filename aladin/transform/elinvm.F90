SUBROUTINE ELINVM(CDCONF,PLPBUF,KLENB,KWORK)

!**** *ELINVM* - Multi-tasking interface to ELINV.

!     Purpose.
!     --------
!        Multi tasking interface (also calls ELINV single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *ELINVM(CDCONF,PLPBUF,KLENB,KWORK)

!        Explicit arguments :
!        --------------------  KWORK : size of the work  array for FFT
!                              CDCONF: configuration
!                              PLPBUF: IO buffer for the FFT
!                              KLENB : length of IO buffer

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.  ELINV - Inverse Fourier Tranform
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
!        Modified : 95-07-25  A. Horanyi, argument change in ELINV
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NUMP
USE YOMMUL   , ONLY : M
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
USE YOMLAP   , ONLY : MYMS


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KWORK


REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
REAL_B :: ZBUF(KLENB,NDGLG)
CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOUNT, IM


!     ------------------------------------------------------------------

!*       1.    LOOP OVER PACKS OF MERIDIONAL WAVENUMBER
!              -----------------------------------------

100 CONTINUE
ICOUNT=INCINT(M,1)
IF(ICOUNT <= NUMP) THEN
  IM=MYMS(ICOUNT)
  CALL ELINV(CDCONF,KWORK,IM,ICOUNT,PLPBUF,KLENB,ZBUF)
  GO TO 100
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ELINVM


