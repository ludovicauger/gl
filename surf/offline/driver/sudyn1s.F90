SUBROUTINE SUDYN1S(KULOUT)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMDYN1S , ONLY : NSTEP    ,TSTEP    ,TDT, NACCTYPE
USE YOMLUN1S , ONLY : NULNAM
USE YOMRIP   , ONLY : RTIMTR   ,RTIMST

#ifdef DOC

!**** *SUDYN1S*   - Initialize constants and control for temporal evolution
!                   of the one-column surface model

!     Purpose.
!     --------
!           Initialize YOMDYN1S

!**   Interface.
!     ----------
!        *CALL* *SUDYN1S(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMDYN1S
!        COMMON YOMLUN1S

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF Research Department documentation 
!        of the one-column surface model

!     Author.
!     -------
!        Jean-Francois Mahfouf and Pedro Viterbo  *ECMWF*

!     Modifications.
!     --------------
!        95-03-21


#endif
IMPLICIT NONE
INTEGER(KIND=JPIM) :: KULOUT

#include "namdyn1s.h"
!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------

!        1.1 Set implicit default values

TSTEP=1800.
TDT  =TSTEP
NSTEP=0
NACCTYPE=0 ! Forcing fluxes assument centered on timestamp (linear interp.)
!            NACCTYPE=1 ! forward accumulation (starting at timestamp)
!            NACCTYPE=2 ! backward accumulation (ending at timestamp)


!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

!        2.1   Read namelist.
REWIND(NULNAM)
READ(NULNAM,NAMDYN1S)

!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

RTIMTR=RTIMST+0.5*TSTEP
WRITE(UNIT=KULOUT,FMT='('' COMMON YOMDYN1S '')')
WRITE(UNIT=KULOUT,FMT='('' TSTEP  = '',E14.8 &
     &,'' TDT    = '',E14.8  )') TSTEP,TDT

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUDYN1S
