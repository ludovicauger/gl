SUBROUTINE GPTFPAD(KSTART,KPROF,PGP9,PGP0,PGP1)

!**** *GPTFPAD* - Adjoint timefilter for surface fields

!     Purpose.
!     --------
!           Performs the time-filtering for physics fields

!**   Interface.
!     ----------
!        *CALL* *GPTFPAD(...)

!        Explicit arguments :
!        --------------------
!                              KSTART -  start of work
!                              KPROF  -  depth of work
!                              PGP9 - timestep t-dt
!                              PGP0 - timestep t
!                              PGP1 - timestep t+dt

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        J.F. Mahfouf  *ECMWF*

!     Modifications.
!     --------------
!      Original : 96-01-08 (from GPTFP)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA
USE YOMDPHY  , ONLY : NGPP
USE YOMDYN   , ONLY : REPSP1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KSTART



REAL_B :: PGP0(NPROMA,NGPP),PGP9(NPROMA,NGPP),PGP1(NPROMA,NGPP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JFLD, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZZPHY

!     ------------------------------------------------------------------

!*       1. PERFORM TIME FILTER
!           -------------------

ZZPHY=_ONE_-REPSP1
DO JFLD=1,NGPP
  DO JROF=KSTART,KPROF
    PGP1(JROF,JFLD) = PGP1(JROF,JFLD)+PGP0(JROF,JFLD)
    PGP0(JROF,JFLD) = _ZERO_
    PGP1(JROF,JFLD) = PGP1(JROF,JFLD)+REPSP1*PGP9(JROF,JFLD)
    PGP0(JROF,JFLD) = PGP0(JROF,JFLD)+ ZZPHY*PGP9(JROF,JFLD)
    PGP9(JROF,JFLD) = _ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPTFPAD
