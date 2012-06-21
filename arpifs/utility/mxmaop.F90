SUBROUTINE MXMAOP(PA,KA,KAD,PB,KB,KBD,PC,KC,KCA,KAR,KAC,KBC)

!**** *MXMAOP - Optimize call to SGEMMX

!     Purpose.
!     --------
!        Make sure SGEMMX is called in a way to insure maximum optimization.

!**   Interface.
!     ----------
!        CALL MXMAOP(PA,KA,KAD,PB,KB,KBD,PC,KC,KCA,KAR,KAC,KBC)

!        Explicit arguments : See SGEMMX documentaion.
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.   SGEMMX in Cray library.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-01-28
!     ------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M,INTENT(IN) :: KA
INTEGER_M,INTENT(IN) :: KAC
INTEGER_M,INTENT(IN) :: KAD
INTEGER_M,INTENT(IN) :: KAR
INTEGER_M,INTENT(IN) :: KB
INTEGER_M,INTENT(IN) :: KBC
INTEGER_M,INTENT(IN) :: KBD
INTEGER_M,INTENT(IN) :: KC
INTEGER_M,INTENT(IN) :: KCA


REAL_B,INTENT(IN)  :: PA(1)
REAL_B,INTENT(IN)  :: PB(1)
REAL_B,INTENT(OUT) :: PC(2)

!     ------------------------------------------------------------------

!*       1.       PERFORM LEGENDRE TRANFORM.
!                 --------------------------
IF (KAR >= KBC) THEN
  CALL SGEMMX(KAR,KBC,KAC,_ONE_,PA,KA,KAD,PB,KB,KBD,_ZERO_,PC,KC,KCA)
ELSE
  CALL SGEMMX(KBC,KAR,KAC,_ONE_,PB,KBD,KB,PA,KAD,KA,_ZERO_,PC,KCA,KC)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE MXMAOP



