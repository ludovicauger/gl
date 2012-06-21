SUBROUTINE CHAVARINAD (PVAZG)

!**** *CHAVARINAD*    - Change of Variable

!     PURPOSE.
!     --------

!        Change variable :
!              NCNTVAR = 1 : identity
!              NCNTVAR = 2 : X ==> V((X-Xg)/SIGMAg)

!**   INTERFACE.
!     ----------

!        *CALL* *CHAVARINAD*

!        INPUT: PVAZG and SPA3,SPA2 of YOMSP

!        OUTPUT: PVAZG

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!           CVAR2INAD

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        J.N.THEPAUT and P.COURTIER   *ECMWF*

!     MODIFICATIONS.
!     --------------
!        Bill Heckley 22:09:92 Additional choice of control variable
!        M.Hamrud     15:12:95 Remove NCNTVAR=3
!        Y.Tremolet   05-08-02 Use control_vectors.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0 , ONLY: NCNTVAR
USE YOMCAIN, ONLY: CAINAD
USE CONTROL_VECTORS

IMPLICIT NONE
TYPE(control_vector), INTENT(INOUT) :: PVAZG

!     ------------------------------------------------------------------

IF (NCNTVAR == 1) THEN
  CALL CAINAD(PVAZG)
ELSEIF (NCNTVAR == 2) THEN
  CALL CVAR2INAD(PVAZG)
ELSE
  CALL ABOR1(' BAD LUCK, ERROR NCNTVAR IN CHAVARINAD')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CHAVARINAD
