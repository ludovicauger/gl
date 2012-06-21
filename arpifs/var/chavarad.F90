SUBROUTINE CHAVARAD (PVAZG)

!**** *CVARAD*    - Change of Variable

!     PURPOSE.
!     --------

!        Change variable :
!              NCNTVAR = 1 : identity
!              NCNTVAR = 2 : X ==> V((X-Xg)/SIGMAg)

!**   INTERFACE.
!     ----------

!        *CALL* *CHAVARAD*

!        INPUT: PVAZG

!        OUTPUT: SPA3 and SPA2 of YOMSP

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!           CVAR2AD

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
USE YOMCAIN, ONLY: CAININAD
USE CONTROL_VECTORS

IMPLICIT NONE
TYPE(control_vector), INTENT(INOUT) :: PVAZG

!     ------------------------------------------------------------------

IF (NCNTVAR == 1) THEN
  CALL CAININAD(PVAZG)
ELSEIF (NCNTVAR == 2) THEN
  CALL CVAR2AD(PVAZG)
ELSE
  CALL ABOR1(' BAD LUCK, ERROR NCNTVAR IN CHAVARAD')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CHAVARAD
