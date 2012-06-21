SUBROUTINE CHAVAR (PVAZX)

!**** *CHAVAR*    - Change of Variable

!     PURPOSE.
!     --------

!        Change variable :
!              NCNTVAR = 1 : identity
!              NCNTVAR = 2 : X ==> V((X-Xg)/SIGMAg)

!**   INTERFACE.
!     ----------

!        *CALL* *CHAVAR*

!        INPUT: SPA3,SPA2 of YOMSP (CORRUPTED)

!        OUTPUT: PVAZX

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!           CVAR2

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        J.N.THEPAUT and P.COURTIER   *ECMWF*

!     MODIFICATIONS.
!     --------------

!        Bill Heckley 22/09/92 Additional choice of control variable
!        M.Hamrud     15/12/95 Remove NCNTVAR=3
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVADIM
USE YOMCT0   , ONLY : NCNTVAR, LELAM
USE YOMCAIN  , ONLY : CAININ
USE YEMECAIN , ONLY : ECAININ
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

TYPE (distributed_vector), INTENT(OUT) :: PVAZX

!     ------------------------------------------------------------------

IF (PVAZX%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CHAVAR: PVAZX%global_length  /=  NVADIM')

!*    1.    CHANGE VARIABLE.
!           ----------------

IF      (NCNTVAR == 1)THEN
  IF (LELAM) THEN
    CALL ECAININ(PVAZX)
  ELSE
    CALL CAININ (PVAZX)
  ENDIF
ELSEIF (NCNTVAR == 2)THEN
  CALL CVAR2 (PVAZX)
ELSE
  CALL ABOR1(' BAD LUCK, ERROR NCNTVAR IN CHAVAR')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CHAVAR
