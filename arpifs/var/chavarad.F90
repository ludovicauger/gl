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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVADIM
USE YOMCT0   , ONLY : NCNTVAR, LELAM
USE YOMCAIN  , ONLY : CAININAD
USE YEMECAIN , ONLY : ECAININAD
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

TYPE (distributed_vector), INTENT(INOUT) :: PVAZG

!     ------------------------------------------------------------------

IF (PVAZG%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CHAVARAD: PVAZG%global_length  /=  NVADIM')

!*    1.    CHANGE VARIABLE.
!           ----------------

IF     (NCNTVAR == 1) THEN
  IF (LELAM) THEN
    CALL ECAININAD(PVAZG)
  ELSE
    CALL CAININAD (PVAZG)
  ENDIF
ELSEIF (NCNTVAR == 2) THEN
  CALL CVAR2AD (PVAZG)
ELSE
  CALL ABOR1(' BAD LUCK, ERROR NCNTVAR IN CHAVARAD')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CHAVARAD
