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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVADIM
USE YOMCT0   , ONLY : NCNTVAR, LELAM
USE YOMCAIN  , ONLY : CAINAD
USE YEMECAIN , ONLY : ECAINAD
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

TYPE (distributed_vector) :: PVAZG

!     ------------------------------------------------------------------

IF (PVAZG%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CHAVARINAD: PVAZG%global_length  /=  NVADIM')

!*    1.    CHANGE VARIABLE.
!           ----------------

IF      (NCNTVAR == 1)THEN
  IF (LELAM) THEN
    CALL ECAINAD(PVAZG)
  ELSE
    CALL CAINAD (PVAZG)
  ENDIF
ELSEIF (NCNTVAR == 2)THEN
  CALL CVAR2INAD (PVAZG)
ELSE
  CALL ABOR1(' BAD LUCK, ERROR NCNTVAR IN CHAVARINAD')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CHAVARINAD
