SUBROUTINE CHAVARIN (PVAZX)

!**** *CHAVARIN*    - Change of Variable

!     PURPOSE.
!     --------

!        Change variable :
!              NCNTVAR = 1 : identity
!              NCNTVAR = 2 : X ==> V((X-Xg)/SIGMAg)

!**   INTERFACE.
!     ----------

!        *CALL* *CHAVARIN*

!        INPUT: PVAZX

!        OUTPUT: SPA3 and SPA2 of YOMSP

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!           CVAR2IN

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
USE YOMCAIN  , ONLY : CAIN
USE YEMECAIN , ONLY : ECAIN
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

TYPE (distributed_vector), INTENT(INOUT) :: PVAZX

!     ------------------------------------------------------------------

IF (PVAZX%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CHAVARIN: PVAZX%global_length  /=  NVADIM')

!*    1.    CHANGE VARIABLE.
!           ----------------

IF     (NCNTVAR == 1)THEN
  IF (LELAM) THEN
    CALL ECAIN(PVAZX)
  ELSE
    CALL CAIN (PVAZX)
  ENDIF
ELSEIF (NCNTVAR == 2)THEN
  CALL CVAR2IN (PVAZX)
ELSE
  CALL ABOR1(' BAD LUCK, ERROR NCNTVAR IN CHAVARIN')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CHAVARIN
