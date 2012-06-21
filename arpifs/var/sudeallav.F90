SUBROUTINE SUDEALLAV(KULOUT)

!**** *SUALLAV*  - deallocate tables for avarc gradient                 
!     Purpose.
!     --------
!           deallocate memory                                

!**   Interface.
!     ----------
!        *CALL* *SUDEALLAV 

!        Explicit arguments :
!        --------------------
!        KULOUT:  logical unit used for output

!        Implicit arguments :  Common YOMJR
!        --------------------

!     Method.
!     -------


!     Externals.
!     ----------

!     Reference.
!     ----------


!     Author.
!     -------
!        R. Brozkova   *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 01-06-25
!     ------------------------------------------------------------------
#include "tsmbkind.h"

USE YOMDIM  , ONLY:  NFD2D, NFLSUR, NFLEVL,NSPEC2, NS3D, NSMAX
USE YOMJR   , ONLY:  AGRAVOR, AGRADIV, AGRAT, AGRAQ, AGRASP

IMPLICIT NONE

INTEGER_M :: KULOUT, ILEN
LOGICAL LLALLOC

LLALLOC = ALLOCATED(AGRAVOR )
IF(LLALLOC) THEN
  WRITE(KULOUT,*)'  SUDEALLAV-  deallocating AGRAVOR. '
  DEALLOCATE(AGRAVOR)
ENDIF

LLALLOC = ALLOCATED(AGRADIV )
IF(LLALLOC) THEN
  WRITE(KULOUT,*)'  SUDEALLAV-  deallocating AGRADIV. '
  DEALLOCATE(AGRADIV)
ENDIF

LLALLOC = ALLOCATED(AGRAT   )
IF(LLALLOC) THEN
  WRITE(KULOUT,*)'  SUDEALLAV-  deallocating AGRAT. '
  DEALLOCATE(AGRAT)
ENDIF

LLALLOC = ALLOCATED(AGRAQ   )
IF(LLALLOC) THEN
  WRITE(KULOUT,*)'  SUDEALLAV-  deallocating AGRAQ. '
  DEALLOCATE(AGRAQ)
ENDIF

LLALLOC = ALLOCATED(AGRASP  )
IF(LLALLOC) THEN
  WRITE(KULOUT,*)'  SUDEALLAV-  deallocating AGRASP. '
  DEALLOCATE(AGRASP)
ENDIF

RETURN
END SUBROUTINE SUDEALLAV 
