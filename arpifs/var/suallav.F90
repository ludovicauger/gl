SUBROUTINE SUALLAV(KULOUT)

!**** *SUALLAV*  - allocate tables for avarc gradient                 
!     Purpose.
!     --------
!           Allocate tables for avarc gradients to store them
!           for the adjoint integration

!**   Interface.
!     ----------
!        *CALL* *SUALLAV 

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
USE YOMHCP  , ONLY:  NHECP

IMPLICIT NONE

INTEGER_M :: KULOUT, ILEN, IEVENT
LOGICAL LLALLOC

WRITE(KULOUT,9000)'SUALLAV- Initialization of the AVARC at level 2'&
     &,'Memory allocation for the gradients'
9000 FORMAT(//,8X,A,/,17X,A)

!     1. Memory allocation

IEVENT = NHECP(0)

LLALLOC = ALLOCATED(AGRAVOR )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2*IEVENT
  WRITE(KULOUT,*)'  SUALLAV-  allocating AGRAVOR. Length = ',ILEN
  ALLOCATE(AGRAVOR(NFLSUR,NSPEC2,IEVENT))
ENDIF
AGRAVOR = _ZERO_

LLALLOC = ALLOCATED(AGRADIV )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2*IEVENT
  WRITE(KULOUT,*)'  SUALLAV-  allocating AGRADIV. Length = ',ILEN
  ALLOCATE(AGRADIV(NFLSUR,NSPEC2,IEVENT))
ENDIF
AGRADIV = _ZERO_

LLALLOC = ALLOCATED(AGRAT )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2*IEVENT
  WRITE(KULOUT,*)'  SUALLAV-  allocating AGRAT. Length = ',ILEN
  ALLOCATE(AGRAT(NFLSUR,NSPEC2,IEVENT))
ENDIF
AGRAT = _ZERO_

LLALLOC = ALLOCATED(AGRAQ )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2*IEVENT
  WRITE(KULOUT,*)'  SUALLAV-  allocating AGRAQ. Length = ',ILEN
  ALLOCATE(AGRAQ(NFLSUR,NSPEC2,IEVENT))
ENDIF
AGRAQ = _ZERO_

LLALLOC = ALLOCATED(AGRASP )
IF(.NOT.LLALLOC) THEN
  ILEN = NSPEC2*IEVENT
  WRITE(KULOUT,*)'  SUALLAV-  allocating AGRASP. Length = ',ILEN
  ALLOCATE(AGRASP(NSPEC2,IEVENT))
ENDIF
AGRASP = _ZERO_

RETURN
END SUBROUTINE SUALLAV 
