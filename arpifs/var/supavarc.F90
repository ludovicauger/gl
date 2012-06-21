SUBROUTINE SUPAVARC(KULOUT)
#ifdef DOC
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *SUPAVARC

!      Explicit arguments :
!      --------------------

!     Reference.
!     ----------
!     Author.
!     -------
!        R. Brozkova   *RC LACE*

!     Modifications.
!     --------------
!        Original : 01-05-10
!     ------------------------------------------------------------------
#endif
#include "tsmbkind.h"

USE YOMLUN  , ONLY:  NULNAM
USE YOMDIM  , ONLY:  NFD2D, NFLSUR, NFLEVL,NSPEC2, NS3D, NSMAX,NUMP
USE YOMJR   , ONLY:  AVNORM1, AVNORM2, AVNORM3 


IMPLICIT NONE

INTEGER_M :: KULOUT, ILEN
LOGICAL LLALLOC


!     1. Allocating space for the AVNORM

LLALLOC = ALLOCATED(AVNORM1)
IF(.NOT.LLALLOC) THEN
  ILEN = 2*NFLEVL
  WRITE(KULOUT,*)'  SUPAVARC -  allocating AVNORM1. Length = ',ILEN
  ALLOCATE(AVNORM1(NFLEVL,2))
ENDIF

LLALLOC = ALLOCATED(AVNORM2)
IF(.NOT.LLALLOC) THEN
  ILEN = (NSMAX+1)*NFD2D
  WRITE(KULOUT,*)'  SUPAVARC -  allocating AVNORM2. Length = ',ILEN
  ALLOCATE(AVNORM2(0:NSMAX,NFD2D))
ENDIF

LLALLOC = ALLOCATED(AVNORM3)
IF(.NOT.LLALLOC) THEN
  ILEN = (NSMAX+1)*NS3D*NFLSUR
  WRITE(KULOUT,*)'  SUPAVARC -  allocating AVNORM3. Length = ',ILEN
  ALLOCATE(AVNORM3(NFLSUR,0:NSMAX,NS3D))
ENDIF


!     2. Defining the norm to be used for Jr 

CALL SUQNORM(AVNORM1,AVNORM2,AVNORM3)


RETURN
END SUBROUTINE SUPAVARC
