SUBROUTINE SWAP53Q

!**** *SWAP53Q* - ROUTINE TO SWAP SP3 AND SP5 Q SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SWAP53Q*

!        IMPLICIT ARGUMENTS :  SP5Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        P. COURTIER *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 93-01-21
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-05-05 L. Isaksen - Adapted for Message Passing

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2
USE YOMSP    , ONLY : SPQ      ,SP5Q


IMPLICIT NONE

REAL_B :: Z(NSPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV


!     ------------------------------------------------------------------

!*    1.    SWAP SPQ AND SP5Q.
!           ------------------

DO JLEV=1,NFLEVL
  Z(:)        =SPQ (JLEV,:)
  SPQ (JLEV,:)=SP5Q(JLEV,:)
  SP5Q(JLEV,:)=Z(:)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SWAP53Q
