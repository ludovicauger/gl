SUBROUTINE BROADCINT(KINTAR,KINTDIM,KPEOWNER,KTAG)

!     *BROADCINT*  Broadcast an integer array.

!     Interface.
!     ----------
!        *CALL* *BROADCINT(KINTAR,KINTDIM,KPEOWNER,KTAG)

!        Explicit arguments : 
!        -------------------- 
!        KINTAR   : input array
!        KINTDIM  : dimension of KINTAR
!        KPEOWNER : PE that owns the array that is being distributed
!        KTAG     : Message Passing Tag

!        Implicit arguments :
!        --------------------

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-10-01 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : MYPROC,NPRCIDS,MYSENDG
USE YOMMPI   , ONLY : MINTET
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KINTDIM
INTEGER_M :: KPEOWNER
INTEGER_M :: KTAG

INTEGER_M :: KINTAR(KINTDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IMSGLEN, ISEND, ISENDR, ITAG, ITAGR, JROC


ITAG=KTAG
CALL MPL_BROADCAST(KINTAR(1:KINTDIM),KROOT=KPEOWNER,KTAG=ITAG, &
 &   CDSTRING='BROADCINT:')

RETURN
END SUBROUTINE BROADCINT
