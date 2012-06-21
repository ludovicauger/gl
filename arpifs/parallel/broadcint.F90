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
IF (MYPROC == KPEOWNER) THEN
  DO JROC=1,NPROC-1
    ISEND=MYSENDG(JROC)
    CALL MPL_SEND(KINTAR(1:KINTDIM),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
             &   CDSTRING='BROADCINT:')
  ENDDO
ELSE
  CALL MPL_RECV(KINTAR(1:KINTDIM),KSOURCE=NPRCIDS(KPEOWNER),KTAG=ITAG, &
   & KOUNT=IMSGLEN,CDSTRING='BROADCINT:')
  IF (IMSGLEN /= KINTDIM) CALL ABOR1('BROADCINT : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE BROADCINT
