SUBROUTINE BROADCREAL (PREALAR,KINTDIM,KPEOWNER,KTAG)

!     *BROADCREAL*  Broadcast a real array.

!     Interface.
!     ----------
!        *CALL* *BROADCREAL (PREALAR,KINTDIM,KPEOWNER,KTAG)

!        Explicit arguments : 
!        -------------------- 
!        PREALAR  : input array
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
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KINTDIM
INTEGER_M :: KPEOWNER
INTEGER_M :: KTAG

REAL_B :: PREALAR(KINTDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IMSGLEN, ISEND, ISENDR, ITAG, ITAGR, JROC


ITAG=KTAG
IF (MYPROC == KPEOWNER) THEN
  DO JROC=1,NPROC-1
    ISEND=MYSENDG(JROC)
    CALL MPL_SEND(PREALAR(1:KINTDIM),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
             &   CDSTRING='BROADREAL:')
  ENDDO
ELSE
  CALL MPL_RECV(PREALAR(1:KINTDIM),KSOURCE=NPRCIDS(KPEOWNER),KTAG=ITAG, &
   & KOUNT=IMSGLEN,CDSTRING='BROADREAL:')
  IF (IMSGLEN /= KINTDIM) CALL ABOR1('BROADCREAL : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE BROADCREAL
