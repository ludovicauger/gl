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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : MYPROC,NPRCIDS,MYSENDG
USE YOMMPI   , ONLY : MREALT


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
    CALL MPE_SEND(PREALAR,KINTDIM,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' BROADCINT : ERROR IN MPE_SEND')
  ENDDO
ELSE
  CALL MPE_RECV(PREALAR,KINTDIM,MREALT,NPRCIDS(KPEOWNER),ITAG,0,0,&
   &0,IMSGLEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' BROADCREAL : ERROR IN MPE_RECV')
  IF (IMSGLEN /= KINTDIM) CALL ABOR1('BROADCREAL : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE BROADCREAL
