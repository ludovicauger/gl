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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : MYPROC,NPRCIDS,MYSENDG
USE YOMMPI   , ONLY : MINTET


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
    CALL MPE_SEND(KINTAR,KINTDIM,MINTET,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' BROADCINT : ERROR IN MPE_SEND')
  ENDDO
ELSE
  CALL MPE_RECV(KINTAR,KINTDIM,MINTET,NPRCIDS(KPEOWNER),ITAG,0,0,&
   &0,IMSGLEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' BROADCINT : ERROR IN MPE_RECV')
  IF (IMSGLEN /= KINTDIM) CALL ABOR1('BROADCINT : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE BROADCINT
