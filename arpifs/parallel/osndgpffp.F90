SUBROUTINE OSNDGPFFP(PSND,KPARAM,KLEVEL,KSND)

!**** *osndgpf * - Routine to send a distributed output grid point field
!                  FULL-POS Dimensions
!     Purpose.
!     --------
! send this processors part of a distributed output grid point field 

!**   Interface.
!     ----------
!        *CALL* *osndgpffp *

!        Explicit arguments :
!        --------------------
!        PSND   : grid point field to send
!        KPARAM : grib code or other code to discriminate field
!                 from other fields being sent and buffered
!        KLEVEL : field level (this should be 0 for surface fields)
!        KSND   : processor we want to send to

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-07-28

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMMPI   , ONLY : MREALT
USE YOMCT0   , ONLY : NPROC
USE YOMFPG   , ONLY : NFPLEV   ,NFPRGPL


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEVEL
INTEGER_M :: KPARAM
INTEGER_M :: KSND



REAL_B :: PSND (NFPRGPL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ITAG


IF( NPROC > 1.AND. NFPRGPL > 0 )THEN
  ITAG = MTAGDISTGP+(KPARAM*NFPLEV+KLEVEL)*NPROC+MYPROC
  CALL MPE_SEND(PSND,NFPRGPL,MREALT,NPRCIDS(KSND),ITAG,0,0,0,IERR)
  IF( IERR < 0 )THEN
    CALL ABOR1(' OSNDGPFFP: GG ERROR IN MPE_SEND')
  ENDIF
ENDIF

RETURN
END SUBROUTINE OSNDGPFFP
