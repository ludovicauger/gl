SUBROUTINE OSNDGPF(PSND,KSND)

!     Purpose.
!     --------
!     Send this processors part of a distributed grid point field 

!     Explicit arguments :
!     --------------------
!       PSND   : grid point field to send
!       KSND   : processor we want to send to

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-19
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!                   01-01-19 Y.Tremolet: some cleaning
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMCT0   , ONLY : NPROC
USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ
USE MPL_MODULE

IMPLICIT NONE

REAL_B,INTENT(IN)    :: PSND (NBDYSZ)
INTEGER_M,INTENT(IN) :: KSND

!     LOCAL INTEGER SCALARS
INTEGER_M :: ITAG

IF( NPROC > 1.AND. NGPTOT > 0 )THEN
  ITAG = MTAGDISTGP
  CALL MPL_SEND(PSND(1:NGPTOT),KDEST=NPRCIDS(KSND),KTAG=ITAG, &
           &   CDSTRING='OSNDGPF:')
ENDIF

RETURN
END SUBROUTINE OSNDGPF
