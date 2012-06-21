SUBROUTINE OSNDGPF(PSND,KPARAM,KLEVEL,KSND)

!**** *osndgpf * - Routine to send a distributed output grid point field

!     Purpose.
!     --------
! send this processors part of a distributed output grid point field 

!**   Interface.
!     ----------
!        *CALL* *osndgpf *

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
!        Original : 96-03-19
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMMPI   , ONLY : MREALT
USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NFLEVG
USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ
USE MPL_MODULE


IMPLICIT NONE


REAL_B,INTENT(IN)    :: PSND (NBDYSZ)
INTEGER_M,INTENT(IN) :: KPARAM,KLEVEL,KSND

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ITAG


IF( NPROC > 1.AND. NGPTOT > 0 )THEN
  ITAG = MTAGDISTGP
  CALL MPL_SEND(PSND(1:NGPTOT),KDEST=NPRCIDS(KSND),KTAG=ITAG, &
           &   CDSTRING='OSNDGPF:')
ENDIF

RETURN
END SUBROUTINE OSNDGPF
