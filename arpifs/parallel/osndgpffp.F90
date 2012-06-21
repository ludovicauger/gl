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
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMMPI   , ONLY : MREALT
USE YOMCT0   , ONLY : NPROC
USE YOMFPG   , ONLY : NFPLEV   ,NFPRGPL
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEVEL
INTEGER_M :: KPARAM
INTEGER_M :: KSND



REAL_B :: PSND (NFPRGPL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ITAG


IF( NPROC > 1.AND. NFPRGPL > 0 )THEN
  ITAG = MTAGDISTGP
  CALL MPL_SEND(PSND(1:NFPRGPL),KDEST=NPRCIDS(KSND),KTAG=ITAG, &
           &   CDSTRING='OSNDGPFFP:')
ENDIF

RETURN
END SUBROUTINE OSNDGPFFP
