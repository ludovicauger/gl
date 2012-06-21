SUBROUTINE IRCVGPF(PRCV,PFLD,KPARAM,KLEVEL,KRCV)

!**** *ircvgpf * - Routine to receive a distributed grid point field

!     Purpose.
!     --------
! receive this processors part of a distributed input grid point field 
! as per the NPRGPNS/NPRGPEW distribution.

!**   Interface.
!     ----------
!        *CALL* *ircvgpf *

!        Explicit arguments :
!        --------------------
!        PRCV   : grid point field to receive
!        PFLD   : if nproc is 1 then PFLD is the distributed field
!        KPARAM : grib code or other code to discriminate field
!                 from other fields being distributed and buffered
!        KLEVEL : field level (this should be 0 for surface fields)
!        KRCV   : processor we want to receive from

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
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTMX ,NBDYSZ
USE MPL_MODULE


IMPLICIT NONE


REAL_B,INTENT(OUT)    :: PRCV (NBDYSZ)
REAL_B,INTENT(IN)     :: PFLD (NGPTOTMX)
INTEGER_M,INTENT(IN)  :: KPARAM,KLEVEL,KRCV

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ILEN, ITAG, J


IF( NGPTOT > 0 )THEN
  ITAG=MTAGDISTGP
  IF( NPROC > 1 )THEN
    CALL MPL_RECV(PRCV(1:NGPTOT),KSOURCE=NPRCIDS(KRCV),KTAG=ITAG, &
     & KOUNT=ILEN,CDSTRING='IRCVGPF:')
  ELSE
    ILEN=NGPTOT
    DO J=1,ILEN
      PRCV(J)=PFLD(J)
    ENDDO
  ENDIF
  IF( ILEN /= NGPTOT )THEN
    CALL ABOR1(' IRCVGPF: INVALID RECEIVE MESSAGE LENGTH')
  ENDIF
ENDIF

RETURN
END SUBROUTINE IRCVGPF
