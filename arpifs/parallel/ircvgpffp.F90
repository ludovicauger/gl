SUBROUTINE IRCVGPFFP(PRCV,PFLD,KPARAM,KLEVEL,KRCV)

!**** *ircvgpf * - Routine to receive a distributed grid point field
!                  FULL- POS Dimensioning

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
!        Nils Wedi: taken from IRCVGPF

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
USE YOMFPG   , ONLY : NFPLEV   ,NFPRGPL  ,NFPRGPLX
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEVEL
INTEGER_M :: KPARAM
INTEGER_M :: KRCV



REAL_B :: PRCV (NFPRGPL)
REAL_B :: PFLD (NFPRGPLX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ILEN, ITAG, J


IF( NFPRGPL > 0 )THEN
  ITAG=MTAGDISTGP
  IF( NPROC > 1 )THEN
    CALL MPL_RECV(PRCV(1:NFPRGPL),KSOURCE=NPRCIDS(KRCV),KTAG=ITAG, &
     & KOUNT=ILEN,CDSTRING='IRCVGPF:')
  ELSE
    ILEN=NFPRGPL
    DO J=1,ILEN
      PRCV(J)=PFLD(J)
    ENDDO
  ENDIF
  IF( ILEN /= NFPRGPL )THEN
    CALL ABOR1(' IRCVGPFFP: INVALID RECEIVE MESSAGE LENGTH')
  ENDIF
ENDIF

RETURN
END SUBROUTINE IRCVGPFFP
