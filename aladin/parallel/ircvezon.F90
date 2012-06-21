SUBROUTINE IRCVEZON(PRCV,PFLD,KPARAM,KLEVEL,KRCV)

!**** *ircvgpf * - Routine to receive a distributed grid point field
!                  EZONE Dimensioning

!     Purpose.
!     --------
! receive this processors part of a distributed input grid point field
! as per the NSTREFP distribution.

!**   Interface.
!     ----------
!        *CALL* *ircvezon *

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
!        G. Radnoti: taken from IRCVGPF

!     Modifications.
!     --------------
!        Original : 98-09-09
!        C. Fischer 01-03-16 new mpl message passing
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMMPI   , ONLY : MREALT
USE YOMCT0   , ONLY : NPROC
USE YOMFPG   , ONLY : NFPLEV
USE YOMFPEZO, ONLY : NFPEL, NFPEX, NSTREFP
USE MPL_MODULE

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEVEL
INTEGER_M :: KPARAM
INTEGER_M :: KRCV



REAL_B :: PRCV (NFPEL)
REAL_B :: PFLD (NFPEX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ILEN, ISENDER, ITAG, ITAGR, J


IF( NFPEL > 0.AND. MYPROC <= NSTREFP )THEN
  ITAG=MTAGDISTGP+(KPARAM*NFPLEV+KLEVEL)*NSTREFP+MYPROC
  IF( NSTREFP > 1 )THEN
    CALL MPL_RECV(PRCV(1:NFPEL),KSOURCE=NPRCIDS(KRCV),KTAG=ITAG,&
     & KOUNT=ILEN,KFROM=ISENDER,CDSTRING='IRCVEZON:')

  ELSE
    ILEN=NFPEL
    DO J=1,ILEN
      PRCV(J)=PFLD(J)
    ENDDO
  ENDIF
  IF( ILEN /= NFPEL )THEN
    CALL ABOR1(' IRCVEZON: INVALID RECEIVE MESSAGE LENGTH')
  ENDIF
ENDIF

RETURN
END SUBROUTINE IRCVEZON
