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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : NPRCIDS  
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMCT0   , ONLY : NPROC
USE YOMFPG   , ONLY :    NFPRGPL  ,NFPRGPLX
USE MPL_MODULE

IMPLICIT NONE

REAL(KIND=JPRB)                  :: PRCV(NFPRGPL) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFLD(NFPRGPLX) 
INTEGER(KIND=JPIM)               :: KPARAM ! Argument NOT used
INTEGER(KIND=JPIM)               :: KLEVEL ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KRCV 
INTEGER(KIND=JPIM) ::  ILEN, ITAG, J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('IRCVGPFFP',0,ZHOOK_HANDLE)
IF( NFPRGPL > 0 )THEN
  ITAG=MTAGDISTGP
  IF( NPROC > 1 )THEN
    CALL MPL_RECV(PRCV(1:NFPRGPL),KSOURCE=NPRCIDS(KRCV),KTAG=ITAG, &
     & KOUNT=ILEN,CDSTRING='IRCVGPFFP:')  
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

IF (LHOOK) CALL DR_HOOK('IRCVGPFFP',1,ZHOOK_HANDLE)
END SUBROUTINE IRCVGPFFP
