SUBROUTINE ISNDGPFFP(PSND,PFLD,KPARAM,KLEVEL)

!**** *isndgpf * - Routine to distribute an input grid point field
!                  FULL-POS dimensions 

!     Purpose.
!     --------
! distribute and send an input grid point field to the required processors, 
! as per the NPRGPNS/NPRGPEW distribution.

!**   Interface.
!     ----------
!        *CALL* *isndgpf *

!        Explicit arguments :
!        --------------------
!        PSND   : grid point field to distribute
!        PFLD   : if nproc is 1 then PFLD is the distributed field
!        KPARAM : grib code or other code to discriminate field
!                 from other fields being distributed and buffered
!        KLEVEL : field level (this should be 0 for surface fields)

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
!        Nils Wedi: taken from ISNDGPF

!     Modifications.
!     --------------
!        Original : 97-07-28
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : NPRCIDS  ,NUMPROCFP
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
USE YOMFPG   , ONLY :    NFPRGPG  ,NFPRGPLX
USE MPL_MODULE

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PSND(NFPRGPG) 
REAL(KIND=JPRB)                  :: PFLD(NFPRGPLX) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KPARAM ! Argument NOT used
INTEGER(KIND=JPIM)               :: KLEVEL ! Argument NOT used
INTEGER(KIND=JPIM) ::  ILEN, ISND, ITAG, JA, JB, JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "set2pe.intfb.h"

IF (LHOOK) CALL DR_HOOK('ISNDGPFFP',0,ZHOOK_HANDLE)
DO JB=1,NPRGPEW
  DO JA=1,NPRGPNS

    IF( NPROC > 1 )THEN

      CALL SET2PE(ISND,JA,JB,0,0)
      ITAG=MTAGDISTGP

      ILEN=0
      DO JJ=1,NFPRGPG
        IF( NUMPROCFP(JJ) == ISND ) THEN
          ILEN=ILEN+1
          PFLD(ILEN)=PSND(JJ)
        ENDIF
      ENDDO

      IF( ILEN > 0 )THEN
        CALL MPL_SEND(PFLD(1:ILEN),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
         & CDSTRING='ISNDGPFFP:')  
      ENDIF

    ELSE

      DO JJ=1,NFPRGPG
        PFLD(JJ)=PSND(JJ)
      ENDDO

    ENDIF

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('ISNDGPFFP',1,ZHOOK_HANDLE)
END SUBROUTINE ISNDGPFFP
