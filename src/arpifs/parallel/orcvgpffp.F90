SUBROUTINE ORCVGPFFP(PRCV,PFLD,KPARAM,KLEVEL)

!**** *orcvgpf * - Routine to receive a distributed output grid point field
!                  FULL-POS Dimensions
!     Purpose.
!     --------
! receive a distributed output grid point field from the required 
! processors, as per the NPRGPNS/NPRGPEW distribution.

!**   Interface.
!     ----------
!        *CALL* *orcvgpf *

!        Explicit arguments :
!        --------------------
!        PRCV   : global grid point field to be received
!        PFLD   : if nproc is > 1 then PFLD is the distributed field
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
!        Nils Wedi: taken from ORCVGPF,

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
USE YOMFPG   , ONLY :    NFPRGPG  ,NFPRGPLX  ,NFPRGPL
USE MPL_MODULE

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRCV(NFPRGPG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFLD(NFPRGPL) 
INTEGER(KIND=JPIM)               :: KPARAM ! Argument NOT used
INTEGER(KIND=JPIM)               :: KLEVEL ! Argument NOT used
REAL(KIND=JPRB) :: ZFLD (NFPRGPLX)

INTEGER(KIND=JPIM) ::   ILENR0, IRCV, &
 & ITAG, JA, JB, JJ  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "set2pe.intfb.h"

IF (LHOOK) CALL DR_HOOK('ORCVGPFFP',0,ZHOOK_HANDLE)
DO JB=1,NPRGPEW
  DO JA=1,NPRGPNS

    IF( NPROC > 1 )THEN

      CALL SET2PE(IRCV,JA,JB,0,0)
      ITAG = MTAGDISTGP

      ILENR0=0
      DO JJ=1,NFPRGPG
        IF( NUMPROCFP(JJ) == IRCV ) ILENR0=ILENR0+1
        IF( ILENR0 > 0 ) EXIT
      ENDDO

      IF ( ILENR0 > 0 ) THEN
        CALL MPL_RECV(ZFLD,KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
         & CDSTRING='ORCVGPFFP:')  
      ENDIF

      ILENR0=0
      DO JJ=1,NFPRGPG
        IF( NUMPROCFP(JJ) == IRCV ) THEN
          ILENR0=ILENR0+1
          PRCV(JJ)=ZFLD(ILENR0)
        ENDIF
      ENDDO

    ELSE

      DO JJ=1,NFPRGPG
        PRCV(JJ)=PFLD(JJ)
      ENDDO

    ENDIF

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('ORCVGPFFP',1,ZHOOK_HANDLE)
END SUBROUTINE ORCVGPFFP
