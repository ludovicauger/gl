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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,NUMPROCFP
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMMPI   , ONLY : MREALT
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
USE YOMFPG   , ONLY : NFPLEV   ,NFPRGPG  ,NFPRGPLX  ,NFPRGPL
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEVEL
INTEGER_M :: KPARAM



REAL_B :: PRCV (NFPRGPG)
REAL_B :: PFLD (NFPRGPL)
REAL_B :: ZFLD (NFPRGPLX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ILENB, ILENR0, IRCV, &
             &ITAG, JA, JB, JJ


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
         & CDSTRING='ORCVGPF:')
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

RETURN
END SUBROUTINE ORCVGPFFP
