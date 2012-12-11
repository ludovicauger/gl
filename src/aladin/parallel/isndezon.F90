SUBROUTINE ISNDEZON(PSND,PFLD,KPARAM,KLEVEL)

!**** *ISNDEZON* - Routine to distribute an input grid point field
!                  EZONE dimensions

!     Purpose.
!     --------
! distribute and send an input grid point field to the required processors,
! as per the NSTREFP distribution.

!**   Interface.
!     ----------
!        *CALL* *isndezon *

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
!        G. Radnoti: taken from ISNDGPF

!     Modifications.
!     --------------
!        Original : 97-07-28
!        C. Fischer 01-03-16 new mpl message passing
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : NPRCIDS
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMFPG   , ONLY : NFPLEV
USE YOMFPEZO , ONLY : NFPEG, NFPEX, NSTREFP, NFPSTAE
USE MPL_MODULE  ,ONLY : MPL_SEND

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PSND(NFPEG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFLD(NFPEX)
INTEGER(KIND=JPIM),INTENT(IN)    :: KPARAM
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVEL

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, ILEN, ISND, IST, ITAG, J, JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ISNDEZON',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

DO J=1,NSTREFP
  IF( NSTREFP > 1 ) THEN
    ISND=J
    ITAG=MTAGDISTGP+(KPARAM*NFPLEV+KLEVEL)*NSTREFP+ISND
    ILEN=0
    IST=NFPSTAE(J)
    IF (J < NSTREFP) THEN
      IEND=NFPSTAE(J+1) - 1
    ELSE
      IEND=NFPEG
    ENDIF
    DO JJ=1,NFPEG
      IF( JJ >= IST.AND.JJ <= IEND ) THEN
        ILEN=ILEN+1
        PFLD(ILEN)=PSND(JJ)
      ENDIF
    ENDDO

    IF( ILEN > 0 )THEN
      CALL MPL_SEND(PFLD(1:ILEN),KDEST=NPRCIDS(ISND),KTAG=ITAG,&
       & CDSTRING='ISNDEZON:')

    ENDIF
  ELSE
    DO JJ=1,NFPEG
      PFLD(JJ)=PSND(JJ)
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ISNDEZON',1,ZHOOK_HANDLE)
END SUBROUTINE ISNDEZON
