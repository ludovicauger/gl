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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : NPRCIDS  
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMCT0   , ONLY : NPROC
USE YOMFPG   , ONLY :    NFPRGPL
USE MPL_MODULE

IMPLICIT NONE

REAL(KIND=JPRB)                  :: PSND(NFPRGPL) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KPARAM ! Argument NOT used
INTEGER(KIND=JPIM)               :: KLEVEL ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSND 
INTEGER(KIND=JPIM) ::  ITAG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('OSNDGPFFP',0,ZHOOK_HANDLE)
IF( NPROC > 1.AND. NFPRGPL > 0 )THEN
  ITAG = MTAGDISTGP
  CALL MPL_SEND(PSND(1:NFPRGPL),KDEST=NPRCIDS(KSND),KTAG=ITAG, &
   & CDSTRING='OSNDGPFFP:')  
ENDIF

IF (LHOOK) CALL DR_HOOK('OSNDGPFFP',1,ZHOOK_HANDLE)
END SUBROUTINE OSNDGPFFP
