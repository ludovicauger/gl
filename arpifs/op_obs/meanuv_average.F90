SUBROUTINE MEANUV_AVERAGE(KDLEN,KLEN,KDCOUNT,KLEV,PUV,PW,PXPP)

!**** *MEANUV_AVERAGE*   Calculate weighted mean for U and V

!  N. Bormann     19/02/2001    ECMWF

!     PURPOSE
!     -------

!     Calculates weighted mean for U and V for a whole set of
!     given U & V profiles and the weights to be used.

!**   INTERFACE
!     ---------
!     *CALL* *MEANUV_AVERAGE(KDLEN,KLEN,KDCOUNT,KLEV,PUV,PW,PXPP)*
!     WHERE KDLEN = First dimension: Max number of members in set
!           KLEN  = Actual number of members
!           KDCOUNT = Second dimension (Data per observations)
!           KLEV  = Number of levels data is given on
!           PUV   = U and V on given levels
!           PW    = Weights for levels
!           PXPP  = Result of laywer averaging (output)

!     MEANUV_AVERAGE is called from HOP, HOPTL

!**   METHOD
!     ------
!     Weighted average over given levels.

!**   EXTERNALS
!     --------- 

!**   MODIFICATIONS
!     -------------
!     Niels Bormann   2001/02/19: Original
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!-----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN ! First dimension: Max number of members in set
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN ! 1st dimension, number of obs
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT ! Data per observations
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV ! Number of levels data is given on
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUV(KDLEN,KLEV,2) ! U and V on given levels
REAL(KIND=JPRB)   ,INTENT(IN)    :: PW(KDLEN,KLEV)  ! Weights for levels
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXPP(KDLEN,KDCOUNT,2) ! Averaged values

!-----------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------
#include "abor1.intfb.h"
!-----------------------------------------------------------------------------

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MEANUV_AVERAGE',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------
IF(KDCOUNT > 1)&
 & CALL ABOR1('MEANUV_AVERAGE: MULTISPECTRAL WINDS NOT YET IMPLEMENTED')  

PXPP(1:KLEN,1,1) = SUM(PW(1:KLEN,:) * PUV(1:KLEN,:,1), DIM=2)
PXPP(1:KLEN,1,2) = SUM(PW(1:KLEN,:) * PUV(1:KLEN,:,2), DIM=2)

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MEANUV_AVERAGE',1,ZHOOK_HANDLE)
END SUBROUTINE MEANUV_AVERAGE

