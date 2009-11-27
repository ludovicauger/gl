SUBROUTINE BROADCREAL (PREALAR,KINTDIM,KPEOWNER,KTAG)

!     *BROADCREAL*  Broadcast a real array.

!     Interface.
!     ----------
!        *CALL* *BROADCREAL (PREALAR,KINTDIM,KPEOWNER,KTAG)

!        Explicit arguments : 
!        -------------------- 
!        PREALAR  : input array
!        KINTDIM  : dimension of KINTAR
!        KPEOWNER : PE that owns the array that is being distributed
!        KTAG     : Message Passing Tag

!        Implicit arguments :
!        --------------------

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-10-01 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KINTDIM 
REAL(KIND=JPRB),INTENT(INOUT)    :: PREALAR(KINTDIM)
INTEGER(KIND=JPIM),INTENT(IN)    :: KPEOWNER
INTEGER(KIND=JPIM),INTENT(IN)    :: KTAG 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) ::    ITAG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BROADCREAL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

ITAG=KTAG
CALL MPL_BROADCAST(PREALAR(1:KINTDIM),KROOT=KPEOWNER,KTAG=ITAG, &
 & CDSTRING='BROADCREAL:')  

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BROADCREAL',1,ZHOOK_HANDLE)
END SUBROUTINE BROADCREAL
