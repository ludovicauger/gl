SUBROUTINE SPA2CV(PSP3,PSP2,KDIM,PCV,KSCALE)

!     Purpose.
!     --------
!       Copy control vector array into SPA-like arrays.

!     Explicit arguments :
!     --------------------
!       PCV  : CONTROL VARIABLE (INPUT)
!       KSCALE : Wavelet scale, or zero if wavelet Jb is not used.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 06-03-2003
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM  , ONLY: NSPEC2, NFLEVL
USE YOMMP   , ONLY: NPSP
USE YOMCVA  , ONLY: NVA3D, NVA2D

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP3(NFLEVL,NSPEC2,NVA3D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP2(NSPEC2,NVA2D) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCV(KDIM) 
INTEGER(KIND=JPIM)               :: KSCALE ! Argument NOT used
INTEGER(KIND=JPIM) :: jl, js, jf, ii
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

! 2D fields
! ---------
IF (LHOOK) CALL DR_HOOK('SPA2CV',0,ZHOOK_HANDLE)
ii=0
IF (NPSP==1) THEN
  DO jf=1,NVA2D
    DO js=1,NSPEC2
      ii=ii+1
      PCV(ii)=PSP2(js,jf)
    ENDDO
  ENDDO
ENDIF
! 3D fields
! ---------
DO jf=1,NVA3D
  DO js=1,NSPEC2
    DO jl=1,NFLEVL
      ii=ii+1
      PCV(ii)=PSP3(jl,js,jf)
    ENDDO
  ENDDO
ENDDO
IF (ii/=KDIM) CALL ABOR1('SPA2CV: Wrong length')

IF (LHOOK) CALL DR_HOOK('SPA2CV',1,ZHOOK_HANDLE)
END SUBROUTINE SPA2CV
