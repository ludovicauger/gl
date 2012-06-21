SUBROUTINE SPA2CV(PSP3,PSP2,KDIM,PCV,KSCALE)

!     Purpose.
!     --------
!       Copy control vector array into SPA-like arrays.
!
!     Explicit arguments :
!     --------------------
!       PCV  : CONTROL VARIABLE (INPUT)
!       KSCALE : Wavelet scale, or zero if wavelet Jb is not used.
!
!     Author.
!     -------
!       Y.Tremolet
!
!     Modifications.
!     --------------
!        Original : 06-03-2003
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM  , ONLY: NSPEC2, NFLEVL
USE YOMMP   , ONLY: NPSP
USE YOMCVA  , ONLY: NVA3D, NVA2D

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDIM, KSCALE
REAL_B, INTENT(IN)  :: PSP3(NFLEVL,NSPEC2,NVA3D),PSP2(NSPEC2,NVA2D)
REAL_B, INTENT(OUT) :: PCV(KDIM)

INTEGER_M :: jl, js, jf, ii

!     ------------------------------------------------------------------

! 2D fields
! ---------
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

RETURN
END SUBROUTINE SPA2CV
