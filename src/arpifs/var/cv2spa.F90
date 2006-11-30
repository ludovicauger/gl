SUBROUTINE CV2SPA(KDIM,PCV,PSP3,PSP2,KSCALE)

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
!        Z.Sahlaoui : 28-10-2003 , phasing for ALADIN (add LELAM)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM  , ONLY: NSMAX, NFLEVL, NSPEC2, NUMP
USE YOMMP   , ONLY: MYSETW, NPROCM, NPSP
USE YOMLAP  , ONLY: NSPZERO, MYMS
USE YEMLAP  , ONLY: NESM0, NESPZERO
USE YOMCVA  , ONLY: NVA3D, NVA2D
USE YOMCT0  , ONLY: LELAM

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCV(KDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSP3(NFLEVL,NSPEC2,NVA3D) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSP2(NSPEC2,NVA2D) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
INTEGER(KIND=JPIM) :: jl, js, jn, jf, ii, IM , JNM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CV2SPA',0,ZHOOK_HANDLE)
IF (KSCALE/=0) THEN
  PSP3(:,:,:)=0.0_JPRB
  PSP2(:,:)=0.0_JPRB
  CALL ABOR1('CV2SPA: Jb wavelet not implemented yet')
ENDIF

! 2D fields
! ---------
ii=0
IF (NPSP==1) THEN
  DO jf=1,NVA2D
    DO js=1,NSPEC2
      ii=ii+1
      PSP2(js,jf)=PCV(ii)
    ENDDO
  ENDDO
ENDIF
! 3D fields
! ---------
DO jf=1,NVA3D
  DO js=1,NSPEC2
    DO jl=1,NFLEVL
      ii=ii+1
      PSP3(jl,js,jf)=PCV(ii)
    ENDDO
  ENDDO
ENDDO
IF (ii/=KDIM) CALL ABOR1('CV2SPA: Wrong length')

! Set imaginary coef for m=0 to zero.
IF (MYSETW == NPROCM(0)) THEN
  IF (LELAM) THEN
    IF (NPSP==1) THEN
      DO JNM=1,2*(NSMAX+1)
        PSP2(NESPZERO(JNM),:)=0.0_JPRB
      ENDDO
    ENDIF
    DO JNM=1,2*(NSMAX+1)
      PSP3(:,NESPZERO(JNM),:)=0.0_JPRB
    ENDDO
  ELSE
    IF (NPSP==1) THEN
      DO jn=0,NSMAX
        PSP2(NSPZERO(jn),:)=0.0_JPRB
      ENDDO
    ENDIF
    DO jn=0,NSMAX
      PSP3(:,NSPZERO(jn),:)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF
! Set imaginary coef for n=0 to zero.
IF (LELAM) THEN
  DO JNM=1,NUMP
    IM=MYMS(JNM)
    PSP2(NESM0(IM)+1,:)=0.0_JPRB
    PSP2(NESM0(IM)+3,:)=0.0_JPRB
  ENDDO
  DO JNM=1,NUMP
    IM=MYMS(JNM)
    PSP3(:,NESM0(IM)+1,:)=0.0_JPRB
    PSP3(:,NESM0(IM)+3,:)=0.0_JPRB
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('CV2SPA',1,ZHOOK_HANDLE)
END SUBROUTINE CV2SPA
