SUBROUTINE ADDMODERR

!     Purpose.
!     --------
!       Add model error forcing to model fields.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 2003-01-22
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVA  , ONLY: NVA3GP
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMLAP, ONLY: NASM0, MYMS
USE YOMCT3  , ONLY: NSTEP
USE YOMDYN  , ONLY: TSTEP
USE MODEL_ERROR, ONLY: SPMODERR, LERREVOL, TAUERR, LCTLEVOL
USE ESTIM_PARAM, ONLY: ESTPARAM, MERREVOL
USE SPECTRAL_FIELDS
use yomlun, only: nulout

IMPLICIT NONE

REAL(KIND=JPRB) :: zt,zz
INTEGER(KIND=JPIM) :: jf,ilen,jm,im,js1,js2,js,jl
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDMODERR',0,ZHOOK_HANDLE)
IF (LERREVOL) THEN
  zt=MAX(NSTEP*TSTEP,0.0_JPRB)
  IF (LCTLEVOL) THEN
    zz=(ESTPARAM(MERREVOL)+1.0_JPRB) / TAUERR
  ELSE
    zz=1.0_JPRB/TAUERR
  ENDIF
  zz=EXP(-zt*zz)
ELSE
  zz=1.0_JPRB
ENDIF
write(nulout,*)'ADDMODERR NSTEP, coef=',NSTEP,zz

DO jf=1,SPMODERR%ns3d
  DO jm=1,SPMODERR%NUMP
    im=MYMS(jm)
    js1=NASM0(im)
    js2=SPMODERR%NASM0(im)
    ilen=2*(SPMODERR%NSMAX-im+1)
    DO js=0,ilen-1
      DO jl=1,SPMODERR%NFLEVL
        SPA3(jl,js1+js,jf)=SPA3(jl,js1+js,jf)+zz*SPMODERR%sp3d(jl,js2+js,jf)
      ENDDO
    ENDDO
  ENDDO
ENDDO

DO jf=1,SPMODERR%ns2d
  DO jm=1,SPMODERR%NUMP
    im=MYMS(jm)
    js1=NASM0(im)
    js2=SPMODERR%NASM0(im)
    ilen=2*(SPMODERR%NSMAX-im+1)
    DO js=0,ilen-1
      SPA2(js1+js,jf) = SPA2(js1+js,jf) + zz * SPMODERR%sp2d(js2+js,jf)
    ENDDO
  ENDDO
ENDDO

IF (NVA3GP>0) THEN
  CALL ABOR1('ADDMODERR: THIS HAS TO BE CHANGED/GFL')
!!$  idum=-999
!!$
!!$  DO jb=1,NGPBLKS
!!$    jk=(jb-1)*NPROMA+1
!!$    ilen=MIN(NPROMA,NGPTOT-jk+1)
!!$    CALL SC2RDG(GPUABUF,idum,jk,1,ilen,ZGP)
!!$
!!$    DO jf=1,NFLEVG*NVA3GP
!!$      DO jj=1,ilen
!!$        ZGP(jj,jf) = ZGP(jj,jf) + zz * GPMODERR(jj,jf,jb)
!!$      ENDDO
!!$    ENDDO
!!$
!!$    CALL SC2WRG(GPUABUF,idum,jk,1,ilen,ZGP)
!!$  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('ADDMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE ADDMODERR
