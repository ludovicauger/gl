SUBROUTINE ADDMODERRAD

!     Purpose.
!     --------
!       Adjoint of adding model error forcing to model fields.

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
USE MODEL_ERROR, ONLY: SPMODERR, LERREVOL, TAUERR, &
 & SPMODER5, LCTLEVOL  
USE ESTIM_PARAM, ONLY: ESTPARAM, ESTPARA5, MERREVOL
USE SPECTRAL_FIELDS

IMPLICIT NONE

REAL(KIND=JPRB) :: zt,zz,z5
INTEGER(KIND=JPIM) :: jf,ilen,jm,im,js1,js2,js,jl
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDMODERRAD',0,ZHOOK_HANDLE)
IF (LERREVOL) THEN
  zt=MAX(NSTEP*TSTEP,0.0_JPRB)
  IF (LCTLEVOL) THEN
    z5=(ESTPARA5(MERREVOL)+1.0_JPRB) / TAUERR
    zz=0.0_JPRB
  ELSE
    z5=1.0_JPRB/TAUERR
  ENDIF
  z5=EXP(-zt*z5)
ELSE
  z5=1.0_JPRB
ENDIF

DO jf=1,SPMODERR%ns3d
  DO jm=1,SPMODERR%NUMP
    im=MYMS(jm)
    js1=NASM0(im)
    js2=SPMODERR%NASM0(im)
    ilen=2*(SPMODERR%NSMAX-im+1)
    DO js=0,ilen-1
      DO jl=1,SPMODERR%NFLEVL
        SPMODERR%sp3d(jl,js2+js,jf) = SPMODERR%sp3d(jl,js2+js,jf) &
         & + z5 * SPA3(jl,js1+js,jf)  
        IF (LCTLEVOL) THEN
          zz = zz + SPMODER5%sp3d(jl,js2+js,jf) * SPA3(jl,js1+js,jf)
        ENDIF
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
      SPMODERR%sp2d(js2+js,jf) = SPMODERR%sp2d(js2+js,jf) + z5*SPA2(js1+js,jf)
      IF (LCTLEVOL) THEN
        zz = zz + SPMODER5%sp2d(js2+js,jf) * SPA2(js1+js,jf)
      ENDIF
    ENDDO
  ENDDO
ENDDO

IF (NVA3GP>0) THEN
  CALL ABOR1('ADDMODERRAD: THIS HAS TO BE CHANGED/GFL')
!!$  idum=-999
!!$
!!$  DO jb=1,NGPBLKS
!!$    jk=(jb-1)*NPROMA+1
!!$    ilen=MIN(NPROMA,NGPTOT-jk+1)
!!$    CALL SC2RDG(GPUABUF,idum,jk,1,ilen,ZGP)
!!$
!!$    DO jf=1,NFLEVG*NVA3GP
!!$      DO jj=1,ilen
!!$        GPMODERR(jj,jf,jb) = GPMODERR(jj,jf,jb) + z5 * ZGP(jj,jf)
!!$        IF (LCTLEVOL) THEN
!!$          zz = zz + GPMODER5(jj,jf,jb) * ZGP(jj,jf)
!!$        ENDIF
!!$      ENDDO
!!$    ENDDO
!!$
!!$    CALL SC2WRG(GPUABUF,idum,jk,1,ilen,ZGP)
!!$  ENDDO
ENDIF

IF (LCTLEVOL) THEN
  zz=-zt*z5*zz
  ESTPARAM(MERREVOL) = ESTPARAM(MERREVOL) + zz / TAUERR
ENDIF

IF (LHOOK) CALL DR_HOOK('ADDMODERRAD',1,ZHOOK_HANDLE)
END SUBROUTINE ADDMODERRAD
