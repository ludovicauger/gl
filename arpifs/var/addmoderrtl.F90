SUBROUTINE ADDMODERRTL

!     Purpose.
!     --------
!       TL of adding model error forcing to model fields.
!
!     Author.
!     -------
!       Y.Tremolet
!
!     Modifications.
!     --------------
!        Original : 2003-01-22
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCVA  , ONLY: NVA3GP
USE YOMSP   , ONLY: SPA3, SPA2
USE YOMLAP, ONLY: NASM0, MYMS
USE YOMDIM  , ONLY: NPROMA, NFLEVG, NGPBLKS
USE YOMGEM  , ONLY: NGPTOT
USE YOMCT3  , ONLY: NSTEP
USE YOMDYN  , ONLY: TSTEP
USE MODEL_ERROR, ONLY: SPMODERR, GPMODERR, LERREVOL, TAUERR, &
                     & SPMODER5, GPMODER5, LCTLEVOL
USE ESTIM_PARAM, ONLY: ESTPARAM, ESTPARA5, MERREVOL
USE SPECTRAL_FIELDS

IMPLICIT NONE

REAL_B :: zt,zz,z5
INTEGER_M :: jb,jk,jf,jj,ilen,idum,jm,im,js1,js2,js,jl

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

IF (LERREVOL) THEN
  zt=MAX(NSTEP*TSTEP,_ZERO_)
  IF (LCTLEVOL) THEN
    z5=(ESTPARA5(MERREVOL)+_ONE_) / TAUERR
  ELSE
    z5=_ONE_/TAUERR
  ENDIF
  z5=EXP(-zt*z5)
  IF (LCTLEVOL) THEN
    zz=ESTPARAM(MERREVOL) / TAUERR
    zz=-zt*z5*zz
  ENDIF
ELSE
  z5=_ONE_
ENDIF

DO jf=1,SPMODERR%ns3d
  DO jm=1,SPMODERR%NUMP
    im=MYMS(jm)
    js1=NASM0(im)
    js2=SPMODERR%NASM0(im)
    ilen=2*(SPMODERR%NSMAX-im+1)
    DO js=0,ilen-1
      DO jl=1,SPMODERR%NFLEVL
        SPA3(jl,js1+js,jf)=SPA3(jl,js1+js,jf)+z5*SPMODERR%sp3d(jl,js2+js,jf) 
        IF (LCTLEVOL) THEN
          SPA3(jl,js1+js,jf)=SPA3(jl,js1+js,jf)+zz*SPMODER5%sp3d(jl,js2+js,jf)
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
      SPA2(js1+js,jf)=SPA2(js1+js,jf)+z5*SPMODERR%sp2d(js2+js,jf)
      IF (LCTLEVOL) THEN
        SPA2(js1+js,jf)=SPA2(js1+js,jf)+zz*SPMODER5%sp2d(js2+js,jf)
      ENDIF
    ENDDO
  ENDDO
ENDDO


IF (NVA3GP>0) THEN
  CALL ABOR1('ADDMODERRTL: THIS HAS TO BE CHANGED/GFL')
!!$  idum=-999
!!$
!!$  DO jb=1,NGPBLKS
!!$    jk=(jb-1)*NPROMA+1
!!$    ilen=MIN(NPROMA,NGPTOT-jk+1)
!!$    CALL SC2RDG(GPUABUF,idum,jk,1,ilen,ZGP)
!!$
!!$    DO jf=1,NFLEVG*NVA3GP
!!$      DO jj=1,ilen
!!$        ZGP(jj,jf) = ZGP(jj,jf) + z5 * GPMODERR(jj,jf,jb)
!!$        IF (LCTLEVOL) THEN
!!$          ZGP(jj,jf) = ZGP(jj,jf) + zz * GPMODER5(jj,jf,jb)
!!$        ENDIF
!!$      ENDDO
!!$    ENDDO
!!$
!!$    CALL SC2WRG(GPUABUF,idum,jk,1,ilen,ZGP)
!!$  ENDDO
ENDIF

RETURN
END SUBROUTINE ADDMODERRTL
