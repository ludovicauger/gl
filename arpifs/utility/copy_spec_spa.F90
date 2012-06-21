SUBROUTINE copy_spec_spa(ks3d,ks2d,spec,PSP3D,PSP2D)

!     Purpose.
!     --------
!       Copy SPECTRAL_FIELD type into SPA3/SPA2-like arrays.
!       Fields are truncated or padded with zeroes if resolution
!       is different.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 14-05-02
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM, ONLY: NSMAX, NUMP, NFLEVL, NSPEC2
USE YOMLAP, ONLY: NASM0, MYMS
USE YOMMP , ONLY: NBSETSP, MYSETV
USE SPECTRAL_FIELDS

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: ks3d,ks2d
TYPE (SPECTRAL_FIELD), INTENT(IN) :: spec
REAL_B,INTENT(OUT):: PSP3D(NFLEVL,NSPEC2,ks3d),PSP2D(NSPEC2,ks2d)

INTEGER_M :: jf,jm,im,len,js1,js2

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (ks3d /= spec%ns3d) CALL ABOR1('Wrong number of 3D fields')
IF (ks2d /= spec%ns2g) CALL ABOR1('Wrong number of 2D fields')

IF (NSMAX<spec%nsmax) THEN      ! Truncate
  DO jf=1,ks3d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=2*(NSMAX-im+1)-1
      js1=NASM0(im)
      js2=spec%NASM0(im)
      PSP3D(:,js1:js1+len,jf) = spec%sp3d(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  DO jf=1,ks2d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=2*(NSMAX-im+1)-1
      js1=NASM0(im)
      js2=spec%NASM0(im)
      PSP2D(js1:js1+len,jf) = spec%sp2d(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSEIF (NSMAX>spec%nsmax) THEN  ! Pad with zeros
  PSP3D(:,:,:) = _ZERO_
  DO jf=1,spec%ns3d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=2*(spec%NSMAX-im+1)-1
      js1=NASM0(im)
      js2=spec%NASM0(im)
      PSP3D(:,js1:js1+len,jf) = spec%sp3d(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  PSP2D(:,:) = _ZERO_
  DO jf=1,spec%ns2d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=2*(spec%NSMAX-im+1)-1
      js1=NASM0(im)
      js2=spec%NASM0(im)
      PSP2D(js1:js1+len,jf) = spec%sp2d(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSE                                   ! Copy
  PSP3D(:,:,:)=spec%sp3d(:,:,:)
  IF(NBSETSP == MYSETV) THEN
    PSP2D(:,:)  =spec%sp2d(:,:)
  ENDIF
ENDIF

RETURN
END SUBROUTINE copy_spec_spa
