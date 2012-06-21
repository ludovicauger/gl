SUBROUTINE copy_spa_spec(ks3d,ks2d,PSP3D,PSP2D,spec)

!     Purpose.
!     --------
!       Copy SPA3/SPA2-like arrays into SPECTRAL_FIELD type.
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
REAL_B,INTENT(IN):: PSP3D(NFLEVL,NSPEC2,ks3d),PSP2D(NSPEC2,ks2d)
TYPE (SPECTRAL_FIELD), INTENT(INOUT) :: spec

INTEGER_M :: jf,jm,im,len,js1,js2

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (ks3d /= spec%ns3d) CALL ABOR1('Wrong number of 3D fields')
IF (ks2d /= spec%ns2g) CALL ABOR1('Wrong number of 2D fields')

IF (spec%nsmax<NSMAX) THEN      ! Truncate
  DO jf=1,spec%ns3d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=2*(spec%NSMAX-im+1)-1
      js1=spec%NASM0(im)
      js2=NASM0(im)
      spec%sp3d(:,js1:js1+len,jf) = PSP3D(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  DO jf=1,spec%ns2d
    DO jm=1,spec%NUMP
      im=MYMS(jm)
      len=2*(spec%NSMAX-im+1)-1
      js1=spec%NASM0(im)
      js2=NASM0(im)
      spec%sp2d(js1:js1+len,jf) = PSP2D(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSEIF (spec%nsmax>NSMAX) THEN  ! Pad with zeros
  spec%sp3d(:,:,:) = _ZERO_
  DO jf=1,spec%ns3d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=2*(NSMAX-im+1)-1
      js1=spec%NASM0(im)
      js2=NASM0(im)
      spec%sp3d(:,js1:js1+len,jf) = PSP3D(:,js2:js2+len,jf)
    ENDDO
  ENDDO
  spec%sp2d(:,:) = _ZERO_
  DO jf=1,spec%ns2d
    DO jm=1,NUMP
      im=MYMS(jm)
      len=2*(NSMAX-im+1)-1
      js1=spec%NASM0(im)
      js2=NASM0(im)
      spec%sp2d(js1:js1+len,jf) = PSP2D(js2:js2+len,jf)
    ENDDO
  ENDDO
ELSE                                   ! Copy
  spec%sp3d(:,:,:)=PSP3D(:,:,:)
  IF(NBSETSP == MYSETV) THEN
    spec%sp2d(:,:)  =PSP2D(:,:)
  ENDIF
ENDIF

RETURN
END SUBROUTINE copy_spa_spec
