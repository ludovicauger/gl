SUBROUTINE SAVE_MERR_TEND(kstep)

!     Purpose.
!     --------
!       Save tendencies for model error statistics
!
!     Author.
!     -------
!       Y.Tremolet
!
!     Modifications.
!     --------------
!        Original : 01-Apr-2004
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMDYN  , ONLY: TSTEP
USE YOMDIM  , ONLY: NSMAX
USE YOMLUN  , ONLY: NULOUT
USE MODEL_ERROR, ONLY: NVE3SP, NVE3GP, NVE2SP, NVE2GP, NVE3D, NVE2D, &
                     & NGRBMERRCV, NGRBMERRSP, NGRBMERRGP
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: kstep

TYPE(SPECTRAL_FIELD) , SAVE :: YLSP0
TYPE(GRIDPOINT_FIELD), SAVE :: YLGP0

TYPE(SPECTRAL_FIELD) :: YLSP1, YLSPDX
TYPE(GRIDPOINT_FIELD):: YLGP1
INTEGER(KIND=JPIM) :: istep,ifreq,ifrst,jf,js,jl,jb,jp
CHARACTER(LEN=12) :: clfile
REAL(KIND=JPRB) :: zz,zt
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "state2spgp.intfb.h"
#include "spgp2spec.intfb.h"
#include "write_spec_grib.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVE_MERR_TEND',0,ZHOOK_HANDLE)

! Output every 6 hours
zt=6.0_JPRB*3600.0_JPRB/TSTEP   ! number of steps in 6 hours
ifreq=NINT(zt)
IF (ifreq<2) CALL ABOR1('SAVE_MERR_TEND: at least 2 steps between outputs')

! First output after 12 hours
zt=12.0_JPRB*3600.0_JPRB/TSTEP  ! number of steps in 12 hours
ifrst=NINT(zt)

istep=MOD(kstep,ifreq)
IF (kstep<ifrst) istep=-1

IF (kstep<=1) WRITE(NULOUT,*)'SAVE_MERR_TEND: ifreq=',ifreq,' ifrst=',ifrst

SELECT CASE (istep)
CASE(0)
  write(NULOUT,*)'SAVE_MERR_TEND 0: kstep,istep=',kstep,istep
  CALL ALLOCATE_SPEC(YLSP0,NSMAX,0,NVE3SP,NVE2SP,0,NGRBMERRSP)
  CALL ALLOCATE_GRID(YLGP0,NVE3GP,NVE2GP,NGRBMERRGP)

  CALL state2spgp(YLSP0,YLGP0)
CASE(1)
  write(NULOUT,*)'SAVE_MERR_TEND 1: kstep,istep=',kstep,istep
  CALL ALLOCATE_SPEC(YLSPDX,NSMAX,0,NVE3D,NVE2D,0,NGRBMERRCV)
  CALL ALLOCATE_SPEC(YLSP1,NSMAX,0,NVE3SP,NVE2SP,0,NGRBMERRSP)
  CALL ALLOCATE_GRID(YLGP1,NVE3GP,NVE2GP,NGRBMERRGP)

  CALL state2spgp(YLSP1,YLGP1)

  zz=3600.0_JPRB/TSTEP
  DO jf=1,YLSP1%NS2D
  DO js=1,YLSP1%NSPEC2
    YLSP1%SP2D(js,jf)=zz*(YLSP1%SP2D(js,jf)-YLSP0%SP2D(js,jf))
  ENDDO
  ENDDO
  DO jf=1,YLSP1%NS3D
  DO js=1,YLSP1%NSPEC2
  DO jl=1,YLSP1%NFLEVL
    YLSP1%SP3D(jl,js,jf)=zz*(YLSP1%SP3D(jl,js,jf)-YLSP0%SP3D(jl,js,jf))
  ENDDO
  ENDDO
  ENDDO
  DO jf=1,YLGP1%NG3D
  DO jb=1,YLGP1%NGPBLKS
  DO jl=1,YLGP1%NFLEVG
  DO jp=1,YLGP1%NPROMA
    YLGP1%GP3D(jp,jl,jf,jb)=zz*(YLGP1%GP3D(jp,jl,jf,jb)-YLGP0%GP3D(jp,jl,jf,jb))
  ENDDO
  ENDDO
  ENDDO
  ENDDO
  DO jf=1,YLGP1%NG2D
  DO jb=1,YLGP1%NGPBLKS
  DO jp=1,YLGP1%NPROMA
    YLGP1%GP2D(jp,jf,jb)=zz*(YLGP1%GP2D(jp,jf,jb)-YLGP0%GP2D(jp,jf,jb))
  ENDDO
  ENDDO
  ENDDO

  CALL SPGP2SPEC(YLSP1,YLGP1,YLSPDX)

  clfile(1:12)='merrtendYYYh'
  WRITE(clfile(9:11),'(I3.3)')NINT((kstep-1)*TSTEP/3600.)
  write(NULOUT,*)'SAVE_MERR_TEND: writing to ',clfile
  CALL WRITE_SPEC_GRIB(clfile,YLSPDX)

  write(NULOUT,*)'SAVE_MERR_TEND: zz=',zz
  CALL SPECTRAL_NORM_LEVS(YLSPDX,'MERR_TEND')

  CALL DEALLOCATE_SPEC(YLSPDX)
  CALL DEALLOCATE_SPEC(YLSP0)
  CALL DEALLOCATE_SPEC(YLSP1)
  CALL DEALLOCATE_GRID(YLGP0)
  CALL DEALLOCATE_GRID(YLGP1)
CASE DEFAULT
END SELECT

IF (LHOOK) CALL DR_HOOK('SAVE_MERR_TEND',1,ZHOOK_HANDLE)
END SUBROUTINE SAVE_MERR_TEND
