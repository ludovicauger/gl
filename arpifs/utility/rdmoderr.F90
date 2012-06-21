SUBROUTINE RDMODERR

!   Purpose.
!   --------
!     Read model error control variable in GRIB format.

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   03-01-16
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0, ONLY: LOBSC1
USE YOMLUN, ONLY: NULOUT
USE YOMVAR, ONLY: NUPTRA
USE YOMDYN, ONLY: TSTEP
USE YOMGRB, ONLY: NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP
USE YOMDIM, ONLY: NSMAX, NFLEVG, NFLEVL, NSPEC2, NPROMA, NUMP
USE YOMMP , ONLY: NBSETLEV
USE YOMLAP, ONLY: NASM0, MYMS
USE YOMCVA, ONLY: NVA3SP, NVA3GP, NVA3D, NVA2D
USE YEMCVA, ONLY: NVA1D
USE MODEL_ERROR, ONLY: NSERR, SPMODERR, GPMODERR
USE SPECTRAL_FIELDS

IMPLICIT NONE
CHARACTER(LEN=10) :: CL_CFILE
TYPE(spectral_field) :: YL_ZSPEC
INTEGER(KIND=JPIM) :: igrb3(5), igrb2(1), ivsetsc(NFLEVG*NVA3GP)
INTEGER(KIND=JPIM) :: jf,jm,im,js1,js2,js,jn,jir,jl,il,jj
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:)
REAL(KIND=JPRB) :: zz, zh
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "inv_trans.h"
END INTERFACE

#include "abor1.intfb.h"
#include "read_spec_grib.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDMODERR',0,ZHOOK_HANDLE)
igrb3(1)=NGRBVO
igrb3(2)=NGRBD
igrb3(3)=NGRBT
igrb3(4)=NGRBQ
igrb3(5)=NGRBO3
igrb2(1)=NGRBLNSP
CALL ALLOCATE_SPEC(YL_ZSPEC,NSERR,NSERR,NVA3D,NVA2D,NVA1D,igrb3,igrb2)

IF (LOBSC1) THEN
  IF (NUPTRA<1) CALL ABOR1('RDMODERR called with NUPTRA<1')
  CL_CFILE(1:10)='spmoderr00'
  WRITE(CL_CFILE(9:10),'(I2.2)')NUPTRA-1
ELSE
  CL_CFILE(1:10)='spmoderror'
ENDIF

write(nulout,*)'Reading model error from file ',CL_CFILE
CALL READ_SPEC_GRIB(CL_CFILE,YL_ZSPEC)

zz=SPECTRAL_NORM(YL_ZSPEC)
write(nulout,*)'RDMODERR, norm ZPSEC=',zz

zh = TSTEP/3600.0
SPMODERR%sp2d(:,:)=zh*YL_ZSPEC%sp2d(:,:)
DO jf=1,NVA3SP
  SPMODERR%sp3d(:,:,jf)=zh*YL_ZSPEC%sp3d(:,:,jf)
ENDDO

zz=SPECTRAL_NORM(SPMODERR)
write(nulout,*)'RDMODERR, norm SPMODERR=',zz

IF (NVA3GP>0) THEN
  ALLOCATE(ZSP(NFLEVL*NVA3GP,NSPEC2))

  DO jm=1,NUMP
    im=MYMS(jm)
    js1=NASM0(im)-1
    js2=YL_ZSPEC%NASM0(im)-1
    js=0
    DO jn=im,NSERR
      DO jir=0,1
        js=js+1
        il=0
        DO jf=1,NVA3GP
          DO jl=1,NFLEVL
            il=il+1
            ZSP(il,js1+js) = zh*YL_ZSPEC%sp3d(jl,js2+js,3+jf)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    DO jn=NSERR+1,NSMAX
      DO jir=0,1
        js=js+1
        il=0
        DO jf=1,NVA3GP
          DO jl=1,NFLEVL
            il=il+1
            ZSP(il,js1+js) = 0.0_JPRB
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDDO

  DO jf=1,NVA3GP
    jj=(jf-1)*NFLEVG
    DO jl=1,NFLEVG
      IVSETSC(jj+jl)=NBSETLEV(jl)
    ENDDO
  ENDDO

  CALL INV_TRANS(PSPSCALAR=ZSP, PGP=GPMODERR, KPROMA=NPROMA, KVSETSC=IVSETSC)

  DEALLOCATE(ZSP)
ENDIF

CALL DEALLOCATE_SPEC(YL_ZSPEC)

IF (LHOOK) CALL DR_HOOK('RDMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE RDMODERR
