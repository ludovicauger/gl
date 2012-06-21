SUBROUTINE RDMODERR

!   Purpose.
!   --------
!     Read model error control variable in GRIB format.
!
!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   --------------
!     Original   03-01-16
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0, ONLY: LOBSC1
USE YOMLUN, ONLY: NULOUT, NULERR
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
CHARACTER(LEN=10) :: cfile
TYPE(spectral_field) :: ZSPEC
INTEGER_M :: igrb3(5), igrb2(1), ivsetsc(NFLEVG*NVA3GP)
INTEGER_M :: jf,jm,im,js1,js2,js,jn,jir,jl,il,jj
REAL_B, ALLOCATABLE :: ZSP(:,:)
REAL_B :: zz, zh

INTERFACE
#include "inv_trans.h"
END INTERFACE

! ------------------------------------------------------------------

igrb3(1)=NGRBVO
igrb3(2)=NGRBD
igrb3(3)=NGRBT
igrb3(4)=NGRBQ
igrb3(5)=NGRBO3
igrb2(1)=NGRBLNSP
CALL ALLOCATE_SPEC(ZSPEC,NSERR,NSERR,NVA3D,NVA2D,NVA1D,igrb3,igrb2)

IF (LOBSC1) THEN
  IF (NUPTRA<1) CALL ABOR1('RDMODERR called with NUPTRA<1')
  cfile(1:10)='spmoderr00'
  WRITE(cfile(9:10),'(I2.2)')NUPTRA-1
ELSE
  cfile(1:10)='spmoderror'
ENDIF

write(nulout,*)'Reading model error from file ',cfile
CALL READ_SPEC_GRIB(cfile,ZSPEC)

zz=SPECTRAL_NORM(ZSPEC)
write(nulout,*)'RDMODERR, norm ZPSEC=',zz

zh = TSTEP/3600.0
SPMODERR%sp2d(:,:)=zh*ZSPEC%sp2d(:,:)
DO jf=1,NVA3SP
  SPMODERR%sp3d(:,:,jf)=zh*ZSPEC%sp3d(:,:,jf)
ENDDO

zz=SPECTRAL_NORM(SPMODERR)
write(nulout,*)'RDMODERR, norm SPMODERR=',zz

IF (NVA3GP>0) THEN
  ALLOCATE(ZSP(NFLEVL*NVA3GP,NSPEC2))

  DO jm=1,NUMP
    im=MYMS(jm)
    js1=NASM0(im)-1
    js2=ZSPEC%NASM0(im)-1
    js=0
    DO jn=im,NSERR
      DO jir=0,1
        js=js+1
        il=0
        DO jf=1,NVA3GP
          DO jl=1,NFLEVL
            il=il+1
            ZSP(il,js1+js) = zh*ZSPEC%sp3d(jl,js2+js,3+jf)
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
            ZSP(il,js1+js) = _ZERO_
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

CALL DEALLOCATE_SPEC(ZSPEC)

RETURN
END SUBROUTINE RDMODERR
