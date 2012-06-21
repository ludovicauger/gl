SUBROUTINE READ_SPEC_GRIB(cdfile,YD_SPEC)

!     Purpose.
!     --------
!       Read spectral fields from grib file and distribute them.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 13-02-03
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM, ONLY : NFLEVLMX, NSPEC2MX
USE YOMCT0, ONLY : NPROC
USE YOMLAP, ONLY : MYMS
USE YOMMP , ONLY : NPRCIDS, MYPROC, MYLEVS
USE YOMTAG, ONLY : MTAGDISTSP
USE YOMLUN, ONLY : NULOUT, NULERR
USE YOMMSC, ONLY : NINTLEN
USE MPL_MODULE
USE GRIB_HEADER_DEF
USE SPECTRAL_FIELDS

IMPLICIT NONE

CHARACTER(LEN=*)  ,INTENT(IN)    :: CDFILE 
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YD_SPEC 
TYPE(GRIB_HEADER) :: YL_GRIBH
REAL(KIND=JPRB),ALLOCATABLE :: zspecg(:,:)

REAL(KIND=JPRB) :: zbuf(NFLEVLMX*NSPEC2MX)
INTEGER(KIND=JPIM) :: ISPINDX(NSPEC2MX)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
INTEGER(KIND=JPIM) :: ii,im,itag,isend,ioproc,ilen,ilenr, &
 & ja,jb,islev,isp,iunit,iword,ibyte,ierr, &
 & il,jsg,IA,IB,jf,jm,js,jn,jir,jl,jproc  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "pe2set.intfb.h"

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('READ_SPEC_GRIB',0,ZHOOK_HANDLE)
WRITE(nulout,*)'READ_SPEC_GRIB: reading file ',cdfile

ioproc=1
IF (myproc==ioproc) THEN
  ALLOCATE(igrib(YD_SPEC%nspec2g))
  CALL allocate_grib_header(YL_GRIBH)
  CALL PBOPEN(iunit,cdfile,'r',ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBOPEN returned error code ',ierr
    CALL ABOR1 ('READ_SPEC_GRIB: error in PBOPEN')
  ENDIF
ENDIF

! ------------------------------------------------------------------
! Do 2D arrays first
! ------------------------------------------------------------------

itag=MTAGDISTSP+YD_SPEC%ns3d+1

IF (myproc==ioproc) THEN
  ALLOCATE(zspecg(YD_SPEC%nspec2g,YD_SPEC%ns2g))

! Read global array
! -----------------
  DO jf=1,YD_SPEC%ns2g
    ibyte=NINTLEN*YD_SPEC%nspec2g
    CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
    IF (ierr < 0) THEN
      write(nulerr,*)'READ_SPEC_GRIB: PBGRIB 2D returned error code ',ierr
      WRITE(nulerr,*)'READ_SPEC_GRIB: file,jf=',cdfile,jf
      CALL ABOR1 ('READ_SPEC_GRIB: error in PBWRITE')
    ENDIF

    ilen = ilen/NINTLEN
    CALL GRIBEX(YL_GRIBH%nsec0,YL_GRIBH%nsec1,YL_GRIBH%nsec2sp, &
     & YL_GRIBH%rsec2,YL_GRIBH%nsec3,YL_GRIBH%rsec3, &
     & YL_GRIBH%nsec4sp,zspecg(:,jf), &
     & YD_SPEC%nspec2g,igrib,ilen,iword,'D',ierr)  
    IF (ierr /= 0) THEN
      write(nulerr,*) 'READ_SPEC_GRIB: GRIBEX 2D returned error code ',ierr
      CALL ABOR1 ('READ_SPEC_GRIB: error in GRIBEX')
    ENDIF
  ENDDO

! Pack and send data
! ------------------
  DO jproc=1,NPROC-1
    isend=MOD(myproc+jproc,NPROC)
    IF (isend==0) isend=NPROC

    CALL PE2SET(isend,IA,IB,ja,jb)
    isp=0
    DO jm=1,YD_SPEC%numpp(ja)
      im=YD_SPEC%ms_proc(jm,ja)
      ilen=2*(YD_SPEC%nsmax-im+1)
      DO jn=0,ilen-1
        isp=isp+1
        ISPINDX(isp)=YD_SPEC%nasm0g(im)+jn
      ENDDO
    ENDDO

    ii=0
    DO jf=1,YD_SPEC%ns2l(jb)
      DO js=1,isp
        ii=ii+1
        zbuf(ii)=zspecg(ISPINDX(js),jf)
      ENDDO
    ENDDO

    CALL MPL_SEND(zbuf(1:ii),KDEST=NPRCIDS(isend),KTAG=itag, &
     & CDSTRING='READ_SPEC_GRIB:')  
  ENDDO

! Store local spectral arrays in global version
! ---------------------------------------------
  DO jf=1,YD_SPEC%ns2d
    DO jm=1,YD_SPEC%nump
      im=MYMS(jm)
      DO jir=0,1
        DO jn=im,YD_SPEC%nsmax
          jsg=YD_SPEC%nasm0g(im)+(jn-im)*2+jir
          js =YD_SPEC%nasm0 (im)+(jn-im)*2+jir
          YD_SPEC%sp2d(js,jf)=zspecg(jsg,jf)
        ENDDO
      ENDDO
    ENDDO
  ENDDO

  DEALLOCATE(zspecg)
  ALLOCATE(zspecg(YD_SPEC%nspec2g,YD_SPEC%nflevg))

ELSE

! Receive and store local data
! ----------------------------
  CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(ioproc),KTAG=itag, &
   & KOUNT=ilenr,CDSTRING='READ_SPEC_GRIB:')  

  ii=0
  DO jf=1,YD_SPEC%ns2d
    DO jm=1,YD_SPEC%nump
      im=MYMS(jm)
      ilen=2*(YD_SPEC%nsmax-im+1)
      DO jn=0,ilen-1
        ii=ii+1
        js=YD_SPEC%nasm0(im)+jn
        YD_SPEC%sp2d(js,jf)=zbuf(ii)
      ENDDO
    ENDDO
  ENDDO
  IF (ii/=ilenr) CALL ABOR1('READ_SPEC_GRIB: wrong message length 2D')

ENDIF

! ------------------------------------------------------------------
! Then do 3D arrays...
! ------------------------------------------------------------------

DO jf=1,YD_SPEC%ns3d
  itag=MTAGDISTSP+jf

  IF (myproc==ioproc) THEN

!   Read global array
!   -----------------
    DO jl=1,YD_SPEC%nflevg
      ibyte=NINTLEN*YD_SPEC%nspec2g
      CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
      IF (ierr < 0) THEN
        write(nulerr,*) 'READ_SPEC_GRIB: PBGRIB returned error code ',ierr
        CALL ABOR1 ('READ_SPEC_GRIB: error in PBGRIB')
      ENDIF

      ilen = ilen/NINTLEN
      CALL GRIBEX(YL_GRIBH%nsec0,YL_GRIBH%nsec1,YL_GRIBH%nsec2sp, &
       & YL_GRIBH%rsec2,YL_GRIBH%nsec3,YL_GRIBH%rsec3, &
       & YL_GRIBH%nsec4sp,zspecg(:,jl), &
       & YD_SPEC%nspec2g,igrib,ilen,iword,'D',ierr)  
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_SPEC_GRIB: GRIBEX returned error code ',ierr
        CALL ABOR1 ('READ_SPEC_GRIB: error in GRIBEX')
      ENDIF
    ENDDO

!   Pack and send data
!   ------------------
    DO jproc=1,NPROC-1
      isend=MOD(myproc+jproc,NPROC)
      if (isend==0) isend=NPROC

      CALL PE2SET(isend,IA,IB,ja,jb)
      islev=YD_SPEC%numll(jb)
      isp=0
      DO jm=1,YD_SPEC%numpp(ja)
        im=YD_SPEC%ms_proc(jm,ja)
        ilen=2*(YD_SPEC%nsmax-im+1)
        DO jn=0,ilen-1
          isp=isp+1
          ISPINDX(isp)=YD_SPEC%nasm0g(im)+jn
        ENDDO
      ENDDO

      ii=0
      DO js=1,isp
        DO JL=1,islev
          IL=YD_SPEC%nptrll(jb)-1+JL
          ii=ii+1
          zbuf(ii)=zspecg(ISPINDX(js),il)
        ENDDO
      ENDDO

      CALL MPL_SEND(zbuf(1:ii),KDEST=NPRCIDS(isend),KTAG=itag, &
       & CDSTRING='READ_SPEC_GRIB:')  
    ENDDO

!   Store local spectral array in global version
!   --------------------------------------------
    DO jl=1,YD_SPEC%nflevl
      il=MYLEVS(jl)
      DO jm=1,YD_SPEC%nump
        im=MYMS(jm)
        ilen=2*(YD_SPEC%nsmax-im+1)
        DO jn=0,ilen-1
          jsg=YD_SPEC%nasm0g(im)+jn
          js =YD_SPEC%nasm0 (im)+jn
          YD_SPEC%sp3d(jl,js,jf)=zspecg(jsg,il)
        ENDDO
      ENDDO
    ENDDO

  ELSE

!   Receive and store local data
!   ----------------------------
    CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(ioproc),KTAG=itag, &
     & KOUNT=ilenr,CDSTRING='READ_SPEC_GRIB:')  

    ii=0
    DO jm=1,YD_SPEC%nump
      im=MYMS(jm)
      ilen=2*(YD_SPEC%nsmax-im+1)
      DO jn=0,ilen-1
        js=YD_SPEC%nasm0(im)+jn
        DO jl=1,YD_SPEC%nflevl
          ii=ii+1
          YD_SPEC%sp3d(jl,js,jf)=zbuf(ii)
        ENDDO
      ENDDO
    ENDDO
    IF (ii/=ilenr) CALL ABOR1('READ_SPEC_GRIB: wrong message length 3D')

  ENDIF

! Because there isn't enough memory for communication buffers...
  CALL MPL_BARRIER(CDSTRING='READ_SPEC_GRIB:')
ENDDO

! Release memory
! --------------
IF (myproc==ioproc) THEN
  DEALLOCATE(zspecg)

! Close file
! ----------
  DEALLOCATE(igrib)
  CALL PBCLOSE(iunit,ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*) 'READ_SPEC_GRIB: PBCLOSE returned error code ',ierr
    CALL ABOR1 ('READ_SPEC_GRIB: error in PBCLOSE')
  ENDIF
  CALL deallocate_grib_header(YL_GRIBH)
ENDIF

CALL MPL_BARRIER(CDSTRING='READ_SPEC_GRIB:')

IF (LHOOK) CALL DR_HOOK('READ_SPEC_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SPEC_GRIB
