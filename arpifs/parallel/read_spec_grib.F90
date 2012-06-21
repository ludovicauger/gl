SUBROUTINE READ_SPEC_GRIB(cdfile,YDSPEC)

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
!        Y.Tremolet    08-Jul-2004 Truncate/pad fields if resolution differ
! ------------------------------------------------------------------

USE PARKIND1,ONLY: JPIM, JPRB
USE YOMHOOK ,ONLY: LHOOK, DR_HOOK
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

CHARACTER(LEN=*) ,INTENT(IN) :: CDFILE 
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSPEC 

TYPE(GRIB_HEADER) :: YLGRIBH
REAL(KIND=JPRB),ALLOCATABLE :: zspecg(:,:)
REAL(KIND=JPRB) :: zbuf(NFLEVLMX*NSPEC2MX)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:), iasm0g(:)
INTEGER(KIND=JPIM) :: ii,im,itag,isend,ioproc,ilen,ilenr, &
 & ismax,ispec2g,ismin,ja,jb,iunit,isize,iword,ibyte,ierr, &
 & il,IA,IB,jf,jm,jn,jl,jproc,ibuf(2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "pe2set.intfb.h"

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('READ_SPEC_GRIB',0,ZHOOK_HANDLE)
WRITE(nulout,*)'READ_SPEC_GRIB: reading file ',cdfile

ioproc=1
IF (myproc==ioproc) THEN
  CALL SPRESOL_GRIB(cdfile,ismax)
  ispec2g=(ismax+1)*(ismax+2)
  ALLOCATE(iasm0g(0:ismax))
  iasm0g(0)=1
  DO jm=0,ismax-1
    iasm0g(jm+1)=iasm0g(jm)+2*(ismax-jm+1)
  ENDDO

  isize=ispec2g+500
  ALLOCATE(igrib(isize))

  CALL allocate_grib_header(YLGRIBH)
  CALL PBOPEN(iunit,cdfile,'r',ierr)
  IF (ierr/=0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBOPEN returned error code ',ierr
    CALL ABOR1('READ_SPEC_GRIB: error in PBOPEN')
  ENDIF

  ibuf(1)=ismax
  ibuf(2)=ispec2g
ENDIF

CALL MPL_BROADCAST(IBUF,MTAGDISTSP,KROOT=ioproc,CDSTRING='READ_SPEC_GRIB')
ismax=ibuf(1)
ispec2g=(ismax+1)*(ismax+2)
IF (ibuf(2)/=ispec2g) CALL ABOR1('READ_SPEC_GRIB: error in BROADCAST')
ismin=MIN(ismax,YDSPEC%nsmax)

IF (YDSPEC%nsmax/=ismax) THEN
  write(nulout,*)'READ_SPEC_GRIB: Input data resolution=',ismax
  write(nulout,*)'READ_SPEC_GRIB: Required resolution=',YDSPEC%nsmax
  IF (YDSPEC%nsmax<ismax) write(nulout,*)'READ_SPEC_GRIB: Truncating input data'
  IF (YDSPEC%nsmax>ismax) THEN
    write(nulout,*)'READ_SPEC_GRIB: Padding data with zeroes'
    YDSPEC=0.0_JPRB
  ENDIF
ENDIF

! ------------------------------------------------------------------
! Do 2D arrays first
! ------------------------------------------------------------------

itag=MTAGDISTSP+YDSPEC%ns3d+1

IF (myproc==ioproc) THEN
  ALLOCATE(zspecg(ispec2g,YDSPEC%ns2g))

! Read global array
! -----------------
  DO jf=1,YDSPEC%ns2g
    ibyte=NINTLEN*isize
    CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
    IF (ierr<0) THEN
      write(nulerr,*)'READ_SPEC_GRIB: PBGRIB 2D returned error code ',ierr
      WRITE(nulerr,*)'READ_SPEC_GRIB: file,jf=',cdfile,jf
      CALL ABOR1('READ_SPEC_GRIB: error in PBGRIB 2D')
    ENDIF

    ilen=ilen/NINTLEN
    CALL GRIBEX(YLGRIBH%nsec0,YLGRIBH%nsec1,YLGRIBH%nsec2sp, &
     & YLGRIBH%rsec2,YLGRIBH%nsec3,YLGRIBH%rsec3, &
     & YLGRIBH%nsec4sp,zspecg(:,jf), &
     & ispec2g,igrib,ilen,iword,'D',ierr)  
    IF (ierr/=0) THEN
      write(nulerr,*)'READ_SPEC_GRIB: GRIBEX 2D returned error code ',ierr
      CALL ABOR1('READ_SPEC_GRIB: error in GRIBEX 2D')
    ENDIF
  ENDDO

! Pack and send data
! ------------------
  DO jproc=1,NPROC-1
    isend=MOD(myproc+jproc,NPROC)
    IF (isend==0) isend=NPROC

    CALL PE2SET(isend,IA,IB,ja,jb)

    IF (YDSPEC%ns2l(jb)>0) THEN
      ii=0
      DO jf=1,YDSPEC%ns2l(jb)
        DO jm=1,YDSPEC%numpp(ja)
          im=YDSPEC%ms_proc(jm,ja)
          IF (im<=ismax) THEN
            DO jn=0,2*(ismin-im+1)-1
              ii=ii+1
              zbuf(ii)=zspecg(iasm0g(im)+jn,jf)
            ENDDO
          ENDIF
        ENDDO
      ENDDO

      CALL MPL_SEND(zbuf(1:ii),KDEST=NPRCIDS(isend),KTAG=itag, &
       & CDSTRING='READ_SPEC_GRIB:')  
    ENDIF
  ENDDO

! Store local spectral arrays in global version
! ---------------------------------------------
  DO jf=1,YDSPEC%ns2d
    DO jm=1,YDSPEC%nump
      im=MYMS(jm)
      IF (im<=ismax) THEN
        DO jn=0,2*(ismin-im+1)-1
          YDSPEC%sp2d(YDSPEC%nasm0(im)+jn,jf)=zspecg(iasm0g(im)+jn,jf)
        ENDDO
      ENDIF
    ENDDO
  ENDDO

  DEALLOCATE(zspecg)
  ALLOCATE(zspecg(ispec2g,YDSPEC%nflevg))

ELSE

! Receive and store local data
! ----------------------------
  IF (YDSPEC%ns2d>0) THEN
    CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(ioproc),KTAG=itag, &
     & KOUNT=ilenr,CDSTRING='READ_SPEC_GRIB:')  

    ii=0
    DO jf=1,YDSPEC%ns2d
      DO jm=1,YDSPEC%nump
        im=MYMS(jm)
        IF (im<=ismax) THEN
          DO jn=0,2*(ismin-im+1)-1
            ii=ii+1
            YDSPEC%sp2d(YDSPEC%nasm0(im)+jn,jf)=zbuf(ii)
          ENDDO
        ENDIF
      ENDDO
    ENDDO
    IF (ii/=ilenr) CALL ABOR1('READ_SPEC_GRIB: wrong message length 2D')
  ENDIF
ENDIF

! ------------------------------------------------------------------
! Then do 3D arrays...
! ------------------------------------------------------------------

DO jf=1,YDSPEC%ns3d
  itag=MTAGDISTSP+jf

  IF (myproc==ioproc) THEN

!   Read global array
!   -----------------
    DO jl=1,YDSPEC%nflevg
      ibyte=NINTLEN*isize
      CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
      IF (ierr < 0) THEN
        write(nulerr,*)'READ_SPEC_GRIB: PBGRIB 3D returned error code ',ierr
        WRITE(nulerr,*)'READ_SPEC_GRIB: file,jf=',cdfile,jf
        CALL ABOR1('READ_SPEC_GRIB: error in PBGRIB 3D')
      ENDIF

      ilen = ilen/NINTLEN
      CALL GRIBEX(YLGRIBH%nsec0,YLGRIBH%nsec1,YLGRIBH%nsec2sp, &
       & YLGRIBH%rsec2,YLGRIBH%nsec3,YLGRIBH%rsec3, &
       & YLGRIBH%nsec4sp,zspecg(:,jl), &
       & ispec2g,igrib,ilen,iword,'D',ierr)  
      IF (ierr /= 0) THEN
        write(nulerr,*)'READ_SPEC_GRIB: GRIBEX 3D returned error code ',ierr
        CALL ABOR1('READ_SPEC_GRIB: error in GRIBEX 3D')
      ENDIF
    ENDDO

!   Pack and send data
!   ------------------
    DO jproc=1,NPROC-1
      isend=MOD(myproc+jproc,NPROC)
      if (isend==0) isend=NPROC

      CALL PE2SET(isend,IA,IB,ja,jb)

      ii=0
      DO jm=1,YDSPEC%numpp(ja)
        im=YDSPEC%ms_proc(jm,ja)
        IF (im<=ismax) THEN
          DO jn=0,2*(ismin-im+1)-1
            DO jl=YDSPEC%nptrll(jb),YDSPEC%nptrll(jb)+YDSPEC%numll(jb)-1
              ii=ii+1
              zbuf(ii)=zspecg(iasm0g(im)+jn,jl)
            ENDDO
          ENDDO
        ENDIF
      ENDDO

      CALL MPL_SEND(zbuf(1:ii),KDEST=NPRCIDS(isend),KTAG=itag, &
       & CDSTRING='READ_SPEC_GRIB:')  
    ENDDO

!   Store local spectral array in global version
!   --------------------------------------------
    DO jm=1,YDSPEC%nump
      im=MYMS(jm)
      IF (im<=ismax) THEN
        DO jn=0,2*(ismin-im+1)-1
          DO jl=1,YDSPEC%nflevl
            il=MYLEVS(jl)
            YDSPEC%sp3d(jl,YDSPEC%nasm0(im)+jn,jf)=zspecg(iasm0g(im)+jn,il)
          ENDDO
        ENDDO
      ENDIF
    ENDDO

  ELSE

!   Receive and store local data
!   ----------------------------
    CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(ioproc),KTAG=itag, &
     & KOUNT=ilenr,CDSTRING='READ_SPEC_GRIB:')  

    ii=0
    DO jm=1,YDSPEC%nump
      im=MYMS(jm)
      IF (im<=ismax) THEN
        DO jn=0,2*(ismin-im+1)-1
          DO jl=1,YDSPEC%nflevl
            ii=ii+1
            YDSPEC%sp3d(jl,YDSPEC%nasm0(im)+jn,jf)=zbuf(ii)
          ENDDO
        ENDDO
      ENDIF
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
  DEALLOCATE(iasm0g)
  CALL PBCLOSE(iunit,ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBCLOSE returned error code ',ierr
    CALL ABOR1('READ_SPEC_GRIB: error in PBCLOSE')
  ENDIF
  CALL deallocate_grib_header(YLGRIBH)
ENDIF

CALL MPL_BARRIER(CDSTRING='READ_SPEC_GRIB:')

IF (LHOOK) CALL DR_HOOK('READ_SPEC_GRIB',1,ZHOOK_HANDLE)
! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------
SUBROUTINE SPRESOL_GRIB(cdfile,ksmax)
CHARACTER(LEN=*)  , INTENT(IN)  :: cdfile 
INTEGER(KIND=JPIM), INTENT(OUT) :: ksmax

INTEGER(KIND=JPIM) :: jgrib, jsec4
PARAMETER (jgrib=30000, jsec4=1)

INTEGER(KIND=JPIM) :: ISEC0(2),ISEC1(1024),ISEC2(1024),ISEC3(2),ISEC4(512)
INTEGER(KIND=JPIM) :: igrib(jgrib)
REAL(KIND=JPRB) :: ZSEC2(512),ZSEC3(2),ZSEC4(jsec4)
INTEGER(KIND=JPIM) :: ierr,iunit,ibyte,ilons,ileng
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('READ_SPEC_GRIB:SPRESOL_GRIB',0,ZHOOK_HANDLE)
  CALL PBOPEN(iunit,cdfile,'r',ierr)
  IF (ierr/=0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBOPEN error ',ierr
    CALL ABOR1('READ_SPEC_GRIB:SPRESOL_GRIB: error in PBOPEN')
  ENDIF

  ibyte=NINTLEN*jgrib
  CALL PBGRIB(iunit,igrib,ibyte,ilons,ierr)
  IF (ierr/=0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBGRIB error ',ierr
    CALL ABOR1('READ_SPEC_GRIB:SPRESOL_GRIB: error in PBGRIB')
  ENDIF

  ileng=ilons/NINTLEN
  ierr=0
  CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,ZSEC4, &
            & jsec4,IGRIB,jgrib,ileng,'I',ierr)

  CALL PBCLOSE(iunit,ierr)
  IF (ierr/=0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBCLOSE error ',ierr
    CALL ABOR1('READ_SPEC_GRIB:SPRESOL_GRIB: error in PBCLOSE')
  ENDIF

  IF (isec2(1)/=50) THEN
    write(nulerr,*)'READ_SPEC_GRIB: file is not spectral ',cdfile,isec2(1)
    CALL ABOR1('READ_SPEC_GRIB:SPRESOL_GRIB: File is not spectral')
  ENDIF
  ksmax=isec2(2)

IF (LHOOK) CALL DR_HOOK('READ_SPEC_GRIB:SPRESOL_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE SPRESOL_GRIB
! ------------------------------------------------------------------
END SUBROUTINE READ_SPEC_GRIB
