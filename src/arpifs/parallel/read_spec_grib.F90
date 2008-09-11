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
!        Y.Tremolet    11-Aug-2005 Do not assume order of fields in file and
!                                  distribute work in the same way as SUSPECG
! ------------------------------------------------------------------

USE PARKIND1,ONLY: JPIM, JPRB
USE YOMHOOK ,ONLY: LHOOK, DR_HOOK
USE YOMDIM, ONLY : NSPEC2MX
USE YOMCT0, ONLY : NPROC, NPRTRW
USE YOMLAP, ONLY : MYMS
USE YOMMP , ONLY : NPRCIDS, MYPROC, MYSETV, NBSETLEV, NBSETSP
USE YOMTAG, ONLY : MTAGDISTSP
USE YOMLUN, ONLY : NULOUT, NULERR
USE YOMMSC, ONLY : NINTLEN
USE INDEXFIND_MOD, ONLY: INDXFIND
USE MPL_MODULE
USE GRIB_HEADER_MIX
USE SPECTRAL_FIELDS_MOD

IMPLICIT NONE

CHARACTER(LEN=*) ,INTENT(IN) :: CDFILE
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSPEC

TYPE(GRIB_HEADER) :: YLGRIBH
REAL(KIND=JPRB),ALLOCATABLE :: zspecg(:)
REAL(KIND=JPRB) :: zbuf(NSPEC2MX)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:), ibufr(:), iasm0g(:), igrbio(:,:)
INTEGER(KIND=JPIM) :: ii,im,itag,isend,ioproc,ilen,ilenr, &
 & ismax,ispec2g,ismin,jproca,iprocb,iunit,isize,iword,ibyte,ierr, &
 & jf,jm,jn,jl,jproc,ibuf(2),ifldg,ifldl,ifld, ind2, ind3, iparam, &
 & ilevg, jj, ilevl, ireadfld, irecv, itotfld, jfld
LOGICAL :: llread
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('READ_SPEC_GRIB',0,ZHOOK_HANDLE)
WRITE(nulout,*)'READ_SPEC_GRIB: reading file ',cdfile

! General settings
ifldg=YDSPEC%ns3d*YDSPEC%nflevg+YDSPEC%ns2g
ifldl=YDSPEC%ns3d*YDSPEC%nflevl+YDSPEC%ns2d
ioproc=1

ALLOCATE(igrbio(5,ifldg))
ii=0
DO jf=1,YDSPEC%ns2g
  ii=ii+1
  igrbio(1,ii)=YDSPEC%NGRIB2(jf)
  igrbio(2,ii)=1
  igrbio(3,ii)=NBSETSP
  igrbio(4,ii)=1
ENDDO
DO jl=1,YDSPEC%nflevg
  DO jf=1,YDSPEC%ns3d
    ii=ii+1
    igrbio(1,ii)=YDSPEC%NGRIB3(jf)
    igrbio(2,ii)=jl
    igrbio(3,ii)=NBSETLEV(jl)
    igrbio(4,ii)=jl-YDSPEC%NPTRLL(NBSETLEV(jl))+1
  ENDDO
ENDDO
igrbio(5,:)=0
IF (ii/=ifldg) CALL ABOR1('READ_SPEC_GRIB: Error igrbio')

! Get resolution from input file
IF (myproc==ioproc) CALL SPRESOL_GRIB(cdfile,ismax,isize)

IF (NPROC>1) THEN
  IF (myproc==ioproc) THEN
    ibuf(1)=ismax
    ibuf(2)=isize
  ENDIF
  CALL MPL_BROADCAST(IBUF,MTAGDISTSP,KROOT=ioproc,CDSTRING='READ_SPEC_GRIB')
  ismax=ibuf(1)
  isize=ibuf(2)
ENDIF

ispec2g=(ismax+1)*(ismax+2)
ALLOCATE(iasm0g(0:ismax))
iasm0g(0)=1
DO jm=0,ismax-1
  iasm0g(jm+1)=iasm0g(jm)+2*(ismax-jm+1)
ENDDO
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

! Work space
ALLOCATE(igrib(isize))
ALLOCATE(zspecg(ispec2g))
CALL allocate_grib_header(YLGRIBH)

! Open file
IF (myproc==ioproc) THEN
  CALL PBOPEN(iunit,cdfile,'r',ierr)
  IF (ierr/=0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBOPEN returned error code ',ierr
    CALL ABOR1('READ_SPEC_GRIB: error in PBOPEN')
  ENDIF
  ALLOCATE(ibufr(isize))
ENDIF

ireadfld=0
DO jfld=1,ifldg,NPROC
  itotfld=jfld-1+myproc
  llread=(itotfld<=ifldg)

! Read and send GRIB data
! -----------------------
  IF (myproc==ioproc) THEN
    DO jproc=1,NPROC
      ireadfld=ireadfld+1
      IF (ireadfld>ifldg) CYCLE

      ibyte=NINTLEN*isize
      CALL PBGRIB(iunit,ibufr,ibyte,ilen,ierr)
      IF (ierr < 0) THEN
        write(nulerr,*)'READ_SPEC_GRIB: PBGRIB 3D returned error code ',ierr
        WRITE(nulerr,*)'READ_SPEC_GRIB: file,jf=',cdfile,jfld,jproc
        CALL ABOR1('READ_SPEC_GRIB: error in PBGRIB')
      ENDIF
      IF (jproc/=myproc) THEN
        itag=MTAGDISTSP+jproc
        CALL MPL_SEND(ibufr,KDEST=NPRCIDS(jproc),KTAG=itag, &
                    & CDSTRING='READ_SPEC_GRIB:')
      ELSE
        igrib(:)=ibufr(:)
      ENDIF
    ENDDO
  ELSE
    IF (llread) THEN
      itag=MTAGDISTSP+myproc
      CALL MPL_RECV(igrib,KSOURCE=NPRCIDS(ioproc),KTAG=itag,KOUNT=irecv, &
                  & CDSTRING='READ_SPEC_GRIB:')
    ENDIF
  ENDIF

  IF (NPROC>1) CALL MPL_BARRIER(CDSTRING='READ_SPEC_GRIB:')

! Decode GRIB field
! -----------------
  IF (llread) THEN
    ilen=isize

    CALL GRIBEX(YLGRIBH%nsec0,YLGRIBH%nsec1,YLGRIBH%nsec2sp, &
     & YLGRIBH%rsec2,YLGRIBH%nsec3,YLGRIBH%rsec3,YLGRIBH%nsec4sp, &
     & zspecg,ispec2g,igrib,ilen,iword,'D',ierr)

    IF (ierr/=0) THEN
      write(nulerr,*)'READ_SPEC_GRIB: GRIBEX returned error code ',ierr
      CALL ABOR1('READ_SPEC_GRIB: error in GRIBEX')
    ENDIF
    iparam=YLGRIBH%nsec1(6)
    ind2=INDXFIND(YDSPEC%ngrib2,iparam)
    ind3=INDXFIND(YDSPEC%ngrib3,iparam)

    IF (ind3>0) THEN ! 3D field
      ilevg =YLGRIBH%nsec1(8)
    ELSEIF (ind2>0) THEN ! 2D field
      ilevg =1
    ELSE ! Don't know that field
      CALL ABOR1('READ_SPEC_GRIB: Error not 2D or 3D')
    ENDIF

    ifld=0
    DO ii=1,ifldg
      IF (igrbio(1,ii)==iparam.AND.igrbio(2,ii)==ilevg) ifld=ii
    ENDDO
    IF (ifld==0) CALL ABOR1('READ_SPEC_GRIB: Error ifld')
  ELSE
    ifld=0
  ENDIF

  IF (NPROC>1) THEN
    DO jproc=1,NPROC
      itag=MTAGDISTSP
      CALL MPL_SEND(ifld,KDEST=NPRCIDS(jproc),KTAG=itag, &
                  & CDSTRING='READ_SPEC_GRIB:')
    ENDDO
  ENDIF

! Pack data and send
! ------------------
  IF (llread) THEN
    iprocb=igrbio(3,ifld)
    DO jproca=1,NPRTRW
      CALL SET2PE(isend,0,0,jproca,iprocb)
      ii=0
      DO jm=1,YDSPEC%numpp(jproca)
        im=YDSPEC%ms_proc(jm,jproca)
        IF (im<=ismin) THEN
          DO jn=0,2*(ismin-im+1)-1
            ii=ii+1
            zbuf(ii)=zspecg(iasm0g(im)+jn)
          ENDDO
        ENDIF
      ENDDO
      IF (NPROC>1) THEN
        itag=MTAGDISTSP+(iparam*YDSPEC%nflevg+ilevg)*NPROC+isend
        CALL MPL_SEND(zbuf(1:ii),KDEST=NPRCIDS(isend),KTAG=itag, &
                    & CDSTRING='READ_SPEC_GRIB:')
      ELSE
        ilen=ii
      ENDIF
    ENDDO
  ENDIF

! Receive data and unpack
! -----------------------
  DO jproc=1,NPROC
    IF (NPROC>1) THEN
      itag=MTAGDISTSP
      ilenr=1
      CALL MPL_RECV(ifld,KSOURCE=NPRCIDS(jproc),KTAG=itag,KOUNT=ilenr, &
                  & CDSTRING='READ_SPEC_GRIB:')
      IF (ilenr/=1) CALL ABOR1('READ_SPEC_GRIB: Error ilenr not 1')
    ENDIF

    IF (ifld/=0) THEN
      igrbio(5,ifld)=1
      iparam=igrbio(1,ifld)
      ilevg =igrbio(2,ifld)
      iprocb=igrbio(3,ifld)
      ilevl =igrbio(4,ifld)

      IF (mysetv==iprocb) THEN
        IF (NPROC>1) THEN
          itag=MTAGDISTSP+(iparam*YDSPEC%nflevg+ilevg)*NPROC+myproc
          CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(jproc),KTAG=itag,KOUNT=ilen, &
                      & CDSTRING='READ_SPEC_GRIB:')
        ENDIF

        ind2=INDXFIND(YDSPEC%ngrib2,iparam)
        ind3=INDXFIND(YDSPEC%ngrib3,iparam)

        IF (ind3>0) THEN
          ii=0
          DO jm=1,YDSPEC%nump
            im=MYMS(jm)
            IF (im<=ismin) THEN
              DO jn=0,2*(ismin-im+1)-1
                ii=ii+1
                YDSPEC%sp3d(ilevl,YDSPEC%nasm0(im)+jn,ind3)=zbuf(ii)
              ENDDO
            ENDIF
          ENDDO
          IF (ii/=ilen) CALL ABOR1('READ_SPEC_GRIB: Message wrong length 3D')
        ELSEIF (ind2>0) THEN
          ii=0
          DO jm=1,YDSPEC%nump
            im=MYMS(jm)
            IF (im<=ismin) THEN
              DO jn=0,2*(ismin-im+1)-1
                ii=ii+1
                YDSPEC%sp2d(YDSPEC%nasm0(im)+jn,ind2)=zbuf(ii)
              ENDDO
            ENDIF
          ENDDO
          IF (ii/=ilen) CALL ABOR1('READ_SPEC_GRIB: Message wrong length 2D')
        ELSE
          CALL ABOR1('READ_SPEC_GRIB: Message received not 2D or 3D')
        ENDIF

      ENDIF

    ENDIF
  ENDDO

  IF (NPROC>1) CALL MPL_BARRIER(CDSTRING='READ_SPEC_GRIB:')
ENDDO

IF (myproc==ioproc) THEN
  CALL PBCLOSE(iunit,ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBCLOSE returned error code ',ierr
    CALL ABOR1('READ_SPEC_GRIB: error in PBCLOSE')
  ENDIF
  DEALLOCATE(ibufr)
ENDIF

llread=.false.
DO jj=1,ifldg
  IF (igrbio(5,jj)==0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: Missing field ',jj,igrbio(:,jj)
    llread=.true.
  ENDIF
ENDDO
IF (llread) CALL ABOR1('READ_SPEC_GRIB: Missing field')

DEALLOCATE(zspecg)
DEALLOCATE(igrbio)
DEALLOCATE(igrib)
DEALLOCATE(iasm0g)
CALL deallocate_grib_header(YLGRIBH)

IF (LHOOK) CALL DR_HOOK('READ_SPEC_GRIB',1,ZHOOK_HANDLE)
! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
CONTAINS
! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
SUBROUTINE SPRESOL_GRIB(cdfile,ksmax,ksize)
CHARACTER(LEN=*)  , INTENT(IN)  :: cdfile
INTEGER(KIND=JPIM), INTENT(OUT) :: ksmax,ksize

INTEGER(KIND=JPIM) :: jsec4
PARAMETER (jsec4=1)

INTEGER(KIND=JPIM) :: ISEC0(2),ISEC1(1024),ISEC2(1024),ISEC3(2),ISEC4(512)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
REAL(KIND=JPRB) :: ZSEC2(512),ZSEC3(2),ZSEC4(jsec4)
INTEGER(KIND=JPIM) :: ierr,iunit,ibyte,ilons,ileng,isize
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('READ_SPEC_GRIB:SPRESOL_GRIB',0,ZHOOK_HANDLE)
  CALL PBOPEN(iunit,cdfile,'r',ierr)
  IF (ierr/=0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBOPEN error ',ierr
    CALL ABOR1('READ_SPEC_GRIB:SPRESOL_GRIB: error in PBOPEN')
  ENDIF

  CALL PBSIZE(iunit,isize)
  ALLOCATE(igrib(isize))

  ibyte=NINTLEN*isize
  CALL PBGRIB(iunit,igrib,ibyte,ilons,ierr)
  IF (ierr/=0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBGRIB error ',ierr
    CALL ABOR1('READ_SPEC_GRIB:SPRESOL_GRIB: error in PBGRIB')
  ENDIF

  ileng=ilons/NINTLEN
  ierr=0
  CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,ZSEC4, &
            & jsec4,IGRIB,isize,ileng,'I',ierr)

  CALL PBCLOSE(iunit,ierr)
  IF (ierr/=0) THEN
    write(nulerr,*)'READ_SPEC_GRIB: PBCLOSE error ',ierr
    CALL ABOR1('READ_SPEC_GRIB:SPRESOL_GRIB: error in PBCLOSE')
  ENDIF

  IF (isec2(1)/=50) THEN
    write(nulerr,*)'READ_SPEC_GRIB: file is not spectral ',cdfile,isec2(1)
    CALL ABOR1('READ_SPEC_GRIB:SPRESOL_GRIB: File is not spectral')
  ENDIF
  DEALLOCATE(igrib)

  ksmax=isec2(2)
  ksize=isize

IF (LHOOK) CALL DR_HOOK('READ_SPEC_GRIB:SPRESOL_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE SPRESOL_GRIB
! ------------------------------------------------------------------
END SUBROUTINE READ_SPEC_GRIB
