SUBROUTINE READ_SPEC(cfile, spec,kstep)

!     Purpose.
!     --------
!       Read spectral fields from files, one file per level.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 02-03-21 (from write_spec)
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN, ONLY : NULERR, NULOUT
USE YOMMSC, ONLY : NINTLEN
USE YOMCT0, ONLY: NPRTRW, LELAM
USE YOMMP , ONLY: MYPROC, MYSETV, MYSETW
USE MPL_MODULE
USE GRIB_HEADER_DEF
USE SPECTRAL_FIELDS
USE PARDIM, ONLY: JPMXLE
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

CHARACTER(LEN=*), INTENT(IN) :: cfile
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: spec
INTEGER_M, INTENT(IN) :: KSTEP

REAL_B, ALLOCATABLE :: zspecg(:,:), zbufs(:), zbufr(:)
INTEGER_M, ALLOCATABLE :: ispec2l(:), ilens(:), ilenr(:), ioffr(:)
INTEGER_M :: jm, im, ilev, jlev, ii, jl, jf, jn, jir, jsg, ierr, il, js
INTEGER_M :: imaxlev, ileft, idone, iunit, ilen, iword, ja, ileng, ibyte
CHARACTER(LEN=128) :: cfilelev
CHARACTER(LEN=3) :: clev
LOGICAL :: llrecv
INTEGER_M, ALLOCATABLE :: igrib(:)
TYPE(grib_header) :: gribh
INTEGER_M,SAVE :: IUNITML(JPMXLE),IUNITSL

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LELAM) CALL ABOR1(' READ_SPEC: lelam case not implemented ')

ALLOCATE(ispec2l(NPRTRW))
CALL GSTATS(1845,0)
ispec2l(:)=0
DO ja=1,NPRTRW
  DO jm=1,spec%numpp(ja)
    im=spec%ms_proc(jm,ja)
    ispec2l(ja)=ispec2l(ja)+spec%nsmax-im+1
  ENDDO
ENDDO
ispec2l(:)=2*ispec2l(:)
CALL GSTATS(1845,1)

ALLOCATE(ilens(NPRTRW))
ALLOCATE(ilenr(NPRTRW))
ALLOCATE(ioffr(NPRTRW))
ALLOCATE(zspecg(spec%nspec2g,spec%ns3d))
ALLOCATE(zbufr(spec%nspec2g*spec%ns3d))

ALLOCATE(igrib(spec%nspec2g))
CALL allocate_grib_header(gribh)

imaxlev=(spec%nflevl-1)/NPRTRW + 1
ilev=0
DO jlev=1,imaxlev
  ileft=spec%nflevl-ilev
  idone=MIN(NPRTRW,ileft)

  IF (MYSETW<=idone) THEN
    ilenr(:)=spec%ns3d*ispec2l(:)
    llrecv=.true.
  ELSE
    ilenr(:)=0
    llrecv=.false.
  ENDIF

! Length of message for each proc
  ileng=SUM(ilenr)
  IF (ileng/=spec%nspec2g*spec%ns3d .AND. llrecv) &
    & CALL ABOR1('READ_SPEC: wrong ileng value')

  IF (llrecv) THEN
    il=spec%nptrll(MYSETV)+ilev+MYSETW-1
    write(clev,'(I3.3)')il
    cfilelev=cfile//'L'//clev

!   Read fields
    IF(KSTEP == 1) THEN
      write(0,*) 'read_spec:opening',il,cfilelev
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1764,0)
      CALL PBOPEN(IUNITML(IL),cfilelev,'r',ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1764,1)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_SPEC: PBOPEN returned error code ',ierr
        CALL ABOR1 ('READ_SPEC: error in PBOPEN')
      ENDIF
    ENDIF

    ibyte=nintlen*spec%nspec2g
    DO jf=1,spec%ns3d
!     CALL PBREAD2(IUNITML,zspecg(:,jf),NREALEN*spec%nspec2g,ierr)
!     IF (ierr < 0) THEN
!       write(nulerr,*) 'READ_SPEC: PBREAD2 returned error code ',ierr
!       CALL ABOR1 ('READ_SPEC: error in PBREAD2')
!     ENDIF

      IF (.NOT.LSYNCSTATS) CALL GSTATS(1765,0)
      CALL PBGRIB(IUNITML(IL),igrib,ibyte,ilen,ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1765,1)
      IF(ierr /= 0) THEN
        WRITE(nulerr,*)'READ_SPEC_GRIB: PBGRIB returned error code',ierr
        CALL ABOR1('READ_SPEC_GRIB: error in PBGRIB')
      ENDIF
      ilen = ilen/nintlen
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,0)
      CALL GRIBEX(gribh%nsec0,gribh%nsec1,gribh%nsec2sp, &
                & gribh%rsec2,gribh%nsec3,gribh%rsec3,gribh%nsec4sp, &
                & zspecg(:,jf),spec%nspec2g,igrib,ilen,iword,'D',ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,1)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_SPEC_GRIB: GRIBEX returned error code ',ierr
        CALL ABOR1 ('READ_SPEC_GRIB: error in GRIBEX')
      ENDIF
    ENDDO

!    CALL PBCLOSE(IUNITML,ierr)
!    IF (ierr /= 0) THEN
!      write(nulerr,*) 'READ_SPEC: PBCLOSE returned error code ',ierr
!      CALL ABOR1 ('READ_SPEC: error in PBCLOSE')
!    ENDIF

!   Pack messages
    ii=0
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1845,0)
    DO ja=1,NPRTRW
      DO jf=1,spec%ns3d
        DO jm=1,spec%numpp(ja)
          im=spec%ms_proc(jm,ja)
          DO jn=im,spec%nsmax
            DO jir=0,1
              jsg=spec%nasm0g(im)+(jn-im)*2+jir
              ii=ii+1
              zbufr(ii)=zspecg(jsg,jf)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1845,1)
  ENDIF

  ALLOCATE(zbufs(spec%nspec2*spec%ns3d*idone))

! Length of message from each proc
  ilens(1:idone)=spec%nspec2*spec%ns3d
  ilens(idone+1:NPRTRW)=0

  IF (.NOT.LSYNCSTATS) CALL GSTATS(690,0)
  CALL MPL_ALLTOALLV(&
   & PSENDBUF=zbufr,KSENDCOUNTS=ilenr,PRECVBUF=zbufs,KRECVCOUNTS=ilens,&
   & KCOMM=MPL_ALL_MS_COMM,CDSTRING='READ_SPEC:')
  IF (.NOT.LSYNCSTATS) CALL GSTATS(690,1)

! Unpack messages
  ii=0
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1845,0)
  DO jl=1,idone
    il=ilev+jl
    DO jf=1,spec%ns3d
      DO js=1,spec%nspec2
        ii=ii+1
        spec%sp3d(il,js,jf)=zbufs(ii)
      ENDDO
    ENDDO
  ENDDO
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1845,1)

  DEALLOCATE(zbufs)

  ilev=ilev+idone
ENDDO

DEALLOCATE(zbufr)
DEALLOCATE(ilens)
DEALLOCATE(zspecg)

! ------------------------------------------------------------------
! 2D arrays
! ------------------------------------------------------------------

IF (spec%ns2d>0) THEN
  IF (MYSETW==NPRTRW) THEN
    ALLOCATE(zbufr(spec%nspec2g*spec%ns2d))
    ALLOCATE(zspecg(spec%nspec2g,spec%ns2d))

    il=0
    write(clev,'(I3.3)')il
    cfilelev=cfile//'L'//clev

!   Read fields
    IF(KSTEP == 1) THEN
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1764,0)
      CALL PBOPEN(IUNITSL,cfilelev,'r',ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1764,1)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_SPEC: PBOPEN returned error code ',ierr
        CALL ABOR1 ('READ_SPEC: error in PBOPEN')
      ENDIF
    ENDIF

    ibyte=nintlen*spec%nspec2g
    DO jf=1,spec%ns2d
!     CALL PBREAD2(IUNITSL,zspecg(:,jf),NREALEN*spec%nspec2g,ierr)
!     IF (ierr < 0) THEN
!       write(nulerr,*) 'READ_SPEC: PBREAD2 returned error code ',ierr
!       CALL ABOR1 ('READ_SPEC: error in PBREAD2')
!     ENDIF
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1765,0)
      CALL PBGRIB(IUNITSL,igrib,ibyte,ilen,ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1765,1)
      IF(ierr /= 0) THEN
        WRITE(nulerr,*)'READ_SPEC_GRIB: PBGRIB returned error code',ierr
        CALL ABOR1('READ_SPEC_GRIB: error in PBGRIB')
      ENDIF
      ilen = ilen/nintlen
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,0)
      CALL GRIBEX(gribh%nsec0,gribh%nsec1,gribh%nsec2sp, &
                & gribh%rsec2,gribh%nsec3,gribh%rsec3,gribh%nsec4sp, &
                & zspecg(:,jf),spec%nspec2g,igrib,ilen,iword,'D',ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,1)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_SPEC_GRIB: GRIBEX returned error code ',ierr
        CALL ABOR1 ('READ_SPEC_GRIB: error in GRIBEX')
      ENDIF
    ENDDO

!    CALL PBCLOSE(IUNITSL,ierr)
!    IF (ierr /= 0) THEN
!      write(nulerr,*) 'READ_SPEC: PBCLOSE returned error code ',ierr
!      CALL ABOR1 ('READ_SPEC: error in PBCLOSE')
!    ENDIF

!   Pack message
    ii=0
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1845,0)
    DO ja=1,NPRTRW
      DO jf=1,spec%ns2d
        DO jm=1,spec%numpp(ja)
          im=spec%ms_proc(jm,ja)
          DO jn=im,spec%nsmax
            DO jir=0,1
              jsg=spec%nasm0g(im)+(jn-im)*2+jir
              ii=ii+1
              zbufr(ii)=zspecg(jsg,jf)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1845,1)

    DEALLOCATE(zspecg)

!   Length of messages to send
    ilenr(:)=spec%ns2d*ispec2l(:)
    ioffr(1)=0
    DO ja=2,NPRTRW
      ioffr(ja)=ioffr(ja-1)+ilenr(ja-1)
    ENDDO
  ELSE
    ALLOCATE(zbufr(1))
    ilenr(:)=0
    ioffr(:)=0
  ENDIF

! Length of message to receive
  ilen=spec%nspec2*spec%ns2d
  ALLOCATE(zbufs(ilen))

  IF (.NOT.LSYNCSTATS) CALL GSTATS(670,0)
  CALL MPL_SCATTERV(zbufs(1:ilen),NPRTRW,zbufr,ilenr,ioffr,&
   & KCOMM=MPL_ALL_MS_COMM,CDSTRING='READ_SPEC:')
  IF (.NOT.LSYNCSTATS) CALL GSTATS(670,1)

  DEALLOCATE(zbufr)

! Unpack message
  ii=0
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1845,0)
  DO jf=1,spec%ns2d
    DO js=1,spec%nspec2
      ii=ii+1
      spec%sp2d(js,jf)=zbufs(ii)
    ENDDO
  ENDDO
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1845,1)

  DEALLOCATE(zbufs)
ENDIF

DEALLOCATE(ispec2l)
DEALLOCATE(ilenr)
DEALLOCATE(ioffr)
IF (ALLOCATED(IGRIB)) DEALLOCATE(IGRIB)

RETURN
END SUBROUTINE READ_SPEC
