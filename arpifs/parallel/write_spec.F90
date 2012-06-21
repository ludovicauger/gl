SUBROUTINE WRITE_SPEC(cdfile, spec,ldfirst)

!     Purpose.
!     --------
!       Write spectral fields in files, one file per level.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 02-03-21
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN, ONLY: NULERR,NULOUT
USE YOMMSC, ONLY: NINTLEN
USE YOMCT0, ONLY: NPRTRW, LELAM
USE YOMMP , ONLY: MYPROC, MYSETV, MYSETW
USE MPL_MODULE
USE GRIB_HEADER_DEF
USE SPECTRAL_FIELDS
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

CHARACTER(LEN=*), INTENT(IN) :: cdfile
TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec
LOGICAL, INTENT(IN) :: LDFIRST

TYPE(GRIB_HEADER) :: grib_head
REAL_B, ALLOCATABLE :: zspecg(:,:), zbufs(:), zbufr(:)
INTEGER_M, ALLOCATABLE :: igrib(:)
INTEGER_M, ALLOCATABLE :: ispec2l(:), ilens(:), ioffs(:), ilenr(:), ioffr(:)
INTEGER_M :: jm, im, ilev, jlev, ii, jl, jf, jn, jir, jsg, ierr, il, js
INTEGER_M :: imaxlev, ileft, idone, iunit, ilen, iword, ja, ileng
CHARACTER(LEN=128) :: clfilelev
CHARACTER(LEN=3) :: clev
CHARACTER(LEN=1) :: clmode
LOGICAL :: llrecv

INTERFACE
#include "pregrbenc.h"
END INTERFACE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LELAM) CALL ABOR1(' WRITE_SPEC: lelam case not implemented ')

IF(LDFIRST) THEN
  CLMODE='w'
ELSE
  CLMODE='a'
ENDIF

ALLOCATE(igrib(spec%nspec2g))
CALL allocate_grib_header(grib_head)

ALLOCATE(ispec2l(NPRTRW))
ispec2l(:)=0
DO ja=1,NPRTRW
  DO jm=1,spec%numpp(ja)
    im=spec%ms_proc(jm,ja)
    ispec2l(ja)=ispec2l(ja)+spec%nsmax-im+1
  ENDDO
ENDDO
ispec2l(:)=2*ispec2l(:)

ALLOCATE(ilens(NPRTRW))
ALLOCATE(ioffs(NPRTRW))
ALLOCATE(ilenr(NPRTRW))
ALLOCATE(ioffr(NPRTRW))
ALLOCATE(zspecg(spec%nspec2g,spec%ns3d))

imaxlev=(spec%nflevl-1)/NPRTRW + 1
ilev=0
DO jlev=1,imaxlev
  IF (.NOT.LSYNCSTATS) CALL GSTATS(659,0)
  ileft=spec%nflevl-ilev
  idone=MIN(NPRTRW,ileft)

! Length of message for each proc
  ilens(1:idone)=spec%nspec2*spec%ns3d
  ilens(idone+1:NPRTRW)=0
  ioffs(1)=0
  DO ja=2,NPRTRW
    ioffs(ja)=ioffs(ja-1)+ilens(ja-1)
  ENDDO

  ALLOCATE(zbufs(spec%nspec2*spec%ns3d*idone))

! Pack messages
  ii=0
  DO jl=1,idone
    il=ilev+jl
    DO jf=1,spec%ns3d
      DO js=1,spec%nspec2
        ii=ii+1
        zbufs(ii)=spec%sp3d(il,js,jf)
      ENDDO
    ENDDO
  ENDDO

! Length of message from each proc
  IF (MYSETW<=idone) THEN
    ilenr(:)=spec%ns3d*ispec2l(:)
    llrecv=.true.
  ELSE
    ilenr(:)=0
    llrecv=.false.
  ENDIF
  ioffr(1)=0
  DO ja=2,NPRTRW
    ioffr(ja)=ioffr(ja-1)+ilenr(ja-1)
  ENDDO
  ileng=SUM(ilenr)
  IF (ileng/=spec%nspec2g*spec%ns3d .AND. llrecv) &
    & CALL ABOR1('WRITE_SPEC: wrong ileng value')

  ALLOCATE(zbufr(ileng))

  CALL MPL_ALLTOALLV(zbufs,ilens,zbufr,ilenr,&
   & KSENDDISPL=ioffs,KRECVDISPL=ioffr,KCOMM=MPL_ALL_MS_COMM,&
   & CDSTRING='WRITE_SPEC:')

  DEALLOCATE(zbufs)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(659,1)

  IF (llrecv) THEN
    ii=0
    IF (.NOT.LSYNCSTATS) CALL GSTATS(659,0)
    DO ja=1,NPRTRW
      DO jf=1,spec%ns3d
        DO jm=1,spec%numpp(ja)
          im=spec%ms_proc(jm,ja)
          DO jn=im,spec%nsmax
            DO jir=0,1
              jsg=spec%nasm0g(im)+(jn-im)*2+jir
              ii=ii+1
              zspecg(jsg,jf)=zbufr(ii)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    IF (.NOT.LSYNCSTATS) CALL GSTATS(659,1)
    IF (ii/=spec%ns3d*spec%nspec2g) &
      & CALL ABOR1('WRITE_SPEC: received messages wrong length')

    il=spec%nptrll(MYSETV)+ilev+MYSETW-1
    write(clev,'(I3.3)')il
    clfilelev=cdfile//'L'//clev

!   Write fields
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1742,0)
    CALL PBOPEN(iunit,clfilelev,clmode,ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1742,1)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRITE_SPEC: PBOPEN returned error code ',ierr
      CALL ABOR1 ('WRITE_SPEC: error in PBOPEN')
    ENDIF

    DO jf=1,spec%ns3d
      CALL PREGRBENC(spec%ngrib3(jf),il,'SH','ML', &
         & grib_head%nsec0,grib_head%nsec1,grib_head%nsec2sp, &
         & grib_head%nsec3,grib_head%nsec4sp, &
         & zspecg(:,jf),KSMAX=spec%nsmax)

      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
      CALL GRIBEX(grib_head%nsec0,grib_head%nsec1,grib_head%nsec2sp, &
                & grib_head%rsec2,grib_head%nsec3,grib_head%rsec3, &
                & grib_head%nsec4sp,zspecg(:,jf), &
                & spec%nspec2g,igrib,spec%nspec2g,iword,'C',ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,1)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'WRITE_SPEC_GRIB: GRIBEX returned error code ',ierr
        CALL ABOR1 ('WRITE_SPEC_GRIB: error in GRIBEX')
      ENDIF

      IF (.NOT.LSYNCSTATS) CALL GSTATS(1743,0)
      CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1743,1)
      IF (ierr < 0) THEN
        write(nulerr,*) 'WRITE_SPEC: PBWRITE returned error code ',ierr
        CALL ABOR1 ('WRITE_SPEC: error in PBWRITE')
      ENDIF
    ENDDO

    IF (.NOT.LSYNCSTATS) CALL GSTATS(1744,0)
    CALL PBCLOSE(iunit,ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1744,1)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRITE_SPEC: PBCLOSE returned error code ',ierr
      CALL ABOR1 ('WRITE_SPEC: error in PBCLOSE')
    ENDIF
  ENDIF
  DEALLOCATE(zbufr)
  ilev=ilev+idone
ENDDO

DEALLOCATE(ilens)
DEALLOCATE(ioffs)
DEALLOCATE(zspecg)

! ------------------------------------------------------------------
! 2D arrays
! ------------------------------------------------------------------

IF (spec%ns2d>0) THEN
  ilen=spec%nspec2*spec%ns2d
  ALLOCATE(zbufs(ilen))

! Pack message
  IF (.NOT.LSYNCSTATS) CALL GSTATS(659,0)
  ii=0
  DO jf=1,spec%ns2d
    DO js=1,spec%nspec2
      ii=ii+1
      zbufs(ii)=spec%sp2d(js,jf)
    ENDDO
  ENDDO

  ilenr(:)=spec%ns2d*ispec2l(:)
  ioffr(1)=0
  DO ja=2,NPRTRW
    ioffr(ja)=ioffr(ja-1)+ilenr(ja-1)
  ENDDO

  IF (MYSETW==NPRTRW) THEN
    ALLOCATE(zbufr(spec%nspec2g*spec%ns2d))
  ELSE
    ALLOCATE(zbufr(1))
  ENDIF

  CALL MPL_GATHERV(PSENDBUF=zbufs(1:ilen),KROOT=NPRTRW,PRECVBUF=zbufr, &
                 & KRECVCOUNTS=ilenr,KRECVDISPL=ioffr,KCOMM=MPL_ALL_MS_COMM, &
                 & CDSTRING='WRITE_SPEC')

  DEALLOCATE(zbufs)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(659,1)

  IF (MYSETW==NPRTRW) THEN
    ALLOCATE(zspecg(spec%nspec2g,spec%ns2d))

    IF (.NOT.LSYNCSTATS) CALL GSTATS(659,0)
    ii=0
    DO ja=1,NPRTRW
      DO jf=1,spec%ns2d
        DO jm=1,spec%numpp(ja)
          im=spec%ms_proc(jm,ja)
          DO jn=im,spec%nsmax
            DO jir=0,1
              jsg=spec%nasm0g(im)+(jn-im)*2+jir
              ii=ii+1
              zspecg(jsg,jf)=zbufr(ii)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    IF (.NOT.LSYNCSTATS) CALL GSTATS(659,1)

    il=0
    write(clev,'(I3.3)')il
    clfilelev=cdfile//'L'//clev

!   Write fields
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1742,0)
    CALL PBOPEN(iunit,clfilelev,clmode,ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1742,1)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRITE_SPEC: PBOPEN returned error code ',ierr
      CALL ABOR1 ('WRITE_SPEC: error in PBOPEN')
    ENDIF

    DO jf=1,spec%ns2d
      CALL PREGRBENC(spec%ngrib2(jf),1,'SH','SFC', &
         & grib_head%nsec0,grib_head%nsec1,grib_head%nsec2sp, &
         & grib_head%nsec3,grib_head%nsec4sp, &
         & zspecg(:,jf),KSMAX=spec%nsmax)

      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
      CALL GRIBEX(grib_head%nsec0,grib_head%nsec1,grib_head%nsec2sp, &
                & grib_head%rsec2,grib_head%nsec3,grib_head%rsec3, &
                & grib_head%nsec4sp,zspecg(:,jf), &
                & spec%nspec2g,igrib,spec%nspec2g,iword,'C',ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,1)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'WRITE_SPEC_GRIB: GRIBEX 2D returned error code ',ierr
        CALL ABOR1 ('WRITE_SPEC_GRIB: error in GRIBEX')
      ENDIF
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1743,0)
      CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1743,1)

      IF (ierr < 0) THEN
        write(nulerr,*) 'WRITE_SPEC: PBWRITE returned error code ',ierr
        CALL ABOR1 ('WRITE_SPEC: error in PBWRITE')
      ENDIF
    ENDDO

    IF (.NOT.LSYNCSTATS) CALL GSTATS(1744,0)
    CALL PBCLOSE(iunit,ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1744,1)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRITE_SPEC: PBCLOSE returned error code ',ierr
      CALL ABOR1 ('WRITE_SPEC: error in PBCLOSE')
    ENDIF

    DEALLOCATE(zspecg)
  ENDIF
  DEALLOCATE(zbufr)
ENDIF

DEALLOCATE(ispec2l)
DEALLOCATE(ilenr)
DEALLOCATE(ioffr)
DEALLOCATE(igrib)
CALL deallocate_grib_header(grib_head)

RETURN
END SUBROUTINE WRITE_SPEC
