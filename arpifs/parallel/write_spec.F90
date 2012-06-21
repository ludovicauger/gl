SUBROUTINE WRITE_SPEC(cdfile, YD_SPEC,ldfirst)

!     Purpose.
!     --------
!       Write spectral fields in files, one file per level.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 02-03-21
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN, ONLY: NULERR
USE YOMMSC, ONLY: NINTLEN
USE YOMCT0, ONLY: NPRTRW, LELAM
USE YOMMP , ONLY:  MYSETV, MYSETW
USE MPL_MODULE
USE GRIB_HEADER_DEF
USE SPECTRAL_FIELDS
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

CHARACTER(LEN=*)  ,INTENT(IN)    :: CDFILE 
TYPE(SPECTRAL_FIELD),INTENT(IN)    :: YD_SPEC 
LOGICAL           ,INTENT(IN)    :: LDFIRST 
TYPE(GRIB_HEADER) :: YL_GRIB_HEAD
REAL(KIND=JPRB), ALLOCATABLE :: zspecg(:,:), zbufs(:), zbufr(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ispec2l(:), ilens(:), ioffs(:), ilenr(:), ioffr(:)
INTEGER(KIND=JPIM) :: jm, im, ilev, jlev, ii, jl, jf, jn, jir, jsg, ierr, il, js
INTEGER(KIND=JPIM) :: imaxlev, ileft, idone, iunit, ilen, iword, ja, ileng
CHARACTER(LEN=128) :: clfilelev
CHARACTER(LEN=3) :: clev
CHARACTER(LEN=1) :: clmode
LOGICAL :: llrecv
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "pregrbenc.h"
END INTERFACE

#include "abor1.intfb.h"

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('WRITE_SPEC',0,ZHOOK_HANDLE)
IF (LELAM) CALL ABOR1(' WRITE_SPEC: lelam case not implemented ')

IF(LDFIRST) THEN
  CLMODE='w'
ELSE
  CLMODE='a'
ENDIF

ALLOCATE(igrib(YD_SPEC%nspec2g))
CALL allocate_grib_header(YL_GRIB_HEAD)

ALLOCATE(ispec2l(NPRTRW))
ispec2l(:)=0
DO ja=1,NPRTRW
  DO jm=1,YD_SPEC%numpp(ja)
    im=YD_SPEC%ms_proc(jm,ja)
    ispec2l(ja)=ispec2l(ja)+YD_SPEC%nsmax-im+1
  ENDDO
ENDDO
ispec2l(:)=2*ispec2l(:)

ALLOCATE(ilens(NPRTRW))
ALLOCATE(ioffs(NPRTRW))
ALLOCATE(ilenr(NPRTRW))
ALLOCATE(ioffr(NPRTRW))
ALLOCATE(zspecg(YD_SPEC%nspec2g,YD_SPEC%ns3d))

imaxlev=(YD_SPEC%nflevl-1)/NPRTRW + 1
ilev=0
DO jlev=1,imaxlev
  IF (.NOT.LSYNCSTATS) CALL GSTATS(659,0)
  ileft=YD_SPEC%nflevl-ilev
  idone=MIN(NPRTRW,ileft)

! Length of message for each proc
  ilens(1:idone)=YD_SPEC%nspec2*YD_SPEC%ns3d
  ilens(idone+1:NPRTRW)=0
  ioffs(1)=0
  DO ja=2,NPRTRW
    ioffs(ja)=ioffs(ja-1)+ilens(ja-1)
  ENDDO

  ALLOCATE(zbufs(YD_SPEC%nspec2*YD_SPEC%ns3d*idone))

! Pack messages
  ii=0
  DO jl=1,idone
    il=ilev+jl
    DO jf=1,YD_SPEC%ns3d
      DO js=1,YD_SPEC%nspec2
        ii=ii+1
        zbufs(ii)=YD_SPEC%sp3d(il,js,jf)
      ENDDO
    ENDDO
  ENDDO

! Length of message from each proc
  IF (MYSETW<=idone) THEN
    ilenr(:)=YD_SPEC%ns3d*ispec2l(:)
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
  IF (ileng/=YD_SPEC%nspec2g*YD_SPEC%ns3d .AND. llrecv) &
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
      DO jf=1,YD_SPEC%ns3d
        DO jm=1,YD_SPEC%numpp(ja)
          im=YD_SPEC%ms_proc(jm,ja)
          DO jn=im,YD_SPEC%nsmax
            DO jir=0,1
              jsg=YD_SPEC%nasm0g(im)+(jn-im)*2+jir
              ii=ii+1
              zspecg(jsg,jf)=zbufr(ii)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    IF (.NOT.LSYNCSTATS) CALL GSTATS(659,1)
    IF (ii/=YD_SPEC%ns3d*YD_SPEC%nspec2g) &
     & CALL ABOR1('WRITE_SPEC: received messages wrong length')  

    il=YD_SPEC%nptrll(MYSETV)+ilev+MYSETW-1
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

    DO jf=1,YD_SPEC%ns3d
      CALL PREGRBENC(YD_SPEC%ngrib3(jf),il,'SH','ML', &
       & YL_GRIB_HEAD%nsec0,YL_GRIB_HEAD%nsec1,YL_GRIB_HEAD%nsec2sp, &
       & YL_GRIB_HEAD%nsec3,YL_GRIB_HEAD%nsec4sp, &
       & zspecg(:,jf),KSMAX=YD_SPEC%nsmax)  

      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
      CALL GRIBEX(YL_GRIB_HEAD%nsec0,YL_GRIB_HEAD%nsec1,YL_GRIB_HEAD%nsec2sp, &
       & YL_GRIB_HEAD%rsec2,YL_GRIB_HEAD%nsec3,YL_GRIB_HEAD%rsec3, &
       & YL_GRIB_HEAD%nsec4sp,zspecg(:,jf), &
       & YD_SPEC%nspec2g,igrib,YD_SPEC%nspec2g,iword,'C',ierr)  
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

IF (YD_SPEC%ns2d>0) THEN
  ilen=YD_SPEC%nspec2*YD_SPEC%ns2d
  ALLOCATE(zbufs(ilen))

! Pack message
  IF (.NOT.LSYNCSTATS) CALL GSTATS(659,0)
  ii=0
  DO jf=1,YD_SPEC%ns2d
    DO js=1,YD_SPEC%nspec2
      ii=ii+1
      zbufs(ii)=YD_SPEC%sp2d(js,jf)
    ENDDO
  ENDDO

  ilenr(:)=YD_SPEC%ns2d*ispec2l(:)
  ioffr(1)=0
  DO ja=2,NPRTRW
    ioffr(ja)=ioffr(ja-1)+ilenr(ja-1)
  ENDDO

  IF (MYSETW==NPRTRW) THEN
    ALLOCATE(zbufr(YD_SPEC%nspec2g*YD_SPEC%ns2d))
  ELSE
    ALLOCATE(zbufr(1))
  ENDIF

  CALL MPL_GATHERV(PSENDBUF=zbufs(1:ilen),KROOT=NPRTRW,PRECVBUF=zbufr, &
   & KRECVCOUNTS=ilenr,KRECVDISPL=ioffr,KCOMM=MPL_ALL_MS_COMM, &
   & CDSTRING='WRITE_SPEC')  

  DEALLOCATE(zbufs)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(659,1)

  IF (MYSETW==NPRTRW) THEN
    ALLOCATE(zspecg(YD_SPEC%nspec2g,YD_SPEC%ns2d))

    IF (.NOT.LSYNCSTATS) CALL GSTATS(659,0)
    ii=0
    DO ja=1,NPRTRW
      DO jf=1,YD_SPEC%ns2d
        DO jm=1,YD_SPEC%numpp(ja)
          im=YD_SPEC%ms_proc(jm,ja)
          DO jn=im,YD_SPEC%nsmax
            DO jir=0,1
              jsg=YD_SPEC%nasm0g(im)+(jn-im)*2+jir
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

    DO jf=1,YD_SPEC%ns2d
      CALL PREGRBENC(YD_SPEC%ngrib2(jf),1,'SH','SFC', &
       & YL_GRIB_HEAD%nsec0,YL_GRIB_HEAD%nsec1,YL_GRIB_HEAD%nsec2sp, &
       & YL_GRIB_HEAD%nsec3,YL_GRIB_HEAD%nsec4sp, &
       & zspecg(:,jf),KSMAX=YD_SPEC%nsmax)  

      IF (.NOT.LSYNCSTATS) CALL GSTATS(1704,0)
      CALL GRIBEX(YL_GRIB_HEAD%nsec0,YL_GRIB_HEAD%nsec1,YL_GRIB_HEAD%nsec2sp, &
       & YL_GRIB_HEAD%rsec2,YL_GRIB_HEAD%nsec3,YL_GRIB_HEAD%rsec3, &
       & YL_GRIB_HEAD%nsec4sp,zspecg(:,jf), &
       & YD_SPEC%nspec2g,igrib,YD_SPEC%nspec2g,iword,'C',ierr)  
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
CALL deallocate_grib_header(YL_GRIB_HEAD)

IF (LHOOK) CALL DR_HOOK('WRITE_SPEC',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SPEC
