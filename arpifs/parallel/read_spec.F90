SUBROUTINE READ_SPEC(CD_CFILE, YD_SPEC,kstep, LDGRIB)

!     Purpose.
!     --------
!       Read spectral fields from files, one file per level.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 02-03-21 (from write_spec)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN, ONLY : NULERR
USE YOMMSC, ONLY : NINTLEN, NREALEN
USE YOMCT0, ONLY: NPRTRW, LELAM
USE YOMMP , ONLY:  MYSETV, MYSETW
USE MPL_MODULE, ONLY : MPL_ALLTOALLV, MPL_SCATTERV, MPL_ALL_MS_COMM
USE GRIB_HEADER_DEF, ONLY : GRIB_HEADER, ALLOCATE_GRIB_HEADER, DEALLOCATE_GRIB_HEADER
USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD
USE PARDIM, ONLY: JPMXLE
USE TRAJECTORY, ONLY: LREADGPTRAJ

IMPLICIT NONE

CHARACTER(LEN=*)  ,INTENT(IN)    :: CD_CFILE 
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YD_SPEC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
LOGICAL           ,INTENT(IN), OPTIONAL :: LDGRIB
REAL(KIND=JPRB), ALLOCATABLE :: zspecg(:,:), zbufs(:), zbufr(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ispec2l(:), ilens(:), ilenr(:), ioffr(:)
INTEGER(KIND=JPIM) :: jm, im, ilev, jlev, ii, jl, jf, jn, jir, jsg, ierr, il, js
INTEGER(KIND=JPIM) :: imaxlev, ileft, idone, ilen, iword, ja, ileng, ibyte
CHARACTER(LEN=128) :: CL_CFILELEV
CHARACTER(LEN=3) :: clev
LOGICAL :: llrecv, llgrib
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
TYPE(grib_header) :: YL_GRIBH
INTEGER(KIND=JPIM),SAVE :: IUNITML(JPMXLE),IUNITSL
INTEGER(KIND=JPIM) :: IS3D
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('READ_SPEC',0,ZHOOK_HANDLE)
IF (LELAM) CALL ABOR1(' READ_SPEC: lelam case not implemented ')

llgrib=.true.
IF (PRESENT(LDGRIB)) llgrib=LDGRIB

ALLOCATE(ispec2l(NPRTRW))
ispec2l(:)=0
DO ja=1,NPRTRW
  DO jm=1,YD_SPEC%numpp(ja)
    im=YD_SPEC%ms_proc(jm,ja)
    ispec2l(ja)=ispec2l(ja)+YD_SPEC%nsmax-im+1
  ENDDO
ENDDO
ispec2l(:)=2*ispec2l(:)

IF (LREADGPTRAJ) THEN 
  IS3D=3
ELSE
  IS3D=YD_SPEC%ns3d
ENDIF

ALLOCATE(ilens(NPRTRW))
ALLOCATE(ilenr(NPRTRW))
ALLOCATE(ioffr(NPRTRW))
ALLOCATE(zspecg(YD_SPEC%nspec2g,IS3D))
ALLOCATE(zbufr(YD_SPEC%nspec2g*IS3D))

IF (llgrib) THEN
  ALLOCATE(igrib(YD_SPEC%nspec2g))
  CALL allocate_grib_header(YL_GRIBH)
ENDIF

imaxlev=(YD_SPEC%nflevl-1)/NPRTRW + 1
ilev=0
DO jlev=1,imaxlev
  ileft=YD_SPEC%nflevl-ilev
  idone=MIN(NPRTRW,ileft)

  IF (MYSETW<=idone) THEN
    ilenr(:)=IS3D*ispec2l(:)
    llrecv=.true.
  ELSE
    ilenr(:)=0
    llrecv=.false.
  ENDIF

! Length of message for each proc
  ileng=SUM(ilenr)
  IF (ileng/=YD_SPEC%nspec2g*IS3D .AND. llrecv) &
   & CALL ABOR1('READ_SPEC: wrong ileng value')  

  IF (llrecv) THEN
    il=YD_SPEC%nptrll(MYSETV)+ilev+MYSETW-1
    write(clev,'(I3.3)')il
    CL_CFILELEV=CD_CFILE//'L'//clev

!   Read fields
    IF(KSTEP == 1) THEN
      CALL GSTATS(1764,0)
      CALL PBOPEN(IUNITML(IL),CL_CFILELEV,'r',ierr)
      CALL GSTATS(1764,1)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_SPEC: PBOPEN returned error code ',ierr
        CALL ABOR1 ('READ_SPEC: error in PBOPEN')
      ENDIF
    ENDIF

    ibyte=nintlen*YD_SPEC%nspec2g
    DO jf=1,IS3D
      IF (.NOT.llgrib) THEN
        CALL PBREAD2(IUNITML,zspecg(:,jf),NREALEN*yd_spec%nspec2g,ierr)
        IF (ierr < 0) THEN
          write(nulerr,*) 'READ_SPEC: PBREAD2 returned error code ',ierr
          CALL ABOR1 ('READ_SPEC: error in PBREAD2')
        ENDIF
      ELSE
        CALL GSTATS(1765,0)
        CALL PBGRIB(IUNITML(IL),igrib,ibyte,ilen,ierr)
        CALL GSTATS(1765,1)
        IF(ierr /= 0) THEN
          WRITE(nulerr,*)'READ_SPEC_GRIB: PBGRIB returned error code',ierr
          CALL ABOR1('READ_SPEC_GRIB: error in PBGRIB')
        ENDIF
        ilen = ilen/nintlen
        CALL GSTATS(1703,0)
        CALL GRIBEX(YL_GRIBH%nsec0,YL_GRIBH%nsec1,YL_GRIBH%nsec2sp, &
         & YL_GRIBH%rsec2,YL_GRIBH%nsec3,YL_GRIBH%rsec3,YL_GRIBH%nsec4sp, &
         & zspecg(:,jf),YD_SPEC%nspec2g,igrib,ilen,iword,'D',ierr)  
        CALL GSTATS(1703,1)
        IF (ierr /= 0) THEN
          write(nulerr,*) 'READ_SPEC_GRIB: GRIBEX returned error code ',ierr
          CALL ABOR1 ('READ_SPEC_GRIB: error in GRIBEX')
        ENDIF
      ENDIF
    ENDDO

    IF (.NOT.llgrib) THEN
      CALL PBCLOSE(IUNITML,ierr)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_SPEC: PBCLOSE returned error code ',ierr
        CALL ABOR1 ('READ_SPEC: error in PBCLOSE')
      ENDIF
    ENDIF

!   Pack messages
    ii=0
    DO ja=1,NPRTRW
      DO jf=1,IS3D
        DO jm=1,YD_SPEC%numpp(ja)
          im=YD_SPEC%ms_proc(jm,ja)
          DO jn=im,YD_SPEC%nsmax
            DO jir=0,1
              jsg=YD_SPEC%nasm0g(im)+(jn-im)*2+jir
              ii=ii+1
              zbufr(ii)=zspecg(jsg,jf)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF

  ALLOCATE(zbufs(YD_SPEC%nspec2*IS3D*idone))

! Length of message from each proc
  ilens(1:idone)=YD_SPEC%nspec2*IS3D
  ilens(idone+1:NPRTRW)=0

  CALL GSTATS(690,0)
  CALL MPL_ALLTOALLV(&
   & PSENDBUF=zbufr,KSENDCOUNTS=ilenr,PRECVBUF=zbufs,KRECVCOUNTS=ilens,&
   & KCOMM=MPL_ALL_MS_COMM,CDSTRING='READ_SPEC:')  
  CALL GSTATS(690,1)

! Unpack messages
  ii=0
  DO jl=1,idone
    il=ilev+jl
    DO jf=1,IS3D
      DO js=1,YD_SPEC%nspec2
        ii=ii+1
        YD_SPEC%sp3d(il,js,jf)=zbufs(ii)
      ENDDO
    ENDDO
  ENDDO

  DEALLOCATE(zbufs)

  ilev=ilev+idone
ENDDO

DEALLOCATE(zbufr)
DEALLOCATE(ilens)
DEALLOCATE(zspecg)

! ------------------------------------------------------------------
! 2D arrays
! ------------------------------------------------------------------

IF (YD_SPEC%ns2d>0) THEN
  IF (MYSETW==NPRTRW) THEN
    ALLOCATE(zbufr(YD_SPEC%nspec2g*YD_SPEC%ns2d))
    ALLOCATE(zspecg(YD_SPEC%nspec2g,YD_SPEC%ns2d))

    il=0
    write(clev,'(I3.3)')il
    CL_CFILELEV=CD_CFILE//'L'//clev

!   Read fields
    IF(KSTEP == 1) THEN
      CALL GSTATS(1764,0)
      CALL PBOPEN(IUNITSL,CL_CFILELEV,'r',ierr)
      CALL GSTATS(1764,1)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_SPEC: PBOPEN returned error code ',ierr
        CALL ABOR1 ('READ_SPEC: error in PBOPEN')
      ENDIF
    ENDIF

    ibyte=nintlen*YD_SPEC%nspec2g
    DO jf=1,YD_SPEC%ns2d
      IF (.NOT.llgrib) THEN
        CALL PBREAD2(IUNITSL,zspecg(:,jf),NREALEN*yd_spec%nspec2g,ierr)
        IF (ierr < 0) THEN
          write(nulerr,*) 'READ_SPEC: PBREAD2 returned error code ',ierr
          CALL ABOR1 ('READ_SPEC: error in PBREAD2')
        ENDIF
      ELSE
        CALL GSTATS(1765,0)
        CALL PBGRIB(IUNITSL,igrib,ibyte,ilen,ierr)
        CALL GSTATS(1765,1)
        IF(ierr /= 0) THEN
          WRITE(nulerr,*)'READ_SPEC_GRIB: PBGRIB returned error code',ierr
          CALL ABOR1('READ_SPEC_GRIB: error in PBGRIB')
        ENDIF
        ilen = ilen/nintlen
        CALL GSTATS(1703,0)
        CALL GRIBEX(YL_GRIBH%nsec0,YL_GRIBH%nsec1,YL_GRIBH%nsec2sp, &
         & YL_GRIBH%rsec2,YL_GRIBH%nsec3,YL_GRIBH%rsec3,YL_GRIBH%nsec4sp, &
         & zspecg(:,jf),YD_SPEC%nspec2g,igrib,ilen,iword,'D',ierr)  
        CALL GSTATS(1703,1)
        IF (ierr /= 0) THEN
          write(nulerr,*) 'READ_SPEC_GRIB: GRIBEX returned error code ',ierr
          CALL ABOR1 ('READ_SPEC_GRIB: error in GRIBEX')
        ENDIF
      ENDIF
    ENDDO

    IF (.NOT.llgrib) THEN
      CALL PBCLOSE(IUNITSL,ierr)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_SPEC: PBCLOSE returned error code ',ierr
        CALL ABOR1 ('READ_SPEC: error in PBCLOSE')
      ENDIF
    ENDIF

!   Pack message
    ii=0
    DO ja=1,NPRTRW
      DO jf=1,YD_SPEC%ns2d
        DO jm=1,YD_SPEC%numpp(ja)
          im=YD_SPEC%ms_proc(jm,ja)
          DO jn=im,YD_SPEC%nsmax
            DO jir=0,1
              jsg=YD_SPEC%nasm0g(im)+(jn-im)*2+jir
              ii=ii+1
              zbufr(ii)=zspecg(jsg,jf)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    DEALLOCATE(zspecg)

!   Length of messages to send
    ilenr(:)=YD_SPEC%ns2d*ispec2l(:)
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
  ilen=YD_SPEC%nspec2*YD_SPEC%ns2d
  ALLOCATE(zbufs(ilen))

  CALL GSTATS(670,0)
  CALL MPL_SCATTERV(zbufs(1:ilen),NPRTRW,zbufr,ilenr,ioffr,&
   & KCOMM=MPL_ALL_MS_COMM,CDSTRING='READ_SPEC:')  
  CALL GSTATS(670,1)

  DEALLOCATE(zbufr)

! Unpack message
  ii=0
  DO jf=1,YD_SPEC%ns2d
    DO js=1,YD_SPEC%nspec2
      ii=ii+1
      YD_SPEC%sp2d(js,jf)=zbufs(ii)
    ENDDO
  ENDDO

  DEALLOCATE(zbufs)
ENDIF

DEALLOCATE(ispec2l)
DEALLOCATE(ilenr)
DEALLOCATE(ioffr)
IF (ALLOCATED(IGRIB)) DEALLOCATE(IGRIB)
IF (llgrib) THEN
  CALL deallocate_grib_header(YL_GRIBH)
ENDIF

IF (LHOOK) CALL DR_HOOK('READ_SPEC',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SPEC
