SUBROUTINE WRITE_SPEC(cdfile, YD_SPEC, ldfirst, LDGRIB,PFACTOR,PEXPO)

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
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        Y.Tremolet    30-Mar-2005 PREGRBENC -> PRESET_GRIB_HEAD
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN, ONLY: NULERR
USE YOMMSC, ONLY: NINTLEN, NREALEN
USE YOMCT0, ONLY: NPRTRW, LELAM
USE YOMMP , ONLY:  MYSETV, MYSETW
USE MPL_MODULE, ONLY : MPL_ALLTOALLV, MPL_GATHERV, MPL_ALL_MS_COMM
USE GRIB_HEADER_DEF, ONLY : GRIB_HEADER, ALLOCATE_GRIB_HEADER, &
                          & DEALLOCATE_GRIB_HEADER, PRESET_GRIB_HEAD
USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD

IMPLICIT NONE

CHARACTER(LEN=*)  ,INTENT(IN)    :: CDFILE 
TYPE(SPECTRAL_FIELD),INTENT(IN)    :: YD_SPEC 
LOGICAL           ,INTENT(IN)    :: LDFIRST 
LOGICAL ,OPTIONAL ,INTENT(IN)    :: LDGRIB
REAL(KIND=JPRB) ,OPTIONAL ,INTENT(IN) :: PFACTOR, PEXPO
TYPE(GRIB_HEADER) :: YL_GRIB_HEAD
REAL(KIND=JPRB), ALLOCATABLE :: zspecg(:,:), zbufs(:), zbufr(:), zfilter(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ispec2l(:), ilens(:), ioffs(:), ilenr(:), ioffr(:)
INTEGER(KIND=JPIM) :: jm, im, ilev, jlev, ii, jl, jf, jn, jir, jsg, ierr, il, js
INTEGER(KIND=JPIM) :: imaxlev, ileft, idone, iunit, ilen, iword, ja, ileng
CHARACTER(LEN=128) :: clfilelev
CHARACTER(LEN=3) :: clev
CHARACTER(LEN=1) :: clmode
LOGICAL :: llrecv, llgrib
REAL(KIND=JPRB) :: ZFACTOR, ZEXPOH
REAL(KIND=JPRB) :: ZHOOK_HANDLE


#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITE_SPEC',0,ZHOOK_HANDLE)
IF (LELAM) CALL ABOR1(' WRITE_SPEC: lelam case not implemented ')

IF (PRESENT(PFACTOR)) THEN
  ZFACTOR=PFACTOR
ELSE
  ZFACTOR=1.0_JPRB
ENDIF

IF (PRESENT(PEXPO)) THEN
  ZEXPOH=PEXPO/2.0_JPRB
ELSE
  ZEXPOH=1.0_JPRB
ENDIF

ALLOCATE(ZFILTER(0:YD_SPEC%nsmax))
IF (ZFACTOR /=1.0_JPRB) THEN
  DO JN=0,YD_SPEC%nsmax
    ZFILTER(JN)=1.0_JPRB/(1.0_JPRB+(ZFACTOR-1.0_JPRB)*((JN*(JN+1))**ZEXPOH/ &
     &            (YD_SPEC%nsmax*(YD_SPEC%nsmax+1))**ZEXPOH))
  ENDDO
ELSE
  ZFILTER(:)=1.0_JPRB
ENDIF

llgrib=.true.
IF (PRESENT(LDGRIB)) llgrib=LDGRIB

IF(LDFIRST) THEN
  CLMODE='w'
ELSE
  CLMODE='a'
ENDIF

IF (llgrib) THEN
  ALLOCATE(igrib(YD_SPEC%nspec2g+4000))
  CALL allocate_grib_header(YL_GRIB_HEAD)
ENDIF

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
  CALL GSTATS(1843,0)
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
  CALL GSTATS(1843,1)
  ileng=SUM(ilenr)
  IF (ileng/=YD_SPEC%nspec2g*YD_SPEC%ns3d .AND. llrecv) &
   & CALL ABOR1('WRITE_SPEC: wrong ileng value')  

  ALLOCATE(zbufr(ileng))

  CALL GSTATS(659,0)
  CALL MPL_ALLTOALLV(zbufs,ilens,zbufr,ilenr,&
   & KSENDDISPL=ioffs,KRECVDISPL=ioffr,KCOMM=MPL_ALL_MS_COMM,&
   & CDSTRING='WRITE_SPEC:')  
  CALL GSTATS(659,1)

  DEALLOCATE(zbufs)

  IF (llrecv) THEN
    ii=0
    DO ja=1,NPRTRW
      DO jf=1,YD_SPEC%ns3d
        DO jm=1,YD_SPEC%numpp(ja)
          im=YD_SPEC%ms_proc(jm,ja)
          DO jn=im,YD_SPEC%nsmax
            
            DO jir=0,1
              jsg=YD_SPEC%nasm0g(im)+(jn-im)*2+jir
              ii=ii+1
              zspecg(jsg,jf)=zbufr(ii)*zfilter(jn)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    IF (ii/=YD_SPEC%ns3d*YD_SPEC%nspec2g) &
     & CALL ABOR1('WRITE_SPEC: received messages wrong length')  

    il=YD_SPEC%nptrll(MYSETV)+ilev+MYSETW-1
    write(clev,'(I3.3)')il
    clfilelev=cdfile//'L'//clev

!   Write fields
    CALL GSTATS(1743,0)
    CALL PBOPEN(iunit,clfilelev,clmode,ierr)
    CALL GSTATS(1743,1)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRITE_SPEC: PBOPEN returned error code ',ierr
      CALL ABOR1 ('WRITE_SPEC: error in PBOPEN')
    ENDIF

    DO jf=1,YD_SPEC%ns3d
      IF (.NOT.llgrib) THEN
        CALL PBWRITE(iunit,zspecg(:,jf),NREALEN*yd_spec%nspec2g,ierr)
        IF (ierr < 0) THEN
          write(nulerr,*) 'WRITE_SPEC: PBWRITE returned error code ',ierr
          CALL ABOR1 ('WRITE_SPEC: error in PBWRITE')
        ENDIF
      ELSE
        CALL PRESET_GRIB_HEAD(YL_GRIB_HEAD,YD_SPEC%ngrib3(jf),il,'SH','ML', &
                            & PDATA=zspecg(:,jf),KSMAX=YD_SPEC%nsmax)  
        CALL GSTATS(1704,0)
        CALL GRIBEX(YL_GRIB_HEAD%nsec0,YL_GRIB_HEAD%nsec1,YL_GRIB_HEAD%nsec2sp, &
         & YL_GRIB_HEAD%rsec2,YL_GRIB_HEAD%nsec3,YL_GRIB_HEAD%rsec3, &
         & YL_GRIB_HEAD%nsec4sp,zspecg(:,jf), &
         & YD_SPEC%nspec2g,igrib,SIZE(igrib),iword,'C',ierr)  
        CALL GSTATS(1704,1)
        IF (ierr /= 0) THEN
          write(nulerr,*) 'WRITE_SPEC_GRIB: GRIBEX returned error code ',ierr
          CALL ABOR1 ('WRITE_SPEC_GRIB: error in GRIBEX')
        ENDIF

        CALL GSTATS(1743,0)
        CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
        CALL GSTATS(1743,1)
        IF (ierr < 0) THEN
          write(nulerr,*) 'WRITE_SPEC: PBWRITE returned error code ',ierr
          CALL ABOR1 ('WRITE_SPEC: error in PBWRITE')
        ENDIF
      ENDIF
    ENDDO

    CALL GSTATS(1743,0)
    CALL PBCLOSE(iunit,ierr)
    CALL GSTATS(1743,1)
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

  CALL GSTATS(659,0)
  CALL MPL_GATHERV(PSENDBUF=zbufs(1:ilen),KROOT=NPRTRW,PRECVBUF=zbufr, &
   & KRECVCOUNTS=ilenr,KRECVDISPL=ioffr,KCOMM=MPL_ALL_MS_COMM, &
   & CDSTRING='WRITE_SPEC')  
  CALL GSTATS(659,1)

  DEALLOCATE(zbufs)

  IF (MYSETW==NPRTRW) THEN
    ALLOCATE(zspecg(YD_SPEC%nspec2g,YD_SPEC%ns2d))

    ii=0
    DO ja=1,NPRTRW
      DO jf=1,YD_SPEC%ns2d
        DO jm=1,YD_SPEC%numpp(ja)
          im=YD_SPEC%ms_proc(jm,ja)
          DO jn=im,YD_SPEC%nsmax
            DO jir=0,1
              jsg=YD_SPEC%nasm0g(im)+(jn-im)*2+jir
              ii=ii+1
              zspecg(jsg,jf)=zbufr(ii)*zfilter(jn)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    il=0
    write(clev,'(I3.3)')il
    clfilelev=cdfile//'L'//clev

!   Write fields
    CALL GSTATS(1743,0)
    CALL PBOPEN(iunit,clfilelev,clmode,ierr)
    CALL GSTATS(1743,1)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRITE_SPEC: PBOPEN returned error code ',ierr
      CALL ABOR1 ('WRITE_SPEC: error in PBOPEN')
    ENDIF

    DO jf=1,YD_SPEC%ns2d
      IF (.NOT.llgrib) THEN
        CALL PBWRITE(iunit,zspecg(:,jf),NREALEN*yd_spec%nspec2g,ierr)
        IF (ierr < 0) THEN
          write(nulerr,*) 'WRITE_SPEC: PBWRITE returned error code ',ierr
          CALL ABOR1 ('WRITE_SPEC: error in PBWRITE')
        ENDIF
      ELSE
        CALL PRESET_GRIB_HEAD(YL_GRIB_HEAD,YD_SPEC%ngrib2(jf),1,'SH','SFC', &
                            & PDATA=zspecg(:,jf),KSMAX=YD_SPEC%nsmax)  
        CALL GSTATS(1704,0)
        CALL GRIBEX(YL_GRIB_HEAD%nsec0,YL_GRIB_HEAD%nsec1,YL_GRIB_HEAD%nsec2sp, &
         & YL_GRIB_HEAD%rsec2,YL_GRIB_HEAD%nsec3,YL_GRIB_HEAD%rsec3, &
         & YL_GRIB_HEAD%nsec4sp,zspecg(:,jf), &
         & YD_SPEC%nspec2g,igrib,SIZE(igrib),iword,'C',ierr)  
        CALL GSTATS(1704,1)
        IF (ierr /= 0) THEN
          write(nulerr,*) 'WRITE_SPEC_GRIB: GRIBEX 2D returned error code ',ierr
          CALL ABOR1 ('WRITE_SPEC_GRIB: error in GRIBEX')
        ENDIF
        CALL GSTATS(1743,0)
        CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
        CALL GSTATS(1743,1)

        IF (ierr < 0) THEN
          write(nulerr,*) 'WRITE_SPEC: PBWRITE returned error code ',ierr
          CALL ABOR1 ('WRITE_SPEC: error in PBWRITE')
        ENDIF
      ENDIF
    ENDDO

    CALL GSTATS(1743,0)
    CALL PBCLOSE(iunit,ierr)
    CALL GSTATS(1743,1)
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
DEALLOCATE(ZFILTER)
IF (llgrib) THEN
  DEALLOCATE(igrib)
  CALL deallocate_grib_header(YL_GRIB_HEAD)
ENDIF

IF (LHOOK) CALL DR_HOOK('WRITE_SPEC',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SPEC
