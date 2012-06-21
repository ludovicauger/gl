SUBROUTINE READ_SPEC_GRIB(cfile,k3d,k2d,psp3d,psp2d)

!     Purpose.
!     --------
!       Read spectral fields from grib file and distributes them.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original : 30-01-01
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM, ONLY : NFLEVL   ,NFLEVG   ,NFLEVLMX ,NSMAX    ,&
                 & NSPEC2G  ,NSPEC2   ,NSPEC2MX ,NUMP
USE YOMCT0, ONLY : NPROC
USE YOMLAP, ONLY : NASM0    ,NASM0G   ,MYMS
USE YOMMP , ONLY : NPRCIDS  ,MYPROC   ,NUMPP    ,NPSURF   ,NPSP    ,&
                 & NPTRMS   ,NALLMS   ,NUMLL    ,NPTRLL   ,MYLEVS
USE YOMTAG, ONLY : MTAGDISTSP
USE YOMLUN, ONLY : NULOUT, NULERR
USE YOMMSC, ONLY : nintlen
USE MPL_MODULE
USE GRIB_HEADER_DEF

! ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=*), INTENT(IN) :: cfile
INTEGER_M,INTENT(IN) :: k3d,k2d
REAL_B,INTENT(OUT) :: psp3d(NFLEVL,NSPEC2,k3d)
REAL_B,INTENT(OUT) :: psp2d(NSPEC2,k2d)

REAL_B,ALLOCATABLE :: zspecg(:,:)

INTEGER_M, ALLOCATABLE :: igrib(:)
REAL_B :: zbuf(NFLEVLMX*NSPEC2MX)
INTEGER_M :: isg(NSPEC2G)
INTEGER_M :: ilen,itag,jl,jm,jn,jf,js,jproc,ii,isend,im,jir,&
           & ja,jb,ia,ib,il,jsg,iunit,ierr,ibyte,iword,ioproc
TYPE(grib_header) :: gribh

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

ioproc=1

! There might be a better way to do this all at once with non
! blocking communications but MPL doesn't allow for flexible use.

! Allocate work space
! -------------------
IF (myproc==ioproc) THEN
  ALLOCATE(igrib(NSPEC2G))
  CALL allocate_grib_header(gribh,NFLEVG)
  CALL PBOPEN(iunit,cfile,'r',ierr)
  IF(ierr /= 0) THEN
    WRITE(nulerr,*)'READ_SPEC_GRIB: PBOPEN returned error code',ierr
    CALL ABOR1('READ_SPEC_GRIB: error in PBOPEN')
  ENDIF
ENDIF

! ------------------------------------------------------------------
! Do 2D arrays first
! ------------------------------------------------------------------

itag=MTAGDISTSP+k3d+1

IF (myproc==ioproc) THEN

! Allocate work space
! -------------------
  ALLOCATE(zspecg(NSPEC2G,k2d))

! Read global array from file
! ---------------------------
  ibyte=nintlen*nspec2g
  DO jf=1,k2d
    CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
    IF(ierr /= 0) THEN
      WRITE(nulerr,*)'READ_SPEC_GRIB: PBGRIB returned error code',ierr
      CALL ABOR1('READ_SPEC_GRIB: error in PBGRIB')
    ENDIF
    ilen = ilen/nintlen
    CALL GRIBEX(gribh%nsec0,gribh%nsec1,gribh%nsec2sp, &
              & gribh%rsec2,gribh%nsec3,gribh%rsec3,gribh%nsec4, &
              & zspecg(:,jf),nspec2g,igrib,ilen,iword,'D',ierr)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'READ_SPEC_GRIB: GRIBEX returned error code ',ierr
      CALL ABOR1 ('READ_SPEC_GRIB: error in GRIBEX')
    ENDIF
  ENDDO

  DO jproc=1,NPROC-1
!   Pack data
!   ---------
    isend=MOD(MYPROC+jproc,NPROC)
    IF (isend==0) isend=NPROC
    CALL PE2SET(isend,ia,ib,ja,jb)
    ilen=0
    DO jm=1,NUMPP(ja)
      im=NALLMS(NPTRMS(ja)+jm-1)
      DO jir=0,1
        DO jn=im,NSMAX
          ilen=ilen+1
          isg(ilen)=NASM0G(im)+(jn-im)*2+jir
        ENDDO
      ENDDO
    ENDDO

    ii=0
    IF (NPSURF(jb) == 1) THEN
      DO jf=1,k2d
        DO js=1,ilen
          ii=ii+1
          zbuf(ii)=zspecg(isg(js),jf)
        ENDDO
      ENDDO
    ENDIF

!   Send data
!   ---------
    CALL MPL_SEND(zbuf,KDEST=NPRCIDS(isend), &
                & KTAG=itag,CDSTRING='READ_SPEC_GRIB:')
  ENDDO

! Move local data
! ---------------
  IF (NPSP == 1) THEN
    DO jf=1,k2d
      DO jm=1,NUMP
        im=MYMS(jm)
        DO jir=0,1
          DO jn=im,NSMAX
            jsg=NASM0G(im)+(jn-im)*2+jir
            js =NASM0 (im)+(jn-im)*2+jir
            psp2d(js,jf)=zspecg(jsg,jf)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF

! ------------------------------------------------------------------
ELSE    ! Other processors receive data
! ------------------------------------------------------------------

  CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(ioproc),KTAG=itag, &
           &    CDSTRING='READ_SPEC_GRIB:')

  ii=0
  IF (NPSP == 1) THEN
    DO jf=1,k2d
      DO jm=1,NUMP
        im=MYMS(jm)
        DO jir=0,1
          DO jn=im,NSMAX
            ii=ii+1
            js=NASM0(im)+(jn-im)*2+jir
            psp2d(js,jf)=zbuf(ii)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ENDIF

! Release memory
! --------------
IF (myproc==ioproc) THEN
  DEALLOCATE(zspecg)
  ALLOCATE(zspecg(NSPEC2G,NFLEVG))
ENDIF

DO jf=1,k3d

  itag=MTAGDISTSP+jf

  IF (myproc==ioproc) THEN

!   Read global array from file
!   ---------------------------
    ibyte=nintlen*nspec2g
    DO jl=1,NFLEVG
      CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
      IF(ierr /= 0) THEN
        WRITE(nulerr,*)'READ_SPEC_GRIB: PBGRIB returned error code',ierr
        CALL ABOR1('READ_SPEC_GRIB: error in PBGRIB')
      ENDIF
      ilen = ilen/nintlen
      CALL GRIBEX(gribh%nsec0,gribh%nsec1,gribh%nsec2sp, &
                & gribh%rsec2,gribh%nsec3,gribh%rsec3,gribh%nsec4, &
                & zspecg(:,jl),nspec2g,igrib,ilen,iword,'D',ierr)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_SPEC_GRIB: GRIBEX returned error code ',ierr
        CALL ABOR1 ('READ_SPEC_GRIB: error in GRIBEX')
      ENDIF
    ENDDO

    DO jproc=1,NPROC-1
!     Pack data
!     ---------
      isend=MOD(MYPROC+jproc,NPROC)
      IF (isend==0) isend=NPROC
      CALL PE2SET(isend,ia,ib,ja,jb)
      ilen=0
      DO jm=1,NUMPP(ja)
        im=NALLMS(NPTRMS(ja)+jm-1)
        DO jir=0,1
          DO jn=im,NSMAX
            ilen=ilen+1
            isg(ilen)=NASM0G(im)+(jn-im)*2+jir
          ENDDO
        ENDDO
      ENDDO

      ii=0
      DO js=1,ilen
        DO jl=1,NUMLL(jb)
          il=NPTRLL(jb)+jl-1
          ii=ii+1
          zbuf(ii)=zspecg(isg(js),il)
        ENDDO
      ENDDO

!     Send data
!     ---------
      CALL MPL_SEND(zbuf(1:ii),KDEST=NPRCIDS(isend), &
                  & KTAG=itag,CDSTRING='READ_SPEC_GRIB:')

    ENDDO

!   Move local data
!   ---------------
    DO jl=1,NFLEVL
      il=MYLEVS(jl)
      DO jm=1,NUMP
        im=MYMS(jm)
        DO jir=0,1
          DO jn=im,NSMAX
            jsg=NASM0G(im)+(jn-im)*2+jir
            js =NASM0 (im)+(jn-im)*2+jir
            psp3d(jl,js,jf)=zspecg(jsg,il)
          ENDDO
        ENDDO
      ENDDO
    ENDDO

! ------------------------------------------------------------------
  ELSE    ! Other processors receive data
! ------------------------------------------------------------------

    CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(ioproc),KTAG=itag, &
             &    CDSTRING='READ_SPEC_GRIB:')

    ii=0
    DO jm=1,NUMP
      im=MYMS(jm)
      DO jir=0,1
        DO jn=im,NSMAX
          js=NASM0(im)+(jn-im)*2+jir
          DO jl=1,NFLEVL
            ii=ii+1
            psp3d(jl,js,jf)=zbuf(ii)
        ENDDO
        ENDDO
      ENDDO
    ENDDO

  ENDIF

! Because there isn't enough memory for communication buffers...
  CALL MPL_BARRIER(CDSTRING='READ_SPEC_GRIB:')

ENDDO

! Release memory
! --------------
IF (myproc==ioproc) THEN
  DEALLOCATE(zspecg)
  DEALLOCATE(igrib)
  CALL PBCLOSE(iunit,ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*) 'READ_SPEC_GRIB: PBCLOSE returned error code ',ierr
    CALL ABOR1 ('READ_SPEC_GRIB: error in PBCLOSE')
  ENDIF
ENDIF

CALL MPL_BARRIER(CDSTRING='READ_SPEC_GRIB:')

RETURN
END SUBROUTINE READ_SPEC_GRIB
