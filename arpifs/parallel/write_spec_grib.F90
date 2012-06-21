SUBROUTINE WRITE_SPEC_GRIB(cfile,grib_head,ktype,k3d,k2d,psp3,psp2)

!     Purpose.
!     --------
!       Gather global versions of spectral arrays on one PE
!       and write it in grib file. If the resolution defined in the
!       grib header is different from the model resolution the fields
!       are truncated to that resolution.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 29-01-01
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM, ONLY : NFLEVL   ,NFLEVG   ,NFLEVLMX ,NSMAX    ,&
                 & NSPEC2   ,NSPEC2MX ,NUMP
USE YOMCT0, ONLY : NPROC
USE YOMLAP, ONLY : NASM0    ,MYMS
USE YOMMP , ONLY : NPRCIDS  ,MYPROC   ,NUMPP    ,NPSURF   ,NPSP     , &
                 & NPTRMS   ,NALLMS   ,NUMLL    ,NPTRLL   ,MYLEVS
USE YOMTAG, ONLY : MTAGDISTSP
USE YOMLUN, ONLY : NULERR
USE YOMMSC, ONLY : nintlen
USE MPL_MODULE
USE GRIB_HEADER_DEF

IMPLICIT NONE

CHARACTER(LEN=*), INTENT(IN) :: cfile
TYPE(GRIB_HEADER), INTENT(INOUT) :: grib_head
INTEGER_M, INTENT(IN) :: k3d,k2d,ktype(0:k3d)
REAL_B, INTENT(IN) :: psp3(NFLEVL,NSPEC2,k3d)
REAL_B, INTENT(IN) :: psp2(NSPEC2,k2d)

REAL_B,ALLOCATABLE :: zspecg(:,:)
INTEGER_M,ALLOCATABLE :: i0traj(:)

REAL_B :: zbuf(NFLEVLMX*NSPEC2MX)
INTEGER_M :: ISPINDX(NSPEC2MX)
INTEGER_M, ALLOCATABLE :: igrib(:)
INTEGER_M :: ii,im,ITAG,irecv,ILREC,ismax,ispec2g,ioproc, &
       & ja,jb,IRECVLEV,IRECVNUMP,ISPEC2RCV,iunit,iword,ierr, &
       & il,jsg,IA,IB,jf,jm,js,jn,jir,jl,jproc,JMN

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

ismax=grib_head%nsec2sp(2)
ispec2g=(ismax+1)*(ismax+2)
ioproc=1

IF (ismax>NSMAX) THEN
  write(nulerr,*)'WRITE_GRIB: wrong resolution ',ismax
  CALL ABOR1('WRITE_GRIB: wrong resolution')
ENDIF

! Allocate work space
! -------------------
IF (myproc==ioproc) THEN
  ALLOCATE(i0traj(0:ismax))
  DO jm=0,ismax
    i0traj(jm)=2*(ismax+1)*jm - jm*(jm-1) + 1
  ENDDO
  ALLOCATE(igrib(ispec2g))
  CALL PBOPEN(iunit,cfile,'w',ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*) 'WRITE_GRIB: PBOPEN returned error code ',ierr
    CALL ABOR1 ('WRITE_GRIB: error in PBOPEN')
  ENDIF
ENDIF

! ------------------------------------------------------------------
! Do 2D arrays first
! ------------------------------------------------------------------

itag=MTAGDISTSP+k3d+1

IF (myproc.ne.ioproc) THEN

! Store local array in communication buffer
! -----------------------------------------
  ii=0
  IF (NPSP == 1) THEN
    DO jf=1,k2d
      DO jm=1,NUMP
        im=MYMS(jm)
        DO jir=0,1
          DO jn=im,ismax
            ii=ii+1
            js=NASM0(im)+(jn-im)*2+jir
            zbuf(ii)=psp2(js,jf)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF

! Send data to processor ioproc
! ----------------------------
  CALL MPL_SEND(zbuf(1:ii),KDEST=NPRCIDS(ioproc),KTAG=ITAG, &
              & CDSTRING='WRITE_SPEC_GRIB:')

! ------------------------------------------------------------------
ELSE    ! On processor ioproc
! ------------------------------------------------------------------

! Allocate work space
! -------------------
  ALLOCATE(zspecg(ispec2g,k2d))

! Receive local spectral arrays on processor ioproc
! ------------------------------------------------
  DO jproc=1,NPROC-1
    irecv=MOD(myproc+jproc,NPROC)
    IF (irecv==0) irecv=NPROC
    CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(irecv),KTAG=ITAG, &
                & KOUNT=ILREC,CDSTRING='WRITE_SPEC_GRIB:')

    CALL PE2SET(irecv,IA,IB,ja,jb)
    IRECVLEV=NUMLL(jb)
    IRECVNUMP=NUMPP(ja)
    ISPEC2RCV=0
    DO jm=1,IRECVNUMP
      IM=NALLMS(NPTRMS(ja)-1+jm)
      DO JIR=0,1
        DO JN=IM,ismax
          ISPEC2RCV=ISPEC2RCV+1
          ISPINDX(ISPEC2RCV)=i0traj(IM)+(JN-IM)*2+JIR
        ENDDO
      ENDDO
    ENDDO
    IF (ILREC /= k2d*NPSURF(jb)*ISPEC2RCV) THEN
      WRITE(NULERR,*)'Lengths: ',ILREC,k2d*NPSURF(jb)*ISPEC2RCV,irecv
      WRITE(NULERR,*)'index 2D: ',ILREC,k2d,NPSURF(jb),ISPEC2RCV
      CALL ABOR1('WRITE_SPEC_GRIB: RECEIVED MESSAGE WRONG LENGTH 2D')
    ENDIF

    ii=0
    IF (NPSURF(jb) == 1) THEN
      DO jf=1,k2d
        DO JMN=1,ISPEC2RCV
          ii=ii+1
          zspecg(ISPINDX(JMN),jf)=zbuf(ii)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

! Store local spectral arrays in global version
! ---------------------------------------------
  IF (NPSP == 1) THEN
    DO jf=1,k2d
      DO jm=1,NUMP
        im=MYMS(jm)
        DO jir=0,1
          DO jn=im,ismax
            jsg=i0traj(im)+(jn-im)*2+jir
            js =NASM0 (im)+(jn-im)*2+jir
            zspecg(jsg,jf)=psp2(js,jf)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF

! Write global array
! ------------------
  grib_head%nsec1(8)=1
  grib_head%nsec1(9)=1
  DO jf=1,k2d
    grib_head%nsec1(6)=ktype(0)
    CALL GRIBEX(grib_head%nsec0,grib_head%nsec1,grib_head%nsec2sp, &
              & grib_head%rsec2,grib_head%nsec3,grib_head%rsec3, &
              & grib_head%nsec4,zspecg(:,jf), &
              & ispec2g,igrib,ispec2g,iword,'C',ierr)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRITE_SPEC_GRIB: GRIBEX 2D returned error code ',ierr
      CALL ABOR1 ('WRITE_SPEC_GRIB: error in GRIBEX')
    ENDIF
    CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
    IF (ierr < 0) THEN
      write(nulerr,*) 'WRITE_GRIB: PBWRITE 2D returned error code ',ierr
      CALL ABOR1 ('WRITE_GRIB: error in PBWRITE')
    ENDIF
  ENDDO

! Release memory
! --------------
  DEALLOCATE(zspecg)
  ALLOCATE(zspecg(ispec2g,NFLEVG))
ENDIF

! ------------------------------------------------------------------
! Then do 3D arrays...
! ------------------------------------------------------------------

DO jf=1,k3d
  itag=MTAGDISTSP+jf
  IF (myproc.ne.ioproc) THEN

!   Store local arrays in communication buffer
!   ------------------------------------------

!   For now, this is called with the trajectory array which could
!   be done in a more efficient way but when this work is finished
!   it should be called directly with SPA3 and SPA2.

    ii=0
    DO jm=1,NUMP
      im=MYMS(jm)
      DO jir=0,1
        DO jn=im,ismax
          js=NASM0(im)+(jn-im)*2+jir
          DO jl=1,NFLEVL
            ii=ii+1
            zbuf(ii)=psp3(jl,js,jf)
          ENDDO
        ENDDO
      ENDDO
    ENDDO

!   Send data to processor ioproc
!   ----------------------------
    CALL MPL_SEND(zbuf(1:ii),KDEST=NPRCIDS(ioproc),KTAG=ITAG, &
                & CDSTRING='WRITE_SPEC_GRIB:')

! ------------------------------------------------------------------
  ELSE    ! On processor ioproc
! ------------------------------------------------------------------

!   Receive local spectral arrays on processor ioproc
!   ------------------------------------------------
    DO jproc=1,NPROC-1
      irecv=MOD(myproc+jproc,NPROC)
      if (irecv==0) irecv=NPROC
      CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(irecv),KTAG=ITAG, &
                  & KOUNT=ILREC,CDSTRING='WRITE_SPEC_GRIB:')

      CALL PE2SET(irecv,IA,IB,ja,jb)
      IRECVLEV=NUMLL(jb)
      IRECVNUMP=NUMPP(ja)
      ISPEC2RCV=0
      DO jm=1,IRECVNUMP
        IM=NALLMS(NPTRMS(ja)-1+jm)
        DO JIR=0,1
          DO JN=IM,ismax
            ISPEC2RCV=ISPEC2RCV+1
            ISPINDX(ISPEC2RCV)=i0traj(IM)+(JN-IM)*2+JIR
          ENDDO
        ENDDO
      ENDDO
      IF (ILREC /= IRECVLEV*ISPEC2RCV) THEN
        WRITE(NULERR,*)'Lengths: ',ILREC,IRECVLEV*ISPEC2RCV,irecv
        CALL ABOR1('WRITE_SPEC_GRIB: RECEIVED MESSAGE WRONG LENGTH')
      ENDIF

      ii=0
      DO JMN=1,ISPEC2RCV
        DO JL=1,IRECVLEV
          IL=NPTRLL(jb)-1+JL
          ii=ii+1
          zspecg(ISPINDX(JMN),il)=zbuf(ii)
        ENDDO
      ENDDO
    ENDDO

!   Store local spectral array in global version
!   --------------------------------------------
    DO jl=1,NFLEVL
      il=MYLEVS(jl)
      DO jm=1,NUMP
        im=MYMS(jm)
        DO jir=0,1
          DO jn=im,ismax
            jsg=i0traj(im)+(jn-im)*2+jir
            js =NASM0 (im)+(jn-im)*2+jir
            zspecg(jsg,il)=psp3(jl,js,jf)
          ENDDO
        ENDDO
      ENDDO
    ENDDO

!   Write global array
!   ------------------
    grib_head%nsec1(6)=ktype(jf)
    DO jl=1,NFLEVG
      grib_head%nsec1(8)=jl
      grib_head%nsec1(9)=jl
      CALL GRIBEX(grib_head%nsec0,grib_head%nsec1,grib_head%nsec2sp, &
                & grib_head%rsec2,grib_head%nsec3,grib_head%rsec3, &
                & grib_head%nsec4,zspecg(:,jl), &
                & ispec2g,igrib,ispec2g,iword,'C',ierr)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'WRITE_SPEC_GRIB: GRIBEX returned error code ',ierr
        CALL ABOR1 ('WRITE_SPEC_GRIB: error in GRIBEX')
      ENDIF
      CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
      IF (ierr < 0) THEN
        write(nulerr,*) 'WRITE_GRIB: PBWRITE returned error code ',ierr
        CALL ABOR1 ('WRITE_GRIB: error in PBWRITE')
      ENDIF
    ENDDO
  ENDIF

! Because there isn't enough memory for communication buffers...
  CALL MPL_BARRIER(CDSTRING='WRITE_SPEC_GRIB:')
ENDDO

! Release memory
! --------------
IF (myproc==ioproc) THEN
  DEALLOCATE(zspecg)
  DEALLOCATE(i0traj)

! Close file
! ----------
  DEALLOCATE(igrib)
  CALL PBCLOSE(iunit,ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*) 'WRITE_SPEC_GRIB: PBCLOSE returned error code ',ierr
    CALL ABOR1 ('WRITE_SPEC_GRIB: error in PBCLOSE')
  ENDIF
ENDIF

CALL MPL_BARRIER(CDSTRING='WRITE_SPEC_GRIB:')

RETURN
END SUBROUTINE WRITE_SPEC_GRIB
