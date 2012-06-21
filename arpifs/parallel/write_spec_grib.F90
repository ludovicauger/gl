SUBROUTINE WRITE_SPEC_GRIB(cfile,spec)

!     Purpose.
!     --------
!       Gather global versions of spectral arrays on one PE
!       and write it in grib file.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 29-01-01
!       21-05-02 Y.Tremolet: Use SPECTRAL_FIELD type.
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM, ONLY : NFLEVLMX ,NSPEC2MX
USE YOMCT0, ONLY : NPROC    ,LELAM
USE YOMLAP, ONLY : MYMS
USE YOMMP , ONLY : NPRCIDS  ,MYPROC   ,MYLEVS
USE YOMTAG, ONLY : MTAGDISTSP
USE YOMLUN, ONLY : NULERR
USE YOMMSC, ONLY : nintlen
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS
USE GRIB_HEADER_DEF
USE SPECTRAL_FIELDS

IMPLICIT NONE

CHARACTER(LEN=*), INTENT(IN) :: cfile
TYPE(SPECTRAL_FIELD), INTENT(IN) :: spec

TYPE(GRIB_HEADER) :: grib_head
REAL_B,ALLOCATABLE :: zspecg(:,:)

REAL_B :: zbuf(NFLEVLMX*NSPEC2MX)
INTEGER_M :: ISPINDX(NSPEC2MX)
INTEGER_M, ALLOCATABLE :: igrib(:)
INTEGER_M :: ii,im,ITAG,irecv,ILREC,ioproc,ilen, &
       & ja,jb,IRECVLEV,ISPEC2RCV,iunit,iword,ierr, &
       & il,jsg,IA,IB,jf,jm,js,jn,jir,jl,jproc,JMN

INTERFACE
#include "pregrbenc.h"
END INTERFACE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LELAM) CALL ABOR1(' WRITE_SPEC_GRIB: lelam case not implemented ')

ioproc=1

! Allocate work space
! -------------------
IF (myproc==ioproc) THEN
  ALLOCATE(igrib(spec%nspec2g))
  CALL PBOPEN(iunit,cfile,'w',ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*)'WRITE_SPEC_GRIB: PBOPEN returned error code ',ierr
    CALL ABOR1 ('WRITE_SPEC_GRIB: error in PBOPEN')
  ENDIF
  CALL allocate_grib_header(grib_head)
ENDIF

! ------------------------------------------------------------------
! Do 2D arrays first
! ------------------------------------------------------------------

itag=MTAGDISTSP+spec%ns3d+1

IF (myproc.ne.ioproc) THEN

! Store local array in communication buffer
! -----------------------------------------
  ii=0
  DO jf=1,spec%ns2d
    DO jm=1,spec%nump
      im=MYMS(jm)
      ilen=2*(spec%nsmax-im+1)
      DO jn=0,ilen-1
        ii=ii+1
        js=spec%nasm0(im)+jn
        zbuf(ii)=spec%sp2d(js,jf)
      ENDDO
    ENDDO
  ENDDO

! Send data to processor ioproc
! ----------------------------
  CALL MPL_SEND(zbuf(1:ii),KDEST=NPRCIDS(ioproc),KTAG=ITAG, &
              & CDSTRING='WRITE_SPEC_GRIB:')

! ------------------------------------------------------------------
ELSE    ! On processor ioproc
! ------------------------------------------------------------------

! Allocate work space
! -------------------
  ALLOCATE(zspecg(spec%nspec2g,spec%ns2g))

! Receive local spectral arrays on processor ioproc
! ------------------------------------------------
  DO jproc=1,NPROC-1
    irecv=MOD(myproc+jproc,NPROC)
    IF (irecv==0) irecv=NPROC
    CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(irecv),KTAG=ITAG, &
                & KOUNT=ILREC,CDSTRING='WRITE_SPEC_GRIB:')

    CALL PE2SET(irecv,IA,IB,ja,jb)
    ISPEC2RCV=0
    DO jm=1,spec%numpp(ja)
      im=spec%ms_proc(jm,ja)
      ilen=2*(spec%nsmax-im+1)
      DO jn=0,ilen-1
        ISPEC2RCV=ISPEC2RCV+1
        ISPINDX(ISPEC2RCV)=spec%nasm0g(im)+jn
      ENDDO
    ENDDO
    IF (ILREC /= spec%ns2l(jb)*ISPEC2RCV) THEN
      WRITE(NULERR,*)'Lengths: ',ILREC,spec%ns2l(jb)*ISPEC2RCV,irecv
      WRITE(NULERR,*)'index 2D: ',ILREC,spec%ns2g,ISPEC2RCV
      CALL ABOR1('WRITE_SPEC_GRIB: RECEIVED MESSAGE WRONG LENGTH 2D')
    ENDIF

    ii=0
    DO jf=1,spec%ns2l(jb)
      DO JMN=1,ISPEC2RCV
        ii=ii+1
        zspecg(ISPINDX(JMN),jf)=zbuf(ii)
      ENDDO
    ENDDO
  ENDDO

! Store local spectral arrays in global version
! ---------------------------------------------
  DO jf=1,spec%ns2d
    DO jm=1,spec%nump
      im=MYMS(jm)
      DO jir=0,1
        DO jn=im,spec%nsmax
          jsg=spec%nasm0g(im)+(jn-im)*2+jir
          js =spec%nasm0 (im)+(jn-im)*2+jir
          zspecg(jsg,jf)=spec%sp2d(js,jf)
        ENDDO
      ENDDO
    ENDDO
  ENDDO

! Write global array
! ------------------
  DO jf=1,spec%ns2g
    CALL PREGRBENC(spec%ngrib2(jf),1,'SH','SFC', &
       & grib_head%nsec0,grib_head%nsec1,grib_head%nsec2sp, &
       & grib_head%nsec3,grib_head%nsec4sp, &
       & zspecg(:,jf),KSMAX=spec%nsmax)

    CALL GSTATS(1704,0)
    CALL GRIBEX(grib_head%nsec0,grib_head%nsec1,grib_head%nsec2sp, &
              & grib_head%rsec2,grib_head%nsec3,grib_head%rsec3, &
              & grib_head%nsec4sp,zspecg(:,jf), &
              & spec%nspec2g,igrib,spec%nspec2g,iword,'C',ierr)
    CALL GSTATS(1704,1)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRITE_SPEC_GRIB: GRIBEX 2D returned error code ',ierr
      CALL ABOR1 ('WRITE_SPEC_GRIB: error in GRIBEX')
    ENDIF
    CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
    IF (ierr < 0) THEN
      write(nulerr,*) 'WRITE_SPEC_GRIB: PBWRITE 2D returned error code ',ierr
      CALL ABOR1 ('WRITE_SPEC_GRIB: error in PBWRITE')
    ENDIF
  ENDDO

! Release memory
! --------------
  DEALLOCATE(zspecg)
  ALLOCATE(zspecg(spec%nspec2g,spec%nflevg))
ENDIF

! ------------------------------------------------------------------
! Then do 3D arrays...
! ------------------------------------------------------------------

DO jf=1,spec%ns3d
  itag=MTAGDISTSP+jf
  IF (myproc.ne.ioproc) THEN

!   Store local arrays in communication buffer
!   ------------------------------------------
    ii=0
    DO jm=1,spec%nump
      im=MYMS(jm)
      ilen=2*(spec%nsmax-im+1)
      DO jn=0,ilen-1
        js=spec%nasm0(im)+jn
        DO jl=1,spec%nflevl
          ii=ii+1
          zbuf(ii)=spec%sp3d(jl,js,jf)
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
      IRECVLEV=spec%numll(jb)
      ISPEC2RCV=0
      DO jm=1,spec%numpp(ja)
        im=spec%ms_proc(jm,ja)
        ilen=2*(spec%nsmax-im+1)
        DO jn=0,ilen-1
          ISPEC2RCV=ISPEC2RCV+1
          ISPINDX(ISPEC2RCV)=spec%nasm0g(im)+jn
        ENDDO
      ENDDO
      IF (ILREC /= IRECVLEV*ISPEC2RCV) THEN
        WRITE(NULERR,*)'Lengths: ',ILREC,IRECVLEV*ISPEC2RCV,irecv
        CALL ABOR1('WRITE_SPEC_GRIB: RECEIVED MESSAGE WRONG LENGTH')
      ENDIF

      ii=0
      DO JMN=1,ISPEC2RCV
        DO JL=1,IRECVLEV
          IL=spec%nptrll(jb)-1+JL
          ii=ii+1
          zspecg(ISPINDX(JMN),il)=zbuf(ii)
        ENDDO
      ENDDO
    ENDDO

!   Store local spectral array in global version
!   --------------------------------------------
    DO jl=1,spec%nflevl
      il=MYLEVS(jl)
      DO jm=1,spec%nump
        im=MYMS(jm)
        ilen=2*(spec%nsmax-im+1)
        DO jn=0,ilen-1
          jsg=spec%nasm0g(im)+jn
          js =spec%nasm0 (im)+jn
          zspecg(jsg,il)=spec%sp3d(jl,js,jf)
        ENDDO
      ENDDO
    ENDDO

!   Write global array
!   ------------------
    DO jl=1,spec%nflevg
      CALL PREGRBENC(spec%ngrib3(jf),jl,'SH','ML', &
         & grib_head%nsec0,grib_head%nsec1,grib_head%nsec2sp, &
         & grib_head%nsec3,grib_head%nsec4sp, &
         & zspecg(:,jl),KSMAX=spec%nsmax)

      CALL GSTATS(1704,0)
      CALL GRIBEX(grib_head%nsec0,grib_head%nsec1,grib_head%nsec2sp, &
                & grib_head%rsec2,grib_head%nsec3,grib_head%rsec3, &
                & grib_head%nsec4sp,zspecg(:,jl), &
                & spec%nspec2g,igrib,spec%nspec2g,iword,'C',ierr)
      CALL GSTATS(1704,1)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'WRITE_SPEC_GRIB: GRIBEX returned error code ',ierr
        CALL ABOR1 ('WRITE_SPEC_GRIB: error in GRIBEX')
      ENDIF
      CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
      IF (ierr < 0) THEN
        write(nulerr,*) 'WRITE_SPEC_GRIB: PBWRITE returned error code ',ierr
        CALL ABOR1 ('WRITE_SPEC_GRIB: error in PBWRITE')
      ENDIF
    ENDDO
  ENDIF

! Because there isn't enough memory for communication buffers...
  IF (.NOT.LSYNCSTATS) CALL GSTATS(705,0)
  CALL MPL_BARRIER(CDSTRING='WRITE_SPEC_GRIB:')
  IF (.NOT.LSYNCSTATS) CALL GSTATS(705,1)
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
    write(nulerr,*) 'WRITE_SPEC_GRIB: PBCLOSE returned error code ',ierr
    CALL ABOR1 ('WRITE_SPEC_GRIB: error in PBCLOSE')
  ENDIF
  CALL deallocate_grib_header(grib_head)
ENDIF

IF (.NOT.LSYNCSTATS) CALL GSTATS(705,0)
CALL MPL_BARRIER(CDSTRING='WRITE_SPEC_GRIB:')
IF (.NOT.LSYNCSTATS) CALL GSTATS(705,1)

RETURN
END SUBROUTINE WRITE_SPEC_GRIB
