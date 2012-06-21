SUBROUTINE WRITE_SPEC_GRIB(CD_CFILE,YD_SPEC)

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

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

CHARACTER(LEN=*)  ,INTENT(IN)    :: CD_CFILE 
TYPE(SPECTRAL_FIELD),INTENT(IN)    :: YD_SPEC 
TYPE(GRIB_HEADER) :: YL_GRIB_HEAD
REAL(KIND=JPRB),ALLOCATABLE :: zspecg(:,:)

REAL(KIND=JPRB) :: zbuf(NFLEVLMX*NSPEC2MX)
INTEGER(KIND=JPIM) :: ISPINDX(NSPEC2MX)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
INTEGER(KIND=JPIM) :: ii,im,ITAG,irecv,ILREC,ioproc,ilen, &
 & ja,jb,IRECVLEV,ISPEC2RCV,iunit,iword,ierr, &
 & il,jsg,IA,IB,jf,jm,js,jn,jir,jl,jproc,JMN  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "pregrbenc.h"
END INTERFACE

#include "abor1.intfb.h"
#include "pe2set.intfb.h"

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('WRITE_SPEC_GRIB',0,ZHOOK_HANDLE)
IF (LELAM) CALL ABOR1(' WRITE_SPEC_GRIB: lelam case not implemented ')

ioproc=1

! Allocate work space
! -------------------
IF (myproc==ioproc) THEN
  ALLOCATE(igrib(YD_SPEC%nspec2g))
  CALL PBOPEN(iunit,CD_CFILE,'w',ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*)'WRITE_SPEC_GRIB: PBOPEN returned error code ',ierr
    CALL ABOR1 ('WRITE_SPEC_GRIB: error in PBOPEN')
  ENDIF
  CALL allocate_grib_header(YL_GRIB_HEAD)
ENDIF

! ------------------------------------------------------------------
! Do 2D arrays first
! ------------------------------------------------------------------

itag=MTAGDISTSP+YD_SPEC%ns3d+1

IF (myproc /= ioproc) THEN

! Store local array in communication buffer
! -----------------------------------------
  ii=0
  DO jf=1,YD_SPEC%ns2d
    DO jm=1,YD_SPEC%nump
      im=MYMS(jm)
      ilen=2*(YD_SPEC%nsmax-im+1)
      DO jn=0,ilen-1
        ii=ii+1
        js=YD_SPEC%nasm0(im)+jn
        zbuf(ii)=YD_SPEC%sp2d(js,jf)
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
  ALLOCATE(zspecg(YD_SPEC%nspec2g,YD_SPEC%ns2g))

! Receive local spectral arrays on processor ioproc
! ------------------------------------------------
  DO jproc=1,NPROC-1
    irecv=MOD(myproc+jproc,NPROC)
    IF (irecv==0) irecv=NPROC
    CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(irecv),KTAG=ITAG, &
     & KOUNT=ILREC,CDSTRING='WRITE_SPEC_GRIB:')  

    CALL PE2SET(irecv,IA,IB,ja,jb)
    ISPEC2RCV=0
    DO jm=1,YD_SPEC%numpp(ja)
      im=YD_SPEC%ms_proc(jm,ja)
      ilen=2*(YD_SPEC%nsmax-im+1)
      DO jn=0,ilen-1
        ISPEC2RCV=ISPEC2RCV+1
        ISPINDX(ISPEC2RCV)=YD_SPEC%nasm0g(im)+jn
      ENDDO
    ENDDO
    IF (ILREC /= YD_SPEC%ns2l(jb)*ISPEC2RCV) THEN
      WRITE(NULERR,*)'Lengths: ',ILREC,YD_SPEC%ns2l(jb)*ISPEC2RCV,irecv
      WRITE(NULERR,*)'index 2D: ',ILREC,YD_SPEC%ns2g,ISPEC2RCV
      CALL ABOR1('WRITE_SPEC_GRIB: RECEIVED MESSAGE WRONG LENGTH 2D')
    ENDIF

    ii=0
    DO jf=1,YD_SPEC%ns2l(jb)
      DO JMN=1,ISPEC2RCV
        ii=ii+1
        zspecg(ISPINDX(JMN),jf)=zbuf(ii)
      ENDDO
    ENDDO
  ENDDO

! Store local spectral arrays in global version
! ---------------------------------------------
  DO jf=1,YD_SPEC%ns2d
    DO jm=1,YD_SPEC%nump
      im=MYMS(jm)
      DO jir=0,1
        DO jn=im,YD_SPEC%nsmax
          jsg=YD_SPEC%nasm0g(im)+(jn-im)*2+jir
          js =YD_SPEC%nasm0 (im)+(jn-im)*2+jir
          zspecg(jsg,jf)=YD_SPEC%sp2d(js,jf)
        ENDDO
      ENDDO
    ENDDO
  ENDDO

! Write global array
! ------------------
  DO jf=1,YD_SPEC%ns2g
    CALL PREGRBENC(YD_SPEC%ngrib2(jf),1,'SH','SFC', &
     & YL_GRIB_HEAD%nsec0,YL_GRIB_HEAD%nsec1,YL_GRIB_HEAD%nsec2sp, &
     & YL_GRIB_HEAD%nsec3,YL_GRIB_HEAD%nsec4sp, &
     & zspecg(:,jf),KSMAX=YD_SPEC%nsmax)  

    CALL GSTATS(1704,0)
    CALL GRIBEX(YL_GRIB_HEAD%nsec0,YL_GRIB_HEAD%nsec1,YL_GRIB_HEAD%nsec2sp, &
     & YL_GRIB_HEAD%rsec2,YL_GRIB_HEAD%nsec3,YL_GRIB_HEAD%rsec3, &
     & YL_GRIB_HEAD%nsec4sp,zspecg(:,jf), &
     & YD_SPEC%nspec2g,igrib,YD_SPEC%nspec2g,iword,'C',ierr)  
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
  ALLOCATE(zspecg(YD_SPEC%nspec2g,YD_SPEC%nflevg))
ENDIF

! ------------------------------------------------------------------
! Then do 3D arrays...
! ------------------------------------------------------------------

DO jf=1,YD_SPEC%ns3d
  itag=MTAGDISTSP+jf
  IF (myproc /= ioproc) THEN

!   Store local arrays in communication buffer
!   ------------------------------------------
    ii=0
    DO jm=1,YD_SPEC%nump
      im=MYMS(jm)
      ilen=2*(YD_SPEC%nsmax-im+1)
      DO jn=0,ilen-1
        js=YD_SPEC%nasm0(im)+jn
        DO jl=1,YD_SPEC%nflevl
          ii=ii+1
          zbuf(ii)=YD_SPEC%sp3d(jl,js,jf)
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
      IRECVLEV=YD_SPEC%numll(jb)
      ISPEC2RCV=0
      DO jm=1,YD_SPEC%numpp(ja)
        im=YD_SPEC%ms_proc(jm,ja)
        ilen=2*(YD_SPEC%nsmax-im+1)
        DO jn=0,ilen-1
          ISPEC2RCV=ISPEC2RCV+1
          ISPINDX(ISPEC2RCV)=YD_SPEC%nasm0g(im)+jn
        ENDDO
      ENDDO
      IF (ILREC /= IRECVLEV*ISPEC2RCV) THEN
        WRITE(NULERR,*)'Lengths: ',ILREC,IRECVLEV*ISPEC2RCV,irecv
        CALL ABOR1('WRITE_SPEC_GRIB: RECEIVED MESSAGE WRONG LENGTH')
      ENDIF

      ii=0
      DO JMN=1,ISPEC2RCV
        DO JL=1,IRECVLEV
          IL=YD_SPEC%nptrll(jb)-1+JL
          ii=ii+1
          zspecg(ISPINDX(JMN),il)=zbuf(ii)
        ENDDO
      ENDDO
    ENDDO

!   Store local spectral array in global version
!   --------------------------------------------
    DO jl=1,YD_SPEC%nflevl
      il=MYLEVS(jl)
      DO jm=1,YD_SPEC%nump
        im=MYMS(jm)
        ilen=2*(YD_SPEC%nsmax-im+1)
        DO jn=0,ilen-1
          jsg=YD_SPEC%nasm0g(im)+jn
          js =YD_SPEC%nasm0 (im)+jn
          zspecg(jsg,il)=YD_SPEC%sp3d(jl,js,jf)
        ENDDO
      ENDDO
    ENDDO

!   Write global array
!   ------------------
    DO jl=1,YD_SPEC%nflevg
      CALL PREGRBENC(YD_SPEC%ngrib3(jf),jl,'SH','ML', &
       & YL_GRIB_HEAD%nsec0,YL_GRIB_HEAD%nsec1,YL_GRIB_HEAD%nsec2sp, &
       & YL_GRIB_HEAD%nsec3,YL_GRIB_HEAD%nsec4sp, &
       & zspecg(:,jl),KSMAX=YD_SPEC%nsmax)  

      CALL GSTATS(1704,0)
      CALL GRIBEX(YL_GRIB_HEAD%nsec0,YL_GRIB_HEAD%nsec1,YL_GRIB_HEAD%nsec2sp, &
       & YL_GRIB_HEAD%rsec2,YL_GRIB_HEAD%nsec3,YL_GRIB_HEAD%rsec3, &
       & YL_GRIB_HEAD%nsec4sp,zspecg(:,jl), &
       & YD_SPEC%nspec2g,igrib,YD_SPEC%nspec2g,iword,'C',ierr)  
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
  CALL deallocate_grib_header(YL_GRIB_HEAD)
ENDIF

IF (.NOT.LSYNCSTATS) CALL GSTATS(705,0)
CALL MPL_BARRIER(CDSTRING='WRITE_SPEC_GRIB:')
IF (.NOT.LSYNCSTATS) CALL GSTATS(705,1)

IF (LHOOK) CALL DR_HOOK('WRITE_SPEC_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SPEC_GRIB
