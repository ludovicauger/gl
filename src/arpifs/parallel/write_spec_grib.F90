SUBROUTINE WRITE_SPEC_GRIB(CDFILE,YDSPEC,CDMODE,KSECLOC)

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
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        Y.Tremolet    23-Aug-2004 Fix problem for very low resolution
!        Y.Tremolet    04-Nov-2004 Added optional mode for appending to file
!        Y.Tremolet    10-Nov-2004 Option to force ECMWF local GRIB definition
!        Y.Tremolet    22-Nov-2004 Change SFC fields into ML 1 (for MARS).
!        Y.Tremolet    30-Mar-2005 PREGRBENC -> PRESET_GRIB_HEAD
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
USE GRIB_HEADER_MIX
USE SPECTRAL_FIELDS_MOD
USE MPL_MODULE

IMPLICIT NONE

CHARACTER(LEN=*)    , INTENT(IN) :: CDFILE
TYPE(SPECTRAL_FIELD), INTENT(IN) :: YDSPEC
CHARACTER(LEN=1)  , OPTIONAL, INTENT(IN) :: CDMODE
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: KSECLOC(:)

TYPE(GRIB_HEADER) :: YLGRHEAD
REAL(KIND=JPRB),ALLOCATABLE :: zspecg(:,:)
REAL(KIND=JPRB) :: zbuf(NFLEVLMX*NSPEC2MX)
INTEGER(KIND=JPIM) :: ISPINDX(NSPEC2MX)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
INTEGER(KIND=JPIM) :: ii,im,ITAG,irecv,ILREC,ioproc,ilen, &
 & ja,jb,IRECVLEV,ISPEC2RCV,iunit,isize,iword,ierr, &
 & il,jsg,IA,IB,jf,jm,js,jn,jir,jl,jproc,JMN
CHARACTER(LEN=1) :: CLMODE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "pe2set.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRITE_SPEC_GRIB',0,ZHOOK_HANDLE)
IF (LELAM) CALL ABOR1(' WRITE_SPEC_GRIB: lelam case not implemented ')

ioproc=1

! Allocate work space
! -------------------
IF (myproc==ioproc) THEN
  CLMODE="w"
  IF (PRESENT(CDMODE)) CLMODE=CDMODE
  isize=YDSPEC%nspec2g+500
  ALLOCATE(igrib(isize))
  CALL PBOPEN(iunit,CDFILE,CLMODE,ierr)
  IF (ierr/=0) THEN
    write(nulerr,*)'WRITE_SPEC_GRIB: PBOPEN returned error code ',ierr
    write(nulerr,*)'WRITE_SPEC_GRIB: PBOPEN CDFILE=',CDFILE
    write(nulerr,*)'WRITE_SPEC_GRIB: PBOPEN CLMODE=',CLMODE
    CALL ABOR1('WRITE_SPEC_GRIB: error in PBOPEN')
  ENDIF
  CALL allocate_grib_header(YLGRHEAD)
ENDIF

! ------------------------------------------------------------------
! Do 2D arrays first
! ------------------------------------------------------------------

itag=MTAGDISTSP+YDSPEC%ns3d+1

IF (myproc /= ioproc) THEN

! Store local array in communication buffer
! -----------------------------------------
  ii=0
  DO jf=1,YDSPEC%ns2d
    DO jm=1,YDSPEC%nump
      im=MYMS(jm)
      ilen=2*(YDSPEC%nsmax-im+1)
      DO jn=0,ilen-1
        ii=ii+1
        js=YDSPEC%nasm0(im)+jn
        zbuf(ii)=YDSPEC%sp2d(js,jf)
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
  ALLOCATE(zspecg(YDSPEC%nspec2g,YDSPEC%ns2g))

! Receive local spectral arrays on processor ioproc
! ------------------------------------------------
  DO jproc=1,NPROC-1
    irecv=MOD(myproc+jproc,NPROC)
    IF (irecv==0) irecv=NPROC
    CALL MPL_RECV(zbuf,KSOURCE=NPRCIDS(irecv),KTAG=ITAG, &
     & KOUNT=ILREC,CDSTRING='WRITE_SPEC_GRIB:')

    CALL PE2SET(irecv,IA,IB,ja,jb)
    ISPEC2RCV=0
    DO jm=1,YDSPEC%numpp(ja)
      im=YDSPEC%ms_proc(jm,ja)
      ilen=2*(YDSPEC%nsmax-im+1)
      DO jn=0,ilen-1
        ISPEC2RCV=ISPEC2RCV+1
        ISPINDX(ISPEC2RCV)=YDSPEC%nasm0g(im)+jn
      ENDDO
    ENDDO
    IF (ILREC /= YDSPEC%ns2l(jb)*ISPEC2RCV) THEN
      WRITE(NULERR,*)'Lengths: ',ILREC,YDSPEC%ns2l(jb)*ISPEC2RCV,irecv
      WRITE(NULERR,*)'index 2D: ',ILREC,YDSPEC%ns2g,ISPEC2RCV
      CALL ABOR1('WRITE_SPEC_GRIB: RECEIVED MESSAGE WRONG LENGTH 2D')
    ENDIF

    ii=0
    DO jf=1,YDSPEC%ns2l(jb)
      DO JMN=1,ISPEC2RCV
        ii=ii+1
        zspecg(ISPINDX(JMN),jf)=zbuf(ii)
      ENDDO
    ENDDO
  ENDDO

! Store local spectral arrays in global version
! ---------------------------------------------
  DO jf=1,YDSPEC%ns2d
    DO jm=1,YDSPEC%nump
      im=MYMS(jm)
      DO jir=0,1
        DO jn=im,YDSPEC%nsmax
          jsg=YDSPEC%nasm0g(im)+(jn-im)*2+jir
          js =YDSPEC%nasm0 (im)+(jn-im)*2+jir
          zspecg(jsg,jf)=YDSPEC%sp2d(js,jf)
        ENDDO
      ENDDO
    ENDDO
  ENDDO

! Write global array
! ------------------
! MARS doesn't like spectral surface fields.
  DO jf=1,YDSPEC%ns2g
    IF (PRESENT(KSECLOC)) THEN
      CALL PRESET_GRIB_HEAD(YLGRHEAD,YDSPEC%ngrib2(jf),1,'SH','ML', &
       & PDATA=zspecg(:,jf),KSMAX=YDSPEC%nsmax,KSECLOC=KSECLOC)
    ELSE
      CALL PRESET_GRIB_HEAD(YLGRHEAD,YDSPEC%ngrib2(jf),1,'SH','ML', &
       & PDATA=zspecg(:,jf),KSMAX=YDSPEC%nsmax)
    ENDIF

    CALL GSTATS(1704,0)
    CALL GRIBEX(YLGRHEAD%nsec0,YLGRHEAD%nsec1,YLGRHEAD%nsec2sp, &
     & YLGRHEAD%rsec2,YLGRHEAD%nsec3,YLGRHEAD%rsec3, &
     & YLGRHEAD%nsec4sp,zspecg(:,jf), &
     & YDSPEC%nspec2g,igrib,isize,iword,'C',ierr)
    CALL GSTATS(1704,1)
    IF (ierr /= 0) THEN
      write(nulerr,*)'WRITE_SPEC_GRIB: GRIBEX 2D returned error code ',ierr
      CALL ABOR1('WRITE_SPEC_GRIB: error in GRIBEX 2D')
    ENDIF

    CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
    IF (ierr < 0) THEN
      write(nulerr,*)'WRITE_SPEC_GRIB: PBWRITE 2D returned error code ',ierr
      CALL ABOR1('WRITE_SPEC_GRIB: error in PBWRITE 2D')
    ENDIF
  ENDDO

! Release memory
! --------------
  DEALLOCATE(zspecg)
  ALLOCATE(zspecg(YDSPEC%nspec2g,YDSPEC%nflevg))
ENDIF

! ------------------------------------------------------------------
! Then do 3D arrays...
! ------------------------------------------------------------------

DO jf=1,YDSPEC%ns3d
  itag=MTAGDISTSP+jf
  IF (myproc /= ioproc) THEN

!   Store local arrays in communication buffer
!   ------------------------------------------
    ii=0
    DO jm=1,YDSPEC%nump
      im=MYMS(jm)
      ilen=2*(YDSPEC%nsmax-im+1)
      DO jn=0,ilen-1
        js=YDSPEC%nasm0(im)+jn
        DO jl=1,YDSPEC%nflevl
          ii=ii+1
          zbuf(ii)=YDSPEC%sp3d(jl,js,jf)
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
      IRECVLEV=YDSPEC%numll(jb)
      ISPEC2RCV=0
      DO jm=1,YDSPEC%numpp(ja)
        im=YDSPEC%ms_proc(jm,ja)
        ilen=2*(YDSPEC%nsmax-im+1)
        DO jn=0,ilen-1
          ISPEC2RCV=ISPEC2RCV+1
          ISPINDX(ISPEC2RCV)=YDSPEC%nasm0g(im)+jn
        ENDDO
      ENDDO
      IF (ILREC /= IRECVLEV*ISPEC2RCV) THEN
        WRITE(NULERR,*)'Lengths: ',ILREC,IRECVLEV*ISPEC2RCV,irecv
        CALL ABOR1('WRITE_SPEC_GRIB: RECEIVED MESSAGE WRONG LENGTH')
      ENDIF

      ii=0
      DO JMN=1,ISPEC2RCV
        DO JL=1,IRECVLEV
          IL=YDSPEC%nptrll(jb)-1+JL
          ii=ii+1
          zspecg(ISPINDX(JMN),il)=zbuf(ii)
        ENDDO
      ENDDO
    ENDDO

!   Store local spectral array in global version
!   --------------------------------------------
    DO jl=1,YDSPEC%nflevl
      il=MYLEVS(jl)
      DO jm=1,YDSPEC%nump
        im=MYMS(jm)
        ilen=2*(YDSPEC%nsmax-im+1)
        DO jn=0,ilen-1
          jsg=YDSPEC%nasm0g(im)+jn
          js =YDSPEC%nasm0 (im)+jn
          zspecg(jsg,il)=YDSPEC%sp3d(jl,js,jf)
        ENDDO
      ENDDO
    ENDDO

!   Write global array
!   ------------------
    DO jl=1,YDSPEC%nflevg
      IF (PRESENT(KSECLOC)) THEN
        CALL PRESET_GRIB_HEAD(YLGRHEAD,YDSPEC%ngrib3(jf),jl,'SH','ML', &
         & PDATA=zspecg(:,jf),KSMAX=YDSPEC%nsmax,KSECLOC=KSECLOC)
      ELSE
        CALL PRESET_GRIB_HEAD(YLGRHEAD,YDSPEC%ngrib3(jf),jl,'SH','ML', &
         & PDATA=zspecg(:,jf),KSMAX=YDSPEC%nsmax)
      ENDIF

      CALL GSTATS(1704,0)
      CALL GRIBEX(YLGRHEAD%nsec0,YLGRHEAD%nsec1,YLGRHEAD%nsec2sp, &
       & YLGRHEAD%rsec2,YLGRHEAD%nsec3,YLGRHEAD%rsec3, &
       & YLGRHEAD%nsec4sp,zspecg(:,jl), &
       & YDSPEC%nspec2g,igrib,isize,iword,'C',ierr)
      CALL GSTATS(1704,1)
      IF (ierr/=0) THEN
        write(nulerr,*)'WRITE_SPEC_GRIB: GRIBEX 3D returned error code ',ierr
        CALL ABOR1('WRITE_SPEC_GRIB: error in GRIBEX 3D')
      ENDIF

      CALL PBWRITE(iunit,igrib,iword*NINTLEN,ierr)
      IF (ierr<0) THEN
        write(nulerr,*)'WRITE_SPEC_GRIB: PBWRITE 3D returned error code ',ierr
        CALL ABOR1('WRITE_SPEC_GRIB: error in PBWRITE 3D')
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

! Close file
! ----------
  DEALLOCATE(igrib)
  CALL PBCLOSE(iunit,ierr)
  IF (ierr /= 0) THEN
    write(nulerr,*)'WRITE_SPEC_GRIB: PBCLOSE returned error code ',ierr
    CALL ABOR1('WRITE_SPEC_GRIB: error in PBCLOSE')
  ENDIF
  CALL deallocate_grib_header(YLGRHEAD)
ENDIF

IF (LHOOK) CALL DR_HOOK('WRITE_SPEC_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SPEC_GRIB
