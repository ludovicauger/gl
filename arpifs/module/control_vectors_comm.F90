MODULE CONTROL_VECTORS_COMM

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   02-10-28
!     C.Fischer  03-03-06  Aladin spectral treatment added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0,  ONLY: NPROC, NPRTRV, NPRTRW, LELAM
USE YOMDIM,  ONLY: NFLEVL, NFLEVG
USE YOMMP ,  ONLY: MYPROC, NPTRLL, NUMLL
USE YOMDIMO, ONLY: NOBTOVG, NOBTOVBP
USE YOMCVA,  ONLY: NVATOVV
USE YOMTVRAD,ONLY: NVATOVOFF
USE YOMTAG , ONLY: MT_DISTRIBUTED_VECTOR
USE YOMLUN,  ONLY: NULOUT
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS
USE MPL_MODULE

IMPLICIT NONE
PRIVATE
PUBLIC SCATTER_CTLVEC, GATHER_CTLVEC, ALLGATHER_CTLVEC, &
 & ALLGATHER_CVSECTION, SET_CVSECTION, GET_CVINDEX  

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE SCATTER_CTLVEC(cv, kproc, pcv)

!     Purpose.
!     --------
!       Distribute control variable from one PE.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 02-08-07
! ----------------------------------------------

TYPE(control_vector), INTENT(INOUT) :: cv
INTEGER(KIND=JPIM), INTENT(IN) :: kproc
REAL(KIND=JPRB), INTENT(IN) :: pcv(:)

REAL(KIND=JPRB), ALLOCATABLE :: zbuf(:)
INTEGER(KIND=JPIM) :: ilens(NPROC),idisps(NPROC),ilenr,ileng,jp
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "pe2set.intfb.h"
#include "set2pe.intfb.h"

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:SCATTER_CTLVEC',0,ZHOOK_HANDLE)
CALL GSTATS(254,0)
CALL GSTATS(1838,0)
IF (myproc==kproc) THEN
  IF (SIZE(pcv)/=cv%nsizeg) CALL ABOR1('SCATTER_CTLVEC: pcv wrong size')
ENDIF

! Set indices and allocate buffer
! -------------------------------
CALL get_cvlengths(cv, ilens)
idisps(1)=0
DO jp=2,NPROC
  idisps(jp)=idisps(jp-1)+ilens(jp-1)
ENDDO
ilenr=cv%nsizel

ileng=SUM(ilens(:))  ! ileng is NOT cv%nsizeg because LAM and PARAM var are duplicated.
!?cf I don't understand this comment for the LAM ?
IF (myproc==kproc) THEN
  ALLOCATE(zbuf(ileng))
ELSE
  ALLOCATE(zbuf(1))
ENDIF

! Pack data on root processor
! ---------------------------
IF (myproc==kproc) CALL pack_cv(cv,cv%nsizeg,pcv,ileng,zbuf)

! Exchange data
! -------------
CALL MPL_SCATTERV(precvbuf=cv%data,kroot=kproc,psendbuf=zbuf,&
 & ksendcounts=ilens,cdstring='control_vectors_comm:')  

DEALLOCATE(zbuf)
CALL GSTATS(1838,1)
CALL GSTATS(254,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:SCATTER_CTLVEC',1,ZHOOK_HANDLE)
END SUBROUTINE SCATTER_CTLVEC

! ------------------------------------------------------------------

SUBROUTINE GATHER_CTLVEC(cv, kproc, pcv)

!     Purpose.
!     --------
!       Gather control variable on one PE.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 02-08-07
! ----------------------------------------------

TYPE(control_vector), INTENT(IN) :: cv
INTEGER(KIND=JPIM), INTENT(IN) :: kproc
REAL(KIND=JPRB), INTENT(OUT) :: pcv(:)

REAL(KIND=JPRB), ALLOCATABLE :: zbuf(:)
INTEGER(KIND=JPIM) :: ilenr(NPROC),ileng
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GATHER_CTLVEC',0,ZHOOK_HANDLE)
CALL GSTATS(661,0)
IF (myproc==kproc) THEN
  IF (SIZE(pcv)/=cv%nsizeg) CALL ABOR1('GATHER_CTLVEC: pcv wrong size')
ENDIF

! Allocate receive buffer
! -----------------------
CALL get_cvlengths(cv, ilenr)
ileng=SUM(ilenr(:))
IF (myproc==kproc) THEN
  ALLOCATE(zbuf(ileng))
ELSE
  ALLOCATE(zbuf(1))
ENDIF

! Exchange data
! -------------
CALL MPL_GATHERV(PSENDBUF=cv%data, KROOT=kproc, PRECVBUF=zbuf, &
 & KRECVCOUNTS=ilenr, KCOMM=MPL_COMM,CDSTRING='GATHER_CTLVEC:')  

! Unpack data on root processor
! -----------------------------
IF (myproc==kproc) THEN
  CALL unpack_cv(cv,ileng,zbuf,cv%nsizeg,pcv)
ENDIF
DEALLOCATE(zbuf)
CALL GSTATS(661,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GATHER_CTLVEC',1,ZHOOK_HANDLE)
END SUBROUTINE GATHER_CTLVEC

! ------------------------------------------------------------------

SUBROUTINE ALLGATHER_CTLVEC(cv, pcv)

TYPE(control_vector), INTENT(IN) :: cv
REAL(KIND=JPRB), INTENT(OUT) :: pcv(:)

REAL(KIND=JPRB), ALLOCATABLE :: zbuf(:)
INTEGER(KIND=JPIM) :: ilenr(NPROC),ileng,ilens
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

! This routine is not used in 4DVAR.

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:ALLGATHER_CTLVEC',0,ZHOOK_HANDLE)
CALL GSTATS(251,0)

IF (SIZE(pcv)/=cv%nsizeg) CALL ABOR1('ALLGATHER_CTLVEC: pcv wrong size')

! Setup indices and buffers
! -------------------------
CALL get_cvlengths(cv,ilenr)
ilens=cv%nsizel
ileng=SUM(ilenr(:))   ! ileng is NOT cv%nsizeg because LAM and PARAM var are duplicated.
!?cf I don't understand this comment for the LAM ?
ALLOCATE(zbuf(ileng))

! Exchange data
! -------------
CALL MPL_ALLGATHERV(PSENDBUF=cv%data,PRECVBUF=zbuf,KRECVCOUNTS=ilenr,&
 & CDSTRING='control_vectors_comm')  

! Unpack data
! -----------
CALL unpack_cv(cv,ileng,zbuf,cv%nsizeg,pcv)
DEALLOCATE(zbuf)
CALL GSTATS(251,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:ALLGATHER_CTLVEC',1,ZHOOK_HANDLE)
END SUBROUTINE ALLGATHER_CTLVEC

! ------------------------------------------------------------------

SUBROUTINE ALLGATHER_CVSECTION(cv, psec, kstart, kend)

!     Purpose.
!     --------
!       Gather part of the control variable on all PEs.
!       Replaces DVSECTION with a name that makes it explicit
!       that this is an expensive function.

!     Author.
!     -------
!       Yannick Tremolet

!     Modifications.
!     --------------
!       Original  : 02-08-12
! ----------------------------------------------

TYPE(control_vector), INTENT(IN) :: cv
INTEGER(KIND=JPIM), INTENT(IN) :: kstart, kend
REAL(KIND=JPRB), INTENT(OUT) :: psec(kstart:kend)
REAL(KIND=JPRB), ALLOCATABLE :: zwork(:)
INTEGER(KIND=JPIM) :: iv,iw,jv,jw,jj,it,jm,im,jp,isplen
TYPE(SPECTRAL_FIELD) :: zspec
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:ALLGATHER_CVSECTION',0,ZHOOK_HANDLE)
CALL GSTATS(252,0)
IF (kstart<1)       CALL ABOR1('ALLGATHER_CVSECTION: kstart<1')
IF (kend>cv%nsizeg) CALL ABOR1('ALLGATHER_CVSECTION: kend>sizeg')
IF (kstart>kend   ) CALL ABOR1('ALLGATHER_CVSECTION: kstart>kend')

! Using the fact the the first elements of the control vector
! are the M=0 components of the first 2D field. They are 2 times
! NSMAX+1 elements on the same processor. In current 4D-Var this
! is more than we need.
! In Aladin, this is 4 times NSMAX+1 for wavenumber M=0.

IF (LELAM) THEN
  isplen=4*(cv%nsmax+1)
ELSE
  isplen=2*(cv%nsmax+1)
ENDIF

IF (kend<=isplen) THEN
  CALL GSTATS(1871,0)
  CALL inq_spec(zspec,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d)
  jj=0
  DO iv=1,NPRTRV
    IF (zspec%ns2l(iv)>0) THEN
      jv=iv
      jj=jj+1
    ENDIF
  ENDDO
  IF (jj/=1) CALL ABOR1('Error finding jv')
  jj=0
  DO iw=1,NPRTRW
    DO jm=1,zspec%NUMPP(iw)
      im=zspec%ms_proc(jm,iw)
      IF (im==0) THEN
        jw=iw
        jj=jj+1
      ENDIF
    ENDDO
  ENDDO
  IF (jj/=1) CALL ABOR1('Error finding jw')
  CALL deallocate_spec(zspec)

  CALL SET2PE(jp,0,0,jw,jv)

  IF (myproc==jp) THEN
    psec(kstart:kend)=cv%data(kstart:kend)
  ENDIF
  it=MT_DISTRIBUTED_VECTOR
  CALL GSTATS(1871,1)
  CALL GSTATS(615,0)
  CALL MPL_BROADCAST(psec(kstart:kend),KROOT=jp,KTAG=it,CDSTRING='CVSECTION')
  CALL GSTATS(615,1)
ELSE
  CALL GSTATS(1871,0)
  write(nulout,*)'WARNING: CVSECTION using inefficient version, '// &
   & 'kstart, kend=',kstart,kend  
  ALLOCATE(zwork(cv%nsizeg))
  CALL ALLGATHER_CTLVEC(cv, zwork)
  psec(kstart:kend)=zwork(kstart:kend)
  DEALLOCATE(zwork)
  CALL GSTATS(1871,1)
ENDIF
CALL GSTATS(1871,0)
CALL GSTATS(1871,1)
CALL GSTATS(252,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:ALLGATHER_CVSECTION',1,ZHOOK_HANDLE)
END SUBROUTINE ALLGATHER_CVSECTION

! ------------------------------------------------------------------

SUBROUTINE SET_CVSECTION(psec, cv, kstart, kend)

!     Purpose.
!     --------
!       Set part of the control variable on all PEs.

!     Author.
!     -------
!       Yannick Tremolet

!     Modifications.
!     --------------
!       Original  : 02-08-13
! ----------------------------------------------

REAL(KIND=JPRB), INTENT(IN) :: psec(kstart:kend)
TYPE(control_vector), INTENT(INOUT) :: cv
INTEGER(KIND=JPIM), INTENT(IN) :: kstart, kend
REAL(KIND=JPRB), ALLOCATABLE :: zwork(:)
TYPE(SPECTRAL_FIELD) :: zspec
INTEGER(KIND=JPIM) :: iv,iw,jv,jw,jj,jm,im,jp,isplen
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:SET_CVSECTION',0,ZHOOK_HANDLE)
CALL GSTATS(252,0)
IF (kstart<1      ) CALL ABOR1('SET_CVSECTION: kstart<1')
IF (kend>cv%nsizeg) CALL ABOR1('SET_CVSECTION: kend>sizeg')
IF (kstart>kend   ) CALL ABOR1('SET_CVSECTION: kstart>kend')

! Using the fact the the first elements of the control vector
! are the M=0 components of the first 2D field. They are 2 times
! NSMAX+1 elements on the same processor. In current 4D-Var this
! is more than we need.
! In Aladin, this is 4 times NSMAX+1 for wavenumber M=0.

IF (LELAM) THEN
  isplen=4*(cv%nsmax+1)
ELSE
  isplen=2*(cv%nsmax+1)
ENDIF

IF (kend<=isplen) THEN
  CALL inq_spec(zspec,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d)
  jj=0
  DO iv=1,NPRTRV
    IF (zspec%ns2l(iv)>0) THEN
      jv=iv
      jj=jj+1
    ENDIF
  ENDDO
  IF (jj/=1) CALL ABOR1('Error finding jv')
  jj=0
  DO iw=1,NPRTRW
    DO jm=1,zspec%NUMPP(iw)
      im=zspec%ms_proc(jm,iw)
      IF (im==0) THEN
        jw=iw
        jj=jj+1
      ENDIF
    ENDDO
  ENDDO
  IF (jj/=1) CALL ABOR1('Error finding jw')
  CALL deallocate_spec(zspec)

  CALL SET2PE(jp,0,0,jw,jv)

  IF (myproc==jp) THEN
    cv%data(kstart:kend)=psec(kstart:kend)
  ENDIF
ELSE
! Even that could be done without communication... YT
  write(nulout,*)'WARNING: CVSECTION using inefficient version, '// &
   & 'kstart, kend=',kstart,kend  
  ALLOCATE(zwork(cv%nsizeg))
  CALL ALLGATHER_CTLVEC(cv, zwork)
  zwork(kstart:kend)=psec(kstart:kend)
  cv = zwork
  DEALLOCATE(zwork)
ENDIF
CALL GSTATS(252,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:SET_CVSECTION',1,ZHOOK_HANDLE)
END SUBROUTINE SET_CVSECTION

! ------------------------------------------------------------------

SUBROUTINE GET_CVINDEX(cv, kindx)
TYPE(control_vector), INTENT(IN) :: cv
INTEGER(KIND=JPIM), INTENT(OUT) :: kindx(:)

TYPE(SPECTRAL_FIELD) :: zspec
INTEGER(KIND=JPIM) :: ja,jb,ia,ib,ii,jf,jfoff,jm,im,ilen,jsoff,jn,il,jl,jj,ifoff
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GET_CVINDEX',0,ZHOOK_HANDLE)
IF (SIZE(kindx)/=cv%nsizel) CALL ABOR1('GET_CVINDEX: kindx wrong size')

ii=0
jfoff=0
CALL PE2SET(MYPROC,ia,ib,ja,jb)

! initial condition
! -----------------
CALL inq_spec(zspec,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d)
IF (.NOT.LELAM) THEN
  DO jf=1,zspec%ns2d
    DO jm=1,zspec%NUMP
      im=zspec%ms_proc(jm,ja)
      ilen=2*(zspec%nsmax-im+1)
      jsoff=jfoff+zspec%NASM0G(im)-1
      DO jn=1,ilen
        ii=ii+1
        kindx(ii)=jsoff+jn
      ENDDO
    ENDDO
    jfoff=jfoff+zspec%nspec2g
  ENDDO
ELSE
  DO jf=1,zspec%ns2d
    DO jm=1,zspec%NUMP
      im=zspec%ms_proc(jm,ja)
      ilen=zspec%ncpl4m(im)
      jsoff=jfoff+zspec%NESM0G(im)-1
      DO jn=1,ilen
        ii=ii+1
        kindx(ii)=jsoff+jn
      ENDDO
    ENDDO
    jfoff=jfoff+zspec%nspec2g
  ENDDO
ENDIF
jfoff=zspec%nspec2g*zspec%ns2g
IF (.NOT.LELAM) THEN
  DO jf=1,zspec%ns3d
    DO jm=1,zspec%NUMP
      im=zspec%ms_proc(jm,ja)
      ilen=2*(zspec%nsmax-im+1)
      jsoff=jfoff+(zspec%NASM0G(im)-1)*zspec%nflevg
      DO jn=1,ilen
        DO jl=1,zspec%nflevl
          il=zspec%nptrll(jb)+jl-1
          ii=ii+1
          kindx(ii)=jsoff+il
        ENDDO
        jsoff=jsoff+zspec%nflevg
      ENDDO
    ENDDO
    jfoff=jfoff+zspec%nspec2g*zspec%nflevg
  ENDDO
ELSE
  DO jf=1,zspec%ns3d
    DO jm=1,zspec%NUMP
      im=zspec%ms_proc(jm,ja)
      ilen=zspec%ncpl4m(im)
      jsoff=jfoff+(zspec%NESM0G(im)-1)*zspec%nflevg
      DO jn=1,ilen
        DO jl=1,zspec%nflevl
          il=zspec%nptrll(jb)+jl-1
          ii=ii+1
          kindx(ii)=jsoff+il
        ENDDO
        jsoff=jsoff+zspec%nflevg
      ENDDO
    ENDDO
    jfoff=jfoff+zspec%nspec2g*zspec%nflevg
  ENDDO
ENDIF
CALL deallocate_spec(zspec)

! model error if needed
! ---------------------
IF (cv%lmoderr) THEN
  CALL inq_spec(zspec,cv%nserr,cv%nserr,cv%ns3d,cv%ns2d,cv%ns1d)
  ifoff=jfoff
  IF (.NOT.LELAM) THEN
    DO jf=1,zspec%ns2d
      DO jm=1,zspec%NUMP
        im=zspec%ms_proc(jm,ja)
        ilen=2*(zspec%nsmax-im+1)
        jsoff=ifoff+zspec%NASM0G(im)-1
        DO jn=1,ilen
          ii=ii+1
          kindx(ii)=jsoff+jn
        ENDDO
      ENDDO
      ifoff=ifoff+zspec%nspec2g
    ENDDO
  ELSE
    DO jf=1,zspec%ns2d
      DO jm=1,zspec%NUMP
        im=zspec%ms_proc(jm,ja)
        ilen=zspec%ncpl4m(im)
        jsoff=ifoff+zspec%NESM0G(im)-1
        DO jn=1,ilen
          ii=ii+1
          kindx(ii)=jsoff+jn
        ENDDO
      ENDDO
      ifoff=ifoff+zspec%nspec2g
    ENDDO
  ENDIF
  jfoff=jfoff+zspec%nspec2g*zspec%ns2g
  IF (.NOT.LELAM) THEN
    DO jf=1,zspec%ns3d
      DO jm=1,zspec%NUMP
        im=zspec%ms_proc(jm,ja)
        ilen=2*(zspec%nsmax-im+1)
        jsoff=jfoff+(zspec%NASM0G(im)-1)*zspec%nflevg
        DO jn=1,ilen
          DO jl=1,zspec%nflevl
            il=zspec%nptrll(jb)+jl-1
            ii=ii+1
            kindx(ii)=jsoff+il
          ENDDO
          jsoff=jsoff+zspec%nflevg
        ENDDO
      ENDDO
      jfoff=jfoff+zspec%nspec2g*zspec%nflevg
    ENDDO
  ELSE
    DO jf=1,zspec%ns3d
      DO jm=1,zspec%NUMP
        im=zspec%ms_proc(jm,ja)
        ilen=zspec%ncpl4m(im)
        jsoff=jfoff+(zspec%NESM0G(im)-1)*zspec%nflevg
        DO jn=1,ilen
          DO jl=1,zspec%nflevl
            il=zspec%nptrll(jb)+jl-1
            ii=ii+1
            kindx(ii)=jsoff+il
          ENDDO
          jsoff=jsoff+zspec%nflevg
        ENDDO
      ENDDO
      jfoff=jfoff+zspec%nspec2g*zspec%nflevg
    ENDDO
  ENDIF
  CALL deallocate_spec(zspec)
ENDIF

! TOVS variable if needed
! -----------------------
IF (cv%ltovscv) THEN
  DO jf=1,NVATOVV
    DO jj=1,NOBTOVBP(myproc)
      ii=ii+1
      kindx(ii)=jfoff+NVATOVOFF(myproc)+jj
    ENDDO
    jfoff=jfoff+NOBTOVG
  ENDDO
ENDIF

! LAM variable if needed
! -----------------------
IF (cv%lam1d) THEN
  DO jf=1,cv%ns1d
    DO jl=1,NFLEVL
      il=nptrll(jb)-1+jl
      ii=ii+1
      kindx(ii)=jfoff+il
    ENDDO
    jfoff=jfoff+NFLEVG
  ENDDO
ENDIF

! PARAM variable if needed
! ------------------------
IF (cv%npara>0) THEN
  DO jf=1,cv%npara
    ii=ii+1
    kindx(ii)=jfoff+jf
  ENDDO
  jfoff=jfoff+cv%npara
ENDIF

IF (ii/=cv%nsizel) CALL ABOR1('GET_CVINDEX: ii /= nsizel')

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GET_CVINDEX',1,ZHOOK_HANDLE)
END SUBROUTINE GET_CVINDEX

! ------------------------------------------------------------------

SUBROUTINE GET_CVLENGTHS(cv, klen)

! Get length of local component of cv on each proc.

TYPE(control_vector), INTENT(IN) :: cv
INTEGER(KIND=JPIM), INTENT(OUT) :: klen(NPROC)

TYPE(SPECTRAL_FIELD) :: zspec
INTEGER(KIND=JPIM) :: jp,ja,jb,ia,ib,ispec2,jm,im,ilen
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GET_CVLENGTHS',0,ZHOOK_HANDLE)
DO jp=1,NPROC
  CALL PE2SET(jp,ia,ib,ja,jb)

! initial condition
! -----------------
  CALL inq_spec(zspec,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d)
  ispec2=0
  IF (.NOT.LELAM) THEN
    DO jm=1,zspec%NUMPP(ja)
      im=zspec%ms_proc(jm,ja)
      ilen=zspec%nsmax-im+1
      ispec2=ispec2+2*ilen
    ENDDO
  ELSE
    DO jm=1,zspec%NUMPP(ja)
      im=zspec%ms_proc(jm,ja)
      ilen=zspec%ncpl4m(im)
      ispec2=ispec2+ilen
    ENDDO
  ENDIF
  klen(jp)=ispec2*zspec%ns3d*zspec%numll(jb)  ! 3D fields
  klen(jp)=klen(jp)+ispec2*zspec%ns2l(jb)     ! 2D fields
  CALL deallocate_spec(zspec)

! model error
! -----------
  IF (cv%lmoderr) THEN
    CALL inq_spec(zspec,cv%nserr,cv%nserr,cv%ns3d,cv%ns2d,cv%ns1d)
    ispec2=0
    IF (.NOT.LELAM) THEN
      DO jm=1,zspec%NUMPP(ja)
        im=zspec%ms_proc(jm,ja)
        ilen=zspec%nsmax-im+1
        ispec2=ispec2+2*ilen
      ENDDO
    ELSE
      DO jm=1,zspec%NUMPP(ja)
        im=zspec%ms_proc(jm,ja)
        ilen=zspec%ncpl4m(im)
        ispec2=ispec2+ilen
      ENDDO
    ENDIF
    klen(jp)=klen(jp)+ispec2*zspec%ns3d*zspec%numll(jb) ! 3D fields
    klen(jp)=klen(jp)+ispec2*zspec%ns2l(jb)             ! 2D fields
    CALL deallocate_spec(zspec)
  ENDIF

! TOVS variable
! -------------
  IF (cv%ltovscv) THEN
    klen(jp)=klen(jp)+NVATOVV*NOBTOVBP(jp)
  ENDIF

! LAM variable
! ------------
  IF (cv%lam1d) THEN
    klen(jp)=klen(jp)+cv%ns1d*numll(jb)
  ENDIF

! PARAM variable
! --------------
  klen(jp)=klen(jp)+cv%npara

ENDDO

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GET_CVLENGTHS',1,ZHOOK_HANDLE)
END SUBROUTINE GET_CVLENGTHS

! ------------------------------------------------------------------

SUBROUTINE PACK_CV(cv,kcv,pcv,kbuf,pbuf)

! Arrange global cv in send buffer.

TYPE(CONTROL_VECTOR), INTENT(IN) :: cv
INTEGER(KIND=JPIM), INTENT(IN) :: kcv,kbuf
REAL(KIND=JPRB), INTENT(IN)  :: pcv(kcv)
REAL(KIND=JPRB), INTENT(OUT) :: pbuf(kbuf)

TYPE(SPECTRAL_FIELD) :: zspec
INTEGER(KIND=JPIM) :: jp,ja,jb,ia,ib,ii,jf,jfoff,jm,im,ilen,jsoff,jn,il,jl,jj,ifoff
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:PACK_CV',0,ZHOOK_HANDLE)
ii=0
DO jp=1,NPROC
  jfoff=0
  CALL PE2SET(jp,ia,ib,ja,jb)

! Pack initial condition
! ----------------------
  CALL inq_spec(zspec,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d)
  IF (.NOT.LELAM) THEN
    DO jf=1,zspec%ns2l(jb)
      DO jm=1,zspec%NUMPP(ja)
        im=zspec%ms_proc(jm,ja)
        ilen=2*(zspec%nsmax-im+1)
        jsoff=jfoff+zspec%NASM0G(im)-1
        DO jn=1,ilen
          ii=ii+1
          pbuf(ii)=pcv(jsoff+jn)
        ENDDO
      ENDDO
      jfoff=jfoff+zspec%nspec2g
    ENDDO
  ELSE
    DO jf=1,zspec%ns2l(jb)
      DO jm=1,zspec%NUMPP(ja)
        im=zspec%ms_proc(jm,ja)
        ilen=zspec%ncpl4m(im)
        jsoff=jfoff+zspec%NESM0G(im)-1
        DO jn=1,ilen
          ii=ii+1
          pbuf(ii)=pcv(jsoff+jn)
        ENDDO
      ENDDO
      jfoff=jfoff+zspec%nspec2g
    ENDDO
  ENDIF
  jfoff=zspec%nspec2g*zspec%ns2g
  IF (.NOT.LELAM) THEN
    DO jf=1,zspec%ns3d
      DO jm=1,zspec%NUMPP(ja)
        im=zspec%ms_proc(jm,ja)
        ilen=2*(zspec%nsmax-im+1)
        jsoff=jfoff+(zspec%NASM0G(im)-1)*zspec%nflevg
        DO jn=1,ilen
          DO jl=1,zspec%numll(jb)
            il=zspec%nptrll(jb)+jl-1
            ii=ii+1
            pbuf(ii)=pcv(jsoff+il)
          ENDDO
          jsoff=jsoff+zspec%nflevg
        ENDDO
      ENDDO
      jfoff=jfoff+zspec%nspec2g*zspec%nflevg
    ENDDO
  ELSE
    DO jf=1,zspec%ns3d
      DO jm=1,zspec%NUMPP(ja)
        im=zspec%ms_proc(jm,ja)
        ilen=zspec%ncpl4m(im)
        jsoff=jfoff+(zspec%NESM0G(im)-1)*zspec%nflevg
        DO jn=1,ilen
          DO jl=1,zspec%numll(jb)
            il=zspec%nptrll(jb)+jl-1
            ii=ii+1
            pbuf(ii)=pcv(jsoff+il)
          ENDDO
          jsoff=jsoff+zspec%nflevg
        ENDDO
      ENDDO
      jfoff=jfoff+zspec%nspec2g*zspec%nflevg
    ENDDO
  ENDIF
  CALL deallocate_spec(zspec)

! Pack model error if needed
! --------------------------
  IF (cv%lmoderr) THEN
    CALL inq_spec(zspec,cv%nserr,cv%nserr,cv%ns3d,cv%ns2d,cv%ns1d)
    ifoff=jfoff
    IF (.NOT.LELAM) THEN
      DO jf=1,zspec%ns2l(jb)
        DO jm=1,zspec%NUMPP(ja)
          im=zspec%ms_proc(jm,ja)
          ilen=2*(zspec%nsmax-im+1)
          jsoff=ifoff+zspec%NASM0G(im)-1
          DO jn=1,ilen
            ii=ii+1
            pbuf(ii)=pcv(jsoff+jn)
          ENDDO
        ENDDO
        ifoff=ifoff+zspec%nspec2g
      ENDDO
    ELSE
      DO jf=1,zspec%ns2l(jb)
        DO jm=1,zspec%NUMPP(ja)
          im=zspec%ms_proc(jm,ja)
          ilen=zspec%ncpl4m(im)
          jsoff=ifoff+zspec%NESM0G(im)-1
          DO jn=1,ilen
            ii=ii+1
            pbuf(ii)=pcv(jsoff+jn)
          ENDDO
        ENDDO
        ifoff=ifoff+zspec%nspec2g
      ENDDO
    ENDIF
    jfoff=jfoff+zspec%nspec2g*zspec%ns2g
    IF (.NOT.LELAM) THEN
      DO jf=1,zspec%ns3d
        DO jm=1,zspec%NUMPP(ja)
          im=zspec%ms_proc(jm,ja)
          ilen=2*(zspec%nsmax-im+1)
          jsoff=jfoff+(zspec%NASM0G(im)-1)*zspec%nflevg
          DO jn=1,ilen
            DO jl=1,zspec%numll(jb)
              il=zspec%nptrll(jb)+jl-1
              ii=ii+1
              pbuf(ii)=pcv(jsoff+il)
            ENDDO
            jsoff=jsoff+zspec%nflevg
          ENDDO
        ENDDO
        jfoff=jfoff+zspec%nspec2g*zspec%nflevg
      ENDDO
    ELSE
      DO jf=1,zspec%ns3d
        DO jm=1,zspec%NUMPP(ja)
          im=zspec%ms_proc(jm,ja)
          ilen=zspec%ncpl4m(im)
          jsoff=jfoff+(zspec%NESM0G(im)-1)*zspec%nflevg
          DO jn=1,ilen
            DO jl=1,zspec%numll(jb)
              il=zspec%nptrll(jb)+jl-1
              ii=ii+1
              pbuf(ii)=pcv(jsoff+il)
            ENDDO
            jsoff=jsoff+zspec%nflevg
          ENDDO
        ENDDO
        jfoff=jfoff+zspec%nspec2g*zspec%nflevg
      ENDDO
    ENDIF
    CALL deallocate_spec(zspec)
  ENDIF

! Pack TOVS variable if needed
! ----------------------------
  IF (cv%ltovscv) THEN
    DO jf=1,NVATOVV
      DO jj=1,NOBTOVBP(jp)
        ii=ii+1
        pbuf(ii)=pcv(jfoff+NVATOVOFF(jp)+jj)
      ENDDO
      jfoff=jfoff+NOBTOVG
    ENDDO
  ENDIF

! Pack LAM variable if needed
! ----------------------------
  IF (cv%lam1d) THEN
    DO jf=1,cv%ns1d
      DO jl=1,numll(jb)
        il=nptrll(jb)-1+jl
        ii=ii+1
        pbuf(ii)=pcv(jfoff+il)
      ENDDO
      jfoff=jfoff+NFLEVG
    ENDDO
  ENDIF

! Pack PARAM variable if needed
! -----------------------------
  IF (cv%npara>0) THEN
    DO jf=1,cv%npara
      ii=ii+1
      pbuf(ii)=pcv(jfoff+jf)
    ENDDO
    jfoff=jfoff+cv%npara
  ENDIF

ENDDO

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:PACK_CV',1,ZHOOK_HANDLE)
END SUBROUTINE PACK_CV

! ------------------------------------------------------------------

SUBROUTINE UNPACK_CV(YD_CV,kbuf,pbuf,kcv,pcv)

! Arrange receive buffer in global cv.

TYPE(CONTROL_VECTOR), INTENT(IN) :: YD_CV
INTEGER(KIND=JPIM), INTENT(IN) :: kcv,kbuf
REAL(KIND=JPRB), INTENT(IN)  :: pbuf(kbuf)
REAL(KIND=JPRB), INTENT(OUT) :: pcv(kcv)

TYPE(SPECTRAL_FIELD) :: YL_ZSPEC
INTEGER(KIND=JPIM) :: jp,ja,jb,ia,ib,ii,jf,jfoff,jm,im,ilen,jsoff,jn,il,jl,jj,ifoff
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:UNPACK_CV',0,ZHOOK_HANDLE)
ii=0
DO jp=1,NPROC
  jfoff=0
  CALL PE2SET(jp,ia,ib,ja,jb)

! Unpack initial condition
! ------------------------
  CALL inq_spec(YL_ZSPEC,YD_CV%nsmax,YD_CV%nmsmax,YD_CV%ns3d,YD_CV%ns2d,YD_CV%ns1d)
  IF (.NOT.LELAM) THEN
    DO jf=1,YL_ZSPEC%ns2l(jb)
      DO jm=1,YL_ZSPEC%NUMPP(ja)
        im=YL_ZSPEC%ms_proc(jm,ja)
        ilen=2*(YL_ZSPEC%nsmax-im+1)
        jsoff=jfoff+YL_ZSPEC%NASM0G(im)-1
        DO jn=1,ilen
          ii=ii+1
          pcv(jsoff+jn)=pbuf(ii)
        ENDDO
      ENDDO
      jfoff=jfoff+YL_ZSPEC%nspec2g
    ENDDO
  ELSE
    DO jf=1,YL_ZSPEC%ns2l(jb)
      DO jm=1,YL_ZSPEC%NUMPP(ja)
        im=YL_ZSPEC%ms_proc(jm,ja)
        ilen=YL_ZSPEC%ncpl4m(im)
        jsoff=jfoff+YL_ZSPEC%NESM0G(im)-1
        DO jn=1,ilen
          ii=ii+1
          pcv(jsoff+jn)=pbuf(ii)
        ENDDO
      ENDDO
      jfoff=jfoff+YL_ZSPEC%nspec2g
    ENDDO
  ENDIF
  jfoff=YL_ZSPEC%nspec2g*YL_ZSPEC%ns2g
  IF (.NOT.LELAM) THEN
    DO jf=1,YL_ZSPEC%ns3d
      DO jm=1,YL_ZSPEC%NUMPP(ja)
        im=YL_ZSPEC%ms_proc(jm,ja)
        ilen=2*(YL_ZSPEC%nsmax-im+1)
        jsoff=jfoff+(YL_ZSPEC%NASM0G(im)-1)*YL_ZSPEC%nflevg
        DO jn=1,ilen
          DO jl=1,YL_ZSPEC%numll(jb)
            il=YL_ZSPEC%nptrll(jb)+jl-1
            ii=ii+1
            pcv(jsoff+il)=pbuf(ii)
          ENDDO
          jsoff=jsoff+YL_ZSPEC%nflevg
        ENDDO
      ENDDO
      jfoff=jfoff+YL_ZSPEC%nspec2g*YL_ZSPEC%nflevg
    ENDDO
  ELSE
    DO jf=1,YL_ZSPEC%ns3d
      DO jm=1,YL_ZSPEC%NUMPP(ja)
        im=YL_ZSPEC%ms_proc(jm,ja)
        ilen=YL_ZSPEC%ncpl4m(im)
        jsoff=jfoff+(YL_ZSPEC%NESM0G(im)-1)*YL_ZSPEC%nflevg
        DO jn=1,ilen
          DO jl=1,YL_ZSPEC%numll(jb)
            il=YL_ZSPEC%nptrll(jb)+jl-1
            ii=ii+1
            pcv(jsoff+il)=pbuf(ii)
          ENDDO
          jsoff=jsoff+YL_ZSPEC%nflevg
        ENDDO
      ENDDO
      jfoff=jfoff+YL_ZSPEC%nspec2g*YL_ZSPEC%nflevg
    ENDDO
  ENDIF
  CALL deallocate_spec(YL_ZSPEC)

! Unpack model error if needed
! ----------------------------
  IF (YD_CV%lmoderr) THEN
    CALL inq_spec(YL_ZSPEC,YD_CV%nserr,YD_CV%nserr,YD_CV%ns3d,YD_CV%ns2d,YD_CV%ns1d)
    ifoff=jfoff
    IF (.NOT.LELAM) THEN
      DO jf=1,YL_ZSPEC%ns2l(jb)
        DO jm=1,YL_ZSPEC%NUMPP(ja)
          im=YL_ZSPEC%ms_proc(jm,ja)
          ilen=2*(YL_ZSPEC%nsmax-im+1)
          jsoff=ifoff+YL_ZSPEC%NASM0G(im)-1
          DO jn=1,ilen
            ii=ii+1
            pcv(jsoff+jn)=pbuf(ii)
          ENDDO
        ENDDO
        ifoff=ifoff+YL_ZSPEC%nspec2g
      ENDDO
    ELSE
      DO jf=1,YL_ZSPEC%ns2l(jb)
        DO jm=1,YL_ZSPEC%NUMPP(ja)
          im=YL_ZSPEC%ms_proc(jm,ja)
          ilen=YL_ZSPEC%ncpl4m(im)
          jsoff=ifoff+YL_ZSPEC%NESM0G(im)-1
          DO jn=1,ilen
            ii=ii+1
            pcv(jsoff+jn)=pbuf(ii)
          ENDDO
        ENDDO
        ifoff=ifoff+YL_ZSPEC%nspec2g
      ENDDO
    ENDIF
    jfoff=jfoff+YL_ZSPEC%nspec2g*YL_ZSPEC%ns2g
    IF (.NOT.LELAM) THEN
      DO jf=1,YL_ZSPEC%ns3d
        DO jm=1,YL_ZSPEC%NUMPP(ja)
          im=YL_ZSPEC%ms_proc(jm,ja)
          ilen=2*(YL_ZSPEC%nsmax-im+1)
          jsoff=jfoff+(YL_ZSPEC%NASM0G(im)-1)*YL_ZSPEC%nflevg
          DO jn=1,ilen
            DO jl=1,YL_ZSPEC%numll(jb)
              il=YL_ZSPEC%nptrll(jb)+jl-1
              ii=ii+1
              pcv(jsoff+il)=pbuf(ii)
            ENDDO
            jsoff=jsoff+YL_ZSPEC%nflevg
          ENDDO
        ENDDO
        jfoff=jfoff+YL_ZSPEC%nspec2g*YL_ZSPEC%nflevg
      ENDDO
    ELSE
      DO jf=1,YL_ZSPEC%ns3d
        DO jm=1,YL_ZSPEC%NUMPP(ja)
          im=YL_ZSPEC%ms_proc(jm,ja)
          ilen=YL_ZSPEC%ncpl4m(im)
          jsoff=jfoff+(YL_ZSPEC%NESM0G(im)-1)*YL_ZSPEC%nflevg
          DO jn=1,ilen
            DO jl=1,YL_ZSPEC%numll(jb)
              il=YL_ZSPEC%nptrll(jb)+jl-1
              ii=ii+1
              pcv(jsoff+il)=pbuf(ii)
            ENDDO
            jsoff=jsoff+YL_ZSPEC%nflevg
          ENDDO
        ENDDO
        jfoff=jfoff+YL_ZSPEC%nspec2g*YL_ZSPEC%nflevg
      ENDDO
    ENDIF
    CALL deallocate_spec(YL_ZSPEC)
  ENDIF

! Unpack TOVS variable if needed
! ------------------------------
  IF (YD_CV%ltovscv) THEN
    DO jf=1,NVATOVV
      DO jj=1,NOBTOVBP(jp)
        ii=ii+1
        pcv(jfoff+NVATOVOFF(jp)+jj)=pbuf(ii)
      ENDDO
      jfoff=jfoff+NOBTOVG
    ENDDO
  ENDIF

! Unpack LAM variable if needed
! -----------------------------
  IF (YD_CV%lam1d) THEN
    DO jf=1,YD_CV%ns1d
      DO jl=1,numll(jb)
        il=nptrll(jb)-1+jl
        ii=ii+1
        pcv(jfoff+il)=pbuf(ii)
      ENDDO
      jfoff=jfoff+NFLEVG
    ENDDO
  ENDIF

! Unpack PARAM variable if needed
! -------------------------------
  IF (YD_CV%npara>0) THEN
    DO jf=1,YD_CV%npara
      ii=ii+1
      pcv(jfoff+jf)=pbuf(ii)
    ENDDO
    jfoff=jfoff+YD_CV%npara
  ENDIF

ENDDO

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:UNPACK_CV',1,ZHOOK_HANDLE)
END SUBROUTINE UNPACK_CV

! ------------------------------------------------------------------

END MODULE CONTROL_VECTORS_COMM
