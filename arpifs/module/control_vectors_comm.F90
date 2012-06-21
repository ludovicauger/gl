MODULE CONTROL_VECTORS_COMM

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   02-10-28
!     C.Fischer  03-03-06  Aladin spectral treatment added.
!     M.Hamrud   01-Oct-2003 CY28 Cleaning
!     M.Fisher   17-Mar-2004 Wavelet Jb
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0,  ONLY: NPROC, NPRTRV, NPRTRW, LELAM
USE YOMDIM,  ONLY: NFLEVL, NFLEVG, NPROMA
USE YOMMP ,  ONLY: MYPROC, NPTRLL, NUMLL
USE YOMDIMO, ONLY: NOBTOVG, NOBTOVBP, NOBNTVG, NOBNTVBP
USE YOMCVA,  ONLY: NVATOVV
USE YOMTVRAD,ONLY: NVATOVOFF
USE YOMTAG , ONLY: MT_DISTRIBUTED_VECTOR
USE YOMLUN,  ONLY: NULOUT, NULERR
USE SPECTRAL_FIELDS, ONLY : SPECTRAL_FIELD, DEALLOCATE_SPEC, INQ_SPEC
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, ASSIGNMENT(=)
USE CONTROL_VECTORS_DATA, ONLY: NGPTOTL, NBLOCKSL, NSCALES
USE YOMWAVELET, ONLY: GRID_DEFINITION
USE MPL_MODULE, ONLY : MPL_SCATTERV, MPL_GATHERV, MPL_ALLGATHERV, MPL_BROADCAST, MPL_COMM
USE YOMGEM, ONLY : RMUCEN   ! Only here to avoid dependency problem, nothing actually used
USE YOMTS, ONLY : NVATSOFF


IMPLICIT NONE
PRIVATE
PUBLIC SCATTER_CTLVEC, GATHER_CTLVEC, ALLGATHER_CTLVEC, &
 & ALLGATHER_CVSECTION, SET_CVSECTION, GET_CVINDEX  

#include "abor1.intfb.h"
#include "gathergpf.intfb.h"
#include "ircvgpf.intfb.h"
#include "isndgpf.intfb.h"
#include "pe2set.intfb.h"
#include "set2pe.intfb.h"

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------

SUBROUTINE SCATTER_CTLVEC(yd_cv, kproc, pcv)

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

TYPE(control_vector), INTENT(INOUT) :: yd_cv
INTEGER(KIND=JPIM), INTENT(IN) :: kproc
REAL(KIND=JPRB), INTENT(IN) :: pcv(:)

REAL(KIND=JPRB), ALLOCATABLE :: zbuf(:)
INTEGER(KIND=JPIM) :: ilens(NPROC),idisps(NPROC),ilenr,ileng,jp
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:SCATTER_CTLVEC',0,ZHOOK_HANDLE)
CALL GSTATS(254,0)
IF (myproc==kproc .AND. SIZE(pcv)/=yd_cv%nsizeg) THEN
  WRITE (NULERR,*) 'SIZE(pcv)=',SIZE(pcv),' yd_cv%nsizeg=',yd_cv%nsizeg
  CALL ABOR1('SCATTER_CTLVEC: pcv wrong size')
ENDIF

! Set indices and allocate buffer
! -------------------------------
CALL get_cvlengths(yd_cv, ilens)
idisps(1)=0
DO jp=2,NPROC
  idisps(jp)=idisps(jp-1)+ilens(jp-1)
ENDDO
ilenr=yd_cv%nsizel

ileng=SUM(ilens(:))  ! ileng is NOT yd_cv%nsizeg because LAM and PARAM var are duplicated.
!?cf I don't understand this comment for the LAM ?
IF (myproc==kproc) THEN
  ALLOCATE(zbuf(ileng))
ELSE
  ALLOCATE(zbuf(1))
ENDIF

! Pack data on root processor
! ---------------------------
CALL GSTATS(1846,0)
IF (myproc==kproc) CALL pack_cv(yd_cv,yd_cv%nsizeg,pcv,ileng,zbuf)
CALL GSTATS(1846,1)

! Exchange data
! -------------
CALL GSTATS(524,0)
CALL MPL_SCATTERV(precvbuf=yd_cv%data,kroot=kproc,psendbuf=zbuf,&
 & ksendcounts=ilens,cdstring='CONTROL_VECTORS_COMM:SCATTER_CTLVEC')  
CALL GSTATS(524,1)

DEALLOCATE(zbuf)
CALL GSTATS(254,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:SCATTER_CTLVEC',1,ZHOOK_HANDLE)
END SUBROUTINE SCATTER_CTLVEC

! ------------------------------------------------------------------

SUBROUTINE GATHER_CTLVEC(yd_cv, kproc, pcv)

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

TYPE(control_vector), INTENT(IN) :: yd_cv
INTEGER(KIND=JPIM), INTENT(IN) :: kproc
REAL(KIND=JPRB), INTENT(OUT) :: pcv(:)

REAL(KIND=JPRB), ALLOCATABLE :: zbuf(:)
INTEGER(KIND=JPIM) :: ilenr(NPROC),ileng
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GATHER_CTLVEC',0,ZHOOK_HANDLE)
IF (myproc==kproc) THEN
  IF (SIZE(pcv)/=yd_cv%nsizeg) CALL ABOR1('GATHER_CTLVEC: pcv wrong size')
ENDIF

! Allocate receive buffer
! -----------------------
CALL get_cvlengths(yd_cv, ilenr)
ileng=SUM(ilenr(:))
IF (myproc==kproc) THEN
  ALLOCATE(zbuf(ileng))
ELSE
  ALLOCATE(zbuf(1))
ENDIF

! Exchange data
! -------------
CALL GSTATS(661,0)
CALL MPL_GATHERV(PSENDBUF=yd_cv%data, KROOT=kproc, PRECVBUF=zbuf, &
 & KRECVCOUNTS=ilenr, KCOMM=MPL_COMM,CDSTRING='CONTROL_VECTORS_COMM:GATHER_CTLVEC')  
CALL GSTATS(661,1)

! Unpack data on root processor
! -----------------------------
IF (myproc==kproc) THEN
  CALL GSTATS(1857,0)
  CALL unpack_cv(yd_cv,ileng,zbuf,yd_cv%nsizeg,pcv)
  CALL GSTATS(1857,1)
ENDIF
DEALLOCATE(zbuf)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GATHER_CTLVEC',1,ZHOOK_HANDLE)
END SUBROUTINE GATHER_CTLVEC

! ------------------------------------------------------------------

SUBROUTINE ALLGATHER_CTLVEC(yd_cv, pcv)

TYPE(control_vector), INTENT(IN) :: yd_cv
REAL(KIND=JPRB), INTENT(OUT) :: pcv(:)

REAL(KIND=JPRB), ALLOCATABLE :: zbuf(:)
INTEGER(KIND=JPIM) :: ilenr(NPROC),ileng,ilens
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

! This routine is not used in 4DVAR.

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:ALLGATHER_CTLVEC',0,ZHOOK_HANDLE)
CALL GSTATS(251,0)

IF (SIZE(pcv)/=yd_cv%nsizeg) CALL ABOR1('ALLGATHER_CTLVEC: pcv wrong size')

! Setup indices and buffers
! -------------------------
CALL get_cvlengths(yd_cv,ilenr)
ilens=yd_cv%nsizel
ileng=SUM(ilenr(:))   ! ileng is NOT yd_cv%nsizeg because LAM and PARAM var are duplicated.
!?cf I don't understand this comment for the LAM ?
ALLOCATE(zbuf(ileng))

! Exchange data
! -------------
CALL MPL_ALLGATHERV(PSENDBUF=yd_cv%data,PRECVBUF=zbuf,KRECVCOUNTS=ilenr,&
 & CDSTRING='CONTROL_VECTORS_COMM:ALLGATHER_CTLVEC')  

! Unpack data
! -----------
CALL unpack_cv(yd_cv,ileng,zbuf,yd_cv%nsizeg,pcv)
DEALLOCATE(zbuf)
CALL GSTATS(251,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:ALLGATHER_CTLVEC',1,ZHOOK_HANDLE)
END SUBROUTINE ALLGATHER_CTLVEC

! ------------------------------------------------------------------

SUBROUTINE ALLGATHER_CVSECTION(yd_cv, psec, kstart, kend)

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

TYPE(control_vector), INTENT(IN) :: yd_cv
INTEGER(KIND=JPIM), INTENT(IN) :: kstart, kend
REAL(KIND=JPRB), INTENT(OUT) :: psec(kstart:kend)
REAL(KIND=JPRB), ALLOCATABLE :: zwork(:)
INTEGER(KIND=JPIM) :: iv,iw,jv,jw,jj,it,jm,im,jp,isplen,jpt,ioff1,ioff3,ipt,iomaster,itag
TYPE(SPECTRAL_FIELD) :: yl_zspec
REAL(KIND=JPRB), ALLOCATABLE :: ZLOCGP(:), ZGLOBGP(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:ALLGATHER_CVSECTION',0,ZHOOK_HANDLE)
CALL GSTATS(252,0)
IF (kstart<1)       CALL ABOR1('ALLGATHER_CVSECTION: kstart<1')
IF (kend>yd_cv%nsizeg) CALL ABOR1('ALLGATHER_CVSECTION: kend>sizeg')
IF (kstart>kend   ) CALL ABOR1('ALLGATHER_CVSECTION: kstart>kend')

IF (yd_cv%lwaveletjb)  THEN

! We arbitrarily define the 'first' elements of the control vector to
! be the first elements of the first global field.

  IF (kstart>GRID_DEFINITION(1)%NGPTOTG) &
    & CALL ABOR1('ALLGATHER_CVSECTION: kstart>GRID_DEFINITION(1)%NGPTOTG .AND. yd_cv%lwaveletjb')

  IF (kend>GRID_DEFINITION(1)%NGPTOTG) &
    & CALL ABOR1('ALLGATHER_CVSECTION: kend>GRID_DEFINITION(1)%NGPTOTG .AND. yd_cv%lwaveletjb')

  If (yd_cv%nscales/=NSCALES) CALL ABOR1 ('ALLGATHER_CVSECTION: yd_cv%nscales/=NSCALES')

  ALLOCATE (ZLOCGP(GRID_DEFINITION(1)%NGPTOT))
  ALLOCATE (ZGLOBGP(GRID_DEFINITION(1)%NGPTOTG,1))

  IOFF1=0
  IOFF3=0

  DO JPT=1,GRID_DEFINITION(1)%NGPTOT
    IPT=yd_cv%ibgn_scale(1)+IOFF1+IOFF3
    ZLOCGP(JPT) = yd_CV%initcv(IPT)
    IOFF1=IOFF1+1
    IF (MOD(IOFF1,NPROMA)==0) THEN
      IOFF1=0
      IOFF3=IOFF3 + NPROMA*(nflevg*yd_cv%ns3d+yd_cv%ns2d)
    ENDIF
  ENDDO

  IOMASTER=1
  IF (NPROC==1) THEN
    psec(kstart:kend) = ZLOCGP(kstart:kend) 
  ELSE
    CALL GATHERGPF (ZLOCGP,ZGLOBGP,1,IOMASTER,1)
    psec(kstart:kend) = ZGLOBGP(kstart:kend,1) 
    ITAG=99
    CALL BROADCREAL (psec(kstart:kend),kend-kstart+1,IOMASTER,ITAG)
  ENDIF

  DEALLOCATE (ZLOCGP)
  DEALLOCATE (ZGLOBGP)

ELSE

! Using the fact the the first elements of the control vector
! are the M=0 components of the first 2D field. They are 2 times
! NSMAX+1 elements on the same processor. In current 4D-Var this
! is more than we need.
! In Aladin, this is 4 times NSMAX+1 for wavenumber M=0.

  IF (LELAM) THEN
    isplen=4*(yd_cv%nsmax+1)
  ELSE
    isplen=2*(yd_cv%nsmax+1)
  ENDIF

  IF (kend<=isplen) THEN
    CALL inq_spec(yl_zspec,yd_cv%nsmax,yd_cv%nmsmax,yd_cv%ns3d,yd_cv%ns2d,yd_cv%ns1d)
    jj=0
    DO iv=1,NPRTRV
      IF (yl_zspec%ns2l(iv)>0) THEN
        jv=iv
        jj=jj+1
      ENDIF
    ENDDO
    IF (jj/=1) CALL ABOR1('Error finding jv')
    jj=0
    DO iw=1,NPRTRW
      DO jm=1,yl_zspec%NUMPP(iw)
        im=yl_zspec%ms_proc(jm,iw)
        IF (im==0) THEN
          jw=iw
          jj=jj+1
        ENDIF
      ENDDO
    ENDDO
    IF (jj/=1) CALL ABOR1('Error finding jw')
    CALL deallocate_spec(yl_zspec)
  
    CALL SET2PE(jp,0,0,jw,jv)
  
    IF (myproc==jp) THEN
      psec(kstart:kend)=yd_cv%data(kstart:kend)
    ENDIF
    it=MT_DISTRIBUTED_VECTOR
    CALL GSTATS(615,0)
    CALL MPL_BROADCAST (psec(kstart:kend),KROOT=jp,KTAG=it, &
                      & CDSTRING='CONTROL_VECTORS_COMM:ALLGATHER_CVSECTION')
    CALL GSTATS(615,1)
  ELSE
    write(nulout,*)'WARNING: CVSECTION using inefficient version, '// &
     & 'kstart, kend=',kstart,kend  
    ALLOCATE(zwork(yd_cv%nsizeg))
    CALL ALLGATHER_CTLVEC(yd_cv, zwork)
    psec(kstart:kend)=zwork(kstart:kend)
    DEALLOCATE(zwork)
  ENDIF
ENDIF
CALL GSTATS(252,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:ALLGATHER_CVSECTION',1,ZHOOK_HANDLE)
END SUBROUTINE ALLGATHER_CVSECTION

! ------------------------------------------------------------------

SUBROUTINE SET_CVSECTION(psec, yd_cv, kstart, kend)

!     Purpose.
!     --------
!       Set part of the control variable on all PEs.

!     Author.
!     -------
!       Yannick Tremolet

!     Modifications.
!     --------------
!       Original  : 02-08-13
!        O.Spaniel     Oct-2004 cleaning AL29
! ----------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN) :: kstart, kend
REAL(KIND=JPRB), INTENT(IN) :: psec(kstart:kend)
TYPE(control_vector), INTENT(INOUT) :: yd_cv
REAL(KIND=JPRB), ALLOCATABLE :: zwork(:)
TYPE(SPECTRAL_FIELD) :: yl_zspec
INTEGER(KIND=JPIM) :: iv,iw,jv,jw,jj,jm,im,jp,isplen,jpt,ioff1,ioff3,ipt,iomaster
REAL(KIND=JPRB), ALLOCATABLE :: ZLOCGP(:), ZGLOBGP(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:SET_CVSECTION',0,ZHOOK_HANDLE)
CALL GSTATS(252,0)
IF (kstart<1      ) CALL ABOR1('SET_CVSECTION: kstart<1')
IF (kend>yd_cv%nsizeg) CALL ABOR1('SET_CVSECTION: kend>sizeg')
IF (kstart>kend   ) CALL ABOR1('SET_CVSECTION: kstart>kend')

IF (yd_cv%lwaveletjb) THEN

! We arbitrarily define the 'first' elements of the control vector to
! be the first elements of the first global field. The field is gathered onto
! one processor. Elements kstart:kend are replaced. Then it is scattered back.

  IF (kstart>GRID_DEFINITION(1)%NGPTOTG) &
    & CALL ABOR1('SET_CVSECTION: kstart>GRID_DEFINITION(1)%NGPTOTG .AND. yd_cv%lwaveletjb')

  IF (kend>GRID_DEFINITION(1)%NGPTOTG) &
    & CALL ABOR1('SET_CVSECTION: kend>GRID_DEFINITION(1)%NGPTOTG .AND. yd_cv%lwaveletjb')

  If (yd_cv%nscales/=NSCALES) CALL ABOR1 ('SET_CVSECTION: yd_cv%nscales/=NSCALES')

  ALLOCATE (ZLOCGP(GRID_DEFINITION(1)%NGPTOTMX))
  ALLOCATE (ZGLOBGP(GRID_DEFINITION(1)%NGPTOTG,1))

  IOFF1=0
  IOFF3=0

  DO JPT=1,GRID_DEFINITION(1)%NGPTOT
    IPT=yd_cv%ibgn_scale(1)+IOFF1+IOFF3
    ZLOCGP(JPT) = yd_CV%initcv(IPT)
    IOFF1=IOFF1+1
    IF (MOD(IOFF1,NPROMA)==0) THEN
      IOFF1=0
      IOFF3=IOFF3 + NPROMA*(nflevg*yd_cv%ns3d+yd_cv%ns2d)
    ENDIF
  ENDDO

  IOMASTER=1
  IF (NPROC==1) THEN
    ZLOCGP(kstart:kend) = psec(kstart:kend)
  ELSE
    CALL GATHERGPF (ZLOCGP(1:GRID_DEFINITION(1)%NGPTOT),ZGLOBGP,1,IOMASTER,1)
    IF (MYPROC==1) THEN
      ZGLOBGP(kstart:kend,1) = psec(kstart:kend)
      CALL ISNDGPF (ZGLOBGP,ZLOCGP)
    ENDIF
    CALL IRCVGPF(ZLOCGP,ZGLOBGP,1)
  ENDIF

  IOFF1=0
  IOFF3=0

  DO JPT=1,GRID_DEFINITION(1)%NGPTOT
    IPT=yd_cv%ibgn_scale(1)+IOFF1+IOFF3
    yd_CV%initcv(IPT) = ZLOCGP(JPT)
    IOFF1=IOFF1+1
    IF (MOD(IOFF1,NPROMA)==0) THEN
      IOFF1=0
      IOFF3=IOFF3 + NPROMA*(nflevg*yd_cv%ns3d+yd_cv%ns2d)
    ENDIF
  ENDDO

  DEALLOCATE (ZLOCGP)
  DEALLOCATE (ZGLOBGP)

ELSE

! Using the fact the the first elements of the control vector
! are the M=0 components of the first 2D field. They are 2 times
! NSMAX+1 elements on the same processor. In current 4D-Var this
! is more than we need.
! In Aladin, this is 4 times NSMAX+1 for wavenumber M=0.

  IF (LELAM) THEN
    isplen=4*(yd_cv%nsmax+1)
  ELSE
    isplen=2*(yd_cv%nsmax+1)
  ENDIF

  IF (kend<=isplen) THEN
    CALL inq_spec(yl_zspec,yd_cv%nsmax,yd_cv%nmsmax,yd_cv%ns3d,yd_cv%ns2d,yd_cv%ns1d)
    jj=0
    DO iv=1,NPRTRV
      IF (yl_zspec%ns2l(iv)>0) THEN
        jv=iv
        jj=jj+1
      ENDIF
    ENDDO
    IF (jj/=1) CALL ABOR1('Error finding jv')
    jj=0
    DO iw=1,NPRTRW
      DO jm=1,yl_zspec%NUMPP(iw)
        im=yl_zspec%ms_proc(jm,iw)
        IF (im==0) THEN
          jw=iw
          jj=jj+1
        ENDIF
      ENDDO
    ENDDO
    IF (jj/=1) CALL ABOR1('Error finding jw')
    CALL deallocate_spec(yl_zspec)

    CALL SET2PE(jp,0,0,jw,jv)

    IF (myproc==jp) THEN
      yd_cv%data(kstart:kend)=psec(kstart:kend)
    ENDIF
  ELSE
! Even that could be done without communication... YT
    write(nulout,*)'WARNING: CVSECTION using inefficient version, '// &
     & 'kstart, kend=',kstart,kend  
    ALLOCATE(zwork(yd_cv%nsizeg))
    CALL ALLGATHER_CTLVEC(yd_cv, zwork)
    zwork(kstart:kend)=psec(kstart:kend)
    yd_cv = zwork
    DEALLOCATE(zwork)
  ENDIF
ENDIF
CALL GSTATS(252,1)

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:SET_CVSECTION',1,ZHOOK_HANDLE)
END SUBROUTINE SET_CVSECTION

! ------------------------------------------------------------------

SUBROUTINE GET_CVINDEX(yd_cv, kindx)
TYPE(control_vector), INTENT(IN) :: yd_cv
INTEGER(KIND=JPIM), INTENT(OUT) :: kindx(:)

TYPE(SPECTRAL_FIELD) :: yl_zspec
INTEGER(KIND=JPIM) :: ja,jb,ia,ib,ii,jf,jfoff,jm,im,ilen,jsoff,jn,il,jl,jj,ifoff
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GET_CVINDEX',0,ZHOOK_HANDLE)
IF (SIZE(kindx)/=yd_cv%nsizel) CALL ABOR1('GET_CVINDEX: kindx wrong size')
IF (yd_cv%lwaveletjb)  CALL ABOR1('GET_CVINDEX: not yet coded for wavelet Jb')

ii=0
jfoff=0
CALL PE2SET(MYPROC,ia,ib,ja,jb)

! initial condition
! -----------------
IF (yd_cv%linitcv) THEN
  CALL inq_spec(yl_zspec,yd_cv%nsmax,yd_cv%nmsmax,yd_cv%ns3d,yd_cv%ns2d,yd_cv%ns1d)
  IF (.NOT.LELAM) THEN
    DO jf=1,yl_zspec%ns2d
      DO jm=1,yl_zspec%NUMP
        im=yl_zspec%ms_proc(jm,ja)
        ilen=2*(yl_zspec%nsmax-im+1)
        jsoff=jfoff+yl_zspec%NASM0G(im)-1
        DO jn=1,ilen
          ii=ii+1
          kindx(ii)=jsoff+jn
        ENDDO
      ENDDO
      jfoff=jfoff+yl_zspec%nspec2g
    ENDDO
  ELSE
    DO jf=1,yl_zspec%ns2d
      DO jm=1,yl_zspec%NUMP
        im=yl_zspec%ms_proc(jm,ja)
        ilen=yl_zspec%ncpl4m(im)
        jsoff=jfoff+yl_zspec%NESM0G(im)-1
        DO jn=1,ilen
          ii=ii+1
          kindx(ii)=jsoff+jn
        ENDDO
      ENDDO
      jfoff=jfoff+yl_zspec%nspec2g
    ENDDO
  ENDIF
  jfoff=yl_zspec%nspec2g*yl_zspec%ns2g
  IF (.NOT.LELAM) THEN
    DO jf=1,yl_zspec%ns3d
      DO jm=1,yl_zspec%NUMP
        im=yl_zspec%ms_proc(jm,ja)
        ilen=2*(yl_zspec%nsmax-im+1)
        jsoff=jfoff+(yl_zspec%NASM0G(im)-1)*yl_zspec%nflevg
        DO jn=1,ilen
          DO jl=1,yl_zspec%nflevl
            il=yl_zspec%nptrll(jb)+jl-1
            ii=ii+1
            kindx(ii)=jsoff+il
          ENDDO
          jsoff=jsoff+yl_zspec%nflevg
        ENDDO
      ENDDO
      jfoff=jfoff+yl_zspec%nspec2g*yl_zspec%nflevg
    ENDDO
  ELSE
    DO jf=1,yl_zspec%ns3d
      DO jm=1,yl_zspec%NUMP
        im=yl_zspec%ms_proc(jm,ja)
        ilen=yl_zspec%ncpl4m(im)
        jsoff=jfoff+(yl_zspec%NESM0G(im)-1)*yl_zspec%nflevg
        DO jn=1,ilen
          DO jl=1,yl_zspec%nflevl
            il=yl_zspec%nptrll(jb)+jl-1
            ii=ii+1
            kindx(ii)=jsoff+il
          ENDDO
          jsoff=jsoff+yl_zspec%nflevg
        ENDDO
      ENDDO
      jfoff=jfoff+yl_zspec%nspec2g*yl_zspec%nflevg
    ENDDO
  ENDIF
  CALL deallocate_spec(yl_zspec)
ENDIF

! model error if needed
! ---------------------
IF (yd_cv%lmoderr) THEN
  CALL inq_spec(yl_zspec,yd_cv%nserr,yd_cv%nserr,yd_cv%ns3d,yd_cv%ns2d,yd_cv%ns1d)
  ifoff=jfoff
  IF (.NOT.LELAM) THEN
    DO jf=1,yl_zspec%ns2d
      DO jm=1,yl_zspec%NUMP
        im=yl_zspec%ms_proc(jm,ja)
        ilen=2*(yl_zspec%nsmax-im+1)
        jsoff=ifoff+yl_zspec%NASM0G(im)-1
        DO jn=1,ilen
          ii=ii+1
          kindx(ii)=jsoff+jn
        ENDDO
      ENDDO
      ifoff=ifoff+yl_zspec%nspec2g
    ENDDO
  ELSE
    DO jf=1,yl_zspec%ns2d
      DO jm=1,yl_zspec%NUMP
        im=yl_zspec%ms_proc(jm,ja)
        ilen=yl_zspec%ncpl4m(im)
        jsoff=ifoff+yl_zspec%NESM0G(im)-1
        DO jn=1,ilen
          ii=ii+1
          kindx(ii)=jsoff+jn
        ENDDO
      ENDDO
      ifoff=ifoff+yl_zspec%nspec2g
    ENDDO
  ENDIF
  jfoff=jfoff+yl_zspec%nspec2g*yl_zspec%ns2g
  IF (.NOT.LELAM) THEN
    DO jf=1,yl_zspec%ns3d
      DO jm=1,yl_zspec%NUMP
        im=yl_zspec%ms_proc(jm,ja)
        ilen=2*(yl_zspec%nsmax-im+1)
        jsoff=jfoff+(yl_zspec%NASM0G(im)-1)*yl_zspec%nflevg
        DO jn=1,ilen
          DO jl=1,yl_zspec%nflevl
            il=yl_zspec%nptrll(jb)+jl-1
            ii=ii+1
            kindx(ii)=jsoff+il
          ENDDO
          jsoff=jsoff+yl_zspec%nflevg
        ENDDO
      ENDDO
      jfoff=jfoff+yl_zspec%nspec2g*yl_zspec%nflevg
    ENDDO
  ELSE
    DO jf=1,yl_zspec%ns3d
      DO jm=1,yl_zspec%NUMP
        im=yl_zspec%ms_proc(jm,ja)
        ilen=yl_zspec%ncpl4m(im)
        jsoff=jfoff+(yl_zspec%NESM0G(im)-1)*yl_zspec%nflevg
        DO jn=1,ilen
          DO jl=1,yl_zspec%nflevl
            il=yl_zspec%nptrll(jb)+jl-1
            ii=ii+1
            kindx(ii)=jsoff+il
          ENDDO
          jsoff=jsoff+yl_zspec%nflevg
        ENDDO
      ENDDO
      jfoff=jfoff+yl_zspec%nspec2g*yl_zspec%nflevg
    ENDDO
  ENDIF
  CALL deallocate_spec(yl_zspec)
ENDIF

! TOVS variable if needed
! -----------------------
IF (yd_cv%ltovscv) THEN
  DO jf=1,NVATOVV
    DO jj=1,NOBTOVBP(myproc)
      ii=ii+1
      kindx(ii)=jfoff+NVATOVOFF(myproc)+jj
    ENDDO
    jfoff=jfoff+NOBTOVG
  ENDDO
ENDIF
 
! TS variable if needed
! -----------------------
IF (yd_cv%ltscv) THEN
  DO jj=1,NOBNTVBP(myproc)
    ii=ii+1
    kindx(ii)=jfoff+NVATSOFF(myproc)+jj
  ENDDO
  jfoff=jfoff+NOBNTVG
ENDIF


! LAM variable if needed
! -----------------------
IF (yd_cv%lam1d) THEN
  DO jf=1,yd_cv%ns1d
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
IF (yd_cv%npara>0) THEN
  DO jf=1,yd_cv%npara
    ii=ii+1
    kindx(ii)=jfoff+jf
  ENDDO
  jfoff=jfoff+yd_cv%npara
ENDIF

IF (ii/=yd_cv%nsizel) CALL ABOR1('GET_CVINDEX: ii /= nsizel')

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GET_CVINDEX',1,ZHOOK_HANDLE)
END SUBROUTINE GET_CVINDEX

! ------------------------------------------------------------------

SUBROUTINE GET_CVLENGTHS(yd_cv, klen)

! Get length of local component of yd_cv on each proc.

TYPE(control_vector), INTENT(IN) :: yd_cv
INTEGER(KIND=JPIM), INTENT(OUT) :: klen(NPROC)

TYPE(SPECTRAL_FIELD) :: yl_zspec
INTEGER(KIND=JPIM) :: jp,ja,jb,ia,ib,ispec2,jm,im,ilen,jscale,imylen
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GET_CVLENGTHS',0,ZHOOK_HANDLE)

DO jp=1,NPROC
  CALL PE2SET(jp,ia,ib,ja,jb)

! initial condition
! -----------------
  IF (yd_cv%linitcv) THEN
    IF (yd_cv%lwaveletjb) THEN
      if (yd_cv%nscales==NSCALES) then
        klen(jp) = NPROMA*(NFLEVG*yd_cv%ns3d+yd_cv%ns2d)*SUM((NGPTOTL(:,ia,ib)+NPROMA-1)/NPROMA)
      else
        klen(jp) = NPROMA*(NFLEVG*yd_cv%ns3d+yd_cv%ns2d) &
                & *( 2*((NGPTOTL(2+NSCALES-yd_cv%nscales,ia,ib)+NPROMA-1)/NPROMA)      &
                &   +SUM((NGPTOTL(3+NSCALES-yd_cv%nscales:,ia,ib)+NPROMA-1)/NPROMA))
      endif

      IF (jp==MYPROC) THEN
        if (yd_cv%nscales==NSCALES) then
          imylen = nproma*(nflevg*yd_cv%ns3d+yd_cv%ns2d)*sum(NBLOCKSL(:))
        else
          imylen = nproma*(nflevg*yd_cv%ns3d+yd_cv%ns2d) &
                & *(2*nblocksl(2+NSCALES-yd_cv%nscales)+sum(nblocksl(3+NSCALES-yd_cv%nscales:)))
        endif
        IF (klen(jp)/=imylen) THEN
          WRITE (NULOUT,*) 'GET_CVLENGTHS: Error calculating initicv lengths'
          WRITE (NULOUT,*) 'GET_CVLENGTHS: jp=',jp,' klen(jp)=',klen(jp),' imylen=',imylen
          CALL ABOR1 ('GET_CVLENGTHS: Error calculating initicv lengths')
        ENDIF
      ENDIF
    ELSE
      CALL inq_spec(yl_zspec,yd_cv%nsmax,yd_cv%nmsmax,yd_cv%ns3d,yd_cv%ns2d,yd_cv%ns1d)
      ispec2=0
      IF (.NOT.LELAM) THEN
        DO jm=1,yl_zspec%NUMPP(ja)
          im=yl_zspec%ms_proc(jm,ja)
          ilen=yl_zspec%nsmax-im+1
          ispec2=ispec2+2*ilen
        ENDDO
      ELSE
        DO jm=1,yl_zspec%NUMPP(ja)
          im=yl_zspec%ms_proc(jm,ja)
          ilen=yl_zspec%ncpl4m(im)
          ispec2=ispec2+ilen
        ENDDO
      ENDIF
      klen(jp)=ispec2*yl_zspec%ns3d*yl_zspec%numll(jb)  ! 3D fields
      klen(jp)=klen(jp)+ispec2*yl_zspec%ns2l(jb)     ! 2D fields
      CALL deallocate_spec(yl_zspec)
    ENDIF
  ELSE
    klen(jp)=0
  ENDIF

! model error
! -----------
  IF (yd_cv%lmoderr) THEN
    CALL inq_spec(yl_zspec,yd_cv%nserr,yd_cv%nserr,yd_cv%ns3d,yd_cv%ns2d,yd_cv%ns1d)
    ispec2=0
    IF (.NOT.LELAM) THEN
      DO jm=1,yl_zspec%NUMPP(ja)
        im=yl_zspec%ms_proc(jm,ja)
        ilen=yl_zspec%nsmax-im+1
        ispec2=ispec2+2*ilen
      ENDDO
    ELSE
      DO jm=1,yl_zspec%NUMPP(ja)
        im=yl_zspec%ms_proc(jm,ja)
        ilen=yl_zspec%ncpl4m(im)
        ispec2=ispec2+ilen
      ENDDO
    ENDIF
    klen(jp)=klen(jp)+ispec2*yl_zspec%ns3d*yl_zspec%numll(jb) ! 3D fields
    klen(jp)=klen(jp)+ispec2*yl_zspec%ns2l(jb)             ! 2D fields
    CALL deallocate_spec(yl_zspec)
  ENDIF

! TOVS variable
! -------------
  IF (yd_cv%ltovscv) THEN
    klen(jp)=klen(jp)+NVATOVV*NOBTOVBP(jp)
  ENDIF
 
! TS variable
! -------------
  IF (yd_cv%ltscv) THEN
    klen(jp)=klen(jp)+NOBNTVBP(jp)
  ENDIF


! LAM variable
! ------------
  IF (yd_cv%lam1d) THEN
    klen(jp)=klen(jp)+yd_cv%ns1d*numll(jb)
  ENDIF

! PARAM variable
! --------------
  klen(jp)=klen(jp)+yd_cv%npara

ENDDO

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:GET_CVLENGTHS',1,ZHOOK_HANDLE)
END SUBROUTINE GET_CVLENGTHS

! ------------------------------------------------------------------

SUBROUTINE PACK_CV(yd_cv,kcv,pcv,kbuf,pbuf)

! Arrange global cv in send buffer.

TYPE(CONTROL_VECTOR), INTENT(IN) :: yd_cv
INTEGER(KIND=JPIM), INTENT(IN) :: kcv,kbuf
REAL(KIND=JPRB), INTENT(IN)  :: pcv(kcv)
REAL(KIND=JPRB), INTENT(OUT) :: pbuf(kbuf)

TYPE(SPECTRAL_FIELD) :: yl_zspec
INTEGER(KIND=JPIM) :: jp,ja,jb,ia,ib,ii,jf,jfoff,jm,im,ilen,jsoff,jn,il,jl,jj,ifoff, &
                    & jscale, jrof, icend, ibl, inflds, igp, igptot, iaaaarrrrgh, &
                    & ioff, igl2, igl1, ilast, jlon, jgl, iloff, igloff, jkglo, iscale
REAL(KIND=JPRB), ALLOCATABLE :: zgploc(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:PACK_CV',0,ZHOOK_HANDLE)

ii=0
DO jp=1,NPROC
  jfoff=0
  CALL PE2SET(jp,ia,ib,ja,jb)

! Pack initial condition (but not if wavelet Jb)
! ----------------------------------------------
  IF (yd_cv%linitcv) THEN
    IF (yd_cv%lwaveletjb) THEN

      inflds = nflevg*yd_cv%ns3d+yd_cv%ns2d

      DO jscale=1,yd_cv%nscales
        iscale=max(jscale,2)+NSCALES-yd_cv%nscales

        igptot=GRID_DEFINITION(iscale)%NGPTOTL(ia,ib)
        ALLOCATE (zgploc(igptot))

        DO jf=1,inflds
          IGLOFF = GRID_DEFINITION(iscale)%NPTRFRSTLAT(ia)
          IGL1 =   GRID_DEFINITION(iscale)%NFRSTLAT(ia)
          IGL2 =   GRID_DEFINITION(iscale)%NLSTLAT(ia)
          IOFF = 0

          IF (ia>1) THEN
            IF( GRID_DEFINITION(iscale)%NLSTLAT(ia-1) == GRID_DEFINITION(iscale)%NFRSTLAT(ia) )THEN
              ILAST = GRID_DEFINITION(iscale)%NLSTLAT(ia-1)-1
            ELSE
              ILAST = GRID_DEFINITION(iscale)%NLSTLAT(ia-1)
            ENDIF
            DO JJ=GRID_DEFINITION(iscale)%NFRSTLAT(1),ILAST
              IOFF = IOFF+GRID_DEFINITION(iscale)%NLOENG(JJ)
            ENDDO
          ENDIF
  
          ILEN = 0
          ILOFF = 0
          DO JGL=IGL1,IGL2
            DO JLON=1,GRID_DEFINITION(iscale)%NONL(IGLOFF+JGL-IGL1,ib)
              iaaaarrrrgh = IOFF+ILOFF+GRID_DEFINITION(iscale)%NSTA(IGLOFF+JGL-IGL1,ib)+JLON-1 &
                           & + jfoff
              zgploc(ILEN+JLON) =pcv(iaaaarrrrgh)
            ENDDO
            ILEN = ILEN + GRID_DEFINITION(iscale)%NONL(IGLOFF+JGL-IGL1,ib)
            ILOFF = ILOFF + GRID_DEFINITION(iscale)%NLOENG(JGL)
          ENDDO

          igp = 0
          DO jkglo=1,igptot,NPROMA
            ICEND=MIN(NPROMA,igptot-JKGLO+1)
            IBL=(JKGLO-1)/NPROMA+1
            DO jrof=1,ICEND
              igp = igp + 1
              pbuf(ii+jrof+NPROMA*(jf-1+inflds*(ibl-1))) = zgploc(igp)
            ENDDO
          ENDDO

!         increment the offset into the gathered control vector
          jfoff=jfoff+GRID_DEFINITION(iscale)%NGPTOTG

        ENDDO

        DEALLOCATE (zgploc)

!       increment the offset into the send buffer
        ii=ii+NPROMA*inflds*((igptot+NPROMA-1)/NPROMA)
      ENDDO

    ELSE
      CALL inq_spec(yl_zspec,yd_cv%nsmax,yd_cv%nmsmax,yd_cv%ns3d,yd_cv%ns2d,yd_cv%ns1d)
      IF (.NOT.LELAM) THEN
        DO jf=1,yl_zspec%ns2l(jb)
          DO jm=1,yl_zspec%NUMPP(ja)
            im=yl_zspec%ms_proc(jm,ja)
            ilen=2*(yl_zspec%nsmax-im+1)
            jsoff=jfoff+yl_zspec%NASM0G(im)-1
            DO jn=1,ilen
              ii=ii+1
              pbuf(ii)=pcv(jsoff+jn)
            ENDDO
          ENDDO
          jfoff=jfoff+yl_zspec%nspec2g
        ENDDO
      ELSE
        DO jf=1,yl_zspec%ns2l(jb)
          DO jm=1,yl_zspec%NUMPP(ja)
            im=yl_zspec%ms_proc(jm,ja)
            ilen=yl_zspec%ncpl4m(im)
            jsoff=jfoff+yl_zspec%NESM0G(im)-1
            DO jn=1,ilen
              ii=ii+1
              pbuf(ii)=pcv(jsoff+jn)
            ENDDO
          ENDDO
          jfoff=jfoff+yl_zspec%nspec2g
        ENDDO
      ENDIF
      jfoff=yl_zspec%nspec2g*yl_zspec%ns2g
      IF (.NOT.LELAM) THEN
        DO jf=1,yl_zspec%ns3d
          DO jm=1,yl_zspec%NUMPP(ja)
            im=yl_zspec%ms_proc(jm,ja)
            ilen=2*(yl_zspec%nsmax-im+1)
            jsoff=jfoff+(yl_zspec%NASM0G(im)-1)*yl_zspec%nflevg
            DO jn=1,ilen
              DO jl=1,yl_zspec%numll(jb)
                il=yl_zspec%nptrll(jb)+jl-1
                ii=ii+1
                pbuf(ii)=pcv(jsoff+il)
              ENDDO
              jsoff=jsoff+yl_zspec%nflevg
            ENDDO
          ENDDO
          jfoff=jfoff+yl_zspec%nspec2g*yl_zspec%nflevg
        ENDDO
      ELSE
        DO jf=1,yl_zspec%ns3d
          DO jm=1,yl_zspec%NUMPP(ja)
            im=yl_zspec%ms_proc(jm,ja)
            ilen=yl_zspec%ncpl4m(im)
            jsoff=jfoff+(yl_zspec%NESM0G(im)-1)*yl_zspec%nflevg
            DO jn=1,ilen
              DO jl=1,yl_zspec%numll(jb)
                il=yl_zspec%nptrll(jb)+jl-1
                ii=ii+1
                pbuf(ii)=pcv(jsoff+il)
              ENDDO
              jsoff=jsoff+yl_zspec%nflevg
            ENDDO
          ENDDO
          jfoff=jfoff+yl_zspec%nspec2g*yl_zspec%nflevg
        ENDDO
      ENDIF
      CALL deallocate_spec(yl_zspec)
    ENDIF
  ENDIF

! Pack model error if needed
! --------------------------
  IF (yd_cv%lmoderr) THEN
    CALL inq_spec(yl_zspec,yd_cv%nserr,yd_cv%nserr,yd_cv%ns3d,yd_cv%ns2d,yd_cv%ns1d)
    ifoff=jfoff
    IF (.NOT.LELAM) THEN
      DO jf=1,yl_zspec%ns2l(jb)
        DO jm=1,yl_zspec%NUMPP(ja)
          im=yl_zspec%ms_proc(jm,ja)
          ilen=2*(yl_zspec%nsmax-im+1)
          jsoff=ifoff+yl_zspec%NASM0G(im)-1
          DO jn=1,ilen
            ii=ii+1
            pbuf(ii)=pcv(jsoff+jn)
          ENDDO
        ENDDO
        ifoff=ifoff+yl_zspec%nspec2g
      ENDDO
    ELSE
      DO jf=1,yl_zspec%ns2l(jb)
        DO jm=1,yl_zspec%NUMPP(ja)
          im=yl_zspec%ms_proc(jm,ja)
          ilen=yl_zspec%ncpl4m(im)
          jsoff=ifoff+yl_zspec%NESM0G(im)-1
          DO jn=1,ilen
            ii=ii+1
            pbuf(ii)=pcv(jsoff+jn)
          ENDDO
        ENDDO
        ifoff=ifoff+yl_zspec%nspec2g
      ENDDO
    ENDIF
    jfoff=jfoff+yl_zspec%nspec2g*yl_zspec%ns2g
    IF (.NOT.LELAM) THEN
      DO jf=1,yl_zspec%ns3d
        DO jm=1,yl_zspec%NUMPP(ja)
          im=yl_zspec%ms_proc(jm,ja)
          ilen=2*(yl_zspec%nsmax-im+1)
          jsoff=jfoff+(yl_zspec%NASM0G(im)-1)*yl_zspec%nflevg
          DO jn=1,ilen
            DO jl=1,yl_zspec%numll(jb)
              il=yl_zspec%nptrll(jb)+jl-1
              ii=ii+1
              pbuf(ii)=pcv(jsoff+il)
            ENDDO
            jsoff=jsoff+yl_zspec%nflevg
          ENDDO
        ENDDO
        jfoff=jfoff+yl_zspec%nspec2g*yl_zspec%nflevg
      ENDDO
    ELSE
      DO jf=1,yl_zspec%ns3d
        DO jm=1,yl_zspec%NUMPP(ja)
          im=yl_zspec%ms_proc(jm,ja)
          ilen=yl_zspec%ncpl4m(im)
          jsoff=jfoff+(yl_zspec%NESM0G(im)-1)*yl_zspec%nflevg
          DO jn=1,ilen
            DO jl=1,yl_zspec%numll(jb)
              il=yl_zspec%nptrll(jb)+jl-1
              ii=ii+1
              pbuf(ii)=pcv(jsoff+il)
            ENDDO
            jsoff=jsoff+yl_zspec%nflevg
          ENDDO
        ENDDO
        jfoff=jfoff+yl_zspec%nspec2g*yl_zspec%nflevg
      ENDDO
    ENDIF
    CALL deallocate_spec(yl_zspec)
  ENDIF

! Pack TOVS variable if needed
! ----------------------------
  IF (yd_cv%ltovscv) THEN
    DO jf=1,NVATOVV
      DO jj=1,NOBTOVBP(jp)
        ii=ii+1
        pbuf(ii)=pcv(jfoff+NVATOVOFF(jp)+jj)
      ENDDO
      jfoff=jfoff+NOBTOVG
    ENDDO
  ENDIF
 
! Pack TS variable if needed
! ----------------------------
  IF (yd_cv%ltscv) THEN
    DO jj=1,NOBNTVBP(jp)
      ii=ii+1
      pbuf(ii)=pcv(jfoff+NVATSOFF(jp)+jj)
    ENDDO
    jfoff=jfoff+NOBNTVG
  ENDIF


! Pack LAM variable if needed
! ----------------------------
  IF (yd_cv%lam1d) THEN
    DO jf=1,yd_cv%ns1d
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
  IF (yd_cv%npara>0) THEN
    DO jf=1,yd_cv%npara
      ii=ii+1
      pbuf(ii)=pcv(jfoff+jf)
    ENDDO
    jfoff=jfoff+yd_cv%npara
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
INTEGER(KIND=JPIM) :: jp,ja,jb,ia,ib,ii,jf,jfoff,jm,im,ilen,jsoff,jn,il,jl,jj,ifoff, &
                    & jscale, jrof, icend, ibl, inflds, igp, igptot, iaaaarrrrgh, &
                    & ioff, igl2, igl1, ilast, jlon, jgl, iloff, igloff, jkglo, iscale
REAL(KIND=JPRB), ALLOCATABLE :: zgploc(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONTROL_VECTORS_COMM:UNPACK_CV',0,ZHOOK_HANDLE)

! Unpack initial condition (but not if wavelet Jb)
! ------------------------------------------------
ii=0
DO jp=1,NPROC
  jfoff=0
  CALL PE2SET(jp,ia,ib,ja,jb)

  IF (YD_CV%linitcv) THEN
    IF (YD_CV%lwaveletjb) THEN

      inflds = nflevg*yd_cv%ns3d+yd_cv%ns2d

      DO jscale=1,yd_cv%nscales
        iscale=max(jscale,2)+NSCALES-yd_cv%nscales

        igptot=GRID_DEFINITION(iscale)%NGPTOTL(ia,ib)
        ALLOCATE (zgploc(igptot))

        DO jf=1,inflds
          igp = 0
          DO jkglo=1,igptot,NPROMA
            ICEND=MIN(NPROMA,igptot-JKGLO+1)
            IBL=(JKGLO-1)/NPROMA+1
            DO jrof=1,ICEND
              igp = igp + 1
              zgploc(igp) = pbuf(ii+jrof+NPROMA*(jf-1+inflds*(ibl-1)))
            ENDDO
          ENDDO

          IGLOFF = GRID_DEFINITION(iscale)%NPTRFRSTLAT(ia)
          IGL1 =   GRID_DEFINITION(iscale)%NFRSTLAT(ia)
          IGL2 =   GRID_DEFINITION(iscale)%NLSTLAT(ia)
          IOFF = 0

          IF (ia>1) THEN
            IF( GRID_DEFINITION(iscale)%NLSTLAT(ia-1) == GRID_DEFINITION(iscale)%NFRSTLAT(ia) )THEN
              ILAST = GRID_DEFINITION(iscale)%NLSTLAT(ia-1)-1
            ELSE
              ILAST = GRID_DEFINITION(iscale)%NLSTLAT(ia-1)
            ENDIF
            DO JJ=GRID_DEFINITION(iscale)%NFRSTLAT(1),ILAST
              IOFF = IOFF+GRID_DEFINITION(iscale)%NLOENG(JJ)
            ENDDO
          ENDIF
  
          ILEN = 0
          ILOFF = 0
          DO JGL=IGL1,IGL2
            DO JLON=1,GRID_DEFINITION(iscale)%NONL(IGLOFF+JGL-IGL1,ib)
              iaaaarrrrgh = IOFF+ILOFF+GRID_DEFINITION(iscale)%NSTA(IGLOFF+JGL-IGL1,ib)+JLON-1 &
                           & + jfoff
              pcv(iaaaarrrrgh) = zgploc(ILEN+JLON)
            ENDDO
            ILEN = ILEN + GRID_DEFINITION(iscale)%NONL(IGLOFF+JGL-IGL1,ib)
            ILOFF = ILOFF + GRID_DEFINITION(iscale)%NLOENG(JGL)
          ENDDO

!         increment the offset into the gathered control vector
          jfoff=jfoff+GRID_DEFINITION(iscale)%NGPTOTG

        ENDDO

        DEALLOCATE (zgploc)

!       increment the offset into the send buffer
        ii=ii+NPROMA*inflds*((igptot+NPROMA-1)/NPROMA)
      ENDDO

    ELSE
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
    ENDIF
  ENDIF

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

! Unpack TS variable if needed
! ------------------------------
  IF (YD_CV%ltscv) THEN
    DO jj=1,NOBNTVBP(jp)
      ii=ii+1
      pcv(jfoff+NVATSOFF(jp)+jj)=pbuf(ii)
    ENDDO
    jfoff=jfoff+NOBNTVG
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
