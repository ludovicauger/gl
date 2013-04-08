program test

! Author : ??
! Modified :
!      D. Paradis & R. El Khatib : 04-07-22 GRIBEX

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE MPL_MODULE  ,ONLY : MPL_RECV, MPL_SEND, MPL_INIT, MPL_END, MPL_BARRIER, &
     &                  MPL_BUFFER_METHOD, MPL_MYRANK
USE SET2PE_MOD      ,ONLY : SET2PE
USE ABORT_TRANS_MOD ,ONLY : ABORT_TRANS

IMPLICIT NONE

INTEGER(KIND=JPIM) :: I_NSMAX,I_NDGL,nproc,nprgpns,nprgpew,nprtrw,nprtrv
INTEGER(KIND=JPIM) :: I_NDLON,I_NMSMAX
INTEGER(KIND=JPIM) :: I_NOUT,I_MYPROC,I_NSPECG,I_NSPEC2G,ifgathg
INTEGER(KIND=JPIM) :: I_NFLEV
INTEGER(KIND=JPIM) :: jlev,ii,j,I_NFLEVG,jj,itag,ilen,ja,isnd
INTEGER(KIND=JPIM) :: I_NSPEC2,I_NGPTOTG,I_NGPTOT,I_NPROMA,I_NGPBLKS,I_MYSETV
INTEGER(KIND=JPIM) ,allocatable :: I_NLOEN(:),ito(:)
!rg
INTEGER(KIND=JPIM) ,allocatable :: isnax(:),ismax(:),iilev(:)
INTEGER(KIND=JPIM) :: I_NDGUX
REAL(KIND=JPRB) :: Z_EXWN,Z_EYWN
!rg
REAL(KIND=JPRB) , allocatable :: zspec(:,:),zvor(:,:),zdiv(:,:)
REAL(KIND=JPRB) , allocatable :: zspecg(:,:),zspec2(:,:),znorm(:)
REAL(KIND=JPRB) , allocatable :: znorm1t(:),znorm2t(:)
REAL(KIND=JPRB) , allocatable :: znorm1d(:),znorm2d(:)
REAL(KIND=JPRB) , allocatable :: znorm1v(:),znorm2v(:),zsend(:)
REAL(KIND=JPRB) , allocatable :: zg(:,:,:),zgg(:,:),zvorg(:,:),zdivg(:,:)
REAL(KIND=JPRB) , allocatable :: zmeanu(:),zmeanv(:),zmeanug(:),zmeanvg(:)
REAL(KIND=JPRB) , allocatable :: zzmeanuvg(:,:),zzmeanuv(:)
INTEGER(KIND=JPIM) :: ifrom(1000),ivset(1000),ibset

CHARACTER (LEN = 6) ::  clname
CHARACTER (LEN = 10) ::  clname1

CHARACTER(100):: CL_CFD
INTEGER(KIND=JPIM) :: I_NUFD,I_NBI,IREP,I,IOFF
LOGICAL :: LSPLIT , LMPOFF
INTEGER(KIND=JPIM),PARAMETER :: I_NBRART=3
INTEGER(KIND=JPIM),PARAMETER :: I_DIM1=512,I_DIM2=512
INTEGER(KIND=JPIM),PARAMETER :: dim=I_DIM1*I_DIM2
CHARACTER(16) :: CL_CNMCA
CHARACTER(6),dimension(1:I_NBRART) :: CL_CPREF
INTEGER(KIND=JPIM) :: ILEV
CHARACTER(16),dimension(1:I_NBRART) :: CL_CVARFA
INTEGER(KIND=JPIM) :: ITYPTR,ITRUNC
REAL(KIND=JPRB) :: ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,Z_VP00
INTEGER(KIND=JPIM),allocatable :: INLOPA(:)
INTEGER(KIND=JPIM),allocatable :: INZOPA(:)
INTEGER(KIND=JPIM),allocatable :: I_ZGEOM(:)
REAL(KIND=JPRB),allocatable ::Z_VALH(:),Z_VBH(:)
REAL(KIND=JPRB),allocatable :: Z_DATA(:,:,:)
REAL(KIND=JPRB),allocatable :: Z_DATAG(:)
INTEGER(KIND=JPIM) :: JC
LOGICAL :: LL_LDGARD
INTEGER(KIND=JPIM) :: JM,JN,ISP,IFTM,ISP0,ISP1,ISP2,ISP3
REAL(KIND=JPRB),allocatable :: Z_PSPFILE(:,:),Z_PSPBUF(:,:)
REAL(KIND=JPRB),allocatable :: ZSPU(:,:),ZSPV(:,:)
REAL(KIND=JPRB),allocatable :: ZSPDIV(:,:),ZSPVOR(:,:)
INTEGER(KIND=JPIM) ,allocatable :: I_NDIM0G1(:)
REAL(KIND=JPRB) :: ZN,ZM
!REAL_B,ALLOCATABLE :: zbuf_data(:,:,:)
!REAL_B,ALLOCATABLE :: zbuf_data(:)
!REAL_B,ALLOCATABLE :: zbufr_data(:)
!REAL_B,ALLOCATABLE :: zbufr_data(:)
INTEGER(KIND=JPIM) :: jproc
INTEGER(KIND=JPIM) ,allocatable :: I_NPRCIDS(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: INBITS, ISTRON, IPUILA
INTEGER(KIND=JPIM), ALLOCATABLE :: INGRIB(:,:)
LOGICAL   :: LLEXIST
LOGICAL   :: LLCOSP=.TRUE.
!*********************************************************************

NAMELIST/NAMTEST/NPRGPNS,NPRTRW,NPROC,NPRGPEW,NPRTRV,LSPLIT,LMPOFF

interface
#include "setup_trans0.h"
#include "esetup_trans.h"
#include "einv_trans.h"
#include "edir_trans.h"
#include "edist_spec.h"
#include "egath_spec.h"
#include "egath_grid.h"
#include "etrans_inq.h"
#include "especnorm.h"
end interface

!***********************************************************************
IF (LHOOK) CALL DR_HOOK('TEST',0,ZHOOK_HANDLE)
nprgpew=1
nprtrv=1
lsplit=.false.
LMPOFF=.FALSE.
READ(4,NAMTEST)
if(nproc > 1 .or. .NOT.LMPOFF ) then
  call mpl_init
  I_MYPROC = mpl_myrank()
  write(*,*) "i am on proc no ",I_MYPROC
  I_NOUT = 20+I_MYPROC
  write(clname,'(a,i2.2)') 'out.',I_MYPROC
  open(I_NOUT,file=clname)
  allocate(I_NPRCIDS(nproc))
  do jproc=1,nproc
    I_NPRCIDS(jproc)=jproc
  enddo
  call mpl_buffer_method(kmp_type=2,kmbx_size=800000,kprocids=I_NPRCIDS)

else
  I_NOUT = 6
  write(I_NOUT,*)'voila le fichier de sortie'
  I_MYPROC=1
endif
I_MYSETV=mod(I_MYPROC-1,nprtrv)+1
write(I_NOUT,*) 'namelist finished'
!***********************************************************************
!**********************************
I_NPROMA=8
itag=1
CL_CFD='inputfile'
I_NUFD=97
CL_CNMCA='CADRE.STANDARD0 '
CALL FAITOU(IREP,I_NUFD,.TRUE.,CL_CFD,'OLD',.FALSE.,.FALSE.,1,0,I_NBI,CL_CNMCA)
allocate(inlopa(I_DIM1))
allocate(inzopa(I_DIM2))
allocate(I_ZGEOM(I_DIM1))
allocate(Z_VALH(I_DIM1))
allocate(Z_VBH(I_DIM1))
CALL FACIES(CL_CNMCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRUNC,&
 & I_NDGL,I_NDLON,INLOPA,INZOPA,I_ZGEOM,I_NFLEVG,Z_VP00,Z_VALH,Z_VBH,LL_LDGARD)
I_NFLEVG=5
I_NDGUX=INLOPA(6)
CL_CPREF(1)='S'
CL_CPREF(2)='S'
CL_CPREF(3)='S'
CL_CVARFA(1)='WIND.U.PHYS     '
CL_CVARFA(2)='WIND.V.PHYS     '
CL_CVARFA(3)='TEMPERATURE     '
allocate(Z_DATA(dim,I_NFLEVG,I_NBRART))
allocate(Z_DATAG(dim))
ALLOCATE(INGRIB(I_NFLEVG,I_NBRART))
Z_DATA=-9999.9999
do ilev=1,I_NFLEVG
  DO JC=1,I_NBRART
    CALL FANION(IREP,I_NUFD,CL_CPREF(JC),ILEV,CL_CVARFA(JC),LLEXIST,LLCOSP,&
     & INGRIB(ilev,JC),INBITS,ISTRON,IPUILA)
    CALL FACILE(IREP,I_NUFD,CL_CPREF(JC),ILEV,CL_CVARFA(JC),Z_DATAG,.TRUE.)
    Z_DATA(:,ilev,JC)=Z_DATAG(:)
    if ( irep==0. ) then
      WRITE(I_NOUT,*) 'Variable ',CL_CVARFA(JC),' on the level ',&
       & ILEV,' with prefix ',CL_CPREF(JC),' has been read'
    else
      WRITE(I_NOUT,*) 'Variable ',CL_CVARFA(JC),' on the level ',&
       & ILEV,' with prefix ',CL_CPREF(JC),' not found'
    ENDIF
  ENDDO
ENDDO
deallocate(Z_DATAG)
CALL FAIRME(IREP,I_NUFD,'UNKNOWN')
write(I_NOUT,*) 'reading file finished'
deallocate(inlopa)
deallocate(inzopa)
deallocate(I_ZGEOM)
deallocate(Z_VALH)
deallocate(Z_VBH)
!**********************************
I_NSMAX=itrunc
I_NMSMAX=abs(ITYPTR)
write(I_NOUT,*) 'I_NSMAX=',I_NSMAX
write(I_NOUT,*) 'I_NMSMAX=',I_NMSMAX
allocate(isnax(0:I_NMSMAX))
allocate(ismax(0:I_NSMAX))
call ellips(I_NSMAX,I_NMSMAX,isnax,ismax)
write(I_NOUT,*) 'definition of ellips:'
write(I_NOUT,*) 'isnax:',isnax
write(I_NOUT,*) 'ismax:',ismax
!**********************************
I_NSPECG=0
do j=0,I_NMSMAX
  I_NSPECG=I_NSPECG+2*(isnax(j)+1)
enddo
write(I_NOUT,*) 'I_NSPECG=',I_NSPECG
I_NSPEC2G=I_NSPECG*2
write(I_NOUT,*) 'I_NSPEC2G=',I_NSPEC2G
!*************************************
allocate(I_NLOEN(I_NDGL))
I_NLOEN(:) = I_NDLON
call setup_trans0(kpromatr=4,kout=I_NOUT,kerr=0,kprintlev=2,kmax_resol=2,&
 & KPRGPNS=nprgpns,KPRGPEW=nprgpew,KPRTRW=nprtrw)
write(I_NOUT,*) I_MYPROC,'after setup_trans0'

Z_EXWN=0.3926377e-05
Z_EYWN=0.5453301e-05
call esetup_trans(KMSMAX=I_NMSMAX,KSMAX=I_NSMAX,KDGL=I_NDGL,KDGUX=I_NDGUX, &
 & KLOEN=I_NLOEN,LDSPLIT=lsplit,pexwn=Z_EXWN,peywn=Z_EYWN)
write(0,*) I_MYPROC,'after esetup_trans'
call etrans_inq(kspec2=I_NSPEC2,kgptot=I_NGPTOT,kgptotg=I_NGPTOTG)
write(0,*) 'I_NGPTOTG=',I_NGPTOTG
I_NGPBLKS= (I_NGPTOT-1)/I_NPROMA+1
write(I_NOUT,*) 'I_NGPBLKS=',I_NGPBLKS
write(I_NOUT,*) 'I_NSPEC2=',I_NSPEC2,' I_NGPTOT=',I_NGPTOT
write(0,*) 'I_NSPEC2=',I_NSPEC2,' I_NGPTOT=',I_NGPTOT,'on proc ',I_MYPROC
write(I_NOUT,*) 'setup finished'
call flush(I_NOUT)
!********************************************

!****************************************
allocate(ZSPU(I_NFLEVG,I_NSPEC2G))
allocate(ZSPV(I_NFLEVG,I_NSPEC2G))
allocate(ZSPDIV(I_NFLEVG,I_NSPEC2G))
allocate(ZSPVOR(I_NFLEVG,I_NSPEC2G))
DO jlev=1,I_NFLEVG
  DO i=1,I_NSPEC2G
    ZSPU(jlev,i)=Z_DATA(i,jlev,1)
    ZSPV(jlev,i)=Z_DATA(i,jlev,2)
  ENDDO
ENDDO
DO jlev=1,I_NFLEVG
  II=0
  DO JN=0,I_NSMAX
    DO JM=0,ISMAX(JN)
      II=II+1
      ISP0=II
      ISP1=II+1
      ISP2=II+2
      ISP3=II+3
      ZN=REAL(JN)
      ZM=REAL(JM)
      ZSPDIV(jlev,II)=-ZN*Z_EYWN*ZSPV(jlev,ISP1)-ZM*Z_EXWN*ZSPU(jlev,ISP2)
      ZSPVOR(jlev,II)=ZN*Z_EYWN*ZSPU(jlev,ISP1)-ZM*Z_EXWN*ZSPV(jlev,ISP2)
      II=II+1
      ZSPDIV(jlev,II)=ZN*Z_EYWN*ZSPV(jlev,ISP0)-ZM*Z_EXWN*ZSPU(jlev,ISP3)
      ZSPVOR(jlev,II)=-ZN*Z_EYWN*ZSPU(jlev,ISP0)-ZM*Z_EXWN*ZSPV(jlev,ISP3)
      II=II+1
      ZSPDIV(jlev,II)=-ZN*Z_EYWN*ZSPV(jlev,ISP3)+ZM*Z_EXWN*ZSPU(jlev,ISP0)
      ZSPVOR(jlev,II)=ZN*Z_EYWN*ZSPU(jlev,ISP3)+ZM*Z_EXWN*ZSPV(jlev,ISP0)
      II=II+1
      ZSPDIV(jlev,II)=ZN*Z_EYWN*ZSPV(jlev,ISP2)+ZM*Z_EXWN*ZSPU(jlev,ISP1)
      ZSPVOR(jlev,II)=-ZN*Z_EYWN*ZSPU(jlev,ISP2)+ZM*Z_EXWN*ZSPV(jlev,ISP1)
    ENDDO
  ENDDO
ENDDO
write(I_NOUT,*) 'Computing of divergence and vorticity finished'
DO jlev=1,I_NFLEVG
  DO i=1,I_NSPEC2G
    Z_DATA(i,jlev,1)=ZSPVOR(jlev,i)
    Z_DATA(i,jlev,2)=ZSPDIV(jlev,i)
  ENDDO
ENDDO
!**************************************
allocate(zmeanug(I_NFLEVG))
allocate(zmeanvg(I_NFLEVG))
zmeanug(1:I_NFLEVG)=ZSPU(1:I_NFLEVG,1)
zmeanvg(1:I_NFLEVG)=ZSPV(1:I_NFLEVG,1)
!**************************************

!*******************************************
allocate(I_NDIM0G1(0:I_NMSMAX))
call etrans_inq(kdim0g=I_NDIM0G1)
write(I_NOUT,*) 'I_NDIM0G1: ',I_NDIM0G1
! Rearrange spectral data structure (see espareord)
allocate(Z_PSPFILE(I_NFLEVG,I_NSPEC2G))
allocate(Z_PSPBUF(I_NFLEVG,I_NSPEC2G))
if (I_MYPROC == 1) then
  open(unit=17,file='avant.glob.nonreorg')
  do j=1,I_NSPEC2G
    write(17,*) Z_DATA(j,1,3)
  enddo
  close(17)
endif
DO JC=1,3
  DO jlev=1,I_NFLEVG
    IF (.NOT.(INGRIB(JLEV,JC)==-1 .OR. INGRIB(JLEV,JC)==3)) THEN
      II=0
      DO JN=0,I_NSMAX
        IOFF=0
        DO JM=0,ISMAX(JN)
          DO IFTM=1,4
            ISP=IOFF+4*JN+IFTM
            II=II+1
            Z_PSPFILE(JLEV,II)=Z_DATA(II,JLEV,JC)
            Z_PSPBUF(JLEV,ISP)=Z_PSPFILE(JLEV,II)
          ENDDO
          IOFF=IOFF+4*(ISNAX(JM)+1)
        ENDDO
      ENDDO
      Z_DATA(1:I_NSPEC2G,JLEV,JC)=Z_PSPBUF(JLEV,1:I_NSPEC2G)
    ENDIF
  ENDDO
ENDDO

!rgDO JC=1,3
!   DO jlev=1,NFLEVG
!     II=0
!     DO JN=0,NSMAX
!       DO JM=0,ISMAX(JN)
!          DO IFTM=0,3
!            ISP=NDIM0G1(JM)+4*JN+IFTM
!            II=II+1
!            PSPFILE(JLEV,II)=data(II,JLEV,JC)
!            PSPBUF(JLEV,ISP)=PSPFILE(JLEV,II)
!          ENDDO
!       ENDDO
!     ENDDO
!     DATA(1:NSPEC2G,JLEV,JC)=PSPBUF(JLEV,1:NSPEC2G)
!   ENDDO
!ENDDO
if (I_MYPROC == 1) then
  open(unit=17,file='avant.glob')
  do j=1,I_NSPEC2G
    write(17,*) Z_DATA(j,1,3)
  enddo
  close(17)
endif
deallocate(Z_PSPFILE)
deallocate(Z_PSPBUF)
write(I_NOUT,*) 'reorganisation finished'
call flush(I_NOUT)
!*******************************************
allocate(zspecg(I_NFLEVG,I_NSPEC2G))
allocate(zvorg(I_NFLEVG,I_NSPEC2G))
allocate(zdivg(I_NFLEVG,I_NSPEC2G))
do j=1,I_NFLEVG
  do i=1,I_NSPEC2G
    zvorg(j,i)=Z_DATA(i,j,1)
    zdivg(j,i)=Z_DATA(i,j,2)
    zspecg(j,i)=Z_DATA(i,j,3)
  ENDDO
enddo
!*************************************
I_NFLEV=0
do j=1,I_NFLEVG
  ivset(j)=mod(j,nprtrv)+1
  if(ivset(j) == I_MYSETV) I_NFLEV=I_NFLEV+1
enddo
write(0,*) 'I_NFLEV on ',I_MYPROC,I_NFLEV
write(I_NOUT,*)' I_NFLEV=',I_NFLEV
allocate(zspec(I_NFLEV,I_NSPEC2))
allocate(zspec2(I_NFLEV,I_NSPEC2))
allocate(zvor(I_NFLEV,I_NSPEC2))
allocate(zdiv(I_NFLEV,I_NSPEC2))
ifrom(1:I_NFLEVG)=1
zspec=300.0
write(0,*) I_MYPROC,' before edist_spec'
call edist_spec(pspecg=zspecg,kfdistg=I_NFLEVG,kfrom=ifrom,pspec=zspec,kvset=ivset)
write(0,*) I_MYPROC,' after edist_spec 1'
call edist_spec(pspecg=zvorg,kfdistg=I_NFLEVG,kfrom=ifrom,pspec=zvor,kvset=ivset)
write(0,*) I_MYPROC,' after edist_spec 2'
call edist_spec(pspecg=zdivg,kfdistg=I_NFLEVG,kfrom=ifrom,pspec=zdiv,kvset=ivset)
write(I_NOUT,*) 'distr finished'
! distribution of mean wind along vertical
allocate(zmeanu(I_NFLEV))
allocate(zmeanv(I_NFLEV))
if (nprtrv>1) then
  allocate(zzmeanuvg(nproc,2*I_NFLEVG))
  allocate(zzmeanuv(2*I_NFLEV))
  allocate(iilev(nproc))
  iilev(1:nproc)=0
  do j=1,I_NFLEVG
    ibset=ivset(j)
    do ja=1,nprtrw
      call set2pe(isnd,0,0,ja,ibset)
      isnd=I_NPRCIDS(isnd)
      iilev(isnd)=iilev(isnd)+1
      zzmeanuvg(isnd,2*(iilev(isnd)-1)+1)=zmeanug(j)
      zzmeanuvg(isnd,2*iilev(isnd))=zmeanvg(j)
    enddo
  enddo
  if (I_MYPROC == 1) then
    do jproc=1,nproc
      do jlev=1,I_NFLEVG
      enddo
    enddo
  endif
  if (I_MYPROC == 1) then
!     plain copy
    if (I_NFLEV /= iilev(1)) call ABORT_TRANS('lengths are not the same on 1')
    do j=1,I_NFLEV
      zmeanu(j)=zzmeanuvg(1,2*(j-1)+1)
      zmeanv(j)=zzmeanuvg(1,2*j)
    enddo
    allocate(zsend(2*I_NFLEVG))
    do jproc=2,nproc
      zsend(1:2*iilev(jproc))=zzmeanuvg(jproc,1:2*iilev(jproc))
      itag=300000+I_NFLEVG*nproc+jproc
      call mpl_send(zsend(1:2*iilev(jproc)),kdest=jproc,ktag=itag,cdstring='main:')
    enddo
  else
    itag=300000+I_NFLEVG*nproc+I_MYPROC
    call mpl_recv(zzmeanuv(1:2*I_NFLEV),ksource=1,ktag=itag,kount=ilen,cdstring='main:')
    if (ilen /= 2*I_NFLEV) call ABORT_TRANS('main: RECV INVALID RECEIVE MESSAGE LENGTH')
    do j=1,I_NFLEV
      zmeanu(j)=zzmeanuv(2*(j-1)+1)
      zmeanv(j)=zzmeanuv(2*j)
    enddo
  endif

else
  zmeanu(:)=zmeanug(:)
  zmeanv(:)=zmeanvg(:)
endif
!*******************************************
write(I_NOUT,*) 'ivset(1:I_NFLEVG)=',ivset(1:I_NFLEVG)
write(0,*) I_MYPROC,' after edist_spec 3'
call flush(I_NOUT)
!*******************************************
allocate(znorm(I_NFLEVG))
allocate(znorm1t(I_NFLEVG))
allocate(znorm1v(I_NFLEVG))
allocate(znorm1d(I_NFLEVG))
allocate(znorm2t(I_NFLEVG))
allocate(znorm2v(I_NFLEVG))
allocate(znorm2d(I_NFLEVG))
write(0,*) I_MYPROC,' after znorm allocation'
call especnorm(pspec=zspec,kvset=ivset(1:I_NFLEVG),pnorm=znorm)
write(0,*) I_MYPROC,' after especnorm 1'
write(I_NOUT,*) 'znorm_avant t '
do j=1,I_NFLEVG
  znorm1t(j)=znorm(j)
  if (I_MYPROC == 1) write(I_NOUT,*) '           ',j,'   ',znorm(j)
enddo
!***********************************************
call especnorm(pspec=zvor,kvset=ivset(1:I_NFLEVG),pnorm=znorm)
write(0,*) I_MYPROC,' after especnorm 2'
write(I_NOUT,*) 'znorm_avant vor '
do j=1,I_NFLEVG
  znorm1v(j)=znorm(j)
  if (I_MYPROC == 1) write(I_NOUT,*) '            ',j,'   ',znorm(j)
enddo
!***********************************************
call especnorm(pspec=zdiv,kvset=ivset(1:I_NFLEVG),pnorm=znorm)
write(0,*) I_MYPROC,' after especnorm 3'
write(I_NOUT,*) 'znorm_avant div '
do j=1,I_NFLEVG
  znorm1d(j)=znorm(j)
  if (I_MYPROC == 1) write(I_NOUT,*) '           ',j,'    ',znorm(j)
enddo
!***********************************************
call flush(I_NOUT)
allocate(zg(I_NPROMA,3*I_NFLEVG,I_NGPBLKS))
allocate(zgg(I_NGPTOTG,3*I_NFLEVG))
allocate(ito(3*I_NFLEVG))
zg=0.0
!write(nout,*) 'temperature avant dirtr'
!write(nout,*) zspec(1,1:10)
!write(nout,*) 'divergence avant dirtr'
!write(nout,*) zdiv(1,1:10)
!*****************************************************
!**************************************************************
if ( nproc>1 ) then
  write(clname1,'(a,i2.2)') 'avant.',I_MYPROC
else
  clname1='avant.1'
endif
open(unit=97,file=clname1,form='formatted')
do j=1,I_NSPEC2
  write(97,fmt='(3(E20.8,2x))')zspec(1,j),zvor(1,j),zdiv(1,j)
enddo
close(97)
!**************************************************************
call flush(I_NOUT)
call einv_trans(pspvor=zvor,pspdiv=zdiv,pspscalar=zspec,pgp=zg,pmeanu=zmeanu,pmeanv=zmeanv,&
 & kproma=I_NPROMA,kvsetsc=ivset(1:I_NFLEVG), kvsetuv=ivset(1:I_NFLEVG))
ito(:)=1
ifgathg=3*I_NFLEVG
call egath_grid(pgpg=zgg,kproma=I_NPROMA,kfgathg=ifgathg,kto=ito,pgp=zg)
!**************************************************************
if (I_MYPROC == 1) then
  write(0,*) ' after einv_trans'
  do j=1,3*I_NFLEVG
    write(I_NOUT,*) (zgg(jj,j),jj=1,I_NGPTOTG,1000)
    write(I_NOUT,*) '*************************************'
    call flush(I_NOUT)
  enddo
  call flush(I_NOUT)
endif
!************************************************************
zspec=0.0
zvor=0.0
zdiv=0.0
call edir_trans(pspvor=zvor,pspdiv=zdiv,pspscalar=zspec,pgp=zg,pmeanu=zmeanu,pmeanv=zmeanv,&
 & kproma=I_NPROMA,kvsetsc=ivset(1:I_NFLEVG), kvsetuv=ivset(1:I_NFLEVG))
!**************************************************************

write(I_NOUT,*) 'temperature after dirtr'
write(I_NOUT,*) zspec(1,1:10)

!**************************************************************
!**************************************************************
if ( nproc>1 ) then
  write(clname1,'(a,i2.2)') 'apres.',I_MYPROC
else
  clname1='apres.1'
endif
open(unit=97,file=clname1,form='formatted')
do j=1,I_NSPEC2
  write(97,fmt='(3(E20.8,2x))')zspec(1,j),zvor(1,j),zdiv(1,j)
enddo
close(97)
!**************************************************************
!*************************************************************
call especnorm(pspec=zspec,kvset=ivset(1:I_NFLEVG),pnorm=znorm)
write(I_NOUT,*) 'znorm_apres t'
do j=1,I_NFLEVG
  znorm2t(j)=znorm(j)
  write(I_NOUT,*) '     ',j,'   ',znorm(j)
enddo
call flush(I_NOUT)
!**************************************
call especnorm(pspec=zvor,kvset=ivset(1:I_NFLEVG),pnorm=znorm)
write(I_NOUT,*) 'znorm_apres vor'
do j=1,I_NFLEVG
  znorm2v(j)=znorm(j)
  write(I_NOUT,*) '     ',j,'   ',znorm(j)
enddo
!**************************************
call especnorm(pspec=zdiv,kvset=ivset(1:I_NFLEVG),pnorm=znorm)
if(I_MYPROC == 1) then
  write(I_NOUT,*) 'znorm_apres div'
  do j=1,I_NFLEVG
    znorm2d(j)=znorm(j)
    write(I_NOUT,*) '       ',j,'   ',znorm(j)
  enddo
endif
deallocate(znorm)
!**************************************************************
if ( I_MYPROC==1 ) then
  open(unit=97,file='fic_normt',form='formatted')
  do j=1,I_NFLEVG
    write(97,fmt='(2(E24.16)2x)')znorm1t(j),znorm2t(j)
  enddo
  close(97)
  !**************************************************************
  open(unit=97,file='fic_normd',form='formatted')
  do j=1,I_NFLEVG
    write(97,fmt='(2(E24.16)2x)')znorm1d(j),znorm2d(j)
  enddo
  close(97)
  !**************************************************************
  open(unit=97,file='fic_normv',form='formatted')
  do j=1,I_NFLEVG
    write(97,fmt='(2(E24.16)2x)')znorm1v(j),znorm2v(j)
  enddo
  close(97)
  !**************************************************************
ENDIF

deallocate(znorm1t)
deallocate(znorm2t)
deallocate(znorm1d)
deallocate(znorm2d)
deallocate(znorm1v)
deallocate(znorm2v)
deallocate(Z_DATA)
DEALLOCATE(INGRIB)

!!**************************************
100 continue
if(nproc > 1 .or. .NOT.LMPOFF ) then
  call mpl_barrier()
  call mpl_end
endif
call flush(I_NOUT)
IF (LHOOK) CALL DR_HOOK('TEST',1,ZHOOK_HANDLE)
!**************************************************************
end program test
