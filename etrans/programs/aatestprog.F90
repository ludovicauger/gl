program test
#include "tsmbkind.h"
USE MPL_MODULE
implicit none

INTEGER_M :: nsmax,ndgl,nproc,nprgpns,nprgpew,nprtrw,nprtrv
INTEGER_M :: ndlon,nmsmax
INTEGER_M :: ierror,nout,myproc,NSPECG,NSPEC2G
INTEGER_M :: nflev,IUNITSH,NINTLEN,I1SPEC,IGRIBLEN,IPARAM,ILEVEL
INTEGER_M :: iret,iword,ierr,ilons,jlev,JGL,jl,ii,j,NFLEVG
INTEGER_M :: ISEC0(2),ISEC1(55),ISEC2(22+96),ISEC3(2),ISEC4(42)
INTEGER_M :: nspec2,ngptot,nproma,ngpblks,mysetv
REAL_B :: ZSEC2(10+2*(60+1)),ZSEC3(2),zlev
INTEGER_M ,allocatable :: nloen(:),igribs(:)
!rg
INTEGER_M ,allocatable :: isnax(:),ismax(:)
INTEGER_M :: ndgux
REAL_B :: exwn,eywn
REAL_B :: zvmax
INTEGER_M :: indmax
!rg
REAL_B , allocatable :: zspec(:,:),zf(:,:),zvor(:,:),zdiv(:,:),zu(:,:)
REAL_B , allocatable :: zvordiff(:,:),zvorsave(:,:)
REAL_B , allocatable :: zspecg(:,:),zspec2(:,:),znorm(:)
REAL_B , allocatable :: ZFPDAT(:),zg(:,:,:),zvorg(:,:),zdivg(:,:),zmeanu(:),zmeanv(:)
INTEGER_M :: ifrom(1000),ivset(1000)

CHARACTER*1 CLDMODE
CHARACTER*16 CLFN

character*6 clname
interface
#include "setup_trans0.h"
#include "esetup_trans.h"
#include "einv_trans.h"
#include "edir_trans.h"
#include "edist_spec.h"
#include "egath_spec.h"
#include "etrans_inq.h"
#include "especnorm.h"
end interface
nsmax=47
ndgl=144
nproma=8
nmsmax=66
ndlon=200
ndgux=133
allocate(isnax(0:nmsmax))
allocate(ismax(0:nsmax))
call ellips(nsmax,nmsmax,isnax,ismax)
NSPECG=0
do j=0,nmsmax
NSPECG=NSPECG+2*(isnax(j)+1)
enddo
write(*,*) 'nspecg=',nspecg
NSPEC2G=NSPECG*2
nproc=8
nprgpns=8
nprgpew=1
nprtrw=8
nprtrv=1
if(nproc > 1 ) then
  call mpl_init
  myproc = mpl_myrank()
  nout = 20
  write(clname,'(a,i2.2)') 'out.',myproc
  open(nout,file=clname)
else
  nout = 6
  myproc=1
endif
mysetv=mod(myproc-1,nprtrv)+1
nflevg=31
allocate(zspecg(nflevg,NSPEC2G))
allocate(zvorg(nflevg,NSPEC2G))
allocate(zdivg(nflevg,NSPEC2G))

allocate(IGRIBS(NSPEC2G+500))
allocate(ZFPDAT(4*NSPECG))
allocate(nloen(ndgl))
allocate(znorm(nflevg))
nloen(:) = ndlon
call setup_trans0(ldimp=.true.,kpromatr=4,kout=nout,kerr=0,kprintlev=2,kmax_resol=2,&
&                 KPRGPNS=nprgpns,KPRGPEW=nprgpew,KPRTRW=nprtrw)
exwn=0.3926377e-05
eywn=0.5453301e-05
call esetup_trans(KMSMAX=nmsmax,KSMAX=nsmax,KDGL=ndgl,KDGUX=ndgux,KLOEN=nloen,LDSPLIT=.false.,KAPSETS=0,pexwn=exwn,peywn=eywn)
call etrans_inq(kspec2=nspec2,kgptot=ngptot)
ngpblks= (NGPTOT-1)/NPROMA+1
write(*,*) 'nspec2=',nspec2,' ngptot=',ngptot
write(nout,*) 'setup finished'
call flush(nout)
nflev=0
do j=1,nflevg
  ivset(j)=mod(j,nprtrv)+1
  if(ivset(j) == mysetv) nflev=nflev+1
enddo
write(*,*)' nflev=',nflev
allocate(zspec(nflev,NSPEC2))
allocate(zspec2(nflev,NSPEC2))
allocate(zvor(nflev,NSPEC2))
allocate(zvordiff(nflev,NSPEC2))
allocate(zvorsave(nflev,NSPEC2))
allocate(zdiv(nflev,NSPEC2))
if(myproc == 1) then
open(unit=95,form='unformatted')
do j=1,nflevg
read(95) zvorg(j,1:nspec2g)
read(95) zdivg(j,1:nspec2g)
read(95) zspecg(j,1:nspec2g) 
enddo
endif
ifrom(1:nflevg)=1
zspec=300.0
call edist_spec(pspecg=zspecg,kfdistg=nflevg,kfrom=ifrom,pspec=zspec,kvset=ivset)
call edist_spec(pspecg=zvorg,kfdistg=nflevg,kfrom=ifrom,pspec=zvor,kvset=ivset)
call edist_spec(pspecg=zdivg,kfdistg=nflevg,kfrom=ifrom,pspec=zdiv,kvset=ivset)
write(nout,*) 'distr finished'
call flush(nout)
write(*,*) 'ivset(1:nflevg)=',ivset(1:nflevg)
call especnorm(pspec=zspec,kvset=ivset(1:nflevg),pnorm=znorm)
write(*,*) 'myproc=',myproc
if(myproc == 1) then
write(*,*) 'znorm t '
do j=1,nflevg
write(*,*) j,znorm(j)
enddo
endif
call especnorm(pspec=zvor,kvset=ivset(1:nflevg),pnorm=znorm)
if(myproc == 1) then
write(*,*) 'znorm vor '
do j=1,nflevg
write(*,*) j,znorm(j)
enddo
endif
call especnorm(pspec=zdiv,kvset=ivset(1:nflevg),pnorm=znorm)
if(myproc == 1) then
write(*,*) 'znorm div '
do j=1,nflevg
write(*,*) j,znorm(j)
enddo
endif
call flush(nout)
allocate(zg(nproma,3*nflevg,ngpblks))
zg=0.0
allocate(zmeanu(nflevg))
allocate(zmeanv(nflevg))
zmeanu=5.
zmeanv=6.
zvorsave=zvor
call einv_trans(pspvor=zvor,pspdiv=zdiv,pspscalar=zspec,pgp=zg,pmeanu=zmeanu,pmeanv=zmeanv,kproma=nproma,&
 & kvsetsc=ivset(1:nflevg), kvsetuv=ivset(1:nflevg))
write(*,*) 'temperature after invtr'
write(*,*) maxval(zg(1,1,:)),minval(zg(1,1,:)) 
zspec=0.0
zvor=0.0
zdiv=0.0
call edir_trans(pspvor=zvor,pspdiv=zdiv,pspscalar=zspec,pgp=zg,pmeanu=zmeanu,pmeanv=zmeanv,kproma=nproma,&
 & kvsetsc=ivset(1:nflevg), kvsetuv=ivset(1:nflevg))
write(*,*) 'temperature after dirtr'
write(*,*) zspec(1,1:10)
call especnorm(pspec=zspec,kvset=ivset(1:nflevg),pnorm=znorm)
if(myproc == 1) then
write(*,*) 'znorm2 t'
do j=1,nflevg
write(*,*) j,znorm(j)
enddo
endif
call especnorm(pspec=zvor,kvset=ivset(1:nflevg),pnorm=znorm)
if(myproc == 1) then
write(*,*) 'znorm2 vor'
do j=1,nflevg
write(*,*) j,znorm(j)
enddo
endif
call especnorm(pspec=zdiv,kvset=ivset(1:nflevg),pnorm=znorm)
if(myproc == 1) then
write(*,*) 'znorm2 div'
do j=1,nflevg
write(*,*) j,znorm(j)
enddo
endif
100 continue
if(nproc > 1 ) then
 call mpl_barrier()
 call mpl_end
endif


end program test




