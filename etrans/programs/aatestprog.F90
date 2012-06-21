program test
#include "tsmbkind.h"
USE MPL_MODULE
implicit none

INTEGER_M :: nsmax,ndgl,nproc,nprgpns,nprgpew,nprtrw,nprtrv
INTEGER_M :: ndlon,nmsmax
INTEGER_M :: nout,myproc,NSPECG,NSPEC2G
INTEGER_M :: nflev
INTEGER_M :: jlev,ii,j,NFLEVG
INTEGER_M :: nspec2,ngptot,nproma,ngpblks,mysetv
INTEGER_M ,allocatable :: nloen(:)
!rg
INTEGER_M ,allocatable :: isnax(:),ismax(:)
INTEGER_M :: ndgux
REAL_B :: exwn,eywn
!rg
REAL_B , allocatable :: zspec(:,:),zvor(:,:),zdiv(:,:)
REAL_B , allocatable :: zspecg(:,:),zspec2(:,:),znorm(:)
REAL_B , allocatable :: znorm1t(:),znorm2t(:)
REAL_B , allocatable :: znorm1d(:),znorm2d(:)
REAL_B , allocatable :: znorm1v(:),znorm2v(:)
REAL_B , allocatable :: zg(:,:,:),zvorg(:,:),zdivg(:,:),zmeanu(:),zmeanv(:)
INTEGER_M :: ifrom(1000),ivset(1000)

character*6 clname
character*10 clname1

CHARACTER(100):: CFD
INTEGER :: NUFD,NBI,IREP,I
INTEGER,PARAMETER :: NBRART=3
INTEGER,PARAMETER :: dim1=512,dim2=512
INTEGER,PARAMETER :: dim=dim1*dim2
CHARACTER(16) :: CNMCA
CHARACTER(6),dimension(1:NBRART) :: CPREF
INTEGER :: ILEV
CHARACTER(16),dimension(1:NBRART) :: CVARFA
INTEGER :: ITYPTR,ITRUNC
REAL_B :: ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,VP00
INTEGER,allocatable :: INLOPA(:)
INTEGER,allocatable :: INZOPA(:)
INTEGER,allocatable :: ZGEOM(:)
REAL_B,allocatable ::VALH(:),VBH(:)
REAL_B,allocatable :: DATA(:,:,:)
REAL_B,allocatable :: DATAG(:)
INTEGER :: JC
LOGICAL :: LDGARD
INTEGER_M :: JM,JN,ISP,IFTM,ISP0,ISP1,ISP2,ISP3
REAL_B,allocatable :: PSPFILE(:,:),PSPBUF(:,:)
REAL_B,allocatable :: ZSPU(:,:),ZSPV(:,:)
REAL_B,allocatable :: ZSPDIV(:,:),ZSPVOR(:,:)
INTEGER_M ,allocatable :: NDIM0G1(:)
REAL_B :: ZN,ZM
INTEGER, DIMENSION(5) :: zbuf
INTEGER, DIMENSION(5) :: zbufr
!REAL_B,ALLOCATABLE :: zbuf_data(:,:,:)
!REAL_B,ALLOCATABLE :: zbuf_data(:)
REAL_B,DIMENSION(1536) :: zbuf_data
REAL_B,ALLOCATABLE :: zbuf_mean(:,:) 
!REAL_B,ALLOCATABLE :: zbufr_data(:)
!REAL_B,ALLOCATABLE :: zbufr_data(:)
REAL_B,DIMENSION(1536) :: zbufr_data
REAL_B,ALLOCATABLE :: zbufr_mean(:,:)
INTEGER :: jproc,irank,itag,itag_data,itag_mean
INTEGER_M ,allocatable :: NPRCIDS(:)
!*********************************************************************

NAMELIST/NAMTEST/NPRGPNS,NPRTRW,NPROC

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

!***********************************************************************
nprgpew=1
nprtrv=1
READ(4,NAMTEST)
if(nproc > 1 ) then
  call mpl_init
  myproc = mpl_myrank()
  nout = 20
  write(clname,'(a,i2.2)') 'out.',myproc
  open(nout,file=clname)
  allocate(nprcids(nproc))
  do jproc=1,nproc
   nprcids(jproc)=jproc
  enddo
  call mpl_buffer_method(kmp_type=2,kmbx_size=800000,kprocids=nprcids)

else
  nout = 6
  write(nout,*)'voila le fichier de sortie'
  myproc=1
endif
mysetv=mod(myproc-1,nprtrv)+1
write(nout,*) 'namelist finished'
!***********************************************************************
!**********************************
nproma=8
itag=1
itag_data=2
itag_mean=3
CFD='inputfile'
NUFD=97
CNMCA='CADRE.STANDARD0 '
CALL FAITOU(IREP,NUFD,.TRUE.,CFD,'OLD',.FALSE.,.FALSE.,1,0,NBI,CNMCA)
allocate(inlopa(dim1))
allocate(inzopa(dim2))
allocate(zgeom(dim1))
allocate(valh(dim1))
allocate(vbh(dim1))
CALL FACIES(CNMCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRUNC,&
          &NDGL,NDLON,INLOPA,INZOPA,ZGEOM,NFLEVG,VP00,VALH,VBH,LDGARD)
nflevg=1
NDGUX=INLOPA(6)
CPREF(1)='S'
CPREF(2)='S'
CPREF(3)='S'
CVARFA(1)='WIND.U.PHYS     '
CVARFA(2)='WIND.V.PHYS     '
CVARFA(3)='TEMPERATURE     '
allocate(data(dim,nflevg,nbrart))
allocate(datag(dim))
data=-9999.9999
do ilev=1,NFLEVG
  DO JC=1,NBRART
   CALL FACILE(IREP,NUFD,CPREF(JC),ILEV,CVARFA(JC),DATAG,.TRUE.)
   DATA(:,ilev,JC)=DATAG(:)
   if ( irep==0. ) then
      WRITE(*,*) 'Variable ',CVARFA(JC),' on the level ',&
        &ILEV,' with prefix ',CPREF(JC),' has been read'
   else
      WRITE(*,*) 'Variable ',CVARFA(JC),' on the level ',&
         &ILEV,' with prefix ',CPREF(JC),' not found'
   end if
  END DO
end do
deallocate(datag)
CALL FAIRME(IREP,NUFD,'UNKNOWN')
write(nout,*) 'reading file finished'
deallocate(inlopa)
deallocate(inzopa)
deallocate(zgeom)
deallocate(valh)
deallocate(vbh)
!**********************************
nsmax=itrunc
nmsmax=abs(ITYPTR)
allocate(isnax(0:nmsmax))
allocate(ismax(0:nsmax))
call ellips(nsmax,nmsmax,isnax,ismax)
!**********************************
NSPECG=0
do j=0,nmsmax
NSPECG=NSPECG+2*(isnax(j)+1)
enddo
write(nout,*) 'nspecg=',nspecg
NSPEC2G=NSPECG*2
!*************************************
allocate(nloen(ndgl))
nloen(:) = ndlon
call setup_trans0(ldimp=.true.,kpromatr=4,kout=nout,kerr=0,kprintlev=2,kmax_resol=2,&
                 &     KPRGPNS=nprgpns,KPRGPEW=nprgpew,KPRTRW=nprtrw)
exwn=0.3926377e-05
eywn=0.5453301e-05
call esetup_trans(KMSMAX=nmsmax,KSMAX=nsmax,KDGL=ndgl,KDGUX=ndgux,KLOEN=nloen,LDSPLIT=.false.,KAPSETS=0,pexwn=exwn,peywn=eywn)
call etrans_inq(kspec2=nspec2,kgptot=ngptot)
ngpblks= (NGPTOT-1)/NPROMA+1
!write(nout,*) 'ngpblks=',ngpblks
!write(nout,*) 'nspec2=',nspec2,' ngptot=',ngptot
write(nout,*) 'setup finished'
call flush(nout)
!********************************************

!****************************************
allocate(ZSPU(NFLEVG,NSPEC2G))
allocate(ZSPV(NFLEVG,NSPEC2G))
allocate(ZSPDIV(NFLEVG,NSPEC2G))
allocate(ZSPVOR(NFLEVG,NSPEC2G))
DO jlev=1,NFLEVG
   DO i=1,NSPEC2G
      ZSPU(jlev,i)=DATA(i,jlev,1)
      ZSPV(jlev,i)=DATA(i,jlev,2)
   ENDDO
ENDDO
DO jlev=1,NFLEVG
   II=0
   DO JN=0,NSMAX
    DO JM=0,ISMAX(JN)
       II=II+1
       ISP0=II
       ISP1=II+1
       ISP2=II+2
       ISP3=II+3
       ZN=REAL(JN)
       ZM=REAL(JM)
       ZSPDIV(jlev,II)=-ZN*eywn*ZSPV(jlev,ISP1)-ZM*exwn*ZSPU(jlev,ISP2)
       ZSPVOR(jlev,II)=ZN*eywn*ZSPU(jlev,ISP1)-ZM*exwn*ZSPV(jlev,ISP2)
       II=II+1
       ZSPDIV(jlev,II)=ZN*eywn*ZSPV(jlev,ISP0)-ZM*exwn*ZSPU(jlev,ISP3)
       ZSPVOR(jlev,II)=-ZN*eywn*ZSPU(jlev,ISP0)-ZM*exwn*ZSPV(jlev,ISP3)
       II=II+1
       ZSPDIV(jlev,II)=-ZN*eywn*ZSPV(jlev,ISP3)+ZM*exwn*ZSPU(jlev,ISP0)
       ZSPVOR(jlev,II)=ZN*eywn*ZSPU(jlev,ISP3)+ZM*exwn*ZSPV(jlev,ISP0)
       II=II+1
       ZSPDIV(jlev,II)=ZN*eywn*ZSPV(jlev,ISP2)+ZM*exwn*ZSPU(jlev,ISP1)
       ZSPVOR(jlev,II)=-ZN*eywn*ZSPU(jlev,ISP2)+ZM*exwn*ZSPV(jlev,ISP1)
    ENDDO
  ENDDO
ENDDO
write(nout,*) 'Computing of divergence and vorticity finished'
DO jlev=1,NFLEVG
    DO i=1,NSPEC2G
      DATA(i,jlev,1)=ZSPVOR(jlev,i)
      DATA(i,jlev,2)=ZSPDIV(jlev,i)
   ENDDO
ENDDO
!**************************************
allocate(zmeanu(nflevg))
allocate(zmeanv(nflevg))
zmeanu(1:nflevg)=ZSPU(1:nflevg,1)
zmeanv(1:nflevg)=ZSPV(1:nflevg,1)
!**************************************

!*******************************************
allocate(ndim0g1(0:nmsmax))
call etrans_inq(kdim0g=NDIM0G1)

allocate(PSPFILE(NFLEVG,NSPEC2G))
allocate(PSPBUF(NFLEVG,NSPEC2G))
DO JC=1,3
   DO jlev=1,NFLEVG
     II=0
     DO JN=0,NSMAX
       DO JM=0,ISMAX(JN)
          DO IFTM=0,3
            ISP=NDIM0G1(JM)+4*JN+IFTM
            II=II+1
            PSPFILE(JLEV,II)=data(II,JLEV,JC)
            PSPBUF(JLEV,ISP)=PSPFILE(JLEV,II)
          ENDDO
       ENDDO
     ENDDO
     DATA(1:NSPEC2G,JLEV,JC)=PSPBUF(JLEV,1:NSPEC2G)
   ENDDO
ENDDO
deallocate(PSPFILE)
deallocate(PSPBUF)
write(nout,*) 'reorganisation finished'
call flush(nout)
!*******************************************
allocate(zspecg(nflevg,NSPEC2G))
allocate(zvorg(nflevg,NSPEC2G))
allocate(zdivg(nflevg,NSPEC2G))
do j=1,nflevg
  do i=1,NSPEC2G
      zvorg(j,i)=DATA(i,j,1)
      zdivg(j,i)=DATA(i,j,2)
      zspecg(j,i)=DATA(i,j,3)
  end do
enddo
!*************************************
nflev=0
do j=1,nflevg
  ivset(j)=mod(j,nprtrv)+1
  if(ivset(j) == mysetv) nflev=nflev+1
enddo
write(nout,*)' nflev=',nflev
allocate(zspec(nflev,NSPEC2))
allocate(zspec2(nflev,NSPEC2))
allocate(zvor(nflev,NSPEC2))
allocate(zdiv(nflev,NSPEC2))
ifrom(1:nflevg)=1
zspec=300.0
call edist_spec(pspecg=zspecg,kfdistg=nflevg,kfrom=ifrom,pspec=zspec,kvset=ivset)
call edist_spec(pspecg=zvorg,kfdistg=nflevg,kfrom=ifrom,pspec=zvor,kvset=ivset)
call edist_spec(pspecg=zdivg,kfdistg=nflevg,kfrom=ifrom,pspec=zdiv,kvset=ivset)
write(nout,*) 'distr finished'
!*******************************************
write(nout,*) 'ivset(1:nflevg)=',ivset(1:nflevg)
call flush(nout)
!*******************************************
allocate(znorm(nflevg))
allocate(znorm1t(nflevg))
allocate(znorm1v(nflevg))
allocate(znorm1d(nflevg))
allocate(znorm2t(nflevg))
allocate(znorm2v(nflevg))
allocate(znorm2d(nflevg))
call especnorm(pspec=zspec,kvset=ivset(1:nflevg),pnorm=znorm)
write(nout,*) 'znorm_avant t '
do j=1,nflevg
znorm1t(j)=znorm(j)
write(nout,*) '           ',j,'   ',znorm(j)
enddo
!***********************************************
call especnorm(pspec=zvor,kvset=ivset(1:nflevg),pnorm=znorm)
write(nout,*) 'znorm_avant vor '
do j=1,nflevg
znorm1v(j)=znorm(j)
write(nout,*) '            ',j,'   ',znorm(j)
enddo
!***********************************************
call especnorm(pspec=zdiv,kvset=ivset(1:nflevg),pnorm=znorm)
write(nout,*) 'znorm_avant div '
do j=1,nflevg
znorm1d(j)=znorm(j)
write(nout,*) '           ',j,'    ',znorm(j)
enddo
!***********************************************
call flush(nout)
allocate(zg(nproma,3*nflevg,ngpblks))
zg=0.0
!write(nout,*) 'temperature avant dirtr'
!write(nout,*) zspec(1,1:10)
!write(nout,*) 'divergence avant dirtr'
!write(nout,*) zdiv(1,1:10)
!*****************************************************
!**************************************************************
if ( nproc>1 ) then
  write(clname1,'(a,i2.2)') 'avant.',myproc
 else
  clname1='avant.1'
endif
open(unit=97,file=clname1,form='formatted')
   do j=1,nspec2
        write(97,fmt='(3(E20.8,2x))')zspec(1,j),zvor(1,j),zdiv(1,j)
   enddo
close(97)
!**************************************************************
call einv_trans(pspvor=zvor,pspdiv=zdiv,pspscalar=zspec,pgp=zg,pmeanu=zmeanu,pmeanv=zmeanv,&
           & kproma=nproma,kvsetsc=ivset(1:nflevg), kvsetuv=ivset(1:nflevg))
!**************************************************************

!write(nout,*) 'temperature after invtr'
!write(nout,*) 'max=   ',maxval(zg(1,1,:)) 
!write(nout,*) 'min=   ',minval(zg(1,1,:)) 

!************************************************************
zspec=0.0
zvor=0.0
zdiv=0.0
call edir_trans(pspvor=zvor,pspdiv=zdiv,pspscalar=zspec,pgp=zg,pmeanu=zmeanu,pmeanv=zmeanv,&
       & kproma=nproma,kvsetsc=ivset(1:nflevg), kvsetuv=ivset(1:nflevg))
!**************************************************************

!write(nout,*) 'temperature after dirtr'
!write(nout,*) zspec(1,1:10)

!**************************************************************
!**************************************************************
if ( nproc>1 ) then
  write(clname1,'(a,i2.2)') 'apres.',myproc
 else
  clname1='apres.1'
endif
open(unit=97,file=clname1,form='formatted')
   do j=1,nspec2
        write(97,fmt='(3(E20.8,2x))')zspec(1,j),zvor(1,j),zdiv(1,j)
   enddo
close(97)
!**************************************************************
!*************************************************************
call especnorm(pspec=zspec,kvset=ivset(1:nflevg),pnorm=znorm)
write(nout,*) 'znorm_apres t'
do j=1,nflevg
   znorm2t(j)=znorm(j)
   write(nout,*) '     ',j,'   ',znorm(j)
enddo
!**************************************
call especnorm(pspec=zvor,kvset=ivset(1:nflevg),pnorm=znorm)
write(nout,*) 'znorm_apres vor'
do j=1,nflevg
   znorm2v(j)=znorm(j)
   write(nout,*) '     ',j,'   ',znorm(j)
enddo
!**************************************
call especnorm(pspec=zdiv,kvset=ivset(1:nflevg),pnorm=znorm)
if(myproc == 1) then
write(nout,*) 'znorm_apres div'
do j=1,nflevg
   znorm2d(j)=znorm(j)
   write(nout,*) '       ',j,'   ',znorm(j)
enddo
endif
deallocate(znorm)
!**************************************************************
if ( myproc==1 ) then
  open(unit=97,file='fic_normt',form='formatted')
     do j=1,nflevg
          write(97,fmt='(2(E24.16)2x)')znorm1t(j),znorm2t(j)
     enddo
  close(97)
  !**************************************************************
  open(unit=97,file='fic_normd',form='formatted')
     do j=1,nflevg
          write(97,fmt='(2(E24.16)2x)')znorm1d(j),znorm2d(j)
     enddo
  close(97)
  !**************************************************************
  open(unit=97,file='fic_normv',form='formatted')
     do j=1,nflevg
         write(97,fmt='(2(E24.16)2x)')znorm1v(j),znorm2v(j)
     enddo
  close(97)
  !**************************************************************
end if
deallocate(znorm1t)
deallocate(znorm2t)
deallocate(znorm1d)
deallocate(znorm2d)
deallocate(znorm1v)
deallocate(znorm2v)
deallocate(data)
!!**************************************
100 continue
if(nproc > 1 ) then
 call mpl_barrier()
 call mpl_end
endif
!**************************************************************
end program test