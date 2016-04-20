!---------------------------------------

module GLOBVAR1               ! define KINDs for surfex I/Os and other global vars
  implicit none
  integer, parameter :: jpint=8
  integer, parameter :: jpreal=8
  integer, parameter :: ilun=67
  integer(KIND=jpint), allocatable :: imnbuf(:)   ! LFI-field storage
  integer :: isfxnew                 ! number of new surface fields created
  real(KIND=jpreal),allocatable :: zfabuf(:,:)  ! FA-field storage
  character(len=200) :: cformat
  character(len=16) :: csfxold(100),csfxnew(100) ! data for SFX index update
end module GLOBVAR1
!----------------------------------------

program pertsurf
  !  Purpose: randomly perturb fields in Surfex FA file - F.Bouttier CNRM Aug 2014
  !  Method: read fields, perturb them using recursive filters & clipping, write them
  !  Modif Y. Michel CNRM Feb 2016 for AEARO, do not perturb deep fields 

  USE YOMLUN  , ONLY : NULOUT
  USE GLOBVAR1 , ONLY : jpint,jpreal,ilun,imnbuf,cformat,isfxnew
  implicit none
  integer,parameter :: maxfld=100                ! maximum number of perturbed fields
  integer,allocatable :: iseeds(:)
  integer(KIND=jpint) :: icadim(5)
  integer :: iret,inrec,ilen,icomment,idummy
  integer :: jpar,ii,npar,iseed,inx,iny,iradius,inbiter
  character(len=200) :: cfdir,cfsfc,cparname(maxfld),ctype,creq
  real :: zpertstd(maxfld)
  real,allocatable :: zpat(:,:)
  real :: zclip
  logical :: laearo=.false.
  !#include "abor1.intfb.h"

  NAMELIST/NAMSFC/ISEED,IRADIUS,INBITER,ZCLIP,NPAR,CPARNAME,ZPERTSTD,LAEARO
 
  OPEN(4,FILE='nampert')
  REWIND(4)
  READ(4,NAMSFC)
  CLOSE(4)

  WRITE(NULOUT,'('' [PERTSURF] /NAMSFC/ ----------------'')')
  WRITE(NULOUT,'('' [PERTSURF] /NAMSFC/ IRADIUS  = '',I3)') IRADIUS
  WRITE(NULOUT,'('' [PERTSURF] /NAMSFC/ INBITER  = '',I3)') INBITER
  WRITE(NULOUT,'('' [PERTSURF] /NAMSFC/ ZCLIP  = '',F4.1)') ZCLIP
  IF (LAEARO) WRITE(NULOUT,'('' [PERTSURF] LAEARO -> perturb TG1/WG1 only'')')

  ii=1
  DO ii=1,NPAR
    if(ii>maxfld) call abor1('pertsfc error: too many directives, please increase maxfld.')
    ctype='multiplicative'
    if(zpertstd(ii)<0.) ctype='additive'
    WRITE(NULOUT,'(''     we perturb '',a,'' with '',a,'' stdev= '',f15.5)') &
          trim(cparname(ii)),trim(ctype),zpertstd(ii)
  ENDDO
  WRITE(NULOUT,*) '  User directives have been read ok, there are ',NPAR,' params to perturb.'

  ! Initialize the MPI library:
  !call MPI_INIT(ierr)


  ! Initialize random seed = f( BaseDate , MemberIndex )

  call random_seed(size=ii)
  allocate(iseeds(ii))
  iseeds(:)=iseed
  call random_seed(put=iseeds)
  deallocate(iseeds)

  ! Open input file, list its contents, detect filetype (Surfex LFI-file, or Arome FA-file)

  WRITE(NULOUT,*) 'Opening surfex file'
  isfxnew=0
  CFSFC='analyse.sfx'
  call lfiouv(iret,ilun,.true.,trim(cfsfc),'OLD',.true.,.false.,1,1,inrec)
  if(iret>0) call abor1('error on lfiouv')
  WRITE(NULOUT,*) 'nb of records=',inrec
  call lfinim(iret,ilun,0)   ! lower print level
  call lfimst(iret,ilun,.false.)   ! disable stats printout on close
  call lfilaf(iret,ilun,.false.)   ! list file contents
  cformat='unknown'
  call lfinfo(iret,ilun,'IMAX',ilen,idummy)             ; if(ilen>0) cformat='lfi'
  call lfinfo(iret,ilun,'CADRE-DIMENSIONS',ilen,idummy) ; if(ilen>0) cformat='fa'
  if(trim(cformat)=='unknown') call abor1('ERROR - unknown input surfex file format')
  WRITE(NULOUT,*) 'detected surfex file format=',trim(cformat)
  call lfifer(iret,ilun,'KEEP')

  ! Reopen file & get field dimensions
  if(trim(cformat)=='fa') then
    call faitou(iret,ilun,.true.,trim(cfsfc),'OLD',.true.,.false.,0,24,idummy,'ARP')
    ! LFILEC is much simpler than FACIES when we only need nx,ny
    call lfilec(iret,ilun,'CADRE-DIMENSIONS',icadim,size(icadim))
    inx=icadim(3)
    iny=icadim(2)
  else
    call lfiouv(iret,ilun,.true.,trim(cfsfc),'OLD',.true.,.false.,1,1,inrec)
    call lfinfo(iret,ilun,'IMAX',ilen,idummy)
    if(ilen<=0) call abor1('error, non positive ilen of IMAX')
    allocate(imnbuf(ilen))
    call lfilec(iret,ilun,'IMAX',imnbuf,ilen); inx=imnbuf(imnbuf(2)+3)
    call lfilec(iret,ilun,'JMAX',imnbuf,ilen); iny=imnbuf(imnbuf(2)+3)
    if(inx<=0) call abor1('error, nonpositive nx')
    if(iny<=0) call abor1('error, nonpositive ny')
    deallocate(imnbuf)  ! imnbuf will be reused for something else later
  endif
  WRITE(NULOUT,*) 'grid nx, ny = ',inx,iny
  allocate(zpat(inx,iny))

  ! Loop on user-selected parameters
  do jpar=1,NPAR
    print*,'    -----------------------------------------------------'
    creq=trim(cparname(jpar))
    WRITE(NULOUT,*) '    processing param no.',jpar,' name=',trim(creq)
    zpat(:,:)=0.                               ! security

    ! WARNING we must call genpat for each parameter
    call genpat(zpat,inx,iny,trim(creq),iradius,inbiter,zclip)        ! generate random pattern

    select case(trim(creq))
      case('VEG')
        call applypert('VEG','',zpertstd(jpar),zpat,inx,iny,0.01,0.95)
      case('LAI')
        call applypert('LAI','',zpertstd(jpar),zpat,inx,iny,0.1,6.)
      case('CV')
        call applypert('CV' ,'',zpertstd(jpar),zpat,inx,iny,0.5e-5,4.e-5)
      case('Z0')
        call applypert('Z0VEG','PERTZ0LAND',zpertstd(jpar),zpat,inx,iny,0.05,4.)
        call applypert('SST','PERTSEAFLUX',zpertstd(jpar),zpat,inx,iny,0.05,4.)
      case('ALB')
        call applypert('ALBNIR_ISBA','PERTALB',zpertstd(jpar),zpat,inx,iny,0.5,1.5)
      case('TS')
        if (.not. laearo) call applypert('SST','' ,zpertstd(jpar),zpat,inx,iny,272.,350.)
        call applypert('TG1','' ,zpertstd(jpar),zpat,inx,iny,240.,350.)
        if (.not. laearo) call applypert('TG2','' ,zpertstd(jpar),zpat,inx,iny,240.,350.)
      case('WG')
        call applypert('WG1','' ,zpertstd(jpar),zpat,inx,iny,0.001,0.6)
        if (.not. laearo) call applypert('WG2','' ,zpertstd(jpar),zpat,inx,iny,0.001,0.6)
      case('SNOW')
        call applypert('WSNOW_VEG1',''  ,zpertstd(jpar),zpat,inx,iny,0.1,500.)
      case default ; call abor1('error, unsupported parameter name.')
    end select

    WRITE(NULOUT,*) 'finishing processing param ',trim(creq)
    WRITE(NULOUT,*) '    -----------------------------------------------------'
  enddo

  deallocate(zpat)

  WRITE(NULOUT,*) '  Closing surfex file'
  if(trim(cformat)=='fa') then
    if(isfxnew>0) call updatesfx(ilun)
    call fairme(iret,ilun,'KEEP')
  else
    call lfifer(iret,ilun,'KEEP')
  endif

  WRITE(NULOUT,*) 'END program pertsfc'
  stop
end program pertsurf

!-------------------------------------------------------------
subroutine applypert(cdreq,cdwrit,pstd,ppat,knx,kny,pclip1,pclip2)         ! Apply surface perturbation
  ! There are three options in this routine:
  !   * I/O is either of old surfex LFI files or on post-2013 Arome-sfx FAfiles
  !   * perturbations are either multiplicative or additive
  !   * perturbations are either written as new fields, or applied to preexisting fields

  use globvar1,only: jpreal,ilun,imnbuf,cformat,zfabuf, &
                    isfxnew,csfxold,csfxnew
  USE YOMLUN  , ONLY : NULOUT
  implicit none
  character(len=*),intent(in) :: cdreq                    ! LFI fieldname to perturb
  character(len=*),intent(in) :: cdwrit                   ! or, LFI fieldname where to write perturb
  real,intent(in) :: ppat(knx,kny),pstd                   ! random pattern and requested stdev of perturbation
  integer,intent(in) :: knx,kny
  real,intent(in) :: pclip1,pclip2                        ! do not perturb values outside this clipping interval
  integer :: iret,ilen,icomment,idummy,ilev
  integer :: ifoo, jx, jy, ii
  integer :: ingrib,inbits,istron,ipuila,ipuilam   ! grib coding options in FA software
  real(KIND=jpreal) :: zval,znew,zminold,zmaxold,zminnew,zmaxnew
  logical :: lwritepat               ! true means we only write the clipped perturbation pattern
  logical :: lexist,lspectral
  character(len=20) :: cverco,cbuf

  lwritepat=(trim(cdwrit)/='')

  WRITE(NULOUT,*) '      reading field name=',trim(cdreq)
  if(trim(cformat)=='fa') then
    if(.not.allocated(zfabuf))then
      WRITE(NULOUT,*) '      allocating FA buffer'
      allocate(zfabuf(knx,kny))
    else
      if(size(zfabuf)/=knx*kny) call abor1('error, size of zfabuf has changed ???')
    endif
    ! Generate FA identifiers from Surfex fieldname
    ! Mais pourquoi n'utilise-t-on pas les memes noms en FA et LFI ?!?
    cverco='SFX.' ; ilev=0
    cbuf=trim(cdreq)//'                         '
    if( (cbuf(1:2)=='TG')   .or.(cbuf(1:2)=='WG')      .or.(cbuf(2:5)=='SNOW').or.  &
        (cbuf(1:3)=='ALB')  .or.(cbuf(1:2)=='Z0')      .or.                          &
        (trim(cbuf)=='VEG') .or.(trim(cbuf)=='LAI')    .or. &
        (trim(cbuf)=='CV')   .or.(trim(cbuf)=='RSMIN') )then
      cverco='X' ; ilev=1
    endif
       
    ! read FA field into buffer array
    call fanion(iret,ilun,trim(cverco),ilev,trim(cdreq),lexist,lspectral, &
                ingrib,inbits,idummy,idummy)
    if(.not.lexist) call abor1('applypert error: FA cannot read this field')
    if(lspectral)   call abor1('applypert error: spectral fields are not implemented.')
    WRITE(NULOUT,*) '  (fanion)inputGribPar:ngrib,nbit=',ingrib,inbits, 'on field=',trim(cdreq)
    call facile(iret,ilun,trim(cverco),ilev,trim(cdreq),zfabuf,lspectral)

    ! Preinitialize future FA encoding options
    call faveur(iret,ilun,ingrib,inbits,idummy,idummy,idummy,idummy)
    WRITE(NULOUT,*) '  (faveur)previousencodingGribParam:ngrib,nbit=',ingrib,inbits
    call fagote(iret,ilun,-1,0,0,0,0,0)               ! Deactivate FA compacting (which is on by default in FA)
    call faveur(iret,ilun,ingrib,inbits,idummy,idummy,idummy,idummy)
    WRITE(NULOUT,*) '  (faveur)newencodingGribPar:ngrib,nbit=',ingrib,inbits

  else

    ! Read LFI field into buffer array
    call lfinfo(iret,ilun,trim(cdreq),ilen,idummy)  ! get record length
    if(.not.allocated(imnbuf))then
      WRITE(NULOUT,*) '      allocating LFI buffer length=',ilen
      allocate(imnbuf(ilen))
    else
      if(size(imnbuf)/=ilen) call abor1('error, size of imnbuf has changed in LFI file ???')
    endif
    call lfilec(iret,ilun,trim(cdreq),imnbuf,ilen)     ! read field
    icomment=imnbuf(2)+2
    WRITE(NULOUT,*) '      comment length=',icomment
    !do jx=knx-20,knx ; do jy=1,20
    !    ifoo=imnbuf( icomment+1+ jy*(inx+2) + jx )
    !    print*,'DBUGjx,jy,val=',jx,jy,ifoo,transfer(ifoo,zval)
    !enddo ; enddo

  endif

  zminold=huge(zval) ; zminnew=zminold ; zmaxold=-zminold ; zmaxnew=-zminold
  do jx=1,knx                                                ! apply random perturbation
    do jy=1,kny
      if(trim(cformat)=='fa') then
        zval=zfabuf(jx,jy)
        !if (jx==500) then 
        !  print*,'zval=',zval
        !endif
      else
        ii=icomment+1+ jy*(knx+2) + jx      ! convert LFI ints to reals
        zval=transfer(imnbuf(ii),zval)
      endif

      if( lwritepat )then

        ! Clip & write the perturbation pattern itself.
        znew = ppat(jx,jy)*abs(pstd)
        if( znew<pclip1-1. ) znew=pclip1-1.             ! clip
        if( znew>pclip2-1. ) znew=pclip2-1.             ! clip
        if( znew<zminnew ) zminnew=znew             ! diag new min,max
        if( znew>zmaxnew ) zmaxnew=znew
      else

        ! Perturb, clip & overwrite a physical field.
        ! Do not touch values that already were outside clip interval (probably missing vals)
        if(( zval>pclip1 ).and.( zval<pclip2 ))then

          if ( pstd>0. ) then
            znew = zval * (1. + ppat(jx,jy)*pstd )     ! multiplicative perturbation
          else
            znew = zval + ppat(jx,jy)*abs(pstd)        ! additive perturbation
          endif
          if( zval<zminold ) zminold=zval
          if( zval>zmaxold ) zmaxold=zval
          if( znew<pclip1 ) znew=pclip1             ! clip
          if( znew>pclip2 ) znew=pclip2             ! clip
          if( znew<zminnew ) zminnew=znew             ! diag new min,max
          if( znew>zmaxnew ) zmaxnew=znew

        else
          znew=zval
        endif
      endif

      if(trim(cformat)=='fa') then
        zfabuf(jx,jy)=znew
      else
        !if (jx==500) then
        !  print*,'imnbuf,zval=,znew,imnbuf=',imnbuf(ii),zval,znew,transfer(znew,ifoo)
        !endif
        imnbuf(ii)=transfer(znew,ifoo)           ! convert reals to LFI ints
      endif
    enddo
  enddo
  WRITE(NULOUT,'(''     clip interval='',2f15.7)') pclip1,pclip2
  if(lwritepat) then
    WRITE(NULOUT,'(''          min,max of perturbation pattern='',2f15.7)') zminnew,zmaxnew
  else
    WRITE(NULOUT,'(''          min,max before perturb='',2f15.7)') zminold,zmaxold
    WRITE(NULOUT,'(''          min,max  after perturb='',2f15.7)') zminnew,zmaxnew
  endif

  ! Write perturbations or perturbed fields to output file
  if(lwritepat) then
    WRITE(NULOUT,*) 'Writing perturbation pattern to new file record: ',trim(cdwrit)
    if(trim(cformat)=='fa') then
      ! Record that this field must be created in SFX file index
      isfxnew=isfxnew+1
      if(isfxnew>size(csfxnew)) call abor1('error, too many new fields, please enlarge arrays.')
      csfxold(isfxnew)=trim(cdreq) ; csfxnew(isfxnew)=trim(cdwrit)
      call faienc(iret,ilun,cverco,ilev,trim(cdwrit),zfabuf,.false.)
    else
      call lfiecr(iret,ilun,trim(cdwrit),imnbuf,ilen)
    endif
  else
    WRITE(NULOUT,*) 'Overwriting field in file with perturbed values'
    if(trim(cformat)=='fa') then
      call faienc(iret,ilun,cverco,ilev,trim(cdreq),zfabuf,.false.)
    else
      call lfiecr(iret,ilun,trim(cdreq),imnbuf,ilen)
    endif
  endif
  return
end subroutine applypert
!-------------------------------------------------------------

subroutine genpat(px,knx,kny,cdtag,krad,kiter,pclip)
  ! Purpose: generate a 2D-correlated random pattern
  ! Method: 1) generate 2D white noise
  !         2) apply smoothing by digital filter
  !         3) normalize so that pattern mean is zero, stdev is one

  USE YOMLUN  , ONLY : NULOUT

  implicit none
  integer,intent(in) :: knx,kny
  integer,intent(in) :: krad,kiter    ! smoother stencil radius, nb of smoother iterations
                                      ! on Arome-2.5km grid recursive filter: 
                                      !       rad10x10iter -> correl=50pt=125km
                                      !       rad24x10iter -> correl=300km
  integer :: jj,jx,jy,jlag
  integer,parameter :: nlag=30                     ! nb of points over which variogram is diagnosed
  integer :: ipop(0:nlag)
  integer :: iext
  !----
  character(len=*),intent(in) :: cdtag            ! only used to identify plots
  !----
  real,intent(in) :: pclip            ! clipping ratio (unit =stdev), usually 2.
  real,intent(out) :: px(knx,kny)     ! random pattern
  real :: zz,zmin,zmax,zsum,zsum2,zavg,zvar,zlag
  real :: zcov(0:nlag),zs1(0:nlag),zs2(0:nlag)
  real,allocatable :: zbuf(:,:)                ! canvas, size(1-iext:knx,1-iext:kny)
  !----
  logical, parameter :: lvariogram=.true.         ! activates variogram diagnostic
  logical, parameter :: lplot=.true.              ! activates ascii pattern writing for plots

  ! generate white noise pattern
  WRITE(NULOUT,*) 'genpat: smoother radius=',krad,'  iteration=',kiter

  ! allocate random noise canvas with suitable overdimensioning
  if(allocated(zbuf)) deallocate(zbuf)
  iext=krad*kiter
  allocate(zbuf(1-iext:knx,1-iext:kny))

  ! fill canvas with white noise and filter it
  call random_number(zbuf(:,:))
  !print*,'zbuf=',zbuf
  do jj=1,kiter
    if(jj==1) print*,'genpat: filter:recursive'
    call filtrec(zbuf,knx+iext,kny+iext,krad)
  enddo
  
  px(:,:)=zbuf(1:knx,1:kny)

  ! Debias and normalize variance, clip values further away than pclip stdevs
  zsum=0. ; zsum2=0.
  do jx=1,knx
    do jy=1,kny
      zz=px(jx,jy)
      zsum  = zsum + zz
      zsum2 = zsum2 + zz**2
    enddo
  enddo
  WRITE(NULOUT,*) 'kindreal=',kind(zsum)
  if(knx*kny<1) call abor1('genpat error - cannot handle field with null size')
  zavg = zsum / real( knx * kny )
  zvar = zsum2 / real( knx * kny ) - zavg**2
  if(zvar<tiny(zvar)) call abor1('genpat internal error - pattern has nonpositive variance')
  WRITE(NULOUT,'('' genpat: clipping pattern from avg, stdev ='',2f10.3)') zavg,sqrt(zvar)
  zsum=0. ; zsum2=0. ; zmax=zavg+pclip*sqrt(zvar) ; zmin=zavg-pclip*sqrt(zvar)
  do jx=1,knx
    do jy=1,kny
      zz=px(jx,jy)
      if(zz>zmax) zz=zmax
      if(zz<zmin) zz=zmin
      px(jx,jy)=zz
      zsum  = zsum + zz
      zsum2 = zsum2 + zz**2
      if( zz < zmin ) zmin=zz
      if( zz > zmax ) zmax=zz
    enddo
  enddo
  zavg = zsum / real( knx * kny )
  zvar = zsum2 / real( knx * kny ) - zavg**2
  !print '('' genpat: clipped pattern has avg, stdev ='',2f10.7)',zvar,tiny(zvar)
  WRITE(NULOUT,*) 'kindreal=',kind(zsum)
  WRITE(NULOUT,*) 'knx,kny,zsum,zsum2,zavg,zmin,zmax=',knx,kny,zsum,zsum2,zavg,zmin,zmax
  if(zvar<tiny(zvar)) call abor1('genpat internal error - clipped pattern has nonpositive variance')
  WRITE(NULOUT,'('' genpat: clipped pattern has avg, stdev ='',2f10.3)') zvar,sqrt(zvar)

  ! Renormalize & center the noise, then reclip
  px(:,:) = px(:,:) - zavg
  px(:,:) = px(:,:) / sqrt( zvar )
  do jx=1,knx
    do jy=1,kny
      zz=px(jx,jy)
      if(zz>pclip) zz=pclip
      if(zz<-pclip) zz=-pclip
      px(jx,jy)=zz
    enddo
  enddo

  ! Diagnose final stats on field px
  zsum=0. ; zsum2=0. ; zmin=huge(zmin) ; zmax=-huge(zmax)
  ipop(:)=0 ; zcov(:)=0. ; zs1(:)=0. ; zs2(:)=0.
  do jx=1,knx
    do jy=1,kny
      zz=px(jx,jy)
      zsum  = zsum + zz
      zsum2 = zsum2 + zz**2
      if( zz < zmin ) zmin=zz
      if( zz > zmax ) zmax=zz

      if(lvariogram.and.( jx <= knx - nlag )) then       ! compute X-variogram
        do jlag=0,nlag
          ipop(jlag) = ipop(jlag) + 1
          zcov(jlag) = zcov(jlag) + px(jx+jlag,jy) * zz
          zs1(jlag) = zs1(jlag) + zz
          zs2(jlag) = zs2(jlag) + px(jx+jlag,jy)
        enddo
      endif

    enddo
  enddo
  if(knx*kny<1) call abor1('genpat error: cannot handle field with null size')
  zavg = zsum / real( knx * kny )
  zvar = zsum2 / real( knx * kny ) - zavg**2
  WRITE(NULOUT,'('' genpat: final pattern stats min max avg stdev ='',4f10.3)') zmin,zmax,zavg,sqrt(zvar)

  if(lvariogram) then
    ! Diagnose 1D-variogram along X dimension
    do jlag=0,nlag
      if( ipop(jlag)>0 )then
        zs1 = zs1 / real(ipop(jlag))
        zs2 = zs2 / real(ipop(jlag))
        zcov(jlag) = zcov(jlag) / real(ipop(jlag))- zs1(jlag) * zs2(jlag)
      else
        zcov(jlag)=0.
      endif
    enddo
    WRITE(NULOUT,*) 'genpat: X-variogram:'
    WRITE(NULOUT,'(2x,10f9.5)') (zcov(jlag),jlag=0,nlag)
  endif

  if(lplot) then                 ! write pattern to ascii file for domvxy plotting
    WRITE(NULOUT,*) 'genpat: writing plotfile plotpat'//cdtag//'.xy'
    open(66,file='plotpat'//cdtag//'.xy')
    write(66,fmt='(6i7)')  knx,kny,1,1,knx,kny
    write(66,*) '''xcoord'',''ycoord'',''mkpertsurf pattern'''
    do jy=1,kny
      write(66,fmt='(10f12.3)') (px(jx,jy),jx=1,knx)
    enddo
    close(66)
  endif
  return

CONTAINS !---------------------------------------------------

  subroutine filtrec(pf,kni,knj,krad)            ! low-pass filter using recursive filters

    implicit none
    integer,intent(in) :: kni,knj,krad
    real,intent(inout) :: pf(kni,knj)
    integer :: ji,jj,jx,jy
    real :: zf(kni,knj),zsum,znorm,za

    znorm=real(krad)             ! sum of values in a 1D flat recursive filter 
    ! Y-sweep
    zf(:,:)=pf(:,:)
    do ji=1,kni
      za = sum(zf(ji,1:krad))/znorm
      do jj=1+krad,knj
        za = (za*(znorm-1)+zf(ji,jj))/znorm
        pf(ji,jj)=za
      enddo
    enddo
    ! X-sweep
    zf(:,:)=pf(:,:)
    do jj=1,knj
      za = sum(zf(1:krad,jj))/znorm
      do ji=1+krad,kni
        za = (za*(znorm-1)+zf(ji,jj))/znorm
        pf(ji,jj)=za
      enddo
    enddo

    return
  end subroutine filtrec
end subroutine genpat

! --------------------------------------------------------------

subroutine updatesfx(klun)
! Purpose: update the Index of an SFX file when new fields are created.
! Method: each new field uses an 'old' field from which to copy the index parameters.

  USE YOMLUN  , ONLY : NULOUT
  use globvar1,only: jpint,isfxnew,csfxold,csfxnew
  implicit none
  integer,intent(in) :: klun
  integer :: jj,jk,iret,ilen,ipos,ii
  real :: r
  character(len=1) :: cbuf
  logical :: lverb=.true.

  ! storage for Philou's SFX index
  integer :: nidx,nidxnew
  integer(kind=jpint) :: i8
  integer(kind=jpint),allocatable :: ibuf(:)
  integer, allocatable :: idim1(:),idim2(:)
  integer, parameter :: jpsizename=32     ! number of ints to store a name
  integer, parameter :: jpsizetype=2      ! number of ints to store a type
  character(len=jpsizename),allocatable :: cname(:)
  character(len=jpsizetype),allocatable :: ctype(:)

  !   1. Read SFX file index into memory

  WRITE(NULOUT,*) 'updatesfx:-------------- Load SFX index ------------------------'
  call lfinfo(iret,klun,'SFX._FBUF_SIZE',ilen,ipos)
  
  if(ilen>0)then
    call lfilec(iret,klun,'SFX._FBUF_SIZE',i8,ilen)
    nidx=i8                ! typecast
    nidxnew=nidx+isfxnew   ! overdimensioning to make space for added fields
    if(lverb) WRITE(NULOUT,*) 'index size=',nidx,'   future index size=',nidxnew
    allocate(ibuf(nidxnew*jpsizename), &
             idim1(nidxnew),idim2(nidxnew),cname(nidxnew),ctype(nidxnew))

    !!! test !!!
  !print*,'test transfert=',transfer(1.0,ii)
  !print*,'kind ii=',kind(ii)
  !ii=87
  !print*,'test transfert=',transfer(ii,cbuf)
  !cbuf='W'
  !print*,'test transfert=',transfer(cbuf,ii)
  !cbuf=''
  !print*,'kind cbuf=',kind(cbuf)
  !print*,'test transfert=',transfer(ii,cbuf)

    call lfinfo(iret,klun,'SFX._FBUF_DIM1',ilen,ipos)
    if(ilen/=nidx) call abor1('updatesfx:error sfx dim1/=ilen')
    call lfilec(iret,klun,'SFX._FBUF_DIM1',ibuf,ilen)
    idim1(1:nidx)=ibuf(1:nidx)

    call lfinfo(iret,klun,'SFX._FBUF_DIM2',ilen,ipos)
    if(ilen/=nidx) call abor1('updatesfx:error sfx dim2/=ilen')
    call lfilec(iret,klun,'SFX._FBUF_DIM2',ibuf,ilen)
    idim2(1:nidx)=ibuf(1:nidx)

    call lfinfo(iret,klun,'SFX._FBUF_NAME',ilen,ipos)
    if(ilen/=nidx*jpsizename) call abor1('updatesfx:error unexpected sfx name dimension')
    call lfilec(iret,klun,'SFX._FBUF_NAME',ibuf,ilen)
    ii=0 ; cname(:)=''
    do jj=1,nidx
      do jk=1,jpsizename
        ii=ii+1
        if(ii>size(ibuf)) call abor1('updatesfx:internal error on sfxname indexing')
        cname(jj)=trim(cname(jj))//CHAR(ibuf(ii))
        !cname(jj)=trim(cname(jj))//transfer(ibuf(ii),cbuf)
        !print*,'ibuf=,',ibuf(ii),'char=',CHAR(ibuf(ii))
      enddo
    enddo

    call lfinfo(iret,klun,'SFX._FBUF_TYPE',ilen,ipos)
    if(ilen/=nidx*jpsizetype) call abor1('updatesfx:error unexpected sfx type dimension')
    call lfilec(iret,klun,'SFX._FBUF_TYPE',ibuf,ilen)
    ii=0 ; ctype(:)=''
    do jj=1,nidx
      do jk=1,jpsizetype
        ii=ii+1
        if(ii>size(ibuf)) call abor1('updatesfx:internal error on sfxname indexing')
        !ctype(jj)=trim(ctype(jj))//transfer(ibuf(ii),cbuf)
        ctype(jj)=trim(ctype(jj))//CHAR(ibuf(ii))
      enddo
    enddo
    if(lverb) print*,'             idx        dim1       dim2   type    name'
    do jj=1,nidx
      if(lverb) WRITE(NULOUT,*) 'updatesfx:',jj,idim1(jj),idim2(jj),ctype(jj),'    ',cname(jj)
    enddo
  else
    WRITE(NULOUT,*) 'updatesfx: Error no FBUF_SIZE record found in SFX file???'
  endif

  ! 2. Insert new fields into index

  WRITE(NULOUT,*) 'updatesfx: ------------ update SFX index -------------------'
  WRITE(NULOUT,*) 'updatesfx:      idx      oldname       newname'
  do jj=1,isfxnew
    WRITE(NULOUT,*) 'updatesfx:',jj,':  ',csfxold(jj),csfxnew(jj)
  enddo

  nidxnew=nidx
  do jj=1,isfxnew
    WRITE(NULOUT,*) 'updatesfx: processing request:  old=',csfxold(jj),'  new=',csfxnew(jj)
    ! Does the new field already exist in the file ?
    WRITE(NULOUT,*) 'updatesfx:Check if new field ',trim(csfxnew(jj)),' is in index...'
    ii=-1
    do jk=1,nidx
      if(trim(cname(jk))==trim(csfxnew(jj))) ii=jk
    enddo
    if(ii>0)then
      WRITE(NULOUT,*) 'updatesfx: nothing to do, field already exists.'
    else
      ! Does the old field already exist in the file ?
      WRITE(NULOUT,*) 'updatesfx:...no. Looking for ref=',trim(csfxold(jj)),' in index...'
      ii=-1
      do jk=1,nidx
        if(trim(cname(jk))==trim(csfxold(jj))) ii=jk
      enddo
      if(ii<0) call abor1('ERROR updatesfx: old fieldname not found in SFX index.')
      WRITE(NULOUT,*) 'updatesfx: ...yes: idx,idim1,idim2,type=',ii,idim1(ii),idim2(ii),ctype(ii)

      ! Append new field to index, by cloning the ref.
      nidxnew=nidxnew+1
      WRITE(NULOUT,*) 'updatesfx:inserting at index pos=',nidxnew
      idim1(nidxnew)=idim1(ii)
      idim2(nidxnew)=idim2(ii)
      ctype(nidxnew)=ctype(ii)
      cname(nidxnew)=trim(csfxnew(jj))
    endif
  enddo
  WRITE(NULOUT,*) 'updatesfx:new index size=',nidxnew

  ! Write new index
  if(nidxnew>nidx)then
    i8=nidxnew            ! typecast
    call lfiecr(iret,klun,'SFX._FBUF_SIZE',i8,1)
    ibuf(1:nidxnew)=idim1(1:nidxnew)
    call lfiecr(iret,klun,'SFX._FBUF_DIM1',ibuf,nidxnew)
    ibuf(1:nidxnew)=idim2(1:nidxnew)
    call lfiecr(iret,klun,'SFX._FBUF_DIM2',ibuf,nidxnew)
    ii=0
    do jj=1,nidxnew
      do jk=1,jpsizename
        ii=ii+1
        if(ii>size(ibuf)) call abor1('updatesfx:internal error on sfxname indexing')
        !ibuf(ii)=transfer(cname(jj)(jk:jk),i8)
        ibuf(ii)=ichar(cname(jj)(jk:jk))
        !print*,'cname(jj)(jk:jk)=',cname(jj)(jk:jk),'ibuf(ii)=',ibuf(ii)
      enddo
    enddo
    call lfiecr(iret,klun,'SFX._FBUF_NAME',ibuf,nidxnew*jpsizename)
    ii=0
    do jj=1,nidxnew
      do jk=1,jpsizetype
        ii=ii+1
        if(ii>size(ibuf)) call abor1('updatesfx:internal error on sfxtype indexing')
        !ibuf(ii)=transfer(ctype(jj)(jk:jk),i8)
        ibuf(ii)=ichar(ctype(jj)(jk:jk))
        !print*,'ctype(jj)(jk:jk)=',ctype(jj)(jk:jk),'ibuf(ii)=',ibuf(ii)
      enddo
    enddo
    call lfiecr(iret,klun,'SFX._FBUF_TYPE',ibuf,nidxnew*jpsizetype)
  endif

  return
deallocate(ibuf,idim1,idim2,cname,ctype)
end subroutine updatesfx

