!----------------------------------------
module globvar               ! define KINDs for surfex I/Os and other global vars
  use parkind1, only : jpim,jpib,jprb

  implicit none

  integer(kind=jpim),parameter :: ilun=67
  integer(kind=jpib),allocatable :: imnbuf(:)   ! LFI-field storage
  real(kind=jprb),allocatable :: zfabuf(:,:)    ! FA-field storage
  character(len=200) :: cformat
  character(len=16) :: csfxold(100),csfxnew(100) ! data for SFX index update
  integer(kind=jpim) :: isfxnew                  ! number of new surface fields created
end module globvar
!----------------------------------------

program pertsfc
  !  Purpose: randomly perturb fields in Surfex FA file - F.Bouttier CNRM Aug 2014
  !  Method: read fields, perturb them using recursive filters & clipping, write them

  use parkind1, only : jpim,jpib,jprb,jprd
  use globvar,only: ilun,imnbuf,cformat,isfxnew
  implicit none
  integer(kind=jpim),parameter :: maxfld=100                ! maximum number of perturbed fields
  character(len=11), parameter :: cfdir = 'PERTSFC.dir'
  character(len=200) :: cfsfc,cparname(maxfld),ctype,creq,cnondef,cdum
  real(kind=jprb) :: zpertstd(maxfld),zlow(maxfld),zhigh(maxfld),zclip_arr(maxfld)
  real(kind=jprb),allocatable :: zpat(:,:)
  integer(kind=jpib) :: icadim(5)
  integer(kind=jpim) :: iret,inrec,ilen,icomment,idummy
  integer(kind=jpim) :: jpar,ii,inbpar,inx,iny,imb,ipatch,iradius,inbiter
  integer(kind=jpim) :: iradius_arr(maxfld),inbiter_arr(maxfld)
  integer(kind=jpim) :: iseed,ios
  integer(kind=jpim),allocatable :: iseeds(:)
  real(kind=jprb) :: zclip

 !  Read user directives

  print*,'BEGIN program pertsfc: perturb surfex fields'
  print*,'  Reading user directives from file ',trim(cfdir)
  open(ilun,file=trim(cfdir),iostat=ios)
  if (ios /= 0) then
     write(*,*) 'ERROR: failed to open directives file: ',trim(cfdir)
     call exit(1)
  endif
  read(ilun,*) cfsfc          ; print*,'    surfexfile= ',trim(cfsfc)
  read(ilun,*) iseed          ; print*,'    random seed=',iseed
  read(ilun,*) imb            ; print*,'    memberindex=',imb
  read(ilun,*) ipatch         ; print*,'    surfex patches=',ipatch
  read(ilun,*) iradius        ; print*,'    filter default radius=',iradius
  read(ilun,*) inbiter        ; print*,'    filter default iterations=',inbiter
  read(ilun,*) zclip          ; print*,'    filter default clipping value=',zclip
  ii=1
  LOOPDIR : do
    if(ii>maxfld) call abor1('pertsfc error: too many directives, please increase maxfld.')
!!OV    read(ilun,*,err=999,end=999) cparname(ii),zpertstd(ii)
    read(ilun,'(A)',err=999,end=999) creq
    if ( creq(1:1) == '#' ) cycle LOOPDIR
    read(creq,*,err=999,end=999) cparname(ii),zpertstd(ii),zlow(ii),zhigh(ii), &
         iradius_arr(ii),inbiter_arr(ii),zclip_arr(ii)
    ctype='multiplicative'
    if(zpertstd(ii)<0.) ctype='additive'
    cnondef=' '
    if(iradius_arr(ii)<=0) then
       iradius_arr(ii)=iradius
    else
       write(cdum,'(a,i3)') ', radius=',iradius_arr(ii)
       cnondef=trim(cnondef)//trim(cdum)
    endif
    if(inbiter_arr(ii)<=0) then
       inbiter_arr(ii)=inbiter
    else
       write(cdum,'(a,i3)') ', iter=',inbiter_arr(ii)
       cnondef=trim(cnondef)//trim(cdum)
    endif
    if(zclip_arr(ii)<=0.) then
       zclip_arr(ii)=zclip
    else
       write(cdum,'(a,f10.5)') ', clip=',zclip_arr(ii)
       cnondef=trim(cnondef)//trim(cdum)
    endif
    print'(''     we perturb '',a,'' with '',a,'' stdev= '',f10.5,'', interval=['',f10.5,'' -'',f10.5,'']'',a)', &
          trim(cparname(ii)),trim(ctype),abs(zpertstd(ii)),zlow(ii),zhigh(ii),trim(cnondef)
    ii=ii+1
  enddo LOOPDIR
  999 continue
  close(ilun)
  inbpar=ii-1
  print*,'  User directives have been read ok, there are ',inbpar,' params to perturb.'
  print*,''

  ! Initialize random seed = f( BaseDate , MemberIndex )

  call random_seed(size=ii)
  allocate(iseeds(ii))
  iseeds(:)=iseed
  call random_seed(put=iseeds)

  ! Open input file, list its contents, detect filetype (Surfex LFI-file, or Arome FA-file)

  print*,'  Opening surfex file'
  isfxnew=0
  call lfiouv(iret,ilun,.true.,trim(cfsfc),'OLD',.true.,.false.,1,1,inrec)
  if(iret>0) call abor1('error on lfiouv')
  print*,'  nb of records=',inrec
  call lfinim(iret,ilun,0)   ! lower print level
  call lfimst(iret,ilun,.false.)   ! disable stats printout on close
  call lfilaf(iret,ilun,.false.)   ! list file contents
  cformat='unknown'
  call lfinfo(iret,ilun,'IMAX',ilen,idummy)             ; if(ilen>0) cformat='lfi'
  call lfinfo(iret,ilun,'CADRE-DIMENSIONS',ilen,idummy) ; if(ilen>0) cformat='fa'
  if(trim(cformat)=='unknown') call abor1('ERROR - unknown input surfex file format')
  print*,'  detected surfex file format=',trim(cformat)
  call lfifer(iret,ilun,'KEEP')

  ! Reopen file & get field dimensions
  if(trim(cformat)=='fa') then
    call faitou(iret,ilun,.true.,trim(cfsfc),'OLD',.true.,.false.,0,24,idummy,'ARP')
    ! LFILEC is much simpler than FACIES when we only need nx,ny
    call lfilec(iret,ilun,'CADRE-DIMENSIONS',icadim,size(icadim))
    inx=icadim(3)
    iny=icadim(2)
  else
    call lfinfo(iret,ilun,'IMAX',ilen,idummy)
    if(ilen<=0) call abor1('error, non positive ilen of IMAX')
    allocate(imnbuf(ilen))
    call lfilec(iret,ilun,'IMAX',imnbuf,ilen); inx=imnbuf(imnbuf(2)+3)
    call lfilec(iret,ilun,'JMAX',imnbuf,ilen); iny=imnbuf(imnbuf(2)+3)
    if(inx<=0) call abor1('error, nonpositive nx')
    if(iny<=0) call abor1('error, nonpositive ny')
    deallocate(imnbuf)  ! imnbuf will be reused for something else later
  endif
  print*,'    grid nx, ny = ',inx,iny
  allocate(zpat(inx,iny))

  ! Loop on user-selected parameters
  do jpar=1,inbpar
    print*,'    -----------------------------------------------------'
    creq=trim(cparname(jpar))
    print*,'    processing param no.',jpar,' name=',trim(creq),' mb=',imb
    zpat(:,:)=0.                               ! security

    ! WARNING we must call genpat (generate random pattern) for each parameter
    call genpat(zpat,inx,iny,trim(creq),iradius_arr(jpar),inbiter_arr(jpar),zclip_arr(jpar))

    select case(trim(creq))
      case('VEG')
        call applypert('VEG','',zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
      case('LAI')
        call applypert('LAI','',zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
      case('CV')
        call applypert('CV' ,'',zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
      case('Z0')
        call applypert('Z0VEG','PERTZ0LAND',zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
        call applypert('SST','PERTSEAFLUX',zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
      case('ALB')
        call applypert('ALBNIR_ISBA','PERTALB',zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
      case('SST')
        call applypert('SST','' ,zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
      case('TS')
        call applypert('TG1','' ,zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
        call applypert('TG2','' ,zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
      case('WG')
        call applypert('WG1','' ,zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
        call applypert('WG2','' ,zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
      case('SNOW')
        call applypert('WSN_VEG1',''  ,zpertstd(jpar),zpat,inx,iny,ipatch,zlow(jpar),zhigh(jpar))
      case default ; call abor1('error, unsupported parameter name.')
    end select

    print*,'    finishing processing param ',trim(creq)
    print*,'    -----------------------------------------------------'
  enddo

  print*,'  Closing surfex file'
  if(trim(cformat)=='fa') then
    if(isfxnew>0) call updatesfx(ilun)
    call fairme(iret,ilun,'KEEP')
  else
    call lfifer(iret,ilun,'KEEP')
  endif

  print*,'END program pertsfc'
!!  stop
end program pertsfc

!-------------------------------------------------------------
subroutine applypert(cdreq,cdwrit,pstd,ppat,knx,kny,kpatch,pclip1,pclip2)  ! Apply surface perturbation
  ! There are three options in this routine:
  !   * I/O is either of old surfex LFI files or on post-2013 Arome-sfx FAfiles
  !   * perturbations are either multiplicative or additive
  !   * perturbations are either written as new fields, or applied to preexisting fields

  use parkind1, only : jpim,jpib,jprb,jprd
  use globvar,only: ilun,imnbuf,cformat,zfabuf, &
                    isfxnew,csfxold,csfxnew
  implicit none
  character(len=*),intent(in) :: cdreq                    ! LFI fieldname to perturb
  character(len=*),intent(in) :: cdwrit                   ! or, LFI fieldname where to write perturb
  real(kind=jprb),intent(in) :: ppat(knx,kny),pstd                   ! random pattern and requested stdev of perturbation
  integer(kind=jpim),intent(in) :: knx,kny,kpatch
  real(kind=jprb),intent(in) :: pclip1,pclip2                        ! do not perturb values outside this clipping interval
  integer(kind=jpim) :: iret,ilen,icomment,idummy,ilev,ilev1,ilev2
  integer(kind=jpim) :: ingrib,inbits,istron,ipuila,ipuilam   ! grib coding options in FA software
  real(kind=jprb) :: zval,znew,zminold,zmaxold,zminnew,zmaxnew
  logical lwritepat               ! true means we only write the clipped perturbation pattern
  logical lexist,lspectral
  integer(kind=jpim) :: jx,jy,ii
  character(len=20) :: cverco,cbuf

  lwritepat=(trim(cdwrit)/='')

  print*,'      reading field name=',trim(cdreq)
  if(trim(cformat)=='fa') then
    if(.not.allocated(zfabuf))then
      print*,'      allocating FA buffer'
      allocate(zfabuf(knx,kny))
    else
      if(size(zfabuf)/=knx*kny) call abor1('error, size of zfabuf has changed ???')
    endif
    ! Generate FA identifiers from Surfex fieldname
    ! Mais pourquoi n'utilise-t-on pas les memes noms en FA et LFI ?!?
    cverco='SFX.' ; ilev1=0 ; ilev2=0
    cbuf=trim(cdreq)//'                         '
    if( (cbuf(1:2)=='TG')   .or.(cbuf(1:2)=='WG')      .or.(cbuf(2:3)=='SN').or.  &
        (cbuf(1:3)=='ALB')  .or.(cbuf(1:2)=='Z0')      .or.                          &
        (trim(cbuf)=='VEG') .or.(trim(cbuf)=='LAI')    .or. &
        (trim(cbuf)=='CV')   .or.(trim(cbuf)=='RSMIN') )then
      cverco='X' ; ilev1=1 ; ilev2=kpatch
    endif
  else
     !OV: do as before
     ilev1=0
     ilev2=0
  endif

  do ilev=ilev1,ilev2

   if(trim(cformat)=='fa') then
    ! read FA field into buffer array
    call fanion(iret,ilun,trim(cverco),ilev,trim(cdreq),lexist,lspectral, &
                ingrib,inbits,idummy,idummy)
    if(.not.lexist) then
       print *,'  applypert warning: FA cannot read this field'
       return
    endif
    if(lspectral)   call abor1('applypert error: spectral fields are not implemented.')
    print*,'  (fanion)inputGribPar:ngrib,nbit=',ingrib,inbits, 'on field=',trim(cdreq)
    call facile(iret,ilun,trim(cverco),ilev,trim(cdreq),zfabuf,lspectral)

    ! Preinitialize future FA encoding options
    call faveur(iret,ilun,ingrib,inbits,idummy,idummy,idummy,idummy)
    print*,'  (faveur)previousencodingGribParam:ngrib,nbit=',ingrib,inbits
    call fagote(iret,ilun,-1,0,0,0,0,0)               ! Deactivate FA compacting (which is on by default in FA)
    call faveur(iret,ilun,ingrib,inbits,idummy,idummy,idummy,idummy)
    print*,'  (faveur)newencodingGribPar:ngrib,nbit=',ingrib,inbits
   else
    ! Read LFI field into buffer array
    call lfinfo(iret,ilun,trim(cdreq),ilen,idummy)  ! get record length
    if(.not.allocated(imnbuf))then
      print*,'      allocating LFI buffer length=',ilen
      allocate(imnbuf(ilen))
    else
      if(size(imnbuf)/=ilen) call abor1('error, size of imnbuf has changed in LFI file ???')
    endif
    call lfilec(iret,ilun,trim(cdreq),imnbuf,ilen)     ! read field
    icomment=imnbuf(2)+2
    print*,'      comment length=',icomment
   endif

   zminold=huge(zval) ; zminnew=zminold ; zmaxold=-zminold ; zmaxnew=-zminold
   do jx=1,knx                                                ! apply random perturbation
    do jy=1,kny
      if(trim(cformat)=='fa') then
        zval=zfabuf(jx,jy)
      else
        ii=icomment+1+ jy*(knx+2) + jx      ! convert LFI ints to reals
        zval=transfer(imnbuf(ii),1.0_jprd)
      endif

      if( lwritepat )then

        ! Clip & write the perturbation pattern itself.
        znew = ppat(jx,jy)*abs(pstd)
        if( znew<pclip1-1.0_jprb ) znew=pclip1-1.0_jprb             ! clip
        if( znew>pclip2-1.0_jprb ) znew=pclip2-1.0_jprb             ! clip
        if( znew<zminnew ) zminnew=znew             ! diag new min,max
        if( znew>zmaxnew ) zmaxnew=znew
      else

        ! Perturb, clip & overwrite a physical field.
        ! Do not touch values that already were outside clip interval (probably missing vals)
        if(( zval>pclip1 ).and.( zval<pclip2 ))then

          if ( pstd>0. ) then
            znew = zval * (1.0_jprb + ppat(jx,jy)*pstd )     ! multiplicative perturbation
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
        imnbuf(ii)=transfer(real(znew,jprd),1_jpib)           ! convert reals to LFI ints
      endif
    enddo
   enddo
   print '(''     clip interval='',2f15.7)',pclip1,pclip2
   if(lwritepat) then
    print '(''          min,max of perturbation pattern='',2f15.7)',zminnew,zmaxnew
   else
    print '(''          min,max before perturb='',2f15.7)',zminold,zmaxold
    print '(''          min,max  after perturb='',2f15.7)',zminnew,zmaxnew
   endif

   ! Write perturbations or perturbed fields to output file
   if(lwritepat) then
    print*,'Writing perturbation pattern to new file record: ',trim(cdwrit)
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
    print*,'Overwriting field in file with perturbed values'
    if(trim(cformat)=='fa') then
      call faienc(iret,ilun,cverco,ilev,trim(cdreq),zfabuf,.false.)
    else
      call lfiecr(iret,ilun,trim(cdreq),imnbuf,ilen)
    endif
   endif

  enddo

  return
end subroutine applypert

!-------------------------------------------------------------

subroutine genpat(px,knx,kny,cdtag,krad,kiter,pclip)
  ! Purpose: generate a 2D-correlated random pattern
  ! Method: 1) generate 2D white noise
  !         2) apply smoothing by digital filter
  !         3) normalize so that pattern mean is zero, stdev is one

  use parkind1, only : jpim,jprb
  implicit none
  real(kind=jprb),intent(out) :: px(knx,kny)     ! random pattern
  integer(kind=jpim),intent(in) :: knx,kny
  integer(kind=jpim),intent(in) :: krad,kiter    ! smoother stencil radius, nb of smoother iterations
                                                 ! on Arome-2.5km grid recursive filter: 
                                                 !       rad10x10iter -> correl=50pt=125km
                                                 !       rad24x10iter -> correl=300km
  real(kind=jprb),intent(in) :: pclip            ! clipping ratio (unit = stdev), usually 2.
  character(len=*),intent(in) :: cdtag           ! only used to identify plots
  integer(kind=jpim) :: jj,jx,jy,jlag
  real(kind=jprb) zz,zmin,zmax,zsum,zsum2,zavg,zvar,zlag
  integer(kind=jpim),parameter :: nlag=30                     ! nb of points over which variogram is diagnosed
  real(kind=jprb) zcov(0:nlag),zs1(0:nlag),zs2(0:nlag)
  integer(kind=jpim) :: ipop(0:nlag)
  integer(kind=jpim) :: iext
  real(kind=jprb),allocatable :: zbuf(:,:)        ! canvas, size(1-iext:knx,1-iext:kny)
  logical, parameter :: lvariogram=.true.         ! activates variogram diagnostic
  logical, parameter :: lplot=.true.              ! activates ascii pattern writing for plots

  ! generate white noise pattern
  print*,'genpat: smoother radius=',krad,'  iteration=',kiter

  ! allocate random noise canvas with suitable overdimensioning
  if(allocated(zbuf)) deallocate(zbuf)
  iext=krad*kiter
  allocate(zbuf(1-iext:knx,1-iext:kny))

  ! fill canvas with white noise and filter it
  call random_number(zbuf(:,:))
  do jj=1,kiter
    if(jj==1) print*,'genpat: filter:recursive'
    call filtrec(zbuf,knx+iext,kny+iext,krad)
  enddo
  
  px(:,:)=zbuf(1:knx,1:kny)

  ! Debias and normalize variance, clip values further away than pclip stdevs
  zsum=0.0_jprb ; zsum2=0.0_jprb
  do jx=1,knx
    do jy=1,kny
      zz=px(jx,jy)
      zsum  = zsum + zz
      zsum2 = zsum2 + zz**2
    enddo
  enddo
  if(knx*kny<1) call abor1('genpat error - cannot handle field with null size')
  zavg = zsum / real( knx * kny )
  zvar = zsum2 / real( knx * kny ) - zavg**2
  if(zvar<tiny(zvar)) call abor1('genpat internal error - pattern has nonpositive variance')
  print '('' genpat: clipping pattern from avg, stdev ='',2f12.5)',zavg,sqrt(zvar)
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
  if(zvar<tiny(zvar)) call abor1('genpat internal error - clipped pattern has nonpositive variance')
  print '('' genpat: clipped pattern has avg, stdev ='',2f12.5)',zavg,sqrt(zvar)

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
  zsum=0.0_jprb ; zsum2=0.0_jprb ; zmin=huge(zmin) ; zmax=-huge(zmax)
  ipop(:)=0 ; zcov(:)=0.0_jprb ; zs1(:)=0.0_jprb ; zs2(:)=0.0_jprb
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
  print '('' genpat: final pattern stats min max avg stdev ='',4f10.3)',zmin,zmax,zavg,sqrt(zvar)

  if(lvariogram) then
    ! Diagnose 1D-variogram along X dimension
    do jlag=0,nlag
      if( ipop(jlag)>0 )then
        zs1 = zs1 / real(ipop(jlag))
        zs2 = zs2 / real(ipop(jlag))
        zcov(jlag) = zcov(jlag) / real(ipop(jlag))- zs1(jlag) * zs2(jlag)
      else
        zcov(jlag)=0.0_jprb
      endif
    enddo
    print*,'genpat: X-variogram:'
    print '(2x,10f9.5)',(zcov(jlag),jlag=0,nlag)
  endif

  if(lplot) then                 ! write pattern to ascii file for domvxy plotting
    print*,'genpat: writing plotfile plotpat'//cdtag//'.xy'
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
    use parkind1, only : jpim,jprb
    implicit none
    integer(kind=jpim),intent(in) :: kni,knj,krad
    real(kind=jprb),intent(inout) :: pf(kni,knj)
    integer(kind=jpim) :: ji,jj,jx,jy
    real(kind=jprb) :: zf(kni,knj),zsum,znorm,za

    znorm=real(krad)             ! sum of values in a 1D flat recursive filter 
    ! Y-sweep
    zf(:,:)=pf(:,:)
    do ji=1,kni
      za = sum(zf(ji,1:krad))/znorm
      do jj=1+krad,knj
        za = (za*(znorm-1.0_jprb)+zf(ji,jj))/znorm
        pf(ji,jj)=za
      enddo
    enddo
    ! X-sweep
    zf(:,:)=pf(:,:)
    do jj=1,knj
      za = sum(zf(1:krad,jj))/znorm
      do ji=1+krad,kni
        za = (za*(znorm-1.0_jprb)+zf(ji,jj))/znorm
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

  use parkind1, only : jpim,jpib,jprb
  use globvar,only: isfxnew,csfxold,csfxnew
  implicit none
  integer(kind=jpim),intent(in) :: klun
  integer(kind=jpim) :: jj,jk,iret,ilen,ipos,ii
  character(len=1)  :: cbuf
  logical :: lverb=.true.

  ! storage for Philou's SFX index
  integer(kind=jpim) :: nidx,nidxnew
  integer(kind=jpib) :: i8
  integer(kind=jpib),allocatable :: ibuf(:)
  integer(kind=jpim),allocatable :: idim1(:),idim2(:)
  integer(kind=jpim), parameter :: jpsizename=32     ! number of ints to store a name
  integer(kind=jpim), parameter :: jpsizetype=2      ! number of ints to store a type
  character(len=jpsizename),allocatable :: cname(:)
  character(len=jpsizetype),allocatable :: ctype(:)

  !   1. Read SFX file index into memory

  print*,'updatesfx:-------------- Load SFX index ------------------------'
  call lfinfo(iret,klun,'SFX._FBUF_SIZE',ilen,ipos)
  if(ilen>0)then
    call lfilec(iret,klun,'SFX._FBUF_SIZE',i8,ilen)
    nidx=i8                ! typecast
    nidxnew=nidx+isfxnew   ! overdimensioning to make space for added fields
    if(lverb) print*,'index size=',nidx,'   future index size=',nidxnew
    allocate(ibuf(nidxnew*jpsizename), &
             idim1(nidxnew),idim2(nidxnew),cname(nidxnew),ctype(nidxnew))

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
        cname(jj)=trim(cname(jj))//transfer(ibuf(ii),cbuf)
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
        ctype(jj)=trim(ctype(jj))//transfer(ibuf(ii),cbuf)
      enddo
    enddo
    if(lverb) print*,'             idx        dim1       dim2   type    name'
    do jj=1,nidx
      if(lverb) print*,'updatesfx:',jj,idim1(jj),idim2(jj),ctype(jj),'    ',cname(jj)
    enddo
  else
    print*,'updatesfx: Error no FBUF_SIZE record found in SFX file???'
  endif

  ! 2. Insert new fields into index

  print*,'updatesfx: ------------ update SFX index -------------------'
  print*,'updatesfx:      idx      oldname       newname'
  do jj=1,isfxnew
    print*,'updatesfx:',jj,':  ',csfxold(jj),csfxnew(jj)
  enddo

  nidxnew=nidx
  do jj=1,isfxnew
    print*,'updatesfx: processing request:  old=',csfxold(jj),'  new=',csfxnew(jj)
    ! Does the new field already exist in the file ?
    print*,'updatesfx:Check if new field ',trim(csfxnew(jj)),' is in index...'
    ii=-1
    do jk=1,nidx
      if(trim(cname(jk))==trim(csfxnew(jj))) ii=jk
    enddo
    if(ii>0)then
      print*,'updatesfx: nothing to do, field already exists.'
    else
      ! Does the old field already exist in the file ?
      print*,'updatesfx:...no. Looking for ref=',trim(csfxold(jj)),' in index...'
      ii=-1
      do jk=1,nidx
        if(trim(cname(jk))==trim(csfxold(jj))) ii=jk
      enddo
      if(ii<0) call abor1('ERROR updatesfx: old fieldname not found in SFX index.')
      print*,'updatesfx: ...yes: idx,idim1,idim2,type=',ii,idim1(ii),idim2(ii),ctype(ii)

      ! Append new field to index, by cloning the ref.
      nidxnew=nidxnew+1
      print*,'updatesfx:inserting at index pos=',nidxnew
      idim1(nidxnew)=idim1(ii)
      idim2(nidxnew)=idim2(ii)
      ctype(nidxnew)=ctype(ii)
      cname(nidxnew)=trim(csfxnew(jj))
    endif
  enddo
  print*,'updatesfx:new index size=',nidxnew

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
        ibuf(ii)=transfer(cname(jj)(jk:jk),i8)
      enddo
    enddo
    call lfiecr(iret,klun,'SFX._FBUF_NAME',ibuf,nidxnew*jpsizename)
    ii=0
    do jj=1,nidxnew
      do jk=1,jpsizetype
        ii=ii+1
        if(ii>size(ibuf)) call abor1('updatesfx:internal error on sfxtype indexing')
        ibuf(ii)=transfer(ctype(jj)(jk:jk),i8)
      enddo
    enddo
    call lfiecr(iret,klun,'SFX._FBUF_TYPE',ibuf,nidxnew*jpsizetype)
  endif

  return
end subroutine updatesfx
