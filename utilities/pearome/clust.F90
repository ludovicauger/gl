program clust

!    Hierarchical clustering for Arome-EPS coupler selection
!    Jul 2013 O.Nuissier and F.Bouttier - original (complete linkage)
!    Apr 2017 F.Bouttier - implement more efficient Lance-Williams algorithm with Ward metric
!                          add protections

!    Method:
!      - build data vectors by reading selected gribfields from pearp members
!      - normalize data
!      - compute clusters using agglomerative clustering
!      - select representative members
!      - write cluster data

  use grib_api
  USE YOMLUN, ONLY : NULOUT
  implicit none

  ! Tech setups
  integer,parameter  :: nulnam=4
  integer,parameter  :: maxlen=1000
  integer, parameter :: ilun=67
  integer jj,jk,jmb,jclu,jx,j1,j2,jf,jstep
  integer ii,i1,i2,iclu,idx,idxfld,idxstep,igrib,iwarn

  ! User request
  character(len=maxlen) :: cgriblist(maxlen)                ! list of input gribfiles
  integer        :: nmb,nclu,nfldsel,nstepsel       ! nb of members, clusters, fields, steps
  ! namelist variables
  integer        :: nbrlevel,nbrpara,nbrtime,nbrmb,nbrclust
  logical        :: lcheckmb                     ! .T.=abort if files contain out of range member
  logical        :: ldatadump                    ! .T.=dump data to disk for external diagnostics
  character(len=maxlen) :: cmetric               ! metric type
  character(len=maxlen) :: cnorm                 ! normalization type
  character(len=maxlen) :: calgoclu              ! clustering algorithm
  character(len=maxlen) :: calgorm               ! representative member picking algorithm
  character(len=maxlen) :: cfldsel(maxlen)      ! list of nfldsel field-selecting strings 'paramcode.level.levtype.step'
  integer               :: istepsel(maxlen)        ! list of nstepsel forecast steps (hours)
  real zlatn,zlats,zlonw,zlone
  namelist/namclust/nbrlevel,nbrpara,nbrtime,nbrmb,nbrclust,lcheckmb,cfldsel, &
                   cmetric,cnorm,calgoclu,calgorm, &
                   zlatn,zlats,zlonw,zlone,ldatadump

  ! Grib input
  integer :: nfgrib,nptg             ! number of gribfiles, points per raw gribfield
  integer :: nxg,nyg,ix1,ix2,iy1,iy2   ! grib 2D dimensions and cropping indices
  integer :: npt,nx             ! fields per gribfile, points per field, datavector length
  logical,allocatable :: lreadok(:,:,:)     ! flag read fields
  integer :: ifgrib,igribin,iret            ! gribapi stuff
  integer :: iedition,ipar,ilev,ilevtype,istep,icat     ! grib header stuff
  integer :: imb,ioffset                         ! member index, offset of field in data vector
  real,allocatable :: zfldg(:),zxyg(:,:),zfld(:) ! gribfield values (raw1D, raw2D, cropped1D )
  character(len=maxlen) :: cgribid               ! gribfield identifier
  logical lok

  ! RH-> conversion
  logical lconvrh                              ! if true, RH is converted to Q
  real,allocatable :: ztemp(:,:,:)             ! T fields at levels for which RH is read
  logical,allocatable :: ltempok(:,:)         ! flag for which mb/field T has been read
  logical,allocatable :: lisrh(:,:,:)           ! flag where are the RH fields to convert to Q
  integer istepfile,idxt
  real zpres

  ! Normalization
  real     :: zmeanavg,zmeanstd            ! global average & stdev of field

  ! Clustering algorithm
  real,allocatable :: zdata(:,:)                   ! (nmb,nx) data matrix
  real,allocatable :: zitemdist(:,:)               ! (nmb,nmb) items distance matrix
  real,allocatable :: zsimimat(:,:),zsiminew(:,:)  ! (nmb,nmb) cluster similarity matrices
  real,allocatable :: zcent(:,:)                   ! (nclu,nx) cluster centroids
  real :: zz,zs,zs2,zavg,zstd,zd
  integer inbclu,iter,ij,ik,icnt,inditem(2)
  integer ni,nj,nk,n1,n2
  integer,allocatable :: iclu1(:),iclu2(:),ipopclu(:),ipopnew(:),imapclu(:),ilist(:)
  logical :: lbrute                                ! brute-force algorithm (otherwise use Lance-Williams recursion)

  ! Representative-member selection algorithm
  real,allocatable :: zdin(:),zdout(:),zdratio(:)  ! (nmb) distance to own centroid, avg dist to other centroids, ratio
  integer,allocatable :: irep(:)                   ! (nclu) index of representative member for this cluster

  write(nulout,*) '-------------------------------------------------'
  write(nulout,*) '----- CLUSTERING : setups -----------------------'
  write(nulout,*) '-------------------------------------------------'

  nbrlevel=0
  nbrpara=0
  nbrtime=0
  nbrmb=0
  nbrclust=0
  lcheckmb=.true.
  ldatadump=.false.
  cmetric='nuissier2014'
  cnorm='bypoint'
  calgoclu='wardpen'
  calgorm='centroid'
  zlatn=9999.
  zlats=-9999.
  zlonw=-9999.
  zlone=9999.

  ! read namelist
  open(nulnam,file='nampert')
  rewind(nulnam)
  read(nulnam,namclust)
  close(nulnam)
  write(nulout,'('' [CLUST] /NAMCLUST/ ----------------'')')
  write(nulout,'('' [CLUST] /NAMCLUST/ NBRLEVEL  = '',I3)') nbrlevel
  write(nulout,'('' [CLUST] /NAMCLUST/ NBRPARA  = '',I3)') nbrpara
  write(nulout,'('' [CLUST] /NAMCLUST/ NBRTIME  = '',I3)') nbrtime
  write(nulout,'('' [CLUST] /NAMCLUST/ NBRMB  = '',I3)') nbrmb
  write(nulout,'('' [CLUST] /NAMCLUST/ NBRCLUST  = '',I3)') nbrclust
  write(nulout,'('' [CLUST] /NAMCLUST/ LCHECKMB  = '',L3)') lcheckmb
  write(nulout,'('' [CLUST] /NAMCLUST/ CMETRIC   = '',A)') trim(cmetric)
  write(nulout,'('' [CLUST] /NAMCLUST/ CNORM     = '',A)') trim(cnorm)
  write(nulout,'('' [CLUST] /NAMCLUST/ CALGOCLU  = '',A)') trim(calgoclu)
  write(nulout,'('' [CLUST] /NAMCLUST/ CALGORM   = '',A)') trim(calgorm)
  write(nulout,'('' [CLUST] /NAMCLUST/ ZLATN     = '',15F9.3)') zlatn
  write(nulout,'('' [CLUST] /NAMCLUST/ ZLATS     = '',15F9.3)') zlats
  write(nulout,'('' [CLUST] /NAMCLUST/ ZLONW     = '',15F9.3)') zlonw
  write(nulout,'('' [CLUST] /NAMCLUST/ ZLONE     = '',15F9.3)') zlone
  if(nbrclust>nbrmb) call abor1('namelist error NBRCLUST>NBRMB : cannot compute more clusters than members')
  if(nbrclust<1)     call abor1('namelist error NBRCLUST<1 : illegal number of clusters')
  if(zlatn<=zlats)   call abor1('namelist error LATN<=LATS : illegal cropping latitudes')
  if(zlone<=zlonw)   call abor1('namelist error LONW<=LONE : illegal cropping longitudes')
  nmb=nbrmb
  nclu=nbrclust

  ! read gribfile list
  open(ilun,file='_griblist')
  ii=0
  do
    ii=ii+1
    if(ii>maxlen) call abor1('error - too many gribfilenames, please increase MAXLEN parameter.')
    read(ilun,fmt='(a)',err=998,end=999) cgriblist(ii)
    write(nulout,*) ii,' : ',trim(cgriblist(ii))
  enddo
  998 call abor1('error when reading file _griblist')
  999 continue
  close(ilun)
  nfgrib=ii-1
  write(nulout,*) ' number of gribfiles :',nfgrib
  if(nfgrib==0) call abor1('error - no filenames specified')

  ! -------Define list of fields used for clustering------------
  ! gribcodes: U=33 V=34 Z=6 T=11 Q=51 RH=52
  ! gribcodes2: U=2 V=3 Z=4 T=0 Q=0 RH=1
  select case(trim(cmetric))
    case('nuissier2014')
      nfldsel=12
      cfldsel(1:nfldsel)=(/ &
        '002.500.100.002', '003.500.100.002', '001.500.100.001', '004.500.100.003', &
        '002.700.100.002', '003.700.100.002', '001.700.100.001', '004.700.100.003', &
        '002.850.100.002', '003.850.100.002', '001.850.100.001', '004.850.100.003' /)
      lconvrh=.true.
      nstepsel=2
      istepsel(1:nstepsel)=(/9,30/)

    case('bouttier2017')
      nfldsel=9
      cfldsel(1:nfldsel)=(/ &
         '002.850.100.002', '003.850.100.002', '004.850.100.003', '000.850.100.000', '001.850.100.001', &
         '001.700.100.001', &
         '002.250.100.002', '003.250.100.002', '000.250.100.000' /)
      nstepsel=6
      istepsel(1:nstepsel)=(/12,18,24,30,36,42/)
      lconvrh=.false.

    case('cludisp')
      nfldsel=12
      cfldsel(1:nfldsel)=(/ &
        '002.500.100.002', '003.500.100.002', '000.500.100.001', '004.500.100.003', &
        '002.700.100.002', '003.700.100.002', '000.700.100.001', '004.700.100.003', &
        '002.850.100.002', '003.850.100.002', '000.850.100.001', '004.850.100.003' /)
      lconvrh=.false.
      nstepsel=1
      istepsel(1:nstepsel)=(/30/)

    case default
      call abor1('error unsupported metric choice cmetric='//trim(cmetric))
  end select
  write(nulout,*) 'gribfield selection table:'
  write(nulout,*) '    step   par.lev.levtype'
  write(nulout,*) '----------------------------------'
  do jstep=1,nstepsel
    do jj=1,nfldsel
      write(nulout,'(i3,'' :  '',a)') istepsel(jstep),trim(cfldsel(jj))
    enddo
  enddo
  write(nulout,*) '----------------------------------'

  write(nulout,*) '-------------------------------------------------'
  write(nulout,*) '----- CLUSTERING : load gribfields --------------'
  write(nulout,*) '-------------------------------------------------'

  allocate(lreadok(nmb,nfldsel,nstepsel),lisrh(nmb,nfldsel,nstepsel))
  lreadok(:,:,:)=.false.
  lisrh(:,:,:)=.false.
  iwarn=0

  fileloop : do jf=1,nfgrib
    write(nulout,*) ''
    write(nulout,*) '   --- opening gribfile:',trim(cgriblist(jf))
    call grib_open_file(ifgrib,trim(cgriblist(jf)),'r')

    igrib=1
    gribloop : do                                       ! scan gribfile
      call grib_new_from_file(ifgrib,igribin,iret)
      if (iret==GRIB_END_OF_FILE) exit gribloop

      if(.not.allocated(zfld))then

        ! Setup grib cropping (done only once)
        call setupcrop(igribin,zlats,zlatn,zlonw,zlone,ix1,ix2,iy1,iy2)
        call grib_get(igribin,'numberOfPointsAlongAParallel',nxg)  
        call grib_get(igribin,'numberOfPointsAlongAMeridian',nyg) 
        call grib_get_size(igribin,'values',nptg)
        write(nulout,*) 'allocating, raw grib npoints, nx , ny  =',nptg,nxg,nyg
        allocate(zfldg(nptg),zxyg(nxg,nyg))

        ! Setup grib buffer (done only once)
        npt=(ix2-ix1+1)*(iy2-iy1+1)
        write(nulout,*) 'allocating, cropped fieldsize(cropped)=',npt
        nx=npt*nstepsel*nfldsel
        write(nulout,*) '            nbstep=',nstepsel
        write(nulout,*) '            nbfields=',nfldsel
        write(nulout,*) '            data vector length=',nx
        write(nulout,*) '            number of members=',nmb
        allocate(zfld(npt),zdata(nmb,nx))
        if(nx<1) call abor1('internal error, nonpositive nx.')
        if(nfldsel<1) call abor1('internal error, nonpositive nfldsel.')

        ! Setup RH->Q conversion
        if(lconvrh)then
          write(nulout,*) 'allocating T array for RH conversion, size=',nmb*nfldsel*npt
          allocate(ztemp(nmb,nfldsel,npt),ltempok(nmb,nfldsel))
        endif
      endif

      ! Identify member index from gribfield header
      if(igrib==1) call grib_get(igribin,'perturbationNumber',imb)
      if((imb<0).or.(imb>nmb))then
        write(nulout,*) '  unexpected member index in grib:member=',imb,' index in gribfile=',igrib
        if(lcheckmb) call abor1('error - member index in gribheader is out of expected range (1,NBRMB).')
      endif
      if(igrib==1) write(nulout,*) '  grib:member=',imb
      
      ! Identify gribfield
      call grib_get(igribin,'editionNumber',iedition)
      !if (.not.(iedition==1)) call abor1('error only grib edition 1 is supported.') ==> now in grib2
      call grib_get(igribin,'parameterNumber',ipar)
      call grib_get(igribin,'parameterCategory',icat)
      call grib_get(igribin,'typeOfFirstFixedSurface',ilevtype)
      call grib_get(igribin,'level',ilev)
      call grib_get(igribin,'endStep',istep)

      ! Locate step in istepsel list
      idxstep=-1
      do jj=1,nstepsel
        if(istep==istepsel(jj)) idxstep=jj
      enddo
      if(idxstep==-1)then
        iwarn=iwarn+1
        if(iwarn<50) write(nulout,*) 'WARNING unexpected gribfield step=',istep, &
                                     ' not in istepsel=',istepsel(1:nstepsel)
        if(iwarn==50) write(nulout,*) 'WARNING ...etc...'
        cycle gribloop
      endif

      ! Read this field if it is in cfldsel
      write(cgribid,'(i3.3,''.'',i3.3,''.'',i3.3,''.'',i3.3)') ipar,ilev,ilevtype,icat
      if(imb==1) write(nulout,*) igrib,'mb1: checking gribid=',trim(cgribid)
      idxfld=-1
      do jj=1,nfldsel
        if(trim(cgribid)==trim(cfldsel(jj))) idxfld=jj
      enddo
      idx=(idxstep-1)*nfldsel+idxfld    ! map (step,field) index to datavector index
 
      ! Read a T field for RH->Q conversion if RH is requested at same level
      idxt=-1
      if(lconvrh)then
        if(igrib==1)then           ! Initialization at beginning of each new file
          ltempok(:,:)=.false.
          istepfile=istep
        else
          if(istep/=istepfile) call abor1('error - multistep gribfiles are not compatible with RH->Q conversion')
        endif

        ! Activate loading of T field if there is a matching RH request
        if(ipar==0)then
          write(cgribid,'(i3.3,''.'',i3.3,''.'',i3.3,''.'',i3.3)') 1,ilev,ilevtype,icat
          do jj=1,nfldsel
            if(trim(cgribid)==trim(cfldsel(jj))) idxt=jj
          enddo
        endif
      endif

      ! Load & crop requested gribfields
      if((imb>=1).and.(imb<=nmb).and.((idxfld>0).or.(idxt>0)))then
        call grib_get(igribin,'values', zfldg )
        zxyg(1:nxg,1:nyg) = reshape( zfldg(:), (/nxg,nyg/) )                ! full 2D field
        zfld(1:npt )      = reshape( zxyg( ix1:ix2 , iy1:iy2 ), (/npt/) )   ! 1D vector of cropped field values

        if(idxfld>0)then
          if((imb<=3).or.(imb==nmb)) write(nulout,*) igrib,'  loading field: step,mb,ID,IndexInVector', &
                                istep,imb,'   ',trim(cgribid),idx,'/',nstepsel*nfldsel
          zdata(imb,(idx-1)*npt+1:idx*npt)=zfld(1:npt)
          lreadok(imb,idxfld,idxstep)=.true.
          if(lconvrh.and.(ipar==1)) lisrh(imb,idxfld,idxstep)=.true.  
        endif

        if(idxt>0)then
          if((imb<=3).or.(imb==nmb)) write(nulout,*) igrib,'  loading T field t convert RH->Q ',&
                 'step,mb,ID,idx',istep,imb,'   ',trim(cgribid),idxt
          ztemp(imb,idxt,:)=zfld(1:npt)       ! storage of T field for RH->Q conversion
          ltempok(imb,idxt)=.true.
        endif

      else
        if(imb==-1) write(nulout,*) igrib,' skipping field from unselected member'
        if(imb==0) write(nulout,*) igrib,' skipping control member field'
      endif

      igrib=igrib+1
    enddo gribloop
    call grib_close_file(ifgrib)
    write(nulout,*) 'closing gribfile after scanning ',igrib-1,' fields'

    if(lconvrh)then
      write(nulout,*) '-- humidity conversion RH->Q --'
      do jmb=1,nmb
        do jj=1,nfldsel
          idx=(idxstep-1)*nfldsel+jj        ! index in datavector
          if(lisrh(jmb,jj,idxstep))then
            if(ltempok(jmb,jj))then
              read( cfldsel(jj)(5:7),*) zpres
              write(nulout,*) 'convert (RH,T)->Q  step,mb,p=',istep,jmb,zpres,' fldsel=',trim(cfldsel(jj))
              zfld(:)=zdata(jmb,(idx-1)*npt+1:idx*npt)
              call convrh2q( zfld(:), ztemp(jmb,jj,:), zpres*100., npt )
              zdata(jmb,(idx-1)*npt+1:idx*npt)=zfld(:)
              ltempok(jmb,jj)=.false.
              lisrh(jmb,jj,idxstep)=.false.
            else
              write(nulout,*) 'failing to convert (RH,T)->Q for step,mb,field=',istep,jmb,trim(cfldsel(jj))
              call abor1('error - RH->Q conversion failed because T field was not found.')
            endif
          endif
        enddo
      enddo
    endif

  enddo fileloop

  write(nulout,*) 'Checking for missing fields...'
  lok=.true.
  do jstep=1,nstepsel
    do jmb=1,nmb
      do jj=1,nfldsel
        if(.not.lreadok(jmb,jj,jstep))then
          lok=.false.
          write(nulout,*) 'ERROR missing gribfield: step,mb,gribkey=',istepsel(jstep),jmb,trim(cfldsel(jj))
        endif
        if(lconvrh.and.lisrh(jmb,jj,jstep))then
          lok=.false.
          write(nulout,*) 'ERROR RH not converted to Q: step,mb,gribkey=',istepsel(jstep),jmb,trim(cfldsel(jj))
        endif
      enddo
    enddo
  enddo
  if(lok)then
    write(nulout,*) '  ...checked ok'
  else
    call abor1('error, some requested clustering fields are missing.')
  endif

  write(nulout,*) '-------------------------------------------------'
  write(nulout,*) '----- CLUSTERING : data matrix normalization-----'
  write(nulout,*) '-------------------------------------------------'

  select case(trim(cnorm))
    case('bypoint')
      do jx=1,nx
        call calcnorm(zdata(:,jx),nmb,zavg,zstd)            ! Calc mean & std.dev at point jx
        if(zstd>10.*tiny(zstd))then
          do jmb=1,nmb
            zdata(jmb,jx) = ( zdata(jmb,jx) - zavg ) / zstd
          enddo
        else
          zdata(:,jx)=0.
        endif
      enddo
    case('byfield')
      write(nulout,*) 'step     fieldname             average         stdev'
      do jstep=1,nstepsel
        do jf=1,nfldsel
          idx=( (jstep-1)*nfldsel+jf-1 )*npt
          zmeanavg=0.
          zmeanstd=0.
          do jx= idx+1, idx+npt
            call calcnorm(zdata(:,jx),nmb,zavg,zstd)            ! Calc mean & std.dev at point jx
            zmeanavg=zmeanavg+zavg
            zmeanstd=zmeanstd+zstd
          enddo
          zmeanavg=zmeanavg/real(npt)                    ! calc average mean & stdev of this field
          zmeanstd=zmeanstd/real(npt)
          write(nulout,'(i5,a20,2g15.5)') istepsel(jstep),trim(cfldsel(jf)),zmeanavg,zmeanstd
          if(zstd>10.*tiny(zstd))then
            do jx= idx+1, idx+npt
              do jmb=1,nmb                                       ! Normalize
                zdata(jmb,jx) = ( zdata(jmb,jx) - zmeanavg ) / zmeanstd
              enddo
            enddo
          else
            write(nulout,*) 'WARNING - field has null standard deviation.'
            zdata(:, idx+1:idx+npt ) = 0.
          endif
        enddo
      enddo
    case default 
      call abor1('error, unsupported normalization option='//trim(cnorm))
  end select


  write(nulout,*) '-------------------------------------------------'
  write(nulout,*) '----- CLUSTERING : compute similarity matrix ----'
  write(nulout,*) '-------------------------------------------------'

  allocate(zitemdist(nmb,nmb),zsimimat(nmb,nmb))
  zsimimat(:,:)=0.
  do j1=1,nmb
    do j2=1,j1-1
      zsimimat(j1,j2) = distvec( zdata(j1,:) , zdata(j2,:) , nx)   ! distance function
      zsimimat(j2,j1) = zsimimat(j1,j2)
    enddo
  enddo
  zitemdist(:,:)=zsimimat(:,:)           ! save original distmatrix

  write(nulout,*) 'similarity matrix: (top left 15x15)'
  do jmb=1,min(nmb,15)
    write(nulout,fmt='(i3,'':'',15g11.4)') jmb,(zsimimat(jmb,jj),jj=1,min(nmb,15))
  enddo


  write(nulout,*) '-------------------------------------------------'
  write(nulout,*) '----- CLUSTERING : Agglomerative Clustering  ----'
  write(nulout,*) '-------------------------------------------------'

  allocate(iclu1(nmb),iclu2(nmb),ipopclu(nmb),ipopnew(nmb),imapclu(nmb))
  allocate(zsiminew(nmb,nmb))

  ! initialize algorithm
  ipopclu(:)=1               ! all clusters have 1 member
  do jmb=1,nmb
    imapclu(jmb)=jmb          ! all members belong to their own cluster
  enddo

  inbclu=nmb
  iter=1
  do while(inbclu>nclu)
    write(nulout,*) ''
    write(nulout,*) '------Clustering iteration no.',iter,'  nb of clusters=',inbclu,'------'
    write(nulout,*) 'Mapping of items to clusters:'
    write(nulout,fmt='(50i3)') (imapclu(jmb),jmb=1,nmb)

    ! Locate closest clusters
    inditem = minloc( zsimimat(1:inbclu,1:inbclu) , mask=zsimimat(1:inbclu,1:inbclu)>0. )
    i1=inditem(1)
    i2=inditem(2)
    if(i2<i1)then
      i1=inditem(2)
      i2=inditem(1)
    endif
    write(nulout,*) 'Grouping clusters ',i1,' and ',i2,'   dist=',zsimimat(i1,i2)

    ! Update mapping array: delete cluster i2, decrement clusters labels>i2
    do jj=1,nmb
      if(imapclu(jj)==i2) imapclu(jj)=i1
      if(imapclu(jj)>i2)  imapclu(jj)=imapclu(jj)-1
    enddo 
    write(nulout,*) 'Mapping of items to clusters:'
    write(nulout,fmt='(50i3)') (imapclu(jmb),jmb=1,nmb)

    ! Update similarity matrix
    lbrute=.false.
    if(lbrute)then             ! brute-force update: recount clusters & recompute whole similarity matrix
      write(nulout,*) ' *** brute-force update of similarity and population matrices:'
      inbclu=0
      do jmb=1,nmb
        if(imapclu(jmb)>inbclu) inbclu=imapclu(jmb) 
      enddo
      write(nulout,*) 'new nb of clusters=',inbclu

      do jclu=1,nclu            ! Recount populations
        icnt=0
        do jmb=1,nmb
          if(imapclu(jmb)==jclu) icnt=icnt+1
        enddo
        ipopclu(jclu)=icnt
      enddo

      write(nulout,*) 'Updating similarity matrix...'
      zsimimat(:,:)=0.
      do j1=1,inbclu 
        do j2=1,inbclu
          n1=0
          n2=0
          if(j1/=j2) then

            do jj=1,nmb                  ! make lists of cluster items for distclust
              if(imapclu(jj)==j1) then
                n1=n1+1
                iclu1(n1)=jj
              elseif(imapclu(jj)==j2) then
                n2=n2+1
                iclu2(n2)=jj
              endif
            enddo

            zsimimat(j1,j2) = distclust(iclu1,iclu2,n1,n2)
          endif
        enddo
      enddo

    else                  ! Lance-Williams update: recompute only modified distances
      write(nulout,*) ' *** Lance-Williams update of similarity & populations: algo=',trim(calgoclu)
      ipopnew(:)=ipopclu(:)
      ipopnew(i1)=ipopclu(i1)+ipopclu(i2)

      ! update distances to merged cluster i1
      zsiminew(:,:)=zsimimat(:,:)    ! preload with previous distances & pops
      do jk=1,inbclu
        ni=ipopclu(i1)
        nj=ipopclu(i2)
        nk=ipopclu(jk)
        zd=0.
        select case(trim(calgoclu))

          case('complete')                         ! complete-linkage distance = max of intercluster distances
            zd=max(zsimimat(i1,jk),zsimimat(i2,jk))

          case('single')                         ! single-linkage distance = min of intercluster distances
            zd=min(zsimimat(i1,jk),zsimimat(i2,jk))

          case('ward')                             ! Ward's algorithm = minimize intracluster variance increase
            if(ni+nj+nk>0) zd = ( real(ni+nk)*zsimimat(i1,jk) + real(nj+nk)*zsimimat(i2,jk) &
                                  - real(nk)*zsimimat(i1,i2) ) / real(ni+nj+nk )

          case('wardpen')                             ! Ward, penalizing big clusters
            if(ni+nj+nk>0) zd = ( real(ni+nk)*zsimimat(i1,jk) + real(nj+nk)*zsimimat(i2,jk) &
                                  - real(nk)*zsimimat(i1,i2) ) / real(ni+nj+nk )
            zd=zd*max(1., real(ni+nj)/2. )   ! penalize large clusters (beyond 2)

          case default ; call abor1('error: an unimplemented Lance-Williams algorithm was requested.')
        end select
        zsiminew(i1,jk)=zd
        zsiminew(jk,i1)=zd
      enddo
      zsiminew(i1,i1)=0.

      ! relabel clusters above i2, deleting i2 information by downward shift
      do jj=i2,inbclu-1
        ipopnew(jj)=ipopclu(jj+1)
      enddo
      do jj=1,inbclu-1
        do jk=1,inbclu-1
          ij=jj
          ik=jk
          if(jj>=i2) ij=jj+1
          if(jk>=i2) ik=jk+1
          zsiminew(jj,jk)=zsiminew(ij,ik)
        enddo
      enddo
      zsimimat(:,:)=zsiminew(:,:)
      ipopclu(:)=ipopnew(:)
      inbclu=inbclu-1
    endif

    if((iter<=2).or.(inbclu<=nclu+1)) then
      write(nulout,*) 'new similarity matrix: (top left 15x15)'
      do jclu=1,min(inbclu,15)
        write(nulout,fmt='(i3,'':'',15g11.4)') jmb,(zsimimat(jclu,jj),jj=1,min(inbclu,15))
      enddo
    endif
    iter=iter+1 
  enddo


  write(nulout,*) '----------------------------------------------------------------------------'
  write(nulout,*) '----- CLUSTERING : output similarity matrix, optional datavector dump  -----'
  write(nulout,*) '----------------------------------------------------------------------------'

  write(nulout,*) 'items similarity matrix: written to file ASCII_SIMMAT'
  open(ilun,file='ASCII_SIMMAT')
  write(ilun,*) nmb,nmb
  do jj=1,nmb
    write(ilun,*) (zitemdist(jj,jmb),jmb=1,nmb)
  enddo
  close(ilun)

  if(ldatadump)then
    write(nulout,*) 'data vector dump: written to file datadump.txt'
    open(ilun,file='datadump.txt')
    write(ilun,*) nmb,nx
    write(ilun,*) (imapclu(jmb),jmb=1,nmb)
    do jmb=1,nmb
      do jx=1,nx
        write(ilun,*) zdata(jmb,jx)
      enddo
    enddo
    close(ilun)
  endif


  write(nulout,*) '--------------------------------------------------------'
  write(nulout,*) '----- CLUSTERING : pick representative members (RMs) ---'
  write(nulout,*) '--------------------------------------------------------'

  write(nulout,*) 'Computing cluster centroids'
  allocate(zcent(nclu,nx))
  zcent(:,:)=0.
  do jmb=1,nmb
    iclu=imapclu(jmb)
    do jx=1,nx
      zcent(iclu,jx) = zcent(iclu,jx) + zdata(jmb,jx)
    enddo
  enddo
  do jclu=1,nclu
    icnt=ipopclu(jclu)
    do jx=1,nx
      zcent(jclu,jx) = zcent(jclu,jx) / icnt
    enddo
  enddo

  write(nulout,*) 'Computing member distances to centroids:'
  allocate(zdin(nmb),zdout(nmb),zdratio(nmb))
  do jmb=1,nmb
    iclu=imapclu(jmb)
    zd=0.
    icnt=0.
    do jclu=1,nclu
      if(jclu/=iclu)then
        zd = zd + distvec( zdata(jmb,:) , zcent(jclu,:) , nx)
        icnt=icnt+1
      endif
    enddo
    if(icnt>0) zd=zd/real(icnt)
    zdout(jmb) = zd                                           ! average distance to other centroids
    zdin(jmb) = distvec( zdata(jmb,:) , zcent(iclu,:) , nx)   ! distance to own centroid
    zdratio(jmb) = zdin(jmb) / ( zdout(jmb) + tiny(zd) )      ! their ratio
  enddo
  
  write(nulout,*) 'idxclu  idxmb    distin   avgdistout    ratio'
  write(nulout,*) '--------------------------------------------------'
  do jclu=1,nclu
    do jmb=1,nmb
      if(imapclu(jmb)==jclu) write(nulout,'(i3,5x,i3,3x,3g13.4)') jclu,jmb,zdin(jmb),zdout(jmb),zdratio(jmb)
    enddo
  enddo
  write(nulout,*) '--------------------------------------------------'

  write(nulout,*) 'Selecting representative members, RM algorithm=',trim(calgorm)
  allocate(irep(nclu))
  do jclu=1,nclu
    ii=-1
    zd=huge(zd)
    do jmb=1,nmb
      select case(trim(calgorm))
        case('ratio')    ; zz=zdratio(jmb)
        case('centroid') ; zz=zdin(jmb)
        case default ; call abor1('error, an unimplemented RM algorithm was requested.')
      end select

      if( (imapclu(jmb)==jclu) .and. (zz<=zd) )then
        ii=jmb
        zd=zz
      endif
    enddo
    irep(jclu)=ii
    if(ii<0) call abor1('internal error in RM lookup')
  enddo
      
  write(nulout,*) '----------------------------------------------------------'
  write(nulout,*) '----- CLUSTERING : output final summary ------------------'
  write(nulout,*) '----------------------------------------------------------'
  allocate(ilist(nmb))
  write(nulout,*) 'Writing ASCII_CLUST output file'
  write(nulout,*) 'RM     pop     memberlist'
  open(ilun,file='ASCII_CLUST')
  do jclu=1,nclu
    icnt=0
    do jmb=1,nmb
      if(imapclu(jmb)==jclu)then
        icnt=icnt+1
        ilist(icnt)=jmb
      endif
    enddo
    if(nmb>35) call abor1('error, please increase hardcoded format limit in fortran cluster prog.')
    write(nulout,fmt='(i3,4x,i3,6x,35(i3,x))') irep(jclu),ipopclu(jclu),(ilist(jj),jj=1,icnt)
    write(ilun,fmt='(i3,x,i3,35(x,i3))') irep(jclu),ipopclu(jclu),(ilist(jj),jj=1,icnt)
  enddo
  close(ilun)

  write(nulout,*) '----------------------------------------------------------'
  write(nulout,*) '----- CLUSTERING : compute diagnostics  ------------------'
  write(nulout,*) '----------------------------------------------------------'
  call diagclu(nmb,nclu,zitemdist,irep,imapclu)

  stop

CONTAINS !----------------------------------------------------------------

  subroutine calcnorm(pz,kn,pavg,pstd)            ! Calc mean & std.dev of vector pz
    integer,intent(in) :: kn
    real,intent(in) :: pz(kn)            ! input vector
    real,intent(out) :: pavg,pstd        ! output avg,stdev
    integer jj
    real zs,zs2
    zs=0.
    zs2=0.
    do jj=1,kn                                         ! Calc mean & std.dev
      zs=zs+pz(jj)
      zs2=zs2+pz(jj)**2
    enddo
    pavg=zs/real(kn)
    pstd=sqrt(sum((pz(:)-pavg)**2)/real(kn))
    !pstd = sqrt( epsilon(pstd) + zs2 / real(kn) -  pavg**2 )   ! non-debiased stdev
    return
  end subroutine calcnorm

  ! -----------------------------------------------------

  real function distclust(icl1,icl2,n1,n2)     ! return distance between two clusters
    implicit none
    integer,intent(in):: n1,n2                      ! sizes of clusters 1 and 2
    integer,dimension(:), intent(in) :: icl1,icl2   ! list items of clusters 1 and 2
    integer j1,j2
    real zd,zdmax
    if(trim(calgoclu)=='complete')then     ! complete-linkage distance = max of intercluster distances
      zdmax=0.
      do j1=1,n1
        do j2=1,n2
          zd=zitemdist(icl1(j1),icl2(j2))
          if(zdmax<zd) zdmax=zd
        enddo
      enddo
      distclust=zdmax
    else
      call abor1('distclust function error: an unimplemented clustering algorithm was requested')
    endif
  end function distclust
  
  !----------------------------------------------------------------
  
  real function distvec(p1,p2,kn)                ! return distance between data vectors
    implicit none
    integer,intent(in) :: kn
    real,dimension(:), intent(in) :: p1,p2
    real zd
    integer jj
    zd=0.
    do jj=1,kn
      zd = zd + ( p1(jj) - p2(jj) )**2
    enddo
    distvec = sqrt(zd)
  end function distvec
  
  !----------------------------------------------------------------
  
  subroutine abor1(cdmsg)
    character(len=*) :: cdmsg
    write(0,*) 'ABORT:',cdmsg
    stop
  end subroutine abor1
  !----------------------------------------------------------------

  subroutine setupcrop(kgribin,plats,platn,plonw,plone,kx1,kx2,ky1,ky2)
    ! prepare cropping using grib header
    integer,intent(in) :: kgribin                     ! input grib handle
    real,intent(in) :: plats,platn,plonw,plone        ! requested cropping lat/lon (deg)
    integer,intent(out) :: kx1,kx2,ky1,ky2     ! cropping lat/lon indices
    integer jj,ichk,nxg,nyg
    real zlat1,zlat2,zlon1,zlon2,zdlon,zdlat,zla,zlo,zeps
    zeps=epsilon(zeps)
    write(nulout,*) 'setupcrop: compute field cropping domain'

    ! Define gribmatrix
    call grib_get(kgribin,'numberOfPointsAlongAParallel',nxg)
    call grib_get(kgribin,'numberOfPointsAlongAMeridian',nyg)
    call grib_get(kgribin,'latitudeOfFirstGridPointInDegrees',zlat1)
    call grib_get(kgribin,'longitudeOfFirstGridPointInDegrees',zlon1)
    call grib_get(kgribin,'iDirectionIncrementInDegrees',zdlon)
    call grib_get(kgribin,'jDirectionIncrementInDegrees',zdlat)

    ! Check consistency with rest of gribheader
    call grib_get(kgribin,'iScansNegatively',ichk)
    if(ichk/=0) call abor1('setupcrop: unsupported gribvalue: iScansNegatively')
    call grib_get(kgribin,'jScansPositively',ichk)
    if(ichk/=0) call abor1('setupcrop: unsupported gribvalue: jScansPositively')
    call grib_get(kgribin,'jPointsAreConsecutive',ichk)
    if(ichk/=0) call abor1('setupcrop: unsupported gribvalue: jPointsAreConsecutive')
    call grib_get(kgribin,'latitudeOfLastGridPointInDegrees',zlat2)
    call grib_get(kgribin,'longitudeOfLastGridPointInDegrees',zlon2)
    print*,'zlon1,2=',zlon1,zlon2
    zla=zlat1-zdlat*(nyg-1)
    zlo=(zlon1-360)+zdlon*(nxg-1)
    if(abs(zla-zlat2)>zeps) call abor1('setupcrop: nconsistent latitudeOfLastGridPoint')
    if(abs(zlo-zlon2)>zeps) call abor1('setupcrop: nconsistent longitudeOfLastGridPoint')

    ! Compute longitude cropping indices
    kx1=nxg ; kx2=1
    do jj=1,nxg
      zlo=(zlon1-360)+zdlon*(jj-1)
      if( (zlo>=plonw-zeps).and.(zlo<=plone+zeps) )then    ! inside crop domain
        if(jj<=kx1) kx1=jj
        if(jj>=kx2) kx2=jj
      endif
    enddo
    write(nulout,'('' setupcrop: lon: W,cropW,cropE,E='',4f15.4)') zlon1,plonw,plone,zlon2
    write(nulout,'(''            idx: W,cropW,cropE,E='',4i15)')    1,kx1,kx2,nxg
    write(nulout,*) '                            npt=',kx2-kx1+1,' out of ',nxg
    if(kx1>kx2) call abor1('setupcrop: error in longitude crop indexing.')

    ! Compute latitude cropping indices
    ky1=nyg ; ky2=1
    do jj=1,nyg
      zla=zlat1-zdlat*(jj-1)
      if( (zla>=plats-zeps).and.(zla<=platn+zeps) )then    ! inside crop domain
        if(jj<=ky1) ky1=jj
        if(jj>=ky2) ky2=jj
      endif
    enddo
    write(nulout,'('' setupcrop: lon: N,cropN,cropS,S='',4f15.4)') zlat1,platn,plats,zlat2
    write(nulout,'(''            idx: N,cropN,cropS,S='',4i15)')   1,ky1,ky2,nyg
    write(nulout,*) '                            npt=',ky2-ky1+1,' out of ',nyg
    if(ky1>ky2) call abor1('setupcrop: error in latitude crop indexing.')

    write(nulout,*) 'setupcrop: return'
    return
    end subroutine setupcrop

    !-------------------------------------------------------
    subroutine convrh2q( phum,pt,pp,kdim )           ! convert RH to Q (AERK formula)
    integer,intent(in) :: kdim
    real,intent(inout) :: phum(kdim)    ! RH(0-100) on input, Q on output
    real,intent(in) :: pt(kdim),pp      ! T(K), p(Pa)
    real zt,zes,zrh,zq
    integer jj
    real,parameter :: za1=610.94
    real,parameter :: za2=17.625
    real,parameter :: za3=243.04
    real,parameter :: rv=461.5249
    real,parameter :: ra=287.0596

    !write(nulout,*) 'convrh2q: RH min,max=',minval(phum(:)),maxval(phum(:))
    !write(nulout,*) 'convrh2q: T min,max=',minval(pt(:)),maxval(pt(:))
    !write(nulout,*) 'convrh2q: p=',pp
    do jj=1,kdim
      zt=pt(jj)-273.15
      zes=za1*exp( za2*zt/(zt+za3) )
      zrh=min( 1.,max( 0., phum(jj)/100. ) )
      zq=zes*zrh*ra/(pp*rv)
      phum(jj)=zq
    enddo
    !write(nulout,*) 'convrh2q: Q min,max=',minval(phum(:)),maxval(phum(:))
    return
    end subroutine convrh2q

    !------------------------------------------------------
    subroutine diagclu(kmb,kclu,pdist,krep,kmapclu)   !print clustering diagnostics
    integer,intent(in) :: kmb,kclu
    real,intent(in) :: pdist(kmb,kmb)   ! similarity matrix
    integer,intent(in) :: krep(kclu)     ! RM indices
    integer,intent(in) :: kmapclu(kmb)      ! membership of each cluster
    integer,parameter :: krand=10         ! number of random draws
    integer jmb,jj,jc,iclu,na,inext,in,iclubest,nopt
    real za,zb,zsil(kmb),zd,zsd,zdmin,zm,zratio,zavgratio
    

    write(nulout,*) ''
    write(nulout,*) '---diagnostic: silhouette score (1=perfect, 0=random, <0 =bad)---'
    ! defined as average over members of (b-a)/max(a,b) where a=intraclass distance, b=nextclass distance

    write(nulout,*) 'silhouette coeffs computation:'
    do jmb=1,kmb
      iclu=kmapclu(jmb)

      ! Compute average of intraclass distances
      za=0.     ! sum of intraclass distances
      na=0.     ! intraclass sample size
      do jj=1,nmb
        if ((kmapclu(jj)==iclu).and.(jj/=jmb)) then     ! other members of same class
          za=za+pdist(jmb,jj)
          na=na+1
        endif
      enddo
      if(na>0) za=za/float(na)

      ! locate next-closest class
      inext=-1
      zb=huge(zb)
      do jc=1,kclu
        if(jc/=iclu)then      ! exclude own cluster

          ! compute avg distance to cluster jc
          zsd=0.
          in=0
          do jj=1,kmb
            if (kmapclu(jj)==jc) then
              zsd=zsd+pdist(jmb,jj)
              in=in+1
            endif
          enddo
          if(in==0) call abor1('diagclu internal error: empty B-cluster')
          zd=zsd/float(in)

          ! find minimum B-cluster distance
          if(zd<zb)then
            zb=zd
            inext=jc
          endif
        endif
      enddo
      if(inext<0) call abor1('diagclu internal error: next-cluster lookup failed')
     
      zm=max(za,zb)
      if(zm<tiny(zm))then
        write(nulout,*) 'WARNING: null silhouette coeffs for member ',jmb,' ???'
        zsil(jmb)=0.
      else
        zsil(jmb)=(zb-za)/zm
      endif
      if(na==0) zsil(jmb)=0.            ! neutral score for single-element clusters
      write(nulout,'(''member,cluster,nextclu='',3(2x,i2),''   b,a,s='',2g15.3,f10.3)') jmb,iclu,inext,zb,za,zsil(jmb)
    enddo
    
    ! silhouette score
    zs=0.
    do jmb=1,kmb
      zs=zs+zsil(jmb)
    enddo
    zs=zs/float(kmb)
    write(nulout,*) 'silhouette score=',zs,'    (1=best, 0=neutral, -1=terrible)'

    ! Representative member optimality score: % of members associated to closest RM
    write(nulout,*) ''
    write(nulout,*) '--- diagnostic: RM (representative member) optimality score:---'
    nopt=0
    zavgratio=0.
    do jmb=1,kmb
      iclu=kmapclu(jmb)
      zdmin=huge(zd)
      iclubest=-1
      do jclu=1,kclu
        zd=pdist(jmb,krep(jclu))
        if(zd<zdmin)then
          zdmin=zd
          iclubest=jclu
        endif
      enddo
      if(iclubest<0) call abor1('diagclu internal error: could not find closest RM')
      zd=pdist(jmb,krep(iclu))
      zratio=(zd+tiny(zd))/(zdmin+tiny(zd))
      if(iclu==iclubest)then
        nopt=nopt+1
        write(nulout,'(''member,cluster=bestclu='',2(2x,i2))') jmb,iclu
      else
        zavgratio=zavgratio+zratio
        write(nulout,'(''member,cluster,bestclu='',3(2x,i2),''   d,dmin,ratio='',2g15.3,f10.3)') &
               jmb,iclu,iclubest,zd,zdmin,zratio
      endif
    enddo
    write(nulout,*) 'fraction of optimal RM choices=',real(nopt)/real(kmb),'   (1=best, 0=terrible)'
    if( nopt<kmb ) write(nulout,*) '       average distance loss=',zavgratio/real(kmb-nopt)

    write(nulout,*) ''
    return
    end subroutine diagclu

end program clust
