program clust

!  -  u,v,q,z are extracted from the gribfiles (_griblist) @ 500,700 and 850 hPa for time steps
!     using grib_api tools
!  -  the data matrix is built 
!  -  fields are normalised according to the mean and standard deviation for each column of the
!     data matrix
!  -  the hac is done using complete_linkage
!                                                       ONuissier and FBouttier Jul 2013
  

  use grib_api
  USE YOMLUN, ONLY : NULOUT
  implicit none
  
  ! gribfilelist definition
  integer, parameter :: jlun=67
  integer, parameter :: ilun=68
  integer, parameter :: klun=69
  integer, parameter :: mlun=70
  integer, parameter :: maxmemb=500
  character(len=300),allocatable :: cgriblist(:)              ! list of input gribfiles
  character(len=3)   :: cmb,cstep
  character(len=300) :: ASCII_POPCLUST	       ! output file for population
  ! gribapi stuff
  integer :: ifgrib,igribin,iret,npt
  integer :: iedition,iparcode,ilevcode,icentre,isubcentre,ipid,ilevtype,ilev,imemb
  real,allocatable 	:: zfld(:)                     ! field values
  real,allocatable      :: zt(:,:)                     ! field values
  real,allocatable 	:: zdata(:,:)		       ! the data matrix (nbrmb x dimvar)	
  real,allocatable 	:: zdatanorm(:,:)	       ! the normalized data matrix (nbrmb x dimvar)
  real,allocatable 	:: zmatdist(:,:)	       ! the matrix -distance (nbrmb x nbrmb)
  real,allocatable 	:: zsimimat(:,:)	       ! the similarity - matrix (nbrmb x nbrmb)
  real,allocatable	:: zmatcent(:,:)	       ! the centroids - matrix (nbrclust x dimvar) 
  integer,allocatable   :: iclusti(:)		       ! the local matrix for cluster i
  integer,allocatable	:: iclustj(:)		       ! the local matrix for cluster j
  integer		:: ncli,nclj		       ! numner of items in clusters i and j  
  
  integer :: ncount,ncountmin,ncountmax	       	       ! loop on the step of the clustering		
  integer,dimension(2)	:: inditem
  integer,allocatable	:: imapclust(:)	       	       ! the mapping array (nbrmb)	
  integer,allocatable   :: ipopclust(:)		       ! the partition array (nbrclust)

  real,allocatable	:: zdistini(:)		       ! distance inside a cluster i
  real                  :: zdistouti		       ! distance outside a cluster i
  real,allocatable	:: zratioi(:)		       ! ratio zdistini/zdistoutim
  real			:: zdistoutim		       ! mean distance outside a cluster i
  integer,allocatable	:: irmi(:)		       ! representative member from a cluster i	
  integer,dimension(1)  :: imin

  logical :: lok

  integer 		:: ii,jj,kk,ll,ingrib,jrof,it,irh
  integer 		:: dimvar	       	       ! number of columns of the data matrix 
  integer		:: nbrlevel,nbrpara,nbrtime    ! number of levels, parameters and time steps
  integer		:: nbrmb	               ! number of perturbed members
  integer :: nbrclust                                  ! number of clusters wished
  integer		:: loopclustmin,loopclust      ! loop for steps of the clustering
  real :: zes,zqsat,pespfar,zdelt,ztloc                ! real for Q computation
  real, parameter :: rv = 18.0153 
  real, parameter :: rd = 28.9644
  real, parameter :: retv =  rd/rv-1.0 
  real, parameter :: ralpw =  .6022274788e+02
  real, parameter :: rbetw =  .6822400210e+04
  real, parameter :: rgamw =  .5139266694e+01
  real, parameter :: ralpd = -.2760156808e+02
  real, parameter :: rbetd = -.5269788712e+03
  real, parameter :: rgamd = -.4576133537e+01
  real, parameter :: rtt = 273.16

interface
  real function mean(field1din,npts)
  implicit none
  real,dimension(:),  intent(in) 	:: field1din
  integer, intent(in) 			:: npts 	! Number of elements of the 1-d array

  end function mean

  real function std1d(field1din,npts)
  implicit none
  real,dimension(:),  intent(in) 	:: field1din(:)
  integer, intent(in) 			:: npts	        ! Number of elements of the 1d- array 
  real					:: mean

  end function std1d

  real function disteuclid(ZA,ZB,npts)
  implicit none
  real,dimension(:), intent(in)		:: ZA(:) 	! The two vectors
  real,dimension(:), intent(in)		:: ZB(:)	! The two vectors
  integer, intent(in)			:: npts		! Number of components

  end function disteuclid

  real function distclust(icli,iclj,ncli,nclj,zmatdist) ! method = "complete-linkage" 
  implicit none
  integer,dimension(:), intent(in)      :: icli	        ! The cluster i vector
  integer,dimension(:), intent(in)	:: iclj		! The cluster j vector
  integer, intent(in)			:: ncli		! The Ni items of cluster i
  integer, intent(in)			:: nclj		! The Nj items of cluster j
  real,dimension(:,:), intent(in)	:: zmatdist	! The distance matrix

  end function distclust


end interface


  WRITE(NULOUT,*) 'WELCOME to hclust fortran program -----'

  ! ---- setup for clustering ----

  !-------------- Read namelists ---------------------------------

  NAMELIST/NAMCLUST/NBRLEVEL,NBRPARA,NBRTIME,NBRMB,NBRCLUST

  OPEN(4,FILE='nampert')
  REWIND(4)
  READ(4,NAMCLUST)
  CLOSE(4)

  WRITE(NULOUT,'('' [CLUST] /NAMCLUST/ ----------------'')')
  WRITE(NULOUT,'('' [CLUST] /NAMCLUST/ NBRLEVEL  = '',I3)') NBRLEVEL
  WRITE(NULOUT,'('' [CLUST] /NAMCLUST/ NBRPARA  = '',I3)') NBRPARA
  WRITE(NULOUT,'('' [CLUST] /NAMCLUST/ NBRTIME  = '',I3)') NBRTIME
  WRITE(NULOUT,'('' [CLUST] /NAMCLUST/ NBRMB  = '',I3)') NBRMB
  WRITE(NULOUT,'('' [CLUST] /NAMCLUST/ NBRCLUST  = '',I3)') NBRCLUST
  
  if(nbrclust.ge.nbrmb) call abor1('error - you requesting too many clusters, please decrease nbrclust parameter.')
  if(nbrclust<2) call abor1('error - sorry you must request at least 2 clusters, please increase nbrclust parameter.')	

  if(.not.allocated(zmatdist)) allocate(zmatdist(nbrmb,nbrmb))

  ! ---------- setup gribfile list ------------------------
  allocate(cgriblist(maxmemb))


  ! ----- setup gribfile list ----
  open(jlun,file="_griblist")
  ii=0
  do
    ii=ii+1
    if(ii>maxmemb) call abor1('error - too many gribfilenames, please increase maxmemb parameter.')
    read(jlun,fmt='(a)',end=999,err=998) cgriblist(ii)
  enddo
  close(jlun)
  998 call abor1('error when reading file _griblist')
  999 continue
  ingrib=ii-1
  print*,' number of filenames :',ingrib
  if(ingrib==0) call abor1('error - no filenames specified')
  do jj=1,ingrib
    print*,'      ',trim(cgriblist(jj))
  enddo
  print*,''


  ! ---- load fields -----
  ll=1 		! initialize the reading of block of fields

  do jj=1,ingrib
       WRITE(NULOUT,*) '   ---------------- loading gribfile ',trim(cgriblist(jj)),' ----------------'
       call grib_open_file(ifgrib,trim(cgriblist(jj)),'r')
       if (ll>nbrpara*nbrlevel*nbrtime)then ! assess the reading of the ith member is finished
         ll=1
       endif
      it=0
      irh=0
      ! scan this file
      gribloop : do
        call grib_new_from_file(ifgrib,igribin,iret)
        if (iret==GRIB_END_OF_FILE) exit gribloop
        call grib_get_size(igribin,'values',npt)
        if(.not.allocated(zfld)) allocate(zfld(npt))
        dimvar=npt*nbrlevel*nbrpara*nbrtime
        if(.not.allocated(zdata)) allocate(zdata(nbrmb,dimvar))
        if(.not.allocated(zt)) allocate(zt(npt,nbrlevel))
        if(.not.allocated(zdatanorm)) allocate(zdatanorm(nbrmb,dimvar))	      

        call grib_get(igribin,'centre',icentre)
        call grib_get(igribin,'subCentre',isubcentre)
        call grib_get(igribin,'generatingProcessIdentifier',ipid)
        imemb=-1
        if((icentre==85).and.((ipid==211).or.(ipid==212))) imemb=isubcentre-100
      
        call grib_get(igribin,'editionNumber',iedition)
        if(iedition==1)then    ! grib-1
          call grib_get(igribin,'indicatorOfParameter',iparcode)
          call grib_get(igribin,'levtype',ilevtype)
        else                   ! grib-2
          call grib_get(igribin,'parameterNumber',iparcode)
          call grib_get(igribin,'typeOfFirstFixedSurface',ilevtype)
        endif
        call grib_get(igribin,'level',ilev)

        ! do we need to read this field ?
        lok=.false.
        if( (iparcode==33).and.( (ilev==500).or.(ilev==700).or.(ilev==850) ).and.(ilevtype==100) ) lok=.true. ! U
        if( (iparcode==34).and.( (ilev==500).or.(ilev==700).or.(ilev==850) ).and.(ilevtype==100) ) lok=.true. ! V
        if( (iparcode==52).and.( (ilev==500).or.(ilev==700).or.(ilev==850) ).and.(ilevtype==100) ) lok=.true. ! RH
        if( (iparcode==6).and.( (ilev==500).or.(ilev==700).or.(ilev==850) ).and.(ilevtype==100)  ) lok=.true.  ! Z
        if(lok)then

          ! load field into memory
          print*,' loading field: mb,code,lev,npts=,ith block',imemb,iparcode,ilev,npt,ll
          call grib_get(igribin,'values', zfld )
	  if(iparcode==6) then 
	    zdata(imemb,((ll-1)*npt+1):(ll*npt))=zfld/10. ! (if not we've got Z*10. from grib_api, don't know why !!)
          elseif (iparcode==52) then
            irh=irh+1
            ! RH is converted to specific humidity
            zfld=zfld/100
            do jrof=1,npt
              ztloc=zt(jrof,irh)
              zdelt=max(0.0,sign(1.0,rtt-ztloc))
              zes= EXP (&
                &( RALPW+zdelt*RALPD )&
                &- ( RBETW+zdelt*RBETD ) / ztloc &
                &- ( RGAMW+zdelt*RGAMD ) * LOG(ztloc) ) ! unite : Pa
              pespfar=zes/(ilev*100)
              zqsat=pespfar/( 1.0+retv*MAX(0.0,(1.0-pespfar)) )  
              zdata(imemb,(ll-1)*npt+jrof)=zfld(jrof)*zqsat/(1+retv*zqsat*(1-zfld(jrof)))
            enddo
	  else
	    zdata(imemb,((ll-1)*npt+1):(ll*npt))=zfld
          endif
	  ll=ll+1
        endif
 
        if( (iparcode==11).and.( (ilev==500).or.(ilev==700).or.(ilev==850) ).and.(ilevtype==100) ) then
          ! T is not saved for the clustering, but it is necessary to convert RH to Q
          it=it+1
          print*,'Loading temperature field'
          call grib_get(igribin,'values', zfld )
          zt(1:npt,it)=zfld
        endif

      enddo gribloop

      call grib_close_file(ifgrib)

  enddo  ! memb

  WRITE(NULOUT,*),'END of the reading :  --------------------------------------------------------' 

  deallocate(cgriblist)
  deallocate(zt)

  WRITE(NULOUT,*) '   ###########################################################################'
  WRITE(NULOUT,*) '   ###### Normalization of the ',dimvar,'x',nbrmb,' DATA matrix #######'
  WRITE(NULOUT,*) '   ###########################################################################' 


  do ii=1,dimvar
    do jj=1,nbrmb
      ! departure from mean is calculated, then divided by the standard deviation 
      zdatanorm(jj,ii)=(zdata(jj,ii)-mean(zdata(:,ii),nbrmb))/std1d(zdata(:,ii),nbrmb)
    enddo
  enddo

  WRITE(NULOUT,*) 'END of normalization of the DATA matrix :  ----------------------------------'

  WRITE(NULOUT,*) '   ###########################################################################'
  WRITE(NULOUT,*) '   ################# Calculating the distance - matrix #######################'
  WRITE(NULOUT,*) '   ###########################################################################' 

  do ii=1,nbrmb
    do jj=1,nbrmb
      zmatdist(ii,jj)=disteuclid(zdatanorm(ii,:),zdatanorm(jj,:),dimvar) 
    enddo
  enddo

  WRITE(NULOUT,*) 'DISTANCE MATRIX=',zmatdist
  WRITE(NULOUT,*) 'END of calculation of the matrix - distance :  --------------------------------'


  WRITE(NULOUT,*) '   ###########################################################################'
  WRITE(NULOUT,*) '   ################# Starting the hierarchical clustering  ###################'
  WRITE(NULOUT,*) '   ###########################################################################' 


  loopclust=nbrmb		! We start with nbrmb clusters
  loopclustmin=nbrclust 	! We stop when there are still the number of desired clusters
  ncount=1

  do while(loopclust.gt.loopclustmin)
    if (ncount==1) then
      WRITE(NULOUT,*) '-------- We are at the :',ncount,'st step of the hclust --------'
      ! Assigning each item to its own cluster, so that if you have nbrmb items, you first have nbrmb clusters
      if(.not.allocated(imapclust)) allocate(imapclust(nbrmb))
      if(.not.allocated(zsimimat)) allocate(zsimimat(nbrmb,nbrmb))
      zsimimat(:,:)=zmatdist(:,:)  ! At 1st step similarity - matrix == distance - matrix
      do ii=1,nbrmb
	imapclust(ii)=ii
      enddo
       WRITE(NULOUT,*) 'There are still ',loopclust,' clusters !'

       WRITE(NULOUT,*) 'Mapping of the items by clusters : ',imapclust(:)
       WRITE(NULOUT,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
       WRITE(NULOUT,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
       WRITE(NULOUT,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++'

       ncount=ncount+1

    endif
    ! Update of mapping and loopclust

    if(ncount==2) WRITE(NULOUT,*) '-------- We are at the :',ncount,'nd step of the hclust --------'
    if(ncount==3) WRITE(NULOUT,*) '-------- We are at the :',ncount,'rd step of the hclust --------'
    if(ncount>=4) WRITE(NULOUT,*) '-------- We are at the :',ncount,'th step of the hclust --------'	    

    inditem=minloc(zsimimat(:,:),mask=zsimimat(:,:)>0.)

    deallocate(zsimimat)  ! the similarity - matrix is deallocated then reallocated further reducing dimension by one at each step

    WRITE(NULOUT,*) 'Item ',inditem(1),'and',inditem(2),' are grouped'
    ! Update of the mapping item array (for a couple of grouped clusters such as j>i --> j=i and for clusters k>j --> k=k-1)
    do kk=1,nbrmb
      if(imapclust(kk)==max(inditem(1),inditem(2))) imapclust(kk)=min(inditem(1),inditem(2)) ! mapping array updated
      if(imapclust(kk)>max(inditem(1),inditem(2))) imapclust(kk)=imapclust(kk)-1 ! mapping array updated
    enddo 

    loopclust=0
    do kk=1,nbrmb
      if(imapclust(kk)>loopclust) loopclust=imapclust(kk) 
    enddo
    WRITE(NULOUT,*) 'There are still ',loopclust,' clusters !'


    WRITE(NULOUT,*) 'Mapping of the items by clusters : ',imapclust(:)
    WRITE(NULOUT,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
    WRITE(NULOUT,*) '++++++++++++++++++++Processing next step....++++++++++++++++++++++++++++++++++'
    WRITE(NULOUT,*) '++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++'

   
    if(.not.allocated(zsimimat)) allocate(zsimimat(loopclust,loopclust))
    if(.not.allocated(iclusti)) allocate(iclusti(loopclust))
    if(.not.allocated(iclustj)) allocate(iclustj(loopclust))

    zsimimat(:,:)=0.
    do ii=1,loopclust 
      do jj=1,loopclust
 	ncli=0
	nclj=0
	if(ii/=jj) then
	  do kk=1,nbrmb
  	    if(imapclust(kk)==ii) then
	      ncli=ncli+1
	      iclusti(ncli)=kk
	    else if(imapclust(kk)==jj) then
	      nclj=nclj+1
	      iclustj(nclj)=kk
	    endif
          enddo
	  zsimimat(ii,jj)=distclust(iclusti,iclustj,ncli,nclj,zmatdist) ! similarity - matrix updated
	endif
      enddo
    enddo

    ncount=ncount+1 
  enddo


  WRITE(NULOUT,*) '   ###########################################################################'
  WRITE(NULOUT,*) '   ############ Ending successfully the hierarchical clustering  #############'
  WRITE(NULOUT,*) '   ###########################################################################' 

  WRITE(NULOUT,*) ' '
  WRITE(NULOUT,*) ' '

  WRITE(NULOUT,*) '   ###########################################################################'
  WRITE(NULOUT,*) '   #################### Retrieving items from clustering  ####################'
  WRITE(NULOUT,*) '   ###########################################################################' 

  if(.not.allocated(ipopclust)) allocate(ipopclust(nbrclust))
  do ii=1,nbrclust
    ncount=0
    do kk=1,nbrmb
      if(imapclust(kk)==ii) ncount=ncount+1
    enddo
    ipopclust(ii)=ncount
  enddo

  WRITE(NULOUT,*) 'Writing ASCII_POPCLUST output file (nbrows=nbrclust ):  -----------------------' 
  open(klun,file="ASCII_POPCLUST")

  write(klun,fmt='(I2)') ipopclust
  close(klun)


  WRITE(NULOUT,*) 'END of retrieval of items from clustering:  ---------------------------------'


  WRITE(NULOUT,*) ' '
  WRITE(NULOUT,*) ' '


  WRITE(NULOUT,*) '   ###########################################################################'
  WRITE(NULOUT,*) '   ################# Retrieving Representative Members (RMs) #################'
  WRITE(NULOUT,*) '   ###########################################################################' 
 
  WRITE(NULOUT,*) 'Looking for the centroids of each clusters:  ---------------------------------'
  ! The centroid is defined averaging all items within a cluster

  if(.not.allocated(zmatcent)) allocate(zmatcent(nbrclust,dimvar))

  do ii=1,nbrclust
    do jj=1,dimvar
      ncli=0
      do kk=1,nbrmb
        if(imapclust(kk)==ii) then
	  ncli=ncli+1
	  iclusti(ncli)=kk
	endif
      enddo
      zmatcent(ii,jj)=mean(zdatanorm(iclusti(1:ncli),jj),ncli)
    enddo
  enddo  

  deallocate(iclusti)
  if(.not.allocated(irmi)) allocate(irmi(nbrclust))

  do ii=1,nbrclust 
    if(ipopclust(ii)>1) then
      if(.not.allocated(zdistini)) allocate(zdistini(ipopclust(ii)))
      if(.not.allocated(zratioi)) allocate(zratioi(ipopclust(ii)))	  
      if(.not.allocated(iclusti)) allocate(iclusti(ipopclust(ii)))
      ncli=0	  
      do kk=1,nbrmb
        if(imapclust(kk)==ii) then
	  ncli=ncli+1 
	  iclusti(ncli)=kk
	  zdistini(ncli)=disteuclid(zmatcent(ii,:),zdatanorm(kk,:),dimvar)
          ncount=0
	  zdistouti=0.
          do jj=1,nbrclust
	    if(jj/=ii) then
	      zdistouti=zdistouti + disteuclid(zmatcent(jj,:),zdatanorm(kk,:),dimvar)
	      ncount=ncount+1
	    endif
          enddo
	  if(ncount/=0) zdistoutim=zdistouti/ncount
          zratioi(ncli)=zdistini(ncli)/zdistoutim
        endif
      enddo
      imin=minloc(zratioi(:),mask=zratioi(:)>0.)
      irmi(ii)=iclusti(imin(1))
      deallocate(zdistini)
      deallocate(zratioi)
      deallocate(iclusti)
    else
      do kk=1,nbrmb
	if(imapclust(kk)==ii) irmi(ii)=kk
      enddo
    endif
      enddo
      
     
  WRITE(NULOUT,*) 'Writing ASCII_RMCLUST output file (nbrows=nbrclust):  --' 
  open(mlun,file="ASCII_RMCLUST")

  write(mlun,fmt='(I2)') irmi
  close(mlun)


  WRITE(NULOUT,*) ' END of hclust fortran program'
  stop

end program clust
!----------------------------------------------------------------
!
real function mean(field1din,npts)
  implicit none
  real,dimension(:),  intent(in) 	:: field1din
  integer, intent(in) 			:: npts 	! Number of elements of the 1d- array

  mean = sum(field1din(1:npts)) / npts

end function mean
!----------------------------------------------------------------
real function std1d(field1din,npts)
  implicit none
  real,dimension(:),  intent(in) 	:: field1din(:)
  integer, intent(in) 			:: npts	        ! Number of elements of the 1d- array 
  real					:: mean

  mean = sum(field1din(1:npts)) / npts
  std1d = SQRT (sum((field1din(1:npts)-mean)**2) / npts)

end function std1d
!----------------------------------------------------------------
real function disteuclid(ZA,ZB,npts)
  implicit none
  real,dimension(:), intent(in)		:: ZA(:) 	! The two vectors
  real,dimension(:), intent(in)		:: ZB(:)	! The two vectors
  integer, intent(in)			:: npts		! Number of components

  disteuclid = SQRT (sum( (ZA(1:npts)-ZB(1:npts))**2 ) )

end function disteuclid
!----------------------------------------------------------------
 real function distclust(icli,iclj,ncli,nclj,zmatdist)
  implicit none
  integer,dimension(:), intent(in)      :: icli	        ! The cluster i vector
  integer,dimension(:), intent(in)	:: iclj		! The cluster j vector
  integer, intent(in)			:: ncli		! The Ni items of cluster i
  integer, intent(in)			:: nclj		! The Nj items of cluster j
  real,dimension(:,:), intent(in)	:: zmatdist	! The distance matrix
  integer				:: ii,jj
  real					:: zdistmax

  ! We coded the "complete-linkage" as the distance between two clusters i and j. The distance is
  ! assumed to be the maximum one between each items of i and j

  zdistmax=0.
  do ii=1,ncli
    do jj=1,nclj
      if(zmatdist(icli(ii),iclj(jj))>zdistmax) zdistmax=zmatdist(icli(ii),iclj(jj))
    enddo
  enddo

  distclust=zdistmax
      
end function distclust

!----------------------------------------------------------------
subroutine abor1(cdmsg)
  character(len=*) :: cdmsg
  print*,'ABORT: ',cdmsg
  stop
  return
end subroutine abor1
!----------------------------------------------------------------
