!! $Id$

!>
!! @file testreshape.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Mon Mar 19 16:27:04 2012
!! 
!! @brief Simple program to test the functions 
!! makeSameNumberOfRangeBins and makeSameNumberOfRays from
!! conrad_conv.F90.
!! 
!<

!>
!! program testreshape
!<

program testreshape
  ! Stuff from conrad libs: 
  use conrad_kinds
  use conrad_types,only:conrad_polar_meta, conrad_flags,&
       & pixel_flag_tuple,ray
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX
  use conrad,only:conrad_settings,conradReset,&
       &conradInit,conradReport,&
       &conradOpenWrite,conradWrite,conradCloseWrite,&
       &conradOpenRead,conradRead,conradCloseRead
  use conrad_print,only:printConradProduct
  use conrad_statuscodes        ! for status code constants etc

!!$  ! Stuff from the PRORAD XML reader library. 
!!$  use prorad_api!prorad_xml_read,prorad_types_mod
!!$  use prorad_processing_api,only:prorad_polarslice_to_ppi,prorad_sort_polar
!!$
  ! The prorad<->conrad converter library:
  !!use conrad_proradxml_conv,only:prorad2conrad,cpcverbosity
  use conrad_proradxml_workarounds,only:ensureWMOID,ensureEssentials,&
       &cpwverbosity

  ! Utility modules
  use datetime_conversion,only:epochSecsToDatetime,datetimeToEpochSecs

  use conrad_stats,only:conradStatistics

  use conrad_conv,only:conradReflVals2dBZ,&
       & conradVrVals2velocity,conradFlags2int,&
       & replaceKeywords,getStartEndIdx,getReplacementKeys,&
       & makeSameNumberOfRangeBins,makeSameNumberOfRays,&
       & combineMax,combineInterpolate,combineUseCenterline
  use conradfileio,only:array2matrixfile

  implicit none

  !intrinsic::iargc
  !intrinsic::getarg
  !integer(kind=4)::iargc

  character(len=255)          ::outfile  !< output filename
  !character(len=255)          ::filename !< filename

  ! Polar data structures
  ! Note: not all compilers will allow a variable to be named the
  ! same as a module, eg. "conrad"...
  type(conrad_polar_meta) ::conradP !< conrad product

  integer                     ::i              !< dummy
  !integer                     ::ii              !< dummy
  integer                     ::iret              !< return value
  !logical                     ::lstat             !< logical return status
  !integer                     ::numarg            !< num of args
  !character(len=255)          ::arg(32)           !< cmdline arg
  integer                     ::verbosity =  INFO2 !< verbositylevel 
  character(len=20)           ::myname='testreshape'
  type(conrad_settings)       ::conradSettings !< Settings for the
  !!conrad lib

  !integer::range                !< intermediate range calculation for interpolation
  !integer::ielev                !< elevation iterator
  logical::debugmode            !< debug mode flag
  integer::i1,i2
  integer::buffersize
  integer::sliceno              !< loop variable
  integer::slices = 2           !< slices to fill
  !type(conrad_flags)            ::cleanflag,flag


  !debug vars
!!$  integer(kind=kindOfInt)::a(5) = (/1,2,3,4,50/)
!!$  integer(kind=kindOfInt)::b(5) = (/10,20,30,0,0/)
!!$  integer(kind=kindOfInt)::c(5) = (/100,2,200,14,15/)

!!$  type(ray)::r1,r2,r3,r
!!$
!!$  write(*,*) (/a,b,c/)
!!$  write(*,*) "a",a
!!$  write(*,*) "b",b
!!$  write(*,*) "c",c
!!$  allocate(r1%t(5))
!!$  allocate(r2%t(5))
!!$  allocate(r3%t(5))
!!$  r1%t%pix=a
!!$  r2%t%pix=b
!!$  r3%t%pix=c
!!$  r=combineMax(r1,r2,r3)
!!$  write(*,*) "r%t(:)%pix:",r%t(:)%pix

  debugmode=.true.

  !!Transfer verbositylevel to proradxml2conrad library (note: the
  !!conrad library and friends use the verbosity found in
  !!conradSettings)
!!$  cpcverbosity=verbosity
  cpwverbosity=verbosity

  write(*,*) myname, "$Rev: 11219 $"

  ! Setup conrad
  conradSettings%verbosity    = verbosity
  conradSettings%inputformat  = "NONE"
  conradSettings%outputformat = "NONE"
  conradSettings%writeBUFRsettings%legacy_wind_encoding = CFALSE
  conradSettings%debugMode = debugmode
  call conradInit(conradSettings)

  ! Print some info
  call conradReport


  conradP%file_type                    = cmiss
  conradP%file_epoch                   = 0
  !conradP%area                         = "myfavoriteradar"
  !conradP%area                         = "bml"
  conradP%product_epoch                =&
       &datetimeToEpochSecs(&
       &2010,&
       &09,&
       &12,&
       &12,&
       &00,&
       &0)
  !conradP%product_type                 = "ppi"
  !conradP%ss_or_mos                    = "ss"

  conradP%radarinfo%sitename = "My Favorite Radar"

  conradP%radarinfo%wmoid           = 1405 !01405
  !conradP%radarinfo%radar_alt       = 102.000
  conradP%radarinfo%base_alt        = 102. - 20.
  conradP%radarinfo%antenna_height = 20.
  conradP%radarinfo%radar_lat_sphere=  59.687
  conradP%radarinfo%radar_lon_sphere=   5.090
  conradP%radarinfo%radar_lat_wgs84 =  59.854
  conradP%radarinfo%radar_lon_wgs84 =   5.090

  !call verifAlloc(conradP%polar%slices)

  if (.not.allocated(conradP%polar%slices)) then
     allocate(conradP%polar%slices(slices),stat=iret)
     if(iret /= 0) then
        write(*,*) myname, "Allocation error: ",&
             &"conradP%polar%slices(slices)",&
             &slices,iret
        stop 1
     endif
  endif


  do sliceno=1,slices
     conradP%polar%n_of_slices = slices
     conradP%polar%slices(sliceno)%datatype = "dbz"       

     conradP%polar%slices(sliceno)%n_of_bins   = &
          & 1*(slices-(sliceno-1)) +1
     conradP%polar%slices(sliceno)%n_of_rays   = 4/(sliceno)
     buffersize  = &
          & conradP%polar%slices(sliceno)%n_of_bins *&
          & conradP%polar%slices(sliceno)%n_of_rays

     conradP%polar%slices(sliceno)%flags_size  = buffersize
     conradP%polar%slices(sliceno)%buffer_size = buffersize

     conradP%polar%slices(sliceno)%anglestep      =   90000.
     conradP%polar%slices(sliceno)%rangestep      =   1000.
     conradP%polar%slices(sliceno)%elevation_angle =     0.500*sliceno
     conradP%polar%slices(sliceno)%alpha            =    0.500     
     conradP%polar%slices(sliceno)%beta            =   -32.000     
     conradP%polar%slices(sliceno)%pix_obs_min =&
          & CONRAD_OBS_N_MIN
     conradP%polar%slices(sliceno)%pix_obs_max =&
          & CONRAD_OBS_N_MAX

     conradP%polar%slices(sliceno)%radar_sensibility = rmiss
     conradP%polar%slices(sliceno)%radar_constant    = rmiss
     conradP%polar%slices(sliceno)%is_doppler_mode   = CTRUE
     conradP%polar%slices(sliceno)%mean_freq       = rmiss
     conradP%polar%slices(sliceno)%beamwidth       = 1.0
     conradP%polar%slices(sliceno)%zr_a            = rmiss
     conradP%polar%slices(sliceno)%zr_b            = rmiss
     conradP%polar%slices(sliceno)%start_epoch     =&
          &datetimeToEpochSecs(&
          &2010,&
          &09,&
          &12,&
          &12,&
          &00,&
          &1) !start one sec past
     conradP%polar%slices(sliceno)%end_epoch       =&
          &datetimeToEpochSecs(&
          &2010,&
          &09,&
          &12,&
          &12,&
          &00,&
          &11)!end eleven secs past


     !> *** Allocate data arrays

     !> Allocate pixel value array
     if (.not.allocated(conradP%polar%slices(sliceno)%buffer)) then
        allocate(conradP%polar%slices(sliceno)%buffer(buffersize),&
             &stat=iret)
        if(iret /= 0) then
           write(*,*) myname, "Allocation error: ",&
                &"conradP%polar%slices(sliceno)%buffer(&
                &buffersize)",slices,iret
           stop 1
        endif
     endif

     !> Allocate flag value array
     if (.not.allocated(conradP%polar%slices(sliceno)%flags)) then
        allocate(conradP%polar%slices(sliceno)%flags(buffersize),&
             &stat=iret)
        if(iret /= 0) then
           write(*,*) myname, "Allocation error: ",&
                &"conradP%polar%slices(sliceno)%flags&
                &(buffersize)",slices,iret
           stop 1
        endif
     endif

     if (size(conradP%polar%slices) /= slices) then
        write(*,*) myname,&
             &"conradP%polar%slices) /= slices"
        write(*,*) myname,"This was not expected."
        stop 1
     endif

     ! Fill in some data:
     !conradP%polar%slices(sliceno)%buffer(:) = 20+sliceno*10
     call fillPixVals(conradP%polar%slices(sliceno)%buffer,&
          &length=buffersize,nmin=1,nmax=conradP%polar%slices(sliceno)%buffer_size)
     !&length=buffersize,nmin=1,nmax=255)
     call fillFlag(conradP%polar%slices(sliceno)%flags&
          &,length=buffersize)

     conradP%polar%slices(sliceno)%buffer(conradP%polar%&
          &slices(sliceno)%buffer_size/2+1)=conradP%polar%&
          &slices(sliceno)%buffer(conradP%polar%slices(sliceno)%buffer_size)

     write(*,*) myname,"Flags: ",conradP%polar%slices(sliceno)%flags

  enddo!sliceno

  ! We have now got the product 'conradP'

  ! Print some stuff:
  call printConradProduct(conradP)

  call printConradProduct(conradP%polar%slices(1))
  if(verbosity>=DEBUG) then
     do i=1,conradP%polar%n_of_slices
        if(verbosity>=LOOP1) then
           write(*,*) myname, "i:",i
           write(*,*) myname, "elevation_angle,alpha,beta of slice ",i,":",&
                &conradP%polar%slices(i)%elevation_angle,&
                &conradP%polar%slices(i)%alpha,&
                &conradP%polar%slices(i)%beta
           call printConradProduct(conradP%polar%slices(i))
        endif
     enddo
  endif

  !write(*,*) myname, "WARNING: Nuking most of the volume."
  !conradP%polar%n_of_slices = 1

  ! Deal with the conrad structures
  !! Workaround for Norwegian radars, since wmoid is not in the product.
  !! @sa prorad2prorad and the "workarounds" option.
  call ensureWMOID(conradP,iret)
  if(iret /= STATUSOK) then
     write(*,*) myname, trim(getStatusMsg(iret))
     write(*,*) myname, "Failed to fetch WMOID. Aborting."
     stop 3
  endif

  call ensureEssentials(conradP,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  outfile="testreshape.dat"

  ! Check if output filename contains replacement strings:
  call replaceKeywords(outfile, conradP)

  if(verbosity>=INFO) write(*,*) myname,&
       &"Outputfile: ",trim(outfile)

  if(debugmode) call dumpConrad(conradP,outfile)

  write(*,*) myname,"1 n_of_bins: ", conradP%polar%slices(:)%n_of_bins
  write(*,*) myname,"1 n_of_rays: ", conradP%polar%slices(:)%n_of_rays


  call makeSameNumberOfRays(conrad=conradP,combinefunc=&
       &combineUseCenterline, status=iret)
  if (iret > STATUSOK) then! allow for warnings
     write(*,*) myname, trim(getStatusMsg(iret))
     stop 1
  endif

  if (debugmode .and. iret /= WARNNOCHANGESMADE)then
     call getStartEndIdx(outfile, ".",i1,i2)
     outfile=outfile(:i1-1)//"_reshaped1."//outfile(i2+1:)
     call dumpConrad(conradP, &
          & outfile)
  endif

  write(*,*) myname,"2 n_of_bins: ", conradP%polar%slices(:)%n_of_bins
  write(*,*) myname,"2 n_of_rays: ", conradP%polar%slices(:)%n_of_rays

  call makeSameNumberOfRangeBins(conradP,iret)
  if (iret > STATUSOK) then! allow for warnings
     write(*,*) myname, trim(getStatusMsg(iret))
     stop 1
  endif

  if (debugmode .and. iret /= WARNNOCHANGESMADE)then
     call getStartEndIdx(outfile, ".",i1,i2)
     outfile=outfile(:i1-1) // "_reshaped2." // outfile(i2+1:)
     call dumpConrad(conradP, &
          & outfile)
  endif


  write(*,*) myname,"3 n_of_bins: ", conradP%polar%slices(:)%n_of_bins
  write(*,*) myname,"3 n_of_rays: ", conradP%polar%slices(:)%n_of_rays


contains


  !> 
  !! dump data contents to file for debugging and/or plotting
  !<
  subroutine dumpConrad(conrad,filename)
    type(conrad_polar_meta),intent(in) ::conrad !< conrad product
    character(*)::filename                      !< file name
    integer::ielev                !< elevation iterator
    character(len=255)          ::dumpname !< filename for data dump

    do ielev=1,conrad%polar%n_of_slices
       write(*,*) myname,&
            &"dbgdbg conrad%polar%slices(ielev)%n_of_bins",&
            &conrad%polar%slices(ielev)%n_of_bins
       write(*,*) myname,&
            &"dbgdbg conrad%polar%slices(ielev)%n_of_rays",&
            &conrad%polar%slices(ielev)%n_of_rays

       dumpname=filename
       call replaceKeywords(dumpname, conrad)
       call setDumpName(dumpname,&
            &real(conrad%polar%slices(ielev)%&
            &elevation_angle,kind=4),"_conrad_dump.flag")
       write(*,*) myname,"Dump file: ", trim(dumpname)
       call array2matrixfile(&
            &array=conradflags2int(&
            &    conrad%polar%slices(ielev)%flags),&
            & fname=dumpname,&
            & rowlength=conrad%polar%slices(ielev)%n_of_bins,&
            & collength=conrad%polar%slices(ielev)%n_of_rays)

       select case(conrad%polar%slices(ielev)%datatype)
       case('dbz') 
          dumpname=filename
          call replaceKeywords(dumpname, conrad)
          call setDumpName(dumpname,&
               &real(conrad%polar%slices(ielev)%&
               &elevation_angle,kind=4),"_conrad_dump.zpix")
          write(*,*) myname,"Dump file: ", trim(dumpname)
          call array2matrixfile(&
               & array=real(conrad%polar%slices(ielev)%buffer,kind=kindOfReal),&
               & fname=dumpname,&
               & rowlength=conrad%polar%slices(ielev)%n_of_bins,&
               & collength=conrad%polar%slices(ielev)%n_of_rays)
          dumpname=filename
          call replaceKeywords(dumpname, conrad)
          call setDumpName(dumpname,&
               &real(conrad%polar%slices(ielev)%&
               &elevation_angle,kind=4),"_conrad_dump.dbz")
          write(*,*) myname,"Dump file: ", trim(dumpname)
          call array2matrixfile(conradReflVals2dBZ(&
               &  conrad%polar%slices(ielev)%buffer,&
               &  conrad%polar%slices(ielev)%flags,&
               &  conrad%polar%slices(ielev)%alpha,&
               &  conrad%polar%slices(ielev)%beta),&
               & fname=dumpname,&
               & rowlength=conrad%polar%slices(ielev)%n_of_bins,&
               & collength=conrad%polar%slices(ielev)%n_of_rays)
       case('vr')

          dumpname=filename
          call replaceKeywords(dumpname, conrad)
          call setDumpName(dumpname,&
               &real(conrad%polar%slices(ielev)%&
               &elevation_angle,kind=4),"_conrad_dump.vpix")
          write(*,*) myname,"Dump file: ", trim(dumpname)
          call array2matrixfile(&
               &array=real(conrad%polar%slices(ielev)%buffer,kind=kindOfReal),&
               & fname=dumpname,&
               & rowlength=conrad%polar%slices(ielev)%n_of_bins,&
               & collength=conrad%polar%slices(ielev)%n_of_rays)
          dumpname=filename
          call replaceKeywords(dumpname, conrad)

          call setDumpName(dumpname,&
               &real(conrad%polar%slices(ielev)%&
               &elevation_angle,kind=4),"_conrad_dump.vr")
          write(*,*) myname,"Dump file: ", trim(dumpname)
          call array2matrixfile(conradVrVals2velocity(&
               & conrad%polar%slices(ielev)%buffer,&
               & conrad%polar%slices(ielev)%flags,&
               & conrad%polar%slices(ielev)%alpha,&
               & conrad%polar%slices(ielev)%beta),&
               & fname=dumpname,&
               & rowlength=conrad%polar%slices(ielev)%n_of_bins,&
               & collength=conrad%polar%slices(ielev)%n_of_rays)
       endselect
    enddo
  end subroutine dumpConrad

  !> 
  !! Quick'n'dirty string replacement of filename
  !<
  subroutine setDumpName(filename, angle, ext)
    character(len=255),intent(inout) ::filename !< file name
    real(kind=4), intent(in)::angle             !< elev angle
    character(len=*),intent(in) ::ext           !< file extenstion

    character(len=20)::subname="setDumpName"
    character(len=255)::    temp,s
    integer::i1,i2

    !write(*,*) myname,subname,"filename: '",trim(filename),"'"
    temp=filename

    s="_%EE"//ext
    call getStartEndIdx(temp, ".",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) !// temp(i2+1:)

    write(s,'(f5.2)') angle
    ! make leading zeros (f5.2 -> 5-len_trim...):
    if (angle>=0) s = repeat('0', 5-len_trim(adjustl(s)))//trim(adjustl(s))
    call getStartEndIdx(temp, "%EE",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    if(verbosity>=DEBUG) write(*,*) myname,subname,"'",trim(temp),"'"
    filename= temp
    return
  end subroutine setDumpName

  !> 
  !! Fills flag data. Note that some conrad flags also affects the
  !! coding of pixel values (eg. is_nodata)
  !<
  subroutine fillFlag(flag,length)
    type(conrad_flags),intent(inout)::flag(:) !< flag
    integer,intent(in)              ::length  !< length

    character(LEN=16) ::subname='fillFlag'
    integer::i
    type(conrad_flags)::blankflag
    write(*,*) myname,subname,"Filling flag values..."
    flag(:) = blankflag
    do i=1,length
       !select case (mod(i+2,16))! shift flags a bit
       select case (mod(i+2,16))! shift flags a bit
       case(0) 
          flag(i)%is_drizzle     = CTRUE
       case(1) 
          flag(i)%is_rain        = CTRUE
       case(2) 
          flag(i)%is_largedrops  = CTRUE
       case(3) 
          flag(i)%is_rainhail    = CTRUE
       case(4) 
          flag(i)%is_sleet       = CTRUE
       case(5) 
          flag(i)%is_hail        = CTRUE
       case(6) 
          flag(i)%is_drysnow     = CTRUE
       case(7) 
          flag(i)%is_slush       = CTRUE
       case(8) 
          flag(i)%is_crystals    = CTRUE
       case(9) 
          flag(i)%is_blocked     = CTRUE
          flag(i)%block_percent  = 50
       case(10)
          flag(i)%is_seaclutter   = CTRUE
          flag(i)%clutter_probability= 50
       case(11)
          flag(i)%is_groundclutter= CTRUE
          flag(i)%clutter_probability= 50
       case(12)
          flag(i)%is_otherclutter= CTRUE
          flag(i)%clutter_probability= 50
       case(13)
          flag(i)%is_otherclutter= CTRUE
          flag(i)%clutter_probability= imiss
       case(14)
          flag(i)%is_otherclutter= CTRUE
          flag(i)%clutter_probability= 0
       case(15)
          flag(i)%is_nodata      = CTRUE
       endselect
       write(*,*) myname,subname,"mod=",mod(i+2,16)," flag(",i,")=", flag(i) 
    enddo
  end subroutine fillFlag

  !> 
  !! Fills pixel values. Note that some conrad flags also affects the
  !! coding of pixel values (eg. is_nodata)
  !<
  subroutine fillPixVals(buffer,length,nmin,nmax)
    integer(kind=kindOfInt),intent(inout)::buffer(:) !< buffer
    integer,intent(in)                   ::length    !< length
    integer,intent(in)                   ::nmin      !< min pixelvalue
    integer,intent(in)                   ::nmax      !< max pixelvalue

    integer::i
    character(LEN=16) ::subname='fillPixVals'

    write(*,*) myname,subname,"Filling pixel values... nmin=",nmin,&
         &"nmax=",nmax
    if(nmin < 0 .or. nmax > 255) stop 1
    !if(nmin < 0 .or. nmax > 255) then
    !   buffer(:)=1.
    !   return
    !endif

    do i=1,length
       !buffer(i) = 255 - mod(i,255)
       buffer(i) = nmax - mod(i-1,nmax-nmin+1)
       write(*,*) myname,subname,"buffer(",i,")=", buffer(i) 
    enddo
  end subroutine fillPixVals

end program testreshape
