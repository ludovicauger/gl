program aemetconrad 
#ifdef AEMET
  !> conrad modules 

  use conrad_kinds, only: kindOfInt,kindOfReal 
  use parkind, only: JPRB

  use conrad_constants
  use conrad_statuscodes

  use conrad_types, only: conrad_polar_meta
  use conrad, only: conrad_settings, conradInit, conradReport, conradOpenWrite, &
                 &  conradWrite, conradCloseWrite
 
  use datetime_conversion, only: datetimeToEpochSecs
  !mg not needed here, only for conrad internal use:
  !use conrad_mfbufr_conv, only: mFFlagVal2CONRADFlagVal
  use conrad_stats,only:conradStatistics

implicit none

integer, parameter :: ncols=240, nrows=450, npars=27
integer :: iret, ielev, allocsize, ir, ic, ii 
character(len=255) :: infile, statsfile, outfile 
real*4, dimension(ncols,nrows) :: dbzdata, vrdata, wdata 
real*4, dimension(npars) :: metadata

real(KIND=JPRB),allocatable   :: work(:) ! work array
integer(kind=kindOfInt)  :: nSlices

  !> conrad related definitions 

  type(conrad_settings)       ::conradSettings
  type(conrad_polar_meta)     ::conradZ, conradVr

infile = "aemetbufrfile" 
outfile = "mfbufrfile"

iret=0
call aemetopera(infile, metadata, dbzdata, vrdata, wdata, iret)
if ( iret /= 0 ) then
write(*,*) 'Error in aemetopera !!!'
stop
endif

        if ( metadata(19) /= nrows .or. metadata(20) /= ncols ) then
        write(*,*) 'wrong scan dimensions'
        stop
        endif
    !
    !> ***  Initialize conrad 
    !

	conradSettings%inputformat  = "AEMETBUFR"	
        conradSettings%outputformat = "MFBUFR" 
        conradSettings%verbosity    =  INFO2 

        conradSettings%readBUFRsettings%originatingCenter = 255
        conradSettings%readBUFRsettings%originatingSubCenter = 255
        conradSettings%readBUFRsettings%jwork = npars + ncols*nrows
        conradSettings%readBUFRsettings%n_of_adv_vecs = 0 
!
! with this we get rid of adv vectors section
!
        conradSettings%writeBUFRsettings%n_of_adv_vecs = 0

	! Initialize the conrad module
        call conradInit(conradSettings)

	! Print some info
        call conradReport

    !
    !> *** Populate conrad structures
    !

    !
    !> top level
    !

    conradZ%file_type    = cmiss 

    conradZ%file_epoch   = datetimeToEpochSecs(&
         &nint(metadata(3),kind=KindOfInt),&       ! YEAR
         &nint(metadata(4),kind=KindOfInt),&       ! MONTH
         &nint(metadata(5),kind=KindOfInt),&       ! DAY
         &nint(metadata(6),kind=KindOfInt),&       ! HOUR
         &nint(metadata(7),kind=KindOfInt),&       ! MINUTE
         &real(0.0,kind=KindOfReal)&               ! SECOND
         &)

    conradZ%product_epoch = conradZ%file_epoch ! As set above

    !
    !> radarinfo level 
    !

    conradZ%radarinfo%wmoid            = floor(metadata(1))*1000&! WMO BLOCK NUMBER
         &+floor(metadata(2))    ! WMO STATION NUMBER
    conradZ%radarinfo%radar_lat_sphere = real(metadata(8),kind=KindOfReal) ! LATITUDE
    !  (HIGH ACCURACY)
    conradZ%radarinfo%radar_lon_sphere = real(metadata(9),kind=KindOfReal) ! LONGITUDE
    !  (HIGH ACCURACY)
    conradZ%radarinfo%base_alt = real(metadata(10),kind=KindOfReal) ! HEIGHT OR ALTITUDE
!    conradZ%radarinfo%antenna_height = rmiss ! ANTENNA HEIGHT ABOVE TOWER BASE
    conradZ%radarinfo%antenna_height = 0.
    conradZ%radarinfo%sitename = cmiss
    conradZ%radarinfo%radar_system = 'RVP8'
    conradZ%radarinfo%radar_software = cmiss 

    !
    !> elevations (just one)
    !

    nSlices=1
    conradZ%polar%n_of_slices = nSlices

    iret=0
    if (.not.allocated(conradZ%polar%slices)) allocate(conradZ%polar%slices(nSlices),stat=iret) 

    if(iret /= 0) then
    if(conradSettings%verbosity>=ERROR)write(*,*) "Allocation Error (1)"
    stop
    endif

    conradZ%polar%scan_start_epoch = conradZ%file_epoch
    conradZ%polar%scan_end_epoch = conradZ%file_epoch 

        do ielev=1,nSlices

        allocsize=ncols*nrows

        iret=0
        if (.not.allocated(conradZ%polar%slices(ielev)%buffer)) &
        &  allocate(conradZ%polar%slices(ielev)%buffer(allocsize),stat=iret) 
    
        if(iret /= 0) then
        if(conradSettings%verbosity>=ERROR)write(*,*) "Allocation Error (2)" 
        stop 
        endif

        conradZ%polar%slices(ielev)%buffer_size    = allocsize

        iret=0
        if (.not.allocated(conradZ%polar%slices(ielev)%flags)) & 
        &  allocate(conradZ%polar%slices(ielev)%flags(allocsize),stat=iret)

        if(iret /= 0) then
        if(conradSettings%verbosity>=ERROR)write(*,*) "Allocation Error (3)"
        stop 
        endif

        conradZ%polar%slices(ielev)%flags_size     = allocsize

        iret=0
        if (.not.allocated(work)) allocate(work(allocsize),stat=iret) 

        if(iret /= 0) then
        if(conradSettings%verbosity>=ERROR)write(*,*) "Allocation Error (4)"
        stop
        endif

        conradZ%polar%slices(ielev)%datatype = 'dbz'
        conradZ%polar%slices(ielev)%elevation_angle = real(metadata(21),kind=KindOfReal)
        conradZ%polar%slices(ielev)%start_epoch = conradZ%file_epoch
        conradZ%polar%slices(ielev)%end_epoch = conradZ%file_epoch
        conradZ%polar%slices(ielev)%alpha = real(metadata(23),kind=KindOfReal)  ! alpha is increment 
        conradZ%polar%slices(ielev)%beta  = real(metadata(22),kind=KindOfReal)  ! beta is offset 
        conradZ%polar%slices(ielev)%radar_sensibility = rmiss
        conradZ%polar%slices(ielev)%radar_constant = rmiss
        conradZ%polar%slices(ielev)%azimuth_speed  = rmiss

        ! So far only Doppler scans

        conradZ%polar%slices(ielev)%is_doppler_mode = CTRUE

        conradZ%polar%slices(ielev)%mean_freq = real(metadata(12),kind=KindOfReal) 
        conradZ%polar%slices(ielev)%beamwidth = rmiss 
        conradZ%polar%slices(ielev)%zr_a = rmiss
        conradZ%polar%slices(ielev)%zr_b = rmiss
        conradZ%polar%slices(ielev)%stoprange = rmiss  ! bin offset ? it is in metadata(17)
        conradZ%polar%slices(ielev)%n_of_bins = int(ncols,kind=KindOfInt)
        conradZ%polar%slices(ielev)%n_of_rays = int(nrows,kind=KindOfInt)
        conradZ%polar%slices(ielev)%rangestep = real(metadata(15),kind=KindOfReal)  
        conradZ%polar%slices(ielev)%anglestep = real(metadata(16),kind=KindOfReal) 

        !mg: startangle is not implemented. First ray is assumed to
        !mg: point north
        !mg: startrange is not implemented
        !conradZ%polar%slices(ielev)%startangle = real(metadata(18),kind=KindOfReal)
        !conradZ%polar%slices(ielev)%startrange = real(metadata(17),kind=KindOfReal)

        ! not used equipment type metadata(11)
        ! not used PRF metadata(13)
        ! not used n pulses/ray metadata(14)

        ! datadbz is already is already [0...255] although the range in dBZ is not
        ! in general [0,80]. This is provisional until further clarification.
        !
        ! mFReflVals2CONRADReflVals at the moment is doing ... what? 

        ! no QC info by default

        work=-1

        do ic=1,ncols
        do ir=1,nrows
        ii=ic+(ir-1)*ncols 
        conradZ%polar%slices(ielev)%buffer(ii) = int(dbzdata(ic,ir),kind=KindOfInt)

        ! no data flag 

        if ( int(dbzdata(ic,ir),kind=KindOfInt) == 0 ) work(ii)=0 
        enddo
        enddo        

        !mg: flags needs to be set explicitly
        !mg: The function 'mFFlagVal2CONRADFlagVal' is for internal
        !mg: use in conrad (only made public for debugging purposes)
        !mg: acronym for Meteo-France Flag Value 2 Conrad Flag Value

        !conradZ%polar%slices(ielev)%flags = mFFlagVal2CONRADFlagVal(work)
  
        enddo

        ! Now let conrad do the rest 

        ! Write some statistics to file
        !mg: Sorry, the statistics is not implemented for polar data
        ! yet, it is put on my todo list now.
        !statsfile=trim(infile) // ".stats"
        !call conradStatistics(conradZ, statsfile,iret)
        !write(*,*) "conradStatistics ",trim(getStatusMsg(iret))
        !if (iret /= STATUSOK) stop

        ! Open, write, and close the output BUFR file:
        call conradOpenWrite(outfile,iret)
        write(*,*) "conradOpenWrite ",trim(getStatusMsg(iret))
        if (iret /= STATUSOK) stop

        call conradWrite(conradZ,iret)
        write(*,*) "conradWrite ",trim(getStatusMsg(iret))
        if (iret /= STATUSOK) stop
  
        call conradCloseWrite(iret)
        write(*,*) "conradCloseWrite ",trim(getStatusMsg(iret))
        if (iret /= STATUSOK) stop
#endif
end program aemetconrad
