!
!
! Changelog:
! 2012-03-07 Changed coding of anglestep (MartinG)
!
subroutine read_smhi(noelevs,wrkdir,polardata,quant,bufrfilename)
  use conrad_types
  use datetime_conversion, only:epochSecsToDatetime,datetimeToEpochSecs

  implicit none 
  
  integer                 :: noelev,noelevs,noscan,dim,ii,jj,kk
  integer                 :: year,month,day,hour,second
  type(conrad_polar_meta) :: polardata
  character(len=260)      :: filename
  character(len=255)      :: bufrfilename
  character(len=200)      :: wrkdir
  character(len=6)        :: groupname
  character(len=4)        :: quant
  character(len=11)       :: groupnamewhat
  character(len=12)       :: groupnamewhere
  character(len=10)       :: tmpquantity
  character(len=8)        :: scandate,startdatetmp,stopdatetmp
  character(len=6)        :: scantime,starttimetmp,stoptimetmp
  integer                 :: tmpxsize, tmpysize,sets
  integer                 :: startyear,startmonth,startday,starthour,startminute,startsecond
  integer                 :: stopyear,stopmonth,stopday,stophour,stopminute,stopsecond
  real                    :: tmpxscale
  real                    :: tmpangle, tmplat, tmplon, tmpalt
  real                    :: tmpalpha_dbz, tmpbeta_dbz, tmpfreq_dbz, tmpbeamwidth_dbz
  real                    :: tmpalpha_vr, tmpbeta_vr, tmpfreq_vr, tmpbeamwidth_vr
  integer,allocatable     :: tmprefldata(:,:), tmpwinddata(:,:)


  ! Initializing
  dim = 1
  noelev  = 1


  do while(noelev .le. noelevs)
     if(noelev .lt. 10) then
        write(filename,1110) trim(wrkdir),noelev
     else
        write(filename,1111) trim(wrkdir),noelev
     end if

1110 format(a,'/radar_inputscan',i1.0)
1111 format(a,'/radar_inputscan',i2.0)

     write(*,*) 'INFILE',trim(filename)


     ! Fill Radarinfo (reals can not be read directly)
     ! ------------------------------------------------
     call read_hdf5_attribute_str (filename,"how","place",     dim, polardata%radarinfo%sitename)
     call read_hdf5_attribute_int (filename,"how","WMO",       dim, polardata%radarinfo%wmoid)
     call read_hdf5_attribute_str (filename,"how","system",    dim, polardata%radarinfo%radar_system)
     call read_hdf5_attribute_str (filename,"how","software",  dim, polardata%radarinfo%radar_software)
     
     call read_hdf5_attribute_real(filename,"where","lat",     dim, tmplat)
     call read_hdf5_attribute_real(filename,"where","lon",     dim, tmplon)
     call read_hdf5_attribute_real(filename,"where","height",  dim, tmpalt)
     
     call read_hdf5_attribute_int (filename,"what","sets",     dim, sets)
     call read_hdf5_attribute_str (filename,"what","date",     dim, scandate)
     call read_hdf5_attribute_str (filename,"what","time",     dim, scantime)
     
     call read_hdf5_attribute_int (filename,"where","xsize",   dim, tmpxsize)
     call read_hdf5_attribute_int (filename,"where","ysize",   dim, tmpysize)
     call read_hdf5_attribute_real(filename,"where","xscale",  dim, tmpxscale)
!  tmpxsize=512
!  tmpysize=512

     ! Warning, treating lat/lon as both spherical and wgs84:
     polardata%radarinfo%radar_lat_wgs84  = tmplat
     polardata%radarinfo%radar_lon_wgs84  = tmplon
     polardata%radarinfo%radar_lat_sphere = tmplat
     polardata%radarinfo%radar_lon_sphere = tmplon
     polardata%radarinfo%base_alt         = tmpalt-1.
     polardata%radarinfo%antenna_height   = 1.



     ! Fill polar
     ! -----------
     polardata%polar%n_of_slices = noelevs

     
     ! Convert time to epochs
     ! Date and time are defined as character
     read(scandate(1:4),1112) startyear 
     read(scandate(5:6),1112) startmonth
     read(scandate(7:8),1112) startday  
     read(scantime(1:2),1112) starthour  
     read(scantime(3:4),1112) startminute
     read(scantime(5:6),1112) startsecond
1112 format(i6.0)

     polardata%polar%scan_start_epoch = &
     datetimeToEpochSecs(startyear,startmonth,startday,starthour,startminute,startsecond)


     ! Fill slices
     ! ------------
!     write(*,*) 'SETS',sets
!     write(*,*) 'DATE',scandate
!     write(*,*) 'YEAR',startyear
     
     do noscan=1,sets
        if(noscan .lt. 10) then
           write(groupname,1113) noscan
           write(groupnamewhat,1114) noscan
           write(groupnamewhere,1115) noscan
           
1113       format('scan',i1.0)
1114       format('scan',i1.0,'/what')
1115       format('scan',i1.0,'/where')

        else
           write(groupname,1123) noscan
           write(groupnamewhat,1124) noscan
           write(groupnamewhere,1125) noscan
           
1123       format('scan',i2.0)
1124       format('scan',i2.0,'/what')
1125       format('scan',i2.0,'/where')
        endif

!        write(*,*) 'GROUPNAME ',groupname
!        write(*,*) 'GROUPNAME ',groupnamewhat
!        write(*,*) 'GROUPNAME ',groupnamewhere
!        write(*,*) 'NOELEV    ',noelev
   

        call read_hdf5_attribute_str (filename,groupnamewhat,"quantity",  dim, tmpquantity)
        if(noelev .eq. 1) then
           call read_hdf5_attribute_real(filename,"where","angle", dim, tmpangle)
        else
           call read_hdf5_attribute_real(filename,groupnamewhere,"angle", dim, tmpangle)
        endif
        
        if(quant .eq. "dbzh") then
           if(tmpquantity(1:3) .eq. "DBZ") then
              ! Allocate the data space for each elevation
              if (allocated(tmprefldata)) deallocate(tmprefldata)
              allocate(tmprefldata(tmpxsize,tmpysize))
   !           tmprefldata = 255
              allocate(polardata%polar%slices(noelev)%buffer(tmpxsize*tmpysize))
              allocate(polardata%polar%slices(noelev)%flags(tmpxsize*tmpysize))

!              if(noelev .eq. 1) then
!                call read_hdf5_attribute_real(filename,"where","angle", dim, refl%elevation(noelev)%elevation)
!              else
!                call read_hdf5_attribute_real(filename,groupnamewhere,"angle", dim, refl%elevation(noelev)%elevation)
!              endif

!              write(*,*) 'Tmp quantity : ',tmpquantity(1:3)
!              write(*,*) 'Tmp angle : ',tmpangle
              polardata%polar%slices(noelev)%datatype        = 'dbz'
              polardata%polar%slices(noelev)%n_of_bins       = tmpxsize
              polardata%polar%slices(noelev)%n_of_rays       = tmpysize
              polardata%polar%slices(noelev)%rangestep       = tmpxscale
              polardata%polar%slices(noelev)%anglestep       = &
                   &360./real(tmpysize,kind=4)*1000.
              polardata%polar%slices(noelev)%buffer_size     = tmpxsize*tmpysize
              polardata%polar%slices(noelev)%flags_size      = tmpxsize*tmpysize
              polardata%polar%slices(noelev)%elevation_angle = tmpangle

!              call read_hdf5_attribute_str (filename,groupnamewhat,"quantity",  dim, polardata%polar%slices(noelev)%datatype)
              call read_hdf5_attribute_real(filename,groupnamewhat,"gain",      dim, tmpalpha_dbz)
              call read_hdf5_attribute_real(filename,groupnamewhat,"offset",    dim, tmpbeta_dbz)
              call read_hdf5_attribute_real(filename,"how","wavelength",        dim, tmpfreq_dbz)
              call read_hdf5_attribute_real(filename,"how","beamwidth",         dim, tmpbeamwidth_dbz)
!              call read_hdf5_attribute_int(filename,"how","doppler",            dim, polardata%polar%slices(noelev)%is_doppler_mode)
!              call read_hdf5_attribute_real(filename,groupnamewhat,"nodata",    dim, refl%elevation(noelev)%nodata)
!              call read_hdf5_attribute_real(filename,groupnamewhat,"undetect",  dim, refl%elevation(noelev)%undetect)
              call read_hdf5_attribute_str (filename,groupnamewhat,"startdate", dim, startdatetmp)
              call read_hdf5_attribute_str (filename,groupnamewhat,"starttime", dim, starttimetmp)
              call read_hdf5_attribute_str (filename,groupnamewhat,"stopdate",  dim, stopdatetmp)
              call read_hdf5_attribute_str (filename,groupnamewhat,"stoptime",  dim, stoptimetmp)

              call read_hdf5_2d_integer(filename,groupname,"data",tmpxsize,tmpysize,tmprefldata)

              polardata%polar%slices(noelev)%alpha     = tmpalpha_dbz
              polardata%polar%slices(noelev)%beta      = tmpbeta_dbz
              polardata%polar%slices(noelev)%mean_freq = tmpfreq_dbz
              polardata%polar%slices(noelev)%beamwidth = tmpbeamwidth_dbz
              
              polardata%polar%slices(noelev)%pix_obs_max = 254
              polardata%polar%slices(noelev)%pix_obs_min = 1
              
              ! OBS: Hard coded due to an error in the HDF5 files
              polardata%polar%slices(noelev)%is_doppler_mode = 1
           
              ! Hard coded missing values
              polardata%polar%slices(noelev)%zr_a = 0.
              polardata%polar%slices(noelev)%zr_b = 1.6
              polardata%polar%slices(noelev)%radar_sensibility = 0.
              polardata%polar%slices(noelev)%radar_constant    = 0.

              ! Fill the buffer array
              kk=0
              do jj=1,tmpysize
                 do ii=1,tmpxsize
                    kk=kk+1
                    polardata%polar%slices(noelev)%buffer(kk)=tmprefldata(ii,jj)
!                    polardata%polar%slices(noelev)%flags(kk)=0
                 enddo
              enddo

              ! Convert time to epochs
              ! Date and time are defined as character
              read(startdatetmp(1:4),1116) startyear 
              read(startdatetmp(5:6),1116) startmonth
              read(startdatetmp(7:8),1116) startday  
              read(starttimetmp(1:2),1116) starthour  
              read(starttimetmp(3:4),1116) startminute
              read(starttimetmp(5:6),1116) startsecond
              
              read(stopdatetmp(1:4),1116) stopyear 
              read(stopdatetmp(5:6),1116) stopmonth
              read(stopdatetmp(7:8),1116) stopday  
              read(stoptimetmp(1:2),1116) stophour  
              read(stoptimetmp(3:4),1116) stopminute
              read(stoptimetmp(5:6),1116) stopsecond
1116          format(i6.0)

              polardata%polar%slices(noelev)%start_epoch = &
              datetimeToEpochSecs(startyear,startmonth,startday,starthour,startminute,startsecond)
              polardata%polar%slices(noelev)%end_epoch   = &
              datetimeToEpochSecs(stopyear,stopmonth,stopday,stophour,stopminute,stopsecond)
              
              polardata%product_epoch = polardata%polar%slices(noelev)%start_epoch

              ! Create the filename of the bufr-file
              write(bufrfilename,2110) polardata%radarinfo%wmoid
              
2110          format('0',i4,'_zh.bfr')

           endif
        elseif(quant .eq. "vrad") then
           if(tmpquantity(1:4) .eq. "VRAD") then
              ! Allocate the data space for each elevation
              if (allocated(tmpwinddata)) deallocate(tmpwinddata)
              allocate(tmpwinddata(tmpxsize,tmpysize))
!              tmpwinddata = 255
              allocate(polardata%polar%slices(noelev)%buffer(tmpxsize*tmpysize))
              allocate(polardata%polar%slices(noelev)%flags(tmpxsize*tmpysize))

!              if(noelev .eq. 1) then
!                call read_hdf5_attribute_real(filename,"where","angle", dim, radwind%elevation(noelev)%elevation)
!              else
!                call read_hdf5_attribute_real(filename,groupnamewhere,"angle", dim, radwind%elevation(noelev)%elevation)
!              endif
  
!              write(*,*) 'Tmp quantity : ',tmpquantity(1:4)
!              write(*,*) 'Tmp angle : ',tmpangle

              polardata%polar%slices(noelev)%datatype        = 'vr'
              polardata%polar%slices(noelev)%n_of_bins       = tmpxsize
              polardata%polar%slices(noelev)%n_of_rays       = tmpysize
              polardata%polar%slices(noelev)%rangestep       = tmpxscale
              polardata%polar%slices(noelev)%anglestep       = tmpysize/360*1000
              polardata%polar%slices(noelev)%buffer_size     = tmpxsize*tmpysize
              polardata%polar%slices(noelev)%flags_size     = tmpxsize*tmpysize
              polardata%polar%slices(noelev)%elevation_angle = tmpangle

!              call read_hdf5_attribute_str (filename,groupnamewhat,"quantity",  dim, polardata%polar%slices(noelev)%datatype)
              call read_hdf5_attribute_real(filename,groupnamewhat,"gain",      dim, tmpalpha_vr)
              call read_hdf5_attribute_real(filename,groupnamewhat,"offset",    dim, tmpbeta_vr)
              call read_hdf5_attribute_real(filename,"how","wavelength",        dim, tmpfreq_vr)
              call read_hdf5_attribute_real(filename,"how","beamwidth",         dim, tmpbeamwidth_vr)
!              call read_hdf5_attribute_int(filename,"how","doppler",            dim, polardata%polar%slices(noelev)%is_doppler_mode)
!              call read_hdf5_attribute_real(filename,groupnamewhat,"nodata",    dim, radwind%elevation(noelev)%nodata)
!              call read_hdf5_attribute_real(filename,groupnamewhat,"undetect",  dim, radwind%elevation(noelev)%undetect)
              call read_hdf5_attribute_str (filename,groupnamewhat,"startdate", dim, startdatetmp)
              call read_hdf5_attribute_str (filename,groupnamewhat,"starttime", dim, starttimetmp)
              call read_hdf5_attribute_str (filename,groupnamewhat,"stopdate",  dim, stopdatetmp)
              call read_hdf5_attribute_str (filename,groupnamewhat,"stoptime",  dim, stoptimetmp)

              call read_hdf5_2d_integer(filename,groupname,"data",tmpxsize,tmpysize,tmpwinddata)
              
              polardata%polar%slices(noelev)%alpha     = tmpalpha_vr
              polardata%polar%slices(noelev)%beta      = tmpbeta_vr
              polardata%polar%slices(noelev)%mean_freq = tmpfreq_vr
              polardata%polar%slices(noelev)%beamwidth = tmpbeamwidth_vr

              polardata%polar%slices(noelev)%pix_obs_max = 254
              polardata%polar%slices(noelev)%pix_obs_min = 1

              ! OBS: Hard coded due to an error in the HDF5 files
              polardata%polar%slices(noelev)%is_doppler_mode = 1

              ! Hard coded missing values
              polardata%polar%slices(noelev)%zr_a = 0.
              polardata%polar%slices(noelev)%zr_b = 1.6
              polardata%polar%slices(noelev)%radar_sensibility = 0.
              polardata%polar%slices(noelev)%radar_constant    = 0.

              ! Fill the buffer array
              kk=0
              do jj=1,tmpysize
                 do ii=1,tmpxsize
                    kk=kk+1
                    polardata%polar%slices(noelev)%buffer(kk)=tmpwinddata(ii,jj)
!                    polardata%polar%slices(noelev)%flags(kk)=0
                 enddo
              enddo
              
              ! Convert time to epochs
              ! Date and time are defined as character
              read(startdatetmp(1:4),1117) startyear 
              read(startdatetmp(5:6),1117) startmonth
              read(startdatetmp(7:8),1117) startday  
              read(starttimetmp(1:2),1117) starthour  
              read(starttimetmp(3:4),1117) startminute
              read(starttimetmp(5:6),1117) startsecond
           
              read(stopdatetmp(1:4),1117) stopyear 
              read(stopdatetmp(5:6),1117) stopmonth
              read(stopdatetmp(7:8),1117) stopday  
              read(stoptimetmp(1:2),1117) stophour  
              read(stoptimetmp(3:4),1117) stopminute
              read(stoptimetmp(5:6),1117) stopsecond
1117          format(i6.0)

              polardata%polar%slices(noelev)%start_epoch = &
              datetimeToEpochSecs(startyear,startmonth,startday,starthour,startminute,startsecond)
              polardata%polar%slices(noelev)%end_epoch   = &
              datetimeToEpochSecs(stopyear,stopmonth,stopday,stophour,stopminute,stopsecond)
              
              polardata%product_epoch = polardata%polar%slices(noelev)%start_epoch

              ! Create the filename of the bufr-file
              write(bufrfilename,2111) polardata%radarinfo%wmoid
              
2111          format('0',i4,'_vr.bfr')

           endif
        endif  !quant

!        write(*,*) 'Name      : ',polardata%radarinfo%sitename
!        write(*,*) 'WMOid     : ',polardata%radarinfo%wmoid
!        write(*,*) 'System    : ',polardata%radarinfo%radar_system
!     write(*,*) 'Software  : ',radarhead%software
!        write(*,*) 'Alpha     : ',polardata%polar%slices(noelev)%alpha
!        write(*,*) 'Beta      : ',polardata%polar%slices(noelev)%beta
!        write(*,*) 'Elevation : ',polardata%polar%slices(noelev)%elevation_angle
!        write(*,*) 'Latitude  : ',polardata%radarinfo%radar_lat_sphere
!        write(*,*) 'Longitude : ',polardata%radarinfo%radar_lon_sphere
!        write(*,*) 'Altitude1 : ',polardata%radarinfo%antenna_height
!        write(*,*) 'Altitude2 : ',polardata%radarinfo%antenna_height
!     write(*,*) 'Altitude2 : ',polardata%radarinfo%base_alt
!        write(*,*) 'Xsize     : ',polardata%polar%slices(1)%n_of_bins
!        write(*,*) 'Ysize     : ',polardata%polar%slices(1)%n_of_rays
!     write(*,*) 'Xscale    : ',radarhead%xscale
!     write(*,*) 'Sets      : ',radarhead%sets
!     write(*,*) 'Date      : ',radarhead%date
!     write(*,*) 'Time      : ',radarhead%time
!        write(*,*) ' '
!        write(*,*) 'Epoch start: ',polardata%polar%slices(noelev)%start_epoch
!        write(*,*) 'Epoch end  : ',polardata%polar%slices(noelev)%end_epoch
!     write(*,*) ' '


!     write(*,*) 'Tmp quantity : ',tmpquantity(1:3)

!     write(*,*) 'Elevation : ',refl%elevation(noelev)%elevation
!     write(*,*) 'Quantity  : ',refl%elevation(noelev)%quantity
!     write(*,*) 'Gain      : ',refl%elevation(noelev)%gain
!     write(*,*) 'Offset    : ',refl%elevation(noelev)%offset
!     write(*,*) 'Nodata    : ',refl%elevation(noelev)%nodata
!     write(*,*) 'Startdate : ',refl%elevation(noelev)%startdate
!     write(*,*) 'Starttime : ',refl%elevation(noelev)%starttime
!     write(*,*) 'Stopdate  : ',refl%elevation(noelev)%stopdate
!     write(*,*) 'Stoptime  : ',refl%elevation(noelev)%stoptime

!     write(*,*) 'Refldata  : ',refl%elevation(noelev)%data
!     if(tmpquantity(1:4) .eq. "VRAD") then
!        write(*,*) 'Winddata  : ',radwind%elevation(noelev)%data
!        stop
!     endif

        if(noscan .gt. 2 .and. mod(noscan,3) .eq. 0) noelev = noelev + 1
!     noelev = noelev + 1

     enddo  ! noscan
  
  enddo     ! noelevs



end subroutine read_smhi
