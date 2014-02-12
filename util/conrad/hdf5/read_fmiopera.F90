subroutine read_fmiopera(noelevs,wrkdir,polardata,quant)
  use conrad_types
  use datetime_conversion, only:epochSecsToDatetime,datetimeToEpochSecs

  implicit none 
  
  integer                 :: noelev,noelevs,noquant,dim,ii,jj,kk
  integer                 :: year,month,day,hour,second
  type(conrad_polar_meta) :: polardata
  character(len=260)      :: filename
  character(len=200)      :: wrkdir
  character(len=3)        :: quant
  character(len=10)       :: elevname
  character(len=14)       :: elevnamehow
  character(len=15)       :: elevnamewhat
  character(len=16)       :: elevnamewhere
  character(len=17)       :: groupname
  character(len=22)       :: groupnamewhat
  character(len=23)       :: groupnamewhere
  character(len=10)       :: tmpquantity,tmpsystem,tmpsoftware
  character(len=60)       :: tmpsource
  character(len=8)        :: scandate,startdatetmp,stopdatetmp
  character(len=6)        :: scantime,starttimetmp,stoptimetmp
  integer                 :: tmpxsize, tmpysize,sets
  integer                 :: tmpxsize1, tmpysize1
  integer                 :: scanstartyear,scanstartmonth,scanstartday,scanstarthour
  integer                 :: scanstartminute,scanstartsecond
  integer                 :: startyear,startmonth,startday,starthour,startminute,startsecond
  integer                 :: stopyear,stopmonth,stopday,stophour,stopminute,stopsecond
  real                    :: tmpxscale
  real                    :: tmpangle, tmplat, tmplon, tmpalt, tmpfreq, tmpbeamwidth
  real                    :: tmpalpha_dbz, tmpbeta_dbz
  real                    :: tmpnodata, tmpundetect
  real                    :: tmpalpha_vr, tmpbeta_vr
  integer,allocatable     :: tmprefldata(:,:), tmpwinddata(:,:)


  ! Initializing
  dim    = 1
  noelev = 1
  sets   = 4


  ! All elevations in the same file
  write(filename,11110) trim(wrkdir)

11110 format(a,'/radar_inputscan1')


  ! Fill Radarinfo (reals can not be read directly)
  ! ------------------------------------------------
  call read_hdf5_attribute_str (filename,"how","system",    dim, tmpsystem)
  call read_hdf5_attribute_str (filename,"how","software",  dim, tmpsoftware)
  call read_hdf5_attribute_real(filename,"how","wavelength",dim, tmpfreq)
  call read_hdf5_attribute_real(filename,"how","beamwidth", dim, tmpbeamwidth)
  
  call read_hdf5_attribute_real(filename,"where","lat",     dim, tmplat)
  call read_hdf5_attribute_real(filename,"where","lon",     dim, tmplon)
  call read_hdf5_attribute_real(filename,"where","height",  dim, tmpalt)
     
!  call read_hdf5_attribute_int (filename,"what","sets",     dim, sets)
  call read_hdf5_attribute_str (filename,"what","date",     dim, scandate)
  call read_hdf5_attribute_str (filename,"what","time",     dim, scantime)
  call read_hdf5_attribute_str (filename,"what","source",   dim, tmpsource)

     
  


  ! Convert time to epochs
  ! Date and time are defined as character
  read(scandate(1:4),1110) scanstartyear 
  read(scandate(5:6),1110) scanstartmonth
  read(scandate(7:8),1110) scanstartday  
  read(scantime(1:2),1110) scanstarthour  
  read(scantime(3:4),1110) scanstartminute
  read(scantime(5:6),1110) scanstartsecond
  
  write(*,*) 'DATE',scandate
  write(*,*) 'YEAR',scanstartyear


  ! Fill slices. All elevation angles in the same file
  ! ---------------------------------------------------
  do while(noelev .le. noelevs)
     if(noelev .lt. 10) then
        write(elevname,1111) noelev
        write(elevnamehow,1112) noelev
        write(elevnamewhat,1113) noelev
        write(elevnamewhere,1114) noelev
     else
        write(elevname,1121) noelev
        write(elevnamehow,1122) noelev
        write(elevnamewhat,1123) noelev
        write(elevnamewhere,1124) noelev
     end if

     write(*,*) 'DATSET (elevation) ',trim(elevname)
     write(*,*) 'DATSET (elevation) ',trim(elevnamehow)
     write(*,*) 'DATSET (elevation) ',trim(elevnamewhat)
     write(*,*) 'DATSET (elevation) ',trim(elevnamewhere)


     call read_hdf5_attribute_real(filename,trim(elevnamewhere),"elangle", dim, tmpangle)
     call read_hdf5_attribute_int (filename,trim(elevnamewhere),"nbins", dim, tmpxsize)
     call read_hdf5_attribute_int (filename,trim(elevnamewhere),"nrays", dim, tmpysize)
     call read_hdf5_attribute_real(filename,trim(elevnamewhere),"rscale", dim, tmpxscale)

     call read_hdf5_attribute_str (filename,trim(elevnamewhat),"startdate", dim, startdatetmp)
     call read_hdf5_attribute_str (filename,trim(elevnamewhat),"starttime", dim, starttimetmp)
     call read_hdf5_attribute_str (filename,trim(elevnamewhat),"enddate",  dim, stopdatetmp)
     call read_hdf5_attribute_str (filename,trim(elevnamewhat),"endtime",  dim, stoptimetmp)

     ! Convert time to epochs
     ! Date and time are defined as character
     read(startdatetmp(1:4),1110) startyear 
     read(startdatetmp(5:6),1110) startmonth
     read(startdatetmp(7:8),1110) startday  
     read(starttimetmp(1:2),1110) starthour  
     read(starttimetmp(3:4),1110) startminute
     read(starttimetmp(5:6),1110) startsecond
     
     read(stopdatetmp(1:4),1110) stopyear 
     read(stopdatetmp(5:6),1110) stopmonth
     read(stopdatetmp(7:8),1110) stopday  
     read(stoptimetmp(1:2),1110) stophour  
     read(stoptimetmp(3:4),1110) stopminute
     read(stoptimetmp(5:6),1110) stopsecond

     ! Assuming less than 10 sets
     do noquant=1,sets
        if(noelev .lt. 10) then
           write(groupname,1115) noelev,noquant
           write(groupnamewhat,1116) noelev,noquant
           write(groupnamewhere,1117) noelev,noquant
           
        else
           write(groupname,1125) noelev,noquant
           write(groupnamewhat,1126) noelev,noquant
           write(groupnamewhere,1127) noelev,noquant
           
        endif

        write(*,*) 'GROUPNAME ',trim(groupname)
        write(*,*) 'GROUPNAME ',trim(groupnamewhat)
        write(*,*) 'GROUPNAME ',trim(groupnamewhere)
        write(*,*) 'NOELEV    ',noelev
   

        call read_hdf5_attribute_str (filename,trim(groupnamewhat),"quantity",  dim, tmpquantity)

        if(noelev .eq. 1) then
           tmpxsize1 = tmpxsize
           tmpysize1 = tmpysize
           
        endif

        write(*,*) 'DIVERSE ',tmpquantity,tmpangle,tmpxsize,tmpxscale

        if(quant .eq. "dbz") then
           if(tmpquantity(1:3) .eq. "DBZ") then
              ! Allocate the data space for each elevation
              ! Let the lowest elevation determine the field size
              allocate(polardata%polar%slices(noelev)%buffer(tmpxsize1*tmpysize1))
              allocate(polardata%polar%slices(noelev)%flags(tmpxsize1*tmpysize1))
              
              if (allocated(tmprefldata)) deallocate(tmprefldata)
              allocate(tmprefldata(tmpxsize,tmpysize))

              write(*,*) 'Tmp quantity : ',tmpquantity(1:3)
              write(*,*) 'Tmp angle : ',tmpangle

              ! Read the quantity specific parameters and data
              call read_hdf5_attribute_real(filename,trim(groupnamewhat),"gain",      dim, tmpalpha_dbz)
              call read_hdf5_attribute_real(filename,trim(groupnamewhat),"offset",    dim, tmpbeta_dbz)
!              call read_hdf5_attribute_int(filename,"how","doppler",            dim, tmpdoppler)
              call read_hdf5_attribute_real(filename,trim(groupnamewhat),"nodata",    dim, tmpnodata)
              call read_hdf5_attribute_real(filename,trim(groupnamewhat),"undetect",  dim, tmpundetect)

              call read_hdf5_2d_integer(filename,trim(groupname),"data",tmpxsize,tmpysize,tmprefldata)


              ! Fill the conrad stucts
              read(tmpsource(5:9),11111)   polardata%radarinfo%wmoid
              read(tmpsource(24:26),11112) polardata%radarinfo%sitename !The three first characters
     
              polardata%radarinfo%radar_system                 = trim(tmpsystem)
              polardata%radarinfo%radar_software               = trim(tmpsoftware)
              polardata%radarinfo%radar_lat_sphere             = tmplat
              polardata%radarinfo%radar_lon_sphere             = tmplon
              polardata%radarinfo%base_alt                     = tmpalt-1.
              polardata%radarinfo%antenna_height               = 1.
              
              polardata%polar%n_of_slices                      = noelevs
              polardata%polar%scan_start_epoch                 = &
              datetimeToEpochSecs(scanstartyear,scanstartmonth,scanstartday,scanstarthour,scanstartminute,scanstartsecond)
              
              polardata%polar%slices(noelev)%datatype          = 'dbz'
              polardata%polar%slices(noelev)%n_of_bins         = tmpxsize1
              polardata%polar%slices(noelev)%n_of_rays         = tmpysize1
              polardata%polar%slices(noelev)%rangestep         = tmpxscale
              polardata%polar%slices(noelev)%anglestep         = tmpysize1/360*1000
              polardata%polar%slices(noelev)%buffer_size       = tmpxsize1*tmpysize1
              polardata%polar%slices(noelev)%flags_size        = tmpxsize1*tmpysize1
              polardata%polar%slices(noelev)%elevation_angle   = tmpangle

              
              polardata%polar%slices(noelev)%alpha             = tmpalpha_dbz
              polardata%polar%slices(noelev)%beta              = tmpbeta_dbz
              polardata%polar%slices(noelev)%mean_freq         = tmpfreq
              polardata%polar%slices(noelev)%beamwidth         = tmpbeamwidth

              polardata%polar%slices(noelev)%pix_obs_max       = 254
              polardata%polar%slices(noelev)%pix_obs_min       = 1

              ! OBS: Hard coded since all radars are doppler radars
              polardata%polar%slices(noelev)%is_doppler_mode   = 1
           
              ! Hard coded missing values
              polardata%polar%slices(noelev)%zr_a              = 0.
              polardata%polar%slices(noelev)%zr_b              = 1.6  ! Kanske finns, kolla odim
              polardata%polar%slices(noelev)%radar_sensibility = 0.
              polardata%polar%slices(noelev)%radar_constant    = 0.

              ! Fill the buffer array
              polardata%polar%slices(noelev)%buffer            = tmpnodata
              kk=0
              do jj=1,tmpysize
                 do ii=1,tmpxsize
!                    kk=kk+1
                    polardata%polar%slices(noelev)%buffer((jj-1)*tmpxsize1+ii) = tmprefldata(ii,jj)
!                    polardata%polar%slices(noelev)%flags(kk)=0
                 enddo
              enddo


              ! Convert time to epochs
              polardata%polar%slices(noelev)%start_epoch = &
              datetimeToEpochSecs(startyear,startmonth,startday,starthour,startminute,startsecond)
              polardata%polar%slices(noelev)%end_epoch   = &
              datetimeToEpochSecs(stopyear,stopmonth,stopday,stophour,stopminute,stopsecond)
           
              polardata%product_epoch = polardata%polar%slices(noelev)%start_epoch

           endif
        elseif(quant .eq. "vra") then
           if(tmpquantity(1:4) .eq. "VRAD") then
              ! Allocate and initialize the data space for each elevation
              ! Let the lowest elevation determine the field size
              allocate(polardata%polar%slices(noelev)%buffer(tmpxsize1*tmpysize1))
              allocate(polardata%polar%slices(noelev)%flags(tmpxsize1*tmpysize1))

              if (allocated(tmprefldata)) deallocate(tmprefldata)
              allocate(tmprefldata(tmpxsize,tmpysize))

              
              write(*,*) 'Tmp quantity : ',tmpquantity(1:3)
              write(*,*) 'Tmp angle : ',tmpangle

           
              ! Read the quantity specific parameters and data
              call read_hdf5_attribute_real(filename,trim(groupnamewhat),"gain",      dim, tmpalpha_vr)
              call read_hdf5_attribute_real(filename,trim(groupnamewhat),"offset",    dim, tmpbeta_vr)
!              call read_hdf5_attribute_int(filename,"how","doppler",            dim, tmpdoppler)
              call read_hdf5_attribute_real(filename,trim(groupnamewhat),"nodata",    dim, tmpnodata)
              call read_hdf5_attribute_real(filename,trim(groupnamewhat),"undetect",  dim, tmpundetect)

              call read_hdf5_2d_integer(filename,trim(groupname),"data",tmpxsize,tmpysize,tmprefldata)



              ! Fill the conrad stucts
              read(tmpsource(5:9),11111)   polardata%radarinfo%wmoid
              read(tmpsource(24:26),11112) polardata%radarinfo%sitename !The three first characters
              
              polardata%radarinfo%radar_system                 = trim(tmpsystem)
              polardata%radarinfo%radar_software               = trim(tmpsoftware)
              polardata%radarinfo%radar_lat_sphere             = tmplat
              polardata%radarinfo%radar_lon_sphere             = tmplon
              polardata%radarinfo%base_alt                     = tmpalt-1.
              polardata%radarinfo%antenna_height               = 1.

              polardata%polar%n_of_slices                      = noelevs
              polardata%polar%scan_start_epoch                 = &
              datetimeToEpochSecs(scanstartyear,scanstartmonth,scanstartday,scanstarthour,scanstartminute,scanstartsecond)

              polardata%polar%slices(noelev)%datatype          = 'dbz'
              polardata%polar%slices(noelev)%n_of_bins         = tmpxsize1
              polardata%polar%slices(noelev)%n_of_rays         = tmpysize1
              polardata%polar%slices(noelev)%rangestep         = tmpxscale
              polardata%polar%slices(noelev)%anglestep         = tmpysize1/360*1000
              polardata%polar%slices(noelev)%buffer_size       = tmpxsize1*tmpysize1
              polardata%polar%slices(noelev)%flags_size        = tmpxsize1*tmpysize1
              polardata%polar%slices(noelev)%elevation_angle   = tmpangle
              
              polardata%polar%slices(noelev)%alpha             = tmpalpha_vr
              polardata%polar%slices(noelev)%beta              = tmpbeta_vr
              polardata%polar%slices(noelev)%mean_freq         = tmpfreq
              polardata%polar%slices(noelev)%beamwidth         = tmpbeamwidth
              
              polardata%polar%slices(noelev)%pix_obs_max       = 255
              polardata%polar%slices(noelev)%pix_obs_min       = 1
              
              ! OBS: Hard coded since all radars are doppler radars
              polardata%polar%slices(noelev)%is_doppler_mode   = 1
           
              ! Hard coded missing values
              polardata%polar%slices(noelev)%zr_a = 0.
              polardata%polar%slices(noelev)%zr_b = 1.6  ! Kanske finns, kolla odim
              polardata%polar%slices(noelev)%radar_sensibility = 0.
              polardata%polar%slices(noelev)%radar_constant    = 0.

              ! Fill the buffer array
              polardata%polar%slices(noelev)%buffer            = tmpnodata
              kk=0
              do jj=1,tmpysize
                 do ii=1,tmpxsize
!                    kk=kk+1
                    polardata%polar%slices(noelev)%buffer((jj-1)*tmpxsize1+ii) = tmprefldata(ii,jj)
!                    polardata%polar%slices(noelev)%flags(kk)=0
                 enddo
              enddo


              ! Convert time to epochs
              polardata%polar%slices(noelev)%start_epoch = &
              datetimeToEpochSecs(startyear,startmonth,startday,starthour,startminute,startsecond)
              polardata%polar%slices(noelev)%end_epoch   = &
              datetimeToEpochSecs(stopyear,stopmonth,stopday,stophour,stopminute,stopsecond)
              
              polardata%product_epoch = polardata%polar%slices(noelev)%start_epoch
              
           endif
        endif   !quant

        write(*,*) 'Name      : ',polardata%radarinfo%sitename
        write(*,*) 'WMOid     : ',polardata%radarinfo%wmoid
        write(*,*) 'System    : ',polardata%radarinfo%radar_system
!     write(*,*) 'Software  : ',radarhead%software
        write(*,*) 'Alpha     : ',polardata%polar%slices(noelev)%alpha
        write(*,*) 'Beta      : ',polardata%polar%slices(noelev)%beta
        write(*,*) 'Elevation : ',polardata%polar%slices(noelev)%elevation_angle
        write(*,*) 'Latitude  : ',polardata%radarinfo%radar_lat_sphere
        write(*,*) 'Longitude : ',polardata%radarinfo%radar_lon_sphere
!        write(*,*) 'Altitude2 : ',polardata%radarinfo%antenna_height
!     write(*,*) 'Altitude2 : ',polardata%radarinfo%base_alt
        write(*,*) 'Xsize     : ',polardata%polar%slices(1)%n_of_bins
        write(*,*) 'Ysize     : ',polardata%polar%slices(1)%n_of_rays
!     write(*,*) 'Xscale    : ',radarhead%xscale
!     write(*,*) 'Sets      : ',radarhead%sets
!     write(*,*) 'Date      : ',radarhead%date
!     write(*,*) 'Time      : ',radarhead%time
        write(*,*) ' '
!        write(*,*) 'Epoch start: ',polardata%polar%slices(noelev)%start_epoch
!        write(*,*) 'Epoch end  : ',polardata%polar%slices(noelev)%end_epoch
!     write(*,*) ' '


!     write(*,*) 'Tmp quantity : ',tmpquantity(1:3)

!     if(tmpquantity(1:4) .eq. "VRAD") then
!        write(*,*) 'Winddata  : ',polardata%polar%slices(noelev)%buffer
!        stop
!     endif

!        if(noquant .gt. 2 .and. mod(noquant,4) .eq. 0) noelev = noelev + 1

     enddo  ! noquant

     noelev = noelev + 1  
  enddo     ! noelevs



1110 format(i6.0)

1111 format('dataset',i1.0)
1112 format('dataset',i1.0,'/how')
1113 format('dataset',i1.0,'/what')
1114 format('dataset',i1.0,'/where')
  
1121 format('dataset',i2.0)
1122 format('dataset',i2.0,'/how')
1123 format('dataset',i2.0,'/what')
1124 format('dataset',i2.0,'/where')

1115 format('dataset',i1.0,'/data',i1.0)
1116 format('dataset',i1.0,'/data',i1.0,'/what')
1117 format('dataset',i1.0,'/data',i1.0,'/where')
  
1125 format('dataset',i2.0,'/data',i1.0)
1126 format('dataset',i2.0,'/data',i1.0,'/what')
1127 format('dataset',i2.0,'/data',i1.0,'/where')

11111 format(i5)
11112 format(a)
           

end subroutine read_fmiopera
