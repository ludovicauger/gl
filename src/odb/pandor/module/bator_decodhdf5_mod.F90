MODULE BATOR_DECODHDF5_MOD

#ifdef USE_HDF5

!**************************************************************************************************
! Source Filename  | bator_util_mod.F90
! Author           | M. Ridal (SMHI)
! Creation Date    | 
!--------------------------------------------------------------------------------------------------
! Description : decoding HDF5 files module
!--------------------------------------------------------------------------------------------------
! Subroutines : 
!              bator_lhdf5_radar 
!              read_hdf5_2d_integer
!              read_hdf5_1d_real
!              read_hdf5_2d_real
!              read_hdf5_3d_real
!              read_hdf5_attribute_real
!              read_hdf5_attribute_int
!              read_hdf5_attribute_str
!              read_hdf5_elevationinfo
!              read_hdf5_2d_image ! Dahlbom addition for DMI-CRAY
!
!**************************************************************************************************

USE PARKIND1, ONLY       : jpim , jprb, jpib
USE YOMHOOK , ONLY       : lhook, Dr_Hook
USE YOMCST, ONLY         : RPI, RA
USE BUFR_MODULE
USE BATOR_MODULE, ONLY   : batout, rabsi, zent, nciotp, ncirfl, ncioch, clsid, &
                         & ncialt, ncilon, ncidat, zwagon, ncietm, &
                         & ncilat, ncirln, ncinlv, rabso, ncilet, &
                         & ncistd, jpxrads, tref_radar, tref_ficobs, &
                         & nabso, radians, nulout
USE HDF5
!USE H5IM

IMPLICIT NONE
PRIVATE

PUBLIC :: bator_lhdf5_radar,read_hdf5_2d_integer,read_hdf5_1d_real,read_hdf5_2d_real, &
 & read_hdf5_3d_real,read_hdf5_attribute_real,read_hdf5_attribute_int, &
 & read_hdf5_attribute_str,read_hdf5_elevationinfo


CONTAINS


!**************************************************************************************************
! Subroutine/Function | bator_lhdf5_radar (Radarv)
! Source Filename     | bator_decodhdf5_mod.F90
! Author              | M. Ridal (SMHI)
! Creation Date       | 19/03/2012
!--------------------------------------------------------------------------------------------------
! Description :  
!--------------------------------------------------------------------------------------------------
! History : 

!**************************************************************************************************
SUBROUTINE  bator_lhdf5_radar(filename,kobs,kw,kfic)

  INTEGER(KIND=jpim), INTENT(INOUT) :: kobs
  INTEGER(KIND=jpib), INTENT(INOUT) :: kw
  INTEGER(KIND=jpim), INTENT(IN)    :: kfic
  CHARACTER(LEN=12),  INTENT(IN)    :: filename
  INTEGER(KIND=jpim)                :: i, j, ii, jj, nb_obs, nb_elev, dim
  INTEGER(KIND=jpim)                :: elevnumber,i_elev,ifreq, i0, i1, ilw, kobs0
  INTEGER(KIND=jpib)                :: nray, noquant
  INTEGER(KIND=jpib)                :: kw0, nbw, iw
  INTEGER(KIND=jpim)                :: iobs
  INTEGER(KIND=jpim)                :: nbin, inlv
  INTEGER(KIND=jpim)                :: iretalloc
  REAL(KIND=jprb)                   :: sensitivity, radconstant
  REAL(KIND=jprb)                   :: vlat0, vlon0, vt_dbz, vf_dbz, vt_vr, vf_vr, zlat, zlon, rae, zdoppler
  REAL(KIND=jprb)                   :: zalt, zelev, stahgt
  REAL(KIND=jprb)                   :: zhook_handle
  REAL(KIND=jprb), DIMENSION(:,:),ALLOCATABLE :: ztent, ztwag
  REAL(KIND=jprb), DIMENSION(:),  ALLOCATABLE :: zazim, zdist
  INTEGER(KIND=jpim)                :: noelev
  REAL(KIND=jprb)                   :: dist, cosDist
  REAL(KIND=jprb)                   :: reflmaxdist, radvmaxdist, maxrefl, radvmaxelev
  REAL(KIND=jprb)                   :: alpha_dbz, beta_dbz, alpha_vr, beta_vr
  character(len=16)                 :: elevname, elevnamehow, elevnamewhat, elevnamewhere
  character(len=25)                 :: groupname, groupnamehow, groupnamewhat, groupnamewhere
  character(len=10)                 :: quantity
  character(len=100)                :: qualityargs
  character(len=60)                 :: tmpsource
  character(len=8)                  :: scandate,startdatetmp,stopdatetmp
  character(len=6)                  :: scantime,starttimetmp,stoptimetmp
  integer(KIND=jpim)                :: wmoid
  integer(KIND=jpim)                :: tmpxsize, tmpysize
  integer(KIND=jpim)                :: xsize, ysize, xsize1, ysize1
  integer(KIND=jpim)                :: scanstartyear,scanstartmonth,scanstartday,scanstarthour
  integer(KIND=jpim)                :: scanstartminute,scanstartsecond
  integer(KIND=jpim)                :: obsdate, obstime, elevation_date, elevation_time
  integer(KIND=jpim)                :: startyear,startmonth,startday,starthour,startminute,startsecond
  integer(KIND=jpim)                :: stopyear,stopmonth,stopday,stophour,stopminute,stopsecond
  real(KIND=jprb)                   :: xscale, xscale1, ystart
  real(KIND=jprb)                   :: nodata_dbz, undetect_dbz, nodata_vr, undetect_vr
  integer(KIND=jpim),allocatable    :: bufferarray_dbz(:), bufferarray_vr(:), bufferarray_qc(:)
  integer(KIND=jpim),allocatable    :: tmpdata(:,:)
  real(KIND=jprb)                   :: wavelength, beamwidth, pulsewidth, power, antennagain, radomeloss
  real(KIND=jprb)                   :: pi, cspeed, polarisation
  real(KIND=jprb)                   :: anaprop, zthreshold
  integer(KIND=jpim)                :: datasets, qualitysets, noquality, restorethresh
  integer(KIND=jpim)                :: elevindex(TREF_FICOBS(kfic)%nbsubset)
  real(KIND=jprb)                   :: sortangle(TREF_FICOBS(kfic)%nbsubset), &
                                     & sortangle2(TREF_FICOBS(kfic)%nbsubset), sortangle_tmp
  real(KIND=jprb)                   :: unambigvelo


  IF (lhook) CALL Dr_Hook('RADAR',0,zhook_handle)

  WRITE(batout,*) "====>> RADAR"

! Initialtisation and parameters that will be moved to a namelist
  ifreq       = 5                  ! 1 profil/ifreq copie dans les bases
  reflmaxdist = 120000.            ! Maximum range from radar to accept reflectivities
  maxrefl     = 254.               ! Maximum value of refelctivity to be used
  radvmaxdist = 120000.            ! Maximum range from radar to accept radial winds
  radvmaxelev = 20.                ! Maximum value of elevation angle to be used for radial wind
  zdoppler    = 0.
  zthreshold  = 0.

  ! Values not used?
  polarisation = 0.
  anaprop      = rabsi


  nb_obs=TREF_FICOBS(kfic)%coobs
  nb_elev=TREF_FICOBS(kfic)%nbsubset
  ilw=TREF_FICOBS(kfic)%ilwag
  nbw=TREF_FICOBS(kfic)%nbwag

  ! Initializing
  dim         = 1
  noelev      = 1
  i_elev      = 0                  ! Elevation number
  rae         = RA*4./3.

write(batout,*) 'IN RADARBUFR, nb_obs  :',nb_obs,nbw
write(batout,*) 'IN RADARBUFR, nb_elev :',nb_elev,ilw

! Allocate arrays
!-----------------
if (allocated(ztent)) deallocate(ztent)
if (allocated(ztwag)) deallocate(ztwag)
if (allocated(zdist)) deallocate(zdist)
if (allocated(zazim)) deallocate(zazim)
if (allocated(bufferarray_dbz)) deallocate(bufferarray_dbz)
if (allocated(bufferarray_vr)) deallocate(bufferarray_vr)
if (allocated(bufferarray_qc)) deallocate(bufferarray_qc)

allocate (ztent(nb_obs,NCILET),ztwag(nbw,ilw),zdist(nb_obs),zazim(nb_obs),STAT=iretalloc)
IF (iretalloc /= 0) THEN
  WRITE(batout,*) "** ERROR : cannot allocate memory for ztent(:,:),ztwag(:,:),zdist(:),zazim(:)"
  STOP 1
ENDIF
ztent(:,:)=RABSO ; ztent(:,NCINLV)=0 
ztwag(:,:)=RABSO
zazim(:)=RABSO
zdist(:)=RABSI

allocate(bufferarray_dbz(nb_obs))
allocate(bufferarray_vr(nb_obs))
allocate(bufferarray_qc(nb_obs))

write(batout,*) 'FILENAME :',filename

! Read header information. Same for all elevations
! -------------------------------------------------
call read_hdf5_attribute_real(filename,"how","beamwidth", dim, beamwidth)
call read_hdf5_attribute_real(filename,"where","lat",     dim, vlat0)
call read_hdf5_attribute_real(filename,"where","lon",     dim, vlon0)
call read_hdf5_attribute_real(filename,"where","height",  dim, stahgt)
!  call read_hdf5_attribute_int (filename,"what","sets",     dim, sets)
call read_hdf5_attribute_str (filename,"what","date",     dim, scandate)
call read_hdf5_attribute_str (filename,"what","time",     dim, scantime)
call read_hdf5_attribute_str (filename,"what","source",   dim, tmpsource)

! Date and time are defined as character
read(scandate(1:4),1110) scanstartyear 
read(scandate(5:6),1110) scanstartmonth
read(scandate(7:8),1110) scanstartday  
read(scantime(1:2),1110) scanstarthour  
read(scantime(3:4),1110) scanstartminute
read(scantime(5:6),1110) scanstartsecond

write(*,*) 'DATE',scandate
write(*,*) 'YEAR',scanstartyear

obsdate  = scanstartyear*10000+scanstartmonth*100+scanstartday
obstime  = scanstarthour*10000+scanstartminute*100+scanstartsecond

!read(tmpsource(5:9),11111) wmoid
read(filename(6:10),11111) wmoid

write(BATOUT,*)'vlat0   : ',vlat0
write(BATOUT,*)'vlon0   : ',vlon0

IF ((abs(vlat0) > 90.).or.(abs(vlon0) > 180.)) THEN
   i_elev   = i_elev-1
   write(BATOUT,*)'Area error'
   return
ENDIF

JPXRADS = JPXRADS + 1   ! pas d'unicite - voir bator_saisieradsta
TREF_RADAR(JPXRADS)%ident = wmoid

TREF_RADAR(JPXRADS)%lat       = vlat0
TREF_RADAR(JPXRADS)%lon       = vlon0
TREF_RADAR(JPXRADS)%stalt     = stahgt-1.
TREF_RADAR(JPXRADS)%antenht   = 1.


! Temporarily set the radar sensibility. This is different for each radar
! and can change when the radar is calibrated. Values are valid for 2011.
! Left here not to get lost...
!if (wmoid .eq. 2606) sensitivity = -114.
!if (wmoid .eq. 2451) sensitivity = -115.
!if (wmoid .eq. 2588) sensitivity = -116.
!if (wmoid .eq. 2334) sensitivity = -117.
!if (wmoid .eq. 2666) sensitivity = -118.
!if (wmoid .eq. 2032) sensitivity = -116.
!if (wmoid .eq. 2430) sensitivity = -118.
!if (wmoid .eq. 2092) sensitivity = -118.
!if (wmoid .eq. 2262) sensitivity = -118.
!if (wmoid .eq. 2200) sensitivity = -118.
!if (wmoid .eq. 2600) sensitivity = -117.
!if (wmoid .eq. 2570) sensitivity = -118.


pi           = 4.*atan(1.)
cspeed       = 3.0*1E8
power        = 250.
radomeloss   = 1.

! Before we start, get the largest number och bins (x-direction)
! ---------------------------------------------------------------
datasets     = 0
qualitysets  = 0
xsize1       = 0
ysize1       = 0
tmpxsize     = 0
tmpysize     = 0

! Get information about number of elevations in the file
call read_hdf5_elevationinfo(filename,"/",datasets,qualitysets)

! Get the largest number of bins and rays
do elevnumber=1,datasets
   if(elevnumber .lt. 10) then
      write(elevnamewhere,1114) elevnumber
   else
      write(elevnamewhere,1124) elevnumber
   end if

   call read_hdf5_attribute_int(filename,elevnamewhere,"nbins", 1, tmpxsize)
   call read_hdf5_attribute_int(filename,elevnamewhere,"nrays", 1, tmpysize)

   if(tmpxsize > xsize1) xsize1=tmpxsize
   if(tmpysize > ysize1) ysize1=tmpysize
enddo



! Make sure the elevation angles are read in order. Lowest first.
! ----------------------------------------------------------------
do while(noelev .le. nb_elev)
   if(noelev .lt. 10) then
      write(elevname,1111) noelev
      write(elevnamewhere,1114) noelev
   else
      write(elevname,1121) noelev
      write(elevnamewhere,1124) noelev
   end if
   
   call read_hdf5_attribute_real(filename,trim(elevnamewhere),"elangle", dim, sortangle(noelev))
   
   noelev = noelev + 1  
enddo     ! noelevs

sortangle2 = sortangle

! Sort the elevations in a new array
do ii=1,nb_elev
   do jj=ii,nb_elev
      if(sortangle2(ii) .gt. sortangle2(jj)) then
         sortangle_tmp = sortangle2(ii)
         sortangle2(ii) = sortangle2(jj)
         sortangle2(jj) = sortangle_tmp
      endif
   enddo
enddo
! Find the positions of the elevation angles in the first array, i.e. dataset number
do ii=1,nb_elev
   do jj=1,nb_elev
      if(sortangle2(ii) .eq. sortangle(jj)) elevindex(ii)=jj;
   enddo
enddo

! Read once for the first elevation. For all others further down.
if(elevindex(1) .lt. 10) then
   write(elevnamehow,1112) elevindex(1)
else
   write(elevnamehow,1122) elevindex(1)
end if
call read_hdf5_attribute_real(filename,elevnamehow,"wavelength", dim, wavelength)

TREF_RADAR(JPXRADS)%beamwidth = beamwidth     
TREF_RADAR(JPXRADS)%frequency = wavelength    ! That of the lowest elevation



do noelev=1,nb_elev
   i_elev = elevindex(noelev)
   write(*,*) 'ELEVNUMBER ',i_elev,elevindex(noelev)
   if(i_elev .lt. 10) then
      write(elevname,1111) i_elev
      write(elevnamehow,1112) i_elev
      write(elevnamewhat,1113) i_elev
      write(elevnamewhere,1114) i_elev
   else
      write(elevname,1121) i_elev
      write(elevnamehow,1122) i_elev
      write(elevnamewhat,1123) i_elev
      write(elevnamewhere,1124) i_elev
   end if
   
   write(*,*) 'DATSET (elevation) ',trim(elevname)
   write(*,*) 'DATSET (elevation) ',trim(elevnamehow)
   write(*,*) 'DATSET (elevation) ',trim(elevnamewhat)
   write(*,*) 'DATSET (elevation) ',trim(elevnamewhere)
   

   ! Get information about number of datasets and quality fields in the file
   datasets    = 0
   qualitysets = 0
   call read_hdf5_elevationinfo(filename,trim(elevname),datasets,qualitysets)
   
   write(*,*) 'SETS ',datasets,qualitysets

   call read_hdf5_attribute_real(filename,trim(elevnamewhere),"elangle", dim, zelev)
   write(*,*) 'xsize 1: ',xsize, ysize, xsize1, ysize1
   call read_hdf5_attribute_int (filename,trim(elevnamewhere),"nbins", dim, xsize)
   call read_hdf5_attribute_int (filename,trim(elevnamewhere),"nrays", dim, ysize)
   write(*,*) 'xsize 2: ',xsize, ysize, xsize1, ysize1
   call read_hdf5_attribute_real(filename,trim(elevnamewhere),"rscale", dim, xscale)
   call read_hdf5_attribute_real(filename,trim(elevnamewhere),"rstart", dim, ystart)

   
   ! For calculation of the radar constant
   call read_hdf5_attribute_real(filename,trim(elevnamehow),"pulsewidth", dim, pulsewidth)
   call read_hdf5_attribute_real(filename,trim(elevnamehow),"wavelength", dim, wavelength)
   call read_hdf5_attribute_real(filename,trim(elevnamehow),"antgain", dim, antennagain)
   call read_hdf5_attribute_real(filename,trim(elevnamehow),"sensitivity", dim, sensitivity)
!   call read_hdf5_attribute_real(filename,trim(elevnamehow),"beamwidth", dim, beamwidth)

   radconstant = 10*log10((2.025*2**14*log(2.)*wavelength**2)/ &
    & (pi**5*1E-23*cspeed*power*beamwidth**2*pulsewidth*0.93)) &
    & -2*antennagain+2*radomeloss

   write(*,*) 'CONSTANT ', wmoid, radconstant, wavelength,beamwidth,pulsewidth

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

   elevation_date  = startyear*10000+startmonth*100+startday
   elevation_time = starthour*10000+startminute*100+startsecond

   ! The observation date and time can be given at different places in the HDF5 file
!Ridal: Temporary removal of this if-statement
!   if(obsdate == 0 .and. noelev == 1) then
      obsdate  = elevation_date
      obstime  = elevation_time
      write(batout,*) 'OBSTIME :',obsdate,obstime
!   endif

! Now taken care of at the very start!!
   ! Let the size of the lowest elevation define the grid
!   if(noelev == 1) then
!      xsize1  = xsize
!      ysize1  = ysize
!      xscale1 = xscale
!      xsize1  = 40
!      ysize1  = 120
!      xscale1 = 6000
!   endif

   WRITE(batout,*) '  '
   WRITE(batout,*) '**** ELEVATION :  ', zelev, xsize, ysize, xsize1, ysize1, xscale

   ! Initialize the buffer arrays in case the in files only 
   ! contains one parameter
   bufferarray_dbz = RABSO
   bufferarray_vr  = RABSO
   bufferarray_qc  = 1

   ! Read the quantity specific parameters and data
   ! -----------------------------------------------
   ! Assuming less than 10 datasets (quantities)
   do noquant=1,datasets
      if(i_elev .lt. 10) then
         write(groupname,1115) i_elev,noquant
         write(groupnamewhat,1116) i_elev,noquant
         write(groupnamewhere,1117) i_elev,noquant
      else
         write(groupname,1125) i_elev,noquant
         write(groupnamewhat,1126) i_elev,noquant
         write(groupnamewhere,1127) i_elev,noquant
      endif
      
      write(*,*) 'GROUPNAME ',trim(groupname)
      write(*,*) 'GROUPNAME ',trim(groupnamewhat)
      write(*,*) 'GROUPNAME ',trim(groupnamewhere)
      write(*,*) 'NOELEV    ',noelev
      
      
      call read_hdf5_attribute_str (filename,trim(groupnamewhat),"quantity",  dim, quantity)
      
      
      if(quantity(1:4) .eq. "DBZH") then
         
         if (allocated(tmpdata)) deallocate(tmpdata)
         allocate(tmpdata(xsize,ysize))
         
         write(*,*) 'Tmp quantity : ',quantity(1:4)
         write(*,*) 'Tmp angle : ',zelev

         call read_hdf5_attribute_real(filename,trim(groupnamewhat),"gain",      dim, alpha_dbz)
         call read_hdf5_attribute_real(filename,trim(groupnamewhat),"offset",    dim, beta_dbz)
!         call read_hdf5_attribute_int(filename,"how","doppler",            dim, tmpdoppler)
         call read_hdf5_attribute_real(filename,trim(groupnamewhat),"nodata",    dim, nodata_dbz)
         call read_hdf5_attribute_real(filename,trim(groupnamewhat),"undetect",  dim, undetect_dbz)

!        write(batout,*) 'nodata_dbz = ',nodata_dbz,' undetect_dbz = ',undetect_dbz
!        MDA: This should be encapsulated with a directive! 
         call read_hdf5_2d_integer(filename,trim(groupname),"data",xsize,ysize,tmpdata)
!         call read_hdf5_2d_image(filename,trim(groupname),"data",xsize,ysize,tmpdata)
         
         ! Fill the buffer array
!         bufferarray_dbz = nodata_dbz
         do jj=1,ysize
            do ii=1,xsize
               bufferarray_dbz((jj-1)*xsize1+ii) = tmpdata(ii,jj)
            enddo
         enddo

      elseif(quantity(1:4) .eq. "VRAD") then
         if (allocated(tmpdata)) deallocate(tmpdata)
         allocate(tmpdata(xsize,ysize))

         zdoppler=1.
         
         write(*,*) 'Tmp quantity : ',quantity(1:4)
         write(*,*) 'Tmp angle : ',zelev

           
         ! Read the quantity specific parameters and data
         call read_hdf5_attribute_real(filename,trim(groupnamewhat),"gain",      dim, alpha_vr)
         call read_hdf5_attribute_real(filename,trim(groupnamewhat),"offset",    dim, beta_vr)
!         call read_hdf5_attribute_int(filename,"how","doppler",            dim, tmpdoppler)
         call read_hdf5_attribute_real(filename,trim(groupnamewhat),"nodata",    dim, nodata_vr)
         call read_hdf5_attribute_real(filename,trim(groupnamewhat),"undetect",  dim, undetect_vr)
         
!        write(batout,*) 'nodata_vr = ',nodata_vr,' undetect_vr = ',undetect_vr
         
         call read_hdf5_2d_integer(filename,trim(groupname),"data",xsize,ysize,tmpdata)
!         call read_hdf5_2d_image(filename,trim(groupname),"data",xsize,ysize,tmpdata)

         ! Fill the buffer array
!         bufferarray_vr = nodata_vr
         do jj=1,ysize
            do ii=1,xsize
               bufferarray_vr((jj-1)*xsize1+ii) = tmpdata(ii,jj)
!               write(BATOUT,*) 'TMPDATA: ',tmpdata(ii,jj),ii,jj
            enddo
         enddo
      endif

   enddo  ! Noquant


   ! Read the quality information and translate inot MF-flag values
   ! ---------------------------------------------------------------
   if (allocated(tmpdata)) deallocate(tmpdata)
   allocate(tmpdata(xsize,ysize))

   ! Assuming less than 10 quality indecies
   if(qualitysets > 0) then
      do noquality=1,qualitysets
         if(i_elev .lt. 10) then
            write(groupname,1135) i_elev,noquality
            write(groupnamehow,1136) i_elev,noquality
         else
            write(groupname,1145) i_elev,noquality
            write(groupnamehow,1146) i_elev,noquality
         endif


        ! Currently we assumue that all the information we need (all flags) 
        ! are collected in quality index 1
        if(noquality == 1) then
           call read_hdf5_2d_integer(filename,trim(groupname),"data",xsize,ysize,tmpdata)
           ! To get the restore threshold we need to read the how-group for the dataset
           !call read_hdf5_attribute_str (filename,trim(groupnamehow),"task_args",  dim, qualityargs)

           restorethresh=108 ! Should be read from qualityargs

           ! Fill the quality array
           do jj=1,ysize
              do ii=1,xsize
                if(tmpdata(ii,jj)<restorethresh) then
                    if( bufferarray_dbz((jj-1)*xsize1+ii)>4) then
                       bufferarray_qc((jj-1)*xsize1+ii) = 8
                    else
                       bufferarray_qc((jj-1)*xsize1+ii) = 0
                    endif
                 else
                    bufferarray_qc((jj-1)*xsize1+ii) = 1
                 endif
              enddo
           enddo
        endif
      enddo ! noquality
   else
      ! If there is no quality flags all data below 4 (scaled values) are 
      ! considered clear sky. All other data is rain
      do jj=1,ysize
         do ii=1,xsize
            if( bufferarray_dbz((jj-1)*xsize1+ii)>4) then
               bufferarray_qc((jj-1)*xsize1+ii) = 8
            else
               bufferarray_qc((jj-1)*xsize1+ii) = 0
            endif
         enddo
      enddo
   endif

   IF ((wmoid==6194).or.(wmoid==6103).or.(wmoid==6173).or.(wmoid==6034).or.(wmoid==6096)) THEN
     call read_hdf5_attribute_real(filename,"how","unambiguousvelocity", dim, unambigvelo)
     alpha_vr=real(unambigvelo/127.0,kind=jprb)
     beta_vr=real((-128.0/127.0)*unambigvelo,kind=jprb)  
     write(batout,*) 'alpha_vr = ',alpha_vr,' beta_vr = ',beta_vr
   ENDIF 

   iobs=0 ; iw=0

   ! Translate the flag values to MF-flag values
   ! Currently assumes that all data are ok
!   vf_dbz=0
!   vf_vr=0

   do nray=1,ysize
      do nbin=1,xsize
!         iobs=iobs+1 ; inlv=0
         iobs=nbin+(nray-1)*xsize1 ; inlv=0   

         ! For the lowest elevation
         IF (noelev == 1) THEN
            zazim(iobs) = nray * 360./ysize *RPI/180.  ! Azimuth in rad
            zdist(iobs) = nbin * xscale * cos(zelev*RPI/180)
            
            zalt   = RA + zdist(iobs) * sin(zelev*RADIANS) + (zdist(iobs)**2)/2./rae ! alt. du centre Terre
            zlat   = asin(sin(vlat0*RADIANS) * cos(zdist(iobs)/zalt) + &
                 &   cos(vlat0*RADIANS)*sin(zdist(iobs)/zalt)*cos(zazim(iobs)))/RADIANS
            zlon   = vlon0 + atan2(sin(zazim(iobs))*sin(zdist(iobs)/zalt)*cos(vlat0*RADIANS), &
                 &   cos(zdist(iobs)/zalt)-sin(vlat0*RADIANS)*sin(zlat*RADIANS))/RADIANS
        
            ztent(iobs,NCILAT)= zlat 
            ztent(iobs,NCILON)= zlon 
            ztent(iobs,NCIOTP)= 13
            ztent(iobs,NCIRFL)= 11111
            ztent(iobs,NCIOCH)= 2
            ztent(iobs,NCIALT)= stahgt        ! Station height
            ztent(iobs,NCIDAT)= obsdate       ! Observation date
            ztent(iobs,NCIETM)= obstime       ! Observation time
!            ztent(iobs,NCIRLN)= ktdlst(1)     ! type de codage bufr
        
            zdist(iobs) = zdist(iobs)**2      ! To be consistent with later use
            i0=3 * (nb_elev * (iobs-1)) + 1
            i1=3 * nb_elev * iobs
            ztwag(i0:i1,5) = zazim(iobs)*180./RPI ! azimuth in deg
            ztwag(i0:i1,9) = sqrt(zdist(iobs))    ! distance horizontale du point
            ztwag(i0:i1,10)= polarisation         ! polarisation
            ztwag(i0:i1,11)= anaprop              ! anaprop
        
         ELSE
            ! For all other elevations, only the altitude changes.
	    ! The data is set incase it is missing for the lowest elevation

            ztent(iobs,NCIDAT)= obsdate       ! Observation date
            ztent(iobs,NCIETM)= obstime       ! Observation time

            zalt = RA + sqrt(zdist(iobs)) * sin(zelev*RADIANS) + (zdist(iobs))/2./rae ! alt. du centre Terre
         ENDIF
     

         vt_dbz = bufferarray_dbz(iobs)
         vt_vr  = bufferarray_vr(iobs)
         vf_dbz = bufferarray_qc(iobs)
         vf_vr  = bufferarray_qc(iobs)


! Reflectivity
!         zthreshold = sensitivity - radconstant + 20.0*log10(sqrt(zdist(iobs))/1000.)

         iw=3 * ((noelev-1) + nb_elev * (iobs-1)) + 1

         if ((sqrt(zdist(iobs)) <= reflmaxdist) .and. &
              &   (vt_dbz /= RABSO) .and.             &
              &   (vt_dbz /= nodata_dbz) .and.        &
              &   ((vf_dbz < 1.).or.(vf_dbz > 6.)))then
            inlv=inlv+1
            ztwag(iw,4) = vt_dbz*alpha_dbz + beta_dbz
         endif
         ztwag(iw,8) = vf_dbz
         ztwag(iw,1) = 192
         ztwag(iw,2) = zelev                                ! elevation du point
         ztwag(iw,3) = zalt - RA + stahgt                   ! Pixel height
         ztwag(iw,12)= elevation_time

! Add a relative humidity wagon for each reflectivity obs
         iw=3 * ((noelev-1) + nb_elev * (iobs-1)) + 2

         if ((sqrt(zdist(iobs)) <= reflmaxdist) .and. &
              &   (vt_dbz /= RABSO) .and.             &
              &   (vt_dbz /= nodata_dbz) .and.        &
              &   ((vf_dbz < 1.).or.(vf_dbz > 6.)))then
            ztwag(iw,4) = 0.
            inlv = inlv + 1
         endif
         ztwag(iw,1) = 29
         ztwag(iw,2) = zelev                             ! elevation du point
         ztwag(iw,3) = 100000
         ztwag(iw,8) = vf_dbz
         ztwag(iw,12)= elevation_time

! Radial wind
         iw = 3 * ((noelev-1) + nb_elev * (iobs-1)) + 3

         IF (nint(zdoppler) == 1 .and.                    &
              &  (vt_vr /= RABSO) .and.                   &
!              &  (vt_vr /= nodata_vr) .and.               &
!              &  (vt_vr /= undetect_vr) .and.             &
              &  (vt_vr > 1) .and.               &
              &  (vt_vr < 254) .and.             &
!              &  ((vf_vr < 1.) .or. (vf_vr > 6.)) .and.     &
!              &  (vf_vr > 6.) .and.     &
              &  (sqrt(zdist(iobs)) <= radvmaxdist) .and. &
              &  (zelev <= radvmaxelev)) THEN

            ztwag(iw,4) = -(vt_vr*alpha_vr + beta_vr) 
!           write(batout,*) 'ztwag(iw,4)= ',ztwag(iw,4), vt_vr, alpha_vr, beta_vr
!             if(iobs == 50) write(batout,*) 'WINDOBS : ',vt,vt*windgain + windoffset
            inlv=inlv+1
         ENDIF
         ztwag(iw,8) = vf_vr
         ztwag(iw,1) = 195
         ztwag(iw,2) = zelev                                ! elevation du point
         ztwag(iw,3) = zalt - RA + stahgt                   ! Pixel height
         ztwag(iw,12)= elevation_time

         ztent(iobs,NCINLV)=ztent(iobs,NCINLV)+inlv

      enddo ! nbin
   enddo ! nray


enddo  ! Next elevation


!* Compactage
!-------------
kobs0 = kobs; kw0=kw
DO i= 1, nb_obs
   IF ( ztent(i,NCINLV) > 0) THEN
     kobs=kobs+1
     zent(kobs,:) = ztent(i,:)
!     write(batout,*) 'WMOID ',wmoid,kobs,i,size(clsid)
!     write(batout,*) '      ',clsid(kobs)
     WRITE(clsid(kobs),'(3x,i5.5)') wmoid ! idicatif WMO
     inlv = 0
     DO j=1,nb_elev*3
       iw = (j-1)+3*(nb_elev*(i-1))+1
       IF ( ztwag(iw,4) /= RABSO ) THEN
         kw=kw+1
         zwagon(kw,:) = ztwag(iw,:)
         inlv = inlv+1
!         if (ztwag(iw,1) == 195) write(batout,*) 'ZALT: ',ztwag(iw,3),inlv,RA,stahgt
       ENDIF
     ENDDO
     IF (ztent(i,NCINLV) /= inlv) &
     &  WRITE(batout,*) "!!!!!! iobs:",i," NCINLV:",ztent(i,NCINLV)," inb:",inlv
  ENDIF
ENDDO
! decompte final des obs et des wagons

WRITE(batout,*) " "
WRITE(batout,*) "-  DECOMPTE FINAL:"
WRITE(batout,*) "nb_obs/elevation       = ",nb_obs
WRITE(batout,*) "nombre de wagons       = ",kw - kw0
WRITE(batout,*) "nombre de wagons total = ",kw
WRITE(batout,*) "nbre d'obs             = ",kobs-kobs0
WRITE(batout,*) "nbre d'obs total       = ",kobs
WRITE(batout,*) "nbre de radars total   = ",JPXRADS


! Deallocate arrays
if (allocated(ztent)) deallocate (ztent)
if (allocated(ztwag)) deallocate (ztwag)
!if (allocated(zdist)) deallocate(zdist)
!if (allocated(zazim)) deallocate(zazim)
!if (allocated(bufferarray_dbz)) deallocate(bufferarray_dbz)
!if (allocated(bufferarray_vr)) deallocate(bufferarray_vr)
!if (allocated(bufferarray_qc)) deallocate(bufferarray_qc)
!if (allocated(tmpdata)) deallocate(tmpdata)


WRITE(batout,*)

IF (lhook) CALL Dr_Hook('RADAR',1,zhook_handle)

RETURN

! - 7 - formats
!---------------------------------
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

1135 format('dataset',i1.0,'/quality',i1.0)
1136 format('dataset',i1.0,'/quality',i1.0,'/how')
  
1145 format('dataset',i2.0,'/quality',i1.0)
1146 format('dataset',i2.0,'/quality',i1.0,'/how')

11111 format(i5)
11112 format(a)


END SUBROUTINE bator_lhdf5_radar


subroutine read_hdf5_2d_integer(filename,groupname,dsetname,nlons,nlats,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: error
  integer          :: nlats,nlons
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: dsetname 

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: dspace_id ! Dataspace identifier 
  INTEGER(HID_T) :: type_id   ! Datatype identifier 
  INTEGER(HSIZE_T), DIMENSION(2) :: ddims    ! Data dimension sizes 
  INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes

!  integer,  dimension(nlons,nlats) :: datafield_tmp
  integer(KIND=jpim),  dimension(nlons,nlats) :: datafield 
! integer(KIND=4),  dimension(nlons,nlats) :: datafield 


  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5dopen_f (group_id, dsetname, dset_id, error) 

  ! Get field dimensions
  CALL h5dget_space_f (dset_id, dspace_id, error)
  CALL h5sget_simple_extent_dims_f (dspace_id, ddims, dmaxdims, error)

  if(ddims(1)/=nlons) then
     write(6,*) 'Number of longitudes does not agree in read emissivities'
     write(6,*) 'numLons=',ddims(1),'  nlons=',nlons
     stop
  endif

  if(ddims(2)/=nlats) then
     write(6,*) 'Number of latitudes does not agree in read emissivities'
     write(6,*) 'numLats=',ddims(2),'  nlats=',nlats
     stop
  endif

  CALL H5dget_type_f(dset_id,type_id,error) !Dahlbom Probe the exact specifications of the integer

  ! Read the dataset
!  CALL h5dread_f (dset_id, type_id, datafield, ddims, error) !Dahlbom Use probed value instead of hardcoding
! write(6,*) 'error = ',error
! write(6,*) 'datafield = ',datafield
 CALL h5dread_f (dset_id, H5T_NATIVE_INTEGER, datafield, ddims, error)
!  CALL h5dread_f (dset_id, H5T_STD_I16LE, datafield, ddims, error)
!  CALL h5dread_f (dset_id, H5T_STD_U8LE, datafield, ddims, error)

!  write(6,*) 'DATAFIELD (integer)', datafield(1,1), datafield(1000,1000)


end subroutine read_hdf5_2d_integer

!subroutine read_hdf5_2d_image(filename,groupname,dsetname,nlons,nlats,datafield)
!
!
!   USE HDF5 ! This module contains all necessary modules
!   USE H5IM ! Except these
!
!   
!   implicit none
!
!   integer           :: nlats,nlons,error,level
!   character(len=*)  :: filename
!   character(len=*)  :: groupname
!   character(len=*)  :: dsetname
!
!   character(len=20)  :: subgroupname
!
!   INTEGER(HID_T) :: file_id   ! File identifier
!   INTEGER(HID_T) :: group_id,group_id2  ! Group identifier
!   INTEGER(HID_T) :: dset_id   ! Dataset identifier
!   INTEGER(HID_T) :: dspace_id ! Dataspace identifier
!   INTEGER(HSIZE_T), DIMENSION(2) :: ddims    ! Data dimension sizes
!   INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes
!   INTEGER :: classtype,rank,type
!   INTEGER(HSSIZE_T) :: npoints
!   INTEGER(HID_T) :: creation_prp
!   INTEGER(KIND=4), dimension(nlons,nlats) :: datafield
!!  INTEGER(KIND=jpim), dimension(nlons,nlats) :: datafield
!!  INTEGER*4, dimension(nlons,nlats) :: datafield
!
!     
!   ! Initialize FORTRAN predefined datatypes
!   CALL h5open_f (error)
!!  write(batout,*) 'h5open_f = ',error
!
!   ! Open an existing file, group and dataset
!   CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error)
!!  write(batout,*) 'h5fopen_f = ',error
!   CALL h5gopen_f (file_id, groupname, group_id, error)
!!  write(batout,*) 'h5gopen_f = ',error
!   CALL h5dopen_f (group_id, dsetname, dset_id, error)
!!  write(batout,*) 'h5dopen_f = ',error
!
!   ! Get field dimensions and check them towards the arguments
!   CALL h5dget_space_f (dset_id, dspace_id, error)
!!  write(batout,*) 'h5dget_space_f = ',error
!
!   CALL h5sget_simple_extent_dims_f (dspace_id, ddims, dmaxdims, error)
!!  write(batout,*) 'h5sget_simple_extent_f = ',error
!
!   if(ddims(1)/=nlons) then
!     write(6,*) 'Number of longitudes does not agree in read emissivities'
!     write(6,*) 'numLons=',ddims(1),'  nlons=',nlons
!     stop
!   endif
!
!
!
!    if(ddims(2)/=nlats) then
!       write(6,*) 'Number of latitudes does not agree in read emissivities'
!       write(6,*) 'numLats=',ddims(2),'  nlats=',nlats
!       stop
!    endif
!     write(subgroupname,1214) groupname,dsetname
!     1214   format('/',A,'/',A)
!!  write(batout,*) 'subgroupname = ',subgroupname
!   CALL h5imread_image_f (dset_id, subgroupname, datafield, error)
!!  write(batout,*) 'h5imread_image_f  = ',error
!!  write(batout,*) 'datafield = ',datafield
!
!end subroutine read_hdf5_2d_image


subroutine read_hdf5_1d_real(filename,groupname,dsetname,ndata,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: ndata,error
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: dsetname

  INTEGER(HID_T)   :: file_id   ! File identifier 
  INTEGER(HID_T)   :: group_id  ! Group identifier
  INTEGER(HID_T)   :: dset_id   ! Dataset identifier  
  INTEGER(HID_T)   :: dspace_id ! Dataspace identifier 
  INTEGER(HSIZE_T),dimension(1) :: ddims    ! Data dimension sizes 
  INTEGER(HSIZE_T),dimension(1) :: dmaxdims ! Max. data dimension sizes

  real, dimension(ndata) :: datafield 



  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5dopen_f (group_id, dsetname, dset_id, error) 

  ! Get field dimensions
  CALL h5dget_space_f (dset_id, dspace_id, error)
  CALL h5sget_simple_extent_dims_f (dspace_id, ddims, dmaxdims, error)


!  write(6,*)'CIMSS dimensions',ddims(1),ddims(2),nlons,nlats

  if(ddims(1)/=ndata) then
     write(6,*) 'Number of longitudes does not agree in read emissivities'
     write(6,*) 'numLons=',ddims(1),'  ndata=',ndata
     stop
  endif


  ! Read the dataset
  CALL h5dread_f (dset_id, H5T_NATIVE_REAL, datafield, ddims, error)
!  CALL h5dread_f (dset_id, H5T_IEEE_F64LE, datafield, ddims, error)

!  write(6,*) 'DATAFIELD (real)', datafield(1), datafield(ddims)

end subroutine read_hdf5_1d_real



subroutine read_hdf5_2d_real(filename,groupname,dsetname,nlons,nlats,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: error
  integer          :: nlats,nlons
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: dsetname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: dspace_id ! Dataspace identifier 
  INTEGER(HSIZE_T), DIMENSION(2) :: ddims    ! Data dimension sizes 
  INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes

  real, dimension(nlons,nlats) :: datafield 



  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5dopen_f (group_id, dsetname, dset_id, error) 

  ! Get field dimensions
  CALL h5dget_space_f (dset_id, dspace_id, error)
  CALL h5sget_simple_extent_dims_f (dspace_id, ddims, dmaxdims, error)


  write(6,*)'Dimensions',ddims(1),ddims(2),nlons,nlats

  if(ddims(1)/=nlons) then
     write(6,*) 'Number of longitudes does not agree in read emissivities'
     write(6,*) 'numLons=',ddims(1),'  nlons=',nlons
     stop
  endif

!  if(ddims(2)/=nlats) then
!     write(6,*) 'Number of latitudes does not agree in read emissivities'
!     write(6,*) 'numLats=',ddims(2),'  nlats=',nlats
!     stop
!  endif

  ! Read the dataset
  CALL h5dread_f (dset_id, H5T_NATIVE_REAL, datafield, ddims, error)
!  CALL h5dread_f (dset_id, H5T_IEEE_F64LE, datafield, ddims, error)

!  write(6,*) 'DATAFIELD (real)', datafield(1,1), datafield(ddims(1),ddims(2))

end subroutine read_hdf5_2d_real





subroutine read_hdf5_3d_real(filename,groupname,dsetname,nlons,nlats,ndata,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: nlats,nlons,ndata,error
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: dsetname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: dspace_id ! Dataspace identifier 
  INTEGER(HSIZE_T), DIMENSION(3) :: ddims    ! Data dimension sizes 
  INTEGER(HSIZE_T), DIMENSION(3) :: dmaxdims ! Max. data dimension sizes

  real, dimension(ndata,nlons,nlats) :: datafield 



  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5dopen_f (group_id, dsetname, dset_id, error) 

  ! Get field dimensions
  CALL h5dget_space_f (dset_id, dspace_id, error)
  CALL h5sget_simple_extent_dims_f (dspace_id, ddims, dmaxdims, error)


!  write(6,*)'CIMSS dimensions',ddims(2),ddims(3),nlons,nlats

  if(ddims(2)/=nlons) then
     write(6,*) 'Number of longitudes does not agree in read emissivities'
     write(6,*) 'numLons=',ddims(2),'  nlons=',nlons
     stop
  endif

  if(ddims(3)/=nlats) then
     write(6,*) 'Number of latitudes does not agree in read emissivities'
     write(6,*) 'numLats=',ddims(3),'  nlats=',nlats
     stop
  endif

  ! Read the dataset
  CALL h5dread_f (dset_id, H5T_NATIVE_REAL, datafield, ddims, error)
!  CALL h5dread_f (dset_id, H5T_IEEE_F64LE, datafield, ddims, error)

!  write(6,*) 'DATAFIELD (real)', datafield(1,1), datafield(ddims(1),ddims(2))

end subroutine read_hdf5_3d_real




subroutine read_hdf5_attribute_real(filename,groupname,attrname,dim,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: error,dim
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: attrname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: dspace_id ! Dataspace identifier 
  INTEGER(HID_T) :: attr_id   ! Attribute identifier 
  INTEGER(HID_T) :: type_id   ! Datatype identifier 
  INTEGER(HSIZE_T), DIMENSION(dim) :: ddims    ! Data dimension sizes 
!  INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes


  real(KIND=jprb) :: datafield 
!  real :: datafield1 

  ddims(1)=1

  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

! write(batout,*) 'error from h5open_f = ',error 
   
  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
! write(batout,*) 'error from h5fopen_f = ',error 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
! write(batout,*) 'error from h5gopen_f = ',error 
  CALL h5aopen_name_f (group_id, attrname, attr_id, error) 
! write(batout,*) 'error from h5aopen_f = ',error 
  CALL H5Aget_type_f(attr_id,type_id,error)

! write(batout,*) 'error from h5aget_type_f = ',error 
  ! Read the attribute
  CALL h5aread_f (attr_id, type_id, datafield, ddims, error) !Dahlbom Use probed value instead of hardcoding
! CALL h5aread_f (attr_id, type_id, datafield1, ddims, error)
! write(batout,*) 'error from h5aread_f = ',error 
! CALL h5aread_f (attr_id, H5T_NATIVE_REAL, datafield1, ddims, error)
! write(batout,*) 'datafield in read_hdf5_attribute_real = ',datafield
! datafield = datafield1
end subroutine read_hdf5_attribute_real


subroutine read_hdf5_attribute_int(filename,groupname,attrname,dim,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: error,dim
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: attrname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: dspace_id ! Dataspace identifier 
  INTEGER(HID_T) :: attr_id   ! Attribute identifier 
  INTEGER(HID_T) :: type_id   ! Datatype identifier 
  INTEGER(HSIZE_T), DIMENSION(dim) :: ddims    ! Data dimension sizes
!  INTEGER :: ddims    ! Data dimension sizes 
!  INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes

!  integer, dimension(dim) :: datafield 
  integer :: datafield 

  ddims(1)=1
  
  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5aopen_name_f (group_id, attrname, attr_id, error) 

  CALL H5Aget_type_f(attr_id,type_id,error)

  ! Read the attribute
!  CALL h5aread_f (attr_id, type_id, datafield, ddims, error) 
  CALL h5aread_f (attr_id, H5T_NATIVE_INTEGER, datafield, ddims, error)

!  datafild=40
!  write(batout,*) 'ATTR_INT : ',ddims, datafield

end subroutine read_hdf5_attribute_int


subroutine read_hdf5_attribute_str(filename,groupname,attrname,dim,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: error,dim
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: attrname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: aspace_id ! Attribute space identifier 
  INTEGER(HID_T) :: attr_id   ! Attribute identifier 
  INTEGER(HID_T) :: type_id   ! Datatype identifier 
  INTEGER(HSIZE_T), DIMENSION(dim) :: ddims    ! Data dimension sizes 
!  INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes

  character(len=*) :: datafield 


  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5aopen_name_f (group_id, attrname, attr_id, error) 

  CALL h5aget_space_f (attr_id, aspace_id, error)
  CALL H5Aget_type_f(attr_id,type_id,error)


  ! Read the attribute
  CALL h5aread_f (attr_id, type_id, datafield, ddims, error) !Dahlbom Use probed value instead of hardcoding


end subroutine read_hdf5_attribute_str



subroutine read_hdf5_elevationinfo(filename,groupname,sets,qualitysets)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: error, datacount, qualitycount
  character(len=*) :: filename
  character(len=*) :: groupname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier

  INTEGER(HID_T) :: storage_type             ! Type of storage for links in group:
  INTEGER(HID_T) :: nlinks                   ! Number of links in group
  INTEGER(HID_T) :: max_corder               ! Current maximum creation order value for group

  character(len=20) :: objname
  character(len=4)  :: namecheck
  integer(HID_T)    :: nmembers,idx, obj_type
  integer(HID_T)    :: sets, qualitysets, datano, qualityno


  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 

!  CALL h5gget_info_f(group_id, storage_type, nlinks, max_corder, error)
  CALL h5gn_members_f(file_id, groupname, nmembers, error)

!  write(6,*) 'HDF_INFO ',storage_type, nlinks, max_corder
  write(6,*) 'HDF_INFO ', nmembers

  datacount    = 0
  qualitycount = 0

  do idx=0,nmembers-1
     CALL h5gget_obj_info_idx_f(file_id, groupname, idx, objname, obj_type, error)

     WRITE(batout,*) objname

     read(objname(1:4),1110) namecheck
     
     if(namecheck .eq. 'data') then
        datacount=datacount + 1
     endif
     if(namecheck .eq. 'qual') then
        qualitycount=qualitycount + 1
     endif
  enddo

  sets        = datacount
  qualitysets = qualitycount
  
  write(*,*) 'OBJNAME ',sets, qualitysets

1110 format(a)


end subroutine read_hdf5_elevationinfo

#endif

END MODULE BATOR_DECODHDF5_MOD
