program get_airs_odb
!-------------------------------------------------------------------------------
!
! Description:
!   Reads AIRS data from ODB and outputs data in binary files for later use.
!
! Method:
!   The data are retrieved separately for each ODB pool (this is to
!   avoid excessive memory usage). 
!
! Author : Jonathan Smith
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   20030425  Jonathan Smith, based on : 
!                         x_odb_ibm.f90 from Graeme Kelly & 
!                         get_amv_odb.F90 by Neils Bormann
! 1.1        20030717  Jonathan Smith removed several print statements
! 1.1?       20040309  Sami Saarinen : USE odb_module instead of odb & odbutil
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

  USE odb_module

  IMPLICIT NONE
! Parameters:
!-----------------
  CHARACTER(LEN=30), PARAMETER   ::  view = 'airs',   &  ! ODB view
                                     view_date = 'odb_info', & ! view for date only 
                                     view_flag = 'airs_flag'           ! view for flags 
                                         
  INTEGER, PARAMETER    ::        &     ! Self-explanatory index pointers for ODB retrieval
    iexp_ver       = 1              ,&  ! experiment version id  (read just once)
    ian_date       = 2              ,&  ! analysis date          (  "    "    " )
    ian_time       = 3              ,&  !    "     time          (  "    "    " )
    ilat           = 1              ,&  ! per fov data   (order defined by data in "view") 
    ilon           = 2              ,&  
    ichannels      = 3              ,&      
    isolar_zen     = 4              ,&
    iscan_ang      = 5              ,&
    itime          = 6              ,&
    iland_sea      = 7              ,&
    idate          = 8              ,&
    ichan_id       = 9              ,&  ! start of per channel data
    iradiance      = 10             ,&
    ifg_depar      = 11             ,&
    ian_depar      = 12             ,&
    icloud_trip    = 13             ,&
    ibias          = 14             ,&
    iactive        = 1              ,&  ! start of flag positions (per fov)
    ipassive       = 2              ,&  !    (order defined in "view_flag")
    irejected      = 3              ,&
    iblacklisted   = 4              ,&
    irdb_rejected  = 5              ,&
    idat_redundant = 6              ,&
    ilev_redundant = 7              ,&
    iduplicate     = 8              ,&
    iredundant     = 9              ,&
    ivarqc         = 10             ,&
    ifg            = 11      
    
  INTEGER, PARAMETER :: nchan   = 324  ,&  ! number of AIRS channels
                        too_few = 300  ,&  ! minimum acceptable 
                        outfile = 20       ! id for output file

  REAL, PARAMETER    :: pi=3.141592653589793
  REAL, PARAMETER    :: rad2deg = 180. / pi      !to convert from radians to degrees

!Local variables 
  REAL (KIND=8), allocatable :: data8(:,:)   ! real8 from ODB 
  REAL         , allocatable :: data4(:,:)   ! copy in default real to store
  REAL :: slat, slat_n                       ! two check latitudes 
  REAL(KIND=8) :: expver, an_date,     &  ! basic ODB info parameters as real, experiment id & analysis date  
                  date_dbl                   ! date of observation 

  INTEGER, ALLOCATABLE :: data_flag(:,:) ! ODB-array for flag info
  REAL(8), ALLOCATABLE :: zdata_flag(:,:) ! ODB-array for flag info
  INTEGER :: rc, handle, npools, pool, nrows, ncols, nra,     &  !ODB input variables 
              nrows_date, ncols_date, nrows_flag, ncols_flag, nra_flag
  INTEGER :: iobs, jobs, irec, nchans, next_fov
  INTEGER :: an_date_i, an_time  ! ODB analysis time parameters as integers 

  CHARACTER (LEN=256) :: airs_file           ! name for binary output file 
  CHARACTER (LEN=8)  :: cexpver              ! experiment version as characters 
  CHARACTER (LEN= 4) :: dbname   
  logical :: good_data

! Start of program
! ----------------

! open access to ODB 
  dbname = 'ECMA'
  npools = 0
print *, 'About to open ... ', dbname
  handle = ODB_open(dbname, 'READONLY', npools)
print *, 'opened with handle = ', handle
  rc = ODB_addview (handle, view)
print *, 'added ', view, ' with rc = ', rc
  rc = ODB_addview (handle, view_flag)
print *, 'added ', view_flag, ' with rc = ', rc
!get date from first pool in ODB 
  rc = ODB_addview (handle, view_date)
print *, 'added ', view_date, ' with rc = ', rc
  pool=1
  rc = ODB_select( handle, view_date, nrows_date, ncols_date, poolno=pool )
  allocate( data8(nrows_date,0:ncols_date) )     
  rc = ODB_get( handle, view_date, data8, nrows_date, poolno=pool )
  expver = data8(1,iexp_ver)
  WRITE( cexpver,'(A8)') expver           ! write to character variable 
  an_date = data8(1,ian_date)                                           
  an_date_i = NINT( an_date )                    ! real value used later 
  an_time = NINT( data8(1,ian_time) / 10000 )                                            
  rc = ODB_cancel(handle, view_date, poolno=pool)
  rc = ODB_swapout(handle, view_date, poolno=pool)
  deallocate(data8)

!open binary output file   
  WRITE( airs_file, '(A,A4,A1,i8.8,i2.2,A)') &          ! make up file name 
    'airs_data_',TRIM(ADJUSTL(cexpver)),'_', an_date_i, an_time, '.dat'
  print *, 'Opening output file = ', airs_file
  open (outfile, file = airs_file ,form = 'unformatted')         
  irec = 0
  
! loop over pools one at a time ( for all pools at once set poolno = -1)
  pools: do pool = 1, npools
    !get data 
    rc = ODB_select( handle, view, nrows, ncols, nra=nra, poolno=pool )
    allocate( data8(nra,0:ncols) )   
    allocate( data4(nra,0:ncols) )   
    rc = ODB_get( handle, view, data8, nrows, poolno=pool )
    data4(:,:) = REAL(data8(:,:),KIND=KIND(data4))
    !get flags 
    rc = ODB_select( handle, view_flag, nrows_flag, ncols_flag, nra=nra_flag, poolno=pool )
    print *, 'ODB pool selected', pool
    allocate(zdata_flag(nra_flag,0:ncols_flag) )   
    rc = ODB_get( handle, view_flag, zdata_flag, nrows_flag, poolno=pool )
    allocate( data_flag(nra_flag,ncols_flag) )   
    data_flag(1:nra_flag, 1:ncols_flag) = zdata_flag(1:nra_flag, 1:ncols_flag)
    deallocate(zdata_flag)

    !loop over each field of view in this pool 
    iobs=1 
    fovs: DO WHILE (iobs < nrows)  ! NOT NOW 324*200 )   ! was "nrows)" but just take first 200 fov or so from each pool 
      good_data = .true.              ! good data flag set 
      nchans = data4(iobs,ichannels)
      if (nchans > 0) then            !set up start of next fov (must increment by at least 1) 
        next_fov = iobs + nchans             
      else 
        next_fov = iobs + 1 
      end if 
      if (next_fov > nra+1) next_fov = nra + 1
      !first, check not too many or too few channels 
      checks: if (( nchans < too_few ) .or. ( nchans > nchan )) then 
        good_data = .false.
        print *,'WARNING: no write  nchans ',nchans
      else 
        !second, check latitude the same for all channels
        slat = data4(iobs,ilat)
        jobs = iobs + 1
        lat_check: DO WHILE ( good_data .and. (jobs < next_fov))   
           slat_n = data4(jobs,ilat)
           if( slat .ne. slat_n ) then 
             print *,'WARNING: no write inconsistant latitudes ', slat , slat_n, ' @ obs=', iobs, jobs 
             good_data = .false.
           end if     
           jobs = jobs + 1 
        END DO lat_check  
      end if checks
      !write out data if checks passed 
      if( good_data ) then
        !convert lat. & long. from radians to degrees
        data4(iobs, ilat) = data4(iobs, ilat) * rad2deg 
        data4(iobs, ilon) = data4(iobs, ilon) * rad2deg 
        date_dbl = data8(iobs, idate)                           ! need to keep date at double precision 
        write(outfile) date_dbl, data4( iobs, 1:iland_sea )     ! write "header" for this fov 
        channels : do jobs = iobs, iobs+nchans-1                ! write data & flags for each channel together
          write(outfile) data4( jobs, ichan_id:ibias ), data_flag( jobs, iactive:ifg )
        end do channels
        irec = irec + 1                                                                
      end if
      !set for next fov 
      iobs = next_fov  
    END DO fovs 
    
    !reset for next pool
    deallocate (data8, data4, data_flag)
    rc = ODB_cancel( handle, view, poolno=pool )
    rc = ODB_cancel( handle, view_flag, poolno=pool )
    rc = ODB_release( handle, poolno=pool )
  END DO pools

!close binary file and ODB access 
  rc = ODB_close (handle)
  print * ,' number of AIRS profiles = ',irec    
  close (outfile)

end program get_airs_odb
