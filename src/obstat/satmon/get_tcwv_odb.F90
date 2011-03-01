program get_tcwv_odb
!-------------------------------------------------------------------------------
!
! Description:
!   Reads TCWV data from ODB and outputs data in binary files for later use.
!
! Method:
!   The data are retrieved separately for each ODB pool (this is to
!   avoid excessive memory usage). 
!
! Author : Gerald van der Grijn (adapted version of get_airs_odb by Jonathan Smith)
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   20050221  Gerald van der Grijn 
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

  USE odb_module
  USE mpl_module

  IMPLICIT NONE
  
!===============================================================================
! External functions
!-------------------------------------------------------------------------------

! Parameters:
!-----------------
  CHARACTER(LEN=30), PARAMETER   ::  view = 'tcwv'            , &! ODB view
                                     view_info = 'odb_info'      ! view for date only 
                                         
  ! Self-explanatory index pointers for ODB retrieval
  !  Order defined by view_info (read just once)
  INTEGER, PARAMETER    ::     iexp_ver       = 1 ! experiment version id
  INTEGER, PARAMETER    ::     ian_date       = 2 ! analysis date
  INTEGER, PARAMETER    ::     ian_time       = 3 !    "     time

  INTEGER, PARAMETER    ::     idate          = 1
  INTEGER, PARAMETER    ::     itime          = 2
  INTEGER, PARAMETER    ::     isatid         = 3
  INTEGER, PARAMETER    ::     ilat           = 4
  INTEGER, PARAMETER    ::     ilon           = 5
  INTEGER, PARAMETER    ::     isurface       = 6
  INTEGER, PARAMETER    ::     iobsval        = 7
  INTEGER, PARAMETER    ::     ifgdep         = 8
  INTEGER, PARAMETER    ::     iandep         = 9
  INTEGER, PARAMETER    ::     ibcor          = 10
  INTEGER, PARAMETER    ::     iactive        = 11
  INTEGER, PARAMETER    ::     ipassive       = 12
  INTEGER, PARAMETER    ::     irejected      = 13
  INTEGER, PARAMETER    ::     iblacklisted   = 14
  INTEGER, PARAMETER    ::     irdb_rejected  = 15
  INTEGER, PARAMETER    ::     idat_redundant = 16
  INTEGER, PARAMETER    ::     ilev_redundant = 17
  INTEGER, PARAMETER    ::     iduplicate     = 18
  INTEGER, PARAMETER    ::     iredundant     = 19
  INTEGER, PARAMETER    ::     ivarqc         = 20
  INTEGER, PARAMETER    ::     ifg            = 21

  INTEGER, PARAMETER :: &
    nchans=1           ,& ! Number of channels per FOV is hardcoded to 1 for this routine
    iunit=60           ,&
    mxsat=32

  REAL, PARAMETER    :: pi=3.141592653589793
  REAL, PARAMETER    :: rad2deg = 180. / pi

! Local variables:
!-----------------

  REAL (KIND=8), ALLOCATABLE :: data8(:,:)        ! ODB-data array, need kind 8 for ODB to work
  REAL,          ALLOCATABLE :: data4(:,:)        ! copy in default real for storage					       
  REAL(KIND=8),  ALLOCATABLE :: data_info(:,:)    ! ODB-array for exp info

  INTEGER narg              ! Number of command line arguments
  INTEGER jsat              ! Number of satellites
  INTEGER dumsat
  INTEGER,DIMENSION(mxsat)  :: satellite=-999   ! Satellite IDs

  REAL :: slat, slat_n      ! Needed for latitude check 

  INTEGER                ::  &
    nrows                ,& ! Number of rows retrieved from ODB
    nrows_info           ,& ! Number of rows retrieved from ODB
    ncols                ,& ! Number of columns retrieved from ODB
    ncols_info           ,& ! Number of columns retrieved from ODB
    npools               ,& ! Number of pools in ODB
    poolno               ,& ! Number of pool currently in use
    handle                  ! ODB handle
  
  INTEGER rc,j,nra,irow,nra_info    ! Various other ODB-related variables
  
  INTEGER :: an_date, an_time                ! Analysis date and time
  REAL(KIND=8) :: expver,obs_date            ! Experiment ID and 'date of observation' from ODB in double precision
  CHARACTER(LEN=8) :: cexpver                ! Experiment ID as character
  
  INTEGER :: iobs, jobs, irec, next_fov
  
  CHARACTER(LEN=256)  :: tcwv_file(mxsat)    ! Name of output file
  CHARACTER(LEN=256)  :: carg                ! Command line arguments
  CHARACTER (LEN= 4) :: dbname
  
  logical :: good_data

!-------------------------------------------------------------------------------
! Begin of program get_tcwv_odb
! ------------------------------------------------------------------------------

!  Get satellite IDs to output
!--------------------------------------------------------------
narg=MPL_IARGC()

IF(narg == 0)THEN
  PRINT*, 'WARNING: Expects at least one SATID!'
  STOP
ENDIF

jsat=0
DO j=1,narg
  CALL MPL_getarg(j,carg)
  READ(carg,'(i4)') dumsat
  IF(ANY(satellite == dumsat))CYCLE
  jsat=jsat+1
  IF(jsat > mxsat)THEN
    PRINT*, 'Too many satellite IDs - can only handle ',mxsat
    PRINT*, 'Found at least ',jsat
    CALL EXIT(1)
  ENDIF
  satellite(jsat)=dumsat
ENDDO

PRINT*, 'Extracting TCWV info for satellite IDs ',satellite(1:jsat)

!----------------------------------------------
! Connect to ODB and define requests
!----------------------------------------------
dbname = 'ECMA'
npools = 0
handle = ODB_open(dbname, 'READONLY', npools)

!- static linking
rc = ODB_addview (handle, view)
rc = ODB_addview (handle, view_info)

!----------------------------------------------
! Get experiment info from ODB
!----------------------------------------------
rc = ODB_select(handle, view_info, nrows_info, ncols_info, poolno=1)
ALLOCATE(data_info(nrows_info,0:ncols_info))     
rc = ODB_get(handle,view_info,data_info,nrows_info,poolno=1)
rc = ODB_cancel(handle,view_info, poolno=1)
expver = data_info(1,iexp_ver)
WRITE(cexpver,'(A8)') expver
an_date = NINT(data_info(1,ian_date))
an_time = NINT(data_info(1,ian_time)/10000)                                            
rc = ODB_swapout(handle, view_info, poolno=1)
DEALLOCATE(data_info)

!----------------------------------------------
! Define names of output files and open output files
!----------------------------------------------
PRINT*,  'Output in...'
DO j=1,jsat
  WRITE( tcwv_file(j), '(A,i3.3,A1,A4,A1,i8.8,i2.2,A)') & 
    'tcwv_data_',satellite(j),'_',TRIM(ADJUSTL(cexpver)),'_',an_date,an_time,'.dat'
  PRINT*, 'Opening output file = ', tcwv_file(j)
  OPEN(UNIT=iunit+j,FILE=tcwv_file(j),FORM='UNFORMATTED')         
  irec = 0
ENDDO

!----------------------------------------------
! Loop through ODB pools and extract data
!----------------------------------------------
pools: DO poolno=1, npools
    PRINT*, poolno, npools
    rc = odb_select(handle,view,nrows,ncols,nra=nra, &
                    poolno=poolno)

    !----------------------------------------------
    ! Allocate memory and get data
    !----------------------------------------------
    IF(nrows < 1)THEN
      PRINT*, 'WARNING: No TCWV data in pool.'
      rc = odb_cancel(handle, TRIM(view), poolno=poolno)
!     rc = odb_swapout(h, '*', poolno=poolno)
      rc = odb_release(handle, poolno=poolno) ! better than swapout with new I/O-method
      CYCLE
    ENDIF

    IF(ALLOCATED(data8)) DEALLOCATE(data8)
    IF(ALLOCATED(data4)) DEALLOCATE(data4)
    
    ALLOCATE(data8(nra, 0:ncols))
    ALLOCATE(data4(nra, 0:ncols))
    
    rc = odb_get(handle, view, data8, nrows, poolno=poolno)
    data4(:,:) = REAL(data8(:,:),KIND=KIND(data4))

    sats: DO j=1,jsat

        !----------------------------------------------
        ! Loop over each FOV in this pool
        !----------------------------------------------
        iobs=1 
        fovs: DO WHILE (iobs < nrows)
	    
	    !----------------------------------------------
            ! Set up start for the next FOV (must increment by at least 1)
            !----------------------------------------------
!           nchans = data4(iobs,ichannels)   (is hardcoded for this routine)
            IF(nchans > 0)THEN               !set up start of next fov (must increment by at least 1) 
                next_fov = iobs + nchans             
            ELSE 
                next_fov = iobs + 1 
            END IF 
            IF (next_fov > nra+1) next_fov = nra + 1
            
	    IF(data4(iobs,isatid) == satellite(j))THEN
                good_data = .true.              ! good data flag initialized
      
                !----------------------------------------------
                ! Check latitude the same for all channels
                !----------------------------------------------
	        slat = data4(iobs,ilat)
                jobs = iobs + 1
                lat_check: DO WHILE ( good_data .and. (jobs < next_fov))   
                   slat_n = data4(jobs,ilat)
                   IF( slat .ne. slat_n )THEN 
                     print *,'WARNING: no write inconsistant latitudes ', slat , slat_n, ' @ obs=', iobs, jobs 
                     good_data = .false.
                   END IF
                   jobs = jobs + 1
                END DO lat_check

                if ( satellite(j) == 60 ) THEN
                   if (abs(data4(iobs,ifgdep)) == 2147483647.) good_data=.false.
                endif
                !----------------------------------------------
                ! Write out data if latitude check passed
                !----------------------------------------------
                IF( good_data )THEN
            
                    !----------------------------------------------
                    ! Convert lat and lon from radians to degrees
                    !----------------------------------------------
                    data4(iobs, ilat) = data4(iobs, ilat) * rad2deg 
                    data4(iobs, ilon) = data4(iobs, ilon) * rad2deg 

                    !----------------------------------------------
                    ! Write "header" data for this FOV
                    !----------------------------------------------
        	    obs_date = data8(iobs, idate)

                if ( satellite(j) == 249 .OR. satellite(j) == 784 .OR. satellite(j) == 282 ) then
                    data4(iobs,isurface)=5      ! This is a temporary solution (for cy33r1). The odb typesurf variable will
                elseif ( satellite(j) == 60 ) then
                    data4(iobs,isurface)=1
                endif                           ! be initialised proporly in the forthcoming cycles
                write(iunit+j) obs_date, data4(iobs, 2:isurface)
	    
        	    !----------------------------------------------
                    ! Write channel dependant data for this FOV
                    !----------------------------------------------
                    channels : DO jobs = iobs, next_fov-1
                        write(iunit+j) data4( jobs, iobsval:ifg )
                    END DO channels
                    irec = irec + 1
                END IF
            END IF

            !----------------------------------------------
            ! Set to next FOV
            !----------------------------------------------
            iobs = next_fov  

        END DO fovs 

    END DO sats

    !----------------------------------------------
    ! Release memory for next pool
    !----------------------------------------------
    rc = ODB_cancel( handle, view, poolno=poolno )
    rc = ODB_release( handle, poolno=poolno )
END DO pools

!----------------------------------------------
! Close binary file and ODB access 
!----------------------------------------------
rc = ODB_close (handle)
print * ,' number of TCWV records = ',irec

DO j=1,jsat
  CLOSE(iunit+j)
ENDDO  

end program get_tcwv_odb
