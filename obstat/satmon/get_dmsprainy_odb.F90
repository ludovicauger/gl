program get_dmsprainy_odb
!-------------------------------------------------------------------------------
!
! Description:
!   Reads rain affected radiances from ODB and outputs data in binary files for later use.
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
!            20080424  Mohamed DAHOUI: introduction of AMSRE, TMI and SSMIS 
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
  CHARACTER(LEN=30), PARAMETER   ::  view = 'dmsprainy'            , &! ODB view
                                     view_info = 'odb_info'      ! view for date only 
                                         
  INTEGER, PARAMETER    ::        &     ! Self-explanatory index pointers for ODB retrieval
    iexp_ver       = 1              ,&  ! experiment version id  (read just once)  \
    ian_date       = 2              ,&  ! analysis date          (  "    "    " )   > Order defined by view_info
    ian_time       = 3              ,&  !    "     time          (  "    "    " )  /
    idate          = 1              ,&  !\
    itime          = 2              ,&  ! \
    isatid         = 3              ,&  !  \
    ilat           = 4              ,&  !   \
    ilon           = 5              ,&  !    \
    isurface       = 6              ,&  !     \
    ichanid        = 7              ,&  !      \
    iobsval        = 8              ,&  !       \
    ifgdep         = 9              ,&  !        \
    iandep         = 10             ,&  !         \
    ibcor          = 11             ,&  !          \
    i1dvar         = 12             ,&  !           \
    iiterno        = 13             ,&  !            > defined in view dmsprainy.sql
    iactive        = 14             ,&  !           /
    ipassive       = 15             ,&  !          /
    irejected      = 16             ,&  !         /
    iblacklisted   = 17             ,&  !        /
    irdb_rejected  = 18             ,&  !       /
    idat_redundant = 19             ,&  !      /
    ilev_redundant = 20             ,&  !     /
    iduplicate     = 21             ,&  !    /
    iredundant     = 22             ,&  !   /
    ivarqc         = 23             ,&  !  /
    ifg            = 24             ,&  ! /
    iseqno         = 25                 !/
    
  INTEGER, PARAMETER :: &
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
  INTEGER nchans, too_few, too_many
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
  
  CHARACTER(LEN=256)  :: dmsprainy_file(mxsat)    ! Name of output file
  CHARACTER(LEN=256)  :: carg                ! Command line arguments
  CHARACTER (LEN= 4) :: dbname
  
  logical :: good_data

!-------------------------------------------------------------------------------
! Begin of program get_dmsprainy_odb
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

PRINT*, 'Extracting rain affected radiance info for satellite IDs ',satellite(1:jsat)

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
  WRITE( dmsprainy_file(j), '(A,i3.3,A1,A4,A1,i8.8,i2.2,A)') & 
    'dmsprainy_data_',satellite(j),'_',TRIM(ADJUSTL(cexpver)),'_',an_date,an_time,'.dat'
  PRINT*, 'Opening output file = ', dmsprainy_file(j)
  OPEN(UNIT=iunit+j,FILE=dmsprainy_file(j),FORM='UNFORMATTED')         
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
      PRINT*, 'WARNING: No dmsprainy data in pool.'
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
!   data8(:,0)=0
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
            if ( satellite(j) == 249 ) nchans = 24
            if ( satellite(j) == 246 .or. satellite(j) == 247 .or. satellite(j) == 248 ) nchans = 7
            if ( satellite(j) == 784 ) nchans = 12
            if ( satellite(j) == 282 ) nchans = 9
            too_few=nchans
            too_many=nchans

            IF(nchans > 0)THEN                      ! Set up start of next fov (must increment by at least 1) 
                next_fov = iobs + nchans             
            ELSE 
                next_fov = iobs + 1 
            END IF 
            IF (next_fov > nra+1) next_fov = nra + 1
            
	    IF(data4(iobs,isatid) == satellite(j))THEN
                good_data = .true.              ! good data flag initialized
      
                !----------------------------------------------
                ! Check the amount of channels
                !----------------------------------------------
                checks: IF (( nchans < too_few ) .or. ( nchans > too_many )) then 
                   good_data = .false.
                   print *,'WARNING: no write  nchans ',nchans
		ELSE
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
		 END IF checks

         if ( satellite(j) == 246 .or. satellite(j) == 247 .or. satellite(j) == 248 &
            &   .or. satellite(j) == 784 .or. satellite(j) == 282 ) then
              if (data4(iobs,i1dvar) /= 0) good_data=.false.
         endif
!  for data monitored passively (e.g. SSMIS in cy33r1) the 1d-var status has the value 262144 for data passing the QC
!  The following three lines must be deleted if data are assimilated actively or for any change of the value 262144
         if ( satellite(j) == 249 ) then
              if (data4(iobs,i1dvar) /= 262144) good_data=.false.
         endif


                !----------------------------------------------
                ! Write out data if checks are passed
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
                    data4(iobs,isurface)=5    ! temporary solution (for cy33r1). The odb typesurf variable will      
               endif                          ! be initialised proporly in the forthcoming cycles  

               write(iunit+j) obs_date, data4(iobs, 2:isurface)
	    
        	    !----------------------------------------------
                    ! Write channel dependant data for this FOV
                    !----------------------------------------------
                    channels : DO jobs = iobs, next_fov-1
                        write(iunit+j) data4( jobs, ichanid:ifg )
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
print * ,' number of dmsprainy records = ',irec

DO j=1,jsat
  CLOSE(iunit+j)
ENDDO  

end program get_dmsprainy_odb
