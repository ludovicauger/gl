program get_mwimg_odb
!-------------------------------------------------------------------------------
!
! Description:
!   Reads MW imager data from ODB and outputs data in binary files for later use.
!
! Method:
!   The data are retrieved separately for each ODB pool (this is to
!   avoid excessive memory usage). 
!
! Author : Niels Bormann  (adapted version of get_airs_odb by Gerald van der Grijn)
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   20060221  Niels Bormann 
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:   
!===============================================================================

  USE odb_module

  IMPLICIT NONE
  
!===============================================================================
! External functions
!-------------------------------------------------------------------------------

  INTEGER iargc
  EXTERNAL getarg

! Parameters:
!-----------------
  CHARACTER(LEN=30), PARAMETER   ::  view = 'smon_mwimg' , &! ODB view
                                     view_info = 'odb_info'      ! view for date only 
                                         
  INTEGER, PARAMETER    ::        &     ! Self-explanatory index pointers for ODB retrieval
    iexp_ver       = 1              ,&  ! experiment version id  (read just once)  \
    ian_date       = 2              ,&  ! analysis date          (  "    "    " )   > Order defined by view_info
    ian_time       = 3              ,&  !    "     time          (  "    "    " )  /
    isatid         = 1              ,&  !\
    isensor        = 2              ,&  ! \
    idate          = 3              ,&  !  \
    itime          = 4              ,&  !   \
    ilat           = 5              ,&  !    \
    ilon           = 6              ,&  !     \
    isurface       = 7              ,&  !      \
    ibodylen       = 8              ,&  !       \
    ichanid        = 9              ,&  !        \
    iobsval        = 10             ,&  !         \
    ifgdep         = 11             ,&  !          \
    iandep         = 12             ,&  !           \
    ibcor          = 13             ,&  !            > defined in view smon_mwimg.sql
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
  INTEGER dumsat, dumsens
  INTEGER,DIMENSION(mxsat)  :: satellite=-999   ! Satellite IDs
  INTEGER,DIMENSION(mxsat)  :: sensor=-999      ! Sensor IDs

  INTEGER                ::  &
    nrows                ,& ! Number of rows retrieved from ODB
    nrows_info           ,& ! Number of rows retrieved from ODB
    ncols                ,& ! Number of columns retrieved from ODB
    ncols_info           ,& ! Number of columns retrieved from ODB
    npools               ,& ! Number of pools in ODB
    poolno               ,& ! Number of pool currently in use
    handle                  ! ODB handle
  
  INTEGER rc,j,num_chan   ! Various other ODB-related variables
  
  INTEGER :: an_date, an_time                ! Analysis date and time
  REAL(KIND=8) :: expver,obs_date            ! Experiment ID and 'date of observation' from ODB in double precision
  CHARACTER(LEN=8) :: cexpver                ! Experiment ID as character
  
  INTEGER :: iobs, jobs, irec, next_fov, ierr
  
  CHARACTER(LEN=256)  :: out_file(mxsat)    ! Name of output file
  CHARACTER (LEN=120) :: mode
  CHARACTER(LEN=256)  :: carg                ! Command line arguments
  CHARACTER (LEN= 4)  :: dbname
  
!-------------------------------------------------------------------------------
! Begin of program get_mwimg_odb
! ------------------------------------------------------------------------------

!  Get satellite IDs to output
!--------------------------------------------------------------

READ(*,'(A)') mode

PRINT*, 'Treating ',TRIM(mode)

jsat=0
DO
  READ(*,'(A)',IOSTAT=ierr) carg
  IF(ierr /= 0) EXIT
  READ(carg,*,IOSTAT=ierr) dumsat, dumsens
  IF(ierr /= 0) EXIT
  IF(ANY(satellite == dumsat .AND. sensor == dumsens)) CYCLE
  jsat=jsat+1
  IF(jsat > mxsat)THEN
    PRINT*, 'Too many satellite & sensor IDs - can only handle ',mxsat
    PRINT*, 'Found at least ',jsat
    CALL EXIT(1)
  ENDIF
  satellite(jsat)=dumsat
  sensor(jsat)=dumsens
ENDDO

IF(jsat == 0)THEN
  PRINT*, 'No satellite & sensors requested.'
  CALL EXIT(1)
END IF
PRINT*, 'Extracting microwave imager info for satellite & sensor IDs:'
DO j=1,jsat
  PRINT*, satellite(j),sensor(j)
ENDDO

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
  WRITE( out_file(j), '(A,i3.3,A1,i3.3,A1,A4,A1,i8.8,i2.2,A)') & 
    TRIM(mode)//'_data_',satellite(j),'_',sensor(j),'_',&
    TRIM(ADJUSTL(cexpver)),'_',an_date,an_time,'.dat'
  PRINT*, 'Opening output file = ', out_file(j)
  OPEN(UNIT=iunit+j,FILE=out_file(j),FORM='UNFORMATTED')         
  irec = 0
ENDDO

!----------------------------------------------
! Loop through ODB pools and extract data
!----------------------------------------------
pools: DO poolno=1, npools
    PRINT*, poolno, npools
    rc = odb_select(handle,view,nrows,ncols,poolno=poolno)

    !----------------------------------------------
    ! Allocate memory and get data
    !----------------------------------------------
    IF(nrows < 1)THEN
      PRINT*, 'WARNING: No mwimg data in pool.'
      rc = odb_cancel(handle, TRIM(view), poolno=poolno)
!     rc = odb_swapout(h, '*', poolno=poolno)
      rc = odb_release(handle, poolno=poolno) ! better than swapout with new I/O-method
      CYCLE
    ENDIF

    IF(ALLOCATED(data8)) DEALLOCATE(data8)
    IF(ALLOCATED(data4)) DEALLOCATE(data4)
    
    ALLOCATE(data8(nrows, 0:ncols))
    ALLOCATE(data4(nrows, 0:ncols))
    
    rc = odb_get(handle, view, data8, nrows, poolno=poolno)
!   data8(:,0)=0
    data4(:,0:ncols) = REAL(data8(:,0:ncols),KIND=KIND(data4))

    sats: DO j=1,jsat

        !----------------------------------------------
        ! Loop over each FOV in this pool
        !----------------------------------------------
        iobs=1 
        fovs: DO WHILE (iobs < nrows)

            num_chan = NINT(data4(iobs, ibodylen))
	
            IF(data4(iobs,isatid)  == satellite(j) .AND.  &
               data4(iobs,isensor) == sensor(j) )THEN

               !----------------------------------------------
               ! Convert lat and lon from radians to degrees
               !----------------------------------------------
               data4(iobs, ilat) = data4(iobs, ilat) * rad2deg 
               data4(iobs, ilon) = data4(iobs, ilon) * rad2deg 

               !----------------------------------------------
               ! Write "header" data for this FOV
               !----------------------------------------------
               obs_date = data8(iobs, idate)
               write(iunit+j) obs_date, data4(iobs, itime:ibodylen)

               !----------------------------------------------
               ! Write channel dependant data for this FOV
               !----------------------------------------------

               num_chan = NINT(data4(iobs, ibodylen))
               channels : DO jobs = 0, num_chan-1
                  write(iunit+j) data4( iobs+jobs, ichanid:ifg )
               END DO channels
               irec = irec + 1
            END IF
            iobs = iobs + num_chan 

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
print * ,' number of mwimg records = ',irec

DO j=1,jsat
  CLOSE(iunit+j)
ENDDO  

end program get_mwimg_odb
