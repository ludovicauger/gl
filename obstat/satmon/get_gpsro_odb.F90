program get_gpsro_odb
!-------------------------------------------------------------------------------
!
! Description:
!   Reads GPS Radio Occultation bending angles from ODB and outputs data in binary files for later use.
!
! Method:
!   The data are retrieved separately for each ODB pool (this is to
!   avoid excessive memory usage). 
!
! Author : Gerald van der Grijn
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   20060410  Gerald van der Grijn 
!            20080700  Mohamed DAHOUI : bug fixes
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
  CHARACTER(LEN=30), PARAMETER   ::  view = 'gpsro_2'           , &! ODB view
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
    iretrtype      = 6              ,&  !     \
    iradcurv       = 7              ,&  !      \
    iheight        = 8              ,&  !       \
    iobsval        = 9              ,&  !        \
    ifgdep         = 10             ,&  !         \
    iandep         = 11             ,&  !          \
    iobs_err       = 12             ,&  !           \
    ibcor          = 13             ,&  !            > defined in view gpsro_2.sql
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
  INTEGER seqno, new_seqno
  INTEGER,DIMENSION(mxsat)  :: satellite=-999   ! Satellite IDs

  REAL :: slat, slat_n      ! Needed for latitude check 
  REAL :: radcurv,height,obs_norm,fgdep_norm,andep_norm,bcor_norm

  INTEGER                ::  &
    nrows                ,& ! Number of rows retrieved from ODB
    nrows_info           ,& ! Number of rows retrieved from ODB
    ncols                ,& ! Number of columns retrieved from ODB
    ncols_info           ,& ! Number of columns retrieved from ODB
    npools               ,& ! Number of pools in ODB
    poolno               ,& ! Number of pool currently in use
    handle                  ! ODB handle
  
  INTEGER rc,j,nra    ! Various other ODB-related variables
  
  INTEGER :: an_date, an_time            ! Analysis date and time
  REAL(KIND=8) :: expver,obs_date        ! Experiment ID and 'date of observation' from ODB in double precision
  CHARACTER(LEN=8) :: cexpver            ! Experiment ID as character
  
  INTEGER :: iobs, jobs, switch, irec, next_fov, nlev, surface
  
  CHARACTER(LEN=256)  :: gpsro_file(mxsat)    ! Name of output file
  CHARACTER(LEN=256)  :: carg                ! Command line arguments
  CHARACTER (LEN= 4) :: dbname
  
  
!-------------------------------------------------------------------------------
! Begin of program get_gpsro_odb
! ------------------------------------------------------------------------------

!  Get satellite IDs to output
!--------------------------------------------------------------
narg=IARGC()

IF(narg == 0)THEN
  PRINT*, 'WARNING: Expects at least one SATID!'
  STOP
ENDIF

jsat=0
DO j=1,narg
  CALL getarg(j,carg)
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

PRINT*, 'Extracting gps radio-occultation info for satellite IDs ',satellite(1:jsat)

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
  WRITE( gpsro_file(j), '(A,i3.3,A1,A4,A1,i8.8,i2.2,A)') & 
    'gpsro_data_',satellite(j),'_',TRIM(ADJUSTL(cexpver)),'_',an_date,an_time,'.dat'
  PRINT*, 'Opening output file = ', gpsro_file(j)
  OPEN(UNIT=iunit+j,FILE=gpsro_file(j),FORM='UNFORMATTED')         
  irec = 0
ENDDO

!----------------------------------------------
! Loop through ODB pools and extract data
!----------------------------------------------
DO poolno=1, npools
    PRINT*, poolno, npools
    rc = odb_select(handle,view,nrows,ncols,nra=nra, &
                    poolno=poolno)
    !----------------------------------------------
    ! Allocate memory and get data
    !----------------------------------------------
    IF(nrows < 1)THEN
      PRINT*, 'WARNING: No gpsro data in pool.'
      rc = odb_cancel(handle, TRIM(view), poolno=poolno)
      rc = odb_release(handle, poolno=poolno) ! better than swapout with new I/O-method
      CYCLE
    ENDIF

    IF(ALLOCATED(data8)) DEALLOCATE(data8)
    IF(ALLOCATED(data4)) DEALLOCATE(data4)
    
    ALLOCATE(data8(nra, 0:ncols))
    ALLOCATE(data4(nra, 0:ncols))
    
    rc = odb_get(handle, view, data8, nrows, poolno=poolno)
    data4(:,:) = REAL(data8(:,:),KIND=KIND(data4))

    DO j=1,jsat
        
	iobs=1
	switch=0
        DO WHILE (iobs <= nrows .and. switch==0)
	    
	    !----------------------------------------------
            ! Set up start of next FOV (must increment by at least 1)
            !----------------------------------------------
	    next_fov = iobs + 1
	    seqno = data8(iobs,iseqno)
	    new_seqno = seqno
	    jobs = iobs
            DO WHILE (new_seqno == seqno .and. jobs <= nrows)
	        jobs = jobs + 1
		next_fov = jobs
		IF(jobs<nrows)THEN
	            new_seqno = data8(jobs,iseqno)
		ELSE
		    switch=1
		ENDIF
            END DO

	    nlev=next_fov-iobs
	    !
	    ! Set surface to land as it does not really matter anyway for GPSRO
	    ! and  this information does not seem to be present in the ODB.
	    !
	    surface=2
	    IF(data4(iobs,isatid) == satellite(j))THEN
	        !----------------------------------------------
                ! Convert lat and lon from radians to degrees
                !----------------------------------------------
                data4(iobs, ilat) = data4(iobs, ilat) * rad2deg 
                data4(iobs, ilon) = data4(iobs, ilon) * rad2deg 

                !----------------------------------------------
                ! Write "header" data for this FOV
                !----------------------------------------------
                obs_date = data8(iobs, idate)
                write(iunit+j) obs_date, data4(iobs, 2:iretrtype), surface, nlev
		!----------------------------------------------
                ! Read other "header" data for this FOV but don't write
                !----------------------------------------------
		
                !----------------------------------------------
                ! Write FOV data
                !----------------------------------------------
		DO jobs = iobs, next_fov-1
		    radcurv = data4(jobs,iradcurv)
		    height = NINT(0.001*( data4(jobs,iheight)-radcurv) )
		    obs_norm=data4(jobs,iobsval)/data4(jobs,iobs_err)
		    fgdep_norm=data4(jobs,ifgdep)/data4(jobs,iobs_err)
		    andep_norm=data4(jobs,iandep)/data4(jobs,iobs_err)
		    bcor_norm=data4(jobs,ibcor)/data4(jobs,iobs_err)
		    IF(ABS(fgdep_norm) > 1e6 .or. ABS(andep_norm) > 1e6)THEN
		        PRINT*,"WARNING: LARGE DEPARTURES ",obs_date," ",data4(iobs, 2:iretrtype)," ",&
			                                    height," ",obs_norm," ",fgdep_norm," ",andep_norm," ",bcor_norm," ",data4( jobs,iactive:ifg )
                    ENDIF
                    write(iunit+j) height, obs_norm, fgdep_norm, andep_norm, bcor_norm, data4( jobs,iactive:ifg )
		END DO
		irec = irec + 1
            END IF
		
            !----------------------------------------------
            ! Set to next FOV
            !----------------------------------------------
            iobs = next_fov  

        END DO

    END DO

    !----------------------------------------------
    ! Release memory for next pool
    !----------------------------------------------
    rc = ODB_cancel( handle, view, poolno=poolno )
    rc = ODB_release( handle, poolno=poolno )
END DO

!----------------------------------------------
! Close binary file and ODB access 
!----------------------------------------------
rc = ODB_close (handle)
print * ,' number of gpsro records = ',irec

DO j=1,jsat
  CLOSE(iunit+j)
ENDDO  

end program get_gpsro_odb
