program get_hsris_odb
!-------------------------------------------------------------------------------
!
! Description:
!   Reads High Spectral Resolution Infrared Sounder data (AIRS/IASI) from ODB and
!   outputs data in binary files for later use.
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
! 1.1        20030717  Jonathan Smith: removed several print statements
! 1.1?       20040309  Sami Saarinen : USE odb_module instead of odb & odbutil
!            200702    Gerald van der Grijn: This program was originally written
!                      for AIRS. Made it therefore more general.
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

  INTEGER iargc
  EXTERNAL getarg

! Parameters:
!-----------------
  CHARACTER(LEN=30), PARAMETER   ::  view = 'smon_hsris'          , & ! ODB view
                                     view_info = 'odb_info'       , & ! view for date only 
                                     view_flag = 'smon_hsris_flag'    ! view for flags 
                                         
  INTEGER, PARAMETER    ::        &     ! Self-explanatory index pointers for ODB retrieval
    iexp_ver       = 1              ,&  ! experiment version id  (read just once)
    ian_date       = 2              ,&  ! analysis date          (  "    "    " )
    ian_time       = 3              ,&  !    "     time          (  "    "    " )
    isatid         = 1              ,&
    isensor        = 2              ,&
    idate          = 3              ,&
    itime          = 4              ,&
    ilat           = 5              ,&  ! per fov data   (order defined by data in "view") 
    ilon           = 6              ,&
    iland_sea      = 7              ,&
    ibodylen       = 8              ,&      
    isolar_zen     = 9              ,&
    iscan_ang      = 10             ,&
    ichanid        = 11             ,&  ! start of per channel data
    iobsval        = 12             ,&
    ifgdep         = 13             ,&
    iandep         = 14             ,&
    icloud_trip    = 15             ,&
    ictoper        = 16             ,&
    ibias          = 17             ,&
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
    
  INTEGER, PARAMETER :: &
  
    iunit=60       ,&
    mxsat=32
			
  REAL, PARAMETER    :: pi=3.141592653589793
  REAL, PARAMETER    :: rad2deg = 180. / pi      !to convert from radians to degrees

! Local variables :
!-----------------
  REAL (KIND=8), ALLOCATABLE :: data8(:,:)      ! real8 from ODB 
  REAL         , ALLOCATABLE :: data4(:,:)      ! copy in default real to store
  REAL(KIND=8),  ALLOCATABLE :: data_info(:,:)  ! ODB-array for exp info

  INTEGER narg              ! Number of command line arguments
  INTEGER jsat              ! Number of satellites
  INTEGER dumsat
  INTEGER,DIMENSION(mxsat)  :: satellite=-999   ! Satellite IDs

  INTEGER, ALLOCATABLE :: data_flag(:,:) ! ODB-array for flag info
  REAL(8), ALLOCATABLE :: zdata_flag(:,:) ! ODB-array for flag info

  INTEGER              ::  &
    nrows              ,&
    nrows_info         ,&
    nrows_flag         ,&
    ncols              ,&
    ncols_info         ,&
    ncols_flag         ,&
    npools             ,&
    poolno               ,&
    handle

  INTEGER :: rc, j, num_chan, iobs, jobs, irec, ierr

  INTEGER :: an_date, an_time                ! ODB analysis time parameters as integers 
  REAL(KIND=8) :: expver,obs_date            ! basic ODB info parameters as real, experiment id & analysis date  
  CHARACTER (LEN=8)  :: cexpver             ! experiment version as characters 

  CHARACTER (LEN=256) :: out_file(mxsat)    ! name for binary output file
  CHARACTER (LEN=120) :: mode
  CHARACTER(LEN=256)  :: cargs,carg1        ! Command line arguments
  CHARACTER (LEN= 4)  :: dbname   

!-------------------
! Begin of program get_hsris_odb
!-------------------

!  Get satellite IDs to output
!--------------------------------------------------------------
narg=MPL_IARGC()

IF(narg < 3)THEN
  WRITE(0,*) 'WARNING: Expects at least 3 numbers! (ODBtype, MODE, SATID)'
  STOP
ENDIF

CALL MPL_GETARG(1,dbname)
CALL MPL_GETARG(2,mode)
WRITE(0,*) 'Treating ',TRIM(mode)

jsat=0
DO j=3,narg
  CALL MPL_GETARG(j,carg1)
  READ(carg1,'(i4)') dumsat
  WRITE(0,*) dumsat
  IF(ANY(satellite == dumsat)) CYCLE
  jsat=jsat+1
  IF(jsat > mxsat)THEN
    WRITE(0,*) 'Too many satellite IDs - can only handle ',mxsat
    WRITE(0,*) 'Found at least ',jsat
    CALL EXIT(1)
  ENDIF
  satellite(jsat)=dumsat
ENDDO

IF(jsat == 0)THEN
  WRITE(0,*) 'No satellites requested.'
  CALL EXIT(1)
END IF
WRITE(0,*) 'Extracting HSRIS info for satellite IDs:'
DO j=1,jsat
  WRITE(0,*) satellite(j)
ENDDO

!----------------------------------------------
! Connect to ODB and define requests
!----------------------------------------------
npools = 0
handle = ODB_open(dbname, 'READONLY', npools)

!- static linking
rc = ODB_addview (handle, view)
rc = ODB_addview (handle, view_flag)
rc = ODB_addview (handle, view_info)

!----------------------------------------------
! Get experiment info from ODB
!----------------------------------------------
poolno=1
rc = ODB_select( handle, view_info, nrows_info, ncols_info, poolno=poolno )
ALLOCATE( data_info(nrows_info,0:ncols_info) )
rc = ODB_get( handle, view_info, data_info, nrows_info, poolno=poolno )
expver = data_info(1,iexp_ver)
WRITE( cexpver,'(A8)') expver
an_date = NINT(data_info(1,ian_date))
an_time = NINT(data_info(1,ian_time)/10000)
rc = ODB_cancel(handle, view_info, poolno=poolno)
rc = ODB_swapout(handle, view_info, poolno=poolno)
DEALLOCATE(data_info)

!----------------------------------------------
! Define names of output files and open output files
!----------------------------------------------
WRITE(0,*)  'Output in...'
DO j=1,jsat
  WRITE( out_file(j), '(A,i3.3,A1,A4,A1,i8.8,i2.2,A)') & 
    TRIM(mode)//'_data_',satellite(j),'_',&
    TRIM(ADJUSTL(cexpver)),'_',an_date,an_time,'.dat'
  WRITE(0,*) 'Opening output file = ', out_file(j)
  OPEN(UNIT=iunit+j,FILE=out_file(j),FORM='UNFORMATTED')         
  irec = 0
ENDDO

!----------------------------------------------
! Loop through ODB pools and extract data
!----------------------------------------------
pools: DO poolno = 1, npools
  WRITE(0,*) 'poolno npools ',poolno,' ',npools
  rc = ODB_select( handle, view, nrows, ncols, poolno=poolno )
  
  !----------------------------------------------
  ! Allocate memory and get data
  !----------------------------------------------
  IF(nrows < 1)THEN
    WRITE(0,*) 'WARNING: No ',TRIM(mode),' data in pool.'
    rc = odb_cancel(handle, TRIM(view), poolno=poolno)
!   rc = odb_swapout(h, '*', poolno=poolno)
    rc = odb_release(handle, poolno=poolno) ! better than swapout with new I/O-method
    CYCLE
  ENDIF

  IF(ALLOCATED(data8)) DEALLOCATE(data8)
  IF(ALLOCATED(data4)) DEALLOCATE(data4)   

  ALLOCATE( data8(nrows,0:ncols) )
  ALLOCATE( data4(nrows,0:ncols) )
  rc = ODB_get( handle, view, data8, nrows, poolno=poolno )
  data4(:,:) = REAL(data8(:,:),KIND=KIND(data4))

  !----------------
  ! Get flags
  !----------------
  rc = ODB_select( handle, view_flag, nrows_flag, ncols_flag, poolno=poolno )
  ALLOCATE(zdata_flag(nrows_flag,0:ncols_flag) )   
  rc = ODB_get( handle, view_flag, zdata_flag, nrows_flag, poolno=poolno )
  ALLOCATE( data_flag(nrows_flag,ncols_flag) )   
  data_flag(1:nrows_flag, 1:ncols_flag) = zdata_flag(1:nrows_flag, 1:ncols_flag)
  DEALLOCATE(zdata_flag)

  sats: DO j=1,jsat
    !-----------------
    ! Loop over each field of view in this pool 
    !-----------------
    iobs=1
    fovs: DO WHILE (iobs <= nrows)
    
      IF(data4(iobs,isatid)  == satellite(j))THEN

        !----------------------------------------------
        ! Convert lat and lon from radians to degrees
        !----------------------------------------------
        data4(iobs, ilat) = data4(iobs, ilat) * rad2deg 
        data4(iobs, ilon) = data4(iobs, ilon) * rad2deg 

        !----------------------------------------------
        ! Write "header" data for this FOV
        !----------------------------------------------
        obs_date = data8(iobs, idate)
        write(iunit+j) obs_date, data4(iobs, itime:iscan_ang)

        !----------------------------------------------
        ! Write channel dependant data for this FOV
        !----------------------------------------------
         num_chan = NINT(data4(iobs, ibodylen))
         channels : DO jobs = 0, num_chan-1
           write(iunit+j) data4( iobs+jobs, ichanid:ibias ), &
&                               data_flag( iobs+jobs, iactive:ifg )
         END DO channels
         iobs = iobs + num_chan 
         irec = irec + 1
       ELSE
	 iobs = iobs + 1
       END IF
    
    END DO fovs 

  END DO sats
  
  !reset for next pool
  DEALLOCATE (data8, data4, data_flag)
  rc = ODB_cancel( handle, view, poolno=poolno )
  rc = ODB_cancel( handle, view_flag, poolno=poolno )
  rc = ODB_release( handle, poolno=poolno )
END DO pools

!close binary file and ODB access 
rc = ODB_close (handle)
print * ,' number of HSRIS profiles = ',irec    
close (iunit+j)

end program get_hsris_odb
