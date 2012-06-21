PROGRAM get_amv_odb
!-------------------------------------------------------------------------------
!
! Description:
!   Reads AMV information from ODB and outputs data in binary files for
!   later use.
!
! Method:
!   The data is retrieved separately for each ODB pool (this is to
!   avoid excessive memory usage). 
!
! Author : Niels Bormann
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   20020503  Niels Bormann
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

  CHARACTER(LEN=30), PARAMETER   ::             & 
    view = 'amv2'                      ,& ! Names of ODB views
    view_flag = 'amv_flag2'            ,&
    view_info = 'odb_info'

  INTEGER, PARAMETER    ::        &
    idate          = 1              ,&  ! Self-explanatory index pointers for 
    itime          = 2              ,&  ! various items retrieved from ODB
    ilat           = 3              ,&
    ilon           = 4              ,&
    isat_id        = 5              ,&
    icomp_method   = 6              ,&
    iqi1           = 7              ,&  ! qi with FG information
    ip             = 8              ,&
    iu             = 9              ,&  ! u in odd rows
    iv             = 9              ,&  ! v in even rows
    ifg_dep_u      = 10             ,&  ! u in odd rows
    ifg_dep_v      = 10             ,&  ! v in even rows
    ian_dep_u      = 11             ,&  ! u in odd rows
    ian_dep_v      = 11             ,&  ! v in even rows
    iu_old         = 12             ,&  ! uncorrected FG u 
    iv_old         = 13             ,&  ! uncorrected FG v
    iqi3           = 14             ,&  ! qi without FG information
    idatastream    = 15             ,&  ! Data stream 
    iactive        = 1              ,&
    ipassive       = 2              ,&
    irejected      = 3              ,&
    iblacklisted   = 4              ,&
    irdb_rejected  = 5              ,&
    idat_redundant = 6              ,&
    ilev_redundant = 7              ,&
    iduplicate     = 8              ,&
    iredundant     = 9              ,&
    ivarqc         = 10             ,&
    ifg            = 11             ,&
    ivertco        = 12               

  INTEGER, PARAMETER ::    &
    iunit=60                        ,&
    mxsat=50

  REAL, PARAMETER     :: pi=3.141592653589793
  REAL, PARAMETER     :: pi180=pi/180.
  REAL(8), PARAMETER  :: badval=2147483647.D0

! Local variables:
!-----------------

  REAL(8), ALLOCATABLE :: data8(:,:)   ! ODB-data array, need kind 8 for ODB
                                                ! to work
  INTEGER, ALLOCATABLE :: data_flag(:,:) ! ODB-array for flag info
  REAL(8), ALLOCATABLE :: zdata_flag(:,:) ! ODB-array for flag info (same as data_flag)
  REAL(8), ALLOCATABLE :: data_info(:,:) ! ODB-array for exp info


  INTEGER narg            ! Number of command line arguments
  INTEGER jsat            ! Number of satellites
  INTEGER dumsat
  INTEGER datastream
  INTEGER,DIMENSION(mxsat)  :: satellite=-999   ! Satellite IDs

  INTEGER                ::  &
    ncols                ,& ! Number of columns retrieved from ODB
    ncols_flag           ,& ! Number of columns retrieved from ODB
    namv                 ,& ! Number of AMVs
    iamv                 ,& ! Current AMV number
    npools               ,& ! Number of pools in ODB
    poolno               ,& ! Number of pool currently in use
    h                       ! ODB handle
  INTEGER rc,j          ! Various other ODB-related variables
  INTEGER nrows, nra, irow       
  INTEGER nrows_flag, nra_flag
  INTEGER ncols_info, nrows_info, nra_info

  INTEGER :: andate, antime                 ! Analysis date and time
  REAL(KIND=8) :: expver                    ! Character-like experiment ID
  CHARACTER(LEN=8) :: cexpver               ! Experiment ID as character

  CHARACTER(LEN=20) dbname         ! Name of the database to extract info from
                                   ! (should be ECMA)
  CHARACTER(LEN=32), DIMENSION(1) ::  & ! Name for settable ODB-select variable
       distnames = (/'$zatid  '/)
  CHARACTER(LEN=32), DIMENSION(SIZE(distnames)):: & ! Initialisation of settable var
       defdistnames = (/'$zatid  =-1    '/)     
  REAL(8) :: distvalues(SIZE(distnames)) ! Array to hold values for settable vars


  CHARACTER(LEN=256)  :: amv_file(mxsat)  ! Name of output file
  CHARACTER(LEN=256)  :: carg             ! Command line arguments

!-------------------------------------------------------------------------------
! Begin program get_odb_amv
!-------------------------------------------------------------------------------

!  Get satellite IDs to output
!--------------------------------------------------------------
narg=MPL_IARGC()

IF(narg <= 1)THEN
  PRINT*, 'WARNING: No satellites requested.'
  STOP
ENDIF

CALL MPL_getarg(1,carg)
READ(carg,'(i4)') datastream

jsat=0
DO j=2,narg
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

PRINT*, 'Extracting AMVs for satellite IDs ',satellite(1:jsat)

!----------------------------------------------
! Connect to ODB and define requests
!----------------------------------------------
npools = 0

dbname='ECMA'
h = odb_open(dbname, 'READONLY', npools)

!- static linking
rc = odb_addview(h, view)
rc = odb_addview(h, view_flag)
rc = odb_addview(h, view_info)

!----------------------------------------------
! Get experiment info from ODB
!----------------------------------------------
rc = ODB_select(h, view_info, nrows_info, ncols_info, poolno=1)
ALLOCATE(data_info(nrows_info,0:ncols_info))
rc = ODB_get(h,view_info, data_info, nrows_info, poolno=1)
rc = ODB_cancel(h,view_info, poolno=1)
expver=data_info(1,1)
WRITE(cexpver,'(A8)') expver
andate = NINT(data_info(1,2))
antime = NINT(data_info(1,3)/10000)
DEALLOCATE(data_info)

!----------------------------------------------
! Define names of output files and open output files
!----------------------------------------------
PRINT*, 'Output in...'
DO j=1,jsat
  WRITE(amv_file(j),'(A,i1.1,A1,i3.3,A1,A4,A1,i8.8,i2.2,A)') &
    'amv_data_',datastream,'_',satellite(j),'_',&
    TRIM(ADJUSTL(cexpver)),'_',andate,antime,'.dat'
  PRINT*, amv_file(j)
  OPEN(UNIT=iunit+j,FILE=amv_file(j),FORM='UNFORMATTED')
ENDDO

!----------------------------------------------
! Loop through ODB pools and extract data
!----------------------------------------------
DO poolno=1, npools
    PRINT*, poolno, npools
    rc = odb_select(h,view,nrows,ncols,nra=nra, &
                    poolno=poolno)
    rc = odb_select(h,view_flag,nrows_flag,ncols_flag,nra=nra_flag, &
                    poolno=poolno)
    
  !----------------------------------------------
  ! Allocate memory and get data
  !----------------------------------------------
    namv = nrows/2
    IF(namv /= nrows_flag)THEN  
      PRINT*, 'ERROR: Number of AMV flags does not match number of AMVs:',&
        namv,nrows_flag
      CALL EXIT(1)
    ENDIF

    IF(namv < 1)THEN
      PRINT*, 'WARNING: No AMVs in pool.'
      rc = odb_cancel(h, TRIM(view_flag), poolno=poolno)
      rc = odb_cancel(h, TRIM(view), poolno=poolno)
!      rc = odb_swapout(h, '*', poolno=poolno)
      rc = odb_release(h, poolno=poolno) ! better than swapout with new I/O-method
      CYCLE
    ENDIF

    IF(ALLOCATED(data8)) DEALLOCATE(data8)
    IF(ALLOCATED(data_flag)) DEALLOCATE(data_flag)
    IF(ALLOCATED(zdata_flag)) DEALLOCATE(zdata_flag)

    ALLOCATE(data8(nra, 0:ncols))
    ALLOCATE(zdata_flag(nra_flag, 0:ncols_flag)) ! odb_get is now REAL(8)-only

    rc = odb_get(h, view, data8, nrows, poolno=poolno)
    rc = odb_get(h, view_flag, zdata_flag, nrows_flag, poolno=poolno)

    ALLOCATE(data_flag(nra_flag, ncols_flag))
    data_flag(1:nra_flag, 1:ncols_flag) = zdata_flag(1:nra_flag, 1:ncols_flag)
    DEALLOCATE(zdata_flag)

  !----------------------------------------------
  ! Close pool
  !----------------------------------------------

    rc = odb_cancel(h, view_flag, poolno=poolno)
    rc = odb_cancel(h, view, poolno=poolno)

!    rc = odb_swapout(h, '*', poolno=poolno)
    rc = odb_release(h, poolno=poolno) ! better than swapout with new I/O-method

  !----------------------------------------------
  ! Output data in binary file
  !----------------------------------------------
    WHERE(ABS(data8(1:nrows:2,iu_old)) == badval)
      data8(1:nrows:2,iu_old) = data8(1:nrows:2,iu)-data8(1:nrows:2,ifg_dep_u)
      data8(1:nrows:2,iv_old) = data8(2:nrows:2,iv)-data8(2:nrows:2,ifg_dep_v)
    ENDWHERE

    DO j=1,jsat
      DO irow=1,nrows,2
      iamv = (irow+1)/2
      IF(            data8(irow,isat_id) == satellite(j) &
       &  .AND. NINT(data8(irow,idatastream)) == datastream)THEN
        WRITE(iunit+j) data8(irow,idate),      & ! Note: NEED dbl precis. here
                   data8(irow,itime),      &
                   data8(irow,ilat)/pi180, &
                   data8(irow,ilon)/pi180, &
                   data8(irow,icomp_method), &
                   data8(irow,iqi1),      &
                   data8(irow,ip),      &
                   data8(irow,iu),      &
                   data8(irow+1,iv),      &
                   data8(irow,ifg_dep_u),      &
                   data8(irow+1,ifg_dep_v),      &
                   data8(irow,ian_dep_u),      &
                   data8(irow+1,ian_dep_v),      &
                   data8(irow,iu_old),      &
                   data8(irow,iv_old),      &
                   data8(irow,iqi3),      &
                   data_flag(iamv,iactive), &
                   data_flag(iamv,ipassive), &
                   data_flag(iamv,irejected), &
                   data_flag(iamv,iblacklisted), &
                   data_flag(iamv,irdb_rejected), &
                   data_flag(iamv,idat_redundant), &
                   data_flag(iamv,ilev_redundant), &
                   data_flag(iamv,iduplicate), &
                   data_flag(iamv,iredundant), &
                   data_flag(iamv,ivarqc), &
                   data_flag(iamv,ifg), &
                   data_flag(iamv,ivertco)
        ENDIF 
      END DO
    END DO   
ENDDO

!----------------------------------------
!  Tidying up
!----------------------------------------
PRINT*, 'Closing ODB'
rc = odb_close(h)
IF(ALLOCATED(data8)) DEALLOCATE(data8)
IF(ALLOCATED(data_flag)) DEALLOCATE(data_flag)

DO j=1,jsat
  CLOSE(iunit+j)
ENDDO

END PROGRAM

 
