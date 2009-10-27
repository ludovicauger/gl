PROGRAM get_scatt_odb
!-------------------------------------------------------------------------------
!
! Description:
!   Reads SCAT Wind information from ODB and outputs data in binary files for
!   later use.
!
! Method:
!   The data is retrieved separately for each ODB pool (this is to
!   avoid excessive memory usage). 
!
! Author : Mohamed DAHOUI (from get_amv_odb by Niels Bormann)
!
! History:
! Version    Date      Name
! ---------- --------- ----
! Original   20090503  Mohamed DAHOUI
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
    view = 'scatt'                      ,& ! Names of ODB views
    view_flag = 'scatt_flag'            ,&
    view_info = 'odb_info'

  INTEGER, PARAMETER    ::           &
    idate          = 1              ,&  ! Self-explanatory index pointers for 
    itime          = 2              ,&  ! various items retrieved from ODB
    ilat           = 3              ,&
    ilon           = 4              ,&
    isat_id        = 5              ,&
    iu             = 6              ,&  ! u10
    iv             = 6              ,&  ! u10
    ifg_dep_u      = 7              ,&  ! u10 fg dep
    ifg_dep_v      = 7              ,&  ! u10 fg dep
    ian_dep_u      = 8              ,&  ! u10 an dep
    ian_dep_v      = 8              ,&  ! u10 an dep
    idatastream    = 9              ,&  ! Data stream 
    ivarno         = 10             ,&
    iactive        = 1              ,&
    ipassive       = 2              ,&
    irejected      = 3              ,&
    iblacklisted   = 4              ,&
    irdb_rejected  = 5              ,&
    idat_redundant = 6              ,&
    ilev_redundant = 7              ,&
    iduplicate     = 8              ,&
    iredundant     = 9              ,&
    idepar2big     = 10             ,&
    ivarqc         = 11             ,&
    ifg            = 12             ,&
    ivertco        = 13             ,&
    iseqno         = 14  

  INTEGER, PARAMETER ::    &
    iunit=60                        ,&
    mxsat=50

  REAL, PARAMETER     :: pi=3.141592653589793
  REAL, PARAMETER     :: pi180=pi/180.
  REAL(8), PARAMETER  :: badval=-2147483647.D0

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
    iscat                 ,& ! Current AMV number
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


  CHARACTER(LEN=256)  :: scat_file(mxsat)  ! Name of output file
  CHARACTER(LEN=256)  :: carg             ! Command line arguments


!-------------------------------------------------------------------------------
! Begin program get_scatt_odb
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

PRINT*, 'Extracting scatt for satellite IDs ',satellite(1:jsat)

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
  WRITE(scat_file(j),'(A,i1.1,A1,i3.3,A1,A4,A1,i8.8,i2.2,A)') &
    'scatt_data_',datastream,'_',satellite(j),'_',&
    TRIM(ADJUSTL(cexpver)),'_',andate,antime,'.dat'
  PRINT*, scat_file(j)
  OPEN(UNIT=iunit+j,FILE=scat_file(j),FORM='UNFORMATTED')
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
    
    namv=nrows/2

    IF(namv < 1)THEN
      PRINT*, 'WARNING: No SCATTs in pool.'
      rc = odb_cancel(h, TRIM(view_flag), poolno=poolno)
      rc = odb_cancel(h, TRIM(view), poolno=poolno)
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

    rc = odb_release(h, poolno=poolno) ! better than swapout with new I/O-method

  !----------------------------------------------
  ! Output data in binary file
  !----------------------------------------------
    DO j=1,jsat
      DO irow=1,nrows,2
      iscat = (irow+1)/2
      IF(            data8(irow,isat_id) == satellite(j) &
       &  .AND. NINT(data8(irow,idatastream)) == datastream)THEN
!   retain only the best ambiguous wind and reject the others
!   this is based on idepar2big (idepar2big=1 is not the closest one to the analysis)
!        if (data_flag(iscat,iblacklisted) .eq. 1 .or. data_flag(iscat,idepar2big) .eq. 1) cycle
        if ((data8(irow,ilat) .ne.  data8(irow+1,ilat))  .or. (data8(irow,ilon) .ne. data8(irow+1,ilon))) cycle
        if (data8(irow,iu) .eq. badval .or. data8(irow+1,iv) .eq. badval) cycle
        if (data8(iscat,idepar2big) == 1) cycle
        WRITE(iunit+j) data8(irow,idate),      & ! Note: NEED dbl precis. here
                   data8(irow,itime),      &
                   data8(irow,ilat)/pi180, &
                   data8(irow,ilon)/pi180, &
                   data8(irow+1,iu),      &
                   data8(irow,iv),      &
                   data8(irow+1,ifg_dep_u),      &
                   data8(irow,ifg_dep_v),      &
                   data8(irow+1,ian_dep_u),      &
                   data8(irow,ian_dep_v),      &
                   data_flag(iscat,iactive), &
                   data_flag(iscat,ipassive), &
                   data_flag(iscat,irejected), &
                   data_flag(iscat,iblacklisted), &
                   data_flag(iscat,irdb_rejected), &
                   data_flag(iscat,idat_redundant), &
                   data_flag(iscat,ilev_redundant), &
                   data_flag(iscat,idepar2big), &
                   data_flag(iscat,iduplicate), &
                   data_flag(iscat,iredundant), &
                   data_flag(iscat,ivarqc), &
                   data_flag(iscat,ifg), &
                   data_flag(iscat,ivertco)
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

 
