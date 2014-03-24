MODULE eda_rad_aux
! Module containing a number of utilities used
! for the EDA radiance field calculations and
! scaling.
!====================================================

USE parkind1, ONLY : jpim, jprb

IMPLICIT none

INTEGER(KIND=jpim), PARAMETER  :: lun=15
INTEGER(KIND=jpim), PARAMETER  :: len_col_name=25
INTEGER(KIND=jpim), PARAMETER  :: maxchans = 9000 

! Structure to hold information read from a column ASCII file
TYPE data_frame
  INTEGER(KIND=jpim) :: ncol
  INTEGER(KIND=jpim) :: nrow
  CHARACTER(LEN=len_col_name), POINTER :: col_names(:)
  REAL(KIND=jprb), POINTER :: val(:,:) 
END TYPE data_frame

! Structure to specify a radiance calculation 
TYPE rad_request
  INTEGER(KIND=jpim)  :: satid      ! BUFR satellite ID
  INTEGER(KIND=jpim)  :: sensor     ! Sensor
  INTEGER(KIND=jpim)  :: platformid ! RTTOV platform ID
  INTEGER(KIND=jpim)  :: satno      ! RTTOV satellite number
  INTEGER(KIND=jpim)  :: rtidx      ! Index for RT coefs
  REAL(KIND=jprb)     :: zenith     ! Zenith angle per sensor
  INTEGER(KIND=jpim)  :: ntotchan   ! Total number of channels per instrument
  INTEGER(KIND=jpim)  :: nchan      ! Number of channels per instrument to simulate
  INTEGER(KIND=jpim), DIMENSION(maxchans) :: channel ! Channels to simulate
  INTEGER(KIND=jpim), DIMENSION(maxchans) :: outchannel ! Number in output file
  REAL(KIND=jprb), DIMENSION(maxchans) :: default_scale ! Default scale for ES -> SES conversion
  INTEGER(KIND=jpim)  :: ntoplevs   
  LOGICAL             :: lcloud
  LOGICAL             :: laerosol
END TYPE rad_request


CONTAINS

!==========================================================
SUBROUTINE read_data_frame(filename, dat)

CHARACTER(LEN=256), INTENT(IN)  :: filename
TYPE(data_frame), INTENT(INOUT) :: dat

! Local variables

REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)  :: dummy
INTEGER(KIND=jpim)            :: iitem
INTEGER(KIND=jpim)            :: i, ist, ien
INTEGER(KIND=jpim)            :: ios
INTEGER(KIND=jpim)            :: maxrows = 1000
CHARACTER(LEN=len_col_name), DIMENSION(20) :: citem 
CHARACTER(LEN=SIZE(citem)*(len_col_name+1)) :: header
LOGICAL            :: litem
LOGICAL            :: file_exists
INTEGER(KIND=jpim) :: iii,jjj

!----------------------------------------------------

INQUIRE(FILE=TRIM(filename), EXIST = file_exists)

IF(.NOT.file_exists)THEN
  dat%ncol = 0  
  dat%nrow = 0
  RETURN
ENDIF

! Open file
OPEN(lun, FILE=TRIM(filename), FORM="FORMATTED", STATUS="OLD")


! Read header and work out column names
READ(lun,'(A)') header
litem = .FALSE.
iitem = 0
DO i = 1, LEN_TRIM(header)
  IF(header(i:i) /= ' ' .AND. header(i:i) /= '\t')THEN
    IF(.NOT.litem)THEN
      litem = .TRUE.
      ist = i
    ENDIF
  ELSE
    IF(litem)THEN
      litem = .FALSE.
      ien = i-1
      iitem = iitem + 1
      citem(iitem) = header(ist:ien)
    ENDIF
  ENDIF
ENDDO
IF(litem)THEN
  ien = LEN_TRIM(header)
  iitem = iitem + 1
  citem(iitem) = header(ist:ien)
ENDIF

! Store column names in data_frame structure
dat%ncol = iitem
ALLOCATE(dat%col_names(iitem))
DO i = 1,iitem
  dat%col_names(i) = citem(i)
ENDDO

! Start reading the data
dat%nrow = 1
ALLOCATE(dat%val(iitem,maxrows))
!dat%val=0.0_JPRB
DO
  ! If there is more data to read than allocated for, 
  ! store stats and extend memory

  IF(dat%nrow > maxrows)THEN
    ALLOCATE(dummy(iitem,maxrows))
    dummy = dat%val
    DEALLOCATE(dat%val)

    maxrows = maxrows*2
    ALLOCATE(dat%val(iitem,maxrows))
    dat%val(:,1:maxrows/2) = dummy
    DEALLOCATE(dummy)
  ENDIF

  ! Read data
  READ(lun,*, Iostat=ios ) dat%val(:,dat%nrow)

  IF (ios /= 0) THEN
    dat%nrow = dat%nrow - 1 
    EXIT
  END IF

  dat%nrow = dat%nrow + 1
ENDDO

CLOSE(lun)

! Store data for good

ALLOCATE(dummy(iitem,dat%nrow))
do jjj=1,dat%nrow
  do iii=1,iitem
    dummy(iii,jjj) = dat%val(iii,jjj)
  enddo
enddo
DEALLOCATE(dat%val)

ALLOCATE(dat%val(iitem,dat%nrow))
dat%val = dummy
DEALLOCATE(dummy)

END SUBROUTINE read_data_frame

!==========================================================
SUBROUTINE dealloc_data_frame(dat)
! Routine to deallocate a data frame.

TYPE(data_frame), INTENT(INOUT) :: dat

!-----------------------------------
IF(ASSOCIATED(dat%val)) DEALLOCATE(dat%val)
IF(ASSOCIATED(dat%col_names)) DEALLOCATE(dat%col_names)

END SUBROUTINE dealloc_data_frame


!==========================================================
INTEGER(KIND=jpim) FUNCTION df_col_name(dat, col_name)

TYPE(data_frame), INTENT(IN) :: dat
CHARACTER(LEN=len_col_name), INTENT(IN) :: col_name

INTEGER(KIND=jpim) :: i

!----------------------------------------------------

df_col_name = -1
DO i = 1, dat%ncol
  IF(dat%col_names(i) == col_name)THEN
    df_col_name = i
    EXIT
  ENDIF
END DO

END FUNCTION df_col_name

END MODULE eda_rad_aux
