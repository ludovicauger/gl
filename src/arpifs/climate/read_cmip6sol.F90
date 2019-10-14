SUBROUTINE READ_CMIP6SOL (PCMIP6SOL)

! PURPOSE
! -------
! Load CMIP6 total solar irradiance data from file.
!
!
! INTERFACE
! ---------
! READ_CMIP6SOL is called from UPDRGAS
!
!
! OUTPUTS
! ---------
! PCMIP6SOL: CMIP6 total solar irradiance data for period 1850-2100
!
!
! AUTHORS
! -------
! C. Roberts, ECMWF 2017-02-13
!
!
! MODIFICATIONS
! -------------
!
!-----------------------------------------------------------------------
USE PARKIND1  , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOECMIP   , ONLY : CSOLARDATA
USE YOMMP0    , ONLY : MYPROC, NPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST
USE YOMTAG    , ONLY : MTAGRAD
USE YOMLUN    , ONLY : FOPEN, NULOUT

IMPLICIT NONE

! ARGUMENTS
! ------------
REAL(KIND=JPRB),INTENT(OUT) :: PCMIP6SOL(1850:2100)

! LOCAL VARIABLES
! ------------
LOGICAL, SAVE        :: LDFIRST=.TRUE.
REAL(KIND=JPRB),SAVE :: ZCMIP6SOL(1850:2100)
INTEGER(KIND=JPIM)   :: I,IUNIT,IYEAR,IMINYR,IMAXYR,INYRS
REAL(KIND=JPRD)      :: ZDUM
CHARACTER(LEN=132)   :: CLSKIP_LINE
CHARACTER(LEN=300)   :: CLFN
REAL(KIND=JPRB)      :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('READ_CMIP6SOL',0,ZHOOK_HANDLE)

IF (LDFIRST) THEN
  
  ! First process actually loads the file
  IF (MYPROC == 1) THEN
    WRITE(CLFN,'(A)')""
    WRITE(CLFN,'(A)') TRIM(CSOLARDATA)
    CALL FOPEN(KUNIT=IUNIT,CDFILE=TRIM(CLFN),CDFORM='FORMATTED',CDTEXT="READ CMIP6 SOLAR FORCING:")
  
    !Skip the first two lines
    READ(UNIT=IUNIT,FMT=*) CLSKIP_LINE
    READ(UNIT=IUNIT,FMT=*) CLSKIP_LINE

    DO I=1,2000
      READ(UNIT=IUNIT,FMT=*,END=999) IYEAR, ZDUM
      ZCMIP6SOL(IYEAR) = ZDUM
          
      IF (I == 1) THEN
        IMINYR = IYEAR
        IMAXYR = IYEAR
        INYRS = 1
      ELSE 
        IMINYR = MIN(IMINYR, IYEAR)
        IMAXYR = MAX(IMAXYR, IYEAR)
        INYRS = INYRS + 1
      ENDIF
       
    ENDDO
999 CONTINUE
    CLOSE(UNIT=IUNIT)
       
    ! Test that TSI data read correctly
    WRITE(NULOUT,*)"READ_CMIP6SOL, TSI DATA: IMINYR, IMAXYR: ",IMINYR, IMAXYR
       
    IF (IMINYR /= 1850) THEN
      CALL ABOR1(' READ_CMIP6SOL: expected 1850 as first year of TSI data.')
    ELSE IF (IMAXYR /= 2100) THEN
      CALL ABOR1(' READ_CMIP6SOL: expected 2100 as last year of TSI data.')
    ELSE IF (INYRS /= 251) THEN
      CALL ABOR1(' READ_CMIP6SOL: expected 251 years of TSI data.')
    ENDIF
    
  ENDIF
  
  ! If there is more than one process then broadcast data
  IF (NPROC > 1) THEN
    CALL MPL_BROADCAST(ZCMIP6SOL, MTAGRAD, 1, &
         &   CDSTRING='READ_CMIP6SOL:')
  ENDIF
  
ENDIF
  
PCMIP6SOL(:)=ZCMIP6SOL(:)

LDFIRST = .FALSE.

IF (LHOOK) CALL DR_HOOK('READ_CMIP6SOL',1,ZHOOK_HANDLE)

END SUBROUTINE READ_CMIP6SOL
