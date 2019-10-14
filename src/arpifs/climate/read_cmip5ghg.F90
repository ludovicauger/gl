SUBROUTINE READ_CMIP5GHG (PHVAR,PFVAR)

!**** *READ_CMIP5GHG* - READS CMIP5-RECOMMENDED GREENHOUSE GAS DATA
!                       FOR 1: CO2, 2: CH4, 3: NO2, 4: CFC11, 5: CFC12

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *READ_CMIP5GHG* FROM *UPDRGAS*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
!     ==== OUTPUTS ===
! PHVAR   : HISTIRICAL DATA FROM 1850 TO 2000
! PFVAR   : 4-SCENARIO DATA FROM 2000 TO 2100

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        CMIP5 RECOMMENDED DATA SETS

!     AUTHOR.
!     -------
!     Hans Hersbach  ECMWF 10/09/2010

!     MODIFIED:
!     F. Vana  05-Mar-2015  Support for single precision
!     C. Roberts - support for unified YOECMIP module.

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOECMIP  , ONLY : GHGDATADIR
USE YOMLUN   , ONLY : FOPEN

IMPLICIT NONE


!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

REAL(KIND=JPRB),INTENT(OUT) :: PHVAR(151,5), PFVAR( 101,4,5)

!*       0.2   LOCAL VARIABLES.
!              ---------------

INTEGER(KIND=JPIM) :: I,J,IUNIT,IYEAR
REAL(KIND=JPRD)    :: ZDUM(5)
CHARACTER(LEN=132) :: CLSKIP_LINE

CHARACTER (LEN = 300) ::  CLFN
LOGICAL, SAVE :: LDFIRST=.TRUE.
REAL(KIND=JPRB),SAVE :: ZHVAR(151,5), ZFVAR( 101,4,5)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('READ_CMIP5GHG',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF(LDFIRST) then
! Only read this info once
! Historical data set
  WRITE(CLFN,'(A)')""
  WRITE(CLFN,'(2A)')TRIM(GHGDATADIR),"/PRE2005_MIDYR_CONC.txt"
  CALL FOPEN(KUNIT=IUNIT,CDFILE=TRIM(CLFN),CDFORM='FORMATTED',CDTEXT="READ_CMIP5, historical data:")
  !Skip the first two lines
  READ(UNIT=IUNIT,FMT=*) CLSKIP_LINE
  READ(UNIT=IUNIT,FMT=*) CLSKIP_LINE
  DO I=1,2000
    READ(UNIT=IUNIT,FMT=*,END=999) IYEAR, ZDUM(1:5)
    IF (IYEAR>=1850 .AND. IYEAR<=2000) ZHVAR(IYEAR-1849,:)=REAL(ZDUM(:),JPRB)
  ENDDO
999 CONTINUE
  CLOSE(UNIT=IUNIT)

! 21st century scenarios
  DO J=1,4
   WRITE(CLFN,'(A)')""
   IF(J==1) WRITE(CLFN,'(2A)')TRIM(GHGDATADIR),"RCP3PD_MIDYR_CONC.txt"
   IF(J==2) WRITE(CLFN,'(2A)')TRIM(GHGDATADIR),"RCP45_MIDYR_CONC.txt"
   IF(J==3) WRITE(CLFN,'(2A)')TRIM(GHGDATADIR),"RCP6_MIDYR_CONC.txt"
   IF(J==4) WRITE(CLFN,'(2A)')TRIM(GHGDATADIR),"RCP85_MIDYR_CONC.txt"

   CALL FOPEN(KUNIT=IUNIT,CDFILE=TRIM(CLFN),CDFORM='FORMATTED',CDTEXT="READ_CMIP5 scenario:")
   !Skip the first two lines
   READ(UNIT=IUNIT,FMT=*) CLSKIP_LINE
   READ(UNIT=IUNIT,FMT=*) CLSKIP_LINE
   DO I=1,101
     READ(UNIT=IUNIT,FMT=*) IYEAR, ZFVAR(I,J,1:5)
   ENDDO
   CLOSE(UNIT=IUNIT)
  ENDDO
ENDIF

LDFIRST=.FALSE.
PHVAR(:,:  )=ZHVAR(:,:  )
PFVAR(:,:,:)=ZFVAR(:,:,:)

IF (LHOOK) CALL DR_HOOK('READ_CMIP5GHG',1,ZHOOK_HANDLE)

!-----------------------------------------------------------------------------

END SUBROUTINE READ_CMIP5GHG


