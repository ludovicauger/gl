SUBROUTINE READ_CMIP6GHG (PHVAR,PFVAR)

!**** *READ_CMIP6GHG* - READS CMIP6-RECOMMENDED GREENHOUSE GAS DATA
!                       FOR 1: CO2, 2: CH4, 3: NO2, 4: CFC11, 5: CFC12

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *READ_CMIP6GHG* FROM *UPDRGAS*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
!     ==== OUTPUTS ===
! PHVAR   : HISTIRICAL DATA FROM 1850 TO 2000
! PFVAR   : 4-SCENARIO DATA FROM 2000 TO 2100
!
!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        CMIP6 RECOMMENDED DATA SETS

!     AUTHOR.
!     -------
!     Retish Senan/Chris Roberts  ECMWF 11/01/2017


!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOECMIP  , ONLY : GHGDATADIR
USE YOMLUN   , ONLY : FOPEN, NULOUT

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

IF (LHOOK) CALL DR_HOOK('READ_CMIP6GHG',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF(LDFIRST) then
! Only read this info once
! Historical data set
  WRITE(CLFN,'(A)')""
  WRITE(CLFN,'(2A)')TRIM(GHGDATADIR),"/CMIP6_GHG_HISTORICAL_with_CFC11.dat"
  WRITE(NULOUT,*)"GHGDATADIR:",GHGDATADIR
  CALL FOPEN(KUNIT=IUNIT,CDFILE=TRIM(CLFN),CDFORM='FORMATTED',CDTEXT="READ_CMIP6, historical data:")
  !Skip the first two lines
  READ(UNIT=IUNIT,FMT=*) CLSKIP_LINE
  READ(UNIT=IUNIT,FMT=*) CLSKIP_LINE
  DO I=1,2000
    READ(UNIT=IUNIT,FMT=*,END=999) IYEAR, ZDUM(1:5)
    IF (IYEAR>=1850 .AND. IYEAR<=2000) ZHVAR(IYEAR-1849,:)=REAL(ZDUM(:),JPRB)
  ENDDO
999 CONTINUE
  CLOSE(UNIT=IUNIT)

! CMIP6 21st century GHG scenarios not available as of 2017-05-18. 
! Current approach reads external data files that contain CMIP6 
! historical values for period 2000-2014 and CMIP5 RCPs thereafter.
  DO J=1,4
   WRITE(CLFN,'(A)')""
   IF(J==1) WRITE(CLFN,'(2A)')TRIM(GHGDATADIR),"CMIP6_GHG_HISTORICAL_with_CFC11_EXTEND_WITH_RCP3PD.dat"
   IF(J==2) WRITE(CLFN,'(2A)')TRIM(GHGDATADIR),"CMIP6_GHG_HISTORICAL_with_CFC11_EXTEND_WITH_RCP45.dat"
   IF(J==3) WRITE(CLFN,'(2A)')TRIM(GHGDATADIR),"CMIP6_GHG_HISTORICAL_with_CFC11_EXTEND_WITH_RCP6.dat"
   IF(J==4) WRITE(CLFN,'(2A)')TRIM(GHGDATADIR),"CMIP6_GHG_HISTORICAL_with_CFC11_EXTEND_WITH_RCP85.dat"

   CALL FOPEN(KUNIT=IUNIT,CDFILE=TRIM(CLFN),CDFORM='FORMATTED',CDTEXT="READ_CMIP6 scenario:")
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

IF (LHOOK) CALL DR_HOOK('READ_CMIP6GHG',1,ZHOOK_HANDLE)

!-----------------------------------------------------------------------------

END SUBROUTINE READ_CMIP6GHG


