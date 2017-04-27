#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!pgi$r opt=0 
SUBROUTINE SUECOZV(YDERDI,KINDAT,KMINUT)

!**** *SUECOZV* - GETS VARIATIONAL DISTRIBUTION OF OZONE
!                 (FOR CMIP5 RUNS)

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *SUECOZV* FROM *UPDTIM*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
!     ==== OUTPUTS ===
! ROZT1   :                : AMOUNT OF OZONE (KG/KG) 

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"

!     AUTHOR.
!     -------
!     Shuting Yang  EC-Earth 9/02/2010
!     (after SUECOZC, J.-J. MORCRETTE  E.C.M.W.F. 95/01/25)
 
!     MODIFICATIONS.
!     --------------
!     Hans Hersbach ECMWF 09/09/2010 Update input fields at year changes
!     P. Bechtold         14/05/2012 replace 86400 by RDAY

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RPI, RDAY
USE YOERDI   , ONLY : TERDI
USE YOECMIP5 , ONLY : NLON1, NLAT1, NLV1, CO3DATADIR, CO3DATAFIL, NRCP, &
 & RLATCLI, RLONCLI, RSINC1, ROZT1, RPROC1

IMPLICIT NONE

TYPE(TERDI)       ,INTENT(INOUT) :: YDERDI
INTEGER(KIND=JPIM),INTENT(IN)    :: KINDAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMINUT 
!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

!*       0.2   LOCAL ARRAYS.
!              -------------

REAL(KIND=JPRB),SAVE :: ZOZCL(NLON1,NLAT1,NLV1,0:13)
REAL(KIND=JPRB),SAVE :: ZYTIME(12), ZMDAY(12)


INTEGER(KIND=JPIM) :: IDY, IM1, IM2, IMN, JK, JL, JI, JM
INTEGER(KIND=JPIM) :: IH0,IJ0,IM0,IA0,IDD,ISS, IHR,IMIN,ISC,IYR,ILMOIS(12)

INTEGER(KIND=JPIM) :: I, IUNIT, IDIR, IFIL
LOGICAL            :: LLIS_OPEN
CHARACTER(LEN=132) :: CLSKIP_LINE

CHARACTER (LEN = 300) ::  CLFN

REAL(KIND=JPRB) :: ZTIMI, ZXTIME
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM),SAVE :: IYROLD=-999
#include "abor1.intfb.h"
#include "updcalsec.intfb.h"

#include "fcttim.func.h"      
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUECOZV',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*         1.     TIME INDEX WITHIN OZONE CLIMATOLOGY
!                 -----------------------------------

!ECEARTH: Time interpolation of climatology for any type of calendar. (See also suecaec.F90!)

IA0=NCCAA(KINDAT)
IM0=NMM(KINDAT)
IJ0=NDD(KINDAT)
IH0=0
IDD=KMINUT/1440_JPIM ! The number of days since KINDAT
ISS=MODULO(KMINUT,1440_JPIM)*60_JPIM ! The number of seconds since the start of the current day
CALL UPDCALSEC(IH0,IJ0,IM0,IA0,IDD,ISS, IHR,IMIN,ISC,IDY,IMN,IYR,ILMOIS,-1)

ZXTIME=IDY-1+(60*(60*IHR+IMIN)+ISC)/RDAY - 0.5*ILMOIS(IMN) ! Number of days relative to center of the current month
IF (ZXTIME < 0.0_JPRB) THEN
  IM1=MODULO(IMN-2,12)+1
  IM2=IMN
  ZXTIME=ZXTIME + 0.5*(ILMOIS(IM1) + ILMOIS(IM2)) ! Adjust relative time to the center of the previous month
ELSE
  IM1=IMN
  IM2=MODULO(IMN,12)+1
ENDIF
ZTIMI=ZXTIME/(0.5*(ILMOIS(IM1) + ILMOIS(IM2))) ! Compute interpolation weight between the centers of the two months

IF (IMN == 1.AND.IM1 == 12) THEN
  IM1=0
ELSEIF (IMN == 12.AND.IM2 == 1) THEN
  IM2=13
ENDIF

!*         1.     TIME INDEX WITHIN OZONE CLIMATOLOGY
!                 -----------------------
IF(IYR/=IYROLD) THEN
  IYROLD=IYR
  
  !Find a free unit number
  DO I=10,1000
    INQUIRE(UNIT=I,OPENED=LLIS_OPEN)
    IF (.NOT.LLIS_OPEN) THEN
      IUNIT = I
      EXIT
    ENDIF
  ENDDO

  ! SET TIME INTERVAL
  
  IF(IYR < 1850) THEN 
    IYR=1850
  ELSEIF(IYR >= 2100) THEN
    IYR=2100
  ENDIF

  ! OPEN OZONE FORCING FILE

  IF (IYR < 2010) THEN  
    WRITE(CO3DATAFIL,'(''Ozone_CMIP5_ACC_SPARC_'',I4.4,''.dat'')') IYR
  ENDIF
  
  IF (IYR >= 2010) THEN
    IF (NRCP == 1) THEN
      WRITE(CO3DATAFIL,'(''Ozone_CMIP5_ACC_SPARC_'',I4.4,''_RCP2.6.dat'')') IYR
    ELSEIF (NRCP == 2) THEN  
      WRITE(CO3DATAFIL,'(''Ozone_CMIP5_ACC_SPARC_'',I4.4,''_RCP4.5.dat'')') IYR
    ELSEIF (NRCP == 3) THEN
      WRITE(NULOUT,'("SUECOZV: CMIP5 RCP 6.0 OZONE DATA IS NOT AVAILABLE ",A)')CLFN
    ELSEIF (NRCP == 4) THEN
      WRITE(CO3DATAFIL,'(''Ozone_CMIP5_ACC_SPARC_'',I4.4,''_RCP8.5.dat'')') IYR    
    ENDIF
  ENDIF

  IDIR=LEN_TRIM(CO3DATADIR)
  IFIL=LEN_TRIM(CO3DATAFIL)
  CLFN=CO3DATADIR(1:IDIR)//CO3DATAFIL(1:IFIL)
  OPEN(UNIT=IUNIT,FILE=CLFN,STATUS='OLD',FORM='FORMATTED',ERR=999)
  GOTO 1000
  999 CONTINUE
  WRITE(NULOUT,'("SUECOZV: UNABLE TO OPEN FILE ",A)')CLFN
  CALL ABOR1('SUECOZV: UNABLE TO OPEN OZONE FORCING FILE')
  1000 CONTINUE
  WRITE(NULOUT,'("SUECOZV: READ IN CMIP5 OZONE DATA FROM FILE ",A)')CLFN

  ! Read in 14 months data
  DO JM=0, 13
    READ(UNIT=IUNIT,FMT=*) CLSKIP_LINE
    DO JK=1,NLV1
      READ(UNIT=IUNIT,FMT=*) CLSKIP_LINE
      DO JL=1,NLAT1
        READ(UNIT=IUNIT,FMT=*) (ZOZCL(JI,JL,JK,JM),JI=1,NLON1)
      ENDDO
    ENDDO
  ENDDO
  CLOSE(UNIT=IUNIT)

  CALL CMIP5_OZONE_COORD

  DO JI=1,NLON1
    RLONCLI(JI)=RLONCLI(JI)*RPI/180._JPRB
  ENDDO
ENDIF

!*         2.0    TIME INTERPOLATED FIELD
!                 -----------------------

!*( Field is also transformed in kg/kg! )
DO JK=1,NLV1
  DO JL=1,NLAT1
    DO JI=1,NLON1
      ROZT1(JI,JL,JK)=YDERDI%RO3 * (ZOZCL(JI,JL,JK,IM2)&
        & +ZTIMI*(ZOZCL(JI,JL,JK,IM1)-ZOZCL(JI,JL,JK,IM2)))
    ENDDO
  ENDDO
ENDDO

DO JL=1,NLAT1
  DO JI=1,NLON1
    ROZT1(JI,JL, 0)=0.0_JPRB
    ROZT1(JI,JL,NLV1+1)=ROZT1(JI,JL,NLV1)
  ENDDO
ENDDO

!     VECTOR OF LATITUDES FOR OZONE CLIMATOLOGY:

DO JL=1,NLAT1
  RSINC1(JL)=SIN(RLATCLI(JL)*RPI/180.0_JPRB) 
ENDDO

IF (LHOOK) CALL DR_HOOK('SUECOZV',1,ZHOOK_HANDLE)

!-----------------------------------------------------------------------------

CONTAINS


SUBROUTINE CMIP5_OZONE_COORD

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SUECOZV:CMIP5_OZONE_COORD',0,ZHOOK_HANDLE)

ZMDAY = (/&
 & 31._JPRB,    59.25_JPRB,  90.25_JPRB, 120.25_JPRB, 151.25_JPRB, 181.25_JPRB&
 & ,  212.25_JPRB, 243.25_JPRB, 273.25_JPRB, 304.25_JPRB, 334.25_JPRB, 365.25_JPRB&
 & /)  
ZYTIME= (/&
 & 22320._JPRB,  64980._JPRB, 107640._JPRB, 151560._JPRB, 195480._JPRB, 239400._JPRB&
 & , 283320._JPRB, 327960._JPRB, 371880._JPRB, 415800._JPRB, 459720._JPRB, 503640._JPRB&
 & /)  

RPROC1 = (/&
&    0.0_JPRB,&
&    100._JPRB,  150._JPRB,    200._JPRB,   300._JPRB,   500._JPRB,&
&    700._JPRB, 1000._JPRB,   1500._JPRB,  2000._JPRB,  3000._JPRB,&
&    5000._JPRB, 7000._JPRB,   8000._JPRB, 10000._JPRB, 15000._JPRB,&
&    20000._JPRB, 25000._JPRB, 30000._JPRB, 40000._JPRB, 50000._JPRB,&
&    60000._JPRB, 70000._JPRB, 85000._JPRB,100000._JPRB,&
&    110000._JPRB&
& /)

RLATCLI= (/&
& -90.0, -85.0, -80.0, -75.0, -70.0, -65.0, -60.0, -55.0,&
& -50.0, -45.0, -40.0, -35.0, -30.0, -25.0, -20.0, -15.0,&
& -10.0,  -5.0,   0.0,   5.0,  10.0,  15.0,  20.0,  25.0,&
& 30.0,  35.0,  40.0,  45.0,  50.0,  55.0,  60.0,  65.0,&
&  70.0,  75.0,  80.0,  85.0,  90.0 /)

RLONCLI=(/&
&   0.0,   5.0,  10.0,  15.0,  20.0,  25.0,  30.0,  35.0,&
&   40.0,  45.0,  50.0,  55.0,  60.0,  65.0,  70.0,  75.0,&
&   80.0,  85.0,  90.0,  95.0, 100.0, 105.0, 110.0, 115.0,&
&   120.0, 125.0, 130.0, 135.0, 140.0, 145.0, 150.0, 155.0,&
&   160.0, 165.0, 170.0, 175.0, 180.0, 185.0, 190.0, 195.0,&
&   200.0, 205.0, 210.0, 215.0, 220.0, 225.0, 230.0, 235.0,&
&   240.0, 245.0, 250.0, 255.0, 260.0, 265.0, 270.0, 275.0,&
&   280.0, 285.0, 290.0, 295.0, 300.0, 305.0, 310.0, 315.0,&
& 320.0, 325.0, 330.0, 335.0, 340.0, 345.0, 350.0, 355.0 /)

IF (LHOOK) CALL DR_HOOK('SUECOZV:CMIP5_OZONE_COORD',1,ZHOOK_HANDLE)
END SUBROUTINE CMIP5_OZONE_COORD


END SUBROUTINE SUECOZV


