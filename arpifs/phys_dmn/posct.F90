!OPTIONS XOPT(NOEVAL)
SUBROUTINE POSCT(KNOIR,PTIMTR,PLON,PLAT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNOIR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTIMTR 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT 
INTEGER(KIND=JPIM) :: IOK, JBOUC

REAL(KIND=JPRB) :: ZCONDR, ZELAPSED, ZFRAC

! --------------------------------------------------------------
! --------------------------------------------------------------
! **** *posct* Compute POSition of Center of Totality.
! **** *posct* Compute POSition of Center of Totality.
! --------------------------------------------------------------
! --------------------------------------------------------------
! Sujet:
! Sujet:
! Arguments explicites:
! Arguments explicites:
! Arguments implicites:
! Arguments implicites:
! Methode:
! Methode:
! Externes:
! Externes:
! Auteur:   1999-07, J.M. Piriou.
! Auteur:   1999-07, J.M. Piriou.
! Modifications:
! Modifications:
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! --------------------------------------------------------------
! --------------------------------------------------------------
! Input:
! Input:
! ptimtr: time since 1.1.200012 UTC (seconds).
! ptimtr: time since 1.1.200012 UTC (seconds).
! Output:
! Output:
! plon: longitude of central totality zone (rad).
! plon: longitude of central totality zone (rad).
! plat: latitude of central totality zone (rad).
! plat: latitude of central totality zone (rad).
! --------------------------------------------------------------
! --------------------------------------------------------------

REAL(KIND=JPRB) :: ZHUTC(36)
REAL(KIND=JPRB) :: ZLAT_DEG(36)
REAL(KIND=JPRB) :: ZLON_DEG(36)
REAL(KIND=JPRB) :: ZH1C(36)
REAL(KIND=JPRB) :: ZH2C(36)
REAL(KIND=JPRB) :: ZH3C(36)
REAL(KIND=JPRB) :: ZH4C(36)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------
!-------------------------------------------------
! "Hard-data" got from french "Bureau des Longitudes".
! "Hard-data" got from french "Bureau des Longitudes".
!-------------------------------------------------
!-------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSCT',0,ZHOOK_HANDLE)
ZHUTC(01)=   9.58333_JPRB
ZLAT_DEG(01)=  45.98000_JPRB
ZLON_DEG(01)= -44.36167_JPRB
ZH1C(01)=   8.59967_JPRB
ZH2C(01)=   9.57331_JPRB
ZH3C(01)=   9.59339_JPRB
ZH4C(01)=  10.65775_JPRB

ZHUTC(02)=   9.66667_JPRB
ZLAT_DEG(02)=  47.69167_JPRB
ZLON_DEG(02)= -35.03333_JPRB
ZH1C(02)=   8.62994_JPRB
ZH2C(02)=   9.65506_JPRB
ZH3C(02)=   9.67831_JPRB
ZH4C(02)=  10.80208_JPRB

ZHUTC(03)=   9.75000_JPRB
ZLAT_DEG(03)=  48.74167_JPRB
ZLON_DEG(03)= -29.72000_JPRB
ZH1C(03)=   8.67011_JPRB
ZH2C(03)=   9.73714_JPRB
ZH3C(03)=   9.76292_JPRB
ZH4C(03)=  10.93247_JPRB

ZHUTC(04)=   9.83333_JPRB
ZLAT_DEG(04)=  49.42500_JPRB
ZLON_DEG(04)= -23.40667_JPRB
ZH1C(04)=   8.71547_JPRB
ZH2C(04)=   9.81939_JPRB
ZH3C(04)=   9.84733_JPRB
ZH4C(04)=  11.05481_JPRB

ZHUTC(05)=   9.91667_JPRB
ZLAT_DEG(05)=  49.86167_JPRB
ZLON_DEG(05)= -18.45167_JPRB
ZH1C(05)=   8.76433_JPRB
ZH2C(05)=   9.90175_JPRB
ZH3C(05)=   9.93161_JPRB
ZH4C(05)=  11.17122_JPRB

ZHUTC(06)=  10.00000_JPRB
ZLAT_DEG(06)=  50.11167_JPRB
ZLON_DEG(06)= -13.03667_JPRB
ZH1C(06)=   8.81589_JPRB
ZH2C(06)=   9.98422_JPRB
ZH3C(06)=  10.01581_JPRB
ZH4C(06)=  11.28283_JPRB

ZHUTC(07)=  10.08333_JPRB
ZLAT_DEG(07)=  50.21000_JPRB
ZLON_DEG(07)=  -9.26167_JPRB
ZH1C(07)=   8.86969_JPRB
ZH2C(07)=  10.06678_JPRB
ZH3C(07)=  10.09992_JPRB
ZH4C(07)=  11.39022_JPRB

ZHUTC(08)=  10.16667_JPRB
ZLAT_DEG(08)=  50.18167_JPRB
ZLON_DEG(08)=  -5.19667_JPRB
ZH1C(08)=   8.92547_JPRB
ZH2C(08)=  10.14942_JPRB
ZH3C(08)=  10.18394_JPRB
ZH4C(08)=  11.49389_JPRB

ZHUTC(09)=  10.25000_JPRB
ZLAT_DEG(09)=  50.04667_JPRB
ZLON_DEG(09)=  -2.88500_JPRB
ZH1C(09)=   8.98311_JPRB
ZH2C(09)=  10.23214_JPRB
ZH3C(09)=  10.26789_JPRB
ZH4C(09)=  11.59408_JPRB

ZHUTC(10)=  10.33333_JPRB
ZLAT_DEG(10)=  49.81667_JPRB
ZLON_DEG(10)=   0.36000_JPRB
ZH1C(10)=   9.04250_JPRB
ZH2C(10)=  10.31492_JPRB
ZH3C(10)=  10.35178_JPRB
ZH4C(10)=  11.69108_JPRB

ZHUTC(11)=  10.41667_JPRB
ZLAT_DEG(11)=  49.50333_JPRB
ZLON_DEG(11)=   3.64833_JPRB
ZH1C(11)=   9.10367_JPRB
ZH2C(11)=  10.39778_JPRB
ZH3C(11)=  10.43558_JPRB
ZH4C(11)=  11.78508_JPRB

ZHUTC(12)=  10.50000_JPRB
ZLAT_DEG(12)=  49.11500_JPRB
ZLON_DEG(12)=   6.77000_JPRB
ZH1C(12)=   9.16656_JPRB
ZH2C(12)=  10.48067_JPRB
ZH3C(12)=  10.51933_JPRB
ZH4C(12)=  11.87628_JPRB

ZHUTC(13)=  10.58333_JPRB
ZLAT_DEG(13)=  48.65833_JPRB
ZLON_DEG(13)=   9.74333_JPRB
ZH1C(13)=   9.23122_JPRB
ZH2C(13)=  10.56367_JPRB
ZH3C(13)=  10.60303_JPRB
ZH4C(13)=  11.96486_JPRB

ZHUTC(14)=  10.66667_JPRB
ZLAT_DEG(14)=  48.14000_JPRB
ZLON_DEG(14)=  12.58167_JPRB
ZH1C(14)=   9.29769_JPRB
ZH2C(14)=  10.64669_JPRB
ZH3C(14)=  10.68664_JPRB
ZH4C(14)=  12.05094_JPRB

ZHUTC(15)=  10.75000_JPRB
ZLAT_DEG(15)=  47.56500_JPRB
ZLON_DEG(15)=  15.30000_JPRB
ZH1C(15)=   9.36606_JPRB
ZH2C(15)=  10.72981_JPRB
ZH3C(15)=  10.77017_JPRB
ZH4C(15)=  12.13469_JPRB

ZHUTC(16)=  10.83333_JPRB
ZLAT_DEG(16)=  46.93833_JPRB
ZLON_DEG(16)=  17.91000_JPRB
ZH1C(16)=   9.43633_JPRB
ZH2C(16)=  10.81300_JPRB
ZH3C(16)=  10.85367_JPRB
ZH4C(16)=  12.21625_JPRB

ZHUTC(17)=  10.91667_JPRB
ZLAT_DEG(17)=  46.26000_JPRB
ZLON_DEG(17)=  20.42500_JPRB
ZH1C(17)=   9.50864_JPRB
ZH2C(17)=  10.89622_JPRB
ZH3C(17)=  10.93708_JPRB
ZH4C(17)=  12.29572_JPRB

ZHUTC(18)=  11.00000_JPRB
ZLAT_DEG(18)=  45.53500_JPRB
ZLON_DEG(18)=  22.85500_JPRB
ZH1C(18)=   9.58300_JPRB
ZH2C(18)=  10.97953_JPRB
ZH3C(18)=  11.02044_JPRB
ZH4C(18)=  12.37328_JPRB

ZHUTC(19)=  11.08333_JPRB
ZLAT_DEG(19)=  44.76667_JPRB
ZLON_DEG(19)=  25.21000_JPRB
ZH1C(19)=   9.65956_JPRB
ZH2C(19)=  11.06289_JPRB
ZH3C(19)=  11.10372_JPRB
ZH4C(19)=  12.44897_JPRB

ZHUTC(20)=  11.16667_JPRB
ZLAT_DEG(20)=  43.95500_JPRB
ZLON_DEG(20)=  27.50333_JPRB
ZH1C(20)=   9.73833_JPRB
ZH2C(20)=  11.14633_JPRB
ZH3C(20)=  11.18694_JPRB
ZH4C(20)=  12.52292_JPRB

ZHUTC(21)=  11.25000_JPRB
ZLAT_DEG(21)=  43.10167_JPRB
ZLON_DEG(21)=  29.74333_JPRB
ZH1C(21)=   9.81944_JPRB
ZH2C(21)=  11.22981_JPRB
ZH3C(21)=  11.27011_JPRB
ZH4C(21)=  12.59525_JPRB

ZHUTC(22)=  11.33333_JPRB
ZLAT_DEG(22)=  42.20667_JPRB
ZLON_DEG(22)=  31.94167_JPRB
ZH1C(22)=   9.90297_JPRB
ZH2C(22)=  11.31336_JPRB
ZH3C(22)=  11.35322_JPRB
ZH4C(22)=  12.66597_JPRB

ZHUTC(23)=  11.41667_JPRB
ZLAT_DEG(23)=  41.27167_JPRB
ZLON_DEG(23)=  34.11000_JPRB
ZH1C(23)=   9.98900_JPRB
ZH2C(23)=  11.39697_JPRB
ZH3C(23)=  11.43628_JPRB
ZH4C(23)=  12.73522_JPRB

ZHUTC(24)=  11.50000_JPRB
ZLAT_DEG(24)=  40.29500_JPRB
ZLON_DEG(24)=  36.26000_JPRB
ZH1C(24)=  10.07758_JPRB
ZH2C(24)=  11.48067_JPRB
ZH3C(24)=  11.51928_JPRB
ZH4C(24)=  12.80303_JPRB

ZHUTC(25)=  11.58333_JPRB
ZLAT_DEG(25)=  39.27500_JPRB
ZLON_DEG(25)=  38.40667_JPRB
ZH1C(25)=  10.16883_JPRB
ZH2C(25)=  11.56439_JPRB
ZH3C(25)=  11.60219_JPRB
ZH4C(25)=  12.86942_JPRB

ZHUTC(26)=  11.66667_JPRB
ZLAT_DEG(26)=  38.21167_JPRB
ZLON_DEG(26)=  40.56167_JPRB
ZH1C(26)=  10.26283_JPRB
ZH2C(26)=  11.64817_JPRB
ZH3C(26)=  11.68506_JPRB
ZH4C(26)=  12.93444_JPRB

ZHUTC(27)=  11.75000_JPRB
ZLAT_DEG(27)=  37.10167_JPRB
ZLON_DEG(27)=  42.74333_JPRB
ZH1C(27)=  10.35964_JPRB
ZH2C(27)=  11.73203_JPRB
ZH3C(27)=  11.76789_JPRB
ZH4C(27)=  12.99811_JPRB

ZHUTC(28)=  11.83333_JPRB
ZLAT_DEG(28)=  35.94167_JPRB
ZLON_DEG(28)=  44.97167_JPRB
ZH1C(28)=  10.45936_JPRB
ZH2C(28)=  11.81594_JPRB
ZH3C(28)=  11.85064_JPRB
ZH4C(28)=  13.06039_JPRB

ZHUTC(29)=  11.91667_JPRB
ZLAT_DEG(29)=  34.72667_JPRB
ZLON_DEG(29)=  47.27000_JPRB
ZH1C(29)=  10.56214_JPRB
ZH2C(29)=  11.89992_JPRB
ZH3C(29)=  11.93333_JPRB
ZH4C(29)=  13.12125_JPRB

ZHUTC(30)=  12.00000_JPRB
ZLAT_DEG(30)=  33.44667_JPRB
ZLON_DEG(30)=  49.66833_JPRB
ZH1C(30)=  10.66808_JPRB
ZH2C(30)=  11.98394_JPRB
ZH3C(30)=  12.01597_JPRB
ZH4C(30)=  13.18061_JPRB

ZHUTC(31)=  12.08333_JPRB
ZLAT_DEG(31)=  32.09667_JPRB
ZLON_DEG(31)=  52.20667_JPRB
ZH1C(31)=  10.77742_JPRB
ZH2C(31)=  12.06806_JPRB
ZH3C(31)=  12.09853_JPRB
ZH4C(31)=  13.23833_JPRB

ZHUTC(32)=  12.16667_JPRB
ZLAT_DEG(32)=  30.65667_JPRB
ZLON_DEG(32)=  54.94000_JPRB
ZH1C(32)=  10.89044_JPRB
ZH2C(32)=  12.15222_JPRB
ZH3C(32)=  12.18103_JPRB
ZH4C(32)=  13.29417_JPRB

ZHUTC(33)=  12.25000_JPRB
ZLAT_DEG(33)=  29.10667_JPRB
ZLON_DEG(33)=  57.95167_JPRB
ZH1C(33)=  11.00767_JPRB
ZH2C(33)=  12.23650_JPRB
ZH3C(33)=  12.26342_JPRB
ZH4C(33)=  13.34772_JPRB

ZHUTC(34)=  12.33333_JPRB
ZLAT_DEG(34)=  27.40667_JPRB
ZLON_DEG(34)=  61.37333_JPRB
ZH1C(34)=  11.12997_JPRB
ZH2C(34)=  12.32086_JPRB
ZH3C(34)=  12.34572_JPRB
ZH4C(34)=  13.39833_JPRB

ZHUTC(35)=  12.41667_JPRB
ZLAT_DEG(35)=  25.48667_JPRB
ZLON_DEG(35)=  65.46167_JPRB
ZH1C(35)=  11.25906_JPRB
ZH2C(35)=  12.40539_JPRB
ZH3C(35)=  12.42786_JPRB
ZH4C(35)=  13.44467_JPRB

ZHUTC(36)=  12.50000_JPRB
ZLAT_DEG(36)=  23.17167_JPRB
ZLON_DEG(36)=  70.82000_JPRB
ZH1C(36)=  11.39925_JPRB
ZH2C(36)=  12.49017_JPRB
ZH3C(36)=  12.50978_JPRB
ZH4C(36)=  13.48347_JPRB

!-------------------------------------------------
!-------------------------------------------------
! Convert the elapsed time since 1.1.200012 UTC
! Convert the elapsed time since 1.1.200012 UTC
! in UTC hours.
! in UTC hours.
! -12398400. is the value of ptimtr at 11.8.19990 UTC.
! -12398400. is the value of ptimtr at 11.8.19990 UTC.
!-------------------------------------------------
!-------------------------------------------------

IF(KNOIR == 1) THEN
  !
  !
  !-------------------------------------------------
  !-------------------------------------------------
  ! Eclipse on 11.8.1999 only.
  ! Eclipse on 11.8.1999 only.
  !-------------------------------------------------
  !-------------------------------------------------
  !
  !
  ZELAPSED=(PTIMTR+12398400._JPRB)/3600._JPRB
ELSEIF(KNOIR == -999) THEN
  !
  !
  !-------------------------------------------------
  !-------------------------------------------------
  ! Eclipse every day!...
  ! Eclipse every day!...
  !-------------------------------------------------
  !-------------------------------------------------
  !
  !
  ZELAPSED=(PTIMTR+12398400._JPRB)/3600._JPRB
  ZFRAC=ZELAPSED/24._JPRB
  ZELAPSED=24._JPRB*(ZFRAC-NINT(ZFRAC-0.5_JPRB))
ELSE
  ZELAPSED=0.0_JPRB
ENDIF

!-------------------------------------------------
!-------------------------------------------------
! Look for closest hard data to current time.
! Look for closest hard data to current time.
!-------------------------------------------------
!-------------------------------------------------

IOK=0
DO JBOUC=1,35
  IF(ZELAPSED >= ZHUTC(JBOUC).AND.ZELAPSED <= ZHUTC(JBOUC+1)) IOK=JBOUC
ENDDO
IF(IOK /= 0) THEN
  !
  !
  !-------------------------------------------------
  !-------------------------------------------------
  ! Current time is between zhutc(iok) and zhutc(iok+1).
  ! Current time is between zhutc(iok) and zhutc(iok+1).
  ! Interpolate all fields at current time.
  ! Interpolate all fields at current time.
  !-------------------------------------------------
  !-------------------------------------------------
  !
  !
  ZCONDR=ATAN(1.0_JPRB)/45._JPRB
  PLON=ZCONDR*(ZLON_DEG(IOK)+(ZLON_DEG(IOK+1)-ZLON_DEG(IOK))*(ZELAPSED- &
   & ZHUTC(IOK))/(ZHUTC(IOK+1)-ZHUTC(IOK)))  
  PLAT=ZCONDR*(ZLAT_DEG(IOK)+(ZLAT_DEG(IOK+1)-ZLAT_DEG(IOK))*(ZELAPSED- &
   & ZHUTC(IOK))/(ZHUTC(IOK+1)-ZHUTC(IOK)))  
ELSE
  !
  !
  !-------------------------------------------------
  !-------------------------------------------------
  ! Current time is outside hard data.
  ! Current time is outside hard data.
  !-------------------------------------------------
  !-------------------------------------------------
  !
  !
  PLON=0.0_JPRB
  PLAT=0.0_JPRB
ENDIF
IF (LHOOK) CALL DR_HOOK('POSCT',1,ZHOOK_HANDLE)
END SUBROUTINE POSCT
