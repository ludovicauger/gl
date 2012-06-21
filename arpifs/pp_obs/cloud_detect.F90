SUBROUTINE CLOUD_DETECT(K_IMETHOD,KNCH,KMINLEV,KMAXLEV,KCHANID,PALLMOD,&
 & PALLOBS,PALLLEVEL,K_PALLCLOUDF)  

!*** *CLOUD_DETECT* - CLOUD FLAGGING FOR AIRS USING DIGITAL FILTER
!                     OR CHI-SQUARED METHODS

!    AUTHOR: PHIL WATTS      DATE : 02-01-21

!    PURPOSE.
!    -------
!    FLAG THE PRESENCE OR OTHERWISE OF CLOUD CONTAMINATION IN AIRS
!    CHANNELS USING A RANK-SORTED/MODEL DIFFERENCE METHOD. METHODS
!    SUPPORTED ARE DIGITAL FILTER AND CHI-SQUARED FILTER.

!**  INTERFACE.
!    ---------
!**  *CALL* * CLOUD_DETECT( )* (FROM RADTRCLD)
!    WHERE IMETHOD      : Method choice - 1=Digital else = Chi-squared
!          KNCH         : Number of channels
!          KMINLEV      : model level corresponding to 200hPa (top of initial cloud search)
!          KMAXLEV      : model level corresponding to surface (lower extent of cloud)            
!          PCHANID      : AIRS channel indicies of input channels
!          PALLMOD      : Clear brightness temperatures from Model
!          PALLOBS      : Potentially cloudy observations
!          PALLLEVEL    : Pressure level assignment to channel (RADTRCLD)
!          PALLCLOUDF   : Cloud flag by channel; 0=clear, 1=cloudy

!**  EXTERNALS
!    ---------
!    KEYSORT, CF_DIGITAL, CF_CHISQR, MOVINGA

!    MODIFICATIONS
!    -------------
!    NONE
!*   ------------------------------------------------------------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   
USE ECSORT   , ONLY : KEYSORT

IMPLICIT NONE

!* 0.1 Global arrays

INTEGER(KIND=JPIM),INTENT(IN)    :: KNCH! no. of channels 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IMETHOD ! filter choice
INTEGER(KIND=JPIM),INTENT(IN)    :: KMINLEV   ! model level corresponding to 200hPa (top of initial cloud search)
INTEGER(KIND=JPIM),INTENT(IN)    :: KMAXLEV   ! model level corresponding to surface (lower extent of cloud)           
INTEGER(KIND=JPIM),INTENT(IN)    :: KCHANID(KNCH) ! AIRS channel IDs
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALLMOD(KNCH) ! Model clear radiance estimates
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALLOBS(KNCH) ! Observed radiances
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALLLEVEL(KNCH) ! channel pressure level
INTEGER(KIND=JPIM),INTENT(INOUT) :: K_PALLCLOUDF(KNCH) ! cloud flags
!* 0.2 local variables

INTEGER(KIND=JPIM) :: IST,ICOUNT,J,I_K,JBAND

!* 0.3 Local variables - band splitting details
INTEGER(KIND=JPIM) :: IBANDID(150,5),IBANDCT(5)        ! store for AIRS chan IDs per band
LOGICAL :: LL_LFOUND
REAL(KIND=JPRB), ALLOCATABLE :: ZDBT(:),ZLEVEL(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: INDEX(:),IDCHAN(:),ICLOUDF(:)

!* 0.4 Local variables - digital filter parameters
INTEGER(KIND=JPIM) :: ICHAN_HIGH      ! First high channel cloud-free a-priori
INTEGER(KIND=JPIM) :: ICHAN_LOW       ! Lowest channel considered
REAL(KIND=JPRB),PARAMETER  :: ZTHRESH_DT=0.5_JPRB       ! Solution contaminated threshold
REAL(KIND=JPRB),PARAMETER  :: ZTHRESH_GRAD=0.02_JPRB    ! Gradient threshold at which to stop filter procession

INTEGER(KIND=JPIM),PARAMETER :: IWINDOW(5) = (/ 10,6,8,5,8 /) ! Window widths for smoothing filter
!REAL(KIND=JPRB) :: ZCLDLEVEL                            ! Lowest clear level from 15um band
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cf_digital.intfb.h"

!* 0.5 Band channels
DATA IBANDID / &
 & 1,   6,   7,  10,  11,  15,  16,  17,  20,  21,&
 & 22,  24,  27,  28,  30,  36,  39,  40,  42,  51,&
 & 52,  54,  55,  56,  59,  62,  63,  68,  69,  71,&
 & 72,  73,  74,  75,  76,  77,  78,  79,  80,  82,&
 & 83,  84,  86,  92,  93,  98,  99, 101, 104, 105,&
 & 108, 110, 111, 113, 116, 117, 123, 124, 128, 129,&
 & 138, 139, 144, 145, 150, 151, 156, 157, 159, 162,&
 & 165, 168, 169, 170, 172, 173, 174, 175, 177, 179,&
 & 180, 182, 185, 186, 190, 192, 193, 198, 201, 204,&
 & 207, 210, 213, 215, 216, 218, 221, 224, 226, 227,&
 & 232, 239, 248, 250, 251, 252, 253, 256, 257, 261,&
 & 262, 267, 272, 295, 299, 300, 305, 308, 309, 310,&
 & 318, 321, 325, 333, 338, 355, 362, 375, 453, 475,&
 & 484, 497, 528, 587, 672, 787, 791, 843, 870, 914,&
 & 950,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 1003,1012,1019,1024,1030,1038,1048,1069,1079,1082,&
 & 1083,1088,1090,1092,1095,1104,1111,1115,1116,1119,&
 & 1120,1123,1130,1138,1142,1178,1199,1206,1221,1237,&
 & 1252,1260,1263,1266,1278,1285,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 1290,1301,1304,1329,1371,1382,1415,1424,1449,1455,&
 & 1466,1471,1477,1479,1488,1500,1519,1520,1538,1545,&
 & 1565,1574,1583,1593,1614,1627,1636,1644,1652,1669,&
 & 1674,1681,1694,1708,1717,1723,1740,1748,1751,1756,&
 & 1763,1766,1771,1777,1780,1783,1794,1800,1803,1806,&
 & 1812,1826,1843,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 1852,1865,1866,1867,1868,1869,1872,1873,1875,1876,&
 & 1877,1881,1882,1883,1884,1897,1901,1911,1917,1918,&
 & 1921,1923,1924,1928,1937,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 1938,1939,1941,1946,1947,1948,1958,1971,1973,1988,&
 & 1995,2084,2085,2097,2098,2099,2100,2101,2103,2104,&
 & 2106,2107,2108,2109,2110,2111,2112,2113,2114,2115,&
 & 2116,2117,2118,2119,2120,2121,2122,2123,2128,2134,&
 & 2141,2145,2149,2153,2164,2189,2197,2209,2226,2234,&
 & 2280,2318,2321,2325,2328,2333,2339,2348,2353,2355,&
 & 2363,2370,2371,2377,   0,   0,   0,   0,   0,   0,&     
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0,&
 & 0,   0,   0,   0,   0,   0,   0,   0,   0,   0 /  

DATA IBANDCT /141, 36, 53, 25, 64 /

!*   ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CLOUD_DETECT',0,ZHOOK_HANDLE)
K_PALLCLOUDF(:)=1       ! intialise ALL channels to cloudy
 
!1 Loop over 5 bands  
BAND_LOOP: DO JBAND=1,5                      ! Loop over band
  ALLOCATE (ZDBT(IBANDCT(JBAND)))
  ZDBT(:)=0.0_JPRB
  ALLOCATE (ZLEVEL(IBANDCT(JBAND)))
  ZLEVEL(:)=61.0_JPRB
  ALLOCATE (ICLOUDF(IBANDCT(JBAND)))
  ALLOCATE (INDEX(IBANDCT(JBAND)))
  ALLOCATE (IDCHAN(IBANDCT(JBAND)))
  IDCHAN(:)=1

!1.1 find channels within current band
! K=0
! DO J=1,IBANDCT(JBAND)
!  DO WHILE (KCHANID(K) .ne. IBANDID(J,I))
!  K=K+1
!  IF(K > KNCH) CALL ABOR1('CLOUD_DETECT:requested AIRS-channel not in NRT')
!  ENDDO
!  ZDBT(J)=PALLOBS(K)-PALLMOD(K)
!  ZLEVEL(J)=PALLLEVEL(K)
!  INDEX(J)=J
!  IDCHAN(J)=K
! ENDDO
! WRITE(nulout,*) 'About to load arrays for band:',I
! CALL FLUSH(nulout)
!1.1 Alternative -----------------------------------------------------------
  DO J=1,IBANDCT(JBAND)
    LL_LFOUND=.FALSE.
    DO I_K=1,KNCH
      IF (KCHANID(I_K) == IBANDID(J,JBAND)) THEN
        LL_LFOUND=.TRUE.
        ZDBT(J)=PALLOBS(I_K)-PALLMOD(I_K)
        ZLEVEL(J)=PALLLEVEL(I_K)
        INDEX(J)=J
        IDCHAN(J)=I_K
      ENDIF
    ENDDO
    IF (.NOT. LL_LFOUND ) THEN
      WRITE(NULOUT,*)'**CLOUD_DETECT - WARNING: CHANNELS NOT FOUND CYCLING BAND: **',&
       & JBAND,J,IBANDID(J,JBAND)
      DEALLOCATE (ZDBT,ZLEVEL,ICLOUDF,INDEX,IDCHAN)
      CYCLE BAND_LOOP
    ENDIF
  ENDDO
!----------------------------------------------------------------------------
  IST=0
  ICOUNT=IBANDCT(JBAND)

!1. Sort according to level assignment
  CALL KEYSORT(IST,ZLEVEL,ICOUNT,INDEX=INDEX,INIT=.TRUE.)

!1.1 Find ICHAN_LOW - lowest channel considered based on level assignment
  J=1
  DO WHILE (J < IBANDCT(JBAND) .AND. ZLEVEL(INDEX(J)) < REAL(KMAXLEV))
    J=J+1
  ENDDO

  IF (J==IBANDCT(JBAND)) THEN
    ICHAN_LOW=IBANDCT(JBAND)-1  !fix later  and link to filter padding
  ELSE
    ICHAN_LOW=J
  ENDIF

!1.1a Find ICHAN_HIGH - first high channel considered cloud free a priori  
  J=1
  DO WHILE (J < IBANDCT(JBAND) .AND. ZLEVEL(INDEX(J)) < REAL(KMINLEV))
    J=J+1
  ENDDO
  ICHAN_HIGH=J

!2. Call cloud detector

  IF (K_IMETHOD == 1) THEN
    ICLOUDF(:)=K_PALLCLOUDF(IDCHAN(:))
!! Cross-band cloud detection
!    IF (JBAND/=3) THEN
      CALL CF_DIGITAL(IBANDCT(JBAND),ZDBT,INDEX,ICHAN_HIGH,ICHAN_LOW,ZTHRESH_DT,&
      & ZTHRESH_GRAD,IWINDOW(JBAND),ICLOUDF)  
!      ! Lowest clear level from 15um band
!      IF (JBAND==1) ZCLDLEVEL=MAX(MIN(MAXVAL(ZLEVEL,MASK=(ICLOUDF==0)),KMAXLEV),KMINLEV) 
!    ELSE
!      WHERE (ZLEVEL<=ZCLDLEVEL) ICLOUDF=0
!    ENDIF    
    K_PALLCLOUDF(IDCHAN(:))=ICLOUDF(:) 
  ELSE
! CALL CF_CHISQR()
    WRITE(6,*) 'Chi-squared not yet implemented..'
  ENDIF
  
! Deallocate arrays
  DEALLOCATE (ZDBT,ZLEVEL,ICLOUDF,INDEX,IDCHAN)
 
ENDDO BAND_LOOP                      ! Loop over band

10 FORMAT(1X,10F8.3)
11 FORMAT(1X,10I8)
IF (LHOOK) CALL DR_HOOK('CLOUD_DETECT',1,ZHOOK_HANDLE)
END SUBROUTINE CLOUD_DETECT
