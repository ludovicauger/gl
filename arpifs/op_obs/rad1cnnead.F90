SUBROUTINE RAD1CNNEAD(KLEN,KMXCOUNT,PVPOBS,PRADM,PPS,PTS,PEM,PTQOPP)

! Purpose :
! -------
! Adjoint of Interface for neural network bias correction for AIRS

! Interface :
! ---------
! KLEN     : Number of points in observation set
! KMXCOUNT : Number of observations for each point (=nb of channels)
! PVPOBS   : Channel numbers
! PRADM    : Perturbation of Guess Brightness Temperatures 
! PPS      : Perturbation of Surface Pressure                              
! PTS      : Perturbation of Skin Temperature
! PEM      : Perturbation of Surface Emissivities (for each channel)
! PTQOPP   : Perturbation of Temperature/Humidity profiles (43 RTTOV levels)

! Externals :
! ---------

! Method :
! ------
! The Jacobian has been calculated and stored in module YOMNNE during the call to RAD1CNNE

! Reference :
! ---------

! Author :
! ------
! 17-March-2004  Thomas Auligne         *METEO-FRANCE*

! Modifications :
! -------------

! -----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO  , ONLY : NLSAT    ,NMXTCHU
USE YOMLUN   , ONLY : NULOUT 
USE YOMNNE   , ONLY : NNJAC, TRAINOUT

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVPOBS(KLEN,KMXCOUNT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRADM(KLEN,KMXCOUNT)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPS(KLEN)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS(KLEN)
REAL(KIND=JPRB)                  :: PEM(KLEN,KMXCOUNT) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTQOPP(KLEN,NLSAT,3)

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM)               :: ICHINDEX
INTEGER(KIND=JPIM)               :: ICHAN(NMXTCHU)
INTEGER(KIND=JPIM)               :: J
LOGICAL, ALLOCATABLE             :: LL_MASK1D(:)
REAL(KIND=JPRB)                  :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RAD1CNNEAD',0,ZHOOK_HANDLE)
! -----------------------------------------------------------------------------

ICHAN=(/   1,   6,   7,  10,  11,  15,  16,  17,  20,  21,  22,  24,  27,  28,  30,  36,  39,  40,  42,  51,&
 & 52,  54,  55,  56,  59,  62,  63,  68,  69,  71,  72,  73,  74,  75,  76,  77,  78,  79,  80,  82,&
 & 83,  84,  86,  92,  93,  98,  99, 101, 104, 105, 108, 110, 111, 113, 116, 117, 123, 124, 128, 129,&
 & 138, 139, 144, 145, 150, 151, 156, 157, 159, 162, 165, 168, 169, 170, 172, 173, 174, 175, 177, 179,&
 & 180, 182, 185, 186, 190, 192, 193, 198, 201, 204, 207, 210, 213, 215, 216, 218, 221, 224, 226, 227,&
 & 232, 239, 248, 250, 251, 252, 253, 256, 257, 261, 262, 267, 272, 295, 299, 300, 305, 308, 309, 310,&
 & 318, 321, 325, 333, 338, 355, 362, 375, 453, 475, 484, 497, 528, 587, 672, 787, 791, 843, 870, 914,&
 &  950,1003,1012,1019,1024,1030,1038,1048,1069,1079,1082,1083,1088,1090,1092,1095,1104,1111,1115,1116,&
 & 1119,1120,1123,1130,1138,1142,1178,1199,1206,1221,1237,1252,1260,1263,1266,1278,1285,1290,1301,1304,&
 & 1329,1371,1382,1400,1401,1402,1403,1415,1424,1449,1455,1466,1471,1477,1479,1488,1500,1519,1520,1538,&
 & 1545,1565,1574,1583,1593,1614,1627,1636,1644,1652,1669,1674,1681,1694,1708,1717,1723,1740,1748,1751,&
 & 1756,1763,1766,1771,1777,1780,1783,1794,1800,1803,1806,1812,1826,1843,1852,1865,1866,1867,1868,1869,&
 & 1872,1873,1875,1876,1877,1881,1882,1883,1884,1897,1901,1911,1917,1918,1921,1923,1924,1928,1937,1938,&
 & 1939,1941,1946,1947,1948,1958,1971,1973,1988,1995,2084,2085,2097,2098,2099,2100,2101,2103,2104,2106,&
 & 2107,2108,2109,2110,2111,2112,2113,2114,2115,2116,2117,2118,2119,2120,2121,2122,2123,2128,2134,2141,&
 & 2145,2149,2153,2164,2189,2197,2209,2226,2234,2280,2318,2321,2325,2328,2333,2339,2348,2353,2355,2357,&
 & 2363,2370,2371,2377 /)  

WRITE(NULOUT,*)'----> RAD1CNNEAD'
ALLOCATE(LL_MASK1D(KLEN))
ALLOCATE(TRAINOUT(KLEN))

DO ICHINDEX=1,NMXTCHU                                          !! Loop over AIRS channels
  LL_MASK1D = ANY(PVPOBS(:,:) == ICHAN(ICHINDEX), dim=2)

    DO J=1,KMXCOUNT
      TRAINOUT(:)=-PRADM(:,J)
    ENDDO
    WHERE (LL_MASK1D) PPS(:)=NNJAC(1:KLEN,ICHINDEX,2)*TRAINOUT
    WHERE (LL_MASK1D) PTS(:)=NNJAC(1:KLEN,ICHINDEX,3)*TRAINOUT
    DO J=1,NLSAT
      WHERE (LL_MASK1D) PTQOPP(:,2+J,1)=NNJAC(1:KLEN,ICHINDEX,2+J)*TRAINOUT 
      WHERE (LL_MASK1D) PTQOPP(:,2+J,2)=NNJAC(1:KLEN,ICHINDEX,2+NLSAT+J)*TRAINOUT
    ENDDO
ENDDO
DEALLOCATE(TRAINOUT,LL_MASK1D)

! -----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RAD1CNNEAD',1,ZHOOK_HANDLE)
END SUBROUTINE RAD1CNNEAD
