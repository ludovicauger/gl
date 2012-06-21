SUBROUTINE BLACKSAT(KSET)

!-------------------------------------------------------------------
!     Interface CNRM pour effectuer le "blacklisting" 
!          des tovs et ers

!          PUECH Dominique   GMAP     15/OCT/1998

!     ***CALL BLACKSAT(KSET)
!        KSET = numero du jeu d'observation
!        appel dans decis.F

!     appel externe :

! Modifications
!     26/03/1999   preparation sat 205   D.Puech
!     06/07/1999   modif nom blakctovs -> blacksat
!                  traitement ers
!     03/04/2000   -hirs6 sur glace + adaptation F.R.
!     07/08/2001   traitement rad1C
!     26/06/2003   traitement HIRS et optimisation AMSUA D.Lacroix 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
USE YOMVNMB  , ONLY : NVNUMB
USE YOMLUN   , ONLY : NULOUT
USE YOMOBSET , ONLY : MLNSET  
USE YOMCOCTP , ONLY :    NGTHR1   ,NGTHR2    ,NGTHRB    
USE YOMANCS  , ONLY : RDEGREES
USE YOMTVRAD , ONLY : MXSENSOR, MSENSOR_HIRS, MSENSOR_AMSUA, &
 & MSENSOR_AIRS  

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
INTEGER(KIND=JPIM),PARAMETER :: JPTCHAN=2425 !47(ATOVS) + 2378(AIRS)
#include "fcobs.h"
#include "qabitu.h"

INTEGER(KIND=JPIM) :: JOBS, IOBTYP, ICMDPT
INTEGER(KIND=JPIM) :: ICMLSQ, JNLV, ICMVNM
INTEGER(KIND=JPIM) :: ICMPPP, ISCPOS
INTEGER(KIND=JPIM) :: ICDT, IWINDOW_CH(0:MXSENSOR), ISSIOB, ICHOFF
INTEGER(KIND=JPIM) :: ICLWP_CH1(0:MXSENSOR), ICLWP_CH2(0:MXSENSOR)
INTEGER(KIND=JPIM) :: ICLD_CH11, ICLD_CH12
REAL(KIND=JPRB) :: ZWCD(0:MXSENSOR)
REAL(KIND=JPRB) :: ZMODOR, ZCMLAT, ZTS, ZCMLSQ, ZAZIM
REAL(KIND=JPRB) :: ZCLWP, ZCLWP_CH1, ZCLWP_CH2, Z_D0, Z_D1, Z_D2
REAL(KIND=JPRB) :: ZCLD_CH11, ZCLD_CH12
REAL(KIND=JPRB) :: Z_PRED_SST,ZVR_CH791,ZVR_CH914,ZVR_CH1285,ZVR_CH1301
REAL(KIND=JPRB) :: ZTB(JPTCHAN), ZDP(JPTCHAN), ZVR(JPTCHAN)

! initialisations pour tovs
INTEGER(KIND=JPIM) :: IBL_PARTOUT(JPTCHAN)
INTEGER(KIND=JPIM) :: IBL_TERRE(JPTCHAN)
INTEGER(KIND=JPIM) :: IBL_MODORO(JPTCHAN)
INTEGER(KIND=JPIM) :: IBL_MER(JPTCHAN)
INTEGER(KIND=JPIM) :: IBL_NUAGEUX(JPTCHAN)
INTEGER(KIND=JPIM) :: IBL_LAT(JPTCHAN)
INTEGER(KIND=JPIM) :: IBL_SEAICE(JPTCHAN)
INTEGER(KIND=JPIM) :: IBL_SET(JPTCHAN)
INTEGER(KIND=JPIM) :: INDEX(281)
LOGICAL :: LL_LFLAG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

! initialisation par canal 0=ok  1=bl
IF (LHOOK) CALL DR_HOOK('BLACKSAT',0,ZHOOK_HANDLE)
IBL_TERRE(:)=1
IBL_MODORO(:)=1
IBL_MER(:)=1
IBL_NUAGEUX(:)=1
IBL_LAT(:)=1
IBL_SEAICE(:)=1
LL_LFLAG=.TRUE.

! num canaux        1  2  3  4  5  6  7  8  9 10 11 12 13 14
! hirs             15 16 17 18 19 20 21 22 23 24 25 26 27
IBL_PARTOUT(1:27)=(/1, 1, 1, 0, 0, 0, 0, 1, 1, 1, 0, 0, 1, 0,&
 & 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 /)  
!IBL_PARTOUT(1:27)=(/1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1,&
!     &              1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 /)
IBL_TERRE(1:27)=(/  0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1,&
 & 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 /)  
IBL_MODORO(1:27)=(/ 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1,&
 & 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 /)  
!IBL_TERRE(1:27)=(/  1, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1 /)
!IBL_MODORO(1:27)=(/ 1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1 /)
!IBL_MER(1:27)=(/    1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0,&
!              &     0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1 /)
!IBL_NUAGEUX(1:27)=(/1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1 /)
!IBL_LAT(1:27)=(/    1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1 /)
!IBL_SEAICE(1:27)=(/ 1, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
!              &     1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1 /)
 
! num canaux             28 29 30 31 32 33 34 35 36 37 38 39 40 41 42
! amsua                   1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 
IBL_TERRE(28:42)     =(/  1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1 /)
IBL_MODORO(28:42)    =(/  1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1 /)
IBL_MER(28:42)       =(/  1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1 /)
IBL_SEAICE(28:42)    =(/  1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1 /)
IBL_NUAGEUX(28:42)   =(/  1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 1, 1 /)
IBL_LAT(28:42)       =(/  1, 1, 1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 1 /)

!281 canaux1    2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17   18   19   20
! AIRS
INDEX=(/   1,   6,   7,  10,  11,  15,  16,  17,  20,  21,  22,  24,  27,  28,  30,  36,  39,  40,  42,  51,&
 & 52,  54,  55,  56,  59,  62,  63,  68,  69,  71,  72,  73,  74,  75,  76,  77,  78,  79,  80,  82,&
 & 83,  84,  86,  92,  93,  98,  99, 101, 104, 105, 108, 110, 111, 113, 116, 117, 123, 124, 128, 129,&
 & 138, 139, 144, 145, 150, 151, 156, 157, 159, 162, 165, 168, 169, 170, 172, 173, 174, 175, 177, 179,&
 & 180, 182, 185, 186, 190, 192, 198, 201, 204, 207, 210, 215, 216, 221, 226, 227, 232, 252, 253, 256,&
 & 257, 261, 262, 267, 272, 295, 299, 300, 305, 310, 321, 325, 333, 338, 355, 362, 375, 453, 475, 484,&
 & 497, 528, 587, 672, 787, 791, 843, 870, 914, 950,1003,1012,1019,1024,1030,1038,1048,1069,1079,1082,&
 & 1083,1088,1090,1092,1095,1104,1111,1115,1116,1119,1120,1123,1130,1138,1142,1178,1199,1206,1221,1237,&
 & 1252,1260,1263,1266,1285,1301,1304,1329,1371,1382,1415,1424,1449,1455,1466,1477,1500,1519,1538,1545,&
 & 1565,1574,1583,1593,1614,1627,1636,1644,1652,1669,1674,1681,1694,1708,1717,1723,1740,1748,1751,1756,&
 & 1753,1766,1771,1777,1780,1783,1794,1800,1803,1806,1812,1826,1843,1852,1865,1866,1868,1869,1872,1873,&
 & 1876,1881,1882,1883,1911,1917,1918,1924,1928,1937,1941,2099,2100,2101,2103,2104,2106,2107,2108,2109,&
 & 2110,2111,2112,2113,2114,2115,2116,2117,2118,2119,2120,2121,2122,2123,2128,2134,2141,2145,2149,2153,&
 & 2164,2189,2197,2209,2226,2234,2280,2318,2321,2325,2328,2333,2339,2348,2353,2355,2357,2363,2370,2371,&
 & 2377 /)  
INDEX(:)=INDEX(:)+47
IBL_TERRE(INDEX)=0
IBL_MODORO(48:371)=IBL_TERRE(48:371)
IBL_MER(48:371)=IBL_TERRE(48:371)
IBL_SEAICE(48:371)=IBL_TERRE(48:371)
IBL_NUAGEUX(48:371)=IBL_TERRE(48:371)
IBL_LAT(48:371)=IBL_TERRE(48:371)

!*
!     ------------------------------------------------------------------

IF(KSET == 1)WRITE(NULOUT,'('' *** BLACKLISTING DES TOVS et ERS '')')

IWINDOW_CH(:) = 0
IWINDOW_CH(MSENSOR_HIRS) = 8
IWINDOW_CH(MSENSOR_AMSUA)= 4
IWINDOW_CH(MSENSOR_AIRS) = 787
ICLWP_CH1(:) = 0
ICLWP_CH2(:) = 0
ICLWP_CH1(MSENSOR_AMSUA) = 1
ICLWP_CH2(MSENSOR_AMSUA) = 2
ICLD_CH11                = 11
ICLD_CH12                = 12

!     ------------------------------------------------------------------

! boucle sur le nombre d'enregistrements
! ============================================

REPORT_LOOP: DO JOBS = 1,MLNSET(KSET)

  IOBTYP = MOBHDR(JOBS,MDBOTP)
  ICDT = KBITLU(MOBHDR(JOBS,MDBOCH),1,10)

! traitement des tovs
!------------------------
  IF ( ICDT == NGTHR1 .OR. ICDT == NGTHR2 ) THEN  ! traitement TOVS

    IBL_TERRE(1:27)=(/  0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1,&
     & 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1 /)  
    IBL_MODORO(1:27)=(/ 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
     & 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1 /)  
    IBL_MER(1:27)=(/    0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0,&
     & 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1 /)  
    IBL_NUAGEUX(1:27)=(/0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
     & 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1 /)  
    IBL_LAT(1:27)=(/    0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
     & 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1 /)  
    IBL_SEAICE(1:27)=(/ 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
     & 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1 /)  

    IBL_TERRE(28:42)=(/  1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1 /)
    IBL_MODORO(28:42)=(/ 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1 /)
    IBL_MER(28:42)=  (/  1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1 /)
    IBL_NUAGEUX(28:42)=(/1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1 /)
    IBL_LAT(28:42)=(/    1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 1 /)
    IBL_SEAICE(28:42)=(/ 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1 /)

    IBL_SET = 0
    ZMODOR = ROBHDR(JOBS,MDBMOR) ! orography modele
    ZCMLAT = ROBHDR(JOBS,MDBLAT)*RDEGREES ! latitude obs
    ICMDPT = SATHDR(JOBS,MDBDPT) ! couverture nuageuse
    ICMLSQ = SATHDR(JOBS,MDBLSQ) ! indicateur de position
    ZTS    = SATHDR(JOBS,MDB1DBST)
    SELECT CASE (ICMLSQ) ! test position
    CASE(0)
      IBL_SET = IBL_SET + IBL_TERRE
      IF(ZMODOR > 1500) IBL_SET = IBL_SET + IBL_MODORO
    CASE(1)
      IBL_SET = IBL_SET + IBL_MER
      IF(ZTS < 271.45_JPRB)  IBL_SET  = IBL_SET + IBL_SEAICE
    END SELECT
    IF(ICMDPT == 8) THEN
      IBL_SET = IBL_SET + IBL_NUAGEUX
      IF( ABS(ZCMLAT) < 30._JPRB ) IBL_SET = IBL_SET + IBL_LAT
    ENDIF
! boucle sur le nombre d'obs

    DATUM_LOOP: DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
      ICMVNM = MOBODY(JNLV,MDBVNM)

      IF(ICMVNM == NVNUMB(6)) THEN  ! traitement pwc
        MOBODY(JNLV,MDBDSTA)=ICHSTAT_BLACKLST(MOBODY(JNLV,MDBDSTA))
        CYCLE DATUM_LOOP
      ENDIF

      IF(ICMVNM /= NVNUMB(50)) CYCLE DATUM_LOOP  ! TOVS uniquement
      ICMPPP = ROBODY(JNLV,MDBPPP)
! changement eventuel du status de la donnee
      IF( IBL_SET(ICMPPP) > 0 )&
       & MOBODY(JNLV,MDBDSTA)=ICHSTAT_BLACKLST(MOBODY(JNLV,MDBDSTA))  
    ENDDO DATUM_LOOP

  ELSEIF ( ICDT == NGTHRB ) THEN

    IBL_SET = 0
    ZMODOR = ROBHDR(JOBS,MDB1BCP2A) ! orography modele
    ZCMLAT = ROBHDR(JOBS,MDBLAT)*RDEGREES ! latitude obs
    ZCMLSQ = ROBHDR(JOBS,MDB1BCP1A) ! model land-sea mask : 0=sea
    IF (ZCMLSQ < 0.1) THEN
      ICMLSQ = 0                 ! mer
    ELSE
      ICMLSQ = 1                 ! terre
    ENDIF
    ZTS    = ROBHDR(JOBS,MDB1BCP3A)
    ZAZIM  = SATHDR(JOBS,MDBSABA) ! azimuth
    ISCPOS = SATHDR(JOBS,MDBFOVA) ! position de scan
    ISSIOB = MOBHDR(JOBS,MDBSSIA)

    ZWCD = 1000000.0_JPRB
    IF(ISSIOB /= 0.AND.ISSIOB /= 3.AND.ISSIOB /= 11) WRITE(0,*) 'PB in ISSIOB',ISSIOB
    IF (ISSIOB == 0) THEN
      IF(ISCPOS < 1.OR.ISCPOS > 56) WRITE(0,*) 'PB in MDBFOVA '
    ELSEIF (ISSIOB == 3) THEN
      IF(ISCPOS < 1.OR.ISCPOS > 30) WRITE(0,*) 'PB in MDBFOVA '
    ELSEIF (ISSIOB == 11) THEN
      IF(ISCPOS < 1.OR.ISCPOS > 90) WRITE(0,*) 'PB in MDBFOVA ',ISCPOS
    ENDIF
! boucle sur le nombre d'obs (canaux) pour initialisation 

    DATUM_INIT_CHECK: DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
      ICMPPP = ROBODY(JNLV,MDBPPP)

      IF(ICMPPP == IWINDOW_CH(ISSIOB)) ZWCD(ISSIOB) = ROBODY(JNLV,MDBOMF)
      IF(ICMPPP == ICLWP_CH1(ISSIOB))  ZCLWP_CH1 = ROBODY(JNLV,MDBVAR)
      IF(ICMPPP == ICLWP_CH2(ISSIOB))  ZCLWP_CH2 = ROBODY(JNLV,MDBVAR)
      IF(ICMPPP == ICLD_CH11)          ZCLD_CH11 = ROBODY(JNLV,MDBOMF)
      IF(ICMPPP == ICLD_CH12)          ZCLD_CH12 = ROBODY(JNLV,MDBOMF)

!  Evaluate Obs-guess departure for HIRS channel 8
      IF (ISSIOB == MSENSOR_HIRS ) THEN
        IF (ICMPPP == IWINDOW_CH(ISSIOB)) ZWCD(ISSIOB)= ROBODY(JNLV,MDBOMF)
      ENDIF

!  Evaluate predicted SST for AIRS from channels 791, 914, 1285 & 1301
      IF (ISSIOB == MSENSOR_AIRS ) THEN
        IF (ICMPPP == 791) THEN
          ZVR_CH791= ROBODY(JNLV,MDBOMF)
        ELSEIF (ICMPPP == 914) THEN
          ZVR_CH914= ROBODY(JNLV,MDBOMF)
        ELSEIF (ICMPPP == 1285) THEN
          ZVR_CH1285= ROBODY(JNLV,MDBOMF)
        ELSEIF (ICMPPP == 1301) THEN
          ZVR_CH1301= ROBODY(JNLV,MDBOMF)
        ENDIF
        Z_PRED_SST=8.28206-0.97957*ZVR_CH791+0.60529*ZVR_CH914 &
         & +1.7444*ZVR_CH1285-0.40379*ZVR_CH1301  
      ENDIF
      ZTB(ICMPPP)=ROBODY(JNLV,MDBVAR)-ROBODY(JNLV,MDBOMF)
      ZVR(ICMPPP)=ROBODY(JNLV,MDBVAR)
      ZDP(ICMPPP)=ROBODY(JNLV,MDBOMF)
    ENDDO DATUM_INIT_CHECK

    IF (LL_LFLAG) THEN

!   Tests on HIRS channels
!   3 Pixels on each scan edge are eliminated
      IF (ISSIOB == MSENSOR_HIRS ) THEN
        IBL_SET(1:27)=IBL_PARTOUT(1:27)
        IF ((ISCPOS <= 3) .OR. (ISCPOS >= 54)) THEN
          IBL_SET(1:27)=1
        ELSE
          IF (ICMLSQ == 1) THEN
            IBL_SET(1:19) = IBL_SET(1:19) + IBL_TERRE(1:19)
            IF(ZMODOR > 1500) IBL_SET(1:19) = &
             & IBL_SET(1:19) + IBL_MODORO(1:19)  
          ENDIF

        ! Rejection of all channels over seaice
          IF ((ZTS < 271.45_JPRB) .AND. (ICMLSQ == 0)) THEN
            IBL_SET( 1:19)=IBL_SET( 1:19)+1
          ENDIF 

!       ! Blacklist at high latitudes
!       IF ( (ZCMLAT >= 70.) .OR. (ZCMLAT <= -70.) ) THEN
!         IBL_SET( 1:19)=IBL_SET( 1:19)+1
!       ENDIF

        ! Tests de contamination nuageuse

          IF (ZCLD_CH11 < -3.0) IBL_SET(11) = 1
          IF (ZCLD_CH12 < -3.0) IBL_SET(12) = 1

          IF ((ZWCD(ISSIOB) < -1.0) .OR. (ZWCD(ISSIOB) > 2.0)) IBL_SET(7) = 1
          IF (ABS(ZWCD(ISSIOB)) > 4.0) IBL_SET(11) = 1
          IF (ABS(ZWCD(ISSIOB)) > 10.0) IBL_SET(12) = 1

        ! Area : 90S-60S
          IF ( (ZCMLAT >= -90.) .AND. (ZCMLAT <= -60.) ) THEN
            IF (ABS(ZWCD(ISSIOB)) > 12.0) IBL_SET(4) = 1
            IF (ABS(ZWCD(ISSIOB)) > 6.0) IBL_SET(5) = 1
            IF (ABS(ZWCD(ISSIOB)) > 4.0) IBL_SET(6) = 1
            IF (ABS(ZWCD(ISSIOB)) > 3.0) IBL_SET(14) = 1
            IF (ABS(ZWCD(ISSIOB)) > 4.0) IBL_SET(15) = 1
          ENDIF
        ! Area : 60S-30S
          IF ( (ZCMLAT > -60.) .AND. (ZCMLAT <= -30.) ) THEN
            IF (ABS(ZWCD(ISSIOB)) > 10.0) IBL_SET(4) = 1
            IF (ABS(ZWCD(ISSIOB)) > 4.0) IBL_SET(5) = 1
            IF (ABS(ZWCD(ISSIOB)) > 3.0) IBL_SET(6) = 1
            IF ((ZWCD(ISSIOB) < -2.5) .OR. (ZWCD(ISSIOB) > 3.0)) IBL_SET(14) = 1
            IF (ABS(ZWCD(ISSIOB)) > 3.0) IBL_SET(15) = 1
          ENDIF
        ! Area : 30S-30N
          IF ( (ZCMLAT > -30.) .AND. (ZCMLAT <= 30.) ) THEN
            IF (ABS(ZWCD(ISSIOB)) > 5.0) IBL_SET(4) = 1
            IF ((ZWCD(ISSIOB) < -2.0) .OR. (ZWCD(ISSIOB) > 3.0)) IBL_SET(5) = 1
            IF ((ZWCD(ISSIOB) < -1.5) .OR. (ZWCD(ISSIOB) > 3.0)) IBL_SET(6) = 1
            IF ((ZWCD(ISSIOB) < -1.6) .OR. (ZWCD(ISSIOB) > 3.0)) IBL_SET(14) = 1
            IF ((ZWCD(ISSIOB) < -2.0) .OR. (ZWCD(ISSIOB) > 3.0)) IBL_SET(15) = 1
          ENDIF
        ! Area : 30N-60N
          IF ( (ZCMLAT > 30.) .AND. (ZCMLAT <= 60.) ) THEN
            IF (ABS(ZWCD(ISSIOB)) > 8.0) IBL_SET(4) = 1
            IF (ABS(ZWCD(ISSIOB)) > 4.0) IBL_SET(5) = 1
            IF (ABS(ZWCD(ISSIOB)) > 3.0) IBL_SET(6) = 1
            IF ((ZWCD(ISSIOB) < -2.0) .OR. (ZWCD(ISSIOB) > 3.0)) IBL_SET(14) = 1
            IF (ABS(ZWCD(ISSIOB)) > 3.0) IBL_SET(15) = 1
          ENDIF
        ! Area : 60N-90N
          IF ( (ZCMLAT >= 60.) .AND. (ZCMLAT <= 90.) ) THEN
            IF (ABS(ZWCD(ISSIOB)) > 8.0) IBL_SET(4) = 1
            IF (ABS(ZWCD(ISSIOB)) > 4.0) IBL_SET(5) = 1
            IF (ABS(ZWCD(ISSIOB)) > 3.0) IBL_SET(6) = 1
            IF ((ZWCD(ISSIOB) < -2.5) .OR. (ZWCD(ISSIOB) > 3.0)) IBL_SET(14) = 1
            IF (ABS(ZWCD(ISSIOB)) > 3.0) IBL_SET(15) = 1
          ENDIF
        ENDIF

!   Tests on AMSUA channels
!   3 Pixels on each scan edge are eliminated

      ELSEIF (ISSIOB == MSENSOR_AMSUA ) THEN
        IF ((ISCPOS <= 3) .OR. (ISCPOS >= 28)) THEN
          IBL_SET(28:42)=1
        ELSE
          IF (ICMLSQ == 1) THEN
            IBL_SET(28:42)=IBL_SET(28:42)+IBL_TERRE(28:42)
            IF (ZMODOR >  500) IBL_SET(32)=IBL_SET(32)+IBL_MODORO(32)
            IF (ZMODOR > 1500) IBL_SET(33)=IBL_SET(33)+IBL_MODORO(33)
          ENDIF

          IF (ICMLSQ == 0) THEN
            IBL_SET(28:42)=IBL_SET(28:42)+IBL_MER(28:42)
            IF (ZTS < 271.45_JPRB) IBL_SET(28:42)=&
             & IBL_SET(28:42)+IBL_SEAICE(28:42)  
          ENDIF

          ZCLWP = 0
          IF (             (ICMLSQ == 0) .AND. (ZTS >= 271.45_JPRB) .AND. &
             & (ZCLWP_CH1 < 285._JPRB) .AND. (ZCLWP_CH2 < 285._JPRB) ) THEN  
          ! Calcul du CLWP
            Z_D0 = 8.240 - (2.622 - 1.846*COS(ZAZIM))*COS(ZAZIM)
            Z_D1 = 0.754
            Z_D2 = -2.265
            ZCLWP = COS(ZAZIM)*(Z_D0 + Z_D1*LOG(285.0-ZCLWP_CH1) + Z_D2*LOG(285.0-ZCLWP_CH2))
          ENDIF

          IF ( (ICMLSQ == 0) .AND. ((ABS(ZWCD(ISSIOB)) > 0.7) .OR. (ZCLWP > 0.1_JPRB)) ) THEN
            IBL_SET(28:42)=IBL_SET(28:42)+IBL_NUAGEUX(28:42)
            IF (ABS(ZCMLAT) <= 30.) THEN
              IBL_SET(28:42)=IBL_SET(28:42)+IBL_LAT(28:42)
            ENDIF
          ENDIF

          IF ( (ICMLSQ == 1) .AND. (ABS(ZWCD(ISSIOB)) > 0.7))  THEN
            IBL_SET(28:42)=IBL_SET(28:42)+IBL_NUAGEUX(28:42)
            IF (ABS(ZCMLAT) <= 30.) THEN
              IBL_SET(28:42)=IBL_SET(28:42)+IBL_LAT(28:42)
            ENDIF
          ENDIF

        ENDIF

!   Tests on AIRS channels

      ELSEIF (ISSIOB == MSENSOR_AIRS ) THEN
        IF (ICMLSQ == 1) THEN
          IBL_SET(48:371) = IBL_SET(48:371) + IBL_TERRE(48:371)
          IF(ZMODOR > 1500) IBL_SET(48:371) = &
           & IBL_SET(48:371) + IBL_MODORO(48:371)  
        ENDIF
        IF (ICMLSQ == 0 ) THEN
          IBL_SET(48:371) = IBL_SET(48:371) + IBL_MER(48:371)
          IF(ZTS < 271.45_JPRB) IBL_SET(48:371) = &
           & IBL_SET(48:371) + IBL_SEAICE(48:371)  
        ENDIF
        IF (((ZTS-Z_PRED_SST)>1.8_JPRB).OR.((ZTS-Z_PRED_SST)<-0.2_JPRB)) THEN
          IBL_SET(48:371) = IBL_SET(48:371) + IBL_NUAGEUX(48:371)
          IF( ABS(ZCMLAT) < 30._JPRB ) IBL_SET(48:371) = &
           & IBL_SET(48:371) + IBL_LAT(48:371)  
        ENDIF
      ENDIF
    ENDIF

! boucle sur le nombre d'obs

    DATUM_LOOP2: DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
      ICMVNM = MOBODY(JNLV,MDBVNM)

      IF(ICMVNM == NVNUMB(6)) THEN  ! traitement pwc
        MOBODY(JNLV,MDBDSTA)=ICHSTAT_BLACKLST(MOBODY(JNLV,MDBDSTA))
        CYCLE DATUM_LOOP2
      ENDIF

      IF (ISSIOB == 0 ) THEN
        ICHOFF=0
      ELSEIF (ISSIOB == 1 ) THEN
        ICHOFF=20
      ELSEIF (ISSIOB == 2 ) THEN
        ICHOFF=24
      ELSEIF (ISSIOB == 3 ) THEN
        ICHOFF=27
      ELSEIF (ISSIOB == 11) THEN
        ICHOFF=47
      ENDIF

      IF(ICMVNM /= NVNUMB(50)) CYCLE DATUM_LOOP2  ! TOVS uniquement
      ICMPPP = ROBODY(JNLV,MDBPPP)

!   CHECK BACKGROUND AND MEASURED TB

      IF  ((ZTB(ICMPPP) < 150_JPRB) .OR. &
         & (ZTB(ICMPPP) > 350_JPRB)) THEN  
        WRITE(NULOUT, *) 'BACKGROUND TB PROBLEM :',ZTB(ICMPPP)
        IBL_SET(ICMPPP+ICHOFF)=1 ! channel  eliminated
      ELSEIF ((ZVR(ICMPPP) < 150_JPRB) .OR. &
         & (ZVR(ICMPPP) > 350_JPRB)) THEN  
        WRITE(NULOUT, *) 'MEASUREMENT  PROBLEM :',ZVR(ICMPPP)
        IBL_SET(ICMPPP+ICHOFF)=1 ! channel  eliminated
      ELSEIF (ABS(ZDP(ICMPPP)) > 20_JPRB) THEN
        WRITE(NULOUT, *) 'DEPARTURE PROBLEM :',ZDP(ICMPPP)
        IBL_SET(ICMPPP+ICHOFF)=1 ! channel  eliminated
      ENDIF

! changement eventuel du status de la donnee
      IF( IBL_SET(ICMPPP+ICHOFF) > 0 )&
       & MOBODY(JNLV,MDBDSTA)=ICHSTAT_BLACKLST(MOBODY(JNLV,MDBDSTA))  
    ENDDO DATUM_LOOP2

! traitement ers
!--------------------
!x  ELSE IF ( IOBTYP == NSCATT ) THEN   ! traitement ERS
!x    IF(ECLSMA(IABNOB) > 0.1)&
!x     &CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,'BLACKLST')
  ENDIF
ENDDO REPORT_LOOP

IF (LHOOK) CALL DR_HOOK('BLACKSAT',1,ZHOOK_HANDLE)
END SUBROUTINE BLACKSAT
