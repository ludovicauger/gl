SUBROUTINE RADTR(PZENANG,KSAT,KSENSOR,KMXCH,KNCH,PRCH,KDPROF,KPROF,&
 & PTQOSAT,YDGEMSPROF,PPSSAT,PTSSAT,PLSSAT,PT2SAT,PH2SAT,&
 & PUSSAT,PVSSAT,PEMIS,PRADM,PTAU)  

!**** *RADTR* - INTERFACE TO TOVS RAD. TRANSFER CODE

!     AUTHOR: TONY McNALLY     DATE  : 90-11-05

!     PURPOSE.
!     -------
!     SET UP REASONABLE CHUNKS OF WORK FOR THE TOVS RADIANCE
!     CALCULATION.

!**   INTERFACE.
!**   ---------
!**   *CALL* * RADTR( )*  (FROM TOVCLR)
!     WHERE PZENANG: Satellite zenith Angle
!           KSAT   : NOAA-sateliite id
!           KSENSOR: Sensor id
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTQOSAT: Model values at TOVS locations, T/Q/O3
!           PLSSAT : MODEL SURFACE TYPE
!           PEMIS  : Surface emissivity for each channel
!           PRADM  : Radiances    (output)
!           PTAU   : Transmittances (output)

!**   EXTERNALS
!     ---------
!        RTTOV   - RT-CODE

!     MODIFICATIONS
!     -------------
!     Erik Andersson 920304 : DOCTORize and multi-task.
!     Erik Andersson 920818 : New version of RT-code
!     Erik Andersson 921216 : Remove regression extrapolation
!     Erik Andersson 970220 : F90, simplify code.
!     Roger Saunders 970811 : Made surface emissivity, cloud and ozone
!                               variables
!     Erik Andersson 971117 : Add ozone profile input
!     Rose Munro     980108 : Add satellite view angle input
!     Rose Munro     980624 : Alter tests on max/min regr. prof. for new RT
!     Roger Saunders 980815 : Modified for RTTOV5 new interface
!     Niels Bormann  010921 : Output transmittances for AMV/SATOB obs oper.,
!                             correct dimensions of ztau,zradov for new RTTOV 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 cleaning AL29
!        V.Guidard     23-Feb-2007 Add arg KSENSOR (after A.Collard)
!        V.Guidard     26-Feb-2008 Remove useless print
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMVAR   ,ONLY : LCO2
USE YOMDIMO  , ONLY :     NLSAT    ,NMXTCHU  ,&
 & NPNAV    ,NPTNAV    ,NPNSAV   ,NPNSSV   ,NPNCV   
USE YOMTVRAD , ONLY : TMINRT   ,TMAXRT   ,QMINRT   ,QMAXRT   ,&
 & O3MINRT  ,O3MAXRT  ,CO2MINRT  ,CO2MAXRT  ,NJPPF    ,NJPNSAT  ,RADPRE    ,& 
 & N2OMINRT  ,N2OMAXRT  ,CH4MINRT  ,CH4MAXRT, &
 & MSENSOR_AIRS, MSENSOR_IASI, AIRSCHAN_BACK, IASICHAN_BACK
USE YOMLUN   , ONLY : NULERR
USE YOMANCS  , ONLY : RMDI, NMDI
USE YOM_YGFL , ONLY : NGHG
USE GEMS_PROFILES

IMPLICIT NONE

!*    0.1  Global arrays

INTEGER(KIND=JPIM)               :: KDPROF ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
INTEGER(KIND=JPIM),INTENT(IN)    :: KSAT
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENSOR
INTEGER(KIND=JPIM)               :: KMXCH ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KNCH(KDPROF)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZENANG(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCH(KDPROF,KMXCH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTQOSAT(KDPROF,NLSAT,NPNAV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPSSAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSSAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSSAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT2SAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PH2SAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSSAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSSAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEMIS(KDPROF,KMXCH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRADM(KDPROF,KMXCH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTAU(KDPROF,KMXCH,NLSAT) 
INTEGER(KIND=JPIM), DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
INTEGER(KIND=JPIM), DIMENSION(NJPPF)         :: ISURF
INTEGER(KIND=JPIM), DIMENSION(NJPPF)         :: INCH
INTEGER(KIND=JPIM), DIMENSION(NJPPF,NJPNSAT) :: IFAIL
REAL(KIND=JPRB), DIMENSION(NJPPF*NMXTCHU)    :: ZTB,ZRAD,ZRADO,ZTAUSFC,ZEM
!REAL_B, DIMENSION(NJPPF*NMXTCHU,NLSAT):: ZRADOV,ZTAU
REAL(KIND=JPRB), DIMENSION(NLSAT)            :: ZPPRES
REAL(KIND=JPRB), DIMENSION(NLSAT,NPTNAV,NJPPF):: ZPROF
REAL(KIND=JPRB), DIMENSION(NPNSAV,NJPPF)     :: ZPROFS
REAL(KIND=JPRB), DIMENSION(NPNSSV,NJPPF)     :: ZPROFSS
REAL(KIND=JPRB), DIMENSION(NPNCV,NJPPF)      :: ZPROFCV
REAL(KIND=JPRB), DIMENSION(6,NJPPF)          :: ZGRODY
REAL(KIND=JPRB), DIMENSION(NJPPF)            :: ZANGL,ZANGS,ZANGA,ZANGSA
REAL(KIND=JPRB), DIMENSION(NLSAT,NPTNAV-1)    :: ZMAXRT,ZMINRT
REAL(KIND=JPRB), ALLOCATABLE,DIMENSION(:,:)  :: ZRADOV,ZTAU

INTEGER(KIND=JPIM) :: IPACK,IFIN,IEND,IDONE,ICHPF,INSAV,INSSV,INCV
INTEGER(KIND=JPIM) :: JJPACK,JJPF,JCH,JLEV,JF, JP
REAL(KIND=JPRB) :: ZX
LOGICAL :: LL_LCLOUD

INTEGER(KIND=JPIM)        :: IBTOUT
INTEGER(KIND=JPIM)        :: ICHANNELS         ! Number of internal radiances
INTEGER(KIND=JPIM)        :: IFREQUENCIES      ! Number of output frequencies

TYPE (TYPE_GEMSPROF)   ,INTENT(IN) :: YDGEMSPROF(KDPROF,NGEMS)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('RADTR',0,ZHOOK_HANDLE)
LL_LCLOUD = .FALSE.
!*    1.0  Number of packets
!*    ------------------------------------------------------------------

IPACK=KPROF/NJPPF+1
IFIN=MOD(KPROF,NJPPF)
IF(IFIN == 0) THEN
  IPACK=IPACK-1
  IFIN=NJPPF
ENDIF

!*    1.1  Bounds of RT regression

ZMAXRT(1:NLSAT,1)=TMAXRT(1:NLSAT)
ZMAXRT(1:NLSAT,2)=QMAXRT(1:NLSAT)
ZMAXRT(1:NLSAT,3)=O3MAXRT(1:NLSAT)
IF(NGHG > 0) THEN
  ZMAXRT(1:NLSAT,4)=CO2MAXRT(1:NLSAT)
  ZMAXRT(1:NLSAT,5)=N2OMAXRT(1:NLSAT)
  ZMAXRT(1:NLSAT,6)=CH4MAXRT(1:NLSAT)
ENDIF
ZMINRT(1:NLSAT,1)=TMINRT(1:NLSAT)
ZMINRT(1:NLSAT,2)=QMINRT(1:NLSAT)
ZMINRT(1:NLSAT,3)=O3MINRT(1:NLSAT)
IF(NGHG > 0) THEN
  ZMINRT(1:NLSAT,4)=CO2MINRT(1:NLSAT)
  ZMINRT(1:NLSAT,5)=N2OMINRT(1:NLSAT)
  ZMINRT(1:NLSAT,6)=CH4MINRT(1:NLSAT)
ENDIF
IF(LCO2) THEN
  ZMAXRT(1:NLSAT,4)=CO2MAXRT(1:NLSAT)
  ZMINRT(1:NLSAT,4)=CO2MINRT(1:NLSAT)
ENDIF

!*    1.2  Pressure Pa--> hPa

ZPPRES(:)=RADPRE(:)/100._JPRB

!*    2.0  Make packets, Call RT-code.
!*    ------------------------------------------------------------------

IDONE=0
PACKET_LOOP: DO JJPACK=1,IPACK
  IFAIL(:,:)=0

  IF(JJPACK == IPACK) THEN
    IEND=IFIN
  ELSE
    IEND=NJPPF
  ENDIF

!*    2.1  Temperature=1, Humidity=2, Ozone=3, CLW=4

  DO JF=1,3
    DO JLEV=1,NLSAT
      DO JJPF=1,IEND
        ZX=PTQOSAT(JJPF+IDONE,JLEV,JF)
        IF(ZX > ZMAXRT(JLEV,JF)) THEN
          ZPROF(JLEV,JF,JJPF)=ZMAXRT(JLEV,JF)
        ELSEIF(ZX < ZMINRT(JLEV,JF)) THEN
          ZPROF(JLEV,JF,JJPF)=ZMINRT(JLEV,JF)
        ELSE
          ZPROF(JLEV,JF,JJPF)=ZX
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  ZPROF(:,4,:)=0.
  IF(NGHG > 0) THEN
    DO JF=1,NGEMS
      DO JLEV=1,NLSAT
        DO JJPF=1,IEND
          IF(YDGEMSPROF(JJPF+IDONE,JF)%LRTTOV) THEN
            IF(YDGEMSPROF(JJPF+IDONE,JF)%IGRIB == 210061) JP=5 !CO2
            IF(YDGEMSPROF(JJPF+IDONE,JF)%IGRIB == 210063) JP=6 !N2O
            IF(YDGEMSPROF(JJPF+IDONE,JF)%IGRIB == 210062) JP=7 !CH4
            ZX=YDGEMSPROF(JJPF+IDONE,JF)%RTTOVPROF(JLEV)
            IF(ZX > ZMAXRT(JLEV,JP-1)) THEN
!              print*,'RADTR: CO2 > ZMAXRT'
 !             ZPROF(JLEV,JP,JJPF)=ZMAXRT(JLEV,JP-1)
              ZPROF(JLEV,JP,JJPF)=ZX
            ELSEIF(ZX < ZMINRT(JLEV,JP-1)) THEN
!              print*,'RADTR: CO2 < ZMINRT'
!              ZPROF(JLEV,JP,JJPF)=ZMINRT(JLEV,JP-1)
              ZPROF(JLEV,JP,JJPF)=ZX
           ELSE
              ZPROF(JLEV,JP,JJPF)=ZX
            ENDIF
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDIF

  IF(LCO2) THEN
    DO JLEV=1,NLSAT
      DO JJPF=1,IEND
        ZX=PTQOSAT(JJPF+IDONE,JLEV,4)
        IF(ZX > ZMAXRT(JLEV,4)) THEN
          ZPROF(JLEV,5,JJPF)=ZMAXRT(JLEV,4)
        ELSEIF(ZX < ZMINRT(JLEV,4)) THEN
          ZPROF(JLEV,5,JJPF)=ZMINRT(JLEV,4)
        ELSE
          ZPROF(JLEV,5,JJPF)=ZX
        ENDIF
      ENDDO
    ENDDO
  ENDIF

!*    2.4  Surface, T2m, q2m, Ts and Ps.
!*         Ozon, cloud pressure and amount, emissivity
!*         Surface indicators and angles

  PF_LOOP_S: DO JJPF=1,IEND

    ZPROFS(1,JJPF)=PT2SAT(JJPF+IDONE)
    ZPROFS(2,JJPF)=PH2SAT(JJPF+IDONE)
    ZPROFS(3,JJPF)=PPSSAT(JJPF+IDONE)/100._JPRB
    ZPROFS(4,JJPF)=PUSSAT(JJPF+IDONE)
    ZPROFS(5,JJPF)=PVSSAT(JJPF+IDONE)
    ZPROFSS(1,JJPF)=PTSSAT(JJPF+IDONE)
    ZPROFCV(1,JJPF)=500._JPRB     ! cloud top pressure
    ZPROFCV(2,JJPF)=0.0_JPRB      ! cloud amount

    ZANGL(JJPF)=PZENANG(JJPF+IDONE)
    ZANGA(JJPF)=      0.0_JPRB
    ZANGS(JJPF)=      0.0_JPRB
    ZANGSA(JJPF)=     0.0_JPRB
    ZGRODY(:,JJPF)=   1.0_JPRB
    IF(PLSSAT(JJPF+IDONE)  <=  0.5_JPRB) THEN
      ISURF(JJPF)=1
    ELSE
      ISURF(JJPF)=0
    ENDIF
  ENDDO PF_LOOP_S

!*    2.5  Set indices of TOVS channels
!*         Perform radtiative transfer calculations

  ICHPF=0
  PF_LOOP_RI: DO JJPF=1,IEND
    INCH(JJPF)=KNCH(JJPF+IDONE)
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
      ICHID(ICHPF)=NINT(PRCH(JJPF+IDONE,JCH))
      IPFID(ICHPF)=JJPF
      ZEM(ICHPF)=PEMIS(JJPF+IDONE,JCH)
    ENDDO
  ENDDO PF_LOOP_RI

  INSAV=5
  INSSV=6
  INCV=2
  ALLOCATE(ZTAU(ICHPF,NLSAT))
  ALLOCATE(ZRADOV(ICHPF,3*NLSAT+2))

  ! Reset channel numbers to the values in the reduced set initialised in 
  ! RTTVI
  SELECT CASE (KSENSOR)
     CASE (MSENSOR_AIRS)
         ICHID(1:ICHPF) = AIRSCHAN_BACK(ICHID(1:ICHPF))
     CASE (MSENSOR_IASI)
         ICHID(1:ICHPF) = IASICHAN_BACK(ICHID(1:ICHPF))
  END SELECT
  IF (ANY(ICHID(1:ICHPF) == -NMDI)) &
       & CALL ABOR1('Error in channel subsetting for RTTOV')

  ! Set up various channel numbers required by RTTOV-8
  CALL RTTOV_PARM_EC(ICHPF,ICHID, KSAT, ICHANNELS, IBTOUT)
  IFREQUENCIES = ICHPF

  CALL RTTOV_EC(INCH,IEND,NLSAT,&
   & ZPPRES,ZANGL,ZANGS,ISURF,KSAT,ICHPF,&
   & ICHID,IPFID,ZPROF,&
   & ZPROFS,ZPROFSS,ZPROFCV,&
   & ZEM,IFAIL,ZRAD,ZTB,ZRADOV,&
   & ZRADO,ZTAU,ZTAUSFC,LL_LCLOUD,& 
   & IFREQUENCIES, ICHANNELS, IBTOUT)

!*    2.6  Construct output array containing model radiances

  ICHPF=0
  IF(ANY(IFAIL(:,:) >= 20))THEN
    WRITE(NULERR,'('' Bad input to RTTOV detected -  Radiances set to RMDI'')')
  ENDIF
  PF_LOOP_RO: DO JJPF=1,IEND
  IF(ANY(IFAIL(JJPF,:) >= 20))THEN
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
        PRADM(JJPF+IDONE,JCH)=RMDI
    ENDDO
  ELSE
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
      PRADM(JJPF+IDONE,JCH)=ZTB(ICHPF)
    ENDDO
  ENDIF
  ENDDO PF_LOOP_RO

!*    2.7 Construct output array containing transmittances

  ICHPF=0
  PF_LOOP_TRANSO: DO JJPF=1,IEND
    DO JCH=1,KNCH(JJPF+IDONE)   
      ICHPF=ICHPF+1
      PTAU(JJPF+IDONE,JCH,:) = ZTAU(ICHPF,:)
    ENDDO
  ENDDO PF_LOOP_TRANSO

  DEALLOCATE(ZTAU,ZRADOV)
  IDONE=IDONE+IEND
ENDDO PACKET_LOOP

IF (LHOOK) CALL DR_HOOK('RADTR',1,ZHOOK_HANDLE)
END SUBROUTINE RADTR
