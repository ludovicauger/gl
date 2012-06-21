SUBROUTINE RADTRCLD(PZENANG,KSAT,KMXCH,KNCH,PRCH,KDPROF,KPROF,KSENSOR,&
 & PTQOSAT,PPSSAT,PTSSAT,PLSSAT,PT2SAT,PH2SAT,PUSSAT,PVSSAT,PEMIS,POBSC,&
 & PTF,PCLWF,PCIWF,PCCF,PRESF,PRESH,&
 & PRADM,PEFF_PTOP,PEFF_NE,KCLDFLG)  

!**** *RADTRCLD* - INTERFACE TO TOVS RAD. TRANSFER CODE
!                 INCLUDING CLOUD-RADIATION INTERACTION

!     AUTHOR: TONY McNALLY     DATE  : 90-11-05

!     PURPOSE.
!     -------
!     SET UP REASONABLE CHUNKS OF WORK FOR THE TOVS RADIANCE
!     CALCULATION.
!     THE ROUTINE IS A MODIFIED VERSION OF *RADTR*

!**   INTERFACE.
!**   ---------
!**   *CALL* * RADTRCLD( )*  (FROM TOVCLR)
!     WHERE PZENANG: Satellite zenith Angle
!           KSAT   : NOAA-sateliite id
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTQOSAT: Model values at TOVS locations, T/Q/O3/CC/CIW/CLW
!           PLSSAT : MODEL SURFACE TYPE
!           PEMIS  : Surface emissivity for each channel
!           PTF    : Temperature profile on model levels
!           PCLWF  : Temperature profile on model levels
!           PCIWF  : Temperature profile on model levels
!           PCCF   : Temperature profile on model levels
!           PRESF  : Full-level model pressures
!           PRESH  : Half-level model pressures
!           KSENSOR: Satellite sensor
!           PRADM  : Radiances    (output)
!           PEFF_PTOP: CO2 slicing cloud top pressure 
!           PEFF_NE  :  "   "  effective amount
!           KCLDFLG  : AIRS cloud detection flags

!**   EXTERNALS
!     ---------
!        RTTOV2  - RT-CODE

!     MODIFICATIONS
!     -------------
!     Erik Andersson      920304 : DOCTORize and multi-task.
!     Erik Andersson      920818 : New version of RT-code
!     Erik Andersson      921216 : Remove regression extrapolation
!     Erik Andersson      970220 : F90, simplify code.
!     Roger Saunders      970811 : Made surface emissivity, cloud and ozone
!                                  variables
!     Erik Andersson      971117 : Add ozone profile input
!     Rose Munro          980108 : Add satellite view angle input
!     Rose Munro          980624 : Alter tests on max/min regr. prof. for new RT
!     Roger Saunders      980815 : Modified for RTTOV5 new interface
!     Frederic Chevallier 000328 : Insertion of cloud treatment
!     Frederic Chevallier 000623 : Insertion of CO2 slicing
!*    ------------------------------------------------------------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 cleaning AL29
!        P.Poli        Oct-2004 cleaning call to RTTOV

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMVAR, ONLY : LCO2
USE YOMCT0B  , ONLY : LECMWF
USE YOMDIM   , ONLY : NFLEVG
USE YOMDIMO  , ONLY :     NLSAT    ,NMXTCHU  ,&
 & NPNAV    ,NPNSAV   ,NPNSSV   ,NPNCV   
USE YOMTVRAD , ONLY : TMINRT   ,TMAXRT   ,QMINRT   ,QMAXRT   ,&
 & O3MINRT  ,O3MAXRT  ,CO2MINRT  ,CO2MAXRT  ,NJPPF    ,NJPNSAT  ,RADPRE   ,&
 & MSENSOR_HIRS,MSENSOR_AIRS, MSENSOR_VTPR1, MSENSOR_VTPR2  
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANCS  , ONLY : RMDI

IMPLICIT NONE

!*    0.1  Global arrays

INTEGER(KIND=JPIM)               :: KDPROF ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENSOR
INTEGER(KIND=JPIM),INTENT(IN)    :: KSAT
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: POBSC(KDPROF,KMXCH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTF(KDPROF,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLWF(KDPROF,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCIWF(KDPROF,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCCF(KDPROF,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF(KDPROF,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH(KDPROF,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRADM(KDPROF,KMXCH,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEFF_PTOP(KDPROF,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEFF_NE(KDPROF,3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KCLDFLG(KDPROF,KMXCH) 
INTEGER(KIND=JPIM), DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
INTEGER(KIND=JPIM), DIMENSION(NJPPF)         :: ISURF
INTEGER(KIND=JPIM), DIMENSION(NJPPF)         :: INCH
INTEGER(KIND=JPIM), DIMENSION(NJPPF,NJPNSAT) :: IFAIL
REAL(KIND=JPRB), DIMENSION(NJPPF*NMXTCHU)    :: ZTB,ZRAD,ZTAUSFC,ZEM,ZRADO
REAL(KIND=JPRB), ALLOCATABLE,DIMENSION(:,:)  :: ZTAU
REAL(KIND=JPRB), DIMENSION(NLSAT)            :: ZPPRES
REAL(KIND=JPRB), DIMENSION(NLSAT,NPNAV,NJPPF):: ZPROF
REAL(KIND=JPRB), DIMENSION(NPNSAV,NJPPF)     :: ZPROFS
REAL(KIND=JPRB), DIMENSION(NPNSSV,NJPPF)     :: ZPROFSS
REAL(KIND=JPRB), DIMENSION(NPNCV,NJPPF)      :: ZPROFCV
REAL(KIND=JPRB), DIMENSION(6,NJPPF)          :: ZGRODY
REAL(KIND=JPRB), DIMENSION(NJPPF)            :: ZANGL,ZANGS,ZANGA,ZANGSA
REAL(KIND=JPRB), DIMENSION(NLSAT,NPNAV-1)    :: ZMAXRT,ZMINRT

INTEGER(KIND=JPIM) :: IPACK,IFIN,IEND,IDONE,ICHPF,IFOUND,IMINLEV(1)
INTEGER(KIND=JPIM) :: JJPACK,JJPF,JCH,JLEV,JF

!*         Local variables for Cloud detection (AIRS-only?)
REAL(KIND=JPRB),  DIMENSION(KMXCH) :: Z_XLEVEL
REAL(KIND=JPRB) :: ZX,Z_D0,Z_D1,Z_XINC,Z_XLEVSAVE
INTEGER(KIND=JPIM) :: IMETHOD

!*         Local variables for cloudy Tbs
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:,:):: ZCVM
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:)  :: ZRADOV,ZCLDEMIS,ZAIT,ZAIS
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:)  :: ZPAP, ZPAPH
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:)    :: ZRADCLD, ZTBCLD
LOGICAL :: LL_LCLOUD

!*         Local variables for CO2 slicing
REAL(KIND=JPRB)    :: ZTOP
REAL(KIND=JPRB), DIMENSION(NJPPF*NMXTCHU)    :: ZOBS
REAL(KIND=JPRB), DIMENSION(NFLEVG)           :: ZDP
INTEGER(KIND=JPIM) :: IPFBG(NJPPF), JLEVC(1)

INTEGER(KIND=JPIM)        :: IBTOUT
INTEGER(KIND=JPIM)        :: ICHANNELS         ! Number of internal radiances
INTEGER(KIND=JPIM)        :: IFREQUENCIES      ! Number of output frequencies

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cloud_detect.intfb.h"

!*    1.0  Number of packets
!*    ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RADTRCLD',0,ZHOOK_HANDLE)
LL_LCLOUD = .FALSE.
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
ZMINRT(1:NLSAT,1)=TMINRT(1:NLSAT)
ZMINRT(1:NLSAT,2)=QMINRT(1:NLSAT)
ZMINRT(1:NLSAT,3)=O3MINRT(1:NLSAT)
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

  IF(JJPACK == IPACK) THEN
    IEND=IFIN
  ELSE
    IEND=NJPPF
  ENDIF

!*    2.0  Set indices of TOVS channels

  ICHPF=0
  PF_LOOP_RI: DO JJPF=1,IEND
    IPFBG(JJPF) = ICHPF + 1
    INCH(JJPF)=KNCH(JJPF+IDONE)
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
      ICHID(ICHPF)=NINT(PRCH(JJPF+IDONE,JCH))
      IPFID(ICHPF)=JJPF
      ZEM(ICHPF)=PEMIS(JJPF+IDONE,JCH)
      ZOBS(ICHPF)=POBSC(JJPF+IDONE,JCH)
    ENDDO
  ENDDO PF_LOOP_RI

  IF(LECMWF)THEN
    ALLOCATE (ZRADOV(ICHPF,2*NFLEVG+2))
  ELSE
    ALLOCATE (ZRADOV(ICHPF,2*NLSAT+2))
  ENDIF
  ALLOCATE (ZAIT(ICHPF,NFLEVG+1))
  ALLOCATE (ZAIS(ICHPF,NFLEVG+1))
  ALLOCATE (ZCLDEMIS(ICHPF,NFLEVG))
  ALLOCATE (ZTAU(ICHPF,NLSAT))
  ALLOCATE (ZRADCLD(ICHPF))
  ALLOCATE (ZTBCLD(ICHPF))

  ALLOCATE (ZCVM(IEND,NFLEVG,4))
  ALLOCATE (ZPAP(IEND,NFLEVG))
  ALLOCATE (ZPAPH(IEND,NFLEVG+1))

  IFAIL(:,:)=0
  
!*    2.1  Temperature, WV and O3 - RTTOV levels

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

!*    2.2  T, CC, CLW, CIW - model levels

  DO JLEV=1,NFLEVG
    DO JJPF=1,IEND
      ZCVM(JJPF,JLEV,1)=PTF(JJPF+IDONE,JLEV)
      ZCVM(JJPF,JLEV,2)=PCCF(JJPF+IDONE,JLEV)
      ZCVM(JJPF,JLEV,3)=PCLWF(JJPF+IDONE,JLEV)
      ZCVM(JJPF,JLEV,4)=PCIWF(JJPF+IDONE,JLEV)
      ZPAP(JJPF,JLEV)=PRESF(JJPF+IDONE,JLEV)/100._JPRB
      ZPAPH(JJPF,JLEV)=PRESH(JJPF+IDONE,JLEV)/100._JPRB
    ENDDO
  ENDDO
  DO JJPF=1,IEND
    ZPAPH(JJPF,NFLEVG+1) = PPSSAT(JJPF+IDONE)/100._JPRB
  ENDDO
  ZPROF(1:NLSAT,4,1:IEND) = 0.

!*    2.3  Surface, T2m, q2m, Ts and Ps.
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

!*   2.4   Perform radtiative transfer calculations

  IF (LECMWF) THEN
    CALL RTTOV_PARM(IEND, INCH, KSAT, IFREQUENCIES, &
     & ICHANNELS, IBTOUT)

    CALL RTTOVCLD(INCH,IEND,NLSAT,NFLEVG,&
     & ZPPRES,ZANGL,ZANGS,ISURF,KSAT,ICHPF,&
     & ICHID,IPFID,ZPROF,ZPROFS,ZPROFSS,ZCVM,ZPAP,ZPAPH,&
     & ZEM,IFAIL,ZRAD,ZTB,ZRADCLD,ZTBCLD,ZTAU,ZTAUSFC,&
     & ZRADOV,ZCLDEMIS,ZAIT,ZAIS, &
     & IFREQUENCIES, ICHANNELS, IBTOUT)
  ELSE
    ! Set up various channel numbers required by RTTOV-8
    CALL RTTOV_PARM(IEND, INCH, KSAT, IFREQUENCIES, &
     & ICHANNELS, IBTOUT)
    CALL RTTOV_EC(INCH,IEND,NLSAT,&
     & ZPPRES,ZANGL,ZANGS,ISURF,KSAT,ICHPF,&
     & ICHID,IPFID,ZPROF,ZPROFS,ZPROFSS,ZPROFCV,&
     & ZEM,IFAIL,ZRAD,ZTB,ZRADOV,&
     & ZRADO,ZTAU,ZTAUSFC,LL_LCLOUD,& 
     & IFREQUENCIES, ICHANNELS, IBTOUT)
     ZTBCLD(1:ICHPF)=ZTB(1:ICHPF)
  ENDIF
      
!*    2.5 CO2 slicing, for HIRS and VTPR only

  IF(KSENSOR == MSENSOR_HIRS  .OR. &
     & KSENSOR == MSENSOR_VTPR1 .OR. &
     & KSENSOR == MSENSOR_VTPR2) THEN  

    PF_LOOP_CO2: DO JJPF=1,IEND

! Check that we have all the necessary channels in the observations
      IF (ICHID(IPFBG(JJPF)+7) /= 8) CYCLE PF_LOOP_CO2

! CO2 slicing from the model

      IF (ANY(ZTBCLD(IPFBG(JJPF):IPFBG(JJPF)+7)>350._JPRB .OR. &
         & ZTBCLD(IPFBG(JJPF):IPFBG(JJPF)+7)<150._JPRB) ) THEN  
        WRITE(NULOUT,*) 'BAD MODEL CLOUDY RADIANCE', &
         & ZTBCLD(IPFBG(JJPF):IPFBG(JJPF)+7)  
      ELSE

        CALL CO2CLD &
         & (NFLEVG, ZPAP, ZCVM(1,1,1), ZRADOV(IPFBG(JJPF):IPFBG(JJPF)+7,:), &
         & KSAT, JJPF, IEND, &
         & ZTBCLD(IPFBG(JJPF)), ZTB(IPFBG(JJPF)), &
         & PEFF_PTOP(JJPF+IDONE,1), PEFF_NE(JJPF+IDONE,1))  
      ENDIF

! Alternative derivation of cloud variables from the model
! Use HIRS 8 (window channel)

      JCH = IPFBG(JJPF)+7
! Set to clear if clear or if signal too low
      IF ( ZRAD(JCH) >= (ZRADCLD(JCH) + 1) ) THEN
! Effective cloud top
        ZTOP = 0.
        DO JLEV=1,NFLEVG
          ZTOP = ZTOP + ZAIT(JCH,JLEV) * ZPAP(JJPF,JLEV)
        ENDDO
        ZTOP = ZTOP / (1. - ZAIT(JCH,NFLEVG+1))
! Find nearest model level
        DO JLEV=1,NFLEVG
          ZDP(JLEV) = ABS( ZTOP - ZPAP(JJPF,JLEV) )
        ENDDO
        JLEVC = MINLOC(ZDP)
        IF ( ( ZRAD(JCH) - ZRADOV(JCH,JLEVC(1)) ) /= 0. ) THEN
          PEFF_PTOP(JJPF+IDONE,2) = ZTOP
          PEFF_NE(JJPF+IDONE,2) = &
           & ( ZRAD(JCH) - ZRADCLD(JCH) ) / ( ZRAD(JCH) - ZRADOV(JCH,JLEVC(1)) )  
        ELSE
          PEFF_PTOP(JJPF+IDONE,2) = -1.
          PEFF_NE(JJPF+IDONE,2) = -1.
        ENDIF
      ELSE
        PEFF_PTOP(JJPF+IDONE,2) = 1000.
        PEFF_NE(JJPF+IDONE,2) = 0.
      ENDIF

! CO2 slicing from the observations

      IF (ANY(ZOBS(IPFBG(JJPF):IPFBG(JJPF)+7)>350._JPRB .OR. &
         & ZOBS(IPFBG(JJPF):IPFBG(JJPF)+7)<150._JPRB) ) THEN  
        WRITE(NULOUT,*) 'BAD OBSERVED CLOUDY RADIANCE', &
         & ZOBS(IPFBG(JJPF):IPFBG(JJPF)+7)  
      ELSE
        CALL CO2CLD &
         & (NFLEVG, ZPAP, ZCVM(1,1,1), ZRADOV(IPFBG(JJPF):IPFBG(JJPF)+7,:), &
         & KSAT, JJPF, IEND, &
         & ZOBS(IPFBG(JJPF)), ZTB(IPFBG(JJPF)), &
         & PEFF_PTOP(JJPF+IDONE,3), PEFF_NE(JJPF+IDONE,3))  
      ENDIF
    ENDDO PF_LOOP_CO2
  ENDIF

!*    2.6  Construct output array containing model radiances

  ICHPF=0

  IF(ANY(IFAIL(:,:) >= 20))THEN
    WRITE(NULERR,'('' Bad input to RTTOV detected -  Radiances set to RMDI'')')
  ENDIF

  PF_LOOP_RO: DO JJPF=1,IEND
    IF(ANY(IFAIL(JJPF,:) >= 20))THEN
      DO JCH=1,KNCH(JJPF+IDONE)
        ICHPF=ICHPF+1
        PRADM(JJPF+IDONE,JCH,1)=RMDI
        PRADM(JJPF+IDONE,JCH,2)=RMDI
        PRADM(JJPF+IDONE,JCH,3)=RMDI
      ENDDO
    ELSE
      DO JCH=1,KNCH(JJPF+IDONE)
        ICHPF=ICHPF+1
        PRADM(JJPF+IDONE,JCH,1)=ZTB(ICHPF)
        PRADM(JJPF+IDONE,JCH,2)=ZTBCLD(ICHPF)
        
  !-------------------------------------------------
        IF (KSENSOR == MSENSOR_AIRS) THEN
  !     Cloud detection (AIRS-only) using band-ranked channels 
  !     Ranking a. level determination (All channels)
          IFOUND=0
          Z_XLEVSAVE=0.0_JPRB
          Z_XINC=0.0_JPRB
        
          DO JLEV=NFLEVG,1,-1
            Z_D0=ABS((ZRADOV(ICHPF,JLEV)-ZRAD(ICHPF))/ZRAD(ICHPF))
            IF(IFOUND == 0.AND.Z_D0 > 0.01_JPRB)THEN
              Z_XLEVSAVE=REAL(JLEV)
  
              IF(JLEV < NFLEVG)THEN
                Z_D1=ABS((ZRADOV(ICHPF,JLEV+1)-ZRAD(ICHPF))/ZRAD(ICHPF))
              ELSE
                Z_D1=0.0_JPRB !ESSENTIALLY ASSUME ZERO AT LEVEL NFLEVG+1=SURFACE
              ENDIF
  
              Z_XINC=(0.01_JPRB-Z_D0)/(Z_D0-Z_D1)
  !           WRITE(NULOUT,*)'RANK-HRETR:',JJPF,JCH,PRADM(JJPF+IDONE,JCH,1),&
  !           &ZRADOV(ICHPF,JLEV),ZRAD(ICHPF),JLEV,XINC,XLEVSAVE-XINC
  !            CALL FLUSH(NULOUT)
              IFOUND=1
            ENDIF
          ENDDO
          Z_XLEVEL(JCH)=Z_XLEVSAVE-Z_XINC
          PRADM(JJPF+IDONE,JCH,3)=Z_XLEVSAVE-Z_XINC
        ENDIF
  
      ENDDO
      IF ((KSENSOR == MSENSOR_AIRS) .AND. LECMWF) THEN
        IMETHOD=1  ! USE DIGITAL FILTER FOR NOW (CHI-SQUARED = 2)
          IMINLEV = MAXLOC( ZPAP(JJPF,:) , MASK =  ZPAP(JJPF,:) < 200._JPRB )
        CALL CLOUD_DETECT(IMETHOD,KNCH(JJPF+IDONE),&
         & ICHID(IPFBG(JJPF)),&
         & ZTB(IPFBG(JJPF)),&
         & ZOBS(IPFBG(JJPF)),&
         & Z_XLEVEL,&
         & KCLDFLG(JJPF+IDONE,1:KNCH(JJPF+IDONE)), IMINLEV(1), NFLEVG+1)  
  
  !   WRITE(NULOUT,*)'**IN RADTRCLD **' 
  !   WRITE(NULOUT,'(40I2)')KCLDFLG(JJPF,1:KNCH(JJPF+IDONE))
  !   WRITE(NULOUT,*)'**OR (WITH IDONE) IN RADTRCLD **' 
  !   WRITE(NULOUT,'(40I2)')KCLDFLG(JJPF+IDONE,1:KNCH(JJPF+IDONE))
  !   CALL FLUSH(NULOUT)
      ENDIF
  !-----------------------------------------------------------------------------
    ENDIF
  ENDDO PF_LOOP_RO


!*    2.7  Deallocate arrays

  DEALLOCATE(ZCVM,ZRADOV,ZAIT,ZAIS,ZCLDEMIS,ZPAP,ZPAPH)
  DEALLOCATE(ZTAU,ZTBCLD,ZRADCLD)

  IDONE=IDONE+IEND

ENDDO PACKET_LOOP

IF (LHOOK) CALL DR_HOOK('RADTRCLD',1,ZHOOK_HANDLE)
END SUBROUTINE RADTRCLD
