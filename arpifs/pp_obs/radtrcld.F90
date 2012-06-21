SUBROUTINE RADTRCLD(PZENANG,KSAT,KMXCH,KNCH,PRCH,KDPROF,KPROF,KSENSOR,&
                &PTQOSAT,PPSSAT,PTSSAT,PLSSAT,PT2SAT,PH2SAT,PUSSAT,PVSSAT,PEMIS,POBSC,&
                &PTF,PCLWF,PCIWF,PCCF,PRESF,PRESH,&
                &PRADM,PEFF_PTOP,PEFF_NE,KCLDFLG)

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

#include "tsmbkind.h"

USE YOMCT0B  , ONLY : LECMWF
USE YOMDIM   , ONLY : NFLEVG
USE YOMDIMO  , ONLY : NLNPF    ,NLSAT    ,NMXTCHU  ,&
                     &NPNAV    ,NPNSAV   ,NPNSSV   ,NPNCV 
USE YOMTVRAD , ONLY : TMINRT   ,TMAXRT   ,QMINRT   ,QMAXRT   ,&
           &O3MINRT  ,O3MAXRT  ,NJPPF    ,NJPNSAT  ,RADPRE   ,&
           &MSENSOR_CHANOFFL                                 ,&
           &MSENSOR_HIRS,MSENSOR_AIRS, MSENSOR_VTPR1, MSENSOR_VTPR2
USE YOMLUN   , ONLY : NULOUT   ,NULERR

IMPLICIT NONE

!*    0.1  Global arrays

INTEGER_M, INTENT(IN) :: KDPROF,KPROF,KSAT,KMXCH,KSENSOR
INTEGER_M, INTENT(IN), DIMENSION(KDPROF) ::KNCH
REAL_B, INTENT(IN), DIMENSION(KDPROF,KMXCH) ::PRCH,PEMIS
REAL_B, INTENT(IN), DIMENSION(KDPROF,NLSAT,3) ::PTQOSAT  !!! Warning : if LECMWF, IDFS=6 and not 3
REAL_B, INTENT(IN), DIMENSION(KDPROF) ::&
         &PPSSAT,PTSSAT,PLSSAT,PT2SAT,PH2SAT,PZENANG,PUSSAT,PVSSAT
REAL_B, INTENT(IN), DIMENSION(KDPROF,KMXCH)    ::POBSC
REAL_B, INTENT(IN), DIMENSION(KDPROF,0:NFLEVG) ::PTF,PCLWF,PCIWF,PCCF
REAL_B, INTENT(IN), DIMENSION(KDPROF,0:NFLEVG) ::PRESH
REAL_B, INTENT(IN), DIMENSION(KDPROF,NFLEVG)   ::PRESF
REAL_B, INTENT(OUT), DIMENSION(KDPROF,KMXCH,3) ::PRADM
REAL_B, INTENT(OUT), DIMENSION(KDPROF,3) ::PEFF_PTOP,PEFF_NE
INTEGER_M, INTENT(OUT), DIMENSION(KDPROF,KMXCH) :: KCLDFLG

!*    0.2  Local arrays
INTEGER_M :: nstype(njppf)   ! Surface type index; 1=sea, 2=land.

INTEGER_M, DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
INTEGER_M, DIMENSION(NJPPF)         :: ISURF
INTEGER_M, ALLOCATABLE :: IFAIL(:,:)
REAL_B, DIMENSION(NJPPF*NMXTCHU)    :: ZTB,ZRAD,ZTAUSFC,ZEM,ZRADO
REAL_B, ALLOCATABLE                 :: ZTAU(:,:)
REAL_B, DIMENSION(NLSAT)            :: ZPPRES
REAL_B, DIMENSION(NLSAT,6,NJPPF):: ZPROF
REAL_B, DIMENSION(NPNSAV,NJPPF)     :: ZPROFS
REAL_B, DIMENSION(NPNSSV,NJPPF)     :: ZPROFSS
REAL_B, DIMENSION(NPNCV,NJPPF)      :: ZPROFCV
REAL_B, DIMENSION(6,NJPPF)          :: ZGRODY
REAL_B, DIMENSION(NJPPF)            :: ZANGL,ZANGS,ZANGA,ZANGSA
REAL_B, DIMENSION(NLSAT,3)          :: ZMAXRT,ZMINRT

INTEGER_M :: IPACK,IFIN,IEND,IDONE,ICHPF,INAV,INSAV,INSSV,IFOUND
INTEGER_M :: JJPACK,JJPF,JCH,JLEV,JF

!*         Local variables for Cloud detection (AIRS-only?)
REAL_B,  DIMENSION(KMXCH) :: XLEVEL
REAL_B :: ZX,D0,D1,XINC,XLEVSAVE
INTEGER_M :: IMETHOD

!*         Local variables for cloudy Tbs
REAL_B, ALLOCATABLE :: ZCVM(:,:,:)
REAL_B, ALLOCATABLE :: ZRADOV(:,:), ZCLDEMIS(:,:), ZAIT(:,:), ZAIS(:,:)
REAL_B, ALLOCATABLE :: ZPAP(:,:), ZPAPH(:,:)
REAL_B, ALLOCATABLE :: ZRADCLD(:), ZTBCLD(:)

!*         Local variables for CO2 slicing
REAL_B    :: ZBDRF, ZTOP
REAL_B, DIMENSION(NJPPF*NMXTCHU)    :: ZOBS
REAL_B, DIMENSION(NFLEVG)           :: ZDP
INTEGER_M :: IPW,ILEV(7), IPFBG(NJPPF), JLEVC(1), IOFF, NRATIO
INTEGER_M :: INCV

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
ZMINRT(1:NLSAT,1)=TMINRT(1:NLSAT)
ZMINRT(1:NLSAT,2)=QMINRT(1:NLSAT)
ZMINRT(1:NLSAT,3)=O3MINRT(1:NLSAT)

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
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
      ICHID(ICHPF)=NINT(PRCH(JJPF+IDONE,JCH))
      IPFID(ICHPF)=JJPF
      ZEM(ICHPF)=PEMIS(JJPF+IDONE,JCH)
      ZOBS(ICHPF)=POBSC(JJPF+IDONE,JCH)
    ENDDO
  ENDDO PF_LOOP_RI
!
  ALLOCATE (ZRADOV(ICHPF,2*NFLEVG+2))
  ALLOCATE (ZAIT(ICHPF,NFLEVG+1))
  ALLOCATE (ZAIS(ICHPF,NFLEVG+1))
  ALLOCATE (ZCLDEMIS(ICHPF,NFLEVG))
  ALLOCATE (ZTAU(ICHPF,NLSAT))
  ALLOCATE (ZRADCLD(ICHPF))
  ALLOCATE (ZTBCLD(ICHPF))
!
  ALLOCATE (ZCVM(IEND,NFLEVG,4))
  ALLOCATE (ZPAP(IEND,NFLEVG))
  ALLOCATE (ZPAPH(IEND,NFLEVG+1))
  ALLOCATE (IFAIL(IEND,NJPNSAT))
!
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

!*    2.2  T, CC, CLW, CIW - model levels

  DO JLEV=1,NFLEVG
    DO JJPF=1,IEND
      ZCVM(JJPF,JLEV,1)=PTF(JJPF+IDONE,JLEV-1)
      ZCVM(JJPF,JLEV,2)=PCCF(JJPF+IDONE,JLEV-1)
      ZCVM(JJPF,JLEV,3)=PCLWF(JJPF+IDONE,JLEV-1)
      ZCVM(JJPF,JLEV,4)=PCIWF(JJPF+IDONE,JLEV-1)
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
    ZPROFCV(2,JJPF)=_ZERO_      ! cloud amount

    ZANGL(JJPF)=PZENANG(JJPF+IDONE)
    ZANGA(JJPF)=      _ZERO_
    ZANGS(JJPF)=      _ZERO_
    ZANGSA(JJPF)=     _ZERO_
    ZGRODY(:,JJPF)=   _ONE_
    IF(PLSSAT(JJPF+IDONE)  <=  _HALF_) THEN
      ISURF(JJPF)=1
    ELSE
      ISURF(JJPF)=0
    ENDIF
  ENDDO PF_LOOP_S

!*   2.4   Perform radtiative transfer calculations

  INAV =4
  INSAV=5
  INSSV=6
  INCV =2
  
  IF (LECMWF) THEN
   CALL RTTOVCLD(IEND,NLSAT,INAV,INSAV,INSSV,NFLEVG,&
    &ZPPRES,ZANGL,ZANGA,ZANGS,ZANGSA,ZGRODY,ISURF,KSAT,ICHPF,&
    &ICHID,IPFID,ZPROF(:,1:NPNAV,:),ZPROFS,ZPROFSS,ZCVM,ZPAP,ZPAPH,&
    &ZEM,IFAIL,ZRAD,ZTB,ZRADCLD,ZTBCLD,ZTAU,ZTAUSFC,&
    &ZRADOV,ZCLDEMIS,ZAIT,ZAIS,nstype)
  ELSE
   CALL RTTOV(IEND,NLSAT,INAV,INSAV,INSSV,INCV,&
      &ZPPRES,ZANGL,ZANGA,ZANGS,ZANGSA,ZGRODY,ISURF,KSAT,ICHPF,&
      &ICHID,IPFID,ZPROF(:,1:NPNAV,:),ZPROFS,ZPROFSS,ZPROFCV,&
      &ZEM,IFAIL,ZRAD,ZTB,ZRADOV,&
      &ZRADO,ZTAU,ZTAUSFC)
  ENDIF
      
!*    2.5 CO2 slicing, for HIRS and VTPR only

  IF(KSENSOR .EQ. MSENSOR_HIRS  .OR. &
     KSENSOR .EQ. MSENSOR_VTPR1 .OR. &
     KSENSOR .EQ. MSENSOR_VTPR2) THEN

! Default values for NRATIO
    NRATIO = 2
    IF(KSENSOR .EQ. MSENSOR_HIRS) NRATIO = 4

! Channel offset 
    IOFF = MSENSOR_CHANOFFL(KSENSOR)

    PF_LOOP_CO2: DO JJPF=1,IEND

! Check that we have all the necessary channels in the observations
      IF (ICHID(IPFBG(JJPF)+7) .NE. (IOFF+8)) CYCLE PF_LOOP_CO2
!
! CO2 slicing from the model
!
      ZBDRF = 0.
      IF (ANY(ZTBCLD(IPFBG(JJPF):IPFBG(JJPF)+7)>350._JPRB .OR. &
              ZTBCLD(IPFBG(JJPF):IPFBG(JJPF)+7)<150._JPRB) ) THEN
       WRITE(NULOUT,*) 'BAD MODEL CLOUDY RADIANCE', &
                  ZTBCLD(IPFBG(JJPF):IPFBG(JJPF)+7)
      ELSE
      CALL CO2CLD &
     &  (NFLEVG, ZPAP(JJPF,:), ZCVM(JJPF,:,1), ZRADOV(IPFBG(JJPF):IPFBG(JJPF)+7,:), &
     &   KSAT, IOFF, JJPF, NRATIO, &
     &   ZTBCLD(IPFBG(JJPF):IPFBG(JJPF)+7), ZTB(IPFBG(JJPF):IPFBG(JJPF)+7), ZBDRF, &
     &   PEFF_PTOP(JJPF+IDONE,1), PEFF_NE(JJPF+IDONE,1), IPW, ILEV,nstype)
      ENDIF
!
! Alternative derivation of cloud variables from the model
! Use HIRS 8 (window channel)
!
      JCH = IPFBG(JJPF)+7
! Set to clear if clear or if signal too low
      IF ( ZRAD(JCH) .GE. (ZRADCLD(JCH) + 1) ) THEN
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
        IF ( ( ZRAD(JCH) - ZRADOV(JCH,JLEVC(1)) ) .NE. 0. ) THEN
          PEFF_PTOP(JJPF+IDONE,2) = ZTOP
          PEFF_NE(JJPF+IDONE,2) = &
       &  ( ZRAD(JCH) - ZRADCLD(JCH) ) / ( ZRAD(JCH) - ZRADOV(JCH,JLEVC(1)) )
        ELSE
          PEFF_PTOP(JJPF+IDONE,2) = -1.
          PEFF_NE(JJPF+IDONE,2) = -1.
        ENDIF
      ELSE
        PEFF_PTOP(JJPF+IDONE,2) = 1000.
        PEFF_NE(JJPF+IDONE,2) = 0.
      ENDIF
!
! CO2 slicing from the observations
!
      ZBDRF = 0.
      IF (ANY(ZOBS(IPFBG(JJPF):IPFBG(JJPF)+7)>350._JPRB .OR. &
              ZOBS(IPFBG(JJPF):IPFBG(JJPF)+7)<150._JPRB) ) THEN
       WRITE(NULOUT,*) 'BAD OBSERVED CLOUDY RADIANCE', &
                  ZOBS(IPFBG(JJPF):IPFBG(JJPF)+7)
      ELSE
       CALL CO2CLD &
     &  (NFLEVG, ZPAP(JJPF,:), ZCVM(JJPF,:,1), ZRADOV(IPFBG(JJPF):IPFBG(JJPF)+7,:), &
     &   KSAT, IOFF, JJPF, NRATIO, &
     &   ZOBS(IPFBG(JJPF):IPFBG(JJPF)+7), ZTB(IPFBG(JJPF):IPFBG(JJPF)+7), ZBDRF, &
     &   PEFF_PTOP(JJPF+IDONE,3), PEFF_NE(JJPF+IDONE,3), IPW, ILEV,nstype)
      ENDIF
    ENDDO PF_LOOP_CO2
  ENDIF

!*    2.6  Construct output array containing model radiances

  ICHPF=0
  PF_LOOP_RO: DO JJPF=1,IEND
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
      PRADM(JJPF+IDONE,JCH,1)=ZTB(ICHPF)
      PRADM(JJPF+IDONE,JCH,2)=ZTBCLD(ICHPF)
      
!-------------------------------------------------
     IF (KSENSOR == MSENSOR_AIRS) THEN
!     Cloud detection (AIRS-only) using band-ranked channels 
!     Ranking a. level determination (All channels)
      IFOUND=0
      XLEVSAVE=_ZERO_
      XINC=_ZERO_
      
        DO JLEV=NFLEVG,1,-1
         D0=ABS((ZRADOV(ICHPF,JLEV)-ZRAD(ICHPF))/ZRAD(ICHPF))
         IF(IFOUND.EQ.0.AND.D0.GT.0.01_JPRB)THEN
            XLEVSAVE=FLOAT(JLEV)

            IF(JLEV.LT.NFLEVG)THEN
               D1=ABS((ZRADOV(ICHPF,JLEV+1)-ZRAD(ICHPF))/ZRAD(ICHPF))
            ELSE
               D1=_ZERO_ !ESSENTIALLY ASSUME ZERO AT LEVEL NFLEVG+1=SURFACE
            ENDIF

            XINC=(0.01_JPRB-D0)/(D0-D1)
            XLEVEL(JCH)=XLEVSAVE-XINC
!           WRITE(NULOUT,*)'RANK-HRETR:',JJPF,JCH,PRADM(JJPF+IDONE,JCH,1),&
!           &ZRADOV(ICHPF,JLEV),ZRAD(ICHPF),JLEV,XINC,XLEVSAVE-XINC
!            CALL FLUSH(NULOUT)
            IFOUND=1
         ENDIF
        ENDDO
       PRADM(JJPF+IDONE,JCH,3)=XLEVSAVE-XINC
     ENDIF

    ENDDO
   IF (KSENSOR == MSENSOR_AIRS) THEN
    IMETHOD=1  ! USE DIGITAL FILTER FOR NOW (CHI-SQUARED = 2)
    CALL CLOUD_DETECT(IMETHOD,KNCH(JJPF+IDONE),&
                      ICHID(IPFBG(JJPF):IPFBG(JJPF)+KNCH(JJPF+IDONE)),&
                      ZTB(IPFBG(JJPF):IPFBG(JJPF)+KNCH(JJPF+IDONE)),&
                      ZOBS(IPFBG(JJPF):IPFBG(JJPF)+KNCH(JJPF+IDONE)),&
	              XLEVEL(1:KNCH(JJPF+IDONE)),&
		      KCLDFLG(JJPF+IDONE,1:KNCH(JJPF+IDONE)))

!   WRITE(NULOUT,*)'**IN RADTRCLD **' 
!   WRITE(NULOUT,'(40I2)')KCLDFLG(JJPF,1:KNCH(JJPF+IDONE))
!   WRITE(NULOUT,*)'**OR (WITH IDONE) IN RADTRCLD **' 
!   WRITE(NULOUT,'(40I2)')KCLDFLG(JJPF+IDONE,1:KNCH(JJPF+IDONE))
!   CALL FLUSH(NULOUT)
   ENDIF
!-----------------------------------------------------------------------------
  ENDDO PF_LOOP_RO

!*    2.7  Deallocate arrays

  DEALLOCATE(ZCVM,ZRADOV,ZAIT,ZAIS,ZCLDEMIS,ZPAP,ZPAPH,IFAIL)
  DEALLOCATE(ZTAU,ZTBCLD,ZRADCLD)
  
  IDONE=IDONE+IEND
ENDDO PACKET_LOOP

RETURN
END SUBROUTINE RADTRCLD
