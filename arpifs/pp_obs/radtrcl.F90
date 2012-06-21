SUBROUTINE RADTRCL(PZENANG,KSAT,KMXCH,KNCH,PRCH,KDPROF,KPROF,&
                &PTQOSAT,PPSSAT,PTSSAT,PLSSAT,PT2SAT,PH2SAT,PEMIS,&
                &PRADM)

!**** *RADTRCL* - INTERFACE TO TOVS RAD. TRANSFER CODE
!                 INCLUDING CLOUD-RADIATION INTERACTION

!     AUTHOR: TONY McNALLY     DATE  : 90-11-05

!     PURPOSE.
!     -------
!     SET UP REASONABLE CHUNKS OF WORK FOR THE TOVS RADIANCE
!     CALCULATION.
!     THE ROUTINE IS A MODIFIED VERSION OF *RADTR*

!**   INTERFACE.
!**   ---------
!**   *CALL* * RADTRC( )*  (FROM TOVCLR)
!     WHERE PZENANG: Satellite zenith Angle
!           KSAT   : NOAA-sateliite id
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTQOSAT: Model values at TOVS locations, T/Q/O3/CC/CIW/CLW
!           PLSSAT : MODEL SURFACE TYPE
!           PEMIS  : Surface emissivity for each channel
!           PRADM  : Radiances    (output)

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
!     Frederic Chevallier 980815 : Insertion of cloud treatment
!*    ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NLNPF    ,NLSAT    ,NMXTCHU  ,&
                     &NPNAV    ,NPNSAV   ,NPNSSV   ,NPNCV 
USE YOMTVRAD , ONLY : TMINRT   ,TMAXRT   ,QMINRT   ,QMAXRT   ,&
           &O3MINRT  ,O3MAXRT  ,NJPPF    ,NJPNSAT  ,RADPRE 
USE YOMLUN   , ONLY : NULOUT   ,NULERR

IMPLICIT NONE

!*    0.1  Global arrays

INTEGER_M, INTENT(IN) :: KDPROF,KPROF,KSAT,KMXCH
INTEGER_M, INTENT(IN), DIMENSION(KDPROF) ::KNCH
REAL_B, INTENT(IN), DIMENSION(KDPROF,KMXCH) ::PRCH,PEMIS
REAL_B, INTENT(IN), DIMENSION(KDPROF,NLSAT,6) ::PTQOSAT
REAL_B, INTENT(IN), DIMENSION(KDPROF) ::&
         &PPSSAT,PTSSAT,PLSSAT,PT2SAT,PH2SAT,PZENANG
REAL_B, INTENT(OUT), DIMENSION(KDPROF,KMXCH,2) ::PRADM

!*    0.2  Local arrays
INTEGER_M, DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
INTEGER_M, DIMENSION(NJPPF)         :: ISURF
INTEGER_M, DIMENSION(NJPPF,NJPNSAT) :: IFAIL
REAL_B, DIMENSION(NJPPF*NMXTCHU)    :: ZTB,ZRAD,ZRADO,ZTAUSFC,ZEM
REAL_B, DIMENSION(NJPPF*NMXTCHU,NLSAT):: ZTAU
REAL_B, DIMENSION(NJPPF*NMXTCHU,2*NLSAT+2):: ZRADOV
REAL_B, DIMENSION(NLSAT)            :: ZPPRES
REAL_B, DIMENSION(NLSAT,6,NJPPF):: ZPROF
REAL_B, DIMENSION(NPNSAV,NJPPF)     :: ZPROFS
REAL_B, DIMENSION(NPNSSV,NJPPF)     :: ZPROFSS
REAL_B, DIMENSION(NPNCV,NJPPF)      :: ZPROFCV
REAL_B, DIMENSION(6,NJPPF)          :: ZGRODY
REAL_B, DIMENSION(NJPPF)            :: ZANGL,ZANGS,ZANGA,ZANGSA
REAL_B, DIMENSION(NLSAT,3)          :: ZMAXRT,ZMINRT

INTEGER_M :: IPACK,IFIN,IEND,IDONE,ICHPF,INAV,INSAV,INSSV,INCV
INTEGER_M :: JJPACK,JJPF,JCH,JLEV,JF
REAL_B :: ZX

!*         Local variables for cloudy Tbs
REAL_B, DIMENSION(NLSAT,NJPPF*NMXTCHU)    :: ZCLDEMIS
REAL_B, DIMENSION(NLSAT+1,NJPPF*NMXTCHU)  :: ZAIT, ZAIS
REAL_B, DIMENSION(NJPPF*NMXTCHU)          :: ZRADTOT, ZTBCD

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
  IFAIL(:,:)=0

  IF(JJPACK == IPACK) THEN
    IEND=IFIN
  ELSE
    IEND=NJPPF
  ENDIF

!*    2.1  Temperature, WV and O3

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

!*    2.2  CC, CLW, CIW

  DO JF=4,6
    DO JLEV=1,NLSAT
      DO JJPF=1,IEND
        ZX=PTQOSAT(JJPF+IDONE,JLEV,JF)
        ZPROF(JLEV,JF,JJPF)=ZX
      ENDDO
    ENDDO
  ENDDO

!*    2.4  Surface, T2m, q2m, Ts and Ps.
!*         Ozon, cloud pressure and amount, emissivity
!*         Surface indicators and angles

  PF_LOOP_S: DO JJPF=1,IEND

    ZPROFS(1,JJPF)=PT2SAT(JJPF+IDONE)
    ZPROFS(2,JJPF)=PH2SAT(JJPF+IDONE)
    ZPROFS(3,JJPF)=PPSSAT(JJPF+IDONE)/100._JPRB
    ZPROFS(4,JJPF)=_ZERO_ !PUSSAT(JJPF+IDONE)
    ZPROFS(5,JJPF)=_ZERO_ !PVSSAT(JJPF+IDONE)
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

!*    2.5  Set indices of TOVS channels
!*         Perform radtiative transfer calculations

  ICHPF=0
  PF_LOOP_RI: DO JJPF=1,IEND
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
      ICHID(ICHPF)=NINT(PRCH(JJPF+IDONE,JCH))
      IPFID(ICHPF)=JJPF
      ZEM(ICHPF)=PEMIS(JJPF+IDONE,JCH)
    ENDDO
  ENDDO PF_LOOP_RI

  INAV=4
  INSAV=5
  INSSV=1
  INCV=2

  CALL RTTOV2(IEND,NLSAT,INAV,INSAV,INSSV,INCV,&
   &ZPPRES,ZANGL,ZANGA,ZANGS,ZANGSA,ZGRODY,ISURF,KSAT,ICHPF,&
   &ICHID,IPFID,ZPROF(:,1:NPNAV,:),ZPROFS,ZPROFSS,ZPROFCV,&
   &ZEM,IFAIL,ZRAD,ZTB,ZRADOV,&
   &ZRADO,ZTAU,ZTAUSFC)

!*    2.5.2  Computes cloudy brightness temperatures

! cloud emissivity
  CALL EMISCLD( &
   &  NJPPF, NMXTCHU, IEND, NLSAT, &
   &  KSAT, ICHPF, &
   &  ICHID, IPFID, &
   &  ZPROF(:,1,:), ZPROF(:,4,:), ZPROF(:,5,:), ZPROF(:,6,:), ZPPRES, &
   &  ZPROFS(3,:), ISURF, ZANGL, ZCLDEMIS )

! weights of cloudy layers 
  CALL AITOSU &
 & ( NJPPF*NMXTCHU, NJPPF, ICHPF, NLSAT, IPFID, ZPROF(:,4,:), ZCLDEMIS, &
 &   ZAIT, ZAIS )

  DO JCH = 1, ICHPF
! clear sky contribution, without reflection
    ZRADTOT(JCH) = ZRADOV(JCH,2*NLSAT+1) * ZAIT(NLSAT+1,JCH)
! direct upward cloud contribution
    DO JLEV=1,NLSAT
      ZRADTOT(JCH) = ZRADTOT(JCH) + ZAIT(JLEV,JCH) * ZRADOV(JCH,JLEV)
    ENDDO
! contribution of the downwelling reflected clear-sky radiation
    ZRADTOT(JCH) = ZRADTOT(JCH) + &
     &   ZAIS(NLSAT+1,JCH) * ZAIT(NLSAT+1,JCH) &
     &   * ZRADOV(JCH,2*NLSAT+2)
! contribution of the downwelling reflected cloud radiation
     DO JLEV=1,NLSAT
       ZRADTOT(JCH) = ZRADTOT(JCH) + &
     &    ZAIS(JLEV,JCH) * ZAIT(NLSAT+1,JCH) &
     &    * ZRADOV(JCH,NLSAT+JLEV)
        ENDDO

  ENDDO

! converts radiance into brightness temperature
  CALL BRIGV(ZTBCD,ZRADTOT,ICHID,ICHPF,KSAT)

!*    2.6  Construct output array containing model radiances

  ICHPF=0
  PF_LOOP_RO: DO JJPF=1,IEND
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
      PRADM(JJPF+IDONE,JCH,1)=ZTB(ICHPF)
      PRADM(JJPF+IDONE,JCH,2)=ZTBCD(ICHPF)
    ENDDO
  ENDDO PF_LOOP_RO

  IDONE=IDONE+IEND
ENDDO PACKET_LOOP

RETURN
END SUBROUTINE RADTRCL
