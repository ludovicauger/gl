SUBROUTINE RADTRAD(PZENANG,KSAT,KMXCH,KNCH,PRCH,KDPROF,KPROF,&
                   &PTQOSAT ,PPSSAT ,PTSSAT ,        PT2SAT , &
                   &PH2SAT  ,PUSSAT ,PVSSAT ,PEMIS  ,&
                   &PTQOSAT5,PPSSAT5,PTSSAT5,PLSSAT5,PT2SAT5,&
                   &PH2SAT5 ,PUSSAT5,PVSSAT5,PEMIS5 ,PRADM)

!**** *RADTRAD* - INTERFACE TO TOVS RAD. TRANSFER CODE - ADJOINT

!     AUTHOR: TONY MCNALLY     DATE  : 90-11-05

!     PURPOSE.
!     -------
!     SET UP REASONABLE CHUNKS OF WORK FOR THE TOVS RADIANCE
!     CALCULATION.

!**   INTERFACE.
!**   ---------
!**   *CALL* * RADTRAD( )*  (FROM TOVCLR)
!     WHERE PZENANG: Satellite View Angle
!           KSAT   : NOAA-sateliite id
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTQOSAT: Model values at TOVS locations - gradients
!           PTQOSAT5: Model values at TOVS locations - trajectory
!           PLSSAT : MODEL SURFACE TYPE
!           PEMIS5 : Surface emissivity for each channel
!           PRADM  : Radiance gradients    (output)

!**   EXTERNALS
!     ---------
!        RTTOVAD - RT-CODE, ADJOINT

!     MODIFICATIONS
!     -------------
!     Erik Andersson 920304 : DOCTORize and multi-task.
!     Erik Andersson 920818 : New version of RT-code
!     Erik Andersson 921216 : Remove regression extrapolation
!     Erik Andersson 970220 : F90, simplify code.
!     Roger Saunders 970811 : Include ozone, emissivity & cloud as 
!                               variables
!     Erik Andersson 971117 : Add ozone profile input
!     Rose Munro     980108 : Add satellite view angle
!     Rose Munro     980108 : Alter tests on max/min regression prof for new RT
!     Roger Saunders 980821 : Changes for RTTOV5 interfACE
!     -----------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NLNPF    ,NLSAT    ,NMXTCHU  ,&
           &NPNAV    ,NPNSAV   ,NPNSSV   ,NPNCV          
USE YOMTVRAD , ONLY : TMINRT   ,TMAXRT   ,QMINRT   ,QMAXRT,&
           &O3MAXRT  ,O3MINRT  ,NJPPF    ,NJPNSAT  ,RADPRE 
USE YOMLUN   , ONLY : NULOUT   ,NULERR

IMPLICIT NONE

!*    0.1  Global arrays

INTEGER_M, INTENT(IN) :: KDPROF,KPROF,KSAT,KMXCH
INTEGER_M, INTENT(IN), DIMENSION(KDPROF) ::KNCH
REAL_B, INTENT(IN), DIMENSION(KDPROF,KMXCH) ::PRCH,PEMIS5
REAL_B, INTENT(IN),    DIMENSION(KDPROF,NLSAT,3) ::PTQOSAT5
REAL_B, INTENT(INOUT), DIMENSION(KDPROF,NLSAT,3) ::PTQOSAT
REAL_B, INTENT(INOUT), DIMENSION(KDPROF,KMXCH) ::PEMIS
REAL_B, INTENT(IN), DIMENSION(KDPROF) ::&
         &PPSSAT5,PTSSAT5,PLSSAT5,PT2SAT5,PH2SAT5,PUSSAT5,PVSSAT5,PZENANG
REAL_B, INTENT(INOUT), DIMENSION(KDPROF) ::&
         &PPSSAT ,PTSSAT         ,PT2SAT ,PH2SAT ,PUSSAT ,PVSSAT
REAL_B, INTENT(IN), DIMENSION(KDPROF,KMXCH) ::PRADM

!*    0.2  Local arrays

INTEGER_M, DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
INTEGER_M, DIMENSION(NJPPF)         :: ISURF
INTEGER_M, DIMENSION(NJPPF,NJPNSAT) :: IFAIL
REAL_B, DIMENSION(NJPPF*NMXTCHU)    :: ZTB,ZRAD,ZEM5,ZEM
REAL_B, DIMENSION(NLSAT)            :: ZPPRES
REAL_B, DIMENSION(NLSAT,NPNAV,NJPPF):: ZPROF5,ZPROF
REAL_B, DIMENSION(NPNSAV,NJPPF)     :: ZPROFS5,ZPROFS
REAL_B, DIMENSION(NPNSSV,NJPPF)     :: ZPROFSS5,ZPROFSS
REAL_B, DIMENSION(NPNCV,NJPPF)      :: ZPROFCV5,ZPROFCV
REAL_B, DIMENSION(6,NJPPF)          :: ZGRODY
REAL_B, DIMENSION(NJPPF)            :: ZANGL,ZANGS,ZANGA,ZANGSA
REAL_B, DIMENSION(NLSAT,3)          :: ZMAXRT,ZMINRT

INTEGER_M :: IPACK,IFIN,IEND,IDONE,ICHPF,INAV,INSAV,INSSV,INCV,INRAD
INTEGER_M :: JJPACK,JJPF,JCH,JLEV,JF
REAL_B :: ZX5

!*    1.0 Number of packets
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
  ZRAD(:)=_ZERO_

  IF(JJPACK == IPACK) THEN
    IEND=IFIN
  ELSE
    IEND=NJPPF
  ENDIF

!*    2.1  T/Q/O3

  DO JF=1,3
    DO JLEV=1,NLSAT
      DO JJPF=1,IEND
        ZX5=PTQOSAT5(JJPF+IDONE,JLEV,JF)
        IF(ZX5 > ZMAXRT(JLEV,JF)) THEN
          ZPROF5(JLEV,JF,JJPF)=ZMAXRT(JLEV,JF)
        ELSEIF(ZX5 < ZMINRT(JLEV,JF)) THEN
          ZPROF5(JLEV,JF,JJPF)=ZMINRT(JLEV,JF)
        ELSE
          ZPROF5(JLEV,JF,JJPF)=ZX5
        ENDIF
      ENDDO
    ENDDO
  ENDDO

!*    2.3  LWC

  ZPROF5(1:NLSAT,4,1:IEND)=_ZERO_

!*    2.5  Surface, T2m, q2m, Ts and Ps.
!*         Ozon, cloud pressure and amount, emissivity
!*         Surface indicators and angles

  PF_LOOP_S: DO JJPF=1,IEND

    ZPROFS5(1,JJPF)=PT2SAT5(JJPF+IDONE)
    ZPROFS5(2,JJPF)=PH2SAT5(JJPF+IDONE)
    ZPROFS5(3,JJPF)=PPSSAT5(JJPF+IDONE)/100._JPRB
    ZPROFS5(4,JJPF)=PUSSAT5(JJPF+IDONE)
    ZPROFS5(5,JJPF)=PVSSAT5(JJPF+IDONE)
    ZPROFSS5(1,JJPF)=PTSSAT5(JJPF+IDONE)
    ZPROFCV5(1,JJPF)=500._JPRB     ! cloud top pressure
    ZPROFCV5(2,JJPF)=_ZERO_        ! cloud amount

    ZANGL(JJPF)=      PZENANG(JJPF+IDONE)
    ZANGA(JJPF)=      _ZERO_
    ZANGS(JJPF)=      _ZERO_
    ZANGSA(JJPF)=     _ZERO_
    ZGRODY(:,JJPF)=   _ONE_
    IF (PLSSAT5(JJPF+IDONE)  <=  _HALF_)THEN
      ISURF(JJPF)=1
    ELSE
      ISURF(JJPF)=0
    ENDIF
  ENDDO PF_LOOP_S

!*    2.5  Indices of TOVS channels and profiles
!*         Construct input array containing grad(J)-radiance
!*         Perform radiative transfer calculations, adjoint.

  ICHPF=0
  PF_LOOP_RI: DO JJPF=1,IEND
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
      ICHID(ICHPF)=NINT(PRCH(JJPF+IDONE,JCH))
      IPFID(ICHPF)=JJPF
      ZEM5(ICHPF)=PEMIS5(JJPF+IDONE,JCH)
      ZTB(ICHPF)=PRADM(JJPF+IDONE,JCH)
    ENDDO
  ENDDO PF_LOOP_RI

  INAV=4
  INSAV=5
  INSSV=6
  INCV=2
  INRAD=2

  CALL RTTOVAD(IEND,NLSAT,INAV,INSAV,INSSV,INCV,&
   &ZPPRES,ZANGL,ZANGA,ZANGS,ZANGSA,ZGRODY,ISURF,KSAT,ICHPF,ICHID,&
   &IPFID,ZPROF,ZPROFS,ZPROFSS,ZPROFCV,ZEM,ZPROF5,&
   &ZPROFS5,ZPROFSS5,ZPROFCV5,ZEM5,ZRAD,ZTB,INRAD,IFAIL)

!*    2.6  T/Q/O3 gradient

  DO JF=1,3
    DO JLEV=1,NLSAT
      DO JJPF=1,IEND
        ZX5=PTQOSAT5(JJPF+IDONE,JLEV,JF)
        IF(ZX5 > ZMAXRT(JLEV,JF)) THEN
!         Do nothing
        ELSEIF(ZX5 < ZMINRT(JLEV,JF)) THEN
!         Do nothing
        ELSE
          PTQOSAT(JJPF+IDONE,JLEV,JF)=PTQOSAT(JJPF+IDONE,JLEV,JF)&
                                   & +ZPROF(JLEV,JF,JJPF)
        ENDIF
      ENDDO
    ENDDO
  ENDDO

!*    2.3  Surface, T2m, q2m, Ts, Ps, u, and v.
!*         cloud pressure and amount, emissivity
!*         Surface indicators and angles

  PF_LOOP_SG: DO JJPF=1,IEND
    PT2SAT(JJPF+IDONE)=PT2SAT(JJPF+IDONE)+ZPROFS(1,JJPF)
    PH2SAT(JJPF+IDONE)=PH2SAT(JJPF+IDONE)+ZPROFS(2,JJPF)
    PPSSAT(JJPF+IDONE)=PPSSAT(JJPF+IDONE)+ZPROFS(3,JJPF)/100._JPRB
    PTSSAT(JJPF+IDONE)=PTSSAT(JJPF+IDONE)+ZPROFSS(1,JJPF)
    PUSSAT(JJPF+IDONE)=PUSSAT(JJPF+IDONE)+ZPROFS(4,JJPF)
    PVSSAT(JJPF+IDONE)=PVSSAT(JJPF+IDONE)+ZPROFS(5,JJPF)
  ENDDO PF_LOOP_SG

  ICHPF=0
  PF_LOOP_EG: DO JJPF=1,IEND
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
      PEMIS(JJPF+IDONE,JCH) = PEMIS(JJPF+IDONE,JCH)+ZEM(ICHPF)
    ENDDO
  ENDDO PF_LOOP_EG

  IDONE=IDONE+IEND
ENDDO PACKET_LOOP

RETURN
END SUBROUTINE RADTRAD
