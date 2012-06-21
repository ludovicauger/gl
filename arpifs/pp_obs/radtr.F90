SUBROUTINE RADTR(&
 &PLASAT,PLOSAT,PZENANG,KTIMOB &
&,KSAT,KNCH,PRCH &
&,KDPROF,KPROF &
&,PTSAT,PHUSAT,PO3SAT,PPSSAT,PTSSAT,PORSAT,PLSSAT &
&,PALSAT,PSNSAT,PWSSAT,PT2SAT,PH2SAT &
&,PEMIS,POZON,PCLDP,PCLDA &
&,PRADM)

!**** *RADTR* - INTERFACE TO TOVS RAD. TRANSFER CODE

!     AUTHOR: TONY MCNALLY     DATE  : 90-11-05

!     PURPOSE.
!     -------
!     SET UP REASONABLE CHUNKS OF WORK FOR THE TOVS RADIANCE
!     CALCULATION.
!     EXTRAPOLATE PROFILES ABOVE TOP OF MODEL IF REQUIRED.
!     CALL THE RT-CODE.

!**   INTERFACE.
!**   ---------
!**   *CALL* * RADTR( )*  (FROM TOVCLR)
!     WHERE PLASAT : Latitude (Not used)
!           PLOSAT : Longitude (Not used)
!          PZENANG : Satellite zenith Angle
!           KTIMOB : Time (Not used)
!           KSAT   : NOAA-sateliite id
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTSAT(etc) : Model values at TOVS locations, T/Q/O3
!           PLSSAT : MODEL SURFACE TYPE
!           PEMIS  : Surface emissivity for each channel
!           POZON  : Total column ozone
!           PCLDP  : Cloud top pressure
!           PCLDA  : Cloud amount
!           PRADM  : Radiances    (output)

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
!*    ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NLNPF    ,NLSAT    ,NMXTCH   ,NMXTCHU,&
                      &NPNAV    ,NPNSAV   ,NPNSSV   ,NPNCV 

USE YOMTVRAD , ONLY : TMINRT   ,TMAXRT   ,&
                      &QMINRT   ,QMAXRT   ,&
                      &O3MINRT  ,O3MAXRT  ,NJPPF    ,NJPNSAT,&
                      &RADPRE 
USE YOMLUN   , ONLY : NULOUT   ,NULERR


IMPLICIT NONE


!*    0.1  Global arrays

INTEGER_M, INTENT(IN) :: KDPROF,KPROF,KSAT
INTEGER_M, INTENT(IN), DIMENSION(KDPROF) ::KNCH,KTIMOB
REAL_B, INTENT(IN), DIMENSION(KDPROF,NMXTCH) ::PRCH,PEMIS
REAL_B, INTENT(IN), DIMENSION(KDPROF,NLSAT) ::PTSAT,PHUSAT,PO3SAT
REAL_B, INTENT(IN), DIMENSION(KDPROF) ::&
         &PPSSAT,PTSSAT,PLSSAT,PT2SAT,PH2SAT &
        &,POZON,PCLDP,PCLDA,PZENANG &
        &,PALSAT,PLASAT,PLOSAT,PORSAT,PSNSAT,PWSSAT
REAL_B, INTENT(OUT), DIMENSION(KDPROF,NMXTCH) ::PRADM

!*    0.2  Local arrays
INTEGER_M, DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
INTEGER_M, DIMENSION(NJPPF)         :: ISURF
INTEGER_M, DIMENSION(NJPPF,NJPNSAT) :: IFAIL
REAL_B, DIMENSION(NJPPF*NMXTCHU)    :: ZTB,ZRAD,ZRADO,ZTAUSFC,ZEM
REAL_B, DIMENSION(NJPPF*NMXTCHU,NLSAT) :: ZRADOV,ZTAU
REAL_B, DIMENSION(NLSAT)            :: ZPPRES
REAL_B, DIMENSION(NLSAT,NPNAV,NJPPF):: ZPROF
REAL_B, DIMENSION(NPNSAV,NJPPF)     :: ZPROFS
REAL_B, DIMENSION(NPNSSV,NJPPF)     :: ZPROFSS
REAL_B, DIMENSION(NPNCV,NJPPF)      :: ZPROFCV
REAL_B, DIMENSION(6,NJPPF)          :: ZGRODY
REAL_B, DIMENSION(NJPPF)            :: ZANGL,ZANGS,ZANGA,ZANGSA

INTEGER_M :: IPACK,IFIN,IEND,IDONE,IEL,INH,ICHPF &
       &,JJPACK,J,JJPF,JCH,JOFF,JN,ILEV
INTEGER_M :: INAV,INSAV,INSSV,INCV,INPF,ILENPF
REAL_B :: ZT,ZQ,ZLOGQ,ZO3
INTEGER_M :: I,IPROF

!*    1.0  Number of packets
!*    ------------------------------------------------------------------

IPACK=KPROF/NJPPF+1
IFIN=MOD(KPROF,NJPPF)
IF(IFIN == 0) THEN
  IPACK=IPACK-1
  IFIN=NJPPF
ENDIF

!*    2.0  Make packets, Call RT-code.
!*    ------------------------------------------------------------------

IDONE=0
PACKET_LOOP: DO JJPACK=1,IPACK
  ISURF(:)=0
  IFAIL(:,:)=0
  ZPROF(:,:,:)=_ZERO_
  ZPROFS(:,:)=_ZERO_
  ZPROFCV(:,:)=_ZERO_
  ZPROFSS(:,:)=_ZERO_
  ICHID(:)=_ZERO_
  IPFID(:)=_ZERO_
  ZTB(:)=_ZERO_
  ZRAD(:)=_ZERO_
  ZTAUSFC(:)=_ZERO_
  ZTAU(:,:)=_ZERO_

  IF(JJPACK == IPACK) THEN
    IEND=IFIN
  ELSE
    IEND=NJPPF
  ENDIF

!*    2.0  Pressure Pa--> hPa

  ZPPRES(:)=RADPRE(:)/100._JPRB

!*    2.1  Temperature K

  T_LOOP: DO J=1,NLSAT
    PF_LOOP_T: DO JJPF=1,IEND
      ZT=PTSAT(JJPF+IDONE,J)
      IF(ZT > TMAXRT(J)) THEN
        ZPROF(J,1,JJPF)=TMAXRT(J)
      ELSEIF(ZT < TMINRT(J)) THEN
        ZPROF(J,1,JJPF)=TMINRT(J)
      ELSE
        ZPROF(J,1,JJPF)=ZT
      ENDIF
    ENDDO PF_LOOP_T
  ENDDO T_LOOP

!*    2.2  Q Kg/Kg

  Q_LOOP: DO J=1,NLSAT
    PF_LOOP_Q: DO JJPF=1,IEND
      ZQ=PHUSAT(JJPF+IDONE,J)
      IF(ZQ > QMAXRT(J)) THEN
        ZPROF(J,2,JJPF)=QMAXRT(J)
      ELSEIF(ZQ < QMINRT(J)) THEN
        ZPROF(J,2,JJPF)=QMINRT(J)
      ELSE
        ZPROF(J,2,JJPF)=ZQ
      ENDIF
    ENDDO PF_LOOP_Q
  ENDDO Q_LOOP

!*    2.3  O3 Kg/Kg

  O3_LOOP: DO J=1,NLSAT
    PF_LOOP_O3: DO JJPF=1,IEND
      ZO3=PO3SAT(JJPF+IDONE,J)
      IF(ZO3 > O3MAXRT(J)) THEN
        ZPROF(J,3,JJPF)=O3MAXRT(J)
      ELSEIF(ZO3 < O3MINRT(J)) THEN
        ZPROF(J,3,JJPF)=O3MINRT(J)
      ELSE
        ZPROF(J,3,JJPF)=ZO3
      ENDIF
    ENDDO PF_LOOP_O3
  ENDDO O3_LOOP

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
    IF (PLSSAT(JJPF+IDONE)  <=  _HALF_)THEN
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
  INPF=IEND
  ILENPF=NLSAT

  CALL RTTOV(INPF,ILENPF,INAV,INSAV,INSSV,INCV,&
   &ZPPRES,ZANGL,ZANGA,ZANGS,ZANGSA,ZGRODY,ISURF,KSAT,ICHPF,&
   &ICHID,IPFID,ZPROF,ZPROFS,ZPROFSS,ZPROFCV,&
   &ZEM,IFAIL,ZRAD,ZTB,ZRADOV,&
   &ZRADO,ZTAU,ZTAUSFC)

!*    2.6  Construct output array containing model radiances

  ICHPF=0
  PF_LOOP_RO: DO JJPF=1,IEND
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHPF=ICHPF+1
      PRADM(JJPF+IDONE,JCH)=ZTB(ICHPF)
    ENDDO
  ENDDO PF_LOOP_RO

  IDONE=IDONE+IEND
ENDDO PACKET_LOOP

!*    3.0  Return
!*    ------------------------------------------------------------------

RETURN
END SUBROUTINE RADTR
