MODULE INTDYN_MOD

! Purpose :
! -------
!    To define and compute pointers and logical conditions used when
!    computing local quantities in the dynamics.
!    Allows to use some global structures under CPG and CALL_SL
!    (and also their TL and AD).

! Interface :
! ---------
!    Empty.

! External :
! --------
!    None.

! Method :
! ------
!    See Documentation.

! Reference :
! ---------

! Author :
! ------
!    K. YESSAD (CNRM/GMAP)

! Modifications :
! -------------
! Original : January 2011
! S. Malardel Nov 2013: pointers for COMAD weights
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LNHDYN
USE YOMDYNA  , ONLY : LVSPLIP
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YOMDYN   , ONLY : JPSLDIMK ,NSLDIMK

IMPLICIT NONE
SAVE

!=============================================================================

!      1.    TYPE DEFINITIONS
!            ----------------

!      1.01  Type TYXB: pointers for output of GPXYB.

! ky: M_RPREF for "1/(full level pressure)" could be later added to this structure
TYPE TXYB
INTEGER(KIND=JPIM) :: M_DELP        ! pressure depths at full levels
INTEGER(KIND=JPIM) :: M_RDELP       ! 1/(pressure depths) at full levels
INTEGER(KIND=JPIM) :: M_LNPR        ! "delta = depth of log(pressure)" at full levels
INTEGER(KIND=JPIM) :: M_ALPH        ! "alpha" at full levels
INTEGER(KIND=JPIM) :: M_RTGR        ! ratio "rtgr": grad(pressure)/pressure = "rtgr" grad(pressure_surf)
INTEGER(KIND=JPIM) :: M_RPRE        ! 1/(half level pressure)
INTEGER(KIND=JPIM) :: M_RPP         ! 1/(pressure(lbar)*pressure(lbar-1)), where lbar=half level
INTEGER(KIND=JPIM) :: NDIM          ! total number of fields allocated
END TYPE TXYB

!      1.02  Type TXYBDER: pointers for output of GPGRXYB.

TYPE TXYBDER
INTEGER(KIND=JPIM) :: M_LNPRL       ! zonal derivative of grad(delta) at full levels
INTEGER(KIND=JPIM) :: M_LNPRM       ! meridian derivative of grad(delta) at full levels
INTEGER(KIND=JPIM) :: M_ALPHL       ! zonal derivative of grad(alpha) at full levels
INTEGER(KIND=JPIM) :: M_ALPHM       ! meridian derivative of grad(alpha) at full levels
INTEGER(KIND=JPIM) :: M_ALPHPLL     ! zonal derivative of grad(alpha + log prehyd) at full levels
INTEGER(KIND=JPIM) :: M_ALPHPLM     ! meridian derivative of grad(alpha + log prehyd) at full levels
INTEGER(KIND=JPIM) :: M_COEFD       ! coefficient to compute grad(delta)
INTEGER(KIND=JPIM) :: M_COEFA       ! coefficient to compute grad(alpha)
INTEGER(KIND=JPIM) :: M_COEFAPL     ! coefficient to compute grad(alpha + log prehyd)
INTEGER(KIND=JPIM) :: NDIM          ! total number of fields allocated
END TYPE TXYBDER

!      1.03  Type TRCP: pointers for output of GPRCP.

TYPE TRCP
INTEGER(KIND=JPIM) :: M_CP          ! "Cp" at full levels
INTEGER(KIND=JPIM) :: M_R           ! "R" at full levels
INTEGER(KIND=JPIM) :: M_KAP         ! "Kap = R/Cp" at full levels
INTEGER(KIND=JPIM) :: NDIM          ! total number of fields allocated
END TYPE TRCP

!      1.04  Type TVERCOR: pointers for output of GPVC.. routines (option LVERCOR=T).

TYPE TVERCOR
INTEGER(KIND=JPIM) :: M_VCRSSAF     ! "rs/a" at full levels
INTEGER(KIND=JPIM) :: M_VCRSSAH     ! "rs/a" at half levels
INTEGER(KIND=JPIM) :: M_VCASRSF     ! "a/rs" at full levels
INTEGER(KIND=JPIM) :: M_VCASRSH     ! "a/rs" at half levels
INTEGER(KIND=JPIM) :: M_VCRSSAFL    ! zonal derivative of "rs/a" at full levels
INTEGER(KIND=JPIM) :: M_VCRSSAFM    ! meridian derivative of "rs/a" at full levels
INTEGER(KIND=JPIM) :: NDIM          ! total number of fields allocated
END TYPE TVERCOR

!      1.05  Type TNHPRE: pointers for output of GNHPRE, GNHPREH, GNHGRPRE.

! ??? expected to be coded later
!     attributes: at least NHPREF, NHPREH, RNHPPI, QCHAL, QCHAM

!      1.06  Type TWSDLR: pointers for output of GNHDLR and GNHGRDLR.

! ??? expected to be coded later, to replace current par_dlr

!      1.07  Type TGEO: pointers for output of GPGEO and GPGRGEO.

! ??? expected to be coded later
!     attributes: at least PHIH, PHIF, PHIHL, PHIHM, PHIFL, PHIFM

!      1.08  Type TCTY: pointers for output of GPCTY.

TYPE TCTY
INTEGER(KIND=JPIM) :: M_EVEL        ! etadot (d prehyd / d eta)
INTEGER(KIND=JPIM) :: M_VVEL        ! omega / prehyd
INTEGER(KIND=JPIM) :: M_PSDIV       ! vertical integral of divergence without the "lrubc" contrib
INTEGER(KIND=JPIM) :: M_PSDVBC      ! vertical integral of divergence with the "lrubc" contrib
INTEGER(KIND=JPIM) :: M_DIVDP       ! thin layer eqns: grad(vec(V) * (Delta prehyd))
                                    ! lvercor=T: "grad((rs/a)*vec(V)*(Delta prehyd))"
                                    ! lrwsdlr=T: "(a/r) grad((a/r)*vec(V)*(Delta presim))"
                                    !  "grad" is the semi-reduced gradient ((r/a)nabla).
INTEGER(KIND=JPIM) :: NDIM          ! total number of fields allocated
END TYPE TCTY

!      1.09  Type THWIND: pointers for half-level horizontal wind.

TYPE THWIND
INTEGER(KIND=JPIM) :: M_UH          ! U-wind at half levels
INTEGER(KIND=JPIM) :: M_VH          ! V-wind at half levels
INTEGER(KIND=JPIM) :: M_WWI         ! weights to compute half levels winds
INTEGER(KIND=JPIM) :: NDIM          ! total number of fields allocated
END TYPE THWIND

!      1.10  Types TTND: pointer for Lagrangian adiabatic tendencies.

TYPE TTND
INTEGER(KIND=JPIM) :: M_TNDU        ! tendency for U-wind equation
INTEGER(KIND=JPIM) :: M_TNDV        ! tendency for V-wind equation
INTEGER(KIND=JPIM) :: M_TNDU_NOC    ! tendency for U-wind equation without Coriolis term
INTEGER(KIND=JPIM) :: M_TNDV_NOC    ! tendency for V-wind equation without Coriolis term
INTEGER(KIND=JPIM) :: M_TNDASRU     ! tendency for (a/r)*U-wind equation
INTEGER(KIND=JPIM) :: M_TNDASRV     ! tendency for (a/r)*V-wind equation
INTEGER(KIND=JPIM) :: M_TNDT        ! tendency for temperature
INTEGER(KIND=JPIM) :: M_TNDPD       ! tendency for pressure departure variable
INTEGER(KIND=JPIM) :: M_TNDVD       ! tendency for vertical divergence variable
INTEGER(KIND=JPIM) :: M_TNDGW       ! tendency for Gw
INTEGER(KIND=JPIM) :: NDIM          ! total number of fields allocated
END TYPE TTND

!      1.11  Types TLSCAW and TRSCAW: pointers for interpolation weights computed in the SL scheme.

! Linear weights:
TYPE TLSCAW
INTEGER(KIND=JPIM) :: M_WDLO        ! distances for horizontal linear interpolations in longitude
INTEGER(KIND=JPIM) :: M_WDLAT       ! distance for horizontal linear interpolations in latitude
INTEGER(KIND=JPIM) :: M_WDVER       ! distance for vertical linear interpolation
INTEGER(KIND=JPIM) :: M_WDLOMAD     ! WDLO for LCOMADH
INTEGER(KIND=JPIM) :: M_WDLAMAD     ! WDLAT for LCOMADH
INTEGER(KIND=JPIM) :: M_WDVERMAD    ! WDVER for LCOMADV
INTEGER(KIND=JPIM) :: NDIM          ! total number of fields allocated
END TYPE TLSCAW

! Other weights:
TYPE TRSCAW
INTEGER(KIND=JPIM) :: M_WCLO(JPSLDIMK)     ! weights for horizontal cubic interpolations in longitude
INTEGER(KIND=JPIM) :: M_WCLA(JPSLDIMK)     ! weights for horizontal cubic interpolations in latitude
INTEGER(KIND=JPIM) :: M_WVINTW             ! vertical cubic interpolation weights
INTEGER(KIND=JPIM) :: M_WCLOSLD(JPSLDIMK)  ! cf. WCLO but for SLHD case
INTEGER(KIND=JPIM) :: M_WCLASLD(JPSLDIMK)  ! cf. WCLA but for SLHD case
INTEGER(KIND=JPIM) :: M_WVINTWSLD          ! cf. WVINTW but for SLHD case
INTEGER(KIND=JPIM) :: M_WCLOMAD(JPSLDIMK)  ! cf. WCLO but for COMAD case
INTEGER(KIND=JPIM) :: M_WCLAMAD(JPSLDIMK)  ! cf. WCLA but for COMAD case
INTEGER(KIND=JPIM) :: M_WVINTWMAD          ! cf. WVINTW but for COMAD case
INTEGER(KIND=JPIM) :: M_WVINTWS            ! vertical spline interpolation weights
INTEGER(KIND=JPIM) :: M_WVDERW             ! weights to compute vertical derivatives (Hermite cubic vertical interpolation)
INTEGER(KIND=JPIM) :: M_WHVW               ! Hermite vertical cubic interpolation weights
INTEGER(KIND=JPIM) :: NDIM                 ! total number of fields allocated
END TYPE TRSCAW

!      1.12  Types TSCO and TCCO: pointers for coordinates computed in the SL scheme.

TYPE TSCO
! spherical geometry:
!   cos(Longitude-Longitude(grid-point))*cos(Latitude) of the interpolation
!   point (geographical longitude and latitude).
! plane projection: x - coordinate (fractional system).
INTEGER(KIND=JPIM) :: M_COSCO
! spherical geometry:
!   sin(Longitude-Longitude(grid-point))*cos(Latitude) of the interpolation
!   point (geographical longitude and latitude).
! plane projection: y - coordinate (fractional system).
INTEGER(KIND=JPIM) :: M_SINCO
! sine of the interpolation point geographical latitude.
INTEGER(KIND=JPIM) :: M_SINLA
! cosine of the geographical angle between the interpolation point
! and the grid-point.
INTEGER(KIND=JPIM) :: M_COPHI
! total number of fields allocated.
INTEGER(KIND=JPIM) :: NDIM
END TYPE TSCO

TYPE TCCO
INTEGER(KIND=JPIM) :: M_RLON ! computational sphere longitude of interpolation point
INTEGER(KIND=JPIM) :: M_RLAT ! computational sphere latitude of interpolation point
INTEGER(KIND=JPIM) :: M_RQX  ! first element of the wind displacement matrix (p,q)
INTEGER(KIND=JPIM) :: M_RQY  ! second element of the wind displacement matrix (p,q)
INTEGER(KIND=JPIM) :: NDIM   ! total number of fields allocated
END TYPE TCCO

!      1.13  Type TGMVT: pointers for GMV trajectory under CPG5_GP.

TYPE TGMVT
INTEGER(KIND=JPIM) :: M_U      ! U-component of horizontal wind
INTEGER(KIND=JPIM) :: M_V      ! V-component of horizontal wind
INTEGER(KIND=JPIM) :: M_T      ! temperature
INTEGER(KIND=JPIM) :: M_DIV    ! horizontal divergence
INTEGER(KIND=JPIM) :: M_SPD    ! pressure departure variable
INTEGER(KIND=JPIM) :: M_SVD    ! vertical divergence variable
INTEGER(KIND=JPIM) :: NDIM     ! total number of fields allocated
END TYPE TGMVT

!      1.14  Type TGFLT: pointers for GFL trajectory under CPG5_GP.

TYPE TGFLT
INTEGER(KIND=JPIM) :: M_Q      ! specific humidity
INTEGER(KIND=JPIM) :: M_L      ! liquid water
INTEGER(KIND=JPIM) :: M_I      ! ice
INTEGER(KIND=JPIM) :: NDIM     ! total number of fields allocated
END TYPE TGFLT

!      1.15  other possible structures to be introduced later:
!            * TRT (RT,RTL,RTM)

!=============================================================================

!      2.    DECLARATIONS
!            ------------

!      2.01  Type TYXB.

TYPE(TXYB) :: YYTXYB0         ! at t
TYPE(TXYB) :: YYTXYB5         ! at t (trajectory)
TYPE(TXYB) :: YYTXYB9         ! at t-dt
TYPE(TXYB) :: YYTXYB95        ! at t-dt (trajectory)
TYPE(TXYB) :: YYTXYB0_PHY     ! output of MF_PHYS_PREP at t
TYPE(TXYB) :: YYTXYB9_PHY     ! output of MF_PHYS_PREP at t-dt
TYPE(TXYB) :: YYTXYBPP        ! for POS
! ky: YYTXYB: may be introduced later in GPXYB, GPGRXYB, GPCTY, GPGRP, GNHDLRB too
TYPE(TXYB) :: YYTXYB          ! for GP.. routines
TYPE(TXYB) :: YYTXYBT         ! for GP.. routines (trajectory)

!      2.02  Type TXYBDER.

TYPE(TXYBDER) :: YYTXYBDER0   ! at t
TYPE(TXYBDER) :: YYTXYBDER5   ! at t (trajectory)
TYPE(TXYBDER) :: YYTXYBDERPP  ! for POS
TYPE(TXYBDER) :: YYTXYBDER    ! for GP.. routines
TYPE(TXYBDER) :: YYTXYBDERT   ! for GP.. routines (trajectory)

!      2.03  Type TRCP:

TYPE(TRCP) :: YYTRCP0   ! at t
TYPE(TRCP) :: YYTRCP5   ! at t (trajectory)
TYPE(TRCP) :: YYTRCP9   ! at t-dt
TYPE(TRCP) :: YYTRCP95  ! at t-dt (trajectory)

!      2.04  Type TVERCOR.

TYPE(TVERCOR) :: YYTVC0       ! at t
TYPE(TVERCOR) :: YYTVC1       ! at t+dt
TYPE(TVERCOR) :: YYTVCPP      ! for POS
TYPE(TVERCOR) :: YYTVC        ! for GP.. routines

!      2.05  Type TNHPRE.

! ??? expected to be coded later

!      2.06  Type TWSDLR.

! ??? expected to be coded later

!      2.07  Type TGEO.

! ??? expected to be coded later

!      2.08  Type TCTY.

TYPE(TCTY) :: YYTCTY0        ! at t
TYPE(TCTY) :: YYTCTY5        ! at t (trajectory)
TYPE(TCTY) :: YYTCTYPP       ! for POS
TYPE(TCTY) :: YYTCTY         ! for GP.. routines

!      2.09  Type THWIND.

TYPE(THWIND) :: YYTHW0       ! at t
TYPE(THWIND) :: YYTHW9       ! at t-dt
TYPE(THWIND) :: YYTHW5       ! at t (trajectory)
TYPE(THWIND) :: YYTHW95      ! at t-dt (trajectory)
TYPE(THWIND) :: YYTHWPP      ! for POS
TYPE(THWIND) :: YYTHW        ! for GP.. routines

!      2.10  Type TTND.

TYPE(TTND) :: YYTTND

!      2.11  Types TLSCAW and TRSCAW.

TYPE(TLSCAW) :: YYTLSCAW       ! at full levels
TYPE(TLSCAW) :: YYTLSCAWH      ! at half levels
TYPE(TRSCAW) :: YYTRSCAW       ! at full levels
TYPE(TRSCAW) :: YYTRSCAWH      ! at half levels

!      2.12  Types TSCO and TCCO.

TYPE(TSCO) :: YYTSCO
TYPE(TCCO) :: YYTCCO

!      2.13  Type TGMVT.

TYPE(TGMVT) :: YYTGMVT95

!      2.14  Type TGFLT.

TYPE(TGFLT) :: YYTGFLT95

!=============================================================================

CONTAINS

!      3.    SET-UP

!      3.00  General set-up.

SUBROUTINE SUINTDYNSL

!--------------------------------------------------------------------------
! Sets-up internal dynamics structures used under CALL_SL
! Must be called after SUGFL3.
!--------------------------------------------------------------------------

!--------------------------------------------------------------------------

LOGICAL :: LLHVI,LLVINTWS
INTEGER(KIND=JPIM) :: JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUINTDYNSL',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

! Types TLSCAW and TRSCAW:
CALL SUPTR_TLSCAW(YYTLSCAW)
CALL SUPTR_TLSCAW(YYTLSCAWH)
LLHVI=.FALSE.
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%CSLINT == 'LAIHVT      ' .OR. &
     & YGFLC(JGFL)%CSLINT == 'LAIHVTQM    ' .OR. &
     & YGFLC(JGFL)%CSLINT == 'LAIHVTQMH   ' ) THEN
    LLHVI=.TRUE.
  ENDIF
ENDDO
LLVINTWS=LVSPLIP
CALL SUPTR_TRSCAW(NSLDIMK,LLVINTWS,LLHVI,YYTRSCAW)
CALL SUPTR_TRSCAW(NSLDIMK,.FALSE.,.FALSE.,YYTRSCAWH)

! Types TSCO and TCCO:
CALL SUPTR_TSCO(YYTSCO)
CALL SUPTR_TCCO(YYTCCO)

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUINTDYNSL',1,ZHOOK_HANDLE)
END SUBROUTINE SUINTDYNSL

SUBROUTINE SUINTDYN

!--------------------------------------------------------------------------
! Sets-up internal dynamics structures
! Must be called before SUSTA and more generally before the first call to GPHPRE.
!--------------------------------------------------------------------------

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUINTDYN',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

! Type TYXB variables:
CALL SUPTR_TXYB(.TRUE.,YYTXYB0)
CALL SUPTR_TXYB(.TRUE.,YYTXYB5)
CALL SUPTR_TXYB(.TRUE.,YYTXYB9)
CALL SUPTR_TXYB(.TRUE.,YYTXYB95)
CALL SUPTR_TXYB(.FALSE.,YYTXYB0_PHY)
CALL SUPTR_TXYB(.FALSE.,YYTXYB9_PHY)
CALL SUPTR_TXYB(.TRUE.,YYTXYBPP)
CALL SUPTR_TXYB(.TRUE.,YYTXYB)
CALL SUPTR_TXYB(.TRUE.,YYTXYBT)

! Type TXYBDER variables:
CALL SUPTR_TXYBDER(.FALSE.,YYTXYBDER0)
CALL SUPTR_TXYBDER(.TRUE.,YYTXYBDER5)
CALL SUPTR_TXYBDER(.FALSE.,YYTXYBDERPP)
CALL SUPTR_TXYBDER(.TRUE.,YYTXYBDER)
CALL SUPTR_TXYBDER(.TRUE.,YYTXYBDERT)

! Type TRCP variables:
CALL SUPTR_TRCP(YYTRCP0)
CALL SUPTR_TRCP(YYTRCP5)
CALL SUPTR_TRCP(YYTRCP9)
CALL SUPTR_TRCP(YYTRCP95)

! Type TVERCOR:
CALL SUPTR_TVERCOR(YYTVC0)
CALL SUPTR_TVERCOR(YYTVC1)
CALL SUPTR_TVERCOR(YYTVCPP)
CALL SUPTR_TVERCOR(YYTVC)

! Type TNHPRE:
! ??? expected to be coded later

! Type TWSDLR:
! ??? expected to be coded later

! Type TGEO:
! ??? expected to be coded later

! Type TCTY:
CALL SUPTR_TCTY(YYTCTY0)
CALL SUPTR_TCTY(YYTCTY5)
CALL SUPTR_TCTY(YYTCTYPP)
CALL SUPTR_TCTY(YYTCTY)

! Type THWIND:
CALL SUPTR_THWIND(YYTHW0)
CALL SUPTR_THWIND(YYTHW9)
CALL SUPTR_THWIND(YYTHW5)
CALL SUPTR_THWIND(YYTHW95)
CALL SUPTR_THWIND(YYTHWPP)
CALL SUPTR_THWIND(YYTHW)

! Type TTND:
CALL SUPTR_TTND(YYTTND)

! Type TGMVT:
CALL SUPTR_TGMVT(YYTGMVT95)

! Type TGFLT:
CALL SUPTR_TGFLT(YYTGFLT95)

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUINTDYN',1,ZHOOK_HANDLE)
END SUBROUTINE SUINTDYN

!      3.01  Set-up for type TYXB.

SUBROUTINE SUPTR_TXYB(LD,YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TXYB structure

! LD       : T if RTGR, RPRE, RPP are active
! YD       : contains pointers.
!--------------------------------------------------------------------------

LOGICAL,                 INTENT(IN)    :: LD
TYPE(TXYB),              INTENT(OUT)   :: YD

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TXYB',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

IF (LD) THEN
  YD%M_DELP=1
  YD%M_RDELP=2
  YD%M_LNPR=3
  YD%M_ALPH=4
  YD%M_RTGR=5
  YD%M_RPRE=6
  YD%M_RPP=7
  YD%NDIM=7
ELSE
  YD%M_DELP=1
  YD%M_RDELP=2
  YD%M_LNPR=3
  YD%M_ALPH=4
  YD%M_RTGR=1
  YD%M_RPRE=1
  YD%M_RPP=1
  YD%NDIM=4
ENDIF

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TXYB',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TXYB

!      3.02  Set-up for type TXYBDER.

SUBROUTINE SUPTR_TXYBDER(LD,YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TXYBDER structure

! LD       : T if COEFD, COEFA, COEFAPL are active
! YD       : contains pointers.
!--------------------------------------------------------------------------

LOGICAL,                 INTENT(IN)    :: LD
TYPE(TXYBDER),           INTENT(OUT)   :: YD 

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TXYBDER',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

IF (LD) THEN
  YD%M_LNPRL=1
  YD%M_LNPRM=2
  YD%M_ALPHL=3
  YD%M_ALPHM=4
  YD%M_ALPHPLL=5
  YD%M_ALPHPLM=6
  YD%M_COEFD=7
  YD%M_COEFA=8
  YD%M_COEFAPL=9
  YD%NDIM=9
ELSE
  YD%M_LNPRL=1
  YD%M_LNPRM=2
  YD%M_ALPHL=3
  YD%M_ALPHM=4
  YD%M_ALPHPLL=5
  YD%M_ALPHPLM=6
  YD%M_COEFD=1
  YD%M_COEFA=1
  YD%M_COEFAPL=1
  YD%NDIM=6
ENDIF

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TXYBDER',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TXYBDER

!      3.03  Set-up for type TRCP.

SUBROUTINE SUPTR_TRCP(YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TRCP structure

! YD       : contains pointers.
!--------------------------------------------------------------------------

TYPE(TRCP),              INTENT(OUT)   :: YD 

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TRCP',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

YD%M_CP=1
YD%M_R=2
YD%M_KAP=3
YD%NDIM=3

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TRCP',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TRCP

!      3.04  Set-up for type TVERCOR.

SUBROUTINE SUPTR_TVERCOR(YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TVERCOR structure

! YD       : contains pointers.
!--------------------------------------------------------------------------

TYPE(TVERCOR),              INTENT(OUT)   :: YD

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TVERCOR',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

YD%M_VCRSSAF=1
YD%M_VCRSSAH=2
YD%M_VCASRSF=3
YD%M_VCASRSH=4
YD%M_VCRSSAFL=5
YD%M_VCRSSAFM=6
YD%NDIM=6

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TVERCOR',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TVERCOR

!      3.05  Set-up for type TNHPRE.
! ??? expected to be coded later

!      3.06  Set-up for type TWSDLR.

! ??? expected to be coded later

!      3.07  Set-up for type TGEO.
! ??? expected to be coded later

!      3.08  Set-up for type TCTY.

SUBROUTINE SUPTR_TCTY(YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TCTY structure

! YD       : contains pointers.
!--------------------------------------------------------------------------

TYPE(TCTY),              INTENT(OUT)   :: YD 

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TCTY',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

YD%M_EVEL=1
YD%M_VVEL=2
YD%M_PSDIV=3
YD%M_PSDVBC=4
YD%M_DIVDP=5
YD%NDIM=5

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TCTY',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TCTY

!      3.09  Set-up for type THWIND.

SUBROUTINE SUPTR_THWIND(YD)

!--------------------------------------------------------------------------
! Sets-up pointers for THWIND structure

! YD       : contains pointers.
!--------------------------------------------------------------------------

TYPE(THWIND),              INTENT(OUT)   :: YD

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_THWIND',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

YD%M_UH=1
YD%M_VH=2
YD%M_WWI=3
YD%NDIM=3

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_THWIND',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_THWIND

!      3.10  Set-up for type TTND.

SUBROUTINE SUPTR_TTND(YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TTND structure

! YD       : contains pointers.
!--------------------------------------------------------------------------

TYPE(TTND),              INTENT(OUT)   :: YD

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TTND',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

IF (LNHDYN) THEN
  YD%M_TNDU=1
  YD%M_TNDV=2
  YD%M_TNDU_NOC=3
  YD%M_TNDV_NOC=4
  YD%M_TNDASRU=5
  YD%M_TNDASRV=6
  YD%M_TNDT=7
  YD%M_TNDPD=8
  YD%M_TNDVD=9
  YD%M_TNDGW=10
  YD%NDIM=10
ELSE
  YD%M_TNDU=1
  YD%M_TNDV=2
  YD%M_TNDU_NOC=3
  YD%M_TNDV_NOC=4
  YD%M_TNDASRU=5
  YD%M_TNDASRV=6
  YD%M_TNDT=7
  YD%M_TNDPD=1
  YD%M_TNDVD=1
  YD%M_TNDGW=1
  YD%NDIM=7
ENDIF

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TTND',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TTND

!      3.11  Set-up for types TLSCAW and TRSCAW.

SUBROUTINE SUPTR_TLSCAW(YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TLSCAW structure

! YD       : contains pointers.
!--------------------------------------------------------------------------

TYPE(TLSCAW),               INTENT(OUT)   :: YD

!--------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: INCR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TLSCAW',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

INCR=1
YD%M_WDLO=INCR
INCR=INCR+4
YD%M_WDLAT=INCR
INCR=INCR+1
YD%M_WDVER=INCR
INCR=INCR+1
YD%M_WDLOMAD=INCR
INCR=INCR+4
YD%M_WDLAMAD=INCR
INCR=INCR+1
YD%M_WDVERMAD=INCR
INCR=INCR+1

YD%NDIM=INCR-1

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TLSCAW',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TLSCAW

SUBROUTINE SUPTR_TRSCAW(KSLDIMK,LDVINTWS,LDHVI,YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TRSCAW structure

! KSLDIMK  : number of sets of horizontal non-linear weights
! LDVINTWS : T if 'VINTWS' active.
! LDHVI    : T if 'VDERW' and 'HVW' active.
! YD       : contains pointers.
!--------------------------------------------------------------------------

INTEGER(KIND=JPIM),         INTENT(IN)    :: KSLDIMK
LOGICAL,                    INTENT(IN)    :: LDVINTWS
LOGICAL,                    INTENT(IN)    :: LDHVI
TYPE(TRSCAW),               INTENT(OUT)   :: YD

!--------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: INCR,JS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TRSCAW',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

INCR=1
DO JS=1,KSLDIMK
  YD%M_WCLO(JS)=INCR
  INCR=INCR+6
ENDDO
DO JS=1,KSLDIMK
  YD%M_WCLA(JS)=INCR
  INCR=INCR+3
ENDDO
YD%M_WVINTW=INCR
INCR=INCR+3
DO JS=1,KSLDIMK
  YD%M_WCLOSLD(JS)=INCR
  INCR=INCR+6
ENDDO
DO JS=1,KSLDIMK
  YD%M_WCLASLD(JS)=INCR
  INCR=INCR+3
ENDDO
YD%M_WVINTWSLD=INCR
INCR=INCR+3
DO JS=1,KSLDIMK
  YD%M_WCLOMAD(JS)=INCR
  INCR=INCR+6
ENDDO
DO JS=1,KSLDIMK
  YD%M_WCLAMAD(JS)=INCR
  INCR=INCR+3
ENDDO
YD%M_WVINTWMAD=INCR
INCR=INCR+3
IF (LDVINTWS) THEN
  YD%M_WVINTWS=INCR
  INCR=INCR+4
ELSE
  YD%M_WVINTWS=1
ENDIF
IF (LDHVI) THEN
  YD%M_WVDERW=INCR
  INCR=INCR+4
ELSE
  YD%M_WVDERW=1
ENDIF
IF (LDHVI) THEN
  YD%M_WHVW=INCR
  INCR=INCR+4
ELSE
  YD%M_WHVW=1
ENDIF
YD%NDIM=INCR-1

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TRSCAW',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TRSCAW

!      3.12  Set-up for types TSCO and TCCO.

SUBROUTINE SUPTR_TSCO(YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TSCO structure

! YD       : contains pointers.
!--------------------------------------------------------------------------

TYPE(TSCO),                  INTENT(OUT)   :: YD

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TSCO',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

YD%M_COSCO=1
YD%M_SINCO=2
YD%M_SINLA=3
YD%M_COPHI=4
YD%NDIM=4

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TSCO',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TSCO

SUBROUTINE SUPTR_TCCO(YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TCCO structure

! YD       : contains pointers.
!--------------------------------------------------------------------------

TYPE(TCCO),                  INTENT(OUT)   :: YD

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TCCO',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

YD%M_RLON=1
YD%M_RLAT=2
YD%M_RQX=3
YD%M_RQY=4
YD%NDIM=4

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TCCO',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TCCO

!      3.13  Set-up for type TGMVT.

SUBROUTINE SUPTR_TGMVT(YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TGMVT structure

! YD       : contains pointers.
!--------------------------------------------------------------------------

TYPE(TGMVT),              INTENT(OUT)   :: YD

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TGMVT',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

IF (LNHDYN) THEN
  YD%M_U=1
  YD%M_V=2
  YD%M_T=3
  YD%M_DIV=4
  YD%M_SPD=5
  YD%M_SVD=6
  YD%NDIM=6
ELSE
  YD%M_U=1
  YD%M_V=2
  YD%M_T=3
  YD%M_DIV=1
  YD%M_SPD=1
  YD%M_SVD=1
  YD%NDIM=3
ENDIF

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TGMVT',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TGMVT

!      3.14  Set-up for type TGFLT.

SUBROUTINE SUPTR_TGFLT(YD)

!--------------------------------------------------------------------------
! Sets-up pointers for TGFLT structure

! YD       : contains pointers.
!--------------------------------------------------------------------------

TYPE(TGFLT),              INTENT(OUT)   :: YD

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TGFLT',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

YD%M_Q=1
YD%M_L=2
YD%M_I=3
YD%NDIM=3

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INTDYN_MOD:SUPTR_TGFLT',1,ZHOOK_HANDLE)
END SUBROUTINE SUPTR_TGFLT

!=============================================================================

END MODULE INTDYN_MOD
