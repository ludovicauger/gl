SUBROUTINE SUPONG

!**** *SUPONG*  - Initialize sponge
!                          
!     Purpose.
!     --------
!        Initialize YOMPONG, module that controls sponge
!        for vertical plane 2D model.

!**   Interface.
!     ----------
!        *CALL* *SUPONG

!        Explicit arguments :
!        --------------------

!     Method.
!     -------
!        Sponge is used in 2D academical experiments as absorbing
!        layer to prevent wave reflections from the top of domain.
!        Use in 3D experiments is restricted by the fact that in
!        current implementation background state is horizontaly
!        homogeneous.
!
!        Old sponge uses constant background profiles of temperature
!        and wind, supplied via namelist variables RT00, RU00, RV00.
!        This imposes constraints on initial state, since it must
!        be isothermal and without windshear inside sponge.
!        Approximate heights of levels needed for determining sponge
!        function are computed using semi-implicit background.
!        Values of REPONBT and REPONTP are therefore misleading.
!        For example, change of SITR moves the sponge up or down.
!        Moreover, sponged quantity w is correctly diagnosed only
!        for variable d_hat.
!        
!        New sponge determines background profiles using mean values
!        on the levels, taken from the initial state. Heigths of levels
!        are computed using these average profiles. Sponged quantity
!        w is correctly diagnosed for variables d_hat, d1, d2, d3, d4.
!
!        Technical limitations of the new sponge:
!
!          - one processor (needed for correct sponge setup)
!
!          - NH model: 2D experiment with NPROMA = NDGL
!            (needed by spectral transforms called below level 
!            of CPG to compute grad(vd))
!
!        Conclusion:
!
!          AVOID OLD SPONGE, IF POSSIBLE.
!
!          One day, maybe, it will disappear from the code ...

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!        Radmila Bubnova

!     Modifications.
!     --------------
!        13-02-1996, R. Bubnova:
!          Original.
!
!        11-10-2002, J. Masek:
!          Addition of the new sponge, comments, cleaning.
!
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RPI    , RG
USE YOMCT0   , ONLY : LNHDYN , NPROC
USE YOMDIM   , ONLY : NPROMA , NDGLG  , NFLEVG , NMSMAX  , LSPT   , &
                    & LSPQ   , LSPI   , LSPL
USE YOMDYNA  , ONLY : NPDVAR
USE YOMDYN   , ONLY : TSTEP  , SITLAF , SIDPHI
USE YOMGEM   , ONLY : VAH    , VBH    , VDELB  , VC
USE YOMLUN   , ONLY : NULNAM , NULOUT
USE YOMPONG  , ONLY : NSPONGE, REPONBT, REPONTP, REPONTAU, REPONGF, &
                    & REPONGH, RT_SPNG, RU_SPNG, RV_SPNG , RT00   , &
                    & RU00   , RV00
USE YOMSP    , ONLY : SPOR   , SPSP   , SPT    , SPQ     , SPW    , &
                    & SPS    , SPSPD
USE YEMSP    , ONLY : SPUB   , SPVB

IMPLICIT NONE

#include "nampong.h"

! -----
! local scalars
! -----

INTEGER_M :: JL

REAL_B :: ZARG, ZPIS

! -----
! local arrays
! -----

REAL_B :: ZQ     (NFLEVG)  ! specific humidity q
REAL_B :: ZL     (NFLEVG)  ! specific mass of liquid water qw
REAL_B :: ZI     (NFLEVG)  ! specific mass of ice qi
REAL_B :: ZPIF   (NFLEVG)  ! pi at full levels
REAL_B :: ZALPH  (NFLEVG)  ! alpha
REAL_B :: ZLNPR  (NFLEVG)  ! delta(pi)/pi
REAL_B :: ZDPI   (NFLEVG)  ! delta(pi)
REAL_B :: ZRDPI  (NFLEVG)  ! 1/delta(pi)
REAL_B :: ZRPIF  (NFLEVG)  ! 1/pi at full levels
REAL_B :: ZRPP   (NFLEVG)  ! 1/pi**2 at full levels
REAL_B :: ZRTGR  (NFLEVG)  ! 1/delta(pi)*(VDELB + VC/pi)
REAL_B :: ZPD    (NFLEVG)  ! NH pressure departure (depends on NPDVAR)
REAL_B :: ZPPI   (NFLEVG)  ! p/pi
REAL_B :: ZR     (NFLEVG)  ! R, resp. R*(pi/p) for NH
REAL_B :: ZCP    (NFLEVG)  ! cp
REAL_B :: ZKAPPA (NFLEVG)  ! R/cp
REAL_B :: ZALTF  (NFLEVG)  ! full level altitude / geopotential

REAL_B :: ZPIH (0:NFLEVG)  ! hydrostatic pressure pi on half levels
REAL_B :: ZALTH(0:NFLEVG)  ! half level altitude / geopotential

! -----
! set default values
! -----

NSPONGE  = 0

REPONBT  = 10000.0_JPRB
REPONTP  = 20000.0_JPRB
REPONTAU =     5.0_JPRB*TSTEP

! following variables are used only for old sponge (NSPONGE = 1)
RT00     =   273.0_JPRB
RU00     =     0.0_JPRB
RV00     =     4.0_JPRB

! -----
! read namelist
! -----

! position file pointer to NAMPONG group
CALL POSNAM(NULNAM, 'NAMPONG')

! read NAMPONG
READ(NULNAM, NAMPONG)

! write diagnostics
WRITE(NULOUT, '(A, I10)'   ) 'NSPONGE  = ', NSPONGE

! exit if sponge was not activated
IF ( NSPONGE == 0 ) THEN
  RETURN
ENDIF

! check NSPONGE
IF ( NSPONGE < 0 .OR. NSPONGE > 2 ) THEN
  WRITE(NULOUT, *) 'Please set your NSPONGE to one of the values:'
  WRITE(NULOUT, *) '  0 - no sponge'
  WRITE(NULOUT, *) '  1 - old sponge'
  WRITE(NULOUT, *) '  2 - new sponge'
  CALL ABOR1('SUPONG: ABOR1 CALLED')
ENDIF

! write diagnostics
WRITE(NULOUT, '(A, F10.2)') 'REPONTAU = ', REPONTAU
WRITE(NULOUT, '(A, F10.2)') 'REPONTP  = ', REPONTP
WRITE(NULOUT, '(A, F10.2)') 'REPONBT  = ', REPONBT

! -----
! allocate arrays
! -----

ALLOCATE(REPONGH(0:NFLEVG))

ALLOCATE(REPONGF(NFLEVG))
ALLOCATE(RT_SPNG(NFLEVG))
ALLOCATE(RU_SPNG(NFLEVG))
ALLOCATE(RV_SPNG(NFLEVG))

WRITE(NULOUT, 9000) 'REPONGH', SIZE(REPONGH), SHAPE(REPONGH)
WRITE(NULOUT, 9000) 'REPONGF', SIZE(REPONGF), SHAPE(REPONGF)
WRITE(NULOUT, 9000) 'RT_SPNG', SIZE(RT_SPNG), SHAPE(RT_SPNG)
WRITE(NULOUT, 9000) 'RU_SPNG', SIZE(RU_SPNG), SHAPE(RU_SPNG)
WRITE(NULOUT, 9000) 'RV_SPNG', SIZE(RV_SPNG), SHAPE(RV_SPNG)

9000 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

! -----
! sponge specific part of setup
! -----

IF ( NSPONGE == 1 ) THEN

  ! -----
  ! OLD SPONGE
  ! -----

  ! -----
  ! initialize constant background profiles
  ! -----

  ! temperature
  RT_SPNG(1:NFLEVG) = RT00

  ! U-wind
  RU_SPNG(1:NFLEVG) = RU00

  ! V-wind
  RV_SPNG(1:NFLEVG) = RV00

  ! -----
  ! determine reference geopotential (this is dirty stuff,
  ! since semi-implicit background is used)
  ! -----

  ZALTH(NFLEVG) = _ZERO_
  DO JL = NFLEVG, 1, -1
    ZALTF(JL)     = ZALTH(JL) + SIDPHI(JL)/_TWO_
    ZALTH(JL - 1) = ZALTH(JL) + SIDPHI(JL)
  ENDDO

ELSEIF ( NSPONGE == 2 ) THEN

  ! -----
  ! NEW SPONGE
  ! -----

  ! -----
  ! safety checks
  ! -----

  ! check number of processors
  IF ( NPROC /= 1 ) THEN
    WRITE(NULOUT, *) 'New sponge is implemented only for 1 processor!'
    CALL ABOR1('SUPONG: ABOR1 CALLED')
  ENDIF

  ! check if temperature field is available
  IF ( .NOT.LSPT ) THEN
    WRITE(NULOUT, *) 'New sponge cannot be used with LSPT = .F.!'
    CALL ABOR1('SUPONG: ABOR1 CALLED')
  ENDIF

  IF ( LNHDYN ) THEN

    ! check NMSMAX
    IF ( NMSMAX /= 0 ) THEN
      WRITE(NULOUT, *) &
        & 'New sponge in NH regime is not implemented for 3D model!'
      CALL ABOR1('SUPONG: ABOR1 CALLED')
    ENDIF

    ! check NPROMA (negative value of NPROMA in namelist means that 
    ! it will not be optimized)
    IF ( LNHDYN .AND. NPROMA /= NDGLG ) THEN
      WRITE(NULOUT, *) &
        & 'New sponge activated in NH regime: Please set your NPROMA = -NDGL!'
      CALL ABOR1('SUPONG: ABOR1 CALLED')
    ENDIF

  ENDIF

  ! -----
  ! get horizontal averages from init file (here we suppose that SP* arrays
  ! contain all spectral coefficients, i.e. that only 1 processor is used)
  ! -----

  ! surface pressure
  ZPIS = EXP(SPSP(1))

  ! temperature
  RT_SPNG(1:NFLEVG) = SPT(1:NFLEVG, 1)

  ! U-wind
  RU_SPNG(1:NFLEVG) = SPUB(1:NFLEVG)

  ! V-wind
  RV_SPNG(1:NFLEVG) = SPVB(1:NFLEVG)

  ! specific humidity
  IF ( LSPQ ) THEN
    ZQ(1:NFLEVG) = SPQ(1:NFLEVG, 1)
  ELSE
    ZQ(1:NFLEVG) = _ZERO_
  ENDIF

  ! liquid water
  IF ( LSPL ) THEN
    ZL(1:NFLEVG) = SPW(1:NFLEVG, 1)
  ELSE
    ZL(1:NFLEVG) = _ZERO_
  ENDIF

  ! ice
  IF ( LSPI ) THEN
    ZI(1:NFLEVG) = SPS(1:NFLEVG, 1)
  ELSE
    ZI(1:NFLEVG) = _ZERO_
  ENDIF

  ! NH pressure departure
  IF ( LNHDYN ) THEN
    ZPD(1:NFLEVG) = SPSPD(1:NFLEVG, 1)
  ENDIF

  ! -----
  ! determine mean geopotential of levels
  ! -----

  ! compute half level pressure
  ZPIH(NFLEVG) = ZPIS
  CALL GPPREH( &
    & 1      , 1      , 1      , NFLEVG , VAH    , &
    & VBH    , ZPIH                                &
  & )

  ! compute auxiliary quantities
  CALL GPXYB( &
    & 1      , 1      , 1      , NFLEVG , VDELB  , &
    & VC     , ZPIH   , ZDPI   , ZRDPI  , ZLNPR  , &
    & ZALPH  , ZRTGR  , ZRPIF  , ZRPP              &
  & )

  ! compute full level pressure
  CALL GPPREF( &
    & 1      , 1      , 1      , NFLEVG , VAH    , &
    & VBH    , ZALPH  , ZPIH   , ZPIF              &
  & )

  ! compute R, cp, kappa
  CALL GPRCP( &
    & 1      , 1      , 1      , NFLEVG , ZQ     , &
    & ZI     , ZL     , ZCP    , ZR     , ZKAPPA   &
  & )

  IF ( LNHDYN ) THEN

    ! compute p/pi
    IF ( NPDVAR == 0 ) THEN
      DO JL = 1, NFLEVG
        ZPPI(JL)  = ZPD(JL)*SITLAF(JL)/ZPIF(JL) + _ONE_
      ENDDO
    ELSEIF ( NPDVAR == 1 ) THEN
      DO JL = 1, NFLEVG
        ZPPI(JL) = ZPD(JL) + _ONE_
      ENDDO
    ELSEIF ( NPDVAR == 2 ) THEN
      DO JL = 1, NFLEVG
        ZPPI(JL) = EXP(ZPD(JL))
      ENDDO
    ENDIF

    ! compute reduced R, i.e. R*(pi/p)
    DO JL = 1, NFLEVG
      ZR(JL) = ZR(JL)/ZPPI(JL)
    ENDDO

  ENDIF

  ! compute geopotential
  ZALTH(NFLEVG) = SPOR(1)
  CALL GPGEO( &
    & 1      , 1      , 1      , NFLEVG, ZALTH , &
    & ZALTF  , RT_SPNG, ZR     , ZLNPR , ZALPH   &
  & )

ENDIF

! -----
! common part of setup
! -----

! convert geopotential to altitude
ZALTH(0:NFLEVG) = ZALTH(0:NFLEVG)/RG
ZALTF(1:NFLEVG) = ZALTF(1:NFLEVG)/RG

! -----
! compute sponge function
! -----

! sponge function on full levels
DO JL = 1, NFLEVG

  IF ( ZALTF(JL) >= REPONTP ) THEN
    REPONGF(JL) = _ZERO_
  ELSEIF ( ZALTF(JL) <= REPONBT ) THEN
    REPONGF(JL) = _ONE_
  ELSE
    ZARG        = RPI*(REPONTP - ZALTF(JL))/(_TWO_*(REPONTP - REPONBT))
    REPONGF(JL) = REPONTAU*TAN(ZARG)/(TSTEP + REPONTAU*TAN(ZARG))
  ENDIF

ENDDO

! sponge function on half levels
DO JL = 0, NFLEVG

  IF( ZALTH(JL) >= REPONTP ) THEN
    REPONGH(JL) = _ZERO_
  ELSEIF( ZALTH(JL) <= REPONBT ) THEN
    REPONGH(JL) = _ONE_
  ELSE
    ZARG        = RPI*(REPONTP - ZALTH(JL))/(_TWO_*(REPONTP - REPONBT))
    REPONGH(JL) = REPONTAU*TAN(ZARG)/(TSTEP + REPONTAU*TAN(ZARG))
  ENDIF

ENDDO

! -----
! write sponge function and background profiles
! -----

WRITE(NULOUT, '(A)') 'ABSORBANT COEFFICIENT ON HALF LEVELS:'
DO JL = 0, NFLEVG
  WRITE(NULOUT, '(I3, 1X, F9.2, 1X, F9.6)') JL, ZALTH(JL), _ONE_ - REPONGH(JL)
ENDDO
WRITE(NULOUT, *)

WRITE(NULOUT, '(A)') 'ABSORBANT COEFFICIENT ON FULL LEVELS:'
DO JL = 1, NFLEVG
  WRITE(NULOUT, '(I3, 1X, F9.2, 1X, F9.6)') JL, ZALTF(JL), _ONE_ - REPONGF(JL)
ENDDO
WRITE(NULOUT, *)

WRITE(NULOUT, '(A)') 'SPONGE TEMPERATURE ON FULL LEVELS:'
DO JL = 1, NFLEVG
  WRITE(NULOUT, '(I3, 1X, F9.2, 1X, F9.2)') JL, ZALTF(JL), RT_SPNG(JL)
ENDDO
WRITE(NULOUT, *)

WRITE(NULOUT, '(A)') 'SPONGE U-WIND ON FULL LEVELS:'
DO JL = 1, NFLEVG
  WRITE(NULOUT, '(I3, 1X, F9.2, 1X, F9.2)') JL, ZALTF(JL), RU_SPNG(JL)
ENDDO
WRITE(NULOUT, *)

WRITE(NULOUT, '(A)') 'SPONGE V-WIND ON FULL LEVELS:'
DO JL = 1, NFLEVG
  WRITE(NULOUT, '(I3, 1X, F9.2, 1X, F9.2)') JL, ZALTF(JL), RV_SPNG(JL)
ENDDO
WRITE(NULOUT, *)

! -----

RETURN
END SUBROUTINE SUPONG

