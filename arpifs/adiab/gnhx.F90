SUBROUTINE GNHX( &
  & KPROMA  ,&! (I) length of work
  & KSTART  ,&! (I) start of work
  & KEND    ,&! (I) end of work
  & POROGL  ,&! (I) zonal gradient of surface geopotential
  & POROGM  ,&! (I) meridional gradient of surface geopotential
  & POROGLL ,&! (I) xx derivative of surface geopotential
  & POROGLM ,&! (I) xy derivative of surface geopotential
  & POROGMM ,&! (I) yy derivative of surface geopotential
  & PSP     ,&! (I) ln(pi_S)
  & PSPL    ,&! (I) zonal gradient of ln(pi_S)
  & PSPM    ,&! (I) meridional gradient of ln(pi_S)
  & PT      ,&! (I) temperature T
  & PTL     ,&! (I) zonal gradient of temperature
  & PTM     ,&! (I) meridional gradient of temperature
  & PQ      ,&! (I) specific humidity q
  & PQL     ,&! (I) zonal gradient of q
  & PQM     ,&! (I) meridional gradient of q
  & PL      ,&! (I) specific mass of liquid ql
  & PLL     ,&! (I) zonal gradient of ql
  & PLM     ,&! (I) meridional gradient of ql
  & PI      ,&! (I) specific mass of ice qi
  & PIL     ,&! (I) zonal gradient of qi
  & PIM     ,&! (I) meridional gradient of qi
  & PUF     ,&! (I) U-wind at full levels
  & PUFL    ,&! (I) zonal gradient of U-wind at full levels
  & PVF     ,&! (I) V-wind at full levels
  & PVFL    ,&! (I) zonal gradient of V-wind at full levels
  & PVOR    ,&! (I) vorticity
  & PDIV    ,&! (I) divergence D
  & PPD     ,&! (I) NH pressure departure (depends on NPDVAR)
  & PPDL    ,&! (I) zonal gradient of NH pressure departure
  & PPDM    ,&! (I) meridional gradient of NH pressure departure
  & PNHX     &! (O) X-term
& )

! -----
! REMARK:
! Variables PLL, PLM, PIL, PIM are not used currently, but they
! might be needed in corrected version of GPRT.
! -----

#ifdef DOC
! GNHX - Diagnose X-term
! 
! Purpose.
! --------
!   Diagnose X-term (D3 = D + X + dw/dz)
!
! Explicit arguments :
! --------------------
!   See interface
!
! Implicit arguments :
! --------------------
!
! Method.
! -------
!   See documentation
!
! Externals.
! ----------
!
! Reference.
! ----------
!
! Author.
! -------
!   J. Masek (SHMI)
!
! Modifications.
! --------------
!   08-03-2002, J. Masek:
!     Original. Used outside of al15op1 for the new sponge.
!
!   11-10-2002, J. Masek:
!     Subroutine enters al25t2 together with a new sponge.
!     Removed bug: Forgotten ln(pi_S) ---> pi_S conversion.
!   31-01-2003, P.Smolikova: cleaning, use of KPROMA
!
#endif

#include "tsmbkind.h"

! -----
! used modules
! -----

USE YOMCST , ONLY : RD     , RV
USE YOMCT0 , ONLY : LNHDYN , LSPRT
USE YOMDIM , ONLY : NFLEVG
USE YOMDYN , ONLY : SITR   , SITLAF , SITLAH , SIDPHI
USE YOMDYNA, ONLY : NVDVAR , NPDVAR
USE YOMGEM , ONLY : VAH    , VBH    , VDELB  , VC

IMPLICIT NONE

! -----
! dummy scalars
! -----

INTEGER_M, INTENT(IN) :: KSTART
INTEGER_M, INTENT(IN) :: KEND
INTEGER_M, INTENT(IN) :: KPROMA

! -----
! dummy arrays
! -----

REAL_B, INTENT(IN) :: POROGL (KPROMA)
REAL_B, INTENT(IN) :: POROGM (KPROMA)
REAL_B, INTENT(IN) :: POROGLL(KPROMA)
REAL_B, INTENT(IN) :: POROGLM(KPROMA)
REAL_B, INTENT(IN) :: POROGMM(KPROMA)
REAL_B, INTENT(IN) :: PSP    (KPROMA)
REAL_B, INTENT(IN) :: PSPL   (KPROMA)
REAL_B, INTENT(IN) :: PSPM   (KPROMA)

REAL_B, INTENT(IN) :: PT    (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PTL   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PTM   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PQ    (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PQL   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PQM   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PL    (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PLL   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PLM   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PI    (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PIL   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PIM   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PUF   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PUFL  (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PVF   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PVFL  (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PVOR  (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PDIV  (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PPD   (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PPDL  (KPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PPDM  (KPROMA, NFLEVG)

REAL_B, INTENT(OUT) :: PNHX(KPROMA, NFLEVG)

! -----
! local scalars
! -----

INTEGER_M :: JL

! -----
! local arrays
! -----

REAL_B :: ZPIS  (KPROMA)          ! surface pressure pi_S
REAL_B :: ZPISL (KPROMA)          ! zonal derivative of pi_S
REAL_B :: ZPISM (KPROMA)          ! meridional derivative of pi_S
! auxiliary variables for the calculation of grad(phi)
REAL_B :: ZCPD  (KPROMA)
REAL_B :: ZCRT  (KPROMA)
REAL_B :: ZCPIS (KPROMA)
REAL_B :: ZDPHI (KPROMA)
REAL_B :: ZRTR  (KPROMA)


REAL_B :: ZALPH (KPROMA, NFLEVG)  ! alpha
REAL_B :: ZLNPR (KPROMA, NFLEVG)  ! delta(pi)/pi
REAL_B :: ZDPI  (KPROMA, NFLEVG)  ! delta(pi)
REAL_B :: ZRDPI (KPROMA, NFLEVG)  ! 1/delta(pi)
REAL_B :: ZPIF  (KPROMA, NFLEVG)  ! pi at full levels
REAL_B :: ZRPIF (KPROMA, NFLEVG)  ! 1/pi at full levels
REAL_B :: ZRPP  (KPROMA, NFLEVG)  ! 1/pi**2 at full levels
REAL_B :: ZRTGR (KPROMA, NFLEVG)  ! 1/delta(pi)*(VDELB + VC/pi)
REAL_B :: ZPPI  (KPROMA, NFLEVG)  ! p/pi
REAL_B :: ZCP   (KPROMA, NFLEVG)  ! specific heat of air cp
REAL_B :: ZR    (KPROMA, NFLEVG)  ! gas "constatnt" of air R
REAL_B :: ZRR   (KPROMA, NFLEVG)  ! reduced R, i.e. R*pi/p
REAL_B :: ZKAPPA(KPROMA, NFLEVG)  ! kappa = R/cp
REAL_B :: ZRT   (KPROMA, NFLEVG)  ! RT
REAL_B :: ZRTL  (KPROMA, NFLEVG)  ! zonal gradient of RT
REAL_B :: ZRTM  (KPROMA, NFLEVG)  ! meridional gradient of RT
REAL_B :: ZWUV  (KPROMA, NFLEVG)  ! interpolation weights for half level wind

REAL_B :: ZPHIHL(KPROMA, 0:NFLEVG)  ! zonal component of grad(phi)
REAL_B :: ZPHIHM(KPROMA, 0:NFLEVG)  ! meridional component of grad(phi)
REAL_B :: ZPIH  (KPROMA, 0:NFLEVG)  ! pi at half levels
REAL_B :: ZUH   (KPROMA, 0:NFLEVG)  ! U-wind at half levels
REAL_B :: ZVH   (KPROMA, 0:NFLEVG)  ! V-wind at half levels

! -----
! computation of pressures
! -----

! convert ln(pi_S) to pi_S (same for derivatives)
ZPIS (:) = EXP(PSP(:))
ZPISL(:) = ZPIS(:)*PSPL(:)
ZPISM(:) = ZPIS(:)*PSPM(:)

! half level pressure
ZPIH(: ,NFLEVG) = ZPIS (:)
CALL GPPREH( &
  & KPROMA , KSTART , KEND   , NFLEVG , VAH    ,&
  & VBH    , ZPIH                               &
& )

! auxiliary quantities
CALL GPXYB( &
  & KPROMA , KSTART , KEND   , NFLEVG , VDELB  ,&
  & VC     , ZPIH   , ZDPI   , ZRDPI  , ZLNPR  ,&
  & ZALPH  , ZRTGR  , ZRPIF  , ZRPP             &
& )

! full level pressure
CALL GPPREF( &
  & KPROMA , KSTART , KEND   , NFLEVG , VAH    ,&
  & VBH    , ZALPH  , ZPIH   , ZPIF             &
& )

! -----
! computation of p/pi
! -----

IF ( NPDVAR == 0 ) THEN

  DO JL = 1, NFLEVG
    ZPPI(KSTART:KEND, JL) = PPD(KSTART:KEND, JL) &
     & *SITLAF(JL)/ZPIF(KSTART:KEND, JL) + _ONE_
  ENDDO

ELSEIF ( NPDVAR == 1 ) THEN

  DO JL = 1, NFLEVG
    ZPPI(KSTART:KEND, JL) = PPD(KSTART:KEND, JL) + _ONE_
  ENDDO

ELSEIF ( NPDVAR == 2 ) THEN

  DO JL = 1, NFLEVG
    ZPPI(KSTART:KEND, JL) = EXP(PPD(KSTART:KEND, JL))
  ENDDO

ENDIF

! -----
! computation of R, cp, kappa
! -----

CALL GPRCP( &
  & KPROMA , KSTART , KEND   , NFLEVG , PQ     ,&
  & PI     , PL     , ZCP    , ZR     , ZKAPPA  &
& )

! -----
! computation of reduced R
! -----

DO JL = 1, NFLEVG
  ZRR(KSTART:KEND, JL) = ZR(KSTART:KEND, JL)/ZPPI(KSTART:KEND, JL)
ENDDO

! -----
! computation of RT, grad(RT)
! -----

CALL GPRT( &
  & LSPRT  , KPROMA , KSTART , KEND   , NFLEVG ,&
  & RD     , RV     , ZR     , PT     , PTL    ,&
  & PTM    , PQL    , PQM    , ZRT    , ZRTL   ,&
  & ZRTM   , 'GPRT'                             &
& )

! -----
! computation of half level wind
! -----

! compute interpolation weights
CALL GPHLWI( &
  & KPROMA , KSTART , KEND   , ZLNPR  , ZALPH  ,&
  & ZWUV   , 'GPHLWI'                           &
&)

! interpolate wind into half levels
CALL GPHLUV( &
  & KPROMA , KSTART , KEND   , PUF    , PVF    ,&
  & ZUH    , ZVH    , ZWUV   , POROGL , POROGM ,&
  & POROGLL, POROGMM, POROGLM, PVOR   , PDIV   ,&
  & PUFL   , PVFL   , ZALPH  , PT     , ZRR    ,&
  & 'GPHLUV'                                    &
& )

! -----
! summation of grad(phi), evaluation of terms X
! -----

! gradient of surface geopotential
ZPHIHL(KSTART:KEND, NFLEVG) = POROGL(KSTART:KEND)
ZPHIHM(KSTART:KEND, NFLEVG) = POROGM(KSTART:KEND)

DO JL = NFLEVG, 1, -1

  IF ( NPDVAR == 0 ) THEN

    ZRTR(KSTART:KEND)  = ZRT(KSTART:KEND, JL)/ZPPI(KSTART:KEND, JL)
    ZCRT(KSTART:KEND)  = ZLNPR(KSTART:KEND, JL)/ZPPI(KSTART:KEND, JL)
    ZCPIS(KSTART:KEND) = ZRTR(KSTART:KEND) &
     & *( ZCRT(KSTART:KEND)*(ZPPI(KSTART:KEND, JL) - _ONE_) &
     & *ZRTGR(KSTART:KEND, JL) - VC(JL)*ZRPP(KSTART:KEND, JL) )
    ZCPD(KSTART:KEND)  = -ZCRT(KSTART:KEND) &
     & *SITLAF(JL)*ZRTR(KSTART:KEND)/ZPIF(KSTART:KEND, JL)

  ELSEIF ( NPDVAR == 1 ) THEN

    ZRTR(KSTART:KEND)  = ZRT(KSTART:KEND, JL)/ZPPI(KSTART:KEND, JL)
    ZCRT(KSTART:KEND)  = ZLNPR(KSTART:KEND, JL)/ZPPI(KSTART:KEND, JL)
    ZCPIS(KSTART:KEND) = -ZRTR(KSTART:KEND)*VC(JL)*ZRPP(KSTART:KEND, JL)
    ZCPD(KSTART:KEND)  = -ZCRT(KSTART:KEND)*ZRTR(KSTART:KEND)

  ELSEIF ( NPDVAR == 2 ) THEN

    ZRTR(KSTART:KEND)  = ZRT(KSTART:KEND, JL)/ZPPI(KSTART:KEND, JL)
    ZCRT(KSTART:KEND)  = ZLNPR(KSTART:KEND, JL)/ZPPI(KSTART:KEND, JL)
    ZCPIS(KSTART:KEND) = -ZRTR(KSTART:KEND)*VC(JL)*ZRPP(KSTART:KEND, JL)
    ZCPD(KSTART:KEND)  = -ZCRT(KSTART:KEND) &
     & *ZRTR(KSTART:KEND)*ZPPI(KSTART:KEND, JL)

  ENDIF

  ! gradient of geopotential
  ZPHIHL(KSTART:KEND, JL - 1) = ZPHIHL(KSTART:KEND, JL) + &
   & ZCRT(KSTART:KEND)*ZRTL(KSTART:KEND, JL) + &
   & ZCPIS(KSTART:KEND)*ZPISL(KSTART:KEND) + &
   & ZCPD(KSTART:KEND)*PPDL(KSTART:KEND, JL)
  ZPHIHM(KSTART:KEND, JL - 1) = ZPHIHM(KSTART:KEND, JL) + &
   & ZCRT(KSTART:KEND)*ZRTM(KSTART:KEND, JL) + &
   & ZCPIS(KSTART:KEND)*ZPISM(KSTART:KEND) + &
   & ZCPD(KSTART:KEND)*PPDM(KSTART:KEND, JL)

  ! geopotential difference across layer
  ZDPHI(KSTART:KEND) = ZLNPR(KSTART:KEND, JL)*ZRTR(KSTART:KEND)

  ! computation of X-term
  PNHX(KSTART:KEND, JL) = ( &
   & (ZUH(KSTART:KEND, JL) - PUF(KSTART:KEND, JL))*ZPHIHL(KSTART:KEND, JL) + &
   & (ZVH(KSTART:KEND, JL) - PVF(KSTART:KEND, JL))*ZPHIHM(KSTART:KEND, JL) + &
   & (PUF(KSTART:KEND, JL) - ZUH(KSTART:KEND, JL - 1))*ZPHIHL(KSTART:KEND, JL - 1) + &
   & (PVF(KSTART:KEND, JL) - ZVH(KSTART:KEND, JL - 1))*ZPHIHM(KSTART:KEND, JL - 1) &
   & )/ZDPHI(KSTART:KEND)

ENDDO

! -----

RETURN
END SUBROUTINE GNHX

