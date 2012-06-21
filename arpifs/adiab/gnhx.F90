SUBROUTINE GNHX( &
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
!
#endif

#include "tsmbkind.h"

! -----
! used modules
! -----

USE YOMCST , ONLY : RD     , RV
USE YOMCT0 , ONLY : LNHDYN , LSPRT
USE YOMDIM , ONLY : NPROMA , NFLEVG
USE YOMDYN , ONLY : NPDVAR , SITR   , SITLAF , SITLAH , SIDPHI
USE YOMDYNA, ONLY : NVDVAR
USE YOMGEM , ONLY : VAH    , VBH    , VDELB  , VC
USE YOMLUN , ONLY : NULOUT

IMPLICIT NONE

! -----
! dummy scalars
! -----

INTEGER_M, INTENT(IN) :: KSTART
INTEGER_M, INTENT(IN) :: KEND

! -----
! dummy arrays
! -----

REAL_B, INTENT(IN) :: POROGL (NPROMA)
REAL_B, INTENT(IN) :: POROGM (NPROMA)
REAL_B, INTENT(IN) :: POROGLL(NPROMA)
REAL_B, INTENT(IN) :: POROGLM(NPROMA)
REAL_B, INTENT(IN) :: POROGMM(NPROMA)
REAL_B, INTENT(IN) :: PSP    (NPROMA)
REAL_B, INTENT(IN) :: PSPL   (NPROMA)
REAL_B, INTENT(IN) :: PSPM   (NPROMA)

REAL_B, INTENT(IN) :: PT    (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PTL   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PTM   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PQ    (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PQL   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PQM   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PL    (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PLL   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PLM   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PI    (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PIL   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PIM   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PUF   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PUFL  (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PVF   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PVFL  (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PVOR  (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PDIV  (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PPD   (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PPDL  (NPROMA, NFLEVG)
REAL_B, INTENT(IN) :: PPDM  (NPROMA, NFLEVG)

REAL_B, INTENT(OUT) :: PNHX(NPROMA, NFLEVG)

! -----
! local scalars
! -----

INTEGER_M :: JK, JL

REAL_B :: ZCPD, ZCRT, ZCPIS, ZDPHI, ZRTR

! -----
! local arrays
! -----

REAL_B :: ZPIS  (NPROMA)          ! surface pressure pi_S
REAL_B :: ZPISL (NPROMA)          ! zonal derivative of pi_S
REAL_B :: ZPISM (NPROMA)          ! meridional derivative of pi_S

REAL_B :: ZALPH (NPROMA, NFLEVG)  ! alpha
REAL_B :: ZLNPR (NPROMA, NFLEVG)  ! delta(pi)/pi
REAL_B :: ZDPI  (NPROMA, NFLEVG)  ! delta(pi)
REAL_B :: ZRDPI (NPROMA, NFLEVG)  ! 1/delta(pi)
REAL_B :: ZPIF  (NPROMA, NFLEVG)  ! pi at full levels
REAL_B :: ZRPIF (NPROMA, NFLEVG)  ! 1/pi at full levels
REAL_B :: ZRPP  (NPROMA, NFLEVG)  ! 1/pi**2 at full levels
REAL_B :: ZRTGR (NPROMA, NFLEVG)  ! 1/delta(pi)*(VDELB + VC/pi)
REAL_B :: ZPPI  (NPROMA, NFLEVG)  ! p/pi
REAL_B :: ZCP   (NPROMA, NFLEVG)  ! specific heat of air cp
REAL_B :: ZR    (NPROMA, NFLEVG)  ! gas "constatnt" of air R
REAL_B :: ZRR   (NPROMA, NFLEVG)  ! reduced R, i.e. R*pi/p
REAL_B :: ZKAPPA(NPROMA, NFLEVG)  ! kappa = R/cp
REAL_B :: ZRT   (NPROMA, NFLEVG)  ! RT
REAL_B :: ZRTL  (NPROMA, NFLEVG)  ! zonal gradient of RT
REAL_B :: ZRTM  (NPROMA, NFLEVG)  ! meridional gradient of RT
REAL_B :: ZWUV  (NPROMA, NFLEVG)  ! interpolation weights for half level wind

REAL_B :: ZPHIHL(NPROMA, 0:NFLEVG)  ! zonal component of grad(phi)
REAL_B :: ZPHIHM(NPROMA, 0:NFLEVG)  ! meridional component of grad(phi)
REAL_B :: ZPIH  (NPROMA, 0:NFLEVG)  ! pi at half levels
REAL_B :: ZUH   (NPROMA, 0:NFLEVG)  ! U-wind at half levels
REAL_B :: ZVH   (NPROMA, 0:NFLEVG)  ! V-wind at half levels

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
  & NPROMA , KSTART , KEND   , NFLEVG , VAH    ,&
  & VBH    , ZPIH                               &
& )

WRITE(NULOUT,*) 'DEBUGGING OF GNHX'
WRITE(NULOUT,*) 'ZPIH(50,NFLEVG)=', ZPIH(50,NFLEVG)

! auxiliary quantities
CALL GPXYB( &
  & NPROMA , KSTART , KEND   , NFLEVG , VDELB  ,&
  & VC     , ZPIH   , ZDPI   , ZRDPI  , ZLNPR  ,&
  & ZALPH  , ZRTGR  , ZRPIF  , ZRPP             &
& )

! full level pressure
CALL GPPREF( &
  & NPROMA , KSTART , KEND   , NFLEVG , VAH    ,&
  & VBH    , ZALPH  , ZPIH   , ZPIF             &
& )

! -----
! computation of p/pi
! -----

IF ( NPDVAR == 0 ) THEN

  DO JK = KSTART, KEND
    DO JL = 1, NFLEVG
      ZPPI(JK, JL)  = PPD(JK, JL)*SITLAF(JL)/ZPIF(JK, JL) + _ONE_
    ENDDO
  ENDDO

ELSEIF ( NPDVAR == 1 ) THEN

  DO JK = KSTART, KEND
    DO JL = 1, NFLEVG
      ZPPI(JK, JL) = PPD(JK, JL) + _ONE_
    ENDDO
  ENDDO

ELSEIF ( NPDVAR == 2 ) THEN

  DO JK = KSTART, KEND
    DO JL = 1, NFLEVG
      ZPPI(JK, JL) = EXP(PPD(JK, JL))
    ENDDO
  ENDDO

ENDIF

! -----
! computation of R, cp, kappa
! -----

CALL GPRCP( &
  & NPROMA , KSTART , KEND   , NFLEVG , PQ     ,&
  & PI     , PL     , ZCP    , ZR     , ZKAPPA  &
& )

! -----
! computation of reduced R
! -----

DO JK = KSTART, KEND
  DO JL = 1, NFLEVG
    ZRR(JK, JL) = ZR(JK, JL)/ZPPI(JK, JL)
  ENDDO
ENDDO

! -----
! computation of RT, grad(RT)
! -----

CALL GPRT( &
  & LSPRT  , NPROMA , KSTART , KEND   , NFLEVG ,&
  & RD     , RV     , ZR     , PT     , PTL    ,&
  & PTM    , PQL    , PQM    , ZRT    , ZRTL   ,&
  & ZRTM                                        &
& )

! -----
! computation of half level wind
! -----

! compute interpolation weights
CALL GPHLWI( &
  & NPROMA , KSTART , KEND   , ZLNPR  , ZALPH  ,&
  & ZWUV                                        &
&)

! interpolate wind into half levels
CALL GPHLUV( &
  & NPROMA , KSTART , KEND   , PUF    , PVF    ,&
  & ZUH    , ZVH    , ZWUV   , POROGL , POROGM ,&
  & POROGLL, POROGMM, POROGLM, PVOR   , PDIV   ,&
  & PUFL   , PVFL   , ZALPH  , PT     , ZRR     &
& )

! -----
! summation of grad(phi), evaluation of terms X
! -----

DO JK = KSTART, KEND

  ! gradient of surface geopotential
  ZPHIHL(JK, NFLEVG) = POROGL(JK)
  ZPHIHM(JK, NFLEVG) = POROGM(JK)

  DO JL = NFLEVG, 1, -1

    IF ( NPDVAR == 0 ) THEN

      ZRTR  = ZRT(JK, JL)/ZPPI(JK, JL)
      ZCRT  = ZLNPR(JK, JL)/ZPPI(JK, JL)
      ZCPIS = ZRTR*( ZCRT*(ZPPI(JK, JL) - _ONE_)*ZRTGR(JK, JL) - &
        & VC(JL)*ZRPP(JK, JL) )
      ZCPD  = -ZCRT*SITLAF(JL)*ZRTR/ZPIF(JK, JL)

    ELSEIF ( NPDVAR == 1 ) THEN

      ZRTR  = ZRT(JK, JL)/ZPPI(JK, JL)
      ZCRT  = ZLNPR(JK, JL)/ZPPI(JK, JL)
      ZCPIS = -ZRTR*VC(JL)*ZRPP(JK, JL)
      ZCPD  = -ZCRT*ZRTR

    ELSEIF ( NPDVAR == 2 ) THEN

      ZRTR  = ZRT(JK, JL)/ZPPI(JK, JL)
      ZCRT  = ZLNPR(JK, JL)/ZPPI(JK, JL)
      ZCPIS = -ZRTR*VC(JL)*ZRPP(JK, JL)
      ZCPD  = -ZCRT*ZRTR*ZPPI(JK, JL)

    ENDIF

    ! gradient of geopotential
    ZPHIHL(JK, JL - 1) = ZPHIHL(JK, JL) + &
      & ZCRT*ZRTL(JK, JL) + &
      & ZCPIS*ZPISL(JK) + &
      & ZCPD*PPDL(JK, JL)
    ZPHIHM(JK, JL - 1) = ZPHIHM(JK, JL) + &
      & ZCRT*ZRTM(JK, JL) + &
      & ZCPIS*ZPISM(JK) + &
      & ZCPD*PPDM(JK, JL)

    ! geopotential difference across layer
    ZDPHI = ZLNPR(JK, JL)*ZRTR

    ! computation of X-term
    PNHX(JK, JL) = ( &
      & (ZUH(JK, JL) - PUF(JK, JL))*ZPHIHL(JK, JL) + &
      & (ZVH(JK, JL) - PVF(JK, JL))*ZPHIHM(JK, JL) + &
      & (PUF(JK, JL) - ZUH(JK, JL - 1))*ZPHIHL(JK, JL - 1) + &
      & (PVF(JK, JL) - ZVH(JK, JL - 1))*ZPHIHM(JK, JL - 1) &
      & )/ZDPHI

  ENDDO
ENDDO

! -----

RETURN
END SUBROUTINE GNHX

