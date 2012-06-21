SUBROUTINE GNHSVD2GW( &
  & KSTART ,&! (I) start of work
  & KEND   ,&! (I) end of work
  & PSP    ,&! (I) ln(pi_S)
  & PT     ,&! (I) temperature
  & PSPD   ,&! (I) NH pressure departure
  & POROGL ,&! (I) zonal derivative of surface geopotential
  & POROGM ,&! (I) meridional derivative of surface geopotential
  & PUS    ,&! (I) surface U wind
  & PVS    ,&! (I) surface V wind
  & PNHX   ,&! (I) X-term (used only for d4)
  & PSVD   ,&! (I) (pseudo)vertical divergence svd (d_hat, d1, d2, d3 or d4)
  & PGW     &! (O) g times vertical velocity w
& )

#include "tsmbkind.h"

USE YOMCST , ONLY : RD     , RG
USE YOMDIM , ONLY : NPROMA , NFLEVG
USE YOMDYN , ONLY : SITR   , SITLAF , SILNPR , SIDPHI
USE YOMDYNA, ONLY : NVDVAR , NPDVAR
USE YOMGEM , ONLY : VAH    , VBH    , VC     , VDELB

#ifdef DOC

!* GNHSVD2GW - Conversion svd ---> gw
! 
!     Purpose.
!     --------
!        Convert (pseudo)vertical divergence svd
!        to "g times vertical velocity w".

!     Explicit arguments :
!     --------------------
!        See interface

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        J. Masek (SHMI)

!     Modifications.
!     --------------
!        11-10-2002, J. Masek:
!          Original. Created from older routine GNHW taken from J. Vivoda.
!
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! -----
! subroutine arguments
! -----

INTEGER_M, INTENT(IN) :: KSTART, KEND

REAL_B, INTENT(IN)  :: PSP   (NPROMA)
REAL_B, INTENT(IN)  :: PT    (NPROMA,   NFLEVG)
REAL_B, INTENT(IN)  :: PSPD  (NPROMA,   NFLEVG)
REAL_B, INTENT(IN)  :: POROGL(NPROMA)
REAL_B, INTENT(IN)  :: POROGM(NPROMA)
REAL_B, INTENT(IN)  :: PUS   (NPROMA)
REAL_B, INTENT(IN)  :: PVS   (NPROMA)
REAL_B, INTENT(IN)  :: PNHX  (NPROMA,   NFLEVG)
REAL_B, INTENT(IN)  :: PSVD  (NPROMA,   NFLEVG)
REAL_B, INTENT(OUT) :: PGW   (NPROMA, 0:NFLEVG)

! -----
! local variables
! -----

INTEGER_M :: JL

REAL_B :: ZDELP (NPROMA, NFLEVG)
REAL_B :: ZRDELP(NPROMA, NFLEVG)
REAL_B :: ZLNPR (NPROMA, NFLEVG)
REAL_B :: ZALPH (NPROMA, NFLEVG)
REAL_B :: ZRTGR (NPROMA, NFLEVG)
REAL_B :: ZRPRE (NPROMA, NFLEVG)
REAL_B :: ZRPP  (NPROMA, NFLEVG)
REAL_B :: ZPREF (NPROMA, NFLEVG)
REAL_B :: ZPDEP (NPROMA, NFLEVG)
REAL_B :: ZGDW  (NPROMA, NFLEVG)

REAL_B :: ZPREH (NPROMA, 0:NFLEVG)

! -----
! compute pressures
! -----

IF ( NVDVAR > 1 ) THEN

  ! convert ln(pi_S) to pi_S
  ZPREH(KSTART:KEND, NFLEVG) = EXP(PSP(KSTART:KEND))

  ! compute half and full level pressures pi
  CALL GPPREH( &
    & NPROMA , KSTART , KEND   , NFLEVG , VAH    , &
    & VBH    , ZPREH                               &
  & )
  CALL GPXYB( &
    & NPROMA , KSTART , KEND   , NFLEVG , VDELB  , &
    & VC     , ZPREH  , ZDELP  , ZRDELP , ZLNPR  , &
    & ZALPH  , ZRTGR  , ZRPRE  , ZRPP              &
  & )
  CALL GPPREF( &
    & NPROMA , KSTART , KEND   , NFLEVG , VAH    , &
    & VBH    , ZALPH  , ZPREH  , ZPREF             &
  & )

  ! transform NH pressure departure to (p - pi)
  IF ( NPDVAR == 0 ) THEN

    DO JL = 1, NFLEVG
      ZPDEP(KSTART:KEND, JL) = PSPD(KSTART:KEND, JL)* &
        & SITLAF(JL)
    ENDDO

  ELSEIF ( NPDVAR == 1 ) THEN

    ZPDEP(KSTART:KEND, 1:NFLEVG) = PSPD(KSTART:KEND, 1:NFLEVG)* &
      & ZPREF(KSTART:KEND, 1:NFLEVG)

  ELSEIF ( NPDVAR == 2 ) THEN

    ZPDEP(KSTART:KEND, 1:NFLEVG) = ( EXP(PSPD(KSTART:KEND, 1:NFLEVG)) - &
      & _ONE_ )*ZPREF(KSTART:KEND, 1:NFLEVG)

  ENDIF

ENDIF

! -----
! transform svd ---> gw
! -----

! transform svd into -g.dw

IF ( NVDVAR == 0 ) THEN

  DO JL = 1, NFLEVG
    ZGDW(KSTART:KEND, JL) = PSVD(KSTART:KEND, JL)*SIDPHI(JL)
  ENDDO

ELSEIF ( NVDVAR == 1 ) THEN

  DO JL = 1, NFLEVG
    ZGDW(KSTART:KEND, JL) = PSVD(KSTART:KEND, JL)* &
      & RD*PT(KSTART:KEND, JL)*SILNPR(JL)
  ENDDO

ELSEIF ( NVDVAR == 2 ) THEN

  ZGDW(KSTART:KEND, 1:NFLEVG) = PSVD(KSTART:KEND, 1:NFLEVG)* &
    & RD*PT(KSTART:KEND, 1:NFLEVG)*ZLNPR(KSTART:KEND, 1:NFLEVG)

ELSEIF ( NVDVAR == 3 ) THEN

  ZGDW(KSTART:KEND, 1:NFLEVG) = PSVD(KSTART:KEND, 1:NFLEVG)* &
    & RD*PT(KSTART:KEND, 1:NFLEVG)*ZLNPR(KSTART:KEND, 1:NFLEVG)/ &
    & ( ZPDEP(KSTART:KEND, 1:NFLEVG)/ZPREF(KSTART:KEND, 1:NFLEVG) + _ONE_ )

ELSEIF ( NVDVAR == 4 ) THEN

  ZGDW(KSTART:KEND, 1:NFLEVG) = (PSVD(KSTART:KEND, 1:NFLEVG) - &
    & PNHX(KSTART:KEND, 1:NFLEVG))* &
    & RD*PT(KSTART:KEND, 1:NFLEVG)*ZLNPR(KSTART:KEND, 1:NFLEVG)/ &
    & ( ZPDEP(KSTART:KEND, 1:NFLEVG)/ZPREF(KSTART:KEND, 1:NFLEVG) + _ONE_ )

ENDIF

! determine gw at surface (free slip boundary condition)
PGW(KSTART:KEND, NFLEVG) = PUS(KSTART:KEND)*POROGL(KSTART:KEND) &
  & + PVS(KSTART:KEND)*POROGM(KSTART:KEND)

! transform -g.dw into gw
DO JL = NFLEVG, 1, -1
  PGW(KSTART:KEND, JL - 1) = PGW(KSTART:KEND, JL) &
    & + ZGDW(KSTART:KEND, JL)
ENDDO

RETURN
END SUBROUTINE GNHSVD2GW

