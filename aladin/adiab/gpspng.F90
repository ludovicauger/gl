SUBROUTINE GPSPNG( &
  & KSTART  ,&! (I)   start of work
  & KEND    ,&! (I)   end of work
  & POROGL  ,&! (I)   zonal derivative of surface geopotential
  & POROGM  ,&! (I)   meridional derivative of surface geopotential
  & POROGLL ,&! (I)   xx-derivative of surface geopotential
  & POROGMM ,&! (I)   yy-derivative of surface geopotential
  & POROGLM ,&! (I)   xy-derivative of surface geopotential
  & PSPT0   ,&! (I)   ln(pi_S)
  & PSPT0L  ,&! (I)   zonal derivative of ln(pi_S)
  & PSPT0M  ,&! (I)   meridional derivative of ln(pi_S)
  & PUT0    ,&! (I/O) U-wind
  & PUT0L   ,&! (I/O) zonal derivative of U-wind
  & PVT0    ,&! (I/O) V-wind
  & PVT0L   ,&! (I/O) zonal derivative of V-wind
  & PDIVT0  ,&! (I/O) divergence
  & PVORT0  ,&! (I/O) vorticidy
  & PTT0    ,&! (I/O) temperature
  & PTT0L   ,&! (I/O) zonal derivative of temperature
  & PTT0M   ,&! (I/O) meridional derivative of temperature
  & PQT0    ,&! (I/O) specific humidity
  & PQT0L   ,&! (I/O) zonal derivative of specific humidity
  & PQT0M   ,&! (I/O) meridional derivative of specific humidity
  & PO3T0   ,&! (I/O) ozone fraction
  & PO3T0L  ,&! (I/O) zonal derivative of ozone fraction
  & PO3T0M  ,&! (I/O) meridional derivative of ozone fraction
  & PLT0    ,&! (I/O) liquid water fraction
  & PLT0L   ,&! (I/O) zonal derivative of liquid water fraction
  & PLT0M   ,&! (I/O) meridional derivative of liquid water fraction
  & PIT0    ,&! (I/O) ice fraction
  & PIT0L   ,&! (I/O) zonal derivative of ice fraction
  & PIT0M   ,&! (I/O) meridional derivative of ice fraction
  & PAT0    ,&! (I/O) cloud fraction
  & PSPD0   ,&! (I/O) NH pressure departure
  & PSPD0L  ,&! (I/O) zonal derivative of NH pressure departure
  & PSPD0M  ,&! (I/O) meridional derivative of NH pressure departure
  & PSVD0   ,&! (I/O) (pseudo)vertical divergence
  & PSVD0L  ,&! (I/O) zonal derivative of (pseudo)vertical divergence
  & PSVD0M  ,&! (I/O) meridional derivative of (pseudo)vertical divergence
  & PSVT0   ,&! (I/O) passive scalar fraction
  & PSVT0L  ,&! (I/O) zonal derivative of passive scalar fraction
  & PSVT0M   &! (I/O) meridional derivative of passive scalar fraction
& )

! GPSPNG - gridpoint sponge for vertical plane 2D model

! Purpose.
! --------
!    Perform relaxation towards background state in upper part 
!    of model domain.
!    See SUPONG for description of sponge deficiencies.

! Explicit arguments :
! --------------------
!    See interface

! Implicit arguments :
! --------------------

! Method.
! -------
!    Temperature and U, V components of wind are relaxed
!    to horizontaly homogeneous background state, determined
!    by profiles RT_SPNG, RU_SPNG, RV_SPNG. Other quantities
!    including horizontal gradients are relaxed to zero.
!    For NH case sponge is applied to vertical velocity w
!    rather than (pseudo)vertical divergence vd.

! Externals.
! ----------

! Reference.
! ----------
!    ECMWF Research Department documentation of the IFS

! Author.
! -------
!    Jozef Vivoda (SHMI)

! Modifications.
! --------------
!  15-05-1999, J. Vivoda:
!    Original.
!
!  11-10-2002, J. Masek:
!    Addition of new sponge (correct diagnostics of w), comments, 
!    cleaning.
!  31-01-2003, P.Smolikova: changed call to GNHX
!
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0 , ONLY : LNHDYN
USE YOMDIM , ONLY : NFLEVG , NFTHER , NFPASS , NPROMA , NPROMNH, &
                  & LGPQ   , LGPO3  , LGPL   , LGPI   , LGPA   , &
                  & LSPQ   , LSPO3  , LSPL   , LSPI   , LSPA   , &
                  & LUVDER , LGRAQ  , LVOR   , NSPEC2
USE YOMDYN , ONLY : SIDPHI
USE YOMDYNA, ONLY : NVDVAR
USE YOMLUN , ONLY : NULOUT
USE YOMPONG, ONLY : NSPONGE, REPONGF, REPONGH, RT_SPNG, RU_SPNG, &
                  & RV_SPNG

IMPLICIT NONE

INTERFACE
#include "edir_trans.h"
#include "einv_trans.h"
END INTERFACE

! -----
! ARGUMENTS
! -----

INTEGER_M :: KSTART, KEND

REAL_B, INTENT(IN) :: POROGL (NPROMA)
REAL_B, INTENT(IN) :: POROGM (NPROMA)
REAL_B, INTENT(IN) :: POROGLL(NPROMNH)
REAL_B, INTENT(IN) :: POROGMM(NPROMNH)
REAL_B, INTENT(IN) :: POROGLM(NPROMNH)
REAL_B, INTENT(IN) :: PSPT0  (NPROMA)
REAL_B, INTENT(IN) :: PSPT0L (NPROMA)
REAL_B, INTENT(IN) :: PSPT0M (NPROMA)

REAL_B, INTENT(INOUT) :: PUT0  (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PUT0L (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PVT0  (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PVT0L (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PDIVT0(NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PVORT0(NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PTT0  (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PTT0L (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PTT0M (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PQT0  (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PQT0L (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PQT0M (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PLT0  (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PLT0L (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PLT0M (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PIT0  (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PIT0L (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PIT0M (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PAT0  (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PO3T0 (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PO3T0L(NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PO3T0M(NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PSPD0 (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PSPD0L(NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PSPD0M(NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PSVD0 (NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PSVD0L(NPROMA, NFLEVG)
REAL_B, INTENT(INOUT) :: PSVD0M(NPROMA, NFLEVG)

REAL_B, INTENT(INOUT) :: PSVT0 (NPROMA, NFLEVG, NFPASS)
REAL_B, INTENT(INOUT) :: PSVT0L(NPROMA, NFLEVG, NFPASS)
REAL_B, INTENT(INOUT) :: PSVT0M(NPROMA, NFLEVG ,NFPASS)

! -----
! LOCAL VARIABLES
! -----

INTEGER_M :: JL, JVAR

REAL_B :: ZUSM  (NPROMA)
REAL_B :: ZVSM  (NPROMA)

REAL_B :: ZGW   (NPROMA, 0:NFLEVG)
REAL_B :: ZGWL  (NPROMA, 0:NFLEVG)
REAL_B :: ZGWM  (NPROMA, 0:NFLEVG)
REAL_B :: ZNHX  (NPROMA,   NFLEVG)

REAL_B :: ZRM   (NPROMA, 1, 1)
REAL_B :: ZRMOUT(NPROMA, 3, 1)

REAL_B :: ZSPM(1, NSPEC2)

! -----
! transform vd ---> gw (g times vertical velocity w)
! -----

IF ( LNHDYN ) THEN

  IF ( NSPONGE == 1 ) THEN

    ! -----
    ! OLD SPONGE (correct only for d_hat)
    ! -----

    ! calculate meridional derivatives of U, V at lowest full level
    ZUSM(KSTART:KEND) = PVT0L (KSTART:KEND, NFLEVG) - &
      & PVORT0(KSTART:KEND, NFLEVG)
    ZVSM(KSTART:KEND) = PDIVT0(KSTART:KEND, NFLEVG) - &
      & PUT0L (KSTART:KEND, NFLEVG)

    ! bottom half level - free slip boundary condition
    ZGW(KSTART:KEND, NFLEVG) = &
      & PUT0(KSTART:KEND, NFLEVG)*POROGL(KSTART:KEND) + &
      & PVT0(KSTART:KEND, NFLEVG)*POROGM(KSTART:KEND)
    ZGWL(KSTART:KEND, NFLEVG) = &
      & PUT0L(KSTART:KEND, NFLEVG)*POROGL (KSTART:KEND) + &
      & PUT0 (KSTART:KEND, NFLEVG)*POROGLL(KSTART:KEND) + &
      & PVT0L(KSTART:KEND, NFLEVG)*POROGM (KSTART:KEND) + &
      & PVT0 (KSTART:KEND, NFLEVG)*POROGLM(KSTART:KEND)
    ZGWM(KSTART:KEND, NFLEVG) = &
      & ZUSM (KSTART:KEND        )*POROGL (KSTART:KEND) + &
      & PUT0 (KSTART:KEND, NFLEVG)*POROGLM(KSTART:KEND) + &
      & ZVSM (KSTART:KEND        )*POROGM (KSTART:KEND) + &
      & PVT0 (KSTART:KEND, NFLEVG)*POROGMM(KSTART:KEND)

    ! upper half levels
    DO JL = NFLEVG, 1, -1

      ZGW (KSTART:KEND, JL - 1) = ZGW (KSTART:KEND, JL) + &
        & PSVD0 (KSTART:KEND, JL) * SIDPHI(JL)
      ZGWL(KSTART:KEND, JL - 1) = ZGWL(KSTART:KEND, JL) + &
        & PSVD0L(KSTART:KEND, JL) * SIDPHI(JL)
      ZGWM(KSTART:KEND, JL - 1) = ZGWM(KSTART:KEND, JL) + &
        & PSVD0M(KSTART:KEND, JL) * SIDPHI(JL)

    ENDDO

  ELSEIF ( NSPONGE == 2 ) THEN

    ! -----
    ! NEW SPONGE
    ! -----

    ! compute X-term (needed for d_4)
    IF ( NVDVAR == 4 ) THEN

      CALL GNHX( NPROMA   , &
        & KSTART , KEND   , POROGL , POROGM , POROGLL, &
        & POROGLM, POROGMM, PSPT0  , PSPT0L , PSPT0M , &
        & PTT0   , PTT0L  , PTT0M  , PQT0   , PQT0L  , &
        & PQT0M  , PLT0   , PLT0L  , PLT0M  , PIT0   , &
        & PIT0L  , PIT0M  , PUT0   , PUT0L  , PVT0   , &
        & PVT0L  , PVORT0 , PDIVT0 , PSPD0  , PSPD0L , &
        & PSPD0M , ZNHX                                &
      & )

    ELSE

      ! X-term will not be used, but initialize it with zeros
      ZNHX(:, :) = _ZERO_

    ENDIF

    ! transform vd ---> gw (g times verical velocity w)
    CALL GNHSVD2GW( &
      & KSTART , KEND   , PSPT0           , PTT0            , PSPD0  , &
      & POROGL , POROGM , PUT0(:, NFLEVG) , PVT0(:, NFLEVG) , ZNHX   , &
      & PSVD0  , ZGW                                                   &
    & )

  ENDIF

ENDIF

! -----
! perform sponge calculation
! -----

! top level for vertical velocity
IF ( LNHDYN ) THEN
  ZGW(KSTART:KEND, 0) = REPONGH(0)*ZGW(KSTART:KEND, 0)
ENDIF

! loop through levels
DO JL = 1, NFLEVG

  ! U and V wind
  PUT0(KSTART:KEND, JL) = &
    & REPONGF(JL)*(PUT0(KSTART:KEND, JL) - RU_SPNG(JL)) + RU_SPNG(JL)
  PVT0(KSTART:KEND, JL) = &
    & REPONGF(JL)*(PVT0(KSTART:KEND, JL) - RV_SPNG(JL)) + RV_SPNG(JL)

  ! divergence
  PDIVT0(KSTART:KEND, JL) = REPONGF(JL)*PDIVT0(KSTART:KEND, JL)

  ! vorticity
  IF ( LVOR ) THEN
    PVORT0(KSTART:KEND, JL) = REPONGF(JL)*PVORT0(KSTART:KEND, JL)
  ENDIF

  ! zonal derivatives of U, V
  IF ( LUVDER ) THEN
    PUT0L(KSTART:KEND, JL) = REPONGF(JL)*PUT0L(KSTART:KEND, JL)
    PVT0L(KSTART:KEND, JL) = REPONGF(JL)*PVT0L(KSTART:KEND, JL)
  ENDIF

  ! temperature
  IF ( NFTHER >= 1 ) THEN
    PTT0 (KSTART:KEND, JL) = &
      & REPONGF(JL)*(PTT0(KSTART:KEND, JL) - RT_SPNG(JL)) + RT_SPNG(JL)
    PTT0L(KSTART:KEND, JL) = REPONGF(JL)*PTT0L(KSTART:KEND, JL)
    PTT0M(KSTART:KEND, JL) = REPONGF(JL)*PTT0M(KSTART:KEND, JL)
  ENDIF

  ! specific humidity
  IF ( LSPQ.OR.LGPQ ) THEN
    PQT0(KSTART:KEND, JL) = REPONGF(JL)*PQT0(KSTART:KEND, JL)
    IF(LGRAQ) THEN
      PQT0L(KSTART:KEND, JL) = REPONGF(JL)*PQT0L(KSTART:KEND, JL)
      PQT0M(KSTART:KEND, JL) = REPONGF(JL)*PQT0M(KSTART:KEND, JL)
    ENDIF
  ENDIF

  ! ozone
  IF ( LSPO3.OR.LGPO3 ) THEN
    PO3T0 (KSTART:KEND, JL) = REPONGF(JL)*PO3T0 (KSTART:KEND, JL)
    PO3T0L(KSTART:KEND, JL) = REPONGF(JL)*PO3T0L(KSTART:KEND, JL)
    PO3T0M(KSTART:KEND, JL) = REPONGF(JL)*PO3T0M(KSTART:KEND, JL)
  ENDIF

  ! liquid water
  IF ( LSPL.OR.LGPL ) THEN
    PLT0(KSTART:KEND, JL) = REPONGF(JL)*PLT0(KSTART:KEND, JL)
    IF ( LGRAQ ) THEN
      PLT0L(KSTART:KEND, JL) = REPONGF(JL)*PLT0L(KSTART:KEND, JL)
      PLT0M(KSTART:KEND, JL) = REPONGF(JL)*PLT0M(KSTART:KEND, JL)
    ENDIF
  ENDIF
 
  ! ice
  IF ( LSPI.OR.LGPI ) THEN
    PIT0(KSTART:KEND, JL) = REPONGF(JL)*PIT0(KSTART:KEND, JL)
    IF ( LGRAQ ) THEN
      PIT0L(KSTART:KEND, JL) = REPONGF(JL)*PIT0L(KSTART:KEND, JL)
      PIT0M(KSTART:KEND, JL) = REPONGF(JL)*PIT0M(KSTART:KEND, JL)
    ENDIF
  ENDIF

  ! cloud fraction
  IF ( LSPA.OR.LGPA ) THEN
    PAT0(KSTART:KEND, JL) = REPONGF(JL)*PAT0(KSTART:KEND, JL)
  ENDIF

  ! passive scalars
  DO JVAR = 1, NFPASS
    PSVT0 (KSTART:KEND, JL, JVAR) = &
      & REPONGF(JL)*PSVT0 (KSTART:KEND, JL, JVAR)
    PSVT0L(KSTART:KEND, JL, JVAR) = &
      & REPONGF(JL)*PSVT0L(KSTART:KEND, JL, JVAR)
    PSVT0M(KSTART:KEND, JL, JVAR) = &
      & REPONGF(JL)*PSVT0M(KSTART:KEND, JL, JVAR)
  ENDDO

  ! NH variables
  IF ( LNHDYN ) THEN

    ! NH pressure departure
    PSPD0 (KSTART:KEND, JL) = REPONGF(JL)*PSPD0 (KSTART:KEND, JL)
    PSPD0L(KSTART:KEND, JL) = REPONGF(JL)*PSPD0L(KSTART:KEND, JL)
    PSPD0M(KSTART:KEND, JL) = REPONGF(JL)*PSPD0M(KSTART:KEND, JL)

    ! gw (g times vertical velocity w)
    ZGW(KSTART:KEND, JL) = REPONGH(JL)*ZGW(KSTART:KEND, JL)
    IF ( NSPONGE == 1 ) THEN
      ZGWL(KSTART:KEND, JL) = REPONGH(JL)*ZGWL(KSTART:KEND, JL)
      ZGWM(KSTART:KEND, JL) = REPONGH(JL)*ZGWM(KSTART:KEND, JL)
    ENDIF

  ENDIF

ENDDO

! -----
! transform gw ---> vd, compute derivatives of vd
! -----

IF ( LNHDYN ) THEN

  IF ( NSPONGE == 1 ) THEN

    ! -----
    ! OLD SPONGE (correct only for d_hat)
    ! -----

    DO JL = 1, NFLEVG

      PSVD0 (KSTART:KEND, JL) = &
        & (ZGW (KSTART:KEND, JL - 1) - ZGW (KSTART:KEND, JL))/SIDPHI(JL)
      PSVD0L(KSTART:KEND, JL) = &
        & (ZGWL(KSTART:KEND, JL - 1) - ZGWL(KSTART:KEND, JL))/SIDPHI(JL)
      PSVD0M(KSTART:KEND, JL) =  &
        & (ZGWM(KSTART:KEND, JL - 1) - ZGWM(KSTART:KEND, JL))/SIDPHI(JL)

    ENDDO

  ELSEIF ( NSPONGE == 2 ) THEN

    ! -----
    ! NEW SPONGE
    ! -----

    ! compute X-term (needed for d_4)
    IF ( NVDVAR == 4 ) THEN

      CALL GNHX( NPROMA   , &
        & KSTART , KEND   , POROGL , POROGM , POROGLL, &
        & POROGLM, POROGMM, PSPT0  , PSPT0L , PSPT0M , &
        & PTT0   , PTT0L  , PTT0M  , PQT0   , PQT0L  , &
        & PQT0M  , PLT0   , PLT0L  , PLT0M  , PIT0   , &
        & PIT0L  , PIT0M  , PUT0   , PUT0L  , PVT0   , &
        & PVT0L  , PVORT0 , PDIVT0 , PSPD0  , PSPD0L , &
        & PSPD0M , ZNHX                                &
      & )

    ENDIF

    ! transform gw ---> vd
    CALL GNHGW2SVD( &
      & KSTART , KEND   , PSPT0  , PTT0   , PSPD0  , &
      & ZNHX   , ZGW    , PSVD0                                       &
    & )

    ! compute grad(vd) - dirty part using spectral transforms
    DO JL = 1, NFLEVG

      ZRM(1:NPROMA, 1, 1) = PSVD0(1:NPROMA, JL)

      CALL EDIR_TRANS(PGP = ZRM   , PSPSCALAR = ZSPM, KPROMA = NPROMA)
      CALL EINV_TRANS(PGP = ZRMOUT, PSPSCALAR = ZSPM, KPROMA = NPROMA, &
      & LDSCDERS = .TRUE.)

      PSVD0L(1:NPROMA, JL) = ZRMOUT(1:NPROMA, 3, 1)
      PSVD0M(1:NPROMA, JL) = ZRMOUT(1:NPROMA, 2, 1)

      ! this is for consistency between vd and grad(vd)
      PSVD0 (1:NPROMA, JL) = ZRMOUT(1:NPROMA, 1, 1)

    ENDDO

  ENDIF

ENDIF

! -----

RETURN
END SUBROUTINE GPSPNG

