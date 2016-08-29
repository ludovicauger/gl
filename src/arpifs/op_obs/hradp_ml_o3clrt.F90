SUBROUTINE HRADP_ML_O3CLRT(KLEN, KLEV, PPRESF, PO3)
! Purpose :
! -------
!   *HRADP_ML_O3CLRT* : Interpolate the climatological ozone profile at given
!                       pressure levels

! Interface :
! ---------
!   *CALL* HRADP_ML_O3CLRT(KLEN, KLEV, PPRESF, PO3)

! Input :
! -----
!   KLEN    : Number of points to process
!   KLEV    : Number of pressure levels to interpolate to
!   PPRESF  : Pressure at each level, for each point

! Output :
! ------
!   PO3     : Interpolated ozone profiles

! Externals :
! ---------
!   None.

! Method :
! ------
!   Log-Linear interpolation.

! Author :
! ------
!   9-May-2014 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------

! End Modifications
! ----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM,   JPRB
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMSATS  , ONLY : O3CLRT_N, O3CLRT_P, O3CLRT

! ----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: KLEN, KLEV
REAL(KIND=JPRB), INTENT(IN)     :: PPRESF(KLEN, KLEV)
REAL(KIND=JPRB), INTENT(OUT)    :: PO3(KLEN, KLEV)

! ----------------------------------------------------------------------------

REAL(KIND=JPRB)     :: ZHOOK_HANDLE
INTEGER(KIND=JPIM)  :: JLEV, JOBS
INTEGER(KIND=JPIM)  :: IDOWN(KLEN)
REAL(KIND=JPRB)     :: ZDOWN_W

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('HRADP_ML_O3CLRT',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

IDOWN(:) = 1

DO JLEV = 1, KLEV
  DO JOBS = 1,KLEN
    DO WHILE (O3CLRT_P(IDOWN(JOBS)) <= PPRESF(JOBS, JLEV))
      IDOWN(JOBS) = IDOWN(JOBS) + 1
    ENDDO
    ! Log-Linear inpertolation
    IF (IDOWN(JOBS) > 1 .AND. IDOWN(JOBS) <= O3CLRT_N) THEN
      ZDOWN_W = LOG(PPRESF(JOBS, JLEV) / O3CLRT_P(IDOWN(JOBS) - 1)) / &
              & LOG(O3CLRT_P(IDOWN(JOBS)) / O3CLRT_P(IDOWN(JOBS) - 1))
      PO3(JOBS, JLEV) = (1._JPRB - ZDOWN_W) * O3CLRT(IDOWN(JOBS) - 1) + &
                      & ZDOWN_W * O3CLRT(IDOWN(JOBS))
    ELSE
      ! Current PPRESF(JOBS, JLEV) is located above climatological profil
      IF (IDOWN(JOBS) == 1) THEN
        PO3(JOBS, JLEV) = O3CLRT(1)
      ! Current PPRESF(JOBS, JLEV) is located below climatological profil
      ELSE
        PO3(JOBS, JLEV) = O3CLRT(O3CLRT_N)
      ENDIF
    ENDIF
  ENDDO
ENDDO

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('HRADP_ML_O3CLRT',1,ZHOOK_HANDLE)

END SUBROUTINE HRADP_ML_O3CLRT
