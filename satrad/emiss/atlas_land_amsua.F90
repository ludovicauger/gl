SUBROUTINE ATLAS_LAND_AMSUA (PLAT,PLON,PANGLE,PFOV,E_RET,PBATS_VEG)

! ROUTINE.
! --------
!    ATLAS_LAND_AMSUA

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     INTERPOLATE SURFACE EMISSIVITY FROM AN ATLAS

! INPUT.
! ------
!     
!     PLAT - observation latitude
!     PLON - observation longitude
!     PANGLE - observation zenital angle
!     PFOV - Field oF View


! OUTPUT.
! -------
!     E_RET- surface emissivity     
!     PBATS_VEG- BATS vegetation type

! F Karbou, N Bormann   09/05/07 : to caclucate land emissivities at mw frequencies   
! should be modified according to the emissivity atlas file format
! LF Meunier            02/08/12 : high angle parametrization activation using
!                                  namelist key
! LF Meunier            07/09/12 : Optimization (using the grid index) + merge
!                                  of previous _an1 and _an2 routines

USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMEMIS , ONLY : GRID_EMIS_AN1, GRID_EMIS_AN2, GRID_DATA_MODEL, & 
                      & CONST_PAR, LATLAS_PARAM_AMSU, &
                      & ATLAS_GRIDDEF

IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)     :: PLAT
REAL(KIND=JPRB), INTENT(IN)     :: PLON
REAL(KIND=JPRB), INTENT(IN)     :: PANGLE
INTEGER(KIND=JPIM), INTENT(IN)  :: PFOV
REAL(KIND=JPRB), INTENT(OUT)    :: E_RET (4)
REAL(KIND=JPRB), INTENT(OUT)    :: PBATS_VEG

TYPE(ATLAS_GRIDDEF), POINTER    :: ATLAS

INTEGER(KIND=JPIM)  :: ilat_min, ilat_max, ilon_min, ilon_max, ilon_n
INTEGER(KIND=JPIM)  :: indice, ji, jj, iindex, min_index
INTEGER(KIND=JPIM)  :: indicev, cc, FFOV

REAL(KIND=JPRB)     :: min_distance

REAL(KIND=JPRB)     :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ATLAS_LAND_AMSUA',0,ZHOOK_HANDLE)

E_RET(:)= 0._JPRB
indice=0

! Atlas to be used according to the zenithal angle
IF (PANGLE > 30._JPRB) THEN
  ATLAS => GRID_EMIS_AN2
ELSE
  ATLAS => GRID_EMIS_AN1
ENDIF

IF (ATLAS%n_rows > 0_JPIM) THEN

  min_distance=HUGE(min_distance)
  min_index=0_JPIM

  ilat_min = CEILING( ( PLAT - 0.5_JPRB - ATLAS%f_lat ) / ATLAS%d_lat ) + 1_JPIM
  ilat_max =   FLOOR( ( PLAT + 0.5_JPRB - ATLAS%f_lat ) / ATLAS%d_lat ) + 1_JPIM
  IF (ilat_min < 1_JPIM)  ilat_min = 1_JPIM
  IF (ilat_max > ATLAS%n_lat)  ilat_max = ATLAS%n_lat

  ilon_min = CEILING( ( PLON - 0.5_JPRB - ATLAS%f_lon ) / ATLAS%d_lon ) + 1_JPIM
  ilon_max =   FLOOR( ( PLON + 0.5_JPRB - ATLAS%f_lon ) / ATLAS%d_lon ) + 1_JPIM
  ilon_n = (ilon_max-ilon_min)
  IF (ilon_min < 1_JPIM) THEN
    ilon_min = ATLAS%n_lon + ilon_min
  ENDIF

  !CDIR SHORTLOOP
  DO ji = ilat_min, ilat_max
    !CDIR SHORTLOOP
    DO jj = ilon_min, ilon_min+ilon_n
      iindex=ATLAS%index(ji, 1_JPIM + MODULO(jj - 1_JPIM,ATLAS%n_lon))
      IF (iindex > 0_JPIM) THEN
        IF ((ATLAS%atlas(3,iindex) > 0).AND.(ATLAS%atlas(5,iindex) > 0).AND. &
          & (ATLAS%atlas(7,iindex) > 0).AND. (ATLAS%atlas(9,iindex) > 0)) THEN
          indice  = indice+1
          E_RET(1)= E_RET(1) + ATLAS%atlas(3,iindex)
          E_RET(2)= E_RET(2) + ATLAS%atlas(5,iindex)
          E_RET(3)= E_RET(3) + ATLAS%atlas(7,iindex)
          E_RET(4)= E_RET(4) + ATLAS%atlas(9,iindex)
        ENDIF
        ! Find the closest available grid point. Crude approximation: Haversine formula
        ! should be used
        IF (  (PLAT-ATLAS%atlas(2,iindex))**2 + &
            & (PLON-ATLAS%atlas(1,iindex))**2 < min_distance ) THEN
          min_distance = (PLAT-ATLAS%atlas(2,iindex))**2 + &
            & (PLON-ATLAS%atlas(1,iindex))**2
          min_index = iindex
        ENDIF
      ENDIF
    ENDDO
  ENDDO

ENDIF

IF (indice > 0) THEN

  PBATS_VEG=ATLAS%atlas(11,min_index)
  IF (PBATS_VEG == 21) PBATS_VEG=14

  E_RET(:) = E_RET(:) / indice

  IF ( PANGLE > 30._JPRB .AND. LATLAS_PARAM_AMSU ) THEN

    FFOV=PFOV-CONST_PAR

    ! here an angular parametrization is used to estimate the emissivity at high zenith angles
    DO cc=1, 4
      indicev=0

      !CDIR SHORTLOOP
      DO jj=1, GRID_DATA_MODEL%n_rows
        IF ((GRID_DATA_MODEL%atlas(2,jj) == PBATS_VEG) .AND. &
          & (GRID_DATA_MODEL%atlas(1,jj) == cc)) THEN
          indicev=jj
        ENDIF
      ENDDO

      IF (indicev.ne.0) THEN
        E_RET(cc)=E_RET(cc)+ &
          & (GRID_DATA_MODEL%atlas(3,indicev)*FFOV**5)+&
          & (GRID_DATA_MODEL%atlas(4,indicev)*FFOV**4)+&
          & (GRID_DATA_MODEL%atlas(5,indicev)*FFOV**3)+&
          & (GRID_DATA_MODEL%atlas(6,indicev)*FFOV**2)+&
          & (GRID_DATA_MODEL%atlas(7,indicev)*FFOV)
        IF (E_RET(cc) >= 1.0_JPRB) E_RET(cc)=0.9999_JPRB
      ENDIF
    ENDDO       

  ENDIF

! No data found in the atlas file -> default values
ELSE

  PBATS_VEG=-9.09_JPRB
  IF (ABS(PLAT) > 78._JPRB) THEN
    E_RET(:)=0.75_JPRB
  ELSE
    E_RET(:)=0.95005_JPRB
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('ATLAS_LAND_AMSUA',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_LAND_AMSUA
