SUBROUTINE LAND_SURF_TYPE (PLAT,PLON,PBATS_VEG)

! ROUTINE.
! --------
!    LAND_SURF_TYPE

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     GET SURFACE TYPE FROM CLIMATOLOGY

! INPUT.
! ------
!     
!     PLAT - observation latitude
!     PLON - observation longitude


! OUTPUT.
! -------

!     PBATS_VEG- BATS vegetation type

! F Karbou, N Bormann   09/05/07 : to caclucate land emissivities at mw frequencies   
! should be modified according to the emissivity atlas file format
! LF Meunier            07/09/12 : Optimization (using the grid index)

USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMEMIS , ONLY : GRID_EMIS_AN1

IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)  :: PLAT
REAL(KIND=JPRB), INTENT(IN)  :: PLON
REAL(KIND=JPRB), INTENT(OUT) :: PBATS_VEG

INTEGER(KIND=JPIM)  :: ilat_min, ilat_max, ilon_min, ilon_max, ilon_n
INTEGER(KIND=JPIM)  :: indice, ji, jj, iindex, min_index

REAL(KIND=JPRB)     :: min_distance

REAL(KIND=JPRB)     :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('LAND_SURF_TYPE',0,ZHOOK_HANDLE)

indice=0

IF (GRID_EMIS_AN1%n_rows > 0) THEN

  min_distance=HUGE(min_distance)
  min_index=0_JPIM

  ilat_min = CEILING( ( PLAT - 0.5_JPRB - GRID_EMIS_AN1%f_lat ) / GRID_EMIS_AN1%d_lat ) + 1_JPIM
  ilat_max =   FLOOR( ( PLAT + 0.5_JPRB - GRID_EMIS_AN1%f_lat ) / GRID_EMIS_AN1%d_lat ) + 1_JPIM
  IF (ilat_min < 1_JPIM)  ilat_min = 1_JPIM
  IF (ilat_max > GRID_EMIS_AN1%n_lat)  ilat_max = GRID_EMIS_AN1%n_lat

  ilon_min = CEILING( ( PLON - 0.5_JPRB - GRID_EMIS_AN1%f_lon ) / GRID_EMIS_AN1%d_lon ) + 1_JPIM
  ilon_max =   FLOOR( ( PLON + 0.5_JPRB - GRID_EMIS_AN1%f_lon ) / GRID_EMIS_AN1%d_lon ) + 1_JPIM
  ilon_n = (ilon_max-ilon_min)
  IF (ilon_min < 1_JPIM) THEN
    ilon_min = GRID_EMIS_AN1%n_lon + ilon_min
  ENDIF

  !CDIR SHORTLOOP
  DO ji = ilat_min, ilat_max
    !CDIR SHORTLOOP
    DO jj = ilon_min, ilon_min+ilon_n
      iindex=GRID_EMIS_AN1%index(ji, 1_JPIM + MODULO(jj - 1_JPIM,GRID_EMIS_AN1%n_lon))
      IF (iindex > 0_JPIM) THEN
        indice = indice + 1
        ! Find the closest available grid point. Crude approximation: Haversine formula
        ! should be used
        IF (  (PLAT-GRID_EMIS_AN1%atlas(2,iindex))**2 + &
            & (PLON-GRID_EMIS_AN1%atlas(1,iindex))**2 < min_distance ) THEN
          min_distance = (PLAT-GRID_EMIS_AN1%atlas(2,iindex))**2 + &
            & (PLON-GRID_EMIS_AN1%atlas(1,iindex))**2
          min_index = iindex
        ENDIF
      ENDIF
    ENDDO
  ENDDO

ENDIF

IF (indice > 0) THEN

  PBATS_VEG=GRID_EMIS_AN1%atlas(11,min_index)
  IF (PBATS_VEG == 21) PBATS_VEG=14

! No data found in the atlas file -> default values
ELSE

  PBATS_VEG=-9.09_JPRB

ENDIF

IF (LHOOK) CALL DR_HOOK('LAND_SURF_TYPE',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_SURF_TYPE
