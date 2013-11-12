SUBROUTINE ATLAS_INTERPOLATE (PLAT,PLON,PTOLERANCE,ATLAS,E_RET, &
  NFOUND,NMIN_INDEX,NCOL_OFFSET,NCOL_STEP)

! ROUTINE.
! --------
!    ATLAS_INTERPOLATE

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     INTERPOLATE SURFACE EMISSIVITY FROM AN ATLAS

! INPUT.
! ------
!     
!     PLAT - observation latitude
!     PLON - observation longitude
!     PTOLERANCE - lat/lon tolerance for averaging
!     ATLAS - Atlas to be interpolated
!     NCOL_OFFSET - Number of column to ignore (lon/lat set aside) 
!                   (optional, default=0)
!     NCOL_STEP - Step used will reading data columns (optional, default=1)

! OUTPUT.
! -------
!     E_RET- surface emissivity     
!     NMIN_INDEX - Array index of the closest Atlas point
!     NFOUND - Array index of the closest Atlas point

! LF Meunier            22/03/13 : Original code

USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMEMIS , ONLY : ATLAS_GRIDDEF
!INTF_OFF
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!INTF_ON
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)     :: PLAT
REAL(KIND=JPRB), INTENT(IN)     :: PLON
REAL(KIND=JPRB), INTENT(IN)     :: PTOLERANCE
TYPE(ATLAS_GRIDDEF), INTENT(IN) :: ATLAS
REAL(KIND=JPRB), INTENT(OUT)    :: E_RET(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: NFOUND
INTEGER(KIND=JPIM), INTENT(OUT) :: NMIN_INDEX
INTEGER(KIND=JPIM), INTENT(IN),OPTIONAL :: NCOL_OFFSET
INTEGER(KIND=JPIM), INTENT(IN),OPTIONAL :: NCOL_STEP
!INTF_END

INTEGER(KIND=JPIM)  :: ilat_min, ilat_max, ilon_min, ilon_max, ilon_n
INTEGER(KIND=JPIM)  :: ji, jj, jcol, INCOLS
INTEGER(KIND=JPIM)  :: iindex, iindex_min, iindex_max
INTEGER(KIND=JPIM)  :: ICOL_OFFSET
INTEGER(KIND=JPIM)  :: ICOL_STEP

REAL(KIND=JPIM)     :: zmin_distance, ZLON_DIFF

REAL(KIND=JPRB)     :: ZHOOK_HANDLE

LOGICAL             :: ll_validpoint

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('ATLAS_INTERPOLATE',0,ZHOOK_HANDLE)

! Optional arguments processing
IF (PRESENT(NCOL_OFFSET)) THEN
  ICOL_OFFSET = NCOL_OFFSET
ELSE
  ICOL_OFFSET = 0
ENDIF

IF (PRESENT(NCOL_STEP)) THEN
  ICOL_STEP = NCOL_STEP
ELSE
  ICOL_STEP = 1
ENDIF

! Check if the atlas first two columns are respectively longitude and 
! latitudes
IF (ATLAS%d_lat <= 0 .AND. ATLAS%d_lon <= 0) THEN
  CALL ABOR1('ATLAS_INTERPOLATE: ATLAS CANNOT BE MAPPED ON A GRID')
ENDIF

! Initializations
E_RET(:)= 0._JPRB
INCOLS = SIZE(E_RET)
NFOUND=0

! If there are no data, do nothing
IF (ATLAS%n_rows > 0_JPIM) THEN

  ! Initialization
  zmin_distance=HUGE(zmin_distance)
  NMIN_INDEX=0_JPIM

  ! Calculate the index range for the latitudes...
  ilat_min = CEILING( ( PLAT - PTOLERANCE - ATLAS%f_lat ) / ATLAS%d_lat ) + 1_JPIM
  ilat_max =   FLOOR( ( PLAT + PTOLERANCE - ATLAS%f_lat ) / ATLAS%d_lat ) + 1_JPIM
  IF (ilat_min < 1_JPIM)  ilat_min = 1_JPIM
  IF (ilat_max > ATLAS%n_lat)  ilat_max = ATLAS%n_lat

  ! First scenario: full index (fast, but require more memory )
  IF (ATLAS%d_lat > 0 .AND. ATLAS%d_lon > 0) THEN

    ! Calculate the index range for the longitudes...
    ilon_min = CEILING( ( PLON - PTOLERANCE - ATLAS%f_lon ) / ATLAS%d_lon ) + 1_JPIM
    ilon_max =   FLOOR( ( PLON + PTOLERANCE - ATLAS%f_lon ) / ATLAS%d_lon ) + 1_JPIM
    IF (ATLAS%f_lat_0 > -900._JPRB .AND. ATLAS%f_lon_0 > -900._JPRB) THEN
      ! If it's a global atlas : loop around the 180/-180 longitude
      ilon_n = (ilon_max-ilon_min)
      IF (ilon_min < 1_JPIM) ilon_min = ATLAS%n_lon + ilon_min
    ELSE
      ! If it's limited area atlas : don't do such a sily thing !
      ilon_min = MAX(ilon_min,1_JPIM)
      ilon_max = MIN(ilon_max,ATLAS%n_lon)
      ilon_n = (ilon_max-ilon_min)
    ENDIF

    !CDIR SHORTLOOP
    DO ji = ilat_min, ilat_max
      !CDIR SHORTLOOP
      DO jj = ilon_min, ilon_min+ilon_n
        iindex=ATLAS%index(ji, 1_JPIM + MODULO(jj - 1_JPIM,ATLAS%n_lon))
        IF (iindex > 0_JPIM) THEN

          ! Accumulate values (if correct)
          ll_validpoint = .TRUE.
          !CDIR SHORTLOOP
          DO jcol = 1,INCOLS
            IF (ATLAS%atlas(3+ICOL_OFFSET+(jcol-1)*ICOL_STEP,iindex) <= 0) &
              & ll_validpoint = .FALSE.
          ENDDO
          IF (ll_validpoint) THEN
            NFOUND  = NFOUND + 1
            !CDIR SHORTLOOP
            DO jcol = 1,INCOLS
              E_RET(jcol) = E_RET(jcol) + &
                          & ATLAS%atlas(3+ICOL_OFFSET+(jcol-1)*ICOL_STEP,iindex)
            ENDDO
          ENDIF
          ! Find the closest available grid point. Crude approximation: Haversine formula
          ! should be used
          IF (  (PLAT-ATLAS%atlas(2,iindex))**2 + &
              & (PLON-ATLAS%atlas(1,iindex))**2 < zmin_distance ) THEN
            zmin_distance = (PLAT-ATLAS%atlas(2,iindex))**2 + &
              & (PLON-ATLAS%atlas(1,iindex))**2
            NMIN_INDEX = iindex
          ENDIF

        ENDIF
      ENDDO
    ENDDO

  ! Second scenario: partial latitude index (slower, but require little memory )
  ELSE

    ! Find the first index matching the latitude...
    iindex_min = 0_JPIM
    DO WHILE (iindex_min == 0_JPIM .AND. ilat_min <= ilat_max)
      iindex_min = ATLAS%index(ilat_min, 1_JPIM) 
      ilat_min = ilat_min + 1
    ENDDO

    IF (iindex_min > 0_JPIM) THEN
     
      ! Find the last index... 
      ilat_max = ilat_max + 1
      iindex_max = 0_JPIM
      DO WHILE (iindex_max <= 0_JPIM .AND. ilat_max <= ATLAS%n_lat)
        iindex_max = ATLAS%index(ilat_max, 1_JPIM) - 1
        ilat_max = ilat_max + 1
      ENDDO
      ! If no index is found, just reach the end of the array
      IF (iindex_max <= 0_JPIM) iindex_max = ATLAS%n_rows

      DO iindex = iindex_min, iindex_max
      ! Is the longitude ok (If the atlas is global, deal with 180/-180) ?
        ZLON_DIFF = ABS(PLON - ATLAS%atlas(1,iindex))
        IF (ZLON_DIFF <= PTOLERANCE .OR. ( &
        &  ATLAS%f_lat_0 > -900._JPRB .AND. ATLAS%f_lon_0 > -900._JPRB .AND. &
        &  ZLON_DIFF >= 360._JPRB - PTOLERANCE)) THEN

          ! Accumulate values (if correct)
          ll_validpoint = .TRUE.
          !CDIR SHORTLOOP
          DO jcol = 1,INCOLS
            IF (ATLAS%atlas(3+ICOL_OFFSET+(jcol-1)*ICOL_STEP,iindex) <= 0) &
              & ll_validpoint = .FALSE.
          ENDDO
          IF (ll_validpoint) THEN
            NFOUND  = NFOUND + 1
            !CDIR SHORTLOOP
            DO jcol = 1,INCOLS
              E_RET(jcol) = E_RET(jcol) + &
                          & ATLAS%atlas(3+ICOL_OFFSET+(jcol-1)*ICOL_STEP,iindex)
            ENDDO
          ENDIF
          ! Find the closest available grid point. Crude approximation: Haversine formula
          ! should be used
          IF (  (PLAT-ATLAS%atlas(2,iindex))**2 + &
              & (PLON-ATLAS%atlas(1,iindex))**2 < zmin_distance ) THEN
            zmin_distance = (PLAT-ATLAS%atlas(2,iindex))**2 + &
              & (PLON-ATLAS%atlas(1,iindex))**2
            NMIN_INDEX = iindex
          ENDIF

        ENDIF
      ENDDO
      
    ENDIF

  ENDIF

  ! Calculate the mean...
  IF (NFOUND > 0) THEN
    !CDIR SHORTLOOP
    DO jcol = 1, INCOLS
      E_RET(jcol) = E_RET(jcol) / NFOUND
    ENDDO
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('ATLAS_INTERPOLATE',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_INTERPOLATE
