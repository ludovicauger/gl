SUBROUTINE LAND_SSMIS (PLAT,PLON,E_RET, PBATS_VEG)
 
! ROUTINE.
! --------
!    LAND_SSMIS

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     INTERPOLATE SURFACE EMISSIVITY FROM AN ATLAS

! INPUT.
! ------
!     
!     PLAT - observation latitude
!     PLON - observation longitude


! OUTPUT.
! -------
!     E_RET- surface emissivity     
!     PBATS_VEG- BATS vegetation type

! F Karbou, N Bormann   09/05/07 : to caclucate land emissivities at mw frequencies
! should be modified according to the atlas file format
! LF Meunier            07/09/12 : Optimization (using the grid index)
   
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK   

USE YOMEMIS , ONLY  : GRID_ATLAS_SSMIS
       
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)   :: PLAT
REAL(KIND=JPRB), INTENT(IN)   :: PLON
REAL(KIND=JPRB), INTENT(OUT)  :: PBATS_VEG
REAL(KIND=JPRB), INTENT(OUT)  :: E_RET(8)

INTEGER(KIND=JPIM)  :: ilat_min, ilat_max, ilon_min, ilon_max, ilon_n
INTEGER(KIND=JPIM)  :: indice, ji, jj, iindex, min_index
 
REAL(KIND=JPRB) :: r19h,r19v,r22v,r37v,r37h,r50v,r91v,r91h
REAL(KIND=JPRB) :: min_distance

REAL(KIND=JPRB) :: ZHOOK_HANDLE

            
IF (LHOOK) CALL DR_HOOK('LAND_SSMIS',0,ZHOOK_HANDLE)

r19v = 0.0
r19h = 0.0
r22v = 0.0
r37v = 0.0
r37h = 0.0
r50v = 0.0
r91h = 0.0
r91v = 0.0
  
indice=0

IF (GRID_ATLAS_SSMIS%n_rows > 0) THEN

  min_distance=HUGE(min_distance)
  min_index=0_JPIM

  ilat_min = CEILING( ( PLAT - 0.5_JPRB - GRID_ATLAS_SSMIS%f_lat ) / GRID_ATLAS_SSMIS%d_lat ) + 1_JPIM
  ilat_max =   FLOOR( ( PLAT + 0.5_JPRB - GRID_ATLAS_SSMIS%f_lat ) / GRID_ATLAS_SSMIS%d_lat ) + 1_JPIM
  IF (ilat_min < 1_JPIM)  ilat_min = 1_JPIM
  IF (ilat_max > GRID_ATLAS_SSMIS%n_lat)  ilat_max = GRID_ATLAS_SSMIS%n_lat

  ilon_min = CEILING( ( PLON - 0.5_JPRB - GRID_ATLAS_SSMIS%f_lon ) / GRID_ATLAS_SSMIS%d_lon ) + 1_JPIM
  ilon_max =   FLOOR( ( PLON + 0.5_JPRB - GRID_ATLAS_SSMIS%f_lon ) / GRID_ATLAS_SSMIS%d_lon ) + 1_JPIM
  ilon_n = (ilon_max-ilon_min)
  IF (ilon_min < 1_JPIM) THEN
    ilon_min = GRID_ATLAS_SSMIS%n_lon + ilon_min
  ENDIF

  !CDIR SHORTLOOP
  DO ji = ilat_min, ilat_max
    !CDIR SHORTLOOP
    DO jj = ilon_min, ilon_min+ilon_n
      iindex=GRID_ATLAS_SSMIS%index(ji, 1_JPIM + MODULO(jj - 1_JPIM,GRID_ATLAS_SSMIS%n_lon))
      IF (iindex > 0_JPIM) THEN
        IF ((GRID_ATLAS_SSMIS%atlas(9,iindex) > 0 ).AND.(GRID_ATLAS_SSMIS%atlas(7,iindex) > 0 ).AND. &
          & (GRID_ATLAS_SSMIS%atlas(5,iindex) > 0 ).AND.(GRID_ATLAS_SSMIS%atlas(13,iindex) > 0).AND. &
          & (GRID_ATLAS_SSMIS%atlas(11,iindex) > 0).AND.(GRID_ATLAS_SSMIS%atlas(3,iindex) > 0 ).AND. &
          & (GRID_ATLAS_SSMIS%atlas(17,iindex) > 0).AND.(GRID_ATLAS_SSMIS%atlas(15,iindex) > 0)) THEN
          indice  = indice+1
          r19v = r19v + GRID_ATLAS_SSMIS%atlas(9,iindex)
          r19h = r19h + GRID_ATLAS_SSMIS%atlas(7,iindex)
          r22v = r22v + GRID_ATLAS_SSMIS%atlas(5,iindex)
          r37v = r37v + GRID_ATLAS_SSMIS%atlas(13,iindex)
          r37h = r37h + GRID_ATLAS_SSMIS%atlas(11,iindex)
          r50v = r50v + GRID_ATLAS_SSMIS%atlas(3,iindex)
          r91v = r91v + GRID_ATLAS_SSMIS%atlas(17,iindex)
          r91h = r91h + GRID_ATLAS_SSMIS%atlas(15,iindex) 
        ENDIF
        ! Find the closest available grid point. Crude approximation: Haversine formula
        ! should be used
        IF (  (PLAT-GRID_ATLAS_SSMIS%atlas(2,iindex))**2 + &
            & (PLON-GRID_ATLAS_SSMIS%atlas(1,iindex))**2 < min_distance ) THEN
          min_distance = (PLAT-GRID_ATLAS_SSMIS%atlas(2,iindex))**2 + &
            & (PLON-GRID_ATLAS_SSMIS%atlas(1,iindex))**2
          min_index = iindex
        ENDIF
      ENDIF
    ENDDO
  ENDDO

ENDIF

IF (indice > 0) THEN

  PBATS_VEG=GRID_ATLAS_SSMIS%atlas(3,min_index)

  E_RET(1)=r19v/indice
  E_RET(2)=r19h/indice
  E_RET(3)=r22v/indice
  E_RET(4)=r37v/indice
  E_RET(5)=r37h/indice
  E_RET(6)=r50v/indice
  E_RET(7)=r91v/indice
  E_RET(8)=r91h/indice

ELSE

  PBATS_VEG=-9.09
  E_RET(:)=-9.09       

ENDIF

IF (LHOOK) CALL DR_HOOK('LAND_SSMIS',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_SSMIS
