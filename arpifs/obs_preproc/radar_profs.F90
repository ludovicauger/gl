!****************************************************************
SUBROUTINE RADAR_PROFS(PLAT,PLON,KOBTYPE,KPROF,PLAT_2D,PLON_2D,KERROR)

! Routine to calculate a series of points to define the neighboring
! box for a radar inversion of the reflectivity column, given the latitude
! and longitude
! of the observation point, the number of the profiles needed kprof and
! the resolution of the box zdist

! Eric Wattrelot, 10 November 2006
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE YOMCST   , ONLY : RPI      ,RA

IMPLICIT NONE

REAL(KIND=JPRB),    INTENT(IN)  :: PLAT           ! Lat of sub-tangent pt [deg]
REAL(KIND=JPRB),    INTENT(IN)  :: PLON           ! Lon of sub-tangent pt [deg]
INTEGER(KIND=JPIM), INTENT(IN)  :: KOBTYPE        ! Number of points
INTEGER(KIND=JPIM), INTENT(IN)  :: KPROF          ! Number of points                 
REAL(KIND=JPRB),    INTENT(OUT) :: PLAT_2D(KPROF) ! Lats of points [deg] 
REAL(KIND=JPRB),    INTENT(OUT) :: PLON_2D(KPROF) ! Lons of points [deg]
INTEGER(KIND=JPIM), INTENT(INOUT) :: KERROR       ! Error code

! local

REAL(KIND=JPRB)          :: ZDIST
INTEGER(KIND=JPIM)       :: I,J,IIPROF,IINTPROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!-------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RADAR_PROFS',0,ZHOOK_HANDLE)


! set the initial interval number value


IINTPROF = INT((SQRT(REAL(KPROF)) - 1)/2.0_JPRB)  ! interval number for loop

! set the value of distance where we want to find a profile

ZDIST = 100000.0_JPRB ! 100 kms pour commencer

! boucle sur les interdistances pour obtenir tous les lat,lon des profiles
! premiers profiles centraux

PLAT_2D(1) = PLAT ! premier profile, obs elle-meme
PLON_2D(1) = PLON ! premier profile, obs elle-meme

IIPROF = 1
DO I = 1, IINTPROF

 IIPROF = IIPROF + 1 
 PLAT_2D(IIPROF) = PLAT + (REAL(I)*ZDIST)/(REAL(IINTPROF)*RA)  
 PLON_2D(IIPROF) = PLON

 IIPROF = IIPROF + 1
 PLAT_2D(IIPROF) = PLAT - (REAL(I)*ZDIST)/(REAL(IINTPROF)*RA)
 PLON_2D(IIPROF) = PLON

 IIPROF = IIPROF + 1 
 PLAT_2D(IIPROF) = PLAT 
 PLON_2D(IIPROF) = PLON + (REAL(I)*ZDIST)/(REAL(IINTPROF)*RA &
  &                *COS(PLAT_2D(IIPROF)))
   
 IIPROF = IIPROF + 1 
 PLAT_2D(IIPROF) = PLAT
 PLON_2D(IIPROF) = PLON -(REAL(I)*ZDIST)/(REAL(IINTPROF)*RA &
  &                *COS(PLAT_2D(IIPROF)))
ENDDO 

IIPROF = NINT(2*(SQRT(REAL(KPROF))))-1
DO I=1, IINTPROF ! boucle sur les intervalles, nombre de latitudes
  DO J=1, IINTPROF ! boucle sur les longitudes, nombre de longitudes par
!latitude
    IIPROF = IIPROF + 1  ! compteur du nombre de profils
    PLAT_2D(IIPROF) = PLAT + (REAL(I)*ZDIST)/(REAL(IINTPROF)*RA)
! condition on latitude
    IF (COS(PLAT_2D(IIPROF))<0._JPRB) THEN 
      IF (PLAT_2D(IIPROF)>RPI/2.) THEN
        PLAT_2D(IIPROF)=RPI-PLAT_2D(IIPROF)
      ELSEIF (PLAT_2D(IIPROF)<-RPI/2.) THEN
        PLAT_2D(IIPROF)=-RPI-PLAT_2D(IIPROF)
      ENDIF        
    ENDIF   
! end of the condition
    PLON_2D(IIPROF) = PLON + (REAL(J)*ZDIST)/(REAL(IINTPROF)*RA &
     &               *COS(PLAT_2D(IIPROF)))

    IIPROF = IIPROF + 1 
    PLAT_2D(IIPROF) = PLAT_2D(IIPROF-1)
    PLON_2D(IIPROF) = PLON - (REAL(J)*ZDIST)/(REAL(IINTPROF)*RA &
     &                *COS(PLAT_2D(IIPROF)))

    IIPROF = IIPROF + 1 
    PLAT_2D(IIPROF) = PLAT - (REAL(I)*ZDIST)/(REAL(IINTPROF)*RA)
    PLON_2D(IIPROF) = PLON + (REAL(J)*ZDIST)/(REAL(IINTPROF)*RA &
     &                *COS(PLAT_2D(IIPROF)))
 
    IIPROF = IIPROF + 1 
    PLAT_2D(IIPROF) = PLAT_2D(IIPROF-1)
    PLON_2D(IIPROF) = PLON - (REAL(J)*ZDIST)/(REAL(IINTPROF)*RA &
     &                *COS(PLAT_2D(IIPROF)))

  ENDDO  !  end loop  longitude interval 
ENDDO ! end loop  latitude interval
! loop for verification of my vicinity
!DO i = 1, kprof
!  WRITE(NULOUT,*)"lat et lon du profile numero",i,"sont",plat_2d(i),plon_2d(i)
!ENDDO

IF (LHOOK) CALL DR_HOOK('RADAR_PROFS',1,ZHOOK_HANDLE)

END SUBROUTINE RADAR_PROFS
