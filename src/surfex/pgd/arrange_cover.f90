!     #########################
      SUBROUTINE ARRANGE_COVER
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################
!
!!**** *ARRANGE_COVER*
!!
!!    PURPOSE
!!    -------
!!
!!    change water (not lake) to nature and/or town to rock : arrange cover properly
!!
!!    METHOD
!!    ------
!!
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    B. Decharme        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    03/2009
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
!
USE MODD_SURF_ATM_n,     ONLY : LWATER_TO_NATURE, LTOWN_TO_ROCK
!
USE MODD_DATA_COVER,     ONLY : XDATA_TOWN, XDATA_NATURE, XDATA_WATER,        &
                                XDATA_ROOT_DEPTH, XDATA_GROUND_DEPTH,         &
                                XDATA_VEGTYPE, XDATA_LAI, XDATA_LAI_ALL_YEARS 
!
USE MODD_DATA_COVER_PAR, ONLY : NVEGTYPE, JPCOVER, NROCK, NWATER, NVT_ROCK, NVEGTYPE
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
REAL     :: ZWORK
!
INTEGER  :: JCOVER, JVEGTYPE
!
!-------------------------------------------------------------------------------
! Change water (not lake) to nature
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ARRANGE_COVER',0,ZHOOK_HANDLE)
IF(LWATER_TO_NATURE)THEN
  DO JCOVER=1,JPCOVER
     IF(JCOVER/=NWATER.AND.XDATA_WATER(JCOVER)>0.0)THEN
       XDATA_NATURE(JCOVER)=XDATA_NATURE(JCOVER)+XDATA_WATER (JCOVER)
       XDATA_WATER (JCOVER)=0.0
     ENDIF
  ENDDO
ENDIF
!
!-------------------------------------------------------------------------------
! Change town to rock but keep other natural fraction
!-------------------------------------------------------------------------------
!
IF(LTOWN_TO_ROCK)THEN
  DO JCOVER=1,JPCOVER
     IF(XDATA_TOWN(JCOVER)>0.0)THEN
!
       ZWORK=XDATA_NATURE(JCOVER)+XDATA_TOWN(JCOVER)
!       
       DO JVEGTYPE=1,NVEGTYPE
             XDATA_VEGTYPE(JCOVER,JVEGTYPE)=XDATA_VEGTYPE(JCOVER,JVEGTYPE)*XDATA_NATURE(JCOVER)/ZWORK
       ENDDO
!      
       XDATA_VEGTYPE(JCOVER,NVT_ROCK) = XDATA_VEGTYPE(JCOVER,NVT_ROCK)+XDATA_TOWN(JCOVER)/ZWORK
!
       XDATA_NATURE(JCOVER)=XDATA_NATURE(JCOVER)+XDATA_TOWN(JCOVER)
!       
       XDATA_TOWN  (JCOVER)=0.0
!
!      Initialise some variables
       XDATA_LAI          (JCOVER,:,NVT_ROCK) = 0.0
       XDATA_LAI_ALL_YEARS(JCOVER,:,NVT_ROCK) = 0.0
       XDATA_ROOT_DEPTH   (JCOVER,  NVT_ROCK) = 0.2
       XDATA_GROUND_DEPTH (JCOVER,  NVT_ROCK) = 0.2
!
     ENDIF
  ENDDO
!
ENDIF        
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('ARRANGE_COVER',1,ZHOOK_HANDLE)
END SUBROUTINE ARRANGE_COVER
