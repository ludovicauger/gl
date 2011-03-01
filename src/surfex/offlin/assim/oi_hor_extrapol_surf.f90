<<<<<<< .working

!     ###################################################################
      SUBROUTINE OI_HOR_EXTRAPOL_SURF(NDIM,PLAT_IN,PLON_IN,PFIELD_IN, &
                                       PLAT,PLON,PFIELD,OINTERP)
!     ###################################################################
!
!!**** *OI_HOR_EXTRAPOL_SURF* extrapolate a surface field
!!
!!    PURPOSE
!!    -------
!!
!!
!!    METHOD
!!    ------
!!
!!    For each point to interpolate, the nearest valid point value is set.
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
!!    V. Masson          Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original     01/12/98
!!   V. Masson     01/2004 extrapolation in latitude and longitude
!!   J.-F. Mahfouf 03/2010 adaptation for OI soil analysis 
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_CSTS,       ONLY : XPI
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
INTEGER,               INTENT(IN)     :: NDIM  ! dimension of arrays
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLAT_IN  ! input lat. of each grid mesh.
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLON_IN  ! input lon. of each grid mesh.
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PFIELD_IN! input field on grid mesh
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLAT     ! latitude of each grid mesh.
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLON     ! longitude of each grid mesh.
REAL,   DIMENSION(NDIM),  INTENT(INOUT)  :: PFIELD   ! field on grid mesh
LOGICAL,DIMENSION(NDIM),  INTENT(IN)     :: OINTERP  ! .true. where physical value is needed
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
REAL     :: ZLAT  ! latitude of point to define
REAL     :: ZLON  ! longitude of point to define
REAL     :: ZDIST ! current distance to valid point (in lat/lon grid)
REAL     :: ZFIELD! current found field value
REAL     :: ZNDIST! smallest distance to valid point
REAL     :: ZCOSLA! cosine of latitude
!
INTEGER  :: JI    ! loop index on points
INTEGER  :: JISC  ! loop index on valid points
!
REAL     :: ZA, ZLONSC, ZDLAT, ZDLON, ZCONV, ZR_EARTH
!
! Earth radius
!
ZR_EARTH = 6371598.0 
!
! Angle conversion factot
!  
ZCONV = XPI/180.0
!-------------------------------------------------------------------------------
!
!
WHERE (OINTERP(:)) PFIELD(:) = XUNDEF
!
!-------------------------------------------------------------------------------
!
!*    3.     No data point
!            -------------
!
IF (COUNT(PFIELD_IN(:)/=XUNDEF)==0) RETURN
!
!-------------------------------------------------------------------------------
!
!*      4.   Loop on points to define
!            ------------------------
!
!
DO JI=1,NDIM
  IF (PFIELD(JI)/=XUNDEF) CYCLE
  IF (.NOT. OINTERP(JI))  CYCLE
!
!*      4.1  initialisation
!            --------------
!
  ZNDIST=1.E20
  ZLAT=PLAT(JI)
  ZLON=PLON(JI)
  ZFIELD=PFIELD(JI)
  ZCOSLA=COS(ZLAT*ZCONV)
!
!*      4.2  extrapolation with nearest valid point
!            --------------------------------------
!
  DO JISC=1,NDIM
    IF (PFIELD_IN(JISC)/=XUNDEF) THEN
      ZLONSC = PLON_IN(JISC)
      IF (ZLONSC-ZLON> 180.) ZLONSC = ZLONSC - 360.0
      IF (ZLONSC-ZLON<-180.) ZLONSC = ZLONSC + 360.0
      ZDLAT = (PLAT_IN(JISC)-ZLAT)*ZCONV
      ZDLON = (ZLONSC-ZLON)*ZCONV
!     ZA = SIN(0.5*ZDLAT)**2+COS(PLAT_IN(JISC)*ZCONV)*COS(ZLAT*ZCONV)*SIN(0.5*ZDLON)**2
!     ZDIST = 2.0*ZR_EARTH*ATAN2(SQRT(ZA),SQRT(1.0-ZA))
      ZDIST = ZDLAT*ZDLAT + ZDLON*ZDLON*ZCOSLA*ZCOSLA
      IF (ZDIST<=ZNDIST) THEN
        ZFIELD=PFIELD_IN(JISC)
        ZNDIST=ZDIST
      END IF
    END IF
  END DO
  PFIELD(JI) = ZFIELD

END DO
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE OI_HOR_EXTRAPOL_SURF
=======

!     ###################################################################
      SUBROUTINE OI_HOR_EXTRAPOL_SURF(NDIM,PLAT_IN,PLON_IN,PFIELD_IN, &
                                       PLAT,PLON,PFIELD,PZS,OINTERP)
!     ###################################################################
!
!!**** *OI_HOR_EXTRAPOL_SURF* extrapolate a surface field
!!
!!    PURPOSE
!!    -------
!!
!!
!!    METHOD
!!    ------
!!
!!    For each point to interpolate, the nearest valid point value is set.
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
!!    V. Masson          Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original     01/12/98
!!   V. Masson     01/2004 extrapolation in latitude and longitude
!!   J.-F. Mahfouf 03/2010 adaptation for OI soil analysis 
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_CSTS,       ONLY : XPI
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
INTEGER,               INTENT(IN)     :: NDIM  ! dimension of arrays
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLAT_IN  ! input lat. of each grid mesh.
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLON_IN  ! input lon. of each grid mesh.
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PFIELD_IN! input field on grid mesh
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLAT     ! latitude of each grid mesh.
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLON     ! longitude of each grid mesh.
REAL,   DIMENSION(NDIM),  INTENT(INOUT)  :: PFIELD   ! field on grid mesh
REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PZS      ! surface height
LOGICAL,DIMENSION(NDIM),  INTENT(IN)     :: OINTERP  ! .true. where physical value is needed
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
REAL     :: ZLAT    ! latitude of point to define
REAL     :: ZLON    ! longitude of point to define
REAL     :: ZDIST   ! current distance to valid point (in lat/lon grid)
REAL     :: ZFIELD  ! current found field value
REAL     :: ZNDIST  ! smallest distance to valid point
REAL     :: ZCOSLA  ! cosine of latitude
REAL     :: ZZS_OUT ! altitude of nearest grid point
!
INTEGER  :: JI      ! loop index on points
INTEGER  :: JISC    ! loop index on valid points
!
REAL     :: ZA, ZLONSC, ZDLAT, ZDLON, ZCONV, ZR_EARTH
!
! Earth radius
!
ZR_EARTH = 6371598.0 
!
! Angle conversion factor
!  
ZCONV = XPI/180.0
!-------------------------------------------------------------------------------
!
!*    3.     No data point
!            -------------
!
IF (COUNT(PFIELD_IN(:)/=XUNDEF)==0) RETURN
!
!-------------------------------------------------------------------------------
!
!*      4.   Loop on points to define
!            ------------------------
!
!
DO JI=1,NDIM
  IF (PFIELD(JI)/=XUNDEF) CYCLE
  IF (.NOT. OINTERP(JI))  CYCLE
!
!*      4.1  initialisation
!            --------------
!
  ZNDIST=1.E20
  ZLAT=PLAT(JI)
  ZLON=PLON(JI)
  ZFIELD=PFIELD(JI)
  ZCOSLA=COS(ZLAT*ZCONV)
  ZZS_OUT=PZS(JI)
!
!*      4.2  extrapolation with nearest valid point
!            --------------------------------------
!
  DO JISC=1,NDIM
    IF (PFIELD_IN(JISC)/=XUNDEF) THEN
      ZLONSC = PLON_IN(JISC)
      IF (ZLONSC-ZLON> 180.) ZLONSC = ZLONSC - 360.0
      IF (ZLONSC-ZLON<-180.) ZLONSC = ZLONSC + 360.0
      ZDLAT = (PLAT_IN(JISC)-ZLAT)*ZCONV
      ZDLON = (ZLONSC-ZLON)*ZCONV
!     ZA = SIN(0.5*ZDLAT)**2+COS(PLAT_IN(JISC)*ZCONV)*COS(ZLAT*ZCONV)*SIN(0.5*ZDLON)**2
!     ZDIST = 2.0*ZR_EARTH*ATAN2(SQRT(ZA),SQRT(1.0-ZA))
      ZDIST = ZDLAT*ZDLAT + ZDLON*ZDLON*ZCOSLA*ZCOSLA
      IF (ZDIST<=ZNDIST) THEN
        ZFIELD=PFIELD_IN(JISC)
        ZZS_OUT=PZS(JISC)
        ZNDIST=ZDIST
      END IF
    END IF
  END DO
  PFIELD(JI) = ZFIELD + (ZZS_OUT - PZS(JI))*0.0065

END DO
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE OI_HOR_EXTRAPOL_SURF
>>>>>>> .merge-right.r9066
