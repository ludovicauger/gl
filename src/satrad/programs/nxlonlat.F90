SUBROUTINE NXLONLAT(NPT,ALAT1,ALON1,ALONV,NTOTLAT,NTOTLON,&
                  & ZLONRAD,ZLATRAD)
!-------------------------------------------------------------------
!   
!   P. Lopez, ECMWF, October 2005                                                                           C
!   Adapted from ANNA GHELLI, DECEMBER 2001  
!
!   Computes latitude and longitude of NEXRAD grid points
!   (polar stereographic grid).  
!
!   Called by BUFR_SCREEN_SSMI_1D.  
!
!------------------------------------------------------------------- 
!
! Input
!
!   NPT        NUMBER OF GRID POINTS
!   ALAT1      LATITUDE OF LOWER LEFT CORNER (DEG)
!   ALON1      LONGITUDE OF LOWER LEFT CORNER (DEG)
!   ALONV      LONGITUDE OF Y-AXIS ALIGNED NORT-SOUTH (DEG)  
!   NTOTLAT    NUMBER OF GRID POINTS IN Y-DIRECTION 
!   NTOTLON    NUMBER OF GRID POINTS IN X-DIRECTION 
!
! Output
!
!   ZLONRAD    LONGITUDE OF GRID POINTS
!   ZLATRAD    LATITUDE OF GRID POINTS              
!                                                                              
!=======================================================================

USE PARKIND1 ,ONLY : JPIM, JPRB 

IMPLICIT NONE
 
INTEGER  (KIND=JPIM),  INTENT(IN)  :: NPT
INTEGER  (KIND=JPIM),  INTENT(IN)  :: NTOTLAT, NTOTLON
REAL     (KIND=JPRB),  INTENT(IN)  :: ALONV, ALAT1, ALON1
REAL     (KIND=JPRB),  INTENT(OUT) :: ZLONRAD(NPT),ZLATRAD(NPT)

! Local variables
INTEGER  (KIND=JPIM)  :: I, K, N
REAL     (KIND=JPRB)  :: EARTH_RADIUS=6.3712E+6_JPRB, PI=3.1415927_JPRB
REAL     (KIND=JPRB)  :: SS60=1.86603_JPRB
REAL     (KIND=JPRB)  :: DX=4762.5_JPRB, H=1.0_JPRB
REAL     (KIND=JPRB)  :: DXL, REFLON, RADPD, DEGPRD, REBYDX, ALA1, RMLL
REAL     (KIND=JPRB)  :: ALO1, POLEI, POLEJ, XX, YY, R2, GI2, ARCCOS

!=======================================================================
!
! --- GRID COORDINATES
!
IF (DX < 0.0_JPRB) THEN
  H      = -1.0_JPRB
  DXL    = -DX
  REFLON = ALONV - 90.0_JPRB
ELSE
  H      = 1.0_JPRB
  DXL    = DX
  REFLON = ALONV - 270.0_JPRB
ENDIF
!
RADPD  = PI / 180.0_JPRB
DEGPRD = 180.0_JPRB / PI
REBYDX = EARTH_RADIUS / DXL
!
!  RADIUS TO LOWER LEFT HAND (LL) CORNER
!
ALA1 = ALAT1 * RADPD
RMLL = REBYDX * COS(ALA1) * SS60/(1.0_JPRB + H * SIN(ALA1))
!
!        USE LL POINT INFO TO LOCATE POLE POINT
!
ALO1 = (ALON1 - REFLON) * RADPD
POLEI = 1.0_JPRB - RMLL * COS(ALO1)
POLEJ = 1.0_JPRB - H * RMLL * SIN(ALO1)

K=0
 
DO I=1, NTOTLON
  DO N=1, NTOTLAT  
     
    K = K + 1    
    XX =  N - POLEI
    YY = (I - POLEJ) * H
    R2 =  XX**2 + YY**2
!
!        NOW THE MAGIC FORMULAE
!
    IF (R2 == 0.0_JPRB) THEN
      ZLATRAD(K) = H * 90._JPRB
      ZLONRAD(K) = REFLON
    ELSE
      GI2 = (REBYDX * SS60)**2
      ZLATRAD(K) = DEGPRD * H * ASIN((GI2 - R2)/(GI2 + R2))
      ARCCOS = ACOS(XX/SQRT(R2))
      IF (YY > 0.0_JPRB) THEN
        ZLONRAD(K) = REFLON + DEGPRD * ARCCOS
      ELSE
        ZLONRAD(K) = REFLON - DEGPRD * ARCCOS
      ENDIF
    ENDIF
    
  END DO
ENDDO

RETURN
END SUBROUTINE NXLONLAT
