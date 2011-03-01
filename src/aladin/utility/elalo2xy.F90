SUBROUTINE ELALO2XY(KGP,PLON0,PLAT0,PLON1,PLAT1,PLONC,PLATC,LDMRT,&
  & PGELAM,PGELAT,PX,PY,PGNORX,PGNORY)  
!------------------------------------------------------------

!**** *ELALO2XY*  - CALCULATE XY COORDINATES FROM LATLON

!     PURPOSE.
!     --------
!        CONVERTS THE LATLON COORDINATES OF THE POINTS TO THE XY COORDINATES

!**   INTERFACE. *CALL* *ELALO2XY*
!     ----------

!        EXPLICIT ARGUMENTS :
!        ------------------
!         All dummy arguments are DM-global.

!         INPUT:
!         KGP           : number of points on the (complete) output grid(s)
!         PLON0         : reference longitude for the projection (in deg)
!         PLAT0         : reference latitude for the projection (in deg)
!         PLON1         : SW corner of the domain (in deg)
!         PLAT1         : SW corner of the domain (in deg)
!         PLONC         : Center longitude of the Domain (in deg)
!         PLATC         : Center latitude of the domain (in deg)
!                       : Center only used with Mercator Rotated-Tilted Projection
!         LDMRT         : .TRUE. for Mercator Rotated-Tilted Projection
!         PGELAM        : longitudes of the grid points (in radians)
!         PGELAT        : latitudes of the grid points (in radians)

!         OUTPUT:
!         PX, PY         : relative locations of output points (in xy plane)
!         PGNORX, PGNORY : relative rotation matrix        

!        IMPLICIT ARGUMENTS
!        ------------------
!        YOMCST, EGGPACK

!     EXTERNALS. EGGPACK-routines and functions

!     Called by SUFPG2

!     AUTHOR.    Martin Janousek (24-04-2001)
!     -------
!     MODIFICATIONS.
!     --------------
!        C. Fischer & J.D. Gril 02-04-16 : Prints for new EGGX calls
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        JD. Gril 23-Nov-2004 Modifs for Mercator Rotated Tilted
!     --------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE YOMCST   , ONLY : RPI      ,RA
USE YOMLUN   , ONLY : NULOUT
USE EGGPACK  , ONLY : LOLA     ,PGN        ,PARAM_PROJ , &
 & XY     ,XY_STD_TO_NEW_ORIGIN ,REF_DATAS  ,GN         ,LATLON_TO_XY
USE EGGANGLES, ONLY : ANGLE_DOMAIN

!     --------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON1
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT1
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLONC 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATC 
LOGICAL           ,INTENT(IN)    :: LDMRT
REAL(KIND=JPRB)   ,DIMENSION(KGP)  ,INTENT(IN)    :: PGELAM 
REAL(KIND=JPRB)   ,DIMENSION(KGP)  ,INTENT(IN)    :: PGELAT
REAL(KIND=JPRB)   ,DIMENSION(KGP)  ,INTENT(OUT)   :: PX
REAL(KIND=JPRB)   ,DIMENSION(KGP)  ,INTENT(OUT)   :: PY 
REAL(KIND=JPRB)   ,DIMENSION(KGP)  ,INTENT(OUT)   :: PGNORX 
REAL(KIND=JPRB)   ,DIMENSION(KGP)  ,INTENT(OUT)   :: PGNORY 

!     --------------------------------------------------------------------

TYPE (LOLA)                :: YL_TLKRES, YL_TLREFC, YL_NWORIG
TYPE (LOLA) , ALLOCATABLE  :: YL_TLGRID_LOLA(:)
TYPE (PGN)  , ALLOCATABLE  :: YL_TLGRID_PGN(:)
TYPE (PARAM_PROJ)          :: YL_TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: YL_TLGRID_XY(:)
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     --------------------------------------------------------------------

#include "abor1.intfb.h"

!     --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELALO2XY',0,ZHOOK_HANDLE)
!     --------------------------------------------------------------------

ZEPS=EPSILON(1.0_JPRB)*100.0_JPRB
WRITE(NULOUT,*) '********* INFO of Input data in ELALO2XY ***********'
WRITE(NULOUT,*) 'PLON0 (rd) = ',PLON0*RPI/180.0_JPRB,'PLON0 (dg) = ',PLON0
WRITE(NULOUT,*) 'PLAT0 (rd) = ',PLAT0*RPI/180.0_JPRB,'PLAT0 (dg) = ',PLAT0 
WRITE(NULOUT,*) 'PLONC (rd) = ',PLONC*RPI/180.0_JPRB,'PLONC (dg) = ',PLONC
WRITE(NULOUT,*) 'PLATC (rd) = ',PLATC*RPI/180.0_JPRB,'PLATC (dg) = ',PLATC
WRITE(NULOUT,*) 'PLON1 (rd) = ',PLON1*RPI/180.0_JPRB,'PLON1 (dg) = ',PLON1
WRITE(NULOUT,*) 'PLAT1 (rd) = ',PLAT1*RPI/180.0_JPRB,'PLAT1 (dg) = ',PLAT1
WRITE(NULOUT,*) '****************************************************'

! Set up model geometry 
IF (LDMRT .AND. (ABS(PLAT0) >= ZEPS)) THEN
  WRITE(NULOUT,*) 'ELALO2XY: PLAT0=',PLAT0,&
  & ' MUST BE EQUAL ZERO IF LDMRT IS TRUE!'
  CALL ABOR1('ELALO2XY: LDMRT & PLAT0 INCONSISTENT')
ENDIF 
YL_TLKRES%LON=PLON0 ; YL_TLKRES%LAT=PLAT0
YL_TLREFC%LON=PLONC ; YL_TLREFC%LAT=PLATC
YL_NWORIG%LON=PLON1 ; YL_NWORIG%LAT=PLAT1
YL_TLKRES=ANGLE_DOMAIN(YL_TLKRES,RPI,'+-','D')
YL_TLREFC=ANGLE_DOMAIN(YL_TLREFC,RPI,'+-','D')
YL_NWORIG=ANGLE_DOMAIN(YL_NWORIG,RPI,'+-','D')
YL_TLMODDOM=REF_DATAS(YL_TLKRES,RA,YL_TLREFC,LDMRT)
ALLOCATE(YL_TLGRID_LOLA(KGP))
YL_TLGRID_LOLA%LAT=PGELAT
YL_TLGRID_LOLA%LON=PGELAM
YL_TLGRID_LOLA=ANGLE_DOMAIN(YL_TLGRID_LOLA,RPI,'+-','R')

! Compute relative locations of output grid points

ALLOCATE(YL_TLGRID_XY(KGP))
!    LATLON_TO_XY computes X,Y relative to the standard origin, then
!    XY_STD_TO_NEW_ORIGIN translates it to the system with origin at SW
YL_TLGRID_XY=XY_STD_TO_NEW_ORIGIN(YL_NWORIG,&
 & LATLON_TO_XY(YL_TLGRID_LOLA,YL_TLMODDOM,RPI),YL_TLMODDOM,RPI)  
PX=YL_TLGRID_XY%X
PY=YL_TLGRID_XY%Y
DEALLOCATE(YL_TLGRID_XY)

! Geographical compass, seen from input geometry 

ALLOCATE(YL_TLGRID_PGN(KGP))
YL_TLGRID_PGN=GN(YL_TLGRID_LOLA,YL_TLMODDOM)
PGNORX=YL_TLGRID_PGN%ONX
PGNORY=YL_TLGRID_PGN%ONY
DEALLOCATE(YL_TLGRID_PGN)

! Clear memory 
DEALLOCATE(YL_TLGRID_LOLA)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELALO2XY',1,ZHOOK_HANDLE)
END SUBROUTINE ELALO2XY
