SUBROUTINE ELALO2XY(KGP,PLON0,PLAT0,PLON1,PLAT1,PGELAM,PGELAT,&
 & PX,PY,PGNORX,PGNORY)  
!------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RPI      ,RA
USE YOMLUN   , ONLY : NULOUT
USE EGGPACK  , ONLY : LOLA,PGN,PARAM_PROJ,XY,XY_STD_TO_NEW_ORIGIN,REF_DATAS, &
 & GN,LATLON_TO_XY
USE EGGANGLES, ONLY : ANGLE_DOMAIN

#ifdef DOC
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
#endif
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-----------------------------------------------------------------------

IMPLICIT NONE

!     DUMMY: 

INTEGER(KIND=JPIM),INTENT(IN)    :: KGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KGP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(KGP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PX(KGP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PY(KGP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGNORX(KGP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGNORY(KGP) 
!     LOCAL STRUCTURES
TYPE (LOLA)                :: YL_TLKRES, YL_TLREFC
TYPE (LOLA) , ALLOCATABLE  :: YL_TLGRID_LOLA(:)
TYPE (PGN)  , ALLOCATABLE  :: YL_TLGRID_PGN(:)
TYPE (PARAM_PROJ)          :: YL_TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: YL_TLGRID_XY(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELALO2XY',0,ZHOOK_HANDLE)
WRITE(NULOUT,*) '********* INFO of Input data in ELALO2XY ***********'
WRITE(NULOUT,*) 'PLON0 (rd) = ',PLON0*RPI/180.0_JPRB,'PLON0 (dg) = ',PLON0
WRITE(NULOUT,*) 'PLAT0 (rd) = ',PLAT0*RPI/180.0_JPRB,'PLAT0 (dg) = ',PLAT0 
WRITE(NULOUT,*) 'PLON1 (rd) = ',PLON1*RPI/180.0_JPRB,'PLON1 (dg) = ',PLON1
WRITE(NULOUT,*) 'PLAT1 (rd) = ',PLAT1*RPI/180.0_JPRB,'PLAT1 (dg) = ',PLAT1
WRITE(NULOUT,*) '****************************************************'

! Set up model geometry 

YL_TLKRES%LON=PLON0 ; YL_TLKRES%LAT=PLAT0
YL_TLREFC%LON=PLON1 ; YL_TLREFC%LAT=PLAT1
YL_TLKRES=ANGLE_DOMAIN(YL_TLKRES,RPI,'+-','D')
YL_TLREFC=ANGLE_DOMAIN(YL_TLREFC,RPI,'+-','D')
YL_TLMODDOM=REF_DATAS(YL_TLKRES,RPI,RA)
ALLOCATE(YL_TLGRID_LOLA(KGP))
YL_TLGRID_LOLA%LAT=PGELAT
YL_TLGRID_LOLA%LON=PGELAM
YL_TLGRID_LOLA=ANGLE_DOMAIN(YL_TLGRID_LOLA,RPI,'+-','R')

! Compute relative locations of output grid points

ALLOCATE(YL_TLGRID_XY(KGP))
!    LATLON_TO_XY computes X,Y relative to the standard origin, then
!    XY_STD_TO_NEW_ORIGIN translates it to the system with origin [ELON1,ELAT1]
YL_TLGRID_XY=XY_STD_TO_NEW_ORIGIN(YL_TLREFC,&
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

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELALO2XY',1,ZHOOK_HANDLE)
END SUBROUTINE ELALO2XY
