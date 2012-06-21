SUBROUTINE ELALO2XY(KGP,PLON0,PLAT0,PLON1,PLAT1,PGELAM,PGELAT,&
                   &PX,PY,PGNORX,PGNORY)
!------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RPI      ,RA
USE YOMLUN   , ONLY : NULOUT

USE EGGPACK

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
!
!     Called by SUFPG2

!     AUTHOR.    Martin Janousek (24-04-2001)
!     -------
!     MODIFICATIONS.
!     --------------
!        C. Fischer & J.D. Gril 02-04-16 : Prints for new EGGX calls
#endif
!-----------------------------------------------------------------------

IMPLICIT NONE


!     DUMMY: 

INTEGER_M, INTENT(IN)    ::  KGP

REAL_B, INTENT(IN)  :: PLON0, PLAT0, PLON1, PLAT1
REAL_B, INTENT(IN)  :: PGELAM(KGP), PGELAT(KGP)
REAL_B, INTENT(OUT) :: PX(KGP), PY(KGP)
REAL_B, INTENT(OUT) :: PGNORX(KGP), PGNORY(KGP)


!     LOCAL STRUCTURES
TYPE (LOLA)                :: TLKRES, TLREFC
TYPE (LOLA) , ALLOCATABLE  :: TLGRID_LOLA(:)
TYPE (PGN)  , ALLOCATABLE  :: TLGRID_PGN(:)
TYPE (PARAM_PROJ)          :: TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: TLGRID_XY(:)


!-----------------------------------------------------------------------

WRITE(NULOUT,*) '********* INFO of Input data in ELALO2XY ***********'
WRITE(NULOUT,*) 'PLON0 (rd) = ',PLON0*RPI/180.0_JPRB,'PLON0 (dg) = ',PLON0
WRITE(NULOUT,*) 'PLAT0 (rd) = ',PLAT0*RPI/180.0_JPRB,'PLAT0 (dg) = ',PLAT0 
WRITE(NULOUT,*) 'PLON1 (rd) = ',PLON1*RPI/180.0_JPRB,'PLON1 (dg) = ',PLON1
WRITE(NULOUT,*) 'PLAT1 (rd) = ',PLAT1*RPI/180.0_JPRB,'PLAT1 (dg) = ',PLAT1
WRITE(NULOUT,*) '****************************************************'

! Set up model geometry 

TLKRES%LON=PLON0 ; TLKRES%LAT=PLAT0
TLREFC%LON=PLON1 ; TLREFC%LAT=PLAT1
TLKRES=ANGLE_DOMAIN(TLKRES,RPI,'+-','D')
TLREFC=ANGLE_DOMAIN(TLREFC,RPI,'+-','D')
TLMODDOM=REF_DATAS(TLKRES,RPI,RA)
ALLOCATE(TLGRID_LOLA(KGP))
TLGRID_LOLA%LAT=PGELAT
TLGRID_LOLA%LON=PGELAM
TLGRID_LOLA=ANGLE_DOMAIN(TLGRID_LOLA,RPI,'+-','R')

! Compute relative locations of output grid points

ALLOCATE(TLGRID_XY(KGP))
!    LATLON_TO_XY computes X,Y relative to the standard origin, then
!    XY_STD_TO_NEW_ORIGIN translates it to the system with origin [ELON1,ELAT1]
TLGRID_XY=XY_STD_TO_NEW_ORIGIN(TLREFC,&
               &LATLON_TO_XY(TLGRID_LOLA,TLMODDOM,RPI),TLMODDOM,RPI)
PX=TLGRID_XY%X
PY=TLGRID_XY%Y
DEALLOCATE(TLGRID_XY)

! Geographical compass, seen from input geometry 

ALLOCATE(TLGRID_PGN(KGP))
TLGRID_PGN=GN(TLGRID_LOLA,TLMODDOM)
PGNORX=TLGRID_PGN%ONX
PGNORY=TLGRID_PGN%ONY
DEALLOCATE(TLGRID_PGN)

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE ELALO2XY
