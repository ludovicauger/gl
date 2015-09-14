SUBROUTINE RDPHTRAJM(YDGEOMETRY,KSTA,KEND,PTRAJ_PHYS,&
 & PUT95,PVT95,PTT95,PQT95,PQLT95,PQIT95,PSP95)  

!**** *RDPHTRAJM* - Read out the trajectory at t-dt from work file

!     Purpose.  Read out the trajectory at t-dt from work file
!     --------

!**   Interface.
!     ----------
!        *CALL* *RDPHTRAJM(...)*

!        Explicit arguments : 
!        --------------------  KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              PTRAJ_PHYS - traj. structure   (input)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     -------

!     Externals.
!     ---------- 

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Jean-Francois Mahfouf  *ECMWF*   95-10-18

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      O.Riviere      Feb 11 Add storage for QL/QI
!        R. El Khatib  21-Apr-2011 Use emptb3 for 3D fields
!      F. Vana  28-Nov-2013 : Redesigned trajectory handling
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMSIMPHL, ONLY : YRSIMPHL
USE YOMTRAJ  , ONLY : TRAJ_PHYS_TYPE

IMPLICIT NONE

!     ------------------------------------------------------------------

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
TYPE (TRAJ_PHYS_TYPE),INTENT(IN) :: PTRAJ_PHYS
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQLT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQIT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSP95(YDGEOMETRY%YRDIM%NPROMA) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('RDPHTRAJM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & NPROMA=>YDDIM%NPROMA, &
 & LPROCLDTL=>YRSIMPHL%LPROCLDTL)
!     ------------------------------------------------------------------

!*       1.    READ OUT GRIDPOINT ARRAY.
!              --------------------------

!                 UPPER AIR 3D FIELDS

PUT95(KSTA:KEND,1:NFLEVG) = PTRAJ_PHYS%PUT9MF5(KSTA:KEND,1:NFLEVG)   
PVT95(KSTA:KEND,1:NFLEVG) = PTRAJ_PHYS%PVT9MF5(KSTA:KEND,1:NFLEVG)   
PTT95(KSTA:KEND,1:NFLEVG) = PTRAJ_PHYS%PTT9MF5(KSTA:KEND,1:NFLEVG)   
PQT95(KSTA:KEND,1:NFLEVG) = PTRAJ_PHYS%PQT9MF5(KSTA:KEND,1:NFLEVG)   
IF(LPROCLDTL) THEN
  PQLT95(KSTA:KEND,1:NFLEVG) =PTRAJ_PHYS%PQLT9MF5(KSTA:KEND,1:NFLEVG)
  PQIT95(KSTA:KEND,1:NFLEVG) =PTRAJ_PHYS%PQIT9MF5(KSTA:KEND,1:NFLEVG)
ENDIF

!                 SURFACE 2D FIELDS

PSP95(KSTA:KEND) = PTRAJ_PHYS%PSP9MF5(KSTA:KEND) 

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RDPHTRAJM',1,ZHOOK_HANDLE)
END SUBROUTINE RDPHTRAJM
