SUBROUTINE RDNHTRAJM(YDGEOMETRY,KSTEP,KSTA,KEND,KJUMP,KFIELDS,&
 & PSPD95,PSVD95,PDIVT95,&
 & PUT95,PVT95,PTT95,PSP95)  

!**** *RDNHTRAJM* - Read out the trajectory at t-dt from work file
!                   for nonhydrostatic dynamics

! Purpose
! -------
!   Read out the trajectory at t-dt from work file
!   for nonhydrostatic dynamics

! Interface
! ---------
!   KSTEP   - time step             (input)
!   KSTA    - start adress          (input)
!   KEND    - end adress            (input)
!   KJUMP   - offset into gp array  (input)
!   KFIELDS - number of fields      (input)
! Trajectory to be read from buffer (output):
!   PSPD95
!   PSVD95
!   PDIVT95
!   PUT95
!   PVT95
!   PTT95
!   PSP95 

! Externals 
! --------- 
!   EMPTB - interface to packing routines

! Method
! ------

! Reference
! ---------

! Author
! ------
!      Sep-1998 M. Charron (CNRM/GMAP - visitor)

! Modifications
! -------------
!   23-Apr-2002 C. Fischer  transpose trajnh for cy25
!   01-Oct-2003 M. Hamrud   CY28 Cleaning
!   10-Jan-2004 M. Hamrud   CY28R1 Cleaning
!   09-Jun-2004 J. Masek    NH cleaning (LVSLWBC)
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMTNH   , ONLY : YRTNH

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KJUMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPD95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVD95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIVT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSP95(YDGEOMETRY%YRDIM%NPROMA) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IJUMP, ISTAGPB, IWORDS, JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "emptb.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDNHTRAJM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & TRAJNH=>YRTNH%TRAJNH)

!     ------------------------------------------------------------------

!*       1.    READ OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

IJUMP=KJUMP-1
ISTAGPB = 1+IJUMP*KFIELDS

!        1.3      UPPER AIR 3D FIELDS

DO JF=1,NFLEVG
  CALL EMPTB(IWORDS,PSPD95 (KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)  
  CALL EMPTB(IWORDS,PSVD95 (KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)  
  CALL EMPTB(IWORDS,PDIVT95(KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)
  CALL EMPTB(IWORDS,PUT95  (KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)
  CALL EMPTB(IWORDS,PVT95  (KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)
  CALL EMPTB(IWORDS,PTT95  (KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)
ENDDO

CALL EMPTB(IWORDS,PSP95(KSTA),TRAJNH(:,KSTEP),ISTAGPB)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RDNHTRAJM',1,ZHOOK_HANDLE)
END SUBROUTINE RDNHTRAJM
