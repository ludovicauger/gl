SUBROUTINE WRNHTRAJM(YDGEOMETRY,KSTEP,KSTA,KEND,KJUMP,KFIELDS,&
 & PSPD95,PSVD95,PDIVT95,PUT95,PVT95,PTT95,PSP95)  

!**** *WRNHTRAJM* - Write out the trajectory at t-dt to work file
!                   for some nonhydrostatic fields

! Purpose
! -------
!   Write out the trajectory at t-dt to work file
!   for some nonhydrostatic fields

! Interface
! ---------

!   KSTEP   - time step                (input)
!   KSTA    - start adress             (input)
!   KEND    - end adress               (input)
!   KJUMP   - offset into gp array     (input)
!   KFIELDS - number of fields         (input)
! Trajectory to be written in a buffer (input):
!   PSPD95
!   PSVD95
!   PDIVT95
!   PUT95
!   PVT95
!   PTT95
!   PSP95

! Externals 
! ---------
!   FILLB    - interface to packing routines
!   MIOWRITE - write routine from MIO package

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

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KJUMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVD95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP95(YDGEOMETRY%YRDIM%NPROMA) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IJUMP, ISTAGPB, IWORDS, JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fillb.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRNHTRAJM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & TRAJNH=>YRTNH%TRAJNH)

!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

IJUMP=KJUMP-1
ISTAGPB = 1+IJUMP*KFIELDS

!        1.3      UPPER AIR 3D FIELDS

DO JF=1,NFLEVG
  CALL FILLB(IWORDS,PSPD95 (KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)
  CALL FILLB(IWORDS,PSVD95 (KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)
  CALL FILLB(IWORDS,PDIVT95(KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)
  CALL FILLB(IWORDS,PUT95  (KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)
  CALL FILLB(IWORDS,PVT95  (KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)
  CALL FILLB(IWORDS,PTT95  (KSTA,JF),TRAJNH(:,KSTEP),ISTAGPB)
ENDDO
CALL FILLB(IWORDS,PSP95(KSTA),TRAJNH(:,KSTEP),ISTAGPB)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRNHTRAJM',1,ZHOOK_HANDLE)
END SUBROUTINE WRNHTRAJM
