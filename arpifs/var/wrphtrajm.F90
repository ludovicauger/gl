SUBROUTINE WRPHTRAJM (KSTEP,KSTA,KEND,KJUMP,KFIELDS,&
 & PUT95,PVT95,PTT95,PQT95,PQLT95,PQIT95,PSP95)  

!**** *WRPHTRAJM* - Write out the trajectory at t-dt to work file

!     Purpose.  Write out the trajectory at t-dt to work file

!**   Interface.
!     ----------
!        *CALL* *WRPHTRAJM(...)*

!        Explicit arguments :  KSTEP -  time step             (input)
!        --------------------  KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              KJUMP   - offset into gp array (input)
!                              KFIELDS - number of fields     (input)
!                              PUT95 to PSP95: trajectory to be written
!                                        in a buffer          (input)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. FILLB    - interface to packing routines
!     ---------- 

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Jean-Francois Mahfouf  *ECMWF*  95-10-18

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      O.Riviere  Feb 11 Storage of PQL5 and PQI5
!        R. El Khatib  21-Apr-2011 Use fillb3 for 3D fields
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMTPHY  , ONLY : NLENGT95B,TRAJPHYS
USE YOMIOP   , ONLY : NPCKFT95 ,NEXPBT95
USE YOMSIMPHL, ONLY : LPROCLDTL
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KJUMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQLT95(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQIT95(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP95(NPROMA) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IBLOCKS, IJUMP, ILENB, IPCKUNIT, ISTAGPB, IWORDS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fillb.intfb.h"
#include "fillb3.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRPHTRAJM',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

ILENB   = NLENGT95B
IJUMP=KJUMP-1
IF (NPCKFT95 == 1) THEN
  ISTAGPB = 1+IJUMP*KFIELDS
ELSE

!  It is assumed that TRAJPHYS data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

  IBLOCKS=IJUMP/NPROMA
  IF (IBLOCKS*NPROMA /= IJUMP)&
   & CALL ABOR1('WRPHTRAJ: INCONSISTENT WRITING OF PACKED DATA')  
  IPCKUNIT = (NPROMA+NPCKFT95-1)/NPCKFT95
  ISTAGPB = 1+IPCKUNIT*IBLOCKS*KFIELDS
ENDIF

!        1.3      UPPER AIR 3D FIELDS

CALL FILLB3(NFLEVG,IWORDS,PUT95(KSTA,1),TRAJPHYS(:,KSTEP),&
 & ISTAGPB,NPCKFT95,NEXPBT95)  
CALL FILLB3(NFLEVG,IWORDS,PVT95(KSTA,1),TRAJPHYS(:,KSTEP),&
 & ISTAGPB,NPCKFT95,NEXPBT95)  
CALL FILLB3(NFLEVG,IWORDS,PTT95(KSTA,1),TRAJPHYS(:,KSTEP),&
 & ISTAGPB,NPCKFT95,NEXPBT95)  
CALL FILLB3(NFLEVG,IWORDS,PQT95(KSTA,1),TRAJPHYS(:,KSTEP),&
 & ISTAGPB,NPCKFT95,NEXPBT95)  
IF(LPROCLDTL) THEN
  CALL FILLB3(NFLEVG,IWORDS,PQLT95(KSTA,1),TRAJPHYS(:,KSTEP),&
   & ISTAGPB,NPCKFT95,NEXPBT95)  
  CALL FILLB3(NFLEVG,IWORDS,PQIT95(KSTA,1),TRAJPHYS(:,KSTEP),&
   & ISTAGPB,NPCKFT95,NEXPBT95)  
ENDIF

!        1.4      SURFACE 2D FIELDS

CALL FILLB(IWORDS,PSP95(KSTA),TRAJPHYS(:,KSTEP),&
 & ILENB,ISTAGPB,NPCKFT95,NEXPBT95)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRPHTRAJM',1,ZHOOK_HANDLE)
END SUBROUTINE WRPHTRAJM

