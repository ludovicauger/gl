SUBROUTINE WRNHTRAJM (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS,&
                      &PSPD95,PSVD95,PVORT95,PDIVT95,PUT95L,PVT95L,&
                      &PUT95,PVT95,PTT95,PSP95)

!**** *WRNHTRAJM* - Write out the trajectory at t-dt to work file
!                   for some nonhydrostatic fields

!     Purpose.  Write out the trajectory at t-dt to work file
!               for some nonhydrostatic fields

!**   Interface.
!     ----------
!        *CALL* *WRNHTRAJM(...)*

!        Explicit arguments :  KSTEP -  time step             (input)
!        --------------------  KPCT   - packet number         (input)
!                              KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              KJUMP   - offset into gp array (input)
!                              KFIELDS - number of fields     (input)
!                              PSPD95 to PSP95: trajectory to be written
!                                        in a buffer          (input)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. FILLB    - interface to packing routines
!     ---------- MIOWRITE - write routine from MIO package

!     Reference.
!     ----------

!     Author.
!     -------
!        Martin Charron   CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : September 1998
!        Modified :
!        02-04-23 : C. Fischer transpose trajnh for cy25 

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LVSLWBC
USE YOMTNH   , ONLY : NLENNH95B,TRAJNH
USE YOMIOP   , ONLY : NPCKFT95 ,NEXPBT95

!     ------------------------------------------------------------------

IMPLICIT NONE


! * INPUT: 
INTEGER_M,INTENT(IN) :: KEND
INTEGER_M,INTENT(IN) :: KFIELDS
INTEGER_M,INTENT(IN) :: KJUMP
INTEGER_M,INTENT(IN) :: KPCT
INTEGER_M,INTENT(IN) :: KSTA
INTEGER_M,INTENT(IN) :: KSTEP
REAL_B,INTENT(IN)    :: PSPD95 (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PSVD95 (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PVORT95(NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PDIVT95(NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PUT95L (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PVT95L (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PUT95  (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PVT95  (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PTT95  (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PSP95  (NPROMA       )

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBLOCKS, IJUMP, ILENB, IPCKUNIT, ISTAGPB, IWORDS, JF


INTERFACE
#include "fillb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

ILENB   = NLENNH95B
IJUMP=KJUMP-1
IF (NPCKFT95 == 1) THEN
  ISTAGPB = 1+IJUMP*KFIELDS
ELSE

!  It is assumed that TRAJNH data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

  IBLOCKS=IJUMP/NPROMA
  IF (IBLOCKS*NPROMA /= IJUMP)&
   &CALL ABOR1('WRNHTRAJ: INCONSISTENT WRITING OF PACKED DATA')
  IPCKUNIT = (NPROMA+NPCKFT95-1)/NPCKFT95
  ISTAGPB = 1+IPCKUNIT*IBLOCKS*KFIELDS
ENDIF


!        1.3      UPPER AIR 3D FIELDS

DO JF=1,NFLEVG
  CALL FILLB(IWORDS,PSPD95 (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL FILLB(IWORDS,PSVD95 (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL FILLB(IWORDS,PDIVT95(KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL FILLB(IWORDS,PUT95  (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL FILLB(IWORDS,PVT95  (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL FILLB(IWORDS,PTT95  (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
ENDDO
IF (LVSLWBC) THEN
  DO JF=1,NFLEVG
    CALL FILLB(IWORDS,PVORT95(KSTA,JF),TRAJNH(:,KSTEP)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PUT95L (KSTA,JF),TRAJNH(:,KSTEP)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PVT95L (KSTA,JF),TRAJNH(:,KSTEP)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  ENDDO
ENDIF
CALL FILLB(IWORDS,PSP95(KSTA),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRNHTRAJM
