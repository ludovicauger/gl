SUBROUTINE RDNHTRAJM (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS,&
                     &PSPD95,PSVD95,PVORT95,PDIVT95,PUT95L,PVT95L,&
                     &PUT95,PVT95,PTT95,PSP95)

!**** *RDNHTRAJM* - Read out the trajectory at t-dt from work file
!                   for nonhydrostatic dynamics

!     Purpose.  Read out the trajectory at t-dt from work file
!     -------   for nonhydrostatic dynamics

!**   Interface.
!     ----------
!        *CALL* *RDNHTRAJM(...)*

!        Explicit arguments :  KSTEP   - time step            (input)
!        --------------------  KPCT    - packet number        (input)
!                              KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              KJUMP   - offset into gp array (input)
!                              KFIELDS - number of fields     (input)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     -------

!     Externals. EMPTB - interface to packing routines
!     ---------- 

!     Reference.
!     ----------

!     Author.
!     -------
!        Martin Charron   CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : September 1998
!        Modified :
!        C. Fischer: 02-04-23 transpose trajnh for cy25

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LVSLWBC
USE YOMTNH   , ONLY : NLENNH95B,TRAJNH
USE YOMIOP   , ONLY : NPCKFT95 ,NEXPBT95

!     ------------------------------------------------------------------

IMPLICIT NONE


! * DUMMY:
INTEGER_M :: KEND
INTEGER_M :: KFIELDS
INTEGER_M :: KJUMP
INTEGER_M :: KPCT
INTEGER_M :: KSTA
INTEGER_M :: KSTEP
REAL_B :: PSPD95  (NPROMA,NFLEVG)
REAL_B :: PSVD95  (NPROMA,NFLEVG)
REAL_B :: PVORT95 (NPROMA,NFLEVG)
REAL_B :: PDIVT95 (NPROMA,NFLEVG)
REAL_B :: PUT95L  (NPROMA,NFLEVG)
REAL_B :: PVT95L  (NPROMA,NFLEVG)
REAL_B :: PUT95   (NPROMA,NFLEVG)
REAL_B :: PVT95   (NPROMA,NFLEVG)
REAL_B :: PTT95   (NPROMA,NFLEVG)
REAL_B :: PSP95   (NPROMA       )

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBLOCKS, IJUMP, ILENB, IPCKUNIT, ISTAGPB, IWORDS, JF


INTERFACE
#include "emptb.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1.    READ OUT GRIDPOINT ARRAY.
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
   &CALL ABOR1('RDNHTRAJM: INCONSISTENT READING OF PACKED DATA')
  IPCKUNIT = (NPROMA+NPCKFT95-1)/NPCKFT95
  ISTAGPB = 1+IPCKUNIT*IBLOCKS*KFIELDS
ENDIF

!        1.3      UPPER AIR 3D FIELDS

DO JF=1,NFLEVG
  CALL EMPTB(IWORDS,PSPD95 (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PSVD95 (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PDIVT95 (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PUT95  (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PVT95  (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PTT95  (KSTA,JF),TRAJNH(:,KSTEP)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
ENDDO
IF (LVSLWBC) THEN
  DO JF=1,NFLEVG
    CALL EMPTB(IWORDS,PVORT95 (KSTA,JF),TRAJNH(:,KSTEP)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL EMPTB(IWORDS,PUT95L (KSTA,JF),TRAJNH(:,KSTEP)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL EMPTB(IWORDS,PVT95L (KSTA,JF),TRAJNH(:,KSTEP)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  ENDDO
ENDIF

CALL EMPTB(IWORDS,PSP95(KSTA),TRAJNH(:,KSTEP)&
          &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RDNHTRAJM
