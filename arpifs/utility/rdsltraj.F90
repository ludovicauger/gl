SUBROUTINE RDSLTRAJ (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS &
                    &,PUT95,PVT95,PEDOTT95,PUNLT95 &
                    &,PVNLT95,PTNLT95,PSPNLT95 &
                    &,PUL95,PVL95,PTL95,PQL95,PO3L95,PCL95 &
                    &,PUL05,PVL05,PTL05,PX95 &
                    &,PUT15,PVT15,PURL05,PVRL05,PWRL05 &
                    &,PURL5,PVRL5,PWRL5 &
                    &,CDLOCK)

!**** *RDSLTRAJ* - Read in the trajectory at t-dt from work file

!     Purpose.  Read in the trajectory at t-dt from work file
!     (For use in tangent-linear and adjoint of semi-Lagrangian)

!**   Interface.
!     ----------
!        *CALL* *RDSLTRAJ(...)*

!        Explicit arguments :  KSTEP   - time step            (input)
!        --------------------  KPCT    - packet number        (input)
!                              KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              KJUMP   - offset into gp array (input)
!                              KFIELDS - number of fields     (input)

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. EMPTB    - interface to packing routines
!     ---------- MIOREAD  - write routine from MIO package

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton  *ECMWF* (after RDPHTRAJ)

!     Modifications.
!     --------------
!        Original : 99-01-21
!        Modified by C. Temperton 99-06-17 (SL buffers for L2TLFF)
!        Modified by C. Temperton 99-08-20 (Adapted for 3D model)
!            (new version RDSLTRAJ2 created for SWE model)
!        Modified by C. Temperton 00-07-10 Allow NPCKSLTRAJ=2
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,LGPO3      ,LSPO3
USE YOMTRSL  , ONLY : NLENGTSLB,TRAJSL   ,NTRSLTYPE  ,NPCKSLTRAJ
USE YOMDYN   , ONLY : LADVF    ,L2TLFF 


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KFIELDS
INTEGER_M :: KJUMP
INTEGER_M :: KPCT
INTEGER_M :: KSTA
INTEGER_M :: KSTEP




REAL_B :: PUT95   (NPROMA,NFLEVG)
REAL_B :: PVT95   (NPROMA,NFLEVG)
REAL_B :: PEDOTT95(NPROMA,NFLEVG)
REAL_B :: PUNLT95 (NPROMA,NFLEVG)
REAL_B :: PVNLT95 (NPROMA,NFLEVG)
REAL_B :: PTNLT95 (NPROMA,NFLEVG)
REAL_B :: PSPNLT95(NPROMA,NFLEVG)
REAL_B :: PUL95   (NPROMA,NFLEVG)
REAL_B :: PVL95   (NPROMA,NFLEVG)
REAL_B :: PTL95   (NPROMA,NFLEVG)
REAL_B :: PQL95   (NPROMA,NFLEVG)
REAL_B :: PO3L95  (NPROMA,NFLEVG)
REAL_B :: PCL95   (NPROMA,NFLEVG)
REAL_B :: PUL05   (NPROMA,NFLEVG)
REAL_B :: PVL05   (NPROMA,NFLEVG)
REAL_B :: PTL05   (NPROMA,NFLEVG)
REAL_B :: PX95    (NPROMA)
REAL_B :: PUT15   (NPROMA,NFLEVG)
REAL_B :: PVT15   (NPROMA,NFLEVG)
REAL_B :: PURL05  (NPROMA,NFLEVG)
REAL_B :: PVRL05  (NPROMA,NFLEVG)
REAL_B :: PWRL05  (NPROMA,NFLEVG)
REAL_B :: PURL5   (NPROMA,NFLEVG)
REAL_B :: PVRL5   (NPROMA,NFLEVG)
REAL_B :: PWRL5   (NPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK


!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOCKS, IJUMP, ILENB, IPCKUNIT, &
             &ISTAGPB, IWORDS, JF, NEXPBTSL

!     LOCAL LOGICAL SCALARS


INTERFACE
#include "emptb.h"
END INTERFACE

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'RDSLTRAJ') CALL ABOR1('RDSLTRAJ: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!     Dirty!! - should be in YOMIOP?
NEXPBTSL=6

!*       1.    READ IN GRIDPOINT ARRAY.
!              ------------------------

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

ILENB   = NLENGTSLB
IJUMP=KJUMP-1
IF (NPCKSLTRAJ == 1) THEN
  ISTAGPB = 1+IJUMP*KFIELDS
ELSE

!  It is assumed that TRAJSL data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

  IBLOCKS=IJUMP/NPROMA
  IF (IBLOCKS*NPROMA /= IJUMP)&
   &CALL ABOR1('RDSLTRAJ: INCONSISTENT WRITING OF PACKED DATA')
  IPCKUNIT = (NPROMA+NPCKSLTRAJ-1)/NPCKSLTRAJ
  ISTAGPB = 1+IPCKUNIT*IBLOCKS*KFIELDS
ENDIF

!        1.3      UPPER AIR 3D FIELDS

IF (NTRSLTYPE == 1) THEN
  DO JF=1,NFLEVG
    CALL EMPTB(IWORDS,PUT95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PVT95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PEDOTT95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PUNLT95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PVNLT95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PTNLT95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PSPNLT95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
  ENDDO
ELSEIF (NTRSLTYPE == 2) THEN
  DO JF=1,NFLEVG
    CALL EMPTB(IWORDS,PUL95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PVL95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PTL95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PQL95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    IF (LGPO3.OR.LSPO3) THEN
      CALL EMPTB(IWORDS,PO3L95(KSTA,JF),TRAJSL(:,KSTEP),&
       &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    ENDIF
    CALL EMPTB(IWORDS,PCL95(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PUL05(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PVL05(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PTL05(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    IF (LADVF.AND.L2TLFF) THEN
      CALL EMPTB(IWORDS,PUT15(KSTA,JF),TRAJSL(:,KSTEP),&
       &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
      CALL EMPTB(IWORDS,PVT15(KSTA,JF),TRAJSL(:,KSTEP),&
       &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    ENDIF
    CALL EMPTB(IWORDS,PURL05(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PVRL05(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PWRL05(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PURL5(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PVRL5(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
    CALL EMPTB(IWORDS,PWRL5(KSTA,JF),TRAJSL(:,KSTEP),&
     &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
  ENDDO
  CALL EMPTB(IWORDS,PX95(KSTA),TRAJSL(:,KSTEP),&
   &ILENB,ISTAGPB,NPCKSLTRAJ,NEXPBTSL)
  
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RDSLTRAJ


