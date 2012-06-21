      SUBROUTINE WRSLTRAJ (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS
     &                    ,PUT95,PVT95,PSPNLT95,PUL95,PVL95
     &                    ,PSPL95,PUL05,PVL05,PSPL05
     &                    ,PURL05,PVRL05,PURL5,PVRL5)

!**** *WRSLTRAJ* - Write out the trajectory at t-dt to work file

!     Purpose.  Write out the trajectory at t-dt to work file
!     (For use in tangent-linear and adjoint of semi-Lagrangian)

!**   Interface.
!     ----------
!        *CALL* *WRSLTRAJ(...)*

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

!     Externals. FILLB    - interface to packing routines
!     ---------- MIOWRITE - write routine from MIO package

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton  *ECMWF* (after WRPHTRAJ)

!     Modifications.
!     --------------
!        Original : 99-01-21
!        ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
      USE YOMSC2   , ONLY : NSLBR
      USE YOMTRSL  , ONLY : NLENGTSLB,TRAJSL   ,NSTAGTSLB,NTRSLTYPE

      IMPLICIT LOGICAL (L)


      REAL PUT95   (NPROMA)
      REAL PVT95   (NPROMA)
      REAL PSPNLT95(NPROMA)
      REAL PUL95   (NPROMA)
      REAL PVL95   (NPROMA)
      REAL PSPL95  (NPROMA)
      REAL PUL05   (NPROMA)
      REAL PVL05   (NPROMA)
      REAL PSPL05  (NPROMA)
      REAL PURL05  (NPROMA)
      REAL PVRL05  (NPROMA)
      REAL PURL5   (NPROMA)
      REAL PVRL5   (NPROMA)

      REAL ZGPSL  (((NPROMA*KFIELDS-1)/512+1)*512)

      INTERFACE
#include "fillb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!     Dirty!! - should be in YOMIOP?
      LIOTRSL=.FALSE.
      NPCKFTSL=1
      NEXPBTSL=6
      NIOGPSL=0

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

      IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

      IF(LIOTRSL) THEN
        IZGPSL = LOC(ZGPSL)
        ILEN   = NPROMA*KFIELDS
        ILENR = ((ILEN-1)/512+1)*512
        ISTA  = 1
      ELSE
        ILENB   = NLENGTSLB
        IJUMP=KJUMP-1
        IF (NPCKFTSL.EQ.1) THEN
          ISTAGPB = NSTAGTSLB(KPCT)+1+IJUMP*KFIELDS
        ELSE

!  It is assumed that TRAJSL data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

          IBLOCKS=IJUMP/NPROMA
          IF (IBLOCKS*NPROMA.NE.IJUMP)
     &     CALL ABOR1('WRSLTRAJ: INCONSISTENT WRITING OF PACKED DATA')
          IPCKUNIT = (NPROMA+NPCKFTSL-1)/NPCKFTSL
          ISTAGPB = NSTAGTSLB(KPCT)+1+IPCKUNIT*IBLOCKS*KFIELDS
        ENDIF
      ENDIF  

!        1.3      UPPER AIR 3D FIELDS

      IF(LIOTRSL) THEN
        IF (NTRSLTYPE.EQ.1) THEN
          CALL FILLB(IWORDS,PUT95(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PVT95(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PSPNLT95(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
        ELSEIF (NTRSLTYPE.EQ.2) THEN
          CALL FILLB(IWORDS,PUL95(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PVL95(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PSPL95(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PUL05(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PVL05(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PSPL05(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PURL05(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PVRL05(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PURL5(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PVRL5(KSTA),ZGPSL,ILENR,ISTA,
     &       NPCKFTSL,NEXPBTSL)
        ENDIF
      ELSE  
        IF (NTRSLTYPE.EQ.1) THEN
          CALL FILLB(IWORDS,PUT95(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PVT95(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PSPNLT95(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
        ELSEIF (NTRSLTYPE.EQ.2) THEN
          CALL FILLB(IWORDS,PUL95(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PVL95(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PSPL95(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PUL05(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PVL05(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PSPL05(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PURL05(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PVRL05(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PURL5(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
          CALL FILLB(IWORDS,PVRL5(KSTA),TRAJSL(:,KSTEP),
     &       ILENB,ISTAGPB,NPCKFTSL,NEXPBTSL)
        ENDIF
      ENDIF  

      IF(LIOTRSL) THEN
        ILENP  = ISTA-1
        ILENRP = ((ILENP-1)/512+1)*512
        IREC   = KPCT-NDGSA+1+(NSLBR-NDGSA+1)*KSTEP
        CALL MIOWRITE(NIOGPSL,IREC,ILENRP,IZGPSL,'WAIT')
      ENDIF  
        

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRSLTRAJ

