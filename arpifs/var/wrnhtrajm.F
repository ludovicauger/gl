      SUBROUTINE WRNHTRAJM (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS,
     &                      PSPD95,PSVD95,PVORT95,PDIVT95,PUT95L,PVT95L)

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

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
      USE YOMSC2   , ONLY : NSLBR
      USE YOMTNH   , ONLY : NLENNH95B,TRAJNH   ,NSTANH95B
      USE YOMIOP   , ONLY : NIOGP95  ,NPCKFT95 ,NEXPBT95
      USE YOMSIMPHL, ONLY : LIOTRPS

      IMPLICIT LOGICAL (L)

      REAL PSPD95  (NPROMA,NFLEVG)
      REAL PSVD95  (NPROMA,NFLEVG)
      REAL PVORT95 (NPROMA,NFLEVG)
      REAL PDIVT95 (NPROMA,NFLEVG)
      REAL PUT95L  (NPROMA,NFLEVG)
      REAL PVT95L  (NPROMA,NFLEVG)

      REAL ZGP95  (((NPROMA*KFIELDS-1)/512+1)*512)

      INTERFACE
#include "fillb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

      IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

      IF(LIOTRPS) THEN
        IZGP95 = LOC(ZGP95)
        ILEN   = NPROMA*KFIELDS
        ILENR = ((ILEN-1)/512+1)*512
        ISTA  = 1
      ELSE
        ILENB   = NLENNH95B
        IJUMP=KJUMP-1
        IF (NPCKFT95.EQ.1) THEN
          ISTAGPB = NSTANH95B(KPCT)+1+IJUMP*KFIELDS
        ELSE

!  It is assumed that TRAJNH data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

          IBLOCKS=IJUMP/NPROMA
          IF (IBLOCKS*NPROMA.NE.IJUMP)
     &     CALL ABOR1('WRPHTRAJ: INCONSISTENT WRITING OF PACKED DATA')
          IPCKUNIT = (NPROMA+NPCKFT95-1)/NPCKFT95
          ISTAGPB = NSTANH95B(KPCT)+1+IPCKUNIT*IBLOCKS*KFIELDS
        ENDIF
      ENDIF

!        1.3      UPPER AIR 3D FIELDS

      IF(LIOTRPS) THEN
        DO JF=1,NFLEVG
          CALL FILLB(IWORDS,PSPD95 (KSTA,JF),ZGP95,ILENR,ISTA,
     &       NPCKFT95,NEXPBT95)
          CALL FILLB(IWORDS,PSVD95 (KSTA,JF),ZGP95,ILENR,ISTA,
     &       NPCKFT95,NEXPBT95)
          CALL FILLB(IWORDS,PVORT95(KSTA,JF),ZGP95,ILENR,ISTA,
     &       NPCKFT95,NEXPBT95)
          CALL FILLB(IWORDS,PDIVT95(KSTA,JF),ZGP95,ILENR,ISTA,
     &       NPCKFT95,NEXPBT95)
          CALL FILLB(IWORDS,PUT95L (KSTA,JF),ZGP95,ILENR,ISTA,
     &       NPCKFT95,NEXPBT95)
          CALL FILLB(IWORDS,PVT95L (KSTA,JF),ZGP95,ILENR,ISTA,
     &       NPCKFT95,NEXPBT95)
        ENDDO
      ELSE
        DO JF=1,NFLEVG
          CALL FILLB(IWORDS,PSPD95 (KSTA,JF),TRAJNH(KSTEP,:)
     &            ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL FILLB(IWORDS,PSVD95 (KSTA,JF),TRAJNH(KSTEP,:)
     &            ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL FILLB(IWORDS,PVORT95(KSTA,JF),TRAJNH(KSTEP,:)
     &            ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL FILLB(IWORDS,PDIVT95(KSTA,JF),TRAJNH(KSTEP,:)
     &            ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL FILLB(IWORDS,PUT95L (KSTA,JF),TRAJNH(KSTEP,:)
     &            ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL FILLB(IWORDS,PVT95L (KSTA,JF),TRAJNH(KSTEP,:)
     &            ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
        ENDDO
      ENDIF

      IF(LIOTRPS) THEN
        ILENP  = ISTA-1
        ILENRP = ((ILENP-1)/512+1)*512
        IREC   = KPCT-NDGSA+1+(NSLBR-NDGSA+1)*KSTEP
        CALL MIOWRITE(NIOGP95,IREC,ILENRP,IZGP95,'WAIT')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRNHTRAJM
