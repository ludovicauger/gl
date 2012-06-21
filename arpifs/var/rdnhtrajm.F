      SUBROUTINE RDNHTRAJM (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS,
     &                     PSPD95,PSVD95,PVORT95,PDIVT95,PUT95L,PVT95L)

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
!     ---------- MIOREAD - read routine from MIO package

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
#include "emptb.h"
      END INTERFACE

!     ------------------------------------------------------------------


!*       1.    READ OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

      IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

      IF(LIOTRPS) THEN
        IZGP95 = LOC(ZGP95)
        IREC=KPCT-NDGSA+1+(NSLBR-NDGSA+1)*KSTEP
        ILENR=0
        CALL MIOREAD(NIOGP95,IREC,ILENR,IZGP95,'WAIT')
        ISTA=1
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
     &     CALL ABOR1('RDNHTRAJM: INCONSISTENT READING OF PACKED DATA')
          IPCKUNIT = (NPROMA+NPCKFT95-1)/NPCKFT95
          ISTAGPB = NSTANH95B(KPCT)+1+IPCKUNIT*IBLOCKS*KFIELDS
        ENDIF
      ENDIF

!        1.3      UPPER AIR 3D FIELDS

      IF(LIOTRPS) THEN
        DO JF=1,NFLEVG
          CALL EMPTB(IWORDS,PSPD95 (KSTA,JF),ZGP95,ILENR,ISTA,
     &     NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PSVD95 (KSTA,JF),ZGP95,ILENR,ISTA,
     &     NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PVORT95(KSTA,JF),ZGP95,ILENR,ISTA,
     &     NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PDIVT95(KSTA,JF),ZGP95,ILENR,ISTA,
     &     NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PUT95L (KSTA,JF),ZGP95,ILENR,ISTA,
     &     NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PVT95L (KSTA,JF),ZGP95,ILENR,ISTA,
     &     NPCKFT95,NEXPBT95)
        ENDDO
      ELSE
        DO JF=1,NFLEVG
          CALL EMPTB(IWORDS,PSPD95 (KSTA,JF),TRAJNH(KSTEP,:)
     &     ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PSVD95 (KSTA,JF),TRAJNH(KSTEP,:)
     &     ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PVORT95 (KSTA,JF),TRAJNH(KSTEP,:)
     &     ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PDIVT95 (KSTA,JF),TRAJNH(KSTEP,:)
     &     ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PUT95L (KSTA,JF),TRAJNH(KSTEP,:)
     &     ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PVT95L (KSTA,JF),TRAJNH(KSTEP,:)
     &     ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
        ENDDO
      ENDIF   

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDNHTRAJM
