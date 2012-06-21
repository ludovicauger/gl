      SUBROUTINE RDPHTRAJM (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS,
     &                     PUT95,PVT95,PTT95,PQT95,PSP95)

!**** *RDPHTRAJM* - Read out the trajectory at t-dt from work file

!     Purpose.  Read out the trajectory at t-dt from work file
!     --------

!**   Interface.
!     ----------
!        *CALL* *RDPHTRAJM(...)*

!        Explicit arguments :  KSTEP - time step              (input)
!        --------------------  KPCT   - packet number         (input)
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
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Francois Mahfouf  *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-18
!        Modified :
!           95-12-05, read out the trajectory at t-dt for simplified
!                     physics of Meteo-France (M. Janiskova)
!           97-05-05, adapted for message passing

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
      USE YOMSC2   , ONLY : NSLBR
      USE YOMTPHY  , ONLY : NLENGT95B,TRAJPHYS ,NSTAGT95B
      USE YOMIOP   , ONLY : NIOGP95  ,NPCKFT95 ,NEXPBT95
      USE YOMSIMPHL, ONLY : LIOTRPS

      IMPLICIT LOGICAL (L)


      REAL PUT95   (NPROMA,NFLEVG)
      REAL PVT95   (NPROMA,NFLEVG)
      REAL PTT95   (NPROMA,NFLEVG)
      REAL PQT95   (NPROMA,NFLEVG)
      REAL PSP95   (NPROMA)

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
        ILENB   = NLENGT95B
        IJUMP=KJUMP-1
        IF (NPCKFT95.EQ.1) THEN
          ISTAGPB = NSTAGT95B(KPCT)+1+IJUMP*KFIELDS
        ELSE

!  It is assumed that TRAJPHYS data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

          IBLOCKS=IJUMP/NPROMA
          IF (IBLOCKS*NPROMA.NE.IJUMP)
     &     CALL ABOR1('RDPHTRAJM: INCONSISTENT READING OF PACKED DATA')
          IPCKUNIT = (NPROMA+NPCKFT95-1)/NPCKFT95
          ISTAGPB = NSTAGT95B(KPCT)+1+IPCKUNIT*IBLOCKS*KFIELDS
        ENDIF
      ENDIF

!        1.3      UPPER AIR 3D FIELDS

      IF(LIOTRPS) THEN
        DO JF=1,NFLEVG
          CALL EMPTB(IWORDS,PUT95 (KSTA,JF),ZGP95,ILENR,ISTA,
     &     NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PVT95 (KSTA,JF),ZGP95,ILENR,ISTA,
     &     NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PTT95 (KSTA,JF),ZGP95,ILENR,ISTA,
     &     NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PQT95 (KSTA,JF),ZGP95,ILENR,ISTA,
     &     NPCKFT95,NEXPBT95)
        ENDDO
      ELSE
        DO JF=1,NFLEVG
          CALL EMPTB(IWORDS,PUT95(KSTA,JF),TRAJPHYS(KSTEP,:)
     &     ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PVT95(KSTA,JF),TRAJPHYS(KSTEP,:)
     &     ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PTT95(KSTA,JF),TRAJPHYS(KSTEP,:)
     &     ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
          CALL EMPTB(IWORDS,PQT95(KSTA,JF),TRAJPHYS(KSTEP,:)
     &     ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
        ENDDO
      ENDIF   

!        1.4      SURFACE 2D FIELDS

      IF(LIOTRPS) THEN
        CALL EMPTB(IWORDS,PSP95(KSTA),ZGP95,ILENR,ISTA,
     &   NPCKFT95,NEXPBT95)
      ELSE
        CALL EMPTB(IWORDS,PSP95(KSTA),TRAJPHYS(KSTEP,:)
     &   ,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDPHTRAJM
