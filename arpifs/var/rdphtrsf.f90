      SUBROUTINE RDPHTRSF (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS,
     &                     PQS,PTS,PSNS )

!**** *RDPHTRSF* - Read out the trajectory for surface arrays 
!                  from work file

!     Purpose.  Read out the trajectory for surface arrays 
!     --------  from work file

!**   Interface.
!     ----------
!        *CALL* *RDPHTRSF(...)*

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
!      M. Janiskova

!     Modifications.
!     --------------
!        Original : 96-12-10
!        Modified :
!           97-05-05, adapted for message passing

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NPROMA
      USE YOMSC2   , ONLY : NSLBR
      USE YOMTPHY  , ONLY : NLENGTS5B,TRAJPHSF ,NSTAGTS5B
      USE YOMIOP   , ONLY : NIOGPS5  ,NPCKFTS5 ,NEXPBTS5
      USE YOMSIMPHL, ONLY : LIOTRPS

      IMPLICIT LOGICAL (L)


      REAL PQS(NPROMA),PTS(NPROMA),PSNS(NPROMA)

      REAL ZGPS5  (((NPROMA*KFIELDS-1)/512+1)*512)

      INTERFACE
#include "emptb.h"
      END INTERFACE

!     ------------------------------------------------------------------


!*       1.    READ OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

      ILEN   = NPROMA*KFIELDS
      IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

      IF(LIOTRPS) THEN
        IZGPS5 = LOC(ZGPS5)
        IREC=KPCT-NDGSA+1+(NSLBR-NDGSA+1)*KSTEP
        ILENR=0
        CALL MIOREAD(NIOGPS5,IREC,ILENR,IZGPS5,'WAIT')
        ISTA=1
      ELSE
        ISTAGPB = NSTAGTS5B(KPCT)+1+(KJUMP-1)*KFIELDS
        ILENB   = NLENGTS5B
      ENDIF

!        1.3       SURFACE 2D FIELDS

      IF(LIOTRPS) THEN
        CALL EMPTB(IWORDS,PQS(KSTA),ZGPS5,ILENR,ISTA,
     &   NPCKFTS5,NEXPBTS5)
        CALL EMPTB(IWORDS,PTS(KSTA),ZGPS5,ILENR,ISTA,
     &   NPCKFTS5,NEXPBTS5)
        CALL EMPTB(IWORDS,PSNS(KSTA),ZGPS5,ILENR,ISTA,
     &   NPCKFTS5,NEXPBTS5)
      ELSE
        CALL EMPTB(IWORDS,PQS(KSTA),TRAJPHSF(KSTEP,:)
     &   ,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)
        CALL EMPTB(IWORDS,PTS(KSTA),TRAJPHSF(KSTEP,:)
     &   ,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)
        CALL EMPTB(IWORDS,PSNS(KSTA),TRAJPHSF(KSTEP,:)
     &   ,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDPHTRSF

