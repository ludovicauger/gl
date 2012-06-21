SUBROUTINE RDPHTRSF (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS,PQS,PTS,PSNS )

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


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NPROMA
USE YOMSC2   , ONLY : NSLBR
USE YOMTPHY  , ONLY : NLENGTS5B,TRAJPHSF ,NSTAGTS5B
USE YOMIOP   , ONLY : NPCKFTS5 ,NEXPBTS5


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KFIELDS
INTEGER_M :: KJUMP
INTEGER_M :: KPCT
INTEGER_M :: KSTA
INTEGER_M :: KSTEP




REAL_B :: PQS(NPROMA),PTS(NPROMA),PSNS(NPROMA)

REAL_B :: ZGPS5  (((NPROMA*KFIELDS-1)/512+1)*512)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, ILENB, ILENR, IREC, ISTA, ISTAGPB, IWORDS, IZGPS5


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

ISTAGPB = NSTAGTS5B(KPCT)+1+(KJUMP-1)*KFIELDS
ILENB   = NLENGTS5B

!        1.3       SURFACE 2D FIELDS

CALL EMPTB(IWORDS,PQS(KSTA),TRAJPHSF(KSTEP,:)&
 &,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)
CALL EMPTB(IWORDS,PTS(KSTA),TRAJPHSF(KSTEP,:)&
 &,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)
CALL EMPTB(IWORDS,PSNS(KSTA),TRAJPHSF(KSTEP,:)&
 &,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RDPHTRSF


