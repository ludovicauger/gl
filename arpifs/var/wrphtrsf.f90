SUBROUTINE WRPHTRSF (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS,PQS,PTS,PSNS)

!**** *WRPHTRSF* - Write out the trajectory for surface arrays 
!                  to work file

!     Purpose.  Write out the trajectory for surface arrays 
!               to work file

!**   Interface.
!     ----------
!        *CALL* *WRPHTRSF(...)*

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
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Janiskova

!     Modifications.
!     --------------
!        Original : 95-12-05
!        Modified :
!           97-05-05, adapted for message passing

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NPROMA
USE YOMSC2   , ONLY : NSLBR
USE YOMTPHY  , ONLY : NLENGTS5B,TRAJPHSF ,NSTAGTS5B
USE YOMIOP   , ONLY : NIOGPS5  ,NPCKFTS5 ,NEXPBTS5
USE YOMSIMPHL, ONLY : LIOTRPS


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
INTEGER_M :: ILEN, ILENB, ILENP, ILENR, ILENRP, IREC,&
             &ISTA, ISTAGPB, IWORDS, IZGPS5


INTERFACE
#include "fillb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

ILEN   = NPROMA*KFIELDS
IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

IF(LIOTRPS) THEN
  IZGPS5 = LOC(ZGPS5)
  ILENR = ((ILEN-1)/512+1)*512
  ISTA  = 1
ELSE
  ISTAGPB = NSTAGTS5B(KPCT)+1+(KJUMP-1)*KFIELDS
  ILENB   = NLENGTS5B
ENDIF

!         1.3       SURFACE 2D FIELDS

IF(LIOTRPS) THEN
  CALL FILLB(IWORDS,PQS(KSTA),ZGPS5,ILENR,ISTA,NPCKFTS5,NEXPBTS5)
  CALL FILLB(IWORDS,PTS(KSTA),ZGPS5,ILENR,ISTA,NPCKFTS5,NEXPBTS5)
  CALL FILLB(IWORDS,PSNS(KSTA),ZGPS5,ILENR,ISTA,NPCKFTS5,NEXPBTS5)
ELSE
  CALL FILLB(IWORDS,PQS(KSTA),TRAJPHSF(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)
  CALL FILLB(IWORDS,PTS(KSTA),TRAJPHSF(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)
  CALL FILLB(IWORDS,PSNS(KSTA),TRAJPHSF(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)
ENDIF

IF(LIOTRPS) THEN
  ILENP  = ISTA-1
  ILENRP = ((ILENP-1)/512+1)*512
  IREC   = KPCT-NDGSA+1+(NSLBR-NDGSA+1)*KSTEP
  CALL MIOWRITE(NIOGPS5,IREC,ILENRP,IZGPS5,'WAIT')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRPHTRSF


