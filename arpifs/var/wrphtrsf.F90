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
!                              PQS,PTS,PSNS: trajectory to be written
!                                        on a buffer          (input)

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

USE YOMDIM   , ONLY : NPROMA
USE YOMTPHY  , ONLY : NLENGTS5B,TRAJPHSF
USE YOMIOP   , ONLY : NPCKFTS5 ,NEXPBTS5

!     ------------------------------------------------------------------

IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN) :: KEND
INTEGER_M,INTENT(IN) :: KFIELDS
INTEGER_M,INTENT(IN) :: KJUMP
INTEGER_M,INTENT(IN) :: KPCT
INTEGER_M,INTENT(IN) :: KSTA
INTEGER_M,INTENT(IN) :: KSTEP
REAL_B,INTENT(IN)    :: PQS(NPROMA),PTS(NPROMA),PSNS(NPROMA)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ILENB, ISTAGPB, IWORDS


INTERFACE
#include "fillb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

ISTAGPB = 1+(KJUMP-1)*KFIELDS
ILENB   = NLENGTS5B

!         1.3       SURFACE 2D FIELDS

CALL FILLB(IWORDS,PQS(KSTA),TRAJPHSF(:,KSTEP)&
 &,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)
CALL FILLB(IWORDS,PTS(KSTA),TRAJPHSF(:,KSTEP)&
 &,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)
CALL FILLB(IWORDS,PSNS(KSTA),TRAJPHSF(:,KSTEP)&
 &,ILENB,ISTAGPB,NPCKFTS5,NEXPBTS5)


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRPHTRSF


