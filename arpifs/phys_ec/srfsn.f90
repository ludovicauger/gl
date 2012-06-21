SUBROUTINE SRFSN(&
  &KIDIA,KFDIA,KLON,&
  &PTMST,&
  &PSNM1M,&
  &PCVS,PDHFQS,PSSFC,PSSFL,&
  &PSN,&
  &LDLAND)

!**** *SRFSN* -  COMPUTES CHANGES IN THE SNOW DEPTH.

!     P.VITERBO      E.C.M.W.F.     16/01/89
!     P.VITERBO      E.C.M.W.F.     16/03/93

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE CHANGES IN SNOW DEPTH BEFORE
!     CONSIDERING MELTING, AND CORRECTS IT TO AVOID NEGATIVE VALUES.

!**   INTERFACE.
!     ----------

!          *SRFSN* IS CALLED FROM *SURF*.


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER LATITUDE

!     INPUT PARAMETERS (REAL):

!    *PTMST*      TIME STEP                                      S

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PSNM1M*     SNOW (EQUIVALENT WATER DEPTH)                  M
!    *PCVS*       SNOW COVER (GRID BOX FRACTION)
!    *PDHFQS*     D/DSN (JQSN)                                 KG/M**3/S
!    *PSSFC*      CONVECTIVE  SNOW FLUX AT THE SURFACE         KG/M**2/S
!    *PSSFL*      LARGE SCALE SNOW FLUX AT THE SURFACE         KG/M**2/S


!     OUTPUT PARAMETERS AT T+1 (UNFILTERED,REAL):

!    *PSN*        SNOW (EQUIVALENT WATER DEPTH)                  M


!     METHOD.
!     -------

!          STRAIGHTFORWARD ONCE THE DEFINITION OF THE CONSTANTS IS
!     UNDERSTOOD. FOR THIS REFER TO DOCUMENTATION.

!     EXTERNALS.
!     ----------

!          NONE.

!     REFERENCE.
!     ----------

!          SEE SOIL PROCESSES' PART OF THE MODEL'S DOCUMENTATION FOR
!     DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : R
USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RQSNCR


!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLON

!     DUMMY REAL SCALARS
REAL_B :: PTMST

REAL_B :: PSNM1M(KLON)
REAL_B :: PCVS(KLON)     ,PDHFQS(KLON)    ,PSSFC(KLON)    ,PSSFL(KLON)
REAL_B :: PSN(KLON)
LOGICAL LDLAND(KLON)

!*         0.2    DECLARATION OF LOCAL VARIABLES.
!                 ----------- -- ----- ----------

REAL_B :: ZPSFL(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZCONS1, ZDPSFL, ZQSNCR, ZTMST


!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------

!*               PHYSICAL CONSTANTS.
!                -------- ----------

ZQSNCR=RQSNCR

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

ZTMST=PTMST

ZCONS1=ZTMST/RHOH2O

!     ------------------------------------------------------------------

!*          2. SNOW CHANGES.
!              ---- --------


DO JL=KIDIA,KFDIA

  IF (LDLAND(JL)) THEN

    ZDPSFL=_ZERO_
    IF (PSNM1M(JL)*ZQSNCR < _ONE_) THEN
      ZDPSFL=ZCONS1*PDHFQS(JL)*ZQSNCR
    ENDIF
    ZPSFL(JL)=PSSFL(JL)+PSSFC(JL)+PCVS(JL)*PDHFQS(JL)
    PSN(JL)=PSNM1M(JL)+ZCONS1*ZPSFL(JL)/(_ONE_-_HALF_*ZDPSFL)

  ELSE

!          SEA POINTS.

    PSN(JL)=PSNM1M(JL)
    ZPSFL(JL)=_ZERO_
  ENDIF

ENDDO

RETURN
END SUBROUTINE SRFSN
