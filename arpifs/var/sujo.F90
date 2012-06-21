SUBROUTINE SUJO

!**** *SUJO*   - Routine to initialize JO

!     Purpose.
!     --------
!           Initialize JO
!**   Interface.
!     ----------
!        *CALL* *SUJO

!     Method.
!     -------
!        FIRST THE FIRST PART OF THE TABLE CONTAINING THE COST FUNCTIONS
!     IS SET TO 0. THEN THE OBS. TYPE SUB-OBS. TYPE/VARIABLE/AREA RELA-
!     TIONSHIPS ARE SET VIA 0/1 TABLES. FINALLY, THE ABOVE RELATIONSHIPS
!     ARE MAPED UP INTO SECOND PART OF FJO.

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF software documentation of the variational
!     analysis.

!     Authors.
!     --------
!        Drasko Vasiljevic and Jean Pailleux

!     Modifications.
!     --------------
!        Original : 90/03/19
!     E. Andersson: 94-03-28 Make Jo accumulation reproducible

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA
USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
USE YOMCOSJO , ONLY : NOTAREA  ,NOTVAR   ,NOTSOBT
USE YOMCOSJO1, ONLY : FJO      ,FJOS
USE PARDIMO  , ONLY : JPXVAR


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IAREAB1, IAREAB2, IOTAREA, IOTSOBT, IOTVAR,&
             &ISOBTB1, ISOBTB2, IVALUE, IVALUE1, IVALUE2, &
             &IVARB1, IVARB2, JAREA, JOBT, JSOBT, JVAR

!     LOCAL REAL SCALARS
REAL_B :: ZVALUE

!*
#include "fcobs.h"

!*
!        1.    COMMON BLOCK DATA DEFINED IN BLOCK DATA SUJOBL
!              ----------------------------------------------



!        2.    PRE-SET OBSERVATION COST FUNCTION (FIRST PART)
!              FJO(1,..,..,..,..) TO 0.
!              ----------------------------------------------


!*       2.1  THE FJO ARRAY IS USED FOR DIAGNOSTICS ONLY
!             THE FJOS ARRAY CONTAINS THE ACTUAL COST-FUNCTION

FJO(1,:,:,:,:) = _ZERO_

FJOS(:) = _ZERO_
!*
!     ------------------------------------------------------------------

!        3. MAP THE RELATIONSHIPS INTO THE FJO
!           ----------------------------------


!*       3.1  LOOP OVER OBS. TYPES/SUB-OBS. TYPES/VARIABLES/AREAS


DO JOBT  = 1,NMXOTP
  DO JSOBT = 1,NMXSOBT
    IOTSOBT  = NOTSOBT(JSOBT,JOBT) + 2
    ISOBTB1  = IBITS(IOTSOBT,0,1)
    ISOBTB2  = IBITS(IOTSOBT,1,1)
    DO JAREA = 1,NMXAREA
      IOTAREA  = NOTAREA(JAREA,JOBT) + 2
      IAREAB1  = IBITS(IOTAREA,0,1)
      IAREAB2  = IBITS(IOTAREA,1,1)
      DO JVAR  = 1,MIN(NMXVAR,JPXVAR)
        IOTVAR   = NOTVAR (JVAR ,JOBT) + 2
        IVARB1   = IBITS(IOTVAR ,0,1)
        IVARB2   = IBITS(IOTVAR ,1,1)
        IVALUE1  = IOR( IOR(ISOBTB1,IVARB1), IAREAB1)
        IVALUE2  = IAND( IAND(ISOBTB2,IVARB2), IAREAB2)
        IVALUE   = 0
        IVALUE   = INSERT(IVALUE,IVALUE1,0)
        IVALUE   = INSERT(IVALUE,IVALUE2,1)
        ZVALUE   = REAL(IVALUE-2,JPRB)

!*       3.1.1 COPY THE VALUE

        FJO     (2,JOBT ,JSOBT,JVAR ,JAREA) = ZVALUE

      ENDDO
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUJO
