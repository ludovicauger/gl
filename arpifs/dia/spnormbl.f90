SUBROUTINE SPNORMBL(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NUMP
USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC
USE YOMCT0   , ONLY : NTASKS   ,LMLTSK

#ifdef DOC

!**** *SPNORMBL* - Compute norms in spectral space, multitasking interface

!     Purpose.
!     --------
!        Compute the norm in spectral space

!**   Interface.
!     ----------
!        *CALL* *SPNORMBL(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)

!        Explicit arguments :
!        --------------------
!        PX(KFLSUR,NSPEC2) : Input array                         (input)
!        PSN(NFLEV,NUMP)   : spectrum at constant n             (output)
!        PSM(NFLEV,NUMP)   : spectrum at constant m             (output)
!        KLEV              : level of computation                (input)
!        PMET(0:NSMAX)     : Metric                              (input)
!        KFLEV, KFLSUR     : first dimensioning of output and    (input)
!                            input arrays.

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      Calls SPNORMBM.
!      Called by SPNORM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-20
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 97-02-02 L.Isaksen   Merged with Message Passing code
!        D Dent   : 97-10-03 replace SECOND by USER_CLOCK
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFLSUR
INTEGER_M :: KLEV




REAL_B :: PX(KFLSUR,NSPEC2)
REAL_B :: PSN(KFLEV,NUMP)
REAL_B :: PSM(KFLEV,NUMP)
REAL_B :: PMET(0:NSMAX)
EXTERNAL SPNORMBM

!     LOCAL INTEGER SCALARS
INTEGER_M :: JROC


!     ------------------------------------------------------------------

!*       1.    Call SPNORMBM.
!              --------------

M =0
IF(LMLTSK) THEN
  DO JROC=1,NTASKS-1
    NTSKCA(3,JROC)=JROC
    NTSKCA(5,JROC)=NSTKSZ
    NTSKCA(7,JROC)=NSTKINC
    CALL TSKSTART(NTSKCA(1,JROC),SPNORMBM,PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)
  ENDDO

  CALL SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)

  DO JROC=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JROC))
  ENDDO
ELSE
  CALL SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPNORMBL
