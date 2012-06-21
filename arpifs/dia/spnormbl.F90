SUBROUTINE SPNORMBL(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR,LDNWAVE)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2   ,NUMP     ,NSPECG
USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC
USE YOMCT0   , ONLY : NTASKS   ,LMLTSK

#ifdef DOC

!**** *SPNORMBL* - Compute norms in spectral space, multitasking interface

!     Purpose.
!     --------
!        Compute the norm in spectral space

!**   Interface.
!     ----------
!        *CALL* *SPNORMBL(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR,LDNWAVE)

!        Explicit arguments :
!        --------------------
!        PX      : Input array
!        PSN     : spectrum at constant n
!        PSM     : spectrum at constant m
!        KLEV    : number of levels of computation
!        PMET    : Metric
!        KFLEV   : first dimensioning of output arrays.
!        KFLSUR  : first dimensioning of input array.
!        LDNWAVE : .TRUE. to compute spectrum at constant n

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
!     R. El Khatib: 99-02-09 LDNWAVE ; overdimension NSPECG for PMET
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE



INTEGER_M, INTENT(IN)  :: KLEV, KFLEV, KFLSUR
LOGICAL, INTENT(IN)  :: LDNWAVE
REAL_B, INTENT   (IN)  :: PX(KFLSUR,NSPEC2), PMET(NSPECG)
REAL_B, INTENT   (OUT) :: PSN(KFLEV,NUMP), PSM(KFLEV,NUMP)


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
#ifdef SX4
    CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),&
#else
    CALL TSKSTART(NTSKCA(1,JROC),&
#endif
     &SPNORMBM,PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR,LDNWAVE)
  ENDDO

  CALL SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR,LDNWAVE)

  DO JROC=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JROC))
  ENDDO
ELSE
  CALL SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR,LDNWAVE)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPNORMBL
