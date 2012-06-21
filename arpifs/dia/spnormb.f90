SUBROUTINE SPNORMB(PX,KLEV,KNML,PSN,PSM,PMET,KFLEV,KFLSUR)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NUMP
USE YOMLAP   , ONLY : NASM0    ,NASRN    ,MYMS
USE YOMCT0   , ONLY : NSPPR    ,NPROC

#ifdef DOC

!**** *SPNORMB* - Compute norms in spectral space

!     Purpose.
!     --------
!        Compute the norm in spectral space for a given level and
!        a given n (and m)

!**   Interface.
!     ----------
!        *CALL* *SPNORMB(PX,KLEV,KNML,PSN,PSM,PMET,KFLEV,KFLSUR)

!        Explicit arguments :
!        --------------------
!        PX(KFLSUR,NSPEC2) : Input array                         (input)
!        KLEV              : level of computation                (input)
!        KNML              : n and m values                      (input)
!        PSN(KFLEV,KNM)    : spectrum at constant n
!                            only this value is computed.        (output)
!        PSM(KFLEV,KNM)    : spectrum at constant m
!                            only this value is computed.        (output)
!        PMET(0:NSMAX)     : metric                              (input)
!        KFLEV, KFLSUR     : First dimension of output and       (input)
!                            input arrays.

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals. None
!     ----------
!      Called by SPNORMBM.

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
!        Modified : 97-02-02 L.Isaksen   Merged with MP version
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFLSUR
INTEGER_M :: KLEV
INTEGER_M :: KNML


REAL_B :: PX(KFLSUR,NSPEC2)
REAL_B :: PSN(KFLEV,NUMP)
REAL_B :: PSM(KFLEV,NUMP)
REAL_B :: PMET(0:NSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: INM, ISP, ISP0, JM, JN


!     ------------------------------------------------------------------

!*       1.    COMPUTE for a given n (=KNM).
!              -----------------------------

INM=MYMS(KNML)
IF (NPROC == 1.AND.NSPPR >= 2) THEN
  PSN(KLEV,KNML)=_ZERO_
  DO JM=NASRN(INM),1,-1
    ISP=NASM0(JM)+(INM-JM)*2
    PSN(KLEV,KNML)=PSN(KLEV,KNML)+_TWO_*(PX(KLEV,ISP  )**2+PX(KLEV,ISP+1)**2)
  ENDDO
  ISP0=NASM0(0)+INM*2
  PSN(KLEV,KNML)=(PSN(KLEV,KNML)+PX(KLEV,ISP0)**2)*PMET(INM)
ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTE for a given m (=KNM).
!              -----------------------------

PSM(KLEV,KNML)=_ZERO_
IF(INM == 0)THEN
  DO JN=0,NSMAX
    ISP=NASM0(0)+JN*2
    PSM(KLEV,KNML)=PSM(KLEV,KNML)+PMET(JN)*PX(KLEV,ISP)**2
  ENDDO
ELSE
  DO JN=INM,NSMAX
    ISP=NASM0(INM)+(JN-INM)*2
    PSM(KLEV,KNML)=PSM(KLEV,KNML)+_TWO_*PMET(JN)*&
     &(PX(KLEV,ISP)**2+PX(KLEV,ISP+1)**2)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPNORMB
