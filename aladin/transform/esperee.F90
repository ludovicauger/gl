SUBROUTINE ESPEREE(KFLSUR,KFIELD,PSPEC,PREEL)

!**** *ESPEREE* -Inverse transform to Grid-point space

!     Purpose.
!     --------
!     Transform from Spectral space to grid-point space.

!**   Interface.
!     ----------
!        *CALL* *SPEREE(...)

!        Explicit arguments :
!        --------------------
!           KFLSUR   : first dimension of PSPEC
!           KFIELD   : number of fields to be transformed
!           PSPEC    : spectral input array
!           PREEL    : grid point output array

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.  EINV_TRANS - inverse transform (TRANS lib)
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of dummy argument LDPOLE, and code under LDPOLE.
!        =99-03-29= Deborah Salmond  JUMP in FTINV changed to 1
!        Modified : 99-05-28  D.Salmond - Optimise copies in trltom/trmtol. 
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1
!        Modified : 25/10/00 M.Hamrud  : TRANS package
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2 
USE YOMCT0   , ONLY : NPRTRV
USE YOMGEM   , ONLY : NGPTOT
USE YOMMP    , ONLY : MYSETV


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KFLSUR


REAL_B :: PSPEC(KFLSUR,NSPEC2)
REAL_B :: PREEL(NGPTOT,KFIELD,1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILF,ISTG,IFLDPP,IREST,IGF
INTEGER_M :: INUMLF(NPRTRV),IVSETSC(KFIELD)
INTEGER_M :: JROCB

!     LOCAL LOGICAL SCALARS


INTERFACE
#include "einv_trans.h"
END INTERFACE

!  INITIALISATION

ILF = 0
IF( KFIELD == 1 )THEN
  IVSETSC(1) = NPRTRV
  IF(NPRTRV == MYSETV) THEN
    ILF = 1
  ENDIF
  ISTG=2
ELSE
  IFLDPP=KFIELD/NPRTRV
  IREST=KFIELD-IFLDPP*NPRTRV
  DO JROCB=1,NPRTRV
    IF( JROCB <= IREST )THEN
      INUMLF(JROCB)=IFLDPP+1
    ELSE
      INUMLF(JROCB)=IFLDPP
    ENDIF
  ENDDO
  ILF = INUMLF(MYSETV)
  ISTG = 1
  DO JROCB=1,NPRTRV
    IVSETSC(ISTG:ISTG+INUMLF(JROCB)-1) = JROCB
    ISTG = ISTG+INUMLF(JROCB)
  ENDDO
ENDIF
IGF = ISTG-1

CALL EINV_TRANS(PSPSCALAR=PSPEC(1:ILF,:),KPROMA=NGPTOT,KVSETSC=IVSETSC(1:IGF),&
 &PGP=PREEL)


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPEREE


