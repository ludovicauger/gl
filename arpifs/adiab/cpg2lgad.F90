SUBROUTINE CPG2LGAD(CDCONF,KNUMB,&
     &KSTGLO,KSLB2,PGMV,PGMVS,&
     &PGM,&
     &PUT1,PVT1,PSPT1)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LTWOTL
USE YOMDIM   , ONLY : NPROMA
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMSC2   , ONLY : NFLDSLB2
USE YOMGMV   , ONLY : NDIMGMV,NDIMGMVS,YT0,YT9

#ifdef DOC
!**** *CPG2LGAD* - Grid point calculations 2D lagged part .(ADJ.)

!     Purpose.
!     --------
!           Grid point calculations 2D lagged part (adjoint).

!**   Interface.
!     ----------
!        *CALL* *CPG2LGAD(...)*

!        Explicit arguments :
!        --------------------

!        Remark: KSLB2, KSTGLO, CDCONF are currently useless.

!        ASSOCIATED WITH INPUT or INPUT-OUTPUT IN CPG2LAG:
!         CDCONF    : configuration of work (currently useless).          (I)
!         KNUMB     : number of elements of arrays for which computations (I)
!                     are performed (used in message passing version).
!         KSTGLO    : global offset (used in message passing version).    (I)
!         PGMV      : "t-dt" and "t" upper air GMV variables.             (IO)
!         PGMVS     : "t-dt" and "t" surface GMV variables.               (IO)
!         PGM       : mapping factor.                                     (I)

!        ASSOCIATED WITH OUTPUT IN CPG2LAG:
!         PUT1      : t+dt U-wind.                                        (IO)
!         PVT1      : t+dt V-wind.                                        (IO)
!         PSPT1     : t+dt equivalent height.                             (IO)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Is called by SCAN2MAD.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        J.N. Thepaut  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-04-01
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!      Modified 96-04-04 by L.Isaksen (Adapted for Message Passing)
!      Modified 98-08-05 by K. YESSAD: cleanings according to the CPG2LAG ones.
!      Modified 98-12-29 by C.Temperton (Adjoint of semi-Lagrangian)
!      Modified 99-03-15 by C.Temperton (Bugfixes for LMESSP=.T.)
!      Modified 99-06-23 by C.Temperton (L2TLFF option added)
!      Modified 99-11-19 by C.Temperton (bugfix, NSLB2 -> KSLB2)
!      Modified 00-03-06 by C.Temperton: Repairs following optimization
!                                        of 3-D semi-Lagrangian adjoint.
!      Modified 00-07-06 by G.Mozdzynski:take out ladinead for reproducibility
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * ASSOCIATED WITH INPUT or INPUT-OUTPUT IN CPG2LAG:
CHARACTER*1,INTENT(IN) ::  CDCONF
INTEGER_M,INTENT(IN) ::  KNUMB
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSLB2
REAL_B,INTENT(INOUT)   :: PGMV(NPROMA,1,NDIMGMV)
REAL_B,INTENT(INOUT)   :: PGMVS(NPROMA,NDIMGMVS)
REAL_B,INTENT(IN) ::  PGM  (NPROMA)

! * ASSOCIATED WITH OUTPUT IN CPG2LAG:
REAL_B,INTENT(INOUT) ::  PUT1(NPROMA)
REAL_B,INTENT(INOUT) ::  PVT1(NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT1(NPROMA)

!------------------------------------------------------------------

! * LOCAL:
INTEGER_M :: IST, IEND, JROF
LOGICAL ::  LLLSTEP
REAL_B :: ZDUMARR(1,1,1)

!------------------------------------------------------------------

!*       1.    PRELIMINARY COMPUTATIONS.
!              -------------------------

IST   = 1
IEND  = KNUMB
IF(NSTEP < NSTOP2-1) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF



!*       2.   LAGGED PART OF GRIDPOINT COMPUTATIONS
!             -------------------------------------
 !*       2.4  DIVIDE BY MAP FACTOR

DO JROF=IST,IEND
  PUT1(JROF)=PUT1(JROF)/PGM(JROF)
  PVT1(JROF)=PVT1(JROF)/PGM(JROF)
ENDDO

IF(LTWOTL) THEN
  IF(LLLSTEP) THEN
    PGMV(:,:,YT0%NDIM+1:) = _ZERO_
    PGMVS(:,YT0%NDIMS+1:) = _ZERO_
  ENDIF
  DO JROF=IST,IEND
    PGMV(JROF,1,YT0%MU)=PGMV(JROF,1,YT0%MU)+PGMV(JROF,1,YT9%MU)
    PGMV(JROF,1,YT9%MU)=_ZERO_
    PGMV(JROF,1,YT0%MV)=PGMV(JROF,1,YT0%MV)+PGMV(JROF,1,YT9%MV)
    PGMV(JROF,1,YT9%MV)=_ZERO_
  ENDDO
ELSE
  CALL GPTF1AD(IST,IEND,LLLSTEP,&
   &PGMV,PGMVS,ZDUMARR,&
   &'GPTF1AD')
ENDIF


RETURN
END SUBROUTINE CPG2LGAD


