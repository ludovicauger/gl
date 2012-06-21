SUBROUTINE CPG2LGAD(CDCONF,KNUMB,&
     &KSTGLO,KSLB2,PB2,&
     &PGM,&
     &PUT1,PVT1,PSPT1)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NDGUN    ,NDGUX    ,NPROMA
USE YOMCT0   , ONLY : LSLAG
USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,&
            &NSLWIDE  ,NSLB1    ,&
            &NSLB2    ,NFLDSLB1 ,NFLDSLB2
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2SP1 ,&
            &MSLB2URL ,MSLB2VRL ,MSLB2URL5,MSLB2VRL5,&
            &MSLB2USI ,MSLB2VSI ,MSLB2USI5,MSLB2VSI5,&
            &MSLB2U15 ,MSLB2V15
USE PTRSLB1  , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1U0  ,MSLB1V0  ,&
            &MSLB1SP0 ,MSLB1U9  ,MSLB1V9  ,MSLB1SP9 ,MSLB1UR05,&
            &MSLB1VR05,MSLB1U05 ,MSLB1V05 ,MSLB1SP05,MSLB1U95 ,&
            &MSLB1V95 ,MSLB1SP95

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
!        ASSOCIATED WITH INPUT IN CPG2LAG:
!         CDCONF    : configuration of work (currently useless).          (I)
!         KNUMB     : number of elements of arrays for which computations (I)
!                     are performed (used in message passing version).
!         KSTGLO    : global offset (used in message passing version).    (I)
!         PB2       : buffer for quantities at the arrival grid-point.    (O)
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


!     ASSOCIATED WITH INPUT IN CPG2LAG:
CHARACTER*1,INTENT(IN) ::  CDCONF
INTEGER_M,INTENT(IN) ::  KNUMB
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSLB2
REAL_B,INTENT(INOUT) ::  PB2  (NPROMA,NFLDSLB2)
REAL_B,INTENT(IN) ::  PGM  (NPROMA)

!     ASSOCIATED WITH OUTPUT IN CPG2LAG:
REAL_B,INTENT(INOUT) ::  PUT1(NPROMA)
REAL_B,INTENT(INOUT) ::  PVT1(NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT1(NPROMA)

!     LOCAL:

!     LOCAL INTEGER SCALARS
INTEGER_M :: IB2, IST,  IEND, JROF

!     LOCAL LOGICAL SCALARS

!*       1.    PRELIMINARY COMPUTATIONS.
!              -------------------------

IST   = 1
IEND  = KNUMB


!*       2.   LAGGED PART OF GRIDPOINT COMPUTATIONS
!             -------------------------------------

!*       2.4  DIVIDE BY MAP FACTOR

DO JROF=IST,IEND
  PUT1(JROF)=PUT1(JROF)/PGM(JROF)
  PVT1(JROF)=PVT1(JROF)/PGM(JROF)
ENDDO

!*       2.2  COMMON PART FOR LAGGED EUL AND SL CALCULATIONS.

DO JROF=IST,IEND
  PB2(JROF,MSLB2U1)=PB2(JROF,MSLB2U1)+PUT1(JROF)
  PB2(JROF,MSLB2V1)=PB2(JROF,MSLB2V1)+PVT1(JROF)
  PB2(JROF,MSLB2SP1)=PB2(JROF,MSLB2SP1)+PSPT1(JROF)
ENDDO

RETURN
END SUBROUTINE CPG2LGAD


