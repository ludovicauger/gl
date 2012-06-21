SUBROUTINE GNHSIMLAGTL(KLAT1,KLAT2,KSTART,KPROF,KSTGLO,KSLB2,PB2,PSVD1,PGPT1)
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LMLTSK   ,LMESSP   ,LNHDYN   ,LRUBC
USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NBFPSL2  ,NLATPBF  ,&
            &NLOCKSL2 ,NSLB2    ,NFLDSLB2 ,NSLB2EV  ,NCIST    ,&
            &NCIEND
USE PTRSLB2  , ONLY : MSLB2PD1 ,MSLB2SP1

#ifdef DOC
!**** *GNHSIMLAGTL* - Prepare the "Y" non linear term of D3 in elastic dyn. (TL)

!     Purpose.
!     --------
!           The non-linear part of the total divergence D3 is
!           calculated and ready in the "Y" table for the next
!           iteration of the S.-I. solver.

!     This tangent linear version performs the very same computations
!     but uses a differently sized and scanned PB2 buffer than GNHSIMLAG.
!     This is the reason for its existence - cf

!**   Interface.
!     ----------
!        *CALL* *GNHSIMLAGTL(...)*

!        Explicit arguments :
!        --------------------
!        Input :

!        KLAT1     : first row of the packet
!        KLAT2     : last  row of the packet
!        KSTART    : start of work in message passing version
!        KPROF     : end   of work in message passing version
!        KSTGLO    : global offset in message passing version
!        KSLB2     : number of packets
!        PB2       : Y-term combination in slb2 buffer

!        Output:

!        PSVD1     : Y-term combination in GT1 array

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ALADIN documentation on non hydrostatic

!     Author.
!     -------
!       Claude Fischer             *CNRM/GMAP*

!     Modifications.
!     --------------
!      Original : 00-07-12
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MDONEBUF
INTEGER_M, EXTERNAL :: MFINDBUF



!     DUMMY INTEGER SCALARS
INTEGER_M :: KLAT1
INTEGER_M :: KLAT2
INTEGER_M :: KPROF
INTEGER_M :: KSTART
INTEGER_M :: KSTGLO
INTEGER_M :: KSLB2





REAL_B :: PB2   (NPROMA,NFLDSLB2,KSLB2)
REAL_B :: PSVD1 (NPROMA,NFLEVG) , PGPT1 (NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IB2, IDONE, IEND, ILEV, IPCT, IPCTR, IST, JGL, JLEV, JROF


!*     Pointer blocks.
!      ---------------


!* local arrays:

!     ------------------------------------------------------------------

!*       1.    Depth of work.
!              --------------
IPCT=NLATPBF(KLAT1)
IF (LMESSP) THEN
  IST = KSTART
  IEND= KPROF
ELSE
  IST = NDIST (KLAT1)
  IEND= NDIEND(KLAT2)
ENDIF
if (lrubc.and..not.lmessp) then
  ist =ncist (klat1)
  iend=nciend(klat2)
endif
!     ------------------------------------------------------------------
!*       2.    Compute PSVD1 from PB2 buffer
!             ------------------------------
IF (LMESSP) THEN
  IB2 = (KSTGLO-1)/NPROMA+1
ELSE
  IB2 = MFINDBUF(IPCT,NBFPSL2,NSLB2)
ENDIF
IF (LNHDYN) THEN
  DO JLEV = 1, NFLEVG
    ILEV = JLEV-1
    DO JROF = IST, IEND
      PSVD1(JROF,JLEV) = PB2(JROF,MSLB2PD1+ILEV,IB2)
    ENDDO
  ENDDO
ELSEIF (LRUBC) THEN
  DO JROF = IST, IEND
    PGPT1(JROF) = PB2(JROF,MSLB2SP1,IB2)
  ENDDO
ENDIF
!*       2.1  SIGNAL BUFFER HAS BEEN USED
IF (.NOT.LMESSP) THEN
  DO JGL=KLAT1,KLAT2
    IPCTR = NLATPBF(JGL)
    IDONE = MDONEBUF(IPCTR,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,LMLTSK)
  ENDDO
ENDIF
RETURN
END SUBROUTINE GNHSIMLAGTL
