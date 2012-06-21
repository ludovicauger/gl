SUBROUTINE GNHSIMLAGAD(KLAT1,KLAT2,KSTART,KPROF,KSTGLO,KSLB2,PB2,PSVD1,PGPT1)
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LMLTSK   ,LMESSP   ,LNHDYN   ,LRUBC    ,LSLAG
USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NBFPSL2  ,NLATPBF  ,&
            &NLOCKSL2 ,NSLB2    ,NFLDSLB2 ,NSLB2EV ,NSLBCT
USE PTRSLB2  , ONLY : MSLB2PD1 ,MSLB2SP1

#ifdef DOC
!**** *GNHSIMLAGAD* - Prepare the "Y" non linear term of D3 in elastic
!                     dyn. for adjoint

!     Purpose.
!     --------
!           The non-linear part of the total divergence D3 is
!           calculated and ready in the "Y" table for the next
!           iteration of the S.-I. solver for adjoint.

!**   Interface.
!     ----------
!        *CALL* *GNHSIMLAGAD(...)*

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
!       Martin Charron             *CNRM/GMAP - visiteur *

!     Modifications.
!     --------------
!      Original : 98-11-25
!      C. Fischer 00-07-12 add kslb2 and make compliant to DM scanning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MGETBUF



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
INTEGER_M :: IB2, IEND, ILEV, IPCT, IST, IUSE, JLEV, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNEWB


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

!*       1.2   SEMI-LAGRANGIAN BUFFERS

IF (LMESSP) THEN
  IB2=(KSTGLO-1)/NPROMA+1
ELSE
  IUSE=NSLBCT(6,IPCT)
  IB2=MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,LMLTSK,LLNEWB)
  IF(LLNEWB) THEN
    PB2(:,:,IB2)=_ZERO_
  ENDIF
ENDIF
IF(LSLAG) THEN
  CALL ABOR1('GNHSIMLAGAD : ADJOINT semi-lag. not coded')
ENDIF
!     ------------------------------------------------------------------
!*       2.    Compute PSVD1 from PB2 buffer
!             ------------------------------
IF (LNHDYN) THEN
  DO JLEV =  NFLEVG,1,-1
    ILEV = JLEV-1
    DO JROF = IEND,IST,-1
      PB2(JROF,MSLB2PD1+ILEV,IB2)=PB2(JROF,MSLB2PD1+ILEV,IB2)+&
       &PSVD1(JROF,JLEV)
      PSVD1(JROF,JLEV)=_ZERO_
    ENDDO
  ENDDO
ELSEIF (LRUBC) THEN
  DO JROF = IEND,IST,-1
    PB2(JROF,MSLB2SP1,IB2)=PB2(JROF,MSLB2SP1,IB2)+PGPT1(JROF)
    PGPT1(JROF)=_ZERO_
  ENDDO
ENDIF

RETURN
END SUBROUTINE GNHSIMLAGAD
