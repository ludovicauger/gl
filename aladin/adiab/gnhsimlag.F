      SUBROUTINE GNHSIMLAG(KLAT1,KLAT2,KSTART,KPROF,KSTGLO,PB2,PSVD1,
     &                                                         PGPT1)
      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMCT0   , ONLY : LMLTSK   ,LMESSP   ,LNHDYN   ,LRUBC
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NBFPSL2  ,NLATPBF  ,
     &            NLOCKSL2 ,NSLB2    ,NFLDSLB2 ,NSLB2EV  ,NCIST    ,
     &            NCIEND
      USE PTRSLB2  , ONLY : MSLB2PD1 ,MSLB2SP1

#ifdef DOC
!**** *GNHSIMLAG* - Prepare the "Y" non linear term of D3 in elastic dyn.

!     Purpose.
!     --------
!           The non-linear part of the total divergence D3 is
!           calculated and ready in the "Y" table for the next
!           iteration of the S.-I. solver.

!**   Interface.
!     ----------
!        *CALL* *GNHSIMLAG(...)*

!        Explicit arguments :
!        --------------------
!        Input :

!        KLAT1     : first row of the packet
!        KLAT2     : last  row of the packet
!        KSTART    : start of work in message passing version
!        KPROF     : end   of work in message passing version
!        KSTGLO    : global offset in message passing version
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
!       Issara Samir             *CNRM/GMAP - stage *

!     Modifications.
!     --------------
!      Original : 96-04-25
!               : 97-05-29 by Radmila Bubnova: phasing AL06
!               : 97-11-08 by Radmila Bubnova: phasing AL09
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)



      REAL PB2   (NPROMA,NFLDSLB2,NSLB2)
      REAL PSVD1 (NPROMA,NFLEVG) , PGPT1 (NPROMA)

!*     Pointer blocks.
!      ---------------


      INTERFACE
#include "mfindbuf.h"
#include "mdonebuf.h"
      END INTERFACE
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
      IB2 = MFINDBUF(IPCT,NBFPSL2,NSLB2)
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
          IDONE = MDONEBUF(IPCTR,NBFPSL2,NSLB2,
     &     NLOCKSL2,NSLB2EV,LMLTSK)
        ENDDO
      ENDIF
      RETURN
      END SUBROUTINE GNHSIMLAG
