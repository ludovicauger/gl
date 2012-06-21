SUBROUTINE EXTX(KGL1,KGL2,KSLB1,KFLDSLB1,KBFPSL1,PSLB1)

!**** *EXTX* - Extend fields in x-direction on the C+I boundary

!     Purpose.
!     --------
!          Fill in 2 columns out of C+I zone for subsequent interpolations
!**   Interface.
!     ----------

!        Explicit arguments :  KGL1   : starting latitude
!        --------------------  KGL2   : end latitude
!                              KSLB1  : number of buffers for
!                                       semi-lagrangian buffer 1.
!                              KFLDSLB1 : number of fields in
!                                         semi-lagrangian buffer 1.
!                              KBFPSL1 : Pointer contained in each buffer.

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------
!             see documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        M. JANOUSEK  CNRM/GMAP/EXT

!        Original : March 1994
!        Modified : 95-06-07  F90-LD
!     ------------------------------------------------------------------

!     Modifications.
!     --------------
!        14.01. 1995: by Radmila: EXTX called now from SCAN2MSM (avoiding
!                     LELAM key in CPG).
!        12.06. 1998: by Radi AJJAJI : EXTX can be used by CANARI, 3D-VAR
!                                      and Adjoint.


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA   ,NDLUNG   ,NDLUXG   ,NDGL
USE YOMSC2   , ONLY : NSTABUF  ,NLATPBF


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MFINDBUF



!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLDSLB1
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KSLB1


!     DUMMY INTEGER ARRAYS
INTEGER_M :: KBFPSL1(2,NDGL)


!     DUMMY REAL ARRAYS
REAL_B :: PSLB1(NPROMA,KFLDSLB1,KSLB1)


!     LOCAL INTEGER SCALARS
INTEGER_M :: IB1, IPCT, ISTA, JGL


!     ------------------------------------------------------------------

!     0. Interface.
!     ---------------------


IPCT=NLATPBF(KGL1)

IB1=MFINDBUF(IPCT,KBFPSL1,KSLB1)

!     ------------------------------------------------------------------

!     1. Realizes transfer.
!     ---------------------

DO JGL=KGL1,KGL2
  ISTA=NSTABUF(JGL)
  PSLB1(ISTA+NDLUNG-1,:,IB1)=PSLB1(ISTA+NDLUNG,:,IB1)
  PSLB1(ISTA+NDLUXG+1,:,IB1)=PSLB1(ISTA+NDLUXG,:,IB1)
  PSLB1(ISTA+NDLUXG+2,:,IB1)=PSLB1(ISTA+NDLUXG,:,IB1)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EXTX
