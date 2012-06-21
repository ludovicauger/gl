SUBROUTINE SUMPLATF(KDGSA,KDGL,KPROCA,KMYSETA,&
                   &KULTPP,KPROCL,KPTRLS)

!**** *SUMPLATF * - Initialize fourier space distibution in N-S direction

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SUMPLATF *

!     Explicit arguments - input :
!     -------------------- 
!                          KDGSA      -first latitude 
!                                      (may be different from NDGSAG)
!                          KDGL       -last  latitude
!                          KPROCA     -number of processors in A direction
!                          KMYSETA    -process number in A direction

!     Explicit arguments - output:
!     -------------------- 

!                          KULTPP     -number of latitudes in process
!                                      (in Fourier space)
!                          KPROCL     -process responsible for latitude
!                                      (in Fourier space)
!                          KPTRLS     -pointer to first global latitude
!                                      of process (in Fourier space)

!        Implicit arguments :
!        --------------------


!     Method.
!     -------
!        See documentation

!     Externals.   SUMPLATB and SUEMPLATB.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M.Hamrud

!     Modifications.
!     --------------
!        Original : 02-02-02 From SUMPLAT
!        00-05-26 : C. Fischer - activate suemplatb for LAM is ok
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NDGSAG   ,NDGSUR
USE YOMGEM   , ONLY : NLOENG


IMPLICIT NONE


!     * DUMMY:
INTEGER_M,INTENT(IN)  :: KDGSA
INTEGER_M,INTENT(IN)  :: KDGL
INTEGER_M,INTENT(IN)  :: KPROCA
INTEGER_M,INTENT(IN)  :: KMYSETA
INTEGER_M,INTENT(OUT) :: KULTPP(:)
INTEGER_M,INTENT(OUT) :: KPROCL(NDGSAG:)
INTEGER_M,INTENT(OUT) :: KPTRLS(:)

!     * LOCAL:
END SUBROUTINE SUMPLATF
