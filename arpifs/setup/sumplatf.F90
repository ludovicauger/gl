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
! === END OF INTERFACE BLOCK ===
INTEGER_M :: INDIC(KPROCA),ILAST(KPROCA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, ILAT, ISTART, IMEDIAP,IRESTM, JA, JGL, JGLSUR, JLTLOC
LOGICAL :: LLSPLIT

!      -----------------------------------------------------------------

!*       1.    CODE DEPENDING ON 'LELAM': COMPUTATION OF
!              KMEDIAP, KRESTM, INDIC, ILAST.
!              -----------------------------------------

LLSPLIT = .FALSE. !No splitting possible in Fourier space
IF (LELAM) THEN

  CALL SUEMPLATB(KDGSA,KDGL,KPROCA,NLOENG(KDGSA),LLSPLIT,&
   &IMEDIAP,IRESTM,INDIC,ILAST)

ELSE

  CALL SUMPLATB(KDGSA,KDGL,KPROCA,NLOENG(KDGSA),LLSPLIT,&
   &IMEDIAP,IRESTM,INDIC,ILAST)

ENDIF

!      -----------------------------------------------------------------

!*       2.    CODE NOT DEPENDING ON 'LELAM': 
!              ------------------------------



!     * Definitions related to distribution of latitudes along sets
!       ------------ in fourier-space -----------------------------
ISTART = 0
KULTPP(1) = ILAST(1)
DO JA=1,KPROCA
  IF(JA > 1) THEN
    IF(ILAST(JA) /= 0) THEN
      KULTPP(JA) = ILAST(JA)-ILAST(JA-1)
    ELSE
      KULTPP(JA) = 0
    ENDIF
  ENDIF
  DO JLTLOC=1,KULTPP(JA)
    ILAT = ISTART + JLTLOC
    KPROCL(ILAT) = JA
  ENDDO
  ISTART = ISTART + KULTPP(JA)
ENDDO

!     * Extend definition of nprocl to handle extrapolar latitudes

IF(NDGSUR >= 1)THEN
!DIR$ IVDEP
!OCL NOVREC
  DO JGLSUR=1,NDGSUR
    KPROCL(1-JGLSUR)=KPROCL(JGLSUR)
    KPROCL(KDGL+JGLSUR)=KPROCL(KDGL+1-JGLSUR)
  ENDDO
ENDIF

!     * Computes KPTRLS.

IA = KPROCL(1)
KPTRLS(IA) = 1
DO JA=IA+1,KPROCA
  KPTRLS(JA) = KPTRLS(JA-1) + KULTPP(JA-1)
ENDDO

RETURN
END SUBROUTINE SUMPLATF

