SUBROUTINE EJGNRGGIAD (LDTOUQ,KPROF,PVARGP,&
 &PVORT0,PDIVT0,PTT0,PQT0,PSPT0,&
 &PVORPP,PDIVPP,PTPP,PQPP,PSPPP)

!**** *EJGNRGGIAD* - normalization of increments by the gridpoint stdev -
!      Adjoint of the Inverse

!     PURPOSE.
!     --------
!      To normalize the analysis increments in gridpoint space throughout
!     the C+I+E zones. The aim of this exercice is to get rid of 
!     biperiodic structures that can affect the opposite side of the
!     limited area after FFT.

!**   INTERFACE.
!     ----------
!        *CALL* *EJGNRGGIAD(...)

!        EXPLICIT ARGUMENTS :
!        --------------------
!        LDTOUQ    : switch to touch specific humidity         (input)
!        KPROF     : last  point of computations               (input)
!        PVARGP    : weights for the projection                (input)
!        PVORT0    : vorticity time t                          (output)
!        PDIVT0    : divergence time t                         (output)
!        PTT0      : temperature time t                        (output)
!        PQT0      : specifc humidity time t                   (output)
!        PSPT0     : surface pressure variable time t          (output)

!        PVORPP    : vorticity postprocessed                   (input)
!        PDIVPP    : divergence postprocessed                  (input)
!        PTPP      : temperature postprocessed                 (input)
!        PQPP      : specific humidity postprocessed           (input)
!        PSPPP     : surface pressure variable postprocessed   (input)

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!      We project the analysis increments in gridpoint space throughout
!     the C+I+E zones, with a weight obtained as the product of two ingredients
!     1/ the background mean spectral stdev
!     2/ the gridpoint projector close to 1 in the interior and
!        smoothly decreasing to 0 through the coupling and extension areas.
!        (beware, it is 1-gvargp !!)

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!          NONE

!     AUTHOR.
!     -------
!        Claude Fischer  *Meteo-France/GMAP*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2000-01-14
!        C. Fischer:01-03-14 remove lmessp
!       A.Bogatchev: 03-10-06 remove LNOQ
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMJG    , ONLY : FCEMN
USE YOM_YGFL , ONLY : YGFL      ,YQ



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN) :: KPROF

!     DUMMY LOGICAL
LOGICAL LDTOUQ

!     REAL DUMMY ARRAYS
REAL_B, INTENT(IN) :: PVARGP(NPROMA)
REAL_B, INTENT(OUT) :: PVORT0(NPROMA,NFLEVG), PDIVT0(NPROMA,NFLEVG)
REAL_B, INTENT(OUT) :: PTT0(NPROMA,NFLEVG)
REAL_B, INTENT(OUT) :: PQT0(NPROMA,NFLEVG)
REAL_B, INTENT(OUT) :: PSPT0(NPROMA)
REAL_B, INTENT(IN) :: PVORPP(NPROMA,NFLEVG), PDIVPP(NPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PTPP(NPROMA,NFLEVG), PQPP(NPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PSPPP(NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL, JLEV, JROF, IST, IEND

!     ------------------------------------------------------------------

IST=1
IEND=KPROF

!*     1. Project input perturbations
!      ------------------------------

DO  JROF=IST,IEND
  PSPT0(JROF)=PSPPP(JROF)*(FCEMN%PSU*(_ONE_-PVARGP(JROF)))
ENDDO

DO JLEV=1,NFLEVG
  DO JL=IST,IEND
    PVORT0(JL,JLEV)=PVORPP(JL,JLEV)*(FCEMN%VO(JLEV)*(_ONE_-PVARGP(JL)))
    PDIVT0(JL,JLEV)=PDIVPP(JL,JLEV)*(FCEMN%D (JLEV)*(_ONE_-PVARGP(JL)))
    PTT0(JL,JLEV)=PTPP(JL,JLEV)*(FCEMN%TU(JLEV)*(_ONE_-PVARGP(JL)))
    IF (LDTOUQ .AND.YQ%LSP) THEN
      PQT0(JL,JLEV)=PQPP(JL,JLEV)*(FCEMN%Q (JLEV)*(_ONE_-PVARGP(JL)))
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EJGNRGGIAD
