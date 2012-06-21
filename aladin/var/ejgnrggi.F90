SUBROUTINE EJGNRGGI (LDTOUQ,KPROF,PVARGP,&
 & PVORT0,PDIVT0,PTT0,PQT0,PSPT0,&
 & PVORPP,PDIVPP,PTPP,PQPP,PSPPP)  

!**** *EJGNRGGI* - normalization of increments by the gridpoint stdev - Inverse

!     PURPOSE.
!     --------
!      To normalize the analysis increments in gridpoint space throughout
!     the C+I+E zones. The aim of this exercice is to get rid of 
!     biperiodic structures that can affect the opposite side of the
!     limited area after FFT.

!**   INTERFACE.
!     ----------
!        *CALL* *EJGNRGGI(...)

!        EXPLICIT ARGUMENTS :
!        --------------------
!        LDTOUQ    : switch to touch specific humidity         (input)
!        KPROF     : last  point of computations               (input)
!        PVARGP    : weights for the projection                (input)
!        PVORT0    : vorticity time t                          (input)
!        PDIVT0    : divergence time t                         (input)
!        PTT0      : temperature time t                        (input)
!        PQT0      : specifc humidity time t                   (input)
!        PSPT0     : surface pressure variable time t          (input)

!        PVORPP    : vorticity postprocessed                   (output)
!        PDIVPP    : divergence postprocessed                  (output)
!        PTPP      : temperature postprocessed                 (output)
!        PQPP      : specific humidity postprocessed           (output)
!        PSPPP     : surface pressure variable postprocessed   (output)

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
!        ORIGINAL : 2000-01-12
!        C. Fischer:01-03-14 remove lmessp
!       A.Bogatchev: 03-10-06 remove LNOQ
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMJG    , ONLY : FCEMN
USE YOM_YGFL , ONLY :       YQ

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDTOUQ 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVARGP(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVORPP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIVPP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTPP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQPP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPPP(NPROMA) 
!     DUMMY LOGICAL
!     REAL DUMMY ARRAYS
INTEGER(KIND=JPIM) :: JL, JLEV, JROF, IST, IEND
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EJGNRGGI',0,ZHOOK_HANDLE)
IST=1
IEND=KPROF

!*     1. Project input perturbations
!      ------------------------------

DO  JROF=IST,IEND
  PSPPP(JROF)=PSPT0(JROF)*(FCEMN%PSU*(1.0_JPRB-PVARGP(JROF)))
ENDDO

DO JLEV=1,NFLEVG
  DO JL=IST,IEND
    PVORPP(JL,JLEV)=PVORT0(JL,JLEV)*(FCEMN%VO(JLEV)*(1.0_JPRB-PVARGP(JL)))
    PDIVPP(JL,JLEV)=PDIVT0(JL,JLEV)*(FCEMN%D (JLEV)*(1.0_JPRB-PVARGP(JL)))
    PTPP(JL,JLEV)=PTT0(JL,JLEV)*(FCEMN%TU(JLEV)*(1.0_JPRB-PVARGP(JL)))
    IF (LDTOUQ .AND.YQ%LSP) THEN
      PQPP(JL,JLEV)=PQT0(JL,JLEV)*(FCEMN%Q (JLEV)*(1.0_JPRB-PVARGP(JL)))
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EJGNRGGI',1,ZHOOK_HANDLE)
END SUBROUTINE EJGNRGGI
