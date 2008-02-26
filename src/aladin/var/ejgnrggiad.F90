SUBROUTINE EJGNRGGIAD (LDTOUQ,KPROF,PVARGP,&
 & PVORT0,PDIVT0,PTT0,PQT0,PSPT0)

!**** *EJGNRGGIAD* - adj. of normalization of increments by the gridpoint stdev - Inverse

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
!        PVORT0    : vorticity time t                          (input/output)
!        PDIVT0    : divergence time t                         (input/output)
!        PTT0      : temperature time t                        (input/output)
!        PQT0      : specifc humidity time t                   (input/output)
!        PSPT0     : surface pressure variable time t          (input/output)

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
!        A.Bogatchev : 25-Oct-2007 removing of severe breaks of coding rools
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMGRB   , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ,  NGRBLNSP
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMJG    , ONLY : FCEMN3D, FCEMN2D, &
                    & SPJB_VARS_INFO, N_SPJB_VARS

USE YOM_YGFL , ONLY :       YQ

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDTOUQ 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVARGP(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVORT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0(NPROMA) 
!     DUMMY LOGICAL
LOGICAL            ::L_Q
!     REAL DUMMY ARRAYS
INTEGER(KIND=JPIM) :: JL, JLEV, JROF, IST, IEND
INTEGER(KIND=JPIM) :: IPTJBVO, IPTJBD, &
                    & IPTJBTU, IPTJBQ, IPTJBPSU, &
                    & JFIELD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EJGNRGGIAD',0,ZHOOK_HANDLE)
IST=1
IEND=KPROF

!     0. Where are the fields I want in FCEMN arrays ?
!     ------------------------------------------------------
L_Q=.FALSE.
  DO JFIELD=1,N_SPJB_VARS
    IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
      IPTJBVO = SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBD) THEN
      IPTJBD  = SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IPTJBTU = SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
      IPTJBQ  = SPJB_VARS_INFO(JFIELD)%IPTJB
      L_Q=.TRUE.
    ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
      IPTJBPSU= SPJB_VARS_INFO(JFIELD)%IPTJB
    ELSE
      WRITE (NULOUT,*) 'DON''T KNOW WHAT TO DO WITH GRIB CODE ', &
                      & SPJB_VARS_INFO(JFIELD)%IGRIBCODE
     CALL ABOR1('UNEXPECTED  GRIBCODE')
    ENDIF
  ENDDO



!*     1. Project input perturbations
!      ------------------------------

DO JROF=IST,IEND
  PSPT0(JROF)=PSPT0(JROF)*(FCEMN2D(IPTJBPSU)*(1.0_JPRB-PVARGP(JROF)))
ENDDO

DO JLEV=1,NFLEVG
  DO JL=IST,IEND
    PVORT0(JL,JLEV)=PVORT0(JL,JLEV)*(FCEMN3D(JLEV,IPTJBVO)*(1.0_JPRB-PVARGP(JL)))
    PDIVT0(JL,JLEV)=PDIVT0(JL,JLEV)*(FCEMN3D (JLEV,IPTJBD)*(1.0_JPRB-PVARGP(JL)))
    PTT0(JL,JLEV)=PTT0(JL,JLEV)*(FCEMN3D(JLEV,IPTJBTU)*(1.0_JPRB-PVARGP(JL)))
    IF (LDTOUQ .AND.L_Q) THEN
      PQT0(JL,JLEV)=PQT0(JL,JLEV)*(FCEMN3D(JLEV,IPTJBQ)*(1.0_JPRB-PVARGP(JL)))
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EJGNRGGIAD',1,ZHOOK_HANDLE)
END SUBROUTINE EJGNRGGIAD
