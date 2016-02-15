SUBROUTINE PPCCAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KPPM,KLEVB,&
 & PCCF,&
 & PCCPP,&
 & PCCF5)  

!**** *PPCCAD * - POST-PROCESS CLOUD COVER (AD)

!     PURPOSE.
!     --------
!        PERFORMS THE VERTICAL INTERPOLATION OF CLOUD COVER TO A GIVEN
!     LEVEL.

!**   INTERFACE.
!     ----------
!        *CALL* *PPCCAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                       PCCF,
!                       PCCPP,
!                       PCCF5)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        KPPM     - Number of interpolation methods in post-processing (INPUT-C)

!        KLEVB(KPROMA,KLEVP,KPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PCCF(KPROMA,0:KFLEV)      - CLOUD COVER ON FULL INPUT LEVELS  (INPUT)

!        PCCPP(KPROMA,KLEVP)       - POST-PROCESSED CLOUD COVER        (OUTPUT)
!        PCCF5(KPROMA,0:KFLEV)      - CLOUD COVER ON FULL INPUT LEVELS.(INPUT-T)

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST AND YOMSTA.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  PPINTP - LINEAR INTERPOLATION
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. VASILJEVIC  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 93-01-12
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Geer        29-Dec-2015 Pre-OOPS: 0:NFLEVG deprecated; better intents
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPPM
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVB(KPROMA,KLEVP,KPPM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCCPP(KPROMA,KLEVP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCCF5(KPROMA,KFLEV) 
INTEGER(KIND=JPIM) :: IPNT, JL, JLEVP
REAL(KIND=JPRB) :: ZCCF(KPROMA,0:KFLEV) 
REAL(KIND=JPRB) :: ZCCF5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    POST-PROCESS CLOUD COVER
!              ------------------------

IF (LHOOK) CALL DR_HOOK('PPCCAD',0,ZHOOK_HANDLE)

ZCCF = 0.0_JPRB
ZCCF5(KSTART:KPROF,1:KFLEV) = PCCF5(KSTART:KPROF,1:KFLEV)

DO JL=KSTART,KPROF
  ZCCF5(JL,0)=ZCCF5(JL,1)
ENDDO

DO JLEVP=KLOLEV,KLEVP
  DO JL   =KSTART,KPROF
    IPNT =MIN(MAX(KLEVB(JL,JLEVP,1),0),KFLEV)
    ZCCF(JL,IPNT)   = ZCCF(JL,IPNT) + PCCPP(JL,JLEVP)
  ENDDO
ENDDO

!*       1.1   PREPARE FOR EXTRAPOLATION ABOVE TOP

DO JL=KSTART,KPROF
  ZCCF(JL,1)=ZCCF(JL,1)+ZCCF(JL,0)
ENDDO

PCCF(KSTART:KPROF,1:KFLEV) = PCCF(KSTART:KPROF,1:KFLEV) + ZCCF(KSTART:KPROF,1:KFLEV)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PPCCAD',1,ZHOOK_HANDLE)
END SUBROUTINE PPCCAD
