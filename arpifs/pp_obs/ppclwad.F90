SUBROUTINE PPCLWAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,&
 & PRPRES,LDBELO,LDBELS,LDBLOW,LDBLES,&
 & PRXP,PRXPD,PCLWF,&
 & PCLWPP,&
 & PRXP5,PRXPD5,PCLWF5)  

!**** *PPCLWAD * - POST-PROCESS CLOUD LIQUID WATER (AD)

!     PURPOSE.
!     --------
!        PERFORMS THE VERTICAL INTERPOLATION OF CLOUD LIQUID WATER
!     TO A GIVEN LEVEL.

!**   INTERFACE.
!     ----------
!        *CALL* *PPCLWAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                        PRPRES,LDBELO,LDBELS,LDBLOW,LDBLES,
!                        PRXP,PRXPD,PCLWF,
!                        PCLWPP,
!                        PRXP5,PRXPD5,PCLWF5)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PRPRES(KPROMA,KFLEV)       - POST-PROCESS   LEVEL PRESSURES.   (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (INPUT-C)
!        LDBELS(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (INPUT-C)
!        LDBLOW                    - .TRUE. IF LDBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        LDBLES                    - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PCLWF(KPROMA,0:KFLEV)     - CLOUD LW ON FULL INPUT LEVELS     (INPUT)

!        PCLWPP(KPROMA,KLEVP)      - POST-PROCESSED CLOUD LW           (OUTPUT)
!        PRXP5(KPROMA,0:KFLEV,NPPM)- HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT-T)
!        PRXPD5(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))          (INPUT-T)
!        PCLWF5(KPROMA,0:KFLEV)     - CLOUD LW ON FULL INPUT LEVELS.   (INPUT-T)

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPPM
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVB(KPROMA,KLEVP,NPPM) 
REAL(KIND=JPRB)                  :: PRPRES(KPROMA,KLEVP) ! Argument NOT used
LOGICAL                          :: LDBELO(KPROMA,KLEVP) ! Argument NOT used
LOGICAL                          :: LDBELS(KPROMA,KLEVP) ! Argument NOT used
LOGICAL                          :: LDBLOW(KLEVP) ! Argument NOT used
LOGICAL                          :: LDBLES(KLEVP) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRXP(KPROMA,0:KFLEV,NPPM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRXPD(KPROMA,0:KFLEV,NPPM) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLWF(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLWPP(KPROMA,KLEVP) 
REAL(KIND=JPRB)                  :: PRXP5(KPROMA,0:KFLEV,NPPM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRXPD5(KPROMA,0:KFLEV,NPPM) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCLWF5(KPROMA,0:KFLEV) ! Argument NOT used
INTEGER(KIND=JPIM) :: IPNT, JL, JLEVP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    POST-PROCESS CLOUD LIQUID WATER (CLW)
!              -------------------------------------

!*       1.3   INTERPOLATE BETWEEN LOWEST LEVEL AND SURFACE.

!     DO 133 JLEVP=KLOLEV,KLEVP
!     IF (LDBLOW(JLEVP)) THEN
!        DO 132 JL=KSTART,KPROF
!        IF(LDBELO(JL,JLEVP).AND..NOT.LDBELS(JL,JLEVP) ) THEN
!           PCLWF(JL,KFLEV) = PCLWF(JL,KFLEV) + PCLWPP(JL,JLEVP)
!        ENDIF
!132     CONTINUE
!     ENDIF
!133  CONTINUE

!*       1.2   INTERPOLATE CLOUD LIQUID WATER

!     ISLCT=2
!     CALL PPINTPAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
!    1              KLEVB,ISLCT,
!    2              LDBELO,LDBLOW,PRPRES,PRXP,PRXPD,
!    3              PCLWF,PCLWPP,
!    4              PRXP5,PRXPD5,PCLWF5)
IF (LHOOK) CALL DR_HOOK('PPCLWAD',0,ZHOOK_HANDLE)
DO JLEVP=KLOLEV,KLEVP
  DO JL   =KSTART,KPROF
    IPNT =MIN(MAX(KLEVB(JL,JLEVP,1),0),KFLEV)
    PCLWF(JL,IPNT)   = PCLWF(JL,IPNT) +  PCLWPP(JL,JLEVP)
  ENDDO
ENDDO

!*       1.1   PREPARE FOR EXTRAPOLATION ABOVE TOP

DO JL=KSTART,KPROF
  PCLWF(JL,1)=PCLWF(JL,1)+PCLWF(JL,0)
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PPCLWAD',1,ZHOOK_HANDLE)
END SUBROUTINE PPCLWAD

