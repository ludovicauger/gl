SUBROUTINE PPINITZ(KPROMA,KSTART,KPROF,KFLEV,KPPM,PRGEOPH,PRGEOPF,PRXP,PRXPD)

!**** *PPINITZ* - SET UP HELP-ARRAYS FOR VERTICAL (Z) INTERPOLATION

!     PURPOSE.
!     --------

!        SETS UP HELP-ARRAYS FOR Z LEVEL VERTICAL INTERPOLATION.
!     MUST BE CALLED BEFORE ANY INTEERPOLATION ROUTINES.

!**   INTERFACE.
!     ----------

!        *CALL* *PPINITZ(KPROMA,KSTART,KPROF,KFLEV,
!                        PRGEOPH,PRGEOPF,
!                        PRXP,PRXPD)

!        EXPLICIT ARGUMENTS :
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSIONS
!        KSTART                    - START OF WORK
!        KPROF                     - DEPTH OF WORK
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS
!        KPPM     - Number of interpolation methods in post-processing (INPUT)

!        PRGEOPH(KPROMA,0:KFLEV)   - INPUT HALF LEVEL PRESSURES
!        PRGEOPF(KPROMA,KFLEV)     - INPUT FULL LEVEL PRESSURES

!        PRXP(KPROMA,0:KFLEV,KPPM )- HALF,FULL AND LN HALF,FULL LEVEL
!                                    GEOPOTENTIALAS
!        PRXPD(KPROMA,0:KFLEV,KPPM)- 1./D(Z) AND 1./D(LN(Z))

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     EXTERNALS.   NONE.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. VASILJEVIC *ECMWF*

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPPM
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRGEOPH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRGEOPF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRXP(KPROMA,0:KFLEV,KPPM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRXPD(KPROMA,0:KFLEV,KPPM) 
INTEGER(KIND=JPIM) :: JFLEV, JL, JSLCT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    COMPUTE HELP VARIABLES RELATED TO INPUT GRID.
!              ---------------------------------------------

!*       1.1   GEOP./LN GEOP.  AT HALF AND FULL LEVELS

IF (LHOOK) CALL DR_HOOK('PPINITZ',0,ZHOOK_HANDLE)
DO JFLEV=1,KFLEV
  DO JL=KSTART,KPROF
    PRXP(JL,JFLEV,1)=PRGEOPH(JL,JFLEV)
    PRXP(JL,JFLEV,2)=PRGEOPF(JL,JFLEV)
!     PRXP(JL,JFLEV,3)=LOG(PRGEOPH(JL,JFLEV))
!     PRXP(JL,JFLEV,4)=LOG(PRGEOPF(JL,JFLEV))
    PRXP(JL,JFLEV,3)=     PRGEOPH(JL,JFLEV)
    PRXP(JL,JFLEV,4)=     PRGEOPF(JL,JFLEV)
  ENDDO
ENDDO

DO JL=KSTART,KPROF
  PRXP(JL,0,1)=PRGEOPH(JL,0)
  PRXP(JL,0,2)=1000000._JPRB
!     PRXP(JL,0,3)=LOG(1000000.)
!     PRXP(JL,0,4)=LOG(1000000.)
  PRXP(JL,0,3)=PRGEOPH(JL,0)
  PRXP(JL,0,4)=1000000._JPRB
ENDDO

!*       1.2   1/D(Z) AND 1/D(LN(Z))

DO JSLCT=1,KPPM
  DO JFLEV=0,KFLEV-1
    DO JL=KSTART,KPROF
      PRXPD(JL,JFLEV,JSLCT)=1.0_JPRB/&
       & (PRXP(JL,JFLEV,JSLCT)-PRXP(JL,JFLEV+1,JSLCT))  
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PPINITZ',1,ZHOOK_HANDLE)
END SUBROUTINE PPINITZ

