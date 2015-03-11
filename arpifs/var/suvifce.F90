SUBROUTINE SUVIFCE(PVALIN,PRSIN,KDIM1,KLONS,KLEVSIN,PVALOUT,PRSOUT,KLEVSOUT)

!**** *SUVIFCE*  - ROUTINE FOR VERTICAL INTERPOLATION OF FORECAST
!****              ERRORS FROM THE STANDARD ERROR LEVELS.

!     PURPOSE.
!     --------

!        TO PRODUCE FIELDS OF FORECAST ERRORS ON THE MODEL GRID.

!**   INTERFACE.
!     ----------

!        *CALL* *SUVIFCE(...)*

!        INPUT:
!           *PVALIN*   - FORECAST ERRORS ON ERROR LEVELS
!           *PRSIN*    - PRESSURE ON ERROR LEVELS
!           *KDIM1*    - FIRST DIMENSION OF ARRAYS
!           *KLONS*    - NUMBER OF POINTS IN THE HORIZONTAL
!           *KLEVSIN*  - NUMBER OF ERROR LEVELS
!           *PRSOUT*   - PRESSURE OF OUTPUT LEVELS
!           *KLEVSOUT* - NUMBER OF OUTPUT LEVELS

!        OUTPUT:
!           *PVALOUT*  - FORECAST ERROR ON OUTPUT LEVELS

!     METHOD.
!     -------

!        LINEAR INTERPOLATION.

!     EXTERNALS.
!     ----------

!        *PPINIT*   - SET UP HELP ARRAYS FOR VERTICAL INTERPOLATION
!        *PPFLEV*   - LOCATES OUTPUT LEVELS WRT INPUT LEVELS
!        *PPINTP*   - LINEAR INTERPOLATION

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      W. HECKLEY    *ECMWF*         19:12:89

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      E.Holm        30-May-2013 Interpolate variances
!      V.Guidard     03-Mar-2015 BF variance interpolation
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVSIN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVSOUT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVALIN(KDIM1,0:KLEVSIN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSIN(KDIM1,KLEVSIN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLONS 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVALOUT(KDIM1,KLEVSOUT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSOUT(KDIM1,KLEVSOUT) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZPXP(KDIM1,0:KLEVSIN,YRDIMF%NPPM), ZPXPD(KDIM1,0:KLEVSIN,YRDIMF%NPPM)
REAL(KIND=JPRB) :: ZPRSHI(KDIM1,0:KLEVSIN), ZPVALIN2(KDIM1,0:KLEVSIN)

INTEGER(KIND=JPIM) :: ILEVB(KDIM1,KLEVSOUT,YRDIMF%NPPM)

LOGICAL :: LLBELO(KDIM1,KLEVSOUT),   LLBLOW(KLEVSOUT)
LOGICAL :: LLBELS(KDIM1,KLEVSOUT),   LLBLES(KLEVSOUT)

INTEGER(KIND=JPIM) :: ISLCT, JLEV, JLON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ppflev.intfb.h"
#include "ppinit.intfb.h"
#include "ppintp.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NPPM=>YRDIMF%NPPM)
IF (LHOOK) CALL DR_HOOK('SUVIFCE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    SET UP HELP ARRAYS FOR VERTICAL INTERPOLATION
!           ---------------------------------------------

DO JLEV=1,KLEVSIN-1
  DO JLON=1,KLONS
    ZPRSHI(JLON,JLEV) = 0.5_JPRB*(PRSIN(JLON,JLEV)+PRSIN(JLON,JLEV+1))
  ENDDO
ENDDO

DO JLON=1,KLONS
  ZPRSHI(JLON,0)       = 0.9_JPRB*PRSIN(JLON,1)
  ZPRSHI(JLON,KLEVSIN) = 1.1_JPRB*PRSIN(JLON,KLEVSIN)
ENDDO

CALL PPINIT(KDIM1,1,KLONS,KLEVSIN,NPPM,ZPRSHI,PRSIN,ZPXP,ZPXPD)

!     ------------------------------------------------------------------

!*    2.    FIND PRESSURE LEVEL UNDER SPECIFIC PRESSURES
!           --------------------------------------------

CALL PPFLEV(KDIM1,1,KLONS,KLEVSIN,KLEVSOUT,NPPM,PRSOUT,ZPRSHI,&
 & PRSIN,ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)  

!     ------------------------------------------------------------------

!*    6.    CARRY OUT THE VERTICAL INTERPOLATION 
!           ------------------------------------
!           Correct application to variances requires
!           PVALIN**2 -> Interpolate -> SQRT(PVALOUT)

DO JLEV=0,KLEVSIN
  DO JLON=1,KLONS
    ZPVALIN2(JLON,JLEV) = PVALIN(JLON,JLEV)**2
  ENDDO
ENDDO

ISLCT = 2
CALL PPINTP(KDIM1,1,KLONS,KLEVSIN,KLEVSOUT,1,NPPM,ILEVB,ISLCT,&
! & LLBELO,LLBLOW,PRSOUT,ZPXP,ZPXPD,PVALIN,PVALOUT)  
 & LLBELO,LLBLOW,PRSOUT,ZPXP,ZPXPD,ZPVALIN2,PVALOUT)  

DO JLEV=1,KLEVSOUT
  IF(LLBLOW(JLEV)) THEN
    DO JLON=1,KLONS
      IF (LLBELO(JLON,JLEV)) THEN
!       PVALOUT(JLON,JLEV) = PVALIN(JLON,KLEVSIN)
        PVALOUT(JLON,JLEV) = ZPVALIN2(JLON,KLEVSIN)
      ENDIF
    ENDDO
  ENDIF
ENDDO

DO JLEV=1,KLEVSOUT
  DO JLON=1,KLONS
      PVALOUT(JLON,JLEV) = SQRT(MAX(0.0_JPRB,PVALOUT(JLON,JLEV)))
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVIFCE',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUVIFCE
