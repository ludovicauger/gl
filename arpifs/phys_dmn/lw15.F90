!OPTIONS XOPT(NOEVAL)
SUBROUTINE LW15 ( KIDIA,KFDIA,KLON,KTDIA,KLEV &
  &, KAER,KMODE,KFLUX,KRAD &
  &, PCCO2,PCLDLD,PCLDLU,PDP,PDT0,PEMIS,PPMB,PPSOL,PQOF,PTL &
  &, PAER,PTAVE,PVIEW,PWV &
  &, PCOLR,PCOLC,PFLUX,PFLUC             )

!**** *LW15*   - ORGANIZES THE LONGWAVE CALCULATIONS
!****            FROZEN VERSION (CYCLE 15) OF LW

!     PURPOSE.
!     --------
!           DEPENDING ON KMODE, COMPUTES LONGWAVE FLUXES AND/OR
!           RADIANCES

!**   INTERFACE.
!     ----------

!        *LW15* IS CALLED FROM *RADLSW15*

!        EXPLICIT ARGUMENTS :
!        --------------------
! PAER   : (KLON,KLEV,5)     ; OPTICAL THICKNESS OF THE AEROSOLS
! PCCO2  :                     ; CONCENTRATION IN CO2 (PA/PA)
! PCLDLD : (KLON,KLEV)       ; DOWNWARD EFFECTIVE FRACTIONAL COVER
! PCLDLU : (KLON,KLEV)       ; UPWARD EFFECTIVE FRACTIONAL COVER
! PDP    : (KLON,KLEV)       ; LAYER PRESSURE THICKNESS
! PDT0   : (KLON)             ; SURFACE TEMPERATURE DISCONTINUITY  
! PEMIS  : (KLON)             ; SURFACE EMISSIVITY
! PPMB   : (KLON,KLEV+1)     ; HALF LEVEL PRESSURE
! PPSOL  : (KLON)             ; SURFACE PRESSURE (Pa) 
! PQOF   : (KLON,KLEV)       ; CONCENTRATION IN OZONE (PA/PA)
! PTAVE  : (KLON,KLEV)       ; TEMPERATURE
! PTL    : (KLON,KLEV+1)     ; HALF LEVEL TEMPERATURE
! PVIEW  : (KLON)             ; COSECANT OF VIEWING ANGLE
! PWV    : (KLON,KLEV)       ; SPECIFIC HUMIDITY  (PA/PA)
!     ==== OUTPUTS ===
!  IF KMODE = 0, 1, 2
! PFLUX(KLON,2,KLEV)         ; RADIATIVE FLUXES :
!                     1  ==>  UPWARD   FLUX TOTAL
!                     2  ==>  DOWNWARD FLUX TOTAL
! PFLUC(KLON,2,KLEV)         ; RADIATIVE FLUXES CLEAR SKY:
!                     1  ==>  UPWARD   FLUX TOTAL
!                     2  ==>  DOWNWARD FLUX TOTAL
! PCOLR(KLON,KLEV)           ; LONG-WAVE TENDENCY
! PCOLC(KLON,KLEV)           ; LONG-WAVE TENDENCY CLEAR SKY

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          1. COMPUTES THE PRESSURE AND TEMPERATURE WEIGHTED AMOUNTS OF
!     ABSORBERS.
!          2. COMPUTES THE PLANCK FUNCTIONS ON THE INTERFACES AND THE
!     GRADIENT OF PLANCK FUNCTIONS IN THE LAYERS.
!          3. PERFORMS THE VERTICAL INTEGRATION DISTINGUISHING THE CON-
!     TRIBUTIONS OF THE ADJACENT AND DISTANT LAYERS AND THOSE FROM THE
!     BOUNDARIES.
!          4. COMPUTES THE CLEAR-SKY DOWNWARD AND UPWARD EMISSIVITIES.
!          5. INTRODUCES THE EFFECTS OF THE CLOUDS ON THE FLUXES.

!     EXTERNALS.
!     ----------

!          *LWU15*, *LWBV15*, *LWC15*

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 89-07-14 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : R
USE YOMLW15  , ONLY : NUA15
USE YOMRDU15 , ONLY : RCDAY15


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KAER
INTEGER_M :: KFDIA
INTEGER_M :: KFLUX
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KMODE
INTEGER_M :: KRAD
INTEGER_M :: KTDIA

!     DUMMY REAL SCALARS
REAL_B :: PCCO2



!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

REAL_B :: PCLDLD(KLON,KLEV),PCLDLU(KLON,KLEV),PDP(KLON,KLEV)&
  &,  PDT0(KLON)        ,PEMIS(KLON)       ,PPMB(KLON,KLEV+1)&
  &,  PPSOL(KLON), PQOF(KLON,KLEV), PTL(KLON,KLEV+1)&
  &,  PAER(KLON,KLEV,5), PTAVE(KLON,KLEV), PVIEW(KLON)&
  &,  PWV(KLON,KLEV)

REAL_B :: PCOLR(KLON,KLEV)    , PCOLC(KLON,KLEV)&
  &,  PFLUX(KLON,2,KLEV+1), PFLUC(KLON,2,KLEV+1)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------
REAL_B :: ZABCU(KLON,NUA15,3*KLEV+1)&
  &,  ZBINT(KLON,KLEV+1)&
  &,  ZBSUI(KLON)&
  &,  ZCTS(KLON,KLEV), ZCNTRB(KLON,KLEV+1,KLEV+1)&
  &,  ZFDN(KLON,KLEV+1)&
  &,  ZFUP(KLON,KLEV+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILIM, JK, JKL, JL

!     LOCAL REAL SCALARS
REAL_B :: ZDFNET


!     ------------------------------------------------------------------

!*         1.    INITIALIZATION
!                --------------


!     ------------------------------------------------------------------

!*         1.1   COMPUTES ABSORBER AMOUNTS
!                -------------------------


CALL LWU15 ( KIDIA,KFDIA,KLON,KLEV,KAER,KMODE,KFLUX,KRAD &
  &,  PAER,PCCO2,PDP,PPMB,PPSOL,PQOF,PTAVE,PVIEW,PWV &
  &,  ZABCU   )

!     ------------------------------------------------------------------

!*         2.    COMPUTES PLANCK FUNCTIONS
!                -------------------------
!                PERFORMS THE VERTICAL INTEGRATION
!                ---------------------------------


CALL LWBV15( KIDIA,KFDIA,KLON,KLEV &
 &, KMODE,KFLUX,KRAD,ILIM &
 &, PDP,PDT0,PEMIS,PPMB,PTL &
 &, PTAVE &
 &, PCOLC,PFLUC &
 &, ZABCU,ZBINT,ZBSUI,ZCTS,ZCNTRB,ZFDN,ZFUP)

!     ------------------------------------------------------------------

!*         4.    INTRODUCES THE EFFECTS OF CLOUDS
!                --------------------------------


CALL LWC15 ( KIDIA,KFDIA,KLON,KLEV &
 &, ILIM &
 &, ZBINT,ZBSUI,PCLDLD,PCLDLU,ZCNTRB,ZCTS,PEMIS,ZFDN,ZFUP &
 &, PFLUX                                                )

DO JKL = 1 , KLEV
  JK = KLEV+1 - JKL
  DO JL = KIDIA,KFDIA
    ZDFNET = PFLUX(JL,1,JK+1) + PFLUX(JL,2,JK+1)&
     &-PFLUX(JL,1,JK  ) - PFLUX(JL,2,JK  )
    PCOLR(JL,JK) = RCDAY15 * ZDFNET / PDP(JL,JKL)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LW15
