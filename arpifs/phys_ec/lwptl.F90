SUBROUTINE LWPTL &
  &( KIDIA , KFDIA  , KLON  , KLEV , KMODE &
!- trajectory inputs
  &, PCCO25, PCLDLD5, PCLDLU5, PCLFR5 &
  &, PDP5  , PDT05  , PEMIR5 , PEMIW5 &
  &, PPMB5 , POZON5 , PTL5 &
  &, PAER5 , PTAVE5 , PVIEW5 , PQ5 &
!- trajectory outputs
  &, PEMIT5 , PFLUX5, PFLUC5 &
!- perturbation inputs
  &, PCCO2 , PCLDLD , PCLDLU , PCLFR &
  &, PDP   , PDT0   , PEMIR  , PEMIW &
  &, PPMB  , POZON  , PTL &
  &, PAER  , PTAVE  , PVIEW  , PQ &
!- perturbation outputs
  &, PEMIT  , PFLUX , PFLUC &
  &)

!**** *LWPTL*   - ORGANIZES THE LONGWAVE CALCULATIONS
!               -> PSEUDO-TANGENT LINEAR <-

!     PURPOSE.
!     --------
!           COMPUTES LONGWAVE FLUXES

!**   INTERFACE.
!     ----------

!        *LWPTL* IS CALLED FROM *RADLSWTL*

!        EXPLICIT ARGUMENTS :
!        --------------------
! PAER   : (KLON,6,KLEV)     ; OPTICAL THICKNESS OF THE AEROSOLS
! PCCO2  :                   ; CONCENTRATION IN CO2 (PA/PA)
! PCLDLD : (KLON,KLEV)       ; DOWNWARD EFFECTIVE CLOUD FRACTION
! PCLDLU : (KLON,KLEV)       ; UPWARD EFFECTIVE CLOUD FRACTION
! PCLFR  : (KLON,KLEV)       ; CLOUD FRACTIONAL COVER
! PDP    : (KLON,KLEV)       ; LAYER PRESSURE THICKNESS
! PDT0   : (KLON)            ; SURFACE TEMPERATURE DISCONTINUITY
! PEMIR  : (KLON)            ; SURFACE LW EMISSIVITY
! PEMIW  : (KLON)            ; SURFACE LW WINDOW EMISSIVITY
! PPMB   : (KLON,KLEV+1)     ; HALF LEVEL PRESSURE
! POZON  : (KLON,KLEV)       ; CONCENTRATION IN OZONE (PA/PA)
! PTAVE  : (KLON,KLEV)       ; TEMPERATURE
! PTL    : (KLON,KLEV+1)     ; HALF LEVEL TEMPERATURE
! PVIEW  : (KLON)            ; COSECANT OF VIEWING ANGLE
! PQ     : (KLON,KLEV)       ; SPECIFIC HUMIDITY  (PA/PA)
!     ==== OUTPUTS ===
! PEMIT(KLON)                ; SURFACE TOTAL LW EMISSIVITY
! PFLUX(KLON,2,KLEV)         ; RADIATIVE FLUXES :
!                     1  ==>  UPWARD   FLUX TOTAL
!                     2  ==>  DOWNWARD FLUX TOTAL
! PFLUC(KLON,2,KLEV)         ; RADIATIVE FLUXES CLEAR SKY:
!                     1  ==>  UPWARD   FLUX TOTAL
!                     2  ==>  DOWNWARD FLUX TOTAL

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          1. COMPUTES THE INITIAL TRAJECTORY USING NEUROFLUX
!          2. COMPUTES THE INCREMENTS WITH TANGENT LINEAR APPROXIMATION
!               (For temp and water vapour, uses a mean archived jacobian)

!     EXTERNALS.
!     ----------

!          *LWAITL*, *LWNEUR*

!     AUTHOR.
!     -------
!        F. CHEVALLIER

!     MODIFICATIONS.
!     --------------
!        ORIGINAL     : 1999-05
!        OPTIMISATION : 2003-04  LERADFL2=F  John Hague and Deborah Salmond
!                       2003-05  LERADFL2=T  M. Janiskova
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOERDI   , ONLY : REPCLC
USE YOENEUR  , ONLY : PDFSDX
USE YOPHNC   , ONLY : LERADFL2

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

!- Inputs Trajectory
REAL_B :: PAER5(KLON,6,KLEV)&
  &,  PCLDLD5(KLON,KLEV)   , PCLDLU5(KLON,KLEV), PCLFR5(KLON,KLEV) &
  &,  PDP5(KLON,KLEV)      , PDT05(KLON)&
  &,  PEMIR5(KLON)         , PEMIW5(KLON)&
  &,  PPMB5(KLON,KLEV+1)&
  &,  POZON5(KLON,KLEV)&
  &,  PTL5(KLON,KLEV+1)    , PTAVE5(KLON,KLEV)&
  &,  PVIEW5(KLON)         , PQ5(KLON,KLEV)
REAL_B :: PCCO25
REAL_B :: PGEMU(KLON),PCLON(KLON),PSLON(KLON)

!- Outputs Trajectory

REAL_B :: PEMIT5(KLON)&
  &,  PFLUX5(KLON,2,KLEV+1), PFLUC5(KLON,2,KLEV+1)

!- Inputs Perturbations
REAL_B :: PAER(KLON,6,KLEV)&
  &,  PCLDLD(KLON,KLEV)   , PCLDLU(KLON,KLEV), PCLFR(KLON,KLEV) &
  &,  PDP(KLON,KLEV)      , PDT0(KLON)&
  &,  PEMIR(KLON)         , PEMIW(KLON)&
  &,  PPMB(KLON,KLEV+1)&
  &,  POZON(KLON,KLEV)&
  &,  PTL(KLON,KLEV+1)    , PTAVE(KLON,KLEV)&
  &,  PVIEW(KLON)         , PQ(KLON,KLEV)
REAL_B :: PCCO2

!- Outputs Perturbations

REAL_B :: PEMIT(KLON)&
  &,  PFLUX(KLON,2,KLEV+1), PFLUC(KLON,2,KLEV+1)

!-------------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

INTEGER_M :: JL,IPERT,JK1,JK,IKL,IUNIT,KMODE,KLEV,KLON,KIDIA,KFDIA
REAL_B :: ZDX(KLON,2*KLEV+2)
REAL_B :: ZAI5(KLON,KLEV+1,KLEV+1,1)      , ZAI(KLON,KLEV+1,KLEV+1,1) 
REAL_B :: ZAIC5(KLON,KLEV+1)              , ZAIC(KLON,KLEV+1)
REAL_B :: ZUPF5(KLON,KLEV+1,KLEV+1)       , ZUPF(KLON,KLEV+1,KLEV+1)
REAL_B :: ZDNF5(KLON,KLEV+1,KLEV+1)       , ZDNF(KLON,KLEV+1,KLEV+1)
REAL_B :: ZEMIW5(KLON)
REAL_B :: ZCLDLD(KLON,KLEV)   , ZCLDLU(KLON,KLEV)
REAL_B :: DF, DA

LOGICAL LLLEFT,LLRIGHT

!     ------------------------------------------------------------------

!          1.   INITIAL TRAJECTORY

IF (LERADFL2) THEN
  LLLEFT  = .TRUE.
  LLRIGHT = .TRUE.
ELSE
  LLLEFT  = .FALSE.
  LLRIGHT = .TRUE.
ENDIF

! WARNING : dummy aerosols & surface emissivity variables
! to put correct aerosols, latitude and longitude should
! be passed as arguments

PGEMU = _ZERO_
PCLON = _ONE_
PSLON = _ZERO_

! to put correct emissivity, the treatment of the surface upward
! flux should be adapted (would not fit the "ai.Fi" only approach)

ZEMIW5 = 0.99_JPRB

IF (LERADFL2) THEN
  ZUPF5 = _ZERO_
  ZDNF5 = _ZERO_
ENDIF
PFLUX5 = _ZERO_
PFLUC5 = _ZERO_

IF (LERADFL2) THEN
  CALL LWNEUR &
    &( KIDIA , KFDIA , KLON  , KLEV , KMODE &
    &, PCCO25, PCLDLD5, PCLDLU5 &
    &, PCLDLD, PCLDLU &
    &, PDP5  , PDT05  , PEMIR5 , ZEMIW5 &
    &, PPMB5 , POZON5 , PTL5 &
    &, PAER5 , PTAVE5 , PVIEW5 , PQ5 &
    &, PGEMU , PCLON  , PSLON &
    &, ZUPF5 , ZDNF5 &
    &)

  CALL LWAITL( KIDIA , KFDIA, KLON  , KLEV &
    &, PCLDLD5, PCLDLU5, PCLFR5, ZAI5, ZAIC5 &  
    &, PCLDLD , PCLDLU , PCLFR , ZAI , ZAIC )
    
  DO JK = 1,KLEV+1
!upward cloudy sky
    DO JK1 = 1,JK  
      DO JL = KIDIA,KFDIA
        PFLUX5(JL,1,JK) =&
         &PFLUX5(JL,1,JK) + ZAI5(JL,JK1,JK,1) * ZUPF5(JL,JK1,JK)
      ENDDO
    ENDDO
!downward clear contribution
    DO JL = KIDIA,KFDIA  
      PFLUX5(JL,2,JK) = ZAIC5(JL,JK) * ZDNF5(JL,1,JK)
    ENDDO
!downward cloudy contribution
    DO JK1 = JK+1,KLEV+1   
      DO JL = KIDIA,KFDIA
        PFLUX5(JL,2,JK) =&
         &PFLUX5(JL,2,JK) + ZAI5(JL,JK1,JK,1) * ZDNF5(JL,JK1,JK)
      ENDDO
    ENDDO
  ENDDO

!clear sky

  DO JK = 1,KLEV+1  
    DO JL = KIDIA,KFDIA
      PFLUC5(JL,1,JK) = ZUPF5(JL,1,JK)
      PFLUC5(JL,2,JK) = ZDNF5(JL,1,JK)
    ENDDO
  ENDDO
    
ELSE
  CALL LWAI( KIDIA , KFDIA, KLON  , KLEV &
    &, PCLDLD5, PCLDLU5, PCLFR5, ZAI5, ZAIC5)
ENDIF

PEMIT5 = _ONE_


!          2.   FLUX PERTURBATIONS

!          2.1   LEFT MEMBER    ( Fi * dai )

PFLUX = _ZERO_
PFLUC = _ZERO_

IF (LLLEFT) THEN

  DO JK = 1,KLEV+1 
  
!upward cloudy sky
    DO JK1 = 1,JK                
      DO JL = KIDIA,KFDIA
        DA = ZAI(JL,JK1,JK,1)
        PFLUX(JL,1,JK) = PFLUX(JL,1,JK) + DA * ZUPF5(JL,JK1,JK)
      ENDDO
    ENDDO
!downward clear contribution
    DO JL = KIDIA,KFDIA          
      DA = ZAIC(JL,JK) 
      PFLUX(JL,2,JK) = DA * ZDNF5(JL,1,JK)
    ENDDO
!downward cloudy contribution    
    DO JK1 = JK+1,KLEV+1         
      DO JL = KIDIA,KFDIA
        DA = ZAI(JL,JK1,JK,1) 
        PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + DA * ZDNF5(JL,JK1,JK)
      ENDDO
    ENDDO
  ENDDO

ENDIF

!          1.1   RIGHT MEMBER   ( ai * dFi )

IF (LLRIGHT) THEN

!
! Fill in zdx array
!

  DO JK = 1,KLEV
    IKL = KLEV + 1 - JK
    DO JL = KIDIA,KFDIA
      ZDX(JL,JK) = PTAVE(JL,IKL)
    ENDDO
  ENDDO

  ZDX(KIDIA:KFDIA,KLEV+1:2*KLEV) = PQ(KIDIA:KFDIA,1:KLEV)
  ZDX(KIDIA:KFDIA,2*KLEV+1) = PPMB(KIDIA:KFDIA,1)*100._JPRB
  ZDX(KIDIA:KFDIA,2*KLEV+2) = PTL(KIDIA:KFDIA,1) + PDT0(KIDIA:KFDIA)

!loop on perturbations
!loop on levels on which total fluxes are computed  
  DO JK = 1,KLEV+1
!upward cloudy sky
    DO JK1 = 1,JK  
! OPTIMISATION : UNROLLED BY 4
!     DO IPERT = 1, 2*KLEV+2
!       DO JL = KIDIA,KFDIA
!         DF = PDFSDX(IPERT,1,JK1,JK) * ZDX(JL,IPERT)
!         PFLUX(JL,1,JK) = PFLUX(JL,1,JK) + ZAI5(JL,1,JK1,JK) * DF
!       ENDDO
!     ENDDO
      DO IPERT = 1, 2*KLEV+2-3,4
        DO JL = KIDIA,KFDIA
          DF = PDFSDX(IPERT  ,JK1,JK,1) * ZDX(JL,IPERT  ) &
              +PDFSDX(IPERT+1,JK1,JK,1) * ZDX(JL,IPERT+1) &
              +PDFSDX(IPERT+2,JK1,JK,1) * ZDX(JL,IPERT+2) &
              +PDFSDX(IPERT+3,JK1,JK,1) * ZDX(JL,IPERT+3)
          PFLUX(JL,1,JK) = PFLUX(JL,1,JK) + ZAI5(JL,JK1,JK,1) * DF
        ENDDO
      ENDDO
      IF(MOD(KLEV,2).EQ.0) THEN
        IPERT=2*KLEV+1
        DO JL = KIDIA,KFDIA
          DF = PDFSDX(IPERT  ,JK1,JK,1) * ZDX(JL,IPERT) &
              +PDFSDX(IPERT+1,JK1,JK,1) * ZDX(JL,IPERT+1)
          PFLUX(JL,1,JK) = PFLUX(JL,1,JK) + ZAI5(JL,JK1,JK,1) * DF
        ENDDO
      ENDIF
    ENDDO
!downward clear contribution
    DO IPERT = 1, 2*KLEV+2
      DO JL = KIDIA,KFDIA  
        DF = PDFSDX(IPERT,1,JK,2) * ZDX(JL,IPERT)
!       PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + ZAI5(JL,1,JK,1) * DF
        PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + ZAIC5(JL,JK) * DF
      ENDDO
    ENDDO
!downward cloudy contribution
    DO JK1 = JK+1,KLEV+1  
! OPTIMISATION : UNROLLED BY 4
!     DO IPERT = 1, 2*KLEV+2
!       DO JL = KIDIA,KFDIA
!         DF = PDFSDX(IPERT,2,JK1,JK) * ZDX(JL,IPERT)
!         PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + ZAI5(JL,2,JK1,JK) * DF
!       ENDDO
!     ENDDO
      DO IPERT = 1, 2*KLEV+2-3,4
        DO JL = KIDIA,KFDIA
          DF = PDFSDX(IPERT  ,JK1,JK,2) * ZDX(JL,IPERT  ) &
              +PDFSDX(IPERT+1,JK1,JK,2) * ZDX(JL,IPERT+1) &
              +PDFSDX(IPERT+2,JK1,JK,2) * ZDX(JL,IPERT+2) &
              +PDFSDX(IPERT+3,JK1,JK,2) * ZDX(JL,IPERT+3)
          PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + ZAI5(JL,JK1,JK,1) * DF
        ENDDO
      ENDDO
      IF(MOD(KLEV,2).EQ.0) THEN
        IPERT=2*KLEV+1
        DO JL = KIDIA,KFDIA
          DF = PDFSDX(IPERT  ,JK1,JK,2) * ZDX(JL,IPERT  ) &
              +PDFSDX(IPERT+1,JK1,JK,2) * ZDX(JL,IPERT+1)
          PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + ZAI5(JL,JK1,JK,1) * DF
        ENDDO
      ENDIF
    ENDDO
!clear sky
    DO IPERT = 1, 2*KLEV+2
      DO JL = KIDIA,KFDIA   
        DF = PDFSDX(IPERT,1,JK,1) * ZDX(JL,IPERT)
        PFLUC(JL,1,JK) = PFLUC(JL,1,JK) + DF
        DF = PDFSDX(IPERT,1,JK,2) * ZDX(JL,IPERT)
        PFLUC(JL,2,JK) = PFLUC(JL,2,JK) + DF
      ENDDO
    ENDDO

  ENDDO

ENDIF

PEMIT = _ZERO_

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LWPTL
