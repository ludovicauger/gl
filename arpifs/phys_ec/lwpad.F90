SUBROUTINE LWPAD &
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

!**** *LWPAD*   - ORGANIZES THE LONGWAVE CALCULATIONS
!                -> ADJOINT <-

!     PURPOSE.
!     --------
!           COMPUTES LONGWAVE FLUXES

!**   INTERFACE.
!     ----------

!        *LWPAD* IS CALLED FROM *RADLSWAD*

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

!          *LWAI*, *LWAIAD*, *LWNEUR*

!     AUTHOR.
!     -------
!        M. Janiskova

!     MODIFICATIONS.
!     --------------
!        ORIGINAL     : 2000-01
!        OPTIMISATION : 2003-04 (LERADFL2=F) John Hague and Deborah Salmond
!                     : 2003-05 (LERADFL2=T) M. Janiskova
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
REAL_B :: ZTEMP1(KLON), ZTEMP2(KLON), ZTEMP3(KLON), ZTEMP4(KLON)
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

  CALL LWAI( KIDIA , KFDIA, KLON  , KLEV &
    &, PCLDLD5, PCLDLU5, PCLFR5, ZAI5, ZAIC5)

  DO JK = 1,KLEV+1
!upward cloudy sky
    DO JK1 = 1,JK 
      DO JL = KIDIA,KFDIA
        PFLUX5(JL,1,JK) = &
         & PFLUX5(JL,1,JK) + ZAI5(JL,JK1,JK,1) * ZUPF5(JL,JK1,JK)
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


!     ------------------------------------------------------------------

!                 ----- ADJOINT COMPUTATION ------

!     ------------------------------------------------------------------

!*                        INITIALIZATIONS
!                         ---------------

ZDX(:,:) = _ZERO_
IF(LERADFL2) THEN
  ZAI(:,:,:,:) = _ZERO_ 
  ZAIC(:,:) = _ZERO_
ENDIF

!*                        BACKWARD COMPUTATION
!                         --------------------

PEMIT(:) = _ZERO_

!          1.1   RIGHT MEMBER   ( ai * dFi )

IF (LLRIGHT) THEN

!loop on perturbations
!loop on levels
  DO JK = KLEV+1,1,-1    
!clear sky
    DO IPERT = 2*KLEV+2, 1, -1  
      DO JL = KIDIA,KFDIA 
        ZDX(JL,IPERT) = ZDX(JL,IPERT) &
         & + PDFSDX(IPERT,1,JK,2) * PFLUC(JL,2,JK)
        ZDX(JL,IPERT) = ZDX(JL,IPERT) &
         & + PDFSDX(IPERT,1,JK,1) * PFLUC(JL,1,JK)
      ENDDO
    ENDDO
!downward cloudy contribution      
! OPTIMISATION : UNROLLED BY 4
!   DO JK1 = KLEV+1,JK+1,-1
!     DO JL = KIDIA,KFDIA
!       ZTEMP1(JL) =  ZAI5(JL,JK1,JK,1) * PFLUX(JL,2,JK)
!     ENDDO
!     DO IPERT = 2*KLEV+2, 1, -1
!       DO JL = KIDIA,KFDIA
!         ZDX(JL,IPERT) = ZDX(JL,IPERT) + PDFSDX(IPERT,2,JK1,JK) * ZTEMP1(JL)
!       ENDDO
!     ENDDO
!   ENDDO
    DO JK1 = KLEV+1,JK+1+3,-4
      DO JL = KIDIA,KFDIA
        ZTEMP1(JL) = ZAI5(JL,JK1  ,JK,1) * PFLUX(JL,2,JK)
        ZTEMP2(JL) = ZAI5(JL,JK1-1,JK,1) * PFLUX(JL,2,JK)
        ZTEMP3(JL) = ZAI5(JL,JK1-2,JK,1) * PFLUX(JL,2,JK)
        ZTEMP4(JL) = ZAI5(JL,JK1-3,JK,1) * PFLUX(JL,2,JK)
      ENDDO
      DO IPERT = 2*KLEV+2, 1, -1  
        DO JL = KIDIA,KFDIA
          ZDX(JL,IPERT) = ZDX(JL,IPERT) + PDFSDX(IPERT,JK1  ,JK,2)*ZTEMP1(JL)&
                                      & + PDFSDX(IPERT,JK1-1,JK,2)*ZTEMP2(JL)&
                                      & + PDFSDX(IPERT,JK1-2,JK,2)*ZTEMP3(JL)&
                                      & + PDFSDX(IPERT,JK1-3,JK,2)*ZTEMP4(JL)
        ENDDO
      ENDDO
    ENDDO
    DO JK1=JK+MOD(KLEV-JK+1,4),JK+1,-1
      DO JL = KIDIA,KFDIA
        ZTEMP1(JL) =  ZAI5(JL,JK1,JK,1) * PFLUX(JL,2,JK)
      ENDDO
      DO IPERT = 2*KLEV+2, 1, -1  
        DO JL = KIDIA,KFDIA
          ZDX(JL,IPERT) = ZDX(JL,IPERT) + PDFSDX(IPERT,JK1,JK,2) * ZTEMP1(JL)
        ENDDO
      ENDDO
    ENDDO
!downward clear      
    DO JL = KIDIA,KFDIA
!     ZTEMP1(JL) =  ZAI5(JL,1,JK,1) * PFLUX(JL,2,JK)
      ZTEMP1(JL) =  ZAIC5(JL,JK) * PFLUX(JL,2,JK)
    ENDDO
    DO IPERT = 2*KLEV+2, 1, -1  
      DO JL = KIDIA,KFDIA  
        ZDX(JL,IPERT) = ZDX(JL,IPERT) + PDFSDX(IPERT,1,JK,2) * ZTEMP1(JL)
      ENDDO
    ENDDO
!upward cloudy sky      
! OPTIMISATION : UNROLLED BY 4
!   DO JK1 = JK,1,-1
!     DO JL = KIDIA,KFDIA
!       ZTEMP1(JL) =  ZAI5(JL,JK1,JK,1) * PFLUX(JL,1,JK)
!     ENDDO
!     DO IPERT = 2*KLEV+2, 1, -1
!       DO JL = KIDIA,KFDIA
!         ZDX(JL,IPERT) = ZDX(JL,IPERT) + PDFSDX(IPERT,1,JK1,JK) * ZTEMP1(JL)
!       ENDDO
!     ENDDO
!   ENDDO
    DO JK1 = JK,1+3,-4
      DO JL = KIDIA,KFDIA
        ZTEMP1(JL) =  ZAI5(JL,JK1  ,JK,1) * PFLUX(JL,1,JK)
        ZTEMP2(JL) =  ZAI5(JL,JK1-1,JK,1) * PFLUX(JL,1,JK)
        ZTEMP3(JL) =  ZAI5(JL,JK1-2,JK,1) * PFLUX(JL,1,JK)
        ZTEMP4(JL) =  ZAI5(JL,JK1-3,JK,1) * PFLUX(JL,1,JK)
      ENDDO
      DO IPERT = 2*KLEV+2, 1, -1  
        DO JL = KIDIA,KFDIA
          ZDX(JL,IPERT) = ZDX(JL,IPERT) + PDFSDX(IPERT,JK1  ,JK,1)*ZTEMP1(JL)&
                                      & + PDFSDX(IPERT,JK1-1,JK,1)*ZTEMP2(JL)&
                                      & + PDFSDX(IPERT,JK1-2,JK,1)*ZTEMP3(JL)&
                                      & + PDFSDX(IPERT,JK1-3,JK,1)*ZTEMP4(JL)
        ENDDO
      ENDDO
    ENDDO
    DO JK1=MOD(JK,4),1,-1
      DO JL = KIDIA,KFDIA
        ZTEMP1(JL) =  ZAI5(JL,JK1,JK,1) * PFLUX(JL,1,JK)
      ENDDO
      DO IPERT = 2*KLEV+2, 1, -1  
        DO JL = KIDIA,KFDIA
          ZDX(JL,IPERT) = ZDX(JL,IPERT) + PDFSDX(IPERT,JK1,JK,1) * ZTEMP1(JL)
        ENDDO
      ENDDO
    ENDDO

  ENDDO
  
  PTL(KIDIA:KFDIA,1) = PTL(KIDIA:KFDIA,1) + ZDX(KIDIA:KFDIA,2*KLEV+2)
  PDT0(KIDIA:KFDIA) = PDT0(KIDIA:KFDIA) + ZDX(KIDIA:KFDIA,2*KLEV+2)
  ZDX(KIDIA:KFDIA,2*KLEV+2) = _ZERO_
  
  PPMB(KIDIA:KFDIA,1) = PPMB(KIDIA:KFDIA,1) &
   & + 100._JPRB*ZDX(KIDIA:KFDIA,2*KLEV+1)
  ZDX(KIDIA:KFDIA,2*KLEV+1) = _ZERO_
  
  PQ(KIDIA:KFDIA,1:KLEV) = PQ(KIDIA:KFDIA,1:KLEV) &
   & + ZDX(KIDIA:KFDIA,KLEV+1:2*KLEV)
  ZDX(KIDIA:KFDIA,KLEV+1:2*KLEV) = _ZERO_

!
! Fill in zdx array
!
  DO JK = KLEV,1,-1
    IKL = KLEV + 1 - JK
    DO JL = KIDIA,KFDIA  
      PTAVE(JL,IKL) = PTAVE(JL,IKL) + ZDX(JL,JK)
      ZDX(JL,JK) = _ZERO_
    ENDDO
  ENDDO
  
ENDIF


!          2.   FLUX PERTURBATIONS

!          2.1   LEFT MEMBER    ( Fi * dai )

IF (LLLEFT) THEN

  DO JK = KLEV+1,1,-1
  
!downward cloudy contribution
    DO JK1 = KLEV+1,JK+1,-1 
      DO JL = KIDIA,KFDIA
        ZAI(JL,JK1,JK,1) = ZAI(JL,JK1,JK,1) &
         & + ZDNF5(JL,JK1,JK) * PFLUX(JL,2,JK)
      ENDDO
    ENDDO
!downward clear contribution
    DO JL = KIDIA,KFDIA  
!     ZAI(JL,2,1,JK) = ZAI(JL,2,1,JK) &
!       & + ZDNF5(JL,1,JK) * PFLUX(JL,2,JK)
     ZAIC(JL,JK) = ZAIC(JL,JK) &
      &  +   ZDNF5(JL,1,JK) * PFLUX(JL,2,JK) 
    ENDDO
!upward cloudy sky
    DO JK1 = JK,1,-1 
      DO JL = KIDIA,KFDIA
        ZAI(JL,JK1,JK,1) = ZAI(JL,JK1,JK,1) &
         & + ZUPF5(JL,JK1,JK) * PFLUX(JL,1,JK)
      ENDDO
    ENDDO
  ENDDO
ENDIF

PFLUC(:,:,:) = _ZERO_
PFLUX(:,:,:) = _ZERO_

IF (LERADFL2) THEN    

  CALL LWAIAD( KIDIA , KFDIA, KLON  , KLEV &
    &, PCLDLD5, PCLDLU5, PCLFR5, ZAI5, ZAIC5 &
    &, PCLDLD , PCLDLU , PCLFR , ZAI , ZAIC )
ENDIF
      
! -------------------------------------------------------------

RETURN
END SUBROUTINE LWPAD
