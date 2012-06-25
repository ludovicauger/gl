#ifdef RS6K
@PROCESS HOT
#endif
SUBROUTINE LWPTL &
 & ( KIDIA , KFDIA  , KLON  , KLEV , KMODE,&
 !- trajectory inputs
 & PCCO25, PCLDLD5, PCLDLU5, PCLFR5,&
 & PDP5  , PDT05  , PEMIR5 , PEMIW5,&
 & PPMB5 , POZON5 , PTL5,&
 & PAER5 , PTAVE5 , PVIEW5 , PQ5,&
 !- trajectory outputs
 & PEMIT5 , PFLUX5, PFLUC5,&
 !- perturbation inputs
 & PCCO2 , PCLDLD , PCLDLU , PCLFR,&
 & PDP   , PDT0   , PEMIR  , PEMIW,&
 & PPMB  , POZON  , PTL,&
 & PAER  , PTAVE  , PVIEW  , PQ,&
 !- perturbation outputs
 & PEMIT  , PFLUX , PFLUC &
 & )  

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
!        03-10-10 Deborah Salmond and Marta Janiskova Optimisation
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOENEUR  , ONLY : PDFSDX
USE YOPHNC   , ONLY : LERADFL2

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

!- Inputs Trajectory
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KMODE ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCCO25 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLDLD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLDLU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLFR5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT05(KLON) 
REAL(KIND=JPRB)                  :: PEMIR5(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PEMIW5(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPMB5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POZON5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL5(KLON,KLEV+1) 
REAL(KIND=JPRB)                  :: PAER5(KLON,6,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTAVE5(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PVIEW5(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEMIT5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFLUX5(KLON,2,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFLUC5(KLON,2,KLEV+1) 
REAL(KIND=JPRB)                  :: PCCO2 ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLDLD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLDLU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLFR(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PDP(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT0(KLON) 
REAL(KIND=JPRB)                  :: PEMIR(KLON) ! Argument NOT used
REAL(KIND=JPRB)                  :: PEMIW(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPMB(KLON,KLEV+1) 
REAL(KIND=JPRB)                  :: POZON(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL(KLON,KLEV+1) 
REAL(KIND=JPRB)                  :: PAER(KLON,6,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTAVE(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PVIEW(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEMIT(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFLUX(KLON,2,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFLUC(KLON,2,KLEV+1) 
REAL(KIND=JPRB) :: Z_PGEMU(KLON),Z_PCLON(KLON),Z_PSLON(KLON)

!- Outputs Trajectory

!- Inputs Perturbations
!- Outputs Perturbations

!-------------------------------------------------------------------------

!              ------------

INTEGER(KIND=JPIM) :: JL,IPERT,JK1,JK,IKL
REAL(KIND=JPRB) :: ZDX(KLON,2*KLEV+2)
REAL(KIND=JPRB) :: ZAI5(KLON,KLEV+1,KLEV+1,1)      , ZAI(KLON,KLEV+1,KLEV+1,1) 
REAL(KIND=JPRB) :: ZAIC5(KLON,KLEV+1)              , ZAIC(KLON,KLEV+1)
REAL(KIND=JPRB) :: ZUPF5(KLON,KLEV+1,KLEV+1)       
REAL(KIND=JPRB) :: ZDNF5(KLON,KLEV+1,KLEV+1)       
REAL(KIND=JPRB) :: ZEMIW5(KLON)
REAL(KIND=JPRB) :: Z_DF, Z_DA

LOGICAL :: LLLEFT,LLRIGHT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "lwai.intfb.h"
#include "lwaitl.intfb.h"
#include "lwneur.intfb.h"

!     ------------------------------------------------------------------

!          1.   INITIAL TRAJECTORY

IF (LHOOK) CALL DR_HOOK('LWPTL',0,ZHOOK_HANDLE)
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

Z_PGEMU = 0.0_JPRB
Z_PCLON = 1.0_JPRB
Z_PSLON = 0.0_JPRB

! to put correct emissivity, the treatment of the surface upward
! flux should be adapted (would not fit the "ai.Fi" only approach)

ZEMIW5 = 0.99_JPRB

IF (LERADFL2) THEN
  ZUPF5 = 0.0_JPRB
  ZDNF5 = 0.0_JPRB
ENDIF
PFLUX5 = 0.0_JPRB
PFLUC5 = 0.0_JPRB

IF (LERADFL2) THEN
  CALL LWNEUR &
   & ( KIDIA , KFDIA , KLON  , KLEV , KMODE,&
   & PCCO25, PCLDLD5, PCLDLU5,&
   & PCLDLD, PCLDLU,&
   & PDP5  , PDT05  , PEMIR5 , ZEMIW5,&
   & PPMB5 , POZON5 , PTL5,&
   & PAER5 , PTAVE5 , PVIEW5 , PQ5,&
   & Z_PGEMU , Z_PCLON  , Z_PSLON,&
   & ZUPF5 , ZDNF5 &
   & )  

  CALL LWAITL( KIDIA , KFDIA, KLON  , KLEV,&
   & PCLDLD5, PCLDLU5, PCLFR5, ZAI5, ZAIC5,&
   & PCLDLD , PCLDLU , PCLFR , ZAI , ZAIC )  
    
  DO JK = 1,KLEV+1
!upward cloudy sky
    DO JK1 = 1,JK  
      DO JL = KIDIA,KFDIA
        PFLUX5(JL,1,JK) =&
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
         & PFLUX5(JL,2,JK) + ZAI5(JL,JK1,JK,1) * ZDNF5(JL,JK1,JK)  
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
  CALL LWAI( KIDIA , KFDIA, KLON  , KLEV,&
   & PCLDLD5, PCLDLU5, PCLFR5, ZAI5, ZAIC5)  
ENDIF

PEMIT5 = 1.0_JPRB

!          2.   FLUX PERTURBATIONS

!          2.1   LEFT MEMBER    ( Fi * dai )

PFLUX = 0.0_JPRB
PFLUC = 0.0_JPRB

IF (LLLEFT) THEN

  DO JK = 1,KLEV+1 
  
!upward cloudy sky
    DO JK1 = 1,JK                
      DO JL = KIDIA,KFDIA
        Z_DA = ZAI(JL,JK1,JK,1)
        PFLUX(JL,1,JK) = PFLUX(JL,1,JK) + Z_DA * ZUPF5(JL,JK1,JK)
      ENDDO
    ENDDO
!downward clear contribution
    DO JL = KIDIA,KFDIA          
      Z_DA = ZAIC(JL,JK) 
      PFLUX(JL,2,JK) = Z_DA * ZDNF5(JL,1,JK)
    ENDDO
!downward cloudy contribution    
    DO JK1 = JK+1,KLEV+1         
      DO JL = KIDIA,KFDIA
        Z_DA = ZAI(JL,JK1,JK,1) 
        PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + Z_DA * ZDNF5(JL,JK1,JK)
      ENDDO
    ENDDO
  ENDDO

ENDIF

!          1.1   RIGHT MEMBER   ( ai * dFi )

IF (LLRIGHT) THEN

! Fill in zdx array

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
        Z_DF=ABS(PDFSDX(IPERT  ,JK1,JK,1))  &
         & +ABS(PDFSDX(IPERT+1,JK1,JK,1)) &
         & +ABS(PDFSDX(IPERT+2,JK1,JK,1)) &
         & +ABS(PDFSDX(IPERT+3,JK1,JK,1))  
        IF(Z_DF /= 0.0_JPRB)THEN
          DO JL = KIDIA,KFDIA
            Z_DF = PDFSDX(IPERT  ,JK1,JK,1) * ZDX(JL,IPERT  ) &
             & +PDFSDX(IPERT+1,JK1,JK,1) * ZDX(JL,IPERT+1) &
             & +PDFSDX(IPERT+2,JK1,JK,1) * ZDX(JL,IPERT+2) &
             & +PDFSDX(IPERT+3,JK1,JK,1) * ZDX(JL,IPERT+3)  
            PFLUX(JL,1,JK) = PFLUX(JL,1,JK) + ZAI5(JL,JK1,JK,1) * Z_DF
          ENDDO
        ENDIF
      ENDDO
      IF(MOD(KLEV,2) == 0) THEN
        IPERT=2*KLEV+1
        DO JL = KIDIA,KFDIA
          Z_DF = PDFSDX(IPERT  ,JK1,JK,1) * ZDX(JL,IPERT) &
           & +PDFSDX(IPERT+1,JK1,JK,1) * ZDX(JL,IPERT+1)  
          PFLUX(JL,1,JK) = PFLUX(JL,1,JK) + ZAI5(JL,JK1,JK,1) * Z_DF
        ENDDO
      ENDIF
    ENDDO
!downward clear contribution
    DO IPERT = 1, 2*KLEV+2
      DO JL = KIDIA,KFDIA  
        Z_DF = PDFSDX(IPERT,1,JK,2) * ZDX(JL,IPERT)
!       PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + ZAI5(JL,1,JK,1) * DF
        PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + ZAIC5(JL,JK) * Z_DF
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
        Z_DF=ABS(PDFSDX(IPERT  ,JK1,JK,2))  &
         & +ABS(PDFSDX(IPERT+1,JK1,JK,2)) &
         & +ABS(PDFSDX(IPERT+2,JK1,JK,2)) &
         & +ABS(PDFSDX(IPERT+3,JK1,JK,2))  
        IF(Z_DF /= 0.0_JPRB)THEN
          DO JL = KIDIA,KFDIA
            Z_DF = PDFSDX(IPERT  ,JK1,JK,2) * ZDX(JL,IPERT  ) &
             & +PDFSDX(IPERT+1,JK1,JK,2) * ZDX(JL,IPERT+1) &
             & +PDFSDX(IPERT+2,JK1,JK,2) * ZDX(JL,IPERT+2) &
             & +PDFSDX(IPERT+3,JK1,JK,2) * ZDX(JL,IPERT+3)  
            PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + ZAI5(JL,JK1,JK,1) * Z_DF
          ENDDO
        ENDIF
      ENDDO
      IF(MOD(KLEV,2) == 0) THEN
        IPERT=2*KLEV+1
        DO JL = KIDIA,KFDIA
          Z_DF = PDFSDX(IPERT  ,JK1,JK,2) * ZDX(JL,IPERT  ) &
           & +PDFSDX(IPERT+1,JK1,JK,2) * ZDX(JL,IPERT+1)  
          PFLUX(JL,2,JK) = PFLUX(JL,2,JK) + ZAI5(JL,JK1,JK,1) * Z_DF
        ENDDO
      ENDIF
    ENDDO
!clear sky
    DO IPERT = 1, 2*KLEV+2
      DO JL = KIDIA,KFDIA   
        Z_DF = PDFSDX(IPERT,1,JK,1) * ZDX(JL,IPERT)
        PFLUC(JL,1,JK) = PFLUC(JL,1,JK) + Z_DF
        Z_DF = PDFSDX(IPERT,1,JK,2) * ZDX(JL,IPERT)
        PFLUC(JL,2,JK) = PFLUC(JL,2,JK) + Z_DF
      ENDDO
    ENDDO

  ENDDO

ENDIF

PEMIT = 0.0_JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LWPTL',1,ZHOOK_HANDLE)
END SUBROUTINE LWPTL
