      SUBROUTINE HLSNOWMELT(PSNOWAB, PRAINAB,              & ! INPUT AND OUTPUT
     & PT,PTW,PPF,PDZ,PDPF,PQ,PCOV2D,PVSNOW,               & ! INPUT
     & NEWRAIN)                                              ! OUTPUT
!     -----------
!     Purpose:  (*)

!     Parameterization of snow melting used for the RK-condensations scheme.

!     -----------
!     Method:
     
!     Based on the method by Sundqvist. With a modification by using wet bulb temp. 
!     instead of temperature. 
!     Output is the new rain and snow amount. Note that they are also input.
!     newrain is pure output and is the amount of snow that has melt.

!     -----------
!     Author: 
!     K-I Ivarsson, 09-2011                                                         

!     -------------------------------------------------------------------
!     INTERFACE  :  SUBROUTINE 'HLSNOWMELT' IS CALLED 
!     ------------  FROM SUBROUTINE 'HLRKCOND', BUT IT IS POSSIBLE TO USE 
!                   IN OTHER CONDENSATION SCHEMES AS WELL 
!     INPUT-OUTPUT  ARGUMENTS  (ARGUMENTS D'ENTREE/SORTIE)
!     ----------------------------------------------------- 
!     PSNOWAB   : SNOW INTENSITY (KG/MS^2)
!     PRAINAB   : RAIN INTENSITY (KG/MS^2)
       
!     INPUT  ARGUMENTS  (ARGUMENTS D'ENTREE)
!     ----------------------------------------------------- 
!     PT        : TEMPERATURE (K)
!     PTW       : WET BULB TEMPERATURE (K)
!     PPF       : PRESSURE  (PA)
!     PDZ       : LAYER THICKNESS (M)
!     PDPF      : LAYER THICKNESS (PA)
!     PQ        : SPECIFIC HUMIDITY (KG/KG)
!     PCOV2D    : MAX CLOUD COVER OVER GRIDSQUARE (FRACTION)

!     OUTPUT  ARGUMENTS  (ARGUMENTS D'SORTIE)
!     ----------------------------------------------------- 
!     NEWRAIN  : SNOW MELTING TO RAIN AS INTENSITY (KG/MS^2)

!     WORK  VARIABLES  :
!     ----------------------------------------------------- 
!     ZTIW,ZHLTIWMX: WET BULB. TEMPERATURE (K)
!     ZFALLTIME : THE TIME FOR PRECIPITATION TO FALL TROUGH A MODEL LAYER (S)
!     ZNEWSNOW     : SNOW INTENSITY AFTER MELTING (KG/MS^2)
!     ZQX          : SATURATION SPEC HUM. OF WATER VAPOR OVER ICE (NOT USED)

!     1. DECLARATIONS. 
!     ==================================================================

!     1.1 MODULES USED
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY  : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RG        ,RDT      ,RD       ,&
 & RV       ,RGAMD    ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
 & RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
 & RALPD    ,RBETD    ,RMD      ,RMV      ,RCPD
USE YOMPHY0  , ONLY : RSMDTX, RDTFAC
USE YOMPHY2  , ONLY : TSPHY
USE YOMLUN    ,ONLY : NULOUT

!---------------------------------------------------------------------
!1.2 ARGUMENT DECLARATIONS

!  INPUT-OUPUT ARGUMENTS :
IMPLICIT NONE
REAL(KIND=JPRB) ,  INTENT(INOUT)     ::  PSNOWAB,PRAINAB
!  INPUT ARGUMENTS :
REAL(KIND=JPRB) ,  INTENT(IN)        ::  PT,PTW,PPF,PDZ,PDPF,PQ,&
& PCOV2D,PVSNOW
!  OUTPUT ARGUMENTS :
REAL(KIND=JPRB) ,  INTENT(OUT)       ::  NEWRAIN
!  WORKING VARIBLES : 
REAL(KIND=JPRB) ::  ZFALLTIME,ZNEWSNOW,ZQX,ZKMELT
!  EXTERNAL FUNCTION:
REAL(KIND=JPRB) :: HLTIWMX
REAL(KIND=JPRB)    ::  ZHOOK_HANDLE
IF(LHOOK) CALL DR_HOOK('HLSNOWMELT',0,ZHOOK_HANDLE)

 ZKMELT=2.E-4_JPRB 
 NEWRAIN=0._JPRB

      IF(PSNOWAB > 0._JPRB .AND.PTW > RTT.AND.PT > RTT)THEN  

         ZFALLTIME = MIN(PDZ/PVSNOW,TSPHY)

         ZNEWSNOW = SQRT(MAX(0._JPRB,PSNOWAB)) -                 & 
     &        0.5_JPRB*ZKMELT*(PTW-RTT)*SQRT(PVSNOW)*            &
     &        SQRT(MAX(0.1_JPRB,PCOV2D))*                        &
     &        ZFALLTIME

         ZNEWSNOW = (MAX(0._JPRB,ZNEWSNOW))**2
!     Avoid melting below freezing:
         ZNEWSNOW = MAX (ZNEWSNOW,                                         &
     &        PSNOWAB -                                                    &
     &        PDPF / RG*(PT-RTT)*RCPD/(RLSTT-RLVTT)/ TSPHY)
 

!     Final result
         NEWRAIN = PSNOWAB - ZNEWSNOW
         PRAINAB = PRAINAB + NEWRAIN
         PSNOWAB = ZNEWSNOW 

      ENDIF
 IF(LHOOK) CALL DR_HOOK('HLSNOWMELT',1,ZHOOK_HANDLE)
      END SUBROUTINE HLSNOWMELT
