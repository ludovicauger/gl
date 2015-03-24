SUBROUTINE JACOBIAN_PEAK( &
&    K__SENSOR,     &
&    K__NCHANS,     &
&    K__CHANID,     &
&    K__LEVELS,     &
&    P__TAU,        &
&    P__PRESF,      &
&    P__PEAKP,      &
&    K__PEAKL)           

!*** *JACOBIAN PEAK* - Jacobian peak estimation 

!    AUTHOR: Tony McNally      DATE : 30-09-2010

!    PURPOSE.
!    -------
!    calculate jacobian peak from derrivative of transmittance (over cast radiance proxy)

!**  INTERFACE.
!    ---------
!**  *CALL* * CLOUD_ESTIMATE( )* (FROM HRETR)
!    WHERE K__SENSOR      : Satellite sensor (AIRS/IASI/CrIS)
!          K__NCHANS      : Number of channels
!          K__CHANID      : Channel indicies of input channels
!          P__TAU         : tranmittance to space for each level (from RTTOV)
!          P__PEAKP        : peak pressure
!          K__PEAKL        : model level of peak pressure

!**  EXTERNALS
!    ---------

!    MODIFICATIONS
!    -------------
!    NONE
!*   ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMANCS  , ONLY : RMDI 

IMPLICIT NONE

!* 0.1 Global arrays
INTEGER(KIND=JPIM),INTENT(IN)    :: K__NCHANS ! no. of channels 
INTEGER(KIND=JPIM),INTENT(IN)    :: K__SENSOR ! sensor
INTEGER(KIND=JPIM),INTENT(IN)    :: K__CHANID(K__NCHANS)  ! Channel IDs
INTEGER(KIND=JPIM),INTENT(IN)    :: K__LEVELS  ! number of levels corresponding to overcast rads
REAL(KIND=JPRB)   ,INTENT(IN)    :: P__TAU(K__NCHANS,K__LEVELS)  ! overcast rad at each level
REAL(KIND=JPRB)   ,INTENT(IN)    :: P__PRESF(K__LEVELS)  ! pressures of model levelsl
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P__PEAKP(K__NCHANS,2)  ! peak pressure                     
INTEGER(KIND=JPIM)   ,INTENT(OUT)   :: K__PEAKL(K__NCHANS,2)  ! model level of peak pressure                     

!* 0.2 local variables
INTEGER(KIND=JPIM) :: ICH,ILEV,ILH_SAVE,IL_SAVE

REAL(KIND=JPRB) :: ZHOOK_HANDLE,ZMAX,ZDELTA_TAU,ZDELTA_P,Z_P

IF (LHOOK) CALL DR_HOOK('JACOBIAN_PEAK',0,ZHOOK_HANDLE)

  DO ICH = 1, K__NCHANS

    IF (ABS( K__CHANID(ICH) ) < 10000) THEN

      ! Initialise for safety
      IL_SAVE  = K__LEVELS-1
      ILH_SAVE = K__LEVELS-1

      ZMAX = 0.0_JPRB
      DO ILEV = 2, K__LEVELS-1
        ZDELTA_TAU = MIN( 110000.0_JPRB, MAX (  0.0_JPRB, ABS(P__TAU(ICH,ILEV-1) - P__TAU(ICH,ILEV+1) ) ) ) 
        ZDELTA_P   = MIN( 110000.0_JPRB, MAX (100.0_JPRB, ABS(P__PRESF(ILEV-1) - P__PRESF(ILEV+1) ) ) )
        Z_P        = MIN( 110000.0_JPRB, MAX (100.0_JPRB, P__PRESF(ILEV)) )
        IF (ZDELTA_TAU * Z_P / ZDELTA_P > ZMAX ) THEN
          ZMAX = ZDELTA_TAU * Z_P / ZDELTA_P
          IL_SAVE = ILEV
        ENDIF
      ENDDO

      DO ILEV = 2, K__LEVELS-1
        ZDELTA_TAU = MIN( 110000.0_JPRB, MAX (  0.0_JPRB, ABS(P__TAU(ICH,ILEV-1) - P__TAU(ICH,ILEV+1) ) ) )
        ZDELTA_P   = MIN( 110000.0_JPRB, MAX (100.0_JPRB, ABS(P__PRESF(ILEV-1) - P__PRESF(ILEV+1) ) ) )
        Z_P        = MIN( 110000.0_JPRB, MAX (100.0_JPRB, P__PRESF(ILEV)) )
        IF (ZDELTA_TAU * Z_P / ZDELTA_P > 0.5_JPRB*ZMAX ) THEN
          ILH_SAVE = ILEV
        ENDIF
      ENDDO

      K__PEAKL(ICH,1) =  IL_SAVE
      P__PEAKP(ICH,1) =  P__PRESF(IL_SAVE)
      K__PEAKL(ICH,2) =  ILH_SAVE - IL_SAVE
      P__PEAKP(ICH,2) =  ABS(P__PRESF(ILH_SAVE) - P__PRESF(IL_SAVE) )

    ELSE 

      K__PEAKL(ICH,1) =  RMDI        
      P__PEAKP(ICH,1) =  RMDI                                                                   
      K__PEAKL(ICH,2) =  RMDI                                                                   
      P__PEAKP(ICH,2) =  RMDI                                                                   

    ENDIF 

  ENDDO

IF (LHOOK) CALL DR_HOOK('JACOBIAN_PEAK',1,ZHOOK_HANDLE)

END SUBROUTINE JACOBIAN_PEAK
