SUBROUTINE DIAG_CLOUDS&
 & ( YDECUMF,KIDIA,  KFDIA,  KLON,   KLEV,   LDIAG_CL,&
 &   LDCUM,  KCBOT,  KCTOP,  PAP,    PGEO,   PGEOH,&   
 &   PT,     PQ,     PL,     PI,     PA,&
 &   PFPLCL, PFPLCN, PFPLSL, PFPLSN,&
 &   PRAINFRAC_TOPRFZ, P2T,&
 &   PCBASE, PCBASEA,PCTOPC, P0DEGL, PCONVIND,&
 &   PPRECTYPE, PFZRA, PZTWETB)

!    P.BECHTOLD AND RICHARD FORBES    E.C.M.W.F.     02/2010

!    PURPOSE
!    -------

!    TO PROVIDE DIAGNOSTICS FOR CLOUD BASE
!    AND ZERO DEGREE LEVEL AND PRECIPITATION TYPE

!    INTERFACE
!    ---------
!    THIS ROUTINE IS CALLED FROM *CALLPAR*.

!    METHOD.
!    --------
!    CLOUD BASE COMPUTATIONS TAKE INTO ACCOUNT "STRATIFORM" AND
!    CONVECTIVE CLOUD BASE
!    ZERO DEGREE LEVEL DETERMINATIONSEARCHES FOR FIRST SWAP FROM POSITIVE
!    TO NEGATIVE TEMPERATURES, CORRESPONDING HEIGHT IS SET TO MID-LEVEL VALUE

!    CLOUD BASE AND ZERO DEGREE LEVEL ARE GIVEN IN (M) ABOVE GROUND

!    PARAMETER     DESCRIPTION                                   UNITS 
!    ---------     -----------                                   ----- 
!    INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (LOGICAL):

!    *LDIAG_CL*     DO MOST COMPUTATIONS (APART FROM PRECIP DIAGNOSTICS) ONLY AT 
!                   TIME INTERVALS AS DEFINED IN CALLPAR
!    *LDCUM*        CONVECTION FLAG

 
!     INPUT PARAMETERS (REAL)

!    *PAP*          PRESSURE                                       PA
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PT*           TEMPERATURE                                    K
!    *PQ*           SPECIFIC HUMIDITY                             KG/KG
!    *PL*           LIQUID WATER CONTENT                          KG/KG
!    *PI*           ICE WATER CONTENT                             KG/KG
!    *PA*           CLOUD FRACTION                                (0-1)
!    *PFPLCL*       CONVECTIVE LIQUID PRECIPITATION FLUX          KG/M2/S
!    *PFPLCN*       CONVECTIVE SNOW FLUX                          KG/M2/S
!    *PFPLSL*       RESOLVED LIQUID PRECIPITATION FLUX            KG/M2/S
!    *PFPLSN*       RESOLVED SNOW FLUX                            KG/M2/S
!    *PRAINFRAC_TOPRFZ* RAIN FRACTION AT TOP OF FREEZING LAYER
!    *P2T*          2M TEMPERATURE                                  K

!    OUTPUT PARAMETERS (REAL) 

!    *PCBASE*      CLOUD BASE HEIGHT                                M
!    *PCBASEA*     CLOUD BASE FOR AVIATION (5 OCTA CC REQUIRED)     M
!    *PTOPC*       CLOUD TOP HEIGHT CONVECTIVE                      M


!    *P0DEGL*      0 DEGREE CELSIUS LEVEL                           M 
!    *PCONVIND*    CONVECTIVE INDICES                             deg C 
!    *PPRECTYPE*   PRECIPITATION TYPE
!    *PFZRA*       ACCUMULATED FREEZING RAIN FLUX                 KG/M2
!    *PZTWETB*     HEIGHT OF 0 and 1C WET BULB TEMPERATURE          M

!          MODIFICATIONS
!          -------------
!    06/2011: Add convective Indices (Total Totals, K-Index) P.BECHTOLD
!    R.Forbes 01-Mar-2014 Added precipitation type
!    R.Forbes 10-Jan-2015 Added freezing rain FZRA  and Precipitation type
!    P.Bechtold 10-Nov-2015 Added convective cloud top, cloud base aviation
!                           height of 0,1C wet bulb T as in cloudsc.F90

!----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RG, RTT, RETV, RLVTT, RLSTT
USE YOETHF   , ONLY : R2ES, R3LES, R3IES, R4LES, R4IES, R5LES, R5IES, &
 & R5ALVCP, R5ALSCP, RALVDCP, RALSDCP, RALFDCP, RTWAT, RTICE, RTICECU, &
 & RTWAT_RTICE_R, RTWAT_RTICECU_R
USE YOECUMF  , ONLY : TECUMF

IMPLICIT NONE

TYPE(TECUMF)      ,INTENT(INOUT) :: YDECUMF
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 

INTEGER(KIND=JPIM),INTENT(IN)    :: KCBOT(KLON)
INTEGER(KIND=JPIM),INTENT(IN)    :: KCTOP(KLON)

LOGICAL,           INTENT(IN)    :: LDIAG_CL
LOGICAL,           INTENT(IN)    :: LDCUM(KLON)

REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PA(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCL(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCN(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLSL(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLSN(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRAINFRAC_TOPRFZ(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P2T(KLON) 

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCBASE(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCBASEA(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTOPC(KLON)

REAL(KIND=JPRB)   ,INTENT(OUT)   :: P0DEGL(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCONVIND(KLON,2) 

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPRECTYPE(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFZRA(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZTWETB(KLON,2) 

LOGICAL :: LLSTB(KLON,2)
INTEGER(KIND=JPIM) :: JL, JK, IC0L(KLON)
REAL(KIND=JPRB) ::     ZRG, ZBASEC(KLON), ZBASES(KLON),&
                     & ZA, ZTD8, ZTD7, ZP, ZDZ
! Rain fraction and freezing rain variables
REAL(KIND=JPRB)    :: ZRAIN, ZSNOW, ZTOT, ZRAINFRAC_SFC

! Numerical fit to wet bulb temperature
REAL(KIND=JPRB),PARAMETER :: ZTW1 = 1329.31_JPRB
REAL(KIND=JPRB),PARAMETER :: ZTW2 = 0.0074615_JPRB
REAL(KIND=JPRB),PARAMETER :: ZTW3 = 0.85E5_JPRB
REAL(KIND=JPRB),PARAMETER :: ZTW4 = 40.637_JPRB
REAL(KIND=JPRB),PARAMETER :: ZTW5 = 275.0_JPRB
REAL(KIND=JPRB)           :: ZTWETB(KLON,KLEV+1), ZALFA, ZQSICE, ZSUBSAT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttre.func.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIAG_CLOUDS',0,ZHOOK_HANDLE)
ASSOCIATE(NJKT2=>YDECUMF%NJKT2, NJKT4=>YDECUMF%NJKT4, NJKT5=>YDECUMF%NJKT5, &
 & NJKT6=>YDECUMF%NJKT6, RBASE0=>YDECUMF%RBASE0)
ZRG=1.0_JPRB/RG

! Initialisations
DO JL=KIDIA,KFDIA
  PCBASE(JL)=RBASE0
  PCBASEA(JL)=RBASE0
  PCTOPC(JL)=RBASE0

  ZBASEC(JL)=RBASE0 ! convective cloud base
  ZBASES(JL)=RBASE0 ! "stratiform" or cloud scheme based cloud base
  P0DEGL(JL)=0.0_JPRB
  PCONVIND(JL,:)=0.0_JPRB
  ! Default precipitation type this timestep
  PPRECTYPE(JL) = 0.0_JPRB
  ! Default freezing rain accumulation this timestep 
  PFZRA(JL) = 0.0_JPRB
  PZTWETB(JL,:) = 0.0_JPRB   
ENDDO

!apart from precip diagnostics do computation only every hour

IF(LDIAG_CL) THEN

  ! Convective Cloud Base + Initialisations
  DO JL=KIDIA,KFDIA
    LLSTB(JL,:)=.TRUE.
    IC0L(JL)=0
    IF (LDCUM(JL)) THEN
      JK=KCBOT(JL)
      ZBASEC(JL)=PGEOH(JL,JK)*ZRG
      JK=KCTOP(JL)
      PCTOPC(JL)=PGEOH(JL,JK)*ZRG
    ENDIF
  ENDDO
  
  ! Vertical Search loop 
  DO JK=KLEV-1,NJKT2,-1
  ! cloud base defined by liquid water/cloud fraction criterion
    DO JL=KIDIA,KFDIA
      IF(LLSTB(JL,1)) THEN
         IF(PA(JL,JK)>1.E-2_JPRB.AND.(PL(JL,JK)+PI(JL,JK))>1.E-6_JPRB) THEN
           ZBASES(JL)=PGEO(JL,JK)*ZRG
           LLSTB(JL,1)=.FALSE.
         ENDIF
      ENDIF
    ENDDO
  ! cloud base aviation, requiring 5 Octa cloud cover
    DO JL=KIDIA,KFDIA
      IF(LLSTB(JL,2)) THEN
         IF(PA(JL,JK)>5.E-1_JPRB) THEN
           PCBASEA(JL)=PGEO(JL,JK)*ZRG
           LLSTB(JL,2)=.FALSE.
         ENDIF
      ENDIF
    ENDDO
  
  ! zero degree level, exact zero crossing
    DO JL=KIDIA,KFDIA
      IF(IC0L(JL)<2) THEN
         IF(PT(JL,JK+1)>RTT.AND.PT(JL,JK)<=RTT) THEN
           ZDZ=(RTT-PT(JL,JK+1))*(PGEO(JL,JK)-PGEO(JL,JK+1))/MIN(-1.E-8_JPRB,PT(JL,JK)-PT(JL,JK+1))
           P0DEGL(JL)=(PGEO(JL,JK+1)+ZDZ)*ZRG
          !P0DEGL(JL)=0.5_JPRB*(PGEOH(JL,JK+1)+PGEOH(JL,JK))*ZRG
           IC0L(JL)=IC0L(JL)+1
         ENDIF
      ENDIF
    ENDDO
  ENDDO
  
  
  DO JL=KIDIA,KFDIA
    PCBASE(JL)=ZBASES(JL)
    IF(ZBASEC(JL)<RBASE0.AND.ZBASES(JL)<RBASE0) PCBASE(JL)=MIN(ZBASEC(JL),ZBASES(JL))
  ENDDO
  
  ! Convective Indices
  ZP=1.0_JPRB/R2ES
  DO JL=KIDIA,KFDIA
  ! Total Totals Index =T850+Td850-2*T500
    ZA=LOG(MAX(1.E-9_JPRB,PQ(JL,NJKT4))*PAP(JL,NJKT4)*ZP)
    ZTD8=(R4LES*ZA-R3LES*RTT)/(ZA-R3LES)
    PCONVIND(JL,1)=PT(JL,NJKT4)+ZTD8-2*PT(JL,NJKT5)
  ! K Index =T850-T500+Td850-(T700-Td700)
    ZA=LOG(MAX(1.E-9_JPRB,PQ(JL,NJKT6))*PAP(JL,NJKT6)*ZP)
    ZTD7=(R4LES*ZA-R3LES*RTT)/(ZA-R3LES)
    PCONVIND(JL,2)=PT(JL,NJKT4)-PT(JL,NJKT5)+ZTD8-PT(JL,NJKT6)+ZTD7-RTT
    IC0L(JL)=0
  ENDDO

  !Wet bulb temperature C exact crossing
  DO JK=KLEV,1,-1
    DO JL=KIDIA,KFDIA
      IF(PAP(JL,JK)>60.E2_JPRB.AND.IC0L(JL)<2) THEN
        !---------------------------------------------
        ! ice saturation T<273K
        ! liquid water saturation for T>273K 
        !---------------------------------------------
        ZALFA=FOEDELTA(PT(JL,JK))
        ZQSICE=MIN((ZALFA*FOEELIQ(PT(JL,JK))+&
          &  (1.0_JPRB-ZALFA)*FOEEICE(PT(JL,JK)))/PAP(JL,JK),0.5_JPRB)
        ZQSICE=ZQSICE/(1.0_JPRB-RETV*ZQSICE)
        ZSUBSAT = MAX(ZQSICE-PQ(JL,JK),0.0_JPRB)       
        ZTWETB(JL,JK)=PT(JL,JK)-ZSUBSAT*(ZTW1+ZTW2*(PAP(JL,JK)-ZTW3)-ZTW4*(PT(JL,JK)-ZTW5))-RTT
        IF(JK<KLEV.AND.ZTWETB(JL,JK+1)>0.0_JPRB.AND.ZTWETB(JL,JK)<=0.0_JPRB) THEN
          ZDZ=(0.0_JPRB-ZTWETB(JL,JK+1))*(PGEO(JL,JK)-PGEO(JL,JK+1))/&
                                        &MIN(-1.E-8_JPRB,ZTWETB(JL,JK)-ZTWETB(JL,JK+1))
          PZTWETB(JL,1)=(PGEO(JL,JK+1)+ZDZ)*ZRG
         !PZTWETB(JL,1)=PGEOH(JL,JK)*ZRG
          IC0L(JL)=IC0L(JL)+1
        ENDIF
        IF(JK<KLEV.AND.ZTWETB(JL,JK+1)>1.0_JPRB.AND.ZTWETB(JL,JK)<=1.0_JPRB) THEN
          ZDZ=(1.0_JPRB-ZTWETB(JL,JK+1))*(PGEO(JL,JK)-PGEO(JL,JK+1))/&
                                        &MIN(-1.E-8_JPRB,ZTWETB(JL,JK)-ZTWETB(JL,JK+1))
          PZTWETB(JL,2)=(PGEO(JL,JK+1)+ZDZ)*ZRG
         !PZTWETB(JL,2)=PGEOH(JL,JK)*ZRG
        ENDIF
      ENDIF
    ENDDO
  ENDDO

ENDIF
!-------------------------------------------------------------------------------
!*         2.  Diagnose surface precipitation type and accumulate freezing rain
!-------------------------------------------------------------------------------
! WMO code table (4.201) for precipitation type
! 0 Reserved
! 1 Rain
! 2 Thunderstorm
! 3 Freezing Rain
! 4 Mixed/Ice
! 5 Snow
! 6 Wet snow
! 7 Melting snow (sleet)
! 8 Ice pellets

DO JL=KIDIA,KFDIA
  ZRAIN = PFPLCL(JL,KLEV+1) + PFPLSL(JL,KLEV+1)
  ZSNOW = PFPLCN(JL,KLEV+1) + PFPLSN(JL,KLEV+1)
  ZTOT  = ZRAIN + ZSNOW

  IF (ZTOT > 1.E-10_JPRB) THEN   ! If there is precipitation
    ZRAINFRAC_SFC = ZRAIN/ZTOT

    ! If 2m T above freezing (dry bulb at the moment although should use wet bulb)
    IF (P2T(JL) > RTT) THEN
    
      IF (ZRAINFRAC_SFC > 0.8_JPRB) THEN
        PPRECTYPE(JL) = 1._JPRB  ! Rain
      ELSEIF (ZRAINFRAC_SFC > 0.2_JPRB .AND. ZRAINFRAC_SFC  <=0.8_JPRB) THEN
        PPRECTYPE(JL) = 7._JPRB  ! Melting snow (sleet)
      ELSEIF (ZRAINFRAC_SFC <= 0.2_JPRB) THEN
        PPRECTYPE(JL) = 6._JPRB  ! Wet snow
      ELSEIF (ZRAINFRAC_SFC <= 0.01_JPRB) THEN
        PPRECTYPE(JL) = 5._JPRB  ! Dry snow
      ENDIF
    
    ! T below freezing
    ELSE

      IF (ZRAINFRAC_SFC <= 0.2_JPRB) THEN
        PPRECTYPE(JL) = 5._JPRB  ! Dry snow
      ELSEIF (ZRAINFRAC_SFC > 0.2 .AND. PRAINFRAC_TOPRFZ(JL) > 0.8_JPRB) THEN
        PPRECTYPE(JL) = 3._JPRB  ! Freezing rain 
        PFZRA(JL)     = ZRAIN    ! Freezing rain rate 
      ELSEIF (ZRAINFRAC_SFC > 0.2 .AND. PRAINFRAC_TOPRFZ(JL) <= 0.8_JPRB) THEN
        PPRECTYPE(JL) = 8._JPRB  ! Ice pellets
      ENDIF    

    ENDIF
  ENDIF
ENDDO

!-----------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('DIAG_CLOUDS',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_CLOUDS
