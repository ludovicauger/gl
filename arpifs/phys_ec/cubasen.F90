SUBROUTINE CUBASEN &
   &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
   &, PTENH,    PQENH,    PGEOH,    PAPH &
   &, PQHFL,    PAHFS,    PSSTRU,   PSSTRV,   PWN  &
   &, PTEN,     PQEN,     PGEO &
   &, PUEN,     PVEN   &
   &, PTU,      PQU,      PLU,      PUU,      PVU ,  PWUBASE &
   &, KLAB,     LDCUM,    LDSC,     KCBOT,    KBOTSC &
   &, KCTOP,    KDPL,     PCAPE  )

!          THIS ROUTINE CALCULATES CLOUD BASE FIELDS
!          CLOUD BASE HEIGHT AND CLOUD TOP HEIGHT

!          A. Pier Siebesma   KNMI ********      
!          modified C Jakob (ECMWF) (01/2001) 
!          modified P Bechtold (ECMWF) (08/2002) 
!          (include cycling over levels to find unstable departure/base level+
!           mixed layer properties +w Trigger)

!          PURPOSE.
!          --------
!          TO PRODUCE CLOUD BASE AND CLOUD TOP VALUES FOR CU-PARAMETRIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTR*.
!          INPUT ARE ENVIRONM. VALUES OF T,Q,P,PHI AT HALF LEVELS.
!          IT RETURNS CLOUD FIELDS VALUES AND FLAGS AS FOLLOWS;
!                 KLAB=0 FOR STABLE LAYERS
!                 KLAB=1 FOR SUBCLOUD LEVELS
!                 KLAB=2 FOR CLOUD LEVELS LEVEL

!          METHOD.
!          --------
!          LIFT SURFACE AIR DRY-ADIABATICALLY TO CLOUD TOP
!          (ENTRAINING PLUME, WITH ENTRAINMENT PROPORTIONAL TO (1/Z))

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (REAL):

! not used at the moment because we want to use linear intepolation
! for fields on the half levels.
!
!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS           K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS      KG/KG
!
!    *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                            W/M2
!    *PSSTRU*       KINEMATIC surface U-MOMENTUM FLUX             (M/S)^2
!    *PSSTRV*       KINEMATIC surface V-MOMENTUM FLUX             (M/S)^2
!    *PWN*          NORMALIZED LARGE-SCALE VERTICAL VELOCITY      (M/S)
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS             PA
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                            W/M2

!    UPDATED PARAMETERS (REAL):

!    *PTU*          TEMPERATURE IN UPDRAFTS                         K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                    KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS              KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                         M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                         M/S

!    UPDATED PARAMETERS (INTEGER):

!    *KLAB*         FLAG KLAB=1 FOR SUBCLOUD LEVELS
!                        KLAB=2 FOR CLOUD LEVELS

!    OUTPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDSC*         FLAG: .TRUE. IF BL-CLOUDS EXIST

!    OUTPUT PARAMETERS (INTEGER):

!    *KCBOT*       CLOUD BASE LEVEL !    
!    *KCTOP*       CLOUD TOP LEVEL = HEIGHEST HALF LEVEL 
!                  WITH A NON-ZERO CLOUD UPDRAFT.
!    *KBOTSC*      CLOUD BASE LEVEL OF BL-CLOUDS
!    *KDPL*        DEPARTURE LEVEL
!    *PCAPE*       PSEUDOADIABATIQUE max CAPE (J/KG)


!          EXTERNALS
!          ---------
!          *CUADJTQ* FOR ADJUSTING T AND Q DUE TO CONDENSATION IN ASCENT

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
!             02-11-02 : Use fixed last possible departure level and 
!                        last updraft computation level for bit-reproducibility
!                              D.Salmond &  J. Hague
!----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RCPD     ,RETV, RD, RG,&
            &RLVTT    ,RLSTT    ,RTT
USE YOEVDF   , ONLY : RKAP   , REPUST   
USE YOECUMF  , ONLY : LMFDUDV, NJKT1, NJKT2
USE YOECLDP  , ONLY : RLMIN
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RALFDCP  ,RTWAT    ,RTBER    ,&
            &RTBERCU  ,RTICE    ,RTICECU  ,&
            &RTWAT_RTICECU_R    ,RTWAT_RTICE_R


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA

REAL_B ::     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),&
             &PTEN(KLON,KLEV),        PQEN(KLON,KLEV) ,&
             &PGEO(KLON,KLEV),&
             &PUEN(KLON,KLEV),        PVEN(KLON,KLEV),&
             &PUU(KLON,KLEV),         PVU(KLON,KLEV) ,&
             &PLU (KLON,KLEV),        PQU (KLON,KLEV),&
             &PTU (KLON,KLEV),        PWN(KLON,KLEV),&
             &PGEOH(KLON,KLEV+1),     PAPH(KLON,KLEV+1) ,&
             &PQHFL(KLON,KLEV+1),     PAHFS(KLON,KLEV+1),&
             &PSSTRU(KLON),           PSSTRV(KLON),&
             &PWUBASE(KLON),          PCAPE(KLON)

INTEGER_M ::  KLAB(KLON,KLEV),        KCTOP(KLON),&
              KCBOT(KLON),            KBOTSC(KLON),&
              KDPL(KLON)

INTEGER_M ::  ICTOP(KLON),            ICBOT(KLON),&
             &IBOTSC(KLON),           ILAB(KLON,KLEV),&
             &IDPL(KLON)

LOGICAL   ::  LDCUM(KLON),            LDSC(KLON),&
             &LLDONE(KLON)


!             LOCAL STORAGE
!             ----- -------

LOGICAL ::     LLFLAG(KLON),    LDBASE(KLON),&
             & LLGO_ON(KLON),   LDFLUX,&
             & LLDEEP(KLON),    LLDCUM(KLON),& !*UPG PB
             & LLDSC(KLON),     LLFIRST(KLON)



!     LOCAL INTEGER SCALARS
INTEGER_M :: ICALL, IK, IKB, IS, JK, JL, JKK, JKT1, JKT2, JKT, JKB !*UPG PB

!     LOCAL REAL FIELDS
REAL_B    :: ZS(KLON,KLEV),&
            &ZSENH(KLON,KLEV+1),&
            &ZQENH(KLON,KLEV+1),&
            &ZSUH (KLON,KLEV),&
            &ZWU2H(KLON,KLEV),&
            &ZBUOH(KLON,KLEV)
REAL_B :: ZQOLD(KLON),ZPH(KLON)
REAL_B :: ZMIX(KLON)
REAL_B :: ZDZ(KLON),zcbase(klon)

REAL_B ::    ZLU(KLON,KLEV),   ZQU(KLON,KLEV),&
            &ZTU(KLON,KLEV), &
            &ZUU(KLON,KLEV),   ZVU(KLON,KLEV)

REAL_B :: ZCAPE(KLON,KLEV) ! local for CAPE at every departure level




REAL_B :: ZBUOF, ZZ, ZC1, ZC2, ZEPSADD
REAL_B :: ZRHO      ! DENSITY AT SURFACE (KG/M^3) 
REAL_B :: ZUST      ! U_STAR (M/S)
REAL_B :: ZKHVFL    ! SURFACE BUOYANCY FLUX (K M/S)
REAL_B :: ZWS       ! SIGMA_W            AT LOWEST MODEL HALFLEVEL (M/S)
REAL_B :: ZQEXC     ! HUMIDITY    EXCESS AT LOWEST MODEL HALFLEVEL (#)
REAL_B :: ZTEXC     ! TEMPERATURE EXCESS AT LOWEST MODEL HALFLEVEL (K)
REAL_B :: ZEPS      ! FRACTIONAL ENTRAINMENT RATE   [M^-1]
REAL_B :: ZTVENH    ! ENVIRONMENT VIRTUAL TEMPERATURE AT HALF LEVELS (K)  
REAL_B :: ZTVUH     ! UPDRAFT VIRTUAL TEMPERATURE AT HALF LEVELS     (K)
REAL_B :: ZLGLAC    ! UPDRAFT LIQUID WATER FROZEN IN ONE LAYER
REAL_B :: zqsu, ZCOR, zdq, zalfaw, zfacw, zfaci, zfac,&
         & zesdp, zdqsdt, zdtdp, zdp,zpdifftop,zpdiffbot,ZSF,ZQF,zaw,zbw,&
         & zwsign
REAL_B :: ZTVEN1, ZTVEN2, ZTVU1, ZTVU2 ! pseudoadiabatique T_v
REAL_B :: ZDTVTRIG(KLON),ZTVENBASE,ZTVUBASE,ZTVENDPL ! virtual temperatures
REAL_B :: ZWORK1, ZWORK2! work arrays for T and w perturbations
#include "fcttre.h"

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!                  -------------------------------
!----------------------------------------------------------------------
!
ZC2    = 0.55_JPRB
ZAW    = 1.0_JPRB
ZBW    = 1.0_JPRB
ZEPSADD= 1E-4

DO JL=KIDIA,KFDIA
  PWUBASE(JL)=_ZERO_
  LLGO_ON(JL)=.TRUE.
  LLFIRST(JL)=.TRUE.
  KDPL(JL)=KLEV
ENDDO

! Set last possible departure level and last updraft computation level
! NOT Bit-reproducible
!DO JK=KLEV+1,2,-1
!  IF((PAPH(KIDIA,KLEV+1)-PAPH(KIDIA,JK)) < 350.E2_JPRB ) JKT1=JK
!  IF(PAPH(KIDIA,JK) > 60.E2_JPRB ) JKT2=JK
!END DO

JKT1=NJKT1
JKT2=NJKT2

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZTU(JL,JK) = PTU(JL,JK)
    ZQU(JL,JK) = PQU(JL,JK)
    ZLU(JL,JK) = PLU(JL,JK)
    ZUU(JL,JK) = PUU(JL,JK)
    ZVU(JL,JK) = PVU(JL,JK)
    ILAB(JL,JK)= KLAB(JL,JK)
    ZCAPE(JL,JK)= _ZERO_
  ENDDO
ENDDO
!
!----------------------------------------------------------------------
!       -----------------------------------------------------------
!       1.1  PREPARE FIELDS ON HALF LEVELS BY LINEAR INTERPOLATION
!             OF SPECIFIC HUMIDITY AND STATIC ENERGY
!       -----------------------------------------------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZWU2H(JL,JK)=_ZERO_
    ZS   (JL,JK) = RCPD*PTEN(JL,JK) + PGEO(JL,JK)

    ZQENH(JL,JK) = PQENH(JL,JK)
    ZSENH(JL,JK) = RCPD*PTENH(JL,JK)+PGEOH(JL,JK)
  ENDDO
ENDDO

!
DO JKK=KLEV,JKT1,-1 ! Big external loop for level testing:
                    ! find first departure level that produces deepest cloud top
                    ! or take surface level for shallow convection and Sc
   !
   !        ---------------------------------------------------------
   !        1.2    INITIALISE FIELDS AT DEPARTURE HALF MODEL LEVEL
   !        ---------------------------------------------------------
   !
   DO JL=KIDIA,KFDIA
    IF (LLGO_ON(JL)) THEN
     IDPL(JL)    =JKK         ! departure level
     ICBOT  (JL) =JKK         ! cloud base level for convection, (-1 if not found)
     IBOTSC (JL) =KLEV-1      ! sc    base level for sc-clouds , (-1 if not found)
     ICTOP(JL)   =KLEV-1      ! cloud top for convection (-1 if not found)
     LLDCUM  (JL)  =.FALSE.! on exit: true if cloudbase=found
     LLDSC   (JL)  =.FALSE.! on exit: true if cloudbase=found
     LDBASE(JL)   =.FALSE. ! on exit: true if cloudbase=found
     ZDTVTRIG(JL) =_ZERO_
     
     ZUU(JL,JKK) =PUEN(JL,JKK)*(PAPH(JL,JKK+1)-PAPH(JL,JKK))
     ZVU(JL,JKK) =PVEN(JL,JKK)*(PAPH(JL,JKK+1)-PAPH(JL,JKK))
     ZRHO  = PAPH(JL,JKK+1)/(RD*(PTEN(JL,JKK)*(1.+RETV*PQEN(JL,JKK))))
   ! ZUST  = MAX(SQRT(PSSTRU(JL)**2 + PSSTRV(JL)**2),REPUST)
     ZUST  = .1_JPRB
     ZKHVFL  = (PAHFS(JL,JKK+1)/RCPD+&
      &  RETV*PTEN(JL,JKK)*PQHFL(JL,JKK+1)&
      &  )/ZRHO
     ZWS=ZUST**3._JPRB- 1.5_JPRB*RKAP*ZKHVFL*PGEOH(JL,KLEV)/PTEN(JL,KLEV)
     ZWSIGN=SIGN(_ONE_,ZWS)
     ZWS=1.2_JPRB*ABS(ZWS)**.3333_JPRB
     ZWSIGN=ZWSIGN*ZWS
     IF( ZWSIGN<_ZERO_) ZWS=_ZERO_
     IF (JKK<KLEV) ZWS=_ONE_ !*UPG PB
     IF (ZWS  >  _ZERO_) THEN
       LLGO_ON(JL)  = .TRUE.
       ILAB(JL,JKK)= 1
       ZTEXC           = MAX(-1.5_JPRB*PAHFS(JL,JKK+1)/(ZRHO*ZWS*RCPD),_ZERO_)
       ZQEXC           = MAX(-1.5_JPRB*PQHFL(JL,JKK+1)/(ZRHO*ZWS),_ZERO_)
       IF (JKK<KLEV) THEN
          ZTEXC=.2_JPRB
          ZQEXC=1.E-4_JPRB
       ENDIF
       ZQU (JL,JKK) = ZQENH(JL,JKK) + ZQEXC
       ZSUH (JL,JKK) = ZSENH(JL,JKK) + RCPD*ZTEXC
       ZTU (JL,JKK) = (ZSENH(JL,JKK)-PGEOH(JL,JKK))/RCPD + ZTEXC
         ! construct mixed layer for parcels emanating in lowest 60 hPa
       IF (JKK<KLEV.AND.PAPH(JL,KLEV+1)-PAPH(JL,JKK-1)<60.E2_JPRB) THEN
          ZQU(JL,JKK) =_ZERO_
          ZSUH(JL,JKK)=_ZERO_
          ZWORK1      =_ZERO_
          DO JK=JKK+1,JKK-1,-1
           if( ZWORK1 < 50.E2_JPRB ) then
             ZWORK2=PAPH(JL,JK)-PAPH(JL,JK-1)
             ZWORK1      =ZWORK1+ZWORK2
             ZQU(JL,JKK) =ZQU(JL,JKK) +ZQENH(JL,JK)*ZWORK2
             ZSUH(JL,JKK)=ZSUH(JL,JKK)+ZSENH(JL,JK)*ZWORK2
           endif
          ENDDO
          ZQU(JL,JKK) =ZQU(JL,JKK) /ZWORK1+ZQEXC
          ZSUH(JL,JKK)=ZSUH(JL,JKK)/ZWORK1+RCPD*ZTEXC
          ZTU(JL,JKK) =(ZSUH(JL,JKK)-PGEOH(JL,JKK))/RCPD+ZTEXC
        ENDIF
       ZWU2H(JL,JKK) = ZWS**2
   !
   !  determine buoyancy at lowest half level
   !
       ZTVENH            = (_ONE_+RETV*ZQENH(JL,JKK)) &
        & *(ZSENH(JL,JKK)-PGEOH(JL,JKK))/RCPD
       ZTVUH             = (_ONE_+RETV*ZQU(JL,JKK))*ZTU(JL,JKK)
       ZBUOH(JL,JKK) = (ZTVUH-ZTVENH)*RG/ZTVENH
     ELSE
       LLGO_ON(JL)=.FALSE.     ! non-convective point
     ENDIF
    END IF
   ENDDO
   
   !----------------------------------------------------------------------
   
   !     2.0          DO ASCENT IN SUBCLOUD AND LAYER,
   !                  CHECK FOR EXISTENCE OF CONDENSATION LEVEL,
   !                  ADJUST T,Q AND L ACCORDINGLY IN *CUADJTQ*,
   !                  CHECK FOR BUOYANCY AND SET FLAGS
   !                  -------------------------------------
   !       ------------------------------------------------------------
   !        1.2  DO THE VERTICAL ASCENT UNTIL VELOCITY BECOMES NEGATIVE
   !       ------------------------------------------------------------
   DO JK=JKK-1,JKT2,-1
     IS=0
     DO JL=KIDIA,KFDIA
       IF (LLGO_ON(JL)) THEN
         IS         = IS+1
         ZDZ(JL)        = (PGEOH(JL,JK) - PGEOH(JL,JK+1))/RG
         ZEPS       = ZC2/(PGEO(JL,JK)/RG + ZDZ(jl)) + ZEPSADD
         ZMIX(JL)       = _HALF_*ZDZ(JL)*ZEPS
         ZQF = (PQENH(JL,JK+1) + PQENH(JL,JK))*_HALF_
         ZSF = (ZSENH(JL,JK+1) + ZSENH(JL,JK))*_HALF_
        if(jkk==klev) then ! 1/z mixing for shallow
         ZQU(JL,JK)= ZQU(JL,JK+1)*(_ONE_-ZMIX(JL))/(_ONE_+ZMIX(JL))&
          &+ ZQF*_TWO_*ZMIX(jl)/(_ONE_+ZMIX(JL))
         ZSUH (JL,JK)= ZSUH(JL,JK+1)*(_ONE_-ZMIX(JL))/(_ONE_+ZMIX(JL))&
          &+ ZSF*_TWO_*ZMIX(jl)/(_ONE_+ZMIX(JL))
        else ! use smaller mixing for deep (or also for shallow)
         ZMIX(JL)=5.E-2_JPRB  !*UPG
         ZQU(JL,JK)= ZQU(JL,JK+1)*(_ONE_-ZMIX(JL))+ ZQF*ZMIX(JL)
         ZSUH(JL,JK)= ZSUH(JL,JK+1)*(_ONE_-ZMIX(JL))+ ZSF*ZMIX(JL)
        endif
         ZQOLD(JL)  = ZQU(JL,JK)
         ZTU (JL,JK) = (ZSUH(JL,JK)-PGEOH(JL,JK))/RCPD
         ZPH  (JL)    = PAPH(JL,JK)
       ENDIF
     ENDDO
     
     
     IK=JK
     ICALL=1
     
     CALL CUADJTQ &
      &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
      &, IK &
      &, ZPH,      ZTU,      ZQU,      LLGO_ON,   ICALL)
   
   !DIR$ IVDEP
   !OCL NOVREC
   
     DO JL=KIDIA,KFDIA
       IF(LLGO_ON(JL)) THEN
   
   ! add condensation to water
   
         ZLU(JL,JK)=ZLU(JL,JK+1)+MAX(ZQOLD(JL)-ZQU(JL,JK),_ZERO_)
   
   ! pseudo-microphysics
   
        if(jkk==klev) then  ! no precip for shallow
         ZLU(JL,JK)=MIN(ZLU(JL,JK),5.E-3_JPRB)
       !* chose a more pseudo-adiabatic formulation as original overestimates
       !* water loading efect and therefore strongly underestimates cloud thickness
        else 
         ZLU(JL,JK)=0.5_JPRB*ZLU(JL,JK) 
        endif
   
   ! freezing
   
         ZLGLAC=ZLU(JL,JK)*((_ONE_-FOEALFCU(ZTU(JL,JK)))-&
              &(_ONE_-FOEALFCU(ZTU(JL,JK+1))))
              
   ! update dry static energy after condensation + freezing
   
         ZSUH(JL,JK)    = RCPD*(ZTU(JL,JK)+RALFDCP*ZLGLAC)+PGEOH(JL,JK)
         
   ! Buoyancy on half and full levels
            
         ZTVUH           = (_ONE_+RETV*ZQU(JL,JK)-ZLU(JL,JK))*ZTU(JL,JK)&
           &+RALFDCP*ZLGLAC
         ZTVENH          = (_ONE_+RETV*ZQENH(JL,JK)) &
          & *(ZSENH(JL,JK)-PGEOH(JL,JK))/RCPD
         ZBUOH(JL,JK)   = (ZTVUH-ZTVENH)*RG/ZTVENH
         ZBUOF          = (ZBUOH(JL,JK) + ZBUOH(JL,JK+1))*_HALF_
   
   ! solve kinetic energy equation
   
         ZWU2H(JL,JK)   =  ZWU2H(JL,JK+1)*(_ONE_-_TWO_*ZBW*ZMIX(jl))/&
          &(_ONE_+_TWO_*ZBW*ZMIX(jl))&
          &+ _TWO_*ZAW*ZBUOF*ZDZ(jl)/(_ONE_+_TWO_*ZBW*ZMIX(jl))
   
   ! compute pseudoadiabatique CAPE for diagnostics
   
         ZTVU2 = ZTU(JL,JK)  *(_ONE_+RETV*ZQU(JL,JK))
         ZTVEN2= PTENH(JL,JK)*(_ONE_+RETV*PQENH(JL,JK))
         IF (JK == JKK-1) THEN
           ZTVU1  = ZTVU2
           ZTVEN1 = ZTVEN2
         ENDIF
         ZBUOF = (ZTVU2+ZTVU1-ZTVEN1-ZTVEN2)/ZTVEN2
         ZBUOF = ZBUOF*ZDZ(JL)*RG
         ZCAPE(JL,JKK)  = ZCAPE(JL,JKK) + MAX(_ZERO_,ZBUOF)
         ZTVU1=ZTVU2
         ZTVEN1=ZTVEN2
   
   ! first layer with liquid water - find exact cloud base
   
         IF(ZLU(JL,JK) >_ZERO_.AND.ILAB(JL,JK+1)==1) THEN
           
           IK=JK+1
           ZQSU=FOEEWM(ZTU(JL,IK))/PAPH(JL,IK)
           ZQSU=MIN(_HALF_,ZQSU)
           ZCOR=_ONE_/(_ONE_-RETV  *ZQSU)
           ZQSU=ZQSU*ZCOR
           ZDQ=ZQU(JL,IK)-ZQSU
           ZALFAW=FOEALFA(ZTU(JL,IK))
           ZFACW=R5LES/((ZTU(JL,IK)-R4LES)**2)
           ZFACI=R5IES/((ZTU(JL,IK)-R4IES)**2)
           ZFAC=ZALFAW*ZFACW+(1.-ZALFAW)*ZFACI
           ZESDP=FOEEWM(ZTU(JL,IK))/PAPH(JL,IK)
           ZCOR=_ONE_/(_ONE_-RETV*ZESDP)
           ZDQSDT=ZFAC*ZCOR*ZQSU
           ZDTDP=RD*ZTU(JL,IK)/(RCPD*PAPH(JL,IK))
           ZDP=ZDQ/(ZDQSDT*ZDTDP)
           ZCBASE(JL)=PAPH(JL,IK)+ZDP
           
   ! chose nearest half level as cloud base
   
           ZPDIFFTOP=ZCBASE(JL)-PAPH(JL,JK)
           ZPDIFFBOT=PAPH(JL,JK+1)-ZCBASE(JL)
           
           IF(ZPDIFFTOP > ZPDIFFBOT.AND.ZWU2H(JL,JK+1)>_ZERO_) THEN
             JKB=MIN(KLEV-1,JK+1)
             ILAB(JL,JKB)=2 !*UPG
             ILAB(JL,JK)=2
             LDBASE(JL) =.TRUE.
             LLDSC(JL)   =.TRUE.
             IBOTSC(JL) =JKB
             ICBOT(JL)  =JKB
             ZLU(JL,JK+1) = RLMIN
           ELSEIF(ZPDIFFTOP <= ZPDIFFBOT.AND.ZWU2H(JL,JK)>_ZERO_) THEN
             ILAB(JL,JK)=2
             LDBASE(JL) =.TRUE.
             LLDSC(JL)   =.TRUE.
             IBOTSC(JL) =JK
             ICBOT(JL)  =JK
           ENDIF
           JKB=ICBOT(JL)
         ! vertical velocity trigger for deep conv
           IF( JKK<KLEV .AND. ZWU2H(JL,JKB)>0._JPRB ) THEN 
             ZWORK1=_HALF_*(PWN(JL,JKB)+&
                PWN(JL,JKK)*PGEOH(JL,JK)/PGEOH(JL,JKK)) ! mean w in PBL
             ZTVENDPL  =PTENH(JL,JKK)*(_ONE_+RETV*PQENH(JL,JKK))
             ZTVENBASE =PTENH(JL,JKB)*(_ONE_+RETV*PQENH(JL,JKB))
             ZTVUBASE  =ZTU(JL,JKB)*(_ONE_+RETV*ZQU(JL,JKB))
             ZWORK2    =SIGN(_ONE_,ZWORK1)
             ZWORK1    =6._JPRB*ZWORK2*ABS(ZWORK1)**.3333_JPRB
             ZWORK2    =ZWORK1*(PGEOH(JL,JK)-PGEOH(JL,JKK))&
                        &/(ZTVENDPL+ZTVENBASE)
             ZDTVTRIG(JL)=ZTVUBASE-ZTVENBASE+ZWORK1
          !  ZWU2H(JL,JK) =_ONE_+_HALF_*ZWORK2  ! erase previous values
          !  ZWU2H(JL,JKB)=_ONE_+_HALF_*ZWORK2
           ENDIF
   
         ENDIF
   
   
   ! decide on presence of convection, cloud base and cloud top based on
   ! kinetic energy
   
         IF (ZWU2H(JL,JK).LT._ZERO_) THEN
           LLGO_ON(JL) = .FALSE.
           IF (ZLU(JL,JK+1)>_ZERO_) THEN
             ICTOP(JL)   = JK
             LLDCUM(JL)   = .TRUE.
           ELSE
             LLDCUM(JL)   = .FALSE.
           ENDIF
         ELSE
           IF (ZLU(JL,JK)>_ZERO_) then
             ILAB(JL,JK) = 2
           ELSE
             ILAB(JL,JK) = 1
           ENDIF
         ENDIF
       ENDIF
     ENDDO
   
     IF(LMFDUDV.AND.JKK==KLEV) THEN
       DO JL=KIDIA,KFDIA
         IF(.NOT.LDBASE(JL).AND.LLGO_ON(JL)) THEN
           ZUU(JL,JKK)=ZUU(JL,JKK)+PUEN(JL,JK)*(PAPH(JL,JK+1)-PAPH(JL,JK))
           ZVU(JL,JKK)=ZVU(JL,JKK)+PVEN(JL,JK)*(PAPH(JL,JK+1)-PAPH(JL,JK))
         ENDIF
       ENDDO
     ENDIF
   
      IF (IS == 0) EXIT
   ENDDO
   
   IF( JKK==KLEV) THEN
      ! set values for departure level for PBL clouds = first model level
      DO JL=KIDIA,KFDIA
         LDSC(JL)  = LLDSC(JL)
         IF(LDSC(JL)) THEN
            KBOTSC(JL)= IBOTSC(JL)
         ELSE
            KBOTSC(JL)=-1
         END IF
    
         LLGO_ON(JL) = .FALSE.
         JKT=ICTOP(JL)
         JKB=ICBOT(JL)
         LLDEEP(JL)=PAPH(JL,JKB)-PAPH(JL,JKT)>2.E4_JPRB
         IF(LLDEEP(JL)) LLDCUM(JL)=.FALSE. ! no deep allowed for KLEV
         lldeep(jl)=.false. ! for deep convection start only at level KLEV-1
                            ! and form mixed layer, so go on
      ! test further for deep convective columns as not yet found
         IF ( LLDEEP(JL) ) LLFIRST(JL)=.FALSE.
         LLGO_ON(JL) = .NOT.LLDEEP(JL)
         IF(LLDCUM(JL)) THEN
            KCBOT(JL)= ICBOT(JL)
            KCTOP(JL)= ICTOP(JL)
            KDPL(JL)  = IDPL(JL)
            LDCUM(JL) = LLDCUM(JL)
            PWUBASE(JL)=SQRT(MAX(ZWU2H(JL,JKB),_ZERO_))
         ELSE
            KCTOP(JL)=-1
            KCBOT(JL)=-1
            KDPL(JL) =KLEV-1
            LDCUM(JL)=.FALSE.
            PWUBASE(JL)=_ZERO_
         END IF
      ENDDO
      DO JK=KLEV,1,-1
      DO JL=KIDIA,KFDIA
       JKT=ICTOP(JL)
       IF ( JK>=JKT ) THEN
         KLAB(JL,JK)=ILAB(JL,JK)
         PTU(JL,JK)=ZTU(JL,JK)
         PQU(JL,JK)=ZQU(JL,JK)
         PLU(JL,JK)=ZLU(JL,JK)
       END IF
      END DO
      END DO
      IF(LMFDUDV) THEN
        DO JL=KIDIA,KFDIA
         IF(LDCUM(JL)) THEN
          IKB=KCBOT(JL)
          ZZ=_ONE_/(PAPH(JL,JKK+1)-PAPH(JL,IKB))
          PUU(JL,JKK)=ZUU(JL,JKK)*ZZ
          PVU(JL,JKK)=ZVU(JL,JKK)*ZZ
         ELSE
          PUU(JL,JKK)=PUEN(JL,JKK-1)
          PVU(JL,JKK)=PVEN(JL,JKK-1)
         ENDIF
        ENDDO
      ENDIF
   END IF
   
   IF( JKK < KLEV ) THEN
      DO JL=KIDIA,KFDIA
       IF ( .NOT.LLDEEP(JL) ) THEN
         JKT=ICTOP(JL)
         JKB=ICBOT(JL)
           ! test on cloud thickness and buoyancy
         LLDEEP(JL)=PAPH(JL,JKB)-PAPH(JL,JKT)>=2.E4_JPRB 
       ! LLDEEP(JL)=PAPH(JL,JKB)-PAPH(JL,JKT)>=2.E4_JPRB &
       !   &.AND. ZDTVTRIG(JL)>0._JPRB
       END IF
      ENDDO
      DO JK=KLEV,1,-1
      DO JL=KIDIA,KFDIA
      ! keep first departure level that produces deep cloud
       JKT=ICTOP(JL)
       JKB=IDPL(JL)
       IF ( LLDEEP(JL) .AND. LLFIRST(JL) ) THEN 
           IF ( JK<=JKB .AND. JK>=JKT ) THEN
                KLAB(JL,JK)=ILAB(JL,JK)
                PTU(JL,JK)=ZTU(JL,JK)
                PQU(JL,JK)=ZQU(JL,JK)
                PLU(JL,JK)=ZLU(JL,JK)
           ELSE 
                KLAB(JL,JK)=1
                PTU(JL,JK)=PTENH(JL,JK)
                PQU(JL,JK)=PQENH(JL,JK)
                PLU(JL,JK)=_ZERO_
           END IF
           IF ( JK<JKT ) KLAB(JL,JK)=0
       END IF
      END DO
      END DO
      DO JL=KIDIA,KFDIA
         IF ( LLDEEP(JL) .AND. LLFIRST(JL) ) THEN
             KDPL(JL)  = IDPL(JL)
             KCTOP(JL) = ICTOP(JL)
             KCBOT(JL) = ICBOT(JL)
             LDCUM(JL) = LLDCUM(JL)
             LDSC(JL)  = .FALSE.
             KBOTSC(JL)= -1
             JKB=KCBOT(JL)
             PWUBASE(JL)=SQRT(MAX(ZWU2H(JL,JKB),_ZERO_))
             IF(LMFDUDV) THEN
              ! IKB=KCBOT(JL)
              ! ZZ=_ONE_/(PAPH(JL,JKK+1)-PAPH(JL,IKB))
              ! PUU(JL,JKK)=ZUU(JL,JKK)*ZZ
              ! PVU(JL,JKK)=ZVU(JL,JKK)*ZZ
                puu(jl,jkk)=puen(jl,jkk-1)
                pvu(jl,jkk)=pven(jl,jkk-1)
             ELSE
                PUU(JL,JKK)=PUEN(JL,JKK-1)
                PVU(JL,JKK)=PVEN(JL,JKK-1)
             END IF
             LLFIRST(JL)=.FALSE.
         END IF
         LLGO_ON(JL) = .NOT.LLDEEP(JL)
      ENDDO
   END IF

ENDDO ! end of big loop for search of departure level     

      ! chose maximum CAPE value
DO JL=KIDIA,KFDIA
   PCAPE(JL) = MAXVAL(ZCAPE(JL,:))
ENDDO

RETURN
END SUBROUTINE CUBASEN
