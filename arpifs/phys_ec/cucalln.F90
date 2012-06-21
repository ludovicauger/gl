SUBROUTINE CUCALLN &
  &(  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV &
  &,  KSTEP,    KSTART,   LDLAND, LDSLPHY &
  &,  PTSPHY &
  &,  PTM1,     PQM1,     PUM1,     PVM1,    PLITOT &
  &,  PVERVEL,  PQHFL,    PAHFS,    psstru &
  &,  psstrv,   PAPHM1 &
  &,  PAP,      PAPH,     PGEO,     PGEOH &
  &,  PTENT,    PTENQ,    PTENU,    PTENV,   PARPRC &
  &,  KTOPC,    KBASEC,   KTYPE &
  &,  KCBOT,    KCTOP,    KBOTSC,   LDCUM,   LDSC &
  &,  PLU,      PLUDE,    PMFU,     PMFD &
  &,  PDIFCQ,   PDIFCS,   PFHPCL,   PFHPCN &
  &,  PFPLCL,   PFPLCN,   PSTRCU,   PSTRCV,  PFCQLF ,PFCQIF &
  &,  pmfude_rate ,       pmfdde_rate ,      pcape )

!          *CUCALL* - MASTER ROUTINE - PROVIDES INTERFACE FOR:
!                     *CUMASTR* (CUMULUS PARAMETERIZATION)
!                     *CUCCDIA* (CUMULUS CLOUDS FOR RADIATION)
!                     *CUSTRAT* (PBL_STRATOCUMULUS)

!           M.TIEDTKE      E.C.M.W.F.     12/1989

!**   PURPOSE.
!     --------

!          *CUCALL* - INTERFACE FOR *CUMASTR*,*CUCCDIA* AND *CUSTRAT*:
!                     PROVIDES INPUT FOR CUMASTR, CUCCDIA AND CUSTRAT.
!                     RECEIVES UPDATED TENDENCIES, PRECIPITATION
!                     AND CONVECTIVE CLOUD PARAMETERS FOR RADIATION.

!**   INTERFACE.
!     ----------

!          *CUCALL* IS CALLED FROM *CALLPAR*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KSTEP*        CURRENT TIME STEP INDEX
!    *KSTART*       FIRST STEP OF MODEL 

!     INPUT PARAMETERS (LOGICAL)

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)

!     INPUT PARAMETERS (REAL)

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                     S
!    *PTM1*         TEMPERATURE (T-1)                             K
!    *PQM1*         SPECIFIC HUMIDITY (T-1)                       KG/KG
!    *PUM1*         X-VELOCITY COMPONENT (T-1)                    M/S
!    *PVM1*         Y-VELOCITY COMPONENT (T-1)                    M/S
!    *PLITOT*       GRID MEAN LIQUID WATER + ICE CONTENT          KG/KG
!    *PVERVEL*      VERTICAL VELOCITY                             PA/S
!    *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)     KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                            W/M2
!    *PAPHM1*       PRESSURE ON HALF LEVELS                       PA
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS           PA 
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PSSTRU*       surface momentum flux u
!    *psstrv*       surface momentum flux v

!    UPDATED PARAMETERS (REAL):

!    *PTENT*        TEMPERATURE TENDENCY                         K/S 
!    *PTENQ*        MOISTURE TENDENCY                           KG/(KG S)
!    *PTENU*        TENDENCY OF U-COMP. OF WIND                  M/S2
!    *PTENV*        TENDENCY OF V-COMP. OF WIND                  M/S2 
!    *PARPRC*       ACCUMULATED PRECIPITATION AMMOUNT           KG/(M2*S)
!                   FOR RADIATION CALCULATION

!    UPDATED PARAMETERS (INTEGER):

!    *KTOPC*        UPDATED CONVECTIVE CLOUD TOP LEVEL FOR RADIATION
!    *KBASEC*       UPDATED CONVECTIVE CLOUD BASE LEVEL FOR RADIATION

!    OUTPUT PARAMETERS (INTEGER):

!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION 
!    *KCBOT*        CLOUD BASE LEVEL
!    *KCTOP*        CLOUD TOP LEVEL
!    *KBOTSC*       CLOUD BASE LEVEL FOR SC-CLOUDS

!    OUTPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDSC*         FLAG: .TRUE. FOR SC-POINTS


!    OUTPUT PARAMETERS (REAL):

!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS            KG/KG
!    *PLUDE*        DETRAINED LIQUID WATER                      KG/(M2*S)
!    *PMFU*         MASSFLUX UPDRAFTS                           KG/(M2*S)
!    *PMFD*         MASSFLUX DOWNDRAFTS                         KG/(M2*S)
!    *PDIFCQ*       CONVECTIVE FLUX OF SPECIFIC HUMIDITY        KG/(M2*S)
!    *PDIFCS*       CONVECTIVE FLUX OF HEAT                      J/(M2*S)
!    *PFHPCL*       ENTHALPY FLUX DUE TO CONVECTIVE RAIN         J/(M2*S)
!    *PFHPCN*       ENTHALPY FLUX DUE TO CONVECTIVE SNOW         J/(M2*S)
!    *PFPLCL*       CONVECTIVE RAIN FLUX                        KG/(M2*S)
!    *PFPLCN*       CONVECTIVE SNOW FLUX                        KG/(M2*S)
!    *PSTRTU*       CONVECTIVE FLUX OF U-MOMEMTUM         (M/S)*KG/(M2*S)
!    *PSTRTV*       CONVECTIVE FLUX OF V-MOMEMTUM         (M/S)*KG/(M2*S)
!    *PFCQLF*       CONVECTIVE CONDENSATION FLUX LIQUID         KG/(M2*S)
!    *PFCQIF*       CONVECTIVE CONDENSATION FLUX ICE            KG/(M2*S)

!               Diagnostics:
!    *PMFUDE_RATE* UPDRAFT DETRAINMENT RATE                     KG/(M3*S)
!    *PMFDDE_RATE* DOWNDRAFT DETRAINMENT RATE                   KG/(M3*S)
!    *PCAPE*       MAXIMUM pseudoadiabat CAPE                   (J/KG) 



!     EXTERNALS.
!     ----------

!          CUMASTR
!          CUCCDIA
!          CUSTRAT

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
!             96-09-20 : Modified to work with diagnostic
!                        cloud scheme D.GREGORY
!             15-10-01 : FULLIMP mods D.Salmond 

!----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RV       ,RCPD     ,RCPV     ,&
            &RETV     ,RCW      ,RCS      ,RLVTT    ,RLSTT    ,&
            &RTT      ,RALPW    ,RBETW    ,RGAMW    ,RALPS    ,&
            &RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,&
            &R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,&
            &RTICECU, RTWAT_RTICECU_R, RTWAT_RTICE_R
USE YOEPHY   , ONLY : LEPCLD
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KSTART
INTEGER_M :: KSTEP
INTEGER_M :: KTDIA

!     DUMMY LOGICAL SCALARS

!     DUMMY REAL SCALARS
REAL_B :: PTSPHY




REAL_B ::     PTM1(KLON,KLEV),        PQM1(KLON,KLEV)&
  &,      PUM1(KLON,KLEV),        PVM1(KLON,KLEV)&
  &,      PLITOT(KLON,KLEV)&
  &,      PTENT(KLON,KLEV),       PTENQ(KLON,KLEV)&
  &,      PTENU(KLON,KLEV),       PTENV(KLON,KLEV)&
  &,      PVERVEL(KLON,KLEV),     PGEO(KLON,KLEV)&
  &,      PAP(KLON,KLEV),         PAPH(KLON,KLEV+1)&
  &,      PQHFL(KLON,KLEV+1),     PGEOH(KLON,KLEV+1)&
  &,      PAPHM1(KLON,KLEV+1),    PLU(KLON,KLEV)&
  &,      PLUDE(KLON,KLEV),       PMFU(KLON,KLEV)&
  &,      PMFD(KLON,KLEV),        PAHFS(KLON,KLEV+1)
REAL_B ::     PARPRC(KLON),       psstru(klon)&
  &,      psstrv(klon)

REAL_B ::     PDIFCQ(KLON,KLEV+1),    PDIFCS(KLON,KLEV+1)&
  &,      PFHPCL(KLON,KLEV+1),    PFHPCN(KLON,KLEV+1)&
  &,      PFPLCL(KLON,KLEV+1),    PFPLCN(KLON,KLEV+1)&
  &,      PSTRCU(KLON,KLEV+1),    PSTRCV(KLON,KLEV+1)&
  &,      PFCQLF(KLON,KLEV+1),    PFCQIF(KLON,KLEV+1)

!       3D DIAGNOSTICS FOR ERA40
REAL_B :: pmfude_rate(klon,klev)     ! UD detrainmnet rate 
REAL_B :: pmfdde_rate(klon,klev)     ! DD detrainmnet rate

!       OTHER CONVECTION DIAGNOSTICS
REAL_B :: PCAPE(KLON)                ! pseudoadiabatique CAPE (J/KG)

INTEGER_M ::  KTOPC(KLON),            KBASEC(KLON),KTYPE(KLON)
LOGICAL  LDLAND(KLON)
LOGICAL  LDSLPHY

REAL_B ::     ZTP1(KLON,KLEV),        ZQP1(KLON,KLEV),&
         &ZUP1(KLON,KLEV),        ZVP1(KLON,KLEV),&
         &ZTU(KLON,KLEV),         ZQU(KLON,KLEV),&
         &ZQSAT(KLON,KLEV),       ZRAIN(KLON)       
INTEGER_M ::  KCBOT(KLON),            KCTOP(KLON),KBOTSC(KLON)
LOGICAL  LDCUM(KLON),            LDSC(KLON)
!-----------------------------------------------------------------------

REAL_B :: ZQEA(KLON,KLEV)&
  &,  ZTEA(KLON,KLEV)&
  &,  ZVEA(KLON,KLEV)&
  &,  ZUEA(KLON,KLEV)&
  &,  ZENTHD(KLON,KLEV),ZENTHS(KLON,KLEV)
REAL_B :: ZCONDFLL(KLON),ZCONDFLN(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLAG, JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZALFAW, ZCP, ZGDPH


!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
#include "fcttrm.h"

!-----------------------------------------------------------------------

!*    0.1          STORE T,Q,X,Y TENDENCIES FOR FLUX COMPUTATIONS
!*                 ----------------------------------------------


DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZQEA(JL,JK)=PTENQ(JL,JK)
    ZTEA(JL,JK)=PTENT(JL,JK)
    ZVEA(JL,JK)=PTENV(JL,JK)
    ZUEA(JL,JK)=PTENU(JL,JK)
    ZENTHD(JL,JK)=_ZERO_
    ZENTHS(JL,JK)=_ZERO_
  ENDDO
ENDDO
DO JK=1,KLEV+1
  DO JL=KIDIA,KFDIA
    PFPLCL(JL,JK)=_ZERO_
    PFPLCN(JL,JK)=_ZERO_
  ENDDO
ENDDO




!-----------------------------------------------------------------------

!*    1.           CALCULATE T,Q AND QS AT MAIN LEVELS
!*                 -----------------------------------

IF ( LDSLPHY ) THEN
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZTP1(JL,JK)=PTM1(JL,JK)
      ZQP1(JL,JK)=PQM1(JL,JK)
      ZUP1(JL,JK)=PUM1(JL,JK)
      ZVP1(JL,JK)=PVM1(JL,JK)
    ENDDO
  ENDDO
ELSE
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZTP1(JL,JK)=PTM1(JL,JK)+PTENT(JL,JK)*PTSPHY
      ZQP1(JL,JK)=PQM1(JL,JK)+PTENQ(JL,JK)*PTSPHY
      ZUP1(JL,JK)=PUM1(JL,JK)+PTENU(JL,JK)*PTSPHY
      ZVP1(JL,JK)=PVM1(JL,JK)+PTENV(JL,JK)*PTSPHY
    ENDDO
  ENDDO
ENDIF

IFLAG=1
CALL SATUR (KIDIA , KFDIA , KLON  , KTDIA , KLEV,&
            &PAP   , ZTP1  , ZQSAT , IFLAG  )

DO JL=KIDIA,KFDIA
  ZRAIN(JL)=_ZERO_
  LDCUM(JL)=.FALSE.
ENDDO


!-----------------------------------------------------------------------

!*    2.     CALL 'CUMASTR'(MASTER-ROUTINE FOR CUMULUS PARAMETERIZATION) 
!*           ----------------------------------------------------------- 


CALL CUMASTRN &
  &(  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
  &,  KSTEP,    KSTART,   LDLAND,   PTSPHY &
  &,  ZTP1,     ZQP1,     ZUP1,     ZVP1,     PLITOT &
  &,  PVERVEL,  ZQSAT,    PQHFL,    PAHFS &
  &,  psstru,   psstrv &
  &,  PAP,      PAPH,     PGEO,     PGEOH &
  &,  PTENT,    PTENQ,    PTENU,    PTENV &
  &,  LDCUM,    KTYPE,    KCBOT,    KCTOP &
  &,  KBOTSC,   LDSC &
  &,  ZTU,      ZQU,      PLU,      PLUDE &
  &,  ZENTHD,   PFPLCL,   PFPLCN,   ZRAIN &
  &,  PMFU,     PMFD  &
  &,  pmfude_rate,        pmfdde_rate,    pcape )

!----------------------------------------------------------------------
!-----------------------------------------------------------------------

!*    3.0       CALL 'CUCCDIA' TO UPDATE CLOUD PARAMETERS FOR RADIATION
!               -------------------------------------------------------

CALL CUCCDIA &
   &(  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV &
   &,  KSTEP,    kcbot,    kctop &
   &,  ldcum,    ZQU,      PLU,      PMFU,    ZRAIN &
   &,  PARPRC,   KTOPC,    KBASEC                   )


!----------------------------------------------------------------------
! SECTION 4 IS ONLY REQUIRED IF THE DIAGNOSTIC CLOUD SCHEME IS USED :
! I.E., LEPCLD=.FALSE.

if (.not.lepcld.or.lphylin) then
!---------------------------------------------------------------------

!*    4.0          CALL 'CUSTRAT' FOR PARAMETERIZATION OF PBL-CLOUDS
!                  -------------------------------------------------

  CALL CUSTRAT &
   &(  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV &
   &,  Ldcum,    PTSPHY &
   &,  PAP,      PAPH,     PGEO &
   &,  ZTP1,     ZQP1,     ZQSAT,   ZENTHS &
   &,  PTENT,    PTENQ)

end if

!-----------------------------------------------------------------------

!---------------------------------------------------------------------

!*    5.           FLUX COMPUTATIONS
!                  -----------------


DO JL=KIDIA,KFDIA
  PDIFCQ(JL,1)=_ZERO_
  PDIFCS(JL,1)=_ZERO_
  PSTRCU(JL,1)=_ZERO_
  PSTRCV(JL,1)=_ZERO_
  PFCQLF(JL,1)=_ZERO_
  PFCQIF(JL,1)=_ZERO_
  PFHPCL(JL,1)=_ZERO_
  PFHPCN(JL,1)=_ZERO_
  PDIFCS(JL,1)=_ZERO_
  PDIFCQ(JL,1)=_ZERO_
  ZCONDFLL(JL)=_ZERO_
  ZCONDFLN(JL)=_ZERO_
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA

    ZGDPH   = -RG/(      PAPHM1(JL,JK+1)-PAPHM1(JL,JK) )
!...increment in dry static energy is converted to flux of d.s.e.
    ZCP=RCPD*(1+RVTMP2*ZQP1(JL,JK))
    PDIFCS(JL,JK+1)=(PTENT(JL,JK)-ZTEA(JL,JK))/ZGDPH*ZCP+ PDIFCS(JL,JK)
!...increments in U,V
    PSTRCU(JL,JK+1)=(PTENU(JL,JK)-ZUEA(JL,JK))/ZGDPH + PSTRCU(JL,JK)
    PSTRCV(JL,JK+1)=(PTENV(JL,JK)-ZVEA(JL,JK))/ZGDPH + PSTRCV(JL,JK)

!...increment in Q
    PDIFCQ(JL,JK+1)=(PTENQ(JL,JK)-ZQEA(JL,JK))/ZGDPH + PDIFCQ(JL,JK)

  ENDDO
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
!... enthalpy flux due to precipitations

    PFHPCL(JL,JK+1)=-PFPLCL(JL,JK+1)*RLVTT
    PFHPCN(JL,JK+1)=-PFPLCN(JL,JK+1)*RLSTT
    IF (LPHYLIN) THEN
      ZALFAW=_HALF_*(TANH(RLPAL1*(ZTP1(JL,JK)-RLPTRC))+_ONE_)
    ELSE
      ZALFAW=FOEALFCU(ZTP1(JL,JK))
    ENDIF
    ZCONDFLL(JL)=ZCONDFLL(JL) + ZALFAW     *PLUDE(JL,JK)
    ZCONDFLN(JL)=ZCONDFLN(JL) + (_ONE_-ZALFAW)*PLUDE(JL,JK)
    PDIFCS(JL,JK+1)=PDIFCS(JL,JK+1)-PFHPCL(JL,JK+1)-PFHPCN(JL,JK+&
     &1)&
     &+ RLVTT * ZCONDFLL(JL) + RLSTT * ZCONDFLN(JL)
    PDIFCQ(JL,JK+1)=PDIFCQ(JL,JK+1)-PFPLCL(JL,JK+1)-PFPLCN(JL,JK+&
     &1)&
     &- ZCONDFLL(JL) - ZCONDFLN(JL)
    PFCQLF(JL,JK+1)=ZCONDFLL(JL)
    PFCQIF(JL,JK+1)=ZCONDFLN(JL)
  ENDDO
ENDDO


!---------------------------------------------------------------------

RETURN
END SUBROUTINE CUCALLN
