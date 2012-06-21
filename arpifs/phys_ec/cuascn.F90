!OPTIONS XOPT(HSFUN)
SUBROUTINE CUASCN &
   &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
   &, PTSPHY &
   &, PTENH,    PQENH,    PUEN,     PVEN &
   &, PTEN,     PQEN,     PQSEN,    PLITOT &
   &, PGEO,     PGEOH,    PAP,      PAPH &
   &, PTENQ,    PVERVEL,  pwubase,  KLWMIN &
   &, LDLAND,   LDCUM,    KTYPE,    KLAB &
   &, PTU,      PQU,      PLU,      PUU,      PVU &
   &, PMFU,     PMFUB,    PENTR,    PLGLAC &
   &, PMFUS,    PMFUQ,    PMFUL,    PLUDE,    PDMFUP &
   &, PDMFEN &
   &, KCBOT,    KCTOP,    KCTOP0,   kdpl,     pmfude_rate )

!          THIS ROUTINE DOES THE CALCULATIONS FOR CLOUD ASCENTS
!          FOR CUMULUS PARAMETERIZATION

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!          PURPOSE.
!          --------
!          TO PRODUCE CLOUD ASCENTS FOR CU-PARAMETRIZATION
!          (VERTICAL PROFILES OF T,Q,L,U AND V AND CORRESPONDING
!           FLUXES AS WELL AS PRECIPITATION RATES)

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUMASTR*.

!          METHOD.
!          --------
!          LIFT SURFACE AIR DRY-ADIABATICALLY TO CLOUD BASE
!          AND THEN CALCULATE MOIST ASCENT FOR
!          ENTRAINING/DETRAINING PLUME.
!          ENTRAINMENT AND DETRAINMENT RATES DIFFER FOR
!          SHALLOW AND DEEP CUMULUS CONVECTION.
!          IN CASE THERE IS NO PENETRATIVE OR SHALLOW CONVECTION
!          CHECK FOR POSSIBILITY OF MID LEVEL CONVECTION
!          (CLOUD BASE VALUES CALCULATED IN *CUBASMC*)

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KLWMIN*       LEVEL OF MAXIMUM VERTICAL VELOCITY
!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL
!    *KDPL*         DEPARTURE LEVEL FOR CONVECTION

!    INPUT PARAMETERS (REAL):

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                      S
!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS          K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS     KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)      M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)      M/S
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)      K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1) KG/KG
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)  KG/KG
!    *PGEO*         GEOPOTENTIAL                                 M2/S2
!    *PLITOT*       GRID MEAN LIQUID WATER+ICE CONTENT           KG/KG
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS           PA
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA
!    *PTENQ*        MOISTURE TENDENCY                            KG/(KG S)
!    *PVERVEL*      VERTICAL VELOCITY                            PA/S

!    INPUT PARAMETERS (LOGICAL):

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    UPDATED PARAMETERS (INTEGER):

!    *KLAB*         FLAG KLAB=1 FOR SUBCLOUD LEVELS
!                        KLAB=2 FOR CLOUD LEVELS

!    UPDATED PARAMETERS (REAL):

!    *PTU*          TEMPERATURE IN UPDRAFTS                        K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                   KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS             KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                        M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                        M/S

!    OUTPUT PARAMETERS (INTEGER):

!    *KCTOP*        CLOUD TOP LEVEL
!    *KCTOP0*       FIRST GUESS OF CLOUD TOP LEVEL 

!    OUTPUT PARAMETERS (REAL):

!    *PMFU*         MASSFLUX IN UPDRAFTS                         KG/(M2*S)
!    *PMFUB*        MASSFLUX IN UPDRAFTS AT CLOUD BASE           KG/(M2*S)
!    *PENTR*        FRACTIONAL MASS ENTRAINMENT RATE              1/M
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS         J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS           KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS             KG/(M2*S)
!    *PLUDE*        DETRAINED LIQUID WATER                       KG/(M3*S)
!    *PLGLAC*       FROZEN CLOUD WATER CONTENT                   KG/KG
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS       KG/(M2*S)


!          EXTERNALS
!          ---------
!          *CUADJTQ* ADJUST T AND Q DUE TO CONDENSATION IN ASCENT
!          *CUENTR*  CALCULATE ENTRAINMENT/DETRAINMENT RATES
!          *CUBASMC* CALCULATE CLOUD BASE VALUES FOR MIDLEVEL CONVECTION

!          REFERENCE
!          ---------
!          (TIEDTKE,1989)

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
!             99-06-14 : Optimisation        D.SALMOND
!             01-05-22 : Modified flux limiter M.CULLEN
!             02-08-14 : Allow for departure level =/ KLEV  P.BECHTOLD

!----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RCPD     ,RETV     ,RLVTT    ,RLSTT    ,RTT    ,&
            &RD       
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RALFDCP  ,RTWAT    ,RTBER    ,&
            &RTBERCU  ,RTICE    ,RTICECU  ,&
            &RTWAT_RTICECU_R    ,RTWAT_RTICE_R
USE YOECUMF  , ONLY : RMFCMIN  ,RPRCON   ,LMFDUDV
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1
USE YOECLDP  , ONLY : RLMIN


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA

!     DUMMY REAL SCALARS
REAL_B :: PTSPHY




REAL_B ::     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),&
         &PUEN(KLON,KLEV),        PVEN(KLON,KLEV),&
         &PTEN(KLON,KLEV),        PQEN(KLON,KLEV),&
         &PGEO(KLON,KLEV),        PGEOH(KLON,KLEV+1),&
         &PAP(KLON,KLEV),         PAPH(KLON,KLEV+1),&
         &PQSEN(KLON,KLEV),       PTENQ(KLON,KLEV),&
         &PLITOT(KLON,KLEV),&
         &PVERVEL(KLON,KLEV)

REAL_B ::     PTU(KLON,KLEV),         PQU(KLON,KLEV),&
         &PUU(KLON,KLEV),         PVU(KLON,KLEV),&
         &PMFU(KLON,KLEV),        PLGLAC(KLON,KLEV),&
         &PMFUB(KLON),            PENTR(KLON),&
         &PMFUS(KLON,KLEV),       PMFUQ(KLON,KLEV),&
         &PLU(KLON,KLEV),         PLUDE(KLON,KLEV),&
         &PMFUL(KLON,KLEV),       PDMFUP(KLON,KLEV),&
         &pwubase(klon)

REAL_B ::     PDMFEN(KLON,KLEV)

INTEGER_M ::  KLWMIN(KLON),           KTYPE(KLON),&
         &KLAB(KLON,KLEV),        KCBOT(KLON),&
         &KCTOP(KLON),            KCTOP0(KLON),&
         &KDPL(KLON) !*UPG PB

LOGICAL  LDLAND(KLON),           LDCUM(KLON)

REAL_B ::     ZDMFEN(KLON),           ZDMFDE(KLON),&
         &ZMFUU(KLON),            ZMFUV(KLON),&
         &ZPBASE(KLON),           ZQOLD(KLON),&
         &ZLRAIN(KLON,KLEV),      ZKINE(KLON,KLEV),&
         &ZBUO(KLON,KLEV),        ZLUOLD(KLON),&
         &ZPRECIP(KLON)
REAL_B ::     ZDLAND(KLON)
REAL_B ::     ZPH(KLON)
LOGICAL  LLFLAG(KLON), LLFLAGUV(KLON), LLO1(KLON),LLO2, LLO3

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICALL, IK, IS, JK, JL, IKB

!     LOCAL REAL SCALARS
REAL_B :: CLCRIT, CLDMAX, CPRC2, CWDRAG, CWIFRAC, ZALFAW,&
          &ZBC, ZBE, ZBUOC, ZC, ZCBF, ZCONS2, ZD, ZDFI, &
          &ZDKBUO, ZDKEN, ZDMFDU, ZDMFEU, ZDNOPRC, ZDPHI, &
          &ZDT, ZFAC, ZFACBUO, ZINT, ZKEDKE, ZLCRIT, &
          &ZLEEN, ZLNEW, ZMFMAX, ZMFTEST, ZMFULK, ZMFUN, &
          &ZMFUQK, ZMFUSK, ZOEALFA, ZOEALFAP, ZPRCDGW, &
          &ZPRCON, ZQEEN, ZQUDE, ZRNEW, ZROLD, ZSCDE, &
          &ZSEEN, ZTGLACE, ZVI, ZVV, ZVW, ZWU, ZZ, ZZCO

!     LOCAL 3D DIAGNOSTICS FOR ERA40
REAL_B :: pmfude_rate(klon,klev)     ! UD detrainmnet rate
REAL_B :: zrho                       ! density
REAL_B :: zdelz                      ! thickness of a layer
REAL_B ::  ZCHANGE,ZXS,ZXE


!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
!----------------------------------------------------------------------

!*    1.           SPECIFY PARAMETERS
!                  ------------------

ZCONS2=_ONE_/(RG*PTSPHY)
ZTGLACE=RTT  -13._JPRB
ZFACBUO=_HALF_/(_ONE_+_HALF_)
ZPRCDGW=RPRCON/RG
CLCRIT=0.5E-3_JPRB
CLDMAX=5.E-3_JPRB
CWIFRAC=_HALF_
CPRC2=_HALF_
CWDRAG=(3._JPRB/8._JPRB)*0.506_JPRB/0.2_JPRB/RG


!----------------------------------------------------------------------

!     2.           SET DEFAULT VALUES
!                  ------------------

LLO3=.FALSE.
DO JL=KIDIA,KFDIA
  ZMFUU(JL)=_ZERO_
  ZMFUV(JL)=_ZERO_
  ZLUOLD(JL)=_ZERO_
  IF(.NOT.LDCUM(JL)) THEN
    KCBOT(JL)=-1
    PMFUB(JL)=_ZERO_
    PQU(JL,KLEV)=_ZERO_
    KTYPE(JL)=0
  ENDIF
ENDDO

! initalize various quantities
! note that liquid water and kinetic energy at cloud base is 
! preserved from cubase

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    if (jk /= kcbot(jl)) then 
      PLU(JL,JK)=_ZERO_
      ZKINE(JL,JK)=_ZERO_
    endif
    PMFU(JL,JK)=_ZERO_
    PMFUS(JL,JK)=_ZERO_
    PMFUQ(JL,JK)=_ZERO_
    PMFUL(JL,JK)=_ZERO_
    PLUDE(JL,JK)=_ZERO_
    PLGLAC(JL,JK)=_ZERO_
    PDMFUP(JL,JK)=_ZERO_
    ZLRAIN(JL,JK)=_ZERO_
    ZBUO(JL,JK)=_ZERO_
    IF(.NOT.LDCUM(JL).OR.KTYPE(JL) == 3) KLAB(JL,JK)=0
    IF(.NOT.LDCUM(JL).AND.PAPH(JL,JK) < 4.E4_JPRB) KCTOP0(JL)=JK
    PDMFEN(JL,JK)=_ZERO_
  ENDDO
ENDDO
!DIR$ IVDEP
!OCL NOVREC
DO JL=KIDIA,KFDIA
  IF(LDLAND(JL)) THEN
    ZDLAND(JL)=3.0E4_JPRB
    if(ldcum(jl)) then
      ZDPHI=PGEOH(JL,KCTOP0(JL))-PGEOH(JL,KCBOT(JL))
      IF(PTU(JL,KCTOP0(JL)) >= ZTGLACE) ZDLAND(JL)=ZDPHI
      ZDLAND(JL)=MAX(3.0E4_JPRB,ZDLAND(JL))
      ZDLAND(JL)=MIN(5.0E4_JPRB,ZDLAND(JL))
    endif
  ENDIF
  if(ktype(jl) == 3) LDCUM(JL)=.FALSE.
ENDDO

!----------------------------------------------------------------------

!     3.0          INITIALIZE VALUES AT cloud base LEVEL
!                  -------------------------------------

DO JL=KIDIA,KFDIA
  KCTOP(JL)=kcbot(jl)
  if(ldcum(jl)) then
    ikb=kcbot(jl)
    ZKINE(JL,ikb)=0.5*pwubase(jl)**2
    PMFU(JL,IKB)=PMFUB(JL)
    PMFUS(JL,IKB)=PMFUB(JL)*(RCPD*PTU(JL,IKB)+PGEOH(JL,IKB))
    PMFUQ(JL,IKB)=PMFUB(JL)*PQU(JL,IKB)
    PMFUL(JL,IKB)=PMFUB(JL)*PLU(JL,IKB)
  IF(LMFDUDV) THEN
  ! IKB=KLEV
  ! ikb=kcbot(jl)
    ikb=kdpl(jl)
    ZMFUU(JL)=PMFUB(JL)*PUU(JL,ikb) !*UPG PB
    ZMFUV(JL)=PMFUB(JL)*PVU(JL,ikb)
  ENDIF
  endif
ENDDO

!----------------------------------------------------------------------

!     4.           DO ASCENT: SUBCLOUD LAYER (KLAB=1) ,CLOUDS (KLAB=2)
!                  BY DOING FIRST DRY-ADIABATIC ASCENT AND THEN
!                  BY ADJUSTING T,Q AND L ACCORDINGLY IN *CUADJTQ*,
!                  THEN CHECK FOR BUOYANCY AND SET FLAGS ACCORDINGLY
!                  -------------------------------------------------

DO JK=KLEV-1,3,-1

!                  SPECIFY CLOUD BASE VALUES FOR MIDLEVEL CONVECTION
!                  IN *CUBASMC* IN CASE THERE IS NOT ALREADY CONVECTION
!                  ----------------------------------------------------

  IK=JK
  CALL CUBASMCN &
   &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
   &, IK &
   &, PTEN,     PQEN,     PQSEN,    PUEN,     PVEN &
   &, PVERVEL,  PGEO,     PGEOH,    LDCUM,    KTYPE,    KLAB &
   &, KCBOT,    PMFU,     PMFUB,    PENTR,    ZLRAIN &
   &, PTU,      PQU,      PLU,      PUU,      PVU &
   &, PMFUS,    PMFUQ,    PMFUL,    PDMFUP,   ZMFUU,    ZMFUV)

  IS=0
  DO JL=KIDIA,KFDIA
    ZPRECIP(JL)=_ZERO_
    LLO1(JL)=.FALSE.
    IS=IS+KLAB(JL,JK+1)
    IF(KLAB(JL,JK+1) == 0) KLAB(JL,JK)=0
    IF((ldcum(jl).and.KLAB(JL,JK+1) == 2).or.&
     &(ktype(jl) == 3 .and. KLAB(JL,JK+1) == 1)) THEN
      LLFLAG(JL)=.TRUE.
    ELSE
      LLFLAG(JL)=.FALSE.
    ENDIF
    IF(KLAB(JL,JK+1) > 0) THEN
      LLFLAGUV(JL)=.TRUE.
    ELSE
      LLFLAGUV(JL)=.FALSE.
    ENDIF
    ZPH(JL)=PAPH(JL,JK)
    IF(KTYPE(JL) == 3.AND.JK == KCBOT(JL)) THEN
      ZMFMAX=(PAPH(JL,JK)-PAPH(JL,JK-1))*ZCONS2
      IF(PMFUB(JL) > ZMFMAX) THEN
        ZFAC=ZMFMAX/PMFUB(JL)
        PMFU(JL,JK+1)=PMFU(JL,JK+1)*ZFAC
        PMFUS(JL,JK+1)=PMFUS(JL,JK+1)*ZFAC
        PMFUQ(JL,JK+1)=PMFUQ(JL,JK+1)*ZFAC
        ZMFUU(JL)=ZMFUU(JL)*ZFAC
        ZMFUV(JL)=ZMFUV(JL)*ZFAC
        PMFUB(JL)=ZMFMAX
      ENDIF
    ENDIF
  ENDDO

  IF(IS > 0) LLO3=.TRUE.


!*                  SPECIFY ENTRAINMENT RATES IN *CUENTR*
!                   -------------------------------------

  IK=JK
  CALL CUENTR &
   &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
   &, IK,       KLWMIN,   KTYPE,    KCBOT,    KCTOP0 &
   &, LDCUM,    LLO3 &
   &, PTENH,    PQENH,    PTENQ,    PAPH,     PAP &
   &, PMFU,     PENTR &
   &, ZPBASE,   ZDMFEN,   ZDMFDE )



!                  DO ADIABATIC ASCENT FOR ENTRAINING/DETRAINING PLUME
!                  ---------------------------------------------------

  IF(LLO3) THEN

    DO JL=KIDIA,KFDIA
      IF(LLFLAG(JL)) THEN
        ZDMFDE(JL)=MIN(ZDMFDE(JL),0.75_JPRB*PMFU(JL,JK+1))
        IF(JK < KCBOT(JL)) THEN
          ZMFMAX=(PAPH(JL,JK)-PAPH(JL,JK-1))*ZCONS2
          if(ktype(jl)==2.and.ptsphy>1800._JPRB) ZMFMAX=ZMFMAX*3._JPRB
          ZXS=MAX(PMFU(JL,JK+1)-ZMFMAX,_ZERO_)
          ZMFTEST=PMFU(JL,JK+1)+ZDMFEN(JL)-ZDMFDE(JL)
          ZCHANGE=MAX(ZMFTEST-ZMFMAX,_ZERO_)
          ZXE=MAX(ZCHANGE-ZXS,_ZERO_)
          ZDMFEN(JL)=ZDMFEN(JL)-ZXE
          ZCHANGE=ZCHANGE-ZXE
          ZDMFDE(JL)=ZDMFDE(JL)+ZCHANGE
        ENDIF

        PDMFEN(JL,JK) = ZDMFEN(JL)-ZDMFDE(JL)

        PMFU(JL,JK)=PMFU(JL,JK+1)+ZDMFEN(JL)-ZDMFDE(JL)
        ZQEEN=PQENH(JL,JK+1)*ZDMFEN(JL)
        ZSEEN=(RCPD*PTENH(JL,JK+1)+PGEOH(JL,JK+1))*ZDMFEN(JL)
        IF(PLITOT(JL,JK) > RLMIN) THEN
          ZLEEN=PLITOT(JL,JK)*ZDMFEN(JL)
        ELSE
          ZLEEN=_ZERO_
        ENDIF
        ZSCDE=(RCPD*PTU(JL,JK+1)+PGEOH(JL,JK+1))*ZDMFDE(JL)
        ZQUDE=PQU(JL,JK+1)*ZDMFDE(JL)
        PLUDE(JL,JK)=PLU(JL,JK+1)*ZDMFDE(JL)
        ZMFUSK=PMFUS(JL,JK+1)+ZSEEN-ZSCDE
        ZMFUQK=PMFUQ(JL,JK+1)+ZQEEN-ZQUDE
        ZMFULK=PMFUL(JL,JK+1)+ZLEEN-PLUDE(JL,JK)
        PLU(JL,JK)=ZMFULK*(_ONE_/MAX(RMFCMIN,PMFU(JL,JK)))
        PQU(JL,JK)=ZMFUQK*(_ONE_/MAX(RMFCMIN,PMFU(JL,JK)))
        PTU(JL,JK)=(ZMFUSK*(_ONE_/MAX(RMFCMIN,PMFU(JL,JK)))-&
         &PGEOH(JL,JK))/RCPD
        PTU(JL,JK)=MAX(100._JPRB,PTU(JL,JK))
        PTU(JL,JK)=MIN(400._JPRB,PTU(JL,JK))
        ZQOLD(JL)=PQU(JL,JK)
        ZLRAIN(JL,JK)=ZLRAIN(JL,JK+1)*(PMFU(JL,JK+1)-ZDMFDE(JL))*&
         &(_ONE_/MAX(RMFCMIN,PMFU(JL,JK)))
        ZLUOLD(JL)=PLU(JL,JK)
      ELSE
        ZQOLD(JL)=_ZERO_
      ENDIF
!*UPG PB
        ! reset to environmental values if below departure level
      IF ( JK > KDPL(JL) ) THEN
         PTU(JL,JK)=PTEN(JL,JK)      
         PQU(JL,JK)=PQEN(JL,JK)      
         PLU(JL,JK)=_ZERO_
         ZLUOLD(JL)=PLU(JL,JK)
      ENDIF
!*UPG PB
    ENDDO


!                  DO CORRECTIONS FOR MOIST ASCENT
!                  BY ADJUSTING T,Q AND L IN *CUADJTQ*
!                  -----------------------------------

    IK=JK
    ICALL=1
    CALL CUADJTQ &
     &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
     &, IK &
     &, ZPH,      PTU,      PQU,      LLFLAG,  ICALL )


  IF (LPHYLIN) THEN

!DIR$ IVDEP
!OCL NOVREC
    DO JL=KIDIA,KFDIA
      IF(LLFLAG(JL).AND.PQU(JL,JK) /= ZQOLD(JL)) THEN
          ZOEALFA   = _HALF_*(TANH(RLPAL1*(PTU(JL,JK  )-RLPTRC))+_ONE_)
          ZOEALFAP  = _HALF_*(TANH(RLPAL1*(PTU(JL,JK+1)-RLPTRC))+_ONE_)
          PLGLAC(JL,JK)=PLU(JL,JK)*((_ONE_-ZOEALFA)-(_ONE_-ZOEALFAP))
        PTU(JL,JK)=PTU(JL,JK)+RALFDCP*PLGLAC(JL,JK)
      ENDIF
    ENDDO

  ELSE

!DIR$ IVDEP
!OCL NOVREC
    DO JL=KIDIA,KFDIA
      IF(LLFLAG(JL).AND.PQU(JL,JK) /= ZQOLD(JL)) THEN
          PLGLAC(JL,JK)=PLU(JL,JK)*((_ONE_-FOEALFCU(PTU(JL,JK)))-&
           &(_ONE_-FOEALFCU(PTU(JL,JK+1))))
        PTU(JL,JK)=PTU(JL,JK)+RALFDCP*PLGLAC(JL,JK)
      ENDIF
    ENDDO

  ENDIF

    DO JL=KIDIA,KFDIA
      IF(LLFLAG(JL).AND.PQU(JL,JK) /= ZQOLD(JL)) THEN
        KLAB(JL,JK)=2
        PLU(JL,JK)=PLU(JL,JK)+ZQOLD(JL)-PQU(JL,JK)
        ZBC=PTU(JL,JK)*(_ONE_+RETV*PQU(JL,JK)-PLU(JL,JK+1)-ZLRAIN(JL,JK+1))
        ZBE=PTENH(JL,JK)*(_ONE_+RETV*PQENH(JL,JK))
        ZBUO(JL,JK)=ZBC-ZBE

! set flags in case of midlevel convection

        if(ktype(jl) == 3 .and. klab(jl,jk+1)== 1) then
          if(zbuo(JL,JK) > -_HALF_) then
            ldcum(jl)=.true.
            kctop(jl)=jk
            zkine(jl,jk)=_HALF_
          else
            KLAB(JL,JK)=0
            PMFU(JL,JK)=_ZERO_
            PLUDE(JL,JK)=_ZERO_
            PLU(JL,JK)=_ZERO_
          endif
        endif

        if(klab(jl,jk+1) == 2) then

          IF(ZBUO(JL,JK) < _ZERO_.AND.KLAB(JL,JK+1) == 2) THEN
            PTENH(JL,JK)=_HALF_*(PTEN(JL,JK)+PTEN(JL,JK-1))
            PQENH(JL,JK)=_HALF_*(PQEN(JL,JK)+PQEN(JL,JK-1))
            ZBUO(JL,JK)=ZBC-PTENH(JL,JK)*(_ONE_+RETV*PQENH(JL,JK))
          ENDIF
          ZBUOC=(ZBUO(JL,JK)/(PTENH(JL,JK)*(_ONE_+RETV*PQENH(JL,JK)))&
           &+ZBUO(JL,JK+1)/(PTENH(JL,JK+1)*(_ONE_+RETV*&
           &PQENH(JL,JK+1))))*_HALF_
          ZDKBUO=(PGEOH(JL,JK)-PGEOH(JL,JK+1))*ZFACBUO*ZBUOC
!
! either use entrainment rate or if zero
! use detrainmnet rate as a subsitute for 
! mixing and "pressure" gradient term in upper
! troposphere
!          
          if(zdmfen(jl) > _ZERO_)then
            ZDKEN=MIN(_ONE_,(1 + RG*CWDRAG)*&
             &ZDMFEN(JL)/MAX(RMFCMIN,PMFU(JL,JK+1)))
          else
            ZDKEN=MIN(_ONE_,(1 + RG*CWDRAG)*&
             &ZDMFDE(JL)/MAX(RMFCMIN,PMFU(JL,JK+1)))
          end if
          
          ZKINE(JL,JK)=(ZKINE(JL,JK+1)*(1-ZDKEN)+ZDKBUO)/(1+ZDKEN)
          IF(ZBUO(JL,JK) < _ZERO_.AND.KLAB(JL,JK+1) == 2) THEN
            ZKEDKE=ZKINE(JL,JK)/MAX(1.E-10_JPRB,ZKINE(JL,JK+1))
            ZKEDKE=MAX(_ZERO_,MIN(_ONE_,ZKEDKE))
            ZMFUN=SQRT(ZKEDKE)*PMFU(JL,JK+1)
            ZDMFDE(JL)=MAX(ZDMFDE(JL),PMFU(JL,JK+1)-ZMFUN)
            PLUDE(JL,JK)=PLU(JL,JK+1)*ZDMFDE(JL)
            PMFU(JL,JK)=PMFU(JL,JK+1)+ZDMFEN(JL)-ZDMFDE(JL)
          ENDIF
!*UPG PB
           ! Erase values if below departure level
          IF ( JK > KDPL(JL) ) THEN
             PMFU(JL,JK)=pMFU(JL,JK+1)
             ZKINE(JL,JK)=_HALF_
          ENDIF
!*UPG PB
          IF(ZKINE(JL,JK) > _ZERO_.AND.PMFU(JL,JK) > _ZERO_) THEN
            KCTOP(JL)=JK
            LLO1(JL)=.TRUE.
          ELSE
            KLAB(JL,JK)=0
            PMFU(JL,JK)=_ZERO_
            ZKINE(JL,JK)=_ZERO_
            ZDMFDE(JL)=PMFU(JL,JK+1)
            PLUDE(JL,JK)=PLU(JL,JK+1)*ZDMFDE(JL)
          ENDIF
          
! store detrainment rates for updraught

          if ( pmfu(jl,jk+1) > _ZERO_ ) then
           zrho=PAPH(JL,JK+1)/(RD*PTENH(JL,JK+1))
           zdelz=(PAPH(JL,JK+1)-PAPH(JL,JK))/(RG*ZRHO)
           pmfude_rate(jl,jk)=zdmfde(jl)/zdelz
          end if
          
        endif
      ENDIF
    ENDDO

!              CALCULATE PRECIPITATION RATE BY
!              ANALYTIC INTEGRATION OF EQUATION FOR L


    DO JL=KIDIA,KFDIA
      IF(LLO1(JL)) THEN
        IF(LDLAND(JL)) THEN
          ZDNOPRC=ZDLAND(JL)
        ELSE
          ZDNOPRC=1.5E4_JPRB
        ENDIF
        zdnoprc=_ZERO_
        IF(ZPBASE(JL)-PAPH(JL,JK) > ZDNOPRC .AND. PLU(JL,JK) > 1.E-10_JPRB) THEN
          ZWU=MIN(10._JPRB,SQRT(_TWO_*MAX(0.1_JPRB,ZKINE(JL,JK+1))))
          ZPRCON=ZPRCDGW/(0.75_JPRB*ZWU)

!           PARAMETERS FOR BERGERON-FINDEISEN PROCESS (T < -5C)

          ZDT=MIN(RTBERCU-RTICECU,MAX(RTBER-PTU(JL,JK),_ZERO_))
          ZCBF=1+CPRC2*SQRT(ZDT)
          ZZCO=ZPRCON*ZCBF
          ZLCRIT=CLCRIT/ZCBF

          ZDFI=PGEOH(JL,JK)-PGEOH(JL,JK+1)
          ZC=(PLU(JL,JK)-ZLUOLD(JL))
          ZD=ZZCO*(_ONE_-EXP(-(PLU(JL,JK)/ZLCRIT)**2))*ZDFI
          ZINT=EXP(-ZD)
          ZLNEW=ZLUOLD(JL)*ZINT+ZC/ZD*(_ONE_-ZINT)
          ZLNEW=MAX(_ZERO_,MIN(PLU(JL,JK),ZLNEW))
          ZLNEW=MIN(CLDMAX,ZLNEW)
          ZPRECIP(JL)=MAX(_ZERO_,ZLUOLD(JL)+ZC-ZLNEW)
          PDMFUP(JL,JK)=ZPRECIP(JL)*PMFU(JL,JK)
          ZLRAIN(JL,JK)=ZLRAIN(JL,JK)+ZPRECIP(JL)
          PLU(JL,JK)=ZLNEW
        ENDIF
      ENDIF
    ENDDO

  IF (LPHYLIN) THEN

    DO JL=KIDIA,KFDIA
      IF(LLO1(JL)) THEN
        IF(ZLRAIN(JL,JK) > _ZERO_) THEN
          ZVW=21.18_JPRB*ZLRAIN(JL,JK)**0.2_JPRB
          ZVI=CWIFRAC*ZVW
          ZALFAW=_HALF_*(TANH(RLPAL1*(PTU(JL,JK)-RLPTRC))+_ONE_)
          ZVV=ZALFAW*ZVW+(_ONE_-ZALFAW)*ZVI
          ZROLD=ZLRAIN(JL,JK)-ZPRECIP(JL)
          ZC=ZPRECIP(JL)
          ZWU=MIN(10._JPRB,SQRT(_TWO_*MAX(0.1_JPRB,ZKINE(JL,JK))))
          ZD=ZVV/ZWU
          ZINT=EXP(-ZD)
          ZRNEW=ZROLD*ZINT+ZC/ZD*(_ONE_-ZINT)
          ZRNEW=MAX(_ZERO_,MIN(ZLRAIN(JL,JK),ZRNEW))
          ZLRAIN(JL,JK)=ZRNEW
        ENDIF
      ENDIF
    ENDDO

  ELSE

    DO JL=KIDIA,KFDIA
      IF(LLO1(JL)) THEN
        IF(ZLRAIN(JL,JK) > _ZERO_) THEN
          ZVW=21.18_JPRB*ZLRAIN(JL,JK)**0.2_JPRB
          ZVI=CWIFRAC*ZVW
          ZALFAW=FOEALFCU(PTU(JL,JK))
          ZVV=ZALFAW*ZVW+(_ONE_-ZALFAW)*ZVI
          ZROLD=ZLRAIN(JL,JK)-ZPRECIP(JL)
          ZC=ZPRECIP(JL)
          ZWU=MIN(10._JPRB,SQRT(_TWO_*MAX(0.1_JPRB,ZKINE(JL,JK))))
          ZD=ZVV/ZWU
          ZINT=EXP(-ZD)
          ZRNEW=ZROLD*ZINT+ZC/ZD*(_ONE_-ZINT)
          ZRNEW=MAX(_ZERO_,MIN(ZLRAIN(JL,JK),ZRNEW))
          ZLRAIN(JL,JK)=ZRNEW
        ENDIF
      ENDIF
    ENDDO

  ENDIF

    DO JL=KIDIA,KFDIA
      IF(LLFLAG(JL)) THEN
        PMFUL(JL,JK)=PLU(JL,JK)*PMFU(JL,JK)
        PMFUS(JL,JK)=(RCPD*PTU(JL,JK)+PGEOH(JL,JK))*PMFU(JL,JK)
        PMFUQ(JL,JK)=PQU(JL,JK)*PMFU(JL,JK)
      ENDIF
    ENDDO
    IF(LMFDUDV) THEN
      DO JL=KIDIA,KFDIA
        IF(LLFLAGUV(JL)) THEN
          IF(KTYPE(JL) == 1.OR.KTYPE(JL) == 3) THEN
            IF(ZDMFEN(JL) == _ZERO_) THEN
              ZZ=3._JPRB
            ELSE
              ZZ=_TWO_
            ENDIF
          ELSE
            IF(ZDMFEN(JL) == _ZERO_) THEN
              ZZ=_ONE_
            ELSE
              ZZ=_ZERO_
            ENDIF
          ENDIF
          ZDMFEU=ZDMFEN(JL)+ZZ*ZDMFDE(JL)
          ZDMFDU=ZDMFDE(JL)+ZZ*ZDMFDE(JL)
          ZMFUU(JL)=ZMFUU(JL)+ZDMFEU*PUEN(JL,JK)-ZDMFDU*PUU(JL,JK+1)
          ZMFUV(JL)=ZMFUV(JL)+ZDMFEU*PVEN(JL,JK)-ZDMFDU*PVU(JL,JK+1)
          IF(PMFU(JL,JK) > 0.001_JPRB) THEN
            PUU(JL,JK)=ZMFUU(JL)*(_ONE_/PMFU(JL,JK))
            PVU(JL,JK)=ZMFUV(JL)*(_ONE_/PMFU(JL,JK))
          ENDIF
        ENDIF
!*UPG PB
           ! Erase values if below departure level
          IF ( JK > KDPL(JL) ) THEN
             PUU(JL,JK)=PUEN(JL,JK)
             PVU(JL,JK)=PVEN(JL,JK)
          ENDIF
!*UPG PB
      ENDDO
    ENDIF

  ENDIF
ENDDO


!----------------------------------------------------------------------

!     5.           FINAL CALCULATIONS 
!                  ------------------


DO JL=KIDIA,KFDIA
  IF(KCTOP(JL) == -1) LDCUM(JL)=.FALSE.
  KCBOT(JL)=MAX(KCBOT(JL),KCTOP(JL))
ENDDO


RETURN
END SUBROUTINE CUASCN
