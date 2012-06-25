SUBROUTINE CUASCN2 &
 & ( KIDIA,  KFDIA,    KLON,     KTDIA,    KLEV,&
 & LDRAIN1D,   PTSPHY,   PTEN,     PTENH,    PQENH,&
 & PGEO,     PGEOH,    PQEN,     PQSEN,&
 & PAP,      PAPH,&
 & PLGLAC,   PQPRCV,&
 & PBUOH,    PWUBASE,  LDCUM,    KTYPE,&
 & PTU,      PQU,      PLU,&
 & PMFU,     PMFUB,&
 & PMFUS,    PMFUQ,    PMFUL,    PLUDE,    PDMFUP,&
 & KCBOT,    KCTOP,    KSTUP, &
 & PMFUDE_RATE, PWMEAN, PERATEU )  

!          THIS ROUTINE DOES THE CALCULATIONS OF THE MASS-FLUX PROFILE
!          FOR THE SIMPLIFIED CUMULUS PARAMETERIZATION

!          P.LOPEZ           E.C.M.W.F.     Jan 2001

!          PURPOSE.
!          --------
!          TO PRODUCE MASS-FLUX PROFILE FOR SIMPLIFIED 
!          CONVECTIVE PARAMETRIZATION

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUMASTRN2*.

!          METHOD.
!          --------

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL
!    *KSTUP*        LEVEL AT WHICH THE UPDRAFT STARTS 

!    INPUT PARAMETERS (REAL):

!    *PTSPHY*       PHYSICS TIMESTEP                             S
!    *PTEN*         TEMPERATURE ON FULL LEVELS                   K 
!    *PGEO*         GEOPOTENTIAL                                 M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PQEN*         SPECIFIC HUMIDITY ON FULL LEVELS             KG/KG 
!    *PQSEN*        SATURATION SPECIFIC HUMIDITY ON FULL LEVELS  KG/KG 
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS          PA
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS          PA

!    UPDATED PARAMETERS (REAL):

!    *PTENH*        TEMPERATURE ON HALF LEVELS                   K 
!    *PQENH*        SPECIFIC HUMIDITY ON HALF LEVELS             KG/KG 
!    *PQPRCV*       CONVECTIVE PRECIPITATION CONTENT             KG/KG
!    *PBUOH*        BUOYANCY ON HALF-LEVELS                      M/S2
!    *PTU*          TEMPERATURE IN UPDRAFTS                      K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                   KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS             KG/KG

!    UPDATED PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    UPDATED PARAMETERS (INTEGER):

!    *KCTOP*        CLOUD TOP LEVEL

!    OUTPUT PARAMETERS (REAL):

!    *PMFU*         MASSFLUX IN UPDRAFTS                         KG/(M2*S)
!    *PMFUB*        MASSFLUX IN UPDRAFTS AT CLOUD BASE           KG/(M2*S)
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS         J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS           KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS             KG/(M2*S)
!    *PLUDE*        DETRAINED LIQUID WATER                       KG/(M2*S)
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS       KG/(M2*S)
!    *PMFUDE_RATE*  UPDRAFT DETRAINMENT RATE                     KG/(M2*S)
!    *PWMEAN*       MEAN UPDRAFT VELOCITY                         M/S
!    *PERATEU*      UPDRAFT ENTRAINMENT RATE                      

!          EXTERNALS
!          ---------

!          REFERENCE
!          ---------

!          MODIFICATIONS
!          -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P.Lopez       01-Oct-2005 Changed entrainment/detrainment 
!        P.Lopez       19-Oct-2007 Revised version to improve match to Tiedtke scheme
!        A.Geer        01-Oct-2008 LDRAIN1D name change to reflect usage

!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RETV,   RG,     RCPD,&
                    & RLVTT,  RLSTT, RTT  
USE YOECUMF2 , ONLY : ENTRPEN2, ENTRSCV2, RPRCON2, NJKT22, ENTRORG2
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES   ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RALFDCP ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R    ,RTBER    ,RTBERCU  
USE YOEPHLI  , ONLY : LPHYLIN

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDRAIN1D 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSPHY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTEN(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENH(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQENH(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH(KLON,KLEV+1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQEN(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLGLAC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQPRCV(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUOH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWUBASE(KLON) 
LOGICAL           ,INTENT(INOUT) :: LDCUM(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KTYPE(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFUB(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLUDE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMFUP(KLON,KLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCBOT(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCTOP(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSTUP(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMFUDE_RATE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWMEAN(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PERATEU(KLON,KLEV) 

!     LOCAL SCALAR ARRAYS
REAL(KIND=JPRB) ::  ZWU2H(KLON,KLEV), ZSUH(KLON,KLEV) 
REAL(KIND=JPRB) ::  ZSENH(KLON,KLEV)
REAL(KIND=JPRB) ::  ZERATE(KLON,KLEV), ZDERATE(KLON,KLEV)
REAL(KIND=JPRB) ::  ZPMID(KLON)
REAL(KIND=JPRB) ::  ZDPMEAN(KLON)
REAL(KIND=JPRB) ::  ZQOLD(KLON), ZPH(KLON), ZRATQS(KLON)
REAL(KIND=JPRB) ::  ZENT(KLON), ZDET(KLON), ZEPSORG(KLON), ZDZ(KLON)

LOGICAL :: LLTEST(KLON)

INTEGER(KIND=JPIM) :: JK, JL, IKB, JKT2, IK, ICALL, IKS

REAL(KIND=JPRB) :: ZEPS, ZBUOF, ZAW, ZBW
REAL(KIND=JPRB) :: ZDEL, ZRG, ZCONS1
REAL(KIND=JPRB) :: ZRCPD, ZLUOLD
REAL(KIND=JPRB) :: ZPRCDGW, Z_CLCRIT, Z_CPRC2, ZPRCON, ZDT, ZZCO, ZC
REAL(KIND=JPRB) :: ZLCRIT, ZDFI, ZDT1, ZLCRITI, ZCBFI, ZEXP, ZSQRT
REAL(KIND=JPRB) :: ZFACT2, ZFACT22, ZFACT3, ZFACT4, ZFACT7, ZFACTQS
REAL(KIND=JPRB) :: ZD, ZCOND, ZINT, ZLNEW, ZCBF, ZWU, ZWU0, Z1ZD
REAL(KIND=JPRB) :: ZQCMAX, ZLMAX, ZTVENH, ZTVUH, ZRH, ZRHFACT, ZFAC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cuadjtq.intfb.h"
#include "cuadjtqs.intfb.h"

#include "fcttre.h"
!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUASCN2',0,ZHOOK_HANDLE)

!*    1.           SPECIFY PARAMETERS
!                  ------------------

ZAW=0.5_JPRB/(1.0_JPRB+0.5_JPRB)
ZBW=1.0_JPRB+(3._JPRB/8._JPRB)*0.506_JPRB/0.2_JPRB
ZQCMAX=5.E-03_JPRB
ZPRCDGW=RPRCON2/RG
Z_CLCRIT=0.5E-3_JPRB
Z_CPRC2=0.5_JPRB
ZRCPD=1.0_JPRB/RCPD
ZRG=1.0_JPRB/RG
ZCONS1=3.0_JPRB/1.5E+04_JPRB

JKT2=NJKT22

!----------------------------------------------------------------------

!     2.           SET DEFAULT VALUES
!                  ------------------

DO JL=KIDIA,KFDIA
  IF(.NOT.LDCUM(JL)) THEN
    KCBOT(JL)=-1
    KCTOP(JL)=-1
    KTYPE(JL)=0
    KSTUP(JL)=-1
  ELSE
    ZPMID(JL)=0.5_JPRB*(PAPH(JL,KCTOP(JL))+PAPH(JL,KCBOT(JL)))
  ENDIF
  ZEPSORG(JL) = 0.0_JPRB
ENDDO

! initialize various quantities

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PMFU(JL,JK)=0.0_JPRB
    PMFUS(JL,JK)=0.0_JPRB
    PMFUQ(JL,JK)=0.0_JPRB
    PMFUL(JL,JK)=0.0_JPRB
    PLUDE(JL,JK)=0.0_JPRB
    PDMFUP(JL,JK)=0.0_JPRB
    ZWU2H(JL,JK)=0.0_JPRB
    PMFUDE_RATE(JL,JK)=0.0_JPRB
    ZSENH(JL,JK)=RCPD*PTENH(JL,JK)+PGEOH(JL,JK)
    ZSUH(JL,JK)=0.0_JPRB
    PERATEU(JL,JK)=0.0_JPRB
    ZERATE(JL,JK)=0.0_JPRB
    ZDERATE(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

!----------------------------------------------------------------------

!     3.0          INITIALIZE VALUES AT cloud base LEVEL
!                  -------------------------------------

DO JL=KIDIA,KFDIA
  KCTOP(JL)=KCBOT(JL)
  PWMEAN(JL)=0.0_JPRB
  ZDPMEAN(JL)=0.0_JPRB
  IF (LDCUM(JL)) THEN
    IKB=KCBOT(JL)
    IKS=KSTUP(JL)-1
    ZWU2H(JL,IKB)=PWUBASE(JL)**2
    PMFU(JL,IKB)=PMFUB(JL)
    PMFUS(JL,IKB)=PTU(JL,IKB)
    PMFUQ(JL,IKB)=PQU(JL,IKB)
    PMFUL(JL,IKB)=PLU(JL,IKB)
    PDMFUP(JL,IKB)=PQPRCV(JL,IKB)*PMFU(JL,IKB)
    ZSUH(JL,IKB)=RCPD*PTU(JL,IKB)+PGEOH(JL,IKB)
    DO JK=1,IKB-1
      PLU(JL,JK)=0.0_JPRB
      PLGLAC(JL,JK)=0.0_JPRB 
      PQPRCV(JL,JK)=0.0_JPRB 
      PBUOH(JL,JK)=0.0_JPRB 
    ENDDO 
!LLL Initialise buoyancy to zero at cloud base to mimic Tietdke scheme
    PBUOH(JL,IKB)=0.0_JPRB 
  ENDIF
ENDDO

!----------------------------------------------------------------------

!     4.0          COMPUTE MASS-FLUX PROFILE
!                  -------------------------

DO JK=KLEV-1,JKT2,-1
  DO JL=KIDIA,KFDIA
    LLTEST(JL)=(LDCUM(JL) .AND. JK < KCBOT(JL) .AND.&
             & PMFU(JL,JK+1) > 0.0_JPRB .AND. ZWU2H(JL,JK+1) > 0.0_JPRB)
    IF (LLTEST(JL)) THEN  

      IKB=KCBOT(JL)

      ZDZ(JL) = (PGEOH(JL,JK) - PGEOH(JL,JK+1))*ZRG

      IF (KTYPE(JL) == 2) THEN
        ZEPS = ENTRSCV2
        ZEPSORG(JL) = 0.0_JPRB
      ELSE 
        ZEPS = ENTRPEN2
        IF (JK == KCBOT(JL)-1) THEN
          ZFACT4 = 1.0_JPRB/PQSEN(JL,JK)
          ZRH = PQEN(JL,JK)*ZFACT4
          ZEPSORG(JL)=-RG*ENTRORG2*(MIN(1.0_JPRB,ZRH)-1.0_JPRB)*ZDZ(JL)
          ZEPSORG(JL)=MIN(0.4_JPRB,ZEPSORG(JL))
        ENDIF
      ENDIF

      ZDEL = ZEPS * 1.2_JPRB
      ZFACT7=1.0_JPRB/PQSEN(JL,IKB)
      ZRATQS(JL) = PQSEN(JL,JK)*ZFACT7
      ZEPS = 4.0_JPRB * ZEPS * MIN(1.0_JPRB,ZRATQS(JL))**2

      ZENT(JL) = ZDZ(JL)*ZEPS + ZEPSORG(JL)
      ZDET(JL) = ZDZ(JL)*ZDEL

      PQU(JL,JK) = PQU(JL,JK+1) *(1.0_JPRB-ZENT(JL)) + PQENH(JL,JK+1)*ZENT(JL)
      ZSUH(JL,JK)= ZSUH(JL,JK+1)*(1.0_JPRB-ZENT(JL)) + ZSENH(JL,JK+1)*ZENT(JL) 
      ZQOLD(JL)  = PQU(JL,JK)
      PTU (JL,JK) = (ZSUH(JL,JK)-PGEOH(JL,JK))*ZRCPD
      ZPH (JL) = PAPH(JL,JK)

    ENDIF
  ENDDO

  IK=JK
  IF (LPHYLIN .OR. LDRAIN1D) THEN
    ICALL=1
    CALL CUADJTQS &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IK,&
     & ZPH,        PTU,      PQU,      LLTEST,   ICALL)  
  ELSE
    ICALL=1
    CALL CUADJTQ &
     & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     & IK,&
     & ZPH,        PTU,      PQU,      LLTEST,   ICALL)  
  ENDIF

  DO JL=KIDIA,KFDIA
    IF (LLTEST(JL)) THEN  

      IKB=KCBOT(JL)

! condensation 

      ZCOND=MAX(ZQOLD(JL)-PQU(JL,JK),0.0_JPRB)

! microphysics

      ZLUOLD=PLU(JL,JK+1)
      ZLMAX=MAX(ZLUOLD+ZCOND,0.0_JPRB)

      IF(ZLMAX > 3.E-04_JPRB) THEN
        ZWU0=SQRT(ZWU2H(JL,JK+1))
! Note: 0.447 corresponds to threshold of 0.1 for kinetic energy (m2/s2)
        ZWU=MIN(15._JPRB,MAX(0.447_JPRB,ZWU0))
        ZPRCON=ZPRCDGW/(0.75_JPRB*ZWU)
        ZDT1=RTBER-PTU(JL,JK)
        ZDT=MIN(RTBERCU-RTICECU,MAX(ZDT1,0.0_JPRB))
        ZSQRT=SQRT(ZDT)
        ZCBF=1.0_JPRB+Z_CPRC2*ZSQRT
        ZZCO=ZPRCON*ZCBF
        ZCBFI=1.0_JPRB/ZCBF
        ZLCRIT=Z_CLCRIT*ZCBFI
        ZDFI=PGEOH(JL,JK)-PGEOH(JL,JK+1)
        ZC=ZLMAX-ZLUOLD
        ZLCRITI=1.0_JPRB/ZLCRIT
        ZEXP=EXP(-(ZLMAX*ZLCRITI)**2)
        ZD=ZZCO*ZDFI*(1.0_JPRB-ZEXP)
        ZINT=EXP(-ZD)
        Z1ZD=1.0_JPRB/ZD
        ZLNEW=ZLUOLD*ZINT+ZC*Z1ZD*(1.0_JPRB-ZINT)
        ZLNEW=MAX(0.0_JPRB,MIN(ZLMAX,ZLNEW))
      ELSE
        ZLNEW=ZLMAX
      ENDIF

      ZLNEW=MIN(ZQCMAX,ZLNEW)
      PQPRCV(JL,JK)=MAX(0.0_JPRB,ZLMAX-ZLNEW)
      PLU(JL,JK)=ZLNEW

! frozen water

      PLGLAC(JL,JK)=ZCOND*((1.0_JPRB-FOEALFCU(PTU(JL,JK)))&
                 & -(1.0_JPRB-FOEALFCU(PTU(JL,JK+1))))   
                
! update dry static energy after condensation + freezing

      ZSUH(JL,JK) = RCPD*(PTU(JL,JK)+RALFDCP*PLGLAC(JL,JK))+PGEOH(JL,JK)
      
! Buoyancy on half and full levels
         
      ZTVUH        = PTU(JL,JK)*(1.0_JPRB+RETV*PQU(JL,JK)-PLU(JL,JK+1) &
                 & - PQPRCV(JL,JK+1)) + RALFDCP*PLGLAC(JL,JK)
      ZTVENH       = PTENH(JL,JK)*(1.0_JPRB+RETV*PQENH(JL,JK)) 
      ZFACT2 = 1.0_JPRB/ZTVENH
      ZFACT22 = ZFACT2
      PBUOH(JL,JK) = RG*(ZTVUH-ZTVENH)*ZFACT2

      IF (PBUOH(JL,JK) < 0.0_JPRB .AND. PLU(JL,JK) > 0.0_JPRB) THEN
        PTENH(JL,JK) = 0.5_JPRB*(PTEN(JL,JK)+PTEN(JL,JK-1))
        PQENH(JL,JK) = 0.5_JPRB*(PQEN(JL,JK)+PQEN(JL,JK-1))
        ZSENH(JL,JK) = RCPD*PTENH(JL,JK)+PGEOH(JL,JK)
        ZTVENH = PTENH(JL,JK)*(1.0_JPRB+RETV*PQENH(JL,JK))
        ZFACT22 = 1.0_JPRB/ZTVENH
        PBUOH(JL,JK) = RG*(ZTVUH-ZTVENH)*ZFACT22
      ENDIF 

      ZBUOF = (PBUOH(JL,JK) + PBUOH(JL,JK+1))*0.5_JPRB

! Solve kinetic energy equation

      ZWU2H(JL,JK) = (ZWU2H(JL,JK+1)*(1.0_JPRB-ZBW*ZENT(JL))&
         & + 2.0_JPRB*ZAW*ZBUOF*ZDZ(JL))/(1.0_JPRB+ZBW*ZENT(JL))  

! Accumulate updraught kinetic energy in the vertical

      PWMEAN(JL)  = PWMEAN(JL)  + ZWU2H(JL,JK)*(PAPH(JL,JK+1) - PAPH(JL,JK))
      ZDPMEAN(JL) = ZDPMEAN(JL) + PAPH(JL,JK+1) - PAPH(JL,JK)

! Entrainment and detrainment according to variation of kinetic energy
! on the vertical.

      IF (ZWU2H(JL,JK) >= ZWU2H(JL,JK+1)) THEN
        PMFU(JL,JK) = PMFU(JL,JK+1)*(1.0_JPRB+ZENT(JL)-ZDET(JL))
        PLUDE(JL,JK) = ZDET(JL)*PLU(JL,JK+1)
        PMFUDE_RATE(JL,JK) = ZDET(JL)*PMFU(JL,JK+1)
      ELSE
! Organised detrainment
        IF (PBUOH(JL,JK) < 0.0_JPRB .AND. PLU(JL,JK) > 0.0_JPRB) THEN
          ZFACT3=1.0_JPRB/ZWU2H(JL,JK+1)
          ZDET(JL)=MAX(ZDET(JL),1.0_JPRB-MAX(0.0_JPRB,ZWU2H(JL,JK)*ZFACT3))
        ENDIF
        IF (ZWU2H(JL,JK) > 0.0_JPRB) THEN
          PMFU(JL,JK) = PMFU(JL,JK+1)*(1.0_JPRB+ZENT(JL)-ZDET(JL))
          PLUDE(JL,JK) = ZDET(JL)*PLU(JL,JK+1)
          PMFUDE_RATE(JL,JK) = ZDET(JL)*PMFU(JL,JK+1)
        ENDIF
      ENDIF
 
      IF (PMFU(JL,JK) <= 0.0_JPRB .OR. ZWU2H(JL,JK) <= 0.0_JPRB &
        & .OR. ZBUOF == 0.0_JPRB) THEN
        KCTOP(JL)=JK+1
        PMFU(JL,JK)=0.0_JPRB
        PLUDE(JL,JK)=PLU(JL,JK+1)
        ZDET(JL)=1.0_JPRB
        PMFUDE_RATE(JL,JK)=PMFU(JL,JK+1)
      ENDIF

! Store entrainment and detrainment rates for momentum computations
      ZERATE (JL,JK)=ZENT(JL)
      ZDERATE(JL,JK)=ZDET(JL)

! Organised entrainment for next level
      IF (KTYPE(JL) /= 2 .AND. ZBUOF > -0.2_JPRB*RG*ZFACT22 .AND. &
        & PLU(JL,JK+1) > 0.0_JPRB) THEN
        ZFACTQS=MIN(1.0_JPRB,ZRATQS(JL))**3
        ZFACT4=1.0_JPRB/PQSEN(JL,JK)
        ZRH=PQEN(JL,JK)*ZFACT4
        ZRHFACT=0.30_JPRB-(MIN(1.0_JPRB,ZRH)-1.0_JPRB)
        ZEPSORG(JL)=RG*ENTRORG2*ZRHFACT*ZDZ(JL)*ZFACTQS
        ZEPSORG(JL)=MIN(0.4_JPRB,ZEPSORG(JL))
      ELSE
        ZEPSORG(JL)=0.0_JPRB
      ENDIF

      PMFUS (JL,JK)=PTU(JL,JK)
      PMFUQ (JL,JK)=PQU(JL,JK)
      PMFUL (JL,JK)=PLU(JL,JK)
      PDMFUP(JL,JK)=PQPRCV(JL,JK)*PMFU(JL,JK)
    ENDIF
  ENDDO
ENDDO

! Average updraught velocity
DO JL=KIDIA,KFDIA
  IF(LDCUM(JL)) THEN
    IF (ZDPMEAN(JL) > 1.0_JPRB) THEN
      ZFACT2=1.0_JPRB/ZDPMEAN(JL)
      PWMEAN(JL)=PWMEAN(JL)*ZFACT2
    ENDIF
    PWMEAN(JL)=MAX(1.E-2_JPRB,PWMEAN(JL))
    PWMEAN(JL)=SQRT(PWMEAN(JL))
  ENDIF
ENDDO

! Disregard single layer convective clouds
! to avoid problem in CAPE closure.
DO JL=KIDIA,KFDIA
  IF (LDCUM(JL) .AND. KCTOP(JL) == KCBOT(JL)) THEN
    LDCUM(JL)=.FALSE.
    KCTOP(JL)=-2
    KCBOT(JL)=-2
    KTYPE(JL)=0
    PWMEAN(JL)=0.0_JPRB
    DO JK=1,KLEV
      ZERATE(JL,JK)=0.0_JPRB
      ZDERATE(JL,JK)=0.0_JPRB
    ENDDO
  ENDIF
ENDDO

! Updraught modified entrainment rates for momentum computations
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF (LDCUM(JL)) THEN
      ZFAC=0.0_JPRB
      IF (KTYPE(JL) == 1 .OR. KTYPE(JL) == 3) ZFAC=2.0_JPRB
      IF (KTYPE(JL) == 1 .AND. JK <= KCTOP(JL)+2) ZFAC=3.0_JPRB
      PERATEU(JL,JK)=ZERATE(JL,JK)+ZFAC*ZDERATE(JL,JK)
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('CUASCN2',1,ZHOOK_HANDLE)
END SUBROUTINE CUASCN2
