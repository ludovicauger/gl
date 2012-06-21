      SUBROUTINE CUCALLNTL
     &  (  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV
     &  ,  KSTEP,    KSTART,   LDZERO,   LDLAND
     &  ,  PTSPHY
     &  ,  PTM15,    PQM15,    PUM15,    PVM15
     &  ,  PVERVEL5, PQHFL5,   PAHFS5,   PAPHM15
     &  ,  PAP5,     PAPH5,    PGEO5,    PGEOH5
     &  ,  PTENT5,   PTENQ5,   PTENU5,   PTENV5,  PARPRC5
     &  ,  KTOPC,    KBASEC,   KTYPE
     &  ,  KCBOT,    KCTOP,    KBOTSC,   LDCUM,   LDSC
     &  ,  PLU5,     PLUDE5,   PMFU5,    PMFD5
     &  ,  PDIFCQ5,  PDIFCS5,  PFHPCL5,  PFHPCN5
     &  ,  PFPLCL5,  PFPLCN5,  PSTRCU5,  PSTRCV5, PFCQLF5,PFCQIF5
     &  ,  PTM1,     PQM1,     PUM1,     PVM1
     &  ,  PVERVEL,  PQHFL,    PAHFS,    PAPHM1
     &  ,  PAP,      PAPH,     PGEO,     PGEOH
     &  ,  PTENT,    PTENQ,    PTENU,    PTENV,   PARPRC
     &  ,  PLU,      PLUDE,    PMFU,     PMFD
     &  ,  PDIFCQ,   PDIFCS,   PFHPCL,   PFHPCN
     &  ,  PFPLCL,   PFPLCN,   PSTRCU,   PSTRCV,  PFCQLF ,PFCQIF)

!          *CUCALLNTL* - MASTER ROUTINE - PROVIDES INTERFACE FOR:
!                       *CUMASTRNTL* (CUMULUS PARAMETERIZATION)
!                       *CUCCDIATL* (CUMULUS CLOUDS FOR RADIATION)
!                       *CUSTRATTL* (PBL_STRATOCUMULUS)

!           J.F. MAHFOUF   E.C.M.W.F.     05/12/96

!           Adapted from 

!           M.TIEDTKE      E.C.M.W.F.     12/1989

!**   PURPOSE.
!     --------

!          *CUCALLNTL* - INTERFACE FOR *CUMASTRNTL*,*CUCCDIATL* AND *CUSTRATTL*:
!                        PROVIDES INPUT FOR CUMASTRNTL, CUCCDIANTL AND CUSTRATTL.
!                        RECEIVES UPDATED TENDENCIES, PRECIPITATION
!                        AND CONVECTIVE CLOUD PARAMETERS FOR RADIATION.

!**   INTERFACE.
!     ----------

!          *CUCALLNTL* IS CALLED FROM *CALLPARTL*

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

!    *LDZERO*       TRUE IF NO UPDATING OF TENDENCIES
!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)

!     INPUT PARAMETERS (REAL)

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                     S
!    *PTM15*        TEMPERATURE (T-1)                           (Trajectory)
!    *PQM15*        SPECIFIC HUMIDITY (T-1)                     (Trajectory)
!    *PUM15*        X-VELOCITY COMPONENT (T-1)                  (Trajectory)
!    *PVM15*        Y-VELOCITY COMPONENT (T-1)                  (Trajectory)
!    *PVERVEL5*     VERTICAL VELOCITY                           (Trajectory)
!    *PQHFL5*       MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)      (Trajectory)
!    *PAHFS5*       SENSIBLE HEAT FLUX                          (Trajectory)
!    *PAPHM15*      PRESSURE ON HALF LEVELS                     (Trajectory)
!    *PAP5*         PROVISIONAL PRESSURE ON FULL LEVELS         (Trajectory)
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS         (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                (Trajectory)
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                 (Trajectory)

!    *PTM1*         TEMPERATURE (T-1)                             K
!    *PQM1*         SPECIFIC HUMIDITY (T-1)                       KG/KG
!    *PUM1*         X-VELOCITY COMPONENT (T-1)                    M/S
!    *PVM1*         Y-VELOCITY COMPONENT (T-1)                    M/S
!    *PVERVEL*      VERTICAL VELOCITY                             PA/S
!    *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)     KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                            W/M2
!    *PAPHM1*       PRESSURE ON HALF LEVELS                       PA
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS           PA 
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2

!    UPDATED PARAMETERS (REAL):

!    *PTENT5*       TEMPERATURE TENDENCY                       (Trajectory)
!    *PTENQ5*       MOISTURE TENDENCY                          (Trajectory)
!    *PTENU5*       TENDENCY OF U-COMP. OF WIND                (Trajectory)
!    *PTENV5*       TENDENCY OF V-COMP. OF WIND                (Trajectory)
!    *PARPRC5       ACCUMULATED PRECIPITATION AMMOUNT          (Trajectory)
!                   FOR RADIATION CALCULATION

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

!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS          (Trajectory)
!    *PLUDE5*       DETRAINED LIQUID WATER                    (Trajectory) 
!    *PMFU5*        MASSFLUX UPDRAFTS                         (Trajectory) 
!    *PMFD5*        MASSFLUX DOWNDRAFTS                       (Trajectory) 
!    *PDIFCQ5*      CONVECTIVE FLUX OF SPECIFIC HUMIDITY      (Trajectory) 
!    *PDIFCS5*      CONVECTIVE FLUX OF HEAT                   (Trajectory) 
!    *PFHPCL5*      ENTHALPY FLUX DUE TO CONVECTIVE RAIN      (Trajectory) 
!    *PFHPCN5*      ENTHALPY FLUX DUE TO CONVECTIVE SNOW      (Trajectory) 
!    *PFPLCL5*      CONVECTIVE RAIN FLUX                      (Trajectory) 
!    *PFPLCN5*      CONVECTIVE SNOW FLUX                      (Trajectory) 
!    *PSTRTU5*      CONVECTIVE FLUX OF U-MOMEMTUM             (Trajectory)
!    *PSTRTV5*      CONVECTIVE FLUX OF V-MOMEMTUM             (Trajectory)
!    *PFCQLF5*      CONVECTIVE CONDENSATION FLUX LIQUID       (Trajectory) 
!    *PFCQIF5*      CONVECTIVE CONDENSATION FLUX ICE          (Trajectory) 

!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS            KG/KG
!    *PLUDE*        DETRAINED LIQUID WATER                      KG/(M3*S)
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



!     EXTERNALS.
!     ----------

!          CUMASTRNTL
!          CUCCDIATL
!          CUSTRATTL

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
!             96-09-20 : Modified to work with diagnostic
!                                            cloud scheme D.GREGORY

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,R        ,RV       ,RCPD     ,
     &            RCPV     ,RETV     ,RCW      ,RCS      ,RLVTT    ,
     &            RLSTT    ,RTT      ,RALPW    ,RBETW    ,RGAMW    ,
     &            RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,
     &            RGAMD
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,
     &            R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOEPHY   , ONLY : LEPCLD
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1

      IMPLICIT LOGICAL (L)


      REAL     PTM15(KLON,KLEV),       PQM15(KLON,KLEV)
     &  ,      PUM15(KLON,KLEV),       PVM15(KLON,KLEV)
     &  ,      PTENT5(KLON,KLEV),      PTENQ5(KLON,KLEV)
     &  ,      PTENU5(KLON,KLEV),      PTENV5(KLON,KLEV)
     &  ,      PVERVEL5(KLON,KLEV),    PGEO5(KLON,KLEV)
     &  ,      PAP5(KLON,KLEV),        PAPH5(KLON,KLEV+1)
     &  ,      PQHFL5(KLON,KLEV+1),    PGEOH5(KLON,KLEV+1)
     &  ,      PAPHM15(KLON,KLEV+1),   PLU5(KLON,KLEV)
     &  ,      PLUDE5(KLON,KLEV),      PMFU5(KLON,KLEV)
     &  ,      PMFD5(KLON,KLEV),       PAHFS5(KLON,KLEV+1)
      REAL     PARPRC5(KLON)

      REAL     PTM1(KLON,KLEV),        PQM1(KLON,KLEV)
     &  ,      PUM1(KLON,KLEV),        PVM1(KLON,KLEV)
     &  ,      PTENT(KLON,KLEV),       PTENQ(KLON,KLEV)
     &  ,      PTENU(KLON,KLEV),       PTENV(KLON,KLEV)
     &  ,      PVERVEL(KLON,KLEV),     PGEO(KLON,KLEV)
     &  ,      PAP(KLON,KLEV),         PAPH(KLON,KLEV+1)
     &  ,      PQHFL(KLON,KLEV+1),     PGEOH(KLON,KLEV+1)
     &  ,      PAPHM1(KLON,KLEV+1),    PLU(KLON,KLEV)
     &  ,      PLUDE(KLON,KLEV),       PMFU(KLON,KLEV)
     &  ,      PMFD(KLON,KLEV),        PAHFS(KLON,KLEV+1)
      REAL     PARPRC(KLON)

      REAL     PDIFCQ5(KLON,KLEV+1),   PDIFCS5(KLON,KLEV+1)
     &  ,      PFHPCL5(KLON,KLEV+1),   PFHPCN5(KLON,KLEV+1)
     &  ,      PFPLCL5(KLON,KLEV+1),   PFPLCN5(KLON,KLEV+1)
     &  ,      PSTRCU5(KLON,KLEV+1),   PSTRCV5(KLON,KLEV+1)
     &  ,      PFCQLF5(KLON,KLEV+1),   PFCQIF5(KLON,KLEV+1)

      REAL     PDIFCQ(KLON,KLEV+1),    PDIFCS(KLON,KLEV+1)
     &  ,      PFHPCL(KLON,KLEV+1),    PFHPCN(KLON,KLEV+1)
     &  ,      PFPLCL(KLON,KLEV+1),    PFPLCN(KLON,KLEV+1)
     &  ,      PSTRCU(KLON,KLEV+1),    PSTRCV(KLON,KLEV+1)
     &  ,      PFCQLF(KLON,KLEV+1),    PFCQIF(KLON,KLEV+1)

      INTEGER  KTOPC(KLON),            KBASEC(KLON),
     &         KTYPE(KLON)
      LOGICAL  LDLAND(KLON)  

      REAL     ZTP15(KLON,KLEV),       ZQP15(KLON,KLEV),
     &         ZUP15(KLON,KLEV),       ZVP15(KLON,KLEV),
     &         ZTU5(KLON,KLEV),        ZQU5(KLON,KLEV),
     &         ZQSAT5(KLON,KLEV),      ZRAIN5(KLON) 

      REAL     ZTP1(KLON,KLEV),        ZQP1(KLON,KLEV),
     &         ZUP1(KLON,KLEV),        ZVP1(KLON,KLEV),
     &         ZTU(KLON,KLEV),         ZQU(KLON,KLEV),
     &         ZQSAT(KLON,KLEV),       ZRAIN(KLON)       
      INTEGER  KCBOT(KLON),            KCTOP(KLON),
     &         KBOTSC(KLON)
      LOGICAL  LDCUM(KLON),            LDSC(KLON)
!-----------------------------------------------------------------------

      REAL ZQEA5(KLON,KLEV)
     &  ,  ZTEA5(KLON,KLEV)
     &  ,  ZVEA5(KLON,KLEV)
     &  ,  ZUEA5(KLON,KLEV)
     &  ,  ZENTHD5(KLON,KLEV),ZENTHS5(KLON,KLEV)
      REAL ZCONDFLL5(KLON),ZCONDFLN5(KLON)

      REAL ZQEA(KLON,KLEV)
     &  ,  ZTEA(KLON,KLEV)
     &  ,  ZVEA(KLON,KLEV)
     &  ,  ZUEA(KLON,KLEV)
     &  ,  ZENTHD(KLON,KLEV),ZENTHS(KLON,KLEV)
      REAL ZCONDFLL(KLON),ZCONDFLN(KLON)


!DIR$ VFUNCTION EXPHF
#include "fcttrm.h"
#include "fcttre.h"

!-----------------------------------------------------------------------

!*    0.1          STORE T,Q,X,Y TENDENCIES FOR FLUX COMPUTATIONS
!*                 ----------------------------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZQEA (JL,JK)=PTENQ (JL,JK)
          ZQEA5(JL,JK)=PTENQ5(JL,JK)
          ZTEA (JL,JK)=PTENT (JL,JK)
          ZTEA5(JL,JK)=PTENT5(JL,JK)
          ZVEA (JL,JK)=PTENV (JL,JK)
          ZVEA5(JL,JK)=PTENV5(JL,JK)
          ZUEA (JL,JK)=PTENU (JL,JK)
          ZUEA5(JL,JK)=PTENU5(JL,JK)
          ZENTHD5(JL,JK)=0.
          ZENTHS5(JL,JK)=0.
        ENDDO
      ENDDO
      DO JK=1,KLEV+1
        DO JL=KIDIA,KFDIA
          PFPLCL5(JL,JK)=0.0
          PFPLCN5(JL,JK)=0.0
        ENDDO
      ENDDO




!-----------------------------------------------------------------------

!*    1.           CALCULATE T,Q AND QS AT MAIN LEVELS
!*                 -----------------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZTP1 (JL,JK)=PTM1 (JL,JK)+PTENT (JL,JK)*PTSPHY
          ZTP15(JL,JK)=PTM15(JL,JK)+PTENT5(JL,JK)*PTSPHY
          ZQP1 (JL,JK)=PQM1 (JL,JK)+PTENQ (JL,JK)*PTSPHY
          ZQP15(JL,JK)=PQM15(JL,JK)+PTENQ5(JL,JK)*PTSPHY
          ZUP1 (JL,JK)=PUM1 (JL,JK)+PTENU (JL,JK)*PTSPHY
          ZUP15(JL,JK)=PUM15(JL,JK)+PTENU5(JL,JK)*PTSPHY
          ZVP1 (JL,JK)=PVM1 (JL,JK)+PTENV (JL,JK)*PTSPHY
          ZVP15(JL,JK)=PVM15(JL,JK)+PTENV5(JL,JK)*PTSPHY
        ENDDO
      ENDDO

      CALL SATURTL (KIDIA , KFDIA , KLON  , KTDIA , KLEV,
     &              PAP5  , ZTP15 , ZQSAT5, 
     &              PAP   , ZTP1  , ZQSAT   )

      DO JL=KIDIA,KFDIA
        ZRAIN5(JL)=0.
        LDCUM(JL)=.FALSE.
      ENDDO


!-----------------------------------------------------------------------

!*    2.     CALL 'CUMASTRNTL'(MASTER-ROUTINE FOR CUMULUS PARAMETERIZATION) 
!*           -------------------------------------------------------------- 


      CALL CUMASTRNTL
     &  (  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV 
     &  ,  KSTEP,    KSTART,   LDLAND,   PTSPHY 
     &  ,  ZTP15,    ZQP15,    ZUP15,    ZVP15 
     &  ,  PVERVEL5, ZQSAT5,   PQHFL5,   PAHFS5 
     &  ,  PAP5,     PAPH5,    PGEO5,    PGEOH5 
     &  ,  PTENT5,   PTENQ5,   PTENU5,   PTENV5 
     &  ,  LDCUM,    KTYPE,    KCBOT,    KCTOP
     &  ,  KBOTSC,   LDSC
     &  ,  ZTU5,     ZQU5,     PLU5,     PLUDE5
     &  ,  ZENTHD5,  PFPLCL5,  PFPLCN5,  ZRAIN5
     &  ,  PMFU5,    PMFD5
     &  ,  ZTP1,     ZQP1,     ZUP1,     ZVP1 
     &  ,  PVERVEL,  ZQSAT,    PQHFL,    PAHFS 
     &  ,  PAP,      PAPH,     PGEO,     PGEOH 
     &  ,  PTENT,    PTENQ,    PTENU,    PTENV 
     &  ,  ZTU,      ZQU,      PLU,      PLUDE
     &  ,  ZENTHD,   PFPLCL,   PFPLCN,   ZRAIN
     &  ,  PMFU,     PMFD )

!----------------------------------------------------------------------

! SECTIONS 3 AND 4 ARE ONLY REQUIRED IF THE DIAGNOSTIC CLOUD SCHEME
! IS USED  : LEPCLD=.FALSE.

!----------------------------------------------------------------------

      if (.not.lepcld.or.lphylin) then
!-----------------------------------------------------------------------

!*    3.0       CALL 'CUCCDIATL' TO UPDATE CLOUD PARAMETERS FOR RADIATION
!               ---------------------------------------------------------

        CALL CUCCDIATL
     &   (  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV
     &   ,  KSTEP,    kcbot,    kctop
     &   ,  ldcum,    ZQU5,     PLU5,     PMFU5,   ZRAIN5
     &   ,  PARPRC5,  KTOPC,    KBASEC 
     &   ,  ZQU,      PLU,      PMFU,     ZRAIN
     &   ,  PARPRC   )


!---------------------------------------------------------------------

!*    4.0          CALL 'CUSTRATTL' FOR PARAMETERIZATION OF PBL-CLOUDS
!                  ---------------------------------------------------

!         CALL CUSTRATTL
!     *     (  KIDIA,    KFDIA,    KLON,    KTDIA,   KLEV
!     *     ,  Ldcum,    PTSPHY
!     *     ,  PAP5,     PAPH5,    PGEO5
!     *     ,  ZTP15,    ZQP15,    ZQSAT5,  ZENTHS5
!     *     ,  PTENT5,   PTENQ5
!     *     ,  PAP,      PAPH,     PGEO
!     *     ,  ZTP1,     ZQP1,     ZQSAT,   ZENTHS
!     *     ,  PTENT,    PTENQ)

        CALL CUSTRAT
     &   (  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV
     &   ,  Ldcum,    PTSPHY
     &   ,  PAP5,     PAPH5,    PGEO5
     &   ,  ZTP15,    ZQP15,    ZQSAT5,   ZENTHS5
     &   ,  PTENT5,   PTENQ5)

      end if

!-----------------------------------------------------------------------

!---------------------------------------------------------------------

!*    5.           FLUX COMPUTATIONS
!                  -----------------


      DO JL=KIDIA,KFDIA
        PDIFCQ5(JL,1)=0.
        PDIFCS5(JL,1)=0.
        PSTRCU5(JL,1)=0.
        PSTRCV5(JL,1)=0.
        PFCQLF5(JL,1)=0.
        PFCQIF5(JL,1)=0.
        PFHPCL5(JL,1)=0.
        PFHPCN5(JL,1)=0.
        PDIFCS5(JL,1)=0.
        PDIFCQ5(JL,1)=0.
        ZCONDFLL5(JL)=0.0
        ZCONDFLN5(JL)=0.0
      ENDDO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA

          ZGDPH5   = -RG/(      PAPHM15(JL,JK+1)-PAPHM15(JL,JK) )
!...increment in dry static energy is converted to flux of d.s.e.
          ZCP5=RCPD*(1+RVTMP2*PQM15(JL,JK))
          PDIFCS5(JL,JK+1)=(PTENT5(JL,JK)-ZTEA5(JL,JK))/ZGDPH5*ZCP5 +
     &     PDIFCS5(JL,JK)
!...increments in U,V
          PSTRCU5(JL,JK+1)=(PTENU5(JL,JK)-ZUEA5(JL,JK))/ZGDPH5 + 
     &     PSTRCU5(JL,JK)
          PSTRCV5(JL,JK+1)=(PTENV5(JL,JK)-ZVEA5(JL,JK))/ZGDPH5 + 
     &     PSTRCV5(JL,JK)

!...increment in Q
          PDIFCQ5(JL,JK+1)=(PTENQ5(JL,JK)-ZQEA5(JL,JK))/ZGDPH5 + 
     &     PDIFCQ5(JL,JK)

        ENDDO
      ENDDO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
!... enthalpy flux due to precipitations

          PFHPCL5(JL,JK+1)=-PFPLCL5(JL,JK+1)*RLVTT
          PFHPCN5(JL,JK+1)=-PFPLCN5(JL,JK+1)*RLSTT
          IF (LPHYLIN) THEN
            ZALFAW5=0.5*(TANH(RLPAL1*(ZTP15(JL,JK)-RLPTRC))+1.)
          ELSE      
            ZALFAW5=FOEALFA(ZTP15(JL,JK))
          ENDIF
          ZCONDFLL5(JL)=ZCONDFLL5(JL) + ZALFAW5     *PLUDE5(JL,JK)
          ZCONDFLN5(JL)=ZCONDFLN5(JL) + (1.-ZALFAW5)*PLUDE5(JL,JK)
          PDIFCS5(JL,JK+1)=PDIFCS5(JL,JK+1)-PFHPCL5(JL,JK+1)-
     &     PFHPCN5(JL,JK+1)+
     &     RLVTT * ZCONDFLL5(JL) + RLSTT * ZCONDFLN5(JL)
          PDIFCQ5(JL,JK+1)=PDIFCQ5(JL,JK+1)-PFPLCL5(JL,JK+1)-
     &     PFPLCN5(JL,JK+1)-
     &     ZCONDFLL5(JL) - ZCONDFLN5(JL)
          PFCQLF5(JL,JK+1)=ZCONDFLL5(JL)
          PFCQIF5(JL,JK+1)=ZCONDFLN5(JL)
        ENDDO
      ENDDO

      IF(LDZERO) THEN 
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PTENQ5(JL,JK)=ZQEA5(JL,JK)
            PTENT5(JL,JK)=ZTEA5(JL,JK)
            PTENV5(JL,JK)=ZVEA5(JL,JK)
            PTENU5(JL,JK)=ZUEA5(JL,JK)
          ENDDO
        ENDDO
      ENDIF

!---------------------------------------------------------------------

      RETURN
      END SUBROUTINE CUCALLNTL
