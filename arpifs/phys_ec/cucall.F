      SUBROUTINE CUCALL
     &  (  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV
     &  ,  KSTEP,    KSTART,   LDZERO,   LDLAND
     &  ,  PTSPHY
     &  ,  PTM1,     PQM1,     PUM1,     PVM1
     &  ,  PVERVEL,  PQHFL,    PAHFS,    PAPHM1
     &  ,  PAP,      PAPH,     PGEO
     &  ,  PTENT,    PTENQ,    PTENU,    PTENV,   PARPRC
     &  ,  KTOPC,    KBASEC,   KTYPE
     &  ,  PDIFCQ,   PDIFCS,   PFHPCL,   PFHPCN
     &  ,  PFPLCL,   PFPLCN,   PSTRCU,   PSTRCV                 )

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

!    *LDZERO*       TRUE IF NO UPDATING OF TENDENCIES
!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)

!     INPUT PARAMETERS (REAL)

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                     S
!    *PTM1*         TEMPERATURE (T-1)                             K
!    *PQM1*         SPECIFIC HUMIDITY (T-1)                       KG/KG
!    *PUM1*         X-VELOCITY COMPONENT (T-1)                    M/S
!    *PVM1*         Y-VELOCITY COMPONENT (T-1)                    M/S
!    *PVERVEL*      VERTICAL VELOCITY                             PA/S
!    *PQHFL*        MOISTURE FLUX                              KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                           W/M2
!    *PAPHM1*       PRESSURE ON HALF LEVELS                       PA
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS           PA 
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA
!    *PGEO*         GEOPOTENTIAL                                  M2/S2

!    UPDATED PARAMETERS (REAL):

!    *PTENT*        TEMPERATURE TENDENCY                          K/S 
!    *PTENQ*        MOISTURE TENDENCY                         KG/(KG S)
!    *PTENU*        TENDENCY OF U-COMP. OF WIND                   M/S2
!    *PTENV*        TENDENCY OF V-COMP. OF WIND                   M/S2 
!    *PARPRC*       ACCUMULATED PRECIPITATION AMMOUNT         KG/(M2*S)
!                   FOR RADIATION CALCULATION

!    UPDATED PARAMETERS (INTEGER):

!    *KTOPC*        UPDATED CONVECTIVE CLOUD TOP LEVEL FOR RADIATION
!    *KBASEC*       UPDATED CONVECTIVE CLOUD BASE LEVEL FOR RADIATION

!    OUTPUT PARAMETERS (INTEGER):

!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION 

!    OUTPUT PARAMETERS (REAL):

!    *PDIFCQ*       CONVECTIVE FLUX OF SPECIFIC HUMIDITY        KG/(M2*S)
!    *PDIFCS*       CONVECTIVE FLUX OF HEAT                      J/(M2*S)
!    *PFHPCL*       ENTHALPY FLUX DUE TO CONVECTIVE RAIN         J/(M2*S)
!    *PFHPCN*       ENTHALPY FLUX DUE TO CONVECTIVE SNOW         J/(M2*S)
!    *PFPLCL*       CONVECTIVE RAIN FLUX                        KG/(M2*S)
!    *PFPLCN*       CONVECTIVE SNOW FLUX                        KG/(M2*S)
!    *PSTRTU*       CONVECTIVE FLUX OF U-MOMEMTUM         (M/S)*KG/(M2*S)
!    *PSTRTV*       CONVECTIVE FLUX OF V-MOMEMTUM         (M/S)*KG/(M2*S)



!     EXTERNALS.
!     ----------

!          CUMASTR
!          CUCCDIA
!          CUSTRAT

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RV       ,RCPD     ,RCPV     ,
     &            RETV     ,RCW      ,RCS      ,RLVTT    ,RLSTT    ,
     &            RTT      ,RALPW    ,RBETW    ,RGAMW    ,RALPS    ,
     &            RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,
     &            R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE

      IMPLICIT LOGICAL (L)


      REAL     PTM1(KLON,KLEV),        PQM1(KLON,KLEV)
     &  ,      PUM1(KLON,KLEV),        PVM1(KLON,KLEV)
     &  ,      PTENT(KLON,KLEV),       PTENQ(KLON,KLEV)
     &  ,      PTENU(KLON,KLEV),       PTENV(KLON,KLEV)
     &  ,      PVERVEL(KLON,KLEV),     PGEO(KLON,KLEV)
     &  ,      PAP(KLON,KLEV),         PAPH(KLON,KLEV+1)
     &  ,      PQHFL(KLON,KLEV+1),     PAHFS(KLON,KLEV+1) 
     &  ,      PAPHM1(KLON,KLEV+1)
      REAL     PARPRC(KLON)

      REAL     PDIFCQ(KLON,KLEV+1),    PDIFCS(KLON,KLEV+1)
     &  ,      PFHPCL(KLON,KLEV+1),    PFHPCN(KLON,KLEV+1)
     &  ,      PFPLCL(KLON,KLEV+1),    PFPLCN(KLON,KLEV+1)
     &  ,      PSTRCU(KLON,KLEV+1),    PSTRCV(KLON,KLEV+1)

      INTEGER  KTOPC(KLON),            KBASEC(KLON),
     &         KTYPE(KLON)
      LOGICAL  LDLAND(KLON)  

      REAL     ZTP1(KLON,KLEV),        ZQP1(KLON,KLEV),
     &         ZUP1(KLON,KLEV),        ZVP1(KLON,KLEV),
     &         ZTU(KLON,KLEV),         ZQU(KLON,KLEV),
     &         ZLU(KLON,KLEV),         ZLUDE(KLON,KLEV),
     &         ZMFU(KLON,KLEV),        ZMFD(KLON,KLEV),
     &         ZQSAT(KLON,KLEV),       ZRAIN(KLON)       
      INTEGER  ICBOT(KLON),            ICTOP(KLON)
      LOGICAL  LLCUM(KLON)
!-----------------------------------------------------------------------

      REAL ZQEA(KLON,KLEV)
     &  ,  ZTEA(KLON,KLEV)
     &  ,  ZVEA(KLON,KLEV)
     &  ,  ZUEA(KLON,KLEV)
     &  ,  ZENTHD(KLON,KLEV),ZENTHS(KLON,KLEV)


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
          ZENTHD(JL,JK)=0.
          ZENTHS(JL,JK)=0.
        ENDDO
      ENDDO
      DO JK=1,KLEV+1
        DO JL=KIDIA,KFDIA
          PFPLCL(JL,JK)=0.0
          PFPLCN(JL,JK)=0.0
        ENDDO
      ENDDO




!-----------------------------------------------------------------------

!*    1.           CALCULATE T,Q AND QS AT MAIN LEVELS
!*                 -----------------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZTP1(JL,JK)=PTM1(JL,JK)+PTENT(JL,JK)*PTSPHY
          ZQP1(JL,JK)=PQM1(JL,JK)+PTENQ(JL,JK)*PTSPHY
          ZUP1(JL,JK)=PUM1(JL,JK)+PTENU(JL,JK)*PTSPHY
          ZVP1(JL,JK)=PVM1(JL,JK)+PTENV(JL,JK)*PTSPHY
!lucupIT=ZTP1(JL,JK)*1000.
!lucupZQSAT(JL,JK)=TLUCUA(IT)/PAP(JL,JK)
          ZQSAT(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
          ZQSAT(JL,JK)=MIN(0.5,ZQSAT(JL,JK))
          ZQSAT(JL,JK)=ZQSAT(JL,JK)/(1.-RETV  *ZQSAT(JL,JK))
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        ZRAIN(JL)=0.
        LLCUM(JL)=.FALSE.
      ENDDO


!-----------------------------------------------------------------------

!*    2.     CALL 'CUMASTR'(MASTER-ROUTINE FOR CUMULUS PARAMETERIZATION) 
!*           ----------------------------------------------------------- 


      CALL CUMASTR
     &  (  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV 
     &  ,  KSTEP,    KSTART,   LDLAND,   PTSPHY 
     &  ,  ZTP1,     ZQP1,     ZUP1,     ZVP1 
     &  ,  PVERVEL,  ZQSAT,    PQHFL,    PAHFS 
     &  ,  PAP,      PAPH,     PGEO 
     &  ,  PTENT,    PTENQ,    PTENU,    PTENV 
     &  ,  LLCUM,    KTYPE,    ICBOT,    ICTOP
     &  ,  ZTU,      ZQU,      ZLU,      ZLUDE
     &  ,  ZENTHD,   PFPLCL,   PFPLCN,   ZRAIN
     &  ,  ZMFU,     ZMFD )

!-----------------------------------------------------------------------

!*    3.0       CALL 'CUCCDIA' TO UPDATE CLOUD PARAMETERS FOR RADIATION
!               -------------------------------------------------------

      CALL CUCCDIA
     &  (  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV
     &  ,  KSTEP,    ICBOT,    ICTOP
     &  ,  LLCUM,    ZQU,      ZLU,      ZMFU,    ZRAIN
     &  ,  PARPRC,   KTOPC,    KBASEC                   )


!---------------------------------------------------------------------

!*    4.0          CALL 'CUSTRAT' FOR PARAMETERIZATION OF PBL-CLOUDS
!                  -------------------------------------------------

      CALL CUSTRAT
     & (  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV
     & ,  LLCUM,    PTSPHY
     & ,  PAP,      PAPH,     PGEO
     & ,  ZTP1,     ZQP1,     ZQSAT,   ZENTHS
     & ,  PTENT,    PTENQ)


!---------------------------------------------------------------------

!*    5.           FLUX COMPUTATIONS
!                  -----------------


      DO JL=KIDIA,KFDIA
        PDIFCQ(JL,1)=0.
        PDIFCS(JL,1)=0.
        PSTRCU(JL,1)=0.
        PSTRCV(JL,1)=0.
      ENDDO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA

          ZGDPH   = -RG/(      PAPHM1(JL,JK+1)-PAPHM1(JL,JK) )
!...increment in dry static energy is converted to flux of d.s.e.
          ZCP=RCPD*(1+RVTMP2*PQM1(JL,JK))
          PDIFCS(JL,JK+1)=(PTENT(JL,JK)-ZTEA(JL,JK))/ZGDPH*ZCP
     &     + PDIFCS(JL,JK)
!...increments in U,V
          PSTRCU(JL,JK+1)=(PTENU(JL,JK)-ZUEA(JL,JK))/ZGDPH + PSTRCU(JL,
     &     JK)
          PSTRCV(JL,JK+1)=(PTENV(JL,JK)-ZVEA(JL,JK))/ZGDPH + PSTRCV(JL,
     &     JK)

!...increment in Q
          PDIFCQ(JL,JK+1)=(PTENQ(JL,JK)-ZQEA(JL,JK))/ZGDPH + PDIFCQ(JL,
     &     JK)

        ENDDO
      ENDDO

!-- enthalpy flux due to precipitations

      DO JK=1,KLEV+1
        DO JL=KIDIA,KFDIA
          PFHPCL(JL,JK)=-PFPLCL(JL,JK)*RLVTT
          PFHPCN(JL,JK)=-PFPLCN(JL,JK)*RLSTT
        ENDDO
      ENDDO


      DO JK=1,KLEV+1
        DO JL=KIDIA,KFDIA
          PDIFCS(JL,JK)=PDIFCS(JL,JK)-PFHPCL(JL,JK)-PFHPCN(JL,JK)
          PDIFCQ(JL,JK)=PDIFCQ(JL,JK)-PFPLCL(JL,JK)-PFPLCN(JL,JK)
        ENDDO
      ENDDO

      IF(LDZERO) THEN 
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PTENQ(JL,JK)=ZQEA(JL,JK)
            PTENT(JL,JK)=ZTEA(JL,JK)
            PTENV(JL,JK)=ZVEA(JL,JK)
            PTENU(JL,JK)=ZUEA(JL,JK)
          ENDDO
        ENDDO
      ENDIF

!---------------------------------------------------------------------

      RETURN
      END SUBROUTINE CUCALL
