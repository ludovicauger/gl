      SUBROUTINE CUDTDQ
     &  (  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &  ,  KTOPM2,   LDLAND,   LDCUM,    PTSPHY    
     &  ,  PAPH,     PTEN
     &  ,  PMFUS,    PMFDS,    PMFUQ,    PMFDQ
     &  ,  PMFUL,    PDMFUP,   PDMFDP,   PDPMEL,   PLGLAC
     &  ,  PTENT,    PTENQ,    PENTH )


!**** *CUDTDQ* - UPDATES T AND Q TENDENCIES, PRECIPITATION RATES
!                DOES GLOBAL DIAGNOSTICS

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!**   INTERFACE.
!     ----------

!          *CUDTDQ* IS CALLED FROM *CUMASTR*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (LOGICAL): 

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    INPUT PARAMETERS (REAL):

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                       S
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS            PA
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS          J/(M2*S)
!    *PMFDS*        FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS        J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS            KG/(M2*S)
!    *PMFDQ*        FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS          KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS              KG/(M2*S)
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS        KG/(M2*S)
!    *PDMFDP*       FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS      KG/(M2*S)
!    *PDPMEL*       CHANGE IN PRECIP.-FLUXES DUE TO MELTING       KG/(M2*S)
!    *PLGLAC*       FLUX OF FROZEN CLOUD WATER                    KG/(M2*S) 

!    UPDATED PARAMETERS (REAL):

!    *PTENT*        TEMPERATURE TENDENCY                           K/S
!    *PTENQ*        MOISTURE TENDENCY                             KG/(KG S)

!    OUTPUT PARAMETERS (REAL):

!    *PENTH*        INCREMENT OF DRY STATIC ENERGY                 J/(KG*S) 

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RCPD     ,RLVTT    ,RLSTT    ,
     &            RLMLT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE

      IMPLICIT LOGICAL (L)


      LOGICAL  LLO1,LLO2,LLO3

      REAL     PTENT(KLON,KLEV),       PTENQ(KLON,KLEV),
     &         PTEN(KLON,KLEV),        
     &         PGEO(KLON,KLEV),        PAPH(KLON,KLEV+1)
      REAL     PMFUS(KLON,KLEV),       PMFDS(KLON,KLEV),
     &         PMFUQ(KLON,KLEV),       PMFDQ(KLON,KLEV),
     &         PMFUL(KLON,KLEV),       PLUDE(KLON,KLEV),
     &         PENTH(KLON,KLEV),
     &         PDMFUP(KLON,KLEV),      PDMFDP(KLON,KLEV),
     &         PDPMEL(KLON,KLEV),      PLGLAC(KLON,KLEV)        
      LOGICAL  LDLAND(KLON),           LDCUM(KLON)

#include "fcttre.h"


!----------------------------------------------------------------------


!*    1.0          INCREMENTATION OF T AND Q TENDENCIES
!                  ------------------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          PENTH(JL,JK)=0.
        ENDDO
      ENDDO

      DO JK=KTOPM2,KLEV

        IF(JK.LT.KLEV) THEN
          DO JL=KIDIA,KFDIA
            IF(LDCUM(JL)) THEN
              ZALV=FOELHM(PTEN(JL,JK))
              ZDTDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))/RCPD*
     &         (PMFUS(JL,JK+1)-PMFUS(JL,JK)+
     &         PMFDS(JL,JK+1)-PMFDS(JL,JK)
     &         +RLMLT*PLGLAC(JL,JK)
     &         -RLMLT*PDPMEL(JL,JK)
     &         -ZALV*(PMFUL(JL,JK+1)-PMFUL(JL,JK)-
     &         (PDMFUP(JL,JK)+PDMFDP(JL,JK))))

! increment of dry static energy
              PENTH(JL,JK)= ZDTDT*RCPD

              PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT
              ZDQDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*
     &         (PMFUQ(JL,JK+1)-PMFUQ(JL,JK)+
     &         PMFDQ(JL,JK+1)-PMFDQ(JL,JK)+
     &         PMFUL(JL,JK+1)-PMFUL(JL,JK)-
     &         (PDMFUP(JL,JK)+PDMFDP(JL,JK)))
              PTENQ(JL,JK)=PTENQ(JL,JK)+ZDQDT
            ENDIF
          ENDDO

        ELSE
          DO JL=KIDIA,KFDIA
            IF(LDCUM(JL)) THEN
              ZALV=FOELHM(PTEN(JL,JK))
              ZDTDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))/RCPD*
     &         (PMFUS(JL,JK)+PMFDS(JL,JK)+RLMLT*PDPMEL(JL,JK)-ZALV*
     &         (PMFUL(JL,JK)+PDMFUP(JL,JK)+PDMFDP(JL,JK)))
              PTENT(JL,JK)=PTENT(JL,JK)+ZDTDT

! increment of dry static energy
              PENTH(JL,JK)= ZDTDT*RCPD

              ZDQDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*
     &         (PMFUQ(JL,JK)+PMFDQ(JL,JK)+
     &         (PMFUL(JL,JK)+PDMFUP(JL,JK)+PDMFDP(JL,JK)))
              PTENQ(JL,JK)=PTENQ(JL,JK)+ZDQDT
            ENDIF
          ENDDO
        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE CUDTDQ
