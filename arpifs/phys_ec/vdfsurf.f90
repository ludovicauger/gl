      SUBROUTINE VDFSURF(KIDIA,KFDIA,KLON,KLEV,KLEVS,
     &                   LDLAND,
     &                   PQM1  ,PAPHM1,
     &                   PTSM1M,PWSAM1M,
     &                   PSRFL ,
     &                   PWLMX ,PQS   ,PWLMXI,PDQS  ,
     &                   PHUM  ,PQSAM ,PCPTS ,PWET  ,PRS0  )
!     ------------------------------------------------------------------

!**   *VDFSURF* - PREPARES SURFACE BOUNDARY CONDITION FOR T AND Q


!     DERIVED FROM VDIFF (CY34) BY
!     A.C.M. BELJAARS       E.C.M.W.F.    18-1-90
!     P.VITERBO AND A.C.M. BELJAARS  E.C.M.W.F.    16-3-93

!     PURPOSE
!     -------

!     PREPARE SURFACE BOUNDARY CONDITION FOR Q AND T, E.G. FRACTIONAL
!     SURFACE COVER (SNOW AND VEGETATION), SATURATION SPECIFIC HUMIDITY
!     AT THE SURFACE, RELATIVE HUMIDITY OVER BARE LAND AND THE STOMATAL
!     RESISTANCE.

!     INTERFACE
!     ---------

!     *VDFSURF* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KLEVS*        NUMBER OF SOIL LAYERS


!     INPUT PARAMETER (LOGICAL):

!     *LDLAND*       TRUE OVER LAND


!     INPUT PARAMETERS (REAL):

!     *PQM1*         SPECIFIC HUMIDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PTSM1M*       SURFACE TEMPERATURE
!     *PWSAM1M*      SOIL MOISTURE ALL LAYERS                   SCALED M
!     *PSRFL*        NET SHORT WAVE RADIATION FLUX AT SURFACE
!     *PWLMX*        MAXIMUM SKIN RESERVOIR CAPACITY


!     OUTPUT PARAMETERS (REAL):

!     *PQS*          SATURATION Q AT SURFACE
!     *PWLMXI*       1./PWLMX
!     *PDQS*         DERIVATIVE OF SATURATION Q-CURVE AT SURFACE T
!     *PHUM*         RELATIVE HUMIDITY OVER BARE SOIL
!     *PQSAM*        SPECIFIC HUMIDITY AT THE SURFACE
!     *PCPTS*        DRY STATIC ENRGY AT SURFACE
!     *PWET*         STOMATAL RESISTANCE
!     *PRS0*         MINIMUM STOMATAL RESISTANCE



!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

      USE YOEVEG   , ONLY : RCVC     ,RVLT     ,RVRAD    ,RCEPSW   ,
     &            REPSR    ,RVROOTSA
      USE YOESOIL  , ONLY : RWPWP    ,RQWEVAP  ,RQWSBCR
      USE YOMCST   , ONLY : RCPD     ,RETV     ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,
     &            R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE

      LOGICAL   LDLAND(KLON)
      REAL      PQM1(KLON,KLEV)  ,PAPHM1(KLON,KLEV+1)
      REAL      PTSM1M(KLON)     ,
     &          PWSAM1M(KLON,KLEVS),
     &          PSRFL(KLON)      ,
     &          PWLMX(KLON)      ,PQS(KLON)        ,
     &          PWLMXI(KLON)     ,PDQS(KLON)       ,PHUM(KLON)       ,
     &          PQSAM(KLON)      ,PCPTS(KLON)      ,PWET(KLON)       ,
     &          PRS0(KLON)

!*    LOCAL STORAGE
!     ----- -------

      LOGICAL LO, LO1


!     ------------------------------------------------------------------

#include "fcttre.h"


!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------

      ZA1 = 0.19
      ZA2 = 1128.
      ZA3 = 30.8


!     ------------------------------------------------------------------

!          2.    PREPARE SURFACE BOUNDARY CONDITION
!                ------- ------- -------- ---------


!          2.1   COMPUTE FRACTIONAL SURFACE COVERAGES


      DO JL=KIDIA,KFDIA

        PWLMXI(JL)=1./PWLMX(JL)
      ENDDO

!*         2.2   SATURATION PARAMETERS,
!*               RELATIVE HUMIDITY OVER THE BARE LAND PART
!*               AND VIRTUAL TEMPERATURE AT THE SURFACE.


      DO JL=KIDIA,KFDIA
        PQS(JL)=FOEEW(PTSM1M(JL))/PAPHM1(JL,KLEV+1)
        ZCOR=1./(1.-RETV  *PQS(JL))
        PQS(JL)=PQS(JL)*ZCOR
        PDQS(JL)=PQS(JL)*ZCOR*FOEDESU(PTSM1M(JL))
        PHUM(JL)=0.5*(1.-COS(PWSAM1M(JL,1)*RQWSBCR))
        IF (.NOT. LDLAND(JL)) THEN
          PQSAM(JL)=PQS(JL)
        ENDIF
        PCPTS(JL)=PTSM1M(JL)*RCPD*(1.+RVTMP2*PQSAM(JL))
      ENDDO

!*         2.3   DEFINITION OF THE STOMATAL RESISTANCE


      DO JL=KIDIA,KFDIA
        ZWROOT=PWSAM1M(JL,1)*RVROOTSA(1)+
     &   PWSAM1M(JL,2)*RVROOTSA(2)+
     &   PWSAM1M(JL,3)*RVROOTSA(3)+
     &   PWSAM1M(JL,4)*RVROOTSA(4)
        ZSOIL=MAX(RCEPSW,MIN(1.,(ZWROOT-RWPWP)*RQWEVAP))
        ZSRFL=MAX(REPSR,PSRFL(JL)*RVRAD)
        ZRSI=1.-ZA1*LOG((ZA2+ZSRFL)/(ZA3+ZSRFL))
        PRS0(JL)=(RCVC/RVLT)*1./ZRSI
        IF (PQM1(JL,KLEV).GT.PQS(JL)) THEN
          PWET(JL)=0.
        ELSE
          PWET(JL)=PRS0(JL)/ZSOIL
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE VDFSURF
