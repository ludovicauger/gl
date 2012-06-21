      SUBROUTINE VDFPPCFL(KIDIA,KFDIA,KLON,KLEV,
     &                    PUM1  ,PVM1  ,PQM1  ,PGEOM1,PCPTS ,PCPTGZ,
     &                    PAPHM1,PZ0MM ,PZ0HM ,PZ0QM ,PZDL  ,PQSA  ,
! OUTPUTS
     &                    PU10  ,PV10  ,PT2   ,PD2  ,PQ2  )
!     ------------------------------------------------------------------

!**   *VDFPPCFL* - COMPUTES THE SURFACE (2 M) TEMPERATURE AND HUMIDITY
!                WITH STABILITY AS FUNCTION OF OBUKHOV-L


!     P. VITERBO         E.C.M.W.F.    08/10/93. (MODIFIED FROM VDFT2M)

!     PURPOSE
!     -------

!     COMPUTE WIND OCMPONENTS, TEMPERATURE AND DEWPOINT TEMPERATURE
!     AT SCREEN LEVEL HEIGHT

!     INTERFACE
!     ---------

!     *VDFPPCFL* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET


!     INPUT PARAMETERS (REAL):

!     *PUM1*         U-COMPONENT WIND AT T-1
!     *PVM1*         V-COMPONENT WIND AT T-1
!     *PQM1*         SPECIFIC HUMIDITY AT T-1
!     *PAPHM1*       PRESSURE AT HALF-LEVELS
!     *PGEOM1*       GEOPOTENTIAL AT T-1
!     *PCPTS*        DRY STATIC ENRGY AT SURFACE
!     *PCPTGZ*       DRY STATIC ENERGY    AT T-1
!     *PZ0MM*        AERODYNAMIC ROUGHNESS LENGTH
!     *PZ0HM*        ROUGHNESS LENGTH FOR TEMPERATURE
!     *PZ0QM*        ROUGHNESS LENGTH FOR MOISTURE
!     *PZDL*         ZNLEV+Z0M DEVIDED BY OBUKHOV LENGTH
!     *PQSA*         APPARENT SURFACE HUMIDITY


!     OUTPUT PARAMETERS (REAL):

!     *PU10*         U-COMPONENT WIND AT 10 M
!     *PV10*         V-COMPONENT WIND AT 10 M
!     *PT2*          TEMPERATURE AT 2 M
!     *PD2*          DEW POINT TEMPERATURE AT 2 M
!     *PQ2*          SPECIFIC HUMIDITY AT 2 M


!     METHOD
!     ------

!     UNIVERSAL FUNCTIONS ARE USED TO INTERPOLATE BETWEEN SURF. AND NLEV

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV     ,
     &            RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,
     &            R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOEVDFS  , ONLY : RCHBA    ,RCHBB    ,RCHBD    ,RCHB23A  ,
     &            RCHBBCD  ,RCHBCD   ,RCHETA   ,RCHETB   ,RCHBHDL  ,
     &            RCDHALF  ,RCDHPI2

      REAL      PQM1(KLON,KLEV)    ,PUM1(KLON,KLEV) ,PVM1(KLON,KLEV)  ,
     &          PGEOM1(KLON,KLEV)  ,PCPTS(KLON)     ,PCPTGZ(KLON,KLEV),
     &          PAPHM1(KLON,KLEV+1),
     &          PZ0MM(KLON)        ,PZ0HM(KLON)     ,PZ0QM(KLON)      ,
     &          PZDL(KLON)         ,PQSA(KLON)      ,PT2(KLON)        ,
     &          PD2(KLON)          ,PQ2(KLON)       ,PU10(KLON)       ,
     &          PV10(KLON)

!*    LOCAL STORAGE
!     ----- -------


#include "fcvdfs.h"
#include "fcttre.h"

!     ------------------------------------------------------------------

!*       1.   INITIALIZE CONSTANTS
!             ---------- ----------

!     THIS SPECIFIES THE HEIGHT FOR U,V (10 M) AND T,Q (2 M)

      Z10M=10.
      Z2M=2.
      ZHTQ=Z2M*RG

!     ------------------------------------------------------------------

!        2.   COMPUTE  WIND COMPONENTS AND TEMPERATURE
!             ----------------------------------------


      DO JL=KIDIA,KFDIA
        ZNLEV=PGEOM1(JL,KLEV)/RG+PZ0MM(JL)
        ZDL=PZDL(JL)
        ZL=ZNLEV/PZDL(JL)

        IF (PZDL(JL) .GT. RCHBHDL) THEN
          ZNLEV=RCHBHDL*ZL+MAX(PZ0MM(JL),PZ0HM(JL))
          ZDL=ZNLEV/ZL
        ENDIF

        Z2MP =Z2M+PZ0MM(JL)
        IF (Z2MP/ZL .GT. RCHBHDL) THEN
          Z2MP=RCHBHDL*ZL+MAX(PZ0MM(JL),PZ0HM(JL))
        ENDIF

        Z10MP =Z10M+PZ0MM(JL)
        IF (Z10MP/ZL .GT. RCHBHDL) THEN
          Z10MP=RCHBHDL*ZL+MAX(PZ0MM(JL),PZ0HM(JL))
        ENDIF

        IF (PZDL(JL) .GT. 0.) THEN
          ZPRH2=PSIHS(ZDL*Z2MP/ZNLEV)
          ZPRH1=PSIHS(ZDL)
          ZPRH0=PSIHS(ZDL*PZ0HM(JL)/ZNLEV)

          ZPRQ0=PSIHS(ZDL*PZ0QM(JL)/ZNLEV)

          ZPRM10=PSIMS(ZDL*Z10MP/ZNLEV)
          ZPRM1 =PSIMS(ZDL)
          ZPRM0 =PSIMS(ZDL*PZ0MM(JL)/ZNLEV)
        ELSE
          ZPRH2=PSIHU(ZDL*Z2MP/ZNLEV)
          ZPRH1=PSIHU(ZDL)
          ZPRH0=PSIHU(ZDL*PZ0HM(JL)/ZNLEV)

          ZPRQ0=PSIHU(ZDL*PZ0QM(JL)/ZNLEV)

          ZPRM10=PSIMU(ZDL*Z10MP/ZNLEV)
          ZPRM1 =PSIMU(ZDL)
          ZPRM0 =PSIMU(ZDL*PZ0MM(JL)/ZNLEV)
        ENDIF

!     10 M WIND COMPONENT

        Z10DNL= (LOG(Z10MP/PZ0MM(JL))-ZPRM10+ZPRM0)
     &   /(LOG(ZNLEV/PZ0MM(JL))-ZPRM1 +ZPRM0)
        PU10(JL)=PUM1(JL,KLEV)*Z10DNL
        PV10(JL)=PVM1(JL,KLEV)*Z10DNL

!     2M TEMPERATURE AND 2M SPECIFIC HUMIDITY

        ZZQM1=MAX(1.E-12,PQM1(JL,KLEV))
        ZCPT2M=PCPTS(JL)+ (PCPTGZ(JL,KLEV)-PCPTS(JL))
     &   *(LOG(Z2MP /PZ0HM(JL))-ZPRH2+ZPRH0)
     &   /(LOG(ZNLEV/PZ0HM(JL))-ZPRH1+ZPRH0)
        PQ2(JL)=PQSA(JL) + (ZZQM1-PQSA(JL))
     &   *(LOG(Z2MP /PZ0QM(JL))-ZPRH2+ZPRQ0)
     &   /(LOG(ZNLEV/PZ0QM(JL))-ZPRH1+ZPRQ0)

!     APPROXIMATE MOISTURE CORRECTION IN CP WITH QNLEV

        PT2(JL)=(ZCPT2M-RG*Z2M)/( RCPD*(1.+RVTMP2*ZZQM1) )
      ENDDO

!     ------------------------------------------------------------------

!        3.   COMPUTE  DEW POINT TEMPERATURE
!             ------------------------------


      DO JL=KIDIA,KFDIA
        ZDELTA=MAX(0.,SIGN(1.,RTT-PT2(JL)))
        ZZQM1=MAX(1.E-12,PQM1(JL,KLEV))
        ZAPH2M=PAPHM1(JL,KLEV+1)*
     &   (1.-ZHTQ/(RD*PT2(JL)*(1.+RETV*ZZQM1)))
        ZCVM3=R3LES*(1.-ZDELTA)+R3IES*ZDELTA
        ZCVM4=R4LES*(1.-ZDELTA)+R4IES*ZDELTA
        ZFRAC=LOG(ZAPH2M*PQ2(JL)/(R2ES*(1.+RETV*PQ2(JL))))/ZCVM3
        PD2(JL)=(RTT-ZFRAC*ZCVM4)/(1.-ZFRAC)

!     LIMIT DEW POINT TEMPERATURE < TEMPERATURE

        PD2(JL)=MIN(PT2(JL),PD2(JL))
      ENDDO

      RETURN
      END SUBROUTINE VDFPPCFL
