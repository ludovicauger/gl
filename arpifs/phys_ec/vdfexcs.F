#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE VDFEXCS(KIDIA,KFDIA,KLON,KLEV,KITT,LDINIT,PTMST,
     &                   PUM1,PVM1,PTM1,PQM1,PAPHM1,PGEOM1,PCPTGZ,
     &                   PCPTS,PQSAM,PZ0MM,PZ0HM,PZ0QM,PZDLM,PBUOM,
     &                   PRICLS,PCDN,PCFNC,PCFM,PCFH,PCFQ,PZDL)
!     ------------------------------------------------------------------

!**   *VDFEXCS* - DETERMINES THE EXCHANGE COEFFICIENTS BETWEEN THE
!                 SURFACE AND THE LOWEST MODEL LEVEL WITH HELP OF
!                 STABILITY AS FUNCTION OF OBUKHOV-L.


!     A.C.M. BELJAARS       E.C.M.W.F.    26/03/90.

!     PURPOSE
!     -------

!     DETERMINE EXCHANGE COEFFICIENTS BETWEEN THE SURFACE AND THE
!     LOWEST MODEL LEVEL

!     INTERFACE
!     ---------

!     *VDFEXCS* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KITT*         NUMBER OF ITERATIONS (BACK SUBST. IS ALWAYS DONE) [#]


!     INPUT PARAMETER (LOGICAL):

!     *LDINIT*       IF .T. : ROUTINE GENERATES ITS OWN INITIAL GUESS  [#]
!                    IF .F. : ROUTINE STARTS WITH PZDLM  AS INITIAL GUESS


!     INPUT PARAMETERS (REAL):

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PGEOM1*       GEOPOTENTIAL AT T-1
!     *PCPTGZ*       DRY STATIC ENERGY AT LOWEST MODEL LEVEL
!                    CALLED WITH ZCPTGZ(1,KLEV)
!     *PCPTS*        DRY STATIC ENERGY AT THE SURFACE
!     *PQSAM*        SPECIFIC HUMIDITY AT THE SURFACE
!     *PZ0MM*        AERODYNAMIC ROUGHNESS LENGTH
!     *PZ0HM*        ROUGHNESS LENGTH FOR TEMPERATURE
!     *PZ0QM*        ROUGHNESS LENGTH FOR MOISTURE
!     *PZDLM*        FIRST GUESS FOR ZNLEV/L                         [#]
!     *PBUOM*        BUOYANCE FLUX AT THE SURFACE

!     OUTPUT PARAMETERS (REAL):

!     *PRICLS*       BULK RICHARDSON N. BETWEEN SURFACE AND LOWEST LEVEL
!     *PCDN*         ((VK/LOG(Z/Z0+1) )**2
!     *PCFNC*        NEUTRAL PART OF PCFM(*,KLEV) AND PCFH(*,KLEV)   [#]
!     *PCFM*         PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!                    AT LOWEST MODEL LEVEL; CALLED WITH ZCFM(1,KLEV)
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT     (C-STAR IN DOC.)
!                    AT LOWEST MODEL LEVEL; CALLED WITH ZCFM(1,KLEV)
!     *PCFQ*         PROP. TO EXCH. COEFF. FOR MOISTURE (C-STAR IN DOC.)
!                    (THIS ARRAY APPLIES TO BOTTOM LAYER ONLY)
!     *PZDL*         ZNLEV DEVIDED BY OBUKHOV LENGTH                 [#]


!     REMARK: [#] UNUSED PARAMETERS IN TANGENT LINEAR AND ADJOINT VERSIONS
!     ------

!     METHOD
!     ------

!     THE ALGEBRAIC RELATION BETWEEN Z/L AND THE RICHARDSON NUMBER
!     IS SOLVED ITERATIVELY. THE STABILITY FUNCTIONS ARE THE SO-CALLED
!     PROFILE PSI-FUNCTIONS.
!     THE INITIAL GUESS (E.G. FROM PREVIOUS TIMESTEP) IS BACK-
!     SUBSTITUTED TO OBTAIN A SECOND APPROXIMATION. FURTHER ITERATION
!     IS DONE BY LINEAR INTER(EXTRA)POLATION (NEWTON'S  METHOD WITH
!     THE DERIVATIVE FROM SUCCESSIVE APPROXIMATIONS). IF NO INITIAL
!     GUESS IS PROVIDED, THE ROUTINE CAN PRODUCE ITS OWN. IN THE LATTER
!     CASE LDINIT=.T. HAS TO BE SPECIFIED AND IT IS RECOMMENDED TO
!     CHOOSE KITT=3. WITH INITIAL GUESSES FROM THE PREVIOUS TIME STEP
!     0 OR 1 ITERATION SHOULD BE SUFFICIENT.


!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RD       ,RETV
      USE YOETHF   , ONLY : RVTMP2
      USE YOEVDF   , ONLY : RKAP     ,RVDIFTS  ,REPDU2   ,RPARZI
      USE YOEVDFS  , ONLY : JPRITBL  ,RITBL    ,RCHBA    ,RCHBB    ,
     &            RCHBD    ,RCHB23A  ,RCHBBCD  ,RCHBCD   ,RCHETA   ,
     &            RCHETB   ,RCHBHDL  ,RCDHALF  ,RCDHPI2  ,DRITBL
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPBB    ,RLPCC    ,RLPDD

      IMPLICIT LOGICAL (L)

      LOGICAL   LDINIT
      REAL      PUM1(KLON,KLEV) ,PVM1(KLON,KLEV)   ,PTM1(KLON,KLEV) ,
     &          PQM1(KLON,KLEV) ,PAPHM1(KLON,KLEV+1),PGEOM1(KLON,KLEV),
     &          PCPTGZ(KLON)     ,PCPTS(KLON)        ,PQSAM(KLON)      ,
     &          PZ0MM(KLON)      ,PZ0HM(KLON)        ,PZ0QM(KLON)      ,
     &          PZDLM(KLON)      ,PBUOM(KLON)
      REAL      PRICLS(KLON)     ,PCDN(KLON)         ,PCFNC(KLON)      ,
     &          PCFM(KLON)       ,PCFH(KLON)         ,PCFQ(KLON)       ,
     &          PZDL(KLON)

!*            LOCAL STORAGE
!             ----- -------

      LOGICAL LO
      REAL  Z1DZ0M(KLON)  ,Z1DZ0H(KLON),  Z1DZ0Q(KLON)  ,ZXLNM(KLON) ,
     &      ZXLNH(KLON)   ,ZXLNQ(KLON)   ,ZETA2(KLON)   ,ZETA3(KLON) ,
     &      ZF2(KLON)     ,ZF3(KLON)   ,  ZDU2(KLON)    ,ZNLEV(KLON) ,
     &      Z1DZ1D(KLON)



!             INCLUDE STABILITY FUNCTIONS
!             ------- --------- ---------

#include "fcvdfs.h"

!     ------------------------------------------------------------------

!*       1.   INITIALIZE CONSTANTS
!             ---------- ----------


      ZTPFAC1=RVDIFTS

      ZCONS12=ZTPFAC1*PTMST*RG/RD
      ZCON1  =RVTMP2-RETV
      ZCON2  =2./3.

!     CONSTANTS FOR THE STABILITY FUNCTIONS

      Z2B=2.*RLPBB
      ZD=RLPDD
      ZC=RLPCC
      Z3B=3.*RLPBB

!     PBL HEIGHT FOR W* - EFFECT

      ZIPBL=RPARZI

!     ------------------------------------------------------------------


!*       2.   COMPUTATION OF BASIC QUANTITIES
!             ----------- -- ----- ----------

      DO JL=KIDIA,KFDIA

!             (W*)**2, WIND SHEAR, RICHARDSON NUMBER,

        IF (PBUOM(JL) .LE. 0.) THEN
          ZWST2=0.
        ELSE
          ZWST2=(PBUOM(JL)*ZIPBL)**ZCON2
        ENDIF
        ZDU2(JL)=MAX(REPDU2,PUM1(JL,KLEV)**2+PVM1(JL,KLEV)**2+ZWST2)
        ZDRORO=2.*(PCPTGZ(JL)-PCPTS(JL))
     &   /(PCPTGZ(JL)+PCPTS(JL)-PGEOM1(JL,KLEV))
     &   -ZCON1*(PQM1(JL,KLEV)-PQSAM(JL))
        PRICLS(JL)=PGEOM1(JL,KLEV)*ZDRORO/ZDU2(JL)

!             COMMON FACTORS IN NEUTRAL FORMULAE AND
!             DRAG COEFFICIENTS.

        ZNLEV (JL)=PGEOM1(JL,KLEV)/RG+PZ0MM(JL)
        Z1DZ0M(JL)=ZNLEV(JL)/PZ0MM(JL)
        Z1DZ0H(JL)=ZNLEV(JL)/PZ0HM(JL)
        Z1DZ0Q(JL)=ZNLEV(JL)/PZ0QM(JL)
        Z1DZ1D(JL)=Z1DZ0M(JL)/(Z1DZ0M(JL)-1.)
        ZXLNM(JL) =LOG(Z1DZ0M(JL))
        ZXLNH(JL) =LOG(Z1DZ0H(JL))
        ZXLNQ(JL) =LOG(Z1DZ0Q(JL))
      ENDDO

!*************************************************************************
      IF (.NOT.LPHYLIN) THEN
!*************************************************************************

!*       3. EXCHANGE COEFFIENTS DEPENDING UPON MONIN-OBUKHOV LENGTH
!           -------- ---------- --------- ---- ------------- ------

!           SOLVE Z/L ITERATIVELY
!           ----- --- -----------


!        3.1  FIRST AND SECOND GUESS TO INITIALIZE
!             ----- --- ------ ----- -- ----------

        IF (LDINIT) THEN
          DO JL=KIDIA,KFDIA

!             FIRST GUESS: INTERPLOLATE ETA-TABLE FOR POS. RI
!             -----------

            IF (PRICLS(JL) .GT. 0.) THEN
              ZRIB1=PRICLS(JL)*ZXLNM(JL)/ZXLNH(JL)
              IRIB=INT(ZRIB1/DRITBL)+1
              IF (IRIB .GE. JPRITBL) THEN
                ZETA1=RITBL(JPRITBL)
              ELSE
                ZX2  = IRIB*DRITBL
                ZA   = (ZX2-ZRIB1)/DRITBL
                ZB   = 1.-ZA
                ZETA1= ZA*RITBL(IRIB) + ZB*RITBL(IRIB+1)
              ENDIF
            ELSE
              ZETA1=PRICLS(JL)*ZXLNM(JL)/ZXLNH(JL)
            ENDIF

!             SECOND GUESS: WITH LOGARITHMIC TERMS
!             ------ -----

            ZETA2(JL)=ZETA1*ZXLNM(JL)*Z1DZ1D(JL)

          ENDDO
        ELSE
          DO JL=KIDIA,KFDIA
            ZETA2(JL)=PZDLM(JL)
          ENDDO
        ENDIF


!        3.2  BACK SUBSTITUTION
!             ---- ------------


        DO JL=KIDIA,KFDIA
          IF (ZETA2(JL) .GT. 0.) THEN
            ZPRH1=PSIHS(ZETA2(JL))
            ZPRH0=PSIHS(ZETA2(JL)/Z1DZ0H(JL))
            ZPRM1=PSIMS(ZETA2(JL))
            ZPRM0=PSIMS(ZETA2(JL)/Z1DZ0M(JL))
          ELSE
            ZPRH1=PSIHU(ZETA2(JL))
            ZPRH0=PSIHU(ZETA2(JL)/Z1DZ0H(JL))
            ZPRM1=PSIMU(ZETA2(JL))
            ZPRM0=PSIMU(ZETA2(JL)/Z1DZ0M(JL))
          ENDIF
          ZPRH=ZXLNH(JL)-ZPRH1+ZPRH0
          ZPRM=ZXLNM(JL)-ZPRM1+ZPRM0
          ZHU =ZPRM**2*Z1DZ1D(JL)/ZPRH
          ZETA3(JL) =PRICLS(JL)*ZHU
          ZF2(JL)  =PRICLS(JL)-ZETA2(JL)/ZHU
        ENDDO

!        3.3  ITERATE KITT TIMES
!             ------- ---- -----


        DO JIT=1, KITT
          DO JL=KIDIA,KFDIA
            IF (ZETA3(JL) .GT. 0.) THEN
              ZPRH1=PSIHS(ZETA3(JL))
              ZPRH0=PSIHS(ZETA3(JL)/Z1DZ0H(JL))
              ZPRM1=PSIMS(ZETA3(JL))
              ZPRM0=PSIMS(ZETA3(JL)/Z1DZ0M(JL))
            ELSE
              ZPRH1=PSIHU(ZETA3(JL))
              ZPRH0=PSIHU(ZETA3(JL)/Z1DZ0H(JL))
              ZPRM1=PSIMU(ZETA3(JL))
              ZPRM0=PSIMU(ZETA3(JL)/Z1DZ0M(JL))
            ENDIF
            ZPRH   =ZXLNH(JL)-ZPRH1+ZPRH0
            ZPRM   =ZXLNM(JL)-ZPRM1+ZPRM0
            ZF3(JL)=PRICLS(JL)-ZETA3(JL)*ZPRH/(Z1DZ1D(JL)*ZPRM**2)
            IF (ABS(ZF3(JL)-ZF2(JL)) .GT. 1.E-25) THEN
              ZETA=ZETA2(JL)-ZF2(JL)*(ZETA3(JL)-ZETA2(JL))/(ZF3(JL)-
     &         ZF2(JL))
            ELSE
              ZETA=ZETA3(JL)
            ENDIF

!             SAFETY PROVISION FOR DIVERGING ITERATIONS

            IF (ZETA*ZETA3(JL) .LT. 0.) ZETA=ZETA3(JL)/2.
            ZETA2(JL)=ZETA3(JL)
            ZF2(JL)  =ZF3(JL)
            ZETA3(JL)=ZETA
          ENDDO
        ENDDO

!        3.4  COPY ZNLEV/L TO OUTPUT ARRAY
!             ---- ------- -- ------ -----

        DO JL=KIDIA,KFDIA
          PZDL(JL)=ZETA3(JL)
        ENDDO


!        4.   COMPUTE EXCHANGE COEFFICIENTS
!             ------- -------- ------------

        DO JL=KIDIA,KFDIA

!             ASSUME MAXIMUM NOCTURNAL BOUNDARY LAYER HEIGHT
!             EQUAL TO RCHBHDL*L (5 TIMES OBUKHOV LENGTH)
!             AND UNIFORM PROFILES FROM H TO ZNLEV

          IF (ZETA3(JL) .GT. RCHBHDL) THEN
            ZL=ZNLEV(JL)/ZETA3(JL)
            ZNLEV(JL)=RCHBHDL*ZL+MAX(PZ0MM(JL),PZ0QM(JL))
            ZETA3(JL)=ZNLEV(JL)/ZL
            Z1DZ0M(JL)=ZNLEV(JL)/PZ0MM(JL)
            Z1DZ0H(JL)=ZNLEV(JL)/PZ0HM(JL)
            Z1DZ0Q(JL)=ZNLEV(JL)/PZ0QM(JL)
            ZXLNM(JL) =LOG(Z1DZ0M(JL))
            ZXLNH(JL) =LOG(Z1DZ0H(JL))
            ZXLNQ(JL) =LOG(Z1DZ0Q(JL))
          ENDIF

          IF (ZETA3(JL) .GT. 0.) THEN
            ZPRM1=PSIMS(ZETA3(JL))
            ZPRM0=PSIMS(ZETA3(JL)/Z1DZ0M(JL))
            ZPRH1=PSIHS(ZETA3(JL))
            ZPRH0=PSIHS(ZETA3(JL)/Z1DZ0H(JL))
            ZPRQ0=PSIHS(ZETA3(JL)/Z1DZ0Q(JL))
          ELSE
            ZPRM1=PSIMU(ZETA3(JL))
            ZPRM0=PSIMU(ZETA3(JL)/Z1DZ0M(JL))
            ZPRH1=PSIHU(ZETA3(JL))
            ZPRH0=PSIHU(ZETA3(JL)/Z1DZ0H(JL))
            ZPRQ0=PSIHU(ZETA3(JL)/Z1DZ0Q(JL))
          ENDIF
          ZPRM   =ZXLNM(JL)-ZPRM1+ZPRM0
          ZPRH   =ZXLNH(JL)-ZPRH1+ZPRH0
          ZPRQ   =ZXLNQ(JL)-ZPRH1+ZPRQ0
          ZAUX1  =ZCONS12*PAPHM1(JL,KLEV+1)/
     &     (PTM1(JL,KLEV)*(1.+RETV*PQM1(JL,KLEV)))
          ZUABS  =SQRT(ZDU2(JL))
          ZAUX2  =ZAUX1*ZUABS*RKAP**2

          PCFM(JL)=ZAUX2/(ZPRM**2)
          PCFH(JL)=ZAUX2/(ZPRM*ZPRH)
          PCFQ(JL)=ZAUX2/(ZPRM*ZPRQ)

!             ARRAY'S NEEDED BY *VDFHGHT* AND *VDFT2M*

          PCDN(JL)=(RKAP/ZXLNM(JL))**2
          PCFNC(JL)=ZAUX1*ZUABS*PCDN(JL)

        ENDDO

!*************************************************************************
      ELSE
!*************************************************************************

!*       5.  EXCHANGE COEFFIENTS DEPENDING UPON RICHARDSON NUMBER
!            -------- ---------- --------- ---- ---------- ------


        DO JL=KIDIA,KFDIA

          ZCDNH =1./(ZXLNM(JL)*ZXLNH(JL))
          ZCDNQ =1./(ZXLNM(JL)*ZXLNQ(JL))
          ZCDNM =1./(ZXLNM(JL)*ZXLNM(JL))
       
          ZCM = ZC*SQRT(Z1DZ0M(JL))
          ZCH = ZC*SQRT(Z1DZ0H(JL))
          ZCQ = ZC*SQRT(Z1DZ0Q(JL))

!*        STABILITY FUNCTIONS 

          IF (PRICLS(JL).GT.0) THEN
            PCFM(JL)=ZCDNM/(1.+Z2B*PRICLS(JL)/SQRT(1.+ZD*PRICLS(JL)))
            PCFH(JL)=ZCDNH/(1.+Z3B*PRICLS(JL)*SQRT(1.+ZD*PRICLS(JL)))
            PCFQ(JL)=ZCDNQ/(1.+Z3B*PRICLS(JL)*SQRT(1.+ZD*PRICLS(JL)))
          ELSE
            PCFM(JL)=ZCDNM*(1.-Z2B*PRICLS(JL)/
     &       (1.+Z3B*RKAP*RKAP*ZCDNM*ZCM*SQRT(ABS(PRICLS(JL)))))
            PCFH(JL)=ZCDNH*(1.-Z3B*PRICLS(JL)/
     &       (1.+Z3B*RKAP*RKAP*ZCDNH*ZCH*
     &  SQRT(ABS(PRICLS(JL)))))               
            PCFQ(JL)=ZCDNQ*(1.-Z3B*PRICLS(JL)/
     &       (1.+Z3B*RKAP*RKAP*ZCDNQ*ZCQ*
     &  SQRT(ABS(PRICLS(JL)))))               
          ENDIF

          ZAUX1  =ZCONS12*PAPHM1(JL,KLEV+1)/
     &     (PTM1(JL,KLEV)*(1.+RETV*PQM1(JL,KLEV)))
          ZUABS  =SQRT(ZDU2(JL))
          ZAUX2  =ZAUX1*ZUABS*RKAP**2

          PCFM(JL)=ZAUX2*PCFM(JL)
          PCFH(JL)=ZAUX2*PCFH(JL)
          PCFQ(JL)=ZAUX2*PCFQ(JL)

!*        ARRAY'S NEEDED BY *VDFT2M*

          PCDN(JL)=(RKAP/ZXLNM(JL))**2

        ENDDO

!*************************************************************************
      ENDIF
!*************************************************************************

      RETURN
      END SUBROUTINE VDFEXCS
