      SUBROUTINE RADLSW( KIDIA, KFDIA,KLON, KTDIA,KLEV
     &  , KMODE, KFLUX , KRAD , KAER
     &  , PRII0
     &  , PAER , PALBD , PALBP, PAPH , PAP
     &  , PCCO2, PCLFR , PDP  , PEMIS, PLSM, PMU0, POZON
     &  , PQ   , PQIWP , PQLWP, PQS
     &  , PTH  , PT    , PTS

     &  , PFCT , PFLT  , PFCS , PFLS , PFRSOD           )

!**** *RADLSW* - INTERFACE TO ECMWF LW AND SW RADIATION SCHEMES

!     PURPOSE.
!     --------
!           CONTROLS RADIATION COMPUTATIONS

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
! PAER   : (KLON,KLEV,5)     ; OPTICAL THICKNESS OF THE AEROSOLS
! PALBD  : (KLON,2)          ; SURF. SW ALBEDO FOR DIFFUSE RADIATION
! PALBP  : (KLON,2)          ; SURF. SW ALBEDO FOR PARALLEL RADIATION
! PAPH   : (KLON,KLEV+1)     ; HALF LEVEL PRESSURE
! PAP    : (KLON,KLEV)       ; FULL LEVEL PRESSURE
! PCCO2  :                   ; CONCENTRATION IN CO2 (PA/PA)
! PCLFR  : (KLON,KLEV)       ; CLOUD FRACTIONAL COVER
! PDP    : (KLON,KLEV)       ; LAYER PRESSURE THICKNESS
! PEMIS  : (KLON)            ; SURFACE EMISSIVITY
! PLSM   : (KLON)            ; LAND-SEA MASK
! PMU0   : (KLON)            ; SOLAR ANGLE
! POZON  : (KLON,KLEV)       ; CONCENTRATION IN OZONE (PA/PA)
! PQ     : (KLON,KLEV)       ; SPECIFIC HUMIDITY PA/PA
! PQIWP  : (KLON,KLEV)       ; SOLID  WATER KG/KG
! PQLWP  : (KLON,KLEV)       ; LIQUID WATER KG/KG
! PQS    : (KLON,KLEV)       ; SATURATION WATER VAPOR  KG/KG
! PTH    : (KLON,KLEV+1)     ; HALF LEVEL TEMPERATURE
! PT     : (KLON,KLEV)       ; FULL LEVEL TEMPERATURE
! PTS    : (KLON)            ; SURFACE TEMPERATURE
!     ==== OUTPUTS ===
! PFCT   : (KLON,KLEV+1)     ; CLEAR-SKY LW NET FLUXES
! PFLT   : (KLON,KLEV+1)     ; TOTAL LW NET FLUXES
! PFCS   : (KLON,KLEV+1)     ; CLEAR-SKY SW NET FLUXES
! PFLS   : (KLON,KLEV+1)     ; TOTAL SW NET FLUXES
! PFRSOD : (KLON)            ; TOTAL-SKY SURFACE SW DOWNWARD FLUX

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHORS.
!     --------
!        J.-J. MORCRETTE         *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-02-04
!        J.-J. MORCRETTE 94-11-15 DIRECT/DIFFUSE SURFACE ALBEDO
!        08/96: J.-J. Morcrette/Ph. Dandin: tests of eff. radius param.
!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,R        ,RD
      USE YOELW    , ONLY : NTRA     ,NUA
      USE YOERDU   , ONLY : NUAER    ,NTRAER   ,REELOG   ,REPSC    ,DIFF
      USE YOERDI   , ONLY : REPCLC
      USE YOECLOP  , ONLY : RYFWCA   ,RYFWCB   ,RYFWCC   ,RYFWCD   ,
     &            RYFWCE   ,RYFWCF   ,REBCUA   ,REBCUB   ,REBCUC   ,
     &            REBCUD   ,REBCUE   ,REBCUF   ,REFFIA   ,REFFIB

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------
      REAL PALBD(KLON,2)   , PALBP(KLON,2)
      REAL PEMIS(KLON)
      REAL PLSM(KLON)      , PMU0(KLON)
      REAL PCCO2           , POZON(KLON,KLEV)
      REAL PTS(KLON)
      REAL PT (KLON,KLEV)  , PAP (KLON,KLEV)
      REAL PTH(KLON,KLEV+1), PAPH(KLON,KLEV+1)
      REAL PDP(KLON,KLEV)
      REAL PQ (KLON,KLEV)  , PQS(KLON,KLEV)
      REAL PQIWP(KLON,KLEV), PQLWP(KLON,KLEV)
      REAL PCLFR(KLON,KLEV)
      REAL PAER (KLON,KLEV,5)

!     ==== COMPUTED IN RADLSW ===
      REAL PFCS(KLON,KLEV+1), PFCT(KLON,KLEV+1)
      REAL PFLS(KLON,KLEV+1), PFLT(KLON,KLEV+1)
      REAL PFRSOD(KLON)

!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------
!     -----------------------------------------------------------------

!-- ARRAYS FOR LOCAL VARIABLES -----------------------------------------

      REAL
     &    ZALBD(KLON,2)      , ZALBP(KLON,2)
     &  , ZCG(KLON,2,KLEV)   , ZCLDLD(KLON,KLEV), ZCLDLU(KLON,KLEV)
     &  , ZCLDSW(KLON,KLEV)  , ZCLD0(KLON,KLEV)
     &  , ZDT0(KLON)         , ZEMD  (KLON,KLEV), ZEMU  (KLON,KLEV)
     &  , ZEMIS(KLON)        , ZFDD(KLON)
     &  , ZFLUX (KLON,2,KLEV+1)                 , ZFLUC(KLON,2,KLEV+1)
     &  , ZFIWP(KLON)        , ZFLWP(KLON)
!    R  , ZLAT(KLON)         , ZLON(KLON)
     &  , ZMU0(KLON)         , ZOMEGA(KLON,2,KLEV+1)
     &  , ZOZ(KLON,KLEV)
     &  , ZPMB(KLON,KLEV+1)  , ZPSOL(KLON)
      REAL
     &    ZTAU (KLON,2,KLEV) , ZTAVE (KLON,KLEV), ZTL(KLON,KLEV+1)
     &  , ZFCDWN(KLON,KLEV+1), ZFCUP(KLON,KLEV+1)
     &  , ZFSDWN(KLON,KLEV+1), ZFSUP(KLON,KLEV+1)
     &  , ZFSUPN(KLON)       , ZFSUPV(KLON)
     &  , ZFCUPN(KLON)       , ZFCUPV(KLON)
     &  , ZFSDNN(KLON)       , ZFSDNV(KLON)
     &  , ZFCDNN(KLON)       , ZFCDNV(KLON)
     &  , ZCOOLR(KLON,KLEV)  , ZCOOLC(KLON,KLEV)
     &  , ZHEATR(KLON,KLEV)  , ZHEATC(KLON,KLEV)
     &  , ZVIEW(KLON)
      REAL
     &    ZRADIP(KLON)       , ZRADLP(KLON)

!     -----------------------------------------------------------------

!*         1.     SET-UP INPUT QUANTITIES FOR RADIATION
!                 -------------------------------------



      DO JL = KIDIA,KFDIA
        ZFCUP(JL,KLEV+1) = 0.
        ZFCDWN(JL,KLEV+1) = REELOG
        ZFSUP(JL,KLEV+1) = 0.
        ZFSDWN(JL,KLEV+1) = REELOG
        ZFLUX(JL,1,KLEV+1) = 0.
        ZFLUX(JL,2,KLEV+1) = 0.
        ZFLUC(JL,1,KLEV+1) = 0.
        ZFLUC(JL,2,KLEV+1) = 0.
        ZFSDNN(JL) = 0.
        ZFSDNV(JL) = 0.
        ZFCDNN(JL) = 0.
        ZFCDNV(JL) = 0.
        ZFSUPN(JL) = 0.
        ZFSUPV(JL) = 0.
        ZFCUPN(JL) = 0.
        ZFCUPV(JL) = 0.
        ZPSOL(JL) = PAPH(JL,KLEV+1)
        ZPMB(JL,1) = ZPSOL(JL) / 100.
        ZDT0(JL) = PTS(JL) - PTH(JL,KLEV+1)
      ENDDO

!*         1.1    INITIALIZE VARIOUS FIELDS
!                 -------------------------


      DO JL = KIDIA,KFDIA
        ZALBD(JL,1)=PALBD(JL,1)
        ZALBD(JL,2)=PALBD(JL,2)
        ZALBP(JL,1)=PALBP(JL,1)
        ZALBP(JL,2)=PALBP(JL,2)
        ZEMIS(JL)  =PEMIS(JL)
        ZMU0(JL)   =PMU0(JL)
      ENDDO

      DO JK = 1 , KLEV
        JKP1 = JK + 1
        JKL = KLEV+ 1 - JK
        JKLP1 = JKL + 1
        DO JL = KIDIA,KFDIA
          ZPMB(JL,JK+1)=PAPH(JL,JKL)/100.
          ZOZ(JL,JK)   = POZON(JL,JKL) * 46.6968 / RG
          ZCLD0(JL,JK) = 0.
          ZFCUP(JL,JK) = 0.
          ZFCDWN(JL,JK) = 0.
          ZFSUP(JL,JK) = 0.
          ZFSDWN(JL,JK) = 0.
          ZFLUX(JL,1,JK) = 0.
          ZFLUX(JL,2,JK) = 0.
          ZFLUC(JL,1,JK) = 0.
          ZFLUC(JL,2,JK) = 0.
        ENDDO
      ENDDO


!** INPUTS ARE FULL LEVEL TEMPERATURES + SURFACE TEMPERATURE
!        INTERPOLATION TO GET HALF-LEVEL TEMPERATURES FOLLOWS
!        WHAT IS DONE IN *RADINT* AND *RADHEAT*

!* LLINTRP=.T.  Half-level temperatures on the coarse grid are
!               vertically interpolated linearly with horizontal
!               sampled pressure from the full-level temperatures
!               of the sampled grid.

!* LLINTRP=.F.  Half-level temperatures are those horizontally
!               sampled on the coarse grid

      LLINTRP=.FALSE.
      IF (LLINTRP) THEN
        DO JK=2,KLEV
          DO JL=KIDIA,KFDIA
            PTH(JL,JK)=(PT  (JL,JK-1)*PAP  (JL,JK-1)
     &       *(PAP  (JL,JK)-PAPH  (JL,JK))
     &       +PT  (JL,JK)*PAP  (JL,JK)*(PAPH  (JL,JK)-PAP  (JL,JK-1)))
     &       *(1./(PAPH  (JL,JK)*(PAP  (JL,JK)-PAP  (JL,JK-1))))
          ENDDO
        ENDDO
        DO JL=KIDIA,KFDIA
          PTH(JL,1)= PT  (JL,1)-PAP  (JL,1)*(PT  (JL,1)-PTH(JL,2))
     &     /(PAP  (JL,1)-PAPH  (JL,2))
          PTH(JL,KLEV+1)= PTS(JL)
        ENDDO
      ENDIF
      DO JK=1,KLEV
        JKL=KLEV+1-JK
        JKLP1=JKL+1
        DO JL=KIDIA,KFDIA
          ZTL(JL,JK)=PTH(JL,JKLP1)
          ZTAVE(JL,JK)=PT(JL,JKL)
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        ZTL(JL,KLEV+1)= PTH(JL,1)
        ZPMB(JL,KLEV+1) = PAPH(JL,1)/100.
      ENDDO
!***

!     ------------------------------------------------------------------

!*         2.     CLOUD AND AEROSOL PARAMETERS
!                 ----------------------------


      DO JK = 1 , KLEV
        IKL = KLEV + 1 - JK

! --- INITIALIZE OPTICAL PROPERTIES TO CLEAR SKY VALUES
        DO JL = KIDIA,KFDIA
          ZCLDSW(JL,JK)  = 0.
          ZTAU(JL,1,JK)  = 0.
          ZTAU(JL,2,JK)  = 0.
          ZOMEGA(JL,1,JK)= 1.
          ZOMEGA(JL,2,JK)= 1.
          ZCG(JL,1,JK)   = 0.
          ZCG(JL,2,JK)   = 0.
          ZCLDLD(JL,JK)  = 0.
          ZCLDLU(JL,JK)  = 0.
        ENDDO

        DO JL = KIDIA,KFDIA
          ZPMBM=0.5*(ZPMB(JL,JK)+ZPMB(JL,JK+1))
          PCLFR(JL,IKL)=MAX(REPSC,MIN(PCLFR(JL,IKL),1.-REPSC))

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)
          ZLWGKG=MAX(PQLWP(JL,IKL)*1000.,0.0)
          ZIWGKG=MAX(PQIWP(JL,IKL)*1000.,0.0)
          IF (PCLFR(JL,IKL).GT.(2.*REPCLC)) THEN
            ZLWGKG=ZLWGKG/PCLFR(JL,IKL)
            ZIWGKG=ZIWGKG/PCLFR(JL,IKL)
          ELSE
            ZLWGKG=0.
            ZIWGKG=0.
          ENDIF
          ZFLWP(JL)= ZLWGKG*PDP(JL,IKL)/RG
          ZFIWP(JL)= ZIWGKG*PDP(JL,IKL)/RG
          ZLWC=ZLWGKG*100.*ZPMBM/(RD*ZTAVE(JL,JK))
          ZIWC=ZIWGKG*100.*ZPMBM/(RD*ZTAVE(JL,JK))

! --- EFFECTIVE RADIUS FOR WATER AND ICE PARTICLES

          ZRADLP(JL)=10. + (1000.-ZPMBM)*0.035
! ===========================================================

! Modifications Martin et al.
!      IF (PLSM(JL).LT.0.5) THEN
!         ZASEA=150.
!         ZD=0.33
!         ZNTOT=-1.15E-03*ZASEA*ZASEA+0.963*ZASEA+5.30
!      ELSE
!         ZALND=900.
!         ZD=0.43
!         ZNTOT=-2.10E-04*ZALND*ZALND+0.568*ZALND-27.9
!      END IF
!      ZNUM=3.*ZLWC*(1.+3.*ZD*ZD)**2
!      ZDEN=4*RPI*ZNTOT*(1.+ZD*ZD)**3
!      ZRADLP(JL)=(ZNUM/ZDEN)**0.333

! ===========================================================
! ___________________________________________________________

! Modifications de la parametrisation des rayons effectifs :
! Dandin Ph., C. Pontikis, and E. Hicks, 1996: Sensitivity of a
! GCM to changes in the droplet effective radius parameterization.
! Subm. to Geoph. Res. Letters.
! d'apres :
! Pontikis C., 1995: Contribution to the droplet effective radius
! parameterization of warm convective clouds: Clear air entrainment
! effects. Geoph. Res. Letters, 22, 795-798.
!c il peut etre utile dans surdi.F de faire :
!                           s/REPCLC=1.E-12/REPCLC=1.E-3/
!     IF(PLSM(JL).LT.0.5) THEN
! On est sur Mer
!        ZERCST = 15.23
!     ELSE
! On est sur Terre
!        ZERCST = 8.93
!     ENDIF

!     IF(ZLWGKG.NE.0.) THEN
!        ZRADLP(JL) = ZERCST * (ZLWGKG ** (1./3.))
!     ELSE
!        ZRADLP(JL) = 0.
!     ENDIF
! ___________________________________________________________

          ZRADIP(JL)=REFFIA + REFFIB * ZIWC

        ENDDO


!   -------------------------
! --+ SW OPTICAL PARAMETERS +  Water clouds after Fouquart (1987)
!   -------------------------  Ice clouds (Ebert, Curry, 1992)

        DO JL = KIDIA,KFDIA
          IF (ZFLWP(JL)+ZFIWP(JL) .NE.0.) THEN
            ZICEWP = ZFIWP(JL)
            ZLIQWP = ZFLWP(JL)
            ZTO1L =ZLIQWP*(RYFWCA(1)+RYFWCB(1)/ZRADLP(JL))
            ZTO2L =ZLIQWP*(RYFWCA(2)+RYFWCB(2)/ZRADLP(JL))
            ZG1L = RYFWCF(1)
            ZG2L = RYFWCF(2)
            ZO1L = RYFWCC(1)-RYFWCD(1)*EXP(-RYFWCE(1)*ZTO1L)
            ZO2L = RYFWCC(2)-RYFWCD(2)*EXP(-RYFWCE(2)*ZTO1L)

            ZTO1I = ZICEWP*(REBCUA(1)+REBCUB(1)/ZRADIP(JL))
            ZTO2I = ZICEWP*(REBCUA(2)+REBCUB(2)/ZRADIP(JL))
            ZG1I  = REBCUE(1)+REBCUF(1)*ZRADIP(JL)
            ZG2I  = REBCUE(2)+REBCUF(2)*ZRADIP(JL)
            ZO1I  = REBCUC(1)-REBCUD(1)*ZRADIP(JL)
            ZO2I  = REBCUC(2)-REBCUD(2)*ZRADIP(JL)

!  - MIX of WATER and ICE CLOUDS
            ZTAUMX1= ZTO1L + ZTO1I
            ZTAUMX2= ZTO2L + ZTO2I
            ZOMGMX1= ZTO1L*ZO1L + ZTO1I*ZO1I
            ZOMGMX2= ZTO2L*ZO2L + ZTO2I*ZO2I
            ZASYMX1= ZTO1L*ZO1L*ZG1L + ZTO1I*ZO1I*ZG1I
            ZASYMX2= ZTO2L*ZO2L*ZG2L + ZTO2I*ZO2I*ZG2I

            ZASYMX1= ZASYMX1/ZOMGMX1
            ZASYMX2= ZASYMX2/ZOMGMX2
            ZOMGMX1= ZOMGMX1/ZTAUMX1
            ZOMGMX2= ZOMGMX2/ZTAUMX2

! --- SW FINAL CLOUD OPTICAL PARAMETERS

            ZCLDSW(JL,JK)  = PCLFR(JL,IKL)
            ZTAU(JL,1,JK)  = ZTAUMX1
            ZTAU(JL,2,JK)  = ZTAUMX2
            ZOMEGA(JL,1,JK)= ZOMGMX1
            ZOMEGA(JL,2,JK)= ZOMGMX2
            ZCG(JL,1,JK)   = ZASYMX1
            ZCG(JL,2,JK)   = ZASYMX2
          ENDIF
        ENDDO


!   -------------------------
! --+ LW OPTICAL PARAMETERS +  Water and Ice from Smith and Shi (1992)
!   -------------------------

        DO JL = KIDIA,KFDIA
          IF (ZFLWP(JL)+ZFIWP(JL).NE.0.) THEN
            ZMULTL=1.2-0.006*ZRADLP(JL)
            ZMULTI=1.2-0.006*ZRADIP(JL)
            ZMSALD= 0.158*ZMULTL
            ZMSALU= 0.130*ZMULTL
            ZMSAID= 0.113*ZMULTI
            ZMSAIU= 0.093*ZMULTI
            ZCLDLD(JL,JK) = PCLFR(JL,IKL)*(1.-EXP(-ZMSALD*ZFLWP(JL)
     &       -ZMSAID*ZFIWP(JL)))
            ZCLDLU(JL,JK) = PCLFR(JL,IKL)*(1.-EXP(-ZMSALU*ZFLWP(JL)
     &       -ZMSAIU*ZFIWP(JL)))
          ENDIF
        ENDDO

      ENDDO

      NUAER = NUA
      NTRAER = NTRA

!     ------------------------------------------------------------------

!*         2.1    DIFFUSIVITY FACTOR OR SATELLITE VIEWING ANGLE
!                 ---------------------------------------------


      DO JL = KIDIA,KFDIA
        ZVIEW(JL) = DIFF
      ENDDO

!     IF (IGEO.GT.1) THEN
!        CALL RADGEO ( KIDIA,KFDIA,KLON
!    S               , ZLAT, ZLON
!    S               , ZVIEW                     )
!     END IF

!     ------------------------------------------------------------------

!*         3.     CALL LONGWAVE RADIATION CODE
!                 ----------------------------



!*         3.1    FULL LONGWAVE RADIATION COMPUTATIONS
!                 ------------------------------------


      CALL LW ( KIDIA, KFDIA , KLON , KTDIA, KLEV
     & , KAER , KMODE, KFLUX , KRAD
     & , PCCO2, ZCLDLD,ZCLDLU, PDP   , ZDT0 , ZEMIS ,ZPMB,ZPSOL,POZON
     & , ZTL  , PAER , ZTAVE , ZVIEW , PQ
     & , ZCOOLR,ZCOOLC,ZFLUX , ZFLUC )


!     ------------------------------------------------------------------

!*         4.     CALL SHORTWAVE RADIATION CODE
!                 -----------------------------


      ZRMUZ=0.
      DO JL = KIDIA,KFDIA
        ZRMUZ = MAX (ZRMUZ, ZMU0(JL))
      ENDDO

      IF (ZRMUZ.GT.0.) THEN

        CALL SW ( KIDIA,KFDIA, KLON , KTDIA , KLEV, KAER
     &   , PRII0 , PCCO2 , ZPSOL , ZALBD , ZALBP , PQ   , PQS
     &   , ZMU0  , ZCG   , ZCLDSW, PDP   , ZOMEGA, ZOZ  , ZPMB
     &   , ZTAU  , ZTAVE , PAER
     &   , ZHEATR, ZFSDWN, ZFSUP
     &   , ZFSDNN, ZFSDNV, ZFSUPN, ZFSUPV    
     &   , ZFCDNN, ZFCDNV, ZFCUPN, ZFCUPV     )

        IF (KMODE.EQ.1.OR.KMODE.EQ.2) THEN
          CALL SW ( KIDIA,KFDIA, KLON , KTDIA , KLEV, KAER
     &     , PRII0 , PCCO2 , ZPSOL , ZALBD , ZALBP , PQ   , PQS
     &     , ZMU0  , ZCG   , ZCLD0 , PDP   , ZOMEGA, ZOZ  , ZPMB
     &     , ZTAU  , ZTAVE , PAER
     &     , ZHEATC, ZFCDWN, ZFCUP
     &     , ZFSDNN, ZFSDNV, ZFSUPN, ZFSUPV    
     &     , ZFCDNN, ZFCDNV, ZFCUPN, ZFCUPV     )

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*         5.     FILL UP THE MODEL NET LW AND SW RADIATIVE FLUXES
!                 ------------------------------------------------


      DO JKL = 1 , KLEV+1
        JK = KLEV+1 + 1 - JKL
        DO JL = KIDIA,KFDIA
          PFLS(JL,JKL) = ZFSDWN(JL,JK) - ZFSUP(JL,JK)
          PFLT(JL,JKL) = - ZFLUX(JL,1,JK) - ZFLUX(JL,2,JK)
        ENDDO
      ENDDO

      DO JL = KIDIA,KFDIA
        PFRSOD(JL)=ZFSDWN(JL,1)
      ENDDO

      IF (KMODE.EQ.1) THEN
        DO JKL = 1 , KLEV+1
          JK = KLEV+1 + 1 - JKL
          DO JL = KIDIA,KFDIA
            PFCS(JL,JKL) = ZFCDWN(JL,JK) - ZFCUP(JL,JK)
            PFCT(JL,JKL) = - ZFLUC(JL,1,JK) - ZFLUC(JL,2,JK)
          ENDDO
        ENDDO
      ENDIF


!     --------------------------------------------------------------

      RETURN
      END SUBROUTINE RADLSW
