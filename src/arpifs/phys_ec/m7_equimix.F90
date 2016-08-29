SUBROUTINE M7_EQUIMIX &
  & (KIDIA, KFDIA , KLON , KLEV   , &
  &  PAPP1, PTTN  , PTP1 , PRELHUM, &
  &  PM6RP, PM6DRY, PRHOP, PWW    , PAERNL  )
  !
  !    *m7_equimix*   calculates the ambient radii of the particles with
  !                   sulphate, b/o carbon and dust.
  !
  !    Authors:
  !    --------
  !    J. Wilson and E. Vignati, JRC (original source)               05/2000
  !    P. Stier, MPI                 (f90-version, changes, comments)   2001
  !
  !    Purpose:
  !    --------
  !    This routine calculates the ambient radii for mixed particles without
  !    sea salt with mass of ttn molecules, converts them to count mean radii and
  !    stores them in the array with address pm6rp.
  !    It additionally calculates the ambient particle density.
  !
  !    Method:
  !    -------
  !    The calculations of the ambient particle properties are based on 
  !    parameterisations of the mass of sulfate and density derived 
  !    by Julian Wilson from a regression analysis of results of solving 
  !    the generalised Kelvin equation using (F. J. Zeleznik, J. Phys. Chem.
  !    Ref. Data 20, 1157, 1991), for an H2SO4-H2O mixture, in the 
  !    following parameter ranges: 

  !       1e2   < pttn    < 1E11  [molecules]
  !       0.2   < prelhum < 0.9   [1]
  !       240   < ptp1    < 330   [K]
  !       10000 < papp1   < 100000  [Pa]
  !
  !    Due to the limitations of the parametrisation, the ambient temperature
  !    is restricted to a minimum of 240 K within this subroutine. 
  !
  !    For this application to mixed aerosols with an insoluble core we
  !    assume the H2O uptake by the particle to be that of a pure 
  !    H2SO4 / H2O particle containing the H2SO4 mass of the mixed aerosol.
  !
  !    Interface:
  !    ----------
  !    *m7_equimix* is called from *m7*
  !
  !    Externals:
  !    ----------
  !    none
  !
  !  Modifications:
  !  --------------
  !  20091112: JJMorcrette, Adaptation to ECMWF IFS 
  !

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YO_AERO_M7 ,ONLY : NAERMOD, NMOD,    NSOL,           &
  &                    IBCKS,   IOCKS,   ISSAS,   IBCAS, &
  &                    IOCAS,   IDUAS,   ISSCS,   IBCCS, &
  &                    IOCCS,   IDUCS,                   &
  &                    WVB,     GMB,     AVO,     WH2SO4,&
  &                    RAM2CMR,                          &
  &                    DBC,     DOC,     DDUST,   DH2SO4,&
  &                    DH2O

USE YOMCST    ,ONLY : RPI
                

  IMPLICIT NONE
  !
  ! pttn      = average mass for single compound in each mode 
  !             [in molec. for sulphate and in ug for bc, oc, ss, and dust]
  ! pm6rp     = count mean radius under ambient conditions
  ! pm6dry    = count mean radius under dry conditions
  ! paernl    = aerosol number for each mode [cm-3]
  ! pww       = aerosol water content for each mode [kg(water) m-3(air)]
  ! zwso4     = percentage by mass of sulfate in a H2O-H2SO4 particle 
  !             containing pttn molecules of sulfate under ambient conditions
  ! zvso4     = volume of pttn molecules of sulfate [cm3]
  ! zmso4     = mass of pttn molecules of sulfate [g]
  ! zdso4h2o  = density of sulfate-h2o fraction of a particle with average 
  !             mass [g.cm-3]
  ! zmso4h2o  = mass of sulfate-h2o fraction of a particle with average mass [g]
  ! zvso4h2o  = volume of sulfate-h2o fraction of a particle with average 
  !             mass [cm3]
  ! zinsvol   = total volume of insoluble compounds in a single particle of 
  !             average mass [cm3]
  ! zinsmass  = total mass of insoluble compounds in a single 
  !             particle of average mass [cm3]

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN) :: PAPP1(KLON ,KLEV)      , PTP1(KLON ,KLEV),         &
  &                           PRELHUM(KLON ,KLEV)    , PTTN(KLON ,KLEV,NAERMOD), &
  &                           PAERNL(KLON ,KLEV,NMOD) 

REAL(KIND=JPRB),INTENT(OUT):: PRHOP(KLON ,KLEV,NMOD) , &
  &                           PM6DRY(KLON ,KLEV,NSOL), PM6RP(KLON ,KLEV,NMOD), &
  &                           PWW(KLON ,KLEV,NMOD)

  !
  ! Local variables:
  !
INTEGER(KIND=JPIM) :: JK, JL, JMOD

REAL(KIND=JPRB) :: ZSEASALT,    ZINSVOL,     ZINSMAS,                &
  &                ZWSO4,       ZVSO4,       ZMSO4,                  &
  &                ZVSO4H2O,    ZMSO4H2O,    ZDSO4H2O,               &
  &                ZAPP1,       ZRH,         ZTK
                    
REAL(KIND=JPRB) :: ZLNM2,       ZLN3,        ZLN32,      ZTK2,       &
  &                ZLNM,        ZSS2       

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_EQUIMIX',0,ZHOOK_HANDLE)
  !
  !
!CDIR unroll=5
  DO JMOD=2,NSOL
     DO JK=1,KLEV
        DO JL=KIDIA,KFDIA

           !--- 1) Split particle quantities into soluble (sea salt) and --------------
           !       non soluble (organic carbon + black carbon + dust) parts:
           !       (N.B. densities are assumed independent of temperature & pressure)

           SELECT CASE (JMOD)

              CASE (2)
                 ZSEASALT=0._JPRB
                 ZINSVOL=1.E-6_JPRB*(PTTN(JL,JK,IBCKS)/DBC+PTTN(JL,JK,IOCKS)/DOC)
                 ZINSMAS=1.E-6_JPRB*(PTTN(JL,JK,IBCKS)+PTTN(JL,JK,IOCKS))
              CASE (3)
                 ZSEASALT=PTTN(JL,JK,ISSAS)
                 ZINSVOL=1.E-6_JPRB*(PTTN(JL,JK,IBCAS)/DBC+PTTN(JL,JK,IOCAS)/DOC+ &
                   &                 PTTN(JL,JK,IDUAS)/DDUST)
                 ZINSMAS=1.E-6_JPRB*(PTTN(JL,JK,IBCAS)+PTTN(JL,JK,IOCAS)+         &
                   &                 PTTN(JL,JK,IDUAS))
              CASE (4)
                 ZSEASALT=PTTN(JL,JK,ISSCS)
                 ZINSVOL=1.E-6_JPRB*(PTTN(JL,JK,IBCCS)/DBC+PTTN(JL,JK,IOCCS)/DOC+ &
                   &                 PTTN(JL,JK,IDUCS)/DDUST)
                 ZINSMAS=1.E-6_JPRB*(PTTN(JL,JK,IBCCS)+PTTN(JL,JK,IOCCS)+         &
                   &                 PTTN(JL,JK,IDUCS))
           END SELECT

           !--- 2) Calculation of the particle properties in the absense of sea salt: --
           !  

           IF (PTTN(JL,JK,JMOD) > 0.0_JPRB .AND. ZINSVOL > 0.0_JPRB .AND. ZSEASALT < 1.E-15_JPRB ) THEN

              !--- 2.1) Calculation of the ambient particle properties: ----------------
              !         
              !--- Constrain ambient temperature and relative humidity to 
              !    conditions for which the parametrisation of the liquid 
              !    water content works:
              !
              ! Temperature:
              ZTK = PTP1(JL,JK)
              ZTK = MAX(ZTK , 240._JPRB)

              ! Relative Humidity:
              ZRH = PRELHUM(JL,JK)
              ZRH = MAX(ZRH , 0.05_JPRB)
              ZRH = MIN(ZRH , 0.90_JPRB)
              
              !--- Assign auxiliary variables:

              ZAPP1=PAPP1(JL,JK)
              ZLNM = LOG(PTTN(JL,JK,JMOD))
              ZLNM2 = ZLNM*ZLNM
              ZSS2 = ZRH**2
              ZTK2 = ZTK*ZTK
              ZLN3 = ZLNM/3.0_JPRB
              ZLN32 = ZLN3*ZLN3

              !--- Percentage by weight of sulfate in the particle [%]:
              !    (Here we ignore any insoluble mass.)

              ZWSO4 =  WVB(1) + WVB(2)*ZLNM + WVB(3)*ZRH*ZLNM + WVB(4)*ZTK*ZLNM +  &
                &      WVB(5)*ZRH/ZTK + WVB(6)*ZLNM2*ZRH + WVB(7)*ZLNM2*ZTK +      &
                &      WVB(8)*ZLNM*ZSS2 + WVB(9)*ZLNM*ZTK2 + WVB(10)*ZLNM2*ZSS2 +  &
                &      WVB(11)*ZLNM2*ZTK2 + WVB(12)*ZSS2/ZTK2 + WVB(13)*ZLNM2 +    &
                &      WVB(14)*ZLNM2*ZLNM + WVB(15)*ZLNM2*ZLNM2 +                  &
                &      WVB(16)*ZSS2*ZRH/(ZTK2*ZTK) + WVB(17)*LOG(ZRH*ZTK/ZAPP1)

              !--- Dry mass of sulfate in an average particle [g]:

              ZMSO4 = PTTN(JL,JK,JMOD)*WH2SO4/AVO

              !--- Dry volume of sulfate in an average particle [cm3]:
              !    Any temperature or pressure dependency of the 
              !    sulfate density is ingored.

              ZVSO4 = ZMSO4/DH2SO4

              !--- Mass of sulfate + water in an average particle [g]:

              ZMSO4H2O = ZMSO4/(ZWSO4/100.0_JPRB)

              !--- Density of the sulfate-water fraction of an average particle [g cm-3]:
              !@@@ Check: changed zwvso4 into zwso4 (now the mass!)

              ZDSO4H2O = GMB(1) + GMB(2)*ZWSO4 + GMB(3)*ZLN3 + GMB(4)*ZRH +        &
                &        GMB(5)*ZTK + GMB(6)*ZLN32 + GMB(7)*ZLN3/ZRH +             &
                &        GMB(8)*ZLN3/ZTK + GMB(9)*ZTK2
         
              !--- Limits for zdso4h2o: H2O(0.99) and pure H2SO4 (1.841):
              !
              ZDSO4H2O=MAX(ZDSO4H2O,DH2O)
              ZDSO4H2O=MIN(ZDSO4H2O,DH2SO4)
              
              !--- Volume of sulfate-water fraction of an average particle [cm3]:

              ZVSO4H2O = ZMSO4H2O/ZDSO4H2O

              !--- 2.2) Calculation of the particle radii: ----------------------------

              !--- 2.2.1) Dry count mean radius [cm]:
 
              PM6DRY(JL,JK,JMOD)=((ZVSO4+ZINSVOL)*0.75_JPRB/RPI)**(1._JPRB/3._JPRB)*RAM2CMR(JMOD)

              !--- 2.2.2) Equilibrium wet count mean radius [cm]:
             
              PM6RP(JL,JK,JMOD) =((ZVSO4H2O+ZINSVOL)*0.75_JPRB/RPI)**(1._JPRB/3._JPRB)*RAM2CMR(JMOD)
              
              !--- 2.3) Calculation of the particle density [g cm-3]:-------------------
 
              PRHOP(JL,JK,JMOD)=(ZMSO4H2O+ZINSMAS) / (ZVSO4H2O+ZINSVOL)                 

              !--- 2.4) Store aerosol water for each mode [kg(water) m-3(air)]:

              PWW(JL,JK,JMOD)=(ZMSO4H2O-ZMSO4)*PAERNL(JL,JK,JMOD)*1.E3_JPRB

           ENDIF

        ENDDO
     ENDDO
  ENDDO
  
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_EQUIMIX',1,ZHOOK_HANDLE)
END SUBROUTINE M7_EQUIMIX
