SUBROUTINE M7_EQUIL &
  & (KIDIA  , KFDIA , KLON  , KLEV, &
  &  PRELHUM, PAERML, PAERNL, &
  &  PM6RP  , PM6DRY, PHPLUS, PWW , PRHOP  , PTP1  )
  !
  !**** *m7_equil* calculates the ambient radii of accumulation 
  !                and coarse mode particles in presence of sea salt
  !     
  !
  !  Authors:
  !  --------
  !  E. Vignati, JRC/EI (original source)                    01/2000
  !  P. Stier, MPI      (f90-version, changes, comments)        2001
  !
  !  Purpose:
  !  --------
  !  This routine calculates the equilibrium radius of sea salt
  !  particles, and of sea salt particles mixed with sulphate for 
  !  accumulation and coarse modes. 
  !
  !  Method:
  !  -------
  !  from the mass of sea salt and sulphate (in ug/m3),
  !   
  !
  !**Interface:
  !  ----------
  !  *m7_equil* is called from *m7*
  !
  !  Externals:
  !  ----------
  !  none
  !
  !  References:
  !  -----------
  !  Jacobson, M.Z., Tabazadeh, A., Turco, R.P., (1996). Simulating
  !     equilibrium within aerosols and nonequilibrium between gases
  !     and aerosols. 
  !  Tang, I.N., (1997). Thermodynamic and optical properties of 
  !     mixed-salt aerosols of atmospheric importance. 
  !
  !@@@  ToDo:  Rewrite with identifiers of ions and ion pairs!!!!!
  !
  !--- Local variables: to be completed

  ! 
  !  Modifications:
  !  --------------
  !  20091112: JJMorcrette, Adaptation to ECMWF IFS 
  !


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YO_AERO_M7 ,ONLY : NAERMOD, NSOL,    NSS,     NMOD,      &
  &                    WNACL,   WNA2SO4, WNAHSO4, WH2SO4,    &
  &                    DDUST,   DBC,     DOC,     DNACL,     &
  &                    DNA2SO4, DNAHSO4, DH2SO4,  DH2O,      &
  &                    RAM2CMR, R_KCAL,  CRH,     AVO

USE YOMCST    ,ONLY : RPI

  IMPLICIT NONE
  !
  !--- Parameter list:
  !
  ! phplus = molality of H+ [mol/kg(water)]
  !
  !
  !--- Local variables:
  ! 
  !  zna(:,:,i) = sodium concentration [ug m-3]
  !               i=1: accumulation mode; i=2: coarse mode
  !  zcl(:,:,i) = chlorine concentration [ug m-3]
  !               i=1: accumulation mode; i=2: coarse mode
  !
  ! !@@@ To be completed!
  !
  ! Indices for the arrays zmm and zmmr:
  !  -----------------------------------
  ! |     ions               ion pair   |
  ! |  (mole m-3)            (mole m-3) |
  ! | i   zmm(i)             zmmr(i)    |
  ! | 1   Na+                NaCl       |
  ! | 2   Cl-                NaHSO4     |
  ! | 3   SO4--              Na2SO4     |
  ! | 4   HSO4-              H2-SO4     |
  ! | 5   H+                            |
  !  -----------------------------------

  !--- Parameters:

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN) :: PRELHUM(KLON ,KLEV),        PTP1(KLON ,KLEV)       , &
  &                           PAERML(KLON ,KLEV,NAERMOD), PAERNL(KLON ,KLEV,NMOD)

REAL(KIND=JPRB),INTENT(OUT) :: PM6RP(KLON ,KLEV,NMOD),     PM6DRY(KLON ,KLEV,NSOL), &
  &                            PRHOP(KLON ,KLEV,NMOD),     PWW(KLON ,KLEV,NMOD)

REAL(KIND=JPRB),INTENT(INOUT) :: PHPLUS(KLON ,KLEV,NSS)       

  !--- Local variables:

INTEGER(KIND=JPIM) :: I,           JL,            JK,           JMOD

REAL(KIND=JPRB) :: ZAW,         ZVOLW,         ZDRYVOL,      ZDRYMASS,  &
  &                ZKW,         ZDRYVOL_MEAN,  ZAMBVOL_MEAN

REAL(KIND=JPRB) :: ZMM(5),      ZMMR(5),       ZMOL(5),      ZMO(4),    &
  &                ZMMT(4)
  !   
  !
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_EQUIL',0,ZHOOK_HANDLE)

  DO JMOD=1,NSS
     DO JK=1,KLEV
        DO JL=KIDIA,KFDIA

           IF ((PAERML(JL,JK,JMOD+12) > 1.E-15_JPRB) .AND. (PAERNL(JL,JK,JMOD+2)>1.E-10_JPRB))  THEN
              !
              !--- 1) Dry Calculations: --------------------------------------------------
              !
              !--- 1.1) Calculate initial concentrations of the compounds in mole/m+3:
              !
              !--- Na, Cl:
              !
              ZMM(1)=PAERML(JL,JK,JMOD+12)*1.E-6_JPRB / WNACL       ! n(Na)    [mole m-3]
              ZMM(2)=PAERML(JL,JK,JMOD+12)*1.E-6_JPRB / WNACL       ! n(Cl)    [mole m-3]
              !      [         g m-3           ] / [g mole-1]           = [mole m-3]
              !
              !--- SO4--:
              !
              ZMM(3)=PAERML(JL,JK,JMOD+2) *1.E+6_JPRB / AVO         ! n(H2SO4) [mole m-3]
              !      [      m-3                ] / [mole-1]             = [mole m-3]
              !
              !--- HSO4-:
              !
              ZMM(4)=0._JPRB                                        ! n(HSO4)  [mole m-3]
              !
              !--- 1.2) Calculation of the concentration of the different species:
              !         The ions are supposed to be arranged such that
              !         sodium is associated to sulphate first in
              !         Na2SO4, the remaining sodium is associated to Cl
              !         in form of NaCl.
              !
              ZMMT(1)=ZMM(1)                        ! n(Na)  
              ZMMT(3)=ZMM(3)                        ! n(SO4)    
              !
              ZMMR(3)=MIN(ZMMT(1)/2._JPRB , ZMMT(3))     ! n(Na2SO4) 
              ZMMT(1)=ZMMT(1)-2._JPRB*ZMMR(3)             ! Remaining n(Na) after association
                                                    ! with Na2SO4: n(Na)=n(Na)-2*n(Na2SO4)
              !
              ZMMR(1)=MIN(ZMM(2),ZMMT(1))           ! n(NaCl) 
              !
              ZMM(2)=ZMMR(1)                        ! n(Cl) bound in NaCl, the rest is
                                                    ! assumed to evaporate in presence of SO4
              !
              ZMMR(2)=0._JPRB                            ! n(NaHSO4)
              !
              ZMMR(4)=ZMM(3)-ZMMR(2)-ZMMR(3)        ! n(H2-SO4)(t)=n(H2SO4)(t0)-n(NaHSO4)-n(Na2SO4)
              !                                     ! as n(H2SO4)(t0)=n(SO4--)(t0)
              !
              !--- 1.3) Total aerosol dry volume [cm3/m3]:
              !
              ZDRYVOL= ZMMR(1)*WNACL/DNACL               + &
                &      ZMMR(2)*WNAHSO4/DNAHSO4           + &
                &      ZMMR(3)*WNA2SO4/DNA2SO4           + &
                &      ZMMR(4)*WH2SO4/DH2SO4             + &
                &      PAERML(JL,JK,JMOD+14)*1.E-6_JPRB/DDUST + &
                &      PAERML(JL,JK,JMOD+5) *1.E-6_JPRB/DBC   + &
                &      PAERML(JL,JK,JMOD+9) *1.E-6_JPRB/DOC
              !
              !--- 1.4) Mean aerosol dry volume [cm+3]:
              ZDRYVOL_MEAN = ZDRYVOL    / (PAERNL(JL,JK,JMOD+2)*1.E6_JPRB)
              ! [cm+3]     = [cm+3/m+3] /  [         m-3            ]
              !
              !--- 1.5) Dry radius [cm]:
              !
              PM6DRY(JL,JK,JMOD+2)=((3._JPRB/(4._JPRB*RPI))*ZDRYVOL_MEAN)**(1._JPRB/3._JPRB) * RAM2CMR(JMOD+2)
              !
              !--- 1.6) Total aerosol dry mass [gr/m3]:
              !
              ZDRYMASS= ZMMR(1)*WNACL                    + &
                &       ZMMR(2)*WNAHSO4                  + &
                &       ZMMR(3)*WNA2SO4                  + &
                &       ZMMR(4)*WH2SO4                   + &
                &       PAERML(JL,JK,JMOD+14)*1.E-6_JPRB      + & ! Dust
                &       paerml(jl,jk,jmod+5)*1.e-6_JPRB       + & ! Black Carbon
                &       paerml(jl,jk,jmod+9)*1.e-6_JPRB           ! Organic Carbon
              !
              !
              !--- 2) Wet calculations: --------------------------------------------------
              !
              !--- Set threshold for relative humidity:
              !    If RH is smaller than the Critical Relative Humidity 
              !    (currently crh=0.45) the equilibrium radius is set to the dry radius:

              IF (PRELHUM(JL,JK) < CRH) THEN
                 !
                 PHPLUS(JL,JK,JMOD)  = 0._JPRB 
                 !
                 PWW(JL,JK,JMOD+2)     = 0._JPRB
                 !
                 PM6RP(JL,JK,JMOD+2) = PM6DRY(JL,JK,JMOD+2)
                 !
                 PRHOP(JL,JK,JMOD+2) = ZDRYMASS/ZDRYVOL
                 !
              ELSE
                 !
                 !--- 2.1) Calculate thermodynamic properties under ambient conditions
                 !
                 !--- 2.1.1) Water activity:
                 !
                 ZAW=PRELHUM(JL,JK)
                 !
                 !--- 2.1.2) Molality as function of the water activity:
                 !           Currently sulfate is assumed to be fully dissociated,
                 !           i.e. zmmr(2)=0. and zmo(2) is not calculated.
                 !
                 !           Changed reference to Jacobson et al. (1996):
                 !
                 !--- NaCl:
                 
                 ZMO(1)=(-1.918004E2_JPRB+2.001540E3_JPRB*ZAW-8.557205E3_JPRB*ZAW**2           &
                   &     +1.987670E4_JPRB*ZAW**3-2.717192E4_JPRB*ZAW**4+2.187103E4_JPRB*ZAW**5 &
                   &     -9.591577E3_JPRB*ZAW**6+1.763672E3_JPRB*ZAW**7                    )**2 

                 !--- NaHSO4:

                 ZMO(2)=(+4.662777E0_JPRB-1.128472E1_JPRB*ZAW+7.049464E1_JPRB*ZAW**2           &
                   &     -2.788050E2_JPRB*ZAW**3+6.103105E2_JPRB*ZAW**4-7.409417E2_JPRB*ZAW**5 & 
                   &     +4.614577E2_JPRB*ZAW**6-1.150735E2_JPRB*ZAW**7                    )**2 

                 !--- Na2SO4:

                 ZMO(3)=(-3.295311E3_JPRB+3.188349E4_JPRB*ZAW-1.305168E5_JPRB*ZAW**2           &
                   &     +2.935608E5_JPRB*ZAW**3-3.920423E5_JPRB*ZAW**4+3.109519E5_JPRB*ZAW**5 &
                   &     -1.356439E5_JPRB*ZAW**6+2.510249E4_JPRB*ZAW**7                    )**2

                 !--- H2-SO4:
                 
                 ZMO(4)=(+5.611895_JPRB-1.387446E1_JPRB*ZAW+1.750682E1_JPRB*ZAW**2             &
                   &     +7.138146E1_JPRB*ZAW**3-3.109173E2_JPRB*ZAW**4+4.662288E2_JPRB*ZAW**5 &
                   &     -3.128612E2_JPRB*ZAW**6+7.76097E1_JPRB*ZAW**7                     )**2
                 !
                 !
                 !--- 2.2) Calculation of the water content in kg water/m3 air:
                 !         (zmmr[mole/m3(air)]/zmo[mole/kg(water)] =zww[kg(water)/m3(air)]
                 !
                 PWW(JL,JK,JMOD+2)=ZMMR(1)/ZMO(1)+ZMMR(2)/ZMO(2)+ZMMR(3)/ZMO(3)+ZMMR(4)/ZMO(4)
                 !
                 !--- 2.3) Calculate the molality of the ions
                 !
                 !--- 2.3.1) For Na+, Cl-, SO4--, HSO4- :
                 !
                 DO I=1,4
                    ZMOL(I)=ZMM(I)/PWW(JL,JK,JMOD+2)
                 ENDDO
                 !
                 !--- 2.3.2) For h+ :
                 !
                 !    [H+] = -[Na+] + [Cl-] + [OH-] + 2[SO4--] +[HSO4-]
                 !
                 !    with [OH-] = kw/[H+]
                 !
                 !--- Calculate autodissociation constant (kw) for water:
                 !    (Seinfeld &Pandis (1998): Eq. (6.5) + Table 6.5)

                 ZKW=1.0E-14_JPRB*EXP( (13.35_JPRB/R_KCAL) * (1._JPRB/298._JPRB - 1._JPRB/PTP1(JL,JK)) )

                 !--- Calculate molality of H+:

                 ZMOL(5)=( (-ZMOL(1)+ZMOL(2)+2._JPRB*ZMOL(3)+ZMOL(4)) +                          &
                   &      SQRT( (ZMOL(1)-ZMOL(2)-2._JPRB*ZMOL(3)-ZMOL(4))**2 + 4._JPRB*ZKW ) ) / 2._JPRB
                 !
                 !
                 ZMM(5)=ZMOL(5)*PWW(JL,JK,JMOD+2)
                 !
                 PHPLUS(JL,JK,JMOD)=ZMOL(5)
                 !
                 !
                 !--- 2.4) Calculation of the wet radius
                 !
                 !--- 2.4.1) Total water volume  [cm3/m3]:
                 !
                 ZVOLW=PWW(JL,JK,JMOD+2)/(DH2O*1.E-3_JPRB)  ![cm3/m3]=[kg/m3]/([g/cm3]*[1.E-3 kg/g])
                 !
                 !
                 !--- 2.4.2) Mean aerosol ambient volume:
                 ZAMBVOL_MEAN = (ZDRYVOL+ZVOLW) / (PAERNL(JL,JK,JMOD+2)*1.E6_JPRB)
                 ! [cm+3]     = [  cm+3/m+3   ] / [         m-3             ]                 
                 
                 !--- 2.4.3) Equilibrium wet count mean radius [cm]:
                 !
                 PM6RP(JL,JK,JMOD+2)=((3._JPRB/(4._JPRB*RPI))*ZAMBVOL_MEAN)**(1._JPRB/3._JPRB) * RAM2CMR(JMOD+2)
                 !
                 !--- 2.4.4) Calculation of the particle density (g cm-3):
                 !
                 PRHOP(JL,JK,JMOD+2)=(ZDRYMASS+ZVOLW*DH2O)/(ZVOLW+ZDRYVOL)
                 !

              ENDIF !(prelhum(jl,jk) < crh)

           ENDIF !((paerml(jl,jk,jmod+12) > 1.E-15) .AND. (paernl(jl,jk,jmod+2)>1.E-10)) 

        ENDDO
     ENDDO
  ENDDO
  !
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_EQUIL',1,ZHOOK_HANDLE)
END SUBROUTINE M7_EQUIL
