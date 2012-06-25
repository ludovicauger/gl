!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACMIXELEN ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KMLTYPE,&
 !-----------------------------------------------------------------------
 ! - INPUT  2D .
 & PAPHI,PAPHIF,PAPRS,PAPRSF,PT,PQV,PQLI,PQICE,PQRAIN,PQSNOW,PTKE,&
 & PR,PU,PV,&
 ! - INPUT 1D .
 & PGZ0,PTS,&
 ! - INPUT/OUTPUT 2D .
 & PLMU,PLMT,&
 ! - OUTPUT
 & PLML)

!**** *ACMIXELEN * - COMPUTATION OF MIXING LENGTHS FOR TKE SCHEMES.

! -   ARGUMENTS D'ENTREE.
!     -------------------

! - NOM DES PARAMETRES DE DIMENSIONNEMENT DE LA PHYSIQUE.

! KIDIA      : INDICE DE DEPART DES BOUCLES VECTORISEES SUR L'HORIZONT..
! KFDIA      : INDICE DE FIN DES BOUCLES VECTORISEES SUR L'HORIZONTALE.
! KLON       : DIMENSION HORIZONTALE DES TABLEAUX.
! KTDIA     : INDICE DE DEPART DES BOUCLES VERTICALES (1 EN GENERAL)
!              POUR LES CALCULS DE TURBULENCE.
! KTDIA     : START OF THE VERTICAL LOOP FOR THE TURBUL COMPUTATIONS.
! KLEV       : DIMENSION VERTICALE DES TABLEAUX "FULL LEVEL".
! KMLTYPE   : TYPE OF MIXING LENGTH
!            = 1  pure BL89 
!            = 2  BL89, in convective case mixed with GC
!            = 3  stable case: const * sqrt(e)/N 
!                 unstable case: GC
!            = 4  stable case: const * sqrt(e)/N mixed with GC
!                 unstable case: GC
!            = 5  stable case: BL89 mixed with const * sqrt(e)/N
!                 unstable case: BL89


! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 2D (0:KLEV) .

! PAPHI      : GEOPOTENTIEL AUX DEMI-NIVEAUX.
! PAPRS      : PRESSION AUX DEMI-NIVEAUX.

! - 2D (1:KLEV) .

! PAPHIF     : GEOPOTENTIEL AUX NIVEAUX DES COUCHES.
! PAPRSF     : PRESSION AUX NIVEAUX DES COUCHES.
! PT         : TEMPERATURE.
! PQV        : PROGNOSTIC VATER VAPOUR.
! PQLI       : PROGNOSTIC SUSPENDED CLOUD WATER.
! PQICE      : PROGNOSTIC SUSPENDED CLOUD ICE.
! PQRAIN     : PROGNOSTIC LIQUID PRECIPITATIONS.
! PQSNOW     : PROGNOSTIC FROZEN PRECIPITATIONS.
! PTKE       : PROGNOSTIC FULL LEVEL TKE.
! PR         : CONSTANTE DES GAZ POUR L'AIR.
! PU         : COMPOSANTE EN X DU VENT.
! PV         : COMPOSANTE EN Y DU VENT.


! - 1D (PROGNOSTIQUE) .

! PGZ0       : G FOIS LA LONGUEUR DE RUGOSITE COURANTE.
! PTS        : TEMPERATURE DE SURFACE

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE/SORTIE.
!     --------------------------

! - 2D (0:KLEV) .
! PLMU        : LONGUEUR DE MELANGE POUR LE VENT.
! PLMT        : LONGUEUR DE MELANGE POUR T ET Q.

! PLML        : TKE type mixing length (on half levels)

!-----------------------------------------------------------------------

! -   ARGUMENTS IMPLICITES.
!     ---------------------

! COMMON/YOMPHY0/
! COMMON/YOMCST /

!-----------------------------------------------------------------------

!     Externals.
!     ---------

!     Method.
!     --------
!     Bougeault and Lacarrere, M.W.R. (1989), Sukorianski et al. (2005)...
!     and ALARO physics documentation.

!     Author.
!     -------
!        F. Vana (LACE/CHMI) using bl89 of Meso-NH and
!                                  acbl89 of Arpege.

!     Modifications.
!     --------------
!        Original version 20-Sep-2007
!        F. Vana 26-Mar-2008: consistency with eTKE + more options
!        F. Vana 21-Jan-2009: phased with CY35T1
!        F. Vana 17-Jun-2009: extended by X-term computation
!        F. Vana 26-Jun-2009: reworked EL2, EL3, EL4, EL5
!        F. Vana 20-Aug-2009: L-type mixing length as direct output
!                             plus special 1st timestep treatment
!        I. Bastak Duran 12-Oct-2009: updated modules for eTKE

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY   , ONLY : LCOEFK_QNSE, LCOEFKTKE
USE YOMCST   , ONLY : RG       ,RATM     ,RKAPPA  ,RETV
USE YOMPHY0  , ONLY : VKARMN   ,NUPTKE   ,TKEMULT, &
 &  C_EPSILON, ALMAV, GCISMIN, ETKE_R,ETKE_RIFC,C3TKEFREE, &
 &  ETKE_3LAM0, ETKE_Q
USE YOMQNSE  , ONLY : CHI3QNSE_S1,CHI3QNSE_S2,CHI3QNSE_S3, &
 & CHI3QNSE_S4,CHI3QNSE_S5,CHI3QNSE_S6,CHI3QNSE_U1,CHI3QNSE_U2, &
 & CHI3QNSE_U3,CHI3QNSE_U4,CHI3QNSE_U5,CHI3QNSE_U6
USE YOM_YGFL , ONLY : YTKE_NL
USE YOMCT2   , ONLY : NSTAR2
USE YOMCT3   , ONLY : NSTEP

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMLTYPE
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHIF(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRS(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRSF(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQV(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQLI(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQICE(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQRAIN(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSNOW(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTKE(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGZ0(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLMU(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLMT(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLML(KLON,0:KLEV) 

INTEGER(KIND=JPIM) :: JLEV, JLON, JJLEV

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZINTE(KLON),ZLWORK(KLON)

REAL(KIND=JPRB) :: ZPREF, ZQV, ZQC, ZTESTM, ZTEST0, ZTEST, ZKONV, &
 &                 ZPOWERED2, ZRKONV, ZSTABS !ZMASK
REAL(KIND=JPRB) :: ZDPHI, ZCIS, ZDTETA, ZRTI, ZSTA, ZGLU, ZZ
REAL(KIND=JPRB) :: ZRITKE
REAL(KIND=JPRB) :: ZPHI3_CHI3_DIS, ZPHI3_CHI3_QNSE, ZPHI3_CHI3_CS
REAL(KIND=JPRB) :: ZFTKE     ,ZFCSTKE   ,ZPHI3TKE, ZCHI3TKE, ZFTKE_CC
REAL(KIND=JPRB) :: ZQBLACK   ,ZBRF      ,ZZLM
REAL(KIND=JPRB) :: ZEPS, ZLMAX


REAL(KIND=JPRB) :: zlwork1_, zlwork2_, zpote_

REAL(KIND=JPRB) :: ZDZZ(KLON,0:KLEV)
REAL(KIND=JPRB) :: ZC3(KLON,0:KLEV)
REAL(KIND=JPRB) :: ZDELTVPT(KLON,0:KLEV)
REAL(KIND=JPRB) :: ZHLVPT(KLON,0:KLEV)
REAL(KIND=JPRB) :: ZVPT(KLON,KLEV)
REAL(KIND=JPRB) :: ZG_O_THVREF(KLON,KLEV)
REAL(KIND=JPRB) :: ZTHETA(KLON,KLEV)
REAL(KIND=JPRB) :: ZLM(KLON,KLEV)
REAL(KIND=JPRB) :: ZSTAB(KLON,KLEV) 
REAL(KIND=JPRB) :: ZLMU(KLON,0:KLEV) 
REAL(KIND=JPRB) :: ZLMT(KLON,0:KLEV) 
REAL(KIND=JPRB) :: ZRXTERM(KLON,0:KLEV) 
REAL(KIND=JPRB) :: ZMOIST(KLON) 
    
! Generalized Blackadar formula
REAL(KIND=JPRB) :: BLACK
REAL(KIND=JPRB) :: ZMXL1, ZMXL2, ZQEXP
BLACK(ZMXL1, ZMXL2, ZQEXP)=ZMXL2 &
  & /((1._JPRB + (ZMXL2/ZMXL1)**ZQEXP)**(1._JPRB/ZQEXP))


!---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ACMIXELEN',0,ZHOOK_HANDLE)

!---------------------------------------------------------------------

! 0. Initial settings

!   security constant
ZEPS    = EPSILON(1.0_JPRB)*100.0_JPRB

! 0.1 Setup of constants

! Limit of mixing length for stable stratification.
! (here mostly to cure numerical problems)
ZLMAX=3750._JPRB

!   conversion factor L -> l
ZKONV = 0.5_JPRB *NUPTKE*NUPTKE*NUPTKE/(C_EPSILON)
!   reverse value of ZKONV
ZRKONV= 0.5_JPRB *C_EPSILON/(NUPTKE*NUPTKE*NUPTKE)
!   precomputed 2^(5/4)
ZPOWERED2=2.378414230005442_JPRB

! Coefficient for the generalized Blackadar formula
ZQBLACK=2._JPRB

! 0.2 Setup of fields

DO JLEV=KTDIA,KLEV-1
  DO JLON=KIDIA,KFDIA
    ! calculation of ZDZZ
    ZDZZ(JLON,JLEV)=(PAPHIF(JLON,JLEV)-PAPHIF(JLON,JLEV+1))/RG
  ENDDO
ENDDO
ZDZZ(KIDIA:KFDIA,KLEV)=(PAPHIF(KIDIA:KFDIA,KLEV)-PAPHI(KIDIA:KFDIA,KLEV))/RG

DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    ! calculation of dry Theta
    ZPREF= PAPRSF(JLON,JLEV)
    ZTHETA(JLON,JLEV)= PT(JLON,JLEV)*(RATM/ZPREF)**(RKAPPA)
    ! calculation of Theta_v
    ZQV=PQV(JLON,JLEV)
    ZQC=PQLI(JLON,JLEV)+PQICE(JLON,JLEV)+PQRAIN(JLON,JLEV)+PQSNOW(JLON,JLEV)
    !ZMOIST(JLON)=1._JPRB
    ZMOIST(JLON)=(1._JPRB+RETV*ZQV-ZQC)
    ! Arpege version (extended by falling species)
    ZVPT(JLON,JLEV)=ZTHETA(JLON,JLEV)*ZMOIST(JLON)
    ! Reference state (should be consistent with buoyancy term of TKE eq.)
    ! Moist reference state
    ZG_O_THVREF(JLON,JLEV)   = RG/ZVPT(JLON,JLEV)
    ! Dry reference state
    !ZG_O_THVREF(JLON,JLEV)   = RG/ZTHETA(JLON,JLEV)
  ENDDO
ENDDO

DO JLEV=KTDIA,KLEV-1
  DO JLON=KIDIA,KFDIA
    ! deltas of Theta_v
    ZDELTVPT(JLON,JLEV)=ZVPT(JLON,JLEV)-ZVPT(JLON,JLEV+1)
    ! half levels of Theta_v
    ZHLVPT(JLON,JLEV)=(ZVPT(JLON,JLEV)+ZVPT(JLON,JLEV+1))*0.5_JPRB
  ENDDO
ENDDO
! For surface the moist part is taken from full level above
ZHLVPT(KIDIA:KFDIA,KLEV)=PTS(KIDIA:KFDIA)* &
  &    (RATM/PAPRS(KIDIA:KFDIA,KLEV))**(RKAPPA) * ZMOIST(KIDIA:KFDIA)
! Alternatively: ZHLVPT(KIDIA:KFDIA,KLEV)=ZVPT(KIDIA:KFDIA,KLEV)
ZDELTVPT(KIDIA:KFDIA,KLEV)=ZVPT(KIDIA:KFDIA,KLEV)-ZHLVPT(KIDIA:KFDIA,KLEV)

! and a bit of security ...
WHERE (ABS(ZDELTVPT(KIDIA:KFDIA,KTDIA:KLEV))<1.E-10_JPRB)
  ZDELTVPT(KIDIA:KFDIA,KTDIA:KLEV)=1.E-10_JPRB
ENDWHERE

! C3 computation
DO JLEV=KTDIA,KLEV-1
  DO JLON=KIDIA,KFDIA
    ZC3(JLON,JLEV)=PLMT(JLON,JLEV)/PLMU(JLON,JLEV)
  ENDDO
ENDDO

! 0.3 X-term computation

IF (LCOEFKTKE) THEN
  ZGLU=RG*ALMAV

  DO JLEV=KTDIA,KLEV-1
    DO JLON=KIDIA,KFDIA

      ZZ=VKARMN*(0.5_JPRB*(PAPHIF(JLON,JLEV)+PAPHIF(JLON,JLEV+1))&
             & -PAPHI(JLON,KLEV)+PGZ0(JLON))
      ZDPHI=ZDZZ(JLON,JLEV)*RG
      !  CISAILLEMENT DE VENT./ WIND SHEAR. / STRIH VETRU
      ZCIS=(PU(JLON,JLEV)-PU(JLON,JLEV+1))**2 &
       & + (PV(JLON,JLEV)-PV(JLON,JLEV+1))**2 &
       & +(GCISMIN*ZDZZ(JLON,JLEV)/(1.0_JPRB+ZZ/ZGLU))**2
      !  PRECALCUL DE STABILITE. / PRELIMINARY STABILITY COMPUTATION.
      ZDTETA=PR(JLON,JLEV)*PT(JLON,JLEV)-PR(JLON,JLEV+1)*&
       & PT(JLON,JLEV+1)+RKAPPA*ZDPHI
      !  CALCUL DE STABILITE. / STABILITY COMPUTATION.
      ZRTI=2.0_JPRB/(PR(JLON,JLEV)*PT(JLON,JLEV) &
       &            +PR(JLON,JLEV+1)*PT(JLON,JLEV+1))
      !  FOR RICHARDSON NUMBER
      ZSTA=ZDPHI*(ZDTETA)*ZRTI
      !  COMPUTATION OF STABILITY FUNCTIONS: ZCHI3TKE - WIND COMPONENTS,
      !                             ZPHI3TKE - TEMPERATURE AND HUMIDITY.
      ZRITKE=ZSTA/ZCIS
      ZRITKE=SIGN(MAX(ZEPS,ABS(ZRITKE)),ZRITKE)

      IF (.NOT. LCOEFK_QNSE) THEN    !RRIFCC3 system
        ZFTKE_CC=(C3TKEFREE+ETKE_3LAM0-ETKE_Q*C3TKEFREE/ETKE_R)/ETKE_Q
        ZFCSTKE=1.0_JPRB-(C3TKEFREE+ETKE_3LAM0)*ZRITKE/ETKE_Q
        ZFTKE=0.5_JPRB*(ZFCSTKE+SQRT(ZFCSTKE**2+4.0_JPRB*ZRITKE*ZFTKE_CC ) )
        ZCHI3TKE=ZFTKE/(ETKE_R*ZFTKE+(1.0_JPRB-ETKE_R))
        ZPHI3TKE=(ZFTKE-(1.0_JPRB-ETKE_Q)*ZCHI3TKE) &
         & /(ZFTKE*ETKE_Q+ETKE_3LAM0*ZRITKE)
      ELSE !QNSE fit

        IF (ZRITKE < 0) THEN
          ZCHI3TKE=(ZRITKE*(CHI3QNSE_U1*ZRITKE+CHI3QNSE_U2)+CHI3QNSE_U3)/ &
          & (ZRITKE*(CHI3QNSE_U4*ZRITKE+CHI3QNSE_U5)+CHI3QNSE_U6)

        ELSE
          ZCHI3TKE=(ZRITKE*(CHI3QNSE_S1*ZRITKE+CHI3QNSE_S2)+CHI3QNSE_S3)/ &
          & (ZRITKE*(CHI3QNSE_S4*ZRITKE+CHI3QNSE_S5)+CHI3QNSE_S6)
        ENDIF

        ZPHI3_CHI3_CS=ZCHI3TKE+C3TKEFREE*ZRITKE/ETKE_RIFC
        ZPHI3_CHI3_DIS=ZPHI3_CHI3_CS**2-4*C3TKEFREE*ZRITKE*ZCHI3TKE
        ZPHI3_CHI3_QNSE=(ZPHI3_CHI3_CS-SQRT(ZPHI3_CHI3_DIS)) &
         & /(2.0_JPRB*C3TKEFREE*ZRITKE*ZCHI3TKE)
        ZPHI3TKE=ZCHI3TKE*ZPHI3_CHI3_QNSE
      ENDIF

      ! Computing the X-term
      ! (here we use C3 with vertical profile)
      ZRXTERM(JLON,JLEV)=SQRT(SQRT(ZCHI3TKE-ZC3(JLON,JLEV)*ZRITKE*ZPHI3TKE) &
        & *ZCHI3TKE)/ZCHI3TKE

    ENDDO
  ENDDO
  ZRXTERM(KIDIA:KFDIA,KLEV)=1.0_JPRB
  ! and a bit of security ...
  ZRXTERM(KIDIA:KFDIA,KTDIA:KLEV-1)=MAX(1.E-10_JPRB, &
   &  ZRXTERM(KIDIA:KFDIA,KTDIA:KLEV-1))
ELSE
  ZRXTERM(KIDIA:KFDIA,KTDIA:KLEV)=1.0_JPRB
ENDIF

!---------------------------------------------------------------------
!  1. mixing length computation


IF ((NSTEP <= NSTAR2).AND.(YTKE_NL%NREQIN == 0)) THEN

  ! special treatment for the first timestep
  DO JLEV=KTDIA,KLEV-1
    DO JLON=KIDIA,KFDIA
      ZLMU(JLON,JLEV)=PLMU(JLON,JLEV)/ZRXTERM(JLON,JLEV)
      ZLMT(JLON,JLEV)=PLMT(JLON,JLEV)/ZRXTERM(JLON,JLEV)
    ENDDO
  ENDDO

ELSE

  ! any other obvious timestep or the TKE are initialized

  !---------------------------------------------------------------------
  ! 1.1  Computation of the BL89 mixing length (on full levels) 

  IF ((KMLTYPE == 1).or.(KMLTYPE == 2).or.(KMLTYPE == 5)) THEN

  ! 1.1.0 Main loop on model levels

  DO JLEV=KTDIA,KLEV

    ! 1.1.1   mixing length for a downwards displacement

    ZINTE(KIDIA:KFDIA)=TKEMULT*PTKE(KIDIA:KFDIA,JLEV)
    ZLWORK(KIDIA:KFDIA)=0._JPRB
    ZTESTM=1._JPRB
    DO JJLEV=JLEV,KLEV
      IF(ZTESTM > 0._JPRB) THEN
        ZTESTM=0._JPRB
        DO JLON=KIDIA,KFDIA
          ZTEST0=0.5_JPRB+SIGN(0.5_JPRB,ZINTE(JLON))
          ZTESTM=ZTESTM+ZTEST0
          zlwork1_= ZDZZ(JLON,JJLEV)
          zpote_ = -ZTEST0*ZG_O_THVREF(JLON,JLEV)*      &
           &  (ZHLVPT(JLON,JJLEV)-ZVPT(JLON,JLEV) )*zlwork1_
          ZTEST =0.5_JPRB+SIGN(0.5_JPRB,ZINTE(JLON)-zpote_)
          zlwork2_= ( ZG_O_THVREF(JLON,JLEV) *                               &
           &  (  ZVPT(JLON,JJLEV) - ZVPT(JLON,JLEV) )                        &
           &  + SQRT (ABS(                                                   &
           & (ZG_O_THVREF(JLON,JLEV)*(ZVPT(JLON,JJLEV)-ZVPT(JLON,JLEV)) )**2 &
           &  + 2._JPRB * ZINTE(JLON) * ZG_O_THVREF(JLON,JLEV)               &
           &  * ZDELTVPT(JLON,JJLEV) / zlwork1_        ))) /                 &
           & ( ZG_O_THVREF(JLON,JLEV) * ZDELTVPT(JLON,JJLEV) / zlwork1_ )
          ZLWORK(JLON)=ZLWORK(JLON)+ZTEST0*(ZTEST*zlwork1_+       &
           &     (1._JPRB-ZTEST)*zlwork2_)
          ZINTE(JLON) = ZINTE(JLON) - zpote_
        ENDDO
      ELSE
        EXIT
      ENDIF
    ENDDO

    ! 1.1.2.   intermediate storage (and security) of L_down

    !IF (KMLTYPE == 1) THEN
      ZLM(KIDIA:KFDIA,JLEV)=MIN(  ZLWORK(KIDIA:KFDIA), &
       &  (PAPHIF(KIDIA:KFDIA,JLEV)-PAPHI(KIDIA:KFDIA,KLEV))/RG  )
    !ELSE
    !  ZLM(KIDIA:KFDIA,JLEV)= ZLWORK(KIDIA:KFDIA)
    !ENDIF
  
    ! 1.1.3.  mixing length for an upwards displacement
  
    ZINTE(KIDIA:KFDIA)=TKEMULT*PTKE(KIDIA:KFDIA,JLEV)
    ZLWORK(KIDIA:KFDIA)=0._JPRB
    ZTESTM=1._JPRB
    DO JJLEV=JLEV-1,KTDIA,-1
      IF(ZTESTM > 0._JPRB) THEN
      ZTESTM=0._JPRB
        DO JLON=KIDIA,KFDIA
          ZTEST0=0.5_JPRB+SIGN(0.5_JPRB,ZINTE(JLON))
          ZTESTM=ZTESTM+ZTEST0
          zlwork1_=ZDZZ(JLON,JJLEV)
          zpote_ = ZTEST0*ZG_O_THVREF(JLON,JLEV)   *      &
           &  ( ZHLVPT(JLON,JJLEV) - ZVPT(JLON,JLEV) ) * zlwork1_
          ZTEST =0.5_JPRB+SIGN(0.5_JPRB,ZINTE(JLON)-zpote_)
          zlwork2_=        ( - ZG_O_THVREF(JLON,JLEV) *                     &
           &  (  ZVPT(JLON,JJLEV+1) - ZVPT(JLON,JLEV) )                     &
           &  + SQRT (ABS(                                                  &
           &  (ZG_O_THVREF(JLON,JLEV)*(ZVPT(JLON,JJLEV+1)                   &
           &  -ZVPT(JLON,JLEV)))**2                                         &
           &  + 2._JPRB * ZINTE(JLON) * ZG_O_THVREF(JLON,JLEV)              &
           &   * ZDELTVPT(JLON,JJLEV) / zlwork1_   ))    ) /                &
           &  ( ZG_O_THVREF(JLON,JLEV) * ZDELTVPT(JLON,JJLEV) / zlwork1_ )
          ZLWORK(JLON)=ZLWORK(JLON)+ZTEST0*(ZTEST*zlwork1_+  &
           &          (1._JPRB-ZTEST)*zlwork2_)
          ZINTE(JLON) = ZINTE(JLON) - zpote_
        ENDDO
      ELSE
        EXIT
      ENDIF
    ENDDO
  

    ! 1.1.4.   to ensure the convergence of L toward sqrt(2e)/N
    ! Not sure this is a very good idea for unstable regimes...
    !IF ((KMLTYPE == 2).or.(KMLTYPE == 5)) THEN
    !  DO JLON=KIDIA,KFDIA
    !  ZMASK=0.5_JPRB+SIGN(0.5_JPRB, ZLM(JLON,JLEV)- &
    !      & (PAPHIF(JLON,JLEV)-PAPHI(JLON,KLEV))/RG  )
    !  ZLM(JLON,JLEV)=ZMASK*ZLWORK(JLON) + (1._JPRB-ZMASK)*ZLM(JLON,JLEV)
    !  ENDDO
    !ENDIF

    ! 1.1.5. final mixing length

    ! following formula should be compatible with the  
    ! ZLM(:,:)= ( 0.5 * (ZLM(:,:)**(-4/5) + ZLWORK(:)**(-4/5)) )**(-5/4)
    ! Note that this differs from the original BL89 formulation.
    DO JLON=KIDIA,KFDIA
       zlwork1_=MAX(ZLM(JLON,JLEV),1.E-10_JPRB)
       zlwork2_=MAX(ZLWORK(JLON)  ,1.E-10_JPRB)
       zpote_  = zlwork1_ / zlwork2_
       zlwork2_=(1._JPRB + (zpote_)**(0.8_JPRB))
       ZLM(JLON,JLEV) = ZPOWERED2 * zlwork1_/ &
        &               (zlwork2_*SQRT(SQRT(zlwork2_)))
    ENDDO
  
    ! 1.1.6. end of the loop on the vertical levels
  ENDDO
  
  ENDIF ! KMLTYPE = 1,2,5

  !---------------------------------------------------------------------
  ! 1.2. Computation of the sqrt(e)/N type mixing length 
  !      (only applicable for stable stratification, for unstable
  !      one is derived from l_m)
  !
  IF ((KMLTYPE == 3).or.(KMLTYPE == 4)) THEN

    DO JLEV = KTDIA,KLEV
      DO JLON=KIDIA,KFDIA
        ZLM(JLON,JLEV)= &
          & (RG*ZG_O_THVREF(JLON,JLEV)*(ZHLVPT(JLON,JLEV-1) &
          & -ZHLVPT(JLON,JLEV))) &
          & /(PAPHIF(JLON,JLEV-1)-PAPHIF(JLON,JLEV))
        IF (ZLM(JLON,JLEV) > 0.0_JPRB ) THEN
          ZLM(JLON,JLEV)=SQRT(2._JPRB*TKEMULT*PTKE(JLON,JLEV)/ZLM(JLON,JLEV))
          ZSTAB(JLON,JLEV)=1._JPRB
        ELSE
          ZLM(JLON,JLEV)=(PLMU(JLON,JLEV-1)/ZRXTERM(JLON,JLEV-1) &
           &             +PLMU(JLON,JLEV)  /ZRXTERM(JLON,JLEV)  )*ZRKONV
          ZSTAB(JLON,JLEV)=0._JPRB
        ENDIF
        ZLM(JLON,JLEV)=MAX(ZLM(JLON,JLEV),1.E-10_JPRB)
      ENDDO
    ENDDO

    !security for N**2 > 0. being too close to zero
    ! the other mixing lengths are secured by asymptotic 
    ! behaviour of Blackadar formula
    IF (KMLTYPE == 3) ZLM(KIDIA:KFDIA,KTDIA:KLEV)= &
     &      MIN(ZLMAX,ZLM(KIDIA:KFDIA,KTDIA:KLEV))
  
  ENDIF

  IF ((KMLTYPE == 2).or.(KMLTYPE == 5)) THEN
    DO JLEV = KTDIA,KLEV
      DO JLON=KIDIA,KFDIA
        ZBRF= &
          & (RG*ZG_O_THVREF(JLON,JLEV)*(ZHLVPT(JLON,JLEV-1) &
          & -ZHLVPT(JLON,JLEV))) &
          & /(PAPHIF(JLON,JLEV-1)-PAPHIF(JLON,JLEV))
        IF (ZBRF > 0.0_JPRB ) THEN
          ZZLM=SQRT(2._JPRB*TKEMULT*PTKE(JLON,JLEV)/ZBRF)
          ! Blackadar mixing for stable regimes
          !ZLM(JLON,JLEV)=BLACK(ZLM(JLON,JLEV),ZZLM,ZQBLACK)
          ! Perhaps much better is to take min value as adviced also 
          !     in CCH02
          ZLM(JLON,JLEV)=MIN(ZLM(JLON,JLEV),ZZLM)
          ZSTAB(JLON,JLEV)=1._JPRB
        ELSE
          ZSTAB(JLON,JLEV)=0._JPRB
        ENDIF
        ZLM(JLON,JLEV)=MAX(ZLM(JLON,JLEV),1.E-10_JPRB)
      ENDDO
    ENDDO

  ENDIF


  !---------------------------------------------------------------------
  ! 1.3. Conversion of full level TKE-type mixing length to half-level
  !      mixing length of Prandtl type.

  IF (KMLTYPE == 2) THEN
    DO JLEV=KTDIA,KLEV-1
      DO JLON=KIDIA,KFDIA
        ZLMU(JLON,JLEV)=(ZLM(JLON,JLEV)+ZLM(JLON,JLEV+1))*ZKONV
        ZSTABS=(ZSTAB(JLON,JLEV)+ZSTAB(JLON,JLEV+1))*0.5_JPRB
        ! Some security
        ZZLM=SQRT(ZLMU(JLON,JLEV)*PLMU(JLON,JLEV)/ZRXTERM(JLON,JLEV))
        ! This gets very close to MIN(ZLMU,PLMU)
        !ZZLM=BLACK(ZLMU(JLON,JLEV),PLMU(JLON,JLEV)/ZRXTERM(JLON,JLEV), &
        ! & 1000._JPRB)
        ! applied only to unstable stratification
        ZLMU(JLON,JLEV)=(1._JPRB-ZSTABS)*ZZLM + &
          &                      ZSTABS *ZLMU(JLON,JLEV)
        ZLMT(JLON,JLEV)=ZC3(JLON,JLEV)*ZLMU(JLON,JLEV)
      ENDDO
    ENDDO
  ELSEIF (KMLTYPE == 4) THEN
    DO JLEV=KTDIA,KLEV-1
      DO JLON=KIDIA,KFDIA
        ZLMU(JLON,JLEV)=(ZLM(JLON,JLEV)+ZLM(JLON,JLEV+1))*ZKONV
        ZSTABS=(ZSTAB(JLON,JLEV)+ZSTAB(JLON,JLEV+1))*0.5_JPRB
        ! Generalized Blackadar formula
        ZLMU(JLON,JLEV)=BLACK(ZLMU(JLON,JLEV), &
          &  PLMU(JLON,JLEV)/ZRXTERM(JLON,JLEV),ZQBLACK)
        ! applied only to stable stratification
        ZLMU(JLON,JLEV)=ZSTABS*ZLMU(JLON,JLEV) + &
          &   (1._JPRB-ZSTABS)*PLMU(JLON,JLEV)/ZRXTERM(JLON,JLEV)
        ZLMT(JLON,JLEV)=ZC3(JLON,JLEV)*ZLMU(JLON,JLEV)
      ENDDO
    ENDDO
  ELSE  ! i.e. KMLTYPE = 1,3,5
    DO JLEV=KTDIA,KLEV-1
      DO JLON=KIDIA,KFDIA
        ZLMU(JLON,JLEV)=(ZLM(JLON,JLEV)+ZLM(JLON,JLEV+1))*ZKONV
        ZLMT(JLON,JLEV)=ZC3(JLON,JLEV)*ZLMU(JLON,JLEV)
      ENDDO
    ENDDO
  ENDIF

ENDIF 

! Conversion of l_m to L, this time half level
! Note that for compatibility reasons between the two L is rather
!  converted from l_m instead of keeping its original diagnosed value
PLML(KIDIA:KFDIA,KTDIA:KLEV-1)=2._JPRB*ZRKONV*ZLMU(KIDIA:KFDIA,KTDIA:KLEV-1)

!---------------------------------------------------------------------
! 2. To finish previous L -> l_m, l_h conversion the stability
!    X-term has to be applied. (Expressing implicit l from its
!    explicit counterpart.)
!    Note that this part is not activated for pTKE as there's
!    no point to emulate Chi_3 and Phi_L from Louis scheme.


DO JLEV=KTDIA,KLEV-1
  DO JLON=KIDIA,KFDIA

    ZLMU(JLON,JLEV)=ZLMU(JLON,JLEV)*ZRXTERM(JLON,JLEV)
    ZLMT(JLON,JLEV)=ZLMT(JLON,JLEV)*ZRXTERM(JLON,JLEV)

  ENDDO
ENDDO

!---------------------------------------------------------------------
! 3. Treatment for upper and lower bounds and final export
!    to output arrays.

!lower bound (surface values)
ZLMU(KIDIA:KFDIA,KLEV)= PGZ0(KIDIA:KFDIA)*VKARMN/RG
ZLMT(KIDIA:KFDIA,KLEV)= ZLMU(KIDIA:KFDIA,KLEV)

!uppermost level is probably not needed but anyway...
ZLMU(KIDIA:KFDIA,KTDIA-1)=ZLMU(KIDIA:KFDIA,KTDIA)
ZLMT(KIDIA:KFDIA,KTDIA-1)=ZLMT(KIDIA:KFDIA,KTDIA)

! Finaly overwrite the original mixing length by the new one.
PLMU(KIDIA:KFDIA,KTDIA-1:KLEV)=ZLMU(KIDIA:KFDIA,KTDIA-1:KLEV)
PLMT(KIDIA:KFDIA,KTDIA-1:KLEV)=ZLMT(KIDIA:KFDIA,KTDIA-1:KLEV)


! ----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ACMIXELEN',1,ZHOOK_HANDLE)

END SUBROUTINE ACMIXELEN
