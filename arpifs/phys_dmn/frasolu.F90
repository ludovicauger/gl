!OPTIONS XOPT(NOEVAL)
SUBROUTINE FRASOLU(KIDIA,KFDIA,KLON,PGELAM,PGEMU,&
 & P_ZLON_LU,P_ZLAT_LU,&
 & P_ZLON_CT,P_ZLAT_CT,&
 & P_ZFSO)  

! --------------------------------------------------------------
! **** *frasolu* Fraction of solar area seen from a given Earth location.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur:   1999-07, J.M. Piriou.
! Modifications:
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! --------------------------------------------------------------
! Input:
! pgelam: longitude.
! pgemu: sin(latitude).
! zlon_ct: longitude of Earth point.
! zlat_ct: latitude of Earth point.
! klon: dimensioning of pgelam, pgemu, zfso.
! Output:
! zfso: fraction of solar area seen from the given Earth location.
! --------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

! --------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZLON_LU 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZLAT_LU 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZLON_CT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZLAT_CT 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_ZFSO(KLON) 

! --------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLON

REAL(KIND=JPRB) :: ZCONDR, ZDCO, ZDIST_LU, ZDIST_SO, ZLAT_CO,&
 & ZLON_CO, ZNORME, ZPROD_SCAL, ZRAYON_LUNAIRE, &
 & ZRAYON_SOLAIRE, ZRAYON_TERRESTRE, ZTANGENTE, &
 & ZTHETACO, ZXVEC_LU_CO, ZXVEC_LU_CT, ZXVEC_UNITAIRE_LU_CO, &
 & ZXVEC_UNITAIRE_LU_CT, ZX_CO, ZX_CT, ZX_LU, &
 & ZYVEC_LU_CO, ZYVEC_LU_CT, ZYVEC_UNITAIRE_LU_CO, &
 & ZYVEC_UNITAIRE_LU_CT, ZY_CO, ZY_CT, ZY_LU, &
 & ZY_PC, ZZVEC_LU_CO, ZZVEC_LU_CT, ZZVEC_UNITAIRE_LU_CO, &
 & ZZVEC_UNITAIRE_LU_CT, ZZ_CO, ZZ_CT, ZZ_LU  

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! --------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FRASOLU',0,ZHOOK_HANDLE)
! --------------------------------------------------------------

ZCONDR=ATAN(1.0_JPRB)/45._JPRB
DO JLON=KIDIA,KFDIA
  ZLON_CO=PGELAM(JLON)
  ZLAT_CO=ASIN(PGEMU(JLON))

  ! -------------------------------------------------
  ! Calcul de l'angle au centre de la Lune LU
  ! entre le point courant CO et le centre de totalité CT,
  ! et calcul de la distance d(LU,CO).
  ! -------------------------------------------------
  ! Calcul du vecteur unitaire allant de LU à CT.
  ! -------------------------------------------------
  ! Coordonnées rectangulaires de LU.
  ZDIST_LU=3.84E8_JPRB ! distance Terre-Lune.
  ZX_LU=ZDIST_LU*COS(P_ZLAT_LU)*COS(P_ZLON_LU)
  ZY_LU=ZDIST_LU*COS(P_ZLAT_LU)*SIN(P_ZLON_LU)
  ZZ_LU=ZDIST_LU*SIN(P_ZLAT_LU)

  ! Coordonnées rectangulaires de CT.
  ZRAYON_TERRESTRE=6371229._JPRB
  ZX_CT=ZRAYON_TERRESTRE*COS(P_ZLAT_CT)*COS(P_ZLON_CT)
  ZY_CT=ZRAYON_TERRESTRE*COS(P_ZLAT_CT)*SIN(P_ZLON_CT)
  ZZ_CT=ZRAYON_TERRESTRE*SIN(P_ZLAT_CT)

  ! Vecteur allant de LU à CT.
  ZXVEC_LU_CT=ZX_CT-ZX_LU
  ZYVEC_LU_CT=ZY_CT-ZY_LU
  ZZVEC_LU_CT=ZZ_CT-ZZ_LU

  ! Vecteur unitaire allant de LU à CT.
  ZNORME=SQRT(ZXVEC_LU_CT*ZXVEC_LU_CT+ZYVEC_LU_CT*ZYVEC_LU_CT+ZZVEC_LU_CT* &
   & ZZVEC_LU_CT)  
  ZXVEC_UNITAIRE_LU_CT=ZXVEC_LU_CT/ZNORME
  ZYVEC_UNITAIRE_LU_CT=ZYVEC_LU_CT/ZNORME
  ZZVEC_UNITAIRE_LU_CT=ZZVEC_LU_CT/ZNORME

  ! -------------------------------------------------
  ! Calcul du vecteur unitaire allant de LU à CO.
  ! -------------------------------------------------
  ! Coordonnées rectangulaires de CO.
  ZX_CO=ZRAYON_TERRESTRE*COS(ZLAT_CO)*COS(ZLON_CO)
  ZY_CO=ZRAYON_TERRESTRE*COS(ZLAT_CO)*SIN(ZLON_CO)
  ZZ_CO=ZRAYON_TERRESTRE*SIN(ZLAT_CO)

  ! Vecteur allant de LU à CO.
  ZXVEC_LU_CO=ZX_CO-ZX_LU
  ZYVEC_LU_CO=ZY_CO-ZY_LU
  ZZVEC_LU_CO=ZZ_CO-ZZ_LU

  ! Vecteur unitaire allant de LU à CO.
  ZNORME=SQRT(ZXVEC_LU_CO*ZXVEC_LU_CO+ZYVEC_LU_CO*ZYVEC_LU_CO+ZZVEC_LU_CO* &
   & ZZVEC_LU_CO)  
  ZDCO=ZNORME
  ZXVEC_UNITAIRE_LU_CO=ZXVEC_LU_CO/ZNORME
  ZYVEC_UNITAIRE_LU_CO=ZYVEC_LU_CO/ZNORME
  ZZVEC_UNITAIRE_LU_CO=ZZVEC_LU_CO/ZNORME

  ! -------------------------------------------------
  ! Calcul de l'angle au centre, arccos du produit scalaire des deux vecteurs unitaires.
  ! -------------------------------------------------
  ZPROD_SCAL=&
   & ZXVEC_UNITAIRE_LU_CT*ZXVEC_UNITAIRE_LU_CO &
   & +ZYVEC_UNITAIRE_LU_CT*ZYVEC_UNITAIRE_LU_CO &
   & +ZZVEC_UNITAIRE_LU_CT*ZZVEC_UNITAIRE_LU_CO  

  ! Sécurité.
  ZPROD_SCAL=MIN(1.0_JPRB,MAX(-1.0_JPRB,ZPROD_SCAL))
  ZTHETACO=ACOS(ZPROD_SCAL)

  ! -------------------------------------------------
  ! Connaissant l'angle au centre zthetaco
  ! et la distance d(LU,CO) zdco, calcul
  ! de la fraction de Soleil vue au lieu CO.
  ! -------------------------------------------------

  ! -------------------------------------------------
  ! Coordonnées rectangulaires de CO dans le repère
  ! ayant pour centre le centre de la Lune,
  ! et pour axe x la droite Soleil -> Lune.
  ! -------------------------------------------------
  ZX_CO=ZDCO*COS(ZTHETACO)
  ZY_CO=ZDCO*SIN(ZTHETACO)

  ! -------------------------------------------------
  ! Tangente de l'angle theta'co, angle entre CO et
  ! le bord d'attaque BA de la Lune.
  ! -------------------------------------------------
  ZRAYON_LUNAIRE=1.7374E6_JPRB
  ZTANGENTE=(ZY_CO-ZRAYON_LUNAIRE)/ZX_CO

  ! -------------------------------------------------
  ! Ordonnée d'intersection de la droite (CO,BA) avec le disque solaire.
  ! -------------------------------------------------
  ZDIST_SO=1.495E11_JPRB ! distance moyenne Soleil-Terre.
  ZY_PC=-ZDIST_SO*ZTANGENTE

  ! -------------------------------------------------
  ! Fraction de Soleil vue.
  ! -------------------------------------------------
  ZRAYON_SOLAIRE=6.943E8_JPRB
  P_ZFSO(JLON)=MAX(0.0_JPRB,MIN(1.0_JPRB,(ZRAYON_SOLAIRE-ZY_PC)/(2.0_JPRB* &
   & ZRAYON_SOLAIRE)))  
ENDDO

! --------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FRASOLU',1,ZHOOK_HANDLE)
END SUBROUTINE FRASOLU
