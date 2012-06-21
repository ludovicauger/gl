SUBROUTINE CATRMA (KTASK, KASELS, KOSELS, KNSELS, KNOUT,PCOVAR, PRESID, KNIV)
!--------------------------------------------------------------------------
!  DK CATRMA : Construction de la matrice du systeme lineaire
!  modif     : LG 03/00  p.9 for snow added
!--------------------------------------------------------------------------
!  terme generique de la matrice :   RG(I,J) + CO(I,J)/SIGG(I)/SIGG(J)

!  avec  RG   : correlations entre erreurs du guess aux points d'obs.
!        CO   : covariances  entre erreurs d'obs.
!        SIGG : ecart-types d'erreurs de guess aux points d'obs.

!  INTERFACE: CALL CATRMA (KTASK,  KASELS, KOSELS, KNSELS, KNOUT,
!  ---------               PCOVAR, PRESID, KNIV)

!  ENTREE : KTASK : numero de la tache executant CATRMA
!  ------   KASELS: tableau contenant, pour chaque type de predicteur
!                   de la table NVY, les adresses des predicteurs
!           KOSELS: adresse de l'observation contenant le predicteur
!                   situe a l'adresse KASELS
!           KNSELS: nombre effectif de predicteurs de chaque type
!           KNOUT : nombre total de predicteurs (somme des KNSELS)
!                   dimension utile de la matrice de covariances
!           KNIV  : numero du niveau vertical

!  SORTIE : PCOVAR: tableau des "covariances" calculees
!  ------   PRESID: tableau des residus observes normes par l'ecart-
!                   type d'erreur du guess

!  COMMON UTILISES: YOMCT0 YOMOBA QACOST YOMCST
!  ---------------

!  DESCRIPTION:     les covariances PCOVAR sont calculees dans l'ordre
!  -----------      Z,T,U,V,DZ,H,Q,SST,SN,T2,H2,U1,V1 des predicteurs.
!                   Cela correspond a l'ordre de NVX et NVY et au rangement
!                   des tableaux de selection.
!                   PCOVAR pourra etre utilise pour construire la matrice
!                   du systeme lineaire. On calcule les covariances entre
!                   erreurs du guess et les covariances entre erreurs
!                   d'observation dans le meme module pour eviter de
!                   doubler des calculs de distance.

!                   On prend garde de ne faire les calculs que pour
!                   le triangle inferieur de la matrice qui est symetrique.

!                   Par ailleurs, on calcule les residus normes pendant qu'on
!                   a sous la main les bons ecart-types d'erreur du guess
!---------------------------------------------------------------------------

#include "tsmbkind.h"

USE QAPABL   , ONLY : JPKZMA   ,JPNPM2
USE QAPAVU   , ONLY : JPNVY    ,JPPYZ    ,JPPYT    ,JPPYU    ,&
            &JPPYV    ,JPPYDZ   ,JPPYHU   ,JPPYST  ,JPPYU1   ,&
            &JPPYV1   ,JPPYT2   ,JPPYH2   ,JPPYSN
USE YOMCMHDR , ONLY : NCMBFL   ,NCMBRIL  ,NCMOTP   ,NCMOCH   ,&
            &NCMLAT   ,NCMLON
USE YOMCMBDY , ONLY : NCMPRL   ,NCMOMF   ,NCMOER   ,NCMRER   ,&
            &NCMFGE   ,NCMRBPIO ,NCMRBOE
USE YOMCOCTP , ONLY : NSATOB   ,NTEMP    ,NPILOT   ,NSATEM
USE YOMCT0   , ONLY : NTASKS
USE QACOST   , ONLY : QPOHZ    ,QPOHUD   ,QPOSST   ,QRMU     ,&
            &QRNU    ,QPOHHU   ,QPOVZ    ,QPOVH    ,QPOHT2   ,&
            &QPOHH2  ,QPOVORBL ,QPODIVBL ,QNUBL    ,QKPBL    ,&
            &QPOHSN
USE YOMOBA   , ONLY : ROBSAR
USE YOMCST   , ONLY : RA

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KNIV
INTEGER_M :: KNOUT
INTEGER_M :: KTASK

INTEGER_M :: KASELS(JPNVY,JPKZMA),KOSELS(JPNVY,JPKZMA),KNSELS(JPNVY)
REAL_B ::    PCOVAR(JPNPM2,JPNPM2),PRESID(JPNPM2)
INTEGER_M :: IREPER(JPNPM2)
REAL_B ::    ZFG(JPNPM2), ZDIST2(JPNPM2,JPNPM2)
LOGICAL LLSATO, LLTEMP, LLPILO, LLSATM

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAD, IADO, IADOX, IADX, IADXP, IADY, IADYP,&
             &IIV, ILFW, ILFWX, ILRIW, ILRIWX, INIV, INSAT, &
             &INSATX, IOCH, IOCH1, IOCH2, IOCHX, IOCHX1, &
             &IOCHX2, IPRX, IPRY, ISAT1, ISAT2, ISATX1, &
             &ISATX2, IX, IX1, IX2, IY, J1SEL, J1VAR, J2SEL, &
             &J2VAR, JJPRY, JJRE, JSEL, JSEX, JSEY, JX, &
             &JY

!     LOCAL REAL SCALARS
REAL_B :: ZCOSPX, ZCOSPY, ZH2DIV, ZH2HU, ZH2SST, ZH2Z,&
          &ZKDZO7, ZKH, ZKHO5, ZKUO5, ZKUO6, ZKZ, ZKZO5, &
          &ZLAT, ZLATX, ZLON, ZLONX, ZMU, ZNU2, ZOB, &
          &ZPDZO7, ZPRESB, ZPRESS, ZPRUSS, ZRE, ZSIGB, &
          &ZSIGS, ZSINPX, ZSINPY, ZSINUS
REAL_B :: ZH2T2, ZH2H2, ZH2VORBL, ZH2DIVBL, ZNU2BL, ZKPBL,&
          &ZH2SN 

#include "fcobs.h"
#include "qastat.h"
#include "qastob.h"
#include "qadits.h"
#include "qabitu.h"

!---------------------------------------------------------------------------
!  - 1 - Preambule: mise a zero des tableaux et initialisation des
!        constantes pour les correlations entre erreurs de l'ebauche.
!        precalcul de la matrice des interdistances entre predicteurs.
!        ------------------------------------------------------------


DO JX = 1 , KNOUT
  DO JY = 1 , KNOUT
    PCOVAR(JY,JX) = _ZERO_
    ZDIST2(JY,JX) = _ZERO_
  ENDDO
ENDDO
DO JX = 1 , KNOUT
  IREPER(JX) = 0
  PRESID(JX) = _ZERO_
ENDDO

!  initialisation des constantes pour les fonctions d'autocorrelation

IF (KTASK < 1.OR. KTASK > NTASKS)  CALL ABOR1('CATRMA')
INIV = IABS(KNIV)
IIV  = ( INIV + KNIV ) * _HALF_
ZH2Z   = QPOHZ(IIV,KTASK)**2
ZH2DIV = QPOHUD(IIV,KTASK)**2
ZH2SST = QPOSST(KTASK)**2
ZH2HU  = QPOHHU(IIV,KTASK)**2
ZKZ    = QPOVZ(INIV,KTASK)
ZKH    = QPOVH(INIV,KTASK)
ZNU2   = QRNU(IIV,KTASK)**2
ZMU    = QRMU(IIV,KTASK)

ZH2T2  = QPOHT2(KTASK) ** 2
ZH2H2  = QPOHH2(KTASK) ** 2
ZH2SN  = QPOHSN(KTASK) ** 2
ZH2VORBL = QPOVORBL(KTASK) ** 2
ZH2DIVBL = QPODIVBL(KTASK) ** 2
ZNU2BL   = QNUBL(KTASK) ** 2
ZKPBL    = QKPBL(KTASK)

ZKZO5 = ZKZ * _TWO_
ZKHO5 = ZKH * _TWO_
ZKUO5 = ZKZ * _TWO_
ZKUO6 = ZKZ * _TWO_
ZKDZO7= ZKZ * _TWO_

ZPDZO7= ZH2Z * 0.64_JPRB

!  initialisation du tableau IREPER:
!   IREPER(IX2)=0   si IX2 est le numero d'un predicteur qui appartient a une
!                                        obs rencontree pour la premiere fois
!   IREPER(IX2)=IX1 si IX2 appartient a la meme obs que IX1
! en sortie IX1 est le nombre d'obs. differentes dont provient les predicteurs

IX1 = 0
DO J1VAR = 1 , JPNVY
  DO J1SEL = 1 , KNSELS(J1VAR)
    IX1 = IX1 + 1
    IF (IREPER(IX1) == 0) THEN
      IX2 = IX1
      DO J2SEL = J1SEL+1 , KNSELS(J1VAR)
        IX2 = IX2 + 1
        IF (KOSELS(J1VAR,J2SEL) == KOSELS(J1VAR,J1SEL))IREPER(IX2)=IX1
      ENDDO
      DO J2VAR = J1VAR+1 , JPNVY
        DO J2SEL = 1 , KNSELS(J2VAR)
          IX2 = IX2 + 1
          IF (KOSELS(J2VAR,J2SEL) == KOSELS(J1VAR,J1SEL))IREPER(IX2)=IX1
        ENDDO
      ENDDO
    ENDIF
  ENDDO
ENDDO

! precalcul de la matrice des interdistances (en evitant de multiplier
! les calculs grace au tableau IREPER).

! etape 1: calcul de la partie superieure de la matrice
!          (on ne calcule que si c'est la 1ere fois (IREPER=0))
IX = 0
DO J1VAR = 1 , JPNVY
  DO JSEX = 1 , KNSELS(J1VAR)
    IX = IX + 1
    IY = IX
    IADOX = KOSELS(J1VAR,JSEX)
    ZLATX = ROBSAR(IADOX+NCMLAT)
    ZLONX = ROBSAR(IADOX+NCMLON)
    DO JSEY = JSEX+1 , KNSELS(J1VAR)
      IY = IY + 1
      IF (IREPER(IY) == 0) THEN
        IADO = KOSELS(J1VAR,JSEY)
        ZLAT = ROBSAR(IADO+NCMLAT)
        ZLON = ROBSAR(IADO+NCMLON)
        ZDIST2(IY,IX) = CADIT2(ZLATX,ZLONX,ZLAT,ZLON)
      ENDIF
    ENDDO
    DO JJPRY = J1VAR+1 , JPNVY
      DO JSEY = 1 , KNSELS(JJPRY)
        IY = IY + 1
        IF (IREPER(IY) == 0) THEN
          IADO = KOSELS(JJPRY,JSEY)
          ZLAT = ROBSAR(IADO+NCMLAT)
          ZLON = ROBSAR(IADO+NCMLON)
          ZDIST2(IY,IX) = CADIT2(ZLATX,ZLONX,ZLAT,ZLON)
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDDO

! etape 2: mise a jour pour IREPER different de 0 et
!          symetrisation de la matrice
IX = 0
DO J1VAR = 1 , JPNVY
  DO JSEX = 1 , KNSELS(J1VAR)
    IX = IX + 1
    IY = IX
!ocl novrec
!DIR$ IVDEP
    DO JSEY = JSEX+1 , KNSELS(J1VAR)
      IY = IY + 1
      IF (IREPER(IY) == 0) THEN
        ZDIST2(IX,IY) = ZDIST2(IY,IX)
      ELSE
        ZDIST2(IY,IX) = ZDIST2(IREPER(IY),IX)
        ZDIST2(IX,IY) = ZDIST2(IY,IX)
      ENDIF
    ENDDO
    DO JJPRY = J1VAR+1 , JPNVY
!ocl novrec
!DIR$ IVDEP
      DO JSEY = 1 , KNSELS(JJPRY)
        IY = IY + 1
        IF (IREPER(IY) == 0) THEN
          ZDIST2(IX,IY) = ZDIST2(IY,IX)
        ELSE
          ZDIST2(IY,IX) = ZDIST2(IREPER(IY),IX)
          ZDIST2(IX,IY) = ZDIST2(IY,IX)
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDDO

!---------------------------------------------------------------------------
!  - 2 - Calcul des covariances entre les predicteurs Z
!        et les autres predicteurs.
!        ----------------------------------------------

!  IX et IY serviront a reperer les elements de pcovar au cours des calculs

IX = 0

IPRX = JPPYZ
DO JSEX = 1 , KNSELS(IPRX)
  IX      = IX + 1
  IY      = IX
  IADOX   = KOSELS(IPRX,JSEX)
  ILFWX   = INTREA(ROBSAR(IADOX+NCMBFL))
  ILRIWX  = INTREA(ROBSAR(IADOX+NCMBRIL))
  ZLATX   = ROBSAR(IADOX+NCMLAT)
  ZLONX   = ROBSAR(IADOX+NCMLON)
  LLTEMP  = INTREA(ROBSAR(IADOX+NCMOTP)) == NTEMP
  IADX    = KASELS(IPRX,JSEX)
  IADXP   = KASELS(IPRX,JSEX) + ILFWX + ILRIWX
  ZPRESS  = ROBSAR(IADXP+NCMRBPIO)
  ZFG(IX) = ROBSAR(IADX+NCMFGE)

  IPRY = JPPYZ
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY    = IY + 1
    IADO  = KOSELS(IPRY,JSEY)
    ILFW  = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW = INTREA(ROBSAR(IADO+NCMBRIL))
    IADY  = KASELS(IPRY,JSEY)
    IADYP = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHZZ(ZDIST2(IX,IY),ZH2Z)&
     &* FRVZZ(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
    IF (LLTEMP .AND. IADO == IADOX) THEN
      PCOVAR(IY,IX) = PCOVAR(IY,IX)+FCZZO5(ROBSAR(IADX+NCMOER),&
      &ROBSAR(IADY+NCMOER),ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZO5)&
      &/ (ZFG(IX)*ROBSAR(IADY+NCMFGE))
    ENDIF
  ENDDO

  IPRY = JPPYT
  DO JSEY = 1 , KNSELS(IPRY)
    IY    = IY + 1
    IADO  = KOSELS(IPRY,JSEY)
    ILFW  = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW = INTREA(ROBSAR(IADO+NCMBRIL))
    IADY  = KASELS(IPRY,JSEY)
    IADYP = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHZT(ZDIST2(IX,IY),ZH2Z)&
     &* FRVZT(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
    IF (LLTEMP .AND. IADO == IADOX) THEN
      PCOVAR(IY,IX) = PCOVAR(IY,IX)+FCZTO5(ROBSAR(IADX+NCMOER),&
      &ROBSAR(IADY+NCMOER),ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZO5)&
      &/ (ZFG(IX) * ROBSAR(IADY+NCMFGE))
    ENDIF
  ENDDO

  IPRY = JPPYU
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZSINPY = _ZERO_
    ELSE
      ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
    ENDIF
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHZU(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZSINPY)&
                 &* FRVZU(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
  ENDDO

  IPRY = JPPYV
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZCOSPY = _ONE_
    ELSE
      ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHZV(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZCOSPY)&
                 &* FRVZV(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
  ENDDO

  IPRY = JPPYDZ
  DO JSEY = 1 , KNSELS(IPRY)
    IY    = IY + 1
    IADO  = KOSELS(IPRY,JSEY)
    ILFW  = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW = INTREA(ROBSAR(IADO+NCMBRIL))
    IADY  = KASELS(IPRY,JSEY)
    IADYP = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHZZ(ZDIST2(IX,IY),ZH2Z)&
                 &* FRVZDZ(ZPRESS,ROBSAR(IADYP+NCMRBPIO),&
                                    &ROBSAR(IADY+NCMPRL),&
                 &ROBSAR(IADY+NCMFGE),ROBSAR(IADYP+NCMRBOE),ZKZ)
  ENDDO

  IY = IY + KNSELS(JPPYHU) + KNSELS(JPPYST) + KNSELS(JPPYSN)
  IPRY = JPPYT2
  DO JSEY = 1 , KNSELS(IPRY)
    IY    = IY + 1
    PCOVAR(IY,IX) = FRHZT(ZDIST2(IX,IY),ZH2T2)&
                 &* FRVZT(ZPRESS,ROBSAR(IADX+NCMPRL),ZKPBL)
  ENDDO 

  IY = IY + KNSELS(JPPYH2)
  IPRY = JPPYU1
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10) THEN
       ZSINPY = 0.
    ELSE
       ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHZU(ZDIST2(IX,IY),ZH2Z,ZNU2BL,ZMU,ZSINPY)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKPBL)
  ENDDO
  IPRY = JPPYV1
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10) THEN
       ZCOSPY = 1.
    ELSE
       ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHZV(ZDIST2(IX,IY),ZH2Z,ZNU2BL,ZMU,ZCOSPY)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKZ)
  ENDDO
ENDDO

!---------------------------------------------------------------------------
!  - 3 - Calcul des covariances entre les predicteurs T
!        et les autres predicteurs differents de Z.
!        ----------------------------------------------

IPRX = JPPYT
DO JSEX = 1 , KNSELS(IPRX)
  IX      = IX + 1
  IY      = IX
  IADOX   = KOSELS(IPRX,JSEX)
  ILFWX   = INTREA(ROBSAR(IADOX+NCMBFL))
  ILRIWX  = INTREA(ROBSAR(IADOX+NCMBRIL))
  ZLATX   = ROBSAR(IADOX+NCMLAT)
  ZLONX   = ROBSAR(IADOX+NCMLON)
  LLTEMP  = INTREA(ROBSAR(IADOX+NCMOTP)) == NTEMP
  IADX    = KASELS(IPRX,JSEX)
  IADXP   = IADX + ILFWX + ILRIWX
  ZPRESS  = ROBSAR(IADXP+NCMRBPIO)
  ZFG(IX) = ROBSAR(IADX+NCMFGE)

  IPRY = JPPYT
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY    = IY + 1
    IADO  = KOSELS(IPRY,JSEY)
    ILFW  = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW = INTREA(ROBSAR(IADO+NCMBRIL))
    IADY  = KASELS(IPRY,JSEY)
    IADYP = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHTT(ZDIST2(IX,IY),ZH2Z)&
     &* FRVTT(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
    IF (LLTEMP .AND. IADO == IADOX)&
     &PCOVAR(IY,IX) = PCOVAR(IY,IX) + FCTTO5(ROBSAR(IADX+NCMOER),&
        &ROBSAR(IADY+NCMOER),ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZO5)&
     &/ (ZFG(IX)*ROBSAR(IADY+NCMFGE))
  ENDDO

  IPRY = JPPYU
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZSINPY = _ZERO_
    ELSE
      ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
    ENDIF
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHTU(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZSINPY)&
                 &* FRVTU(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
  ENDDO

  IPRY = JPPYV
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZCOSPY = _ONE_
    ELSE
      ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHTV(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZCOSPY)&
                 &* FRVTV(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
  ENDDO

  IPRY = JPPYDZ
  DO JSEY = 1 , KNSELS(IPRY)
    IY    = IY + 1
    IADO  = KOSELS(IPRY,JSEY)
    ILFW  = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW = INTREA(ROBSAR(IADO+NCMBRIL))
    IADY  = KASELS(IPRY,JSEY)
    IADYP = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHTZ(ZDIST2(IX,IY),ZH2Z)&
                 &* FRVTDZ(ZPRESS,ROBSAR(IADYP+NCMRBPIO),&
                                     &ROBSAR(IADY+NCMPRL),&
                 &ROBSAR(IADY+NCMFGE),ROBSAR(IADYP+NCMRBOE),ZKZ)
  ENDDO

  IY = IY + KNSELS(JPPYHU) + KNSELS(JPPYST) + KNSELS(JPPYSN)
  IPRY = JPPYT2
  DO JSEY = 1 , KNSELS(IPRY)
    IY    = IY + 1
    PCOVAR(IY,IX) = FRHT2T2(ZDIST2(IX,IY),ZH2T2)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKPBL)
  ENDDO

  IY = IY + KNSELS(JPPYH2)
  IPRY = JPPYU1
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZSINPY = _ZERO_
    ELSE
      ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
    ENDIF
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHTU(ZDIST2(IX,IY),ZH2VORBL,ZNU2BL,ZMU,ZSINPY)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKZ)
  ENDDO

  IPRY = JPPYV1
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZCOSPY = _ONE_
    ELSE
      ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHTV(ZDIST2(IX,IY),ZH2VORBL,ZNU2BL,ZMU,ZCOSPY)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKZ)
  ENDDO
ENDDO

!---------------------------------------------------------------------------
!  - 4 - Calcul des covariances entre les predicteurs U
!        et les predicteurs autres que Z et T.
!        ----------------------------------------------

IPRX = JPPYU
DO JSEX = 1 , KNSELS(IPRX)
  IX      = IX + 1
  IY      = IX
  IADOX   = KOSELS(IPRX,JSEX)
  ILFWX   = INTREA(ROBSAR(IADOX+NCMBFL))
  ILRIWX  = INTREA(ROBSAR(IADOX+NCMBRIL))
  ZLATX   = ROBSAR(IADOX+NCMLAT)
  ZLONX   = ROBSAR(IADOX+NCMLON)
  LLTEMP  = INTREA(ROBSAR(IADOX+NCMOTP)) == NTEMP
  LLPILO  = INTREA(ROBSAR(IADOX+NCMOTP)) == NPILOT
  LLSATO  = INTREA(ROBSAR(IADOX+NCMOTP)) == NSATOB
  IADX    = KASELS(IPRX,JSEX)
  IADXP   = IADX + ILFWX + ILRIWX
  ZPRESS  = ROBSAR(IADXP+NCMRBPIO)
  ZFG(IX) = ROBSAR(IADX+NCMFGE)

  IPRY = JPPYU
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZSINPX = _ZERO_
      ZCOSPX = _ONE_
      ZSINPY = _ZERO_
      ZCOSPY = _ONE_
    ELSE
      ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
      ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
      ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
      ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    IOCHX  = INTREA(ROBSAR(IADOX+NCMOCH))
    IOCH   = INTREA(ROBSAR(IADO+NCMOCH))
    INSATX = KBITLU(IOCHX,10,10)
    INSAT  = KBITLU(IOCH,10,10)
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHUU(ZDIST2(IX,IY),ZH2Z,ZH2DIV,ZNU2,&
                            &ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)&
                 &* FRVUU(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
    IF ( INSATX == INSAT .AND. LLSATO ) THEN
      PCOVAR(IY,IX) = PCOVAR(IY,IX)+FCUUO3(ROBSAR(IADX+NCMOER),&
      &ROBSAR(IADY+NCMOER),ZDIST2(IY,IX),ZPRESS,ROBSAR(IADYP+NCMRBPIO))&
      &/ (ZFG(IX)*ROBSAR(IADY+NCMFGE))
    ELSEIF ( LLTEMP .AND. IADO == IADOX ) THEN
      PCOVAR(IY,IX) = PCOVAR(IY,IX)+FCUUO5(ROBSAR(IADX+NCMOER),&
      &ROBSAR(IADY+NCMOER),ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKUO5)&
      &/ (ZFG(IX)*ROBSAR(IADY+NCMFGE))
    ELSEIF ( LLPILO .AND. IADO == IADOX ) THEN
      PCOVAR(IY,IX) = PCOVAR(IY,IX)+FCUUO6(ROBSAR(IADX+NCMOER),&
      &ROBSAR(IADY+NCMOER),ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKUO6)&
      &/ (ZFG(IX)*ROBSAR(IADY+NCMFGE))
    ENDIF
  ENDDO

  IPRY = JPPYV
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZSINPX = _ZERO_
      ZCOSPX = _ONE_
      ZSINPY = _ZERO_
      ZCOSPY = _ONE_
    ELSE
      ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
      ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
      ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
      ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHUV(ZDIST2(IX,IY),ZH2Z,ZH2DIV,ZNU2,&
                            &ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)&
                 &* FRVUV(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
  ENDDO

  IPRY = JPPYDZ
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZSINPX = _ZERO_
    ELSE
      ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
    ENDIF
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHUZ(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZSINPX)&
                 &* FRVUDZ(ZPRESS,ROBSAR(IADYP+NCMRBPIO),&
     &ROBSAR(IADY+NCMPRL),ROBSAR(IADY+NCMFGE),ROBSAR(IADYP+NCMRBOE),ZKZ)
  ENDDO

  IY = IY + KNSELS(JPPYHU) + KNSELS(JPPYST)
  IPRY = JPPYT2
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZSINPX = _ZERO_
    ELSE
      ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHUT(ZDIST2(IX,IY),ZH2T2,ZNU2BL,ZMU,ZSINPX)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKPBL)
  ENDDO

  IY = IY + KNSELS(JPPYH2)
  IPRY = JPPYU1
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10) THEN
       ZSINPX = 0.
       ZCOSPX = 1.
       ZSINPY = 0.
       ZCOSPY = 1.
    ELSE
       ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
       ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHU1U1(ZDIST2(IX,IY),ZH2VORBL,ZH2DIVBL,ZNU2BL,&
                                      &ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKPBL)
  ENDDO

  IPRY = JPPYV1
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10) THEN
       ZSINPX = 0.
       ZCOSPX = 1.
       ZSINPY = 0.
       ZCOSPY = 1.
    ELSE
       ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
       ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHU1V1(ZDIST2(IX,IY),ZH2VORBL,ZH2DIVBL,ZNU2BL,&
                                      &ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKPBL)
  ENDDO
ENDDO

!---------------------------------------------------------------------------
!  - 5 - Calcul des covariances entre les predicteurs V
!        et les predicteurs autres que Z, T et U.
!        ----------------------------------------------

IPRX = JPPYV
DO JSEX = 1 , KNSELS(IPRX)
  IX      = IX + 1
  IY      = IX
  IADOX   = KOSELS(IPRX,JSEX)
  ILFWX   = INTREA(ROBSAR(IADOX+NCMBFL))
  ILRIWX  = INTREA(ROBSAR(IADOX+NCMBRIL))
  ZLATX   = ROBSAR(IADOX+NCMLAT)
  ZLONX   = ROBSAR(IADOX+NCMLON)
  LLTEMP  = INTREA(ROBSAR(IADOX+NCMOTP)) == NTEMP
  LLPILO  = INTREA(ROBSAR(IADOX+NCMOTP)) == NPILOT
  LLSATO  = INTREA(ROBSAR(IADOX+NCMOTP)) == NSATOB
  IADX    = KASELS(IPRX,JSEX)
  IADXP   = IADX + ILFWX + ILRIWX
  ZPRESS  = ROBSAR(IADXP+NCMRBPIO)
  ZFG(IX) = ROBSAR(IADX+NCMFGE)

  IPRY = JPPYV
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZSINPX = _ZERO_
      ZSINPY = _ZERO_
      ZCOSPX = _ONE_
      ZCOSPY = _ONE_
    ELSE
      ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
      ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
      ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
      ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    IOCHX1 = INTREA(ROBSAR(IADOX+NCMOCH))
    IOCH1  = INTREA(ROBSAR(IADO+NCMOCH))
    ISATX1 = KBITLU(IOCHX1,10,10)
    ISAT1  = KBITLU(IOCH1,10,10)
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHVV(ZDIST2(IX,IY),ZH2Z,ZH2DIV,ZNU2,&
     &ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)&
     &* FRVVV(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
    IF ( ISATX1 == ISAT1.AND. LLSATO ) THEN
      PCOVAR(IY,IX) = PCOVAR(IY,IX) +&
                    &FCUUO3(ROBSAR(IADX+NCMOER),ROBSAR(IADY+NCMOER),&
                       &ZDIST2(IY,IX),ZPRESS,ROBSAR(IADYP+NCMRBPIO))&
                    &/ (ZFG(IX)*ROBSAR(IADY+NCMFGE))
    ELSEIF ( LLTEMP .AND. IADO == IADOX ) THEN
      PCOVAR(IY,IX) = PCOVAR(IY,IX) +&
                    &FCUUO5(ROBSAR(IADX+NCMOER),ROBSAR(IADY+NCMOER),&
                               &ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKUO5)&
                    &/ (ZFG(IX)*ROBSAR(IADY+NCMFGE))
    ELSEIF ( LLPILO .AND. IADO == IADOX ) THEN
      PCOVAR(IY,IX) = PCOVAR(IY,IX) +&
                    &FCUUO6(ROBSAR(IADX+NCMOER),ROBSAR(IADY+NCMOER),&
                               &ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKUO6)&
                    &/ (ZFG(IX)*ROBSAR(IADY+NCMFGE))
    ENDIF
  ENDDO

  IPRY = JPPYDZ
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZCOSPX = _ONE_
    ELSE
      ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    PCOVAR(IY,IX) = FRHVZ(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZCOSPX)&
                 &* FRVVDZ(ZPRESS,ROBSAR(IADYP+NCMRBPIO),&
                         &ROBSAR(IADY+NCMPRL),&
                         &ROBSAR(IADY+NCMFGE),ROBSAR(IADYP+NCMRBOE),ZKZ)
  ENDDO

  IY = IY + KNSELS(JPPYHU) + KNSELS(JPPYST)
  IPRY = JPPYT2
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10_JPRB) THEN
      ZCOSPX = _ONE_
    ELSE
      ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHVT(ZDIST2(IX,IY),ZH2T2,ZNU2BL,ZMU,ZCOSPX)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKPBL)
  ENDDO

  IY = IY + KNSELS(JPPYH2)
  IPRY = JPPYU1
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10) THEN
       ZSINPX = 0.
       ZCOSPX = 1.
       ZSINPY = 0.
       ZCOSPY = 1.
    ELSE
       ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
       ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHU1U1(ZDIST2(IX,IY),ZH2VORBL,ZH2DIVBL,ZNU2BL,&
                                      &ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKPBL)
  ENDDO

  IPRY = JPPYV1
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10) THEN
       ZSINPX = 0.
       ZCOSPX = 1.
       ZSINPY = 0.
       ZCOSPY = 1.
    ELSE
       ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
       ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHU1V1(ZDIST2(IX,IY),ZH2VORBL,ZH2DIVBL,ZNU2BL,&
                                      &ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKPBL)
  ENDDO
ENDDO

!---------------------------------------------------------------------------
!  - 6 - Calcul des covariances entre les predicteurs DZ
!        et les predicteurs autres que Z, T, U et V.
!        -----------------------------------------------


IPRX = JPPYDZ
DO JSEX = 1 , KNSELS(IPRX)
  IX      = IX + 1
  IY      = IX
  IADOX   = KOSELS(IPRX,JSEX)
  ILFWX   = INTREA(ROBSAR(IADOX+NCMBFL))
  ILRIWX  = INTREA(ROBSAR(IADOX+NCMBRIL))
  LLSATM  = INTREA(ROBSAR(IADOX+NCMOTP)) == NSATEM
  IADX    = KASELS(IPRX,JSEX)
  IADXP   = IADX + ILFWX + ILRIWX
  ZPRESS  = ROBSAR(IADXP+NCMRBPIO)
  ZPRESB  = ROBSAR(IADX+NCMPRL)
  ZSIGS   = ROBSAR(IADX+NCMFGE)
  ZSIGB   = ROBSAR(IADXP+NCMRBOE)
  ZFG(IX) = FSIGDZ(ZSIGS,ZSIGB,ZPRESS,ZPRESB,ZKZ)

  IPRY = JPPYDZ
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    IOCHX2 = INTREA(ROBSAR(IADOX+NCMOCH))
    IOCH2  = INTREA(ROBSAR(IADO+NCMOCH))
    ISATX2 = KBITLU(IOCHX2,10,10)
    ISAT2  = KBITLU(IOCH2,10,10)
    PCOVAR(IY,IX) = FRHZZ(ZDIST2(IX,IY),ZH2Z)&
                 &* FRVDZDZ(ZPRESS,ZPRESB,ROBSAR(IADYP+NCMRBPIO),&
                           &ROBSAR(IADY+NCMPRL),ZSIGS,ZSIGB,&
                           &ROBSAR(IADY+NCMFGE),&
                           &ROBSAR(IADYP+NCMRBOE),ZKZ)
    IF ( ISATX2 == ISAT2.AND. LLSATM ) THEN
      PCOVAR(IY,IX) = PCOVAR(IY,IX) +&
                    &FCZZO7(ROBSAR(IADX+NCMOER),ROBSAR(IADY+NCMOER),&
                &ZDIST2(IY,IX),ZPRESS,ZPRESB,ROBSAR(IADYP+NCMRBPIO),&
                                 &ROBSAR(IADY+NCMPRL),ZPDZO7,ZKDZO7)&
       &/ ZFG(IX) / FSIGDZ(ROBSAR(IADY+NCMFGE),ROBSAR(IADYP+NCMRBOE),&
                      &ROBSAR(IADYP+NCMRBPIO),ROBSAR(IADY+NCMPRL),ZKZ)
    ENDIF
  ENDDO

ENDDO

!---------------------------------------------------------------------------
!  - 7 - Calcul des covariances entre les predicteurs H
!        et les predicteurs autres que Z, T, U, V et DZ.
!        ----------------------------------------------
! (il n'existe, au 08/92, que des humidites de niveau ou traitees comme telles).


IPRX = JPPYHU
DO JSEX = 1 , KNSELS(IPRX)
  IX      = IX + 1
  IY      = IX
  IADOX   = KOSELS(IPRX,JSEX)
  ILFWX   = INTREA(ROBSAR(IADOX+NCMBFL))
  ILRIWX  = INTREA(ROBSAR(IADOX+NCMBRIL))
  LLTEMP  = INTREA(ROBSAR(IADOX+NCMOTP)) == NTEMP
  IADX    = KASELS(IPRX,JSEX)
  IADXP   = IADX + ILFWX + ILRIWX
  ZPRESS  = ROBSAR(IADXP+NCMRBPIO)
  ZFG(IX) = ROBSAR(IADX+NCMFGE)

  IPRY = JPPYHU
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
    ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
    IADY   = KASELS(IPRY,JSEY)
    IADYP  = IADY + ILFW + ILRIW
    ZPRUSS = ROBSAR(IADYP+NCMRBPIO)
    PCOVAR(IY,IX) = FRHHH(ZDIST2(IX,IY),ZH2HU)*FRVHH(ZPRESS,ZPRUSS,ZKH)
    IF ( LLTEMP .AND. IADO == IADOX ) PCOVAR(IY,IX) = PCOVAR(IY,IX) + &
                      &FCHHO5(ROBSAR(IADX+NCMOER),ROBSAR(IADY+NCMOER),&
                                 &ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKHO5)&
                      &/ ( ZFG(IX)*ROBSAR(IADY+NCMFGE) )
  ENDDO

  IY = IY + KNSELS(JPPYST) + KNSELS(JPPYSN) + KNSELS(JPPYT2)
  IPRY = JPPYH2
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    PCOVAR(IY,IX) = FRHH2H2(ZDIST2(IX,IY),ZH2H2)&
                 &* FRVBLBL(ZPRESS,ROBSAR(IADX+NCMPRL),ZKPBL)
  ENDDO
ENDDO

!---------------------------------------------------------------------------
!  - 8 - Calcul des covariances entre les predicteurs SST
!        et les predicteurs autres (SST).
!        ------------------------------------------------


IPRX = JPPYST
DO JSEX = 1 , KNSELS(IPRX)
  IX  = IX + 1
  IY  = IX
  IADX  = KASELS(IPRX,JSEX)
  ZFG(IX)= ROBSAR(IADX+NCMFGE)

  IPRY = JPPYST
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY = IY + 1
    PCOVAR(IY,IX) = FRHSTST(ZDIST2(IX,IY),ZH2SST)
  ENDDO

ENDDO

!lg
!---------------------------------------------------------------------------
!  - 9 - Calcul des covariances entre les predicteurs SN
!        et les predicteurs autres (SN).
!        ------------------------------------------------


IPRX = JPPYSN
DO JSEX = 1 , KNSELS(IPRX)
  IX  = IX + 1
  IY  = IX
  IADX  = KASELS(IPRX,JSEX)
  ZFG(IX)= ROBSAR(IADX+NCMFGE)

  IPRY = JPPYSN
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY = IY + 1
    PCOVAR(IY,IX) = FRHSNSN(ZDIST2(IX,IY),ZH2SN)
  ENDDO

ENDDO

! -  10 - Calcul des covariances entre les predicteursT2m
!        et les predicteurs autres (T2m).
!        ------------------------------------------------
IPRX = JPPYT2
DO JSEX = 1 , KNSELS(IPRX)
  IX      = IX + 1
  IY      = IX
  IADX    = KASELS(IPRX,JSEX)
  ZFG(IX) = ROBSAR(IADX+NCMFGE)
 
  IPRY = JPPYT2
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY     = IY + 1
    PCOVAR(IY,IX) = FRHT2T2(ZDIST2(IX,IY),ZH2T2)
  ENDDO
ENDDO

!----------------------------------------------------------------------
!  - 11 - Calcul des covariances entre les predicteursH2m
!        et les predicteurs autres (H2m).
!        ------------------------------------------------
IPRX = JPPYH2
DO JSEX = 1 , KNSELS(IPRX)
  IX      = IX + 1
  IY      = IX
  IADX    = KASELS(IPRX,JSEX)
  ZFG(IX) = ROBSAR(IADX+NCMFGE)
 
  IPRY = JPPYH2
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY     = IY + 1
    PCOVAR(IY,IX) = FRHH2H2(ZDIST2(IX,IY),ZH2H2)
  ENDDO
ENDDO

!  - 12 - Calcul des covariances entre les predicteurs U10m
!        et les predicteurs autres (U10m,V10m).
!        ------------------------------------------------
IPRX = JPPYU1
DO JSEX = 1 , KNSELS(IPRX)
  IX      = IX + 1
  IY      = IX
  IADOX   = KOSELS(IPRX,JSEX)
  ZLATX   = ROBSAR(IADOX+NCMLAT)
  ZLONX   = ROBSAR(IADOX+NCMLON)
  IADX    = KASELS(IPRX,JSEX)
  ZFG(IX) = ROBSAR(IADX+NCMFGE)

  IPRY = JPPYU1
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10) THEN
       ZSINPX = 0.
       ZCOSPX = 1.
       ZSINPY = 0.
       ZCOSPY = 1.
    ELSE
       ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
       ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHU1U1(ZDIST2(IX,IY),ZH2VORBL,ZH2DIVBL,ZNU2BL,&
                                      &ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)
  ENDDO

  IPRY = JPPYV1
  DO JSEY = 1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10) THEN
       ZSINPX = 0.
       ZCOSPX = 1.
       ZSINPY = 0.
       ZCOSPY = 1.
    ELSE
       ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
       ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
       ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHU1V1(ZDIST2(IX,IY),ZH2VORBL,ZH2DIVBL,ZNU2BL,&
                                      &ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)
  ENDDO
ENDDO

!  - 13 - Calcul des covariances entre les predicteurs V10m
!        et les predicteurs autres (V10m).
!        ------------------------------------------------
IPRX = JPPYV1
DO JSEX = 1 , KNSELS(IPRX)
  IX      = IX + 1
  IY      = IX
  IADOX   = KOSELS(IPRX,JSEX)
  ZLATX   = ROBSAR(IADOX+NCMLAT)
  ZLONX   = ROBSAR(IADOX+NCMLON)
  IADX    = KASELS(IPRX,JSEX)
  ZFG(IX) = ROBSAR(IADX+NCMFGE)
 
  IPRY = JPPYV1
  DO JSEY = JSEX+1 , KNSELS(IPRY)
    IY     = IY + 1
    IADO   = KOSELS(IPRY,JSEY)
    ZLAT   = ROBSAR(IADO+NCMLAT)
    ZLON   = ROBSAR(IADO+NCMLON)
    ZSINUS = CASINU(ZLATX,ZLONX,ZLAT,ZLON)
    IF (ZSINUS < 1.E-10) THEN
      ZSINPX = 0.
      ZSINPY = 0.
      ZCOSPX = 1.
      ZCOSPY = 1.
    ELSE
      ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
      ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
      ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
      ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
    ENDIF
    PCOVAR(IY,IX) = FRHV1V1(ZDIST2(IX,IY),ZH2VORBL,ZH2DIVBL,ZNU2BL,&
                                      &ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)
  ENDDO
ENDDO

!---------------------------------------------------------------------------
!  - 14 - Calcul de la diagonale et symetrisation de la matrice.
!         -----------------------------------------------------

IY = 0
DO JJRE = 1 , JPNVY
  DO JSEL = 1 , KNSELS(JJRE)
    IY = IY+1
    IAD = KASELS(JJRE,JSEL)
    ZOB = ROBSAR(IAD+NCMOER)
    ZRE = ROBSAR(IAD+NCMRER)
    PCOVAR(IY,IY) = _ONE_ + (ZOB*ZOB + ZRE*ZRE)/(ZFG(IY)*ZFG(IY))
    PRESID(IY) = ROBSAR(IAD+NCMOMF) / ZFG(IY)
  ENDDO
ENDDO

! symetrisation de la matrice

DO JX = 2 , KNOUT
  DO JY = 1 , JX-1
    PCOVAR(JY,JX) = PCOVAR(JX,JY)
  ENDDO
ENDDO

!---------------------------------------------------------------------------
RETURN
END SUBROUTINE CATRMA
