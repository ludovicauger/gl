      SUBROUTINE CATRMA (KTASK, KASELS, KOSELS, KNSELS, KNOUT,
     &                   PCOVAR, PRESID, KNIV)
!--------------------------------------------------------------------------
!  DK CATRMA : Construction de la matrice du systeme lineaire
!  ---------
!  auteur        : MCP 10/90
!  modifications : MCP 03/91, PB 05/91, VC 03/92, 08/94, Ph.C 04/96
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

!  DESCRIPTION:     les covariances PCOVAR sont calculees dans l'ordrE
!  -----------      Z,T,U,V,DZ,H (+ SST) des predicteurs. Cela correspond
!                   a l'ordre de NVX et NVY et au rangement des tableaux
!                   de selection.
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


      USE QAPABL   , ONLY : JPKZMA   ,JPNPM2
      USE QAPAVU   , ONLY : JPNVY    ,JPPYZ    ,JPPYT    ,JPPYU    ,
     &            JPPYV    ,JPPYDZ   ,JPPYHU   ,JPPYST
      USE YOMCMHDR , ONLY : NCMBFL   ,NCMBRIL  ,NCMOTP   ,NCMOCH   ,
     &            NCMLAT   ,NCMLON
      USE YOMCMBDY , ONLY : NCMPRL   ,NCMOMF   ,NCMOER   ,NCMRER   ,
     &            NCMFGE   ,NCMRBPIO ,NCMRBOE
      USE YOMCOCTP , ONLY : NSATOB   ,NTEMP    ,NPILOT   ,NSATEM
      USE YOMCT0   , ONLY : NTASKS
      USE QACOST   , ONLY : QPOHZ    ,QPOHUD   ,QPOSST   ,QRMU     ,
     &            QRNU     ,QPOHHU   ,QPOVZ    ,QPOVH
      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCST   , ONLY : RA


      INTEGER KASELS(JPNVY,JPKZMA),KOSELS(JPNVY,JPKZMA),KNSELS(JPNVY)
      REAL    PCOVAR(JPNPM2,JPNPM2),PRESID(JPNPM2)
      INTEGER IREPER(JPNPM2)
      REAL    ZFG(JPNPM2), ZDIST2(JPNPM2,JPNPM2)
      LOGICAL LLSATO, LLTEMP, LLPILO, LLSATM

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
          PCOVAR(JY,JX)= 0.
          ZDIST2(JY,JX) = 0.
        ENDDO
      ENDDO
      DO JX = 1 , KNOUT
        IREPER(JX) = 0
        PRESID(JX) = 0.
      ENDDO

!  initialisation des constantes pour les fonctions d'autocorrelation

      IF (KTASK.LT.1 .OR. KTASK.GT.NTASKS)  CALL ABOR1('CATRMA')
      INIV = IABS(KNIV)
      IIV  = ( INIV + KNIV ) * 0.5
      ZH2Z   = QPOHZ(IIV,KTASK)**2
      ZH2DIV = QPOHUD(IIV,KTASK)**2
      ZH2SST = QPOSST(KTASK)**2
      ZH2HU  = QPOHHU(IIV,KTASK)**2
      ZKZ    = QPOVZ(INIV,KTASK)
      ZKH    = QPOVH(INIV,KTASK)
      ZNU2   = QRNU(IIV,KTASK)**2
      ZMU    = QRMU(IIV,KTASK)
!-deb (voir cycle 8)
      ZKZO5 = ZKZ * 2.
      ZKHO5 = ZKH * 2.
      ZKUO5 = ZKZ * 2.
      ZKUO6 = ZKZ * 2.
      ZKDZO7= ZKZ * 2.

      ZPDZO7= ZH2Z * 0.64

!  initialisation du tableau IREPER:
!   IREPER(IX2)=0   si IX2 est le numero d'un predicteur qui appartient a une
!                                        obs rencontree pour la premiere fois
!   IREPER(IX2)=IX1 si IX2 appartient a la meme obs que IX1
! en sortie IX1 est le nombre d'obs. differentes dont provient les predicteurs

      IX1 = 0
      DO J1VAR = 1 , JPNVY
        DO J1SEL = 1 , KNSELS(J1VAR)
          IX1 = IX1 + 1
          IF (IREPER(IX1).EQ.0) THEN
            IX2 = IX1
            DO J2SEL = J1SEL+1 , KNSELS(J1VAR)
              IX2 = IX2 + 1
              IF (KOSELS(J1VAR,J2SEL).EQ.KOSELS(J1VAR,J1SEL))
     &         IREPER(IX2)=IX1
            ENDDO
            DO J2VAR = J1VAR+1 , JPNVY
              DO J2SEL = 1 , KNSELS(J2VAR)
                IX2 = IX2 + 1
                IF (KOSELS(J2VAR,J2SEL).EQ.KOSELS(J1VAR,J1SEL))
     &           IREPER(IX2)=IX1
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
            IF (IREPER(IY).EQ.0) THEN
              IADO = KOSELS(J1VAR,JSEY)
              ZLAT = ROBSAR(IADO+NCMLAT)
              ZLON = ROBSAR(IADO+NCMLON)
              ZDIST2(IY,IX) = CADIT2(ZLATX,ZLONX,ZLAT,ZLON)
            ENDIF
          ENDDO
          DO JJPRY = J1VAR+1 , JPNVY
            DO JSEY = 1 , KNSELS(JJPRY)
              IY = IY + 1
              IF (IREPER(IY).EQ.0) THEN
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
            IF (IREPER(IY).EQ.0) THEN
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
              IF (IREPER(IY).EQ.0) THEN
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
        LLTEMP  = INTREA(ROBSAR(IADOX+NCMOTP)).EQ.NTEMP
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
          PCOVAR(IY,IX) = FRHZZ(ZDIST2(IX,IY),ZH2Z)
     &                  * FRVZZ(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
          IF (LLTEMP .AND. IADO.EQ.IADOX) THEN
            PCOVAR(IY,IX) = PCOVAR(IY,IX) +
     &       FCZZO5(ROBSAR(IADX+NCMOER),ROBSAR(IADY+NCMOER),
     &       ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZO5)
     &       / (ZFG(IX)*ROBSAR(IADY+NCMFGE))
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
          PCOVAR(IY,IX) = FRHZT(ZDIST2(IX,IY),ZH2Z)
     &                  * FRVZT(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
          IF (LLTEMP .AND. IADO.EQ.IADOX) THEN
            PCOVAR(IY,IX) = PCOVAR(IY,IX) +
     &       FCZTO5(ROBSAR(IADX+NCMOER), ROBSAR(IADY+NCMOER),
     &       ZPRESS, ROBSAR(IADYP+NCMRBPIO), ZKZO5)
     &       / (ZFG(IX) * ROBSAR(IADY+NCMFGE))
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
          IF (ZSINUS.LT.1.E-10) THEN
            ZSINPY = 0.
          ELSE
            ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
          ENDIF
          IADY   = KASELS(IPRY,JSEY)
          IADYP  = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHZU(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZSINPY)
     &                  * FRVZU(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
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
          IF (ZSINUS.LT.1.E-10) THEN
            ZCOSPY = 1.
          ELSE
            ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
          ENDIF
          IADY   = KASELS(IPRY,JSEY)
          IADYP  = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHZV(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZCOSPY)
     &                  * FRVZV(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
        ENDDO

        IPRY = JPPYDZ
        DO JSEY = 1 , KNSELS(IPRY)
          IY    = IY + 1
          IADO  = KOSELS(IPRY,JSEY)
          ILFW  = INTREA(ROBSAR(IADO+NCMBFL))
          ILRIW = INTREA(ROBSAR(IADO+NCMBRIL))
          IADY  = KASELS(IPRY,JSEY)
          IADYP = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHZZ(ZDIST2(IX,IY),ZH2Z)
     &                  * FRVZDZ(ZPRESS,
     &                  ROBSAR(IADYP+NCMRBPIO),ROBSAR(IADY+NCMPRL),
     &                  ROBSAR(IADY+NCMFGE),ROBSAR(IADYP+NCMRBOE),ZKZ)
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
        LLTEMP  = INTREA(ROBSAR(IADOX+NCMOTP)).EQ.NTEMP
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
          PCOVAR(IY,IX) = FRHTT(ZDIST2(IX,IY),ZH2Z)
     &                  * FRVTT(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
          IF (LLTEMP .AND. IADO.EQ.IADOX)
     &       PCOVAR(IY,IX) = PCOVAR(IY,IX) +
     &                       FCTTO5(ROBSAR(IADX+NCMOER),
     &                              ROBSAR(IADY+NCMOER),ZPRESS,
     &                              ROBSAR(IADYP+NCMRBPIO),ZKZO5)
     &                     / (ZFG(IX)*ROBSAR(IADY+NCMFGE))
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
          IF (ZSINUS.LT.1.E-10) THEN
            ZSINPY = 0.
          ELSE
            ZSINPY = CASI2N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
          ENDIF
          IADY   = KASELS(IPRY,JSEY)
          IADYP  = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHTU(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZSINPY)
     &                  * FRVTU(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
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
          IF (ZSINUS.LT.1.E-10) THEN
            ZCOSPY = 1.
          ELSE
            ZCOSPY = CACON(ZLATX,SIN(ZLON-ZLONX))/ZSINUS
          ENDIF
          IADY   = KASELS(IPRY,JSEY)
          IADYP  = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHTV(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZCOSPY)
     &                  * FRVTV(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
        ENDDO

        IPRY = JPPYDZ
        DO JSEY = 1 , KNSELS(IPRY)
          IY    = IY + 1
          IADO  = KOSELS(IPRY,JSEY)
          ILFW  = INTREA(ROBSAR(IADO+NCMBFL))
          ILRIW = INTREA(ROBSAR(IADO+NCMBRIL))
          IADY  = KASELS(IPRY,JSEY)
          IADYP = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHTZ(ZDIST2(IX,IY),ZH2Z)
     &                  * FRVTDZ(ZPRESS,
     &                 ROBSAR(IADYP+NCMRBPIO),ROBSAR(IADY+NCMPRL),
     &                 ROBSAR(IADY+NCMFGE),ROBSAR(IADYP+NCMRBOE),ZKZ)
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
        LLTEMP  = INTREA(ROBSAR(IADOX+NCMOTP)).EQ.NTEMP
        LLPILO  = INTREA(ROBSAR(IADOX+NCMOTP)).EQ.NPILOT
        LLSATO  = INTREA(ROBSAR(IADOX+NCMOTP)).EQ.NSATOB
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
          IF (ZSINUS.LT.1.E-10) THEN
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
          IOCHX  = INTREA(ROBSAR(IADOX+NCMOCH))
          IOCH   = INTREA(ROBSAR(IADO+NCMOCH))
          INSATX = KBITLU(IOCHX,10,10)
          INSAT  = KBITLU(IOCH,10,10)
          IADY   = KASELS(IPRY,JSEY)
          IADYP  = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHUU(ZDIST2(IX,IY),ZH2Z,ZH2DIV,ZNU2,
     &                          ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)
     &                  * FRVUU(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
          IF ( INSATX.EQ.INSAT .AND. LLSATO ) THEN
            PCOVAR(IY,IX) = PCOVAR(IY,IX) +
     &       FCUUO3(ROBSAR(IADX+NCMOER),
     &       ROBSAR(IADY+NCMOER), ZDIST2(IY,IX),
     &       ZPRESS,ROBSAR(IADYP+NCMRBPIO))
     &       / (ZFG(IX)*ROBSAR(IADY+NCMFGE))
          ELSEIF ( LLTEMP .AND. IADO.EQ.IADOX ) THEN
            PCOVAR(IY,IX) = PCOVAR(IY,IX) +
     &       FCUUO5(ROBSAR(IADX+NCMOER),
     &       ROBSAR(IADY+NCMOER),
     &       ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKUO5)
     &       / (ZFG(IX)*ROBSAR(IADY+NCMFGE))
          ELSEIF ( LLPILO .AND. IADO.EQ.IADOX ) THEN
            PCOVAR(IY,IX) = PCOVAR(IY,IX) +
     &       FCUUO6(ROBSAR(IADX+NCMOER),
     &       ROBSAR(IADY+NCMOER),
     &       ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKUO6)
     &       / (ZFG(IX)*ROBSAR(IADY+NCMFGE))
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
          IF (ZSINUS.LT.1.E-10) THEN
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
          IADY   = KASELS(IPRY,JSEY)
          IADYP  = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHUV(ZDIST2(IX,IY),ZH2Z,ZH2DIV,ZNU2,
     &                          ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)
     &                  * FRVUV(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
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
          IF (ZSINUS.LT.1.E-10) THEN
            ZSINPX = 0.
          ELSE
            ZSINPX = CASI1N(ZLATX,ZLAT,COS(ZLON-ZLONX))/ZSINUS
          ENDIF
          IADY   = KASELS(IPRY,JSEY)
          IADYP  = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHUZ(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZSINPX)
     &               * FRVUDZ(ZPRESS,
     &                 ROBSAR(IADYP+NCMRBPIO),ROBSAR(IADY+NCMPRL),
     &                 ROBSAR(IADY+NCMFGE),ROBSAR(IADYP+NCMRBOE),ZKZ)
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
        LLTEMP  = INTREA(ROBSAR(IADOX+NCMOTP)).EQ.NTEMP
        LLPILO  = INTREA(ROBSAR(IADOX+NCMOTP)).EQ.NPILOT
        LLSATO  = INTREA(ROBSAR(IADOX+NCMOTP)).EQ.NSATOB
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
          IF (ZSINUS.LT.1.E-10) THEN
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
          IOCHX1 = INTREA(ROBSAR(IADOX+NCMOCH))
          IOCH1  = INTREA(ROBSAR(IADO+NCMOCH))
          ISATX1 = KBITLU(IOCHX1,10,10)
          ISAT1  = KBITLU(IOCH1,10,10)
          IADY   = KASELS(IPRY,JSEY)
          IADYP  = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHVV(ZDIST2(IX,IY),ZH2Z,ZH2DIV,ZNU2,
     &                          ZCOSPX,ZCOSPY,ZSINPX,ZSINPY)
     &                  * FRVVV(ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKZ)
          IF ( ISATX1.EQ.ISAT1 .AND. LLSATO ) THEN
            PCOVAR(IY,IX) = PCOVAR(IY,IX) +
     &       FCUUO3(ROBSAR(IADX+NCMOER),
     &       ROBSAR(IADY+NCMOER), ZDIST2(IY,IX),
     &       ZPRESS,ROBSAR(IADYP+NCMRBPIO))
     &       / (ZFG(IX)*ROBSAR(IADY+NCMFGE))
          ELSEIF ( LLTEMP .AND. IADO.EQ.IADOX ) THEN
            PCOVAR(IY,IX) = PCOVAR(IY,IX) +
     &       FCUUO5(ROBSAR(IADX+NCMOER),
     &       ROBSAR(IADY+NCMOER),
     &       ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKUO5)
     &       / (ZFG(IX)*ROBSAR(IADY+NCMFGE))
          ELSEIF ( LLPILO .AND. IADO.EQ.IADOX ) THEN
            PCOVAR(IY,IX) = PCOVAR(IY,IX) +
     &       FCUUO6(ROBSAR(IADX+NCMOER),
     &       ROBSAR(IADY+NCMOER),
     &       ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKUO6)
     &       / (ZFG(IX)*ROBSAR(IADY+NCMFGE))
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
          IF (ZSINUS.LT.1.E-10) THEN
            ZCOSPX = 1.
          ELSE
            ZCOSPX = CACON(ZLAT,SIN(ZLON-ZLONX))/ZSINUS
          ENDIF
          IADY   = KASELS(IPRY,JSEY)
          IADYP  = IADY + ILFW + ILRIW
          PCOVAR(IY,IX) = FRHVZ(ZDIST2(IX,IY),ZH2Z,ZNU2,ZMU,ZCOSPX)
     &               * FRVVDZ(ZPRESS,
     &                 ROBSAR(IADYP+NCMRBPIO),ROBSAR(IADY+NCMPRL),
     &                 ROBSAR(IADY+NCMFGE),ROBSAR(IADYP+NCMRBOE),ZKZ)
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
        LLSATM  = INTREA(ROBSAR(IADOX+NCMOTP)).EQ.NSATEM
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
          PCOVAR(IY,IX) = FRHZZ(ZDIST2(IX,IY),ZH2Z)
     &                 * FRVDZDZ(ZPRESS,ZPRESB,ROBSAR(IADYP+NCMRBPIO),
     &                           ROBSAR(IADY+NCMPRL),ZSIGS,ZSIGB,
     &                           ROBSAR(IADY+NCMFGE),
     &                           ROBSAR(IADYP+NCMRBOE),ZKZ)
          IF ( ISATX2.EQ.ISAT2 .AND. LLSATM ) THEN
            PCOVAR(IY,IX) = PCOVAR(IY,IX) +
     &       FCZZO7(ROBSAR(IADX+NCMOER),ROBSAR(IADY+NCMOER),
     &       ZDIST2(IY,IX),ZPRESS,ZPRESB,ROBSAR(IADYP+NCMRBPIO),
     &       ROBSAR(IADY+NCMPRL),ZPDZO7,ZKDZO7)
     &       / ZFG(IX) / FSIGDZ(ROBSAR(IADY+NCMFGE),
     &       ROBSAR(IADYP+NCMRBOE),
     &       ROBSAR(IADYP+NCMRBPIO),
     &       ROBSAR(IADY+NCMPRL),ZKZ)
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
        LLTEMP  = INTREA(ROBSAR(IADOX+NCMOTP)).EQ.NTEMP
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
          PCOVAR(IY,IX) = FRHHH(ZDIST2(IX,IY),ZH2HU)
     &                  * FRVHH(ZPRESS,ZPRUSS,ZKH)
          IF ( LLTEMP .AND. IADO.EQ.IADOX ) PCOVAR(IY,IX) = 
     &       PCOVAR(IY,IX) + 
     &       FCHHO5(ROBSAR(IADX+NCMOER),ROBSAR(IADY+NCMOER),
     &              ZPRESS,ROBSAR(IADYP+NCMRBPIO),ZKHO5)
     &       / ( ZFG(IX)*ROBSAR(IADY+NCMFGE) )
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

!----------------------------------------------------------------------
!  place laissee pour de nouveaux predicteurs...
!----------------------------------------------------------------------

!---------------------------------------------------------------------------
!  - 11 - Calcul de la diagonale et symetrisation de la matrice.
!         -----------------------------------------------------


      IY = 0
      DO JJRE = 1 , JPNVY
        DO JSEL = 1 , KNSELS(JJRE)
          IY = IY+1
          IAD = KASELS(JJRE,JSEL)
          ZOB = ROBSAR(IAD+NCMOER)
          ZRE = ROBSAR(IAD+NCMRER)
          PCOVAR(IY,IY) = 1. + (ZOB*ZOB + ZRE*ZRE)/(ZFG(IY)*ZFG(IY))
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
