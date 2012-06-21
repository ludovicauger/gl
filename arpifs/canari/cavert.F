      SUBROUTINE CAVERT(KFLEV,POHUZ,POHUR,POHUD,PRNU,PRESF,KLA,KLO
     &                  ,PHUZ,PHUR,PHUD,PNU)
!****---------------------------------------------------------------------------
!****  DK CAVERT : Interpolation verticale de ecarts-types !!!
!****     ------
!****  Auteur :       Y. Bouteloup  01/96
!****---------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE QAPASS   , ONLY : JPNVS
      USE QACOSS   , ONLY : XPPRS

#ifdef DOC
!**   SOUS-PROGRAMMES APPELES :   aucun
!**   -----------------------
!**
!**   ARGUMENTS D'ENTREE :
!**   ------------------
!**   Explicite : - PHUZ  : Portee du geopotentiel sur les JPNVS niveaux
!**                         donnes par XPPRS (common QACOSS),
!**               - PHUR  : Portee du vent rotationel
!**                         donnes par XPPRS (common QACOSS),
!**               - PHUD  : Portee du vent divergent
!**                         donnes par XPPRS (common QACOSS),
!**               - PNU   :
!**               - PRESF : pressions des KFLEV niveaux a interpoler,
!**               - KLA   : indice en latitude de la verticale,
!**               - KLO   : indice en longitude de la verticale.
!**
!**   Implicite :  PARDIM YOMDIM PARDIMG YOMDIMG
!**                QAPASS QACOSS
!**
!**   ARGUMENTS DE SORTIE :
!**   -------------------
!**   Explicite : POHUZ POHUR POHUD PRNU
!**
!**   MODIFICATIONS :
!**   -------------
!****------------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)


      REAL POHUR(KFLEV,NDLON,NDGL),POHUD(KFLEV,NDLON,NDGL)
      REAL PRNU(KFLEV,NDLON,NDGL),POHUZ(KFLEV,NDLON,NDGL)
      REAL PHUR(JPNVS),PHUD(JPNVS),PNU(JPNVS),PHUZ(JPNVS)
      REAL PRESF(KFLEV)

!**--------------------------------------------------------------------------
!**   1.    Interpolation verticale des ecart-types de PHI et HU.
!**         ----------------------------------------------------
!**

      ILEV=JPNVS
      DO  JN = KFLEV , 1 , -1
 120    CONTINUE
        IF (PRESF(JN).GT.XPPRS(ILEV).OR.ILEV.EQ.1) THEN
          IF (PRESF(JN).LT.XPPRS(JPNVS).AND.PRESF(JN).GT.XPPRS(1)) THEN
            ZCOEF=(PRESF(JN)-XPPRS(ILEV))/(XPPRS(ILEV+1)-XPPRS(ILEV))
            POHUZ(JN,KLO,KLA) = PHUZ(ILEV)+ZCOEF*(PHUZ(ILEV+1)-
     &       PHUZ(ILEV))
            POHUR(JN,KLO,KLA) = PHUR(ILEV)+ZCOEF*(PHUR(ILEV+1)-
     &       PHUR(ILEV))
            POHUD(JN,KLO,KLA) = PHUD(ILEV)+ZCOEF*(PHUD(ILEV+1)-
     &       PHUD(ILEV))
            PRNU (JN,KLO,KLA) = PNU (ILEV)+ZCOEF*(PNU (ILEV+1)-
     &       PNU (ILEV))
          ELSE
!       Blindage sur niveaux JN hors (1,JPNVS) :
            POHUZ(JN,KLO,KLA) = PHUZ(ILEV)
            POHUR(JN,KLO,KLA) = PHUR(ILEV)
            POHUD(JN,KLO,KLA) = PHUD(ILEV)
            PRNU (JN,KLO,KLA) = PNU(ILEV)
          ENDIF
        ELSE
!     Recherche du niveau de pression immediatement superieur a JN
          ILEV=ILEV-1
          GOTO 120
        ENDIF
      ENDDO

!**--------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAVERT
