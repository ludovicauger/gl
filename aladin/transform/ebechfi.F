      SUBROUTINE EBECHFI(PPEPHI,PEPHI)
!****--------------------------------------------------------------------------
!****   EBECHFI : A BELL SHAPE FILTER (LISSAGE SUR L'HORIZONTALE) 
!****   -------    
!****  Auteurs :  S.ISSARA and R.AJJAJI  27/06/95  
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM as global adresses
!****--------------------------------------------------------------------------
!  BUT : CETTE ROUTINE TRANSFORME LE CHAMP DES ECARTS-TYPES D'ERREUR DU GUESS
!  ---   DE L'ESPACE EN POINTS DE GRILLE VERS L'ESPACE SPECTRAL, MULTIPLIE LE 
!        CHAMP PAR UNE FONCTION GAUSSIENNE POUR TRONQUER LE SPECTRE, PUIS REALISE 
!        LA TRANSFORMATION INVERSE VERS L'ESPACE EN POINTS DE GRILLE.

!  ROUTINE APPELANTE :    *CAISSE*
!  -----------------
!  SOUS-PROGRAMME APPELE :  EREESPESM, ESPEREESM
!  ---------------------
!  ARGUMENT D'ENTREE :
!  -----------------
!     Explicite : - PPEPHI : CHAMP D'ECART-TYPE D'ERREUR DU GUESS AVANT LISSAGE 
!     Implicite : aucun 

!  ARGUMENT DE SORTIE :
!  ------------------
!     Explicite : - PEPHI : CHAMP D'ECART-TYPE D'ERREUR DU GUESS APRES LISSAGE
!                           SUR L'HORIZONTALE 
!     Implicite : QASSET : ESIG : CHAMP D'ECART-TYPE D'ERREUR DU GUESS APRES
!                                 LISSAGE SUR L'HORIZONTALE 
!
!     Modifications.
!     --------------
!     98-12-04: phasing calls esperee/ereespe - L. Gerard
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NMSMAX   ,NSMAX    ,
     &            NSEFRE   ,NUMP
      USE YOMGEM   , ONLY : NBDYSZ
      USE YEMLAP   , ONLY : NCPLM    ,NESM0
      USE QASSET   , ONLY : ESIG
      USE YOMLAP   , ONLY : MYMS

      IMPLICIT LOGICAL (L)


      REAL ZZSPEC (NFLSUR,NSEFRE)
      REAL PPEPHI(NBDYSZ,NFLEVG)
      REAL PEPHI(NBDYSZ,NFLEVG)

!**----------------------------------------------------------------------------
!**   1.    Quelques petits lissages sur SIGMA P.
!**         ------------------------------------

!**** LISSAGE SUR L'HORIZONTALE

!******  passing from grid point space to spectral space

      CALL EREESPESM(NFLSUR,NFLEVG,ZZSPEC,PPEPHI)

!******  Multiply by gaussian fonction to tronc the spectre

      ZRBELL = -2*LOG(0.1)

      DO JMLOC = 1 , NUMP
        IM = MYMS(JMLOC)
        DO JN = 0 , NCPLM(IM)-1
          ZARG = (REAL(JN)/REAL(NSMAX))**2 +
     &     (REAL(IM)/REAL(NMSMAX))**2
          ZTLUM = EXP(-ZRBELL*ZARG)
          ISTART = NESM0(IM)+4*JN
          IEND   = ISTART + 3
          DO INDEX = ISTART, IEND
            DO JLEV = 1 , NFLEVG
              ZZSPEC(JLEV,INDEX) = ZZSPEC(JLEV,INDEX)*ZTLUM
            ENDDO
          ENDDO
        ENDDO
      ENDDO

!******  return to grid point space

      CALL ESPEREESM(NFLSUR,NFLEVG,ZZSPEC,PPEPHI)

      DO JN = 1 , NFLEVG
        DO JPG = 1 , NBDYSZ
          ESIG(JN,JPG)  = PPEPHI(JPG,JN)
          PEPHI(JPG,JN) = PPEPHI(JPG,JN)
        ENDDO
      ENDDO

!-------------------------------------------------------------------------
      RETURN
      END SUBROUTINE EBECHFI
