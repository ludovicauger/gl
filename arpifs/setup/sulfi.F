      SUBROUTINE SULFI(KULNAM,KULOUT,LDIMST,KNIMES,KFACTD,KFACTR)


      USE YOMCT0B  , ONLY : LECMWF
      USE YOMLFI   , ONLY : NIMES    ,NFACTD   ,NFACTR   ,LIMST    ,
     &            LOPDIL   ,LOPROT

#ifdef DOC

!**** *SULFI* - Routine to initialize characteristics for LFI files
!               (designed for rotation and contraction/dilatation matrixes)
!               Sous-programme de definition de quelques caracteristiques
!               des fichiers LFI (prevu pour les matrices de contraction,
!               dilatation ou rotation); a appeler avant l'ouverture

!     Purpose / But
!     -------------
!           Read namelist NAMLFI / Lit et verifie la namelist NAMLFI

!**   Interface
!     ---------
!        *CALL* *SULFI(KULNAM,KULOUT,LDIMST,KNIMES,KFACTD,KFACTR)*

!        Explicit arguments / Arguments explicites :
!        -------------------------------------------
! input / entree :
!              KULNAM   :  Logical unit for namelists
!                          Numero d'unite logique pour la lecture des namelists
!              KULOUT   :  Logical unit for output
!                          Numero d'unite logique pour les impressions
! output / sortie :
!              LDIMST   :  Option for printing statistics
!                          Option d'impression de statistiques d'utilisation
!                            a la fermeture du fichier
!              KNIMES   :  Level for messages
!                          Niveau de messagerie attribue au fichier
!              KFACTD   :  Factor to enhance I/O on contr./dilat. matrixes
!                          Facteur multiplicatif attribue aux matrices de
!                            contraction et dilatation (pour accelerer les E/S)
!              KFACTR   :  Factor to enhance I/O on rotation matrix
!                          Facteur multiplicatif attribue a la matrice de
!                            rotation (pour accelerer les E/S)

!        Implicit arguments / Arguments implicites :
!        -------------------------------------------
!              Namelist NAMLFI (INPUT)
!              Comdeck YOMLFI (OUTPUT) :
!               LOPDIL  :  Only one OPEN/CLOSE for contr./dilat. matrix files
!                          Option permettant de n'ouvrir/fermer qu'une fois
!                          les fichiers contenant les matrices de dilatation
!                          et de contraction
!               LOPROT  :  Only one OPEN/CLOSE for rotation matrix file
!                          Option permettant de n'ouvrir/fermer qu'une fois
!                          le fichier contenant la matrice de rotation

!     Reference
!     ---------
!        Note de travail ARPEGE n12 et additifs

!     Author / Auteur
!     ---------------
!        D. Giard  *METEO-FRANCE*

!     Modifications
!     -------------
!        Original    : 92-12-08
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        D. Giard    : 94-07-26  separate factors for dilatation and rotation
!                                one or several OPEN/CLOSE of matrix files
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
#include "namlfi.h"

!     ------------------------------------------------------------------

!        1.  Default values / Valeurs par defaut
!        ---------------------------------------


!        1.1 Set implicit default values


! Impressions de statiststiques a la fermeture
      LIMST = .FALSE.
! Impressions de quelques lignes a l'ouverture et a la fermeture
! (0 : erreurs fatales  ; 2 : bavardages)
      NIMES = 1
! Pas de factorisation
! (1 a 20)
      NFACTD = 1
      NFACTR = 1
! Ouvertures et fermetures non regroupees
      LOPDIL = .FALSE.
      LOPROT = .FALSE.

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF

!     ------------------------------------------------------------------

!*       2.  Read NAMLFI / Lecture de NAMLFI
!        -----------------------------------

      CALL POSNAM(KULNAM,'NAMLFI')
      READ(KULNAM,NAMLFI)

!     ------------------------------------------------------------------

!*       3.  Verifications
!        -----------------


      WRITE(UNIT=KULOUT,FMT='(/,'' NAMELIST NAMLFI'')')
      IF (NIMES.LT.0.OR.NIMES.GT.2) THEN
        WRITE(KULOUT,'(A)')
     &        ' !! NIMES = 0, 1 OR 2 ; RESET TO 1 !!'
        NIMES = 1
      ENDIF
      IF (NFACTD.LT.1.OR.NFACTD.GT.20) THEN
        WRITE(KULOUT,'(A)')
     &        ' !! NFACTD IN THE RANGE 1-20 ; RESET TO 1 !!'
        NFACTD = 1
      ENDIF
      IF (NFACTR.LT.1.OR.NFACTR.GT.20) THEN
        WRITE(KULOUT,'(A)')
     &        ' !! NFACTR IN THE RANGE 1-20 ; RESET TO 1 !!'
        NFACTR = 1
      ENDIF
      WRITE(UNIT=KULOUT,FMT=
     &     '(''   NFACTD ='',I3,''   NFACTR ='',I3,''   LOPDIL ='',L2,
     &       ''   LOPROT ='',L2,''   LIMST ='',L2,''   NIMES ='',I3,/)')
     &      NFACTD,NFACTR,LOPDIL,LOPROT,LIMST,NIMES

!     ------------------------------------------------------------------

!*       4.  End / Fin
!        -------------


      LDIMST = LIMST
      KNIMES = NIMES
      KFACTD = NFACTD
      KFACTR = NFACTR

      RETURN
      END SUBROUTINE SULFI
