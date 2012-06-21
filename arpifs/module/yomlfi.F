      MODULE YOMLFI

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!**   YOMLFI   **
! Management of contraction, dilatation and rotation matrix files
! Gestion des fichiers pour les matrices de contraction, dilatation, rotation

! LIMST   :  Option for printing statistics
!            Option d'impression de statistiques d'utilisation a la fermeture
! NIMES   :  Level for messages
!            Niveau de messagerie attribue au fichier
! NFACTD  :  Factor to enhance I/O on contr./dilat. matrixes
!            Facteur de granularite attribue aux matrices de contraction et
!            dilatation (pour accelerer les E/S)
! NFACTR  :  Factor to enhance I/O on rotation matrix
!            Facteur de granularite attribue a la matrice de rotation
!            (pour accelerer les E/S)
! LOPDIL  :  Only one OPEN/CLOSE for contr./dilat. matrix files
!            Option permettant de n'ouvrir/fermer qu'une fois les fichiers
!            contenant les matrices de dilatation et de contraction
! LOPROT  :  Only one OPEN/CLOSE for rotation matrix file
!            Option permettant de n'ouvrir/fermer qu'une fois le fichier
!            contenant la matrice de rotation

      INTEGER NIMES 
      INTEGER NFACTD 
      INTEGER NFACTR 
      LOGICAL LIMST 
      LOGICAL LOPDIL 
      LOGICAL LOPROT 
!     ------------------------------------------------------------------
      END MODULE YOMLFI
