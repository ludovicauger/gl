C     ------------------------------------------------------------------
C**   NAMLFI   **
C Management of contraction, dilatation and rotation matrix files
C Gestion des fichiers pour les matrices de contraction, dilatation, rotation
C
C LIMST   :  Option for printing statistics
C            Option d'impression de statistiques d'utilisation a la fermeture
C NIMES   :  Level for messages
C            Niveau de messagerie attribue au fichier
C NFACTD  :  Factor to enhance I/O on contr./dilat. matrixes
C            Facteur de granularite attribue aux matrices de contraction et
C            dilatation (pour accelerer les E/S)
C NFACTR  :  Factor to enhance I/O on rotation matrix
C            Facteur de granularite attribue a la matrice de rotation
C            (pour accelerer les E/S)
C LOPDIL  :  Only one OPEN/CLOSE for contr./dilat. matrix files
C            Option permettant de n'ouvrir/fermer qu'une fois les fichiers
C            contenant les matrices de dilatation et de contraction
C LOPROT  :  Only one OPEN/CLOSE for rotation matrix file
C            Option permettant de n'ouvrir/fermer qu'une fois le fichier
C            contenant la matrice de rotation
C
      NAMELIST /NAMLFI/ LIMST,NIMES,NFACTD,NFACTR,LOPDIL,LOPROT
C     ------------------------------------------------------------------
