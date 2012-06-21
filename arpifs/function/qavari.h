C****-------------------------------------------------------------------
C**** CD QAVARI
C**** ---------
C*** Calcul des ecart-types d'erreur pour les composantes du vent et la
C*** temperature en fonction de l'ecart-type d'erreur du geopotentiel divise
C*** respectivement par f (force de Coriolis) et par Ra (cte des gaz parfaits)
C***
C*** PETPSI est le rapport entre EC.TYPE de Z et le parametre de Coriolis F
C*** PETZSR est le rapport entre EC.TYPE de Z et la constante R des gaz parfaits
C****-------------------------------------------------------------------
      FSIGU(PETPSI,POZ,PNU2) = SQRT((1+PNU2)/POZ) * PETPSI
      FSIGPSI(PSVENT,POZ,PNU2) = PSVENT * SQRT(POZ/(1+PNU2))
      FSIGT(PETZSR,PKZ) = SQRT(2.*PKZ) * PETZSR
C****-------------------------------------------------------------------
