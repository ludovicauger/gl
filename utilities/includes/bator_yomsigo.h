C-----------------------------------------------------------------------------------------
C  CD YOMSIGO  : profil de reference des parametres du modele statistique
C  ----------    
C  Ph. Caille    10.03.1998
C-----------------------------------------------------------------------------------------
C  REF_STAT(x,1) : pression de reference
C  REF_STAT(x,2) : ecart-type d'erreur de reference pour le geopotentiel
C  REF_STAT(x,3) : ecart-type d'erreur de reference pour la temperature
C  REF_STAT(x,4) : ecart-type d'erreur de reference pour le vent
C  REF_STAT(x,5) : portee verticale de reference
C  REF_STAT(x,6) : portee horizontale de reference
C
C  REF_SST       : portee horizontale de reference pour la SST
C-----------------------------------------------------------------------------------------
      REAL REF_STAT(JPNVS,6),REF_SST
      REAL ECTERO(JPNOTP,JPEOTO,JPEOPO,JPNVS) 
      REAL ETEOST(JPNVS*(JPNVS-1)/2),ETEOHU(3) 
C
      COMMON / YOMSIGO / REF_STAT,REF_SST,ECTERO,ETEOST,ETEOHU
C-----------------------------------------------------------------------------------------
 
