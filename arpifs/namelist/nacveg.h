C****--------------------------------------------------------------------
C**** NA NACVEG : Variables controlant l'analyse du contenu en eau du sol
C**** ---------           associee au schema de surface ISBA             
C****  Auteur   : D. Giard  03/94 05/96
C****       Mod : E. Bazile 01/97 Retrait du biais moyen
C****             D. Giard  06/97 Differents rappels clim.
C****--------------------------------------------------------------------
#ifdef DOC
C***
C*** conditions d'analyse
C***  LIMVEG  : si wp >= veg*wwilt
C***  MINDJ   : duree du jour minimale (heure)
C***  V10MX   : seuil sur le module du vent (analyse) a 10m
C***  SPRECIP : seuil sur les precipitations (prevues)
C***  SWFC    : seuil sur ws/wfc (pas d'analyse de ws si ws > SWFC*wfc)
C*** ponderations
C***  LHUMID  : humidification seulement si wp < veg*wwilt
C***          : assechement seulement si ws > SWFC*wfc (pour ws)
C***  LISSEW  : lissage des increments de wp (moyenne glissante sur 24h)
C***  SIGT2MO : ecart-type d'erreur "d'observation" sur T2m
C***  SIGH2MO : ecart-type d'erreur "d'observation" sur Hu2m
C***  ANEBUL  : reduction maximale par la nebulosite
C***  NNEBUL  : puissance de la nebulosite prise en compte
C***            nebulosite moyenne neb <--> poids 1-ANEBUL*neb**NNEBUL
C***  SNEIGT  : seuil sur la fraction de la maille recouverte de neige (T) 
C***  NNEIGT  : coefficient de ponderation (T) 
C***  SNEIGW  : seuil sur la fraction de la maille recouverte de neige (w) 
C***  NNEIGW  : coefficient de ponderation (w) 
C*** retrait du biais sur T2m et Hu2m
C***  SCOEFT  : coefficient pour le retrait du biais de temperature
C***  SCOEFH  : coefficient pour le retrait du biais d'humidite
C***            =0 pas de retrait. =1 increment mis a zero
C*** reglage du rappel clim
C***  RCLIMTS : coef. multiplicateur de RCLIMCA pour Ts
C***  RCLIMTP : coef. multiplicateur de RCLIMCA pour Tp
C***  RCLIMWS : coef. multiplicateur de RCLIMCA pour Ws
C***  RCLIMWP : coef. multiplicateur de RCLIMCA pour Wp
C***  RCLIMN  : impact de la fraction de neige
C***  RCLIMV  : coef. multiplicateur sur desert pour Ws, Wp
C***
C***---------------------------------------------------------------------
#endif
      NAMELIST / NACVEG / 
     s   LIMVEG, LHUMID, LISSEW,
     s   MINDJ, V10MX, SPRECIP, SWFC, SIGT2MO, SIGH2MO, ANEBUL, NNEBUL,
     s   SNEIGT, NNEIGT, SNEIGW, NNEIGW, SCOEFT, SCOEFH, 
     s   RCLIMTS, RCLIMTP, RCLIMWS, RCLIMWP, RCLIMN, RCLIMV

