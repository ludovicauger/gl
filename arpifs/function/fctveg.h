#ifdef DOC
C     ------------------------------------------------------------------
C  Fonctions pour l'analyse du contenu en eau du sol associee a ISBA    
C     ------------------------------------------------------------------
#endif
C
C fonction definissant la dependance par rapport aux erreurs d'observation
      G ( PX,PY ) = PX**2 / (PX**2 + PY**2 + (PX*PY)**2)
C ecart-type d'erreurs de prevision sur H2m
      SIGH2MP ( KH,PVEG) = SIGHP1 + SIGHP2(KH)*PVEG
C polynomes de base pour la dependance par rapport a l'indice de vegetation
      VGST (KH,PVEG) = (1. - PVEG)*
     S                 (VGAT1(KH) + VGAT2(KH)*PVEG + VGAT3(KH)*PVEG**2)
      VGSH (KH,PVEG) = (1. - PVEG)*
     S                 (VGAH1(KH) + VGAH2(KH)*PVEG + VGAH3(KH)*PVEG**2)
      VGPT1(KH,PVEG) = (1. - PVEG)*
     S                 (VGBT1(KH) + VGBT2(KH)*PVEG + VGBT3(KH)*PVEG**2)
      VGPH1(KH,PVEG) = (1. - PVEG)*
     S                 (VGBH1(KH) + VGBH2(KH)*PVEG + VGBH3(KH)*PVEG**2)
      VGPT2(KH,PVEG) = PVEG*(VGCT1(KH) + VGCT2(KH)*PVEG)
      VGPH2(KH,PVEG) = PVEG*(VGCH1(KH) + VGCH2(KH)*PVEG)
C
