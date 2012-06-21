      SUBROUTINE CABOTU (PLAT,PLON,KBOITE)
!****----------------------------------------------------------------
!****  DK CABOTU : Recherche du numero de boite geographique
!****     ------
!****  Auteur                : Ph. Caille                  31/07/89
!****  Derniere modification : 16/07/90
!****----------------------------------------------------------------

      USE YOMANCS  , ONLY : RDEGREES
      USE QAPABO   , ONLY : JPBLAN   ,JPBLAS   ,JPBDLA   ,JPBDLO   ,
     &            JPBNLO   ,JPBNBT

#ifdef DOC
!**
!** But : calcul du numero de la boite d'observation contenant l'ob-
!** ---   servation de latitude PLAT et de longitude PLON.
!**
!**  Pour une  boite geographique  donnee, les  bords nord  et ouest
!**  appartiennent  a la boite  alors que les  bords sud et  est n'y
!**  appartiennent pas. Dans la version  actuelle (Juillet 1990), le
!**  globe  est decoupe  en boites  geographiques  de cinq degres de
!**  cote (latitude  et longitude), excepte  aux poles ou les boites
!**  correspondent aux calottes polaires de cinq degres de latitude.
!**
!** Sequence d'appel : CALL CABOTU (PLAT,PLON,KBOITE)
!** ----------------
!**
!** Arguments d'entree :
!** ------------------
!**   PLAT   :  latitude du point    ( en radian )
!**   PLON   :  longitude du point   ( en radian )
!**
!** Arguments de sortie :
!** -------------------
!**   KBOITE :  numero de la boite d'observation
!**
!** Sous-programme amont :  CARACO
!** --------------------
!** Sous-programmes aval :  aucun
!** --------------------
!** COMMON utilises :       QAPABO - YOMANCS
!** ---------------
!** Modifications :
!** -------------
!****----------------------------------------------------------------
#endif


!**------------------------------------------------------------------
!**  - 1 -  CALCUL DU NUMERO DE BOITE
!**         -------------------------
!**

      ZLABPN = REAL( JPBLAN - JPBDLA )
      ZLABPS = REAL( JPBLAS + JPBDLA )

      ZLON   = PLON * RDEGREES
      ZLAT   = PLAT * RDEGREES
      IF ( ZLON.LT.  0. ) ZLON = ZLON + 360.
      IF ( ZLON.GE.360. ) ZLON = ZLON - 360.

      IF ( ZLAT.GT.ZLABPN ) THEN
        KBOITE = 1
      ELSEIF ( ZLAT.LE.ZLABPS ) THEN
        KBOITE = JPBNBT
      ELSE
        ILAT   = INT( (ZLABPN-ZLAT) / REAL(JPBDLA) )
        ILON   = INT( ZLON/REAL(JPBDLO) ) + 1
        KBOITE = JPBNLO*ILAT + ILON + 1
      ENDIF

      IF ( KBOITE.LT.1 .OR. KBOITE.GT.JPBNBT ) KBOITE = 0

!**------------------------------------------------------------------
      RETURN
      END SUBROUTINE CABOTU
