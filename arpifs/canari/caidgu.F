      SUBROUTINE CAIDGU
!****-------------------------------------------------------------------
!****  DK CAIDGU : Impression des moyennes, ecart-types et extrema
!****     ------
!****  Auteur    :   V.Casse   03/93
!****-------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NTASKS
      USE YOMANCS  , ONLY : RDEGREES
      USE QAPDGU   , ONLY : JPNUMAX  ,NBPOINT  ,RMOY1    ,RMOY2    ,
     &            RMIN     ,RMAX     ,RPLACE   ,NBNIV    ,CNAME

#ifdef DOC
!**
!**  But : Calcul final et impression des moyennes, ecart-types et
!**  ---   extrema avec leur localisation.
!**
!**  Arguments d'entree   : neant
!**  ------------------
!**  Arguments de sortie  : neant
!**  -------------------
!**  Sous-programme amont : CANARI
!**  --------------------
!**  Sous-programmes aval : neant
!**  --------------------
!**  COMMON utilises      : YOMDIM pour NFLEV
!**  ---------------        YOMLUN pour NULOUT
!**                         YOMCT0 pour QAPDGU (NTASKS)
!**                         YOMANCS pour RDEGREES
!**                         QAPDGU pour les elements par taches
!**
!**  Algorithme : on dispose des elements calcules en multitache, on calcule
!**  ----------   moyenne, ecart-type ainsi que les extrema en MONOTACHE !
!****-------------------------------------------------------------------
#endif


      INTEGER IPOIN(JPNUMAX)
      REAL    ZMOY1(NFLEV,JPNUMAX), ZMOY2(NFLEV,JPNUMAX)
      REAL    ZMIN(NFLEV,JPNUMAX), ZMAX(NFLEV,JPNUMAX)
      REAL    ZLACE(NFLEV,4,JPNUMAX)
      INTEGER JTASK, JNUM, JZ

!**---------------------------------------------------------------------
!**  - 1 - Initialisations.
!**        ---------------
!**

      IPOIN = 0

      DO JNUM = 1 , JPNUMAX
!DIR$ SHORTLOOP
        DO JZ = 1 , NBNIV(JNUM)
          ZMOY1(JZ,JNUM) = 0.
          ZMOY2(JZ,JNUM) = 0.
          ZMIN (JZ,JNUM) = +1.E+12
          ZMAX (JZ,JNUM) = -1.E+12
          ZLACE(JZ,1,JNUM) = 99.99
          ZLACE(JZ,2,JNUM) = 99.99
          ZLACE(JZ,3,JNUM) = 99.99
          ZLACE(JZ,4,JNUM) = 99.99
        ENDDO
      ENDDO

!**---------------------------------------------------------------------
!**  - 2 - Nombre de donnees, moyenne, ecart-type, extrema et localisations.
!**        ----------------------------------------------------------------
!**

! Nombre de donnees
      DO JTASK = 1 , NTASKS
        DO JNUM = 1 , JPNUMAX
          IPOIN(JNUM) = IPOIN(JNUM) + NBPOINT(JNUM,JTASK)
        ENDDO
      ENDDO

! Moments du premier et second ordre + extrema et localisation en radians
      DO JTASK = 1 , NTASKS
        DO JNUM = 1 , JPNUMAX
!DIR$ SHORTLOOP
          DO JZ = 1 , NBNIV(JNUM)
            ZMOY1(JZ,JNUM) = ZMOY1(JZ,JNUM) + RMOY1(JZ,JNUM,JTASK)
            ZMOY2(JZ,JNUM) = ZMOY2(JZ,JNUM) + RMOY2(JZ,JNUM,JTASK)

            IF (RMIN(JZ,JNUM,JTASK) .LT. ZMIN(JZ,JNUM)) THEN
              ZMIN(JZ,JNUM) = RMIN(JZ,JNUM,JTASK)
              ZLACE(JZ,1,JNUM) = RPLACE(JZ,1,JNUM,JTASK)
              ZLACE(JZ,2,JNUM) = RPLACE(JZ,2,JNUM,JTASK)
            ENDIF

            IF (RMAX(JZ,JNUM,JTASK) .GT. ZMAX(JZ,JNUM)) THEN
              ZMAX(JZ,JNUM) = RMAX(JZ,JNUM,JTASK)
              ZLACE(JZ,3,JNUM) = RPLACE(JZ,3,JNUM,JTASK)
              ZLACE(JZ,4,JNUM) = RPLACE(JZ,4,JNUM,JTASK)
            ENDIF
          ENDDO
        ENDDO
      ENDDO

! moyenne et ecart type + localisation en degres pour impression
      DO JNUM = 1 , JPNUMAX
!   si il y a eu des donnees ...
        IF (IPOIN(JNUM) .GT. 0) THEN
!DIR$ SHORTLOOP
          DO JZ = 1 , NBNIV(JNUM)
            ZMOY1(JZ,JNUM) = ZMOY1(JZ,JNUM) / IPOIN(JNUM)
            ZMOY2(JZ,JNUM) =
     &       SQRT(MAX(ZMOY2(JZ,JNUM)/IPOIN(JNUM)-ZMOY1(JZ,JNUM)**2,0.))
            ZLACE(JZ,1,JNUM) = ZLACE(JZ,1,JNUM) * RDEGREES
            ZLACE(JZ,2,JNUM) = ZLACE(JZ,2,JNUM) * RDEGREES
            ZLACE(JZ,3,JNUM) = ZLACE(JZ,3,JNUM) * RDEGREES
            ZLACE(JZ,4,JNUM) = ZLACE(JZ,4,JNUM) * RDEGREES
          ENDDO
        ENDIF
      ENDDO

!**---------------------------------------------------------------------
!**  - 3 - Impressions.
!**        -----------
!**

      DO JNUM = 1 , JPNUMAX
!   si il y a des niveaux demandes ...
        IF (NBNIV(JNUM) .GT. 0) THEN
          WRITE (NULOUT,901) CNAME(JNUM), IPOIN(JNUM)
!    si il y a eu des donnees ...
          IF (IPOIN(JNUM) .NE. 0) THEN
            WRITE (NULOUT,902)
!DIR$ SHORTLOOP
            DO JZ = 1 , NBNIV(JNUM)
              WRITE(NULOUT,903) JZ, ZMOY1(JZ,JNUM), ZMOY2(JZ,JNUM),
     &         ZMIN(JZ,JNUM), ZLACE(JZ,1,JNUM), ZLACE(JZ,2,JNUM),
     &         ZMAX(JZ,JNUM), ZLACE(JZ,3,JNUM), ZLACE(JZ,4,JNUM)
            ENDDO
            WRITE (NULOUT,904)
          ENDIF
        ENDIF
      ENDDO

!**---------------------------------------------------------------------

 901  FORMAT(/,' Renseignements fournis par CAIDGU pour le champ ',
     &       A16,' sur ',I6, ' points')
 902  FORMAT('  ----------------------------------------------',
     &       '------------------------------------------------',/,
     &       ' | niv.     moyenne    ecart-type     minimum   ',
     &       '  lat.     lon.      maximum     lat.     lon.  |',/,
     &       '  ----------------------------------------------',
     &       '------------------------------------------------')
 903  FORMAT(' |  ',I2,'  | ',E10.4,' | ',E10.4,' | ',E10.4,' | ',
     &       F6.2,' | ',F6.2,' | ',E10.4,' | ',F6.2,' | ',F6.2,' |')
 904  FORMAT('  ----------------------------------------------',
     &       '------------------------------------------------')

      RETURN
      END SUBROUTINE CAIDGU
