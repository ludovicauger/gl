      SUBROUTINE CACDGU(KTASK, CDVAR, KNUM, PCHAMP, KPROMA, KTAB,
     &                  KXD, KXF, KYD, KYF, KZD, KZF)
!****-------------------------------------------------------------------
!****  DK CACDGU : Calcul des elements pour les moyennes, ecart-types
!****     ------     et extrema.
!****
!****   Auteur :      V.Casse   03/93
!****-------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE QAPDGU   , ONLY : JPNUMAX  ,NBPOINT  ,RMOY1    ,RMOY2    ,
     &            RMIN     ,RMAX     ,RPLACE   ,NBNIV    ,CNAME
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMGC    , ONLY : GELAM    ,GELAT

#ifdef DOC
!*** But : Calcul des elements pour les moyennes, ecart-types et extrema
!*** ---
!*** Arguments d'entree   :
!*** ------------------
!*** Arguments de sortie  :
!*** -------------------
!*** Sous-programme amont :  CAPOTX - CACSTS
!*** --------------------
!*** Sous-programmes aval :
!*** --------------------
!*** COMMON utilises      :  QAPDGU
!*** ---------------
!*** Algorithme : on calcule les elements par taches pour
!*** ----------   la moyenne et le calcul de l'ecart-type ainsi que la
!***              determination des extrema
!****-------------------------------------------------------------------
#endif


      INTEGER   KTASK, KNUM
      INTEGER   KPROMA, KTAB(*), KXD, KYD, KZD, KXF, KYF, KZF
      CHARACTER CDVAR*16
      REAL      PCHAMP(KPROMA,*)
      INTEGER JX, JY, JZ

!**---------------------------------------------------------------------
!**  1.  Verification coherence.
!**      ----------------------
!**

      IF ( KNUM.LT.0 .OR. KNUM.GT.JPNUMAX ) THEN
        WRITE(NULOUT,*) 'PB sur KNUM dans CACDGU',
     &   CDVAR, KNUM, KTASK, CNAME
        CALL ABOR1 ('erreur sur KNUM')
      ENDIF

      IF (CDVAR .NE. CNAME(KNUM)) THEN
        WRITE(NULOUT,*) 'KNUM, KTASK, CDVAR .NE. CNAME(KNUM) : ',
     &   KNUM, KTASK, CDVAR, CNAME
        CALL ABOR1 ('appel incoherent a CACDGU')
      ENDIF

      IF (KZF-KZD+1 .NE. NBNIV(KNUM)) THEN
        WRITE(NULOUT,*) 'KZF-KZD+1 .NE. NBNIV(KNUM) : ',
     &   KZD, KZF, KNUM, NBNIV
        CALL ABOR1 ('appel incoherent a CACDGU')
      ENDIF

!**---------------------------------------------------------------------
!**  2.  Calcul des elements statistiques.
!**      --------------------------------
!**

      DO JY = KYD , KYF
        DO JX = KXD , MIN(KXF,NLOEN(JY))
          NBPOINT(KNUM,KTASK) = NBPOINT(KNUM,KTASK) + 1
        ENDDO
      ENDDO

      DO JZ = KZD , KZF
        IZ = JZ-KZD+1
        DO JY = KYD , KYF
          DO JX = KXD , MIN(KXF,NLOEN(JY))
            IPROMA = KTAB(JY) + JX

            RMOY1(IZ,KNUM,KTASK) =
     &           RMOY1(IZ,KNUM,KTASK) + PCHAMP(IPROMA,JZ)
            RMOY2(IZ,KNUM,KTASK) =
     &           RMOY2(IZ,KNUM,KTASK) + PCHAMP(IPROMA,JZ)**2

            IF ( PCHAMP(IPROMA,JZ).LT.RMIN(IZ,KNUM,KTASK) ) THEN
              RMIN(IZ,KNUM,KTASK) = PCHAMP(IPROMA,JZ)
              RPLACE(IZ,1,KNUM,KTASK) = GELAT(JX+NSTAGP(JY))
              RPLACE(IZ,2,KNUM,KTASK) = GELAM(JX+NSTAGP(JY))
            ENDIF

            IF ( PCHAMP(IPROMA,JZ).GT.RMAX(IZ,KNUM,KTASK) ) THEN
              RMAX(IZ,KNUM,KTASK) = PCHAMP(IPROMA,JZ)
              RPLACE(IZ,3,KNUM,KTASK) = GELAT(JX+NSTAGP(JY))
              RPLACE(IZ,4,KNUM,KTASK) = GELAM(JX+NSTAGP(JY))
            ENDIF
          ENDDO
        ENDDO
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CACDGU
