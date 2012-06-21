      SUBROUTINE CACDGU(KTASK,CDVAR,KNUM,PCHAMP,KPROMA,KLEN,KZD,KZF,
     &                  PGELAM,PGELAT)
!****-------------------------------------------------------------------
!****   CACDGU : Calcul des elements pour les moyennes, ecart-types
!****   ------     et extrema.
!****
!****   Auteur :      V.Casse   03/93
!****-------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE QAPDGU   , ONLY : JPNUMAX  ,NBPOINT  ,RMOY1    ,RMOY2    ,
     &            RMIN     ,RMAX     ,RPLACE   ,NBNIV    ,CNAME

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

      INTEGER   KTASK, KNUM, KPROMA, KLEN, KZF, KZD, JX, JZ
      REAL      PCHAMP(KPROMA,*),PGELAM(KLEN),PGELAT(KLEN)
      CHARACTER CDVAR*16

!**---------------------------------------------------------------------
!**  1.  Verification coherence.
!**      ----------------------

      IF ( KNUM.LT.0 .OR. KNUM.GT.JPNUMAX ) THEN
        WRITE(NULOUT,*) 'PB sur KNUM dans CACDGU',CDVAR,KNUM,KTASK,CNAME
        CALL ABOR1 ('erreur sur KNUM')
      ENDIF

      IF ( CDVAR.NE.CNAME(KNUM) ) THEN
        WRITE(NULOUT,*) 'KNUM, KTASK, CDVAR .NE. CNAME(KNUM) : ',
     &                  KNUM, KTASK, CDVAR, CNAME
        CALL ABOR1 ('appel incoherent a CACDGU')
      ENDIF

      IF ( KZF-KZD+1.NE.NBNIV(KNUM) ) THEN
        WRITE(NULOUT,*) 'KZF-KZD+1 .NE. NBNIV(KNUM) : ',
     &                  KZD, KZF, KNUM, NBNIV
        CALL ABOR1 ('appel incoherent a CACDGU')
      ENDIF

!**---------------------------------------------------------------------
!**  2.  Calcul des elements statistiques.
!**      --------------------------------

      DO JX = 1 , KLEN
        NBPOINT(KNUM,KTASK) = NBPOINT(KNUM,KTASK) + 1
      ENDDO

      DO JZ = KZD , KZF
        IZ = JZ-KZD+1
        DO JX = 1 , KLEN
          RMOY1(IZ,KNUM,KTASK) = RMOY1(IZ,KNUM,KTASK) + PCHAMP(JX,JZ)
          RMOY2(IZ,KNUM,KTASK) =
     &         RMOY2(IZ,KNUM,KTASK) + PCHAMP(JX,JZ)**2
          IF ( PCHAMP(JX,JZ).LT.RMIN(IZ,KNUM,KTASK) ) THEN
            RMIN(IZ,KNUM,KTASK) = PCHAMP(JX,JZ)
            RPLACE(IZ,1,KNUM,KTASK) = PGELAT(JX)
            RPLACE(IZ,2,KNUM,KTASK) = PGELAM(JX)
          ENDIF
          IF ( PCHAMP(JX,JZ).GT.RMAX(IZ,KNUM,KTASK) ) THEN
            RMAX(IZ,KNUM,KTASK) = PCHAMP(JX,JZ)
            RPLACE(IZ,3,KNUM,KTASK) = PGELAT(JX)
            RPLACE(IZ,4,KNUM,KTASK) = PGELAM(JX)
          ENDIF
        ENDDO
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CACDGU
