      SUBROUTINE CALHIS (LDACT)
!****--------------------------------------------------------------------------
!**** DK CALHIS : LECTURE/ECRITURE DU CHAMP D'INCREMENT D'HUMIDITE A 2 METRES
!****    ------   
!****  Auteur :       F. TAILLEFER  10/95
!****--------------------------------------------------------------------------
!  BUT : LECTURE OU ECRITURE DU CHAMP D'INCREMENT D'HUMIDITE A 2 METRES  
!  ---   UTILISE POUR SIMULER UN RAPPEL DIURNE SUR LE RESERVOIR DE SURFACE.

!        ON LIT SI LDACT=.TRUE. ET ON ECRIT SI LDACT=.FALSE.

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMME APPELE :  routines d'utilisation des fichiers LFI
!  ---------------------

!  ARGUMENT D'ENTREE :
!  -----------------
!     Explicite :  LDACT : option de traitement choisi

!  ARGUMENT DE SORTIE : aucun
!  ------------------
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMGEM   , ONLY : NLOEN
      USE YOMLUN   , ONLY : NULOUT   ,NULASE   ,NULASS
      USE QAGPSF   , ONLY : RH2HIS

      IMPLICIT LOGICAL (L)


      REAL    ZH2HIS(NDLON*NDGL)
      CHARACTER *4 CLPREF, CLSUFF*12

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------
!**

      IREP=0
      CLPREF='CLS '
      CLSUFF='INCR.HUMI2M '
      INIV=0
      INDEX=0

!**----------------------------------------------------------------------------
!**   2.    Lecture du champ d'increment.
!**         ----------------------------
!**

      IF ( LDACT ) THEN

        CALL FACILE(IREP,NULASE,CLPREF,INIV,CLSUFF,ZH2HIS,.FALSE.)

        DO JGL = 1 , NDGL
          DO JLON = 1 , NLOEN(JGL)
            INDEX=INDEX+1
            RH2HIS(JLON,JGL)=ZH2HIS(INDEX)
          ENDDO
        ENDDO

        WRITE(NULOUT,'(''   lecture increments Hu2m terminee'',/)')

!**----------------------------------------------------------------------------
!**   3.    Ecriture du champ d'increment.
!**         -----------------------------
!**

      ELSE

        DO JGL = 1 , NDGL
          DO JLON = 1 , NLOEN(JGL)
            INDEX=INDEX+1
            ZH2HIS(INDEX)=RH2HIS(JLON,JGL)
          ENDDO
        ENDDO

        CALL FAIENC(IREP,NULASS,CLPREF,INIV,CLSUFF,ZH2HIS,.FALSE.)

        WRITE(NULOUT,'(/,'' --> alimentation par increments Hu2m'')')

      ENDIF

!**----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALHIS
