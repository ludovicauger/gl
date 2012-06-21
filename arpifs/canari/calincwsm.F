      SUBROUTINE CALINCWSM
!****--------------------------------------------------------------------------
!****   CALINCWSM : LECTURE DES INCREMENTS DE CONTENU EN EAU DU SOL
!****   ---------   
!****   Auteur :       D. GIARD 09/96
!****--------------------------------------------------------------------------

!  BUT : LECTURE DES INCREMENTS PRECEDENTS DE CONTENU EN EAU DU SOL
!  ---   

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMME APPELE :  CHIEN et routines d'utilisation des fichiers LFI
!  ---------------------

!  MODIFICATIONS :
!  -------------
!     E. BAZILE  01/97  Lecture du biais moyen de temperature et d'humidite
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LRPOLE   ,LELAM
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMOP    , ONLY : CNMCA
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU
      USE QACVEG   , ONLY : CINCW    ,RINCW    ,RBIAT    ,RBIAH    ,
     &            NLISSEW

      IMPLICIT LOGICAL (L)


      INTEGER IDATEF(11)
      CHARACTER CLNOMF*16,CLSUFF*4,CLNOM*12,CLMESS(3)*40
      REAL ZREAL(NDLON*(NDGL+2))

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------

      IREP = 0
      IARP = 3
      ILEN = 0
      IPOS = 0
      IUNIT= 64 

      LLFILE=.FALSE.
      LLPOLE=.FALSE.

      CLNOMF='ICMSH'//CNMEXP(1:4)//'LISSE  '
      CLSUFF=CINCW(1)(1:4)
      CLMESS(1)=' CHAMP 1 MANQUANT - PAS DE LISSAGE'
      CLMESS(2)=' CHAMP 2 MANQUANT - PAS DE LISSAGE'
      CLMESS(3)=' CHAMP 3 MANQUANT - PAS DE LISSAGE'

!**----------------------------------------------------------------------------
!**   2.    Ouverture du fichier.
!**         --------------------

!*    2.1.  Ouverture du fichier 

      WRITE(NULOUT,*) ' LISSAGE DES INCREMENTS DE CONTENU EN EAU DU SOL'
      INQUIRE(FILE=CLNOMF,EXIST=LLFILE)
      IF ( .NOT. LLFILE ) THEN
        WRITE(NULOUT,*) ' FICHIER D INCREMENTS ABSENT - PAS DE LISSAGE'
        RETURN
      ENDIF
      WRITE(NULOUT,*) ' OUVERTURE DU FICHIER D INCREMENTS'
 
!   dans le cas Aladin on lit le fichier avec CNMCA='CADRE ISBA'
 
      IF (LELAM) THEN
        CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.TRUE.,1,
     &              IARP,IARI,'CADRE ISBA      ')
      ELSE
        CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.TRUE.,1,
     &              IARP,IARI,CNMCA)
      ENDIF

!*    2.2.  Test de la geometrie 

      IF ( .NOT.LELAM )  THEN
        CALL CHIEN(CNMCA,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGL,NDLON,
     &             NLOEN,NMEN,ZGAUSS,NHTYP,NFLEV,VP00,VALH,VBH,LRPOLE,
     &             NQUAD,-1,NDGSA,NDGEN,1.E-7,LLPOLE,NULOUT)
      ELSE
        CALL CCHIEN('CADRE ISBA      ',IUNIT,-1)
        LLPOLE= .FALSE.
      ENDIF

      IF ( LLPOLE ) THEN
        WRITE(NULOUT,*) ' POINTS AUX POLES PRESENTS DANS LE FICHIER '
      ELSE
        WRITE(NULOUT,*) ' POINTS AUX POLES ABSENTS DANS LE FICHIER !'
      ENDIF

!*    2.3.  Test date

      CALL FADIES(IREP,IUNIT,IDATEF)
      IDATF = IDATEF(1)*10000 + IDATEF(2)*100 + IDATEF(3)
      IRESF = IDATEF(4)*100 + IDATEF(5)
      WRITE(NULOUT,*) '  DATE INCREMENTS : ',IDATF
      WRITE(NULOUT,*) '  DATE ANALYSE    : ',NDATGU
      WRITE(NULOUT,*) '  RESEAU INCREMENTS : ',IRESF
      WRITE(NULOUT,*) '  RESEAU ANALYSE    : ',NRESGU
      IF ( IDATF.NE.NDATGU .OR. IRESF.NE.NRESGU ) THEN
        WRITE(NULOUT,*) ' DATE DES INCREMENTS ERRONEE : PAS DE LISSAGE'
        RETURN  
      ENDIF 

!**----------------------------------------------------------------------------
!**   3.    Lecture des increments.
!**         ----------------------

      WRITE(NULOUT,*) ' LECTURE DES INCREMENTS DE CONTENU EN EAU DU SOL'
      NLISSEW=0

      DO J = 1 , 3
        CALL LFINFO(IREP,IUNIT,CINCW(J),ILEN,IPOS)
        IF ( ILEN.GT.0 ) THEN

          NLISSEW= NLISSEW + 1
          CALL FACILE(IREP,IUNIT,CLSUFF,0,CINCW(J)(5:16),ZREAL,.FALSE.)

          INDX=0
          IF ( LLPOLE ) THEN
            DO JLON = 1 , NLOEN(1)
              RINCW(JLON,0,J)=ZREAL(JLON)
            ENDDO
            INDX=NLOEN(1)
          ENDIF

          DO JGL = 1 , NDGL
            DO JLON = 1 , NLOEN(JGL)
              RINCW(JLON,JGL,J)=ZREAL(INDX+JLON)
            ENDDO
            INDX=INDX + NLOEN(JGL)
          ENDDO

          IF ( LLPOLE ) THEN
            DO JLON = 1 , NLOEN(NDGL)
              RINCW(JLON,NDGL+1,J)=ZREAL(INDX+JLON)
            ENDDO
          ENDIF

        ELSE
          WRITE(NULOUT,*) CLMESS(J)
          RETURN
        ENDIF
      ENDDO

!**----------------------------------------------------------------------------
!**   4.    Lecture de l'increment moyen de temperature
!**         -------------------------------------------

      WRITE(NULOUT,*) ' LECTURE DE INCREMENT MOYEN DE T2M'

      CLSUFF='SURF'
      CLNOM='INC.TEMPERAT'
      CLNOMF='SURFINC.TEMPERAT'
      CALL LFINFO(IREP,IUNIT,CLNOMF,ILEN,IPOS)
      IF ( ILEN.GT.0 ) THEN

        CALL FACILE(IREP,IUNIT,CLSUFF,0,CLNOM,ZREAL,.FALSE.)

        INDX=0
        IF ( LLPOLE ) THEN
          DO JLON = 1 , NLOEN(1)
            RBIAT(JLON,0)=ZREAL(JLON)
          ENDDO
          INDX=NLOEN(1)
        ENDIF

        DO JGL = 1 , NDGL
          DO JLON = 1 , NLOEN(JGL)
            RBIAT(JLON,JGL)=ZREAL(INDX+JLON)
          ENDDO
          INDX=INDX + NLOEN(JGL)
        ENDDO

        IF ( LLPOLE ) THEN
          DO JLON = 1 , NLOEN(NDGL)
            RBIAT(JLON,NDGL+1)=ZREAL(INDX+JLON)
          ENDDO
        ENDIF

      ELSE
        WRITE(NULOUT,*) 'PAS INCREMENT DE TEMPERATURE'
        RETURN
      ENDIF

!**----------------------------------------------------------------------------
!**   4.    Lecture de l'increment moyen d'humidite
!**         -------------------------------------------

      WRITE(NULOUT,*) ' LECTURE DE INCREMENT MOYEN DE Hu2M'

      CLSUFF='SURF'
      CLNOM='INC.HUMIDITE'
      CLNOMF='SURFINC.HUMIDITE'
      CALL LFINFO(IREP,IUNIT,CLNOMF,ILEN,IPOS)
      IF ( ILEN.GT.0 ) THEN

        CALL FACILE(IREP,IUNIT,CLSUFF,0,CLNOM,ZREAL,.FALSE.)

        INDX=0
        IF ( LLPOLE ) THEN
          DO JLON = 1 , NLOEN(1)
            RBIAH(JLON,0)=ZREAL(JLON)
          ENDDO
          INDX=NLOEN(1)
        ENDIF

        DO JGL = 1 , NDGL
          DO JLON = 1 , NLOEN(JGL)
            RBIAH(JLON,JGL)=ZREAL(INDX+JLON)
          ENDDO
          INDX=INDX + NLOEN(JGL)
        ENDDO

        IF ( LLPOLE ) THEN
          DO JLON = 1 , NLOEN(NDGL)
            RBIAH(JLON,NDGL+1)=ZREAL(INDX+JLON)
          ENDDO
        ENDIF

      ELSE
        WRITE(NULOUT,*) 'PAS INCREMENT D HUMIDITE'
        RETURN
      ENDIF

!**----------------------------------------------------------------------------
      CALL FAIRME(IREP,IUNIT,'UNKNOWN')

      RETURN
      END SUBROUTINE CALINCWSM
