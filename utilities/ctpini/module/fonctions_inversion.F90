MODULE FONCTIONS_INVERSION

  ! ***********************************************************************************************
  !                                DOCUMENTATION
  ! *********************************************************************************************** 

  ! <date>25/11/03</date>
  ! <author>F.Crepin</author>
  ! Modifiee le 27/01/05 par K.Maynard
  
  ! Compilation : utiliser GMKPACK

  ! Objet : <subject> Contient les fonctions necessaires a l'inversion du tourbillon potentiel selon la methode
  ! presentee dans l'article <<Ertel potential vorticity inversion under a general "implicit balance">>
  ! Philippe Arbogast, QJRMS 2002,127.</subject>

  ! La subroutine realisant l'inversion en QG est qginv. Les variables utilisees dans cette routine
  ! represente des anomalies. ZPVO represente notamment PVold-PVnew, d'ou une multiplication des 
  ! anomalies de conditions limites avant et apres qginv pour garder une coherence entre les anomalies.
  ! Par ailleurs dans cette subroutine, par rapport a l'article, PPHI represente :
  ! PPHII= -geopotentiel/(f0*Stabilite). Et un changement de variable sur le tourbillon potentiel
  ! est applique avant l'appel a qginv qui transforme PV en PV/(g*f0**2). A ces changements de variables
  ! pres on retrouve les equations presentes dans l'article.

  ! ***********************************************************************************************
  !                                FIN DE DOCUMENTATION
  ! ***********************************************************************************************

  USE CONSTANTES
  USE FONCTIONS_TFL
  USE FONCTIONS_DONNEES
  USE PARKIND1, ONLY : JPIM, JPRB


  IMPLICIT NONE

CONTAINS

  ! ***********************************************************************************************
  !                      SUBROUTINE CALSTAB : calcul de la stabilite moyenne
  ! ***********************************************************************************************

  SUBROUTINE CALSTAB(NFLEVL,ZSTAM,ZT,ZTHETA,ZPRE,PLONG,PLATI,NLOEN,LVERBOSE)
    ! arguments de la subroutine
    INTEGER, INTENT(IN) :: NFLEVL
    REAL(KIND=JPRB),  DIMENSION(0:NFLEVL), INTENT(INOUT) :: ZSTAM
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(IN)  :: ZT
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(OUT) :: ZTHETA
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(IN)  :: ZPRE
    REAL(KIND=JPRB),  DIMENSION(:,:),   INTENT(IN)  :: PLONG,PLATI
    INTEGER, DIMENSION(:),     INTENT(IN)  :: NLOEN
    LOGICAL,                   INTENT(IN)  :: LVERBOSE


    ! variables locales
    INTEGER(KIND=JPIM) :: JLEV,JLON,JGL,INOMBR
    REAL(KIND=JPRB), DIMENSION(NFLEVL) :: ZTMO,ZPMO
    ! coordonnees de calcul
    REAL(KIND=JPRB) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv
    REAL(KIND=JPRB) :: latmin_calc,latmax_calc,lonmin_calc,lonmax_calc
    ! lecture des coordonnees de calcul
    CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv, &
     & lonmin_surv,lonmax_surv,latmin_calc,latmax_calc,lonmin_calc,lonmax_calc)
    WRITE(81,*) 'size(NLOEN)=',size(NLOEN)
    WRITE(81,*) 'NLOEN=',NLOEN
    ! calcul de theta
    DO JLEV=1,NFLEVL  
! ON ENLEVE POUR PORTAGE BULL     DO JGL=1,SIZE(NLOEN)
       DO JGL=1,SIZE(PLONG,2)
          DO JLON=1,NLOEN(JGL)
             ZTHETA(JLON,JGL,JLEV)=ZT(JLON,JGL,JLEV)*(ZPRE(JLON,JGL,JLEV)*ZUSRATM)**(-RKAPPA)
          ENDDO
       ENDDO
    ENDDO
    ! calcul de theta moyenne et pression moyenne
    ZTMO(:)=0._JPRB
    ZPMO(:)=0._JPRB
    DO JLEV=1,NFLEVL
       INOMBR=0
! ON ENLEVE POUR PORTAGE BULL       DO JGL=1,SIZE(NLOEN)
         DO JGL=1,SIZE(PLONG,2)
          DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) < latmax_calc) THEN
               IF(PLATI(JLON,JGL) > latmin_calc) THEN
                 IF(PLONG(JLON,JGL) < lonmax_calc) THEN
                   IF(PLONG(JLON,JGL) > lonmin_calc) THEN
                         INOMBR=INOMBR+1
                         ZTMO(JLEV)=ZTMO(JLEV)+ ZTHETA(JLON,JGL,JLEV)
                         ZPMO(JLEV)=ZPMO(JLEV)+ ZPRE  (JLON,JGL,JLEV)
                   ENDIF
                 ENDIF
               ENDIF
             ENDIF
       ENDDO
       ENDDO
       ZTMO(JLEV)=ZTMO(JLEV)/FLOAT(INOMBR)  
       ZPMO(JLEV)=ZPMO(JLEV)/FLOAT(INOMBR)
    ENDDO
    ! calcul de la stabilite moyenne par niveau
    DO JLEV=2,NFLEVL - 1
       ZSTAM(JLEV)=( ZTMO(JLEV-1)-ZTMO(JLEV+1) )/&
            &(ZPMO(JLEV-1)-ZPMO(JLEV+1))
!!        ZSTAM(JLEV)=0.
    ENDDO
    ! aux bord on reproduit les couches adjacentes
    ZSTAM(1)=ZSTAM(2)
    ZSTAM(NFLEVL)=ZSTAM(NFLEVL-1)
    ! affichage pour controle
    IF (LVERBOSE) THEN
       WRITE(81,*) 'NOUVELLE STABILITE',ZSTAM
       WRITE(81,*) 'TEMPE MOYENNE     ',ZTMO
       WRITE(81,*) 'PRESSION MOYENNE  ',ZPMO
    ENDIF
    RETURN
  END SUBROUTINE CALSTAB

  ! ***********************************************************************************************
  !                      SUBROUTINE TLIMIT2 : lecture de la nouvelle condition aux limites 
  ! ***********************************************************************************************

  SUBROUTINE TLIMIT2(NFLEVL,ILIMIT,ZCOEF,ZPRE,ZPMER,RANCIEN,RANO,PLONG,PLATI,NLOEN,LVERBOSE)
    ! arguments de la subroutine
    INTEGER(KIND=JPIM), INTENT(IN)  :: ILIMIT                      ! type de limite a lire
    INTEGER, INTENT(IN) :: NFLEVL
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(IN)  :: RANCIEN     ! valeurs anciennes grille modele : fournies
    REAL(KIND=JPRB),  DIMENSION(:,:),   INTENT(OUT) :: RANO        ! valeurs nouvelles a 850hPa : creees
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(IN)  :: ZPRE
    REAL(KIND=JPRB),  DIMENSION(:,:),   INTENT(IN)  :: PLONG,PLATI
    INTEGER, DIMENSION(:),     INTENT(IN)  :: NLOEN
    REAL(KIND=JPRB)                  , INTENT(IN)    :: ZCOEF
    REAL(KIND=JPRB),  DIMENSION(:,:), INTENT(IN)    :: ZPMER
    LOGICAL,                   INTENT(IN)  :: LVERBOSE
    ! variables locales
    REAL(KIND=JPRB),  DIMENSION(SIZE(RANCIEN,1),SIZE(RANCIEN,2)) :: RNOUVO ! valeurs nouvelles : lues
    REAL(KIND=JPRB),  DIMENSION(SIZE(RANCIEN,1),SIZE(RANCIEN,2)) :: RNOUVO1
    REAL(KIND=JPRB),  DIMENSION(SIZE(RANCIEN,1),SIZE(RANCIEN,2)) :: RNOUVO2
    REAL(KIND=JPRB),  DIMENSION(SIZE(RANCIEN,1),SIZE(RANCIEN,2)) :: ROLDO ! valeurs anciennes lues
    REAL(KIND=JPRB),  DIMENSION(SIZE(RANCIEN,1),SIZE(RANCIEN,2)) :: RANCIEN850 ! valeurs interpolees a 850hPa
    REAL(KIND=JPRB) :: RMAXVAL             ! anomalie maximale acceptable
    CHARACTER(LEN=10) :: CFILE    ! fichier de geopoints APRES
    CHARACTER(LEN=10) :: CFILE1   ! fichier de g\351opoints AVANT
    ! compteurs de boucle
    INTEGER(KIND=JPIM) :: J,JLON,JGL,JLEV
    ! valeurs temporaires
    REAL(KIND=JPRB) :: ral,rbl
    ! coefficients d'interpolation
    REAL(KIND=JPRB) :: ZALFA,ZBETA
    ! coordonnees de calcul
    REAL(KIND=JPRB) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv

    ! lecture des coordonnees de calcul
    CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv)
    ! initialisations
    RNOUVO(:,:) = 0._JPRB
    RNOUVO1(:,:) = 0._JPRB
    RNOUVO2(:,:) = 0._JPRB
    ROLDO(:,:) = 0._JPRB
    RANCIEN850(:,:) = 0._JPRB
    RANO(:,:)=0._JPRB
    ! on ramene le champ fourni a 850hPa
    ! lecture de la condition limite pour la zone consideree
    IF( ILIMIT == 1 ) THEN
! ON ENLEVE POUR PORTAGE    DO JGL=1,SIZE(NLOEN)
    DO JGL=1,SIZE(PLONG,2)
       DO JLON=1,NLOEN(JGL)
          IF(PLATI(JLON,JGL) >= latmin)THEN
            IF(PLATI(JLON,JGL) <= latmax)THEN
              IF(PLONG(JLON,JGL) >= lonmin) THEN
                IF(PLONG(JLON,JGL) <= lonmax) THEN
                  DO JLEV=SIZE(RANCIEN,3),2,-1
                     IF (ZPRE(JLON,JGL,JLEV).GE.85000.AND.ZPRE(JLON,JGL,JLEV-1).LE.85000) THEN
                     ZALFA=(ZPRE(JLON,JGL,JLEV-1)-85000)/(ZPRE(JLON,JGL,JLEV-1)-ZPRE(JLON,JGL,JLEV))
                     ZBETA=1.0-ZALFA
                     RANCIEN850(JLON,JGL)=ZALFA*RANCIEN(JLON,JGL,JLEV)+ZBETA*RANCIEN(JLON,JGL,JLEV-1)
                     IF (RANCIEN850(JLON,JGL).LE.0.) THEN
                     WRITE(81,*)'ZALFA,ZBETA,RANCIEN(JLON,JGL,JLEV),RANCIEN(JLON,JGL,JLEV-1),JLON,JGL,JLEV=',ZALFA,ZBETA, &
                   & RANCIEN(JLON,JGL,JLEV),RANCIEN(JLON,JGL,JLEV-1),JLON,JGL,JLEV
                     ENDIF

                     IF(PLATI(JLON,JGL) >= latmin_surv)THEN
      	               IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                         IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                           IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                           WRITE(81,*) PLATI(JLON,JGL),PLONG(JLON,JGL),RANCIEN850(JLON,JGL),JLEV,RANCIEN(JLON,JGL,JLEV), &
                         & RANCIEN(JLON,JGL,JLEV-1),ZPRE(JLON,JGL,JLEV),ZPRE(JLON,JGL,JLEV-1)
                           ENDIF
                         ENDIF
                       ENDIF
                     ENDIF
                     ENDIF
                  ENDDO
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDDO
      ENDDO
    ELSE

! ON ENLEVE POUR PORTAGE         DO JGL=1,SIZE(NLOEN)
      DO JGL=1,SIZE(PLONG,2)
         DO JLON=1,NLOEN(JGL)
            IF(PLATI(JLON,JGL) >= latmin)THEN
              IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                  IF(PLONG(JLON,JGL) <= lonmax) THEN
                     RANCIEN850(JLON,JGL)=ZPMER(JLON,JGL)
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
         ENDDO
      ENDDO
    ENDIF

! ON ENLEVE POUR PORTAGE    DO JGL=1,SIZE(NLOEN)
    DO JGL=1,SIZE(PLONG,2)
       DO JLON=1,NLOEN(JGL)

          IF (RANCIEN850(JLON,JGL).LE.0.) THEN
             IF (ZPRE(JLON,JGL,NFLEVL).LE.85000.) THEN
                IF( ILIMIT == 1 ) THEN
                  RANCIEN850(JLON,JGL)=RANCIEN(JLON,JGL,NFLEVL)+0.6/100*(-ZPRE(JLON,JGL,NFLEVL)+85000.)/9.81/1.3
                ELSE
                  RANCIEN850(JLON,JGL)=RANCIEN(JLON,JGL,NFLEVL)-(-ZPRE(JLON,JGL,NFLEVL)+85000.)/1.3
                ENDIF
             ENDIF
          ENDIF

       ENDDO
    ENDDO

    ! preparation selon la condition limite
    IF( ILIMIT == 1 ) THEN
       ! on a une condition en bas en temperature
       CFILE="TAPRES.geo"
       CFILE1="TAVANT.geo"
       RMAXVAL=10.0_JPRB
    ELSEIF (ILIMIT == 0 ) THEN
       ! on a une condition en bas en geopotentiel
       CFILE="PAPRES.geo"
       CFILE1="PAVANT.geo"
       RMAXVAL=10000.0_JPRB
    ELSE
       WRITE(81,*) "ERREUR : INDICE DE CONDITION AU LIMITE INCORRECT!"
    ENDIF
    ! ouverture des fichiers
    OPEN(unit=58,file=CFILE,form="FORMATTED")
    OPEN(unit=59,file=CFILE1,form="FORMATTED")
    ! lecture de l'entete
    DO J=1,3
       READ(58,*)
       READ(59,*)
    ENDDO
    ! lecture de la condition limite pour la zone consideree
! ON ENLEVE POUR PORTAGE    DO JGL=1,SIZE(NLOEN)
    DO JGL=1,SIZE(PLONG,2)
       !WRITE(81,*) "LAT min, max et consideree :", latmin,latmax,PLATI(1,JGL)
       DO JLON=1,NLOEN(JGL)
          IF(PLATI(JLON,JGL) >= latmin)THEN
            IF(PLATI(JLON,JGL) <= latmax)THEN
              IF(PLONG(JLON,JGL) >= lonmin) THEN
                IF(PLONG(JLON,JGL) <= lonmax) THEN
                ! lecture du champ original
                READ(58,*) ral,rbl,RNOUVO(JLON,JGL)
                READ(59,*) ral,rbl,ROLDO(JLON,JGL)
                IF (ZCOEF < 0) THEN
                   RNOUVO(JLON,JGL)=RANCIEN850(JLON,JGL)+(RNOUVO(JLON,JGL)-ROLDO(JLON,JGL))
                   IF(ABS(RNOUVO(JLON,JGL)-RANCIEN850(JLON,JGL)).LE.0.01) THEN
                      RNOUVO(JLON,JGL)=RANCIEN850(JLON,JGL)
                   ENDIF

                   RNOUVO1(JLON,JGL)=RANCIEN850(JLON,JGL)
                   RNOUVO2(JLON,JGL)=RNOUVO(JLON,JGL)-ROLDO(JLON,JGL)
                ENDIF
                ! calcul de la difference des deux etats
                IF( ILIMIT == 1 ) THEN
                  RANO(JLON,JGL)=RNOUVO(JLON,JGL)-RANCIEN850(JLON,JGL)
                ELSE
                  RANO(JLON,JGL)=0.568*(RNOUVO(JLON,JGL)-RANCIEN850(JLON,JGL))
                ENDIF
                ENDIF
              ENDIF
            ENDIF
          ENDIF
       ENDDO
    ENDDO
    ! fermeture des fichiers
    CLOSE(58)
    CLOSE(59)
    ! Ecriture du champ final pour la premiere iteration
    IF (ZCOEF < 0) THEN
       OPEN(unit=68,file=CFILE,form="FORMATTED",STATUS="OLD")
       WRITE(68,*)"#GEO"
       WRITE(68,*)"#FORMAT LLV"
       WRITE(68,*)"#DATA"
! ON ENLEVE POUR PORTAGE       DO JGL=1,SIZE(NLOEN)
       DO JGL=1,SIZE(PLONG,2)
          DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                 IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                   WRITE(68,*) PLONG(JLON,JGL),PLATI(JLON,JGL),RNOUVO(JLON,JGL)
                   ENDIF
                 ENDIF
               ENDIF
             ENDIF
          ENDDO
       ENDDO
       CLOSE(68)
       OPEN(unit=69,file="TANCIEN850.geo",form="FORMATTED")
       WRITE(69,*)"#GEO"
       WRITE(69,*)"#FORMAT LLV"
       WRITE(69,*)"#DATA"
! ON ENLEVE POUR PORTAGE        DO JGL=1,SIZE(NLOEN)
       DO JGL=1,SIZE(PLONG,2)
          DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                 IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                   WRITE(69,*) PLONG(JLON,JGL),PLATI(JLON,JGL),RNOUVO1(JLON,JGL)
                   ENDIF
                 ENDIF
               ENDIF
             ENDIF
          ENDDO
       ENDDO
       CLOSE(69)
       OPEN(unit=70,file="TANO.geo",form="FORMATTED")
       WRITE(70,*)"#GEO"
       WRITE(70,*)"#FORMAT LLV"
       WRITE(70,*)"#DATA"
! ON ENLEVE POUR PORTAGE        DO JGL=1,SIZE(NLOEN)
       DO JGL=1,SIZE(PLONG,2)
          DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                 IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                   WRITE(70,*) PLONG(JLON,JGL),PLATI(JLON,JGL),RNOUVO2(JLON,JGL)
                   ENDIF
                 ENDIF
               ENDIF
             ENDIF
          ENDDO
       ENDDO
       CLOSE(70)


    ENDIF
       


    ! correction des valeurs aberentes
    WHERE(ABS(RANO) > RMAXVAL) RANO=0._JPRB

    ! affichage des valeurs de tests
    IF (LVERBOSE) THEN
       WRITE(81,*) "PLATI PLONG RNOUVO RANCIEN850 RANO"
! ON ENLEVE POUR PORTAGE       DO JGL=1,SIZE(NLOEN)
       DO JGL=1,SIZE(PLONG,2)
          DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) >= latmin_surv)THEN
               IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                 IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                   IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                     WRITE(81,*) PLATI(JLON,JGL),PLONG(JLON,JGL),RNOUVO(JLON,JGL),RANCIEN850(JLON,JGL),RANO(JLON,JGL)
                   ENDIF
                 ENDIF
               ENDIF
             ENDIF
          ENDDO
       ENDDO
    ENDIF

    RETURN
  END SUBROUTINE TLIMIT2




  ! ****************************************************************************************
  !  SBROUTINE TLIMIT2_NM : lecture de la nouvelle condition aux limites aux niveaux modele
  ! *****************************************************************************************

  SUBROUTINE TLIMIT2_NM(ILIMIT,ZPRE,ZCOEF,RANCIEN,RANO,ZPMER,PLONG,PLATI,NLOEN,LVERBOSE)

    ! arguments de la subroutine
    INTEGER(KIND=JPIM), INTENT(IN)  :: ILIMIT                      ! type de limite \340 lire
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(IN)  :: RANCIEN     ! valeurs anciennes grille mod\350le : fournies
    REAL(KIND=JPRB),  DIMENSION(:,:),   INTENT(OUT) :: RANO        ! valeurs nouvelles \340 850hPa : cr\351\351es
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(IN)  :: ZPRE
    REAL(KIND=JPRB),  DIMENSION(:,:), INTENT(IN)    :: ZPMER
    REAL(KIND=JPRB),  DIMENSION(:,:),   INTENT(IN)  :: PLONG,PLATI
    REAL(KIND=JPRB)                  , INTENT(IN)    :: ZCOEF
    INTEGER, DIMENSION(:),     INTENT(IN)  :: NLOEN
    LOGICAL,                   INTENT(IN)  :: LVERBOSE

    ! variables locales
    REAL(KIND=JPRB),  DIMENSION(SIZE(RANCIEN,1),SIZE(RANCIEN,2)) :: RNOUVO ! valeurs nouvelles : lues
    REAL(KIND=JPRB),  DIMENSION(SIZE(RANCIEN,1),SIZE(RANCIEN,2)) :: ROLDO  ! valeurs anciennes lues
    REAL(KIND=JPRB),  DIMENSION(SIZE(RANCIEN,1),SIZE(RANCIEN,2)) :: RANCIEN38 ! valeurs lues sur le niveau NFLEVT=NFLEVL-23 
    REAL(KIND=JPRB) :: RMAXVAL             ! anomalie maximale acceptable
    CHARACTER(LEN=10) :: CFILE    ! fichier de g\351opoints
    CHARACTER(LEN=10) :: CFILE1   ! fichier de g\351opoints AVANT

    ! compteurs de boucle
    INTEGER(KIND=JPIM) :: J,JLON,JGL,JLEV,JLEV_850
    ! valeurs temporaires
    REAL(KIND=JPRB) :: ral,rbl
    ! coefficients d'interpolation
    REAL(KIND=JPRB) :: ZALFA,ZBETA
    ! coordonn\351es de calcul
    REAL(KIND=JPRB) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv
    

    ! lecture des coordonn\351es de calcul
    CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv)
    ! initialisations
    RNOUVO(:,:) = 0._JPRB
    ROLDO(:,:) = 0._JPRB
    RANCIEN38(:,:) = 0._JPRB
    RANO(:,:)=0._JPRB
    ! lecture de la condition limite sur le niveau NFLEVT pour la zone consid\351r\351e
    IF( ILIMIT == 1 ) THEN
    DO JGL=1,SIZE(NLOEN)
             DO JLON=1,NLOEN(JGL)
                DO JLEV=SIZE(RANCIEN,3)-3,2,-1
                 IF (ZPRE(JLON,JGL,JLEV).GE.85000.AND.ZPRE(JLON,JGL,JLEV-1).LE.85000) THEN
                 JLEV_850=JLEV
                 ENDIF
                ENDDO

               IF(PLATI(JLON,JGL) >= latmin)THEN
                IF(PLATI(JLON,JGL) <= latmax)THEN
                 IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                      RANCIEN38(JLON,JGL)=RANCIEN(JLON,JGL,JLEV_850)
                      WRITE(81,*) PLATI(JLON,JGL),PLONG(JLON,JGL),JLEV_850,RANCIEN38(JLON,JGL)
                   ENDIF
                 ENDIF
               ENDIF
             ENDIF
           ENDDO
    ENDDO
    ELSE
    DO JGL=1,SIZE(NLOEN)
           DO JLON=1,NLOEN(JGL)
              IF(PLATI(JLON,JGL) >= latmin)THEN
                IF(PLATI(JLON,JGL) <= latmax)THEN
                  IF(PLONG(JLON,JGL) >= lonmin) THEN
                    IF(PLONG(JLON,JGL) <= lonmax) THEN
                      RANCIEN38(JLON,JGL)=ZPMER(JLON,JGL)
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
           ENDDO
    ENDDO

    ENDIF

    ! pr\351paration selon la condition limite
    IF( ILIMIT == 1 ) THEN
       ! on a une condition en bas en temp\351rature
       CFILE="TAPRES.geo"
       CFILE1="TAVANT.geo"
       RMAXVAL=10.0_JPRB
    ELSEIF (ILIMIT == 0 ) THEN
       ! on a une condition en bas en g\351opotentiel
       CFILE="ZAPRES.geo"
       CFILE1="ZAVANT.geo"
 
       RMAXVAL=10000.0_JPRB
    ELSE
       WRITE(81,*) "ERREUR : INDICE DE CONDITION AU LIMITE INCORRECT!"
    ENDIF
    ! ouverture des fichiers
    OPEN(unit=58,file=CFILE,form="FORMATTED")
    OPEN(unit=59,file=CFILE1,form="FORMATTED")

    ! lecture de l'ent\352te
    DO J=1,3
       READ(58,*)
       READ(59,*)
    ENDDO
    ! lecture de la condition limite pour la zone consid\351r\351e
    DO JGL=1,SIZE(NLOEN)
       !WRITE(81,*) "LAT min, max et consid\351r\351e :", latmin,latmax,PLATI(1,JGL)
             DO JLON=1,NLOEN(JGL)
              IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                      ! lecture du champ original
                      READ(58,*) ral,rbl,RNOUVO(JLON,JGL)
                      READ(59,*) ral,rbl,ROLDO(JLON,JGL)
                      IF (ZCOEF < 0) THEN
                         RNOUVO(JLON,JGL)=RANCIEN38(JLON,JGL)+(RNOUVO(JLON,JGL)-ROLDO(JLON,JGL))
                         IF(ABS(RNOUVO(JLON,JGL)-RANCIEN38(JLON,JGL)).LE.0.01) THEN
                         RNOUVO(JLON,JGL)=RANCIEN38(JLON,JGL)
                         ENDIF
                      ENDIF
                      ! calcul de la diff\351rence des deux \351tats
                      IF( ILIMIT == 1 ) THEN
                        RANO(JLON,JGL)=RNOUVO(JLON,JGL)-RANCIEN38(JLON,JGL)
                      ELSE
                        RANO(JLON,JGL)=0.568*(RNOUVO(JLON,JGL)-RANCIEN38(JLON,JGL))
                      ENDIF
                   ENDIF
                ENDIF
          ENDIF
       ENDIF
    ENDDO
    ENDDO
    ! fermeture des fichiers
    CLOSE(58)
    CLOSE(59)
    ! correction des valeurs ab\351rentes
    WHERE(ABS(RANO) > RMAXVAL) RANO=0._JPRB


    ! affichage des valeurs de tests
    IF (LVERBOSE) THEN
       WRITE(81,*) "PLATI PLONG RNOUVO RANCIEN38 RANO"
       DO JGL=1,SIZE(NLOEN)
                DO JLON=1,NLOEN(JGL)
                   IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                    IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                     IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                      IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                         WRITE(81,*) PLATI(JLON,JGL),PLONG(JLON,JGL),RNOUVO(JLON,JGL),RANCIEN38(JLON,JGL),RANO(JLON,JGL)
                      ENDIF
                   ENDIF
             ENDIF
          ENDIF
       ENDDO
       ENDDO
    ENDIF

    RETURN
  END SUBROUTINE TLIMIT2_NM


  ! ***********************************************************************************************
  !                      SUBROUTINE TROPOTOT : calcul des anomalies de PV sur la verticale : methode "totale"
  ! ***********************************************************************************************

  SUBROUTINE TROPOTOT(NFLEVL,ZCOEF,ZTROPO_INIT,ZP,ZPVO,ZPVO0,PLONG,PLATI,NLOEN) 
    ! arguments de la subroutine
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(INOUT) :: ZPVO         ! PV modifie
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(INOUT) :: ZPVO0        ! anomalie de PV sur la verticale / situation avant et apres modif
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(IN)    :: ZP           ! hauteur de geopotentiel
    REAL(KIND=JPRB), DIMENSION(:,:),   INTENT(IN)    :: ZTROPO_INIT       ! hauteur de la tropopause initiale
    REAL(KIND=JPRB), DIMENSION(:,:),   INTENT(IN)    :: PLONG,PLATI
    INTEGER, DIMENSION(:),    INTENT(IN)    :: NLOEN
    INTEGER                 , INTENT(IN)    :: NFLEVL
    REAL(KIND=JPRB)                  , INTENT(IN)    :: ZCOEF
    ! variables locales
    REAL(KIND=JPRB), DIMENSION(SIZE(PLONG,1),SIZE(PLONG,2),NFLEVL) :: ZPVO_LOC      ! copie du PV en entree
    REAL(KIND=JPRB), DIMENSION(SIZE(PLONG,1),SIZE(PLONG,2))        :: REDTRO,ZTROPO ! hauteur de tropo avant et apres modification
    REAL,   DIMENSION(NMAX)                               :: ZCHAM         ! hauteur de geopotentiel lu en binaire
    REAL(KIND=JPRB), DIMENSION(NFLEVL,NFLEVL)                      :: ZCOV          ! covariances d'erreur de prevision
    INTEGER(KIND=JPIM), DIMENSION(NFLEVL,NFLEVL)                   :: ICOV
    INTEGER(KIND=JPIM) :: J,JLEV,JLON,JGL,JLEVOLD,JJLEV,JJJLEV,JLEVLAST,ILIT,IREPLIE,ICOMPT ! compteurs de boucles
    REAL(KIND=JPRB) ::  ZALFA,ZBETA,RTAMP,RLEV
    REAL(KIND=JPRB) :: ral,rbl   ! variables temporaires
    REAL(KIND=JPRB) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv    ! coordonnees de travail

    ! 0. INITIALISATIONS
    ! ------------------
    ! lecture des coordonnees de travail
    CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv)
    ! on initialise le ZPVO_LOC a ZPVO
    ZPVO_LOC(:,:,:)=ZPVO
    ZCOV(:,:)=0._JPRB
    ICOV(:,:)=0
    ZTROPO(:,:)=0._JPRB
    REDTRO(:,:)=0._JPRB
    ! lecture des covariances d'erreur
    IF(NFLEVL==27)THEN
       OPEN(unit=66,file="cov27.txt",form="FORMATTED")
       DO JLEV=1,14
          READ(66,'(14F4.2)')(ZCOV(JLEV+1,JJLEV+1),JJLEV=1,14)
       ENDDO
    ENDIF
    IF (NFLEVL==41)THEN
       OPEN(unit=66,file="cov41.txt",form="FORMATTED")
       DO JLEV=1,24
          READ(66,'(24I5)')(ICOV(JLEV+2,JJLEV+2),JJLEV=1,24)
       ENDDO
       ! on corrige selon un facteur multiplicatif prescrit
       DO JLEV=1,NFLEVL
          DO JJLEV=1,NFLEVL
             ZCOV(JLEV,JJLEV)=FLOAT(ICOV(JLEV,JJLEV))/100.0
          ENDDO
       ENDDO
    ENDIF


    IF (NFLEVL==46)THEN
       OPEN(unit=66,file="cov46.txt",form="FORMATTED")
       DO JLEV=1,29
          READ(66,'(29I5)')(ICOV(JLEV+2,JJLEV+2),JJLEV=1,29)
       ENDDO
       ! on corrige selon un facteur multiplicatif prescrit
       DO JLEV=1,NFLEVL
          DO JJLEV=1,NFLEVL
             ZCOV(JLEV,JJLEV)=FLOAT(ICOV(JLEV,JJLEV))/100.0
          ENDDO
       ENDDO
    ENDIF

    CLOSE(66)

    !              -----------------------------
    !*       3.         LECTURE DU NOUVEAU PHI DE LA TROPO (1.5 pvu)
    !              --------------------------------------------------------

    WRITE(81,*) "On est au 1er passage"
    ! on va lire les donnees fournies par l'utilisateur
    OPEN(unit=67,file="TROPOAVANT.geo",form="FORMATTED")
    OPEN(unit=68,file="TROPOAPRES.geo",form="FORMATTED")

    ! lecture de l'entete
    DO J=1,3
       READ(67,*)
       READ(68,*)
    ENDDO
    ! lecture de l'ancien et du nouveau Phi
    ICOMPT=0
    DO JGL=1,SIZE(NLOEN)
        DO JLON=1,NLOEN(JGL)
           IF(PLATI(JLON,JGL) >= latmin)THEN
             IF(PLATI(JLON,JGL) <= latmax)THEN
               IF(PLONG(JLON,JGL) >= lonmin) THEN
                 IF(PLONG(JLON,JGL) <= lonmax) THEN
                   READ(67,*) ral,rbl,REDTRO(JLON,JGL)
                   READ(68,*) ral,rbl,ZTROPO(JLON,JGL)
                   IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                      IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                        IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                           IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                             WRITE(81,*) 'NOUVELLE POSITION :',PLATI(JLON,JGL),PLONG(JLON,JGL)
                             WRITE(81,*) 'deplacement :',ZTROPO(JLON,JGL)-REDTRO(JLON,JGL)
                         ENDIF
                       ENDIF
                     ENDIF
                   ENDIF

                   IF (ZCOEF < 0) THEN
                       ZTROPO(JLON,JGL)=ZTROPO_INIT(JLON,JGL)+(ZTROPO(JLON,JGL)-REDTRO(JLON,JGL))
                   ENDIF
                 ENDIF
               ENDIF
            ENDIF
         ENDIF
       ENDDO
    ENDDO
    CLOSE(67)
    CLOSE(68)
    IF (ZCOEF < 0) THEN
       OPEN(unit=69,file="TROPOAPRES.geo",form="FORMATTED",STATUS="OLD")
       WRITE(69,*)"#GEO"
       WRITE(69,*)"#FORMAT LLV"
       WRITE(69,*)"#DATA"
       DO JGL=1,SIZE(NLOEN)
             DO JLON=1,NLOEN(JGL)
              IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                    WRITE(69,*) PLONG(JLON,JGL),PLATI(JLON,JGL),ZTROPO(JLON,JGL)
                   ENDIF
                 ENDIF
                ENDIF
               ENDIF
              ENDDO
        ENDDO
        CLOSE(69)
     ENDIF

    ! on va maintenant remonter ou descendre la tropopause
    BOUCLE_LAT1:DO JGL=1,SIZE(NLOEN)/2 
       BOUCLE_LON1:DO JLON=1,NLOEN(JGL)
           IF(PLATI(JLON,JGL) >= latmin)THEN
             IF(PLATI(JLON,JGL) <= latmax)THEN
               IF(PLONG(JLON,JGL) >= lonmin) THEN
                 IF(PLONG(JLON,JGL) <= lonmax) THEN  
                    DO JLEV=8,NFLEVL - 4
                       IF(ZP(JLON,JGL,JLEV-1).GE.ZTROPO(JLON,JGL).AND.ZP(JLON,JGL,JLEV).LE.ZTROPO(JLON,JGL)) THEN
                          ZALFA=(ZP(JLON,JGL,JLEV-1)-ZTROPO(JLON,JGL))/(ZP(JLON,JGL,JLEV-1)-ZP(JLON,JGL,JLEV))
                          ZBETA=1.0-ZALFA
                          RTAMP=ZALFA*ZPVO(JLON,JGL,JLEV)+ZBETA*ZPVO(JLON,JGL,JLEV-1)-1.5E-6
                          RLEV=FLOAT(JLEV-1)+ZALFA

                          IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                             IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                               IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                 IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                                   WRITE(81,*) 'NOUVELLE POSITION :',PLATI(JLON,JGL),PLONG(JLON,JGL)
!                                    WRITE(81,*) 'Nouvelle tropo :',ZTROPO(JLON,JGL)
                                    WRITE(81,*) 'deplacement :',ZTROPO(JLON,JGL)-REDTRO(JLON,JGL)
                                    WRITE(81,*) 'le nouveau geopot :',ZALFA*ZP(JLON,JGL,JLEV-1)+ZBETA*ZP(JLON,JGL,JLEV)
                                    WRITE(81,*) 'les deux geopo :',ZP(JLON,JGL,JLEV-1),ZP(JLON,JGL,JLEV)
                                    WRITE(81,*) 'les deux potv :',ZPVO(JLON,JGL,JLEV-1),ZPVO(JLON,JGL,JLEV)
                                    WRITE(81,*) 'rlev les deux niv :',RLEV,ZALFA
                                    WRITE(81,*) 'perturb pv :',RTAMP
                                    WRITE(81,*) 'pv :',&
                                         &(INT(ZPVO(JLON,JGL,JJLEV)*1.E7),JJLEV=1,NFLEVL)
                                    WRITE(81,*) 'geop :',&
                                         &(INT(ZP(JLON,JGL,JJLEV)),JJLEV=1,NFLEVL)
                                  ENDIF
                                ENDIF
                               ENDIF
                            ENDIF

                         ENDIF

                      ENDDO

                      DO JLEV=2,NFLEVL
                         ZPVO0(JLON,JGL,JLEV)=ZPVO0(JLON,JGL,JLEV)+ZALFA*RTAMP*ZCOV(INT(RLEV)+1,JLEV)+&
                              &ZBETA*RTAMP*ZCOV(INT(RLEV),JLEV)
                      ENDDO
                      ENDIF
                      ENDIF
                      ENDIF
                      ENDIF
                      ! on trace quelques valeurs pour verification du profil vertical
                      IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                         IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                            IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                               IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                                  WRITE(81,*) '*************************************************************************'
                                  WRITE(81,*) 'NOUVELLE POSITION : ',PLATI(JLON,JGL),PLONG(JLON,JGL)
                                  WRITE(81,*) '-------------------------------------------------------------------------'
                                  DO JLEV=8,NFLEVL - 4
                                     WRITE(81,*) 'NIVEAU, anomalie calculee: ', JLEV ,"    |    ",ZPVO0(JLON,JGL,JLEV)
                                  ENDDO
                               ENDIF
                            ENDIF
                         ENDIF
                      ENDIF
    ENDDO BOUCLE_LON1
    ENDDO BOUCLE_LAT1

    ! on remet ZPVO a ses valeurs initiales
    ZPVO=ZPVO_LOC

    RETURN
  END SUBROUTINE TROPOTOT

  ! ***********************************************************************************************
  !                      SUBROUTINE TROPO : calcul des anomalies de PV sur la verticale
  ! ***********************************************************************************************

  SUBROUTINE TROPO(NFLEVL,ZCOEF,ZTROPO_INIT,ZP,ZPVO,ZPVO0,PLONG,PLATI,NLOEN)
    ! arguments de la subroutine
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(INOUT) :: ZPVO         ! PV modifi\351
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(INOUT) :: ZPVO0        ! anomalie de PV sur la verticale / situation avant et apr\350s modif
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(IN)    :: ZP           ! hauteur de g\351opotentiel
    REAL(KIND=JPRB), DIMENSION(:,:),   INTENT(IN)    :: ZTROPO_INIT ! hauteur de la tropopause initiale
    REAL(KIND=JPRB), DIMENSION(:,:),   INTENT(IN)    :: PLONG,PLATI
    INTEGER, DIMENSION(:),    INTENT(IN)    :: NLOEN
    INTEGER                 , INTENT(IN)    :: NFLEVL
    REAL(KIND=JPRB)                  , INTENT(IN)    :: ZCOEF
    ! variables locales
    REAL(KIND=JPRB), DIMENSION(SIZE(PLONG,1),SIZE(PLONG,2),NFLEVL) :: ZPVO_LOC      ! copie du PV en entr\351e
    REAL(KIND=JPRB), DIMENSION(8)                                  :: INCR          ! Delta PV sur niveaux adjacents a la nouvelle tropo
    REAL(KIND=JPRB), DIMENSION(SIZE(PLONG,1),SIZE(PLONG,2))        :: REDTRO,ZTROPO ! hauteur de tropo avant et apr\350s modification
    REAL,   DIMENSION(NMAX)                               :: ZCHAM         ! hauteur de g\351opotentiel lu en binaire
    REAL(KIND=JPRB), DIMENSION(8,8)                      :: ZCOV          ! covariances d'erreur de pr\351vision
    REAL(KIND=JPRB), DIMENSION(NFLEVL,NFLEVL)                      :: BB            ! covariances d'erreur de prevision (matrice symetrique)
    REAL(KIND=JPRB), DIMENSION(8,NFLEVL)                         :: H             ! matrice d'observation
    REAL(KIND=JPRB), DIMENSION(NFLEVL,8)                         :: HT            ! matrice d'observation transpose
    REAL(KIND=JPRB), DIMENSION(NFLEVL,8)                         :: PM1           ! Produit de matrice
    REAL(KIND=JPRB), DIMENSION(NFLEVL,8)                         :: PM2           ! Produit de matrice
    REAL(KIND=JPRB), DIMENSION(NFLEVL)                           :: G             ! Matrice de Gain

    INTEGER(KIND=JPIM) :: J,JLEV,JLON,JGL,JLEVOLD,JJLEV,JJJLEV,JLEVLAST,ILIT,IREPLIE,ICOMPT,ITER,JL,JC,L,JJLEV1 ! compteurs de boucles
    REAL(KIND=JPRB) ::  ZALFA,ZBETA,RTAMP,RLEV_NEW,RLEV_OLD,ZALFA_OLD,ZBETA_OLD,SAUVE
    REAL(KIND=JPRB) :: ral,rbl   ! variables temporaires
    REAL(KIND=JPRB) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv    ! coordonn\351es de travail
    ! 0. INITIALISATIONS
    ! ------------------
    ! lecture des coordonn\351es de travail
    CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv)
    ! on initialise le ZPVO_LOC a ZPVO
    ZPVO_LOC(:,:,:)=ZPVO
    ZCOV(:,:)=0._JPRB
    BB(:,:)=0._JPRB
    ZTROPO(:,:)=0._JPRB
    REDTRO(:,:)=0._JPRB
    INCR(:)=0._JPRB


    ZPVO0(:,:,:)=0._JPRB


    
    ! lecture des covariances d'erreur
    OPEN(unit=66,file="covano.txt",form="FORMATTED")
    DO JLEV=1,8
       READ(66,'(8F6.3)')(ZCOV(JLEV,JJLEV),JJLEV=1,8)
    ENDDO
    CLOSE(66)

    !              -----------------------------
    !*       3.         LECTURE DU NOUVEAU PHI DE LA TROPO (1.5 pvu)
    !              --------------------------------------------------------

    WRITE(81,*) "On est au 1er passage: TROPO"
    ! on va lire les donn\351es fournies par l'utilisateur
    OPEN(unit=67,file="TROPOAVANT.geo",form="FORMATTED")
    OPEN(unit=68,file="TROPOAPRES.geo",form="FORMATTED")

    ! lecture de l'ent\352te
    DO J=1,3
       READ(67,*)
       READ(68,*)
    ENDDO
    ! lecture de l'ancien et du nouveau Phi
    ICOMPT=0
    DO JGL=1,SIZE(NLOEN)
       DO JLON=1,NLOEN(JGL)
          IF(PLATI(JLON,JGL) >= latmin)THEN
             IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                      READ(67,*) ral,rbl,REDTRO(JLON,JGL)
                      READ(68,*) ral,rbl,ZTROPO(JLON,JGL)
                      IF (ZCOEF < 0) THEN
                      ZTROPO(JLON,JGL)=ZTROPO_INIT(JLON,JGL)+(ZTROPO(JLON,JGL)- REDTRO(JLON,JGL))
!!!!                         ZTROPO(JLON,JGL)=ZTROPO_INIT(JLON,JGL)
                      ENDIF

                   ENDIF
                ENDIF
             ENDIF
          ENDIF
       ENDDO
    ENDDO
    CLOSE(67)
    CLOSE(68)

    IF (ZCOEF < 0) THEN
       OPEN(unit=69,file="TROPOAPRES.geo",form="FORMATTED",STATUS="OLD")
       WRITE(69,*)"#GEO"
       WRITE(69,*)"#FORMAT LLV"
       WRITE(69,*)"#DATA"
       DO JGL=1,SIZE(NLOEN)
          DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                 IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                    WRITE(69,*) PLONG(JLON,JGL),PLATI(JLON,JGL),ZTROPO(JLON,JGL)
                   ENDIF
                 ENDIF
               ENDIF
              ENDIF
          ENDDO
        ENDDO
        CLOSE(69)
     ENDIF

    !   -----------------------------------------------------------
    !   Calcul de la matrice de covariance BB
    !   ----------------------------------------------------------
     DO JLEV=1,NFLEVL
        DO JJLEV=1,NFLEVL
           BB(JJLEV,JLEV)=EXP(-0.07*(JJLEV-JLEV)**2)
        ENDDO
     ENDDO


    !     --------------------------------------------------------
    !* 4.1         CALCUL DE l'ANOMALIE DE TOURBILLON POTENTIEL
    !        -recherche du niveau de la nouvelle et de l'ancienne tropopause
    !    --------------------------------------------------------
     WRITE(81,*) 'TEST1'
     BOUCLE_LAT1:DO JGL=1,SIZE(NLOEN)/2
      BOUCLE_LON1:DO JLON=1,NLOEN(JGL)
                     IF(PLATI(JLON,JGL) >= latmin)THEN
                       IF(PLATI(JLON,JGL) <= latmax)THEN
                         IF(PLONG(JLON,JGL) >= lonmin) THEN
                           IF(PLONG(JLON,JGL) <= lonmax) THEN
                           ! on va chercher le niveau de l'ancienne tropopause
                             JJLEV1=0
                            DO JLEV=8,NFLEVL - 4
                              IF(ZP(JLON,JGL,JLEV-1).GE.ZTROPO_INIT(JLON,JGL).AND.ZP(JLON,JGL,JLEV).LE.ZTROPO_INIT(JLON,JGL)) THEN
                                 ! on enregistre les niveaux et distances par rapport aux niveaux adjacents d'ancienne tropopause
                                ZALFA_OLD=(ZP(JLON,JGL,JLEV-1)-ZTROPO_INIT(JLON,JGL))/(ZP(JLON,JGL,JLEV-1)-ZP(JLON,JGL,JLEV))

                                 RLEV_OLD=FLOAT(JLEV-1)+ZALFA_OLD
                                 JJLEV1=JLEV
                                ENDIF
                             ENDDO
                          ! on va maintenant chercher le niveau de la nouvelle tropopause
                             JJLEV=0
                             DO JLEV=8,NFLEVL - 4
                                IF(ZP(JLON,JGL,JLEV-1).GE.ZTROPO(JLON,JGL).AND.ZP(JLON,JGL,JLEV).LE.ZTROPO(JLON,JGL)) THEN
                                ZALFA=(ZP(JLON,JGL,JLEV-1)-ZTROPO(JLON,JGL))/(ZP(JLON,JGL,JLEV-1)-ZP(JLON,JGL,JLEV))
                                RLEV_NEW=FLOAT(JLEV-1)+ZALFA
                                JJLEV=JLEV
                              
                                ENDIF
                            ENDDO

                            IF(PLATI(JLON,JGL) >= latmin_surv) THEN
                              IF(PLATI(JLON,JGL) <= latmax_surv) THEN
                                IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                  IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                                     WRITE(81,*) 'les deux niv, OLD, NEW :',RLEV_OLD,RLEV_NEW
                                     WRITE(81,*) 'ZTROPO,ZALFA :',ZTROPO(JLON,JGL),ZALFA
                                   ENDIF
                                ENDIF
                              ENDIF
                           ENDIF


                         ! On va calculer le nouveau profil de PV sur les 4 niveaux adjacents au niveau de la nouvelle tropopause
                         ITER=0
                         DO JLEV=JJLEV-5,JJLEV+2
                            ITER=ITER+1
                            INCR(ITER)=ZPVO(JLON,JGL,JLEV)-ZPVO(JLON,JGL,JLEV-INT(RLEV_NEW-RLEV_OLD))

                         ENDDO

                       ! ---------------------------------------------------
                       ! Calcul de la matrice d'observation H et de sa transpose
                       ! ----------------------------------------------------

                       ! Initialisation
                         H(:,:)=0._JPRB
                         H(1,JJLEV-5)=1._JPRB
                         H(2,JJLEV-4)=1._JPRB
                         H(3,JJLEV-3)=1._JPRB
                         H(4,JJLEV-2)=1._JPRB
                         H(5,JJLEV-1)=1._JPRB
                         H(6,JJLEV)=1._JPRB
                         H(7,JJLEV+1)=1._JPRB
                         H(8,JJLEV+2)=1._JPRB

                         DO JL=1,8
                           DO JC=1,NFLEVL
                              SAUVE=H(JL,JC)
                              HT(JC,JL)=SAUVE
                            ENDDO
                         ENDDO

                        ! ---------------------------------------------------
                        ! calcul de la matrice Gain : G
                        ! ------------------------------------------------
                          DO JL=1,NFLEVL
                             DO JC=1,8
                                PM1(JL,JC)=0._JPRB
                                DO L=1,NFLEVL
                                   PM1(JL,JC)=PM1(JL,JC)+BB(JL,L)*HT(L,JC)
                                ENDDO
                             ENDDO
                          ENDDO
                          
                          DO JL=1,NFLEVL
                             DO JC=1,8
                              PM2(JL,JC)=0._JPRB
                              DO L=1,8
                                   PM2(JL,JC)=PM2(JL,JC)+PM1(JL,L)*ZCOV(L,JC)
                                ENDDO
                             ENDDO
                          ENDDO

                          DO JL=1,NFLEVL
                               G(JL)=0._JPRB
                               DO L=1,8
                                  G(JL)=G(JL)+PM2(JL,L)*INCR(L)
                               ENDDO
                          ENDDO

                      ! Calcul de l'anomalie de pv
                      DO JLEV=8,31
                          ZPVO0(JLON,JGL,JLEV)=ZPVO0(JLON,JGL,JLEV)+G(JLEV)
                       ENDDO

                   ENDIF
                 ENDIF
               ENDIF
            ENDIF
            DO JLEV=1,NFLEVL
               IF(ABS(ZPVO0(JLON,JGL,JLEV)).GE.3E-06) THEN
                WRITE(81,*)'2)ZPVO0,LAT,LONG,JLEV=',ZPVO0(JLON,JGL,JLEV),PLATI(JLON,JGL),PLONG(JLON,JGL),JLEV
                ENDIF
            ENDDO



           ! on trace quelques valeurs pour v\351rification du profil vertical
           IF(PLATI(JLON,JGL) >= latmin_surv)THEN
              IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                 IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                   IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                     WRITE(81,*) '****************************************'
                     WRITE(81,*) 'NOUVELLE POSITION : ',PLATI(JLON,JGL),PLONG(JLON,JGL)
                     WRITE(81,*) '-----------------------------------------'
                     DO JLEV=1,NFLEVL
                        WRITE(81,*) 'NIVEAU, anomalie calcul\351e: ', JLEV ,"    |    ",ZPVO0(JLON,JGL,JLEV)
                     ENDDO
                     WRITE(81,*) 'pv :',&
                             &(INT(ZPVO(JLON,JGL,JJLEV)*1.E7),JJLEV=1,NFLEVL)
!                     WRITE(81,*) 'geop :',&
!                             &(INT(ZP(JLON,JGL,JJLEV)),JJLEV=1,NFLEVL)

                   ENDIF
                 ENDIF
              ENDIF
           ENDIF

        ENDDO BOUCLE_LON1
    ENDDO BOUCLE_LAT1
!!    ZPVO0(:,:,:)=0.
    
! on remet ZPVO \340 ses valeurs initiales
    ZPVO=ZPVO_LOC


        RETURN
  END SUBROUTINE TROPO




  ! ***********************************************************************************************
  !                      SUBROUTINE TROPO_BIS : calcul par iterations successives des anomalies de PV sur la verticale
  ! ***********************************************************************************************

  SUBROUTINE TROPO_BIS(NFLEVL,ZCOEF,ZTROPO_INIT,ZP,ZPVO,ZPVO0,PLONG,PLATI,NLOEN)
    ! arguments de la subroutine
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(INOUT) :: ZPVO         ! PV modifi\351
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(INOUT) :: ZPVO0        ! anomalie de PV sur la verticale / situation avant et apr\350s modif
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(IN)    :: ZP           ! hauteur de g\351opotentiel
    REAL(KIND=JPRB), DIMENSION(:,:),   INTENT(IN)    :: ZTROPO_INIT ! hauteur de la tropopause initiale
    REAL(KIND=JPRB), DIMENSION(:,:),   INTENT(IN)    :: PLONG,PLATI
    INTEGER, DIMENSION(:),    INTENT(IN)    :: NLOEN
    INTEGER                 , INTENT(IN)    :: NFLEVL
    REAL(KIND=JPRB)                  , INTENT(IN)    :: ZCOEF
    ! variables locales
    REAL(KIND=JPRB), DIMENSION(SIZE(PLONG,1),SIZE(PLONG,2),NFLEVL) :: ZPVO_LOC      ! copie du PV en entr\351e
    REAL(KIND=JPRB), DIMENSION(18)                                  :: INCR          ! Delta PV sur niveaux adjacents a la nouvelle tropo
    REAL(KIND=JPRB), DIMENSION(SIZE(PLONG,1),SIZE(PLONG,2))        :: REDTRO,ZTROPO, ZTROPO_APRES ! hauteur de tropo avant et apr\350s modification
    REAL,   DIMENSION(NMAX)                               :: ZCHAM         ! hauteur de g\351opotentiel lu en binaire
    REAL(KIND=JPRB), DIMENSION(18,18)                      :: ZCOV          ! covariances d'erreur de pr\351vision
    REAL(KIND=JPRB), DIMENSION(NFLEVL,NFLEVL)                      :: BB            ! covariances d'erreur de prevision (matrice symetrique
    REAL(KIND=JPRB), DIMENSION(18,NFLEVL)                         :: H             ! matrice d'observation
    REAL(KIND=JPRB), DIMENSION(NFLEVL,18)                         :: HT            ! matrice d'observation transpose
    REAL(KIND=JPRB), DIMENSION(NFLEVL,18)                         :: PM1           ! Produit de matrice
    REAL(KIND=JPRB), DIMENSION(NFLEVL,18)                         :: PM2           ! Produit de matrice
    REAL(KIND=JPRB), DIMENSION(NFLEVL)                           :: G             ! Matrice de Gain

    INTEGER(KIND=JPIM) :: J,JLEV,JLON,JGL,JLEVOLD,JJLEV,JJJLEV,JLEVLAST,ILIT,IREPLIE,ICOMPT,ITER,JL,JC,L,JJLEV1,JJLEV2,JLEV1 ! compteurs de boucles
    REAL(KIND=JPRB) ::  ZALFA,ZBETA,RLEV_NEW,RLEV_OLD,ZALFA_OLD,ZBETA_OLD,SAUVE
    REAL(KIND=JPRB) :: ral,rbl   ! variables temporaires
    REAL(KIND=JPRB) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv    ! coordonn\351es de travail

    ! 0. INITIALISATIONS
    ! ------------------
    ! lecture des coordonn\351es de travail
    CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv)
    ! on initialise le ZPVO_LOC a ZPVO
    ZPVO_LOC(:,:,:)=ZPVO
    ZCOV(:,:)=0._JPRB
    BB(:,:)=0._JPRB
    ZTROPO(:,:)=0._JPRB
    ZTROPO_APRES(:,:)=0._JPRB
    REDTRO(:,:)=0._JPRB
    INCR(:)=0._JPRB


    ZPVO0(:,:,:)=0._JPRB



    ! lecture des covariances d'erreur
    OPEN(unit=66,file="covano.txt",form="FORMATTED")
    DO JLEV=1,18
       READ(66,'(18F6.3)')(ZCOV(JLEV,JJLEV),JJLEV=1,18)
    ENDDO
    CLOSE(66)


    !              -----------------------------
    !*       3.         LECTURE DU NOUVEAU PHI DE LA TROPO (1.5 pvu)
    !              --------------------------------------------------------

    WRITE(81,*) "On est au 1er passage: TROPO"
    ! on va lire les donn\351es fournies par l'utilisateur
    OPEN(unit=67,file="TROPOAVANT.geo",form="FORMATTED")
    OPEN(unit=68,file="TROPOAPRES.geo",form="FORMATTED")
    ! lecture de l'ent\352te
    DO J=1,3
       READ(67,*)
       READ(68,*)
    ENDDO

    ! lecture de l'ancien et du nouveau Phi
    ICOMPT=0
!! ON ENLEVE POUR PORTAGE    DO JGL=1,SIZE(NLOEN)
!       DO JGL=1,800
       DO JGL=1,size(PLONG,2)
       DO JLON=1,NLOEN(JGL)
          IF(PLATI(JLON,JGL) >= latmin)THEN
             IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                      READ(67,*) ral,rbl,REDTRO(JLON,JGL)
                      READ(68,*) ral,rbl,ZTROPO(JLON,JGL)
                      IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                       IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                        IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                           IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                           WRITE(81,*) 'REDTRO,ZTROPO=',REDTRO(JLON,JGL),ZTROPO(JLON,JGL)
                           ENDIF 
                        ENDIF
                      ENDIF
                      ENDIF
                      IF (ZCOEF < 0) THEN
                      ZTROPO_APRES(JLON,JGL)=ZTROPO(JLON,JGL)
                      ZTROPO(JLON,JGL)=ZTROPO_INIT(JLON,JGL)+(ZTROPO(JLON,JGL)- REDTRO(JLON,JGL))
                      IF (ABS(ZTROPO(JLON,JGL)-ZTROPO_INIT(JLON,JGL)).LE.1.E-6) THEN
                         
                         ZTROPO(JLON,JGL)=ZTROPO_INIT(JLON,JGL)
                       ENDIF
                      ENDIF

                   ENDIF
                ENDIF
             ENDIF
          ENDIF
       ENDDO
    ENDDO
    CLOSE(67)
    CLOSE(68)

    IF (ZCOEF > 0) THEN
      OPEN(unit=71,file="TROPOAPRES_AVANT.geo",form="FORMATTED")

    ! lecture de l'ent\352te
    DO J=1,3
       READ(71,*)
    ENDDO

    ! lecture de l'ancien et du nouveau Phi
! ON ENLEVE POUR PORTAGE    DO JGL=1,SIZE(NLOEN)
    DO JGL=1,size(PLONG,2)
       DO JLON=1,NLOEN(JGL)
          IF(PLATI(JLON,JGL) >= latmin)THEN
             IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                      READ(71,*) ral,rbl,ZTROPO_APRES(JLON,JGL)
                   ENDIF
                ENDIF
             ENDIF
          ENDIF
       ENDDO
    ENDDO
    CLOSE(71)
    ENDIF
    

    IF (ZCOEF < 0) THEN
       OPEN(unit=69,file="TROPOAPRES.geo",form="FORMATTED",STATUS="OLD")
       WRITE(69,*)"#GEO"
       WRITE(69,*)"#FORMAT LLV"
       WRITE(69,*)"#DATA"
! ON ENLEVE POUR PORTAGE       DO JGL=1,SIZE(NLOEN)
        DO JGL=1,SIZE(PLONG,2)
          DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                 IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                    WRITE(69,*) PLONG(JLON,JGL),PLATI(JLON,JGL),ZTROPO(JLON,JGL)
                   ENDIF
                 ENDIF
               ENDIF
              ENDIF
          ENDDO
        ENDDO
        CLOSE(69)
     ENDIF

    IF (ZCOEF < 0) THEN
       OPEN(unit=70,file="TROPOAPRES_AVANT.geo",form="FORMATTED",STATUS="NEW")
       WRITE(70,*)"#GEO"
       WRITE(70,*)"#FORMAT LLV"
       WRITE(70,*)"#DATA"
! ON ENLEVE POUR PORTAGE       DO JGL=1,SIZE(NLOEN)
       DO JGL=1,size(PLONG,2)
          DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                 IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                    WRITE(70,*) PLONG(JLON,JGL),PLATI(JLON,JGL),ZTROPO_APRES(JLON,JGL)
                   ENDIF
                 ENDIF
               ENDIF
              ENDIF
          ENDDO
        ENDDO
        CLOSE(70)
     ENDIF



! ON ENLEVE POUR PORTAGE       DO JGL=1,SIZE(NLOEN)
       DO JGL=1,size(PLONG,2)
       DO JLON=1,NLOEN(JGL)
                  IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                     IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                        IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                           IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                              WRITE(81,*) '**************************'
                              WRITE(81,*) 'NOUVELLE POSITION : ',PLATI(JLON,JGL),PLONG(JLON,JGL)
                              WRITE(81,*) 'ZTROPO,ZTROPO_INIT=',ZTROPO(JLON,JGL),ZTROPO_INIT(JLON,JGL)
                           ENDIF
                         ENDIF
                       ENDIF
                    ENDIF
         ENDDO
         ENDDO


    !   -----------------------------------------------------------
    !   Calcul de la matrice de covariance BB
    !   ----------------------------------------------------------
     DO JLEV=1,NFLEVL
        DO JJLEV=1,NFLEVL
           BB(JJLEV,JLEV)=EXP(-0.07*(JJLEV-JLEV)**2)
        ENDDO
     ENDDO


    !     --------------------------------------------------------
    !* 4.1         CALCUL DE l'ANOMALIE DE TOURBILLON POTENTIEL
    !        -recherche du niveau de la nouvelle et de l'ancienne tropopause
    !    --------------------------------------------------------
     BOUCLE_LAT1:DO JGL=1,SIZE(NLOEN)/2
      BOUCLE_LON1:DO JLON=1,NLOEN(JGL)
                     IF(PLATI(JLON,JGL) >= latmin)THEN
                       IF(PLATI(JLON,JGL) <= latmax)THEN
                         IF(PLONG(JLON,JGL) >= lonmin) THEN
                           IF(PLONG(JLON,JGL) <= lonmax) THEN
                            JJLEV1=0
                            JJLEV2=0

                  DO JLEV=12,NFLEVL-8 
                     IF(ZP(JLON,JGL,JLEV-1).GE.ZTROPO_INIT(JLON,JGL).AND.ZP(JLON,JGL,JLEV).LE.ZTROPO_INIT(JLON,JGL)) THEN
                     ! on enregistre les niveaux et distances par rapport aux niveaux adjacents d'ancienne tropopause
                     ZALFA_OLD=(ZP(JLON,JGL,JLEV-1)-ZTROPO_INIT(JLON,JGL))/(ZP(JLON,JGL,JLEV-1)-ZP(JLON,JGL,JLEV))
                     RLEV_OLD=FLOAT(JLEV-1)+ZALFA_OLD
                     JJLEV1=JLEV
                     ENDIF
                  ENDDO
                 ! on va maintenant chercher le niveau de la nouvelle tropopause
!                  JJLEV=0
                  DO JLEV=12,NFLEVL - 8
                     IF(ZP(JLON,JGL,JLEV-1).GE.ZTROPO(JLON,JGL).AND.ZP(JLON,JGL,JLEV).LE.ZTROPO(JLON,JGL)) THEN
                        ZALFA=(ZP(JLON,JGL,JLEV-1)-ZTROPO(JLON,JGL))/(ZP(JLON,JGL,JLEV-1)-ZP(JLON,JGL,JLEV))
                        RLEV_NEW=FLOAT(JLEV-1)+ZALFA
                        JJLEV2=JLEV
                      ENDIF
                  ENDDO
                  ! On verifie que ZTROPO et ZTROPO_INIT ne sont pas tous les 2 au sein de la meme couche
               IF (JJLEV2.NE.JJLEV1) THEN
!!!!

                  IF(ZTROPO_APRES(JLON,JGL).NE.REDTRO(JLON,JGL)) THEN
                    IF((JJLEV1.GE.12).AND.(JJLEV1.LE.(NFLEVL-8))) THEN

                          IF(ZTROPO(JLON,JGL).LT.ZTROPO_INIT(JLON,JGL)) THEN
                          ! on descend la tropopause
                            DO JLEV1=12,NFLEVL-8
                            ! tant qu'on est au dessus de la nouvelle tropo, on descend par increment
                               IF(ZP(JLON,JGL,JLEV1).GE.ZTROPO(JLON,JGL).AND.JLEV1.GE.JJLEV1) THEN

! Rajout
                               ZALFA=(ZP(JLON,JGL,JLEV1-1)-ZTROPO(JLON,JGL))/(ZP(JLON,JGL,JLEV1-1)-ZP(JLON,JGL,JLEV1))
                               RLEV_NEW=FLOAT(JLEV1-1)+ZALFA
                       
! Fin rajout

                               JJLEV=JLEV1
                               ! On va calculer le nouveau profil de PV sur les 4 niveaux adjacents au niveau de la nouvelle tropopause
                               ITER=0
                               DO JLEV=JJLEV-12,JJLEV+5
                                  ITER=ITER+1
                                    INCR(ITER)=ZPVO(JLON,JGL,JLEV)-ZPVO(JLON,JGL,JLEV-1)
                               ENDDO

                               ! ---------------------------------------------------
                               ! Calcul de la matrice d'observation H et de sa transpose
                               ! ----------------------------------------------------

                               ! Initialisation
                               H(:,:)=0._JPRB
                               H(1,JJLEV-12)=1._JPRB
                               H(2,JJLEV-11)=1._JPRB
                               H(3,JJLEV-10)=1._JPRB
                               H(4,JJLEV-9)=1._JPRB
                               H(5,JJLEV-8)=1._JPRB
                               H(6,JJLEV-7)=1._JPRB
                               H(7,JJLEV-6)=1._JPRB
                               H(8,JJLEV-5)=1._JPRB
                               H(9,JJLEV-4)=1._JPRB
                               H(10,JJLEV-3)=1._JPRB
                               H(11,JJLEV-2)=1._JPRB
                               H(12,JJLEV-1)=1._JPRB
                               H(13,JJLEV)=1._JPRB
                               H(14,JJLEV+1)=1._JPRB
                               H(15,JJLEV+2)=1._JPRB
                               H(16,JJLEV+3)=1._JPRB
                               H(17,JJLEV+4)=1._JPRB
                               H(18,JJLEV+5)=1._JPRB


                               DO JL=1,18
                                  DO JC=1,NFLEVL
                                     SAUVE=H(JL,JC)
                                     HT(JC,JL)=SAUVE
                                  ENDDO
                               ENDDO

                               ! ---------------------------------------------------
                               ! calcul de la matrice Gain : G
                               ! ------------------------------------------------

                               DO JL=1,NFLEVL
                                  DO JC=1,18
                                     PM1(JL,JC)=0._JPRB
                                     DO L=1,NFLEVL
                                        PM1(JL,JC)=PM1(JL,JC)+BB(JL,L)*HT(L,JC)
                                     ENDDO
                                  ENDDO
                               ENDDO

                               DO JL=1,NFLEVL
                                  DO JC=1,18
                                     PM2(JL,JC)=0._JPRB
                                     DO L=1,18
                                        PM2(JL,JC)=PM2(JL,JC)+PM1(JL,L)*ZCOV(L,JC)
                                     ENDDO
                                  ENDDO
                               ENDDO

                               DO JL=1,NFLEVL
                                  G(JL)=0._JPRB
                                  DO L=1,18
                                     G(JL)=G(JL)+PM2(JL,L)*INCR(L)
                                  ENDDO
                               ENDDO

                               ! Calcul de l'anomalie de pv
                              IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                                  IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                                     IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                        IF(PLONG(JLON,JGL) <= lonmax_surv) THEN

                                          WRITE(81,*) 'pv AVANT :',(INT(ZPVO(JLON,JGL,JJLEV)*1.E7),JJLEV=1,NFLEVL)
                                          WRITE(81,*) 'INCR=',(INCR(JJLEV),JJLEV=1,18)
                                        ENDIF
                                     ENDIF
                                  ENDIF
                               ENDIF

                               DO JLEV=12,NFLEVL-19
                                  ZPVO0(JLON,JGL,JLEV)=ZPVO0(JLON,JGL,JLEV)+G(JLEV)
                                  ZPVO(JLON,JGL,JLEV)=ZPVO(JLON,JGL,JLEV)-G(JLEV)
                               ENDDO


                               ! on trace quelques valeurs pour v\351rification
                               IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                                  IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                                     IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                        IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                                    WRITE(81,*) '*************************************'
                                    WRITE(81,*) 'NOUVELLE POSITION : ',PLATI(JLON,JGL),PLONG(JLON,JGL)
                                    WRITE(81,*) 'NIVEAUX           : ',JJLEV1," -> ",JLEV1
                                    WRITE(81,*) 'ON DESCEND LA TROPO : ',ZP(JLON,JGL,JLEV1)," -> ",ZTROPO(JLON,JGL)
                                    WRITE(81,*) 'ANCIEN GEO  : ',ZP(JLON,JGL,JJLEV1)
                                    WRITE(81,*) 'NOUVEAU GEO : ',ZP(JLON,JGL,JLEV1)
                                    WRITE(81,*) 'NOUVEAU PVO : ',ZPVO(JLON,JGL,JLEV1)
                                    DO JLEV=1,NFLEVL
                                    WRITE(81,*) 'NIVEAU, anomalie calcul\351e: ', JLEV ,"|    ",ZPVO0(JLON,JGL,JLEV)
                                    ENDDO
                                    WRITE(81,*) 'pv APRES :',(INT(ZPVO(JLON,JGL,JJLEV)*1.E7),JJLEV=1,NFLEVL)
                                   WRITE(81,*) 'geop :',(INT(ZP(JLON,JGL,JJLEV)),JJLEV=1,NFLEVL)

                                        ENDIF
                                     ENDIF
                                  ENDIF
                               ENDIF

                               ! on enregistre le niveau de la nouvelle tropopause
                               JLEVLAST=JLEV1+1
                               ENDIF
                          ENDDO 
                     ELSEIF (ZTROPO(JLON,JGL).GT.ZTROPO_INIT(JLON,JGL)) THEN
                     ! on remonte la tropopause
                          DO JLEV1=NFLEVL-5,12,-1
                             IF(ZP(JLON,JGL,JLEV1).LE.ZTROPO(JLON,JGL).AND.JLEV1.LE.JJLEV1) THEN

! Rajout
                             ZALFA=(ZP(JLON,JGL,JLEV1-1)-ZTROPO(JLON,JGL))/(ZP(JLON,JGL,JLEV1-1)-ZP(JLON,JGL,JLEV1))
                             RLEV_NEW=FLOAT(JLEV1-1)+ZALFA
! Fin rajout

                               JJLEV=JLEV1
                               ! On va calculer le nouveau profil de PV sur les 4 niveaux adjacents au niveau de la nouvelle tropopause
                               ITER=0
                               DO JLEV=JJLEV-12,JJLEV+5
                                  ITER=ITER+1
!                                  INCR(ITER)=ZPVO(JLON,JGL,JLEV)-ZPVO(JLON,JGL,JLEV-INT(RLEV_NEW-RLEV_OLD))
                                   INCR(ITER)=ZPVO(JLON,JGL,JLEV)-ZPVO(JLON,JGL,JLEV+1)
                               ENDDO

                               ! ---------------------------------------------------
                               ! Calcul de la matrice d'observation H et de sa transpose
                               ! ----------------------------------------------------

                               ! Initialisation
                               H(:,:)=0._JPRB
                               H(1,JJLEV-12)=1._JPRB
                               H(2,JJLEV-11)=1._JPRB
                               H(3,JJLEV-10)=1._JPRB
                               H(4,JJLEV-9)=1._JPRB
                               H(5,JJLEV-8)=1._JPRB
                               H(6,JJLEV-7)=1._JPRB
                               H(7,JJLEV-6)=1._JPRB
                               H(8,JJLEV-5)=1._JPRB
                               H(9,JJLEV-4)=1._JPRB
                               H(10,JJLEV-3)=1._JPRB
                               H(11,JJLEV-2)=1._JPRB
                               H(12,JJLEV-1)=1._JPRB
                               H(13,JJLEV)=1._JPRB
                               H(14,JJLEV+1)=1._JPRB
                               H(15,JJLEV+2)=1._JPRB
                               H(16,JJLEV+3)=1._JPRB
                               H(17,JJLEV+4)=1._JPRB
                               H(18,JJLEV+5)=1._JPRB



                               DO JL=1,18
                                  DO JC=1,NFLEVL
                                     SAUVE=H(JL,JC)
                                     HT(JC,JL)=SAUVE
                                  ENDDO
                               ENDDO

                               ! ---------------------------------------------------
                               ! calcul de la matrice Gain : G
                               ! ------------------------------------------------

                               DO JL=1,NFLEVL
                                  DO JC=1,18
                                     PM1(JL,JC)=0._JPRB
                                     DO L=1,NFLEVL
                                        PM1(JL,JC)=PM1(JL,JC)+BB(JL,L)*HT(L,JC)
                                     ENDDO
                                  ENDDO

                               ENDDO

                               DO JL=1,NFLEVL
                                  DO JC=1,18
                                     PM2(JL,JC)=0._JPRB
                                     DO L=1,18
                                        PM2(JL,JC)=PM2(JL,JC)+PM1(JL,L)*ZCOV(L,JC)
                                     ENDDO
                                  ENDDO
                               ENDDO

                               DO JL=1,NFLEVL
                                  G(JL)=0._JPRB
                                  DO L=1,18
                                     G(JL)=G(JL)+PM2(JL,L)*INCR(L)
                                  ENDDO
                               ENDDO

                               ! Calcul de l'anomalie de pv

                               IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                                  IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                                     IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                        IF(PLONG(JLON,JGL) <= lonmax_surv) THEN


                                         WRITE(81,*) 'pv AVANT :',(INT(ZPVO(JLON,JGL,JJLEV)*1.E7),JJLEV=1,NFLEVL)
                                        ENDIF
                                     ENDIF
                                  ENDIF
                               ENDIF

                               DO JLEV=12,NFLEVL-18
                                  ZPVO0(JLON,JGL,JLEV)=ZPVO0(JLON,JGL,JLEV)+G(JLEV)
                                  ZPVO(JLON,JGL,JLEV)=ZPVO(JLON,JGL,JLEV)-G(JLEV)
                               ENDDO
                               ! on enregistre le niveau de la nouvelle tropopause
                               JLEVLAST=JLEV1
                               ENDIF
                          ENDDO
                      ENDIF
                    ENDIF
                ENDIF
             ENDIF

                      ! on trace quelques valeurs pour v\351rification
                      AFFICHE:IF (LVERBOSE) THEN
                         IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                            IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                               IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                  IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                                     WRITE(81,*) '*************************************************************************'
                                     WRITE(81,*) 'NOUVELLE POSITION : ',PLATI(JLON,JGL),PLONG(JLON,JGL)
                                     DO JJLEV=8,NFLEVL-4
                                     WRITE(81,*) 'NOUVEAU ZPVO0 : ',ZPVO0(JLON,JGL,JJLEV)
                                      ENDDO
                                  ENDIF
                               ENDIF
                            ENDIF
                         ENDIF
                      ENDIF AFFICHE


                 ENDIF
               ENDIF
             ENDIF
           ENDIF

        ENDDO BOUCLE_LON1
    ENDDO BOUCLE_LAT1

! on remet ZPVO \340 ses valeurs initiales
    ZPVO=ZPVO_LOC


        RETURN
  END SUBROUTINE TROPO_BIS



  ! ***********************************************************************************************
  !                      SUBROUTINE TROPOSTEP : calcul des anomalies de PV sur la verticale : methode niveau par niveau
  ! ***********************************************************************************************

  SUBROUTINE TROPOSTEP(NFLEVL,ZCOEF,ZTROPO_INIT,ZP,ZPVO,ZPVO0,PLONG,PLATI,NLOEN) 
    ! arguments de la subroutine
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(INOUT) :: ZPVO         ! PV modifie
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(INOUT) :: ZPVO0        ! anomalie de PV sur la verticale / situation avant et apres modif
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(IN)    :: ZP           ! hauteur de geopotentiel
    REAL(KIND=JPRB), DIMENSION(:,:),   INTENT(IN)    :: ZTROPO_INIT  ! hauteur de la tropopause initiale
    REAL(KIND=JPRB), DIMENSION(:,:),   INTENT(IN)    :: PLONG,PLATI
    INTEGER, DIMENSION(:),    INTENT(IN)    :: NLOEN
    INTEGER                 , INTENT(IN)    :: NFLEVL
    REAL(KIND=JPRB)                  , INTENT(IN)    :: ZCOEF
    ! variables locales
    REAL(KIND=JPRB), DIMENSION(SIZE(PLONG,1),SIZE(PLONG,2),NFLEVL) :: ZPVO_LOC      ! copie du PV en entree
    REAL(KIND=JPRB), DIMENSION(SIZE(PLONG,1),SIZE(PLONG,2))        :: REDTRO,ZTROPO ! hauteur de tropo avant et apres modification
    REAL,   DIMENSION(NMAX)                               :: ZCHAM         ! hauteur de geopotentiel lu en binaire
    REAL(KIND=JPRB), DIMENSION(NFLEVL,NFLEVL)                      :: ZCOV          ! covariances d'erreur de prevision
    INTEGER(KIND=JPIM), DIMENSION(NFLEVL,NFLEVL)                   :: ICOV
    INTEGER(KIND=JPIM) :: J,JLEV,JLON,JGL,JLEVOLD,JJLEV,JJJLEV,JLEVLAST,ILIT,IREPLIE,ICOMPT ! compteurs de boucles
    REAL(KIND=JPRB) ::  ZALFA,ZBETA,RTAMP
    REAL(KIND=JPRB) :: ral,rbl   ! variables temporaires
    REAL(KIND=JPRB) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv    ! coordonnees de travail

    ! 0. INITIALISATIONS
    ! ------------------
    ! lecture des coordonnees de travail
    CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv)
    ! on initialise le ZPVO_LOC a ZPVO
    ZPVO_LOC(:,:,:)=ZPVO
    ZCOV(:,:)=0._JPRB
    ICOV(:,:)=0
    ZTROPO(:,:)=0._JPRB
    REDTRO(:,:)=0._JPRB
    ! lecture des covariances d'erreur
    IF(NFLEVL==27)THEN
       OPEN(unit=66,file="cov27.txt",form="FORMATTED")
       DO JLEV=1,14
          READ(66,'(14F4.2)')(ZCOV(JLEV+1,JJLEV+1),JJLEV=1,14)
       ENDDO
    ENDIF
    IF (NFLEVL==41)THEN
       OPEN(unit=66,file="cov41.txt",form="FORMATTED")
       DO JLEV=1,24
          READ(66,'(24I5)')(ICOV(JLEV+2,JJLEV+2),JJLEV=1,24)
       ENDDO
       ! on corrige selon un facteur multiplicatif prescrit
       DO JLEV=1,NFLEVL
          DO JJLEV=1,NFLEVL
             ZCOV(JLEV,JJLEV)=FLOAT(ICOV(JLEV,JJLEV))/100.0
          ENDDO
       ENDDO
    ENDIF
    IF (NFLEVL==46)THEN
       OPEN(unit=66,file="cov46.txt",form="FORMATTED")
       DO JLEV=1,29
          READ(66,'(29I5)')(ICOV(JLEV+2,JJLEV+2),JJLEV=1,29)
       ENDDO
       ! on corrige selon un facteur multiplicatif prescrit
       DO JLEV=1,NFLEVL
          DO JJLEV=1,NFLEVL
             ZCOV(JLEV,JJLEV)=FLOAT(ICOV(JLEV,JJLEV))/100.0
          ENDDO
       ENDDO
    ENDIF
    CLOSE(66)

    !              -----------------------------
    !*       3.         LECTURE DU NOUVEAU PHI DE LA TROPO (1.5 pvu)
    !              --------------------------------------------------------

    WRITE(81,*) "On est au 1er passage"
    ! on va lire les donnees fournies par l'utilisateur
    OPEN(unit=67,file="TROPOAVANT.geo",form="FORMATTED")
    OPEN(unit=68,file="TROPOAPRES.geo",form="FORMATTED")

    ! lecture de l'entete
    DO J=1,3
       READ(67,*)
       READ(68,*)
    ENDDO
    ! lecture de l'ancien et du nouveau Phi
    ICOMPT=0
    DO JGL=1,SIZE(NLOEN)
!       IF(PLATI(1,JGL) >= latmin)THEN
!          IF(PLATI(1,JGL) <= latmax)THEN
             DO JLON=1,NLOEN(JGL)
              IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                      READ(67,*) ral,rbl,REDTRO(JLON,JGL)
                      READ(68,*) ral,rbl,ZTROPO(JLON,JGL)
                      IF (ZCOEF < 0) THEN
                       ZTROPO(JLON,JGL)=ZTROPO_INIT(JLON,JGL)+(ZTROPO(JLON,JGL)-REDTRO(JLON,JGL))
                      ENDIF
                   ENDIF
                ENDIF
!             ENDDO
          ENDIF
       ENDIF
    ENDDO
    ENDDO
    CLOSE(67)
    CLOSE(68)
    IF (ZCOEF < 0) THEN
       OPEN(unit=69,file="TROPOAPRES.geo",form="FORMATTED",STATUS="OLD")
       WRITE(69,*)"#GEO"
       WRITE(69,*)"#FORMAT LLV"
       WRITE(69,*)"#DATA"
       DO JGL=1,SIZE(NLOEN)
             DO JLON=1,NLOEN(JGL)
              IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                    WRITE(69,*) PLONG(JLON,JGL),PLATI(JLON,JGL),ZTROPO(JLON,JGL)
                   ENDIF
                 ENDIF
                ENDIF
               ENDIF
              ENDDO
        ENDDO
        CLOSE(69)
     ENDIF


    !              --------------------------------------------------------
    !*       4.1         CALCUL DE l'ANOMALIE DE TOURBILLON POTENTIEL
    !                         -recherche du niveau
    !                         -quel est le tourbillon pot. actuel
    !              --------------------------------------------------------
    IREPLIE=1
    IF(IREPLIE.EQ.0) THEN
       DO JGL=1,SIZE(NLOEN)/2
          DO JLON=1,NLOEN(JGL)
             IF(REDTRO(JLON,JGL).LT.-1000.0) THEN
                DOMAINE:IF(PLATI(JLON,JGL) >= latmin)THEN
                   IF(PLATI(JLON,JGL) <= latmax)THEN
                      IF(PLONG(JLON,JGL) >= lonmin) THEN
                         IF(PLONG(JLON,JGL) <= lonmax) THEN   
                            JLEVOLD=0
                            DO JLEV=8,NFLEVL - 4
                               IF(JLEVOLD.EQ.0.AND.ZPVO(JLON,JGL,JLEV).LT.ZPVO(JLON,JGL,JLEV+1)) THEN
                                  JLEVOLD=JLEV
                                  WRITE(81,*) 'REPLIEMENT',PLATI(JLON,JGL),PLONG(JLON,JGL),JLEVOLD
                               ENDIF
                            ENDDO
                            IF(JLEVOLD+1.LE.NFLEVL - 12.AND.JLEVOLD.GT.0) THEN
                               DO JLEV=JLEVOLD+1,NFLEVL - 12
                                  IF(ZPVO(JLON,JGL,JLEVOLD).LT.ZPVO(JLON,JGL,JLEV)) THEN
                                     ZPVO0(JLON,JGL,JLEV)=ZPVO(JLON,JGL,JLEV)-ZPVO(JLON,JGL,JLEVOLD)
                                  ENDIF
                               ENDDO
                            ENDIF
                         ENDIF
                      ENDIF
                   ENDIF
                ENDIF DOMAINE
             ENDIF
          ENDDO
       ENDDO
    ENDIF
!    WRITE(81,*) 'Ancien REDTRO(50,50)=',REDTRO(50,50)
    IF (ZCOEF==1) THEN
       ! on en est au premier passage
       DO JGL=1,SIZE(NLOEN)/2
!          IF(PLATI(1,JGL) >= latmin)THEN
!             IF(PLATI(1,JGL) <= latmax)THEN
                DO JLON=1,NLOEN(JGL)
                 IF(PLATI(JLON,JGL) >= latmin)THEN
                  IF(PLATI(JLON,JGL) <= latmax)THEN

                   IF(PLONG(JLON,JGL) >= lonmin) THEN
                      IF(PLONG(JLON,JGL) <= lonmax) THEN    
                         ! on va chercher le niveau de l'ancienne tropopause
                         JLEVOLD=0
                         DO JLEV=8,NFLEVL - 4 
                            IF(ZPVO(JLON,JGL,JLEV-1).GE.1.5E-6.AND.ZPVO(JLON,JGL,JLEV).LE.1.5E-6.AND.JLEVOLD.EQ.0) THEN
                               ! on enregistre les niveaux et distances par rapport aux niveaux adjacents d'ancienne tropopause
                               ZALFA=(ZPVO(JLON,JGL,JLEV-1)-1.5E-6)/(ZPVO(JLON,JGL,JLEV-1)-ZPVO(JLON,JGL,JLEV))
                               JLEVOLD=JLEV
                               ZBETA=1.0-ZALFA
                               ! affichage pour controle
                               IF (LVERBOSE) THEN
                                  IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                                     IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                                        IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                           IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                                              WRITE(81,*) 'BIAIS',PLATI(JLON,JGL),PLONG(JLON,JGL),ZTROPO(JLON,JGL), &
                                   & REDTRO(JLON,JGL),ZALFA*ZP(JLON,JGL,JLEV)+ZBETA*ZP(JLON,JGL,JLEV-1)
                                           ENDIF
                                        ENDIF
                                     ENDIF
                                  ENDIF
                               ENDIF
                               ! on reaffecte ZTROPO et REDTRO avec les valeurs calculees
                               ! ZTROPO(JLON,JGL)= ZALFA*ZP(JLON,JGL,JLEV)+ZBETA*ZP(JLON,JGL,JLEV-1)+ZTROPO(JLON,JGL)-REDTRO(JLON,JGL)
                               REDTRO(JLON,JGL)= ZALFA*ZP(JLON,JGL,JLEV)+ZBETA*ZP(JLON,JGL,JLEV-1)
                            ENDIF
                         ENDDO
                      ENDIF
                   ENDIF
!                ENDDO
             ENDIF
          ENDIF
       ENDDO
       ENDDO
    ENDIF
!    WRITE(81,*) 'Nouveau REDTRO(50,50)=',REDTRO(50,50)
    ! on va maintenant remonter ou descendre la tropopause
    BOUCLE_LAT1:DO JGL=1,SIZE(NLOEN)/2 
!       IF(PLATI(1,JGL) >= latmin)THEN 
!          IF(PLATI(1,JGL) <= latmax)THEN
             BOUCLE_LON1:DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) >= latmin)THEN
              IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN  
                      ! on va chercher le niveau de l'ancienne tropopause
                      ! obligatoirement ici car depend des ZPVO a chaque iteration
                      JLEVOLD=0
                      BOUCLE_RECHLEV1:DO JLEV=8,NFLEVL - 4
                         IF(ZPVO(JLON,JGL,JLEV-1).GE.1.5E-6.AND.ZPVO(JLON,JGL,JLEV).LE.1.5E-6.AND.JLEVOLD.EQ.0) THEN
                            ! on enregistre les niveaux et distances par rapport aux niveaux adjacents d'ancienne tropopause
                            ZALFA=(ZPVO(JLON,JGL,JLEV-1)-1.5E-6)/(ZPVO(JLON,JGL,JLEV-1)-ZPVO(JLON,JGL,JLEV))
                            JLEVOLD=JLEV
                            ZBETA=1.0-ZALFA
                         ENDIF
                      ENDDO BOUCLE_RECHLEV1
                      ! initialisation de JLEVLAST a un flag
                      JLEVLAST=-999
                      TEST_PLUSBAS:IF (ZTROPO(JLON,JGL).LE.REDTRO(JLON,JGL)) THEN
                         ! on va descendre la tropo
                         BOUCLE_LEV1:DO JLEV=8,NFLEVL-4
                            ! tant que l'on est au dessus de la nouvelle tropo, on descend par increment
                            TEST_LEVMODIF1:IF(ZP(JLON,JGL,JLEV).GE.ZTROPO(JLON,JGL).AND.JLEV.GE.JLEVOLD) THEN
                               ! on calcule l'anomalie de PV appliquee pour ce niveau
                               RTAMP=(1.5E-6)-ZPVO(JLON,JGL,JLEV)
                               ! on reporte l'anomalie sur la verticale selon un profil de covariance
                               DO JJJLEV=2,NFLEVL
                                  ZPVO0(JLON,JGL,JJJLEV)=ZPVO0(JLON,JGL,JJJLEV)-RTAMP*ZCOV(JLEV,JJJLEV)
                                  ! on ajoute l'anomalie au champ initial, ce qui donne une tropo plus basse
                                  ZPVO(JLON,JGL,JJJLEV)=ZPVO(JLON,JGL,JJJLEV)+RTAMP*ZCOV(JLEV,JJJLEV)
                               ENDDO
                               ! on trace quelques valeurs pour verification
                               IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                                  IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                                     IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                        IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                                           WRITE(81,*) '*************************************************************************'
                                           WRITE(81,*) 'NOUVELLE POSITION : ',PLATI(JLON,JGL),PLONG(JLON,JGL)
                                           WRITE(81,*) 'NIVEAUX           : ',JLEVOLD," -> ",JLEV
                                           WRITE(81,*) 'ON DESCEND LA TROPO : ',ZP(JLON,JGL,JLEV)," -> ",ZTROPO(JLON,JGL)
!                                           WRITE(81,*) 'ANCIEN GEO  : ',ZP(JLON,JGL,JLEV)
!                                           WRITE(81,*) 'NOUVEAU PVO : ',ZPVO(JLON,JGL,JLEV)
                                        ENDIF
                                     ENDIF
                                  ENDIF
                               ENDIF
                               ! on enregistre le niveau de la nouvelle tropopause
                               JLEVLAST=JLEV+1 ! on ajoute 1 pour utiliser la meme formule au final que dans le cas ou on remonte la tropo
                            ENDIF TEST_LEVMODIF1
                         ENDDO BOUCLE_LEV1
!                       WRITE(81,*) 'On descend la tropopause: Niveau de la nouvelle tropopause,JGL,JLON=',JLEVLAST,JGL,JLON

                      ELSE
                         ! sinon on va remonter la tropo
                         BOUCLE_LEV2:DO JLEV=NFLEVL-4,8,-1
                            ! tant que l'on est en dessous de la nouvelle tropo, on remonte par increment
                            TEST_LEVMODIF2:IF(ZP(JLON,JGL,JLEV).LE.ZTROPO(JLON,JGL).AND.JLEV.LE.JLEVOLD) THEN
                               ! on calcule l'anomalie de PV appliquee pour ce niveau
                               RTAMP=(1.5E-6)-ZPVO(JLON,JGL,JLEV)
                               ! on reporte l'anomalie sur la verticale selon un profil de covariance
                               DO JJJLEV=2,NFLEVL
                                  ZPVO0(JLON,JGL,JJJLEV)=ZPVO0(JLON,JGL,JJJLEV)-RTAMP*ZCOV(JLEV,JJJLEV)
                                  ! on ajoute l'anomalie au champ initial, ce qui donne une tropo plus haute
                                  ZPVO(JLON,JGL,JJJLEV)=ZPVO(JLON,JGL,JJJLEV)+RTAMP*ZCOV(JLEV,JJJLEV)
                               ENDDO
                               ! on trace quelques valeurs pour verification
                               IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                                  IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                                     IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                        IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                                           WRITE(81,*) '*************************************************************************'
                                           WRITE(81,*) 'NOUVELLE POSITION : ',PLATI(JLON,JGL),PLONG(JLON,JGL)
                                           WRITE(81,*) 'NIVEAUX           : ',JLEVOLD," -> ",JLEV
                                           WRITE(81,*) 'ON REMONTE LA TROPO :',ZP(JLON,JGL,JLEV)," -> ",ZTROPO(JLON,JGL)
                                           WRITE(81,*) 'ANCIEN PVO  : ',ZPVO(JLON,JGL,JLEV)-RTAMP
                                           WRITE(81,*) 'NOUVEAU PVO : ',ZPVO(JLON,JGL,JLEV)
                                           WRITE(81,*) 'NOUVEAU ZPVO0 : ',ZPVO0(JLON,JGL,JLEV)
                                           WRITE(81,*) 'DIFFERENCE/COV  : ',RTAMP
                                        ENDIF
                                     ENDIF
                                  ENDIF
                               ENDIF
                               ! on enregistre le niveau de la nouvelle tropopause
                               JLEVLAST=JLEV
                            ENDIF TEST_LEVMODIF2
                         ENDDO BOUCLE_LEV2
!                       WRITE(81,*) 'On remonte la tropopause: Niveau de la nouvelle tropopause,JGL,JLON=',JLEVLAST,JGL,JLON

                      ENDIF TEST_PLUSBAS
!                      IF (JLEVLAST.EQ.0) THEN
!                      WRITE(81,*) 'JLEVLAST,PLONG(JLON,JGL),PLATI(JLON,JGL)=',JLEVLAST ,PLONG(JLON,JGL),PLATI(JLON,JGL)
!                      ENDIF
                      ! apres dernier niveau, on doit monter d'une fraction de niveau seulement
                      ! on verifie que ZTROPO et PV voulu ne sont pas tous deux au sein de la meme couche
                      IF ( JLEVLAST == -999) JLEVLAST=JLEVOLD
!                       WRITE(81,*) '1) Niveau de la nouvelle tropopause,JGL,JLON,PLATI,PLONG=',JLEVLAST,JGL,JLON,PLATI(JLON,JGL),PLONG(JLON,JGL)

                      ! on calcule les distances aux niveaux adjacents
                      ZALFA=(ZP(JLON,JGL,JLEVLAST-1)-ZTROPO(JLON,JGL))/(ZP(JLON,JGL,JLEVLAST-1)-ZP(JLON,JGL,JLEVLAST))
                      ZBETA=1.0-ZALFA
                      RTAMP=(1.5E-6)-(ZALFA*ZPVO(JLON,JGL,JLEVLAST)+ZBETA*ZPVO(JLON,JGL,JLEVLAST-1))
                      DO JJJLEV=2,NFLEVL
                         ZPVO0(JLON,JGL,JJJLEV)=ZPVO0(JLON,JGL,JJJLEV)-RTAMP*&
                              &(ZALFA*ZCOV(JLEVLAST,JJJLEV)&
                              &+ZBETA*ZCOV(JLEVLAST-1,JJJLEV))
                         ZPVO(JLON,JGL,JJJLEV)=ZPVO(JLON,JGL,JJJLEV)+RTAMP*&
                              &(ZALFA*ZCOV(JLEVLAST,JJJLEV)&
                              &+ZBETA*ZCOV(JLEVLAST-1,JJJLEV))
                      ENDDO
                      ! on trace quelques valeurs pour verification
                      AFFICHE:IF (LVERBOSE) THEN
                         IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                            IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                               IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                  IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                                     WRITE(81,*) '*************************************************************************'
                                     WRITE(81,*) 'NOUVELLE POSITION : ',PLATI(JLON,JGL),PLONG(JLON,JGL)
                                     WRITE(81,*) 'DERNIER NIVEAU    : ',JLEVLAST
                                     WRITE(81,*) 'ALPHA, BETA, RTAMP: ', ZALFA, " ", ZBETA, " ", RTAMP
                                     WRITE(81,*) 'ANCIEN PVO  : ',ZPVO(JLON,JGL,JLEVLAST)-RTAMP*&
                                          &(ZALFA*ZCOV(JLEVLAST,JLEVLAST)&
                                          &+ZBETA*ZCOV(JLEVLAST-1,JLEVLAST))
                                     WRITE(81,*) 'NOUVEAU PVO : ',ZPVO(JLON,JGL,JLEVLAST)
                                     WRITE(81,*) 'NOUVEAU ZPVO0 : ',ZPVO0(JLON,JGL,JLEVLAST)
                                  ENDIF
                               ENDIF
                            ENDIF
                         ENDIF
                      ENDIF AFFICHE
                   ENDIF
                ENDIF
!             ENDDO BOUCLE_LON1
          ENDIF
       ENDIF
    ENDDO BOUCLE_LON1
    ENDDO BOUCLE_LAT1

    ! on remet ZPVO a ses valeurs initiales
    ZPVO(:,:,:)=ZPVO_LOC(:,:,:)

    RETURN
  END SUBROUTINE TROPOSTEP

  ! ***********************************************************************************************
  !                      SUBROUTINE TROPO3D : calcul des anomalies de PV sur la verticale, methode 3D
  ! ***********************************************************************************************

  SUBROUTINE TROPO3D(NFLEVL,ZCOEF,ZPVO0,PLONG,PLATI,NLOEN,ZPRE,ZPVO) 
    ! arguments 
    ! ENTREE
    REAL(KIND=JPRB),  DIMENSION(:,:),   INTENT(IN)    :: PLONG,PLATI
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(IN)    :: ZPRE
    REAL(KIND=JPRB),                    INTENT(IN)    :: ZCOEF
    INTEGER, DIMENSION(:),     INTENT(IN)    :: NLOEN
    INTEGER,                   INTENT(IN)    :: NFLEVL
    ! SORTIE
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(INOUT) :: ZPVO
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(INOUT) :: ZPVO0
    ! variables locales
    REAL(KIND=JPRB), DIMENSION(SIZE(ZPRE,1),SIZE(ZPRE,2),SIZE(ZPRE,3)) :: PV3D, PV3D_OLD
    INTEGER(KIND=JPIM) :: JLEV,JLON,JGL
    REAL(KIND=JPRB) :: ZALFA,ZBETA
    REAL(KIND=JPRB) :: ral,rbl
    REAL(KIND=JPRB) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv
!!!    REAL(KIND=JPRB) :: latmin1,latmax1,lonmin1,lonmax1
!!!    REAL(KIND=JPRB) :: latmin_ano,latmax_ano,lonmin_ano,lonmax_ano
    INTEGER :: i, uniti, nb_lev, nb_lev_init
    CHARACTER(len=4),DIMENSION(:),ALLOCATABLE :: tablev_nom
    REAL(KIND=JPRB) :: tabi,tabiplus1
    CHARACTER (len=20)::filename
    CHARACTER (len=4)::car_temp
    CHARACTER (len=3) :: cnum

    ! 0. INITIALISATIONS
    ! ------------------


    PV3D(:,:,:)=0._JPRB
    PV3D_OLD(:,:,:)=0._JPRB
    ! lecture des coordonnees de calcul
    CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv)

    ! lecture des niveaux utilises
    OPEN(UNIT=80, file="levels_NM.txt",FORM='FORMATTED',ACCESS='SEQUENTIAL')
    READ(80, *) nb_lev
    READ(80, *) nb_lev_init
    CLOSE(80)

    !              -----------------------------
    !*       1.         LECTURE DE L'ANCIEN ET DU NOUVEAU CHAMP DE PV0
    !              --------------------------------------------------------

    ! cas du 1er passage
    !IF(ZCOEF < 0.0)THEN
    ! lecture des PV avant
! C'est a ce niveau qu'on devra definir dans les namelist les
! valeurs pour nlev_inf et nlev_sup
!
       DO i=nb_lev_init,nb_lev
       WRITE(cnum,'(i3.3)') i
       uniti=60+i
       filename="PV_NIVEAU"//cnum//"_AVANT"
       WRITE(0,*) "Lecture de ",filename
       OPEN(unit=uniti,file=filename,form="FORMATTED")
       READ(uniti,*)
       READ(uniti,*)
       READ(uniti,*)
       DO JGL=1,SIZE(NLOEN)
          DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) >= latmin)THEN
                IF(PLATI(JLON,JGL) <= latmax)THEN
                   IF(PLONG(JLON,JGL) >= lonmin) THEN
                      IF(PLONG(JLON,JGL) <= lonmax) THEN
                         READ(uniti,*) ral,rbl,PV3D_OLD(JLON,JGL,i)
                      ENDIF
                   ENDIF
                ENDIF
             ENDIF
          ENDDO
       ENDDO
       CLOSE(uniti)
    ENDDO
    ! lecture des PV apres
       DO i=nb_lev_init,nb_lev
       WRITE(cnum,'(i3.3)') i
       uniti=60+i
       filename="PV_NIVEAU"//cnum
       WRITE(*,*) "Lecture de ",filename
       OPEN(unit=uniti,file=filename,form="FORMATTED")
       READ(uniti,*)
       READ(uniti,*)
       READ(uniti,*)
       DO JGL=1,SIZE(NLOEN)
          DO JLON=1,NLOEN(JGL)
             IF(PLATI(JLON,JGL) >= latmin)THEN
                IF(PLATI(JLON,JGL) <= latmax)THEN
                   IF(PLONG(JLON,JGL) >= lonmin) THEN
                      IF(PLONG(JLON,JGL) <= lonmax) THEN
                         READ(uniti,*) ral,rbl,PV3D(JLON,JGL,i)
                         IF (ZCOEF < 0) THEN
                         PV3D(JLON,JGL,i)=ZPVO(JLON,JGL,i)+(PV3D(JLON,JGL,i)-PV3D_OLD(JLON,JGL,i))
                         ENDIF 
                      ENDIF
                   ENDIF
                ENDIF
             ENDIF
          ENDDO
       ENDDO
       CLOSE(uniti)
    ENDDO
    ! enregistrement des tableaux de PV
    !write(89) PV3D(:,:,:)
    !write(89) PV3D_OLD(:,:,:)
    !ENDIF
    ! cas des passage > 1
    !IF(ZCOEF > 0.0)THEN
    !   read(89) PV3D(:,:,:)
    !   read(89) PV3D_OLD(:,:,:)
    !ENDIF
    IF (ZCOEF < 0) THEN
       DO i=nb_lev_init,nb_lev
       WRITE(cnum,'(i3.3)') i
       uniti=80+i
       filename="PV_NIVEAU"//cnum
       OPEN(unit=uniti,file=filename,form="FORMATTED")
       WRITE(uniti,*)"#GEO"
       WRITE(uniti,*)"#FORMAT LLV"
       WRITE(uniti,*)"#DATA"
       DO JGL=1,SIZE(NLOEN)
             DO JLON=1,NLOEN(JGL)
              IF(PLATI(JLON,JGL) >= latmin)THEN
               IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                    WRITE(uniti,*) PLONG(JLON,JGL),PLATI(JLON,JGL),PV3D(JLON,JGL,i)
                   ENDIF
                 ENDIF
                ENDIF
               ENDIF
              ENDDO
        ENDDO
        CLOSE(uniti)
        ENDDO
     ENDIF


    !              -----------------------------
    !*       2.        LECTURE DES DONNEES 
    !              -----------------------------

    DO JGL=1,SIZE(NLOEN)/2
       DO JLON=1,NLOEN(JGL)
          IF(PLATI(JLON,JGL) >= latmin)THEN
             IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN
                      ! on parcourt les niveaux verticaux du modele
                      DO JLEV=8,NFLEVL - 4
                         ! on parcourt les niveaux fournis pour voir si le point se trouve dedans ou non
                          DO i=nb_lev_init,nb_lev
                            IF (JLEV.EQ.i) THEN
                               ZPVO0(JLON,JGL,JLEV)=ZPVO0(JLON,JGL,JLEV)+&
                                    &ZPVO(JLON,JGL,JLEV)-PV3D(JLON,JGL,i)
                            ENDIF
                         ENDDO
                      ENDDO
! on trace quelques valeurs pour verification du profil vertical
                      AFFIC:IF (LVERBOSE) THEN
                         IF(PLATI(JLON,JGL) >= latmin_surv)THEN
                            IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                               IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                                  IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                                     WRITE(0,*) '*************************************************************************'
                                     WRITE(0,*) 'NOUVELLE POSITION : ',PLATI(JLON,JGL),PLONG(JLON,JGL)
                                     DO i=nb_lev,nb_lev_init,-1
                                     WRITE(0,*) 'PVold,PVnew : ',PV3D_OLD(JLON,JGL,i)," | ",PV3D(JLON,JGL,i)
                                     ENDDO
                                     WRITE(0,*) '*********************************************'
                                     DO JLEV=8,NFLEVL - 4
                                     WRITE(0,*) 'PRE,PV  , calcul\351e ,anomalie   : ',ZPRE(JLON,JGL,JLEV)," | ", &
                                    & ZPVO(JLON,JGL,JLEV)," | ",ZPVO0(JLON,JGL,JLEV)
                                     ENDDO
                                  ENDIF
                               ENDIF
                            ENDIF
                         ENDIF
                      ENDIF AFFIC
                   ENDIF
                ENDIF

!  Rajout
! ****************************************
!              IF(ZCOEF < 0.0)THEN

!                IF( (PLONG(JLON,JGL) <= lonmin1).AND.(PLONG(JLON,JGL) >= lonmin_ano)) THEN
!                   DO JLEV=3,NFLEVL - 4
!                   ZPVO0(JLON,JGL,JLEV)=ZPVO0(JLON,JGL,JLEV)*EXP(-(PLONG(JLON,JGL)-lonmin1)**2)
!                   ENDDO
!                ELSEIF ( (PLONG(JLON,JGL) >= lonmax1).AND.(PLONG(JLON,JGL) <= lonmax_ano) ) THEN
!                   DO JLEV=3,NFLEVL - 4
!                   ZPVO0(JLON,JGL,JLEV)=ZPVO0(JLON,JGL,JLEV)*EXP(-(PLONG(JLON,JGL)-lonmax1)**2)
!                   ENDDO
!                ENDIF
!
!              ENDIF
!
! Fin du rajout
! *************************************************

             ENDIF
          ENDIF

          


       ENDDO
    ENDDO

    RETURN
  END SUBROUTINE TROPO3D

  ! ***********************************************************************************************
  !                      SUBROUTINE TROPOIN : ecriture du PV dans un fichier
  ! ***********************************************************************************************

  SUBROUTINE TROPOIN(INDIC,ZPVO,PLONG,PLATI,NLOEN) 

    ! arguments de la subroutine
    REAL(KIND=JPRB),  DIMENSION(:,:,:), INTENT(IN) :: ZPVO
    REAL(KIND=JPRB),  DIMENSION(:,:)  , INTENT(IN) :: PLONG,PLATI
    INTEGER, DIMENSION(:)    , INTENT(IN) :: NLOEN
    INTEGER(KIND=JPIM) :: INDIC
    ! variables locales
    INTEGER(KIND=JPIM) :: JLON,JGL
    REAL(KIND=JPRB) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv

    ! lecture des coordonnees de calcul
    CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv)

    !      
    IF (INDIC ==4 ) THEN
       DO JGL=1,SIZE(NLOEN)
!          IF(PLATI(1,JGL) >= latmin)THEN
!             IF(PLATI(1,JGL) <= latmax)THEN
                DO JLON=1,NLOEN(JGL)
                 IF(PLATI(JLON,JGL) >= latmin)THEN
                 IF(PLATI(JLON,JGL) <= latmax)THEN
                   IF(PLONG(JLON,JGL) >= lonmin) THEN
                      IF(PLONG(JLON,JGL) <= lonmax) THEN
                         WRITE(69,*) PLONG(JLON,JGL), PLATI(JLON,JGL),INT(ZPVO(JLON,7,JGL)*1.E8)
                      ENDIF
                   ENDIF
!                ENDDO
             ENDIF
          ENDIF
       ENDDO
       ENDDO
    ENDIF
    !
    !
    RETURN
  END SUBROUTINE TROPOIN

  ! ***********************************************************************************************
  !                      SUBROUTINE QGINV2 : inversion du PV, sans nouvelle grille de pression
  ! ***********************************************************************************************

  SUBROUTINE QGINV2(NSEO,SCGMAP,NSPEC2,KTRONC,NFLEVL,ZSTAM, PSI, PSPVOR, PSPT, PSPVO, ICLSURF,VALH,VBH,NVALUE)
   !CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
   !
   !  ICLSURF=0: TOURBILLON  EN SURFACE IMPOSE
   !  ICLSURF=1: TEMPERATURE EN SURFACE IMPOSEE
   !
   !CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
   ! arguments de la subroutine
   INTEGER                    , INTENT(IN)    :: NFLEVL,NSPEC2,KTRONC
   REAL(KIND=JPRB), DIMENSION(:,:)     , INTENT(INOUT) :: PSPT,PSPVOR
   REAL(KIND=JPRB), DIMENSION(:,:)     , INTENT(OUT)   :: PSI
   REAL(KIND=JPRB), DIMENSION(:,:)     , INTENT(IN)    :: PSPVO
   REAL(KIND=JPRB), DIMENSION(0:NFLEVL), INTENT(IN)    :: ZSTAM
   REAL(KIND=JPRB), DIMENSION(0:NFLEVL), INTENT(IN)    :: VALH,VBH
   INTEGER  ,                   INTENT(IN)    :: ICLSURF
   INTEGER, DIMENSION(:)      , INTENT(IN)    :: NVALUE
   INTEGER(KIND=JPIM), DIMENSION(0:KTRONC)    , INTENT(IN)    :: NSEO
   REAL(KIND=JPRB), DIMENSION(:,:)     , INTENT(IN)    :: SCGMAP


   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,NFLEVL-25)      :: SIMO
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,NFLEVL-25)      :: SIMI ! SIMO**-1 
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25)             :: SIVP

   ! variables locales

   REAL(KIND=JPRB), DIMENSION(NFLEVL) :: ZSTAMB
   REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE   :: PSPVOP
   REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE   :: PSPVOPL
   REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE   :: PDSPVOPL
   REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE   :: PDSPVOP
   REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE   :: PPHIIM
   REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE   :: PPHIIM2
   REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE   :: PSPVO_F2


   REAL(KIND=JPRB), DIMENSION(NFLEVL-23,NSPEC2)              :: PSPVO_F
   REAL(KIND=JPRB), DIMENSION(NFLEVL-23,NSPEC2)              :: PSPVO_F3
   REAL(KIND=JPRB), DIMENSION(NFLEVL-23,NSPEC2)              :: PSPVO_F1
   REAL(KIND=JPRB), DIMENSION(NFLEVL-23,NFLEVL-23)          :: ZD
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,NFLEVL-25)          :: SIB
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25)                 :: ZFI
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25)                 :: ZFR
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,NFLEVL-25)          :: ZMO
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25+1)               :: IWO
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25+1)               :: ZWO


   REAL(KIND=JPRB),  DIMENSION(NFLEVL)                :: ZPR   ! grille verticale de pression
   REAL(KIND=JPRB),  DIMENSION(0:NFLEVL)              :: ZPRNI ! grille verticale de pression
   REAL(KIND=JPRB),  DIMENSION(NFLEVL)                :: ZNN   ! brunt-vaisala
   INTEGER(KIND=JPIM)                                 :: ISO, ISE
   REAL(KIND=JPRB),  DIMENSION(NFLEVL)                :: ZA,ZC ! coef pour resolution systeme tridiag
   INTEGER(KIND=JPIM)                                 :: ISO2,ISPCOL,KSTA,KEND

  !  Coefficients pour la resolution systeme pentadiagonal

   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,0:KTRONC)         :: ZBP
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,0:KTRONC)         :: ZE
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,0:KTRONC)         :: ZF
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,0:KTRONC)         :: ZES
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,0:KTRONC)         :: ZFS

   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,(KTRONC+1)*(KTRONC+2)/2,3)   :: SIHEG
   REAL(KIND=JPRB), DIMENSION(NFLEVL-25,KTRONC+1,2:3)                 :: SIHEG2
   REAL(KIND=JPRB), DIMENSION(NFLEVL)   :: SORTIE,SORTIE2
   REAL(KIND=JPRB), DIMENSION(NFLEVL)   :: SORTIE1
   INTEGER                                    :: ILUX
   INTEGER(KIND=JPIM)                                  :: KM,II,III,K,ISIGN


   REAL(KIND=JPRB),  DIMENSION(NFLEVL)                 :: PTHEI ! valeurs des champs sur grille I
   REAL(KIND=JPRB),  DIMENSION(NFLEVL)                 :: PTHEI_INT
   REAL(KIND=JPRB),  DIMENSION(NFLEVL,NSPEC2)          :: PVORI1
   REAL(KIND=JPRB), DIMENSION(NFLEVL-23,NSPEC2)         :: PPHIIM1
   INTEGER                                    :: IERR, JLEV, JLON, JN, JNM , NFLEVT! compteur de boucle
   REAL(KIND=JPRB)                                     :: ZPRE,ZPOIDS
   REAL(KIND=JPRB)                                     :: ZEPS,ZDET,ZSUM
   REAL(KIND=JPRB),  DIMENSION(2*(NFLEVL-25))               :: ZWORK

   !--------------------------------------------------------------------------------------------------
   ! 0. initilisations
   !--------------------------------------------------------------------------------------------------
   ZDET=0._JPRB
   IERR=0

   PVORI1(:,:)=0._JPRB
   PSPVO_F1(:,:)=0._JPRB

!   DO JN=1,NSPEC2
!      PSPVO_F(JN)=0._JPRB
!      PSPVO_F3(JN)=0._JPRB
!   ENDDO 

   !calcul du dernier niveau d'inversion (vers 850 a verifier)
    NFLEVT=NFLEVL - 23 


   !--------------------------------------------------------------------------------------------------
   ! 1. calcul des pressions
   !--------------------------------------------------------------------------------------------------


   DO JLEV=0,NFLEVL
      ZPRNI(JLEV)=RATM*VBH(JLEV)+VALH(JLEV)*1.E5_JPRB
   ENDDO
   DO JLEV=1,NFLEVL
      ZPR(JLEV)=0.5_JPRB*( ZPRNI(JLEV)+ZPRNI(JLEV-1) )
!      ZSTAMB(JLEV)=0.5_JPRB*(ZSTAM(JLEV)+ZSTAM(JLEV-1) )
   ENDDO
   ! calcul de l'increment pour une nouvelle grille


   !--------------------------------------------------------------------------------------------------
   ! 2. calcul de f(p)
   !--------------------------------------------------------------------------------------------------

   ! calcul de la stabilite
   DO JLEV=1,NFLEVL
      ZPRE=ZPRNI(JLEV)/RATM
      ! ZNN=(theta_0 * N / g )**2
!!      ZNN(JLEV)=-ZPRNI(JLEV)/RD*0.5_JPRB*(ZSTAM(JLEV)+ZSTAM(JLEV+1))*(ZPRE)**(-RKAPPA)
        ZNN(JLEV)=-ZPRNI(JLEV)/RD*ZSTAM(JLEV)*(ZPRE)**(-RKAPPA)
   ENDDO
   ! Initialisation de la structure verticale de la matrice B
      DO JLEV=1,NFLEVT
       DO JLON=1,NFLEVT
          ZD(JLEV,JLON)=0._JPRB
       ENDDO
      ENDDO
   ! calcul des coefficients de la matrice d'inversion
   DO JLEV=2,NFLEVL-1
      ZA(JLEV)=ZNN(JLEV-1)/( ZPR(JLEV)-ZPR(JLEV-1) )
      ZA(JLEV)=ZA(JLEV) /( ZPRNI(JLEV) -ZPRNI(JLEV-1) )
      ZC(JLEV)=ZNN(JLEV)/( ZPR(JLEV+1)-ZPR(JLEV) )
      ZC(JLEV)=ZC(JLEV) /( ZPRNI(JLEV) -ZPRNI(JLEV-1) )
   ENDDO
   ZA(1)=ZA(2)
   ZC(1)=ZC(2)

   ! Calcul de la matrice B
      DO JLEV=2,NFLEVT-1
         ZD(JLEV,JLEV)=(-ZA(JLEV)-ZC(JLEV))/ZSTAM(JLEV)**2
         ZD(JLEV,JLEV+1)=ZC(JLEV)/ZSTAM(JLEV)**2
         ZD(JLEV,JLEV-1)=ZA(JLEV)/ZSTAM(JLEV)**2
      ENDDO

   ! Prise en compte des conditions aux limites et modification de la matrice B 

     IF(ICLSURF == 0) THEN
       WRITE(81,*) 'Pas de modification de la matrice initiale'
     ELSE
       ZD(2,2)=-ZC(2)/ZSTAM(2)**2
       ZD(NFLEVT-1,NFLEVT-1)=-ZA(NFLEVT-1)/ZSTAM(NFLEVT-1)**2
     ENDIF



   ! Stockage de la matrice
     DO JLEV=1,NFLEVT-2
        DO JLON=1,NFLEVT-2
         SIB(JLON,JLEV)=ZD(JLON+1,JLEV+1)
        ENDDO
     ENDDO

   ! Solve eigen problem

     CALL EIGSOL(NFLEVT-2,NFLEVT-2,SIB,ZFR,ZFI,1,ZMO,IWO,ZWO,IERR)

     IF (IERR /= 0) THEN
       CALL ABOR1('ABORT in EIGSOL')
     ENDIF 
  
     CALL SCORDO (NFLEVT-2,ZFR,ZFI,ZMO,SIB)

   ! Vecteurs propres de B

    DO JLEV=1,NFLEVT-2
        DO JLON=1,NFLEVT-2
           SIMO(JLEV,NFLEVT+1-2-JLON)=ZMO(JLEV,JLON)
        ENDDO
     ENDDO

   ! Valeurs propres de B

     DO JLEV=1,NFLEVT-2
        SIVP(NFLEVT-2+1-JLEV) = ZFR(JLEV)
     ENDDO


! Normalize the modes


   DO JLEV=1,NFLEVT-2
       ZSUM=0.0
       DO JLON=1,NFLEVT-2
          ZSUM=ZSUM+SIMO(JLON,JLEV)*SIMO(JLON,JLEV)
       ENDDO
       ZSUM=ZSUM**0.5
       DO JLON=1,NFLEVT-2
          SIMO(JLON,JLEV)=SIMO(JLON,JLEV)/ZSUM
       ENDDO
   ENDDO   

  ! Verification du signe des modes verticaux
     DO JLEV=1,NFLEVT-2
        ISIGN= +1
        IF (SIMO(NFLEVT-2,JLEV) < 0._JPRB) ISIGN=-ISIGN
        IF(ISIGN == -1) THEN
          DO JLON=1,NFLEVT-2
            SIMO(JLON,JLEV)=-SIMO(JLON,JLEV)
          ENDDO
        ENDIF
     ENDDO




     DO JLEV=1,NFLEVT-2
        DO JLON=1,NFLEVT-2
           ZMO(JLEV,JLON) = SIMO(JLEV,JLON)
        ENDDO
     ENDDO

   ! Inversion de la matrice des vecteurs propres SIMO 

    ZEPS = 100._JPRB*TINY(1._JPRB)
    
    CALL MINV(ZMO,NFLEVT-2,NFLEVT-2,ZWORK,ZDET,ZEPS,0,1)

    DO JLEV=1,NFLEVT-2
        DO JLON=1,NFLEVT-2
           SIMI(JLEV,JLON) = ZMO(JLEV,JLON)
        ENDDO
    ENDDO


!!! ###########################################################
   ! on passe de T a theta
   IF(ICLSURF == 1) THEN
   DO JNM=1,NSPEC2
        PSPT(NFLEVL-1,JNM)=PSPT(NFLEVL-1,JNM)*(ZPR(NFLEVT-1)*ZUSRATM)**(-RKAPPA)
   ENDDO
   ELSE
   DO JNM=1,NSPEC2
        PSPT(NFLEVL-1,JNM)=0.
   ENDDO
   ENDIF

!--------------------------------------------------------------------------------------------------
!      3.  Resolution de l'equation M2 f + d2/dP2 f = P(k), M2 etant une matrice pentadiagonale.
!--------------------------------------------------------------------------------------------------
!   L'operateur (M2+SIVP) est un operateur matriciel symetrique pentadiagonal. 
!La factorisation LU de cette matrice est calculee, ou L est une matrice triangulaire inferieure tridiagonale, U est une matrice triangulaire superieure tridiagonale avec les coefficients egaux a 1 sur la diagonale principale.
! Tous les coefficients utiles de L et U sont stockes dans le tableau SIHEG
!-------------------------------------------------------------------------------------------------------

!   Initialisation


    PPHIIM1(:,:)=0._JPRB
      
     DO JLEV=1,NFLEVT-2
          DO JNM=1,KTRONC+1
             SIHEG2(JLEV,JNM,2)=0._JPRB
             SIHEG2(JLEV,JNM,3)=0._JPRB
          ENDDO
     ENDDO

     ILUX=(KTRONC+1)*(KTRONC+2)/2

! 
     DO JLEV=1,NFLEVT-2
        DO JNM=1,ILUX
           SIHEG(JLEV,JNM,1)=0._JPRB
           SIHEG(JLEV,JNM,2)=0._JPRB
           SIHEG(JLEV,JNM,3)=0._JPRB
        ENDDO
     ENDDO

!! On decompose une matrice pentadiagonale non symetrique (M**2.Laplacien' + a(l)) en produit de 2 matrices tridiagonales. 
!!Ici, l'onde zonale m=0 n'est pas traite differement des autres ondes: pour l'onde totale n=0, Laplacien' est equivalent a une multiplication par 0. 
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       ISO=NSEO(0)
       DO JLEV=1,NFLEVT-2
          DO JN=0,KTRONC
             ISE=ISO+JN+1
             ZBP(JLEV,JN)=SIVP(JLEV)+RLAPDI(JN)*SCGMAP(ISE,1)/COZERO**2
          ENDDO
          DO JN=0,KTRONC-1
             ISE=ISO+JN+1
             ZE(JLEV,JN)=+RLAPDI(JN+1)*SCGMAP(ISE,2)/COZERO**2
             ZES(JLEV,JN)=+RLAPDI(JN)*SCGMAP(ISE,2)/COZERO**2
          ENDDO
          DO JN=0,KTRONC-2
             ISE=ISO+JN+1
             ZF(JLEV,JN)=+RLAPDI(JN+2)*SCGMAP(ISE,3)/COZERO**2
             ZFS(JLEV,JN)=+RLAPDI(JN)*SCGMAP(ISE,3)/COZERO**2
          ENDDO
      ENDDO

     CALL SUHER(KTRONC+1,NFLEVT-2,NFLEVT-2,ZBP(1,0),ZE(1,0),ZES(1,0),ZF(1,0),ZFS(1,0),SIHEG(1,ISO+1,1),SIHEG(1,ISO+1,2), &
          & SIHEG(1,ISO+1,3),SIHEG2(1,1,2),SIHEG2(1,1,3))
!===================================================================
!===================================================================
!


       DO JNM=1,KTRONC
          ISO=NSEO(JNM)
          DO JLEV=1,NFLEVT-2
             DO JN=JNM,KTRONC
                ISE = ISO+JN+1-JNM
                ZBP(JLEV,JN)=SCGMAP(ISE,1)/COZERO**2+SIVP(JLEV)*RLAPIN(JN)
                ZE(JLEV,JN)=SCGMAP(ISE,2)/COZERO**2
                ZF(JLEV,JN)=SCGMAP(ISE,3)/COZERO**2
             ENDDO
          ENDDO

          CALL SUHES(KTRONC+1-JNM,NFLEVT-2,NFLEVT-2,ZBP(1,JNM),ZE(1,JNM),ZF(1,JNM),SIHEG(1,ISO+1,1),SIHEG(1,ISO+1,2), &
         & SIHEG(1,ISO+1,3))

      ENDDO


! Computes right hand side of the equation
! On calcule la correction de geopotentiel en bas

     DO JN=3,NSPEC2

       IF(ICLSURF == 0) THEN
        PSPVO_F(NFLEVT,JN)=ZC(NFLEVT-1)*PSPVOR(NFLEVL,JN)/ZSTAM(NFLEVT)/COZERO
        PSPVO_F3(NFLEVT,JN)=PSPVOR(NFLEVL,JN)/ZSTAM(NFLEVT)/COZERO 
       ELSE
        ZPOIDS= COZERO*ZNN(NFLEVT-1)/(ZPR(NFLEVT)-ZPR(NFLEVT-1))
        PSPVO_F(NFLEVT,JN)=ZC(NFLEVT-1)*PSPT(NFLEVL-1,JN)/ZPOIDS
        PSPVO_F3(NFLEVT,JN)=PSPT(NFLEVL-1,JN)/ZPOIDS
       ENDIF



       DO JLEV=1,NFLEVT-2
          PSPVO_F1(JLEV,JN)=-PSPVO(JLEV+1,JN)/ZSTAM(JLEV+1)**2
       ENDDO

       PSPVO_F1(1,JN)=-PSPVO(2,JN)/ZSTAM(2)**2
       PSPVO_F1(NFLEVT-2,JN)=-PSPVO(NFLEVT-1,JN)/ZSTAM(NFLEVT-1)**2-PSPVO_F(NFLEVT,JN)/ZSTAM(NFLEVT-1)**2

     ENDDO


! Rajout du 2 mars
    III=1
    DO JNM=0,KTRONC



      KSTA=III
      KEND=KSTA+2*(KTRONC+1-JNM)-1
      III=III+2*(KTRONC-JNM+1)
      ISPCOL=KEND-KSTA+1
      ALLOCATE(PSPVOPL(NFLEVT-2,JNM:KTRONC,2))
      ALLOCATE(PDSPVOPL(NFLEVT-2,JNM:KTRONC,2))
      ALLOCATE(PDSPVOP(NFLEVT-2,KSTA:KEND))
      ALLOCATE(PPHIIM(NFLEVT-2,KSTA:KEND))
      ALLOCATE(PPHIIM2(NFLEVT,KSTA:KEND))
      ALLOCATE(PSPVO_F2(NFLEVT-2,KSTA:KEND))
      ALLOCATE(PSPVOP(NFLEVT-2,KSTA:KEND))


!Initialisation des tableaux

      PSPVOP(:,:)=0._JPRB
      PSPVOPL(:,:,:)=0._JPRB
      PDSPVOPL(:,:,:)=0._JPRB
      PDSPVOP(:,:)=0._JPRB
      PPHIIM(:,:)=0._JPRB
      PPHIIM2(:,:)=0._JPRB
      PSPVO_F2(:,:)=0._JPRB

! Fin initialisation
      ISO=NSEO(JNM)
      ISO2=0
      II=MIN(1,JNM)+1

      IF (JNM > 0) THEN
         DO JLEV=1,NFLEVT-2
             DO JN=KSTA,KEND
               PSPVO_F2(JLEV,JN)=PSPVO_F1(JLEV,JN)*RLAPIN(NVALUE(JN))
             ENDDO
         ENDDO
      ELSE
         DO JLEV=1,NFLEVT-2
            DO JN=KSTA,KEND
             PSPVO_F2(JLEV,JN)=PSPVO_F1(JLEV,JN)
            ENDDO
         ENDDO
      ENDIF


! Current space ------> vertical eigenmodes space

! Le membre de droite de l'equation (1) = PSPVO est recalcule en tenant compte des conditions aux limites puis multiplie par SIMI: SPVOP=SIMI*(PSPVO+cond limites). 
!Ce resultat est alors multiplie par l'inverse de l'operateur symetrique pentadiagonal (M2+SIVP) (resolution de 2 systemes triangulaires tridiagonaux par le sous programme MXTURS).
! Cela donne SIMI*f. En multipliant par SIMO, on obtient f. 



     CALL MXMAOP(SIMI,1,NFLEVT-2,PSPVO_F2,1,NFLEVT-2,PSPVOP,1,NFLEVT-2,NFLEVT-2,NFLEVT-2,ISPCOL)

! Inversion of two tridiagonal systems  ----> SIMI*f

       DO JLEV=1,NFLEVT-2
          DO JN=JNM,KTRONC
             ISE=KSTA+2*(JN-JNM)
             PSPVOPL(JLEV,JN,1:2)=PSPVOP(JLEV,ISE:ISE+1)
          ENDDO
       ENDDO

       IF (JNM>0) THEN

       CALL MXTURS(KTRONC+1-JNM,NFLEVT-2,NFLEVT-2,II,SIHEG(1,ISO+1,1),SIHEG(1,ISO+1,2),SIHEG(1,ISO+1,3),PSPVOPL,PDSPVOPL)
       ELSE
   !  Inversion of a non symetric matrix

       CALL MXTURE(KTRONC+1-JNM,NFLEVT-2,NFLEVT-2,II,-2,.TRUE.,SIHEG(1,ISO+1,1),SIHEG(1,ISO+1,2),SIHEG(1,ISO+1,3),PSPVOPL,PDSPVOPL)
       CALL MXTURE(KTRONC+1-JNM,NFLEVT-2,NFLEVT-2,II,3,.FALSE.,SIHEG(1,ISO+1,1),SIHEG2(1,ISO2+1,2),SIHEG2(1,ISO2+1,3),PSPVOPL, &
       & PDSPVOPL) 

       ENDIF

       DO JLEV=1,NFLEVT-2
          DO JN=JNM,KTRONC
             ISE=KSTA+2*(JN-JNM)
             PDSPVOP(JLEV,ISE:ISE+1)=PDSPVOPL(JLEV,JN,1:2)
          ENDDO
       ENDDO

       
! Vertical eigenmode space ----> current space

      CALL MXMAOP(SIMO,1,NFLEVT-2,PDSPVOP,1,NFLEVT-2,PPHIIM,1,NFLEVT-2,NFLEVT-2,NFLEVT-2,ISPCOL)

!
!

! Une fois qu'on a calcule le f de l'equation (1), les equations 16 et 18 de l'article de Ph.Arbogast fournissent le nouveau tourbillon et la temperature. 
!La multiplication spectrale par M2 est executee par le produit d'une matrice pentadiagonale par un vecteur contenant des coefficients spectraux

     DO JN=KSTA,KEND

         DO JLEV=2,NFLEVT-1
            PPHIIM2(JLEV,JN)=PPHIIM(JLEV-1,JN)
         ENDDO


         IF (ICLSURF == 0) THEN
             PPHIIM2(1,JN)=0._JPRB
             PPHIIM2(NFLEVT,JN)=PSPVO_F3(NFLEVT,JN)
         ELSE
             PPHIIM2(1,JN)=PPHIIM2(2,JN)
             PPHIIM2(NFLEVT,JN)=PPHIIM2(NFLEVT-1,JN)+PSPVO_F3(NFLEVT,JN)
         ENDIF
       ENDDO

      DO JLEV=1,NFLEVT
         DO JN=KSTA,KEND
             PPHIIM1(JLEV,JN)=PPHIIM2(JLEV,JN)
         ENDDO
      ENDDO

      DEALLOCATE(PSPVOP)
      DEALLOCATE(PSPVOPL)
      DEALLOCATE(PDSPVOPL)
      DEALLOCATE(PDSPVOP)
      DEALLOCATE(PPHIIM)
      DEALLOCATE(PPHIIM2) 
      DEALLOCATE(PSPVO_F2)


  ENDDO


  DO JNM=3,NSPEC2

         DO JLEV=1,NFLEVT
            PVORI1(JLEV,JNM)=PPHIIM1(JLEV,JNM)*ZSTAM(JLEV)
         ENDDO
         DO JLEV=NFLEVT+1,NFLEVL
            PVORI1(JLEV,JNM)=FLOAT(NFLEVL-JLEV)*PVORI1(NFLEVT,JNM)/FLOAT(NFLEVL-NFLEVT+1)
         ENDDO
         ! on modifie theta
         DO JLEV=1,NFLEVT-1
            ZPOIDS= COZERO*ZNN(JLEV)/( ZPR(JLEV+1)-ZPR(JLEV))
            PTHEI_INT(JLEV)=ZPOIDS*(PPHIIM1(JLEV+1,JNM)-PPHIIM1(JLEV,JNM))
         ENDDO
         DO JLEV=1,NFLEVT-1
            PTHEI(JLEV)=PTHEI_INT(JLEV)
         ENDDO
         DO JLEV=NFLEVT,NFLEVL
            PTHEI(JLEV)=PTHEI(NFLEVT-1)
         ENDDO

! Affichage pour control: PV=P'
         ! affichage pour controle
         IF(JNM == 21) THEN
            WRITE(81,*)'--------',JNM,'------------'
            WRITE(81,*)'JNM,JLEV,PTHEI(JLEV),PVORI1(JLEV,JNM),PPHII(JLEV,JNM)='
            DO JLEV=1,NFLEVT
            WRITE(81,*)JNM,JLEV,PTHEI(JLEV),PVORI1(JLEV,JNM),PPHIIM1(JLEV,JNM)
            ENDDO
         ENDIF


         ! on repasse sur la grille modele
         DO JLEV=1,NFLEVL
            PSPT(JLEV,JNM)=PTHEI(JLEV)
            PSI(JLEV,JNM)=PVORI1(JLEV,JNM)
         ENDDO
      ENDDO

      !--------------------------------------------------------------------------------------------------
      !      Fin boucle sur le nombre d'onde
      !--------------------------------------------------------------------------------------------------

      ! on repasse a la temperature
      DO JLEV=1,NFLEVL
         DO JNM=1,NSPEC2
            PSPT(JLEV,JNM)=PSPT(JLEV,JNM)*(ZPR(JLEV)*ZUSRATM)**RKAPPA
         ENDDO
      ENDDO
      ! affichage pour controle
      IF (LVERBOSE) THEN
         WRITE(81,*)'solution dans qginv sur la grille finale'
         WRITE(81,*)"JLEV","PSPT(JLEV)", "PSPVOR(JLEV)", "PSPVO(JLEV)"
         DO JLEV=1,NFLEVL
            WRITE(81,*)JLEV,PSPT(JLEV,21),PSPVOR(JLEV,21),PSPVO(JLEV,21)
         ENDDO
      ENDIF
   RETURN
 END SUBROUTINE QGINV2

  ! ***********************************************************************************************
  !                      SUBROUTINE CALCUL PRESSION
  ! ***********************************************************************************************

  SUBROUTINE CALCUL_PRESSION(NFLEVL,ZPRE,ZT,ZT_ANO,ZPSI_ANO,ZPS,ZPS_ANO_M,ZPS_ANO_B,VALH,VBH,NLOEN,PLONG,PLATI,PREFER)
    ! on calcule l'anomalie de pression de surface correspondante a l'anomalie
    ! de temperature precedemment calculee, pour cela on integre sur la verticale la linearisation
    ! de d(Phi)=d(RTln(P)) sous contrainte que Phi au somment de la couche ne soit pas modifie, i.e. 
    ! que le membre de gauche vale 0 une fois integre.
    ! arguments de la subroutine
    REAL(KIND=JPRB),  DIMENSION(:,:),     INTENT(IN)    :: PLONG,PLATI
    INTEGER,                     INTENT(IN)    :: NFLEVL
    REAL(KIND=JPRB), DIMENSION(:,:,:)   , INTENT(IN)    :: ZPRE
    REAL(KIND=JPRB), DIMENSION(:,:)     , INTENT(IN)    :: ZPS
    REAL(KIND=JPRB), DIMENSION(:,:)     , INTENT(INOUT) :: ZPS_ANO_M
    REAL(KIND=JPRB), DIMENSION(:,:)     , INTENT(INOUT) :: ZPS_ANO_B
    REAL(KIND=JPRB), DIMENSION(:,:,:)   , INTENT(IN)    :: ZT, ZT_ANO, ZPSI_ANO
    REAL(KIND=JPRB), DIMENSION(0:NFLEVL), INTENT(IN)    :: VALH,VBH
    REAL(KIND=JPRB),                      INTENT(IN)    :: PREFER        ! pression de reference coordonne hybride
    INTEGER, DIMENSION(:),       INTENT(IN)    :: NLOEN
    LOGICAL                                    :: L_ANO
    ! variables locales
    INTEGER                                    :: JLEV,JLON,JGL,JLEV_850  ! compteur de boucle
    REAL(KIND=JPRB)                                     :: A,B,C          ! trois termes a calculer
    REAL(KIND=JPRB)                                     :: PTOP,PBOTTOM   ! pression aux limites
    REAL(KIND=JPRB)                                     :: ZT_MID, ZT_ANO_MID, ZPRE_MID,VBH_MID
    ! coordonnees de calcul
    REAL(KIND=JPRB) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv

    ! lecture des coordonnees de calcul
    CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv)

    ! on integre verticalement => 3 termes a calculer
    DO JGL=1,SIZE(PLONG,2)
       DO JLON=1,NLOEN(JGL)
          A=0._JPRB
          B=0._JPRB
          C=0._JPRB
          ZT_ANO_MID=0._JPRB
          ZT_MID=0._JPRB
          ZPRE_MID=0._JPRB
          VBH_MID=0._JPRB
          DO JLEV=SIZE(ZPRE,3),1,-1
             ! calcul des pressions aux limites de la couche
             PTOP   =PREFER*VALH(JLEV-1)+VBH(JLEV-1)*ZPS(JLON,JGL)
!             IF (JLEV==1) PTOP=PREFER*VALH(JLEV)/(2+2.5) ! voir ROUTINE ARPEGE GPPREF
             PBOTTOM=PREFER*VALH(JLEV)  +VBH(JLEV)  *ZPS(JLON,JGL)
             ! calcul des termes milieux des niveaux
             ZT_MID=ZT(JLON,JGL,JLEV)
             ZT_ANO_MID=ZT_ANO(JLON,JGL,JLEV)
             IF (ZT_ANO_MID.NE.0.0) L_ANO=.TRUE.
!!             ZPRE_MID=EXP((PBOTTOM*LOG(PBOTTOM)-PTOP*LOG(PTOP))/(PBOTTOM-PTOP)-1) ! voir ROUTINE ARPEGE GPPREF
             IF (JLEV==1) THEN
               ZPRE_MID=PREFER*VALH(JLEV)/EXP(1.)
             ELSE
              ZPRE_MID=EXP((PBOTTOM*LOG(PBOTTOM)-PTOP*LOG(PTOP))/(PBOTTOM-PTOP)-1) ! voir ROUTINE ARPEGE GPPREF
             ENDIF
             VBH_MID=(VBH(JLEV)+VBH(JLEV-1))/2
             ! terme en beta*T/(P**2)*d(P)
             A=A+VBH_MID*ZT_MID/(ZPRE_MID**2)*(PTOP-PBOTTOM)
             ! terme en delta T/P*d(P)
             B=B+ZT_ANO_MID/ZPRE_MID*(PTOP-PBOTTOM)
             ! terme en T/P*d(beta)
             C=C+ZT_MID/ZPRE_MID*(VBH(JLEV-1)-VBH(JLEV))
          END DO
          ZPS_ANO_M(JLON,JGL)=B/(A-C)
          ! on calcule delta(Psol)=B/(A-C)
          IF(PLATI(JLON,JGL) >= latmin_surv)THEN
             IF(PLATI(JLON,JGL) <= latmax_surv)THEN
                IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                   IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                      IF (L_ANO) THEN
                         WRITE(81,*) "Lon,Lat,Valeur de la correction de pression de surface : ",PLONG(JLON,JGL),PLATI(JLON,JGL), &
                         & B/(A-C)
                         WRITE(81,*) "ZT_ANO integre sur la colonne : ",SUM(ZT_ANO(JLON,JGL,:))
                      ELSE
                         WRITE(81,*) "Pas de correction de pression de surface car anomalie de T nulle."
                      ENDIF
                   ENDIF
                ENDIF
             ENDIF
          ENDIF
       END DO
    END DO

!
! Calcul de l'anomalie de pression a partir de l'equation
!  psi_ano(level=850hPa=ZCOEF*COZERO*p(850hPa)/(R*ZT(850hPa)*VBH(850hPa))
! issue de l'equation de balance geostrophique
      DO JGL=1,SIZE(PLONG,2)
       DO JLON=1,NLOEN(JGL)
! Calcul du niveau modele JLEV_850 equivalent aun niveau 850hPa
!
          DO JLEV=NFLEVL-3,2,-1
            IF (ZPRE(JLON,JGL,JLEV).GE.85000.AND.ZPRE(JLON,JGL,JLEV-1).LE.85000) THEN       
              JLEV_850=JLEV
            ENDIF
          ENDDO

          PTOP   =PREFER*VALH(JLEV_850-1)+VBH(JLEV_850-1)*ZPS(JLON,JGL)
          PBOTTOM=PREFER*VALH(JLEV_850)  +VBH(JLEV_850)  *ZPS(JLON,JGL)
          ! calcul des termes milieux des niveaux
          ZT_MID=ZT(JLON,JGL,JLEV_850)
          ZT_ANO_MID=ZT_ANO(JLON,JGL,JLEV_850)
          ZPRE_MID=EXP((PBOTTOM*LOG(PBOTTOM)-PTOP*LOG(PTOP))/(PBOTTOM-PTOP)-1)
          ZPS_ANO_B(JLON,JGL)=ZPSI_ANO(JLON,JGL,JLEV_850)*COZERO*ZPRE_MID/(VBH(JLEV_850)*ZT_MID*RD)
          IF(PLATI(JLON,JGL) >= latmin_surv)THEN
            IF(PLATI(JLON,JGL) <= latmax_surv)THEN
              IF(PLONG(JLON,JGL) >= lonmin_surv) THEN
                 IF(PLONG(JLON,JGL) <= lonmax_surv) THEN
                    IF (L_ANO) THEN
                     WRITE(81,*) "Lon,Lat,Valeur de la correction de pression de surface (balance),ZPSI_ANO,ZPRE_MID,JLEV_850 : ", &
                     & PLONG(JLON,JGL),PLATI(JLON,JGL),ZPS_ANO_B(JLON,JGL),ZPSI_ANO(JLON,JGL,JLEV_850),ZPRE_MID,JLEV_850
                      ENDIF
                   ENDIF
                ENDIF
             ENDIF
          ENDIF

      ENDDO
    ENDDO


    WRITE(81,*) "Calcul des corrections de pression fini"
    RETURN
  END SUBROUTINE CALCUL_PRESSION

END MODULE FONCTIONS_INVERSION
