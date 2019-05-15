MODULE FONCTIONS_DONNEES

  ! ***********************************************************************************************
  !                                DOCUMENTATION
  ! *********************************************************************************************** 

  ! <date>25/11/03</date>
  ! <author>F. Crépin</author>

  ! Compilation : utliiser gmkpack
  
  ! Objet :
  ! <subject>Contient diverses fonctions de lecture des fichiers arpège.</subject>

  ! ***********************************************************************************************
  !                                FIN DE DOCUMENTATION
  ! ***********************************************************************************************


  USE CONSTANTES
  USE FONCTIONS_TFL
  USE PARKIND1, ONLY : JPIM, JPRB, JPRD

  IMPLICIT NONE

CONTAINS

  SUBROUTINE LIRE_CADRE(CNAME, CNOM,KTYPTR, PSLAPO, PCLOPO, PSLOPO,&
       PCODIL, KTRONC, KNLATI, KNXLON, KNLOPA, &
       KNOZPA, PSINLA, NFLEVL, PREFER, PAHYBR, &
       PBHYBR, LDGARD )
    ! arguments de la subroutine
    CHARACTER(LEN=*) :: CNAME
    CHARACTER(LEN=*) :: CNOM
    INTEGER  :: KTYPTR, KTRONC, KNLATI, KNXLON
    INTEGER, DIMENSION(NLONMAX)  :: KNLOPA 
    INTEGER, DIMENSION(NZONMAX)  :: KNOZPA 
    REAL(KIND=JPRB),  DIMENSION(NLATMAX)  :: PSINLA
    REAL(KIND=JPRB),  DIMENSION(0:NLEVVER) :: PAHYBR, PBHYBR
    REAL(KIND=JPRB)    :: PSLAPO, PCLOPO, PSLOPO, PCODIL, PREFER
    LOGICAL   :: LDGARD
    INTEGER :: NFLEVL
    ! variables locales
    INTEGER :: J
    INTEGER :: irep
    INTEGER :: KNBARTI

    ! Ouverture du fichier arpége en entrée
    CALL FAITOU(irep,112,.TRUE.,CNAME,'UNKNOWN',.TRUE.,.TRUE.,2,1,KNBARTI,'CADRE.PERTURB')

    CALL FACAGE( "CADRE.PERTURB",.TRUE.)
    CALL FACIES( "CADRE.PERTURB",KTYPTR, PSLAPO, PCLOPO, PSLOPO,&
         PCODIL, KTRONC, KNLATI, KNXLON, KNLOPA, &
         KNOZPA, PSINLA, NFLEVL, PREFER, PAHYBR, &
         PBHYBR, LDGARD )
    IF (LVERBOSE) THEN
       WRITE(81,*) "données du cadre : "
       WRITE(81,*) "KTYPTR=",KTYPTR
       WRITE(81,*) "PSLAPO=",PSLAPO
       WRITE(81,*) "PCLOPO=",PCLOPO
       WRITE(81,*) "PSLOPO=",PSLOPO
       WRITE(81,*) "PCODIL=",PCODIL
       WRITE(81,*) "KTRONC=",KTRONC
       WRITE(81,*) "KNLATI=",KNLATI
       WRITE(81,*) "KNXLON=",KNXLON
       WRITE(81,*) "KNLOPA=",KNLOPA(:)
       WRITE(81,*) "KNOZPA=",KNOZPA(:)
       WRITE(81,*) "KNIVER=",NFLEVL
       WRITE(81,*) "PREFER=",PREFER
       WRITE(81,*) "PAHYBR=",PAHYBR(:)
       WRITE(81,*) "PBHYBR=",PBHYBR(:)
       WRITE(81,*) "LDGARD=",LDGARD
    ENDIF

    ! fabrication du tableau des longitudes par parallèle de pole à pole
    DO J=1,KNLATI/2
       KNLOPA(KNLATI/2+J)=KNLOPA(KNLATI/2-J+1)
       PSINLA(KNLATI/2+J)=-PSINLA(KNLATI/2-J+1)
    ENDDO

    ! Fermeture du fichier arpège d'entrée
    CALL FAIRME(irep,112,'UNKNOWN') 

  END SUBROUTINE LIRE_CADRE

  SUBROUTINE LISTER_DONNEES(CNAME)
    ! arguments de la subroutine
    CHARACTER(LEN=*) :: CNAME
    ! variables locales
    INTEGER :: irep,KNBARTI
    ! arguments de FADIES
    INTEGER, DIMENSION(11) :: KDATEF
    
    CALL FAITOU(irep,112,.TRUE.,CNAME,'UNKNOWN',.TRUE.,.TRUE.,2,1,KNBARTI,'CADRE.PERTURB')
    ! sortie de la date pour contrôle
    CALL FADIES(irep,112,KDATEF)
    WRITE(81,*) "DATE : ",KDATEF
    ! on liste le contenu du fichier
    CALL LFILAF ( irep, 112, 1 )
    ! Fermeture du fichier arpège d'entrée
    CALL FAIRME(irep,112,'UNKNOWN') 

  END SUBROUTINE LISTER_DONNEES

  ! subroutine de lecture des données point de grille
  SUBROUTINE LIRE_DONNEES_BRUT(I_NBC,C_INTITULE,PSPFIELD,CNAME,NFLEVL)
    ! arguments de la subroutine
    INTEGER :: I_NBC
    CHARACTER(LEN=12),DIMENSION(:) :: C_INTITULE
    REAL(KIND=JPRB), DIMENSION(:,:,:) :: PSPFIELD
    CHARACTER(LEN=*) :: CNAME
    INTEGER :: NFLEVL
    ! variables locales
    INTEGER :: J,JLEV
    INTEGER :: irep,KNBARTI
    CHARACTER (len=4) :: cpref
    CHARACTER (len=3) :: cnum
    CHARACTER (len=12) :: cnom
    CHARACTER (len=16) :: cfi
    ! arguments de FADIES
    INTEGER, DIMENSION(11) :: KDATEF
    
    CALL FAITOU(irep,112,.TRUE.,CNAME,'UNKNOWN',.TRUE.,.TRUE.,2,1,KNBARTI,'CADRE.PERTURB')
    ! sortie de la date pour contrôle
    CALL FADIES(irep,112,KDATEF)
    WRITE(81,*) "DATE : ",KDATEF

    ! Lecture des champs utilisés
    ! on boucle sur les champs à lire
    FIELD_LOOP:DO J=1,I_NBC
       IF (LVERBOSE) WRITE(81,*) "J=",J
       ! on boucle sur les paramètres pour remplir les champs utiles
       LEVEL_LOOP:DO JLEV=NFLEVL,1,-1
          IF (LVERBOSE) WRITE(81,*) "JLEV=",JLEV
          ! création du nom du champ à lire
          WRITE(cnum,'(i3.3)') JLEV
          IF (J==1) THEN
             cpref='SURF'
          ELSE
             WRITE(cnum,'(i3.3)') jlev
             cpref='S'//cnum
          ENDIF
          cnom=C_INTITULE(j)
          cfi=cpref//TRIM(ADJUSTL(cnom))
          IF (LVERBOSE) WRITE(81,*) "Lecture de ",cfi 
          ! lecture du champ
          CALL FACILE(irep,112,cpref,JLEV,cnom,PSPFIELD(JLEV,:,J),.TRUE.)
          ! si le champ est la pression de surface, alors on ne lit qu'une fois
          IF (J==1) EXIT
       ENDDO LEVEL_LOOP
    ENDDO FIELD_LOOP

    ! Fermeture du fichier arpège d'entrée
    CALL FAIRME(irep,112,'UNKNOWN') 

  END SUBROUTINE LIRE_DONNEES_BRUT

  ! subroutine d'écriture des données
  SUBROUTINE ECRIRE_DONNEES_BRUT(I_NBC,C_INTITULE,PSPFIELD,CNAME,NFLEVL)
    ! arguments de la subroutine
    INTEGER :: I_NBC
    CHARACTER(LEN=12),DIMENSION(:) :: C_INTITULE
    REAL(KIND=JPRB), DIMENSION(:,:,:) :: PSPFIELD
    CHARACTER(LEN=*) :: CNAME
    INTEGER :: NFLEVL
    ! variables locales
    INTEGER :: J,JLEV
    INTEGER :: irep,KNBARTI
    CHARACTER (len=4) :: cpref
    CHARACTER (len=3) :: cnum
    CHARACTER (len=12) :: cnom
    CHARACTER (len=16) :: cfi
    ! arguments de FADIES
    INTEGER, DIMENSION(11) :: KDATEF

    WRITE(81,*) "On commence ECRIRE_DONNEES"
    CALL FAITOU(irep,112,.TRUE.,CNAME,'UNKNOWN',.TRUE.,.TRUE.,2,1,KNBARTI,'CADRE.PERTURB')
    ! sortie de la date pour contrôle
    CALL FADIES(irep,112,KDATEF)
    WRITE(81,*) "DATE : ",KDATEF

    ! Lecture des champs utilisés
    ! on boucle sur les champs à lire
    FIELD_LOOP:DO J=1,I_NBC
       IF (LVERBOSE) WRITE(81,*) "J=",J
       ! on boucle sur les paramètres pour remplir les champs utiles
       LEVEL_LOOP:DO JLEV=NFLEVL,1,-1
          IF (LVERBOSE) WRITE(81,*) "JLEV=",JLEV
          ! création du nom du champ à lire
          WRITE(cnum,'(i3.3)') JLEV
          IF (J==1) THEN
             cpref='SURF'
          ELSE
             WRITE(cnum,'(i3.3)') jlev
             cpref='S'//cnum
          ENDIF
          cnom=C_INTITULE(j)
          cfi=cpref//TRIM(ADJUSTL(cnom))
          IF (LVERBOSE) WRITE(81,*) "Ecriture de ",cfi 
          ! lecture du champ
          CALL FAIENC(irep,112,cpref,JLEV,cnom,PSPFIELD(JLEV,:,J),.TRUE.)
          ! si le champ est la pression de surface, alors on ne lit qu'une fois
          IF (J==1) EXIT
       ENDDO LEVEL_LOOP
    ENDDO FIELD_LOOP

    ! Fermeture du fichier arpège d'entrée
    CALL FAIRME(irep,112,'UNKNOWN') 

  END SUBROUTINE ECRIRE_DONNEES_BRUT

  ! subroutine de lecture des données en spectral
  SUBROUTINE LIRE_DONNEES(I_NBC,C_INTITULE,PSPFIELD,PSPFIELD2,CNAME,KTRONC,NFLEVL,NGPTOT,NSPEC2,NDIM0G)
    ! arguments de la subroutine
    INTEGER :: I_NBC
    CHARACTER(LEN=12),DIMENSION(:) :: C_INTITULE
    REAL(KIND=JPRB), DIMENSION(:,:,:) :: PSPFIELD, PSPFIELD2 ! on sort PSPFIELD2
    CHARACTER(LEN=*) :: CNAME
    INTEGER :: KTRONC
    INTEGER :: NFLEVL
    INTEGER :: NGPTOT
    INTEGER :: NSPEC2
    INTEGER(KIND=JPIM), DIMENSION(0:KTRONC) :: NDIM0G
    ! variables locales
    INTEGER :: J,JLEV
    INTEGER :: irep,KNBARTI
    CHARACTER (len=4) :: cpref
    CHARACTER (len=3) :: cnum
    CHARACTER (len=12) :: cnom
    CHARACTER (len=16) :: cfi
    ! arguments de FADIES
    INTEGER, DIMENSION(11) :: KDATEF
    
    CALL FAITOU(irep,112,.TRUE.,CNAME,'UNKNOWN',.TRUE.,.TRUE.,2,1,KNBARTI,'CADRE.PERTURB')
    ! sortie de la date pour contrôle
    CALL FADIES(irep,112,KDATEF)
    WRITE(81,*) "DATE : ",KDATEF

    ! Lecture des champs utilisés
    ! on boucle sur les champs à lire
    FIELD_LOOP:DO J=1,I_NBC
       IF (LVERBOSE) WRITE(81,*) "J=",J
       ! on boucle sur les paramètres pour remplir les champs utiles
       LEVEL_LOOP:DO JLEV=NFLEVL,1,-1
          IF (LVERBOSE) WRITE(81,*) "JLEV=",JLEV
          ! création du nom du champ à lire
          WRITE(cnum,'(i3.3)') JLEV
          IF (J==1) THEN
             cpref='SURF'
          ELSE
             WRITE(cnum,'(i3.3)') jlev
             cpref='S'//cnum
          ENDIF
          cnom=C_INTITULE(j)
          cfi=cpref//TRIM(ADJUSTL(cnom))
          IF (LVERBOSE) WRITE(81,*) "Lecture de ",cfi 
          ! lecture du champ
          CALL FACILE(irep,112,cpref,JLEV,cnom,PSPFIELD(JLEV,:,J),.TRUE.)
          ! on réorodonne
          CALL REORDO(NSPEC2,KTRONC,NGPTOT,1,PSPFIELD(JLEV,:,J),PSPFIELD2(JLEV,:,J),.TRUE.,NDIM0G)
          ! si le champ est la pression de surface, alors on ne lit qu'une fois
          IF (J==1) EXIT
       ENDDO LEVEL_LOOP
    ENDDO FIELD_LOOP

    ! Fermeture du fichier arpège d'entrée
    CALL FAIRME(irep,112,'UNKNOWN') 

  END SUBROUTINE LIRE_DONNEES

  ! subroutine d'écriture des données en spectral
  SUBROUTINE ECRIRE_DONNEES(I_NBC,C_INTITULE,PSPFIELD,PSPFIELD2,CNAME,KTRONC,NFLEVL,NGPTOT,NSPEC2,NDIM0G)
    ! arguments de la subroutine
    INTEGER :: I_NBC
    CHARACTER(LEN=12),DIMENSION(:) :: C_INTITULE
    REAL(KIND=JPRB), DIMENSION(:,:,:) :: PSPFIELD, PSPFIELD2
    CHARACTER(LEN=*) :: CNAME
    INTEGER :: KTRONC
    INTEGER :: NFLEVL
    INTEGER :: NGPTOT
    INTEGER :: NSPEC2
    INTEGER(KIND=JPIM), DIMENSION(0:KTRONC) :: NDIM0G
    ! variables locales
    INTEGER :: J,JLEV
    INTEGER :: irep,KNBARTI
    CHARACTER (len=4) :: cpref
    CHARACTER (len=3) :: cnum
    CHARACTER (len=12) :: cnom
    CHARACTER (len=16) :: cfi
    ! arguments de FADIES
    INTEGER, DIMENSION(11) :: KDATEF

    WRITE(81,*) "On commence ECRIRE_DONNEES"
    CALL FAITOU(irep,112,.TRUE.,CNAME,'UNKNOWN',.TRUE.,.TRUE.,2,1,KNBARTI,'CADRE.PERTURB')
    ! sortie de la date pour contrôle
    CALL FADIES(irep,112,KDATEF)
    WRITE(81,*) "DATE : ",KDATEF

    ! Lecture des champs utilisés
    ! on boucle sur les champs à lire
    FIELD_LOOP:DO J=1,I_NBC
       IF (LVERBOSE) WRITE(81,*) "J=",J
       ! on boucle sur les paramètres pour remplir les champs utiles
       LEVEL_LOOP:DO JLEV=NFLEVL,1,-1
          IF (LVERBOSE) WRITE(81,*) "JLEV=",JLEV
          ! création du nom du champ à lire
          WRITE(cnum,'(i3.3)') JLEV
          IF (J==1) THEN
             cpref='SURF'
          ELSE
             WRITE(cnum,'(i3.3)') jlev
             cpref='S'//cnum
          ENDIF
          cnom=C_INTITULE(j)
          cfi=cpref//TRIM(ADJUSTL(cnom))
          IF (LVERBOSE) WRITE(81,*) "Ecriture de ",cfi 
          ! on réorodonne
          CALL REORDO(NSPEC2,KTRONC,NGPTOT,1,PSPFIELD2(JLEV,:,J),PSPFIELD(JLEV,:,J),.FALSE.,NDIM0G)
          ! lecture du champ
          CALL FAIENC(irep,112,cpref,JLEV,cnom,PSPFIELD2(JLEV,:,J),.TRUE.)
          ! si le champ est la pression de surface, alors on ne lit qu'une fois
          IF (J==1) EXIT
       ENDDO LEVEL_LOOP
    ENDDO FIELD_LOOP

    ! Fermeture du fichier arpège d'entrée
    CALL FAIRME(irep,112,'UNKNOWN') 

  END SUBROUTINE ECRIRE_DONNEES

  SUBROUTINE FILTRE_CHAMP(NSPEC2,NTRONC,N_COUPURE,KFLEV,PSPBUF,NDIM0G)
    INTEGER  , INTENT(IN)    :: NTRONC,NSPEC2,N_COUPURE
    INTEGER(KIND=JPIM), INTENT(IN)    :: KFLEV
    INTEGER(KIND=JPIM), INTENT(IN), DIMENSION(0:NTRONC) :: NDIM0G
    REAL(KIND=JPRB)   , INTENT(INOUT) :: PSPBUF(KFLEV,NSPEC2)
    !     LOCAL INTEGER SCALARS
    INTEGER(KIND=JPIM) :: IM, ISP, JLEV, JM, JN

    ! on parcourt le tableau des champs pour mettre à 0 les nombres d'onde > N_COUPURE 
    DO JLEV=1,KFLEV
        DO JN=N_COUPURE+1,NTRONC
             DO JM=-JN,JN
                IM=ABS(JM)
                IF (JM < 0) THEN
                   ISP=NDIM0G(IM)+(JN-IM)*2 +1
                ELSE
                   ISP=NDIM0G(IM)+(JN-IM)*2
                ENDIF
                PSPBUF(JLEV,ISP)=0._JPRB
                IF (JM == 0) THEN
                   PSPBUF(JLEV,ISP+1)=0._JPRB
                ENDIF
             ENDDO
       ENDDO
    ENDDO
    RETURN

  END SUBROUTINE FILTRE_CHAMP

  SUBROUTINE AFFICHE(CMESS)
    !argument de la procédure
    CHARACTER(LEN=*),INTENT(IN) :: CMESS

    WRITE(81,*) "******************************************************************"
    WRITE(81,*) "                           ",CMESS
    WRITE(81,*) "******************************************************************"

  END SUBROUTINE AFFICHE

  SUBROUTINE LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv,&
       latmin_calc,latmax_calc,lonmin_calc,lonmax_calc)
    ! arguments de la subroutine
    REAL(KIND=JPRB), INTENT(INOUT) :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv
    REAL(KIND=JPRB), INTENT(INOUT), OPTIONAL :: latmin_calc,latmax_calc,lonmin_calc,lonmax_calc
    ! lecture des coordonnées de calcul
    OPEN(UNIT=80, file="coor.txt",FORM='FORMATTED',ACCESS='SEQUENTIAL')
    READ(80, *)
    READ(80, *)
    READ(80, *) latmin
    READ(80, *) latmax
    READ(80, *) lonmin
    READ(80, *) lonmax
    READ(80, *)
    READ(80, *) latmin_surv
    READ(80, *) latmax_surv
    READ(80, *) lonmin_surv
    READ(80, *) lonmax_surv
    ! lecture des paramètres optionnels
    IF (PRESENT(latmin_calc)) THEN
       READ(80, *)
       READ(80, *) latmin_calc
       READ(80, *) latmax_calc
       READ(80, *) lonmin_calc
       READ(80, *) lonmax_calc
    ENDIF
    CLOSE(80)

  END SUBROUTINE LIRE_COOR



    SUBROUTINE LIRE_COOR1(latmin_ano,latmax_ano,lonmin_ano,lonmax_ano)
    ! arguments de la subroutine
    REAL(KIND=JPRB), INTENT(INOUT) :: latmin_ano,latmax_ano,lonmin_ano,lonmax_ano
    ! lecture des coordonn\351es de calcul
    OPEN(UNIT=70, file="coor_ano.txt",FORM='FORMATTED',ACCESS='SEQUENTIAL')
    READ(70, *) latmin_ano
    READ(70, *) latmax_ano
    READ(70, *) lonmin_ano
    READ(70, *) lonmax_ano
    CLOSE(70)

    END SUBROUTINE LIRE_COOR1




  SUBROUTINE CREER_GRILLE_HORI(NDGLI,NLONMAX,SINLAT,NLOEN, LONDEP,PLONG,PLATI)
    ! arguments de la subroutine
    INTEGER, INTENT(IN) :: NDGLI, NLONMAX
    REAL(KIND=JPRB), DIMENSION(NDGLI), INTENT(IN) :: SINLAT
    INTEGER, DIMENSION(NDGLI), INTENT(IN) :: NLOEN
    REAL(KIND=JPRB), DIMENSION(NLONMAX,NDGLI), INTENT(OUT) :: PLONG, PLATI
    REAL(KIND=JPRB), INTENT(IN) :: LONDEP
    ! variables locales
    INTEGER :: JLON, JGL

!    WRITE(81,*) "NDGL GRILLE=",NDGLI
    DO JGL=1, NDGLI
!       WRITE(81,*) "NLOEN(",JGL,")=",NLOEN(JGL)
       DO JLON=1,NLOEN(JGL)
          PLATI(JLON,JGL)=REAL(ASIN(SINLAT(JGL)))*360._JPRB/(4._JPRB*REAL(ASIN(1.0)))
          PLONG(JLON,JGL)=REAL(360._JPRB/REAL(NLOEN(JGL))*REAL(JLON-1))
          IF ( PLONG(JLON,JGL) >= 180._JPRB) PLONG(JLON,JGL)=REAL(PLONG(JLON,JGL)-360._JPRB)
       END DO
    END DO

  END SUBROUTINE CREER_GRILLE_HORI


  SUBROUTINE CREER_GRILLE_HORI_ETIREE(NSLOPO,NCLOPO,NCODIL,NSLAPO,NDGLI,NLONMAX,SINLAT,NLOEN,LONDEP,KMU,PLONG,PLATI)
    ! arguments de la subroutine
    INTEGER, INTENT(IN) :: NDGLI, NLONMAX
    REAL(KIND=JPRB), DIMENSION(NDGLI), INTENT(IN) :: SINLAT
    INTEGER, DIMENSION(NDGLI), INTENT(IN) :: NLOEN
    REAL(KIND=JPRB), DIMENSION(NLONMAX,NDGLI), INTENT(OUT) :: PLONG, PLATI
    REAL(KIND=JPRB), INTENT(IN) :: LONDEP
    REAL(KIND=JPRD), DIMENSION(NDGLI) :: KMU
    REAL(KIND=JPRB)    :: NCODIL, NSLAPO, NCLOPO, NSLOPO

    ! Local integer scalars
    INTEGER(KIND=JPIM) :: JGL, JLON
    ! Local Real Scalars
    REAL(KIND=JPRB) :: Z2C, ZC2P1, ZC2M1, ZSLAP, ZCLAP, ZDPISNL, ZSLAC, ZCLAC 
    REAL(KIND=JPRB) :: ZA, ZB, ZD, ZSLOC, ZCLOC, GEMU, GSQM2, ZQM2
    REAL(KIND=JPRB) :: ZCLO, ZSLO


    WRITE(81,*) "Entree dans creer_grille_etiree"
    Z2C   = 2._JPRB*NCODIL
    ZC2P1 = NCODIL* NCODIL+1._JPRB 
    ZC2M1 = NCODIL* NCODIL-1._JPRB
    ZSLAP = NSLAPO
    ZCLAP = SQRT(1._JPRB - ZSLAP*ZSLAP)
    WRITE(81,*) "Facteur d etirement: NCODIL=", NCODIL
    WRITE(81,*) "Sinus de la latitude du pole d interet: ZSLAP=",ZSLAP
    WRITE(81,*) " Cosinus de la longitude du pole d interet: NCLOPO=",NCLOPO
    WRITE(81,*) " Sinus de la longitude du pole d interet : NSLOPO=",NSLOPO
    DO JGL = 1,NDGLI

        
!!!!!       ZDPISNL = REAL(360._JPRB/REAL(NLOEN(JGL))) 
       ZDPISNL = 2._JPRB*RPI/REAL(NLOEN(JGL),JPRB)
       ZSLAC = KMU(JGL)
!       WRITE(81,*) " Sinus theta, ZSLAC=", ZSLAC
!       WRITE(81,*) " Sinus theta, ZSLAC_test=", ZSLAC_test
       ZCLAC = SQRT(1._JPRD-KMU(JGL)*KMU(JGL))
       ZA    = 1._JPRB / (ZC2P1 + ZC2M1 * ZSLAC)
       ZB    = ZC2M1 + ZC2P1 * ZSLAC


       DO JLON = 1,NLOEN(JGL)
          ZSLOC = SIN(ZDPISNL*REAL(JLON-1,JPRB))
          ZCLOC = COS(ZDPISNL*REAL(JLON-1,JPRB))
          GEMU  = ZA*(Z2C*ZCLAP*ZCLAC*ZCLOC+ZB*ZSLAP)
          PLATI(JLON,JGL) = ASIN(GEMU)*360._JPRB/(4._JPRB*REAL(ASIN(1.0)))
!          WRITE(81,*) "NLOEN(JGL),JGL,PLATI(JLON,JGL)=",NLOEN(JGL),JGL,PLATI(JLON,JGL)

          GSQM2 = SQRT(1._JPRB-GEMU*GEMU)
          ZQM2  = 1._JPRB/ GSQM2
          ZD    = ZA * ZQM2


          ZCLO=ZD*(ZB*ZCLAP*NCLOPO-Z2C*ZCLAC*(ZSLAP*ZCLOC*NCLOPO-NSLOPO*ZSLOC)) 
          ZSLO=ZD*(ZB*ZCLAP*NSLOPO-Z2C*ZCLAC*(ZSLAP*ZCLOC*NSLOPO+ZSLOC*NCLOPO))
          ZSLO = MIN(1._JPRB,MAX(-1._JPRB,ZSLO))
          

          PLONG(JLON,JGL)=SIGN(1._JPRB,ZCLO)*ASIN(ZSLO)*360._JPRB/(4._JPRB*REAL(ASIN(1.0)))-180._JPRB*(MIN(SIGN(1._JPRB,ZCLO), &
          & 0._JPRB)+MIN(SIGN(2._JPRB,ZSLO),0._JPRB)+MIN(SIGN(1._JPRB,ZCLO),0._JPRB)*MIN(SIGN(2._JPRB,ZSLO),0._JPRB))

!           PLONG(JLON,JGL)=SIGN(1._JPRB,ZCLO)*ASIN(ZSLO)*360._JPRB/(4._JPRB*REAL(ASIN(1.0))) - RPI*    (MIN(SIGN(1._JPRB,ZCLO),0._JPRB)+MIN(SIGN(2._JPRB,ZSLO),0._JPRB)+MIN(SIGN(1._JPRB,ZCLO),0._JPRB)*MIN(SIGN(2._JPRB,ZSLO),0._JPRB))

            IF ( PLONG(JLON,JGL) >= 180._JPRB) PLONG(JLON,JGL)=REAL(PLONG(JLON,JGL)-360._JPRB)

!          WRITE(81,*) "PLONG(JLON,JGL)=",PLONG(JLON,JGL)
       ENDDO
    ENDDO
       
  END SUBROUTINE CREER_GRILLE_HORI_ETIREE    
  


!   ------------------------------------------------------------------



  ! calcul de la grille verticale, i.e. de la pression aux inter-couches.
  SUBROUTINE CREER_GRILLE_VERT(PSURF,PREFER,PAHYBR,PBHYBR,KNLOPA,KNLATI,NFLEVL,ZPRE)
    ! arguments de la subroutine
    INTEGER(KIND=JPIM), INTENT(IN)  :: NFLEVL                  ! nombre de niveaux verticaux
    REAL(KIND=JPRB), DIMENSION(:), INTENT(IN) :: PSURF         ! pression de surface
    REAL(KIND=JPRB),               INTENT(IN) :: PREFER        ! pression de référence coordonné hybride
    REAL(KIND=JPRB), DIMENSION(0:NFLEVL), INTENT(IN) :: PAHYBR,PBHYBR ! fonctions de la coordonnée hybride
    INTEGER(KIND=JPIM), DIMENSION(:), INTENT(IN)  :: KNLOPA    ! nombre de longitudes apr latitude
    INTEGER(KIND=JPIM), INTENT(IN)  :: KNLATI                  ! nombre de latitudes
    REAL(KIND=JPRB), DIMENSION(:,:,:), INTENT(INOUT) :: ZPRE   ! pression 3D
    ! variables locales
    INTEGER :: ILIT,JLON,JGL,JLEV
    REAL(KIND=JPRB) :: PTOP,PBOTTOM

    WRITE(81,*) "PMER=",PSURF(50:100)
    IF(PSURF(1).LT.100.0) THEN
       DO JLEV=1,NFLEVL
          ILIT=0
          DO JGL=1,KNLATI
             DO JLON=1,KNLOPA(JGL)
                ILIT=ILIT+1
                PTOP   =PREFER*PAHYBR(JLEV-1)+PBHYBR(JLEV-1)*EXP(PSURF(ILIT))
                IF (JLEV==1) PTOP=PREFER*PAHYBR(JLEV)/(2+2.5) ! voir ROUTINE ARPEGE GPPREF
                PBOTTOM=PREFER*PAHYBR(JLEV)  +PBHYBR(JLEV)  *EXP(PSURF(ILIT))
                ZPRE(JLON,JGL,JLEV)=EXP((PBOTTOM*LOG(PBOTTOM)-PTOP*LOG(PTOP))/(PBOTTOM-PTOP)-1) ! voir ROUTINE ARPEGE GPPREF
                !ZPRE(JLON,JGL,JLEV)=PREFER*(PAHYBR(JLEV)+PAHYBR(JLEV-1))/2+(PBHYBR(JLEV)+PBHYBR(JLEV-1))*EXP(PSURF(ILIT))/2
             ENDDO
          ENDDO
       ENDDO
    ENDIF
    IF(PSURF(1).GT.100.0) THEN
       DO JLEV=1,NFLEVL
          ILIT=0
          DO JGL=1,KNLATI
             DO JLON=1,KNLOPA(JGL)
                ILIT=ILIT+1
                PTOP   =PREFER*PAHYBR(JLEV-1)+PBHYBR(JLEV-1)*PSURF(ILIT)
                IF (JLEV==1) PTOP=PREFER*PAHYBR(JLEV)/(2+2.5) ! voir ROUTINE ARPEGE GPPREF
                PBOTTOM=PREFER*PAHYBR(JLEV)  +PBHYBR(JLEV)  *PSURF(ILIT)
                ZPRE(JLON,JGL,JLEV)=EXP((PBOTTOM*LOG(PBOTTOM)-PTOP*LOG(PTOP))/(PBOTTOM-PTOP)-1) ! voir ROUTINE ARPEGE GPPREF
                !ZPRE(JLON,JGL,JLEV)=PREFER*(PAHYBR(JLEV)+PAHYBR(JLEV-1))/2+(PBHYBR(JLEV)+PBHYBR(JLEV-1))*PSURF(ILIT)/2
             ENDDO
          ENDDO
       ENDDO
    ENDIF
    WRITE(81,*) "ZPRE sur Z=",ZPRE(50,50,:)


  END SUBROUTINE CREER_GRILLE_VERT

  SUBROUTINE CREER_MASQUE(CNAME,NLOEN,PLONG,PLATI,latmin,latmax,lonmin,lonmax)
    ! arguments de la subroutine
    CHARACTER(LEN=*), INTENT(IN) :: CNAME ! nom du fichier de sortie
    INTEGER,  DIMENSION(:), INTENT(IN) :: NLOEN ! longitudes par latitudes
    REAL(KIND=JPRB),  DIMENSION(:,:),   INTENT(IN)  :: PLONG,PLATI ! longitudes et latitudes
    REAL(KIND=JPRB), INTENT(IN) :: latmin,latmax,lonmin,lonmax ! géographie du masque
    ! variables locales
    INTEGER(KIND=JPIM) :: JLON,JGL,ICOMPT ! indices de boucle
    ! écriture du masque
    ! on ouvre un fichier dans lequel on stocke le masque
    WRITE(81,*) "NLOEN=",NLOEN
    WRITE(81,*) "latmin,latmax,lonmin,lonmax=",latmin,latmax,lonmin,lonmax
    OPEN(UNIT=69,file=CNAME,form="FORMATTED",STATUS="NEW")
    WRITE(69,*) "#GEO"
    WRITE(69,*) "#FORMAT LLV"
    WRITE(69,*) "#DATA"
    ICOMPT=0
    DO JGL=1,SIZE(NLOEN)

       DO JLON=1,NLOEN(JGL)
            IF(PLATI(JLON,JGL) >= latmin)THEN
              IF(PLATI(JLON,JGL) <= latmax)THEN
                IF(PLONG(JLON,JGL) >= lonmin) THEN
                   IF(PLONG(JLON,JGL) <= lonmax) THEN

                      ICOMPT=ICOMPT+1
                      ! on écrit le masque de calcul
                      WRITE(69,*) PLONG(JLON,JGL),PLATI(JLON,JGL)
                   ENDIF
                 ENDIF
               ENDIF
             ENDIF
        ENDDO
    ENDDO
    WRITE(81,*) "ICOMPT=",ICOMPT
    CLOSE(69)
    WRITE(81,*) "SORTIE DU MASQUE"
  END SUBROUTINE CREER_MASQUE

END MODULE FONCTIONS_DONNEES
