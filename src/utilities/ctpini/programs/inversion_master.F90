PROGRAM INVERSION_MASTER

  ! ***********************************************************************************************
  !                                DOCUMENTATION
  ! *********************************************************************************************** 

  ! <date>25/11/03</date>
  ! <author>F. Cr�pin-K.Maynard</author>

  ! Compilation : utiliser GMKPACK

  ! Objet : <subject>inverser un champ de tourbillon potentiel avec conditions aux limites prescrites.</subject>

  ! Op�rations effectu�es : lecture des donn�es, lecture des param�tres, calculs en points de grille
  !
  ! Modifications effectuees lors du passage au SX9
  !-----------------------------------------------
  ! ouverture des fichiers INPUT et INPUT_GEO_PV avec des cadres aux noms differents
  ! (ce qui empechera facadi.F de faire ses tests de comparaison entre un fichier issu du SX8
  ! et un fichier issu du SX9) ;
  ! ensuite il faut appeler le programme arp/utility/chien.F90 qui fera le controle des 
  ! parametres dans un fichier par rapport a une reference en arguments du sous-programme.

  ! ***********************************************************************************************
  !                                FIN DE DOCUMENTATION
  ! ***********************************************************************************************


  USE CONSTANTES
  USE FONCTIONS_DONNEES
  USE FONCTIONS_TFL
  USE FONCTIONS_INVERSION
  USE PARKIND1, ONLY : JPIM, JPRB
  USE YOMGSTATS, ONLY : LSTATS, LSTATSCPU, LBARRIER_STATS


  IMPLICIT NONE

  !**************************************************************************************************
  !     D�clarations des variables locales
  !**************************************************************************************************
  ! param�tres d'entr�e
  INTEGER   :: ITYPEXP,ITER,IHOMO,ILIMIT,ITYPETROPO,ICORR_PS
  REAL(KIND=JPRB)    :: RCOEFM_PS
  REAL(KIND=JPRB)    :: RCOEFB_PS
  ! compteurs de boucles
  INTEGER   :: J,JGL,JLON,ILIT,JLEV,JSP,JNM
  ! arguments de FAITOU, FAIRME, LFIECR et FACILE
  INTEGER   :: KNBARTI, irep
  INTEGER   :: NGPTOT
  CHARACTER (len=4) :: cpref
  CHARACTER (len=5) :: cnum
  CHARACTER (len=12) :: cnom
  CHARACTER (len=16) :: cfi
  CHARACTER (len=3) :: cpref1
  CHARACTER (len=8) :: cnom1
  ! arguments de FALIMU et FARFLU
  INTEGER   :: KXNIVV,KXTRON,KXLATI,KXLONG
  ! arguments de FACIES
  INTEGER   :: KTYPTR, KTRONC, KNLATI, KNXLON
  INTEGER, DIMENSION(NLONMAX)  :: KNLOPA 
  INTEGER, DIMENSION(NZONMAX)  :: KNOZPA 
  REAL(KIND=JPRB),  DIMENSION(NLATMAX)  :: PSINLA
  REAL(KIND=JPRB),  DIMENSION(0:NLEVVER) :: PAHYBR, PBHYBR
  REAL(KIND=JPRB)    :: PSLAPO, PCLOPO, PSLOPO, PCODIL, PREFER, ALPHA
  LOGICAL   :: LDGARD
  INTEGER   :: NFLEVL
  ! arguments des transform�es spectrales

  ! Coefficients pour la multiplication par GM**2 dans l'espace spectral
  
  REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE :: SCGMAP
  REAL(KIND=JPRB), DIMENSION(:,:,:,:), ALLOCATABLE :: PGPFIELD !tous les champs sur tous les niveaux en points de grille 
  REAL(KIND=JPRB), DIMENSION(:,:,:,:), ALLOCATABLE :: PGPFIELD3
  REAL(KIND=JPRB), DIMENSION(:,:,:)  , ALLOCATABLE :: PGPBUFF  ! buffer pour transfo d'un champ sur un niveau
  REAL(KIND=JPRB), DIMENSION(:,:,:)  , ALLOCATABLE :: PSPFIELD, PSPFIELD2, PSPFIELD3
  REAL(KIND=JPRB), DIMENSION(:,:,:)  , ALLOCATABLE :: PSPBUFF  ! buffer pour transfo d'un champ sur un niveau
  REAL(KIND=JPRB), DIMENSION(:)      , ALLOCATABLE :: PMU
  INTEGER(KIND=JPIM), DIMENSION(:)   , ALLOCATABLE :: NDIM0G
  INTEGER   :: NSPEC2
  INTEGER(KIND=JPIM), DIMENSION(:)   , ALLOCATABLE :: NSEO
  ! tableau contenant les valeurs-n des coeffeicients spectraux
  INTEGER, DIMENSION(:),    ALLOCATABLE :: NVALUE
  
  ! points de grille 
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PLONG,PLATI
  REAL(KIND=JPRB)    :: LONDEP
  ! champs spectraux
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PSPVOR_ANO
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PSI_ANO
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PSI_ANO_AVANT
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PSPT
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PSPT_ANO
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PSPT_ANO_AVANT
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PSPPV
  REAL(KIND=JPRB), DIMENSION(:)  ,   ALLOCATABLE :: PSPSP  ! pression de surface
  ! champs point de grille
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PGPPRE
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PGPT
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PGPSI
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PGPPV  ! tourbillon potentiel tableau 2D
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PGPTROPO ! Tropopause 2D 
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PGPGEO ! g�opotentiel tableau 2D
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: ZPS    ! pression de surface
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: ZPS_ANO_B! anomalie de pression de surface(terme de balance)
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: ZPS_ANO_M!anomalie de pression de surface (terme de conservation de la masse
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: ZDIFF  ! anomalie de condition aux limites
  REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZPRE   ! pression
  REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZGEO   ! g�opotentiel
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: ZTROPO   ! tropopause
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: PGPPMER ! Pmer tableau 2D
  REAL(KIND=JPRB), DIMENSION(:,:),   ALLOCATABLE :: ZPMERO ! pmer
  REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZT     ! temp�rature
  REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZT_ANO ! anomalie de temp�rature
  REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZPSI_ANO
  REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZTHETA ! th�ta
  REAL(KIND=JPRB), DIMENSION(:),     ALLOCATABLE :: ZSTAM  ! stabilit� moyenne par niveau
  ! arguments de TROPO
  REAL(KIND=JPRB)    :: ZCOEF
  REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZPVO         ! PV modifi�
  REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZPVO0        ! anomalie de PV sur la verticale / situation avant et apr�s modif
  ! coordonn�es de calcul
  REAL(KIND=JPRB)    :: latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv
  INTEGER   ::  nb_lev
  CHARACTER (len=4),DIMENSION(:),ALLOCATABLE :: tablev_nom
  CHARACTER (len=4)::car_temp
  INTEGER,DIMENSION(:),ALLOCATABLE :: tablev
  INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC(:)
  INTEGER(KIND=JPIM) :: IVSETSC1(1)

  ! variables ajoutees pour le passage en SX9
  INTEGER(KIND=JPIM) :: IINF,NQUAD,NDGSUR,NDGSAG,NDGENG,NHTYP
  REAL(KIND=JPRB) :: ZEPS
  REAL(KIND=JPRB)    :: ARCPCLOPO
  LOGICAL :: LLPOLE 

#include "inv_trans.h"
#include "dir_trans.h"
#include "chien.h"



  !**************************************************************************************************
  !     Initialisations : lectures des fichiers de configuration
  !**************************************************************************************************


  ! Ouverture du fichier de sortie
  OPEN(UNIT=81, file="OUTPUT_INVOLIVE",FORM='FORMATTED',ACCESS='SEQUENTIAL')


  CALL AFFICHE("INVERSION DU TOURBILLON POTENTIEL VERSION 2.5, voir http://lxrecyf10/ pour de plus amples d�tails")

  ! Lecture du fichier de param�tres g�n�raux
  CALL AFFICHE("LECTURE DES PARAMETRES")
  READ(61,*) ITYPEXP
  READ(61,*) ITER
  READ(61,*) IHOMO
  READ(61,*) ILIMIT
  READ(61,*) ITYPETROPO
  READ(61,*) COZERO
  READ(61,*) ICORR_PS
  READ(61,*) RCOEFM_PS
  READ(61,*) RCOEFB_PS
  READ(61,*) ALPHA 
  ZCOEF=FLOAT(ITER)/100.0
  WRITE(81,*) "ITYPEXP=",ITYPEXP
  WRITE(81,*) "ITER=",ITER
  WRITE(81,*) "IHOMO=",IHOMO
  WRITE(81,*) "ILIMIT=",ILIMIT
  WRITE(81,*) "ITYPETROPO=",ITYPETROPO
  WRITE(81,*) "CORIOLIS=",COZERO
  WRITE(81,*) "ICORR_PS=",ICORR_PS
  WRITE(81,*) "RCOEFM_PS=",RCOEFM_PS
  WRITE(81,*) "RCOEFB_PS=",RCOEFB_PS

  CALL AFFICHE("LECTURE DES COORDONNEES")
  CALL LIRE_COOR(latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv)
  WRITE(81,*) "latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv : ",  &
     &   latmin,latmax,lonmin,lonmax,latmin_surv,latmax_surv,lonmin_surv,lonmax_surv
  ! lecture des niveaux utilis�s
  OPEN(UNIT=80, file="levels.txt",FORM='FORMATTED',ACCESS='SEQUENTIAL')
  READ(80, *) nb_lev
!  ALLOCATE(tablev(nb_lev))
!  ALLOCATE(tablev_nom(nb_lev))
!  DO J=1, nb_lev
!     READ(80, *) tablev(J)
!     WRITE(car_temp,FMT='(1I4)') tablev(J)
!     tablev_nom(J)=TRIM(car_temp)
!  ENDDO
  CLOSE(80)
  WRITE(81,*) "niveaux utilis�s : ",tablev(:)
  WRITE(81,*) "niveaux ecrits : ",tablev_nom(:)

  !**************************************************************************************************
  !      Lecture du cadre
  !**************************************************************************************************

  CALL AFFICHE("LECTURE DU CADRE")
  CALL FALIMU(KXNIVV,KXTRON,KXLATI,KXLONG)
  CALL FARFLU(KXNIVV,KXTRON,KXLATI,KXLONG)
  WRITE(81,*) "Limites logicielles KXNIVV,KXTRON,KXLATI,KXLONG : ",KXNIVV,KXTRON,KXLATI,KXLONG
  CALL LIRE_CADRE("INPUT", "CADRE.PERTURB",KTYPTR, PSLAPO, PCLOPO, PSLOPO,&
       PCODIL, KTRONC, KNLATI, KNXLON, KNLOPA, &
       KNOZPA, PSINLA, NFLEVL, PREFER, PAHYBR, &
       PBHYBR, LDGARD )

  !**************************************************************************************************
  !     Fabrication du plan de bataille des TFL
  !**************************************************************************************************

  ! Pr�paration du passage en point de grille
  ALLOCATE(PMU(KNLATI))
  ALLOCATE(NDIM0G(0:KTRONC))
  LSTATS=.FALSE.
  LSTATSCPU=.FALSE.
  LBARRIER_STATS=.FALSE.
  CALL AFFICHE("CREATION DES INFORMATIONS TFL")
  CALL TRANS_INIT(KTRONC,NSPEC2,NGPTOT,KNLOPA,KNLATI,NDIM0G,PMU)
  ! affichage pour contr�le de la fabrication de la grille r�duite
  IF (0==1) THEN
     WRITE(81,*) "TRONCATURE=",KTRONC,"NSPEC2=",NSPEC2
     DO J=1,KNLATI
        WRITE(81,*) "KNLOPA(", J , ") vaut : ",KNLOPA(J),"PMU(", J , ") vaut : ",PMU(J), "        PSINLA(", J , ") vaut : ", &
        & PSINLA(J)
     ENDDO
  ENDIF

  !**************************************************************************************************
  !     Allocation des tableaux
  !**************************************************************************************************
  CALL AFFICHE("ALLOCATION DES TABLEAUX")
  ! Allocation des tableaux
  ALLOCATE(PLONG     (KNXLON,KNLATI))
  ALLOCATE(PLATI     (KNXLON,KNLATI))
  ALLOCATE(PSPFIELD  (NFLEVL,NSPEC2,NFIELD))
  ALLOCATE(PSPFIELD2 (NFLEVL,NSPEC2,NFIELD))
  ALLOCATE(PSPPV     (NFLEVL,NSPEC2))
  ALLOCATE(PSPSP     (NSPEC2))
  ALLOCATE(PGPPRE    (NGPTOT,NFLEVL))
  ALLOCATE(PGPT      (NGPTOT,NFLEVL))
  ALLOCATE(ZDIFF     (KNXLON,KNLATI))
  ALLOCATE(ZPRE      (KNXLON,KNLATI,NFLEVL))
  ALLOCATE(ZGEO      (KNXLON,KNLATI,NFLEVL))
  ALLOCATE(ZSTAM     (0:NFLEVL))
  ALLOCATE(NVALUE    (NSPEC2))
  ALLOCATE(IVSETSC(NFLEVL))
  ! initialisation des tableaux
  IVSETSC1(:)=1_JPIM
  IVSETSC(:)=1_JPIM
  PLONG(:,:)=0._JPRB
  PLATI(:,:)=0._JPRB
  PSPFIELD(:,:,:)=0._JPRB
  PSPFIELD2(:,:,:)=0._JPRB
  PSPPV(:,:)=0._JPRB
  PSPSP(:)=0._JPRB
  PGPPRE(:,:)=0._JPRB
  PGPT(:,:)=0._JPRB
  PGPPV(:,:)=0._JPRB
  ZDIFF(:,:)=0._JPRB
  ZPRE(:,:,:)=0._JPRB
  ZGEO(:,:,:)=0._JPRB
  ZSTAM(:)=0._JPRB
  NVALUE(:)=0
  !**************************************************************************************************
  !     Cr�ation des grilles
  !**************************************************************************************************
  CALL AFFICHE("CREATION DES GRILLES")
  ! Cr�ation de la grille horizontale
  IF(PCODIL.EQ.1.) THEN
     CALL CREER_GRILLE_HORI(KNLATI,KNXLON,PSINLA,KNLOPA,LONDEP,PLONG,PLATI)
  ELSE
     CALL CREER_GRILLE_HORI_ETIREE(PSLOPO,PCLOPO,PCODIL,PSLAPO,KNLATI,KNXLON,PSINLA,KNLOPA,LONDEP,PMU,PLONG,PLATI)
  ENDIF

  !
  DEALLOCATE(PMU)
  ! cr�ation du masque
  IF (ITYPETROPO==0) THEN 
     CALL AFFICHE("CREATION DU MASQUE") 
     CALL CREER_MASQUE("masque_etire",KNLOPA,PLONG,PLATI,latmin,latmax,lonmin,lonmax)
  ELSE

     !**************************************************************************************************
     !      Lecture des donn�es
     !**************************************************************************************************

     CALL AFFICHE("LECTURE DES DONNEES")
     CALL LIRE_DONNEES(NFIELD,CFIELD,PSPFIELD,PSPFIELD2,"INPUT",KTRONC,NFLEVL,NGPTOT,NSPEC2,NDIM0G)
     DEALLOCATE(PSPFIELD)


     !**************************************************************************************************
     !      Calcul du tourbillon
     !**************************************************************************************************

     CALL AFFICHE("PASSAGE EN VARIABLE TOURBILLON")
! initalisation du tableau contenant les nombres d'onde totaux correspondant
! � un coefficient spectral donn�
     CALL INITIALISE_NVALUE(NVALUE,KTRONC)

     !**************************************************************************************************
     !      Transformation spectral -> points de grille
     !**************************************************************************************************

     CALL AFFICHE("TRANSFORMATION SPECTRAL -> POINTS DE GRILLE")
     ! affectation des tableaux de temp�ratures et pression

     ALLOCATE(PSPT      (NFLEVL,NSPEC2))
     PSPT(:,:)=0._JPRB

        DO JSP=1,NSPEC2
          DO JLEV=1,NFLEVL
           PSPT(JLEV,JSP)       =PSPFIELD2(JLEV,JSP,3)
          ENDDO
        ENDDO
     ! on initialise la pression mer
     PSPSP(:)=PSPFIELD2(NFLEVL,:,1)
     ! transformation spectral -> points de grille (toute la verticale en m�me temps!)
     ALLOCATE(PGPFIELD  (NGPTOT,NFLEVL,1,NFIELD))
     PGPFIELD(:,:,:,:)=0._JPRB

     DO J=1,NFIELD
        CALL INV_TRANS(PSPSCALAR=PSPFIELD2(:,:,J),KPROMA=NGPTOT, &
                      & PGP=PGPFIELD(:,:,:,J),KVSETSC=IVSETSC)
     ENDDO
     DO JLEV=1,NFLEVL
     DO J=1,NGPTOT
           PGPPRE(J,JLEV)=PGPFIELD(J,JLEV,1,1)
           PGPT  (J,JLEV)=PGPFIELD(J,JLEV,1,3)
        ENDDO
     ENDDO
     DEALLOCATE(PGPFIELD)

     ! affiche pour contr�le
     WRITE(81,*) "PGPT sur Z=",PGPT(500,:)

     !**************************************************************************************************
     !      Calcul du de la pression sur la verticale (tableau final en 2D)
     !**************************************************************************************************

     CALL AFFICHE("CREATION GRILLE VERTICALE")
     CALL CREER_GRILLE_VERT(PGPPRE(:,NFLEVL),PREFER,PAHYBR,PBHYBR,KNLOPA,KNLATI,NFLEVL,ZPRE)
     !**************************************************************************************************
     !      On passe des tableaux 1D aux tableaux 2D (en points de grille)
     !**************************************************************************************************

     CALL AFFICHE("TABLEAUX : 1D -> 2D")

     ALLOCATE(ZPS       (KNXLON,KNLATI))
     ALLOCATE(ZT        (KNXLON,KNLATI,NFLEVL))
     ZPS(:,:)=0._JPRB
     ZT(:,:,:)=0._JPRB

     DO JLEV=1,NFLEVL
        ILIT=0
        DO JGL=1,KNLATI
           DO JLON=1,KNLOPA(JGL)
              ILIT=ILIT+1
              ZPS (JLON,JGL)     =EXP(PGPPRE(ILIT,NFLEVL))
              ZT  (JLON,JGL,JLEV)=PGPT  (ILIT,JLEV)  
           ENDDO
        ENDDO
     ENDDO


     DEALLOCATE(PGPPRE)
     DEALLOCATE(PGPT)

     ! affichage de la pression de surface pour contr�le
     !WRITE(81,*) "Pression de surface : ",  PGPPRE(2000:2500,NFLEVL)

     !**************************************************************************************************
     !      Calculs en points de grille : stabilit� moyenne et anomalie de PV
     !**************************************************************************************************
     ! Calcul de la stabilit� moyenne
     CALL AFFICHE("APPEL DE CALSTAB")
     ALLOCATE(ZTHETA    (KNXLON,KNLATI,NFLEVL))
     ZTHETA(:,:,:)=0._JPRB 
     CALL CALSTAB(NFLEVL,ZSTAM,ZT,ZTHETA,ZPRE,PLONG,PLATI,KNLOPA,LVERBOSE)
     DEALLOCATE(ZTHETA)

     !**************************************************************************************************     
     !      Lecture de PV et GEOP en point de grille mod�le et niveaux mod�le
     !**************************************************************************************************

     CALL AFFICHE("LECTURE DE PV ET DU GEOPOTENTIEL")
     ! INITIALISATION
     ! Constants
     ZEPS=1.E-10_JPRB
     ! ARPEGE file identifiers
     IINF=0
     LLPOLE=.FALSE.
     ! ----- quadrature:
     ! NQUAD     : 1 ====> GAUSS
     NQUAD=1
     ! NDGSUR : number of additional rows at each pole for horizontal
     !          interpolations.
     ! NDGSAG = -NDGSUR+1
     ! NDGENG = KNLATI+NDGSUR
     NDGSUR=0
     NDGSAG=-NDGSUR+1
     NDGENG=KNLATI+NDGSUR
     !     NHTYP  : 0 = regular grid
     !            : 1 = number of points proportional to sqrt(1-mu**2)
     !            : 2 = number of points read on namelist namrgri
     NHTYP=2
     !
     ARCPCLOPO=ACOS(PCLOPO)

     CALL FAITOU(irep,112,.TRUE.,"INPUT_GEO_PV",'UNKNOWN',.TRUE.,.TRUE.,2,1,KNBARTI,'CADRE.NEW.PERTUR')
     CALL CHIEN('CADRE.NEW.PERTUR',KTYPTR,PSLAPO,ARCPCLOPO,PCODIL,KTRONC,KNLATI, &
 &          KNXLON,KNLOPA,KNOZPA,PSINLA, &
 &          NHTYP,NFLEVL,PREFER,PAHYBR,PBHYBR,NQUAD,IINF,NDGSAG,NDGENG,ZEPS,LLPOLE,NULOUT) 

     ! affichage des donn�es contenues dans le fichier
     !CALL LFILAF ( IREP, 112, .TRUE. )
      ALLOCATE(PGPPV     (NGPTOT,NFLEVL))
      ALLOCATE(PGPGEO    (NGPTOT,NFLEVL))
      ALLOCATE(PGPTROPO  (NGPTOT,1))
      ALLOCATE(ZTROPO    (KNXLON,KNLATI))
      ALLOCATE(PGPPMER   (NGPTOT,NFLEVL))
      ALLOCATE(ZPMERO    (KNXLON,KNLATI))
      ALLOCATE(ZPVO      (KNXLON,KNLATI,NFLEVL))
       
      PGPPV(:,:)=0._JPRB
      PGPGEO(:,:)=0._JPRB
      PGPTROPO(:,:)=0._JPRB
      ZTROPO(:,:)=0._JPRB
      PGPPMER(:,:)=0._JPRB
      ZPMERO(:,:)=0._JPRB
      ZPVO(:,:,:)=0._JPRB


      
     ! boucle sur les niveaux
     DO JLEV=1,NFLEVL
        ! cr�ation du nom du champ � lire
        WRITE(cnum,'(i3.3)') jlev
        cpref='S'//cnum
        cnom='GEOPOTENTIEL'
        cfi=cpref//TRIM(ADJUSTL(cnom))
        IF (LVERBOSE) WRITE(81,*) "Lecture de ",cfi 
        ! lecture du champ (d�j� en points de grille)
        CALL FACILE(irep,112,cpref,JLEV,cnom,PGPGEO(:,JLEV),.FALSE.)
        ! cr�ation du nom du champ � lire
        cpref='S'//cnum
        cnom='POT_VORTICIT'
        cfi=cpref//TRIM(ADJUSTL(cnom))
        IF (LVERBOSE) WRITE(81,*) "Lecture de ",cfi 
        ! lecture du champ (d�j� en points de grille)
        CALL FACILE(irep,112,cpref,JLEV,cnom,PGPPV(:,JLEV),.FALSE.)
        ! �criture du champ en "3D"
        ILIT=0
        DO JGL=1,KNLATI
           DO JLON=1,KNLOPA(JGL)
              ILIT=ILIT+1
              ZPVO(JLON,JGL,JLEV)=PGPPV (ILIT,JLEV)
              ZGEO(JLON,JGL,JLEV)=PGPGEO(ILIT,JLEV)
           ENDDO
        ENDDO
     END DO
     ! cr\351ation du nom du champ \340 lire
        JLEV=1
        cpref='V015'
        cnom='GEOPOTENTIEL'
        cfi=cpref//TRIM(ADJUSTL(cnom))
        IF (LVERBOSE) WRITE(81,*) "Lecture de ",cfi
        ! lecture du champ (d\351j\340 en points de grille)
        CALL FACILE(irep,112,cpref,JLEV,cnom,PGPTROPO(:,JLEV),.FALSE.)
        ! \351criture du champ en "2D"
        ILIT=0
        DO JGL=1,KNLATI
           DO JLON=1,KNLOPA(JGL)
              ILIT=ILIT+1
              ZTROPO(JLON,JGL)=PGPTROPO(ILIT,JLEV)
           ENDDO
        ENDDO


     JLEV=1
     cpref1='MSL'
     cnom1='PRESSURE'
     IF (LVERBOSE) WRITE(81,*) "Lecture de ",cfi
     ! lecture du champ (d\351j\340 en points de grille)
     CALL FACILE(irep,112,cpref1,JLEV,cnom1,PGPPMER(:,JLEV),.FALSE.)

     ! \351criture du champ en "3D"
     ILIT=0
     DO JGL=1,KNLATI
        DO JLON=1,KNLOPA(JGL)
           ILIT=ILIT+1
           ZPMERO(JLON,JGL)=PGPPMER (ILIT,JLEV)
        ENDDO
     ENDDO
     ! Fermeture du fichier arp�ge d'entr�e
     CALL FAIRME(irep,112,'UNKNOWN') 
     WRITE(81,*) "MAX de PVO :",MAXVAL(ZPVO)
     WRITE(81,*) "PVO sur z :",ZPVO(50,50,:)
     WRITE(81,*) "MAX de GEO :",MAXVAL(ZGEO)
     WRITE(81,*) "GEO sur z :",ZGEO(50,50,:)
     
     WRITE(81,*) "2) GEO sur z:",ZGEO(120,120,:)
     DEALLOCATE(PGPTROPO)
     DEALLOCATE(PGPPMER)
     DEALLOCATE(PGPPV)
     DEALLOCATE(PGPGEO)

     !**************************************************************************************************     
     !           Calcul de l'anomalie de PV � la tropo
     !**************************************************************************************************
     CALL AFFICHE("APPEL DE TROPO")
     ALLOCATE(ZPVO0     (KNXLON,KNLATI,NFLEVL))
     ZPVO0(:,:,:)=0._JPRB


     IF(ZCOEF==1) THEN
     SELECT CASE(ITYPETROPO)
     CASE(1)
        CALL TROPO3D(NFLEVL,ZCOEF,ZPVO0,PLONG,PLATI,KNLOPA,ZPRE,ZPVO)
     CASE(2)
        CALL TROPOTOT(NFLEVL,ZCOEF,ZTROPO,ZGEO,ZPVO,ZPVO0,PLONG,PLATI,KNLOPA)
     CASE(3)
        CALL TROPOSTEP(NFLEVL,ZCOEF,ZTROPO,ZGEO,ZPVO,ZPVO0,PLONG,PLATI,KNLOPA)
     CASE(4)
        CALL TROPOTOT(NFLEVL,ZCOEF,ZTROPO,ZGEO,ZPVO,ZPVO0,PLONG,PLATI,KNLOPA)
     CASE(5)
        CALL TROPO(NFLEVL,ZCOEF,ZTROPO,ZGEO,ZPVO,ZPVO0,PLONG,PLATI,KNLOPA)
     CASE(6)
        CALL TROPO_BIS(NFLEVL,ZCOEF,ZTROPO,ZGEO,ZPVO,ZPVO0,PLONG,PLATI,KNLOPA)
     CASE DEFAULT
     STOP "La valeur du type de calcul de nouvelle tropopause est incorrecte!!!"
     END SELECT
     ELSE
     SELECT CASE(ITYPETROPO)
     CASE(1)
        CALL TROPO3D(NFLEVL,ZCOEF,ZPVO0,PLONG,PLATI,KNLOPA,ZPRE,ZPVO)
     CASE(2)
        CALL TROPOTOT(NFLEVL,ZCOEF,ZTROPO,ZGEO,ZPVO,ZPVO0,PLONG,PLATI,KNLOPA)
     CASE(3)
        CALL TROPOSTEP(NFLEVL,ZCOEF,ZTROPO,ZGEO,ZPVO,ZPVO0,PLONG,PLATI,KNLOPA)
     CASE(4)
        CALL TROPO(NFLEVL,ZCOEF,ZTROPO,ZGEO,ZPVO,ZPVO0,PLONG,PLATI,KNLOPA)
     CASE(5)
        CALL TROPO(NFLEVL,ZCOEF,ZTROPO,ZGEO,ZPVO,ZPVO0,PLONG,PLATI,KNLOPA)
     CASE(6)
        CALL TROPO_BIS(NFLEVL,ZCOEF,ZTROPO,ZGEO,ZPVO,ZPVO0,PLONG,PLATI,KNLOPA)
     CASE DEFAULT
     STOP "La valeur du type de calcul de nouvelle tropopause est incorrecte!!!"
     END SELECT
     ENDIF


     ! on n'effectue le reste (sauf fin) que pour les it�rations > 0
     !IF(ZCOEF > 0.0) THEN

     !**************************************************************************************************
     !      Calcul de l'anomalie par rapport � la condition limite
     !**************************************************************************************************
     ! lecture et corrections de conditions aux limites
     CALL AFFICHE("APPEL DE TLIMIT")
     ! on passe le bon param�tre en condition limite

     IF (ITYPETROPO == 1) THEN
        ! On lit la condition limites sur les niveaux du modeles
        IF( ILIMIT == 1 ) THEN
           ! on a une condition en bas en temp�rature
           CALL TLIMIT2_NM(ILIMIT,ZPRE,ZCOEF,ZT,ZDIFF,ZPMERO,PLONG,PLATI,KNLOPA,LVERBOSE)
        ELSEIF (ILIMIT == 0 ) THEN
           ! on a une condition en bas en g�opotentiel (Psi/f0)
           CALL TLIMIT2_NM(ILIMIT,ZPRE,ZCOEF,ZGEO,ZDIFF,ZPMERO,PLONG,PLATI,KNLOPA,LVERBOSE)
        END IF
     ELSE
        ! On lit la condition limites sur le niveau pression 850hPa
        IF( ILIMIT == 1 ) THEN
           ! on a une condition en bas en temp\351rature
           CALL TLIMIT2(NFLEVL,ILIMIT,ZCOEF,ZPRE,ZPMERO,ZT,ZDIFF,PLONG,PLATI,KNLOPA,LVERBOSE)
        ELSEIF (ILIMIT == 0 ) THEN
           ! on a une condition en bas en g\351opotentiel (Psi/f0)
           CALL TLIMIT2(NFLEVL,ILIMIT,ZCOEF,ZPRE,ZPMERO,ZGEO,ZDIFF,PLONG,PLATI,KNLOPA,LVERBOSE)
        END IF
     END IF

! On d�salloue des tableaux
     DEALLOCATE(ZGEO)
     DEALLOCATE(ZPMERO)
     DEALLOCATE(ZPVO)
     DEALLOCATE(ZTROPO)

     !**************************************************************************************************
     !      On passe des tableaux 2D aux tableaux 1D (en points de grille) dans un buffer
     !**************************************************************************************************

     CALL AFFICHE("TABLEAUX : 2D -> 1D")

     ALLOCATE(PGPBUFF   (NGPTOT,1,1))
     PGPBUFF(:,:,:)=0._JPRB


     ILIT=0
     DO JGL=1,KNLATI
        DO JLON=1,KNLOPA(JGL)
           ILIT=ILIT+1
           PGPBUFF  (ILIT,1,1)=ZDIFF(JLON,JGL) ! c'est juste un intermediaire
        ENDDO
     ENDDO

! On d�salloue des tableaux
    DEALLOCATE(ZDIFF)
!

     ! Passage de PV � PV/g/f0**2 : le chgt de variable est arbitraire mais il faut s'en rappeler!!!

     ALLOCATE(PGPFIELD  (NGPTOT,NFLEVL,1,NFIELD))
     PGPFIELD(:,:,:,:)=0._JPRB

     DO JLEV=1,NFLEVL
        ILIT=0
        DO JGL=1,KNLATI
           DO JLON=1,KNLOPA(JGL)
              ILIT=ILIT+1
              PGPFIELD(ILIT,JLEV,1,1)=ZPVO0(JLON,JGL,JLEV)/RG/(COZERO**2)
           ENDDO
        ENDDO
     ENDDO
     DEALLOCATE(ZPVO0) 
     !**************************************************************************************************
     !      Transformation points de grille -> spectral
     !**************************************************************************************************

     CALL AFFICHE("TRANSFORMATION POINTS DE GRILLE -> SPECTRAL")
     ALLOCATE(PSPBUFF   (1,NSPEC2,1))
     PSPBUFF(:,:,:)=0._JPRB

     ! Passage de la condition limite  en spectral, seule l'une ou l'autre des variables
     ! temp�rature ou vorticit� sert en entr�e dans l'inversion. On passe donc le m�me tableau pour les
     ! deux arguments d'entr�e : ce n'est pas tr�s homog�ne physiquement mais bon...
     CALL DIR_TRANS(PSPSCALAR=PSPBUFF(:,:,1),PGP=PGPBUFF,KVSETSC=IVSETSC1)
     DEALLOCATE(PGPBUFF)
     CALL AFFICHE(" INV PROG")
     CALL DIR_TRANS(PSPSCALAR=PSPPV,PGP=PGPFIELD(:,:,:,1),KVSETSC=IVSETSC)
     CALL AFFICHE(" INV PROG 1")

     ALLOCATE(PSPVOR_ANO(NFLEVL,NSPEC2))
     ALLOCATE(PSI_ANO(NFLEVL,NSPEC2))
     ALLOCATE(PSPT_ANO  (NFLEVL,NSPEC2))
     PSPVOR_ANO(:,:)=0._JPRB
     PSI_ANO(:,:)=0._JPRB
     PSPT_ANO(:,:)=0._JPRB

     DO JNM=1,NSPEC2
        PSPVOR_ANO(NFLEVL,JNM)=-PSPBUFF(1,JNM,1) ! multiplication par -1 avant et apr�s qginv INDISPENSABLE
        PSPT_ANO(NFLEVL-1,JNM)=-PSPBUFF(1,JNM,1) ! pour la coh�rence avec PVano sortant de tropo!!!

     ENDDO
     DEALLOCATE(PSPBUFF)
     DEALLOCATE(PGPFIELD)


     !**************************************************************************************************
     !      Inversion en spectral
     !**************************************************************************************************

     ! Inversion : r�solution de l'�quation en nombre d'onde

     ! NSE0: Index array to find the first element of the non zero diagonals of
     ! these operators for each zonal wave number m

     ALLOCATE(SCGMAP    ((KTRONC+1)*(KTRONC+2)/2,3))
     ALLOCATE(NSEO      (0:KTRONC))

     SCGMAP(:,:)=0._JPRB
     NSEO(:)=0

     !$OMP PARALLEL DO
     DO JSP=0,KTRONC
        NSEO(JSP)=(KTRONC+1)*(KTRONC+2)/2-(KTRONC+1-JSP)*(KTRONC+2-JSP)/2
     ENDDO
     !$OMP END PARALLEL DO

     CALL CTPINI_SUSMAP(NULOUT,KTRONC,PCODIL,NSEO,SCGMAP(1,1),SCGMAP(1,2),SCGMAP(1,3))

     CALL AFFICHE("APPEL DE QGINV")

     CALL QGINV2(NSEO,SCGMAP,NSPEC2,KTRONC,NFLEVL,ZSTAM,PSI_ANO,PSPVOR_ANO,PSPT_ANO,PSPPV,ILIMIT,PAHYBR,PBHYBR,NVALUE) 

     ! On desalloue les tableaux qui ne servent plus pour gagner de la m�moire
      DEALLOCATE(NVALUE)
      DEALLOCATE(SCGMAP)
      DEALLOCATE(NSEO)
      DEALLOCATE(PSPPV)
      DEALLOCATE(ZSTAM)


     !
     ALLOCATE(PSI_ANO_AVANT(NFLEVL,NSPEC2))
     ALLOCATE(PSPT_ANO_AVANT  (NFLEVL,NSPEC2))

     PSI_ANO_AVANT(:,:)=0._JPRB
     PSPT_ANO_AVANT(:,:)=0._JPRB


      
     PSPT_ANO(:,:)=-PSPT_ANO(:,:)                ! multiplication par -1 avant et apr�s qginv INDISPENSABLE
     PSPVOR_ANO(:,:)=-PSPVOR_ANO(:,:)            ! pour la coh�rence avec PVano sortant de tropo!!!
     PSI_ANO(:,:)=-PSI_ANO(:,:)


     DEALLOCATE(PSPVOR_ANO)
     !**************************************************************************************************
     !      Ajout du r�sultat � l'�tat d'entr�e
     !**************************************************************************************************

     CALL AFFICHE("AJOUT DE LA PERTURBATION AUX DONNEES D ENTREE")
     PSPT(:,:)=PSPT(:,:)+PSPT_ANO(:,:)*(1._JPRB-ALPHA)+ALPHA*PSPT_ANO_AVANT(:,:)
     PSPFIELD2(:,:,2) = PSPFIELD2(:,:,2) +PSI_ANO(:,:)*(1._JPRB-ALPHA)+ALPHA*PSI_ANO_AVANT(:,:)
     !**************************************************************************************************
     !      Calcul de la correction de pression de surface
     !**************************************************************************************************

     CALL AFFICHE("CORRECTION DE LA PRESSION DE SURFACE")

     ALLOCATE(PSPFIELD3 (NFLEVL,NSPEC2,1))
     PSPFIELD3(:,:,:)=0._JPRB
     
     IF( ILIMIT == 0 ) THEN
        ! On passe les anomalies de temp� en points de grille
        CALL AFFICHE("TRANSFORMATION SPECTRAL -> POINTS DE GRILLE")
        ! affectation des tableaux de temp�ratures et pression
        PSPFIELD2(:,:,1)=PSPT_ANO(:,:)*(1._JPRB-ALPHA)+ALPHA*PSPT_ANO_AVANT(:,:)
        PSPFIELD3(:,:,1)=PSI_ANO(:,:)*(1._JPRB-ALPHA)+ALPHA*PSI_ANO_AVANT(:,:) 
! On garde en memoire la valeur des perturbations precedentes
        PSPT_ANO_AVANT(:,:)=PSPT_ANO(:,:)
        PSI_ANO_AVANT(:,:)=PSI_ANO(:,:)


         DEALLOCATE(PSPT_ANO)
         DEALLOCATE(PSPT_ANO_AVANT)
         DEALLOCATE(PSI_ANO)
         DEALLOCATE(PSI_ANO_AVANT)

        ! transformation spectral -> points de grille (toute la verticale en m�me temps!)


        ALLOCATE(PGPFIELD3 (NGPTOT,NFLEVL,1,1))
        PGPFIELD3(:,:,:,:)=0._JPRB

        CALL INV_TRANS(PSPSCALAR=PSPFIELD3(:,:,1),PGP=PGPFIELD3(:,:,:,1))
        DEALLOCATE(PSPFIELD3)

        ALLOCATE(PGPSI      (NGPTOT,NFLEVL))
        PGPSI(:,:)=0._JPRB
!
        PGPSI(:,:)=PGPFIELD3(:,:,1,1)

!
! On d�salloue
        DEALLOCATE(PGPFIELD3)
! 
!

       ALLOCATE(PGPFIELD  (NGPTOT,NFLEVL,1,NFIELD))
       PGPFIELD(:,:,:,:)=0._JPRB

        CALL INV_TRANS(PSPSCALAR=PSPFIELD2(:,:,1),PGP=PGPFIELD(:,:,:,1))
        ALLOCATE(PGPT      (NGPTOT,NFLEVL))
        PGPT(:,:)=0._JPRB
        PGPT(:,:)=PGPFIELD(:,:,1,1)
        DEALLOCATE(PGPFIELD)

! 
!

        ! transformation en tableau 2D
        CALL AFFICHE("TABLEAUX : 1D -> 2D")

        ALLOCATE(ZPSI_ANO    (KNXLON,KNLATI,NFLEVL))
        ALLOCATE(ZT_ANO    (KNXLON,KNLATI,NFLEVL))
        ZT_ANO(:,:,:)=0._JPRB
        ZPSI_ANO(:,:,:)=0._JPRB

        DO JLEV=1,NFLEVL
           ILIT=0
           DO JGL=1,KNLATI
              DO JLON=1,KNLOPA(JGL)
                 ILIT=ILIT+1
                 ZT_ANO(JLON,JGL,JLEV)=PGPT(ILIT,JLEV)
                 ZPSI_ANO(JLON,JGL,JLEV)=PGPSI(ILIT,JLEV)  
              ENDDO
           ENDDO
        ENDDO
! On desalloue
        DEALLOCATE(PGPSI)
        DEALLOCATE(PGPT)
        ! calcul de la nouvelle pression de surface

        ALLOCATE(ZPS_ANO_B   (KNXLON,KNLATI))
        ALLOCATE(ZPS_ANO_M (KNXLON,KNLATI))

        ZPS_ANO_M(:,:)=0._JPRB
        ZPS_ANO_B(:,:)=0._JPRB


        CALL CALCUL_PRESSION(NFLEVL,ZPRE,ZT,ZT_ANO,ZPSI_ANO,ZPS,ZPS_ANO_M,ZPS_ANO_B,PAHYBR,PBHYBR,KNLOPA,PLONG,PLATI,PREFER) 

        DEALLOCATE(ZT_ANO)
        DEALLOCATE(ZPSI_ANO)

        ! on repasse en logarithme pour respecter le format d'entr�e du fichier arp�ge

        !$OMP PARALLEL DO
        DO JGL=1,KNLATI
           DO JLON=1,KNLOPA(JGL)
              ZPS(JLON,JGL)=ZPS(JLON,JGL)+RCOEFM_PS*ZPS_ANO_M(JLON,JGL)+RCOEFB_PS*ZPS_ANO_B(JLON,JGL)
!              IF(PLATI(JLON,JGL) < latmax_surv) THEN
!                IF(PLATI(JLON,JGL) > latmin_surv) THEN
!                   IF(PLONG(JLON,JGL) < lonmax_surv) THEN
!                      IF(PLONG(JLON,JGL) > lonmin_surv) THEN
!                        WRITE(81,*) 'PLONG,PLATI,ZPS=',PLONG(JLON,JGL),PLATI(JLON,JGL),ZPS(JLON,JGL)
!                      ENDIF
!               ENDIF
!             ENDIF
!           ENDIF

              ZPS(JLON,JGL)=LOG(ZPS(JLON,JGL))

           ENDDO
        ENDDO
        !$OMP END PARALLEL DO
        DEALLOCATE(PLONG)
        DEALLOCATE(PLATI)

        ! on repasse en spectral

        ALLOCATE(PGPBUFF   (NGPTOT,1,1))
        ALLOCATE(PSPBUFF   (1,NSPEC2,1))
        PGPBUFF(:,:,:)=0._JPRB
        PSPBUFF(:,:,:)=0._JPRB

        WRITE(81,*) "Passage de la pression en spectral"
        ILIT=0
        DO JGL=1,KNLATI
           DO JLON=1,KNLOPA(JGL)
              ILIT=ILIT+1
         
              PGPBUFF  (ILIT,1,1)=ZPS(JLON,JGL) ! c'est juste un intermediaire
           ENDDO
        ENDDO
        CALL DIR_TRANS(PSPSCALAR=PSPBUFF(:,:,1),PGP=PGPBUFF)
        PSPSP(:)=PSPBUFF(1,:,1)

        DEALLOCATE(ZPS_ANO_B)
        DEALLOCATE(ZPS_ANO_M)
        DEALLOCATE(PSPBUFF)
        DEALLOCATE(PGPBUFF)
     ELSE
        DEALLOCATE(PSPT_ANO)
        DEALLOCATE(PSPT_ANO_AVANT)
        DEALLOCATE(PSI_ANO)
        DEALLOCATE(PSI_ANO_AVANT)
        DEALLOCATE(PSPFIELD3)
        DEALLOCATE(PLONG)
        DEALLOCATE(PLATI)
 
!        WRITE(81,*) "Non demand�e"
!        ! On garde en memoire la valeur des perturbations precedentes
!        PSPT_ANO_AVANT(:,:)=PSPT_ANO(:,:)
!        PSI_ANO_AVANT(:,:)=PSI_ANO(:,:)

     ENDIF

     !**************************************************************************************************
     !      Ecriture du r�sultat
     !**************************************************************************************************

     CALL AFFICHE("CALCUL DE LA FONCTION DE COURANT")


     ALLOCATE(PSPFIELD(NFLEVL,NSPEC2,NFIELD))

     PSPFIELD (:,:,:)=0._JPRB

     ! calcul des variables pronostiques du modèle à partir du tourbillon

        DO JSP=1,NSPEC2
           DO JLEV=1,NFLEVL
           PSPFIELD(NFLEVL,JSP,1)=PSPSP(JSP)
           PSPFIELD(JLEV,JSP,2)=PSPFIELD2(JLEV,JSP,2)
           PSPFIELD(JLEV,JSP,3)=PSPT(JLEV,JSP)
           ENDDO
        ENDDO

     PSPFIELD2(:,:,:)=0._JPRB


     CALL AFFICHE("ECRITURE DU RESULTAT")
     CALL ECRIRE_DONNEES(NFIELD,CFIELD,PSPFIELD(:,:,:),PSPFIELD2(:,:,:),"OUTPUT",KTRONC,NFLEVL,NGPTOT,NSPEC2,NDIM0G(:))

  ENDIF

  !**************************************************************************************************
  !     D�sallocation des tableaux
  !**************************************************************************************************

  CALL AFFICHE("DESALLOCATION DES TABLEAUX")
  ! Desallocation des tableaux
  DEALLOCATE(PSPFIELD)
  DEALLOCATE(PSPFIELD2)
  DEALLOCATE(PSPT)
  DEALLOCATE(PSPSP) 
  DEALLOCATE(ZPS)
  DEALLOCATE(ZPRE)
  DEALLOCATE(ZT)
  DEALLOCATE(NDIM0G)


END PROGRAM INVERSION_MASTER
