!----------------------------------------------------------------------
! NA NACTEX : Contient les variables logiques controlant les
! ---------   differentes phases de CANARI
!  Auteurs       : C. Blondin 03/90
!  Modifications : Ph. Caille 01/92, P.Moll 01/93, V.Casse 03/93
!                  Ph. Caille 04/94, F. Taillefer 06/94
!                  Ph. Caille 03/96
!----------------------------------------------------------------------
!  LAEINC  : .T. incremental (3 fichiers en entree)
!  LAEOBS  : .T. lecture du fichier d'observations
!  LAERH2Q : .T. conv. des hum. rel. en hum. specif. pour les TEMP
!  LAEOMF  : .T. calcul et saisie des residus via NCMOMF
!  NAEINC  :  0 --> OMF (defaut), 1 --> OMF + FC1, 2 --> OMN
!  LAEOMN  : .T. calcul et saisie des residus via NCMOMN
!  LAECHK  : .T. controle de qualite des observations
!  LAEPDS  : .T. analyse de la pression de surface
!  LAEUVT  : .T. analyse du vent et de la temperature
!  LAEHUM  : .T. analyse de l'humidite
!  LAET2M  : .T. analyse de la temperature a 2 metres
!  LAEH2M  : .T. analyse de l'humidite a 2 metres
!  LAEV1M  : .T. analyse du vent a 10 metres
!  LAESNM  : .T. analyse de neige (Cressman)
!  LAESST  : .T. analyse de la temperature de surface de la mer (SST)
!  LAEICS  : .T. initialisation des champs de surface
!  LAECDS  : .T. calcul des champs diagnostics de surface
!  LAESTU  : .T. utilisation de statistiques assimilees
!  LAESTA  : .T. assimilation des statistiques
!  LAEWIO  : .T. ecriture d'un fichier ARPEGE contenant les champs analyses
!  LAERFO  : .T. recopie du fichier CMAFOC en fin d'analyse
!  LAEOCH  : .T. recopie limitee aux obs. retenues via NACTDO
!  LAEFCQ  : .T. creation du fichier utilise pour la reecriture des
!                codes qualite dans la BDM
!  LAEKAL  : .T. ecriture des statistiques pour C351 (ICMSHANALSTA3)
!  LCAPACH : .T. utilisation d'APACHE dans les operateurs d'obs.
!  LSONLY  : .T. assimilation des champs de surface uniquement.
!  RCLIMCA : coef. de rappel vers la climatologie des champs de surface
!  RCLISST : coef. de rappel vers la climatologie de SST
!  RLISWS  : coef. de lissage pour le rappel diurne de Ws
!----------------------------------------------------------------------
      NAMELIST / NACTEX / LAEINC  , LAEOBS  , LAERH2Q , LAEOMF  ,
     s                    LAEOMN  , LAECHK  , LAEPDS  , LAEUVT  ,
     s                    LAEHUM  , LAET2M  , LAEH2M  , LAEV1M  ,
     s                    LAESNM  , LAESST  , LAEICS  , LAECDS  ,
     s                    LAESTU  , LAESTA  , LAEWIO  , LAERFO  ,
     s                    LAEOCH  , LAEFCQ  , LAEKAL  , NAEINC  ,
     s                    LCAPACH , LSONLY  , RCLIMCA , RCLISST ,
     s                    RLISWS
