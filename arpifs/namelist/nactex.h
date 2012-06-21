C----------------------------------------------------------------------
C NA NACTEX : Contient les variables logiques controlant les
C ---------   differentes phases de CANARI
C  Auteurs       : C. Blondin 03/90
C  Modifications : Ph. Caille 01/92, P.Moll 01/93, V.Casse 03/93
C                  Ph. Caille 04/94, F. Taillefer 06/94
C                  Ph. Caille 03/96
C----------------------------------------------------------------------
C  LAEINC  : .T. incremental (3 fichiers en entree)
C  LAEOBS  : .T. lecture du fichier d'observations
C  LAERH2Q : .T. conv. des hum. rel. en hum. specif. pour les TEMP
C  LAEOMF  : .T. calcul et saisie des residus via NCMOMF
C  NAEINC  :  0 --> OMF (defaut), 1 --> OMF + FC1, 2 --> OMN
C  LAEOMN  : .T. calcul et saisie des residus via NCMOMN
C  LAECHK  : .T. controle de qualite des observations
C  LAEPDS  : .T. analyse de la pression de surface
C  LAEUVT  : .T. analyse du vent et de la temperature
C  LAEHUM  : .T. analyse de l'humidite
C  LAET2M  : .T. analyse de la temperature a 2 metres
C  LAEH2M  : .T. analyse de l'humidite a 2 metres
C  LAEV1M  : .T. analyse du vent a 10 metres
C  LAESNM  : .T. analyse de neige (Cressman)
C  LAESST  : .T. analyse de la temperature de surface de la mer (SST)
C  LAEICS  : .T. initialisation des champs de surface
C  LAECDS  : .T. calcul des champs diagnostics de surface
C  LAESTU  : .T. utilisation de statistiques assimilees
C  LAESTA  : .T. assimilation des statistiques
C  LAEWIO  : .T. ecriture d'un fichier ARPEGE contenant les champs analyses
C  LAERFO  : .T. recopie du fichier CMAFOC en fin d'analyse
C  LAEOCH  : .T. recopie limitee aux obs. retenues via NACTDO
C  LAEFCQ  : .T. creation du fichier utilise pour la reecriture des
C                codes qualite dans la BDM
C  LAEKAL  : .T. ecriture des statistiques pour C351 (ICMSHANALSTA3)
C  LCAPACH : .T. utilisation d'APACHE dans les operateurs d'obs.
C  RCLIMCA : coef. de rappel vers la climatologie des champs de surface
C  RCLISST : coef. de rappel vers la climatologie de SST
C  RLISWS  : coef. de lissage pour le rappel diurne de Ws
C----------------------------------------------------------------------
      NAMELIST / NACTEX / LAEINC  , LAEOBS  , LAERH2Q , LAEOMF  ,
     s                    LAEOMN  , LAECHK  , LAEPDS  , LAEUVT  ,
     s                    LAEHUM  , LAET2M  , LAEH2M  , LAEV1M  ,
     s                    LAESNM  , LAESST  , LAEICS  , LAECDS  ,
     s                    LAESTU  , LAESTA  , LAEWIO  , LAERFO  ,
     s                    LAEOCH  , LAEFCQ  , LAEKAL  , NAEINC  ,
     s                    LCAPACH , RCLIMCA , RCLISST , RLISWS
