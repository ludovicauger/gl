        SUBROUTINE PROAJOUT(IUFD,IUFDA,INLATI,INXLON)
!***** SUBROUTINE  LIT UN CERTAIN NOMBRE DE CHAMPS  
!
!       BUT.
!      ------
!
! 	CETTE SUBROUTINE LIT UN CERTAIN NOMBRE DE CHAMPS
!       DU FICHIER 12 et LES MET SUR 11 
!                  
!
!       METHODE.
!     ------------
!
!        
!

!      REMARQUE.
!    ----------------
!     
!
!
!
!        SOUS PROGRAMMES EXTERNES
!     ------------------------------
!       facile,faienc 
!
!        REFERENCE.
!     --------------
!
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/COOPE  17/02/2006
!
!
!        MODIFICATIONS.
!        --------------
!------------------------------------------------------------------
!
        USE parkind1, ONLY : jprb

        IMPLICIT NONE
        INTEGER  :: IUFD
        INTEGER  :: IUFDA
        INTEGER  :: KREP, KNGRIB, KNBITS, KSTRON, KPUILA
        LOGICAL  :: LDEXIS , LDCOSP ,LDEXISA
        INTEGER  :: INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL

        INTEGER,PARAMETER :: INB=19
!
	INTEGER  :: INLATI,INXLON
	INTEGER  :: JI,JJ,JF,IREP
        CHARACTER (LEN=4)  :: CDPREF
        CHARACTER (LEN=4),DIMENSION (INB) :: CDPREFM =(/
     &  "SURF","SURF","SURF",
     &  "SURF","PROF","SURF",
     &  "SURF","SURF","SURF",
     &  "SURF","SURF","SURF",
     &  "SURF","SURF","SURF",
     &  "SURF","SURF",
     &  "SURF","SURF"/)

        CHARACTER (LEN=16)  :: CDSUFF
        CHARACTER  (LEN=16),DIMENSION (INB) :: CDSUFM = (/
     & "Z0.FOIS.G   ","ALBEDO      ","EMISSIVITE  ",
     & "ET.GEOPOTENT","RESERV.GLACE","RESERV.GLACE",
     & "IND.TERREMER","PROP.VEGETAT","VAR.GEOP.ANI",  
     & "VAR.GEOP.DIR","IND.VEG.DOMI","RESI.STO.MIN",
     & "IND.FOLIAIRE","RES.EVAPOTRA","GZ0.THERM   ",
     & "PROP.ARGILE ","PROP.SABLE  ",
     & "RESERV.INTER","EPAIS.SOL   "/)
!     

        INTEGER :: KULOUT=6

!        champ a lire

         REAL(KIND=JPRB), ALLOCATABLE :: Z_LIRE(:)
         REAL        :: ZMAX,ZMIN


!        INITIALISATION
  
         ALLOCATE(Z_LIRE(INLATI*INXLON))
         JI=0
!       on recupere les caracteristiques generales
      CALL FAVEUR(IREP,IUFD,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
!
       WRITE(KULOUT,*) ' CHAMPS CONSTANTS AJOUTES '
       WRITE(KULOUT,*) ' --------------------------'
       DO JF=1,INB
         
        CDPREF=CDPREFM(JF)
        CDSUFF=CDSUFM(JF)
!
!         test de presence 
!
        CALL FANION ( KREP, IUFD, CDPREF, JI, CDSUFF, LDEXIS,
     &              LDCOSP, KNGRIB, KNBITS, KSTRON, KPUILA )

        IF(.NOT.LDEXIS) THEN
!        on va combler le trou

         CALL FACILE(IREP,IUFDA,CDPREF,JI,CDSUFF,Z_LIRE,.FALSE.)
            IF(IREP.NE.0) THEN
            WRITE(KULOUT,*) 'ERREUR LECTURE ',IUFDA," -> ",CDPREF,CDSUFF
!    pour eviter l erreur finale
            Z_LIRE=0.
!  on  saute le stop           STOP 12
            ENDIF 

          ZMAX=MAXVAL(Z_LIRE)
          ZMIN=MINVAL(Z_LIRE)
         WRITE(KULOUT,*) "  ",CDPREF,CDSUFF,
     &      " MAX et MIN ",ZMAX," ",ZMIN
!         on recupere l'entourage de codage du champ particulier
        CALL FANION ( KREP, IUFDA, CDPREF, JI, CDSUFF, LDEXISA,
     &              LDCOSP, KNGRIB, KNBITS, KSTRON, KPUILA )
!          on remet le champ avec le compactage desire 
      CALL FAGOTE(IREP,IUFD,KNGRIB,KNBITS,INBCSP,ISTRON,IPUILA,IDMOPL)
!          on ecrit 
         CALL FAIENC(IREP,IUFD,CDPREF,JI,CDSUFF,Z_LIRE,.FALSE.)
           IF(IREP.NE.0) THEN
            WRITE(KULOUT,*) 'ERREUR ECRITURE ',IUFD," -> ",CDPREF,CDSUFF
            STOP 11
            ENDIF 
!                               test fanion 
          ENDIF
         ENDDO
! 
         DEALLOCATE(Z_LIRE)

         RETURN
         END 
