        PROGRAM PROMELANGE
!
! ***** PROGRAMME LISANT  DES FICHIERS ARPEGE/ALADIN ET  EN MODIFIE UN
!
!       BUT.
!      ------
!
! 	CE PROGRAMME LIT UN FICHIER  ALADIN OU ARPEGE
!                    ET RAJOUTE DES CHAMPS
!
!       METHODE.
!     ------------
!
!        LECTURE DU CADRE DU FICHIER FA , DE LA DATE
!
!      REMARQUE.
!    ----------------
!    
!
!        SOUS-PROGRAMMES INTERNES.
!      ----------------------------
!
!
!
!        SOUS PROGRAMMES EXTERNES
!     ------------------------------
!        lfilec,fanion,facile,faitou,lficas,lfilaf,lfinfo,lfifer,lfilas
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
        IMPLICIT NONE
!                         Nb de bits pour les entiers 64 sur FA	
         INTEGER,PARAMETER  :: JPINTLEN=8
!                                Fichier d'entree
!
        INTEGER  :: IUFD=11
        INTEGER  :: IUFDA=12
        INTEGER  :: INUMER=13
!
	INTEGER  :: INLATI,INXLON,INIVER 
	INTEGER  :: INLATIA,INXLONA
        INTEGER  :: IGUX,ILUX 
        INTEGER  :: IGUXA,ILUXA
        INTEGER  :: IMAX,JMAX 
	INTEGER  :: JI,JJ
        INTEGER  :: IREP

        LOGICAL  ::  LLOUT		
	REAL,DIMENSION(18)   ::  ZGEOM
	CHARACTER (LEN=16)   :: CADRE
        CHARACTER (LEN=16)   :: CADREA
!	
	INTEGER KDATE(11)
        INTEGER KDATEA(11)  
        INTEGER IDATE(11)

        INTEGER   :: KULOUT=6
!
        WRITE(KULOUT,*) ' -----------------------------'
        WRITE(KULOUT,*)  '  PROGRAMME PROMELANGE          '
 
        WRITE(KULOUT,*) ' -----------------------------'
!
!
!       1./ LECTURE  ARPEGE EN ENTREE
!
! 
        CADRE="FPOS"

        CALL PROLECFA(IUFD,CADRE,INLATI,INXLON,KDATE
     &                       ,IGUX,ILUX)
!
!       2./ LECTURE  ARPEGE EN ENTREE

!
        CADREA="FPOSA"

        CALL PROLECFA(IUFDA,CADREA,INLATIA,INXLONA,KDATEA
     &                       ,IGUXA,ILUXA)
!
!      3./ TEST  CONTROLE  SIMPLIFIE  
!

        IF(INLATI.NE.INLATIA.OR.INXLON.NE.INXLONA) THEN

        WRITE(KULOUT,*) ' **************************************'
        WRITE(KULOUT,*) '      ------- ERREUR --------------'
        WRITE(KULOUT,*) ' FIC 11 INLATI  INXLON  ', INLATI,INXLON
        WRITE(KULOUT,*) ' FIC 12 INLATIA INXLONA ',INLATIA,INXLONA
        WRITE(KULOUT,*) ' ***************************************'
        STOP 1112
        ENDIF
  
       IF(KDATE(1).NE.KDATEA(1).OR.KDATE(2).NE.KDATEA(2).OR.
     &   KDATE(3).NE.KDATEA(3).OR.KDATE(4).NE.KDATEA(4)) THEN 
        WRITE(KULOUT,*) ' ***********************************'
        WRITE(KULOUT,*) '      ------- ERREUR --------------'
        WRITE(KULOUT,*) ' FIC 11 KDATE  ',(KDATE(JJ),JJ=1,11)
        WRITE(KULOUT,*) ' FIC 12 KDATEA ',(KDATEA(JJ),JJ=1,11)
        WRITE(KULOUT,*) ' ***********************************'
!        STOP 0001
        ENDIF 

!
!      4./  AJOUT DES CHAMPS de 12 dans 11
!
        CALL PROAJOUT(IUFD,IUFDA,INLATI,INXLON)

!
!      5./  APPEL FICHIER LFI MESONH 
!
        IF(KDATE(7).NE.0) THEN
!                echeance 0 pas d appel LFI

        CALL PROLECLFI(INUMER,IMAX,JMAX,IDATE)
        WRITE(KULOUT,*) ' FIC 13 IDATE',(IDATE(JJ),JJ=1,11)
        WRITE(KULOUT,*) ' FIC 13 IMAX,JMAX ',IMAX,JMAX
!
!      6./ ON TOUILLE ON MELANGE ET LE LAPIN SORT
!            DU CHAPEAU
        
        CALL PROMEL(IUFD,INUMER,INLATI,INXLON,IMAX,JMAX)

!
!        tout propre 
!
         CALL LFIFER(IREP,INUMER,'KEEP')

         ENDIF
         WRITE(6,*)'TRY to CLOSE FILE',IUFD
         CALL FAIRME(IREP,IUFD,'KEEP')
         WRITE(6,*)'TRY to CLOSE FILE',IUFDA
         CALL FAIRME(IREP,IUFDA,'KEEP')
!        fini
        STOP 

        END
