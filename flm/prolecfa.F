        SUBROUTINE PROLECFA(IUFD,CADRE,INLATI,INXLON,KDATE
     &                       ,IGUX,ILUX)
!
! ***** SUBROUTINE  LISANT UN FICHIER ARPEGE/ALADIN 
!
!       BUT.
!      ------
!
! 	CETTE SUBROUTINE LIT UN FICHIER  ALADIN OU ARPEGE
!                  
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
         
          INTEGER, PARAMETER :: JPDBLE = 8, JPDBLR = 8
!                                Fichier d'entree
!
        INTEGER  :: IUFD	
	INTEGER  :: INIMES=1
        INTEGER  :: IBARP=1
	INTEGER  :: IREP,IBARI,ILGA,IPOSEX
	INTEGER  :: INLATI,INXLON,INIVER 
        INTEGER  :: IGUX,ILUX
	INTEGER  :: JI,JJ
	REAL     :: PLONW,PLATS,PLONE,PLATN
        LOGICAL  ::  LLNOMM, LLERFA, LLIMST
        LOGICAL  ::  LLOUT		
	REAL,DIMENSION(18)   ::  ZGEOM
	CHARACTER (LEN=16)   :: CADRE
!	
	INTEGER KDATE(11)
!    Interface 64 bits avec l' auxilaire  :  
       INTEGER(KIND=JPINTLEN) IDATE_64(11)		
       INTEGER INLOPA (8), INOZPA (250)
       INTEGER ITRONC , ITYPTR
       REAL (KIND=JPDBLR) ZSLAPO, ZCLOPO, ZSLOPO, ZCODIL,ZREF 
       REAL (KIND=JPDBLR) ZSINLA (1000), ZVALH (0:100)
       REAL (KIND=JPDBLR) ZVBH (0:100)
       LOGICAL LGARD
!        	
        INTEGER  :: IN
        CHARACTER  (LEN=24) :: CDNOM=' '
! 
        INTEGER              :: KULOUT=6

!  
        WRITE(KULOUT,*) ' -----------------------------'
        WRITE(KULOUT,*)  '  LECTURE UNITE         ',IUFD
        WRITE(KULOUT,*) ' -----------------------------'
!
!
!       1./RECUPERATION DU CADRE DU FICHIER ARPEGE EN ENTREE
!
! 	1.0/ INITIALISATION
!      	unite d'entree
        LLERFA=.FALSE.
        LLNOMM=.FALSE.
        LLIMST=.FALSE.
!    
!	
!      INIMES et le CALL LFIDEB sont necessaires pour debugger LFI/et LFA	
!        INIMES=2
!        CALL LFIDEB(.TRUE.)
!
!       1.1/ OUVERTURE DU FICHIER ARPEGE  AROME
!
        CALL FAITOU(IREP,IUFD,LLNOMM,CDNOM,'UNKNOWN',LLERFA,
     &            LLIMST,INIMES,IBARP,IBARI,CADRE)
!
!
!       1.2/ LECTURE  ET TEST DU CADRE DU FICHIER ARPEGE
!
!          en cas de test  
!          LLOUT=.TRUE.
!          CALL LFILAF(IREP,IUFD,LLOUT) 
!
       CALL FACIES(CADRE,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,
     & ITRONC,INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREF,
     & ZVALH,ZVBH,LGARD) 
!2345
        WRITE(*,*)" INLATI,INXLON ",INLATI,INXLON
        WRITE(*,*)" INIVER ",INIVER
        ILUX=INLOPA(4)
        IGUX=INLOPA(6)
         WRITE(*,*) "  ILUX,IGUX ",ILUX,IGUX
!
!      2 .0/ RECUPERATION DE LA DATE
!       	COMME CECI POUR BIEN SE POSITIONNER AU DEBUT DES CHAMPS !
!
        CALL LFINFO(IREP,IUFD,'DATE-DES-DONNEES',ILGA,IPOSEX)
	IF (IREP.NE.0) THEN
        	GOTO 1001
        ELSEIF (ILGA.EQ.0) THEN
        	IREP=-60
        	GOTO 1001
        ELSEIF (ILGA.NE.11) THEN
        	IREP=-61
        	GOTO 1001
        ENDIF
!
	CALL LFILEC(IREP,IUFD,'DATE-DES-DONNEES',IDATE_64,ILGA)
!
        DO JI=1,11
        KDATE(JI)=INT(IDATE_64(JI))
        ENDDO
!       
        WRITE(KULOUT,*) '---------------------------------------'
        WRITE(KULOUT,*) ' DATE LUE SUR LE FICHIER A TRAITER'
        WRITE(KULOUT,*) (KDATE(JJ),JJ=1,11)
        WRITE(KULOUT,*) '---------------------------------------'
!
        RETURN 
!
 
1001    WRITE(KULOUT,*) ' ERREEEEEEEEEUUUUUUUUURRR FICHIER '
        WRITE(KULOUT,*) ' IREP = ',IREP
        STOP 777
        END
