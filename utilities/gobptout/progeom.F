        SUBROUTINE PROGEOM(CADRE,KULA,KCHAAL,KULSOR,KDATE,KSEC1,LLBAVE)
!        
!       BUT.
!      ------
!
!
!
!       METHODE.
!     ------------
!
!      REMARQUE.
!    ----------------
!         EN entree NDGL est arbitraire apres le passage dans chien
!                   on se retrouve avec les vraies valeurs donc
!                   le vrai KDGL  attention !!! avec l'histoire des
!                                  points aux poles 
!
!      
!        SOUS-PROGRAMMES INTERNES.
!      ----------------------------
!
!       
!
!
!        SOUS PROGRAMMES EXTERNES
!     ------------------------------
!     
!        REFERENCE.
!     --------------
!
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT    5/7/98
!
!
!        MODIFICATIONS.
!        --------------
!                 
!                  JMA aout 98
!                  JMA fev 01
!------------------------------------------------------------------
!
        IMPLICIT NONE
       CHARACTER (LEN=16)   :: CADRE
       INTEGER :: KULA
       INTEGER :: KCHAAL
       INTEGER :: KULSOR
       INTEGER,DIMENSION(11) :: KDATE
!-----------------------------------------------------------------       
       INTEGER,PARAMETER  ::   NLEV=120 
       INTEGER,PARAMETER  ::   NDGL=640 
       INTEGER,PARAMETER  ::   NSMAX=319
!-------------------------------------------------------------------
       INTEGER,PARAMETER  :: NDGSUR =1
       INTEGER,PARAMETER  :: NDGSA = 1-NDGSUR
       INTEGER,PARAMETER  :: NDGEN = NDGL+NDGSUR 
       INTEGER            :: KDGEN
       INTEGER            :: KDGSA  
       LOGICAL            :: LLBAVE
!------------------------------------------------------------------      
       	INTEGER              :: KTYPTR
       	REAL                 :: PSLAPO
        REAL                 :: PLOCEN
!       REAL                 :: ZSLOPO
        REAL                 :: ZSTRET
        INTEGER              :: KTRONC
        INTEGER              :: KDGL
        INTEGER              :: KNXLON
	INTEGER,DIMENSION(NDGSA:NDGEN) :: KNLOPA
	INTEGER,DIMENSION(NDGSA:NDGEN) :: KNOZPA
	INTEGER                        :: KHTYP
	REAL,DIMENSION(NDGSA:NDGEN)    :: PSINLA
	INTEGER                         :: KFLEV
	REAL                           :: PREF
	REAL,DIMENSION(0:NLEV)          :: PVALH
	REAL,DIMENSION(0:NLEV)          :: PVBH
!
	LOGICAL                         :: LDPOLE
	LOGICAL                         :: LDFICP
	INTEGER                         :: KQUAD 
!
        INTEGER                          :: KINF 
        REAL                             :: ZEPS
        INTEGER                          :: ICHALU
	CHARACTER (LEN=8)                :: CDOMT
	INTEGER                          :: JLEV
        INTEGER                          :: KULOUT=6
! ------------------------------------------------------------------
!      parametre pour le grib  
!     
       INTEGER,DIMENSION(37) :: KSEC1
!   	    parameter for GRIB code section 1 
       INTEGER,DIMENSION(22) :: KSEC2PL
       INTEGER,DIMENSION(22) :: KSEC2ML
       INTEGER,DIMENSION(22+NDGL) :: KSEC2GG
       REAL,DIMENSION(10+2*(NLEV+1)) :: PSEC2 
!        	real parameter for GRIB section 2
        INTEGER,DIMENSION(2) ::  KSEC3
!         	parameter for grib section 3 bip map section

        REAL,DIMENSION(2)    :: PSEC3
!        	real parameter for GRIB section 3 missing data value
!       
       INTEGER,DIMENSION(42) ::  KSEC4 
!-----------------------------------------------------------------       

!       
!
          ZEPS=1.E-10
          
        LDPOLE=.TRUE.
!       on considere que l'on traite les poles        
!        
         KINF=1
         KDGSA=NDGSA
         KDGEN=NDGEN
         KFLEV=NLEV
!----------------------- appel d'un clone de CHIEN 
             
        CALL PROCHIEN (CADRE,KTYPTR,PSLAPO,PLOCEN,
     &       ZSTRET,KTRONC,KDGL,KNXLON,KNLOPA,KNOZPA,PSINLA,
     &       KHTYP,KFLEV,PREF,PVALH,PVBH,LDPOLE,KQUAD,KINF,
     &       KDGSA,KDGEN,ZEPS,LDFICP,KULOUT)
!
          KDGEN=KDGL+NDGSUR
!
        WRITE(KULOUT,*) ' TRONCATURE                   = ',KTRONC 
        WRITE(KULOUT,*) ' NOMBRE DE LONGITUDE = ', KNXLON
        WRITE(KULOUT,*) ' NOMBRE DE LATITUDE SANS LES POLES = ', KDGL
        WRITE(KULOUT,*) ' NOMBRE DE  NIVEAUX VERTICAUX = ', KFLEV
        WRITE(KULOUT,*) ' SINUS de LATITUDE DU POLE = ', PSLAPO
        WRITE(KULOUT,*) ' COSINUS LONGITUDE DU POLE = ', COS(PLOCEN)
        WRITE(KULOUT,*) ' SINUS LONGITUDE DU POLE = ', SIN(PLOCEN)
        WRITE(KULOUT,*) ' FACTEUR d ECHELLE      = ', ZSTRET  
!         
!       on multiplie par la pression de reference la fonction de A verticale
         DO JLEV=0,KFLEV
         PVALH(JLEV)=PVALH(JLEV)*PREF
         ENDDO
!         
!        REMPLISSAGE DES KSEC2,KSEC3,KSEC4 
!        
        CALL PROENSUITE(KTYPTR,PSLAPO,PLOCEN,
     &          ZSTRET,KTRONC,KDGL,KNXLON,KNLOPA,PSINLA,
     &          KHTYP,KFLEV,PVALH,PVBH,KDGSA,KDGEN,
     &          KSEC2PL,KSEC2ML,KSEC2GG,KSEC3,KSEC4,PSEC2,PSEC3)
!
!                LECTURE SEQUENTIELLE DES CHAMPS
!                 PUIS ECRITURE 
!
        ICHALU=0 
!
 	CALL PROLECN(KULA,KCHAAL,KULSOR,KTRONC,KDGL,KNXLON,
     &              KFLEV,KDATE,CDOMT,ICHALU,LLBAVE,LDFICP,
     &    KSEC1,KSEC2PL,KSEC2ML,KSEC2GG,KSEC3,KSEC4,PSEC2,PSEC3)
!
	WRITE(KULOUT,*) ' NOMBRE DE CHAMPS LU ET ECRITS ',ICHALU
        WRITE(KULOUT,*) '-----------------------------------------'
!                
        RETURN
        END 
