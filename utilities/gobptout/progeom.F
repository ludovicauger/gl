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
!                  JMA 21/03/2010  Introduction Falimu 
!------------------------------------------------------------------
!
        IMPLICIT NONE
       CHARACTER (LEN=16)   :: CADRE
       INTEGER :: KULA
       INTEGER :: KCHAAL
       INTEGER :: KULSOR
       INTEGER,DIMENSION(11) :: KDATE
!-----------------------------------------------------------------       
       INTEGER,PARAMETER  :: NDGSUR =1
       INTEGER,PARAMETER  :: NDGSA = 1-NDGSUR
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
        INTEGER, ALLOCATABLE,DIMENSION(:)  :: KNLOPA
        INTEGER, ALLOCATABLE,DIMENSION(:)  :: KNOZPA
        REAL, ALLOCATABLE,DIMENSION(:) :: PVALH
        REAL, ALLOCATABLE,DIMENSION(:) :: PVBH
        REAL, ALLOCATABLE,DIMENSION(:) :: PSINLA
        INTEGER        :: IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON
        INTEGER                        :: KHTYP
        INTEGER                         :: KFLEV
        REAL                           :: PREF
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
       INTEGER,ALLOCATABLE,DIMENSION(:) :: KSEC2GG
!       au plus  22+nombre de latitude
       REAL,ALLOCATABLE,DIMENSION(:) :: PSEC2
!        au plus    10+2*(nombreniveaxverticaux+1)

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

        CALL FALIMU(IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON)

        ALLOCATE(KNLOPA(NDGSA:IMAXGL))
        ALLOCATE(KNOZPA(NDGSA:IMAXGL))
        ALLOCATE(PSINLA(NDGSA:IMAXGL))
        ALLOCATE(PVALH(0:IMAXLEV))
        ALLOCATE(PVBH(0:IMAXLEV))
        KINF=1
        KDGSA=NDGSA
        KDGEN=IMAXGL+NDGSUR
        KNXLON=IMAXLON
        KDGL=IMAXGL
        KFLEV=IMAXLEV
        CDOMT="GLOBAL"
     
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
!                   ALLOCATION MEMOIRE
         ALLOCATE (KSEC2GG(22+KDGL))
         ALLOCATE (PSEC2(10+2*(KFLEV+1)))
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
!             De allocation 
        DEALLOCATE(KNLOPA)
        DEALLOCATE(KNOZPA)
        DEALLOCATE(PSINLA)
        DEALLOCATE(PVALH)
        DEALLOCATE(PVBH)
        DEALLOCATE (PSEC2)
        DEALLOCATE (KSEC2GG)

        RETURN
        END 
