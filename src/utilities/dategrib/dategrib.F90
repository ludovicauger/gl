PROGRAM DATEGRIB
!
!  BUT    :
!              LECTURE de LA DATE  D UN FICHIER GRIBE  
!
!  METHODE :  ENVOI du nom du fichier sur ligne de commande
!               DATEGRIB -i filename -v 
!             APPEL aux subroutines contenues  dans libemos 
!              pour ouvrir,connaitre la taille des enregistrements
!              et pour lire  l entete du premier article-grib
!       REMARQUE: on considere que tous les enregistrements
!                 ont la meme date 
!             
!  
!  SUBROUTINES EXTERNES :
!           GRIBEX, PBOPEN ,PBSIZE,  PBGRIB , PBCLOSE
! 
!      AUTEUR : Jm Audoin CNRM GMAP
!      DATE   : 22/01/2008 
!
!      MOD :
!
!---------------------------------------------------------
IMPLICIT  NONE

INTEGER, PARAMETER :: JPBYTES=4
!                        `---> The number of bytes in an INTEGER
!
!     Integer arguments for GRIBEX call
!
INTEGER :: KSEC0(2)
INTEGER :: KSEC1(1024)
INTEGER :: KSEC2(1024)
INTEGER :: KSEC3(2)
INTEGER :: KSEC4(512)
!
!     Floating point arguments for GRIBEX call
!
REAL :: PSEC2(512)
REAL :: PSEC3(2)
REAL(KIND=8) , DIMENSION(:) , ALLOCATABLE :: PSEC4
!
!     Array for the GRIB product
!
INTEGER , DIMENSION (:), ALLOCATABLE ::KGRIB
 
INTEGER  :: IFILE, ILONG, IDATE, NARGS, IARGC, KRET, IFILEN, &
          & KLENP, KLENG, KWORD, IAN, IMOIS, IJOUR, IHEURE, &
          & IECH

CHARACTER(len=2)   :: CLINPUT
CHARACTER(len=256) :: CLFILE

LOGICAL   ::  LLBAVE =.FALSE.

 
!   initialisation 

IFILE = 0
KRET = 5
CLFILE="errgrib"

!    lecture nom du fichier
NARGS = IARGC()
CALL GETARG(1,CLINPUT)

IF(CLINPUT == '-i') THEN
  CALL GETARG(2,CLFILE)
ELSE
  WRITE(*,*) 'Usage: DATEGRIB -i inputfile' 
  STOP
END IF
      
IF (NARGS >= 3) THEN
  CALL GETARG(3,CLINPUT)
  IF(CLINPUT == '-v') THEN 
!                  option BAVARDE
    LLBAVE=.TRUE.
  ELSE
    WRITE(*,*) 'Usage: DATEGRIB -i inputfile -v '
  END IF
ENDIF

IFILEN = INDEX(CLFILE,' ') - 1

WRITE (*,*) " ---"
WRITE (*,*) "  TRAITEMENT FICHIER ",CLFILE (1:IFILEN)
WRITE (*,*) "  RECHERCHE DE LA DATE SUR CE FICHIER "
IF(.NOT.LLBAVE) WRITE (*,*) " plus d infos avec option -v "
WRITE (*,*) " ---"

CALL PBOPEN( IFILE,CLFILE (1: IFILEN) , 'r', KRET)
IF ( KRET < 0 ) THEN
  WRITE (*,*) "PROBLEME ",KRET," POUR ",CLFILE (1:IFILEN)
  STOP ' erreur fichier- Fault in PBOPEN '
ENDIF

!  ouverture  du fichier 
    
CALL PBSIZE(IFILE,KRET)
IF( KRET < 0 ) THEN
  WRITE  (*, *) 'DATEGRIB:Return code from PBSIZE',KRET
  STOP 'Fault in PBSIZE'
ENDIF
IF (LLBAVE) WRITE(*,*) 'KRET issu de PBSIZE ',KRET

KLENG=KRET
ALLOCATE (KGRIB(KLENG))

CALL PBGRIB( IFILE, KGRIB, KLENG, ILONG, KRET )
IF( KRET < 0 ) THEN
  IF( KRET < -1 ) THEN
     WRITE  (*,*) 'DATEGRIB: End of file.'
     CALL PBCLOSE(IFILE, KRET)
     STOP 'EOF'
  ELSE
     WRITE (*,*) 'DATEGRIB: Return code PBGRIB = ',KRET
     CALL PBCLOSE(IFILE, KRET)
     STOP 'Fault in PBGRIB'
  ENDIF
ENDIF

IF(LLBAVE) WRITE(*,*)'ILONG issu de PBGRIB = ',ILONG

!
!       Decode (unpack) entire GRIB message.
!         On est oblige de decompacter 
!
!        KLENG = (ILONG+JPBYTES-1)/JPBYTES

KLENP= (ILONG+JPBYTES-1)* 6
IF (LLBAVE) WRITE(*,*) 'KLENP confortable exagere ',KLENP
ALLOCATE (PSEC4(KLENP))

KRET = 1
CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4, &
          & PSEC4,KLENP,KGRIB,KLENG,KWORD,'D',KRET)
!
!       test/ Check return code
!
IF( KRET == -6 ) WRITE(*,*) 'DATEGRIB: Pseudo-grib data found.'
IF( KRET < 0 ) THEN
  WRITE(*,*) 'DATEGRIB: GRIBEX return code = ',KRET
  STOP 777
ENDIF
!
!       codage Date
!
IAN=KSEC1(10)+((KSEC1(21)-1)*100)
IMOIS=KSEC1(11)
IJOUR=KSEC1(12)
IHEURE=KSEC1(13)
IECH=KSEC1(16)
IDATE=IJOUR + (IMOIS*100)+(IAN*10000)
!       DATE de la forme 20081231/03/72  c.a.d 2008 12 31 03 72         
WRITE(*,*) "--"
WRITE(*,*) "DATE : ",IDATE," HH : ",IHEURE," ECH : ",IECH
WRITE(*,*) "--"

!        ECRITURE  DANS UN FICHIER  a TRAITER PAR GREP

OPEN(UNIT=77,FILE='DATETROUVEE',FORM="FORMATTED",STATUS="NEW")
WRITE(UNIT=77,FMT='(I8,"/",I2.2,"/",I2.2)')IDATE,IHEURE,IECH
CLOSE(77)

!       INDICATION  / CONTROLE

IF (LLBAVE) THEN

  CALL GRPRS0(KSEC0)
  CALL GRPRS1(KSEC0,KSEC1)

  IF( (KSEC1(5) == 0).OR.(KSEC1(5) == 64) ) THEN
    WRITE (*,*) 'DATEGRIB: No section 2 in GRIB message.'
  ELSE
    CALL GRPRS2(KSEC0,KSEC2,PSEC2)
  ENDIF
!
  IF( (KSEC1(5) == 0).OR.(KSEC1(5) == 128) ) THEN
    WRITE (*,*) 'DATEGRIB: No section 3 in GRIB message.'
  ELSE
    CALL GRPRS3(KSEC0,KSEC3,PSEC3)
  ENDIF
!
  WRITE(*,*) " TAILLE DU CHAMP KSEC4(1) ",KSEC4(1)
  CALL GRPRS4(KSEC0,KSEC4,PSEC4)

ENDIF 
!
DEALLOCATE (KGRIB)
DEALLOCATE (PSEC4)

CALL PBCLOSE(IFILE, KRET)
  
END PROGRAM DATEGRIB
