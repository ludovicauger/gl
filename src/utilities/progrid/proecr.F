	SUBROUTINE PROECR(KULSOR,PCHAMP,PTAMP,KLON,KLAT,LINDIP,
     &                                  KINDIP,KCHALU,LLBAVE,
     &              KSEC1,KSEC2,KFCC,HOPER,LDMASK,PMASK,CDNOMA,LDFA)
      USE PARKIND1, ONLY : JPRB, JPIM
!
!       BUT:
!       -----
!       ECRITURE ET LECTURE DES CHAMPS
!                EN ENTREE :
!
!                               KULSOR    UNITE D'ECRITURE
!                               PCHAMP    CHAMPS ARPEGE  LU
!                       PTAMP   CHAMPS TAMPONS (HELAS)
!                       KLAT    NOMBRE DE LATITUDE
!                       KLON    NOMBRE DE LONGITUDE
!                       LINDIP  INDIQUE LA PRELECTURE D UN CHAMP TAMPON
!                       KINDIP  NOMBRE DE CHAMPS TAMPONS
!                       LLBAVE  OPTION BAVARDE OU NON
!                       KSEC1,KSEC2,KFCC
!                       HOPER
!
!               EN SORTIE :
!                       KCHALU  NOMBRE DE CHAMPS LUS ET ECRITS
!
!
!       METHODE.
!       ---------
!
!        REFERENCE.
!       -----------
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT     21/09/95
!
!        MODIFICATIONS.
!        --------------
!                      JMA 1/98 f90 etc...
!     JMA 3/98  pour des %  ksec1(23)=-2
!      JMA 2/99  introduction d'HOPER en argument
!      JMA 3/O1 en version test puis 23/01/02 Aladin horaire-trihoraire
!             ajout d'un masque pour un numero de modele 178
!                et pour certains champs valeur masque -500
!      JMA 23/08/02 ajout des options de compactages Max (X) et Maxlight (L)
!      JMA 05/08/03 modif pour les iso en m
!      JMA 08/03/05 re modif  blindage table omn et francaise
!---------------------------------------------------------------------------
!
      IMPLICIT NONE
      LOGICAL :: LLBAVE
      INTEGER(KIND=JPIM) :: KULSOR
      INTEGER(KIND=JPIM) :: KLAT
      INTEGER(KIND=JPIM) :: KLON
!
      REAL(KIND=JPRB),DIMENSION(KLON,KLAT) :: PCHAMP
!
      INTEGER(KIND=JPIM) :: KINDIP
      INTEGER(KIND=JPIM) :: KCHALU
      REAL(KIND=JPRB),DIMENSION(KLON,KLAT,KINDIP) :: PTAMP
      LOGICAL,DIMENSION(KINDIP) ::  LINDIP
      CHARACTER (LEN=*) :: CDNOMA
!
      INTEGER(KIND=JPIM),DIMENSION(2) ::  KSEC0
!                parameter n octet et GRIB edition
      INTEGER(KIND=JPIM),DIMENSION(37) :: KSEC1
!           parameter for GRIB code section 1
      INTEGER(KIND=JPIM),DIMENSION(22) :: KSEC2
!      parameter GRIB code section 2, section de description de la grille
!               ici ce sera une lat/lon
      REAL(KIND=JPRB),DIMENSION(10) :: PSEC2 =(/0,0,0,0,0,0,0,0,0,0/)
!               real parameter for GRIB section 2

      INTEGER(KIND=JPIM),DIMENSION(2) ::  KSEC3=(/0,-2147483647/)
!               parameter for grib section 3 bip map section
!               en fait cela ne sert a rien  en principe ecrasement dans gribex
      REAL(KIND=JPRB),DIMENSION(2) :: PSEC3=(/0.0_JPRB,                 &
     &                                        -2147483647.0_JPRB/)
!               real parameter for GRIB section 3 missing data value
      INTEGER(KIND=JPIM) :: IFUN
      INTEGER(KIND=JPIM),DIMENSION(42) ::  KSEC4=(/(0*IFUN,IFUN=1,42)/)
!               parameter for GRIB data section 4
        INTEGER (KIND=JPIM) :: KFCC 
        CHARACTER (LEN=1) :: HOPER ,HOPERV
!       Masque
        LOGICAL :: LDMASK, LDFA
        REAL (KIND=JPRB) :: PMASK (KLON,KLAT)
        REAL (KIND=JPRB) :: ZMISS
!                pour dire ce que l'on fait du compactage    C ou K
!                                                           ou X ou L
      INTEGER(KIND=JPIM),DIMENSION(KLON*KLAT) :: IARRAY
!              tableau d entier contenant le champ compacte
        REAL (KIND=JPRB),DIMENSION(KLON,KLAT) ::   PSEC4
        REAL (KIND=JPRB),DIMENSION(KLON,KLAT) ::   PSEC4A
        REAL (KIND=JPRB),DIMENSION(KLON,KLAT) ::   PSEC4B
        REAL :: ZDIFF
        LOGICAL, DIMENSION(KLON,KLAT) :: LLMASK
        INTEGER :: KULOUT=6 
        INTEGER :: ITEST
        INTEGER :: IWORD
        INTEGER :: ILAT, ILON
        INTEGER :: ILENP, ILENG,IARG
        INTEGER :: IBAV, IRET ,IREPON, IDERCZ
        INTEGER (KIND=JPIM) :: J
        CHARACTER(LEN=2000) :: CLPR
        REAL    :: ZIG,ZMAX,ZMIN
        LOGICAL :: LLSUM


        LLSUM = .FALSE.
!
!      0.0/  INITIALISATION
!
        ZIG=1.
        KSEC1(23)=0
        KSEC1(5)=128
!                     precaution en cas de masquage pass'e
        IARRAY=0
        IARG=0
!               Pour eviter les controles de gribex
!
!      1.0 INVERSION ET CHANGEMENT D UNITE SI NECESSAIRE
!
         IF(KSEC1(1).LE.3) THEN
!       norme omn et francaise pure,:)

!          pour les nebuls et les humidites, Albedo,vegetation
!
	IF(KSEC1(6).EQ.52.OR.
     &     KSEC1(6).EQ.84.OR.KSEC1(6).EQ.87.OR.
     &       (KSEC1(6).GE.71.AND.KSEC1(6).LE.75)) THEN
              ZIG=100.
              KSEC1(23)=-2
         ENDIF
!
!           pour le relief
!
        IF (KSEC1(6).EQ. 8.OR.KSEC1(6).EQ. 83)
     &               ZIG=1./9.80665

      ENDIF
!
!
! on rajoute un masque pour le modele 178
!    et pour au niveau cls temperature et humidite relative
!          et  au niveau surf  CAPE
!
        IF (KSEC1(3).EQ.178.AND.(
     &  (KSEC1(7).EQ.105.AND.
     &  (KSEC1(6).EQ.11.OR.KSEC1(6).EQ.52)).OR.
     &   (KSEC1(7).EQ.1.AND.KSEC1(6).EQ.160))) THEN
         KSEC1(5)=192
!    pour dire  autres sections
         KSEC3(1)=0
!          valeur du masque
         KSEC3(2)=-500
         PSEC3(2)=-500.000_JPRB
         ENDIF

         PSEC4(:,:)= ZIG* ( PCHAMP(:,KLAT:1:-1) )


!
!      2.0 POUR CERTAINS CHAMPS FLUX / TENSION
!          IL FAUT EFFECTUER UN REGROUPAGE
!
        IF(KSEC1(6).GT.9999000) THEN
            LLSUM = .TRUE.
!
            ITEST=KINDIP+1
            KSEC1(6)=KSEC1(6)-9999000
            IF(KSEC1(6).EQ.57)   ITEST=1
            IF(KSEC1(6).EQ.121)  ITEST=2
            IF(KSEC1(6).EQ.130)  ITEST=3
            IF(KSEC1(6).EQ.131)  ITEST=4
            IF(ITEST.GT.KINDIP) RETURN
!
              IF (.NOT.LINDIP(ITEST)) THEN
!               1 passage  STOCKAGE SANS ECRITURE RETOUR !
              PTAMP(:,:,ITEST)=PSEC4(:,:)
              LINDIP(ITEST)=.TRUE.
              RETURN
              ELSE
!               2 eme passage final
              PSEC4(:,:)= PSEC4(:,:)+ PTAMP(:,:,ITEST)
              GO TO 300
              ENDIF
         ENDIF

         IF (LDMASK) THEN

           LLMASK = PMASK (:,KLAT:1:-1) > 0

           KSEC1(5)=192
           KSEC3(1)=0

           ZMIN = MINVAL (PSEC4, MASK=LLMASK) 
           ZMAX = MAXVAL (PSEC4, MASK=LLMASK) 

           ZMISS = 10 * MAX(1., ZMAX - ZMIN) + ZMIN

           KSEC3(2)=INT (ZMISS)
           PSEC3(2)=ZMISS

           WHERE (.NOT. LLMASK)
             PSEC4 = ZMISS
           ENDWHERE

         ENDIF

!
!      3.0 COMPACTAGE
!
300     CONTINUE
!
!         3.1 MIN/MAX POUR GAILLARD
!
         IF(LLBAVE) THEN
!------------------------------- APPEL FONCTION 1
         ZMAX=MAXVAL(PSEC4)
         ZMIN=MINVAL(PSEC4)
!
        WRITE(KULOUT,*) 'ZMAX: ',ZMAX,' ZMIN: ',ZMIN
!
         ENDIF
!      4.0 ECRITURE
!
!       4.1 DERNIERE initialisation
!
        KSEC4(1)=KLON*KLAT
        KSEC4(2)=KFCC
        IBAV=0
!
!  Compactage
!
        HOPERV=HOPER
        IF(HOPER.EQ.'K') THEN
        KSEC4(4)=64
        KSEC4(6)=16
        KSEC4(9)=0
        KSEC4(10)=16
        KSEC4(11:15)=0
        ELSEIF(HOPER.EQ.'X') THEN
        HOPERV='K'
        KSEC4(4)=64
        KSEC4(6)=16
        KSEC4(7:9)=0
        KSEC4(10)=16
        KSEC4(11)=0
        KSEC4(12)=8
        KSEC4(13)=4
        KSEC4(14)=-1
        KSEC4(15)=0
        ELSEIF(HOPER.EQ.'L') THEN
        HOPERV='K'
        KSEC4(4)=64
        KSEC4(6)=16
        KSEC4(7:9)=0
        KSEC4(10)=16
        KSEC4(11)=0
        KSEC4(12)=8
        KSEC4(13)=4
        KSEC4(14)=2
        KSEC4(15)=0
        ENDIF
!
        ILENP=KLON*KLAT
        ILENG=KLON*KLAT
!
       IF(KSEC1(6).NE.-999) THEN
! -------------------------------- a remettre ---si besoin
!      IF(LLBAVE)  IBAV=1
! ---------------------------------trop bavard ou pas
!
!       4.2/ APPEL DU GRIBAGE
!
!
        WRITE (CLPR, '(A16,I16)') CDNOMA, KSEC4 (2)
        DO J = 1, LEN (CLPR)
          IF (CLPR (J:J) == ' ') CLPR (J:J) = '*'
        ENDDO
!       WRITE (3, '(A32)') CLPR

        IRET=0
!                            test
        CALL GRSDBG(IBAV)
!                        appel debranchement test controle du CEP
        CALL GRSVCK(IARG)
!                        appel gribex proprement dit
        CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,
     &      KSEC4,PSEC4,ILENP,IARRAY,ILENG,IWORD,HOPERV,IRET)
!
           IF(IRET.NE.0) THEN
           WRITE(KULOUT,*) ' ERREUR DANS LE COMPACTAGE GRIB',
     &      ' pour ', KSEC1(6),KSEC1(7),KSEC1(8)
           RETURN
           ENDIF
!--------------------------------- a remettre si besoin
           IF(LLBAVE) THEN
           WRITE(KULOUT,*) 'IWORD =',IWORD ,' pour ',
     &                  KSEC0(1),KSEC1(6),KSEC1(7),KSEC1(8),
     &                 ' Compactage ',KSEC4(2)
           ENDIF
!--------------------------------------
!
!       4.3 ECRITURE DU CHAMPS COMPACTE
!
          IDERCZ=KSEC0(1)
!
          IF (LDFA) THEN
            CALL PROECRW
          ELSE
            CALL PBWRITE(KULSOR,IARRAY(1),IDERCZ,IREPON)
          ENDIF
!
          IF(IREPON.NE.IDERCZ) THEN
          WRITE(KULOUT,*) ' PROBLEME sur PBIO ',IREPON,'non = ',IDERCZ
          ENDIF
!
          KCHALU=KCHALU+1
!
        ENDIF
        RETURN
        CONTAINS 
        SUBROUTINE PROECRW 
        USE PARKIND1, ONLY : JPIA, JPIB
        INTEGER (KIND=JPIA) :: IFP
        INTEGER (KIND=JPIM) :: IERR4, ILEN, IREP
        INTEGER (KIND=JPIB) :: IERR8
        INTEGER (KIND=JPIB) :: IVALCO (3+(IDERCZ+7)/8)
        CHARACTER (LEN=16)  :: CLNOMA

        CLNOMA = CDNOMA

        IF (LLSUM) THEN
          SELECT CASE (CDNOMA)
          CASE ('SURFFLU.LAT.MEVA', 'SURFFLU.LAT.MSUB') 
            CLNOMA = 'SURFFLU.LAT.MTOT'
          CASE ('SURFFLU.MEVAP.EA', 'SURFFLU.MSUBL.NE') 
            CLNOMA = 'SURFFLU.MTOTA.NE'
          CASE ('SURFTENS.DMOG.ZO', 'SURFTENS.TURB.ZO') 
            CLNOMA = 'SURFTENS.TOTA.ZO'
          CASE ('SURFTENS.DMOG.ME', 'SURFTENS.TURB.ME') 
            CLNOMA = 'SURFTENS.TOTA.ME'
          CASE DEFAULT 
            STOP 1
          END SELECT 
        ENDIF

        ILEN = 3+(IDERCZ+7)/8

        IVALCO (1) = 3
        IVALCO (2) = 0
        IVALCO (3) = KFCC
        IVALCO (4:ILEN) = TRANSFER (IARRAY (1:IDERCZ), IVALCO (4:ILEN))

        CALL LFIECR (IREP, KULSOR, CLNOMA, IVALCO, ILEN)

        END SUBROUTINE PROECRW
        ENDSUBROUTINE PROECR

