      SUBROUTINE PROECRN(KULSOR,PSEC4,KLONG,KLEV,KDGL,KCHALU,           &
     &   LLBAVE,KSEC1,KSEC2,KSEC3,KSEC4,PSEC2,PSEC3,KFCC)
!
!       BUT:
!       -----
!       ECRITURE ET LECTURE DES CHAMPS
!                EN ENTREE :
!
!                               KULSOR    UNITE D'ECRITURE
!                               PCHAMP    CHAMPS ARPEGE  LU
!
!                       LLBAVE  OPTION BAVARDE OU NON
!                       KSEC1,KSEC2,KSEC3,KSEC4,PSEC2,PSEC3,KFCC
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
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT     16/7/98
!
!        MODIFICATIONS.
!             JMA  fev 01
!---------------------------------------------------------------------------
!
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
      IMPLICIT NONE
      LOGICAL :: LLBAVE
      INTEGER(KIND=JPIM) :: KULSOR
      INTEGER(KIND=JPIM) :: KLONG
      INTEGER(KIND=JPIM) :: KDGL
      INTEGER(KIND=JPIM) :: KLEV
!---------------------------------------------------------
      INTEGER(KIND=JPIM),DIMENSION(2) ::  KSEC0
      INTEGER(KIND=JPIM),DIMENSION(37) :: KSEC1
!           parameter for GRIB code section 1
      INTEGER(KIND=JPIM),DIMENSION(22+KDGL) :: KSEC2
      REAL(KIND=JPRB),DIMENSION(10+2*(KLEV+1)) :: PSEC2
!               real parameter for GRIB section 2
      INTEGER(KIND=JPIM),DIMENSION(2) ::  KSEC3
!               parameter for grib section 3 bip map section

      REAL(KIND=JPRB),DIMENSION(2) :: PSEC3
!               real parameter for GRIB section 3 missing data value
!
      INTEGER(KIND=JPIM),DIMENSION(42) ::  KSEC4
      INTEGER(KIND=JPIM) :: KFCC
!
      INTEGER(KIND=JPIM),DIMENSION(KLONG) :: IARRAY
!              tableau d entier contenant le champ compacte
      REAL(KIND=JPRB),DIMENSION(KLONG) ::   PSEC4
!
      INTEGER(KIND=JPIM) :: KULOUT=6
      INTEGER(KIND=JPIM) :: KCHALU
      INTEGER(KIND=JPIM) :: IWORD
      INTEGER(KIND=JPIM) :: ILENP, ILENG,IARG
      INTEGER(KIND=JPIM) :: IBAV, IRET ,IREPON, IDERCZ
      REAL(KIND=JPRB) :: ZMAX,ZMIN
      CHARACTER (LEN=1) :: HOPER ='D'
!                pour dire ce que l'on fait du compactage
!
!      0.0/  INITIALISATION
!
        KSEC1(23)=0
        IARRAY=0
        IARG=0
!               Pour eviter les controles de gribex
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
        KSEC4(1)=KLONG
        KSEC4(2)=KFCC
        IBAV=0
        IARG=0
        HOPER='C'
        ILENP=KLONG
        ILENG=KLONG
!
       IF(KSEC1(6).NE.-999) THEN
! -------------------------------- a remettre ---si besoin
!      IF(LLBAVE)  IBAV=1
! ---------------------------------trop bavard ou pas
!
!       4.2/ APPEL DU GRIBAGE
!
!
        IRET=0
!                            test
        CALL GRSDBG(IBAV)
!                        appel debranchement test controle du CEP
        CALL GRSVCK(IARG)
!                        appel gribex proprement dit
        CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,                &
     &        KSEC4,PSEC4,ILENP,IARRAY,ILENG,IWORD,HOPER,IRET)
!
           IF(IRET.NE.0) THEN
           WRITE(KULOUT,*) ' ERREUR DANS LE COMPACTAGE GRIB',           &
     &      ' pour ', KSEC1(6),KSEC1(7),KSEC1(8)
           RETURN
           ENDIF
!--------------------------------- a remettre si besoin
           IF(LLBAVE) THEN
           WRITE(KULOUT,*) 'IWORD =',IWORD ,' pour ',                   &
     &                  KSEC0(1),KSEC1(6),KSEC1(7),KSEC1(8),            &
     &                 ' Compactage ',KSEC4(2)
           ENDIF
!--------------------------------------
!
!       4.3 ECRITURE DU CHAMPS COMPACTE
!
          IDERCZ=KSEC0(1)
!
          CALL PBWRITE(KULSOR,IARRAY(1),IDERCZ,IREPON)
!
          IF(IREPON.NE.IDERCZ) THEN
          WRITE(KULOUT,*) ' PROBLEME sur PBIO ',IREPON,'non = ',IDERCZ
          ENDIF
!
          KCHALU=KCHALU+1
!
        ENDIF
        RETURN
        ENDSUBROUTINE PROECRN
