!#####################################################################
!
!  Objet : Recuperation des donnees CMAFOC utiles
!          Lecture fichier "data_tovs"
!
!  Modules :
!     EXTR_LEC          12/97
!     EXTR_LECDATA_0    12/97
!     EXTR_LECARCH      12/97
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!=====================================================================
!
! Modifications
!  21/05/1999 : V03 : passage a 43 niveaux
!  18/06/1999 : V03 : changement adresse biais =f(IRESUP)
!  09/08/1999 : V03 : lecture predicteurs sur NCM1BCP9-12
!  29/09/1999 : V04 : separation DATA_TOVS et Tb
!
!#####################################################################


      SUBROUTINE EXTR_LEC(KNUMSAT,PREF_NEW,PTOVS_NEW,PTB_NEW,KCRD)

!=====================================================================
!  Objet : Lecture des donnees tovs obs et residus et infos
!
!     Entrees : KNUMSAT = numero satellite
!               PREF_NEW = date milieu periode, heure, nb tovs
!               PTOVS_NEW = reseaux tovs
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!  Appel : 
!      extr_impr.f : EXTR_IMPR_1
!---------------------------------------------------------------------
! 25/10/1999 : V03 : altitude orographie modele
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE EXTR_MODULE
      USE YOMEXTR

#include "param.h"
#include "yomoba.h"
#include "yomcmddr.h"
#include "yomcoctp.h"
#include "yomcmhdr.h"
#include "yomcmbdy.h"
#include "yomvnmb.h"
#include "yombitu.h"
#include "yomfic.h"
#include "yomcsts.h"

      INTEGER, INTENT(IN) :: KNUMSAT
      TYPE(REF_TOVS), INTENT(OUT) :: PREF_NEW
      TYPE(DATA_TOVS), INTENT (INOUT) :: PTOVS_NEW(NBMOCMA)
      REAL, INTENT (INOUT) :: PTB_NEW(NBMOCMA,2,NBCANO)
      INTEGER, INTENT(OUT) :: KCRD

      INTEGER IOBPNT(NBMOCMA)
      CHARACTER CLSAT*3

      KCRD=0
      INBMES=0
! definitions non initialisees dans mandalay - yomcmbdy
      NCMFBL=20
      NCMTORB=2

!  - 1 -  Lecture et impression des donnees generales

      ID=MOBDD1(NCD1OD,1)                   ! date milieu periode
      PREF_NEW%NDATE=ID
      PREF_NEW%NHEUR=MOBDD1(NCD1OT,1)/10000    ! heure  "       "
      WRITE(6,*) 'NBSATCMA ',NBSATCMA
      DO JSR=1,NBSATCMA
        WRITE(6,*) 'NUMSAT',MOBDD2(NTINDSAT(JSR,1),1)
        IF(KNUMSAT == MOBDD2(NTINDSAT(JSR,1),1)) THEN
            INBMES=MOBDD2(NTINDSAT(JSR,2),1)
        ENDIF
      ENDDO
      CALL EXTR_IMPR_1(KNUMSAT,ID,PREF_NEW%NHEUR,INBMES)
!TEST      IF(INBMES == 0) GOTO 901

!  - 2 -  recuperation des adresses des donnees utiles

      IRESUPD=MOBDD1(NCD1NPU,1)
      I0SATEM=MPROTP(NSATEM)
      INBTOVS=0
      DO JO=1,MNBOTP(NSATEM)
        IADO=MOBPNT(I0SATEM+JO)  ! adresse obs
        IOCH=INT(ROBSAR(IADO+NCMOCH))   ! caracteristique obs
        ITPM=KBITLU(IOCH,1,10)          ! decodage carac.
        CLSAT=CHAR( INT(ROBSAR(IADO+NCMSID6)) ) //
     &        CHAR( INT(ROBSAR(IADO+NCMSID7)) ) //
     &        CHAR( INT(ROBSAR(IADO+NCMSID8)) )

        READ(CLSAT,'(I3)') ISATCMA
	IF (((ITPM == NGTHR1).OR.(ITPM == NGTHR2))
     &   .AND.(KNUMSAT == ISATCMA)) THEN
            INBTOVS=INBTOVS+1
            IOBPNT(INBTOVS)=IADO
        ENDIF
      ENDDO
      WRITE(6,*)'ISATCMA,KNUMSAT,ITPM,INBTOVS,INBMES ',
     .           ISATCMA,KNUMSAT,ITPM,INBTOVS,INBMES
      IF(INBTOVS == 0) GOTO 901
!     IF(INBTOVS /= INBMES) GOTO 902
      PREF_NEW%NBTOVS=INBTOVS

!  - 3 - recuperation des donnees

      lecreseau : DO JO=1,INBTOVS
        IADO=IOBPNT(JO)
!       IF (JO.EQ.1) THEN
!         DO J=1,500
!           WRITE(6,*) J,ROBSAR(IADO+J)
!         ENDDO
!       ENDIF
! date et heure 
        ID=INT(ROBSAR(IADO+NCMDAT))
        PTOVS_NEW(JO)%NDATE=ID
        PTOVS_NEW(JO)%NHEUR=INT(ROBSAR(IADO+NCMETM))
        PTOVS_NEW(JO)%VZSURF=ROBSAR(IADO+NCMMOR)
! position geographique lat, lon
        PTOVS_NEW(JO)%VLAT=ROBSAR(IADO+NCMLAT)*180./PI
        PTOVS_NEW(JO)%VLON=ROBSAR(IADO+NCMLON)*180./PI
! indic terrain - nuages - angle - zsurf - ozone
        IHFLN=INT(ROBSAR(IADO+NCMHFLN))
        IADOP=IADO+IHFLN
        PTOVS_NEW(JO)%NPOS=INT(ROBSAR(IADOP+NCMLSQ))
        PTOVS_NEW(JO)%NCIEL=INT(ROBSAR(IADOP+NCMDPT))
        ISCAN = INT(ROBSAR(IADOP+NCMSLC))
	IOCH=INT(ROBSAR(IADO+NCMOCH))
	ITPM=KBITLU(IOCH,1,10)
	IF ( ITPM == NGTHR2) THEN
	  IBOX=MOD(ISCAN,1000)/10
	  IMINI=MOD(ISCAN,10)
	  PTOVS_NEW(JO)%NSCAN = 3*(MOD(IBOX-1,6))+MOD(IMINI-1,3)+1
	  IF ((IBOX < 1).OR.(IBOX > 30)) PTOVS_NEW(JO)%NSCAN = -999
	  IF ((IMINI < 1).OR.(IMINI > 6)) PTOVS_NEW(JO)%NSCAN = -999
	  IS=PTOVS_NEW(JO)%NSCAN
	  IF ((IS < 1).OR.(IS > 18)) PTOVS_NEW(JO)%NSCAN = -999
	ELSE IF ( ITPM == NGTHR1) THEN
          ISCAN=MOD(ISCAN,100)
          IF ((ISCAN > 56) .OR. (ISCAN < 1)) THEN
           PTOVS_NEW(JO)%NSCAN = -999
          ELSE
           ISCAN = MAX(2,ISCAN)
           ISCAN = MIN(55,ISCAN)
           PTOVS_NEW(JO)%NSCAN = 1 + (ISCAN -2)/3
	  ENDIF
        ENDIF
        PTOVS_NEW(JO)%VOZO=ROBSAR(IADOP+NCMOZO)
! lecture directe des predicteurs
	IPOS=NCM11DL+NBNIMOD*NBVALMOD
	DO J=1,JP_NBPRED
	  PTOVS_NEW(JO)%PREDE(J)=ROBSAR(IADOP+IPOS+8+J)   ! elim -1 cf modif man_init
	ENDDO

! boucle sur le nb de wagons
        INBW=INT(ROBSAR(IADO+NCMNLV))    ! nb wagon de l'obs
        IHLN=INT(ROBSAR(IADO+NCMHLN))    ! longueur loco
        IBLN=INT(ROBSAR(IADO+NCMBLN))    ! longueur wagon
        lecwagon : DO JW=1,INBW
          IADW=IADO+IHLN+(JW-1)*IBLN
          IVNM=INT(ROBSAR(IADW+NCMVNM))   ! type d'obs
          IF(IVNM == NVNUMB(50)) THEN    ! type d'obs
            IC=INT(ROBSAR(IADW+NCMPPP))    ! num canal
	    IP=IPOS_CANAL(KNUMSAT,IC)
	    IF(IP /= 0) THEN
              PTB_NEW(JO,1,IP)=ROBSAR(IADW+NCMVAR)    ! Tb
              PTB_NEW(JO,2,IP)=ROBSAR(IADW+NCMOMF)    ! residus Tb
              ZBIAIS=ROBSAR(IADW+NCMFBL+IRESUPD*4+NCMTORB)
              PTB_NEW(JO,2,IP)=PTB_NEW(JO,2,IP)+ZBIAIS
!             WRITE(6,*) KNUMSAT,IP,PTB_NEW(JO,2,IP)
!             IF (IC == 38 ) THEN
!               WRITE(6,*) PTOVS_NEW(JO)%VLON,
!    .          PTOVS_NEW(JO)%VLAT,PTOVS_NEW(JO)%NSCAN
!             ENDIF
	    ENDIF
          ENDIF
        ENDDO lecwagon
      ENDDO lecreseau

      RETURN

!------------------ FORMATS et ERREURS -------------------------------

!  - 4 -  Formats

 9001 FORMAT(7X,'Warning-',I3,' : pas de donnees TOVS ')
 9002 FORMAT(7X,'ERR : Incoherence sur nb messages ')

!  - 5 -  Erreurs

 901  WRITE(NULOUT,9001) KNUMSAT
      KCRD=1
      RETURN
 902  WRITE(NULOUT,9002) 
      KCRD=2
      RETURN

      END SUBROUTINE EXTR_LEC

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE EXTR_LECDATA_0(KNBRES,PREF_ARCH,KCRD)

!=====================================================================
!
!  Objet : Lecture du fichier "data_tovs" pour initialisations
!
!  Arguments =
!     Sorties : KNBRES = nb de reseaux archives
!               PREF_ARCH = date, heure, nb obs des reseaux
!               KCRD = KCRD = 0:ok   
!                             1:pb de lecture ou pas de reseau
!        fichier "data_tovs" ouvert sur NULTOVS
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE EXTR_MODULE
      USE YOMEXTR
!include "yomextr.h"

      INTEGER, INTENT(OUT) :: KNBRES
      TYPE(REF_TOVS), INTENT(OUT) :: PREF_ARCH(NBRESM)
      INTEGER, INTENT(OUT) :: KCRD
      KCRD=0
      KNBRES=0

!  - 1 -  Lecture des donnees generales

      READ(NULTOVS,ERR=902,END=902)                               !article 1
     &      KNUMSAT,KNBRES,NBCANO,NTNUMCANO(KNUMSAT,1:NBCANO)
      IF (KNBRES == 0) GOTO 902
      READ(NULTOVS,ERR=902,END=902) (PREF_ARCH(J),J=1,KNBRES)     !article 2

!  - 2 -  Traitement des donnees initiales

      NBMOBS= -9999
      DO J=1,KNBRES
          NBMOBS = MAX(NBMOBS,PREF_ARCH(J)%NBTOVS)
      ENDDO

      RETURN

!------------------ FORMATS et ERREURS -------------------------------

!  - 3 -  Erreurs

 902  KCRD=1
      RETURN

!  - 4 -  Fin du sous-programme avec PB

      RETURN
      END SUBROUTINE EXTR_LECDATA_0

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE EXTR_LECARCH(KNBO,PTOVS_ARCH,PTB_ARCH,KCRD)

!=====================================================================
!
!  Objet : Lecture du fichier "data_tovs" pour initialisations
!
!  Arguments =
!     Entree  : KNBO = nb d'obs
!     Sorties : PTOVS_ARCH = donnees tovs archives
!               PTB_ARCH = Tb
!               KCRD = KCRD = 0:ok   1:Pb
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE EXTR_MODULE

      USE YOMEXTR
#include "param.h"
#include "yomfic.h"

      INTEGER, INTENT(IN) :: KNBO
      TYPE(DATA_TOVS), INTENT(OUT) :: PTOVS_ARCH(NBMOBS)
      REAL, INTENT(OUT) :: PTB_ARCH(NBMOBS,2,NBCANO)
      INTEGER, INTENT(OUT) :: KCRD
      KCRD=1

!  - 1 -  Lecture des donnees
      READ(NULTOVS,ERR=901,END=901) 
     &   (PTOVS_ARCH(JO),PTB_ARCH(JO,:,:),JO=1,KNBO)

      KCRD=0
      RETURN

!------------------ FORMATS et ERREURS -------------------------------

!  - 2 -  Formats

 9001 FORMAT(' ERR : extr_lecarch : Pb lecture donnees ',/)

!  - 3 -  Erreurs

 901  WRITE(NULOUT,9001)
      RETURN

      END SUBROUTINE EXTR_LECARCH 

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

