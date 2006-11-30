!#####################################################################
!
!  Objet : utilitaires et modules arpeges
!
!  Modules :
!      EXTR_POSRES         12/97
!      IPOS_CANAL          09/99
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!
!#####################################################################


      SUBROUTINE EXTR_POSRES_1C(KNBRES,PREF_ARCH,PREF_NEW,KPOSRES,KEXIST)

!=====================================================================
!  Objet : Recherche position du reseau a archiver dans le fichier
!              Archive initial
!
!  Arguments =
!     Entree  : KNBRES = nb de messages tovs en archive
!               PREF_ARCH = references des reseaux archives
!               PREF_NEW = reference du reseau a archiver
!     Sortie  : KPOSRES = position 
!               KEXIST = 0:remplacement    1:ajout
!=====================================================================

      USE EXTR_MODULE_1C

      INTEGER, INTENT(IN) :: KNBRES
      TYPE(REF_TOVS), INTENT(IN) :: PREF_NEW, PREF_ARCH(NBRESM)
      INTEGER, INTENT(OUT) :: KEXIST

      IDH=PREF_NEW%NDATE*100+PREF_NEW%NHEUR
      IDHDEB=PREF_ARCH(1)%NDATE*100+PREF_ARCH(1)%NHEUR
      IDHFIN=PREF_ARCH(KNBRES)%NDATE*100+PREF_ARCH(KNBRES)%NHEUR

! test ecriture en fin de fichier
      IF(IDH > IDHFIN) THEN
          KPOSRES=KNBRES+1
          KEXIST=1
          RETURN
      ENDIF
      IF(IDH == IDHFIN) THEN
          KPOSRES=KNBRES
          KEXIST=0
          RETURN
      ENDIF
! test ecriture en debut
      IF(IDH < IDHDEB) THEN
          KPOSRES=1
          KEXIST=1
          RETURN
      ENDIF

! recherche dans le fichier

      DO JR=1,KNBRES-1
        IDD1=PREF_ARCH(JR)%NDATE*100+PREF_ARCH(JR)%NHEUR
        IDD2=PREF_ARCH(JR+1)%NDATE*100+PREF_ARCH(JR+1)%NHEUR
        IF((IDH < IDD1).OR.(IDH >= IDD2)) CYCLE
        IF(IDH == IDD1) THEN
            KPOSRES=JR
            KEXIST=0
            RETURN
        ELSE
            KPOSRES=JR+1
            KEXIST=1
        ENDIF
      ENDDO

      RETURN

      END SUBROUTINE EXTR_POSRES_1C

!=====================================================================

      FUNCTION IPOS_CANAL_1C(KNUMSAT,KNUMCANAL)

!=====================================================================
!  Objet : Recherche position du canal dans le tableau d'archive
!
!  Arguments =
!     Entree  : KNUMSAT= numero de satellite
!               KNUMCANAL = numero du canal
!     Sortie  : IPOS_CANAL = prosition dans le tableau
!=====================================================================

#ifndef NECSX
      IPOS_CANAL=0
#else
      IPOS_CANAL_1C=0
#endif

      DO JC=1,NBCANO
       IF( KNUMCANAL == NTNUMCANO(KNUMSAT,JC) ) THEN
#ifndef NECSX
          IPOS_CANAL=JC
#else
          IPOS_CANAL_1C=JC
#endif
	  RETURN
       ENDIF
      ENDDO

      RETURN 
      END FUNCTION IPOS_CANAL_1C

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
