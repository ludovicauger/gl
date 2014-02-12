      SUBROUTINE EXTR_IMPR_1C_1(KNUMSAT,KDATE,KHEURE,KNBMES)

!=====================================================================
!  Objet : Impression des references du fichier CMAFOC
!
!     Entrees : KNUMSAT = numero satellite
!               KDATE = date milieu periode
!               KHEURE = heure  "      "
!               KNBMES = nb messages
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!  Derniere mise a jour : 12/97
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

USE YOMLUN, ONLY : NULOUT

      IMPLICIT NONE

      INTEGER :: KUMSAT,KDATE,KHEURE,KNBMES,KNUMSAT
!  - 1 -  Impressions

      WRITE(NULOUT,1000) KNUMSAT
      WRITE(NULOUT,1010) KDATE
      WRITE(NULOUT,1020) KHEURE
      WRITE(NULOUT,1030) KNBMES

!  - 2 -  Formats

 1000 FORMAT(/,' Extraction des TOVS du CMAFOC - satellite : ',I3,/,&
               '-------------------------------------------------')
 1010 FORMAT(3X,'Date (aaaammjj) : ',I8)
 1020 FORMAT(3X,'Heure (hhmmss) : ',I6)
 1030 FORMAT(3X,'Nb de messages TOVS : ',I6)

!  - 3 -  Fin de sous-programme

      RETURN
      END SUBROUTINE EXTR_IMPR_1C_1

