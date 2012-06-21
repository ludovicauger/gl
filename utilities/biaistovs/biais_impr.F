
      SUBROUTINE BIAIS_IMPR_1

!=====================================================================
!  Objet : Impression de controle - parametres d'execution du prog.
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
! ATTENTION : codage en dur dans format de NBCANO
!
!  Modifications:
!    14/10/98 : passage canal 10 a 8
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE YOMBIAIS

!  - 1 -  Impressions

      WRITE(NULOUT,1000)
      WRITE(NULOUT,1010) NDATFIN,NBRESLU
      WRITE(NULOUT,1030)
      WRITE(NULOUT,1031) 'CL ',(J*NCCL(J),J=1,NBCANO)
      WRITE(NULOUT,1031) 'NU ',(J*NCNU(J),J=1,NBCANO)
      WRITE(NULOUT,1031) 'MER',(J*NCMER(J),J=1,NBCANO)
      WRITE(NULOUT,1031) 'TER',(J*NCTER(J),J=1,NBCANO)
      WRITE(NULOUT,1031) 'ICE',(J*NCICE(J),J=1,NBCANO)

!  - 2 -  Formats

 1000 FORMAT(/,' Parametres de controle ',/,
     &'-------------------------')
 1010 FORMAT(5X,'NDATFIN = ',I10,'  NBRESEAUX = ',I2)
 1030 FORMAT(5X,'Canaux utilises ')
 1031 FORMAT(1X,A3,' : ',24I3,/,7X,23I3)

!  - 3 -  Fin du sous-programme

      RETURN

      END SUBROUTINE BIAIS_IMPR_1

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


      SUBROUTINE BIAIS_IMPR_2

!=====================================================================
!  Objet : Impression bornes canal 8
!  
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE YOMBIAIS

!  - 1 -  bornes canal 8

      WRITE(NULOUT,1001)
      WRITE(NULOUT,1002) 'terre ',VT8(1,1),VT8(2,1)
      WRITE(NULOUT,1002) 'mer   ',VT8(1,2),VT8(2,2)
      WRITE(NULOUT,1002) 'glace ',VT8(1,3),VT8(2,3)

!  - 2 -  Formats
 1001 FORMAT('     Bornes residus canal 8 ')
 1002 FORMAT(10X,A6,' : ',F5.1,' et ',F5.1)

!  - 3 -  Fin du sous-programme

      RETURN

      END SUBROUTINE BIAIS_IMPR_2

