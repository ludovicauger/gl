      SUBROUTINE CA0DGU
!****------------------------------------------------------------------------
!****  DK CA0DGU : INITIALISATION DES PARAMETRES STATISTIQUES D'EDITION
!****     ------
!****   Auteur :     VC 04/94   FT 06/95
!****------------------------------------------------------------------------

!  BUT : INITIALISATION DES VALEURS MOYENNES, MINIMALES, MAXIMALES
!  ---   DU CHAMP DEMANDE.

!****------------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEV
      USE YOMCT0   , ONLY : NTASKS
      USE QAPDGU   , ONLY : JPNUMAX  ,NBPOINT  ,RMOY1    ,RMOY2    ,
     &            RMIN     ,RMAX     ,RPLACE   ,NBNIV


!**--------------------------------------------------------------------------
!**  1.  Allocation et initialisations diverses.
!**      --------------------------------------
!**

      ALLOCATE(NBPOINT(JPNUMAX,NTASKS))
      ALLOCATE(RMOY1  (NFLEV,JPNUMAX,NTASKS))
      ALLOCATE(RMOY2  (NFLEV,JPNUMAX,NTASKS))
      ALLOCATE(RMIN   (NFLEV,JPNUMAX,NTASKS))
      ALLOCATE(RMAX   (NFLEV,JPNUMAX,NTASKS))
      ALLOCATE(RPLACE (NFLEV,4,JPNUMAX,NTASKS))

      NBPOINT = 0
      RMOY1   = 0.
      RMOY2   = 0.
      RMIN    = +1.E+12
      RMAX    = -1.E+12

!**--------------------------------------------------------------------------
!**  2.  Mise a jour des parametres statistiques.
!**      ---------------------------------------
!**

      DO JIP = 6 , 19
        NBNIV(JIP)=NFLEV
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CA0DGU
