
      SUBROUTINE BIAIS_INIT(KCRD)

!====================================================================
!  Objet : initialisation generales
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!  modification
!     14/10/1998 : canal 10 -> canal 8   
!	   V10TER,V10ICE -> V8*
!          VMIN10 ... -> VMIN8 ...
!          adaptation des valeurs -6/8 pour tous satellites
!              (-4/4, 11=-5/8, 14=-6/8)
!          selection canaux terre +4,5,6,11,23
!     28/01/1999 : introduction de la glace de mer
!====================================================================

!  - 0 -  Declaration et initialisation des variables
      USE BIAIS_MODULE
      USE YOMBIAIS

      INTEGER, INTENT(OUT) :: KCRD
      KCRD=0

!  - 1 -  initialisation common CONST

      NULOUT = 6
      NULNAM = 5
      NULTOVS = 10
      NULSCAN = 11
      NULARCH = 12
      NULMAS = 20
      NABSI = 999999
      RABSI = FLOAT(999999)
      PI = 3.141592654

!  - 2 -  initialisation common REFDATA

      NBCANO = 27
      NBRESM = 150
      NBSCAN = 18
      NVERSION = 6

!  - 3 -  Initialisation de la namelist NAARG 

      NDATFIN=-999             ! valeur manquante
      NBRESLU=80               ! 15 jours
      VMIN8 = RABSI
      VMAX8 = RABSI
      V8TER=-2
      V8ICE=-4
      NBEIG=NBPRED             ! rangs vecteur propre utilise
      LCSCAN = .TRUE.          ! calcul scan
      LUSCAN = .TRUE.          ! utilisation scan
      LCCOEF = .TRUE.          ! calcul coeff
      NSURF=2                  ! calcul terre+mer
      NBBAND=18                ! 18 bds pour scan
      VBDIV = 180.0/NBBAND + 0.0001
      NBOFF = NBBAND/2 + 1
      NLISBD=2                 ! lissage bds scan
      NCCL(:)=0
      NCNU(:)=0
      NCMER(:)=0
      NCTER(:)=0
      NCICE(:)=0
!  bornes canal 8 par satellite
      VTMIN8(:)=-6
      VTMAX8(:)=8
!  canaux                1  2  3  4  5  6  7  8  9 10 11 12 13 14 15
!                       16 17 18 19 20 21 22 23 24 25 26 27
      NCCL(1:NBCANO) =(/ 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1,
     &                   0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0  /)
      NCNU(1:NBCANO) =(/ 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
     &                   0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0  /)
      NCMER(1:NBCANO)=(/ 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1,
     &                   0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0  /)
      NCTER(1:NBCANO)=(/ 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0,
     &                   0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0  /)
      NCICE(1:NBCANO)=(/ 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0,
     &                   0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0  /)
      LFSCAN = .TRUE.
      LFCOEF = .TRUE.

!  - 4 -  initialisation common REFSAT

      NTSAT(:)=NABSI
! satellite 200 (NOAA 8) a 205 (NOAA 14)
      NTSAT(0:5)=(/ 8,9,10,11,12,14 /)
! bornes canal 8
      VT8(:,:)=RABSI

!  - 5 -  Lecture du fichier masque rs
      IMASK(:,:) = 0
      OPEN(NULMASK,FILE='fic_maskrs',STATUS='OLD',ERR=901)
      READ(NULMASK,'(80I1)',ERR=902) IMASK

!  - 6 -  Fin du sous-programme
      RETURN

!  - 7 -  Formats
 8001 FORMAT(' ERR : extr_init : Pas de fichier fic_maskrs',/)
 9001 FORMAT(' ERR : extr_init : Erreur de lecture sur fic_maskrs',/)


 901  WRITE(NULOUT,9001)
      KCRD=1
 902  WRITE(NULOUT,9001)
      KCRD=1
      CLOSE(NULMASK)

      END SUBROUTINE BIAIS_INIT
