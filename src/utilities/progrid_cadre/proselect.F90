SUBROUTINE PROSELECT(KLON,KLAT,PGPIN,KNLEN,PGPOUT)

! Selection des points en bordure du domaine, a hauteur d'1/3 du nombre total
! de points.
! Apres calcul, cela donne une largeur (ou longueur) de bord inferieure a 10% 
! de la largeur (ou longueur) totale du domaine.

! KLON : nombre de longitudes
! KLAT : nombre de latitudes
! KNLEN : nombre de points selectionnes
! PGPIN : tableau des donnees d'entree
! PGPOUT : tableau des donees de sorties.

! R. El Khatib 03-08-04
!-------------------------------------------

IMPLICIT NONE

INTEGER, INTENT(IN)  :: KLON, KLAT
REAL(KIND=8)   , INTENT(IN)  :: PGPIN(KLON,KLAT)
INTEGER, INTENT(OUT) :: KNLEN
REAL(KIND=8)   , INTENT(OUT) :: PGPOUT(KLON*KLAT)

INTEGER :: IBITMAP(KLON,KLAT)
INTEGER :: ILON, ILAT, JLON, JLAT, I
REAL(KIND=8)    :: Z, ZR

LOGICAL :: LLBM=.TRUE.
!-------------------------------------------

ZR=(1._8-SQRT(2._8/3._8))/2._8
Z=REAL(KLON,KIND=8)*ZR
ILON=NINT(Z)
Z=REAL(KLAT,KIND=8)*ZR
ILAT=NINT(Z)

I=0
IF (LLBM) IBITMAP(:,:)=0

! Bord inferieur
DO JLAT=1,ILAT
  DO JLON=1,KLON
    I=I+1    
    PGPOUT(I)=PGPIN(JLON,JLAT)
    IF (LLBM) IBITMAP(JLON,JLAT)=1
  ENDDO
ENDDO

! Bords lateraux
DO JLAT=ILAT+1, KLAT-ILAT
  DO JLON=1,ILON
    I=I+1    
    PGPOUT(I)=PGPIN(JLON,JLAT)
    IF (LLBM) IBITMAP(JLON,JLAT)=1
  ENDDO
  DO JLON=KLON-ILON+1,KLON
    I=I+1    
    PGPOUT(I)=PGPIN(JLON,JLAT)
    IF (LLBM) IBITMAP(JLON,JLAT)=1
  ENDDO
ENDDO

! Bord superieur
DO JLAT= KLAT-ILAT+1,KLAT
  DO JLON=1,KLON
    I=I+1    
    PGPOUT(I)=PGPIN(JLON,JLAT)
    IF (LLBM) IBITMAP(JLON,JLAT)=1
  ENDDO
ENDDO

KNLEN=I

! Initialisation pour securite :
DO JLON=KNLEN+1,KLAT*KLON
  PGPOUT(JLON)=0.
ENDDO

IF (LLBM) THEN
  Z=REAL(KNLEN)/REAL(KLON*KLAT)
  PRINT*, 'PROSELECT : KNLEN = ',KNLEN,' ILON = ',ILON,' ILAT = ',ILAT,' Z = ',Z, ' BITMAP = '
  DO JLAT=KLAT,1,-1
    PRINT*,IBITMAP(:,JLAT)
  ENDDO
  LLBM=.FALSE.
ENDIF

END SUBROUTINE PROSELECT
