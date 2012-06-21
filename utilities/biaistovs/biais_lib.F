!#####################################################################
!
!  Objet : utilitaires 
!
!  Modules :
!      DATE_MOINS       02/99
!      DATE_PLUS        02/99
!      GET_SCANBIAIS    02/99
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!
!#####################################################################


      FUNCTION DATE_MOINS(KDATE,KNBR)

!=====================================================================
!  Objet : Calcul d'une nouvelle date = date - nb de reseaux
!  Arguments =
!     Entree  : KDATE = date yyyymmddhh
!               KNBR = nb de reseaux
!=====================================================================

      INTEGER IJOURMOIS(12)
      CHARACTER*10 CDATE

      DATA IJOURMOIS/31,28,31,30,31,30,31,31,30,31,30,31/

      WRITE(CDATE,'(I10)') KDATE
      READ(CDATE,'(I4,6X)') IYY
      READ(CDATE,'(4X,I2,4X)') IMM
      READ(CDATE,'(6X,I2,2X)') IDD
      READ(CDATE,'(8X,I2)') IHH

      IF(MOD(IYY,4) == 0) IJOURMOIS(2)=29

! gestion du reseau
      IHH=IHH-MOD(KNBR,4)*6
      IF(IHH < 0) THEN
	IHH=IHH+24
	IDD=IDD-1
      ENDIF
! gestion de la date      
      IDD=IDD-KNBR/4
      DO WHILE (IDD <= 0) 
	IMM=IMM-1
	IF(IMM == 0) THEN
	  IMM=12
	  IYY=IYY-1
        ENDIF
        IDD=IDD+IJOURMOIS(IMM)
      ENDDO

      DATE_MOINS=IYY*1000000+IMM*10000+IDD*100+IHH
      RETURN

      END FUNCTION DATE_MOINS

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

      FUNCTION DATE_PLUS(KDATE,KNBR)

!=====================================================================
!  Objet : Calcul d'une nouvelle date = date + nb de reseaux
!  Arguments =
!     Entree  : KDATE = date yyyymmddhh
!               KNBJ = nb de reseaux
!=====================================================================

      INTEGER IJOURMOIS(12)
      CHARACTER*10 CDATE

      DATA IJOURMOIS/31,28,31,30,31,30,31,31,30,31,30,31/

      WRITE(CDATE,'(I10)') KDATE
      READ(CDATE,'(I4,6X)') IYY
      READ(CDATE,'(4X,I2,4X)') IMM
      READ(CDATE,'(6X,I2,2X)') IDD
      READ(CDATE,'(8X,I2)') IHH

      IF(MOD(IYY,4) == 0) IJOURMOIS(2)=29

! gestion du reseau
      IHH=IHH+MOD(KNBR,4)*6
      IF(IHH >= 24) THEN
	IHH=IHH-24
	IDD=IDD+1
      ENDIF
! gestion de la date      
      IDD=IDD+KNBR/4
      DO WHILE (IDD > IJOURMOIS(IMM))
        IDD=IDD-IJOURMOIS(IMM)
        IMM=IMM+1
        IF (IMM  > 12) THEN
          IMM=1
          IYY=IYY+1
        ENDIF
      ENDDO

      DATE_PLUS=IYY*1000000+IMM*10000+IDD*100+IHH
      RETURN

      END FUNCTION DATE_PLUS

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

      SUBROUTINE GET_SCANBIAIS(KS,PLAT,PTSCAN,PTBIAIS)

!=====================================================================
!  Objet : Calcul du biais angulaire
!  Arguments =
!     Entree  : KS = anle de visee (scan)
!               PLAT = latitude
!               PTSCAN = coefficients de biais angulaires
!     Sortie  : PTBIAIS = biais angulaire
!=====================================================================

      USE BIAIS_MODULE
      USE YOMBIAIS

      REAL, INTENT(IN) :: PTSCAN(NBCANO,NBSCAN,NBBAND)
      REAL, INTENT(OUT) :: PTBIAIS(NBCANO)

      IB=FLOOR(PLAT/VBDIV) + NBOFF
      ZBLAT= FLOOR(PLAT/VBDIV)*VBDIV

      IF (PLAT >= ZBLAT+VBDIV/2) THEN

        IF (IB < NBBAND) THEN
          PTBIAIS(1:NBCANO) =  
     &	   (PLAT - (ZBLAT+VBDIV/2)) * PTSCAN(1:NBCANO,KS,IB+1) / VBDIV 
     &   + ((ZBLAT+3*VBDIV/2)-PLAT) * PTSCAN(1:NBCANO,KS,IB) / VBDIV
        ELSE
          PTBIAIS(1:NBCANO) = PTSCAN(1:NBCANO,KS,IB)
        ENDIF

      ELSEIF (PLAT < ZBLAT+VBDIV/2) THEN

        IF (IB > 1) THEN
          PTBIAIS(1:NBCANO) = 
     &	   (PLAT - (ZBLAT-VBDIV/2)) * PTSCAN(1:NBCANO,KS,IB) / VBDIV 
     &   + ((ZBLAT+VBDIV/2)-PLAT) * PTSCAN(1:NBCANO,KS,IB-1) / VBDIV
        ELSE
          PTBIAIS(1:NBCANO) = PTSCAN(1:NBCANO,KS,IB)
        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE GET_SCANBIAIS

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
