      SUBROUTINE MASQUE
!
!**** *MASQUE*   COMBI tool
!
!     Purpose.
!     --------
!          This subroutine provides fields values only over a particular area
!          and missed values elsewhere
!          
!
!**   Interface.
!     ----------
!        *CALL* *MASQUE

!        Explicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        PEACE documentation.
!
!     Author.
!     -------
!        J. NICOLAU (METEO FRANCE/DPREVI/COMPAS/P)

!     Modifications.
!     --------------
!        Original : DECEMBER 2004.
!  ------------------------------------------------------------------
!
      PARAMETER (JPACK=280000)
      PARAMETER (LENKSEC1=120)
      DIMENSION ISEC0(2)
      DIMENSION ISEC1(LENKSEC1)
      DIMENSION ISEC2(384)
      DIMENSION ISEC3(2)
      DIMENSION ISEC4(42)
      DIMENSION ZSEC2(96)
      DIMENSION ZSEC3(2)
      REAL :: ZSEC4(JPACK*4),ZSECW4(JPACK*4)
      INTEGER :: RLON2(JPACK*4) !RLAT2(JPACK*4)
      DIMENSION INBUFF(JPACK)
      CHARACTER*1 YOPER
      INTEGER FILE, FILEW, JCOUNT
      CHARACTER CLDAT*32
!      INTEGER NPOINT
      INTEGER :: LATIN1,LONIN1,LATIN2,LONIN2,GRIDIN
      INTEGER :: LATOUT1,LONOUT1,LATOUT2,LONOUT2,GRIDOUT
      INTEGER :: NLONIN,NLATIN,NLONOUT,NLATOUT
      character*5	ficin
      character*6      ficout
!
! Namelist
! --------
!
      namelist/NAMMASQUE/LATIN1,LONIN1,LATIN2,LONIN2,GRIDIN,&
                        &LATOUT1,LONOUT1,LATOUT2,LONOUT2,GRIDOUT
      open(4,file='namcombi')
      read(4,NAMMASQUE)
      close (4)
!
      JD=0
      print*,LATIN1,LONIN1,LATIN2,LONIN2,GRIDIN
      print*,LATOUT1,LONOUT1,LATOUT2,LONOUT2,GRIDOUT
      NLONIN=INT((LONIN2-LONIN1)/GRIDIN)+1
      NLATIN=INT((LATIN1-LATIN2)/GRIDIN)+1
      NLONOUT=INT((LONOUT2-LONOUT1)/GRIDOUT)+1
      NLATOUT=INT((LATOUT1-LATOUT2)/GRIDOUT)+1
      print*,'NLONIN=',NLONIN,'NLATIN=',NLATIN
      print*,'NLONOUT=',NLONOUT,'NLATOUT=',NLATOUT
      NVALM=-1000000
      ZVALM=-1000000.0
      ficin='INPUT'
      ficout='OUTPUT'
      NUMERR = 0
      ILENB = JPACK * 4
      IPUNP = JPACK * 4
      CALL PBOPEN( FILE, ficin, 'R', KRET)
      IF ( KRET .NE. 0 ) THEN
        WRITE (*, *) ' Return code from PBOPEN = ',KRET
        CALL PBCLOSE(FILE, KRET)
        STOP 'Fault in PBOPEN'
      ENDIF
      CALL PBOPEN( FILEW, ficout, 'W', KRET)
      IF ( KRET .NE. 0 ) THEN
        WRITE (*, *) ' Return code from PBOPEN = ',KRET
        CALL PBCLOSE(FILE, KRET)
        STOP 'Fault in PBOPEN'
      ENDIF
! ... Boucle sur le contenu du fichier.
      JCOUNT = 0
50    CONTINUE
      JCOUNT = JCOUNT + 1
!     Read packed field into INBUFF.
      CALL PBGRIB( FILE, INBUFF, ILENB, LENOUT, KRET )
      IF ( KRET .LT. 0 ) THEN
        WRITE (*, *) ' Return code from pbgrib = ',KRET
        IF ( KRET .EQ. -1) THEN
          WRITE  (*, *) ' Fin du fichier Nb de champs lus =',(JCOUNT-1)
          CALL PBCLOSE(FILE, KRET)
          WRITE (*,*) ' GRDEMO : Nombre d''erreur de decodage = ',NUMERR
          WRITE(*,*) '  '
          GOTO 200 
        ELSE
          WRITE (*, *) ' kret = ',KRET,' after ', JCOUNT,' products.'
          CALL PBCLOSE(FILE, KRET)
          STOP 'Fault in PBGRIB'
        ENDIF
      ENDIF
! ...  'D' function to unpack entire GRIB message.
      YOPER = 'D'
      IERR = 1
      ZSECW4=ZVALM
      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                   ZSEC4,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
!     Check return code.
      IF (IERR.EQ.-6) WRITE (*,*) ' GRDEMO : Pseudo-grib data found.'
      IF (IERR.GT.0) THEN
        NUMERR = NUMERR + 1
        GO TO 50
      ENDIF
! ... Decodage d'un champ
      IF ((JCOUNT.EQ.1).AND.(JD.EQ.1)) THEN
        WRITE(*,*) 'Nombre de donnees dans ZSEC4 :',ISEC4(1)
        WRITE(CLDAT,1000) ISEC1(12),ISEC1(11),(ISEC1(21)*100)&
        &-(100-ISEC1(10)),ISEC1(13)
        WRITE(*,*) CLDAT
        WRITE(*,*) 'ISEC2=',ISEC2
      ENDIF
      IF (JCOUNT.EQ.1) THEN
        DO I=1,NLATIN*NLONIN
          RLON2(I)=LONIN1+GRIDIN*(I-1-NLONIN*INT((I-1)/NLONIN))
          IF (RLON2(I) .LT. 0) RLON2(I)=RLON2(I)+360000
        ENDDO
      ENDIF
      DO I=1,NLATIN*NLONIN
        ILAT=(LATOUT1-LATIN1)/GRIDIN+INT((I-1)/NLONIN)
        ILON=1+RLON2(I)/GRIDIN
        J=ILON+NLONOUT*ILAT
        ZSECW4(J)=ZSEC4(J)
      ENDDO
!     Recodage avec masque
      ISEC4(1)=NLATOUT*NLONOUT
      YOPER='C'
      ISEC1(5)=192
      ISEC2(2)=NLONOUT
      ISEC2(3)=NLATOUT
      ISEC2(4)=LATOUT1
      ISEC2(5)=LONOUT1
      ISEC2(7)=LATOUT2
      ISEC2(8)=LONOUT2
      ISEC3(1)=0
      ISEC3(2)=NVALM
      ZSEC3(1)=0.
      ZSEC3(2)=ZVALM

      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                   ZSECW4,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
      ILENBW=ISEC0(1)
      CALL PBWRITE( FILEW, INBUFF, ILENBW, LENOUT, KRET )
      WRITE (*, *) ' Return code from pbwrite = ',KRET
      GOTO 50
200   continue
!     fermeture fichier
      CALL PBCLOSE(FILEW, KRET)

! formats
! -------
1000  FORMAT('Base : ',I2.2,' / ',I2.2,' / ',I4,' a ',I2.2,'H')      
105   format(i3)


      END
