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
!        Janvier 2007 : C. Labadie - redefinition des types selon ARPEGE
!                                    passage en implicit none
!                                    rajout de l'appel a ABOR1
!  ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!  ------------------------------------------------------------------
IMPLICIT NONE

      INTEGER(KIND=JPIM),PARAMETER :: JPACK=280000
      INTEGER(KIND=JPIM),PARAMETER :: LENKSEC1=120
      INTEGER(KIND=JPIM)           :: ISEC0(2)
      INTEGER(KIND=JPIM)           :: ISEC1(LENKSEC1)
      INTEGER(KIND=JPIM)           :: ISEC2(384)
      INTEGER(KIND=JPIM)           :: ISEC3(2)
      INTEGER(KIND=JPIM)           :: ISEC4(42)
      INTEGER(KIND=JPIM)           :: RLON2(JPACK*4) !RLAT2(JPACK*4)
      INTEGER(KIND=JPIM)           :: IFILE, IFILEW, JCOUNT
!      INTEGER(KIND=JPIM)          ::  NPOINT
      INTEGER(KIND=JPIM)           :: LATIN1,LONIN1,LATIN2,LONIN2,GRIDIN
      INTEGER(KIND=JPIM)           :: LATOUT1,LONOUT1,LATOUT2,LONOUT2,GRIDOUT
      INTEGER(KIND=JPIM)           :: NLONIN,NLATIN,NLONOUT,NLATOUT
      INTEGER(KIND=JPIM)           :: INBUFF(JPACK)
      INTEGER(KIND=JPIM)           :: KRET,LENOUT
      INTEGER(KIND=JPIM)           :: NUMERR,IERR
      INTEGER(KIND=JPIM)           :: IPUNP,IWORD
      INTEGER(KIND=JPIM)           :: ILENB,ILENBW
      INTEGER(KIND=JPIM)           :: I,J,ILAT,ILON,JD,NVALM
      REAL(KIND=JPRB)              :: ZSEC2(96)
      REAL(KIND=JPRB)              :: ZSEC3(2)
      REAL(KIND=JPRB)              :: ZSEC4(JPACK*4),ZSECW4(JPACK*4)
      REAL(KIND=JPRB)              :: ZVALM
      CHARACTER*1                  :: YOPER
      CHARACTER CLDAT*32
      character*5                  :: ficin
      character*6                  :: ficout
! ----------------------------
#include "abor1.intfb.h"
! ----------------------------
! Namelist
! --------
!
      namelist/NAMMASQUE/LATIN1,LONIN1,LATIN2,LONIN2,GRIDIN,&
                        &LATOUT1,LONOUT1,LATOUT2,LONOUT2,GRIDOUT
      open(4,file='namcombi')
      read(4,NAMMASQUE)
      close (4)
!
      JD=0_JPIM
      print*,LATIN1,LONIN1,LATIN2,LONIN2,GRIDIN
      print*,LATOUT1,LONOUT1,LATOUT2,LONOUT2,GRIDOUT
      NLONIN=INT((LONIN2-LONIN1)/GRIDIN)+1_JPIM
      NLATIN=INT((LATIN1-LATIN2)/GRIDIN)+1_JPIM
      NLONOUT=INT((LONOUT2-LONOUT1)/GRIDOUT)+1_JPIM
      NLATOUT=INT((LATOUT1-LATOUT2)/GRIDOUT)+1_JPIM
      print*,'NLONIN=',NLONIN,'NLATIN=',NLATIN
      print*,'NLONOUT=',NLONOUT,'NLATOUT=',NLATOUT
      NVALM=-1000000_JPIM
      ZVALM=-1000000.0_JPRB
      ficin='INPUT'
      ficout='OUTPUT'
      NUMERR = 0_JPIM
      ILENB = JPACK * 4
      IPUNP = JPACK * 4
      CALL PBOPEN( IFILE, ficin, 'R', KRET)
      IF ( KRET .NE. 0 ) THEN
        WRITE (*, *) ' Return code from PBOPEN = ',KRET
        CALL PBCLOSE(IFILE, KRET)
        CALL ABOR1('Fault in PBOPEN')
        STOP 'Fault in PBOPEN'
      ENDIF
      CALL PBOPEN( IFILEW, ficout, 'W', KRET)
      IF ( KRET .NE. 0 ) THEN
        WRITE (*, *) ' Return code from PBOPEN = ',KRET
        CALL PBCLOSE(IFILEW, KRET)
        CALL ABOR1('Fault in PBOPEN')
        STOP 'Fault in PBOPEN'
      ENDIF
! ... Boucle sur le contenu du fichier.
      JCOUNT = 0_JPIM
50    CONTINUE
      JCOUNT = JCOUNT + 1_JPIM
!     Read packed field into INBUFF.
      CALL PBGRIB( IFILE, INBUFF, ILENB, LENOUT, KRET )
      IF ( KRET .LT. 0 ) THEN
        WRITE (*, *) ' Return code from pbgrib = ',KRET
        IF ( KRET .EQ. -1) THEN
          WRITE  (*, *) ' Fin du fichier Nb de champs lus =',(JCOUNT-1_JPIM)
          CALL PBCLOSE(IFILE, KRET)
          WRITE (*,*) ' GRDEMO : Nombre d''erreur de decodage = ',NUMERR
          WRITE(*,*) '  '
          GOTO 200
        ELSE
          WRITE (*, *) ' kret = ',KRET,' after ', JCOUNT,' products.'
          CALL PBCLOSE(IFILE, KRET)
          CALL ABOR1('Fault in PBGRIB')
          STOP 'Fault in PBGRIB'
        ENDIF
      ENDIF
! ...  'D' function to unpack entire GRIB message.
      YOPER = 'D'
      IERR = 1_JPIM
      ZSECW4=ZVALM
      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                   ZSEC4,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
!     Check return code.
      IF (IERR.EQ.-6) WRITE (*,*) ' GRDEMO : Pseudo-grib data found.'
      IF (IERR.GT.0) THEN
        NUMERR = NUMERR + 1_JPIM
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
          IF (RLON2(I) .LT. 0) RLON2(I)=RLON2(I)+360000_JPIM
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
      ISEC1(5)=192_JPIM
      ISEC2(2)=NLONOUT
      ISEC2(3)=NLATOUT
      ISEC2(4)=LATOUT1
      ISEC2(5)=LONOUT1
      ISEC2(7)=LATOUT2
      ISEC2(8)=LONOUT2
      ISEC3(1)=0_JPIM
      ISEC3(2)=NVALM
      ZSEC3(1)=0.0_JPRB
      ZSEC3(2)=ZVALM

      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                   ZSECW4,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
      ILENBW=ISEC0(1)
      CALL PBWRITE( IFILEW, INBUFF, ILENBW, LENOUT, KRET )
      WRITE (*, *) ' Return code from pbwrite = ',KRET
      GOTO 50
200   continue
!     fermeture fichier
      CALL PBCLOSE(IFILEW, KRET)

! formats
! -------
1000  FORMAT('Base : ',I2.2,' / ',I2.2,' / ',I4,' a ',I2.2,'H')
105   format(i3)


      END SUBROUTINE MASQUE
