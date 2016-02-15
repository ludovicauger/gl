      SUBROUTINE PROBA
!
!**** *PROBA*   COMBI tool
!
!     Purpose.
!     --------
!        This subroutine computes probabilities fields from
!        the different PEACE forecasts.
!
!**   Interface.
!     ----------
!        *CALL* *PROBA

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
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!  ------------------------------------------------------------------
IMPLICIT NONE

      INTEGER(KIND=JPIM),PARAMETER                  :: JPACK=280000
      INTEGER(KIND=JPIM),PARAMETER                  :: LENKSEC1=120
      INTEGER(KIND=JPIM),PARAMETER                  :: NBDOM=2
      INTEGER(KIND=JPIM),PARAMETER                  :: NVAR=5
      INTEGER(KIND=JPIM),PARAMETER                  :: NPOINT=16000
      INTEGER(KIND=JPIM),PARAMETER                  :: NBCUMM=3,NBSEUILM=6
      INTEGER(KIND=JPIM),DIMENSION(NBCUMM)          :: NBSEUILP,NBSEUILN
      INTEGER(KIND=JPIM),DIMENSION(NBCUMM)          :: CUMP,CUMN
      INTEGER(KIND=JPIM),DIMENSION(NBCUMM,NBSEUILM) :: NUMP,NUMN
      INTEGER(KIND=JPIM),DIMENSION(NBSEUILM)        :: NUMV
      INTEGER(KIND=JPIM)                            :: ISEC0(2)
      INTEGER(KIND=JPIM),DIMENSION(LENKSEC1)        :: ISEC1,ISEC1V
      INTEGER(KIND=JPIM),DIMENSION(LENKSEC1)        :: ISEC1P,ISEC1N
      INTEGER(KIND=JPIM)                            :: ISEC2(384)
      INTEGER(KIND=JPIM)                            :: ISEC3(2)
      INTEGER(KIND=JPIM)                            :: ISEC4(42)
      INTEGER(KIND=JPIM)                            :: INBUFF(JPACK)
      INTEGER(KIND=JPIM)                            :: NFRPROBA(0:100)
      INTEGER(KIND=JPIM)                            :: IFILE,JCOUNT !FILEW,
      INTEGER(KIND=JPIM)                            :: NBCUMP,NBCUMN,NBSEUILV
      INTEGER(KIND=JPIM)                            :: NBRUN,K,KRET,LENOUT
      INTEGER(KIND=JPIM)                            :: NUMERR,IERR
      INTEGER(KIND=JPIM)                            :: IPUNP,IWORD,IDOM
      INTEGER(KIND=JPIM)                            :: ISEUIL,ILENB,ILENBW
      INTEGER(KIND=JPIM)                            :: IECH,IECHM,ICUM,IRUN
      INTEGER(KIND=JPIM)                            :: ECHM
      REAL(KIND=JPRB)                               :: ZSEC2(96)
      REAL(KIND=JPRB)                               :: ZSEC3(2)
      REAL(KIND=JPRB)                               :: ZSEC4(JPACK*4)
      REAL(KIND=JPRB),DIMENSION(NBCUMM,NBSEUILM)    :: RSEUILP,RSEUILN
      REAL(KIND=JPRB),DIMENSION(NBSEUILM)           :: RSEUILV
      REAL(KIND=JPRB),ALLOCATABLE,DIMENSION(:,:,:)  :: U,V,P,N
      REAL(KIND=JPRB)                               :: RPROBA(NPOINT)
      CHARACTER*1                                   :: YOPER
      CHARACTER (LEN=4)                             :: CECH,CRUN !,CSEUIL
      CHARACTER (LEN=10)                            :: CDOM(NBDOM)
!      CHARACTER CLDAT*32
      CHARACTER (LEN=30)                            :: FICIN !,FICOUT
!
! ----------------------------------------
#include "abor1.intfb.h"
! ----------------------------------------
! Namelist
! --------
!
NAMELIST/NAMPROBA/NBRUN,CDOM,NBSEUILP,NBSEUILN,RSEUILP,RSEUILN,CUMP,CUMN,&
                 &RSEUILV,NBCUMP,NBCUMN,NBSEUILV,NUMP,NUMN,NUMV,NFRPROBA
!
OPEN(4,FILE='namcombi')
REWIND (4)
READ(4,NAMPROBA)
CLOSE (4)
!
! Initialisations
! ---------------
!
U=0.0_JPRB
V=0.0_JPRB
P=0.0_JPRB
N=0.0_JPRB
ALLOCATE(U(NFRPROBA(0),NBRUN,NPOINT))
ALLOCATE(V(NFRPROBA(0),NBRUN,NPOINT))
ALLOCATE(P(NFRPROBA(0),NBRUN,NPOINT))
ALLOCATE(N(NFRPROBA(0),NBRUN,NPOINT))
!
! 1. Lecture fichier
! ------------------
!
DO IDOM=1,NBDOM
  DO IECH=1,NFRPROBA(0)
    WRITE(CECH,FMT='(I4.4)') NFRPROBA(IECH)
    DO IRUN=1,NBRUN
      WRITE(CRUN,FMT='(I3.3)') IRUN-1
      FICIN="fc_"//TRIM(ADJUSTL(CRUN))//"_"&
            &//TRIM(ADJUSTL(CDOM(IDOM)))//"_"//TRIM(ADJUSTL(CECH))
      NUMERR = 0_JPIM
      ILENB = JPACK * 4
      IPUNP = JPACK * 4
      CALL PBOPEN( IFILE, FICIN, 'R', KRET)
      IF ( KRET .NE. 0 ) THEN
        WRITE (*, *) ' Return code from PBOPEN = ',KRET
        CALL PBCLOSE(IFILE, KRET)
        CALL ABOR1('Fault in PBOPEN')
        STOP 'Fault in PBOPEN'
      ENDIF
!..Boucle sur le contenu du fichier.
      JCOUNT = 0_JPIM
50  CONTINUE
      ZSEC4=0._JPRB
      JCOUNT = JCOUNT + 1_JPIM
!   Read packed field into INBUFF.
      CALL PBGRIB( IFILE, INBUFF, ILENB, LENOUT, KRET )
      IF ( KRET .LT. 0 ) THEN
        IF ( KRET .EQ. -1) THEN
          CALL PBCLOSE(IFILE, KRET)
          GOTO 200 
        ELSE
          WRITE (*, *) ' kret = ',KRET,' after ', JCOUNT,' products.'
          CALL PBCLOSE(IFILE, KRET)
          CALL ABOR1('Fault in PBGRIB')
          STOP 'Fault in PBGRIB'
        ENDIF
      ENDIF

! ...  'D' function to unpack entire GRIB message.
!
      YOPER = 'D'
      IERR = 1_JPIM
      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                   ZSEC4,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
!
!   Check return code.
!
      IF (IERR.EQ.-6) WRITE (*,*) ' GRDEMO : Pseudo-grib data found.'
      IF (IERR.GT.0) THEN
        NUMERR = NUMERR + 1_JPIM
        GO TO 50
      ENDIF
!
!  Vent a 10m
!  ----------
!
      IF ((ISEC1(6).EQ.33).AND.(ISEC1(8).EQ.10)) THEN
        ISEC1V=ISEC1
        U(IECH,IRUN,:)=ZSEC4(:NPOINT)
      ENDIF
      IF ((ISEC1(6).EQ.34).AND.(ISEC1(8).EQ.10)) V(IECH,IRUN,:)=ZSEC4(:NPOINT)
!
!  Precipitations
!  --------------
!
      IF ((ISEC1(6).EQ.62).OR.(ISEC1(6).EQ.63)) THEN
        ISEC1P=ISEC1
        P(IECH,IRUN,:)=P(IECH,IRUN,:)+ZSEC4(:NPOINT)
      ENDIF
!
!  Neige
!  -----
!
      IF ((ISEC1(6).EQ.78).OR.(ISEC1(6).EQ.79)) THEN
        ISEC1N=ISEC1
        P(IECH,IRUN,:)=P(IECH,IRUN,:)+ZSEC4(:NPOINT)
        N(IECH,IRUN,:)=N(IECH,IRUN,:)+ZSEC4(:NPOINT)
      ENDIF
      GOTO 50
200 continue
      U(IECH,IRUN,:)=SQRT(U(IECH,IRUN,:)**2+V(IECH,IRUN,:)**2)
    ENDDO
!
! 2. Calcul des probabilites
!
!    print*,'DEBUT PROBA'
    YOPER='C'
    ILENBW=ISEC0(1)
    ISEC1=ISEC1V
    ISEC1(3)=240_JPIM
    ISEC1(22)=0_JPIM
    WRITE(CECH,FMT='(I4.4)') NFRPROBA(IECH)
    FICIN="PROBA_"//TRIM(ADJUSTL(CDOM(IDOM)))//"_"//TRIM(ADJUSTL(CECH))
    NUMERR = 0_JPIM
    ILENB = JPACK * 4
    IPUNP = JPACK * 4
    CALL PBOPEN( IFILE, FICIN, 'W', KRET)
    IF ( KRET .NE. 0 ) THEN
      WRITE (*, *) ' Return code from PBOPEN = ',KRET
      CALL PBCLOSE(IFILE, KRET)
      CALL ABOR1('Fault in PBOPEN')
      STOP 'Fault in PBOPEN'
    ENDIF
!
!  Vent a 10m
!  ----------
!
    DO ISEUIL=1,NBSEUILV
      ISEC1(6)=NUMV(ISEUIL)
      RPROBA=0.0_JPRB
      DO IRUN=1,NBRUN
        WHERE(U(IECH,IRUN,:) > RSEUILV(ISEUIL)) RPROBA=RPROBA+100.0_JPRB/NBRUN   
      ENDDO
      print*,'ECH : ',NFRPROBA(IECH),'  max proba ',RSEUILV(ISEUIL),' = ',maxval(RPROBA)
      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                 RPROBA,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
      CALL PBWRITE(IFILE,INBUFF,ILENBW,LENOUT,KRET)
    ENDDO
!
! Precipitations
! --------------
!
    ISEC1=ISEC1P
    ISEC1(3)=240_JPIM
    ISEC1(22)=0_JPIM
    DO ICUM=1,NBCUMP
      IF ( CUMP(ICUM) .LE. NFRPROBA(IECH) ) THEN
        ECHM=NFRPROBA(IECH)-CUMP(ICUM)
        IECHM=0_JPIM
        DO K=1, IECH-1
          IF ( NFRPROBA(K) == ECHM ) THEN
            IECHM=K
          ENDIF
        ENDDO
        IF ( IECHM == 0 ) THEN
          CALL ABOR1('Manque echeance')
          STOP 'Manque echeance '
        ENDIF
        DO ISEUIL=1,NBSEUILP(ICUM)
          ISEC1(6)=NUMP(ICUM,ISEUIL)
          RPROBA=0.0_JPRB
          IF ( RSEUILP(ICUM,ISEUIL) < 1. ) THEN
            DO IRUN=1,NBRUN
              WHERE(P(IECH,IRUN,:)-P(IECHM,IRUN,:) < RSEUILP(ICUM,ISEUIL)) RPROBA=RPROBA+100.0_JPRB/NBRUN
            ENDDO
          ELSE
            DO IRUN=1,NBRUN
              WHERE(P(IECH,IRUN,:)-P(IECHM,IRUN,:) > RSEUILP(ICUM,ISEUIL)) RPROBA=RPROBA+100.0_JPRB/NBRUN
            ENDDO
          ENDIF
          print*,'ECH : ',NFRPROBA(IECH),'  max proba ',RSEUILP(ICUM,ISEUIL),' = ',maxval(RPROBA)
          CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                     RPROBA,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
          CALL PBWRITE(IFILE,INBUFF,ILENBW,LENOUT,KRET)
        ENDDO
      ENDIF
    ENDDO
!
! Neige
! -----
!
    ISEC1=ISEC1N
    ISEC1(3)=240_JPIM
    ISEC1(22)=0_JPIM
    DO ICUM=1,NBCUMN
      IF ( CUMN(ICUM) .LE. NFRPROBA(IECH) ) THEN 
        ECHM=NFRPROBA(IECH)-CUMP(ICUM)
        IECHM=0_JPIM
        DO K=1, IECH-1
          IF ( NFRPROBA(K) == ECHM ) IECHM=K
        ENDDO
        IF ( IECHM == 0 ) THEN
          CALL ABOR1('Manque echeance')
          STOP 'Manque echeance'
        ENDIF
        DO ISEUIL=1,NBSEUILN(ICUM)
          ISEC1(6)=NUMN(ICUM,ISEUIL)
          RPROBA=0.0_JPRB
          IF ( RSEUILN(ICUM,ISEUIL) < 1.0_JPRB ) THEN
            DO IRUN=1,NBRUN
              WHERE(N(IECH,IRUN,:)-N(IECHM,IRUN,:) < RSEUILN(ICUM,ISEUIL)) RPROBA=RPROBA+100.0_JPRB/NBRUN
            ENDDO
          ELSE
            DO IRUN=1,NBRUN
              WHERE(N(IECH,IRUN,:)-N(IECHM,IRUN,:) > RSEUILN(ICUM,ISEUIL)) RPROBA=RPROBA+100.0_JPRB/NBRUN
            ENDDO
          ENDIF
          print*,'ECH : ',NFRPROBA(IECH),' max proba ',RSEUILN(ICUM,ISEUIL),' = ',maxval(RPROBA)
          CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                       RPROBA,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
          CALL PBWRITE(IFILE,INBUFF,ILENBW,LENOUT,KRET)
        ENDDO
      ENDIF
    ENDDO
!
! 3. Fermeture fichier
! --------------------
!
    CALL PBCLOSE(IFILE, KRET)
  ENDDO
ENDDO
!
! 4. Deallocations
! ----------------
!
!
DEALLOCATE(U)
DEALLOCATE(V)
DEALLOCATE(P)
DEALLOCATE(N)
!
print*,'FIN PROBA'

END SUBROUTINE PROBA
