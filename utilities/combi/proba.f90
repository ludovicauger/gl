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
!  ------------------------------------------------------------------
!
      PARAMETER (JPACK=280000)
      PARAMETER (LENKSEC1=120)
      INTEGER, PARAMETER :: NBDOM=2
      DIMENSION ISEC0(2)
      DIMENSION ISEC1(LENKSEC1),ISEC1V(LENKSEC1),ISEC1P(LENKSEC1),ISEC1N(LENKSEC1)
      DIMENSION ISEC2(384)
      DIMENSION ISEC3(2)
      DIMENSION ISEC4(42)
      DIMENSION ZSEC2(96)
      DIMENSION ZSEC3(2)
      REAL :: ZSEC4(JPACK*4)
      DIMENSION INBUFF(JPACK)
      CHARACTER*1 YOPER
      CHARACTER (LEN=4) :: CECH,CRUN !,CSEUIL
      CHARACTER (LEN=10) :: CDOM(NBDOM)
      INTEGER FILE,JCOUNT !FILEW,
!      CHARACTER CLDAT*32
      INTEGER, PARAMETER :: NBCUMM=3,NBSEUILM=6
      INTEGER, DIMENSION(NBCUMM) :: NBSEUILP,NBSEUILN
      REAL , DIMENSION(NBCUMM,NBSEUILM) :: RSEUILP,RSEUILN
      INTEGER , DIMENSION(NBCUMM,NBSEUILM) :: NUMP,NUMN
      INTEGER , DIMENSION(NBSEUILM) :: NUMV
      INTEGER :: NFRPROBA(0:100)
      INTEGER, DIMENSION(NBCUMM) :: CUMP,CUMN
      REAL , DIMENSION(NBSEUILM) :: RSEUILV
      INTEGER :: NBCUMP,NBCUMN,NBSEUILV
      INTEGER, PARAMETER :: NVAR=5
      INTEGER, PARAMETER :: NPOINT=16000
      REAL , ALLOCATABLE, DIMENSION(:,:,:) :: U,V,P,N
      REAL :: RPROBA(NPOINT)
      INTEGER NBRUN,IECHM,K
      CHARACTER (LEN=30) :: FICIN !,FICOUT
!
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
U=0.
V=0.
P=0.
N=0.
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
      NUMERR = 0
      ILENB = JPACK * 4
      IPUNP = JPACK * 4
      CALL PBOPEN( FILE, FICIN, 'R', KRET)
      IF ( KRET .NE. 0 ) THEN
        WRITE (*, *) ' Return code from PBOPEN = ',KRET
        CALL PBCLOSE(FILE, KRET)
        STOP 'Fault in PBOPEN'
      ENDIF
!..Boucle sur le contenu du fichier.
      JCOUNT = 0
50  CONTINUE
      ZSEC4=0.
      JCOUNT = JCOUNT + 1
!   Read packed field into INBUFF.
      CALL PBGRIB( FILE, INBUFF, ILENB, LENOUT, KRET )
      IF ( KRET .LT. 0 ) THEN
        IF ( KRET .EQ. -1) THEN
          CALL PBCLOSE(FILE, KRET)
          GOTO 200 
        ELSE
          WRITE (*, *) ' kret = ',KRET,' after ', JCOUNT,' products.'
          CALL PBCLOSE(FILE, KRET)
          STOP 'Fault in PBGRIB'
        ENDIF
      ENDIF

! ...  'D' function to unpack entire GRIB message.
!
      YOPER = 'D'
      IERR = 1
      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                   ZSEC4,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
!
!   Check return code.
!
      IF (IERR.EQ.-6) WRITE (*,*) ' GRDEMO : Pseudo-grib data found.'
      IF (IERR.GT.0) THEN
        NUMERR = NUMERR + 1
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
    ISEC1(3)=240
    ISEC1(22)=0
    WRITE(CECH,FMT='(I4.4)') NFRPROBA(IECH)
    FICIN="PROBA_"//TRIM(ADJUSTL(CDOM(IDOM)))//"_"//TRIM(ADJUSTL(CECH))
    NUMERR = 0
    ILENB = JPACK * 4
    IPUNP = JPACK * 4
    CALL PBOPEN( FILE, FICIN, 'W', KRET)
    IF ( KRET .NE. 0 ) THEN
      WRITE (*, *) ' Return code from PBOPEN = ',KRET
      CALL PBCLOSE(FILE, KRET)
      STOP 'Fault in PBOPEN'
    ENDIF
!
!  Vent a 10m
!  ----------
!
    DO ISEUIL=1,NBSEUILV
      ISEC1(6)=NUMV(ISEUIL)
      RPROBA=0.
      DO IRUN=1,NBRUN
        WHERE(U(IECH,IRUN,:) > RSEUILV(ISEUIL)) RPROBA=RPROBA+100./NBRUN   
      ENDDO
      print*,'ECH : ',NFRPROBA(IECH),'  max proba ',RSEUILV(ISEUIL),' = ',maxval(RPROBA)
      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                 RPROBA,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
      CALL PBWRITE(FILE,INBUFF,ILENBW,LENOUT,KRET)
    ENDDO
!
! Precipitations
! --------------
!
    ISEC1=ISEC1P
    ISEC1(3)=240
    ISEC1(22)=0
    DO ICUM=1,NBCUMP
      IF ( CUMP(ICUM) .LE. NFRPROBA(IECH) ) THEN
        ECHM=NFRPROBA(IECH)-CUMP(ICUM)
        IECHM=0
        DO K=1, IECH-1
          IF ( NFRPROBA(K) == ECHM ) THEN
            IECHM=K
          ENDIF
        ENDDO
        IF ( IECHM == 0 ) THEN
          STOP 'Manque echeance '
        ENDIF
        DO ISEUIL=1,NBSEUILP(ICUM)
          ISEC1(6)=NUMP(ICUM,ISEUIL)
          RPROBA=0.
          IF ( RSEUILP(ICUM,ISEUIL) < 1. ) THEN
            DO IRUN=1,NBRUN
              WHERE(P(IECH,IRUN,:)-P(IECHM,IRUN,:) < RSEUILP(ICUM,ISEUIL)) RPROBA=RPROBA+100./NBRUN
            ENDDO
          ELSE
            DO IRUN=1,NBRUN
              WHERE(P(IECH,IRUN,:)-P(IECHM,IRUN,:) > RSEUILP(ICUM,ISEUIL)) RPROBA=RPROBA+100./NBRUN
            ENDDO
          ENDIF
          print*,'ECH : ',NFRPROBA(IECH),'  max proba ',RSEUILP(ICUM,ISEUIL),' = ',maxval(RPROBA)
          CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                     RPROBA,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
          CALL PBWRITE(FILE,INBUFF,ILENBW,LENOUT,KRET)
        ENDDO
      ENDIF
    ENDDO
!
! Neige
! -----
!
    ISEC1=ISEC1N
    ISEC1(3)=240
    ISEC1(22)=0
    DO ICUM=1,NBCUMN
      IF ( CUMN(ICUM) .LE. NFRPROBA(IECH) ) THEN 
        ECHM=NFRPROBA(IECH)-CUMP(ICUM)
        IECHM=0
        DO K=1, IECH-1
          IF ( NFRPROBA(K) == ECHM ) IECHM=K
        ENDDO
        IF ( IECHM == 0 ) THEN
          STOP 'Manque echeance'
        ENDIF
        DO ISEUIL=1,NBSEUILN(ICUM)
          ISEC1(6)=NUMN(ICUM,ISEUIL)
          RPROBA=0.
          IF ( RSEUILN(ICUM,ISEUIL) < 1. ) THEN
            DO IRUN=1,NBRUN
              WHERE(N(IECH,IRUN,:)-N(IECHM,IRUN,:) < RSEUILN(ICUM,ISEUIL)) RPROBA=RPROBA+100./NBRUN
            ENDDO
          ELSE
            DO IRUN=1,NBRUN
              WHERE(N(IECH,IRUN,:)-N(IECHM,IRUN,:) > RSEUILN(ICUM,ISEUIL)) RPROBA=RPROBA+100./NBRUN
            ENDDO
          ENDIF
          print*,'ECH : ',NFRPROBA(IECH),' max proba ',RSEUILN(ICUM,ISEUIL),' = ',maxval(RPROBA)
          CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                       RPROBA,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
          CALL PBWRITE(FILE,INBUFF,ILENBW,LENOUT,KRET)
        ENDDO
      ENDIF
    ENDDO
!
! 3. Fermeture fichier
! --------------------
!
    CALL PBCLOSE(FILE, KRET)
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

END
