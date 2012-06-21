      SUBROUTINE SUGRCLIA(KDEB2,KFIN,KGP,KFIRST,PFIELD)


      USE YOMLUN   , ONLY : NULOUT   ,NULCL1   ,NULCL2
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NFLEVG   ,NSMAX
      USE YOMDPHY  , ONLY : NVCLIX
      USE YOMCST   , ONLY : RDAY
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,NBDYSZ   ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LRPOLE   ,LCANARI  ,
     &            LELAM
      USE YOMRIP   , ONLY : NINDAT
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMPHYDS , ONLY : CVCLIX   ,NFLDPTP
      USE YOMMCC   , ONLY : LMCC01
      USE QACLIM   , ONLY : LCLIM

#ifdef DOC

!**** *SUGRCLIA*  - Initialize the clim. gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the clim. gridpoint fields from *FA*

!**   Interface.
!     ----------
!        *CALL* *SUGRCLIA(...)*

!        Explicit arguments : KDEB2 - first latitude to be read from filee
!        ------------------   KFIN  - last latitude to be read from file
!                             KGP   - dimension for PFIELD
!                             KFIRST- first field to be filled in PFIELD
!                             PFIELD - array for fields

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     FA* and LFI* subroutines
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*
!        F. Taillefer   *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 94-04-08 from SUGRIDA
!        Modified : R. El Khatib 95-09-12 (LELAM case)
!        Modified : B. Urban 97-02-20 (merging with CALCLI)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)




      REAL ZREAL(NDLON*(NDGL+2))
      REAL PFIELD(NBDYSZ,KGP)
      REAL ZGEMU(NDGSA:NDGEN)
      INTEGER IDATEF(11)
      CHARACTER*16 CLIDEN,CLLEC
      CHARACTER*200 CLFN
      CHARACTER*2 CLMONTH(2)

      INTEGER IDATE(11,2),ILONMOI(12),IFILE(2)
      REAL ZGAUSS(NDGL+2)
      REAL ZRREF(NDLON*(NDGL+2),NVCLIX),ZRREF2(NDLON*(NDGL+2),NVCLIX)
      LOGICAL LLEX(2)
      CHARACTER*13 CLCLIM(2),CLCLIMX

#include "fcttim.h"


!     ------------------------------------------------------------------

!*       1.    OPEN AND CHECK FILE.
!              --------------------

      IF (.NOT.LCANARI) THEN

!*       1.1   OPEN FILE.

        CLLEC='CADRE CLIMAT    '
        CLFN='Const.Clim'
        WRITE(UNIT=NULOUT,FMT='(A)')
     &   ' GRIDPOINT CLIMATOLOGIC INPUT DATA TO BE READ FROM FILE  '
        IUNTIN = NULCL1
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFN,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)
        CALL LFIMST(IREP,IUNTIN,.FALSE.)
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
        ENDIF

!*    1.2   READ AND TEST MONTH

        CALL FADIES(IREP,IUNTIN,IDATEF)
        IMOI=NMM(NINDAT)
        WRITE(NULOUT,*)
     &   ' YOU READ CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
        WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
        IF (IDATEF(2).NE.IMOI) THEN
          WRITE(NULOUT,*)
     &     ' DIFFERENCE OF MONTH BETWEEN FILE AND MODEL'
          CALL ABOR1('SUGRCLIA: ABOR1 CALLED')
        ENDIF


!*    1.3   READ AND TEST FRAME

        ZEPS=EPSILON(1.)*10000.
        IF (.NOT.LELAM) THEN
          CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGL,
     &     NDLON,NLOEN,NMEN,ZGEMU,NHTYP,NFLEVG,VP00,VALH,
     &     VBH,LRPOLE,NQUAD,-1,NDGSA,NDGEN,ZEPS,LLFICP,
     &     NULOUT)
          LLPOLE=LRPOLE.AND.NDGSA.LT.0
        ELSE
          CALL CCHIEN (CLLEC,IUNTIN,-1)
          LLPOLE=.FALSE.
          LLFICP=.FALSE.
        ENDIF

        IF (LLFICP) THEN
          WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
          IDEB1=0
          IF (LLPOLE) THEN
            WRITE(NULOUT,FMT='(A)') ' MODEL CONTAINS POLES '
            KDEB2=0
            KFIN=NDGL+1
          ELSE
            WRITE(NULOUT,FMT='(A)') ' MODEL DOES NOT CONTAINS POLES '
            KDEB2=1
            KFIN=NDGL
          ENDIF
        ELSE
          WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
          IDEB1=1
          KDEB2=1
          KFIN=NDGL
        ENDIF
        IF ((LLFICP.AND..NOT.LLPOLE).OR..NOT.LELAM) THEN
          IINDEX=NLOEN(1)
        ELSE
          IINDEX=0
        ENDIF

!     ------------------------------------------------------------------

!        2.    READ IN CLIMATOLOGIC FIELDS.
!              ----------------------------

        IFIELD=KFIRST-1


!*       2.1   VCLIX
        DO JV=1,NVCLIX
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF(CVCLIX(JV).NE.'                '.AND..NOT.LMCC01) THEN
            CALL FACILE(IREP,IUNTIN,CVCLIX(JV)(1:4),1,
     &       CVCLIX(JV)(5:),ZREAL,.FALSE.)

            DO JGL=KDEB2,KFIN
              DO JLON=1,NLOEN(JGL)
                PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM CLIMATE FILE'',
     &       '' INTO VCLIX '',I2.2,1X,I3.3)') CVCLIX(JV),JV,
     &       NFLDPTP(IFIELD)
          ENDIF
        ENDDO



!     ------------------------------------------------------------------

!*       3.  CLOSE FILE
!            ----------
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')

!     ------------------------------------------------------------------

!        Cas de l'utilisation de Canari

      ELSE

!*       4.  Initialisations.
!            ---------------


! Noms et descripteurs de fichier des fichiers clim

        ICL=2
        IFILE(1)=NULCL1
        IFILE(2)=NULCL2
        CLCLIM(1)='ICMSH'//CNMEXP(1:4)//'CLIM'
        CLCLIM(2)='ICMSH'//CNMEXP(1:4)//'CLI2'
        IDATE(2,1)=0
        IDATE(2,2)=0

! Date modele

        IAN=NCCAA(NINDAT)
        IMOI=NMM(NINDAT)
        IJOU=NDD(NINDAT)

! Longueur des mois

        ILONMOI( 1)=31
        ILONMOI( 2)=28
        ILONMOI( 3)=31
        ILONMOI( 4)=30
        ILONMOI( 5)=31
        ILONMOI( 6)=30
        ILONMOI( 7)=31
        ILONMOI( 8)=31
        ILONMOI( 9)=30
        ILONMOI(10)=31
        ILONMOI(11)=30
        ILONMOI(12)=31

! Les annees bissextiles et le passage a l'an 2000 sont prevus

        IF (MOD(IAN,4).EQ.0) ILONMOI(2)=29
        IF (MOD(IAN,100).EQ.0.AND.MOD(IAN,400).NE.0) ILONMOI(2)=28

! On determine le milieu du mois courant pour savoir si on
! lit le mois precedent ou le mois suivant

        IMIL=(ILONMOI(IMOI)+1)/2
        IF (IJOU.LT.IMIL) THEN
          IMOI2=IMOI-1
        ELSE
          IMOI2=IMOI+1
        ENDIF
        IF (IMOI2.EQ.0) IMOI2=12
        IF (IMOI2.EQ.13) IMOI2=1

!*       5.   Lecture fichiers.
!             ----------------


!*       5.1   Test presence fichiers

        WRITE(NULOUT,'(/,'' DEBUT LECTURE CLIMATOLOGIES DE 
     &   SURFACE'',/)')
        INQUIRE(FILE=CLCLIM(1),EXIST=LLEX(1))
        INQUIRE(FILE=CLCLIM(2),EXIST=LLEX(2))

! Pas de fichier clim present

        IF (.NOT.LLEX(1).AND..NOT.LLEX(2)) THEN
          WRITE(NULOUT,'('' ATTENTION: PAS DE CLIM DE SURFACE !!!'',/)')
          LCLIM=.FALSE.
          RETURN
        ENDIF

! Un seul fichier clim present, ce n'est pas fatal.

        IF (.NOT.LLEX(1).OR..NOT.LLEX(2)) ICL=1
        IF (.NOT.LLEX(1)) THEN
          WRITE(NULOUT,'('' SEUL SECONDE CLIM DE SURFACE PRESENTE'',/)')
          IFILE(1)=IFILE(2)
          CLCLIM(1)=CLCLIM(2)
        ENDIF
        IF (.NOT.LLEX(2)) THEN
          WRITE(NULOUT,'('' SEUL PREMIERE CLIM DE SURFACE 
     &     PRESENTE'',/)')
        ENDIF

!*       5.2   Test date fichiers

        WRITE(NULOUT,*) ' DATE DEMANDEE: ',IJOU,' ',IMOI

! Ouverture des fichiers presents et lecture de la date

        DO JF = 1, ICL
          CALL FAITOU(IREP,IFILE(JF),.TRUE.,CLCLIM(JF),'UNKNOWN',.TRUE.,
     &     .FALSE.,0,INMAX,INMAX,'CADRE LECTURE   ')
          CALL FADIES(IREP,IFILE(JF),IDATE(1,JF))
          WRITE(NULOUT,*) ' MOIS LU: ',IDATE(2,JF)
        ENDDO

! Aucune clim ne correspond au mois courant

        IF (IDATE(2,1).NE.IMOI .AND. IDATE(2,2).NE.IMOI) THEN
          WRITE(NULOUT,
     &     '('' CLIM NON VALABLE --> PAS DE RAPPEL CLIM'',/)')
          LCLIM=.FALSE.
          DO JF = 1, ICL
            CALL FAIRME(IREP,IFILE(JF),'UNKNOWN')
          ENDDO
          RETURN
        ENDIF

! CLIM correspond au mois courant et CLI2 au mois le plus proche : OK

        IF (IDATE(2,1).EQ.IMOI .AND. IDATE(2,2).EQ.IMOI2) THEN
          WRITE(NULOUT,
     &     '('' --> INTERPOLATION TEMPORELLE CLIMATOLOGIES'',/)')

! CLI2 correspond au mois courant et CLIM au mois le plus proche : echange

        ELSEIF (IDATE(2,2).EQ.IMOI .AND. IDATE(2,1).EQ.IMOI2) THEN
          IFILEX  =IFILE(1)
          IFILE(1)=IFILE(2)
          IFILE(2)=IFILEX   
          CLCLIMX  =CLCLIM(1)
          CLCLIM(1)=CLCLIM(2)
          CLCLIM(2)=CLCLIMX  
          DO J = 1 , 11
            IDATEX    =IDATE(J,1)
            IDATE(J,1)=IDATE(J,2)
            IDATE(J,2)=IDATEX
          ENDDO
          WRITE(NULOUT,'('' --> INTERPOLATION TEMPORELLE 
     &     CLIMATOLOGIES;''
     &     ,'' ATTENTION FICHIERS CLIM INVERSES'',/)')

! Une clim correspond a un bon mois, l'autre est erronee

        ELSE
          IF (IDATE(2,1).NE.IMOI .AND. IDATE(2,1).NE.IMOI2) THEN
            IFILEX  =IFILE(1)
            IFILE(1)=IFILE(2)
            IFILE(2)=IFILEX   
            CLCLIM(1)=CLCLIM(2)
          ENDIF
          IF (ICL.EQ.2) CALL FAIRME(IREP,IFILE(2),'UNKNOWN')
          ICL=1
          WRITE(NULOUT,'('' --> PAS D INTERPOLATION TEMPORELLE'',/)')
        ENDIF

!*       5.3   Test geometrie fichiers

        IF ( .NOT.LELAM ) THEN
          CALL CHIEN('CADRE LECTURE   ',NSTTYP,RMUCEN,RLOCEN,RSTRET,
     &     NSMAX,NDGL,NDLON,NLOEN,NMEN,ZGAUSS,NHTYP,NFLEV,
     &     VP00,VALH,VBH,LRPOLE,NQUAD,-1,NDGSA,NDGEN,1.0E-7,
     &     LLEX(1),NULOUT)
          LLPOLE=LRPOLE.AND.NDGSA.LT.0
        ELSE
          CALL CCHIEN('CADRE LECTURE   ',IFILE(1),-1)
          LLPOLE=.FALSE.
          LLEX(1)=.FALSE.
        ENDIF
        IF ( LELAM ) THEN
          INDEX=0
        ELSE
          INDEX=NLOEN(1)
        ENDIF

!*       6.  Elaboration champ climatologique.
!            --------------------------------


!*       6.1   Lecture des champs pour le mois courant

        IF (LLEX(1)) THEN
          WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
          IDEB1=0
          IF (LLPOLE) THEN
            WRITE(NULOUT,FMT='(A)') ' MODEL CONTAINS POLES '
            KDEB2=0
            KFIN=NDGL+1
          ELSE
            WRITE(NULOUT,FMT='(A)') ' MODEL DOES NOT CONTAINS POLES '
            KDEB2=1
            KFIN=NDGL
          ENDIF
        ELSE
          WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
          IDEB1=1
          KDEB2=1
          KFIN=NDGL
        ENDIF
        IF ((LLEX(1).AND..NOT.LLPOLE).OR..NOT.LELAM) THEN
          IINDEX=NLOEN(1)
        ELSE
          IINDEX=0
        ENDIF

        IFIELD=KFIRST-1
        DO JV=1,NVCLIX
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF(CVCLIX(JV).NE.'                ') THEN
            CALL FACILE(IREP,IFILE(1),CVCLIX(JV)(1:4),0,
     &       CVCLIX(JV)(5:),ZRREF(1,JV),.FALSE.)

            DO JGL=KDEB2,KFIN
              DO JLON=1,NLOEN(JGL)
                PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZRREF(INDEX+JLON,JV)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM CLIMATE FILE'',
     &       '' INTO VCLIX '',I2.2,1X,I3.3)') CVCLIX(JV),JV,
     &       NFLDPTP(IFIELD)
          ENDIF
        ENDDO

!*       6.2   Lecture des champs pour le mois le plus proche, si disponible

        IF (ICL.EQ.2) THEN

! Calcul du coefficient d'interpolation

          ID=ABS(IMIL-IJOU)
          IF (IJOU.GT.IMIL) THEN
            IL=ILONMOI(IDATE(2,1))
          ELSE
            IL=ILONMOI(IDATE(2,2))
          ENDIF
          ZRSIL=1./REAL(IL)

          IFIELD=KFIRST-1
          DO JV=1,NVCLIX
            IFIELD=IFIELD+1
            INDEX=IINDEX
            IF(CVCLIX(JV).NE.'                ') THEN
              CALL FACILE(IREP,IFILE(2),CVCLIX(JV)(1:4),0,
     &         CVCLIX(JV)(5:),ZRREF2(1,JV),.FALSE.)

              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOEN(JGL)
                  PFIELD(NSTAGP(JGL)+JLON,IFIELD) = 
     &             (REAL(IL-ID)*PFIELD(NSTAGP(JGL)+JLON,IFIELD) +
     &             REAL(ID)*ZRREF2(INDEX+JLON,JV) )*ZRSIL
                ENDDO
                INDEX=INDEX+NLOEN(JGL)
              ENDDO
              WRITE(NULOUT,'(2X,A,'' READ FROM CLIMATE FILE'',
     &         '' INTO VCLIX '',I2.2,1X,I3.3)') CVCLIX(JV),JV,
     &         NFLDPTP(IFIELD)
            ENDIF
          ENDDO
        ENDIF

!*       6.3   Fermeture des fichiers clim utilises

        DO JF = 1 , ICL
          CALL FAIRME(IREP,IFILE(JF),'UNKNOWN')
        ENDDO
        LCLIM=.TRUE.
        WRITE(NULOUT,'(/,'' FIN LECTURE CLIMATOLOGIES DE SURFACE'',/)')

      ENDIF

      RETURN
      END SUBROUTINE SUGRCLIA
