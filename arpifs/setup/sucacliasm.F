      SUBROUTINE SUCACLIASM(KDEB2,KFIN,KGP,KFIRST,PFIELD)


      USE YOMLUN   , ONLY : NULOUT   ,NULCL1   ,NULCL2
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVG   ,NSMAX
      USE YOMCST   , ONLY : RDAY
      USE YOMDPHY  , ONLY : NVCLIX
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,NBDYSZ   ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LELAM
      USE YOMRIP   , ONLY : NINDAT
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMPHYDS , ONLY : CVCLIX   ,NFLDPTP
      USE YOMMCC   , ONLY : LMCC01
      USE QACLIM   , ONLY : LCLIM

#ifdef DOC

!**** *SUCACLIASM*  - Initialize the clim. gridpoint fields from *FA*
!                       for CANARI        

!     Purpose.
!     --------
!           Initialize the clim. gridpoint fields from *FA*
!            for CANARI by temporal interpolation.

!**   Interface.
!     ----------
!        *CALL* *SUCACLIASM(...)*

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
!        Modified : R. El Khatib 97-12-02 from SUGRCLIASM)
!        Modified 98-08-10 by K. YESSAD: 
!         - removal of LRPOLE option.
!           * removal of LRPOLE in YOMCT0.
!           * removal of LRPOLE in 'CALL CHIEN'.
!           * one can read files with or without poles, but only the
!             non polar values are stored in PFIELD.
!           * ZRREF and ZRREF2 can contain or not poles according to LLFICP.
!         - minor cleanings (use sequence of exclusive IF conditions to 
!           test the climatologies present, use a new variable LLFICP
!           to test the presence of poles in clim files).
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PFIELD(NBDYSZ,KGP)
      REAL ZGEMU(NDGSA:NDGEN)
      INTEGER IDATEF(11)
      CHARACTER*16 CLIDEN,CLLEC
      CHARACTER*200 CLFN
      CHARACTER*2 CLMONTH(2)

      INTEGER IDATE(11,2),ILONMOI(12),IFILE(2)
      REAL ZGAUSS(NDGL+2)
      REAL ZRREF(NDLON*(NDGL+2),NVCLIX),ZRREF2(NDLON*(NDGL+2),NVCLIX)
      LOGICAL LLEX(2),LLFICP
      CHARACTER*13 CLCLIM(2),CLCLIMX

#include "fcttim.h"

!     ------------------------------------------------------------------
!*       1.    OPEN AND CHECK FILE.
!              -------------------

!*       1.1   Initialisations

!     Noms et descripteurs de fichier des fichiers clim

      ICL=2
      IFILE(1)=NULCL1
      IFILE(2)=NULCL2
      CLCLIM(1)='ICMSH'//CNMEXP(1:4)//'CLIM'
      CLCLIM(2)='ICMSH'//CNMEXP(1:4)//'CLI2'
      IDATE(2,1)=0
      IDATE(2,2)=0

!     Date modele

      IAN=NCCAA(NINDAT)
      IMOI=NMM(NINDAT)
      IJOU=NDD(NINDAT)

!     Longueur des mois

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

!     Les annees bissextiles et le passage a l'an 2000 sont prevus

      IF (MOD(IAN,4).EQ.0) ILONMOI(2)=29
      IF (MOD(IAN,100).EQ.0.AND.MOD(IAN,400).NE.0) ILONMOI(2)=28

!     On determine le milieu du mois courant pour savoir si on
!     lit le mois precedent ou le mois suivant

      IMIL=(ILONMOI(IMOI)+1)/2
      IF (IJOU.LT.IMIL) THEN
        IMOI2=IMOI-1
      ELSE
        IMOI2=IMOI+1
      ENDIF
      IF (IMOI2.EQ.0) IMOI2=12
      IF (IMOI2.EQ.13) IMOI2=1

!*       1.2   Test presence fichiers

      WRITE(NULOUT,'(/,'' DEBUT LECTURE CLIMATOLOGIES DE SURFACE'')')
      INQUIRE(FILE=CLCLIM(1),EXIST=LLEX(1))
      INQUIRE(FILE=CLCLIM(2),EXIST=LLEX(2))

!     Pas de fichier clim present -> return
!     Un seul fichier clim present, ce n'est pas fatal -> ICL corrige a 1.

      IF (.NOT.LLEX(1).AND..NOT.LLEX(2)) THEN
        WRITE(NULOUT,'(''   ATTENTION: PAS DE CLIM DE SURFACE !!!'',/)')
        LCLIM=.FALSE.
        RETURN
      ELSEIF (.NOT.LLEX(1).AND.LLEX(2)) THEN
        WRITE(NULOUT,'(''   SEUL SECONDE CLIM DE SURFACE PRESENTE'')')
        IFILE(1)=IFILE(2)
        CLCLIM(1)=CLCLIM(2)
        ICL=1
      ELSEIF (LLEX(1).AND..NOT.LLEX(2)) THEN
        WRITE(NULOUT,'(''   SEUL PREMIERE CLIM DE SURFACE PRESENTE'')')
        ICL=1
      ENDIF

!*       1.3   Test date fichiers

      WRITE(NULOUT,*) '  DATE DEMANDEE: ',IJOU,' ',IMOI

      DO JF = 1, ICL
        CALL FAITOU(IREP,IFILE(JF),.TRUE.,CLCLIM(JF),'UNKNOWN',.TRUE.,
     &              .FALSE.,0,INMAX,INMAX,'CADRE LECTURE   ')
        CALL FADIES(IREP,IFILE(JF),IDATE(1,JF))
        WRITE(NULOUT,*) '   MOIS LU: ',IDATE(2,JF)
      ENDDO

!     Aucune clim ne correspond au mois courant

      IF (IDATE(2,1).NE.IMOI .AND. IDATE(2,2).NE.IMOI) THEN
        WRITE(NULOUT,
     &         '(''   CLIM NON VALABLE --> PAS DE RAPPEL CLIM'',/)')
        LCLIM=.FALSE.
        DO JF = 1, ICL
          CALL FAIRME(IREP,IFILE(JF),'UNKNOWN')
        ENDDO
        RETURN
      ENDIF

!     CLIM correspond au mois courant et CLI2 au mois le plus proche : OK

      IF (IDATE(2,1).EQ.IMOI .AND. IDATE(2,2).EQ.IMOI2) THEN
        WRITE(NULOUT,
     &         '(''  --> INTERPOLATION TEMPORELLE CLIMATOLOGIES'',/)')

!     CLI2 correspond au mois courant et CLIM au mois le plus proche : echange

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
        WRITE(NULOUT,'(''  --> INTERPOLATION TEMPORELLE CLIMATOLOGIES;''
     &                ,'' ATTENTION FICHIERS CLIM INVERSES'',/)')

!     Une clim correspond a un bon mois, l'autre est erronee

      ELSE
        IF (IDATE(2,1).NE.IMOI .AND. IDATE(2,1).NE.IMOI2) THEN
          IFILEX  =IFILE(1)
          IFILE(1)=IFILE(2)
          IFILE(2)=IFILEX   
          CLCLIM(1)=CLCLIM(2)
        ENDIF
        IF (ICL.EQ.2) CALL FAIRME(IREP,IFILE(2),'UNKNOWN')
        ICL=1
        WRITE(NULOUT,'(''  --> PAS D INTERPOLATION TEMPORELLE'',/)')
      ENDIF

!*       1.4   Test geometrie fichiers

      IF ( .NOT.LELAM ) THEN
        CALL CHIEN('CADRE LECTURE   ',NSTTYP,RMUCEN,RLOCEN,RSTRET,
     &             NSMAX,NDGL,NDLON,NLOEN,NMEN,ZGAUSS,NHTYP,NFLEVG,
     &             VP00,VALH,VBH,NQUAD,-1,NDGSA,NDGEN,1.0E-7,
     &             LLFICP,NULOUT)
      ELSE
        CALL CCHIEN('CADRE LECTURE   ',IFILE(1),-1)
        LLFICP=.FALSE.
      ENDIF

!     ------------------------------------------------------------------
!*       2.  ELABORATION CHAMP CLIMATOLOGIQUE.
!            --------------------------------

!*       2.1   Lecture des champs pour le mois courant

      IF (LLFICP) THEN
        WRITE(NULOUT,FMT='(A)') '  FILE CONTAINS POLES '
      ELSE
        WRITE(NULOUT,FMT='(A)') '  FILE DOES NOT CONTAIN POLES '
      ENDIF
      KDEB2=1
      KFIN=NDGL

      IF (LLFICP) THEN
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
     &                CVCLIX(JV)(5:),ZRREF(1,JV),.FALSE.)

          DO JGL=KDEB2,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZRREF(INDEX+JLON,JV)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM CLIMATE FILE'',
     &          '' INTO VCLIX '',I2.2,1X,I3.3)') CVCLIX(JV),JV,
     &          NFLDPTP(IFIELD)
        ENDIF
      ENDDO

!*       2.2   Lecture des champs pour le mois le plus proche, si disponible

      IF (ICL.EQ.2) THEN

!       Calcul du coefficient d'interpolation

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
     &                  CVCLIX(JV)(5:),ZRREF2(1,JV),.FALSE.)

            DO JGL=KDEB2,KFIN
              DO JLON=1,NLOEN(JGL)
                PFIELD(NSTAGP(JGL)+JLON,IFIELD) = 
     &             (REAL(IL-ID)*PFIELD(NSTAGP(JGL)+JLON,IFIELD) +
     &                 REAL(ID)*ZRREF2(INDEX+JLON,JV) )*ZRSIL
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM CLIMATE FILE'',
     &            '' INTO VCLIX '',I2.2,1X,I3.3)') CVCLIX(JV),JV,
     &            NFLDPTP(IFIELD)
          ENDIF
        ENDDO
      ENDIF

!*       2.3   Fermeture des fichiers clim utilises

      DO JF = 1 , ICL
        CALL FAIRME(IREP,IFILE(JF),'UNKNOWN')
      ENDDO
      LCLIM=.TRUE.
      WRITE(NULOUT,'('' FIN LECTURE CLIMATOLOGIES DE SURFACE'',/)')

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUCACLIASM
