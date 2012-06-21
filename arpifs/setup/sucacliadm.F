      SUBROUTINE SUCACLIADM(KDEB2,KFIN,KGP,KFIRST,PFIELD)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDGLG    ,NDLON
      USE YOMCST   , ONLY : RDAY
      USE YOMDPHY  , ONLY : NVCLIX
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG
      USE YOMCT0   , ONLY : CNMEXP
      USE YOMPHYDS , ONLY : CVCLIX   ,NFLDPTP
      USE QACLIM   , ONLY : LCLIM
      USE YOMOP    , ONLY : NAGDIO   ,MAXFIELD
      USE YOMMP    , ONLY : MYPROC
      USE YOMRIP   , ONLY : NINDAT

#ifdef DOC

!**** *SUCACLIADM*  - Initialize the clim. gridpoint fields from *FA*
!                      for CANARI        

!     Purpose.
!     --------
!           Initialize the clim. gridpoint fields from *FA*
!            for CANARI by temporal interpolation.

!**   Interface.
!     ----------
!        *CALL* *SUCACLIADM(...)*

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
!        Modified : R. El Khatib 97-12-02 (from SUGRCLIASM)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL,INTENT(OUT) :: PFIELD(NGPTOT,KGP)

      REAL ZFIELDBUF(NGPTOTG)

      INTEGER IDATE(11,2),ILONMOI(12),IFILE(2), IDENT(2)
      REAL ZRREF(NDLON*(NDGLG+2),NVCLIX),ZRREF2(NDLON*(NDGLG+2),NVCLIX)
      LOGICAL LLEX(2)
      CHARACTER*13 CLCLIM(2)

#include "fcttim.h"

!     ------------------------------------------------------------------
!*      1.  INITIALISATIIONS.
!           ----------------

      INUM=0
      IFIELD=KFIRST-1

!*      1.1   Noms et descripteurs de fichier des fichiers clim

      IDENT(1)=17
      IDENT(2)=18
      CLCLIM(1)='ICMSH'//CNMEXP(1:4)//'CLIM'
      CLCLIM(2)='ICMSH'//CNMEXP(1:4)//'CLI2'
      IDATE(2,1)=0
      IDATE(2,2)=0

!*      1.2   Date modele

      IAN=NCCAA(NINDAT)
      IMOI=NMM(NINDAT)
      IJOU=NDD(NINDAT)

!*      1.3   Longueur des mois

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

!*      1.4   Les annees bissextiles et le passage a l'an 2000 sont prevus

      IF (MOD(IAN,4).EQ.0) ILONMOI(2)=29
      IF (MOD(IAN,100).EQ.0.AND.MOD(IAN,400).NE.0) ILONMOI(2)=28

!*      1.5   On determine le milieu du mois courant pour savoir si on
!              lit le mois precedent ou le mois suivant

      IMIL=(ILONMOI(IMOI)+1)/2
      IF (IJOU.LT.IMIL) THEN
        IMOI2=IMOI-1
      ELSE
        IMOI2=IMOI+1
      ENDIF
      IF (IMOI2.EQ.0) THEN
        IMOI2=12
      ELSEIF (IMOI2.EQ.13) THEN
        IMOI2=1
      ENDIF

!     ------------------------------------------------------------------
!*      2.  TEST FILES PRESENCE AND OPEN.
!           ----------------------------

!*      2.0   Inquire files

      WRITE(NULOUT,'(/,'' DEBUT LECTURE CLIMATOLOGIES DE SURFACE'')')
      WRITE(NULOUT,*) '  DATE DEMANDEE: ',IJOU,' ',IMOI
      INQUIRE(FILE=CLCLIM(1),EXIST=LLEX(1))
      INQUIRE(FILE=CLCLIM(2),EXIST=LLEX(2))

      IF (LLEX(1).OR.LLEX(2)) THEN   ! LLEX(1).OR.LLEX(2)

!   at least one file
        IF (.NOT.LLEX(1).OR..NOT.LLEX(2)) THEN
!            un seul fichier clim present, ce n'est pas fatal.
          IF (.NOT.LLEX(1)) THEN
            WRITE(NULOUT,
     &            '(''   SEUL SECONDE CLIM DE SURFACE PRESENTE'')')
            IDENT(1)=IDENT(2)
          ENDIF
          IF (.NOT.LLEX(2)) THEN
            WRITE(NULOUT,
     &            '(''   SEUL PREMIERE CLIM DE SURFACE PRESENTE'')')
          ENDIF
          ICL=1
        ELSE
!            2 files present
          ICL=2
        ENDIF

!*      2.1   Open files

        DO JF = 1, ICL
          CALL OPENFA(IDENT(JF),IFILE(JF),KDEB2,KFIN,IINDEX,IDATE(1,JF))
        ENDDO

!*      2.2   Test dates

        IF (IDATE(2,1).EQ.IMOI.OR.IDATE(2,2).EQ.IMOI) THEN
          IF (IDATE(2,1).EQ.IMOI .AND. IDATE(2,2).EQ.IMOI2) THEN
            WRITE(NULOUT,
     &         '(''   --> INTERPOLATION TEMPORELLE CLIMATOLOGIES'',/)')
            ICL=2
          ELSEIF (IDATE(2,2).EQ.IMOI .AND. IDATE(2,1).EQ.IMOI2) THEN
!     CLI2 correspond au mois courant et CLIM au mois le plus proche : echange
            IFILEX  =IFILE(1)
            IFILE(1)=IFILE(2)
            IFILE(2)=IFILEX   
            DO J = 1 , 11
              IDATEX    =IDATE(J,1)
              IDATE(J,1)=IDATE(J,2)
              IDATE(J,2)=IDATEX
            ENDDO
            WRITE(NULOUT,
     &            '(''   --> INTERPOLATION TEMPORELLE CLIMATOLOGIES;'',
     &              '' ATTENTION FICHIERS CLIM INVERSES'',/)')

            ICL=2
          ELSE
!             une clim correspond a un bon mois, l'autre est erronee
            IF (IDATE(2,1).NE.IMOI .AND. IDATE(2,1).NE.IMOI2) THEN
              IFILEX  =IFILE(1)
              IFILE(1)=IFILE(2)
              IFILE(2)=IFILEX   
            ENDIF
            WRITE(NULOUT,'(''   --> NO TEMPORAL INTERPOLATION '',/)')
            ICL=1
!             close "second" file
            CALL FAIRME(IREP,IFILE(2),'UNKNOWN')
          ENDIF
          LCLIM=.TRUE.

!*      2.3   Read data and send

          IF (ICL.EQ.1) THEN
!              no interpolation
            DO JV=1,NVCLIX
              IFIELD=IFIELD+1
              INDEX=IINDEX
              IF(CVCLIX(JV).NE.'                ') THEN
                INUM=INUM+1
                IF (INUM.LE.MAXFIELD) THEN
                  IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                    CALL RDGPFA(IFILE(1),CVCLIX(JV),KDEB2,KFIN,INDEX
     &                         ,ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'CLIMATE'
     &                         ,'VCLIX',.TRUE.)           
                    CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                    PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
                  ENDIF
                ELSE 
                  WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
                  CALL ABOR1('SUCACLIADM : ABOR1 CALLED')
                ENDIF
              ENDIF
            ENDDO
          ELSE
!              calcul du coefficient d'interpolation
            ID=ABS(IMIL-IJOU)
            IF (IJOU.GT.IMIL) THEN
              IL=ILONMOI(IDATE(2,1))
            ELSE
              IL=ILONMOI(IDATE(2,2))
            ENDIF
            ZRSIL=1./REAL(IL)

            DO JV=1,NVCLIX
              IFIELD=IFIELD+1
              INDEX=IINDEX
              IF(CVCLIX(JV).NE.'                ') THEN
                INUM=INUM+1
                IF (INUM.LE.MAXFIELD) THEN
                  IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                    CALL FACILE(IREP,IFILE(1),CVCLIX(JV)(1:4),0,
     &                          CVCLIX(JV)(5:),ZRREF (1,JV),.FALSE.)
                    CALL FACILE(IREP,IFILE(2),CVCLIX(JV)(1:4),0,
     &                          CVCLIX(JV)(5:),ZRREF2(1,JV),.FALSE.)
                    IROF=1
                    DO JGL=KDEB2,KFIN
                      DO JLON=1,NLOENG(JGL)
                        ZFIELDBUF(IROF)=
     &                       (REAL(IL-ID)*ZRREF(INDEX+JLON,JV)+
     &                        REAL(ID)*ZRREF2(INDEX+JLON,JV))*ZRSIL
                        IROF=IROF+1
                      ENDDO
                      INDEX=INDEX+NLOENG(JGL)
                    ENDDO
                    WRITE(NULOUT,'(2X,A,'' READ FROM CLIMATE FILE'',
     &                    '' INTO VCLIX '',I2.2,1X,I3.3)')
     &                    CVCLIX(JV),JV,NFLDPTP(IFIELD)
                    CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                    PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
                  ENDIF
                ELSE
                  WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
                  CALL ABOR1('SUCACLIADM : ABOR1 CALLED')
                ENDIF
              ENDIF
            ENDDO
          ENDIF

        ELSE

!           aucune clim ne correspond au mois courant => send null arrays
          WRITE(NULOUT,
     &          '(''   CLIM NON VALABLE --> PAS DE RAPPEL CLIM'',/)')
          DO JV=1,NVCLIX
            IFIELD=IFIELD+1
            IF(CVCLIX(JV).NE.'                ') THEN
              INUM=INUM+1
              IF (INUM.LE.MAXFIELD) THEN
                IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                  ZFIELDBUF(:)=0.
                  CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                  PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
                ENDIF
              ELSE
                WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
                CALL ABOR1('SUCACLIADM : ABOR1 CALLED')
              ENDIF
            ENDIF
          ENDDO
          ICL=0
          LCLIM=.FALSE.

        ENDIF   !  IDATE(2,1).EQ.IMOI.OR.IDATE(2,2).EQ.IMOI

!     ------------------------------------------------------------------
!*      3.  CLOSE FILE(S).
!           -------------

        DO JF=1,ICL
          CALL FAIRME(IREP,IFILE(JF),'UNKNOWN')
        ENDDO
        WRITE(NULOUT,'('' FIN LECTURE CLIMATOLOGIES DE SURFACE'',/)')

!     ------------------------------------------------------------------
!*      4.  RECEIVE FIELDS.
!           --------------

        INUM=0
        IFIELD=KFIRST-1
        DO JV=1,NVCLIX
          IFIELD=IFIELD+1
          IF(CVCLIX(JV).NE.'                ') THEN
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD) THEN
              IF (NAGDIO(1,INUM).NE.MYPROC) THEN
                CALL DISGRID(INUM,1,NGPTOT,PFIELD(1,IFIELD))
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
              CALL ABOR1('SUCACLIADM : ABOR1 CALLED')
            ENDIF
          ENDIF
        ENDDO

      ELSE

!   pas de fichier clim present
        WRITE(NULOUT,'(''   ATTENTION: PAS DE CLIM DE SURFACE !!!'',/)')
        ICL=0
        LCLIM=.FALSE.

      ENDIF   ! LLEX(1).OR.LLEX(2)

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUCACLIADM
