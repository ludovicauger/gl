      SUBROUTINE SUGRCFUSM(KFILE)

!**** *SUGRCFUSM*  - Initialize the cumulative fluxes from *FA*

!     Purpose.
!     --------
!           Initialize the cumulative fluxes fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRCFUSM(....*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------           KFILE = 0 the CFNISH file is read
!                                     KFILE = 1 the CFNGSH file is read
!                                     KFILE = 2 the CFNRF  file is read
!                                     KFILE = 5 the CFNPL  file is read
!                                     KFILE = 6 the ICMFL  file is read

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        CHIEN  - test
!        FACILE,FATALE,FACIES,FAITOUT,FALSIF - read,test ARPEGE file
!        SC2RDG,SC3WRG - read, write buffer

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        AUDOIN J-MARC *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : AUDOIN J-MARC
!        Modified : 95-11-15 R. El Khatib (KFILE=6)
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NINIGG   ,
     &            NFGISH   ,NPPPSH   ,NULUSR1  ,NULERR
      USE YOMCFU   , ONLY : NFRRC    ,NFDCFU   ,LSTRD    ,LSTRC    ,
     &            LSTRT    ,LFPLC    ,LFPLS    ,LFR      ,LNEB     ,
     &            LAMIP    ,LRAYS    ,LNEBTT   ,LFSF     ,LFSOIL   ,
     &            LNEBPAR  ,LTSTRD   ,LTSTRC   ,LTSTRT   ,LTFPLC   ,
     &            LTFPLS   ,LTFR     ,LTNEB
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NFLEVG   ,NPROMA   ,NSMAX
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,
     &            RSTRET   ,VP00
      USE YOMCT0   , ONLY : CNMEXP   ,NCONF    ,NQUAD    ,LIOCFU   ,
     &            LRPOLE   ,LELAM    ,LRPLANE
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMOP    , ONLY : CFNGG    ,CFNISH   ,CFNPL    ,CFNRF    ,
     &            CFNGSH
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMPHY   , ONLY : LNEIGE   ,LOZONE   ,LSOLV
      USE YOMSTA   , ONLY : STPRE
      USE YOMCST   , ONLY : RDAY
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMIOS   , ONLY : NIOCFU   ,NBLIOCF  ,NIOBFCF  ,NPCKFCF  ,
     &            NEXPBCF
      USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
      USE YOMDIF   , ONLY : CFIELD   ,CXREF
      USE YOMGC    , ONLY : GM

      IMPLICIT LOGICAL (L)

!JL
      REAL ZGFU(NPROMA,NFDCFU)
!JL
!JL   POINTER (IGFU,GFU)
      REAL ZREAL(NDLON*(NDGL+2))
      REAL ZFIELD(0:NDLSM,NFDCFU,NDGSA:NDGEN)
      INTEGER IFLDPT(NFDCFU)
      REAL ZGEMU(NDGSA:NDGEN)
      INTEGER IDATEF(11)
      CHARACTER*16 CLIDEN,CLLEC
      CHARACTER*16 CLPAS
      CHARACTER*13 CLFNCF

#include "fcttim.h"

      INTERFACE
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    OPEN AND CHECK FILE.
!              --------------------

!*       1.1   OPEN FILE.

      CLLEC='CADRE LECTURE   '
      IF (KFILE.NE.5) THEN
        WRITE(UNIT=NULOUT,FMT='(A)')
     &   ' CUMULATED FLUXES TO BE READ FROM FILE  '
      ELSE
        WRITE(UNIT=NULOUT,FMT='(A)')
     &   ' POST-PROCESSED CUMULATED FLUXES TO BE READ FROM FILE  '
      ENDIF

      IF (KFILE.EQ.0) THEN
        IUNTIN = NINISH
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CFNISH,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)
      ELSEIF (KFILE.EQ.1) THEN
        IUNTIN = NINMSH
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CFNGSH,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)
      ELSEIF (KFILE.EQ.2) THEN
        IUNTIN = NFGISH
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CFNRF,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)
      ELSEIF (KFILE.EQ.4) THEN
        IUNTIN = NINIGG
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CFNGG,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)
      ELSEIF (KFILE.EQ.5) THEN
        IUNTIN = NPPPSH
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CFNPL,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)
      ELSEIF (KFILE.EQ.6) THEN
        IUNTIN = NULUSR1
        CLFNCF = 'ICMFL'//CNMEXP(1:4)//'INIT'
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNCF,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)
      ELSE
        WRITE(*,'('' INVALID ARGUMENT TO SUGRCFUSM, KFILE='',I6)')KFILE
        CALL ABOR1('SUGRCFUSM: ABOR1 CALLED')
      ENDIF

      CALL LFIMST(IREP,IUNTIN,.FALSE.)
      IF (LRFILAF) THEN
        CALL LFILAF(IREP,IUNTIN,.FALSE.)
      ENDIF

!*    1.2   READ AND TEST SOME FIELD

      ZEPS=EPSILON(1.)*10000.
      IF (.NOT.LELAM) THEN
        CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGL,
     &   NDLON,NLOEN,NMEN,ZGEMU,NHTYP,NFLEVG,VP00,VALH,VBH,
     &   LRPOLE,NQUAD,0,NDGSA,NDGEN,ZEPS,LLFICP,NULOUT)
        LLPOLE=LRPOLE.AND.NDGSA.LT.0
      ELSE
        CALL CCHIEN (CLLEC,IUNTIN,0)
        LLPOLE=.FALSE.
        LLFICP=.FALSE.
      ENDIF

!*    1.3   READ AND TEST FILE IDENT AND DATE

      CALL FADIES(IREP,IUNTIN,IDATEF)
      CALL FALSIF(IREP,IUNTIN,CLIDEN)
      IMOI=NMM(NINDAT)
      IF (CLIDEN(1:3).EQ.'CLI') THEN
        WRITE(NULOUT,*)
     &   ' YOU READ CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
        WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
        IF (IDATEF(2).NE.IMOI) THEN
          WRITE(NULOUT,*)
     &     ' DIFFERENCE OF DATE BETWEEN FILE AND MODEL'
          CALL ABOR1('SUGRCFUSM: ABOR1 CALLED')
        ENDIF
      ELSE
        WRITE(NULOUT,*) 'YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &   IDATEF(2),' ',IDATEF(1)
        WRITE(NULOUT,*) ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)
        IF (IDATEF(6).EQ.1) THEN
          WRITE(NULOUT,*) ' ECHEANCE EN HEURE : ',IDATEF(7)
        ELSEIF (IDATEF(6).EQ.2) THEN
          WRITE(NULOUT,*) ' ECHEANCE EN JOUR : ',IDATEF(7)
          IDATEF(7)=IDATEF(7)*24
          WRITE(NULOUT,*) ' SOIT EN HEURE : ',IDATEF(7)
        ELSE
          WRITE(NULOUT,*) ' VALEUR NON ADMISE POUR IDATEF(6) : ',
     &     IDATEF(6)
          CALL ABOR1('SUGRCFUSM: ABOR1 CALLED')
        ENDIF
        IAN=NCCAA(NINDAT)
        IJOUR=NDD(NINDAT)
        WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IJOUR,' ',
     &   IMOI,' ',IAN
        WRITE(NULOUT,*) ' SECONDS IN THE DAY :',NSSSSS
        WRITE(NULOUT,*) ' IN HOUR         :',NCTH(NSSSSS)
        ISSS=IDATEF(7)*3600+IDATEF(4)*3600+IDATEF(5)*60
        ZFTIME=RTIME(IDATEF(1),IDATEF(2),IDATEF(3),ISSS          )
        ZMTIME=RTIME(IAN      ,IMOI     ,IJOUR    ,NSSSSS        )
        IF (ZMTIME.GT.ZFTIME+1800..OR.ZMTIME.LE.ZFTIME-1800.) THEN
          WRITE(NULOUT,*) ' DATE INCOHERENCE BETWEEN FILE AND MODEL'
          CALL ABOR1('SUGRCFUSM: ABOR1 CALLED')
        ENDIF
      ENDIF
      IF (NCONF.EQ.701) THEN
        IF (CLIDEN(1:3).EQ.'CLI') THEN
          NTYPGU=2
        ELSEIF (CLIDEN(1:3).EQ.'ARP') THEN
          NTYPGU=3
        ELSEIF (CLIDEN(1:3).EQ.'EME') THEN
          NTYPGU=4
        ELSEIF (CLIDEN(1:3).EQ.'CEP') THEN
          NTYPGU=5
        ELSE
          NTYPGU=1
          WRITE(UNIT=NULOUT,FMT='(A45,A16)')
     &     ' TYPE D IDENTIFICATEUR NON PREVU : CLIDEN  : ',
     &     CLIDEN
        ENDIF
        NDATGU=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)
        NRESGU=IDATEF(4)*100+IDATEF(5)
        IF (IDATEF(9).EQ.10.OR.IDATEF(9).EQ.0) THEN
          IF (IDATEF(7).EQ.0) THEN
            WRITE(UNIT=NULOUT,FMT='(A45)')
     &       ' LE GUESS EST UNE ANALYSE NON INITIALISEE    '
            NECHGU=0
          ELSE
            NECHGU=IDATEF(7)
          ENDIF
        ELSEIF (IDATEF(9).EQ.1) THEN
          IF (IDATEF(7).NE.0) THEN
            WRITE(UNIT=NULOUT,FMT='(A45)')
     &       ' INCOHERENCE ON A UNE ANALYSE                '
            CALL ABOR1('SUGRCFUSM: ABOR1 CALLED')
          ENDIF
          WRITE(UNIT=NULOUT,FMT='(A45)')
     &     ' LE GUESS EST UNE ANALYSE INITIALISEE        '
          NECHGU=0
        ELSE
          CALL ABOR1('SUGRCFUSM: ABOR1 CALLED')
        ENDIF
      ENDIF
      IF (LLFICP) THEN
        WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
        IDEB1=0
        IF (LLPOLE) THEN
          WRITE(NULOUT,FMT='(A)') ' MODEL CONTAINS POLES '
          IDEB2=0
          IFIN=NDGL+1
        ELSE
          WRITE(NULOUT,FMT='(A)') ' MODEL DOES NOT CONTAINS POLES '
          IDEB2=1
          IFIN=NDGL
        ENDIF
      ELSE
        WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
        IDEB1=1
        IDEB2=1
        IFIN=NDGL
      ENDIF
      IF (LLFICP.AND..NOT.LLPOLE ) THEN
        IINDEX=NLOEN(1)
      ELSE
        IINDEX=0
      ENDIF

!     ------------------------------------------------------------------

!        3.    READ IN CUMULATIVE FIELDS.
!              --------------------------


!*       3.1   PREPARATIONS
!              ------------

! LAST LAYER PRESSURE SUPERIOR TO 850 HPA, 550 HPA
      CALL SEAPRE(85000.,INF850,STPRE,NFLEVG)
      CALL SEAPRE(55000.,INF550,STPRE,NFLEVG)
! INTERLAYER CLOSEST TO 850 HPA, 550 HPA
      INF850=INF850-1
      INF550=INF550-1


!     TRAITEMENT DES ERREURS FATALES EVITANT UN PLANTAGE
!     DU PROGRAMME EN L'ABSENCE D'UN CHAMP SOL

      LLERFA=.FALSE.
      CALL FATALE (IREP,IUNTIN,LLERFA)


!*       3.2   READ GRAVITY WAVE DRAG MOMENTUM FLUX

      IFIELD=0
      IF(LSTRD) THEN
        IF(LTSTRD)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTSTRD)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(1)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(1),IJLEV,CFIELD(1),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(1)//CFIELD(1)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(1),CFIELD(1)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
              IF (LRPLANE) THEN
                ZFIELD(JLON,IFIELD,JGL)=ZFIELD(JLON,IFIELD,JGL)
     &           /GM(JLON+NSTAGP(JGL))
              ENDIF
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO

        DO JLEV=0,INFLEV
          IF(LTSTRD)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(2)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(2),IJLEV,CFIELD(2),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(2)//CFIELD(2)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(2),CFIELD(2)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
              IF (LRPLANE) THEN
                ZFIELD(JLON,IFIELD,JGL)=ZFIELD(JLON,IFIELD,JGL)
     &           /GM(JLON+NSTAGP(JGL))
              ENDIF
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
      ENDIF

!*       3.3   READ CONVECTIVE  Q,CPT,MOMENTUM FLUXES
      IF(LSTRC) THEN
        IF(LTSTRC)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTSTRC)THEN
            IJLEV1=JLEV
          ELSE
            IJLEV1=INF550
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(3),IJLEV1,CFIELD(3),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(3)//CFIELD(3)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(3),CFIELD(3)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
              IF (LRPLANE) THEN
                ZFIELD(JLON,IFIELD,JGL)=ZFIELD(JLON,IFIELD,JGL)
     &           /GM(JLON+NSTAGP(JGL))
              ENDIF
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
        DO JLEV=0,INFLEV
          IF(LTSTRC)THEN
            IJLEV1=JLEV
          ELSE
            IJLEV1=INF550
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(4),IJLEV1,CFIELD(4),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(4)//CFIELD(4)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(4),CFIELD(4)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
              IF (LRPLANE) THEN
                ZFIELD(JLON,IFIELD,JGL)=ZFIELD(JLON,IFIELD,JGL)
     &           /GM(JLON+NSTAGP(JGL))
              ENDIF
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
        DO JLEV=0,INFLEV
          IF(LTSTRC)THEN
            IJLEV2=JLEV
          ELSE
            IJLEV2=INF850
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(5),IJLEV2,CFIELD(5),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(5)//CFIELD(5)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(5),CFIELD(5)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
        DO JLEV=0,INFLEV
          IF(LTSTRC)THEN
            IJLEV2=JLEV
          ELSE
            IJLEV2=INF850
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(6),IJLEV2,CFIELD(6),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(6)//CFIELD(6)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(6),CFIELD(6)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
      ENDIF

!*       3.5   TURBULENT   Q,CPT,MOMENTUM FLUXES
      IF(LFSF.OR.LSTRT) THEN
        IF(LTSTRT)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTSTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(7)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(7),IJLEV,CFIELD(7),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(7)//CFIELD(7)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(7),CFIELD(7)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
              IF (LRPLANE) THEN
                ZFIELD(JLON,IFIELD,JGL)=ZFIELD(JLON,IFIELD,JGL)
     &           /GM(JLON+NSTAGP(JGL))
              ENDIF
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
        DO JLEV=0,INFLEV
          IF(LTSTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(8)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(8),IJLEV,CFIELD(8),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(8)//CFIELD(8)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(8),CFIELD(8)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
              IF (LRPLANE) THEN
                ZFIELD(JLON,IFIELD,JGL)=ZFIELD(JLON,IFIELD,JGL)
     &           /GM(JLON+NSTAGP(JGL))
              ENDIF
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
      ENDIF
      IF(LSTRT) THEN
        IF(LTSTRT)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTSTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(9)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(9),IJLEV,CFIELD(9),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(9)//CFIELD(9)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(9),CFIELD(9)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
        DO JLEV=0,INFLEV
          IF(LTSTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(10)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(10),IJLEV,CFIELD(10),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(10)//CFIELD(10)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(10),CFIELD(10)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
      ENDIF

!*       3.7   CONVECTIVE PRECIPITATIONS
      IF(LFPLC) THEN
        IF(LTFPLC)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTFPLC)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(11)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(11),IJLEV,CFIELD(11),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(11)//CFIELD(11)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(11),CFIELD(11)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
        IF(LNEIGE) THEN
          DO JLEV=0,INFLEV
            IF(LTFPLC)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
              CXREF(13)='SURF'
            ENDIF
            IFIELD=IFIELD+1
            INDEX=IINDEX
            CALL FACILE(IREP,IUNTIN,CXREF(13),IJLEV,CFIELD(13),
     &      ZREAL,.FALSE.)
            IF(IREP.EQ.-89) THEN
              ZREAL=0.0
              WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
              WRITE(NULOUT,*) 'NO READ ......'//CXREF(13)//CFIELD(13)
            ELSE
              WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(13),CFIELD(13)
            ENDIF
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOEN(JGL)
                ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
          ENDDO
        ENDIF
      ENDIF


!*       3.8   STRATIFORM PRECIP
      IF(LFPLS) THEN
        IF(LTFPLS)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTFPLS)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(12)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(12),IJLEV,CFIELD(12),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(12)//CFIELD(12)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(12),CFIELD(12)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
        IF(LNEIGE) THEN
          DO JLEV=0,INFLEV
            IF(LTFPLS)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
              CXREF(14)='SURF'
            ENDIF
            IFIELD=IFIELD+1
            INDEX=IINDEX
            CALL FACILE(IREP,IUNTIN,CXREF(14),IJLEV,CFIELD(14),
     &      ZREAL,.FALSE.)
            IF(IREP.EQ.-89) THEN
              ZREAL=0.0
              WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
              WRITE(NULOUT,*) 'NO READ ......'//CXREF(14)//CFIELD(14)
            ELSE
              WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(14),CFIELD(14)
            ENDIF
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOEN(JGL)
                ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*       3.9   RADIATION FLUXES
      IF(LFR) THEN
        IF(LTFR)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTFR)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG*JLEV
            IF (IJLEV.EQ.  0  ) CXREF(15)='SOMM'
            IF (IJLEV.EQ.NFLEVG) CXREF(15)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(15),IJLEV,CFIELD(15),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(15)//CFIELD(15)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(15),CFIELD(15)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
        DO JLEV=0,INFLEV
          IF(LTFR)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG*JLEV
            IF (IJLEV.EQ.  0  ) CXREF(16)='SOMM'
            IF (IJLEV.EQ.NFLEVG) CXREF(16)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(16),IJLEV,CFIELD(16),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(16)//CFIELD(16)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(16),CFIELD(16)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
      ENDIF

!*       4.0   CLOUDINESS
      IF(LNEB) THEN
        IF(LTNEB)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        DO JLEV=1,INFLEV
          IF(LTNEB)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=INF550
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(17),IJLEV,CFIELD(17),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(17)//CFIELD(17)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(17),CFIELD(17)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
      ENDIF
      IF(LNEBTT)THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(18),0,CFIELD(18),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(18)//CFIELD(18)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(18),CFIELD(18)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF
      IF(LFSF)THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(34),0,CFIELD(34),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(34)//CFIELD(34)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(34),CFIELD(34)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(35),0,CFIELD(35),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(35)//CFIELD(35)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(35),CFIELD(35)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(36),0,CFIELD(36),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(36)//CFIELD(36)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(36),CFIELD(36)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(37),0,CFIELD(37),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(37)//CFIELD(37)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(37),CFIELD(37)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF
      IF (LFSOIL) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(84),0,CFIELD(84),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(84)//CFIELD(84)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(84),CFIELD(84)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(85),0,CFIELD(85),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(85)//CFIELD(85)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(85),CFIELD(85)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(86),0,CFIELD(86),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(86)//CFIELD(86)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(86),CFIELD(86)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(87),0,CFIELD(87),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(87)//CFIELD(87)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(87),CFIELD(87)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(88),0,CFIELD(88),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(88)//CFIELD(88)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(88),CFIELD(88)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IF (LSOLV) THEN
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(89),0,CFIELD(89),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(89)//CFIELD(89)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(89),CFIELD(89)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO

          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(90),0,CFIELD(90),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(90)//CFIELD(90)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(90),CFIELD(90)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO

          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(91),0,CFIELD(91),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(91)//CFIELD(91)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(91),CFIELD(91)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDIF
      ENDIF

      IF(LFSF.OR.LAMIP)THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(25),0,CFIELD(25),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(25)//CFIELD(25)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(25),CFIELD(25)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

!*       4.4   AMIP OUTPUT
      IF(LAMIP) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(19),0,CFIELD(19),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(19)//CFIELD(19)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(19),CFIELD(19)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(20),0,CFIELD(20),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(20)//CFIELD(20)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(20),CFIELD(20)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(21),0,CFIELD(21),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(21)//CFIELD(21)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(21),CFIELD(21)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IF(LOZONE) THEN
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(22),0,CFIELD(22),
     &     ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(22)//CFIELD(22)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(22),CFIELD(22)
          ENDIF
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDIF

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(23),0,CFIELD(23),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(23)//CFIELD(23)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(23),CFIELD(23)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(24),0,CFIELD(24),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(24)//CFIELD(24)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(24),CFIELD(24)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(26),IJLEV,CFIELD(26),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(26)//CFIELD(26)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(26),CFIELD(26)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(27),0,CFIELD(27),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(27)//CFIELD(27)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(27),CFIELD(27)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(38),0,CFIELD(38),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(38)//CFIELD(38)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(38),CFIELD(38)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(39),0,CFIELD(39),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(39)//CFIELD(39)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(39),CFIELD(39)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

      ENDIF
      IF(NFRRC.NE.0) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(28),0,CFIELD(28),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(28)//CFIELD(28)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(28),CFIELD(28)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(28),NFLEVG,CFIELD(28),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(28)//CFIELD(28)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(28),CFIELD(28)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(29),0,CFIELD(29),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(29)//CFIELD(29)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(29),CFIELD(29)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(29),NFLEVG,CFIELD(29),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(29)//CFIELD(29)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(29),CFIELD(29)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

      ENDIF
      IF(LRAYS) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(30),0,CFIELD(30),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(30)//CFIELD(30)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(30),CFIELD(30)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(31),0,CFIELD(31),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(31)//CFIELD(31)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(31),CFIELD(31)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(32),0,CFIELD(32),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(32)//CFIELD(32)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(32),CFIELD(32)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(33),0,CFIELD(33),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(33)//CFIELD(33)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(33),CFIELD(33)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

      IF(LNEBPAR) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(40),0,CFIELD(40),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(40)//CFIELD(40)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(40),CFIELD(40)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(41),0,CFIELD(41),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(41)//CFIELD(41)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(41),CFIELD(41)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(42),0,CFIELD(42),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(42)//CFIELD(42)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(42),CFIELD(42)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(43),0,CFIELD(43),
     &   ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'CUMULATIVE FLUX NO READ '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(43)//CFIELD(43)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(43),CFIELD(43)
        ENDIF
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

      PRINT * , ' NOMBRE DE CHAMPS ',IFIELD

!     ----------------------------------------------------------------

!        5.    EXTENSIONS.
!              ----------


!*       5.1   MERIDINAL EXTENSION

      DO JGL=IDEB2,IFIN
        ZFIELD(0,1:IFIELD,JGL)=ZFIELD(NLOEN(JGL),1:IFIELD,JGL)
        ZFIELD(NLOEN(JGL)+1,1:IFIELD,JGL)=ZFIELD(1,1:IFIELD,JGL)
        ZFIELD(NLOEN(JGL)+2,1:IFIELD,JGL)=ZFIELD(2,1:IFIELD,JGL)
      ENDDO

!*       5.2   COMPUTE POLE POINTS AS MEAN OF NEAREST ROW
      IF(IDEB2.EQ.1.AND.LLPOLE) THEN
        DO JF=1,IFIELD
          ZNP=0.0
          ZSP=0.0
          DO JLON=1,NLOEN(1)
            ZNP=ZNP+ZFIELD(JLON,JF,1)/NLOEN(1)
            ZSP=ZSP+ZFIELD(JLON,JF,NDGL)/NLOEN(1)
          ENDDO
          DO JLON=0,NLOEN(1)+2
            ZFIELD(JLON,JF,0)=ZNP
            ZFIELD(JLON,JF,NDGL+1)=ZSP
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!        6.    WRITE WORKFILE.
!              ---------------

      IF(LIOCFU) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOCFU,NIOBFCF,ZDUM
     &   ,ZDUM,NBLIOCF)
        CALL MIOSREC(NIOCFU,IREADS,0,IMAXRECS,0,0)
      ENDIF

      DO JF=1,NFDCFU
        IFLDPT(JF)=JF
      ENDDO

      DO JJPCT=NDGSA,NSLBR
        IF(NSLBCT(3,JJPCT).EQ.1) THEN

!*    6.1   ALLOCATE SPACE

          IPCT=JJPCT
!JL
!JL   * * *   Allocation not necessary with Fortran 90 * * *
!Jl   IGPTSK=1
!JL   LLREAD=.FALSE.
!JL   CALL SC2RDG(NPROMA,IPCT,NFDCFU,IGFU,IGPTSK,NIOCFU,
!JL  S 'CFU',GFUBUF,NLENGFUB,NSTAGFUB(IPCT),LLREAD,LIOCFU,
!JL  S    IST,IEND,NPCKFCF,NEXPBCF)

!*       6.2   FILL BUFFER
          DO JROF=1,NPROMA
            DO JGP= 1,NFDCFU
              ZGFU(JROF,JGP)=0.
            ENDDO
          ENDDO
          IGL1=NSLBCT(1,IPCT)
          IGL2=NSLBCT(2,IPCT)
          IF(LLPOLE) THEN
            IGLST=MAX(0,IGL1)
            IGLEN=MIN(NDGL+1,IGL2)
          ELSE
            IGLST=MAX(1,IGL1)
            IGLEN=MIN(NDGL,IGL2)
          ENDIF
          DO JF=1,IFIELD
            IROF=NSTABUF(IGLST)-1
            DO JGL =IGLST,IGLEN
              DO JLON=0,NLOEN(JGL)+2
                IROF=IROF+1
                ZGFU(IROF,IFLDPT(JF))=ZFIELD(JLON,JF,JGL)
              ENDDO
            ENDDO
          ENDDO

!*       6.3   WRITE RECORD
          IST=NCIST(IGLST)
          IEND=NCIEND(IGLEN)
!JL * * *   cf77 version * * *
!JL   CALL SC2WRG(NPROMA,IPCT,NFDCFU,IGFU,IGPTSK,NIOCFU,
!JL  S 'CFU',GFUBUF,NLENGFUB,NSTAGFUB(IPCT),.TRUE.,LIOCFU,
!JL  S IST,IEND,NPCKFCF,NEXPBCF)
!JL
!JL * * *   cf90 version * * *
          CALL SC2WRG(NPROMA,IPCT,NFDCFU,NIOCFU,NDGSA,
     &     GFUBUF,NLENGFUB,NSTAGFUB(IPCT),LIOCFU,
     &     IST,IEND,NPCKFCF,NEXPBCF,ZGFU)

        ENDIF
      ENDDO

!*       7.  CLOSE FILE
!            ----------

      LLERFA=.TRUE.
      CALL FATALE (IREP,IUNTIN,LLERFA)
      CALL FAIRME(IREP,IUNTIN,'UNKNOWN')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRCFUSM
