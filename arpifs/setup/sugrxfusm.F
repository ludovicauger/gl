      SUBROUTINE SUGRXFUSM(KFILE)

!**** *SUGRXFUSM*  - Read the instantaneous fluxes from *FA*

!     Purpose.
!     --------
!       Read the instantaneous fluxes fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRXFUSM(....*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------           KFILE = 0 the CFNISH file is read
!                                     KFILE = 1 the CFNGSH file is read
!                                     KFILE = 2 the CFNRF  file is read
!                                     KFILE = 5 the CFNPL  file is read
!                                     KFILE = 7 the ICMXF  file is read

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
!        Modified : 95-11-15 R. El Khatib (KFILE=7)
!        Modified : R. El Khatib 95-09-12 (LELAM case)
!        Modified : 98-01-05 D. Giard (soil fluxes)
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NINIGG   ,
     &            NFGISH   ,NPPPSH   ,NULUSR2  ,NULERR
      USE YOMXFU   , ONLY : NFDXFU   ,LXTRD    ,LXTRC    ,LXTRT    ,
     &            LXPLC    ,LXPLS    ,LXR      ,LXNEB    ,LXNEBTT  ,
     &            LXNEBPA  ,LXSF     ,LXRES    ,LXCLS    ,LXBAS    ,
     &            LTXTRD   ,LTXTRC   ,LTXTRT   ,LTXPLC   ,LTXPLS   ,
     &            LTXR     ,LTXNEB   ,LXSOIL
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NFLEVG   ,NPROMA   ,NSMAX
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,
     &            RSTRET   ,VP00
      USE YOMCT0   , ONLY : CNMEXP   ,NCONF    ,NQUAD    ,LIOXFU   ,
     &            LRPOLE   ,LELAM    ,LRPLANE
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMOP    , ONLY : CFNGG    ,CFNISH   ,CFNPL    ,CFNRF    ,
     &            CFNGSH
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMPHY   , ONLY : LNEIGE   ,LSOLV
      USE YOMSTA   , ONLY : STPRE
      USE YOMCST   , ONLY : RDAY
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMIOS   , ONLY : NIOXFU   ,NBLIOXF  ,NIOBFXF  ,NPCKFXF  ,
     &            NEXPBXF
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE YOMDIF   , ONLY : CFIELD   ,CXREF
      USE YOMGC    , ONLY : GM

      IMPLICIT LOGICAL (L)
!JL
!JL   POINTER (IXFU,XFU)
!JL
      REAL ZXFU(NPROMA,NFDXFU)
      REAL ZFIELD(0:NDLSM,NFDXFU,NDGSA:NDGEN)
      REAL ZREAL(NDLON*(NDGL+2)), ZGEMU(NDGSA:NDGEN)
      INTEGER IFLDPT(NFDXFU), IDATEF(11)
      CHARACTER*16 CLIDEN, CLLEC, CLPAS
      CHARACTER*13 CLFNXF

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
     &   ' INSTANTANEOUS FLUXES TO BE READ FROM FILE  '
      ELSE
        WRITE(UNIT=NULOUT,FMT='(A)')
     &   ' POST-PROCESSED INSTANTANEOUS FLUXES TO BE READ FROM FILE  '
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
      ELSEIF (KFILE.EQ.7) THEN
        IUNTIN = NULUSR2
        CLFNXF='ICMXF'//CNMEXP(1:4)//'INIT'
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNXF,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)
      ELSE
        WRITE(*,'('' INVALID ARGUMENT TO SUGRXFUSM, KFILE='',I6)')KFILE
        CALL ABOR1('SUGRXFUSM: ABOR1 CALLED')
      ENDIF

      CALL LFIMST(IREP,IUNTIN,.FALSE.)
      IF (LRFILAF) THEN
        CALL LFILAF(IREP,IUNTIN,.FALSE.)
      ENDIF

!*    1.2   READ AND TEST SOME FIELD

      ZEPS=EPSILON(1.)*10000.
      LLFICP=.FALSE.
      IF (.NOT.LELAM) THEN
        CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGL,
     &             NDLON,NLOEN,NMEN,ZGEMU,NHTYP,NFLEVG,VP00,VALH,VBH,
     &             LRPOLE,NQUAD,0,NDGSA,NDGEN,ZEPS,LLFICP,NULOUT)
        LLPOLE=LRPOLE.AND.NDGSA.LT.0
      ELSE
        CALL CCHIEN (CLLEC,IUNTIN,0)
        LLPOLE=.FALSE.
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
          CALL ABOR1('SUGRXFUSM: ABOR1 CALLED')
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
          CALL ABOR1('SUGRXFUSM: ABOR1 CALLED')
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
          CALL ABOR1('SUGRXFUSM: ABOR1 CALLED')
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
            CALL ABOR1('SUGRXFUSM: ABOR1 CALLED')
          ENDIF
          WRITE(UNIT=NULOUT,FMT='(A45)')
     &     ' LE GUESS EST UNE ANALYSE INITIALISEE        '
          NECHGU=0
        ELSE
          CALL ABOR1('SUGRXFUSM: ABOR1 CALLED')
        ENDIF
      ENDIF
      IF (LLFICP) THEN
        WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
        IF (LLPOLE) THEN
          WRITE(NULOUT,FMT='(A)') ' MODEL CONTAINS POLES '
          IDEB=0
          IFIN=NDGL+1
        ELSE
          WRITE(NULOUT,FMT='(A)') ' MODEL DOES NOT CONTAINS POLES '
          IDEB=1
          IFIN=NDGL
        ENDIF
      ELSE
        WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
        IDEB=1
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

!*       3.2   GRAVITY WAVE DRAG MOMENTUM FLUX

      IFIELD=0
      IF(LXTRD) THEN
        IF(LTXTRD)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTXTRD)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(51),IJLEV,CFIELD(51),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(51)//CFIELD(51)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(51),CFIELD(51)
          ENDIF
          DO JGL=IDEB,IFIN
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
          IF(LTXTRD)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(2)='SURF'
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(52),IJLEV,CFIELD(52),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(52)//CFIELD(52)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(52),CFIELD(52)
          ENDIF
          DO JGL=IDEB,IFIN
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

!*       3.3   CONVECTIVE  Q,CPT,MOMENTUM FLUXES

      IF(LXTRC) THEN
        IF(LTXTRC)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTXTRC)THEN
            IJLEV1=JLEV
          ELSE
            IJLEV1=INF550
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(53),IJLEV1,CFIELD(53),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(53)//CFIELD(53)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(53),CFIELD(53)
          ENDIF
          DO JGL=IDEB,IFIN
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
          IF(LTXTRC)THEN
            IJLEV1=JLEV
          ELSE
            IJLEV1=INF550
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(54),IJLEV1,CFIELD(54),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(54)//CFIELD(54)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(54),CFIELD(54)
          ENDIF
          DO JGL=IDEB,IFIN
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
          IF(LTXTRC)THEN
            IJLEV2=JLEV
          ELSE
            IJLEV2=INF850
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(55),IJLEV2,CFIELD(55),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(55)//CFIELD(55)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(55),CFIELD(55)
          ENDIF
          DO JGL=IDEB,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO

        DO JLEV=0,INFLEV
          IF(LTXTRC)THEN
            IJLEV2=JLEV
          ELSE
            IJLEV2=INF850
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(56),IJLEV2,CFIELD(56),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(56)//CFIELD(56)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(56),CFIELD(56)
          ENDIF
          DO JGL=IDEB,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
      ENDIF

!*       3.4   TURBULENT   Q,CPT,MOMENTUM FLUXES

      IF(LXTRT) THEN
        IF(LTXTRT)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTXTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(57),IJLEV,CFIELD(57),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(57)//CFIELD(57)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(57),CFIELD(57)
          ENDIF
          DO JGL=IDEB,IFIN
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
          IF(LTXTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(58),IJLEV,CFIELD(58),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(58)//CFIELD(58)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(58),CFIELD(58)
          ENDIF
          DO JGL=IDEB,IFIN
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
          IF(LTXTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(59),IJLEV,CFIELD(59),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(59)//CFIELD(59)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(59),CFIELD(59)
          ENDIF
          DO JGL=IDEB,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO

        DO JLEV=0,INFLEV
          IF(LTXTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(60),IJLEV,CFIELD(60),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(60)//CFIELD(60)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(60),CFIELD(60)
          ENDIF
          DO JGL=IDEB,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
      ENDIF

!*       3.5   CONVECTIVE PRECIPITATIONS

      IF(LXPLC) THEN
        IF(LTXPLC)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTXPLC)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(61),IJLEV,CFIELD(61),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(61)//CFIELD(61)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(61),CFIELD(61)
          ENDIF
          DO JGL=IDEB,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO

        IF(LNEIGE) THEN
          DO JLEV=0,INFLEV
            IF(LTXPLC)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            IFIELD=IFIELD+1
            INDEX=IINDEX
            CALL FACILE(IREP,IUNTIN,CXREF(63),IJLEV,CFIELD(63),
     &                  ZREAL,.FALSE.)
            IF(IREP.EQ.-89) THEN
              ZREAL=0.0
              WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
              WRITE(NULOUT,*) 'NO READ ......'//CXREF(63)//CFIELD(63)
            ELSE
              WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(63),CFIELD(63)
            ENDIF
            DO JGL=IDEB,IFIN
              DO JLON=1,NLOEN(JGL)
                ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
          ENDDO
        ENDIF
      ENDIF


!*       3.6   STRATIFORM PRECIPITATIONS

      IF(LXPLS) THEN
        IF(LTXPLS)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTXPLS)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(62),IJLEV,CFIELD(62),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(62)//CFIELD(62)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(62),CFIELD(62)
          ENDIF
          DO JGL=IDEB,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO

        IF(LNEIGE) THEN
          DO JLEV=0,INFLEV
            IF(LTXPLS)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            IFIELD=IFIELD+1
            INDEX=IINDEX
            CALL FACILE(IREP,IUNTIN,CXREF(64),IJLEV,CFIELD(64),
     &                  ZREAL,.FALSE.)
            IF(IREP.EQ.-89) THEN
              ZREAL=0.0
              WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
              WRITE(NULOUT,*) 'NO READ ......'//CXREF(64)//CFIELD(64)
            ELSE
              WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(64),CFIELD(64)
            ENDIF
            DO JGL=IDEB,IFIN
              DO JLON=1,NLOEN(JGL)
                ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*       3.7   RADIATION FLUXES

      IF(LXR) THEN
        IF(LTXR)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        DO JLEV=0,INFLEV
          IF(LTXR)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG*JLEV
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(65),IJLEV,CFIELD(65),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(65)//CFIELD(65)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(65),CFIELD(65)
          ENDIF
          DO JGL=IDEB,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO

        DO JLEV=0,INFLEV
          IF(LTXR)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG*JLEV
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(66),IJLEV,CFIELD(66),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(66)//CFIELD(66)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(66),CFIELD(66)
          ENDIF
          DO JGL=IDEB,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
      ENDIF

!*       3.8   CLOUDINESS

      IF(LXNEB) THEN
        IF(LTXNEB)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        DO JLEV=1,INFLEV
          IF(LTXNEB)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=INF550
          ENDIF
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,CXREF(67),IJLEV,CFIELD(67),
     &                ZREAL,.FALSE.)
          IF(IREP.EQ.-89) THEN
            ZREAL=0.0
            WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
            WRITE(NULOUT,*) 'NO READ ......'//CXREF(67)//CFIELD(67)
          ELSE
            WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(67),CFIELD(67)
          ENDIF
          DO JGL=IDEB,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
        ENDDO
      ENDIF

      IF(LXNEBTT) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(68),0,CFIELD(68),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(68)//CFIELD(68)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(68),CFIELD(68)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

!*       3.9 OTHER OUTPUT

      IF(LXSF) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(69),0,CFIELD(69),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(69)//CFIELD(69)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(69),CFIELD(69)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(70),0,CFIELD(70),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(70)//CFIELD(70)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(70),CFIELD(70)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

      IF (LXRES) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(71),0,CFIELD(71),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(71)//CFIELD(71)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(71),CFIELD(71)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(72),0,CFIELD(72),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(72)//CFIELD(72)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(72),CFIELD(72)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(73),0,CFIELD(73),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(73)//CFIELD(73)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(73),CFIELD(73)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

      IF (LXCLS) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(74),0,CFIELD(74),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(74)//CFIELD(74)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(74),CFIELD(74)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            IF (LRPLANE) THEN
              ZFIELD(JLON,IFIELD,JGL)=ZFIELD(JLON,IFIELD,JGL)
     &         /GM(JLON+NSTAGP(JGL))
            ENDIF
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(75),0,CFIELD(75),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(75)//CFIELD(75)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(75),CFIELD(75)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            IF (LRPLANE) THEN
              ZFIELD(JLON,IFIELD,JGL)=ZFIELD(JLON,IFIELD,JGL)
     &         /GM(JLON+NSTAGP(JGL))
            ENDIF
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(76),0,CFIELD(76),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(76)//CFIELD(76)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(76),CFIELD(76)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(77),0,CFIELD(77),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(77)//CFIELD(77)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(77),CFIELD(77)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(78),0,CFIELD(78),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(78)//CFIELD(78)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(78),CFIELD(78)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(84),0,CFIELD(84),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(84)//CFIELD(84)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(84),CFIELD(84)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(85),0,CFIELD(85),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(85)//CFIELD(85)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(85),CFIELD(85)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

      IF (LXBAS) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(79),0,CFIELD(79),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(79)//CFIELD(79)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(79),CFIELD(79)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(80),0,CFIELD(80),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(80)//CFIELD(80)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(80),CFIELD(80)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            IF (LRPLANE) THEN
              ZFIELD(JLON,IFIELD,JGL)=ZFIELD(JLON,IFIELD,JGL)
     &         /GM(JLON+NSTAGP(JGL))
            ENDIF
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(81),0,CFIELD(81),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(81)//CFIELD(81)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(81),CFIELD(81)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
            IF (LRPLANE) THEN
              ZFIELD(JLON,IFIELD,JGL)=ZFIELD(JLON,IFIELD,JGL)
     &         /GM(JLON+NSTAGP(JGL))
            ENDIF
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(82),0,CFIELD(82),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(82)//CFIELD(82)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(82),CFIELD(82)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(83),0,CFIELD(83),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(83)//CFIELD(83)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(83),CFIELD(83)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

      IF(LXNEBPA) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(86),0,CFIELD(86),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(86)//CFIELD(86)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(86),CFIELD(86)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(87),0,CFIELD(87),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(87)//CFIELD(87)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(87),CFIELD(87)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(88),0,CFIELD(88),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(88)//CFIELD(88)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(88),CFIELD(88)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(89),0,CFIELD(89),ZREAL,.FALSE.)
        IF(IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(89)//CFIELD(89)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(89),CFIELD(89)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

!*       4.0   SOIL FLUXES

      IF (LXSOIL) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(100),0,CFIELD(100),ZREAL,.FALSE.)
        IF (IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(100)//CFIELD(100)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(100),CFIELD(100)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(101),0,CFIELD(101),ZREAL,.FALSE.)
        IF (IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(101)//CFIELD(101)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(101),CFIELD(101)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(102),0,CFIELD(102),ZREAL,.FALSE.)
        IF (IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(102)//CFIELD(102)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(102),CFIELD(102)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(103),0,CFIELD(103),ZREAL,.FALSE.)
        IF (IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(103)//CFIELD(103)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(103),CFIELD(103)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(104),0,CFIELD(104),ZREAL,.FALSE.)
        IF (IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(104)//CFIELD(104)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(104),CFIELD(104)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(105),0,CFIELD(105),ZREAL,.FALSE.)
        IF (IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(105)//CFIELD(105)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(105),CFIELD(105)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

      IF (LXSOIL.AND.LSOLV) THEN
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(106),0,CFIELD(106),ZREAL,.FALSE.)
        IF (IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(106)//CFIELD(106)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(106),CFIELD(106)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(107),0,CFIELD(107),ZREAL,.FALSE.)
        IF (IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(107)//CFIELD(107)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(107),CFIELD(107)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,CXREF(108),0,CFIELD(108),ZREAL,.FALSE.)
        IF (IREP.EQ.-89) THEN
          ZREAL=0.0
          WRITE(NULERR,*) 'INSTANTANEOUS FLUX NO READ  '
          WRITE(NULOUT,*) 'NO READ ......'//CXREF(108)//CFIELD(108)
        ELSE
          WRITE(NULOUT,*) 'READ FROM ARPEGE ',CXREF(108),CFIELD(108)
        ENDIF
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL)=ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF

      PRINT * , ' NOMBRE DE CHAMPS ',IFIELD

!     ----------------------------------------------------------------

!        5.    EXTENSIONS.
!              -----------


!*       5.1   MERIDINAL EXTENSION

      DO JGL=IDEB,IFIN
        ZFIELD(0,1:IFIELD,JGL)=ZFIELD(NLOEN(JGL),1:IFIELD,JGL)
        ZFIELD(NLOEN(JGL)+1,1:IFIELD,JGL)=ZFIELD(1,1:IFIELD,JGL)
        ZFIELD(NLOEN(JGL)+2,1:IFIELD,JGL)=ZFIELD(2,1:IFIELD,JGL)
      ENDDO

!*       5.2   COMPUTE POLE POINTS AS MEAN OF NEAREST ROW
      IF(IDEB.EQ.1.AND.LLPOLE) THEN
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

      IF(LIOXFU) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOXFU,NIOBFXF,ZDUM,ZDUM,NBLIOXF)
        CALL MIOSREC(NIOXFU,IREADS,0,IMAXRECS,0,0)
      ENDIF

      DO JF=1,NFDXFU
        IFLDPT(JF)=JF
      ENDDO

      DO JJPCT=NDGSA,NSLBR
        IF(NSLBCT(3,JJPCT).EQ.1) THEN

!*    6.1   ALLOCATE SPACE

          IPCT=JJPCT
!JL
!JL * * *  Fortran 90 : No allocation needed  * * *
!JL   IGPTSK=1
!JL   LLREAD=.FALSE.
!JL   CALL SC2RDG(NPROMA,IPCT,NFDXFU,IXFU,IGPTSK,NIOXFU,
!JL  S 'XFU',XFUBUF,NLENXFUB,NSTAXFUB(IPCT),LLREAD,LIOXFU,
!JL  S    IST,IEND,NPCKFXF,NEXPBXF)
!JL

!*       6.2   FILL BUFFER
          DO JROF=1,NPROMA
            DO JGP= 1,NFDXFU
              ZXFU(JROF,JGP)=0.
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
                ZXFU(IROF,IFLDPT(JF))=ZFIELD(JLON,JF,JGL)
              ENDDO
            ENDDO
          ENDDO

!*       6.3   WRITE RECORD
          IST=NCIST(IGLST)
          IEND=NCIEND(IGLEN)
!JL * * *   Fortran 77 version * * *
!JL   CALL SC2WRG(NPROMA,IPCT,NFDXFU,IXFU,IGPTSK,NIOXFU,
!JL  S 'XFU',XFUBUF,NLENXFUB,NSTAXFUB(IPCT),.TRUE.,LIOXFU,
!JL  S IST,IEND,NPCKFXF,NEXPBXF)
!JL
!JL * * *  Fortran 90 version * * *
          CALL SC2WRG(NPROMA,IPCT,NFDXFU,NIOXFU,NDGSA,
     &                XFUBUF,NLENXFUB,NSTAXFUB(IPCT),1,LIOXFU,
     &                IST,IEND,NPCKFXF,NEXPBXF,ZXFU)

        ENDIF
      ENDDO

!*       7.  CLOSE FILE.
!            -----------

      LLERFA=.TRUE.
      CALL FATALE (IREP,IUNTIN,LLERFA)
      CALL FAIRME(IREP,IUNTIN,'UNKNOWN')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRXFUSM
