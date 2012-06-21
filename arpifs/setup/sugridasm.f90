      SUBROUTINE SUGRIDASM(LDFIRST,KFILE,KDEB,KFIN,KGP,PFIELD)


      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,
     &                      NPPPSH   ,NBIAS    ,NTIDE
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVG   ,NSMAX    ,NDLUX    ,NDGUX
      USE YOMDPHY  , ONLY : NVOC     ,NVSO     ,NVEG     ,NVSC     ,
     &            NVSG     ,NVRS     ,NVWV     ,NVXP     ,NVXP2    ,
     &            NCOC     ,NCSS     ,NCSV     ,NCSN     ,NCWV     ,
     &            NCXP     ,NVSF     ,NVCLIP   ,NVCLIV   ,NVCAN
      USE YOMCST   , ONLY : RDAY
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,NBDYSZ   ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NQUAD    ,LELAM    ,
     &            CNMEXP
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
      USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,
     &            CFNBS    ,CFANS
      USE YEMOP    , ONLY : CEFNLSH
      USE YOMPHYDS , ONLY : COCEAN   ,CSOILB   ,CVEGET   ,CSNOWC   ,
     &            CSNOWG   ,CRESVR   ,CWAVES   ,CEXTRP   ,CXTRP2   ,
     &            CVARSF   ,CVCLIP   ,CVCLIV   ,CCANRI   ,NFLDPTP
      USE YOMMCC   , ONLY : LMCC01

#ifdef DOC

!**** *SUGRIDASM*  - Initialize the gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDASM(...)*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------           KFILE = 0 the CFNISH file is read
!                                     KFILE = 1 the CFNGSH file is read
!                                     KFILE = 2 the CFNRF  file is read
!                                     KFILE = 5 the CFNPL  file is read
!                             KDEB  - first latitude to be read from file
!                             KFIN  - last latitude to be read from file
!                             KGP   - dimension for PFIELD
!                             PFIELD - array for fields

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     FACILE - read ARPEGE file
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*
!        V. Ivanovici

!     Modifications.
!     --------------
!        Original : 93-05-15  M.Hamrud (from old routine SUGRIDP)
!        Modified : 92-07-17 V. Ducrocq (some little bugs)
!                   92-11-26 E. CORDO  (for CY10_3)
!                   94-10-07 EB and DG (implementation of ISBA)
!                   95-09-19 D. Giard (extra fields for CANARI)
!                   95-12-15 J. Boutahar (read the NPPPSH unit in
!                                         the 2th part of FULL-POS)
!                   95-12-18 Mehdi ELABED (call SUGRCLIA)
!                   97-11-14 D. Giard (cleaning)
!                   98-04-15 REK (move print out of NFLDPTP to SUPHYDS)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of LRPOLE in YOMCT0 and in 'CALL CHIEN'.
!         - removal of LLPOLE and code under LRPOLE, LLPOLE.
!         - one can read ARPEGE files with or without poles, but polar
!           values are never copied in array PFIELD from
!           now on. ZREAL can contain polar values or not according to LLFICP.
!        Modified  98-09-07  D. Giard KFILE=3 for finalisation, 8 for ALADIN
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PFIELD(NBDYSZ,KGP)
!     * Remark: the actual useful dimension of ZREAL is
!       NLOENG(1)+NGPTOTG+NLOENG(NDGL) if ARPEGE file contains poles.
!       NGPTOTG if ARPEGE file does not contain poles.
      REAL ZREAL(NDLON*(NDGL+2))
      REAL ZGEMU(NDGSA:NDGEN)
      INTEGER IDATEF(11)
      CHARACTER*16 CLIDEN,CLLEC,CLPAS
      CHARACTER CLFNISH*19

#include "fcttim.h"

!     ------------------------------------------------------------------
!*       1.    OPEN AND CHECK FILE.
!              -------------------

!*       1.1   OPEN FILE.

      CLLEC='CADRE LECTURE   '

      IF (.NOT.LELAM) THEN

        IF (KFILE.EQ.0) THEN
          IUNTIN = NINISH
          CLFNISH=CFNISH
        ELSEIF (KFILE.EQ.1) THEN
          IUNTIN = NINMSH
          CLFNISH=CFNGSH
        ELSEIF (KFILE.EQ.2) THEN
          IUNTIN = NFGISH
          CLFNISH=CFNRF
        ELSEIF (KFILE.EQ.3) THEN
          IUNTIN = NBIAS
          CLFNISH=CFNBS
        ELSEIF (KFILE.EQ.5) THEN
          IUNTIN = NPPPSH
          CLFNISH=CFNPL
        ELSE
          WRITE(*,'('' SUGRIDF - INVALID ARGUMENT, KFILE='',I3)') KFILE
          CALL ABOR1('SUGRIDASM: ABOR1 CALLED')
        ENDIF

      ELSE

        IF (LFPART2) THEN
!  Part 2 of 927
          IUNTIN = NPPPSH
          CLFNISH=CFNPL
        ELSEIF (LDFIRST.AND..NOT.LFPART2) THEN
          WRITE(UNIT=NULOUT,FMT='(A)')
     &          ' GRIDPOINT DATA TO BE READ FROM FILE  ',KFILE
!  Initial file
          IF (KFILE.EQ.3) THEN
!  Finalisation
            IUNTIN = NBIAS
            CLFNISH=CFNBS
          ELSEIF (KFILE.EQ.8) THEN
!  Surface analysis
            IUNTIN = NTIDE
            CLFNISH=CFANS
          ELSE
!  Usual case
            IUNTIN = NINISH
            CLFNISH=CFNISH
          ENDIF
        ELSEIF (.NOT.LFPART2) THEN
!  Coupling file
          IUNTIN = NINISH
          CLFNISH=CEFNLSH
        ELSE
          WRITE(*,'('' SUGRIDF - INVALID ARGUMENT, KFILE='',I3)') KFILE
          CALL ABOR1('SUGRIDASM: ABOR1 CALLED')
        ENDIF

      ENDIF

      WRITE(UNIT=NULOUT,FMT='(A)')
     &     ' GRIDPOINT INITIAL DATA TO BE READ FROM FILE  ',CLFNISH

      INBARI=0
      CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &            .TRUE.,1,1,INBARI,CLLEC)

      CALL LFIMST(IREP,IUNTIN,.FALSE.)
      IF (LRFILAF) THEN
        CALL LFILAF(IREP,IUNTIN,.FALSE.)
      ENDIF

!*       1.2   READ AND TEST SOME FIELD

      ZEPS=1.E-10

      LLFICP=.FALSE.
      IF (LELAM) THEN
        CALL CCHIEN (CLLEC,IUNTIN,0)
      ELSE
        CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGL,NDLON,
     &             NLOEN,NMEN,ZGEMU,NHTYP,NFLEVG,VP00,VALH,VBH,
     &             NQUAD,0,NDGSA,NDGEN,ZEPS,LLFICP,NULOUT)
      ENDIF

!*       1.3   READ AND TEST FILE IDENT AND DATE

      CALL FADIES(IREP,IUNTIN,IDATEF)
      CALL FALSIF(IREP,IUNTIN,CLIDEN)
      IMOI=NMM(NINDAT)
      IF (CLIDEN(1:3).EQ.'CLI') THEN
        WRITE(NULOUT,*)
     &       ' YOU READ CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
        WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
        IF (IDATEF(2).NE.IMOI) THEN
          WRITE(NULOUT,*)
     &         ' DIFFERENCE OF DATE BETWEEN FILE AND MODEL'
          CALL ABOR1('SUGRIDASM: ABOR1 CALLED')
        ENDIF
      ELSE
        WRITE(NULOUT,*) 'YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &                  IDATEF(2),' ',IDATEF(1)
        WRITE(NULOUT,*) ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)
        IF (IDATEF(6).EQ.1) THEN
          WRITE(NULOUT,*) ' ECHEANCE EN HEURE : ',IDATEF(7)
        ELSEIF (IDATEF(6).EQ.2) THEN
          WRITE(NULOUT,*) ' ECHEANCE EN JOUR : ',IDATEF(7)
          IDATEF(7)=IDATEF(7)*24
          WRITE(NULOUT,*) ' SOIT EN HEURE : ',IDATEF(7)
        ELSE
          WRITE(NULOUT,*) ' VALEUR NON ADMISE POUR IDATEF(6) : ',
     &                    IDATEF(6)
          CALL ABOR1('SUGRIDASM: ABOR1 CALLED')
        ENDIF
        IAN=NCCAA(NINDAT)
        IJOUR=NDD(NINDAT)
        WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IJOUR,' ',IMOI,' ',IAN
        WRITE(NULOUT,*) ' SECONDS IN THE DAY :',NSSSSS
        WRITE(NULOUT,*) ' IN HOUR         :',NCTH(NSSSSS)
        ISSS=IDATEF(7)*3600+IDATEF(4)*3600+IDATEF(5)*60
        ZFTIME=RTIME(IDATEF(1),IDATEF(2),IDATEF(3),ISSS          )
        ZMTIME=RTIME(IAN      ,IMOI     ,IJOUR    ,NSSSSS        )
        IF (ZMTIME.GT.ZFTIME+1800..OR.ZMTIME.LE.ZFTIME-1800.) THEN
          WRITE(NULOUT,*) ' DATE INCOHERENCE BETWEEN FILE AND MODEL'
          CALL ABOR1('SUGRIDASM: ABOR1 CALLED')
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
     &         ' TYPE D IDENTIFICATEUR NON PREVU : CLIDEN  : ',CLIDEN
        ENDIF
        NDATGU=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)
        NRESGU=IDATEF(4)*100+IDATEF(5)
        IF (IDATEF(9).EQ.10.OR.IDATEF(9).EQ.0) THEN
          IF (IDATEF(7).EQ.0) THEN
            WRITE(UNIT=NULOUT,FMT='(A45)')
     &           ' LE GUESS EST UNE ANALYSE NON INITIALISEE    '
            NECHGU=0
          ELSE
            NECHGU=IDATEF(7)
          ENDIF
        ELSEIF (IDATEF(9).EQ.1) THEN
          IF (IDATEF(7).NE.0) THEN
            WRITE(UNIT=NULOUT,FMT='(A45)')
     &           ' INCOHERENCE ON A UNE ANALYSE                '
            CALL ABOR1('SUGRIDASM: ABOR1 CALLED')
          ENDIF
          WRITE(UNIT=NULOUT,FMT='(A45)')
     &         ' LE GUESS EST UNE ANALYSE INITIALISEE        '
          NECHGU=0
        ELSE
          CALL ABOR1('SUGRIDASM: ABOR1 CALLED')
        ENDIF
      ENDIF
      IF (LLFICP) THEN
        WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
      ELSE
        WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
      ENDIF
      KDEB=1
      KFIN=NDGL
      IF (LLFICP) THEN
        IINDEX=NLOEN(1)
      ELSE
        IINDEX=0
      ENDIF

!     ------------------------------------------------------------------
!*       3.    READ IN PROGNOSTIC FIELDS.
!              -------------------------

!*       3.1   OCEAN

      IFIELD=0
      DO JC=1,NCOC
        DO JV=1,NVOC
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (COCEAN(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,IUNTIN,COCEAN(JC,JV)(1:4),1,
     &                  COCEAN(JC,JV)(5:),ZREAL,.FALSE.)
            DO JGL=KDEB,KFIN
              DO JLON=1,NLOEN(JGL)
                PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &            '' INTO OCEAN '',I2.2,1X,I2.2,1X,I3.3)')
     &            COCEAN(JC,JV),JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDDO
      ENDDO

!*       3.2   SOILB

      DO JC=1,NCSS
        DO JV=1,NVSO
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (CSOILB(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,IUNTIN,CSOILB(JC,JV)(1:4),1,
     &                  CSOILB(JC,JV)(5:),ZREAL,.FALSE.)
            DO JGL=KDEB,KFIN
              DO JLON=1,NLOEN(JGL)
                PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &            '' INTO SOILB '',I2.2,1X,I2.2,1X,I3.3)')
     &            CSOILB(JC,JV),JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDDO
      ENDDO

!*       3.3   VEGET

      DO JC=1,NCSV
        DO JV=1,NVEG
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (CVEGET(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,IUNTIN,CVEGET(JC,JV)(1:4),1,
     &                  CVEGET(JC,JV)(5:),ZREAL,.FALSE.)
            DO JGL=KDEB,KFIN
              DO JLON=1,NLOEN(JGL)
                PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &            '' INTO VEGET '',I2.2,1X,I2.2,1X,I3.3)') 
     &            CVEGET(JC,JV),JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDDO
      ENDDO

!*       3.4   SNOWC

      DO JC=1,NCSN
        DO JV=1,NVSC
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (CSNOWC(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,IUNTIN,CSNOWC(JC,JV)(1:4),1,
     &                  CSNOWC(JC,JV)(5:),ZREAL,.FALSE.)
            DO JGL=KDEB,KFIN
              DO JLON=1,NLOEN(JGL)
                PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &            '' INTO SNOWC '',I2.2,1X,I2.2,1X,I3.3)')
     &            CSNOWC(JC,JV),JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDDO
      ENDDO

!*       3.5   SNOWG

      DO JV=1,NVSG
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CSNOWG(JV).NE.'                ') THEN
          CALL FACILE(IREP,IUNTIN,CSNOWG(JV)(1:4),1,
     &                CSNOWG(JV)(5:),ZREAL,.FALSE.)
          DO JGL=KDEB,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &          '' INTO SNOWG '',I2.2,1X,I3.3)')
     &          CSNOWG(JV),JV,NFLDPTP(IFIELD)
        ENDIF
      ENDDO

!*       3.6   RESVR

      DO JV=1,NVRS
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CRESVR(JV).NE.'                ') THEN
          CALL FACILE(IREP,IUNTIN,CRESVR(JV)(1:4),1,
     &                CRESVR(JV)(5:),ZREAL,.FALSE.)
          DO JGL=KDEB,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &          '' INTO RESVR '',I2.2,1X,I3.3)') 
     &          CRESVR(JV),JV,NFLDPTP(IFIELD)
        ENDIF
      ENDDO

!*       3.7   WAVES

      DO JC=1,NCWV
        DO JV=1,NVWV
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (CWAVES(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,IUNTIN,CWAVES(JC,JV)(1:4),1,
     &                  CWAVES(JC,JV)(5:),ZREAL,.FALSE.)
            DO JGL=KDEB,KFIN
              DO JLON=1,NLOEN(JGL)
                PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &            '' INTO WAVES '',I2.2,1X,I2.2,1X,I3.3)')
     &            CWAVES(JC,JV),JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDDO
      ENDDO

!*       3.8   EXTRP

      DO JC=1,NCXP
        DO JV=1,NVXP
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (CEXTRP(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,IUNTIN,CEXTRP(JC,JV)(1:4),1,
     &                  CEXTRP(JC,JV)(5:),ZREAL,.FALSE.)
            DO JGL=KDEB,KFIN
              DO JLON=1,NLOEN(JGL)
                PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &            '' INTO EXTRP '',I2.2,1X,I2.2,1X,I3.3)')
     &            CEXTRP(JC,JV),JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDDO
      ENDDO

!*       3.9   XTRP2

      DO JV=1,NVXP2
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CXTRP2(JV).NE.'                ') THEN
          IF (NCONF.EQ.701) THEN
            ILEN=0
            CALL LFINFO(IREP,IUNTIN,CXTRP2(JV),ILEN,IPOS)
            IF (ILEN.LE.0)
     &         WRITE(0,'('' Attention flux manquant mis a 0 :'',I2)') JV
          ELSE
            ILEN=1
          ENDIF
          IF (ILEN.GT.0) THEN
            CALL FACILE(IREP,IUNTIN,CXTRP2(JV)(1:4),1,
     &                  CXTRP2(JV)(5:),ZREAL,.FALSE.)
          ELSE
            DO J=1,NDLON*(NDGL+2)
              ZREAL(J)= 0.
            ENDDO
          ENDIF
          DO JGL=KDEB,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &          '' INTO XTRP2 '',I2.2,1X,I3.3)') 
     &          CXTRP2(JV),JV,NFLDPTP(IFIELD)
        ENDIF
      ENDDO

!*       3.10  CANRI

      DO JC=1,NVCAN
        IFIELD=IFIELD+1
        ZVAL=0.
        IF (JC.EQ.3) ZVAL=1.
        DO JGL=KDEB,KFIN
          DO JLON=1,NLOEN(JGL)
            PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZVAL
          ENDDO
        ENDDO
! we won't want to deal with the E-domain ALADIN in CANARI
        IF (JC.EQ.3 .AND. LELAM) THEN
          DO JGL=KDEB,NDGUX
            DO JLON=NDLUX+1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = 0.
            ENDDO
          ENDDO
          DO JGL=NDGUX+1,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = 0.
            ENDDO
          ENDDO
        ENDIF
        WRITE(NULOUT,'(2X,A,'' INITIALIZED AT '',F3.1,'' INTO CANRI '',
     &        I2.2,1X,I3.3)') CCANRI(JC),ZVAL,JC,NFLDPTP(IFIELD)
      ENDDO

!     ------------------------------------------------------------------
!*       4.    READ IN CLIMATOLOGICAL FIELDS.
!              -----------------------------

!*       4.1   VARSF

      DO JV=1,NVSF
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CVARSF(JV).NE.'                '.AND..NOT.LMCC01) THEN
          CALL FACILE(IREP,IUNTIN,CVARSF(JV)(1:4),1,
     &                CVARSF(JV)(5:),ZREAL,.FALSE.)
          DO JGL=KDEB,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &          '' INTO VARSF '',I2.2,1X,I3.3)') 
     &          CVARSF(JV),JV,NFLDPTP(IFIELD)
        ENDIF
      ENDDO

!*       4.2   VCLIP

      DO JV=1,NVCLIP
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CVCLIP(JV).NE.'                '.AND..NOT.LMCC01) THEN
          CALL FACILE(IREP,IUNTIN,CVCLIP(JV)(1:4),1,
     &                CVCLIP(JV)(5:),ZREAL,.FALSE.)
          DO JGL=KDEB,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &          '' INTO VCLIP '',I2.2,1X,I3.3)') 
     &          CVCLIP(JV),JV,NFLDPTP(IFIELD)
        ENDIF
      ENDDO

!*       4.3   VCLIV

      DO JV=1,NVCLIV
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CVCLIV(JV).NE.'                '.AND..NOT.LMCC01) THEN
          CALL FACILE(IREP,IUNTIN,CVCLIV(JV)(1:4),1,
     &                CVCLIV(JV)(5:),ZREAL,.FALSE.)
          DO JGL=KDEB,KFIN
            DO JLON=1,NLOEN(JGL)
              PFIELD(NSTAGP(JGL)+JLON,IFIELD) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &          '' INTO VCLIV '',I2.2,1X,I3.3)') 
     &          CVCLIV(JV),JV,NFLDPTP(IFIELD)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------
!*       5.  CLOSE FILE.
!            ----------

      CALL FAIRME(IREP,IUNTIN,'UNKNOWN')

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUGRIDASM
