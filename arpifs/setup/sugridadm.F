      SUBROUTINE SUGRIDADM(LDFIRST,KFILE,KDEB,KFIN,KGP,PFIELD)


      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,
     &            NPPPSH   ,NBIAS    ,NTIDE
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NFLEVG   ,NSMAX    ,NDGUXG   ,NDLUXG
      USE YOMDPHY  , ONLY : NVOC     ,NVSO     ,NVEG     ,NVSC     ,
     &            NVSG     ,NVRS     ,NVWV     ,NVXP     ,NVXP2    ,
     &            NCOC     ,NCSS     ,NCSV     ,NCSN     ,NCWV     ,
     &            NCXP     ,NVSF     ,NVCLIP   ,NVCLIV   ,NVCAN
      USE YOMCST   , ONLY : RDAY
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,NGPTOT   ,NGPTOTG  ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NQUAD    ,LELAM    ,
     &            CNMEXP
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
      USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,
     &            CFNBS    ,CFANS    ,NAGDIO   ,MAXFIELD
      USE YEMOP    , ONLY : CEFNLSH
      USE YOMPHYDS , ONLY : COCEAN   ,CSOILB   ,CVEGET   ,CSNOWC   ,
     &            CSNOWG   ,CRESVR   ,CWAVES   ,CEXTRP   ,CXTRP2   ,
     &            CVARSF   ,CVCLIP   ,CVCLIV   ,NFLDPTP  ,CCANRI
      USE YOMMCC   , ONLY : LMCC01
      USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,NSTRIN   ,NFRSTLAT ,
     &            NLSTLAT

#ifdef DOC

!**** *SUGRIDADM*  - Initialize the gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDADM(...)*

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

!     Externals.     RDGPFA - read ARPEGE field
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-04-30 (From SUGRIDA)
!                   97-11-15 D. Giard : cleaning
!        Modified : 97-12-02 R. El Khatib (RDGPFA)
!        R. EL Khatib : 98-04-15 Move print out of NFLDPTP to SUPHYDS
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of LRPOLE in YOMCT0 and in 'CALL CHIEN'.
!         - removal of LLPOLE and code under LRPOLE, LLPOLE.
!        D. Giard     : 98-09-07 KFILE=8 for ALADIN
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PFIELD(NGPTOT,KGP)
      REAL ZFIELDBUF(NGPTOTG)
      REAL ZGEMU(NDGSAG:NDGENG)
      INTEGER IFLD(MAXFIELD)
      INTEGER IDATEF(11)
      CHARACTER*16 CLIDEN,CLLEC
      CHARACTER CLFNISH*50

#include "fcttim.h"

!     ------------------------------------------------------------------
!*       1.    OPEN AND CHECK FILE AND SEND IT.
!              -------------------------------

      CALL SUARPIO(1)
      CALL FANMSG(0)
      INUMLAT=NLSTLAT(MYSETA)-NFRSTLAT(MYSETA)+1

!*       1.1   OPEN FILE (ONLY for NSTRIN PROCS).

      CLLEC='CADRE LECTURE   '

      IF (MYPROC.LE.NSTRIN) THEN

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
            WRITE(*,'('' SUGRIDF - INVALID ARGUMENT, KFILE='',I3)')KFILE
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
          ENDIF

        ELSE   ! LELAM

          IF (LFPART2) THEN
!  Part 2 of 927
            IUNTIN = NPPPSH
            CLFNISH=CFNPL
          ELSEIF (LDFIRST.AND..NOT.LFPART2) THEN
            WRITE(UNIT=NULOUT,FMT='(A)')
     &            ' GRIDPOINT DATA TO BE READ FROM FILE  ',KFILE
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
            WRITE(*,'('' SUGRIDF - INVALID ARGUMENT, KFILE='',I3)')KFILE
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
          ENDIF

        ENDIF   ! .NOT.LELAM

!     WAIT UNTIL THE FILE CLFNISH EXIST. This part allows to execute
!     different applications in the same time without waiting that
!     the file CLFNISH exists.

        INQUIRE(FILE=TRIM(CLFNISH),EXIST=LLEXIST)

        IF (KFILE.NE.5) THEN
          WRITE(UNIT=NULOUT,FMT='(A)')
     &    ' GRIDPOINT INITIAL DATA TO BE READ FROM FILE  ',CLFNISH
        ELSE
          WRITE(UNIT=NULOUT,FMT='(A)')
     &    ' GRIDPOINT PRE-PROCESSED SURFACE DATA TO BE READ FROM FILE  '
     &     ,CLFNISH
        ENDIF

        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &              .TRUE.,1,1,INBARI,CLLEC)

        CALL LFIMST(IREP,IUNTIN,.FALSE.)
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
        ENDIF

!*    1.2   READ AND TEST SOME FIELD

        ZEPS=1.E-10

        LLFICP=.FALSE.
        IF (LELAM) THEN
          CALL CCHIEN (CLLEC,IUNTIN,0)
        ELSE
          CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGLG,
     &               NDLON,NLOENG,NMENG,ZGEMU,NHTYP,NFLEVG,VP00,VALH,
     &               VBH,NQUAD,0,NDGSAG,NDGENG,ZEPS,LLFICP,
     &               NULOUT)
        ENDIF

!*    1.3   READ AND TEST FILE IDENT AND DATE

        CALL FADIES(IREP,IUNTIN,IDATEF)
        CALL FALSIF(IREP,IUNTIN,CLIDEN)
        IMOI=NMM(NINDAT)
        IF (CLIDEN(1:3).EQ.'CLI') THEN
          WRITE(NULOUT,*)
     &      ' YOU READ CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
          WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
          IF (IDATEF(2).NE.IMOI) THEN
            WRITE(NULOUT,*) ' DIFFERENCE OF DATE BETWEEN FILE AND MODEL'
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
          ENDIF
        ELSE
          WRITE(NULOUT,*) 'YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &                    IDATEF(2),' ',IDATEF(1)
          WRITE(NULOUT,*) ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)
          IF (IDATEF(6).EQ.1) THEN
            WRITE(NULOUT,*) ' ECHEANCE EN HEURE : ',IDATEF(7)
          ELSEIF (IDATEF(6).EQ.2) THEN
            WRITE(NULOUT,*) ' ECHEANCE EN JOUR : ',IDATEF(7)
            IDATEF(7)=IDATEF(7)*24
            WRITE(NULOUT,*) ' SOIT EN HEURE : ',IDATEF(7)
          ELSE
            WRITE(NULOUT,*) ' VALEUR NON ADMISE POUR IDATEF(6) : ',
     &                      IDATEF(6)
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
          ENDIF
          IAN=NCCAA(NINDAT)
          IJOUR=NDD(NINDAT)
          WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IJOUR,' ',
     &                    IMOI,' ',IAN
          WRITE(NULOUT,*) ' SECONDS IN THE DAY :',NSSSSS
          WRITE(NULOUT,*) ' IN HOUR         :',NCTH(NSSSSS)
          ISSS=IDATEF(7)*3600+IDATEF(4)*3600+IDATEF(5)*60
          ZFTIME=RTIME(IDATEF(1),IDATEF(2),IDATEF(3),ISSS          )
          ZMTIME=RTIME(IAN      ,IMOI     ,IJOUR    ,NSSSSS        )
          IF (ZMTIME.GT.ZFTIME+1800..OR.ZMTIME.LE.ZFTIME-1800.) THEN
            WRITE(NULOUT,*) ' DATE INCOHERENCE BETWEEN FILE AND MODEL'
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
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
     &            ' TYPE D IDENTIFICATEUR NON PREVU : CLIDEN  : ',
     &       CLIDEN
          ENDIF
          NDATGU=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)
          NRESGU=IDATEF(4)*100+IDATEF(5)
          IF (IDATEF(9).EQ.10.OR.IDATEF(9).EQ.0) THEN
            IF (IDATEF(7).EQ.0) THEN
              WRITE(UNIT=NULOUT,FMT='(A45)')
     &              ' LE GUESS EST UNE ANALYSE NON INITIALISEE    '
              NECHGU=0
            ELSE
              NECHGU=IDATEF(7)
            ENDIF
          ELSEIF (IDATEF(9).EQ.1) THEN
            IF (IDATEF(7).NE.0) THEN
              WRITE(UNIT=NULOUT,FMT='(A45)')
     &              ' INCOHERENCE ON A UNE ANALYSE                '
              CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
            ENDIF
            WRITE(UNIT=NULOUT,FMT='(A45)')
     &            ' LE GUESS EST UNE ANALYSE INITIALISEE        '
            NECHGU=0
          ELSE
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
          ENDIF
        ENDIF
        IF (LLFICP) THEN
          WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
        ELSE
          WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
        ENDIF
        KDEB=1
        KFIN=NDGLG
        IF (LLFICP) THEN
          IINDEX=NLOENG(1)
        ELSE
          IINDEX=0
        ENDIF

      ENDIF   !  MYPROC.LE.NSTRIN

!     ------------------------------------------------------------------
!*       3.    READ IN PROGNOSTIC FIELDS.
!              -------------------------

      INUM=0
      IFIELD=0
      IFLD=-999

!*       3.1   OCEAN

      DO JC=1,NCOC
        DO JV=1,NVOC
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (COCEAN(JC,JV).NE.'                ') THEN
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDGPFA(IUNTIN,COCEAN(JC,JV),KDEB,KFIN,INDEX,
     &                      ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',
     &                      'OCEAN',.TRUE.)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
              CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.2   SOILB

      DO JC=1,NCSS
        DO JV=1,NVSO
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (CSOILB(JC,JV).NE.'                ') THEN
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDGPFA(IUNTIN,CSOILB(JC,JV),KDEB,KFIN,INDEX,
     &                      ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',
     &                      'SOILB',.TRUE.)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
              CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.3   VEGET

      DO JC=1,NCSV
        DO JV=1,NVEG
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (CVEGET(JC,JV).NE.'                ') THEN
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDGPFA(IUNTIN,CVEGET(JC,JV),KDEB,KFIN,INDEX,
     &                      ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',
     &                      'VEGET',.TRUE.)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
              CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.4   SNOWC

      DO JC=1,NCSN
        DO JV=1,NVSC
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (CSNOWC(JC,JV).NE.'                ') THEN
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDGPFA(IUNTIN,CSNOWC(JC,JV),KDEB,KFIN,INDEX,
     &                      ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',
     &                      'SNOWC',.TRUE.)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
              CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.5   SNOWG

      DO JV=1,NVSG
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CSNOWG(JV).NE.'                ') THEN
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDGPFA(IUNTIN,CSNOWG(JV),KDEB,KFIN,INDEX,
     &                    ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',
     &                    'SNOWG',.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
            CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
          ENDIF
        ENDIF
      ENDDO

!*       3.6   RESVR

      DO JV=1,NVRS
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CRESVR(JV).NE.'                ') THEN
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDGPFA(IUNTIN,CRESVR(JV),KDEB,KFIN,INDEX,
     &                    ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',
     &                    'RESVR',.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
            CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
          ENDIF
        ENDIF
      ENDDO

!*       3.7   WAVES

      DO JC=1,NCWV
        DO JV=1,NVWV
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (CWAVES(JC,JV).NE.'                ') THEN
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDGPFA(IUNTIN,CWAVES(JC,JV),KDEB,KFIN,INDEX,
     &                      ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',
     &                      'WAVES',.TRUE.)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
              CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.8   EXTRP

      DO JC=1,NCXP
        DO JV=1,NVXP
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (CEXTRP(JC,JV).NE.'                ') THEN
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDGPFA(IUNTIN,CEXTRP(JC,JV),KDEB,KFIN,INDEX,
     &                      ZFIELDBUF,JC,JV,NFLDPTP(IFIELD),'ARPEGE',
     &                      'EXTRP',.TRUE.)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
              CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.9   XTRP2

      DO JV=1,NVXP2
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CXTRP2(JV).NE.'                ') THEN
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              IF (NCONF.EQ.701) THEN
                ILEN=0
                LLABORT=.FALSE.
              ELSE
                LLABORT=.TRUE.
              ENDIF
              CALL RDGPFA(IUNTIN,CXTRP2(JV),KDEB,KFIN,INDEX,
     &                    ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',
     &                    'XTRP2',LLABORT)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
            CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
          ENDIF
        ENDIF
      ENDDO

!*       3.10  CANRI

      DO JC=1,NVCAN
        IFIELD=IFIELD+1
        ZVAL=0.
        IF (JC.EQ.3) ZVAL=1.
        INUM=INUM+1
        IF (INUM.LE.MAXFIELD) THEN
          IFLD(INUM)=IFIELD
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            ZFIELDBUF=ZVAL
            IF (JC.EQ.3 .AND. LELAM) THEN
! we won't want to deal with the E-domain ALADIN in CANARI
              IROF=0
              DO JGL=KDEB,NDGUXG
                IROF=IROF+NDLUXG
                DO JLON=NDLUXG+1,NLOENG(JGL)
                  IROF=IROF+1
                  ZFIELDBUF(IROF)=0.
                ENDDO
              ENDDO
              DO JGL=NDGUXG+1,KFIN
                DO JLON=1,NLOENG(JGL)
                  IROF=IROF+1
                  ZFIELDBUF(IROF)=0.
                ENDDO
              ENDDO
            ENDIF
            WRITE(NULOUT,'(2X,A,'' INITIALIZED AT '',F3.1,
     &            '' INTO CANRI '',I2.2,1X,I3.3)')
     &            CCANRI(JC),ZVAL,JC,NFLDPTP(IFIELD)
            CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
            PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
          ENDIF
        ELSE
          WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
          CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
        ENDIF
      ENDDO

!     ------------------------------------------------------------------
!*       4.    READ IN CLIMATOLOGICAL FIELDS.
!              -----------------------------

!*       4.1   VARSF

      DO JV=1,NVSF
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CVARSF(JV).NE.'                '.AND..NOT.LMCC01) THEN
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDGPFA(IUNTIN,CVARSF(JV),KDEB,KFIN,INDEX,
     &                    ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',
     &                    'VARSF',.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
            CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
          ENDIF
        ENDIF
      ENDDO

!*       4.2   VCLIP

      DO JV=1,NVCLIP
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CVCLIP(JV).NE.'                '.AND..NOT.LMCC01) THEN
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDGPFA(IUNTIN,CVCLIP(JV),KDEB,KFIN,INDEX,
     &                    ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',
     &                    'VCLIP',.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
            CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
          ENDIF
        ENDIF
      ENDDO

!*       4.3   VCLIV

      DO JV=1,NVCLIV
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CVCLIV(JV).NE.'                '.AND..NOT.LMCC01) THEN
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDGPFA(IUNTIN,CVCLIV(JV),KDEB,KFIN,INDEX,
     &                    ZFIELDBUF,JV,0,NFLDPTP(IFIELD),'ARPEGE',
     &                    'VCLIV',.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
            CALL ABOR1('SUGRIDADM : ABOR1 CALLED')
          ENDIF
        ENDIF
      ENDDO

!     ------------------------------------------------------------------
!*       5.    CLOSE FILE.
!              ----------
      IF (MYPROC.LE.NSTRIN) THEN
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ENDIF

!     ------------------------------------------------------------------
!*       6.    PART FOR RECEIVING THE FIELDS.
!              -----------------------------

      DO JNUM=1,INUM
        IF (NAGDIO(1,JNUM).NE.MYPROC) THEN
          IFIELD=IFLD(JNUM)
          CALL DISGRID(JNUM,1,NGPTOT,PFIELD(1,IFIELD))
        ENDIF
      ENDDO

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUGRIDADM
