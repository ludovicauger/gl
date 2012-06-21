      SUBROUTINE SUGRIDADM(LDFIRST,KFILE,KDEB2,KFIN,KGP,PFIELD)


      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,
     &            NPPPSH   ,NBIAS
      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGSA    ,NDGSAG   ,
     &            NDGENG   ,NDLON    ,NFLEVG   ,NSMAX
      USE YOMDPHY  , ONLY : NVOC     ,NVSO     ,NVEG     ,NVSC     ,
     &            NVSG     ,NVRS     ,NVWV     ,NVXP     ,NVXP2    ,
     &            NCOC     ,NCSS     ,NCSV     ,NCSN     ,NCWV     ,
     &            NCXP     ,NVSF     ,NVCLIP   ,NVCLIV
      USE YOMCST   , ONLY : RDAY
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,NGPTOT   ,NGPTOTG  ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NQUAD    ,LRPOLE   ,
     &            LELAM
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
      USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,
     &            CFNBS    ,NAGDIO   ,MAXFIELD
      USE YEMOP    , ONLY : CEFNLSH
      USE YOMPHYDS , ONLY : COCEAN   ,CSOILB   ,CVEGET   ,CSNOWC   ,
     &            CSNOWG   ,CRESVR   ,CWAVES   ,CEXTRP   ,CXTRP2   ,
     &            CVARSF   ,CVCLIP   ,CVCLIV   ,NFLDPTP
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
!                             KDEB2 - first latitude to be read from file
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
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-04-30 (From SUGRIDA)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)



      REAL PFIELD(NGPTOT,KGP)
      REAL ZFIELD(NGPTOT,KGP)
      REAL ZREALG(NDLON*(NDGLG+2))
      REAL ZFIELDBUF(NGPTOTG)
      REAL ZGEMU(NDGSAG:NDGENG)
      REAL Z2SINLA(NDGLG)
      INTEGER I2NLOP(NDGLG),I2NOZP(NDGLG)
      INTEGER IFLD(MAXFIELD)
      INTEGER IDATEF(11)
      CHARACTER*16 CLIDEN,CLLEC
      CHARACTER CLFNISH*50

#include "fcttim.h"


!     ------------------------------------------------------------------

      CALL SUARPIO(1)
      CALL FANMSG(0)
      INUMLAT=NLSTLAT(MYSETA)-NFRSTLAT(MYSETA)+1

!*       1.    OPEN AND CHECK FILE AND SEND IT.
!              -------------------------------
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
            WRITE(*,'('' INVALID ARGUMENT TO SUSPEC, KFILE='',I3)')KFILE
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
          ENDIF

        ELSE   ! LELAM

          IF (LFPART2) THEN
            IUNTIN = NPPPSH
            CLFNISH=CFNPL
          ELSEIF (LDFIRST.AND..NOT.LFPART2) THEN
            IUNTIN = NINISH
            CLFNISH=CFNISH
          ELSEIF (.NOT.LFPART2) THEN
            IUNTIN = NINISH
            CLFNISH=CEFNLSH
          ELSE
            WRITE(*,'('' INVALID ARGUMENT TO SUSPEC, KFILE='',I3)')KFILE
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
          ENDIF

        ENDIF   ! .NOT.LELAM

!     WAIT UNTIL THE FILE CLFNISH EXIST. This part allows to execute
!     different applications in the same time without waiting that
!     the file CLFNISH exists.

        INQUIRE(FILE=TRIM(CLFNISH),EXIST=LLEXIST)

        IF (KFILE.NE.5) THEN
          WRITE(UNIT=NULOUT,FMT='(A)')
     &     ' GRIDPOINT INITIAL DATA TO BE READ FROM FILE  ',CLFNISH
        ELSE
          WRITE(UNIT=NULOUT,FMT='(A)')
     &     ' GRIDPOINT PRE-PROCESSED SURFACE DATA TO BE READ FROM 
     &  FILE  '
     &     ,CLFNISH
        ENDIF

        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &       .TRUE.,1,1,INBARI,CLLEC)

        CALL LFIMST(IREP,IUNTIN,.FALSE.)
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
        ENDIF

!*    1.2   READ AND TEST SOME FIELD

        ZEPS=1.E-10

        IF (LELAM) THEN

          DO J=1,NDGLG
            I2NLOP(J)=0.
            I2NOZP(J)=0.
            Z2SINLA(J)=0.
          ENDDO
          CALL CCHIEN (CLLEC,IUNTIN,0)
          LLFICP=.FALSE.

        ELSE

          CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &     NDGLG,NDLON,NLOENG,NMENG,ZGEMU,NHTYP,NFLEVG,VP00,VALH,VBH,
     &     LRPOLE,NQUAD,0,NDGSAG,NDGENG,ZEPS,LLFICP,NULOUT)

          LLPOLE=LRPOLE.AND.NDGSA.LT.0

        ENDIF

!*    1.3   READ AND TEST FILE IDENT AND DATE

        CALL FADIES(IREP,IUNTIN,IDATEF)
        CALL FALSIF(IREP,IUNTIN,CLIDEN)
        IMOI=NMM(NINDAT)
        IF (CLIDEN(1:3).EQ.'CLI') THEN
          WRITE(NULOUT,*)
     &    ' YOU READ CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
          WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
          IF (IDATEF(2).NE.IMOI) THEN
            WRITE(NULOUT,*)
     &       ' DIFFERENCE OF DATE BETWEEN FILE AND MODEL'
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
          ENDIF
        ELSE
          WRITE(NULOUT,*) 'YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &     IDATEF(2),' ',IDATEF(1)
          WRITE(NULOUT,*) ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)
          IF (IDATEF(6).EQ.1) THEN
            WRITE(NULOUT,*) ' ECHEANCE EN HEURE : ',IDATEF(7)
          ELSEIF (IDATEF(6).EQ.2) THEN
            WRITE(NULOUT,*) ' ECHEANCE EN JOUR : ',IDATEF(7)
            IDATEF(7)=IDATEF(7)*24
            WRITE(NULOUT,*) ' SOIT EN HEURE : ',IDATEF(7)
          ELSE
            WRITE(NULOUT,*) ' VALEUR NON ADMISE POUR IDATEF(6) : ',
     &       IDATEF(6)
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
          ENDIF
          IAN=NCCAA(NINDAT)
          IJOUR=NDD(NINDAT)
          WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IJOUR,' ',
     &      IMOI,' ',IAN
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
     &       ' TYPE D IDENTIFICATEUR NON PREVU : CLIDEN  : ',
     &       CLIDEN
          ENDIF
          NDATGU=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)
          NRESGU=IDATEF(4)*100+IDATEF(5)
          IF (IDATEF(9).EQ.10.OR.IDATEF(9).EQ.0) THEN
            IF (IDATEF(7).EQ.0) THEN
              WRITE(UNIT=NULOUT,FMT='(A45)')
     &          ' LE GUESS EST UNE ANALYSE NON INITIALISEE    '
              NECHGU=0
            ELSE
              NECHGU=IDATEF(7)
            ENDIF
          ELSEIF (IDATEF(9).EQ.1) THEN
            IF (IDATEF(7).NE.0) THEN
              WRITE(UNIT=NULOUT,FMT='(A45)')
     &         ' INCOHERENCE ON A UNE ANALYSE                '
              CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
            ENDIF
            WRITE(UNIT=NULOUT,FMT='(A45)')
     &       ' LE GUESS EST UNE ANALYSE INITIALISEE        '
            NECHGU=0
          ELSE
            CALL ABOR1('SUGRIDADM: ABOR1 CALLED')
          ENDIF
        ENDIF
        IF (LLFICP) THEN
          WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
          IF (LLPOLE) THEN
            WRITE(NULOUT,FMT='(A)') ' MODEL CONTAINS POLES '
            KDEB2=0
            KFIN=NDGLG+1
          ELSE
            WRITE(NULOUT,FMT='(A)') ' MODEL DOES NOT CONTAINS POLES '
            KDEB2=1
            KFIN=NDGLG
          ENDIF
        ELSE
          WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
          KDEB2=1
          KFIN=NDGLG
        ENDIF
        IF (LLFICP.AND..NOT.LLPOLE ) THEN
          IINDEX=NLOENG(1)
        ELSE
          IINDEX=0
        ENDIF

        IF (LELAM) THEN
          KDEB2=1
          KFIN=NDGLG
        ENDIF

        WRITE(NULOUT,*) ' SETUP OF GRIDPOINT FIELDS, NFLDPTP :',NFLDPTP

      ENDIF   !  MYPROC.LE.NSTRIN

!     ------------------------------------------------------------------

!     3.    READ IN PROGNOSTIC FIELDS.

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
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL FACILE(IREP,IUNTIN,COCEAN(JC,JV)(1:4),1,
     &         COCEAN(JC,JV)(5:),ZREALG,.FALSE.)
              IROF=1
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOENG(JGL)
                  ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                  IROF=IROF+1
                ENDDO
                INDEX=INDEX+NLOENG(JGL)
              ENDDO
              WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &         '' INTO OCEAN '',I2.2,1X,I2.2,1X,I3.3)') COCEAN(JC,JV),
     &  JC,JV,
     &         NFLDPTP(IFIELD)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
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
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL FACILE(IREP,IUNTIN,CSOILB(JC,JV)(1:4),1,
     &         CSOILB(JC,JV)(5:),ZREALG,.FALSE.)
              IROF=1
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOENG(JGL)
                  ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                  IROF=IROF+1
                ENDDO
                INDEX=INDEX+NLOENG(JGL)
              ENDDO
              WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &         '' INTO SOILB '',I2.2,1X,I2.2,1X,I3.3)') CSOILB(JC,JV),
     &  JC,JV,
     &         NFLDPTP(IFIELD)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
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
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL FACILE(IREP,IUNTIN,CVEGET(JC,JV)(1:4),1,
     &         CVEGET(JC,JV)(5:),ZREALG,.FALSE.)
              IROF=1
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOENG(JGL)
                  ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                  IROF=IROF+1
                ENDDO
                INDEX=INDEX+NLOENG(JGL)
              ENDDO
              WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &         '' INTO VEGET '',I2.2,1X,I2.2,1X,I3.3)') CVEGET(JC,JV),
     &  JC,JV,
     &         NFLDPTP(IFIELD)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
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
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL FACILE(IREP,IUNTIN,CSNOWC(JC,JV)(1:4),1,
     &         CSNOWC(JC,JV)(5:),ZREALG,.FALSE.)
              IROF=1
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOENG(JGL)
                  ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                  IROF=IROF+1
                ENDDO
                INDEX=INDEX+NLOENG(JGL)
              ENDDO
              WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &         '' INTO SNOWC '',I2.2,1X,I2.2,1X,I3.3)') CSNOWC(JC,JV),
     &  JC,JV,
     &         NFLDPTP(IFIELD)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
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
          IFLD(INUM)=IFIELD
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,CSNOWG(JV)(1:4),1,
     &                  CSNOWG(JV)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=KDEB2,KFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &    '' INTO SNOWG '',I2.2,1X,I3.3)') CSNOWG(JV),JV,
     &         NFLDPTP(IFIELD)
            CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
            PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
          ENDIF
        ENDIF
      ENDDO

!*       3.6   RESVR

      DO JV=1,NVRS
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CRESVR(JV).NE.'                ') THEN
          INUM=INUM+1
          IFLD(INUM)=IFIELD
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,CRESVR(JV)(1:4),1,
     &                  CRESVR(JV)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=KDEB2,KFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &    '' INTO RESVR '',I2.2,1X,I3.3)') CRESVR(JV),JV,
     &          NFLDPTP(IFIELD)
            CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
            PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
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
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL FACILE(IREP,IUNTIN,CWAVES(JC,JV)(1:4),1,
     &         CWAVES(JC,JV)(5:),ZREALG,.FALSE.)
              IROF=1
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOENG(JGL)
                  ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                  IROF=IROF+1
                ENDDO
                INDEX=INDEX+NLOENG(JGL)
              ENDDO
              WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &         '' INTO WAVES '',I2.2,1X,I2.2,1X,I3.3)') CWAVES(JC,JV),
     &  JC,JV,
     &         NFLDPTP(IFIELD)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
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
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL FACILE(IREP,IUNTIN,CEXTRP(JC,JV)(1:4),1,
     &         CEXTRP(JC,JV)(5:),ZREALG,.FALSE.)
              IROF=1
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOENG(JGL)
                  ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                  IROF=IROF+1
                ENDDO
                INDEX=INDEX+NLOENG(JGL)
              ENDDO
              WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &         '' INTO EXTRP '',I2.2,1X,I2.2,1X,I3.3)') CEXTRP(JC,JV),
     &  JC,JV,
     &         NFLDPTP(IFIELD)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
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
          IFLD(INUM)=IFIELD
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            IF (NCONF.EQ.701) THEN
              CALL LFINFO(IREP,IUNTIN,CXTRP2(JV),ILEN,IPOS)
              IF (ILEN.LE.0) WRITE(0,'(A,I2)')
     &         'Attention flux manquant mis a 0 : ',JV
            ELSE
              ILEN=1
            ENDIF
            IF (ILEN.GT.0) THEN
              CALL FACILE(IREP,IUNTIN,CXTRP2(JV)(1:4),1,
     &         CXTRP2(JV)(5:),ZREALG,.FALSE.)
            ELSE
              DO J=1,NDLON*(NDGL+2)
                ZREALG(J)= 0.
              ENDDO
            ENDIF
            IROF=1
            DO JGL=KDEB2,KFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &       '' INTO XTRP2 '',I2.2,1X,I3.3)') CXTRP2(JV),JV,
     &       NFLDPTP(IFIELD)
            CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
            PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
          ENDIF
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!        4.    READ IN CLIMATOLOGICAL FIELDS.
!              ------------------------------

!*       4.1   VARSF

      DO JV=1,NVSF
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CVARSF(JV).NE.'                '.AND..NOT.LMCC01) THEN
          INUM=INUM+1
          IFLD(INUM)=IFIELD
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,CVARSF(JV)(1:4),1,
     &                  CVARSF(JV)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=KDEB2,KFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &    '' INTO VARSF '',I2.2,1X,I3.3)') CVARSF(JV),JV,
     &          NFLDPTP(IFIELD)
            CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
            PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
          ENDIF
        ENDIF
      ENDDO

!*       4.2   VCLIP

      DO JV=1,NVCLIP
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CVCLIP(JV).NE.'                '.AND..NOT.LMCC01) THEN
          INUM=INUM+1
          IFLD(INUM)=IFIELD
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,CVCLIP(JV)(1:4),1,
     &                  CVCLIP(JV)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=KDEB2,KFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &    '' INTO VCLIP '',I2.2,1X,I3.3)') CVCLIP(JV),JV,
     &          NFLDPTP(IFIELD)
            CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
            PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
          ENDIF
        ENDIF
      ENDDO

!*       4.3   VCLIV

      DO JV=1,NVCLIV
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF (CVCLIV(JV).NE.'                '.AND..NOT.LMCC01) THEN
          INUM=INUM+1
          IFLD(INUM)=IFIELD
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,CVCLIV(JV)(1:4),1,
     &                  CVCLIV(JV)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=KDEB2,KFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
            PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
          ENDIF
        ENDIF
      ENDDO

      INUMGRID=INUM

!     ------------------------------------------------------------------

!*       5.  CLOSE FILE
!            ----------
      IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ENDIF

!     ------------------------------------------------------------------

!*    PART FOR RECEIVING THE FIELDS

      DO INUM=1,INUMGRID
        IF (NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0.0) GOTO 888
        IF (NAGDIO(1,INUM).NE.MYPROC) THEN
          IFIELD=IFLD(INUM)
          CALL DISGRID(INUM,1,NGPTOT,PFIELD(1,IFIELD))
        ENDIF
 888    CONTINUE
      ENDDO

!    Reorganisation of pfields in the ALADIN case

      IF (LELAM) THEN
        ZFIELD=PFIELD
        PFIELD=0.
        CALL EFLEXG(ZFIELD,PFIELD,KGP)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRIDADM
