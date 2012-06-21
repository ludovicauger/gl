SUBROUTINE EWRMLPPSM(CDCONF)

!**** *EWRMLPPSM*  - Routine to write out a basic history file at model levels

!     Purpose.
!     --------
!           Create an history file containing all the necessary information
!     to start the model (similar to EFEERIE and EDACTYLO).
!     This file can also be used for post-prossessing at model levels.
!     This is not a restart file (fluxes are not yet in it), but
!     the routine can be modified in order to create restart files.
!           Yet, for the e601 configuration, this routine is used
!     to write an FA-file which contains the spectral fields of the
!     singular vector (only the dominating one, for the moment).
!     This SV-file is for sure not a restart file.

!***   Interface.
!     ----------
!        *CALL* *EWRMLPPSM(CDCONF)*

!        Explicit arguments :
!        --------------------
!        CDCONF : Configuration of call.

!        Implicit arguments :
!        --------------------
!        The state variables of the model.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!                    ABORT
!                    ECHIEN
!                    FAIENC    (Logiciel de Fichier ARPEGE)
!                    FADIES
!                    FAIRME
!                    FAITOU
!                    LFILAF
!                    LFIMST
!       MIOBUFR
!       MIOSREC
!       SC2RDG
!       SC2WRG

!     Reference.
!     ----------
!        ARPEGE/ALADIN  documentation

!     Author.
!     -------
!        S.Malardel

!     Modifications.
!     --------------
!        Original : 93-03-05
!        Modified : 95-06-12 F90-LD
!        Modified : 96-02-01 A. Horanyi reordering of spectral arrays
!                   96-12-09 g. radnoti: optional spec. packing
!        Modified : 98-04-06 R. El Khatib No packing for surface geopotential
!        Modified : 98-05-13 C. Fischer add SV writing if NCONF=601
!        Modified : 98-03-31 R. El Khatib Replace ESPVDUV+ESPEREE/EREESPE by EVDUVGEO
!        Modified : 98-09-10 C. Fischer: change name of passive tracers
!        Modified : 00-07-11 D. Giard : temporary file 8 for finalisation
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NTRJSH   ,NULHWF
USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEV    ,NFTHER   ,&
            &NFPASS   ,NFLSUR   ,NSPEC2   ,NS3D     ,NS2D     ,&
            &LSPQ     ,LSPL     ,LSPI     ,NSEFRE
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVOC     ,NVSO     ,&
            &NVEG     ,NVSC     ,NVSG     ,NVRS     ,NVWV     ,&
            &NVXP     ,NVXP2    ,NCOC     ,NCSS     ,NCSV     ,&
            &NCSN     ,NCWV     ,NCXP     ,NVSF     ,NVCLIP   ,&
            &NVCLIV   ,NVDIAG   ,NVCAN
USE YOMCST   , ONLY : RDAY
USE YOMGEM   , ONLY : NGPTOTG   ,NLOEN    ,NBDYSZ   ,NSTAGP
USE YOMGC    , ONLY : GM
USE YOMLAP   , ONLY : NSPINDX
USE YOMCT0   , ONLY : NCONF    ,LIOGPP   ,LSPRT    ,LNHDYN   ,&
            &LFBDAP   ,LMESSP   ,LCANARI  ,LRPLANE
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMOP    , ONLY : CFNSH    ,CNMCA    ,CFNGR    ,CFNHWF   ,&
            &LINC     ,NLPATH   ,CFANS
USE YOMXFU   , ONLY : LXFU
USE YOMCFU   , ONLY : LCUMFU
USE YOMMCC   , ONLY : LMCC01
USE YEMCT0   , ONLY : NGRSP
USE YOMCT3   , ONLY : NSTEP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSV     ,SPSP     ,SPOR
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMDYN   , ONLY : SITLAF   ,SIDPHI   ,TSTEP
USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,NEXPBGP
USE YOMPHY   , ONLY : LSOLV
USE YOMPHYDS , ONLY : COCEAN   ,CSOILB   ,CVEGET   ,CSNOWC   ,&
            &CSNOWG   ,CRESVR   ,CWAVES   ,CEXTRP   ,CXTRP2   ,&
            &CVARSF   ,CVCLIP   ,CVCLIV   ,CVDIAG   ,CCANRI   ,&
            &NFLDPTP
USE YOMVAR   , ONLY : NSIM4D   ,LTWGRA   ,LTWLCZ
USE YOMINI   , ONLY : LINITER


IMPLICIT NONE


!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPMAXFL

PARAMETER (JPMAXFL=11)

CHARACTER CLFGRA*16,CLFSV*16
CHARACTER CDCONF*1,CLFNSH*210,CLNPASS*16
CHARACTER CLINC*4,CLHER(NFTHER)*16
REAL_B :: ZREAL(NGPTOTG,JPMAXFL)
REAL_B :: ZUVR(NBDYSZ,NFLEV),ZSPEC(NSPEC2)
REAL_B :: ZSPU(NFLSUR,NSPEC2),ZSPV(NFLSUR,NSPEC2)
REAL_B :: ZDATA(NSEFRE)
INTEGER_M :: IDATEF(11)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBF, ICHUNKS, IDMOPL, IEF, IFCAN, IFIELD,&
             &IFIELDST, IFIELM, IFISBA, IFLDSCH, IFPT, &
             &IFTHER, IINC, ILPT, IMTS, INBARI, INBARP, &
             &INBCSP, INBPDG, IND, INF, INGRIB, INGRIG, &
             &INIMES, IPTS, IPUILA, IREP, ISEC, ISPD, ISTRON, &
             &ISVD, JC, JCH, JGL, JJ, JLEV, JLON, JSE, &
             &JSP, JV, JVAR


#include "fcttim.h"
INTERFACE
#include "evduvgeo.h"
#include "extgpf.h"
END INTERFACE

!      -----------------------------------------------------------
!*       1.    Preparations
!              ------------

IF (LMESSP) THEN
  CALL EWRMLPPDM(CDCONF)
  RETURN
ENDIF

!*       1.1   OPEN FILE.

IINC=0

IF (LTWGRA) THEN

  CLFGRA=CFNGR
  IF (NSTEP < 0) THEN
    CLFGRA(10:10)='-'
    IINC=ABS(NSTEP)
  ELSEIF (NCONF/100 == 1) THEN
    IMTS=NINT(REAL(NSTEP,JPRB)*TSTEP/60._JPRB)
    IINC=(IMTS/60)*100+MOD(IMTS,60)
  ELSE
    IINC=NSTEP
  ENDIF
  WRITE(CLFGRA(7:9),'(I3.3)') NSIM4D
  WRITE(CLFGRA(11:14),'(I4.4)') IINC
  WRITE(NULOUT,'('' WRITE GRADIENT ON FILE '',A16)') CLFGRA
  INBARP = NFLEV * NS3D + NS2D
  INIMES = 0
  INBARI = 0
  CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFGRA,'UNKNOWN',&
   &.TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)

ELSEIF (LTWLCZ) THEN

  CLFSV="SVARPE000+0000"
  IF (NSTEP < 0) THEN
    CLFSV(10:10)='-'
    IINC=ABS(NSTEP)
  ELSEIF (NCONF/100 == 6) THEN
    IMTS=NINT(REAL(NSTEP,JPRB)*TSTEP/60._JPRB)
    IINC=(IMTS/60)*100+MOD(IMTS,60)
  ELSE
    IINC=NSTEP
  ENDIF
  WRITE(CLFSV(7:9),'(I3.3)') NSIM4D
  WRITE(CLFSV(11:14),'(I4.4)') IINC
  WRITE(NULOUT,'('' WRITE SV '',I2, '' ON FILE '',A16)')NSIM4D,CLFSV
  INBARP = NFLEV * NS3D + NS2D
  INIMES = 0
  INBARI = 0
  CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFSV,'UNKNOWN',&
   &.TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)

ELSEIF (LINITER) THEN

  CLFNSH = CFANS
  INBARP = NGPP + NFLEV * NS3D + NS2D
  INIMES = 0
  INBARI = 0
  CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFNSH,'UNKNOWN',&
   &.TRUE.,.TRUE., INIMES,INBARP,INBARI,CNMCA)

ELSE

  CLFNSH(1:NLPATH+4)=CFNSH(1:NLPATH+4)
  IF (NSTEP < 0) THEN
    WRITE(CLFNSH(NLPATH+5:),'(I5.4)') NSTEP
  ELSE
    IF (LINC) THEN
      IF (CDCONF == 'P'.OR.CDCONF == 'X') THEN
        IINC=NINT(REAL(NSTEP-1,JPRB)*TSTEP/3600._JPRB)
      ELSE
        IINC=NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
      ENDIF
    ELSE
      IF (CDCONF == 'P'.OR.CDCONF == 'X') THEN
        IINC=NSTEP-1
      ELSE
        IINC=NSTEP
      ENDIF
    ENDIF
    WRITE(CLFNSH(NLPATH+5:),'(''+'',I4.4)') IINC
  ENDIF
  INBARP = NFLEV * NS3D + NS2D
  INIMES = 0
  INBARI = 0
  CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFNSH,'UNKNOWN',&
   &.TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)

ENDIF

!*       1.2   DECIDE ON SUITABLE TIME UNIT.

ISEC=NINT(REAL(NSTEP,JPRB)*TSTEP)

!    YEAR
IDATEF(1) = NINDAT / 10000
!    MONTH
IDATEF(2) = (NINDAT - 10000*IDATEF(1) ) / 100
!    DAY IN THE MONTH
IDATEF(3) = NINDAT - 10000*IDATEF(1) - 100*IDATEF(2)
!    HOUR IN THE DAY   (0 OR 12)
IDATEF(4) = NSSSSS / 3600
!    MINUTE IN THE HOUR  (0)
IDATEF(5) = 0

ISEC=ISEC/3600
IF (ISEC <= 0) THEN
!  ANALYSE INITIALISEE
  IDATEF(6) = 1
  IDATEF(7) = 0
  IDATEF(8) = 0
  IDATEF(9) = 1
ELSE
!  PREVISION A N HEURES D ECHEANCE (OU A N JOURS)
  IF (ISEC < 65000) THEN
    IDATEF(6) = 1
    IDATEF(7) = ISEC
  ELSE
    IDATEF(6) = 2
    IDATEF(7) = ISEC/24
  ENDIF
  IDATEF(8) = 0
  IDATEF(9) = 10
ENDIF
IDATEF(10) = 0
IDATEF(11) = 0
CALL FANDAR(IREP,NTRJSH,IDATEF)

!      -----------------------------------------------------------
!*       2.    grid-point fields
!              -----------------

! GP fields are not written in a SV file

IF (NCONF /= 601) THEN

!*       2.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IFPT=NLOEN(1)+1
  IPTS=0
  DO JGL=1,NDGL
    IPTS=IPTS+NLOEN(JGL)
  ENDDO
  ILPT=IFPT+IPTS-1

  IFIELDST=NGPP+NVSF+NVCLIP+NVCLIV+NVDIAG
  IFLDSCH=JPMAXFL
  ICHUNKS=(IFIELDST-1)/IFLDSCH+1

  DO JCH=1,ICHUNKS
    IBF=(JCH-1)*IFLDSCH+1
    IEF=MIN(JCH*IFLDSCH,IFIELDST)
    INF=IEF-IBF+1
    CALL EXTGPF(INF,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,&
     &GPPBUF,NLENGPPB,NSTAGPPB,NFLDPTP,IBF,&
     &NPCKFGP,NEXPBGP,ZREAL)


!*       2.2   WRITE PRONOSTIC GRID POINT FIELDS

!*       2.2.1  OCEAN

    IFIELD=0
    DO JC=1,NCOC
      DO JV=1,NVOC
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(COCEAN(JC,JV) /= '                ') THEN
            CALL FAIENC(IREP,NTRJSH,COCEAN(JC,JV)(1:4),1,&
             &COCEAN(JC,JV)(5:),ZREAL(1,IFIELM),.FALSE.)
            WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
             &'' FROM OCEAN '',I2.2,1X,I2.2,1X,I3.3)') COCEAN(JC,JV),&
             &JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDIF
      ENDDO
    ENDDO

!*       2.2.2  SOILB

    DO JC=1,NCSS
      DO JV=1,NVSO
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(CSOILB(JC,JV) /= '                ') THEN
            CALL FAIENC(IREP,NTRJSH,CSOILB(JC,JV)(1:4),1,&
             &CSOILB(JC,JV)(5:),ZREAL(1,IFIELM),.FALSE.)
            WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
             &'' FROM  SOILB '',I2.2,1X,I2.2,1X,I3.3)') CSOILB(JC,&
             &JV),JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDIF
      ENDDO
    ENDDO

!*       2.2.3  VEGET

    DO JC=1,NCSV
      DO JV=1,NVEG
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(CVEGET(JC,JV) /= '                ') THEN
            CALL FAIENC(IREP,NTRJSH,CVEGET(JC,JV)(1:4),1,&
             &CVEGET(JC,JV)(5:),ZREAL(1,IFIELM),.FALSE.)
            WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
             &'' FROM VEGET '',I2.2,1X,I2.2,1X,I3.3)') CVEGET(JC,JV),&
             &JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDIF
      ENDDO
    ENDDO

!*       2.2.4  SNOWC

    DO JC=1,NCSN
      DO JV=1,NVSC
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(CSNOWC(JC,JV) /= '                ') THEN
            CALL FAIENC(IREP,NTRJSH,CSNOWC(JC,JV)(1:4),1,&
             &CSNOWC(JC,JV)(5:),ZREAL(1,IFIELM),.FALSE.)
            WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
             &'' FROM SNOWC '',I2.2,1X,I2.2,1X,I3.3)') CSNOWC(JC,JV),&
             &JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDIF
      ENDDO
    ENDDO

!*       2.2.5  SNOWG

    DO JV=1,NVSG
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CSNOWG(JV) /= '                ') THEN
          CALL FAIENC(IREP,NTRJSH,CSNOWG(JV)(1:4),1,&
           &CSNOWG(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
          WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
           &'' FROM SNOWG '',I2.2,1X,I3.3)') CSNOWG(JV),JV,&
           &NFLDPTP(IFIELD)
        ENDIF
      ENDIF
    ENDDO

!*       2.2.6  RESVR

    DO JV=1,NVRS
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CRESVR(JV) /= '                ') THEN
          CALL FAIENC(IREP,NTRJSH,CRESVR(JV)(1:4),1,&
           &CRESVR(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
          WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
           &'' FROM RESVR '',I2.2,1X,I3.3)') CRESVR(JV),JV,&
           &NFLDPTP(IFIELD)
        ENDIF
      ENDIF
    ENDDO

!*       2.2.7  WAVES

    DO JC=1,NCWV
      DO JV=1,NVWV
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(CWAVES(JC,JV) /= '                ') THEN
            CALL FAIENC(IREP,NTRJSH,CWAVES(JC,JV)(1:4),1,&
             &CWAVES(JC,JV)(5:),ZREAL(1,IFIELM),.FALSE.)
            WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
             &'' INTO WAVES '',I2.2,1X,I2.2,1X,I3.3)') CWAVES(JC,JV),&
             &JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDIF
      ENDDO
    ENDDO

!*       2.3.8  EXTRP

    DO JC=1,NCXP
      DO JV=1,NVXP
        IFIELD=IFIELD+1
        IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
          IFIELM=IFIELD-IBF+1
          IF(CEXTRP(JC,JV) /= '                ') THEN
            CALL FAIENC(IREP,NTRJSH,CEXTRP(JC,JV)(1:4),1,&
             &CEXTRP(JC,JV)(5:),ZREAL(1,IFIELM),.FALSE.)
            WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
             &'' INTO EXTRP '',I2.2,1X,I2.2,1X,I3.3)') CEXTRP(JC,JV),&
             &JC,JV,NFLDPTP(IFIELD)
          ENDIF
        ENDIF
      ENDDO
    ENDDO

!*       2.2.9  XTRP2

    DO JV=1,NVXP2
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CXTRP2(JV) /= '                ') THEN
          CALL FAIENC(IREP,NTRJSH,CXTRP2(JV)(1:4),1,&
           &CXTRP2(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
          WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
           &'' INTO XTRP2 '',I2.2,1X,I3.3)') CXTRP2(JV),JV,&
           &NFLDPTP(IFIELD)
        ENDIF
      ENDIF
    ENDDO

!*       2.2.10 CLS FIELDS (for CANARI only)

    IF (LCANARI.AND.LSOLV) THEN
      IFISBA=5
    ELSE
      IFISBA=0
    ENDIF
    IFCAN=NVCAN-IFISBA
    DO JC=1,IFCAN
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CCANRI(JC) /= '                '.AND.&
         &CCANRI(JC) /= 'SURFANALYSISMASK'.AND.&
         &CCANRI(JC) /= 'SURFSST.CLIM.   '     ) THEN
          IF (LRPLANE) THEN
            IF (CCANRI(JC) == 'CLSVENT.ZONAL   '.OR.&
             &CCANRI(JC) == 'CLSVENT.MERIDIEN'    ) THEN
              IND=0
              DO JGL = 1 , NDGL
                DO JLON = 1 , NLOEN(JGL)
                  ZREAL(IND+JLON,IFIELM)=&
                   &ZREAL(IND+JLON,IFIELM)*GM(JLON+NSTAGP(JGL))
                ENDDO
                IND=IND+NLOEN(JGL)
              ENDDO
            ENDIF
          ENDIF
          CALL FAIENC(IREP,NTRJSH,CCANRI(JC)(1:4),0,&
           &CCANRI(JC)(5:),ZREAL(1,IFIELM),.FALSE.)
          WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
           &'' FROM CANRI '',I2.2,1X,I2.2,1X,I3.3)')&
           &CCANRI(JC),JC,NFLDPTP(IFIELD)
        ENDIF
      ENDIF
    ENDDO
    IFIELD=IFIELD+IFISBA

!*       2.3   WRITE CLIMATOLOGICAL FIELDS

!*       2.3.1  VARSF

    DO JV=1,NVSF
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CVARSF(JV) /= '                '.AND..NOT.LMCC01) THEN
          CALL FAIENC(IREP,NTRJSH,CVARSF(JV)(1:4),1,&
           &CVARSF(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
          WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
           &'' FROM VARSF '',I2.2,1X,I3.3)') CVARSF(JV),JV,&
           &NFLDPTP(IFIELD)
        ENDIF
      ENDIF
    ENDDO

!*       2.3.2  VCLIP

    DO JV=1,NVCLIP
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CVCLIP(JV) /= '                '.AND..NOT.LMCC01) THEN
          CALL FAIENC(IREP,NTRJSH,CVCLIP(JV)(1:4),1,&
           &CVCLIP(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
          WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
           &'' FROM VCLIP '',I2.2,1X,I3.3)') CVCLIP(JV),JV,&
           &NFLDPTP(IFIELD)
        ENDIF
      ENDIF
    ENDDO

!*       2.3.3  VCLIV

    DO JV=1,NVCLIV
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CVCLIV(JV) /= '                '.AND..NOT.LMCC01) THEN
          CALL FAIENC(IREP,NTRJSH,CVCLIV(JV)(1:4),1,&
           &CVCLIV(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
          WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
           &'' FROM VCLIV '',I2.2,1X,I3.3)') CVCLIV(JV),JV,&
           &NFLDPTP(IFIELD)
        ENDIF
      ENDIF
    ENDDO

!*       2.3.4  VDIAG

    DO JV=1,NVDIAG
      IFIELD=IFIELD+1
      IF(IFIELD >= IBF.AND.IFIELD <= IEF) THEN
        IFIELM=IFIELD-IBF+1
        IF(CVCLIV(JV) /= '                ') THEN
          CALL FAIENC(IREP,NTRJSH,CVDIAG(JV)(1:4),1,&
           &CVDIAG(JV)(5:),ZREAL(1,IFIELM),.FALSE.)
          WRITE(NULOUT,'(2X,A,'' WRITTEN TO ARPEGE FILE'',&
           &'' FROM VDIAG '',I2.2,1X,I3.3)') CVDIAG(JV),JV,&
           &NFLDPTP(IFIELD)
        ENDIF
      ENDIF
    ENDDO

  ENDDO

!  End of test NCONF.NE.601
ENDIF

!     ------------------------------------------------------------------
!*       3.    spectral fields
!              ---------------

!*       3.1   SET PACKING/ NONE PACKING

CALL FAVEUR (IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)

INGRIG=NGRSP
CALL FAGOTE (IREP,NTRJSH,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)

!*       3.2   WRITE 2 D FIELDS

DO JSP=1,NSEFRE
  ZDATA(JSP)=SPSP(NSPINDX(JSP))
ENDDO
CALL FAIENC(IREP,NTRJSH,'SURF',1,'PRESSION',ZDATA,.TRUE.)

DO JSP=1,NSEFRE
  ZDATA(JSP)=SPOR(NSPINDX(JSP))
ENDDO
CALL FAVEUR(IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
INGRIG=0
CALL FAGOTE(IREP,NTRJSH,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
CALL FAIENC(IREP,NTRJSH,'SPECSURF',1,'GEOPOTENTIEL',ZDATA,.TRUE.)
CALL FAGOTE(IREP,NTRJSH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)

!*       3.3   READ 3 D FIELDS

!*       3.3.1  PASSAGE AU VENT PHYSIQUE

CALL EVDUVGEO(NFLSUR,NFLEV,SPVOR,SPDIV,SPUB,SPVB,ZSPU,ZSPV)

!*       3.3.2  WRITE THE FIELD

DO JLEV=1,NFLEV
  DO JSP=1,NSEFRE
    ZDATA(JSP)=ZSPU(JLEV,NSPINDX(JSP))
  ENDDO
  CALL FAIENC(IREP,NTRJSH,'S',JLEV,'WIND.U.PHYS',ZDATA,.TRUE.)
  DO JSP=1,NSEFRE
    ZDATA(JSP)=ZSPV(JLEV,NSPINDX(JSP))
  ENDDO
  CALL FAIENC(IREP,NTRJSH,'S',JLEV,'WIND.V.PHYS',ZDATA,.TRUE.)
ENDDO

!*       3.3.3  CODE AND WRITE OUT THERMODYNAMIC VARIABLES.

IFTHER=0
IF (NFTHER >= 1) THEN
  IF (.NOT.LSPRT) THEN
    IFTHER=IFTHER+1
    CLHER(IFTHER)='TEMPERATURE     '
  ENDIF
  IF (LSPQ) THEN
    IFTHER=IFTHER+1
    CLHER(IFTHER)='HUMI.SPECIFIQUE '
  ENDIF
  IF (LSPL) THEN
    IFTHER=IFTHER+1
    CLHER(IFTHER)='EAU.LIQ.SP      '
  ENDIF
  IF (LSPI) THEN
    IFTHER=IFTHER+1
    CLHER(IFTHER)='EAU.SOL.SP      '
  ENDIF
  IF (LNHDYN) THEN
    IFTHER=IFTHER+1
    CLHER(IFTHER)='PRESS.DEPARTURE '
    ISPD=IFTHER
    IFTHER=IFTHER+1
    CLHER(IFTHER)='VERTIC.DIVERGENC'
    ISVD=IFTHER
  ENDIF
  IF (IFTHER < NFTHER) THEN
    DO JVAR=IFTHER+1,NFTHER
      WRITE(UNIT=CLHER(JVAR),FMT='(''THERMODY'',I4.4)') JVAR
    ENDDO
  ENDIF
ENDIF

DO JVAR=1,NFTHER
  IF(LNHDYN) THEN
    IF(JVAR == ISPD) THEN
      DO JLEV=1,NFLEV
        DO JJ=1,NSPEC2
          ZSPEC(JJ)=SPHV(JLEV,NSPINDX(JJ),JVAR)*SITLAF(JLEV)
        ENDDO
        CALL FAIENC(IREP,NTRJSH,'S',JLEV,CLHER(JVAR),ZSPEC,.TRUE.)
      ENDDO
    ELSEIF(JVAR == ISVD) THEN
      DO JLEV=1,NFLEV
        DO JJ=1,NSPEC2
          ZSPEC(JJ)=SPHV(JLEV,NSPINDX(JJ),JVAR)*SIDPHI(JLEV)
        ENDDO
        CALL FAIENC(IREP,NTRJSH,'S',JLEV,CLHER(JVAR),ZSPEC,.TRUE.)
      ENDDO
    ELSE
      DO JLEV=1,NFLEV
        DO JJ=1,NSPEC2
          ZSPEC(JJ)=SPHV(JLEV,NSPINDX(JJ),JVAR)
        ENDDO
        CALL FAIENC(IREP,NTRJSH,'S',JLEV,CLHER(JVAR),ZSPEC,.TRUE.)
      ENDDO
    ENDIF
  ELSE
    DO JLEV=1,NFLEV
      DO JJ=1,NSPEC2
        ZSPEC(JJ)=SPHV(JLEV,NSPINDX(JJ),JVAR)
      ENDDO
      CALL FAIENC(IREP,NTRJSH,'S',JLEV,CLHER(JVAR),ZSPEC,.TRUE.)
    ENDDO
  ENDIF
ENDDO

!*        3.3.4  PASSIVE SCALARS

DO JLEV=1,NFLEV
  DO JVAR=1,NFPASS
    WRITE(UNIT=CLNPASS,FMT='(''#'',I3.3,''.SCALAR '')') JVAR
    DO JSE=1,NSPEC2
      ZSPEC(JSE)=SPSV(JLEV,NSPINDX(JSE),JVAR)
    ENDDO
    CALL FAIENC(IREP,NTRJSH,'S',JLEV,CLNPASS,ZSPEC,.TRUE.)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
!*       4.    WRITE INSTANTANEOUS DIAGNOSTICS
!              -------------------------------

IF (LXFU.AND.LFBDAP.AND.&
    &(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'X')) THEN
  CALL WRXFUSM(NTRJSH)
ENDIF

!     ------------------------------------------------------------------
!*       5.    WRITE CUMULATED DIAGNOSTICS
!              ---------------------------

IF (LCUMFU.AND.LFBDAP.AND.&
    &(((CDCONF == 'A'.OR.CDCONF == 'F').AND.(NSTEP > 0)).OR.&
    &(CDCONF == 'G'))) THEN
  CALL WRFUSM(NTRJSH)
ENDIF

!     ------------------------------------------------------------------
!*       6.    CLOSE FILE AND UPDATE WITNESS FILE
!              ----------------------------------

CALL FAIRME(IREP,NTRJSH,'UNKNOWN')
IF ((NSTEP >= 0).AND.(CDCONF == 'A'.OR.CDCONF == 'F'.OR.&
    &CDCONF == 'P'.OR.CDCONF == 'X')) THEN
  OPEN (UNIT=NULHWF,FILE=CFNHWF,FORM='FORMATTED')
  REWIND(NULHWF)
  WRITE(CLINC,'(I4.4)') IINC
  WRITE(NULHWF,'(A4)') CLINC
  CLOSE(UNIT=NULHWF,STATUS='KEEP')
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE EWRMLPPSM
