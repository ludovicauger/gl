      SUBROUTINE WRSFPSM(CDCONF)


      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NULFP01
      USE YOMCT0   , ONLY : CNMEXP   ,LIOGAUX  ,LELAM
      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NSMAX    ,NSEFRE   ,
     &            NFPAUXB  ,NFPSPA   ,NFPSPD   ,NUMP
      USE PARFPOS  , ONLY : JPOSLEN  ,JPOSDIR
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,NCSP3DS  ,NCSP2DS
      USE YOMFPC   , ONLY : CFPIDEN  ,NFPPHY   ,NFPCFU   ,NFPXFU   ,
     &            NFPGRIB  ,LFPNORM
      USE YOMFP4L  , ONLY : NFLDAFPL ,NFLDDFPL ,NFLDFPXL ,RLEVAFPL ,
     &            RLEVDFPL ,RLEVFPXL ,NBITFPXL ,NAUXFPL  ,NAUX3FPL ,
     &            NGT0FPL  ,NGT03FPL ,NSPAFPL  ,NSPDFPL
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMOP    , ONLY : LINC
      USE YOMFPOP  , ONLY : CFPFN    ,CFPCA
      USE YOMFPSP  , ONLY : SPAFP    ,SPDFP
      USE YOMIOS   , ONLY : NIOGAUX  ,NBLIOGX  ,NIOBFGX  ,NPCKFGX  ,
     &            NEXPBGX
      USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF  ,NSTAAUXB
      USE YOMFPIOS , ONLY : NFPXFLD
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOTG
      USE YEMDIM   , ONLY : NSECPL

#ifdef DOC

!**** *WRSFPSM*  - WRITE OUT POST-PROCESSED DYNAMIC FIELDS TO ARPEGE/ALADIN FILE
!                SPECTRAL FIELDS ARE WRITTEN OUT AS SPECTRAL COEFFICIENTS ;
!                GRID-POINT FIELDS ARE WRITTEN OUT AS GRID-POINT FIELDS

!     PURPOSE.
!     --------
!        To copy the vertically post-processed fields from post-processing
!        spectral arrays or unfitted upper air array to output files

!**   INTERFACE.
!     ----------
!       *CALL* *WRSFPSM*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF : configuration of work (DM-global)

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     Calls FAITOU,LFIMST,FAUTIF,FAVEUR,FADIES,FAIRME,FANDAR,FAIENC,
!           FAGOTE,LFILAF,FAIRME,
!           SPNORMBL+SPNORMAVE or ESPNORMBL/ESPNORM1DM,EXTGPF

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95:02:28 g radnoti : aladin case
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-10-20 M.Hamrud   - Interface block for EXTGPF
!        Modified : 96-05-21 R. El Khatib (revised case aladin)
!        Modified : 96-12-08 g. radnoti - switch spectral compactage
!        Modified : 97-03    K. YESSAD  : parallelisation of FULL-POS.
!        Modified : 97-06-09 R. El Khatib (update file only if new one).
!        Modified : 97-06-10 K. YESSAD  : A-level parallelisation for 
!                   spectral computations of FULL-POS.
!        Modified : 97-10-16 K. YESSAD  : Correction of bugs for DM code.
!        Modified : 97-12-11 C. Fischer : Add espnorm1dm for DM-Aladin.
!        Modified : 98-04-06 R. El Khatib (do not pack on more than 31 bits)
!        Modified : 98-02-13 R. El Khatib DIWRSPE -> DIWRSPE+SPREORD
!        Modified : 98-08-03 R. El Khatib WRSFP -> WRSFPSM/DM
!        Modified : 98-08-03 R. El Khatib Remove poles rows
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      PARAMETER(JPMAXBIT=31)

!     DUMMY:
      CHARACTER*1,INTENT(IN) :: CDCONF

!     LOCAL:
      CHARACTER CLP*1
      CHARACTER*(JPOSDIR+4+JPOSLEN+5) CLFPFN, CLINC*4
      CHARACTER CLFNISH*13,CLLEC*16
      REAL ZREAL (NDLON*(NDGLG+2),NFPXFLD)
      INTEGER IFLDPTR(NFPAUXB)
      INTEGER IDATEF(11)

      REAL ZSNAL(NSPAFPL,NUMP)
      REAL ZSMAL(NSPAFPL,NUMP), ZSMAG(NSPAFPL,0:NSMAX), ZSA(NSPAFPL)
      REAL ZSNDL(NSPDFPL,NUMP)
      REAL ZSMDL(NSPDFPL,NUMP), ZSMDG(NSPDFPL,0:NSMAX), ZSD(NSPDFPL)
      REAL ZSPEC(NSEFRE)

      REAL,ALLOCATABLE :: ZMET(:) 

!     IFLDSCH  : number of unfitted fields to be extracted once at a time
!     ICHUNKS  : number of extraction operations to perform
!     IBF      : first field to be extracted from unfitted pp. fields buffer
!     IEF      : last field to be extracted from unfitted pp. fields buffer
!     INF      : actual number of fields to be extracted
!     ZREAL    : extracted unfitted fields
!     IFLDPTR  : array of unfitted pp. field pointers for extraction
!     IULFP    : logical unit number of output files

!     ZSNAL,ZSNDL : spectrum at constant n
!     ZSMAL,ZSMDL : spectrum at constant m
!     ZSMAG,ZSMDG : spectrum at constant m
!     ZSA,ZSD   : norm of the fields
!     ZMET      : Metric


      INTERFACE
#include "extgpf.h"
      END INTERFACE 
!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

      IF (CDCONF.EQ.'E') THEN
        CLP='P'
        ILVMX=100000
      ELSEIF (CDCONF.EQ.'U') THEN
        CLP='H'
        ILVMX=100000
      ELSEIF (CDCONF.EQ.'Y') THEN
        CLP='V'
        ILVMX=1000
      ELSEIF (CDCONF.EQ.'M') THEN
        CLP='T'
        ILVMX=1000
      ELSEIF (CDCONF.EQ.'Z') THEN
        CLP='S'
        ILVMX=1000
      ELSE
        CALL ABOR1(' WRSFPSM : UNKNOWN CONFIGURATION')
      ENDIF

      LLCPOUT=(NSPAFPL+NSPDFPL+NAUXFPL).GT.0

!     ------------------------------------------------------------------

!*       2. OPEN OUTPUT FILE AND UPDATE
!           ---------------------------

      IF (LLCPOUT) THEN

        IREP=0
        IULFP=NULFP01
        ISTEP=NSTEP
        IF (LINC) THEN
          IINC=NINT(REAL(ISTEP)*TSTEP/3600.)
        ELSE
          IINC=ISTEP
        ENDIF
        WRITE(CLINC,'(I4.4)') IINC
        ILEN=INDEX(CFPFN(1),' ')-1
        CLFPFN=CFPFN(1)(1:ILEN)//'+'//CLINC

        INBARP = NFPSPA+NFPSPD+NFPAUXB+NFPPHY+NFPCFU+NFPXFU
        INIMES = 0
        INBARI = 0

        INQUIRE(FILE=CLFPFN,EXIST=LLOLD)
        CALL FAITOU(IREP,IULFP,.TRUE.,CLFPFN,'UNKNOWN',.TRUE.,
     &   .TRUE.,INIMES,INBARP,INBARI,CFPCA(1))
        CALL LFIMST(IREP,IULFP,.FALSE.)
        CALL FAUTIF(IREP,IULFP,CFPIDEN)
        CALL FAVEUR(IREP,IULFP,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &   IDMOPL)

        CLFNISH='ICMSH'//CNMEXP(1:4)//'INIT'
        INQUIRE(FILE=CLFNISH,EXIST=LLEXIST)
        IF (LLEXIST) THEN
          IUNTIN=NINISH
          CLLEC='CADRE LECTURE   '
          INBARI=0
          CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &     .TRUE.,1,1,INBARI,CLLEC)
          CALL LFIMST(IREP,IUNTIN,.FALSE.)
          CALL FADIES(IREP,IUNTIN,IDATEF)
          CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
        ELSE
          CALL ABOR1 (' WRSFPSM : INPUT FILE NOT FOUND')
        ENDIF
        IF (IDATEF(7).EQ.0) THEN             ! Post-processing from  analysis
          ISEC=0
        ELSE                                 ! Post-processing from forecast
          IF (IDATEF(6).EQ.1) THEN
            ISEC=IDATEF(7)*3600
          ELSEIF(IDATEF(6).EQ.2) THEN
            ISEC=IDATEF(7)*3600*24
          ELSE
            ISEC=0
            CALL ABOR1 (' WRSFPSM : UNKNOWN VALUE IDATEF(6)')
          ENDIF
        ENDIF
        ISEC=ISEC+NINT(REAL(ISTEP)*TSTEP)
        ISEC=ISEC/3600
        IF (ISEC.LE.0) THEN
          IDATEF(6) = 1
          IDATEF(7) = 0
          IDATEF(8) = 0
          IF (IDATEF(9).EQ.0) THEN          ! Analysis
            IDATEF(9) = 0
          ELSE                              ! Initialized analysis
            IDATEF(9) = 1
          ENDIF
        ELSE                                 ! N hours or N days forecast
          IF (ISEC.LT.86400) THEN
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

        CALL FANDAR(IREP,IULFP,IDATEF)
 
      ENDIF

!     ------------------------------------------------------------------

!*       3. SPECTRAL FIELDS
!           ---------------

!*    3.1 COMPUTE SPECTRAL NORMS

      IF (LFPNORM.AND.NSPAFPL+NSPDFPL.GT.0) THEN
        WRITE(NULOUT,FMT='(''FULL-POS SPNORMS'')')
        IF (LELAM) THEN
          ALLOCATE(ZMET(NSECPL))
          ZMET(:)=1.
          IF (NSPAFPL.GT.0) THEN
            CALL ESPNORMBL(SPAFP,NSPAFPL,ZSA,ZAVE,ZMET,NSPAFPL,NFPSPA)
          ENDIF
          IF (NSPDFPL.GT.0) THEN
            CALL ESPNORMBL(SPDFP,NSPDFPL,ZSD,ZDVE,ZMET,NSPDFPL,NFPSPD)
          ENDIF
          DEALLOCATE(ZMET)  
        ELSE
          ALLOCATE(ZMET(0:NSMAX))
          ZMET(:)=1.
          IF (NSPAFPL.GT.0) THEN
            CALL SPNORMBL(SPAFP,ZSNAL,ZSMAL,NSPAFPL,ZMET,NSPAFPL,NFPSPA)
            ZSMAG(1:NSPAFPL,0:NSMAX)=ZSMAL(1:NSPAFPL,1:NUMP)
            CALL SPNORMAVE(ZSMAG,NSPAFPL,NSPAFPL,.FALSE.,ZSA,ZAVE) 
          ENDIF
          IF (NSPDFPL.GT.0) THEN
            CALL SPNORMBL(SPDFP,ZSNDL,ZSMDL,NSPDFPL,ZMET,NSPDFPL,NFPSPD)
            ZSMDG(1:NSPDFPL,0:NSMAX)=ZSMDL(1:NSPDFPL,1:NUMP)
            CALL SPNORMAVE(ZSMDG,NSPDFPL,NSPDFPL,.FALSE.,ZSD,ZDVE)
          ENDIF
          DEALLOCATE(ZMET)
        ENDIF
      ENDIF

!*    3.2 UNDERIVED FITTED POST-PROCESSED FIELDS

      ISPA2L=NGT0FPL-NGT03FPL

      DO JFLD=1,NSPAFPL

        IFLD=NFLDAFPL(JFLD)
        LLUPPER=(JFLD.LE.NSPAFPL-ISPA2L)
        LLSURF=.NOT.LLUPPER
        IF (LLUPPER) THEN
          IF (CLP.EQ.'V') THEN
!           Potential vorticity levels are written in deci-PVU :
            ILEV=NINT(RLEVAFPL(JFLD)*10000000.)
          ELSE
            ILEV=NINT(RLEVAFPL(JFLD))
          ENDIF
          ISBIT=NCSP3DS(IFLD)
        ELSE
          ILEV=1
          ISBIT=NCSP2DS(IFLD)
        ENDIF
        IF (ISBIT.GT.JPMAXBIT) THEN
          IFPCOD=0
        ELSE
          IFPCOD=NFPGRIB
        ENDIF

        DO JSE=1,NSEFRE
          ZSPEC(JSE)=SPAFP(JFLD,NSPINDX(JSE))
        ENDDO

        IF (IFPCOD.EQ.0) THEN
          ISBIT=INBCSP ! prevent abort in FAGOTE
        ENDIF
        CALL FAGOTE(IREP,IULFP,IFPCOD,INBPDG,ISBIT,ISTRON,IPUILA,IDMOPL)
        IF (LLUPPER) THEN
          CALL FAIENC(IREP,IULFP,CLP,ILEV,CNAM3DS(IFLD),ZSPEC,.TRUE.)
        ELSEIF(LLSURF) THEN
          CALL FAIENC(IREP,IULFP,CNAM2DS(IFLD)(1:4),ILEV,
     &     CNAM2DS(IFLD)(5:),ZSPEC,.TRUE.)
        ENDIF
        IF (LFPNORM) THEN
          ZMEAN=ZSA(JFLD)
          IF ((CLP.EQ.'P'.OR.CLP.EQ.'H').AND.LLUPPER) THEN
            WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &       CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
          ELSEIF (LLUPPER) THEN
            WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &       CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
          ELSEIF(LLSURF) THEN
            WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')
     &       CNAM2DS(IFLD),ZMEAN
          ENDIF
        ENDIF
      ENDDO

!*    3.3 DERIVED FITTED POST-PROCESSED FIELDS

      DO JFLD=1,NSPDFPL

        IFLD=NFLDDFPL(JFLD)
        IF (CLP.EQ.'V') THEN
!         Potential vorticity levels are written in deci-PVU :
          ILEV=NINT(RLEVDFPL(JFLD)*10000000.)
        ELSE
          ILEV=NINT(RLEVDFPL(JFLD))
        ENDIF
        ISBIT=NCSP3DS(IFLD)
        IF (ISBIT.GT.JPMAXBIT) THEN
          IFPCOD=0
        ELSE
          IFPCOD=NFPGRIB
        ENDIF

        DO JSE=1,NSEFRE
          ZSPEC(JSE)=SPDFP(JFLD,NSPINDX(JSE))
        ENDDO

        IF (IFPCOD.EQ.0) THEN
          ISBIT=INBCSP ! prevent abort in FAGOTE
        ENDIF
        CALL FAGOTE(IREP,IULFP,IFPCOD,INBPDG,ISBIT,ISTRON,IPUILA,IDMOPL)
        CALL FAIENC(IREP,IULFP,CLP,ILEV,CNAM3DS(IFLD),ZSPEC,.TRUE.)
        IF (LFPNORM) THEN
          ZMEAN=ZSD(JFLD)
          IF (CLP.EQ.'P'.OR.CLP.EQ.'H') THEN
            WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &        CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
          ELSE
            WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &        CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
          ENDIF
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!*       4. EXTRACT AND COPY GRID POINT UNFITTED FIELDS
!           -------------------------------------------

      IF (NAUXFPL.GT.0) THEN
        DO JF=1,NAUXFPL
          IFLDPTR(JF)=JF
        ENDDO
        IFLDSCH=NFPXFLD
        ICHUNKS=(NAUXFPL-1)/IFLDSCH+1
        IF (LFPNORM) THEN
          WRITE(NULOUT,FMT='(''FULL-POS GPNORMS'')')
        ENDIF
        DO JCH=1,ICHUNKS
          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,NAUXFPL)
          INF=IEF-IBF+1
!         5.1 Extract fields, remove poles
          CALL EXTGPF(INF,NFPAUXB,NIOGAUX,NIOBFGX,NBLIOGX,LIOGAUX,
     &     GAUXBUF,NLENAUXB,NSTAAUXB,IFLDPTR,IBF,NPCKFGX,NEXPBGX,ZREAL)
!         5.2 Writes fields of ZREAL on an ARPEGE/GRIB file, computes means.
          DO JFLD=IBF,IEF
            IFIELM=JFLD-IBF+1
            IFLD=NFLDFPXL(JFLD)
            INBIT=NBITFPXL(JFLD)
            IF (INBIT.GT.JPMAXBIT) THEN
              IFPCOD=0
            ELSE
              IFPCOD=NFPGRIB
            ENDIF
            LLUPPER=(JFLD.LE.NAUX3FPL)
            LLSURF=.NOT.LLUPPER
            IF (LLUPPER) THEN
              IF (CLP.EQ.'V') THEN
!                  Potential vorticity levels are written in deci-PVU :
                ILEV=NINT(RLEVFPXL(JFLD)*10000000.)
              ELSE
                ILEV=NINT(RLEVFPXL(JFLD))
              ENDIF
            ELSE
              ILEV=1
            ENDIF
            IF (IFPCOD.EQ.0) THEN
              INBIT=INBPDG ! prevent abort in FAGOTE
            ENDIF
            CALL FAGOTE(IREP,IULFP,IFPCOD,INBIT,INBCSP,ISTRON,IPUILA,
     &       IDMOPL)
            IF (LLUPPER) THEN
              CALL FAIENC(IREP,IULFP,CLP,ILEV,CNAM3DS(IFLD),
     &         ZREAL(1,IFIELM),.FALSE.)
            ELSEIF(LLSURF) THEN
              CALL FAIENC(IREP,IULFP,CNAM2DS(IFLD)(1:4),ILEV,
     &         CNAM2DS(IFLD)(5:),ZREAL(1,IFIELM),.FALSE.)
            ENDIF
            IF (LFPNORM) THEN
              ZMEAN=SSUM(NGPTOTG,ZREAL(1,IFIELM),1)/REAL(NGPTOTG)
              IF ((CLP.EQ.'P'.OR.CLP.EQ.'H').AND.LLUPPER) THEN
                WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &           CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
              ELSEIF (LLUPPER) THEN
                WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &           CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
              ELSEIF(LLSURF) THEN
                WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')
     &           CNAM2DS(IFLD),ZMEAN
              ENDIF
            ENDIF

          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       5. CLOSE OUTPUT FILES
!           ------------------

      IF (LLCPOUT) THEN
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IULFP,.FALSE.)
        ENDIF
        CALL FAIRME(IREP,IULFP,'UNKNOWN')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRSFPSM
