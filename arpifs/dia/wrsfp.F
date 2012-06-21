      SUBROUTINE WRSFP(CDCONF)


      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NULFP01
      USE YOMCT0   , ONLY : CNMEXP   ,NPROCA   ,NPROCB   ,LRPOLE   ,
     &            NPROC    ,LIOGAUX  ,LELAM    ,LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGSAL   ,NDGENG   ,
     &            NDLON    ,NPROMA   ,NSMAX    ,NSEFRE   ,NSPEC2G  ,
     &            NSPEC2   ,NFPAUXB  ,NFPSPA   ,NFPSPD   ,NUMP
      USE PARFPOS  , ONLY : JPOSLEN  ,JPOSDIR
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS
     &             ,CNFIS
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
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NBDYSZ   ,
     &            NGPTOTMX
      USE YOMMP    , ONLY : MYSETA   ,MYSETB
      USE YOMMPG   , ONLY : NPOSSP
      USE YEMDIM   , ONLY : NSECPL

#ifdef DOC

!**** *WRSFP*  - WRITE OUT POST-PROCESSED DYNAMIC FIELDS TO ARPEGE/ALADIN FILE
!                SPECTRAL FIELDS ARE WRITTEN OUT AS SPECTRAL COEFFICIENTS ;
!                GRID-POINT FIELDS ARE WRITTEN OUT AS GRID-POINT FIELDS

!     PURPOSE.
!     --------
!        To copy the vertically post-processed fields from post-processing
!        spectral arrays or unfitted upper air array to output files

!**   INTERFACE.
!     ----------
!       *CALL* *WRSFP*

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
!           SPNORMBL+SPNORMAVE or ESPNORMBL/ESPNORM1DM,EXTGPF,SC2RDG.
!           SUARPIO,COMMSPNORM1,OSNDGPF,ORCVGPF.
!     Is called by IOPACK.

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
      REAL,ALLOCATABLE :: ZREALL(:,:)
      REAL,ALLOCATABLE :: ZREALLL(:)
      REAL,ALLOCATABLE :: ZREALG(:)
      REAL,ALLOCATABLE :: ZGPP(:,:)
      INTEGER IFLDPTR(NFPAUXB)
      INTEGER IDATEF(11)

      REAL ZSNAL(NSPAFPL,NUMP)
      REAL ZSMAL(NSPAFPL,NUMP), ZSMAG(NSPAFPL,0:NSMAX), ZSA(NSPAFPL)
      REAL ZSNDL(NSPDFPL,NUMP)
      REAL ZSMDL(NSPDFPL,NUMP), ZSMDG(NSPDFPL,0:NSMAX), ZSD(NSPDFPL)
      REAL ZSPEC(NSEFRE)

      REAL,ALLOCATABLE :: ZSP1D(:)
      REAL,ALLOCATABLE :: ZSP1DG(:)
      REAL,ALLOCATABLE :: ZMET(:) 

!     IFIELDST : total number of unfitted fields to be extracted
!     IFLDSCH  : number of unfitted fields to be extracted once at a time
!     ICHUNKS  : number of extraction operations to perform
!     IBF      : first field to be extracted from unfitted pp. fields buffer
!     IEF      : last field to be extracted from unfitted pp. fields buffer
!     INF      : actual number of fields to be extracted
!     ZREAL    : extracted unfitted fields
!     IFLDPTR  : array of unfitted pp. field pointers for extraction
!     IULFP    : logical unit number of output files
!     IREC     : number of fields to be written out on file
!     ISPA2L   : number of 2D fields in SPAFP

!     ZSNAL,ZSNDL : spectrum at constant n (DM-local)
!     ZSMAL,ZSMDL : spectrum at constant m (DM-local)
!     ZSMAG,ZSMDG : spectrum at constant m (DM-global)
!     ZSA,ZSD   : norm of the fields
!     ZMET      : Metric


      INTERFACE
#include "extgpf.h"
#include "sc2rdg.h"
      END INTERFACE 
!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS.
!           ----------------------------

!     * Define "main" processor IPROC1.

      IPROCA1=1
      IPROCB1=1
      IPROC1=(IPROCB1-1)*NPROCA+IPROCA1
      LLPROC1=(MYSETA.EQ.IPROCA1).AND.(MYSETB.EQ.IPROCB1)
      LLDMGLOBAL=(LMESSP.AND.LLPROC1).OR.(.NOT.LMESSP)

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

      LLDYN=CDCONF.EQ.'E'.OR.CDCONF.EQ.'U'.OR.CDCONF.EQ.'Y'.OR.
     &      CDCONF.EQ.'M'.OR.CDCONF.EQ.'Z'
      IF (.NOT.LLDYN) THEN
        CALL ABOR1(' WRSFP : UNKNOWN CONFIGURATION')
      ENDIF

      IFIELDST=NAUXFPL
      DO JF=1,IFIELDST
        IFLDPTR(JF)=JF
      ENDDO

      ISPA2L=NGT0FPL-NGT03FPL
      IREC=NSPAFPL+NSPDFPL+NAUXFPL
      IF (LELAM) THEN
        INP=NDLON*NDGLG
      ELSE
        INP=NGPTOTG+NLOENG(MAX(NDGSAG,0))+NLOENG(MIN(NDGENG,NDGLG+1))
      ENDIF

      ILVMX=0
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
      ENDIF

      CALL SUARPIO(2)
      IFLDTAG=0
!     ------------------------------------------------------------------

!*       2. OPEN OUTPUT FILE
!           ----------------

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

      IF (LLDMGLOBAL) THEN

        IF (IREC.GT.0) THEN
          INQUIRE(FILE=CLFPFN,EXIST=LLOLD)
          CALL FAITOU(IREP,IULFP,.TRUE.,CLFPFN,'UNKNOWN',.TRUE.,
     &     .TRUE.,INIMES,INBARP,INBARI,CFPCA(1))
          CALL LFIMST(IREP,IULFP,.FALSE.)
          CALL FAUTIF(IREP,IULFP,CFPIDEN)
          CALL FAVEUR(IREP,IULFP,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &     IDMOPL)
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       3. UPDATE
!           ------

      LLOLD=.FALSE.

      IF (LLDMGLOBAL.AND.(.NOT.LLOLD)) THEN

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
          CALL ABOR1 (' WRSFP : INPUT FILE NOT FOUND')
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
            CALL ABOR1 (' WRSFP : UNKNOWN VALUE IDATEF(6)')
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

        IF (IREC.GT.0) THEN
          CALL FANDAR(IREP,IULFP,IDATEF)
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       4. EXTRACT AND COPY SPECTRAL FIELDS
!           --------------------------------

!     -??? Part 4 not yet coded for NPROCB > 1.

      IF (LMESSP.AND.(NSPAFPL+NSPDFPL.GT.0).AND.(NPROCB.GT.1)) THEN
        CALL ABOR1(' WRSFP : SPECTRAL FULL-POS NPROCB>1 NOT YET CODED')
      ENDIF

!*       4.1 CALL TO SPNORMBL.

      IF (LELAM) THEN
        ALLOCATE(ZMET(NSECPL))
      ELSE
        ALLOCATE(ZMET(0:NSMAX))
      ENDIF
      ZMET(:)=1.
      IF (LFPNORM.AND.NSPAFPL+NSPDFPL.GT.0) THEN
        WRITE(NULOUT,FMT='(''FULL-POS SPNORMS'')')
        IF (NSPAFPL.GT.0) THEN
          IF (LELAM) THEN
            IF (LMESSP) THEN
              CALL ESPNORM1DM(SPAFP,NSPAFPL,ZSA,ZAVE,ZMET,
     &                       NSPAFPL,NFPSPA,NSPAFPL,NSPAFPL)
            ELSE
              CALL ESPNORMBL(SPAFP,NSPAFPL,ZSA,ZAVE,ZMET,
     &                       NSPAFPL,NFPSPA)
            ENDIF
          ELSE
            CALL SPNORMBL(SPAFP,ZSNAL,ZSMAL,NSPAFPL,ZMET,NSPAFPL,NFPSPA)
            IF (LMESSP) THEN
              CALL COMMSPNORM1(NSPAFPL,NSPAFPL,ZSMAL,ZSMAG)
            ELSE
              ZSMAG(1:NSPAFPL,0:NSMAX)=ZSMAL(1:NSPAFPL,1:NUMP)
            ENDIF
            IF (LLDMGLOBAL) THEN
              CALL SPNORMAVE(ZSMAG,NSPAFPL,NSPAFPL,.FALSE.,ZSA,ZAVE)
            ENDIF
          ENDIF
        ENDIF
        IF (NSPDFPL.GT.0) THEN
          IF (LELAM) THEN
            IF (LMESSP) THEN
              CALL ESPNORM1DM(SPDFP,NSPDFPL,ZSD,ZDVE,ZMET,
     &                       NSPDFPL,NFPSPD,NSPDFPL,NSPDFPL)
            ELSE
              CALL ESPNORMBL(SPDFP,NSPDFPL,ZSD,ZDVE,ZMET,
     &                       NSPDFPL,NFPSPD)
            ENDIF
          ELSE
            CALL SPNORMBL(SPDFP,ZSNDL,ZSMDL,NSPDFPL,ZMET,NSPDFPL,NFPSPD)
            IF (LMESSP) THEN
              CALL COMMSPNORM1(NSPDFPL,NSPDFPL,ZSMDL,ZSMDG)
            ELSE
              ZSMDG(1:NSPDFPL,0:NSMAX)=ZSMDL(1:NSPDFPL,1:NUMP)
            ENDIF
            IF (LLDMGLOBAL) THEN
              CALL SPNORMAVE(ZSMDG,NSPDFPL,NSPDFPL,.FALSE.,ZSD,ZDVE)
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!*       4.2 ALLOCATE ZSP1D AND ZSP1DG

      IF (LMESSP.AND.(NSPAFPL+NSPDFPL.GT.0)) THEN
        ALLOCATE(ZSP1D(NSPEC2))
        IF (LLPROC1) ALLOCATE(ZSP1DG(NSPEC2G))
      ENDIF

!*       4.3 UNDERIVED FITTED POST-PROCESSED FIELDS

      DO JFLD=1,NSPAFPL

        IF (LLDMGLOBAL) THEN 
          IFLD=NFLDAFPL(JFLD)
          ISBIT=24 ! temporarily
          IF (ISBIT.GT.JPMAXBIT) THEN
            IFPCOD=0
          ELSE
            IFPCOD=NFPGRIB
          ENDIF
          LLUPPER=(LLDYN.AND.(JFLD.LE.NSPAFPL-ISPA2L))
          LLSURF=LLDYN.AND..NOT.LLUPPER
          IF (LLUPPER) THEN
            IF (CLP.EQ.'V') THEN
!             Potential vorticity levels are written in deci-PVU :
              ILEV=NINT(RLEVAFPL(JFLD)*10000000.)
            ELSE
              ILEV=NINT(RLEVAFPL(JFLD))
            ENDIF
          ELSE
            ILEV=1
! temporarily
            IF (CNAM2DS(IFLD).EQ.CNFIS) THEN
              IFPCOD=0
            ENDIF
! end temporarily
          ENDIF
        ENDIF

        IF (LMESSP) THEN
          ZSP1D(1:NSPEC2)=SPAFP(JFLD,1:NSPEC2)
          IF (LLPROC1) THEN
            IND=1
            DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
              ZSP1DG(JSP)=ZSP1D(IND)
              IND=IND+1
            ENDDO
          ELSE
            IFLDTAG=IFLDTAG+1
            IOPROC=1
            CALL DIWRSPE(IOPROC,IFLDTAG,0,0,NSPEC2,ZSP1D)
          ENDIF
          IF (LLPROC1) THEN
            IFLDTAG=IFLDTAG+1
            IOPROC=1
            CALL DIWRSPE(IOPROC,IFLDTAG,1,0,NSPEC2G,ZSP1DG)
            CALL SPREORD(1,ZSPEC,ZSP1DG,.FALSE.)
          ENDIF
        ELSE
          DO JSE=1,NSEFRE
            ZSPEC(JSE)=SPAFP(JFLD,NSPINDX(JSE))
          ENDDO
        ENDIF

        IF (LLDMGLOBAL) THEN
          IF (IFPCOD.EQ.0) THEN
            ISBIT=INBCSP ! prevent abort in FAGOTE
          ENDIF

          CALL FAGOTE(IREP,IULFP,IFPCOD,INBPDG,ISBIT,ISTRON,IPUILA,
     &     IDMOPL)
          IF (LLUPPER) THEN
            CALL FAIENC(IREP,IULFP,CLP,ILEV,CNAM3DS(IFLD),
     &                  ZSPEC,.TRUE.)
          ELSEIF(LLSURF) THEN
            CALL FAIENC(IREP,IULFP,CNAM2DS(IFLD)(1:4),ILEV,
     &                  CNAM2DS(IFLD)(5:),ZSPEC,.TRUE.)
          ENDIF
          IF (LFPNORM) THEN
            ZMEAN=ZSA(JFLD)
            IF ((CLP.EQ.'P'.OR.CLP.EQ.'H').AND.LLUPPER) THEN
              WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &          CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
            ELSEIF (LLUPPER) THEN
              WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &          CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
            ELSEIF(LLSURF) THEN
              WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')
     &          CNAM2DS(IFLD),ZMEAN
            ENDIF
          ENDIF
        ENDIF

      ENDDO

!*       4.4 DERIVED FITTED POST-PROCESSED FIELDS

      DO JFLD=1,NSPDFPL

        IF (LLDMGLOBAL) THEN
          IFLD=NFLDDFPL(JFLD)
          ISBIT=24 ! temporarily
          IF (ISBIT.GT.JPMAXBIT) THEN
            IFPCOD=0
          ELSE
            IFPCOD=NFPGRIB
          ENDIF
          IF (CLP.EQ.'V') THEN
!           Potential vorticity levels are written in deci-PVU :
            ILEV=NINT(RLEVDFPL(JFLD)*10000000.)
          ELSE
            ILEV=NINT(RLEVDFPL(JFLD))
          ENDIF
        ENDIF

        IF (LMESSP) THEN
          ZSP1D(1:NSPEC2)=SPDFP(JFLD,1:NSPEC2)
          IF (LLPROC1) THEN
            IND=1
            DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
              ZSP1DG(JSP)=ZSP1D(IND)
              IND=IND+1
            ENDDO
          ELSE
            IFLDTAG=IFLDTAG+1
            IOPROC=1
            CALL DIWRSPE(IOPROC,IFLDTAG,0,0,NSPEC2,ZSP1D)
          ENDIF
          IF (LLPROC1) THEN
            IFLDTAG=IFLDTAG+1 
            IOPROC=1
            CALL DIWRSPE(IOPROC,IFLDTAG,1,0,NSPEC2G,ZSP1DG)
            CALL SPREORD(1,ZSPEC,ZSP1DG,.FALSE.)
          ENDIF
        ELSE
          DO JSE=1,NSEFRE
            ZSPEC(JSE)=SPDFP(JFLD,NSPINDX(JSE))
          ENDDO
        ENDIF 

        IF (LLDMGLOBAL) THEN
          IF (IFPCOD.EQ.0) THEN
            ISBIT=INBCSP ! prevent abort in FAGOTE
          ENDIF
          CALL FAGOTE(IREP,IULFP,IFPCOD,INBPDG,ISBIT,ISTRON,IPUILA,
     &     IDMOPL)
          CALL FAIENC(IREP,IULFP,CLP,ILEV,CNAM3DS(IFLD),
     &                ZSPEC,.TRUE.)
          IF (LFPNORM) THEN
            ZMEAN=ZSD(JFLD)
            IF (CLP.EQ.'P'.OR.CLP.EQ.'H') THEN
              WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &          CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
            ELSE
              WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &          CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
            ENDIF
          ENDIF
        ENDIF

      ENDDO

!*       4.5 DEALLOCATE ZSP1D AND ZSP1DG

      IF (ALLOCATED(ZSP1D)) DEALLOCATE(ZSP1D)
      IF (ALLOCATED(ZSP1DG)) DEALLOCATE(ZSP1DG)

!     ------------------------------------------------------------------

!*       5. EXTRACT AND COPY GRID POINT UNFITTED FIELDS
!           -------------------------------------------

      IF (NAUXFPL.GT.0) THEN
        IFLDSCH=NFPXFLD
        ICHUNKS=(IFIELDST-1)/IFLDSCH+1
        IF (LFPNORM) THEN
          WRITE(NULOUT,FMT='(''FULL-POS GPNORMS'')')
        ENDIF
      ELSE
        IFLDSCH=NFPXFLD
        ICHUNKS=0
      ENDIF

      DO JCH=1,ICHUNKS

        IBF=(JCH-1)*IFLDSCH+1
        IEF=MIN(JCH*IFLDSCH,IFIELDST)
        INF=IEF-IBF+1

        IMARG0=NLOENG(MAX(NDGSAG,0))
        IF (LELAM) THEN
          IMARG1=0
        ELSE
          IMARG1=IMARG0
        ENDIF

!        5.1 Extract fields

        IF (LMESSP) THEN

!          * extracts DM-local data, put them in ZREALL.

          IF (LIOGAUX) CALL ABOR1
     &     (' WRSFP : IO SCHEME NOT AVAILABLE WITH DM ')

          ALLOCATE(ZREALL(NBDYSZ,INF))

          DO JKGLO=1,NGPTOT,NPROMA

            ALLOCATE(ZGPP(NPROMA,NFPAUXB))

            IBL=(JKGLO-1)/NPROMA+1
            IST=1
            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)

            CALL SC2RDG(NPROMA,1,NFPAUXB,NIOGAUX,NDGSAL,
     &       GAUXBUF,NLENAUXB,NSTAAUXB(1),JKGLO,
     &       LIOGAUX,IST,IEND,NPCKFGX,NEXPBGX,ZGPP)

            DO JF=1,INF
              DO JROF=IST,IEND
                ZREALL(JROF+JKGLO-1,JF)=ZGPP(JROF,IFLDPTR(JF+IBF-1))
              ENDDO
            ENDDO

            DEALLOCATE(ZGPP)

          ENDDO

!          * communicates DM-local data to the DM-global array ZREAL of the
!            "main" processor IPROC1. NBDYSZ=NGPTOT in this case.

          IF (LLPROC1) THEN
            ALLOCATE(ZREALG(NGPTOTG))
            ALLOCATE(ZREALLL(NGPTOTMX))
          ENDIF
          DO JFIELD=1,INF
            IPARAM=JFIELD+250
            CALL OSNDGPF(ZREALL(1,JFIELD),IPARAM,0,IPROC1)
            IF (LLPROC1) THEN
              IF (NPROC.EQ.1) THEN
!               NGPTOT=NGPTOTG in this case.
                ZREAL(IMARG1+1:IMARG1+NGPTOTG,JFIELD)
     &           =ZREALL(1:NGPTOTG,JFIELD)
              ELSE
                CALL ORCVGPF(ZREALG,ZREALLL,IPARAM,0)
                ZREAL(IMARG1+1:IMARG1+NGPTOTG,JFIELD)=ZREALG(1:NGPTOTG)
              ENDIF
            ENDIF
          ENDDO
          IF (LLPROC1) THEN
            DEALLOCATE(ZREALG)
            DEALLOCATE(ZREALLL)
          ENDIF
          DEALLOCATE(ZREALL)

!          * compute polar values of ZREAL as mean of nearest row.

          IF (LLPROC1.AND.(.NOT.LELAM)) THEN

            IROWNN=0
            IROWN =NLOENG(MAX(NDGSAG,0))
            IROWS =NLOENG(MAX(NDGSAG,0))+NGPTOTG-NLOENG(NDGLG)
            IROWSS=NLOENG(MAX(NDGSAG,0))+NGPTOTG

            DO JF=1,INF
              ZNP=0.
              DO JLON=1,NLOENG(1)
                ZNP=ZNP+ZREAL(IROWN+JLON,JF)
              ENDDO
              ZNP=ZNP/NLOENG(1)
              DO JLON=1,NLOENG(MAX(NDGSAG,0))
                ZREAL(IROWNN+JLON,JF)=ZNP
              ENDDO
              ZSP=0.
              DO JLON=1,NLOENG(NDGLG)
                ZSP=ZSP+ZREAL(IROWS+JLON,JF)
              ENDDO
              ZSP=ZSP/NLOENG(NDGLG)
              DO JLON=1,NLOENG(MIN(NDGENG,NDGLG))
                ZREAL(IROWSS+JLON,JF)=ZSP
              ENDDO
            ENDDO

          ENDIF

        ELSE

!          * extracts data, put them in ZREAL (polar values are already computed
!            in EXTGPF if LRPOLE=.F.).

          CALL EXTGPF(INF,NFPAUXB,NIOGAUX,NIOBFGX,NBLIOGX,LIOGAUX,
     &     GAUXBUF,NLENAUXB,NSTAAUXB,IFLDPTR,IBF,NPCKFGX,NEXPBGX,ZREAL)

          LLPOLE=LRPOLE.AND.NDGSAG.LE.0 

          IF(LLPOLE.AND..NOT.LELAM) THEN

            IROWNN=0
            IROWN =NLOENG(MAX(NDGSAG,0))
            IROWS =NLOENG(MAX(NDGSAG,0))+NGPTOTG-NLOENG(NDGLG)
            IROWSS=NLOENG(MAX(NDGSAG,0))+NGPTOTG

            DO JF=1,INF
              ZNP=0.
              DO JLON=1,NLOENG(1)
                ZNP=ZNP+ZREAL(IROWN+JLON,JF)
              ENDDO
              ZNP=ZNP/NLOENG(1)
              DO JLON=1,NLOENG(MAX(NDGSAG,0))
                ZREAL(IROWNN+JLON,JF)=ZNP
              ENDDO
              ZSP=0.
              DO JLON=1,NLOENG(NDGLG)
                ZSP=ZSP+ZREAL(IROWS+JLON,JF)
              ENDDO
              ZSP=ZSP/NLOENG(NDGLG)
              DO JLON=1,NLOENG(MIN(NDGENG,NDGLG))
                ZREAL(IROWSS+JLON,JF)=ZSP
              ENDDO
            ENDDO

          ENDIF

        ENDIF

!        5.2 Writes fields of ZREAL on an ARPEGE/GRIB file, computes means.

        IF (LLDMGLOBAL) THEN

          DO JFLD=IBF,IEF

            IFIELM=JFLD-IBF+1
            IFLD=NFLDFPXL(JFLD)
            INBIT=NBITFPXL(JFLD)
            IF (INBIT.GT.JPMAXBIT) THEN
              IFPCOD=0
            ELSE
              IFPCOD=NFPGRIB
            ENDIF
            LLUPPER=(LLDYN.AND.JFLD.LE.NAUX3FPL)
            LLSURF=LLDYN.AND..NOT.LLUPPER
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
              ZMEAN=SSUM(INP,ZREAL(1,IFIELM),1)/REAL(INP)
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

        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!*       6. CLOSE OUTPUT FILES
!           ------------------

      IF (LLDMGLOBAL) THEN
        IF (IREC.GT.0) THEN
          IF (LRFILAF) THEN
            CALL LFILAF(IREP,IULFP,.FALSE.)
          ENDIF
          CALL FAIRME(IREP,IULFP,'UNKNOWN')
        ENDIF
      ENDIF

      DEALLOCATE(ZMET)
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRSFP
