      SUBROUTINE WRSFPDM(CDCONF)


      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NULFP01
      USE YOMCT0   , ONLY : CNMEXP   ,NPROCA   ,NPROCB   ,
     &            NPROC    ,LIOGAUX  ,LELAM    ,LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGSAL   ,NDGENG   ,
     &            NDLON    ,NPROMA   ,NSMAX    ,NSEFRE   ,NSPEC2G  ,
     &            NSPEC2   ,NFPAUXB  ,NFPSPA   ,NFPSPD   ,NUMP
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
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,MYSETB   ,NSTROUT
      USE YOMMPG   , ONLY : NPOSSP
      USE YEMDIM   , ONLY : NSECPL

#ifdef DOC

!**** *WRSFPDM*  - WRITE OUT POST-PROCESSED DYNAMIC FIELDS TO ARPEGE/ALADIN FILE
!                SPECTRAL FIELDS ARE WRITTEN OUT AS SPECTRAL COEFFICIENTS ;
!                GRID-POINT FIELDS ARE WRITTEN OUT AS GRID-POINT FIELDS

!     PURPOSE.
!     --------
!        To copy the vertically post-processed fields from post-processing
!        spectral arrays or unfitted upper air array to output files
!        processor # 1 writes out the file ; 
!        processors # 1:NSTROUT pack data before sending to processor # 1

!**   INTERFACE.
!     ----------
!       *CALL* *WRSFPDM*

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
!        Optimised: 98-07-13 J. Latour : encoding of output fields parallelized
!                                        on NSTROUT processors
!                                        Suppress call to SUARPIO
!        Modified : 98-04-06 R. El Khatib (do not pack on more than 31 bits)
!        Modified : 98-02-13 R. El Khatib DIWRSPE -> DIWRSPE+SPREORD
!     --------------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      PARAMETER(JPMAXBIT=31)

!     DUMMY:
      CHARACTER*1,INTENT(IN) :: CDCONF

!     LOCAL:
      CHARACTER CLP*1, CLTYPE*1, CLTYPRCV*1
      CHARACTER*1 CLFPTYPE(NAUXFPL)
      CHARACTER*(JPOSDIR+4+JPOSLEN+5) CLFPFN, CLINC*4
      CHARACTER*(JPOSDIR+8+JPOSLEN+5) CLFIC
      CHARACTER CLFNISH*13, CLLEC*16, CLPROC*3
      CHARACTER :: CLNOMA*16
!
      REAL,ALLOCATABLE :: ZREAL(:,:)
      REAL ZREALL(NGPTOT,NAUXFPL)
!     REAL,ALLOCATABLE :: ZREALLL(:)
!     REAL,ALLOCATABLE :: ZREALG(:)
      REAL,ALLOCATABLE :: ZGPP(:,:)
!
      INTEGER IFLDPTR(NFPAUXB)
      INTEGER IDATEF(11)
!
      INTEGER IASPIO(NSPAFPL+NSPDFPL+NAUXFPL)
      INTEGER INMLEV(NAUXFPL)

      REAL ZMEANFP(NAUXFPL)
      REAL ZSNAL(NSPAFPL,NUMP)
      REAL ZSMAL(NSPAFPL,NUMP), ZSMAG(NSPAFPL,0:NSMAX), ZSA(NSPAFPL)
      REAL ZSNDL(NSPDFPL,NUMP)
      REAL ZSMDL(NSPDFPL,NUMP), ZSMDG(NSPDFPL,0:NSMAX), ZSD(NSPDFPL)
      REAL ZSPEC(NSEFRE),  ZSVALCO(NSEFRE+2)
      REAL ZGVALCO(NGPTOTG+2)

      REAL,ALLOCATABLE :: ZSP1D(:)

      REAL,ALLOCATABLE :: ZSP1ADG(:,:)
      REAL,ALLOCATABLE :: ZSP1DDG(:,:)
      REAL,ALLOCATABLE :: ZMET(:) 

!     IFIELDST : total number of unfitted fields to be extracted by this proc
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
#include "sc2rdg.h"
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
        CALL ABOR1(' WRSFPDM : UNKNOWN CONFIGURATION')
      ENDIF

      IREC=NSPAFPL+NSPDFPL+NAUXFPL
      IOWRITE=1
      LLPROC1=(MYPROC.EQ.IOWRITE) .AND. (IREC.GT.0)
      LLCPOUT=(MYPROC.LE.NSTROUT) .AND. (IREC.GT.0)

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

        IF (LLPROC1) THEN
          ILN2=LEN_TRIM(CLFPFN)
          ILN3=LEN(CLFPFN)
          CLFIC(1:ILN3) = ' '
          CLFIC(1:ILN2) = CLFPFN(1:ILN2)
        ELSE
          WRITE(CLPROC,'(I3.3)') MYPROC
          ILN2=LEN_TRIM(CLFPFN)
          ILN3=LEN(CLFPFN)
          CLFIC(1:ILN3) = ' '
          CLFIC(1:ILN2+4)=CLPROC(1:3)//'_'//CLFPFN(1:ILN2)
        ENDIF
!
        IF (IREC.GT.0) THEN
          INQUIRE(FILE=CLFPFN,EXIST=LLOLD)
          CALL FAITOU(IREP,IULFP,.TRUE.,CLFIC,'UNKNOWN',.TRUE.,
     &     .TRUE.,INIMES,INBARP,INBARI,CFPCA(1))
          CALL LFIMST(IREP,IULFP,.FALSE.)
          CALL FAUTIF(IREP,IULFP,CFPIDEN)
          CALL FAVEUR(IREP,IULFP,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &     IDMOPL)
        ENDIF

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
          CALL ABOR1 (' WRSFPDM : INPUT FILE NOT FOUND')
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
            CALL ABOR1 (' WRSFPDM : UNKNOWN VALUE IDATEF(6)')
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

!*    3. EXTRACT AND COPY SPECTRAL FIELDS
!        --------------------------------

!*    3.0 preparations

      IF (NPROCB.GT.1) THEN
        CALL ABOR1('WRSFPDM : SPECTRAL FULL-POS NPROCB>1 NOT YET CODED')
      ENDIF
      ISPA2L=NGT0FPL-NGT03FPL

!     Distribute compression of NSPAFPL+NSPDFPL fields on NSTROUT processors
      IDIMSVAL=NSEFRE+2
      IDIMGVAL=NGPTOTG+2
      ISPDIM=NSPAFPL+NSPDFPL
      IF (ISPDIM.GT.0) THEN
        IASPIO = -999
        DO J=1,ISPDIM
          IASPIO(J)=MOD(J-1,NSTROUT)+1
        ENDDO
        ALLOCATE(ZSP1D(NSPEC2))
        IF (LLCPOUT) THEN
           ALLOCATE(ZSP1ADG(NSPEC2G,NSPAFPL))
           ALLOCATE(ZSP1DDG(NSPEC2G,NSPDFPL))
        ENDIF
      ENDIF


!*    3.1 Compute spectral norms

      IF (LFPNORM.AND.NSPAFPL+NSPDFPL.GT.0) THEN
        WRITE(NULOUT,FMT='(''FULL-POS SPNORMS'')')
        IF (LELAM) THEN
          ALLOCATE(ZMET(NSECPL))
          ZMET(:)=1.
          IF (NSPAFPL.GT.0) THEN
            CALL ESPNORM1DM(SPAFP,NSPAFPL,ZSA,ZAVE,ZMET,NSPAFPL,
     &       NFPSPA,NSPAFPL,NSPAFPL)
          ENDIF
          IF (NSPDFPL.GT.0) THEN
            CALL ESPNORM1DM(SPDFP,NSPDFPL,ZSD,ZDVE,ZMET,NSPDFPL,
     &       NFPSPD,NSPDFPL,NSPDFPL) 
          ENDIF
        ELSE
          ALLOCATE(ZMET(0:NSMAX))
          ZMET(:)=1.
          IF (NSPAFPL.GT.0) THEN
            CALL SPNORMBL(SPAFP,ZSNAL,ZSMAL,NSPAFPL,ZMET,NSPAFPL,NFPSPA)
            CALL COMMSPNORM1(NSPAFPL,NSPAFPL,ZSMAL,ZSMAG)
            IF (LLPROC1) THEN
              CALL SPNORMAVE(ZSMAG,NSPAFPL,NSPAFPL,.FALSE.,ZSA,ZAVE)
            ENDIF
          ENDIF
          IF (NSPDFPL.GT.0) THEN
            CALL SPNORMBL(SPDFP,ZSNDL,ZSMDL,NSPDFPL,ZMET,NSPDFPL,NFPSPD)
            CALL COMMSPNORM1(NSPDFPL,NSPDFPL,ZSMDL,ZSMDG)
            IF (LLPROC1) THEN
              CALL SPNORMAVE(ZSMDG,NSPDFPL,NSPDFPL,.FALSE.,ZSD,ZDVE)
            ENDIF
          ENDIF
        ENDIF
        DEALLOCATE(ZMET)
      ENDIF

!*    3.2 Distribute fields among the NSTROUT procs. in charge of compression

!*    3.2.1 Send all partial fields to IOPROC in charge of compression

!*    3.2.1.1 underived spectrally fitted fields

      DO JFLD=1,NSPAFPL
        IOPROC=IASPIO(JFLD)
        ZSP1D(1:NSPEC2)=SPAFP(JFLD,1:NSPEC2)
        IF (IOPROC .EQ. MYPROC) THEN
          IND=1
          DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
            ZSP1ADG(JSP,JFLD)=ZSP1D(IND)
            IND=IND+1
          ENDDO
        ELSE
          CALL DIWRSPE(IOPROC,JFLD,0,0,NSPEC2,ZSP1D,.FALSE.)
        ENDIF
      ENDDO

!*    3.2.1.2 derived spectrally fitted fields

      DO JFLD=1,NSPDFPL
        IOPROC=IASPIO(JFLD+NSPAFPL)
        ZSP1D(1:NSPEC2)=SPDFP(JFLD,1:NSPEC2)
        IF (IOPROC .EQ. MYPROC) THEN
          IND=1
          DO JSP=NPOSSP(MYSETA),NPOSSP(MYSETA+1)-1
            ZSP1DDG(JSP,JFLD)=ZSP1D(IND)
            IND=IND+1
          ENDDO
        ELSE
          CALL DIWRSPE(IOPROC,JFLD+NSPAFPL,0,0,NSPEC2,ZSP1D,.FALSE.)
        ENDIF
      ENDDO

!*    3.2.2 Receive all fields in NSTROUT processors

!*    3.2.2.1 underived spectrally fitted fields

      DO JFLD=1,NSPAFPL
        IOPROC=IASPIO(JFLD)
        IF (IOPROC .EQ. MYPROC) THEN
          CALL DIWRSPE(IOPROC,JFLD,1,0,NSPEC2G,ZSP1ADG(1,JFLD),.FALSE.)
        ENDIF
      ENDDO

!*    3.2.2.2 derived spectrally fitted fields

      DO JFLD=1,NSPDFPL
        IOPROC=IASPIO(JFLD+NSPAFPL)
        IF (IOPROC .EQ. MYPROC) THEN
          CALL DIWRSPE(IOPROC,JFLD+NSPAFPL,1,0,NSPEC2G,ZSP1DDG(1,JFLD),
     &     .FALSE.)
        ENDIF
      ENDDO


!*    3.3 Write out underived spectrally fitted fields

!*    3.3.1 Compress fields and send them to proc #1 or write out if myproc=1

      DO JFLD=1,NSPAFPL
        IOPROC=IASPIO(JFLD)
        IF (IOPROC .EQ. MYPROC) THEN
          IFLD=NFLDAFPL(JFLD)
          LLUPPER=(JFLD.LE.NSPAFPL-ISPA2L)
          LLSURF=.NOT.LLUPPER
          IF (LLUPPER) THEN
            IF (CLP.EQ.'V') THEN
!             Potential vorticity levels are written in deci-PVU :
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
          IF (IFPCOD.EQ.0) THEN
            ISBIT=INBCSP ! prevent abort in FAGOTE
          ENDIF
          CALL FAGOTE(IREP,IULFP,IFPCOD,INBPDG,ISBIT,ISTRON,IPUILA,
     &     IDMOPL)
          ILNOMA=0
          ILONGD=0
          CLNOMA=' '
          ZSVALCO(:)=0.E0
          CALL SPREORD(1,ZSPEC,ZSP1ADG(1,JFLD),.FALSE.)
          IF (LLUPPER) THEN
            CALL FACOND(IREP,IULFP,CLP,ILEV,CNAM3DS(IFLD),ZSPEC,
     &       .TRUE.,CLNOMA, ILNOMA,ZSVALCO,ILONGD)
          ELSEIF(LLSURF) THEN
            CALL FACOND(IREP,IULFP,CNAM2DS(IFLD)(1:4),ILEV,
     &       CNAM2DS(IFLD)(5:),ZSPEC,.TRUE.,CLNOMA,ILNOMA,ZSVALCO,
     &       ILONGD)
          ENDIF
          IF (LLPROC1) THEN 
            CALL FAISAN(IREP,IULFP,CLNOMA(1:ILNOMA),ZSVALCO,ILONGD)
          ELSEIF(LLCPOUT) THEN
            CALL DICOMOUT(CLNOMA,ILNOMA,ZSVALCO,ILONGD,IDIMSVAL,JFLD)
          ENDIF
        ENDIF
      ENDDO
    

!*    3.3.2 Loop by Proc 1 to write compressed fields and print all norms

      IF (LLPROC1) THEN
        DO JFLD=1,NSPAFPL
          IF (IASPIO(JFLD) .NE. IOWRITE) THEN
            ILNOMA=0
            ILONGD=0
            CLNOMA=' '
            ZSVALCO=0.0
            CALL DICOMOUT(CLNOMA,ILNOMA,ZSVALCO,ILONGD,IDIMSVAL,JFLD)
            CALL FAISAN(IREP,IULFP,CLNOMA(1:ILNOMA),ZSVALCO,ILONGD)
          ENDIF
          IF (LFPNORM) THEN
            IFLD=NFLDAFPL(JFLD)
            LLUPPER=(JFLD.LE.NSPAFPL-ISPA2L)
            LLSURF=.NOT.LLUPPER
            IF (LLUPPER) THEN
              IF (CLP.EQ.'V') THEN
!               Potential vorticity levels are written in deci-PVU :
                ILEV=NINT(RLEVAFPL(JFLD)*10000000.)
              ELSE
                ILEV=NINT(RLEVAFPL(JFLD))
              ENDIF
            ELSE
              ILEV=1
            ENDIF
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
        ENDDO
      ENDIF


!*    3.4 Write out derived spectrally fitted fields

!*    3.4.1 Compress fields and send them to proc #1 or write out if myproc=1

      DO JFLD=1,NSPDFPL
        IOPROC=IASPIO(JFLD+NSPAFPL)
        IF (IOPROC .EQ. MYPROC) THEN
          IFLD=NFLDDFPL(JFLD)
          IF (CLP.EQ.'V') THEN
!           Potential vorticity levels are written in deci-PVU :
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
          IF (IFPCOD.EQ.0) THEN
            ISBIT=INBCSP ! prevent abort in FAGOTE
          ENDIF
          CALL FAGOTE(IREP,IULFP,IFPCOD,INBPDG,ISBIT,ISTRON,IPUILA,
     &     IDMOPL)
          ILNOMA=0
          ILONGD=0
          CLNOMA=' '
          ZSVALCO(:)=0.0
          CALL SPREORD(1,ZSPEC,ZSP1DDG(1,JFLD),.FALSE.)
          CALL FACOND(IREP,IULFP,CLP,ILEV,CNAM3DS(IFLD),ZSPEC,.TRUE.,
     &     CLNOMA, ILNOMA,ZSVALCO,ILONGD)
          IF (LLPROC1) THEN
            CALL FAISAN(IREP,IULFP,CLNOMA(1:ILNOMA),ZSVALCO,ILONGD)
          ELSEIF(LLCPOUT) THEN
            CALL DICOMOUT(CLNOMA,ILNOMA,ZSVALCO,ILONGD,IDIMSVAL,
     &       JFLD+NSPAFPL)
          ENDIF
        ENDIF
      ENDDO

!*    3.4.2 Loop by Proc 1 to write compressed fields and print all norms

      IF (LLPROC1) THEN
        DO JFLD=1,NSPDFPL
          IF (IASPIO(JFLD+NSPAFPL) .NE. IOWRITE) THEN
            ILNOMA=0
            ILONGD=0
            CLNOMA=' '
            ZSVALCO=0.E0
            CALL DICOMOUT(CLNOMA,ILNOMA,ZSVALCO,ILONGD,IDIMSVAL,
     &                    JFLD+NSPAFPL)
            CALL FAISAN(IREP,IULFP,CLNOMA(1:ILNOMA),ZSVALCO,ILONGD)
          ENDIF
          IF (LFPNORM) THEN
            IFLD=NFLDDFPL(JFLD)
            LLUPPER=(JFLD.LE.NSPAFPL-ISPA2L)
            LLSURF=.NOT.LLUPPER
            IF (LLUPPER) THEN
              IF (CLP.EQ.'V') THEN
!               Potential vorticity levels are written in deci-PVU :
                ILEV=NINT(RLEVAFPL(JFLD)*10000000.)
              ELSE
                ILEV=NINT(RLEVAFPL(JFLD))
              ENDIF
            ELSE
              ILEV=1
            ENDIF
            ZMEAN=ZSD(JFLD)
            IF (CLP.EQ.'P'.OR.CLP.EQ.'H') THEN
              WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &          CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
            ELSE
              WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &          CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
            ENDIF
          ENDIF
        ENDDO
      ENDIF


!*    3.5 Deallocate arrays

      IF (ALLOCATED(ZSP1D  )) DEALLOCATE(ZSP1D)
      IF (ALLOCATED(ZSP1ADG)) DEALLOCATE(ZSP1ADG)
      IF (ALLOCATED(ZSP1DDG)) DEALLOCATE(ZSP1DDG)

!     ------------------------------------------------------------------

!*    4. EXTRACT AND COPY GRID POINT UNFITTED FIELDS
!        -------------------------------------------

      IF (NAUXFPL.GT.0) THEN

!*      5.0 preparations ; count number of fields packed in each proc

        IF (LFPNORM) THEN
          WRITE(NULOUT,FMT='(''FULL-POS GPNORMS'')')
        ENDIF
        IASPIO = -999
        IFIELDST=0
        DO J=1,NAUXFPL
          IFLDPTR(J)=J
          IASPIO(J)=MOD(J-1,NSTROUT)+1
          IF ( IASPIO(J) .EQ. MYPROC ) THEN
             IFIELDST = IFIELDST + 1
          ENDIF
        ENDDO
        IF (IFIELDST.GT.0) THEN
          ALLOCATE(ZREAL(NGPTOTG,IFIELDST))
        ENDIF

!*      5.1 Extract local fields

        IF (LIOGAUX) THEN
          CALL ABOR1(' WRSFPDM : IO SCHEME NOT AVAILABLE WITH DM')
        ENDIF
        IBF=1
        IEF=NAUXFPL
        INF=NAUXFPL
        ALLOCATE(ZGPP(NPROMA,NFPAUXB))
        DO JKGLO=1,NGPTOT,NPROMA
          IBL=(JKGLO-1)/NPROMA+1
          IST=1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IPCT=1
          CALL SC2RDG(NPROMA,IPCT,NFPAUXB,NIOGAUX,NDGSAL,GAUXBUF,
     &     NLENAUXB,NSTAAUXB(IPCT),JKGLO,LIOGAUX,IST,IEND,NPCKFGX,
     &     NEXPBGX,ZGPP)
          DO JF=1,INF
            DO JROF=IST,IEND
              ZREALL(JROF+JKGLO-1,JF)=ZGPP(JROF,IFLDPTR(JF+IBF-1))
            ENDDO
          ENDDO
        ENDDO
        DEALLOCATE(ZGPP)

!*      5.2 Distribute fields among the NSTROUT procs. in charge of packing

!      * send loop
        IFLDLOC=0
        DO JF=1,INF
          IOPROC=IASPIO(JF)
          IF (IOPROC .NE. MYPROC) THEN
            CALL DIWRGRID(IOPROC,JF,0,NGPTOT,ZREALL(1,JF),.TRUE.)
          ELSE
            IFLDLOC=IFLDLOC+1 
            DO JLOC=1,NGPTOT
              ZREAL(JLOC,IFLDLOC)=ZREALL(JLOC,JF) 
            ENDDO
          ENDIF
        ENDDO
!      * receive loop
        IFLDLOC=0
        DO JF=1,INF
          IOPROC=IASPIO(JF)
          IF (IOPROC .EQ. MYPROC) THEN
            IFLDLOC=IFLDLOC+1
            CALL DIWRGRID(IOPROC,JF,1,NGPTOTG,ZREAL(1,IFLDLOC),.TRUE.)
          ENDIF
        ENDDO

!*      5.3 Pack fields and send them to proc #1 or write out if myproc=1

        ILLFLD=0
        DO JFLD=IBF,IEF
          IF (IASPIO(JFLD) .EQ. MYPROC) THEN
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
            ILLFLD=ILLFLD+1
            IF (LLUPPER) THEN
              ILNOMA=0
              ILONGD=0
              CLNOMA=' '
              ZGVALCO(:)=0.0
              CALL FACOND(IREP,IULFP,CLP,ILEV,CNAM3DS(IFLD),
     &         ZREAL(1,ILLFLD),.FALSE.,CLNOMA,ILNOMA,ZGVALCO,ILONGD)
            ELSEIF(LLSURF) THEN
              ILNOMA=0
              ILONGD=0
              CLNOMA=' '
              ZGVALCO(:)=0.0           
              CALL FACOND(IREP,IULFP,CNAM2DS(IFLD)(1:4),ILEV,
     &         CNAM2DS(IFLD)(5:),ZREAL(1,ILLFLD),.FALSE.,CLNOMA,
     &         ILNOMA,ZGVALCO,ILONGD)
            ENDIF
            ZMEANLOC=0.0
            IF (LFPNORM) THEN
              ZMEANLOC=SSUM(NGPTOTG,ZREAL(1,ILLFLD),1)/REAL(NGPTOTG)
            ENDIF
            IF (LLPROC1) THEN
!             write directly on disk the compressed field  
              CALL FAISAN(IREP,IULFP,CLNOMA(1:ILNOMA),ZGVALCO,ILONGD)
              IF(LFPNORM) THEN
                CLFPTYPE(JFLD)= CLP
                ZMEANFP(JFLD) = ZMEANLOC
                INMLEV(JFLD)  = ILEV
              ENDIF
            ELSEIF (LLCPOUT) THEN
!             Send packed field and norms in a single message to processor 1
              IZZ=1
              ZMINLOC=0.0
              ZMAXLOC=0.0
              CLTYPE=CLP
              IFPLEV=ILEV
              CALL GATHFLNM(CLNOMA,ILNOMA,ZGVALCO,ILONGD,IDIMGVAL,
     &         IZZ,JFLD,CLTYPE,IFPLEV,ZMEANLOC,ZMINLOC,ZMAXLOC)
            ENDIF
          ENDIF
        ENDDO

!*      5.4 Loop by Proc 1 to write compressed fields and print all norms

        IF (LLPROC1) THEN
          DO JFLD=IBF,IEF
            IF (IASPIO(JFLD) .NE. IOWRITE) THEN        
              IZZ=1
              ILNOMA=0
              ILONGD=0
              CLNOMA=' '
              ZGVALCO(:)=0.0
              CALL GATHFLNM(CLNOMA,ILNOMA,ZGVALCO,ILONGD,IDIMGVAL,IZZ,
     &         JFLD,CLTYPRCV,IFPLRCV,ZMEANRCV,ZMINRCV,ZMAXRCV)
              CALL FAISAN(IREP,IULFP,CLNOMA(1:ILNOMA),ZGVALCO,ILONGD)                              
              IF (LFPNORM) THEN
                IFLD=NFLDFPXL(JFLD)
                LLUPPER=(JFLD.LE.NAUX3FPL)
                LLSURF=.NOT.LLUPPER
                ILEV=IFPLRCV
                CLP=CLTYPRCV
                IF ((CLP.EQ.'P'.OR.CLP.EQ.'H').AND.LLUPPER) THEN
                  WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &             CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEANRCV
                ELSEIF (LLUPPER) THEN
                  WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &             CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEANRCV
                ELSEIF(LLSURF) THEN
                  WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')
     &             CNAM2DS(IFLD),ZMEANRCV
                ENDIF
              ENDIF
            ELSE
              IF(LFPNORM) THEN
                IFLD=NFLDFPXL(JFLD)
                LLUPPER=(JFLD.LE.NAUX3FPL)
                LLSURF=.NOT.LLUPPER
                CLP=CLFPTYPE(JFLD)
                ILEV=INMLEV(JFLD)
                ZMEANRCV=ZMEANFP(JFLD)
                IF ((CLP.EQ.'P'.OR.CLP.EQ.'H').AND.LLUPPER) THEN
                  WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &             CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEANRCV
                ELSEIF (LLUPPER) THEN
                  WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &             CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEANRCV
                ELSEIF(LLSURF) THEN
                  WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')
     &             CNAM2DS(IFLD),ZMEANRCV
                ENDIF
              ENDIF
            ENDIF
          ENDDO
        ENDIF

        IF(ALLOCATED(ZREAL)) DEALLOCATE(ZREAL)
  
      ENDIF      ! test NAUXFPL


!     ------------------------------------------------------------------

!*    5. CLOSE OUTPUT FILES
!        ------------------

      IF (LLCPOUT) THEN
        IF (LLPROC1) THEN
          IF (LRFILAF) THEN
            CALL LFILAF(IREP,IULFP,.FALSE.)
          ENDIF
          CALL FAIRME(IREP,IULFP,'KEEP')
        ELSE
          CALL FAIRME(IREP,IULFP,'DELETE')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRSFPDM
