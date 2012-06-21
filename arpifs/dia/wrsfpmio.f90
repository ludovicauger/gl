      SUBROUTINE WRSFPMIO(CDCONF)


      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NULFP01
      USE YOMCT0   , ONLY : CNMEXP   ,NSTOP    ,LIOGAUX  ,LOBSC1   ,
     &            LELAM
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NFPASS   ,NFLSUR   ,NSMAX    ,NSEFRE   ,
     &            NSPEC2   ,NS3D     ,NS2D     ,NFPAUXB  ,NFPSPA   ,
     &            NFPSPD
      USE PARFPOS  , ONLY : JPOSLEN  ,JPOSDIR
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNT      ,CNQ      ,
     &            CNVOR    ,CNDIV    ,CNSP     ,CNFIS
      USE YOMFPC   , ONLY : CFPIDEN  ,NFPPHY   ,NFPCFU   ,NFPXFU   ,
     &            NFPGRIB  ,LFPNORM
      USE YOMFPD   , ONLY : NLAT
      USE YOMFPG   , ONLY : NFPRGRI  ,NFPRGPG
      USE YOMFP4L  , ONLY : NFLDAFPL ,NFLDDFPL ,NFLDFPXL ,RLEVAFPL ,
     &            RLEVFPXL ,NBITFPXL ,NAUXFPL  ,NAUX3FPL ,NGT0FPL  ,
     &            NGT03FPL ,NSPAFPL  ,NSPDFPL
      USE YOMLAP   , ONLY : NASM0    ,NSPINDX  ,NSPZERO
      USE YOMGEM   , ONLY : NLOEN
      USE YOMDYN   , ONLY : NLOSP    ,TSTEP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMOP    , ONLY : LINC
      USE YOMFPOP  , ONLY : CFPFN    ,CFPCA
      USE YOMFPIOS , ONLY : NFPXFLD
      USE YOMFPSP  , ONLY : SPAFP    ,SPDFP
      USE YOMIOS   , ONLY : LTRACEIO ,NIOGAUX  ,NBLIOGX  ,NIOBFGX  ,
     &            NPCKFGX  ,NEXPBGX
      USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF  ,NSTAAUXB
      USE YOMVAR   , ONLY : NUPTRA
      USE YOMVWRK  , ONLY : CFVWRK   ,NPCKFTR  ,NEXPBTR
      USE YOMVFP   , ONLY : LREFFP

#ifdef DOC

!**** *WRSFPMIO*  - WRITE OUT POST-PROCESSED DYNAMIC FIELDS AT THE TARGET RESOLUTION
!                ON AN MIO FILE (trhires, traj...) FOR THE UPPERAIR FILES
!               AND ON STANDARD FULLPOS FILES FOR THE SURFACE FIELDS.
!                SPECTRAL FIELDS ARE WRITTEN OUT AS SPECTRAL COEFFICIENTS ;

!     PURPOSE.
!     --------
!        To copy the vertically post-processed fields from post-processing
!        spectral arrays or unfitted upper air array to output MIO files

!**   INTERFACE.
!     ----------
!       *CALL* *WRSFPMIO*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF : configuration of work

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE WRSFP
!        ONE COULD USE NSMAX FOR DIMENSIONING BUT IN THIS CASE,
!        NSMAX IS EQUAL TO NSMAX SINCE WE ARE IN THE TARGET GEOMETRY.

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Jean-Noel Thepaut *Meteo-France*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-09-28
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - SPEREESM looses 1 argument
!         - ZREAL does not contain polar value any longer, the non polar
!           values are now stored in the elements 1 to NGPTOTG.  
!         - no polar values are written on ARPEGE files.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


      CHARACTER*1 CDCONF, CLP*1, CLPREF*8
      CHARACTER*(JPOSDIR+4+JPOSLEN+5) CLFPFN, CLINC*4
      CHARACTER CLFNISH*13,CLLEC*16
      CHARACTER CLFN*128
      CHARACTER CLTIME*8,CLUPTRA*2
!     * First dimension of ZREAL is let to NDLON*(NDGL+2) for consistency with
!       EXTGPF, but the actual useful dimension is NGPTOTG.
      REAL ZREAL (NDLON*(NDGL+2),NFPXFLD)
      REAL ZRSP(0:NDLSM,NDGSA:NDGEN)
      INTEGER IFLDPTR(NFPAUXB)
      INTEGER IDATEF(11)
      REAL ZBUF1(((NS3D*NSPEC2*NFLSUR+NS2D*NSPEC2-1)/512+1)*512)
      REAL ZBUF2(((NS3D*NSPEC2*NFLSUR+NS2D*NSPEC2-1)/512+1)*512)
      REAL ZPA3(NFLSUR,NSPEC2,NS3D)
      REAL ZPA2(NSPEC2,NS2D)

      INTERFACE
#include "fillb.h"
#include "extgpf.h"
      END INTERFACE


      REAL ZSNA(NSPAFPL,0:NSMAX), ZSMA(NSPAFPL,0:NSMAX), ZSA(NSPAFPL)
      REAL ZSND(NSPDFPL,0:NSMAX), ZSMD(NSPDFPL,0:NSMAX), ZSD(NSPDFPL)
      REAL ZMET(0:NSMAX)
      REAL ZSPEC(NSEFRE)

!     IFIELDST : total number of unfitted fields to be extracted
!     IFLDSCH  : number of unfitted fields to be extracted once at a time
!     ICHUNKS  : number of extraction operations to perform
!     IBF      : first field to be extracted from unfitted pp. fields buffer
!     IEF      : last field to be extracted from unfitted pp. fields buffer
!     INF      : actual number of fields to be extracted
!     ZREAL    : extracted unfitted fields
!     IFLDPTR  : array of unfited pp.field pointers for extraction
!     IULFP    : logical unit number of output files
!     IREC     : number of fields to be written out on file
!     ISPA2L   : number of 2D fields in SPAFP

!     ZSNA,ZSND : spectrum at constant n
!     ZSMA,ZSMD : spectrum at constant m
!     ZSA,ZSD   : norm of the fields
!     ZMET      : Metric

      INTEGER LOC
!     ------------------------------------------------------------------

!*       0.1   DEFINE LENGTH OF BUFFER.
!              ------------------------

      IBLEN=((NS3D*NSPEC2*NFLSUR+NS2D*NSPEC2-1)/512+1)*512

!     ------------------------------------------------------------------

!*       0.2   CHECK IF WE ARE IN FGAT.
!              ------------------------

      LLFGAT=LOBSC1.AND.NINT(REAL(NSTOP)*TSTEP/60.).EQ.360
     &             .AND.NINT(REAL(NSTEP)*TSTEP/60.).EQ.180

!     ------------------------------------------------------------------

!*       1.    OPEN TRAJECTORY FILE.
!              ---------------------

!*       1.1   FIND TIME STAMP

      IF(LLFGAT) THEN
        IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
        WRITE(CLTIME,'(''+'',I7.7)') IINC
      ELSE
        IF(NSTEP.GE.0) THEN
          WRITE(CLTIME,'(''+'',I7.7)') NSTEP
        ELSE
          WRITE(CLTIME,'(''-'',I7.7)') -NSTEP
        ENDIF
      ENDIF

!*       1.2   OPEN FILE

      IUSERS  =1
      I1=INDEX(CFVWRK,' ')-1
      IF(LOBSC1) THEN
        IMAXRECS=1
        CLFN=CFVWRK(1:I1)//'/trhires'//CLTIME
      ELSE
        IMAXRECS=2
        WRITE(CLUPTRA,'(I2.2)') NUPTRA-1
        CLFN = CFVWRK(1:I1)//'/traj'//CLUPTRA//CLTIME
      ENDIF
      WRITE(NULOUT,'(''    CLFN IN WRSFPMIO : '',A)')   CLFN
      CALL MIOOPEN(CLFN,IIOTRAJ,'RAW',IMAXRECS,IUSERS,
     &                LTRACEIO,.TRUE.)
      INUMB=1
      IZBUFF=0
      IBUFLEN=0
      CALL MIOBUFR(IIOTRAJ,INUMB,IZBUFF,IZBUFF,IBUFLEN)
      CALL MIOSREC(IIOTRAJ,-1,0,IMAXRECS,0,0)

!     ------------------------------------------------------------------

!*       2. PREPARATIONS
!           ------------


      LLDYN=CDCONF.EQ.'E'.OR.CDCONF.EQ.'U'.OR.CDCONF.EQ.'Y'.OR.
     &      CDCONF.EQ.'M'.OR.CDCONF.EQ.'Z'
      IF (.NOT.LLDYN) THEN
        CALL ABOR1('UNKNOWN CONFIGURATION')
      ENDIF

      IFIELDST=NAUXFPL
      DO JF=1,IFIELDST
        IFLDPTR(JF)=JF
      ENDDO

      ISPA2L=NGT0FPL-NGT03FPL
      IREC=NSPAFPL+NSPDFPL+NAUXFPL
      INP=NFPRGPG+NFPRGRI(1)+NFPRGRI(NLAT(1))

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


!*       3. COPY FROM CURRENT SPECTRAL ARRAYS.
!           ----------------------------------


      IF (LFPNORM.AND.NSPAFPL+NSPDFPL.GT.0) THEN
        WRITE(NULOUT,FMT='(''FULL-POS SPNORMS'')')
        DO JN=0,NSMAX
          ZMET(JN)=1.
        ENDDO
        IF (NSPAFPL.GT.0) THEN
          CALL SPNORMBL(SPAFP,ZSNA,ZSMA,NSPAFPL,ZMET,NSPAFPL,NFPSPA)
          CALL SPNORMAVE(ZSMA,NSPAFPL,NSPAFPL,.FALSE.,ZSA,ZAVE)
        ENDIF
        IF (NSPDFPL.GT.0) THEN
          CALL SPNORMBL(SPDFP,ZSND,ZSMD,NSPDFPL,ZMET,NSPDFPL,NFPSPD)
          CALL SPNORMAVE(ZSMD,NSPDFPL,NSPDFPL,.FALSE.,ZSD,ZDVE)
        ENDIF
      ENDIF


!*       3.1 FILLING OF ZPA3/ZPA2 FROM UNDERIVED FITTED
!             POST-PROCESSED FIELDS.
!            ------------------------------------------


      DO JFLD=1,NSPAFPL
        IFLD=NFLDAFPL(JFLD)
        LLUPPER=(LLDYN.AND.(JFLD.LE.NSPAFPL-ISPA2L))
        LLSURF=LLDYN.AND..NOT.LLUPPER
        IF (LLUPPER) THEN
          IF (CLP.EQ.'V') THEN
!           Potential vorticity levels are written in deci-PVU :
            ILEV=NINT(RLEVAFPL(JFLD)*10000000.)
          ELSE
            ILEV=NINT(RLEVAFPL(JFLD))
          ENDIF
        ELSE
          ILEV=1
        ENDIF

        IF(LLUPPER) THEN
          IF(CNAM3DS(IFLD).EQ.CNT) THEN
            DO JNM=1,NSEFRE
              IS=NSPINDX(JNM)
              ZPA3(ILEV,IS,3)=SPAFP(JFLD,NSPINDX(JNM))
            ENDDO
            DO JN=0,NSMAX
              ZPA3(ILEV,NSPZERO(JN),3)=0.0
            ENDDO
          ELSEIF(CNAM3DS(IFLD).EQ.CNQ) THEN
            DO JNM=1,NSEFRE
              IS=NSPINDX(JNM)
              ZPA3(ILEV,IS,4)=SPAFP(JFLD,NSPINDX(JNM))
            ENDDO
            DO JN=0,NSMAX
              ZPA3(ILEV,NSPZERO(JN),4)=0.0
            ENDDO
          ENDIF
        ELSEIF(LLSURF) THEN
          IF(CNAM2DS(IFLD).EQ.CNSP) THEN
            DO JNM=1,NSEFRE
              IS=NSPINDX(JNM)
              ZPA2(IS,1)=SPAFP(JFLD,NSPINDX(JNM))
            ENDDO
            DO JN=0,NSMAX
              ZPA2(NSPZERO(JN),1)=0.0
            ENDDO

!           LN(PS)

            IF (NLOSP.EQ.0) THEN
              IF(ZPA2(NASM0(0),1).GT.8.E+4) THEN
                WRITE(NULOUT,*) ' ** WRSFPMIO PS ----> LN(PS) **'
                CALL SPEREESM(1,1,ZPA2(1,1),ZRSP)
                DO JGL=1,NDGL
                  DO JLON=1,NLOEN(JGL)
                    ZRSP(JLON,JGL) = LOG(ZRSP(JLON,JGL))
                  ENDDO
                ENDDO
                CALL REESPESM(1,1,ZPA2(1,1),ZRSP)
              ENDIF
            ENDIF
          ELSEIF(CNAM2DS(IFLD).EQ.CNFIS) THEN
            DO JNM=1,NSEFRE
              IS=NSPINDX(JNM)
              ZPA2(IS,2)=SPAFP(JFLD,NSPINDX(JNM))
            ENDDO
            DO JN=0,NSMAX
              ZPA2(NSPZERO(JN),2)=0.0
            ENDDO
          ENDIF
        ENDIF

        IF (LFPNORM) THEN
          ZMEAN=ZSA(JFLD)
          IF ((CLP.EQ.'P'.OR.CLP.EQ.'H').AND.LLUPPER) THEN
            WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &        CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
          ELSEIF (LLUPPER) THEN
            WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &        CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
          ELSEIF(LLSURF) THEN
            WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')
     &        CNAM2DS(IFLD),ZMEAN
          ENDIF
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

!*    DERIVED FITTED POST-PROCESSED FIELDS.

      DO JFLD=1,NSPDFPL
        IFLD=NFLDDFPL(JFLD)
        IF (CLP.EQ.'V') THEN
!        Potential vorticity levels are written in deci-PVU :
          ILEV=NINT(RLEVAFPL(JFLD)*10000000.)
        ELSE
          ILEV=NINT(RLEVAFPL(JFLD))
        ENDIF

        IF(CNAM3DS(IFLD).EQ.CNVOR) THEN
          DO JNM=1,NSEFRE
            IS=NSPINDX(JNM)
            ZPA3(ILEV,IS,1)=SPDFP(JFLD,NSPINDX(JNM))
          ENDDO
          DO JN=0,NSMAX
            ZPA3(ILEV,NSPZERO(JN),1)=0.0
          ENDDO
        ELSEIF(CNAM3DS(IFLD).EQ.CNDIV) THEN
          DO JNM=1,NSEFRE
            IS=NSPINDX(JNM)
            ZPA3(ILEV,IS,2)=SPDFP(JFLD,NSPINDX(JNM))
          ENDDO
          DO JN=0,NSMAX
            ZPA3(ILEV,NSPZERO(JN),2)=0.0
          ENDDO
        ENDIF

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


!*       3.2 FILL BUFFER FOR UPPERAIR FIELD.
!            -------------------------------


      IF(LOBSC1) THEN
        IPACK=NPCKFTR
        IEXPB=NEXPBTR
        ISTA=1
        IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
        CALL FILLB(IWRDS,ZPA3,ZBUF1,IBLEN,ISTA,IPACK,IEXPB)
        IWRDS=NS2D*NSPEC2
        CALL FILLB(IWRDS,ZPA2,ZBUF1,IBLEN,ISTA,IPACK,IEXPB)
      ELSEIF(LREFFP) THEN
        CALL WRSPBUF(ZPA3,ZPA2,2)
!     ELSEIF(LANAFP) THEN
!        IPACK=NPCKFTR
!        IEXPB=NEXPBTR
!        ISTA=1
!        IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
!        CALL FILLB(IWRDS,ZPA3,ZBUF1,IBLEN,ISTA,IPACK,IEXPB)
!        IWRDS=NS2D*NSPEC2
!        CALL FILLB(IWRDS,ZPA2,ZBUF1,IBLEN,ISTA,IPACK,IEXPB)

!        CALL RDSPBUF(ZPA3,ZPA2,2)

!        IPACK=NPCKFTR
!        IEXPB=NEXPBTR
!        ISTA=1
!        IWRDS=(NS3D-NFPASS)*NSPEC2*NFLSUR
!        CALL FILLB(IWRDS,ZPA3,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)
!        IWRDS=NS2D*NSPEC2
!        CALL FILLB(IWRDS,ZPA2,ZBUF2,IBLEN,ISTA,IPACK,IEXPB)
!        DO J=1,IBLEN
!        ZBUF1(J)=ZBUF1(J)-ZBUF2(J)
!        END DO

      ENDIF


!*       4. EXTRACT AND COPY GRID POINT UNFITTED FIELDS
!           -------------------------------------------


!*       4.1 OPEN FILE FOR GRID POINT UNFITTED FIELDS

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
      write(nulout,*) 'CLFPFN = ',CLFPFN
      WRITE(NULOUT,'(''    CLFPFN IN WRSFPMIO : '',A)') CLFPFN

      INBARP = NFPAUXB+NFPPHY+NFPCFU+NFPXFU
      INIMES = 0
      INBARI = 0

      IF (IREC.GT.0) THEN
        CALL FAITOU(IREP,IULFP,.TRUE.,CLFPFN,'UNKNOWN',.TRUE.,
     &   .TRUE.,INIMES,INBARP,INBARI,CFPCA(1))
        CALL LFIMST(IREP,IULFP,.FALSE.)
        CALL FAUTIF(IREP,IULFP,CFPIDEN)
        IF (LELAM) THEN
          INGRIB=0
          INBPDG=0
          INBCSP=0
          ISTRON=0
          IPUILA=0
          IDOMPL=0
        ENDIF
        CALL FAVEUR(IREP,IULFP,INGRIB,INBPDG,INBCSP,
     &   ISTRON,IPUILA,IDMOPL)
      ENDIF


!*       4.2 UPDATE (MISE A JOUR DE LA DATE)

      CLFNISH='ICMSH'//CNMEXP(1:4)//'INIT'
      INQUIRE(FILE=CLFNISH,EXIST=LLEXIST)
      IF (LLEXIST) THEN
        IUNTIN=NINISH
        CLLEC='CADRE LECTURE   '
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)
        CALL LFIMST(IREP,IUNTIN,.FALSE.)
        CALL FADIES(IREP,IUNTIN,IDATEF)
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ELSE
        CALL ABOR1 ('INPUT FILE NOT FOUND')
      ENDIF
      IF (IDATEF(7).EQ.0) THEN                ! Post-processing from  analysis
        ISEC=0
      ELSE                                    ! Post-processing from forecast
        IF (IDATEF(6).EQ.1) THEN
          ISEC=IDATEF(7)*3600
        ELSEIF(IDATEF(6).EQ.2) THEN
          ISEC=IDATEF(7)*3600*24
        ELSE
          ISEC=0
          CALL ABOR1 ('UNKNOWN VALUE IDATEF(6)')
        ENDIF
      ENDIF
      ISEC=ISEC+NINT(REAL(ISTEP)*TSTEP)
      ISEC=ISEC/3600
      IF (ISEC.LE.0) THEN
        IF (IDATEF(9).EQ.0) THEN             ! Analysis
          IDATEF(6) = 1
          IDATEF(7) = 0
          IDATEF(8) = 0
          IDATEF(9) = 0
        ELSE                                 ! Initialized analysis
          IDATEF(6) = 1
          IDATEF(7) = 0
          IDATEF(8) = 0
          IDATEF(9) = 1
          IDATEF(9) = 1
        ENDIF
      ELSE                                   ! N hours or N days forecast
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

!*    4.3 EXTRACTION DES CHAMPS


      IF (LOBSC1) THEN
        IF (LFPNORM.AND.NAUXFPL.GT.0) THEN
          WRITE(NULOUT,FMT='(''FULL-POS GPNORMS'')')
          IFLDSCH=NFPXFLD
          ICHUNKS=(IFIELDST-1)/IFLDSCH+1
        ELSE
          IFLDSCH=NFPXFLD
          ICHUNKS=0
        ENDIF

        DO JCH=1,ICHUNKS
          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,IFIELDST)
          INF=IEF-IBF+1
          CALL EXTGPF(INF,NFPAUXB,NIOGAUX,NIOBFGX,NBLIOGX,LIOGAUX,
     &     GAUXBUF,
     &     NLENAUXB,NSTAAUXB,IFLDPTR,IBF,NPCKFGX,NEXPBGX,ZREAL)

          DO JFLD=IBF,IEF
            IFIELM=JFLD-IBF+1
            IFLD=NFLDFPXL(JFLD)
            INBIT=NBITFPXL(JFLD)
            LLUPPER=(LLDYN.AND.JFLD.LE.NAUX3FPL)
            LLSURF=LLDYN.AND..NOT.LLUPPER
            IF (LLUPPER) THEN
              IF (CLP.EQ.'V') THEN
!            Potential vorticity levels are written in deci-PVU :
                ILEV=NINT(RLEVFPXL(JFLD)*10000000.)
              ELSE
                ILEV=NINT(RLEVFPXL(JFLD))
              ENDIF
            ELSE
              ILEV=1
            ENDIF

            CALL FAGOTE(IREP,IULFP,NFPGRIB,INBIT,INBCSP,
     &       ISTRON,IPUILA,IDMOPL)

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

        ENDDO
      ENDIF


!*       5. CLOSE OUTPUT FILES
!           ------------------


!*    SPECTRAL UPPERAIR FILE.

      IREC=1
      ILEN=ISTA-1
      IF(ILEN.GT.IBLEN) THEN
        WRITE(NULOUT,'(A)') ' WRSFPMIO - BUFFER TO SMALL '
        CALL ABOR1('WRSFPMIO: ABOR1 CALLED')
      ENDIF
      ILEN=((ILEN-1)/512+1)*512
      IB=LOC(ZBUF1)
      CALL MIOWRITE(IIOTRAJ,IREC,ILEN,IB,'WAIT')
      CALL MIOCLOSE(IIOTRAJ,'KEEP')

!*    GRID-POINT FILE.

      IF(LOBSC1) THEN
        IF (IREC.GT.0) THEN
          IF (LRFILAF) THEN
            CALL LFILAF(IREP,IULFP,.FALSE.)
          ENDIF
          CALL FAIRME(IREP,IULFP,'UNKNOWN')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE WRSFPMIO
