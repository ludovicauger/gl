      SUBROUTINE WRSFPG(CDCONF)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LFPART2  ,LIOGAUX
      USE YOMMSC   , ONLY : NINTLEN
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSPEC    ,
     &            NSPEC2   ,NFPAUXB  ,NFPSPA   ,NFPSPD
      USE PARFPOS  , ONLY : JPOSLEN  ,JPOSDIR
      USE YOMGRB   , ONLY : MSEC0    ,MSEC1    ,MSEC2SPM ,MSEC3    ,
     &            MSEC4    ,SSEC3    ,MSEC2GG  ,SSEC2    ,NGRBZ    ,
     &            NGRBT    ,NGRBU    ,NGRBV    ,NGRBQ    ,NGRBSP   ,
     &            NGRBW    ,NGRBVO   ,NGRBLNSP ,NGRBD    ,NGRBCLWC ,
     &            NGRBCIWC ,NGRBCC
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNZ      ,CNT      ,
     &            CNU      ,CNV      ,CNQ      ,CNVV     ,CNVOR    ,
     &            CNDIV    ,CNW      ,CNS      ,CNCLF    ,CNSP     ,
     &            CNFIS
      USE YOMFPC   , ONLY : NFPPHY   ,NFPCFU   ,NFPXFU   ,LFPNORM
      USE YOMFPD   , ONLY : NLAT     ,NFPD1
      USE YOMFPG   , ONLY : NFPRGRI  ,NFPRGPG
      USE YOMFP4L  , ONLY : NFLDAFPL ,NFLDDFPL ,NFLDFPXL ,RLEVAFPL ,
     &            RLEVDFPL ,RLEVFPXL ,NBITFPXL ,NAUXFPL  ,NAUX3FPL ,
     &            NGT0FPL  ,NGT03FPL ,NSPAFPL  ,NSPDFPL
      USE YOMDYN   , ONLY : NLOSP    ,TSTEP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMOP    , ONLY : LINC
      USE YOMFPOP  , ONLY : CFPFN
      USE YOMFPSP  , ONLY : SPAFP    ,SPDFP
      USE YOMIOS   , ONLY : NIOGAUX  ,NPCKFGX  ,NEXPBGX
      USE YOMFPIOS , ONLY : NFPXFLD
      USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF  ,NSTAAUXB

#ifdef DOC

!**** *WRSFPG*  - WRITE OUT POST-PROCESSED DYNAMIC FIELDS TO GRIB FILE
!     SPECTRAL FIELDS ARE WRITTEN OUT AS SPECTRAL COEFFICIENTS ;
!     GRID-POINT FIELDS ARE WRITTEN OUT AS GAUSS GRID-POINT FIELDS

!     PURPOSE.
!     --------
!     To copy the vertically post-processed fields from post-processing
!     spectral arrays or unfitted upper air array to output files

!**   INTERFACE.
!     ----------
!     *CALL* *WRSFPG*

!     EXPLICIT ARGUMENTS
!     --------------------
!     CDCONF : configuration of work

!     IMPLICIT ARGUMENTS
!     --------------------

!     METHOD.
!     -------
!     SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!     ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!     Nils Wedi 

!     MODIFICATIONS.
!     --------------
!     ORIGINAL : 95-11-21 based on WRMLPPG,WRSFPH
!     ------------------------------------------------------------------
!     g radnoti 95:02:28: aladin case
!     Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!     Modified 98-08-10 by K. YESSAD: removal of LFPOLE,LRPOLE options.
!      The consequence is that ZREAL does not contain any polar value,
!      non polar values start from element 1.
#endif

      IMPLICIT LOGICAL(L)



      CHARACTER*1 CDCONF, CLP*1, CLPREF*8
      CHARACTER*(JPOSDIR+4+JPOSLEN+5+2) CLFPFN, CLINC*4
      CHARACTER CLFNISH*13,CLLEC*16
      REAL ZREAL (NFPD1,NFPXFLD)
      INTEGER IFLDPTR(NFPAUXB)
      INTEGER IDATEF(11)
      INTEGER IGRIB(NSPEC2),IGRIG(NDLON*(NDGL+2))    
      REAL ZSNA(NSPAFPL,0:NSMAX), ZSMA(NSPAFPL,0:NSMAX), ZSA(NSPAFPL)
      REAL ZSND(NSPDFPL,0:NSMAX), ZSMD(NSPDFPL,0:NSMAX), ZSD(NSPDFPL)
      REAL ZMET(0:NSMAX)
      REAL ZSPEC(NSPEC2)

      INTERFACE
#include "extgpf.h"
      END INTERFACE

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

!     ------------------------------------------------------------------

!     *       1. PREPARATIONS
!     ------------

      LLDYN=CDCONF.EQ.'E'.OR.CDCONF.EQ.'U'.OR.CDCONF.EQ.'Y'.OR.
     &     CDCONF.EQ.'M'.OR.CDCONF.EQ.'Z'
      IF (.NOT.LLDYN) THEN
        CALL ABOR1('WRSFPG:UNKNOWN CONFIGURATION')
      ENDIF

      IFIELDST=NAUXFPL
      DO JF=1,IFIELDST
        IFLDPTR(JF)=JF
      ENDDO

      ISPA2L=NGT0FPL-NGT03FPL
      IREC=NSPAFPL+NSPDFPL+NAUXFPL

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

!     *       1.12 GRIB SETTINGS 
!     -------------
      
      ISEC = NSTEP*TSTEP
      IHOUR = ISEC/3600
      IMIN  = (ISEC-IHOUR*3600)/60
      IDAY  = IHOUR/24
      ILENF = 2*NSPEC
      ILENG = NDLON*NDGL




!     *       2. OPEN OUTPUT FILES
!     -----------------

      IREP=0

!     IULFP1: SH fields , IULFP2: UA GG fields

      ISTEP=NSTEP
      IF (LINC) THEN
        IINC=NINT(REAL(ISTEP)*TSTEP/3600.)
      ELSE
        IINC=ISTEP
      ENDIF
      WRITE(CLINC,'(I4.4)') IINC
      ILEN=INDEX(CFPFN(1),' ')-1

      IF(.NOT.LFPART2) THEN
        CLFPFN=CLP(1:1)//'SH'//CFPFN(1)(1:ILEN)//'+'//CLINC
      ELSE
        CLFPFN='SH'//CFPFN(1)(1:ILEN)//'+'//CLINC
      ENDIF
      CALL PBOPEN(IULFP1,CLFPFN,'w',IRET)
      IF (IRET.LT.0) THEN
        WRITE(NULOUT,'(''ERROR OPENING FILE'',A16)') CLFPFN  
        CALL ABOR1('WRSFPG')
      ENDIF
      WRITE(NULOUT,'(''WRSFPG: WRITE SPECTRAL FIELDS ON FILE '',A17)')
     &     CLFPFN

      IF(.NOT.LFPART2) THEN
        CLFPFN=CLP(1:1)//'UA'//CFPFN(1)(1:ILEN)//'+'//CLINC
      ELSE
        CLFPFN='UA'//CFPFN(1)(1:ILEN)//'+'//CLINC
      ENDIF
      CALL PBOPEN(IULFP2,CLFPFN,'w',IRET)
      IF (IRET.LT.0) THEN
        WRITE(NULOUT,'(''ERROR OPENING FILE'',A17)') CLFPFN  
        CALL ABOR1('WRSFPG')
      ENDIF
      WRITE(NULOUT,
     &     '(''WRSFPG: WRITE UPPER GG FIELDS ON FILES '',A17)') CLFPFN

      INBARP = NFPSPA+NFPSPD+NFPAUXB+NFPPHY+NFPCFU+NFPXFU
      INIMES = 0
      INBARI = 0


!     *       4. EXTRACT AND COPY SPECTRAL FIELDS
!     --------------------------------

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


!     *       4.1 UNDERIVED FITTED POST-PROCESSED FIELDS
!     --------------------------------------

      DO JFLD=1,NSPAFPL
        IFLD=NFLDAFPL(JFLD)
        LLUPPER=(LLDYN.AND.(JFLD.LE.NSPAFPL-ISPA2L))
        LLSURF=LLDYN.AND..NOT.LLUPPER
        IF (LLUPPER) THEN
          IF (CLP.EQ.'V') THEN
!     Potential vorticity levels are written in deci-PVU :
            ILEV=NINT(RLEVAFPL(JFLD)*10000000.)
          ELSE
            ILEV=NINT(RLEVAFPL(JFLD))
          ENDIF
        ELSE
          ILEV=1
        ENDIF

!     compute Norms

        IF (LFPNORM) THEN
          ZMEAN=ZSA(JFLD)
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
        
        ZSPEC(:)=SPAFP(JFLD,:)

        IF (LLUPPER) THEN
          IF (CNAM3DS(IFLD).EQ.CNZ) THEN 
            IGRIBCD = NGRBZ
          ELSEIF(CNAM3DS(IFLD).EQ.CNT) THEN
            IGRIBCD = NGRBT 
          ELSEIF(CNAM3DS(IFLD).EQ.CNU) THEN
            IGRIBCD = NGRBU
          ELSEIF(CNAM3DS(IFLD).EQ.CNV) THEN
            IGRIBCD = NGRBV
          ELSEIF(CNAM3DS(IFLD).EQ.CNQ) THEN
            IGRIBCD = NGRBQ
          ELSEIF(CNAM3DS(IFLD).EQ.CNW) THEN
            IGRIBCD = NGRBCLWC
          ELSEIF(CNAM3DS(IFLD).EQ.CNS) THEN
            IGRIBCD = NGRBCIWC
          ELSEIF(CNAM3DS(IFLD).EQ.CNCLF) THEN
            IGRIBCD = NGRBCC
          ELSEIF(CNAM3DS(IFLD).EQ.CNVOR) THEN
            IGRIBCD = NGRBVO
          ELSEIF(CNAM3DS(IFLD).EQ.CNDIV) THEN
            IGRIBCD = NGRBD
          ELSE
            WRITE(NULOUT,'('' WRSFPG - GRIB CODE UNKNOWN '')')   
            WRITE(NULOUT,'('' IFLD = '',I3.3)') IFLD
            CALL ABOR1('WRSFPG')
          ENDIF  

        ELSEIF(LLSURF) THEN

          IF (CNAM2DS(IFLD).EQ.CNSP) THEN
            IF( NLOSP.EQ.1 ) THEN
              IGRIBCD = NGRBSP
            ELSE
              IGRIBCD = NGRBLNSP
            ENDIF
          ELSEIF (CNAM2DS(IFLD).EQ.CNFIS) THEN       
            IGRIBCD = NGRBZ
          ELSE
            WRITE(NULOUT,'('' WRSFPG - GRIB CODE UNKNOWN '')')   
            WRITE(NULOUT,'('' IFLD = '',I3.3)') IFLD
            CALL ABOR1('WRSFPG')
          ENDIF

        ENDIF 
        IF (CDCONF.EQ.'E') THEN
          CALL MODMSEC(IGRIBCD,ILEV/100,'SH','PL',ZSPEC)
        ELSEIF(CDCONF.EQ.'Z') THEN
          CALL MODMSEC(IGRIBCD,ILEV,'SH','ML',ZSPEC)
        ELSE
          WRITE(NULOUT,'(A)') 'GRIB HEADER NOT CORRECT IMPLEMENTED'
        ENDIF

        CALL GRIBEX(MSEC0,MSEC1,MSEC2SPM,SSEC2,MSEC3,SSEC3,
     &       MSEC4,ZSPEC,ILENF,IGRIB,ILENF,IWORD,'C',IERR)

        IF (IERR.GT.0) THEN
          WRITE(NULOUT,'(A,I3)')
     &         ' RETURN CODE FOR GRIBEX ',IERR
          CALL ABOR1(' PB IN WRSFPG (GRIBEX) ') 
        ENDIF
        
        CALL PBWRITE(IULFP1,IGRIB,IWORD*NINTLEN,IERR)

      ENDDO


!     *       4.2 DERIVED FITTED POST-PROCESSED FIELDS
!     ------------------------------------

      DO JFLD=1,NSPDFPL
        IFLD=NFLDDFPL(JFLD)
        IF (CLP.EQ.'V') THEN
!     Potential vorticity levels are written in deci-PVU :
          ILEV=NINT(RLEVDFPL(JFLD)*10000000.)
        ELSE
          ILEV=NINT(RLEVDFPL(JFLD))
        ENDIF

        ZSPEC(:)=SPDFP(JFLD,:)
        
        IF(CNAM3DS(IFLD).EQ.CNVOR) THEN
          IGRIBCD=NGRBVO
        ELSEIF(CNAM3DS(IFLD).EQ.CNDIV) THEN
          IGRIBCD=NGRBD
        ELSEIF(CNAM3DS(IFLD).EQ.CNVV) THEN
          IGRIBCD=NGRBW
        ENDIF

        IF (CDCONF.EQ.'E') THEN
          CALL MODMSEC(IGRIBCD,ILEV/100,'SH','PL',ZSPEC)
        ELSEIF(CDCONF.EQ.'Z') THEN
          CALL MODMSEC(IGRIBCD,ILEV,'SH','ML',ZSPEC)
        ELSE
          WRITE(NULOUT,'(A)') 'GRIB HEADER NOT CORRECT IMPLEMENTED'
        ENDIF

        CALL GRIBEX(MSEC0,MSEC1,MSEC2SPM,SSEC2,MSEC3,SSEC3,MSEC4,
     &       ZSPEC,ILENF,IGRIB,ILENF,IWORD,'C',IERR)

        IF (IERR.GT.0) THEN
          WRITE(NULOUT,'(A,I3)')
     &         ' RETURN CODE FOR GRIBEX ',IERR
          CALL ABOR1(' PB IN WRSFPG (GRIBEX) ') 
        ENDIF
        
        CALL PBWRITE(IULFP1,IGRIB,IWORD*NINTLEN,IERR)

        IF (LFPNORM) THEN
          ZMEAN=ZSD(JFLD)
          IF (CLP.EQ.'P'.OR.CLP.EQ.'H') THEN
            WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &           CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
          ELSE
            WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &           CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
          ENDIF
        ENDIF
      ENDDO



!     *       5. EXTRACT AND COPY GRID POINT UNFITTED FIELDS
!     -------------------------------------------

      IF (LFPNORM.AND.NAUXFPL.GT.0) THEN
        WRITE(NULOUT,FMT='(''FULL-POS GPNORMS'')')
        IFLDSCH=NFPXFLD
        ICHUNKS=(IFIELDST-1)/IFLDSCH+1
      ELSE
        IFLDSCH=NFPXFLD
        ICHUNKS=0
      ENDIF

      CHUNKS_LOOP:DO JCH=1,ICHUNKS
        IBF=(JCH-1)*IFLDSCH+1
        IEF=MIN(JCH*IFLDSCH,IFIELDST)
        INF=IEF-IBF+1
        CALL EXTGPF(INF,NFPAUXB,NIOGAUX,1,1,LIOGAUX,
     &   GAUXBUF,NLENAUXB,NSTAAUXB,IFLDPTR,IBF,NPCKFGX,
     &   NEXPBGX,ZREAL)

        DYNFLD_LOOP:DO JFLD=IBF,IEF
          IFIELM=JFLD-IBF+1
          IP=1
          IFLD=NFLDFPXL(JFLD)
          INBIT=NBITFPXL(JFLD)
          LLUPPER=(LLDYN.AND.JFLD.LE.NAUX3FPL)
          LLSURF=LLDYN.AND..NOT.LLUPPER
          IF (LLUPPER) THEN
            IF (CLP.EQ.'V') THEN
!     Potential vorticity levels are written in deci-PVU :
              ILEV=NINT(RLEVFPXL(JFLD)*10000000.)
            ELSE
              ILEV=NINT(RLEVFPXL(JFLD))
            ENDIF
          ELSE
            ILEV=1
          ENDIF

          IF (LFPNORM) THEN
            INP=NFPRGPG
            ZMEAN=SSUM(INP,ZREAL(IP,IFIELM),1)/REAL(INP)
            IF ((CLP.EQ.'P'.OR.CLP.EQ.'H').AND.LLUPPER) THEN
              WRITE(NULOUT,FMT='(1X, A1,I5.5,A12,'' : '',E21.15)')
     &         CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
            ELSEIF (LLUPPER) THEN
              WRITE(NULOUT,FMT='(1X, A1,I3.3,A12,'' : '',E21.15)')
     &         CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),ZMEAN
            ELSEIF(LLSURF) THEN
              WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')
     &         CNAM2DS(IFLD),ZMEAN
            ENDIF
          ENDIF

          IF (LLUPPER) THEN
            IF (CNAM3DS(IFLD).EQ.CNZ) THEN 
              IGRIBCD = NGRBZ
            ELSEIF(CNAM3DS(IFLD).EQ.CNT) THEN
              IGRIBCD = NGRBT 
            ELSEIF(CNAM3DS(IFLD).EQ.CNU) THEN
              IGRIBCD = NGRBU
            ELSEIF(CNAM3DS(IFLD).EQ.CNV) THEN
              IGRIBCD = NGRBV
            ELSEIF(CNAM3DS(IFLD).EQ.CNVOR) THEN
              IGRIBCD = NGRBVO
            ELSEIF(CNAM3DS(IFLD).EQ.CNDIV) THEN
              IGRIBCD = NGRBD
            ELSEIF (CNAM3DS(IFLD).EQ.CNQ) THEN
              IGRIBCD=NGRBQ
            ELSEIF(CNAM3DS(IFLD).EQ.CNW) THEN
              IGRIBCD=NGRBCLWC
            ELSEIF(CNAM3DS(IFLD).EQ.CNS) THEN
              IGRIBCD=NGRBCIWC
            ELSEIF(CNAM3DS(IFLD).EQ.CNCLF) THEN
              IGRIBCD=NGRBCC
            ELSEIF(CNAM3DS(IFLD).EQ.CNVV) THEN
              IGRIBCD=NGRBW
            ELSE
              WRITE(NULOUT,'('' WRSFPG - GRIB CODE UNKNOWN '')')
              WRITE(NULOUT,'('' IFLD = '',I3.3)') IFLD
              CALL ABOR1('WRSFPG')
            ENDIF  
       
            IF (CDCONF.EQ.'E') THEN
              CALL MODMSEC(IGRIBCD,ILEV/100,
     &         'GG','PL',ZREAL(1,IFIELM))
            ELSEIF(CDCONF.EQ.'Z') THEN
              CALL MODMSEC(IGRIBCD,ILEV,
     &         'GG','ML',ZREAL(1,IFIELM))
            ELSE
              WRITE(NULOUT,'(A)') 'GRIB HEADER NOT CORRECT IMPLEMENTED'
            ENDIF

            CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,
     &       MSEC4,ZREAL(IP,IFIELM),ILENG,IGRIG,ILENG,
     &       IWORD,'C',IERR)

            IF (IERR.GT.0) THEN
              WRITE(NULOUT,'(A,I3)')
     &         ' RETURN CODE FOR GRIBEX ',IERR
              CALL ABOR1(' PB IN WRSFPG (GRIBEX) ') 
            ENDIF
        
            CALL PBWRITE(IULFP2,IGRIG,IWORD*NINTLEN,IERR)   
          ENDIF
        ENDDO DYNFLD_LOOP
      ENDDO CHUNKS_LOOP

!     *       6. CLOSE OUTPUT FILES
!     ------------------

      CALL PBCLOSE(IULFP1,IERR)
      IF (IERR.LT.0) THEN
        WRITE(NULOUT,'(A,I3)')
     &       ' RETURN CODE FOR PBCLOSE',IERR
        CALL ABOR1(' PB IN wrhfpg (PBCLOSE) ')
      ENDIF
      CALL PBCLOSE(IULFP2,IERR)
      IF (IERR.LT.0) THEN
        WRITE(NULOUT,'(A,I3)')
     &       ' RETURN CODE FOR PBCLOSE',IERR
        CALL ABOR1(' PB IN wrhfpg (PBCLOSE) ')
      ENDIF

      RETURN
      END SUBROUTINE WRSFPG
