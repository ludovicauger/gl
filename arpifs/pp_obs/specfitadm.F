      SUBROUTINE SPECFITADM


      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NPPPSH
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NFLEVL   ,NFLEVG   ,NFPASS   ,NSMAX    ,NSEFRE   ,
     &            NSPEC2G  ,NSPEC2   ,LSPQ     ,LSPL     ,LSPI
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,NGPTOTG  ,NBDYSZ   ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00
      USE YOMCST   , ONLY : RDAY     ,RG
      USE YOMCT0   , ONLY : NCONF    ,NQUAD    ,LRPOLE   ,LELAM    ,
     &            LNHDYN
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMOP    , ONLY : CFNPL    ,NASPIO   ,NAGDIO   ,MAXFIELD
      USE YOMDYN   , ONLY : NLOSP
      USE YOMDAG   , ONLY : NDATGU   ,NECHGU   ,NTYPGU
      USE YOMAFN   , ONLY : CNT      ,CNU      ,CNV      ,CNQ      ,
     &            CNPSI    ,CNKHI    ,CNW      ,CNS      ,CNSCVA   ,
     &            CNSP     ,CNFIS    ,CNGFIS   ,CNST     ,CNDST    ,
     &            CNRDST   ,CNX2T    ,CNXX2T   ,CNXN2T   ,CNPD     ,
     &            CNVW     ,CNVD     ,CNWWS
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMFPC   , ONLY : RFPMXZ
      USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,NSTRIN
      USE YOMMPG   , ONLY : NPOSSP

#ifdef DOC

!**** *SPECFITADM*  - spectral fit of dynamic fields from FA.
!                     and altitude correction on surface fields
!                     DM version of SPECFITASM.

!     Purpose.
!     --------
!        To spectrally fit the grid-point pre-processed dynamic data
!        and write them as spectral coefficients in file ARPEGE (or ALADIN),
!        so that SUSPEC (or SUESPEC) can be used after.
!        Altitude correction is done on surface fields which need it.

!**   Interface.
!     ----------
!        *CALL* *SPECFITADM*

!        Explicit arguments :
!        --------------------
!               None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABOR1
!        CHIEN
!        CCHIEN
!        FA routines
!           FAITOU,FADIES,FALSIF,FACILE,FAIENC,FAIRME
!        LFI routines
!           LFILAF,LFIMST,LFINFO
!        Spectral transforms routines
!           REESPESM,EREESPEDM,SPEREESM,ESPEREEDM,UVSPESM
!        Processor communication routines
!           DISGRID,DIWRGRID,DIWRSPE,
!        DM environment setup routine
!           SUARPIO
!        Is called by SUINIF

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        K. YESSAD *METEO-FRANCE* after routines
!         SPECFITASM (prev. named SPECFITA) of RYAD EL KHATIB *METEO-FRANCE*
!         SUSPECADM and WRMLPPADM of MPP VALPARAISO team (*METEO-FRANCE*)

!     Modifications.
!     --------------
!        ORIGINAL : 97-06-12
!        Modified by K. YESSAD (OCT 1997): residual bugs corrections in DM code.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     LOCAL:

!     Remarks: 

!      Future save of memory is possible for arrays dimensioned
!      with NDLON*(NDGLG+2) if NHTYP>0: the useful dimension is
!      ILOENG0 + sum (jglg=1 to ndglg(jglg)) NLOENG(JGLG) + ILOENGX
!      where:
!      ILOENG0=NLOENG(MAX(NDGSAG,0))
!      ILOENGX=NLOENG(MIN(NDGENG,NDGLG+1))

!      NBDYSZ=NGPTOT in DM code. Only NBDYSZ will be used here
!      to dimension DM-local grid-point arrays.
!      The DM-global version of NBDYSZ is NBDYSZG
!      and the DM-global version of NGPTOT is NGPTOTG;
!      only NGPTOTG will be used here to dimension DM-global grid-point 
!      arrays.

!     * DM-global quantities.
      INTEGER IDATEF(11)
      REAL ZGEMU(NDGSAG:NDGENG)
      CHARACTER*16 CLIDEN,CLLEC
      REAL ZREALG(NDLON*(NDGLG+2))
      REAL ZREA2G(NDLON*(NDGLG+2))
      REAL ZREELG(NGPTOTG)
      REAL ZSPECIG(NSEFRE)
      REAL ZSPECG(NSPEC2G)
      INTEGER IFLD(MAXFIELD)

!     * DM-local quantities.
      REAL ZREEL(NBDYSZ),ZV(NBDYSZ),ZOROG(NBDYSZ)
      REAL ZFISI(NBDYSZ),ZFISO(NBDYSZ)
      REAL ZDIFINT(NBDYSZ),ZDIFOUT(NBDYSZ),ZDIF(NBDYSZ)
      REAL ZSPEC (NSPEC2)
      REAL ZSPPSI(NSPEC2),ZSPKHI(NSPEC2)

!     ZFISI   : fitted interpolated orog
!     ZFISO   : fitted output orog
!     ZDIFINT : fitted interpolated orog - unfitted interpolated orog
!     ZDIFOUT : fitted output       orog - unfitted output       orog
!     ZDIF    : fitted output       orog - fitted interpolated   orog

#include "fcttim.h"

!      -----------------------------------------------------------

!*       1.    OPEN *FA* FILE, READ FRAME VARIABLES AND DO SOME TESTS.
!              -------------------------------------------------------

      IF (MYPROC.LE.NSTRIN) THEN

!*       1.1   OPEN FILE

        CLLEC='CADRE LECTURE   '
        WRITE(UNIT=NULOUT,FMT='(A)')
     &  ' GRIDPOINT PRE-PROCESSED DATA TO BE READ FROM FILE  '

        IUNTIN = NPPPSH
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CFNPL,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)

        CALL LFIMST(IREP,IUNTIN,.FALSE.)
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
        ENDIF

!*       1.2   READ AND TEST SOME FIELD

        ZEPS=EPSILON(1.)*10000.
        IF (.NOT.LELAM ) THEN
          CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &               NDGLG,NDLON,NLOENG,NMENG,ZGEMU,NHTYP,NFLEVG,
     &               VP00,VALH,VBH,LRPOLE,NQUAD,0,NDGSAG,NDGENG,
     &               ZEPS,LLFICP,NULOUT)
        ELSE
          CALL CCHIEN(CLLEC,IUNTIN,0)
          LLFICP=.FALSE.
        ENDIF

!*       1.3   READ AND TEST FILE IDENT AND DATE

        CALL FADIES(IREP,IUNTIN,IDATEF)
        CALL FALSIF(IREP,IUNTIN,CLIDEN)
        IMOI=NMM(NINDAT)
        IF (CLIDEN(1:3).EQ.'CLI') THEN
          WRITE(NULOUT,*)
     &     ' YOU READ CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
          WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
          IF (IDATEF(2).NE.IMOI) THEN
            WRITE(NULOUT,*)
     &       ' DIFFERENCE OF DATE BETWEEN FILE AND MODEL'
            CALL ABOR1('SPECFITADM: ABOR1 CALLED')
          ENDIF
        ELSE
          WRITE(NULOUT,*) ' YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &     IDATEF(2),' ',IDATEF(1)
          WRITE(NULOUT,*)
     &     ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)
          IF (IDATEF(6).EQ.1) THEN
            WRITE(NULOUT,*) ' TIME OF FORECAST IN HOURS : ',IDATEF(7)
          ELSEIF (IDATEF(6).EQ.2) THEN
            WRITE(NULOUT,*) ' TIME OF FORECAST IN DAYS : ',IDATEF(7)
          ELSE
            WRITE(NULOUT,*) ' ILLEGAL VALUE FOR IDATEF(6) : ',
     &       IDATEF(6)
            CALL ABOR1('SPECFITADM: ABOR1 CALLED')
          ENDIF
          IAN=NCCAA(NINDAT)
          IJOUR=NDD(NINDAT)
          WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IJOUR,' ',
     &     IMOI,' ',IAN
          WRITE(NULOUT,*) ' SECONDS IN THE DAY :',NSSSSS
          WRITE(NULOUT,*) ' IN HOUR         :',NCTH(NSSSSS)
          ISSS=IDATEF(7)*3600+IDATEF(4)*3600+IDATEF(5)*60
          ZFTIME=RTIME(IDATEF(1),IDATEF(2),IDATEF(3),ISSS          )
          ZMTIME=RTIME(IAN      ,IMOI     ,IJOUR    ,NSSSSS        )
          IF (ZMTIME.GT.ZFTIME+1800..OR.ZMTIME.LE.ZFTIME-1800.) THEN
            WRITE(NULOUT,*)
     &       ' DATE INCONSISTANCY BETWEEN FILE AND MODEL'
            CALL ABOR1('SPECFITADM: ABOR1 CALLED')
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
            WRITE(UNIT=NULOUT,FMT='(2A)')
     &       ' IDENTIFICATION TYPE UNKNOWN : CLIDEN  : ',CLIDEN
          ENDIF
          NDATGU=IDATEF(1)*100000000+IDATEF(2)*1000000
     &          +IDATEF(3)*10000+IDATEF(4)*100+IDATEF(5)
          IF (IDATEF(9).EQ.10.OR.IDATEF(9).EQ.0) THEN
            IF (IDATEF(7).EQ.0) THEN
              WRITE(UNIT=NULOUT,FMT='(A)')
     &        ' THE GUESS IS AN UN-INITIALIZED ANALYSIS     '
              NECHGU=0
            ELSE
              NECHGU=IDATEF(7)
            ENDIF
          ELSEIF (IDATEF(9).EQ.1) THEN
            IF (IDATEF(7).NE.0) THEN
              WRITE(UNIT=NULOUT,FMT='(A)')
     &         ' INCONSISTENT, WE HAVE AN ANALYSIS           '
              CALL ABOR1('SPECFITADM: ABOR1 CALLED')
            ENDIF
            WRITE(UNIT=NULOUT,FMT='(A)')
     &         ' THE GUESS IS AN INITIALIZED ANALYSIS     '
            NECHGU=0
          ELSE
            CALL ABOR1('SPECFITADM: ABOR1 CALLED')
          ENDIF
        ENDIF

      ENDIF    ! (MYPROC.LE.NSTRIN)

      IF (LLFICP) THEN
        WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
        INDEX=NLOENG(MAX(NDGSAG,0))
        IDEB1=1
        IFIN1=NDGLG
      ELSE
        WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
        INDEX=0
        IDEB1=1
        IFIN1=NDGLG
      ENDIF
!     For DM, SPEREESM is always called without points at the poles.
      LLLFICP=.FALSE.

!     Bounds for spectral coefficients. ISPX-ISPN+1=NSPEC2
      ISPN=NPOSSP(MYSETA)
      ISPX=NPOSSP(MYSETA+1)-1

      INUM=0
      IFIELD=0

!      -----------------------------------------------------------

!*       2.    READ 2D GRID-POINT FIELDS, 
!              TRANSFORM THEM INTO SPECTRAL SPACE THEN WRITE 2D SPECTRAL FIELDS,
!              OR FIT THEM THEN WRITE 2D FITTED GRID-POINT FIELDS.
!              -----------------------------------------------------------------

!*       2.1     SURFACE PRESSURE
!                GP reading, SP writing.

      CALL SUARPIO(1)
      IFIELD=IFIELD+1
      INUM=INUM+1
      IF (INUM.GT.MAXFIELD) THEN
        CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
      ENDIF
      IFLD(INUM)=IFIELD
      LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
      IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
        CALL FACILE(IREP,IUNTIN,CNSP(1:4),1,CNSP(5:),ZREALG,.FALSE.)
        IF(NLOSP.EQ.1) THEN
          ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
        ELSE
          DO JROF=1,NGPTOTG
            ZREELG(JROF)=LOG(ZREALG(INDEX+JROF))
          ENDDO
        ENDIF
        CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
        ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
      ENDIF
      IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
        CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
      ENDIF

      IF (.NOT.LELAM) THEN
        CALL REESPESM(1,1,ZSPEC,ZREEL)
      ELSE
        CALL EREESPEDM(1,1,ZSPEC,ZREEL)
      ENDIF

      CALL SUARPIO(2)
      INUM=INUM+1
      IF (INUM.GT.MAXFIELD) THEN
        CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
      ENDIF
      IF (NASPIO(1,INUM).NE.MYPROC) THEN
        CALL DIWRSPE(INUM,0,0,NSPEC2,ZSPEC)
      ELSE
        ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
        CALL DIWRSPE(INUM,1,0,NSPEC2G,ZSPECG)
        ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
        CALL FAIENC(IREP,IUNTIN,CNSP(1:4),1,CNSP(5:),ZSPECIG,.TRUE.)
      ENDIF

!*       2.2     INPUT SURFACE GEOPOTENTIAL.
!                GP reading, spectral fit, GP writing.
!                Compute difference between GP fitted and GP not fitted
!                 orography.

      CALL SUARPIO(1)
      IFIELD=IFIELD+1
      INUM=INUM+1
      IF (INUM.GT.MAXFIELD) THEN
        CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
      ENDIF
      IFLD(INUM)=IFIELD
      LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
      IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
        CALL FACILE(IREP,IUNTIN,CNFIS(1:4),1,CNFIS(5:),ZREALG,.FALSE.)
        ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
        CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
        ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
      ENDIF
      IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
        CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
      ENDIF
      ZOROG(1:NBDYSZ)=ZREEL(1:NBDYSZ)

      IF (.NOT.LELAM) THEN
        CALL REESPESM(1,1,ZSPEC,ZREEL)
        CALL SPEREESM(1,1,ZSPEC,ZFISI,LLLFICP)
      ELSE
        CALL EREESPEDM(1,1,ZSPEC,ZREEL)
        CALL ESPEREEDM(1,1,ZSPEC,ZFISI)
      ENDIF

      ZDIFINT(1:NBDYSZ)=ZFISI(1:NBDYSZ)-ZOROG(1:NBDYSZ)

      CALL SUARPIO(2)
      INUM=INUM+1
      IF (INUM.GT.MAXFIELD) THEN
        CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
      ENDIF
      IF (NAGDIO(1,INUM).NE.MYPROC) THEN
        CALL DIWRGRID(INUM,0,NBDYSZ,ZFISI)
      ELSE
        ZREELG(1:NBDYSZ)=ZFISI(1:NBDYSZ)
        CALL DIWRGRID(INUM,1,NGPTOTG,ZREELG)
        ZREALG(INDEX+1:INDEX+NGPTOTG)=ZREELG(1:NGPTOTG)
        CALL FAIENC(IREP,IUNTIN,CNGFIS(1:4),1,CNGFIS(5:),ZREALG,.FALSE.)
      ENDIF

!*       2.3     OUTPUT SURFACE GEOPOTENTIAL.
!                GP reading, SP writing.
!                Compute difference between GP fitted and GP not fitted
!                 orography.

      CALL SUARPIO(1)
      IFIELD=IFIELD+1
      INUM=INUM+1
      IF (INUM.GT.MAXFIELD) THEN
        CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
      ENDIF
      IFLD(INUM)=IFIELD
      LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
      IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
        CALL FACILE(IREP,IUNTIN,CNGFIS(1:4),1,CNGFIS(5:),ZREALG,.FALSE.)
        ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
        CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
        ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
      ENDIF
      IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
        CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
      ENDIF
      ZOROG(1:NBDYSZ)=ZREEL(1:NBDYSZ)

      IF (.NOT.LELAM) THEN
        CALL REESPESM(1,1,ZSPEC,ZREEL)
        CALL SPEREESM(1,1,ZSPEC,ZFISO,LLLFICP)
      ELSE
        CALL EREESPEDM(1,1,ZSPEC,ZREEL)
        CALL ESPEREEDM(1,1,ZSPEC,ZFISO)
      ENDIF

      ZDIFOUT(1:NBDYSZ)=ZFISO(1:NBDYSZ)-ZOROG(1:NBDYSZ)

!     Warning !!!! exchange fields to enable full use of POS :
      IF (.NOT.LELAM) THEN
        CALL REESPESM(1,1,ZSPEC,ZOROG)
      ELSE
        CALL EREESPEDM(1,1,ZSPEC,ZOROG)
      ENDIF

      CALL SUARPIO(2)
      INUM=INUM+1
      IF (INUM.GT.MAXFIELD) THEN
        CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
      ENDIF
      IF (NASPIO(1,INUM).NE.MYPROC) THEN
        CALL DIWRSPE(INUM,0,0,NSPEC2,ZSPEC)
      ELSE
        ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
        CALL DIWRSPE(INUM,1,0,NSPEC2G,ZSPECG)
        ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
        CALL FAIENC(IREP,IUNTIN,CNFIS(1:4),1,CNFIS(5:),ZSPECIG,.TRUE.)
      ENDIF

!*       2.4     SURFACE TEMPERATURES
!                Print difference between GP fitted and GP not fitted
!                 orographies for input and output ones.
!                If this difference for input or output ones is above RFPMXZ
!                 generate an ABOR1.
!                If this difference for input or output ones is below RFPMXZ:
!                 GP reading, correction, GP writing for input and output
!                 surface temperatures.

      ZDTSGDZ=RDTDZ1/RG

!     * Interpolated one:
      ZDIFMAX=0.
      DO JBDYSZ=1,NBDYSZ
        ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIFINT(JBDYSZ)))
      ENDDO
      WRITE (NULOUT,FMT='(
     & '' DM-LOCAL MAX. DIFFERENCE BETWEEN FITTED'',
     & '' AND UNFITTED INTERPOLATED OROGRAPHIES :  '',
     & F9.2, '' J/kg '')') ZDIFMAX
      WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     & F9.2,'' J/kg '')') RFPMXZ
      IF (ZDIFMAX.GT.RFPMXZ) THEN
!       Abort
        WRITE (NULOUT,FMT='(
     &  '' TOO MUCH DIFFERENCE >> '',
     &  ''INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
        CALL ABOR1
     &  ('FITTED AND UNFITTED INTERPOLATED OROGRAPHIES MISMATCH ')
      ELSE
!       Correct interpolated surface temperature
        CALL SUARPIO(1)
        IFIELD=IFIELD+1
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        IFLD(INUM)=IFIELD
        LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
        IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
          CALL FACILE
     &     (IREP,IUNTIN,CNRDST(1:4),1,CNRDST(5:),ZREALG,.FALSE.)
          ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
          CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
          ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
        ENDIF
        IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
          CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
        ENDIF
        DO JBDYSZ=1,NBDYSZ
          ZREEL(JBDYSZ)=ZREEL(JBDYSZ)+ZDTSGDZ*ZDIFINT(JBDYSZ)
        ENDDO
        CALL SUARPIO(2)
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        IF (NAGDIO(1,INUM).NE.MYPROC) THEN
          CALL DIWRGRID(INUM,0,NBDYSZ,ZREEL)
        ELSE
          ZREELG(1:NBDYSZ)=ZREEL(1:NBDYSZ)
          CALL DIWRGRID(INUM,1,NGPTOTG,ZREELG)
          ZREALG(INDEX+1:INDEX+NGPTOTG)=ZREELG(1:NGPTOTG)
          CALL FAIENC
     &     (IREP,IUNTIN,CNRDST(1:4),1,CNRDST(5:),ZREALG,.FALSE.)
        ENDIF
      ENDIF

!     * Output one:
      ZDIFMAX=0.
      DO JBDYSZ=1,NBDYSZ
        ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIFOUT(JBDYSZ)))
      ENDDO
      WRITE (NULOUT,FMT='(
     & '' DM-LOCAL MAX. DIFFERENCE BETWEEN FITTED'',
     & '' AND UNFITTED OUTPUT OROGRAPHIES :  '',
     & F9.2, '' J/kg '')') ZDIFMAX
      WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     & F9.2,'' J/kg '')') RFPMXZ
      IF (ZDIFMAX.GT.RFPMXZ) THEN
!       Abort
        WRITE (NULOUT,FMT='(
     &  '' TOO MUCH DIFFERENCE >> '',
     &  ''INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
        CALL ABOR1
     &  ('FITTED AND UNFITTED OUTPUT OROGRAPHIES MISMATCH ')
      ELSE
!       Correct output surface temperature
        CALL SUARPIO(1)
        IFIELD=IFIELD+1
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        IFLD(INUM)=IFIELD
        LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
        IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
          CALL FACILE(IREP,IUNTIN,CNST(1:4),1,CNST(5:),ZREALG,.FALSE.)
          ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
          CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
          ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
        ENDIF 
        IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
          CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
        ENDIF
        DO JBDYSZ=1,NBDYSZ
          ZREEL(JBDYSZ)=ZREEL(JBDYSZ)+ZDTSGDZ*ZDIFOUT(JBDYSZ)
        ENDDO
        CALL SUARPIO(2)
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        IF (NAGDIO(1,INUM).NE.MYPROC) THEN
          CALL DIWRGRID(INUM,0,NBDYSZ,ZREEL)
        ELSE
          ZREELG(1:NBDYSZ)=ZREEL(1:NBDYSZ)
          CALL DIWRGRID(INUM,1,NGPTOTG,ZREELG)
          ZREALG(INDEX+1:INDEX+NGPTOTG)=ZREELG(1:NGPTOTG)
          CALL FAIENC(IREP,IUNTIN,CNST(1:4),1,CNST(5:),ZREALG,.FALSE.)
        ENDIF
!       Correct output deep soil temperature
        CALL SUARPIO(1)
        IFIELD=IFIELD+1
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        IFLD(INUM)=IFIELD
        LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
        IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
          CALL FACILE(IREP,IUNTIN,CNDST(1:4),1,CNDST(5:),ZREALG,.FALSE.)
          ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
          CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
          ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
        ENDIF
        IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
          CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
        ENDIF
        DO JBDYSZ=1,NBDYSZ
          ZREEL(JBDYSZ)=ZREEL(JBDYSZ)+ZDTSGDZ*ZDIFOUT(JBDYSZ)
        ENDDO
        CALL SUARPIO(2)
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        IF (NAGDIO(1,INUM).NE.MYPROC) THEN
          CALL DIWRGRID(INUM,0,NBDYSZ,ZREEL)
        ELSE
          ZREELG(1:NBDYSZ)=ZREEL(1:NBDYSZ)
          CALL DIWRGRID(INUM,1,NGPTOTG,ZREELG)
          ZREALG(INDEX+1:INDEX+NGPTOTG)=ZREELG(1:NGPTOTG)
          CALL FAIENC(IREP,IUNTIN,CNDST(1:4),1,CNDST(5:),ZREALG,.FALSE.)
        ENDIF
!       Correct output pbl temperatures
        CALL LFINFO(IREP,IUNTIN,CNX2T,ILONG,IPOSEX)
        IF (ILONG.NE.0) THEN
          CALL SUARPIO(1)
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IFLD(INUM)=IFIELD
          LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,CNX2T(1:4),1,CNX2T(5:),
     &                  ZREALG,.FALSE.)
            ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
            CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
            ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
            CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
          ENDIF
          DO JBDYSZ=1,NBDYSZ
            ZREEL(JBDYSZ)=ZREEL(JBDYSZ)+ZDTSGDZ*ZDIFOUT(JBDYSZ)
          ENDDO
          CALL SUARPIO(2)
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC) THEN
            CALL DIWRGRID(INUM,0,NBDYSZ,ZREEL)
          ELSE
            ZREELG(1:NBDYSZ)=ZREEL(1:NBDYSZ)
            CALL DIWRGRID(INUM,1,NGPTOTG,ZREELG)
            ZREALG(INDEX+1:INDEX+NGPTOTG)=ZREELG(1:NGPTOTG)
            CALL FAIENC
     &       (IREP,IUNTIN,CNX2T(1:4),1,CNX2T(5:),ZREALG,.FALSE.)
          ENDIF
        ENDIF
        CALL LFINFO(IREP,IUNTIN,CNXX2T,ILONG,IPOSEX)
        IF (ILONG.NE.0) THEN
          CALL SUARPIO(1)
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IFLD(INUM)=IFIELD
          LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,CNXX2T(1:4),1,CNXX2T(5:),
     &                  ZREALG,.FALSE.)
            ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
            CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
            ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
            CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
          ENDIF
          DO JBDYSZ=1,NBDYSZ
            ZREEL(JBDYSZ)=ZREEL(JBDYSZ)+ZDTSGDZ*ZDIFOUT(JBDYSZ)
          ENDDO
          CALL SUARPIO(2)
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC) THEN
            CALL DIWRGRID(INUM,0,NBDYSZ,ZREEL)
          ELSE
            ZREELG(1:NBDYSZ)=ZREEL(1:NBDYSZ)
            CALL DIWRGRID(INUM,1,NGPTOTG,ZREELG)
            ZREALG(INDEX+1:INDEX+NGPTOTG)=ZREELG(1:NGPTOTG)
            CALL FAIENC
     &       (IREP,IUNTIN,CNXX2T(1:4),1,CNXX2T(5:),ZREALG,.FALSE.)
          ENDIF
        ENDIF
        CALL LFINFO(IREP,IUNTIN,CNXN2T,ILONG,IPOSEX)
        IF (ILONG.NE.0) THEN
          CALL SUARPIO(1)
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IFLD(INUM)=IFIELD
          LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,CNXN2T(1:4),1,CNXN2T(5:),
     &                  ZREALG,.FALSE.)
            ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
            CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
            ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
            CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
          ENDIF
          DO JBDYSZ=1,NBDYSZ
            ZREEL(JBDYSZ)=ZREEL(JBDYSZ)+ZDTSGDZ*ZDIFOUT(JBDYSZ)
          ENDDO
          CALL SUARPIO(2)
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC) THEN
            CALL DIWRGRID(INUM,0,NBDYSZ,ZREEL)
          ELSE
            ZREELG(1:NBDYSZ)=ZREEL(1:NBDYSZ)
            CALL DIWRGRID(INUM,1,NGPTOTG,ZREELG)
            ZREALG(INDEX+1:INDEX+NGPTOTG)=ZREELG(1:NGPTOTG)
            CALL FAIENC
     &       (IREP,IUNTIN,CNXN2T(1:4),1,CNXN2T(5:),ZREALG,.FALSE.)
          ENDIF
        ENDIF
      ENDIF

!*       2.5     PREPARE FOR PBL DISPLACEMENT
!                Compute and print difference between GP fitted input 
!                 and GP fitted output orographies.

      ZDIF(1:NBDYSZ)=ZFISO(1:NBDYSZ)-ZFISI(1:NBDYSZ)
      ZDIFMAX=0.
      DO JBDYSZ=1,NBDYSZ
        ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIF(JBDYSZ)))
      ENDDO
      WRITE (NULOUT,FMT='(
     & '' DM-LOCAL MAX. DIFFERENCE BETWEEN FITTED OUTPUT'',
     & '' AND FITTED INTERPOLATED OROGRAPHIES :  '',
     & F9.2, '' J/kg '')') ZDIFMAX

!      -----------------------------------------------------------

!*       3.    READ AND WRITE 3D FIELDS.
!              TRANSFORM THEM INTO SPECTRAL SPACE THEN WRITE 3D SPECTRAL FIELDS.
!              -----------------------------------------------------------------

      IF (NFLEVL.NE.NFLEVG) THEN
        CALL ABOR1(' SPECFITADM: B-LEVEL PARALLELISATION NOT YET CODED')
      ENDIF

      DO JLEV=1,NFLEVL

!*       3.1     MOMENTUM EQUATION VARIABLES. 
!                GP reading (U and V), SP writing ((Khi,Psi) or (U,V)
!                according to LELAM).

        CALL SUARPIO(1)

        IFIELD=IFIELD+1
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        INUMU=INUM
        IFLD(INUM)=IFIELD
        LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
        IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
          CALL FACILE(IREP,IUNTIN,'S',JLEV,CNU,ZREALG,.FALSE.)
          ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
          CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
          ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
        ENDIF
        IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
          CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
        ENDIF

        IFIELD=IFIELD+1
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        INUMV=INUM
        IFLD(INUM)=IFIELD
        LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
        IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
          CALL FACILE(IREP,IUNTIN,'S',JLEV,CNV,ZREALG,.FALSE.)
          ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
          CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
          ZV(1:NBDYSZ)=ZREELG(1:NBDYSZ)
        ENDIF
        IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
          CALL DISGRID(INUM,1,NBDYSZ,ZV)
        ENDIF

        CALL SUARPIO(2)
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        INUMU=INUM
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        INUMV=INUM
        IF (.NOT.LELAM) THEN
          CALL UVSPESM(ZSPPSI,ZSPKHI,ZREEL,ZV,1,1,2)
!*********** bug : CNPSI/CNKHI are reverse everywhere ***********
          IF (NASPIO(1,INUMU).NE.MYPROC) THEN
            CALL DIWRSPE(INUMU,0,0,NSPEC2,ZSPPSI)
          ELSE
            ZSPECG(ISPN:ISPX)=ZSPPSI(1:NSPEC2)
            CALL DIWRSPE(INUMU,1,0,NSPEC2G,ZSPECG)
            ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
            CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNKHI,ZSPECIG,.TRUE.)
          ENDIF
          IF (NASPIO(1,INUMV).NE.MYPROC) THEN
            CALL DIWRSPE(INUMV,0,0,NSPEC2,ZSPKHI)
          ELSE
            ZSPECG(ISPN:ISPX)=ZSPKHI(1:NSPEC2)
            CALL DIWRSPE(INUMV,1,0,NSPEC2G,ZSPECG)
            ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
            CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNPSI,ZSPECIG,.TRUE.)
          ENDIF
        ELSE
          CALL EREESPEDM(1,1,ZSPEC,ZREEL)
          IF (NASPIO(1,INUMU).NE.MYPROC) THEN
            CALL DIWRSPE(INUMU,0,0,NSPEC2,ZSPEC)
          ELSE
            ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
            CALL DIWRSPE(INUMU,1,0,NSPEC2G,ZSPECG)
            ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
            CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNU,ZSPECIG,.TRUE.)
          ENDIF
          CALL EREESPEDM(1,1,ZSPEC,ZV)
          IF (NASPIO(1,INUMV).NE.MYPROC) THEN
            CALL DIWRSPE(INUMV,0,0,NSPEC2,ZSPEC)
          ELSE
            ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
            CALL DIWRSPE(INUMV,1,0,NSPEC2G,ZSPECG)
            ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
            CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNV,ZSPECIG,.TRUE.)
          ENDIF
        ENDIF

!*       3.2     TEMPERATURE.
!                GP reading, SP writing.

        CALL SUARPIO(1)
        IFIELD=IFIELD+1
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        IFLD(INUM)=IFIELD
        LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
        IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
          CALL FACILE(IREP,IUNTIN,'S',JLEV,CNT,ZREALG,.FALSE.)
          ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
          CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
          ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
        ENDIF
        IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
          CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
        ENDIF
        IF (.NOT.LELAM) THEN
          CALL REESPESM(1,1,ZSPEC,ZREEL)
        ELSE
          CALL EREESPEDM(1,1,ZSPEC,ZREEL)
        ENDIF
        CALL SUARPIO(2)
        INUM=INUM+1
        IF (INUM.GT.MAXFIELD) THEN
          CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
        ENDIF
        IF (NASPIO(1,INUM).NE.MYPROC) THEN
          CALL DIWRSPE(INUM,0,0,NSPEC2,ZSPEC)
        ELSE
          ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
          CALL DIWRSPE(INUM,1,0,NSPEC2G,ZSPECG)
          ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNT,ZSPECIG,.TRUE.)
        ENDIF

!*       3.3     MOISTURE.
!                GP reading, SP writing.

        IF (LSPQ) THEN
          CALL SUARPIO(1)
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IFLD(INUM)=IFIELD
          LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,'S',JLEV,CNQ,ZREALG,.FALSE.)
            ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
            CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
            ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
            CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
          ENDIF
          IF (.NOT.LELAM) THEN 
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPEDM(1,1,ZSPEC,ZREEL)
          ENDIF
          CALL SUARPIO(2)
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            CALL DIWRSPE(INUM,0,0,NSPEC2,ZSPEC)
          ELSE
            ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
            CALL DIWRSPE(INUM,1,0,NSPEC2G,ZSPECG)
            ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
            CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNQ,ZSPECIG,.TRUE.)
          ENDIF
        ENDIF

!*       3.4     PASSIVE SCALARS.
!                GP reading, SP writing.

        DO JVAR=1,NFPASS
          CALL SUARPIO(1)
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IFLD(INUM)=IFIELD
          LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,NINISH,'S',JLEV,CNSCVA(JVAR),
     &                  ZREALG,.FALSE.)
            ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
            CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
            ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
            CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
          ENDIF
          IF(.NOT.LELAM) THEN
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPEDM(1,1,ZSPEC,ZREEL)
          ENDIF
          CALL SUARPIO(2)
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            CALL DIWRSPE(INUM,0,0,NSPEC2,ZSPEC)
          ELSE
            ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
            CALL DIWRSPE(INUM,1,0,NSPEC2G,ZSPECG)
            ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
            CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNSCVA(JVAR),
     &                  ZSPECIG,.TRUE.)
          ENDIF
        ENDDO

!*       3.5     LIQUID WATER.
!                GP reading, SP writing.

        IF (LSPL) THEN
          CALL SUARPIO(1)
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IFLD(INUM)=IFIELD
          LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,'S',JLEV,CNW,ZREALG,.FALSE.)
            ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
            CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
            ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
            CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
          ENDIF
          IF (.NOT.LELAM) THEN
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPEDM(1,1,ZSPEC,ZREEL)
          ENDIF
          CALL SUARPIO(2)
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            CALL DIWRSPE(INUM,0,0,NSPEC2,ZSPEC)
          ELSE
            ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
            CALL DIWRSPE(INUM,1,0,NSPEC2G,ZSPECG)
            ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
            CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNW,ZSPECIG,.TRUE.)
          ENDIF
        ENDIF

!*       3.6     ICE.
!                GP reading, SP writing.

        IF (LSPI) THEN
          CALL SUARPIO(1)
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IFLD(INUM)=IFIELD
          LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,'S',JLEV,CNS,ZREALG,.FALSE.)
            ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
            CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
            ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
            CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
          ENDIF
          IF (.NOT.LELAM) THEN
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPEDM(1,1,ZSPEC,ZREEL)
          ENDIF
          CALL SUARPIO(2)
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            CALL DIWRSPE(INUM,0,0,NSPEC2,ZSPEC)
          ELSE
            ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
            CALL DIWRSPE(INUM,1,0,NSPEC2G,ZSPECG)
            ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
            CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNS,ZSPECIG,.TRUE.)
          ENDIF
        ENDIF

!*       3.7     CLOUDINESS.
!                GP reading, SP writing.

!       IF (LSPA) THEN
!         Not yet coded.
!       ENDIF

!*       3.8     NON-HYDROSTATIC PRESSURE DEPARTURE.
!                GP reading, SP writing.

        IF (LNHDYN) THEN
          CALL SUARPIO(1)
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IFLD(INUM)=IFIELD
          LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,'S',JLEV,CNPD,ZREALG,.FALSE.)
             ZREELG(1:NGPTOTG)=ZREALG(INDEX+1:INDEX+NGPTOTG)
             CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
             ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
            CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
          ENDIF
          IF (.NOT.LELAM) THEN
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPEDM(1,1,ZSPEC,ZREEL)
          ENDIF
          CALL SUARPIO(2)
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            CALL DIWRSPE(INUM,0,0,NSPEC2,ZSPEC)
          ELSE
            ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
            CALL DIWRSPE(INUM,1,0,NSPEC2G,ZSPECG)
            ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
            CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNPD,ZSPECIG,.TRUE.)
          ENDIF
        ENDIF

      ENDDO

!*       3.9     NON-HYDROSTATIC HALF LEVEL VERTICAL VELOCITY  ->>
!                PSEUDO-VERTICAL DIVERGENCE.
!                GP reading, SP writing.

      IF (LNHDYN) THEN
        CALL SUARPIO(1)
        CALL FACILE(IREP,IUNTIN,CNWWS(1:4),1,CNWWS(5:),ZREA2G,.FALSE.)
        DO JLEV=NFLEVL,1,-1
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IFLD(INUM)=IFIELD
          LLRECV=.NOT.( NAGDIO(1,INUM).LE.0 .OR. IFLD(INUM).LE.0 )
          IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
            CALL FACILE(IREP,IUNTIN,'S',JLEV,CNVW,ZREALG,.FALSE.)
             DO JROF=1,NGPTOTG
               ZREELG(JROF)=-RG*(ZREA2G(JROF)-ZREALG(INDEX+JROF))
               ZREA2G(JROF)=ZREALG(INDEX+JROF)
             ENDDO
             CALL DISGRID(INUM,0,NGPTOTG,ZREELG)
             ZREEL(1:NBDYSZ)=ZREELG(1:NBDYSZ)
          ENDIF
          IF (NAGDIO(1,INUM).NE.MYPROC.AND.LLRECV) THEN
            CALL DISGRID(INUM,1,NBDYSZ,ZREEL)
          ENDIF
          IF (.NOT.LELAM) THEN
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPEDM(1,1,ZSPEC,ZREEL)
          ENDIF
          CALL SUARPIO(2)
          INUM=INUM+1
          IF (INUM.GT.MAXFIELD) THEN
            CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
          ENDIF
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            CALL DIWRSPE(INUM,0,0,NSPEC2,ZSPEC)
          ELSE
            ZSPECG(ISPN:ISPX)=ZSPEC(1:NSPEC2)
            CALL DIWRSPE(INUM,1,0,NSPEC2G,ZSPECG)
            ZSPECIG(1:NSEFRE)=ZSPECG(1:NSEFRE)
            CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNVD,ZSPECIG,.TRUE.)
          ENDIF
        ENDDO
      ENDIF

!      -----------------------------------------------------------

!*       4.    CLOSE FA FILE.

      INUM=INUM+1
      IF (INUM.GT.MAXFIELD) THEN
        CALL ABOR1(' SPECFITADM: INSUFFICIENT VALUE FOR MAXFIELD')
      ENDIF
      IF (NAGDIO(1,INUM).EQ.MYPROC) THEN

        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
        ENDIF
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPECFITADM
