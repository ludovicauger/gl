      SUBROUTINE SPECFITASM


      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVG   ,NFPASS   ,NSMAX    ,NSEFRE   ,NSPEC2   ,
     &            LSPQ     ,LSPL     ,LSPI
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,NBDYSZ   ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00     ,NGPTOTG
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMCST   , ONLY : RDAY     ,RG
      USE YOMCT0   , ONLY : NCONF    ,NQUAD    ,LELAM    ,LNHDYN
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMOP    , ONLY : CFNPL
      USE YOMDYN   , ONLY : NLOSP
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
      USE YOMAFN   , ONLY : CNT      ,CNU      ,CNV      ,CNQ      ,
     &            CNPSI    ,CNKHI    ,CNW      ,CNS      ,CNSCVA   ,
     &            CNSP     ,CNFIS    ,CNGFIS   ,CNST     ,CNDST    ,
     &            CNRDST   ,CNX2T    ,CNXX2T   ,CNXN2T   ,CNWWS    ,
     &            CNPD     ,CNVW     ,CNVD
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMFPC   , ONLY : RFPMXZ
      USE YOMPHY   , ONLY : LMPHYS
      USE YOEPHY   , ONLY : LEPHYS

#ifdef DOC

!**** *SPECFITASM*  - spectral fit of dynamic fields from FA.
!                   and altitude correction on surface fields

!     Purpose.
!     --------
!        To spectrally fit the grid-point pre-processed dynamic data
!        and write them as spectral coefficients in file ARPEGE (or ALADIN),
!        so that SUSPEC (or SUESPEC) can be used after.
!        Altitude correction is done on surface fields which need it.

!**   Interface.
!     ----------
!        *CALL* *SPECFITASM*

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

!        ABORT
!        CHIEN
!        CCHIEN
!        FACILE
!        FADIES
!        FAIRME
!        FAITOU
!        FALSIF
!        LFILAF
!        LFIMST
!        LFINFO
!        REESPESM
!        EREESPESM
!        SPEREESM
!        ESPEREESM
!        SUOZON

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 94-04-08 from SUSPECA/SUGRIDA
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL etc. layout
!        MODIFIED : 95-12-15 J.Boutahar (spectral fit of dynamic fields
!                   from file ALADIN) 
!        Modified : 95-11-14 R. El Khatib altitude correction on T2M, Tmin, Tmax
!        Modified : 96-02-07 R. El Khatib (use NLOSP to fit Ps or Log(Ps))
!        Modified : 96-02-20 L. Isaksen    NFLEV --> NFLEVG
!        Modified : 97-06-02 R. El Khatib  3 NH fields
!        R. El Khatib : 98-04-06 No packing of orography
!        Modified 98-08-10 by K. YESSAD: 
!         - removal of LRPOLE option: 
!           * removal of LRPOLE in YOMCT0.
!           * from now on one reads ARPEGE files
!             without poles, one writes ARPEGE files without poles.
!           * removal of LRPOLE in 'CALL CHIEN'.
!           * removal of LLFICP in 'CALL SPEUVSM'.
!         - correction of some false comments, some false prints.
!    R. El Khatib : 98-08-31 Adiabatic pp.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL ZSPPSI(NSPEC2),ZSPKHI(NSPEC2)

      REAL ZREEL(NBDYSZ), ZV(NBDYSZ)
      REAL ZOROGI(NBDYSZ), ZOROGO(NBDYSZ)
      REAL ZFISI (NBDYSZ), ZFISO (NBDYSZ)
      REAL ZSPOR(NSPEC2), ZSPORI(NSEFRE)
      REAL ZREE2(NBDYSZ)
      REAL ZREAL(NGPTOTG), ZREA2(NGPTOTG)
      REAL ZSPEC (NSPEC2), ZSPECI(NSEFRE)
      INTEGER IDATEF(11)
      REAL ZGEMU(NDGSA:NDGEN)
      CHARACTER*16 CLIDEN,CLLEC
      REAL ZDIFINT(NBDYSZ), ZDIFOUT(NBDYSZ)
      REAL ZDIF   (NBDYSZ)

!     ZOROGI  : unfitted interpolated orog
!     ZFISI   : fitted interpolated orog
!     ZOROGO  : unfitted output orog
!     ZFISO   : fitted output orog
!     ZSPOR   : spectral output orog
!     ZDIFINT : fitted interpolated orog - unfitted interpolated orog
!     ZDIFOUT : fitted output       orog - unfitted output       orog
!     ZDIF    : fitted output       orog - fitted interpolated   orog

#include "fcttim.h"

!      -----------------------------------------------------------


!*       1.    INITIALIZE SPECTRAL FIELDS FROM *FA* FILE.
!              ------------------------------------------


!*       1.1   OPEN FILE.

      CLLEC='CADRE LECTURE   '
      WRITE(UNIT=NULOUT,FMT='(A)')
     &' GRIDPOINT PRE-PROCESSED DATA TO BE READ FROM FILE  '

      IUNTIN = NPPPSH
      INBARI=0
      CALL FAITOU(IREP,IUNTIN,.TRUE.,CFNPL,'OLD',.TRUE.,
     & .TRUE.,1,1,INBARI,CLLEC)

      CALL LFIMST(IREP,IUNTIN,.FALSE.)
      IF (LRFILAF) THEN
        CALL LFILAF(IREP,IUNTIN,.FALSE.)
      ENDIF

!*       1.2   READ AND TEST SOME FIELD

      ZEPS=EPSILON(1.)*10000.
      IF (.NOT.LELAM ) THEN
        CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &   NDGL,NDLON,NLOEN,NMEN,ZGEMU,NHTYP,NFLEVG,
     &   VP00,VALH,VBH,NQUAD,0,NDGSA,NDGEN,
     &   ZEPS,LLFICP,NULOUT)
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
     &   ' YOU READ CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
        WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
        IF (IDATEF(2).NE.IMOI) THEN
          WRITE(NULOUT,*)
     &     ' DIFFERENCE OF DATE BETWEEN FILE AND MODEL'
          CALL ABOR1('SPECFITASM: ABOR1 CALLED')
        ENDIF
      ELSE
        WRITE(NULOUT,*) ' YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &   IDATEF(2),' ',IDATEF(1)
        WRITE(NULOUT,*)
     &   ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)
        IF (IDATEF(6).EQ.1) THEN
          WRITE(NULOUT,*) ' TIME OF FORECAST IN HOURS : ',IDATEF(7)
        ELSEIF (IDATEF(6).EQ.2) THEN
          WRITE(NULOUT,*) ' TIME OF FORECAST IN DAYS : ',IDATEF(7)
        ELSE
          WRITE(NULOUT,*) ' ILLEGAL VALUE FOR IDATEF(6) : ',
     &     IDATEF(6)
          CALL ABOR1('SPECFITASM: ABOR1 CALLED')
        ENDIF
        IAN=NCCAA(NINDAT)
        IJOUR=NDD(NINDAT)
        WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IJOUR,' ',
     &   IMOI,' ',IAN
        WRITE(NULOUT,*) ' SECONDS IN THE DAY :',NSSSSS
        WRITE(NULOUT,*) ' IN HOUR         :',NCTH(NSSSSS)
        ISSS=IDATEF(7)*3600+IDATEF(4)*3600+IDATEF(5)*60
        ZFTIME=RTIME(IDATEF(1),IDATEF(2),IDATEF(3),ISSS          )
        ZMTIME=RTIME(IAN      ,IMOI     ,IJOUR    ,NSSSSS        )
        IF (ZMTIME.GT.ZFTIME+1800..OR.ZMTIME.LE.ZFTIME-1800.) THEN
          WRITE(NULOUT,*)
     &     ' DATE INCONSISTANCY BETWEEN FILE AND MODEL'
          CALL ABOR1('SPECFITASM: ABOR1 CALLED')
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
     &     ' IDENTIFICATION TYPE UNKNOWN : CLIDEN  : ',CLIDEN
        ENDIF
        NDATGU=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)
        NRESGU=IDATEF(4)*100+IDATEF(5)
        IF (IDATEF(9).EQ.10.OR.IDATEF(9).EQ.0) THEN
          IF (IDATEF(7).EQ.0) THEN
            WRITE(UNIT=NULOUT,FMT='(A)')
     &       ' THE GUESS IS AN UN-INITIALIZED ANALYSIS     '
            NECHGU=0
          ELSE
            NECHGU=IDATEF(7)
          ENDIF
        ELSEIF (IDATEF(9).EQ.1) THEN
          IF (IDATEF(7).NE.0) THEN
            WRITE(UNIT=NULOUT,FMT='(A)')
     &       ' INCONSISTENT, WE HAVE AN ANALYSIS           '
            CALL ABOR1('SPECFITASM: ABOR1 CALLED')
          ENDIF
          WRITE(UNIT=NULOUT,FMT='(A)')
     &     ' THE GUESS IS AN INITIALIZED ANALYSIS     '
          NECHGU=0
        ELSE
          CALL ABOR1('SPECFITASM: ABOR1 CALLED')
        ENDIF
      ENDIF

      IF (LLFICP) THEN
        WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
        WRITE(NULOUT,FMT='(A)') ' CASE NO LONGER SUPPORTED '
        WRITE(NULOUT,FMT='(A)') ' FILES PRODUCED BY THE FIRST PART',
     &   ' OF FULL-POS-927 MUST BE WITHOUT POLES.'
        CALL ABOR1(' SPECFITASM: ABOR1 CALLED ')
      ELSE
        WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
        IDEB1=1
        IFIN1=NDGL
      ENDIF
      IINDEX=0
      CALL FAVEUR(IREP,IUNTIN,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     & IDMOPL)

!*       1.4   READ 2 D FIELDS

!*       1.4.1   SURFACE PRESSURE
      INDEX=IINDEX
      CALL FACILE(IREP,IUNTIN,CNSP(1:4),1,CNSP(5:),ZREAL,.FALSE.)
      IF (NLOSP.EQ.1) THEN
        DO JGL=IDEB1,IFIN1
          DO JLON=1,NLOEN(JGL)
            ZREEL(JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ELSE
        DO JGL=IDEB1,IFIN1
          DO JLON=1,NLOEN(JGL)
            ZREEL(JLON+NSTAGP(JGL)) = LOG(ZREAL(INDEX+JLON))
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF
      IF (.NOT.LELAM) THEN
        CALL REESPESM(1,1,ZSPEC,ZREEL)
      ELSE
        CALL EREESPESM(1,1,ZSPEC,ZREEL)
      ENDIF
      DO JSP=1,NSEFRE
        ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
      ENDDO
      CALL FAIENC(IREP,IUNTIN,CNSP(1:4),1,CNSP(5:),ZSPECI,.TRUE.)

!*       1.4.2   SURFACE GEOPOTENTIALS
!     Interpolated one is fitted then return in grid-point
      INDEX=IINDEX
      CALL FACILE(IREP,IUNTIN,CNFIS(1:4),1,CNFIS(5:),ZREAL,.FALSE.)
      DO JGL=IDEB1,IFIN1
        DO JLON=1,NLOEN(JGL)
          ZREEL (JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
          ZOROGI(JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
        ENDDO
        INDEX=INDEX+NLOEN(JGL)
      ENDDO
      IF (.NOT.LELAM) THEN
        CALL REESPESM(1,1,ZSPEC,ZREEL)
        CALL SPEREESM(1,1,ZSPEC,ZFISI)
      ELSE
        CALL EREESPESM(1,1,ZSPEC,ZREEL)
        CALL ESPEREESM(1,1,ZSPEC,ZFISI)
      ENDIF
      INDEX=IINDEX
      DO JGL=IDEB1,IFIN1
        DO JLON=1,NLOEN(JGL)
          ZREA2(INDEX+JLON) = ZFISI(JLON+NSTAGP(JGL))
        ENDDO
        INDEX=INDEX+NLOEN(JGL)
      ENDDO
      DO JGL=IDEB1,IFIN1
        DO JLON=1,NLOEN(JGL)
          ZDIFINT(JLON+NSTAGP(JGL))=ZFISI(JLON+NSTAGP(JGL))-
     &                              ZOROGI(JLON+NSTAGP(JGL))
        ENDDO
      ENDDO
!     Output one :
      INDEX=IINDEX
      CALL FACILE(IREP,IUNTIN,CNGFIS(1:4),1,CNGFIS(5:),ZREAL,.FALSE.)
      DO JGL=IDEB1,IFIN1
        DO JLON=1,NLOEN(JGL)
          ZREE2 (JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
          ZOROGO(JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
        ENDDO
        INDEX=INDEX+NLOEN(JGL)
      ENDDO
      IF (.NOT.LELAM) THEN
        CALL REESPESM(1,1,ZSPEC,ZREE2)
        CALL SPEREESM(1,1,ZSPEC,ZFISO)
      ELSE
        CALL EREESPESM(1,1,ZSPEC,ZREE2)
        CALL ESPEREESM(1,1,ZSPEC,ZFISO)
      ENDIF
      DO JGL=IDEB1,IFIN1
        DO JLON=1,NLOEN(JGL)
          ZDIFOUT(JLON+NSTAGP(JGL))=ZFISO(JLON+NSTAGP(JGL))-
     &                              ZOROGO(JLON+NSTAGP(JGL))
        ENDDO
      ENDDO
!     Warning !!!! exchange fields to enable full use of POS :
      IF (.NOT.LELAM) THEN
        CALL REESPESM(1,1,ZSPOR,ZOROGO)
      ELSE
        CALL EREESPESM(1,1,ZSPOR,ZOROGO)
      ENDIF
      DO JSP=1,NSEFRE
        ZSPORI(JSP)=ZSPOR(NSPINDX(JSP))
      ENDDO
      INCOD=0
      CALL FAGOTE(IREP,IUNTIN,INCOD,INBPDG,INBCSP,ISTRON,IPUILA,
     & IDMOPL)
      CALL FAIENC(IREP,IUNTIN,CNFIS(1:4),1,CNFIS(5:),ZSPORI,.TRUE.)
      CALL FAGOTE(IREP,IUNTIN,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     & IDMOPL)
      CALL FAIENC(IREP,IUNTIN,CNGFIS(1:4),1,CNGFIS(5:),ZREA2,.FALSE.)

!*       1.4.3   SURFACE TEMPERATURES

      ZDTSGDZ=RDTDZ1/RG
!     Interpolated one
      ZDIFMAX=0.
      DO JGL=IDEB1,IFIN1
        DO JLON=1,NLOEN(JGL)
          ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIFINT(JLON+NSTAGP(JGL))))
        ENDDO
      ENDDO
      WRITE (NULOUT,FMT='(
     & '' MAX. DIFFERENCE BETWEEN FITTED'',
     & '' AND UNFITTED INTERPOLATED OROGRAPHIES :  '',
     & F9.2, '' J/kg '')') ZDIFMAX
      WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     & F9.2,'' J/kg '')') RFPMXZ
      IF (ZDIFMAX.GT.RFPMXZ) THEN
!        Abort
        WRITE (NULOUT,FMT='(
     &   '' TOO MUCH DIFFERENCE >> '',
     &   ''INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
        CALL ABOR1
     &   ('FITTED AND UNFITTED INTERPOLATED OROGRAPHIES MISMATCH ')
      ELSE
        IF (LMPHYS.OR.LEPHYS) THEN
!         Correct interpolated surface temperature
          CALL FACILE(IREP,IUNTIN,CNRDST(1:4),1,CNRDST(5:),ZREAL,
     &     .FALSE.)
          INDEX=IINDEX
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREAL(INDEX+JLON) = ZREAL(INDEX+JLON)+
     &         ZDTSGDZ*ZDIFINT(JLON+NSTAGP(JGL))
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          CALL FAIENC(IREP,IUNTIN,CNRDST(1:4),1,CNRDST(5:),ZREAL,
     &     .FALSE.)
        ENDIF
      ENDIF
!     Output one
      ZDIFMAX=0.
      DO JGL=IDEB1,IFIN1
        DO JLON=1,NLOEN(JGL)
          ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIFOUT(JLON+NSTAGP(JGL))))
        ENDDO
      ENDDO
      WRITE (NULOUT,FMT='(
     & '' MAX. DIFFERENCE BETWEEN FITTED'',
     & '' AND UNFITTED OUTPUT OROGRAPHIES :  '',
     & F9.2, '' J/kg '')') ZDIFMAX
      WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     & F9.2,'' J/kg '')') RFPMXZ
      IF (ZDIFMAX.GT.RFPMXZ) THEN
!        Abort
        WRITE (NULOUT,FMT='(
     &   '' TOO MUCH DIFFERENCE >> '',
     &   ''INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
        CALL ABOR1
     &   ('FITTED AND UNFITTED OUTPUT OROGRAPHIES MISMATCH ')
      ELSE
        IF (LMPHYS.OR.LEPHYS) THEN
!         Correct output surface temperature
          CALL FACILE(IREP,IUNTIN,CNST(1:4),1,CNST(5:),ZREAL,.FALSE.)
          INDEX=IINDEX
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREAL(INDEX+JLON) = ZREAL(INDEX+JLON)+
     &                          ZDTSGDZ*ZDIFOUT(JLON+NSTAGP(JGL))
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          CALL FAIENC(IREP,IUNTIN,CNST(1:4),1,CNST(5:),ZREAL,.FALSE.)
        ENDIF
!       Correct output deep soil temperature
        CALL LFINFO(IREP,IUNTIN,CNDST,ILONG,IPOSEX)
        IF (ILONG.NE.0) THEN
          CALL FACILE(IREP,IUNTIN,CNDST(1:4),1,CNDST(5:),ZREAL,.FALSE.)
          INDEX=IINDEX
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREAL(INDEX+JLON) = ZREAL(INDEX+JLON)+
     &                            ZDTSGDZ*ZDIFOUT(JLON+NSTAGP(JGL))
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          CALL FAIENC(IREP,IUNTIN,CNDST(1:4),1,CNDST(5:),ZREAL,.FALSE.)
        ENDIF
!        Correct output pbl temperatures
        CALL LFINFO(IREP,IUNTIN,CNX2T,ILONG,IPOSEX)
        IF (ILONG.NE.0) THEN
          CALL FACILE(IREP,IUNTIN,CNX2T(1:4),1,CNX2T(5:),
     &     ZREAL,.FALSE.)
          INDEX=IINDEX
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREAL(INDEX+JLON) = ZREAL(INDEX+JLON)
     &                           +ZDTSGDZ*ZDIFOUT(JLON+NSTAGP(JGL))
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          CALL FAIENC(IREP,IUNTIN,CNX2T(1:4),1,CNX2T(5:),
     &     ZREAL,.FALSE.)
        ENDIF
        CALL LFINFO(IREP,IUNTIN,CNXX2T,ILONG,IPOSEX)
        IF (ILONG.NE.0) THEN
          CALL FACILE(IREP,IUNTIN,CNXX2T(1:4),1,CNXX2T(5:),
     &     ZREAL,.FALSE.)
          INDEX=IINDEX
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREAL(INDEX+JLON) = ZREAL(INDEX+JLON)
     &                           +ZDTSGDZ*ZDIFOUT(JLON+NSTAGP(JGL))
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          CALL FAIENC(IREP,IUNTIN,CNXX2T(1:4),1,CNXX2T(5:),
     &     ZREAL,.FALSE.)
        ENDIF
        CALL LFINFO(IREP,IUNTIN,CNXN2T,ILONG,IPOSEX)
        IF (ILONG.NE.0) THEN
          CALL FACILE(IREP,IUNTIN,CNXN2T(1:4),1,CNXN2T(5:),
     &     ZREAL,.FALSE.)
          INDEX=IINDEX
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREAL(INDEX+JLON) = ZREAL(INDEX+JLON)
     &         +ZDTSGDZ*ZDIFOUT(JLON+NSTAGP(JGL))
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          CALL FAIENC(IREP,IUNTIN,CNXN2T(1:4),1,CNXN2T(5:),
     &     ZREAL,.FALSE.)
        ENDIF
      ENDIF

!*       1.4.4   PREPARE FOR PBL DISPLACEMENT

      ZDTSGDZ=RDTDZ1/RG
      ZDIFMAX=0.
      DO JGL=IDEB1,IFIN1
        DO JLON=1,NLOEN(JGL)
          ZDIFMAX=MAX(ZDIFMAX,ABS(ZFISO(JLON+NSTAGP(JGL))-
     &     ZFISI(JLON+NSTAGP(JGL))))
        ENDDO
      ENDDO
      WRITE (NULOUT,FMT='(
     & '' MAX. DIFFERENCE BETWEEN FITTED OUTPUT'',
     & '' AND FITTED INTERPOLATED OROGRAPHIES :  '',
     & F9.2, '' J/kg '')') ZDIFMAX

!*    1.5   READ AND WRITE 3D FIELDS

      DO JLEV=1,NFLEVG

        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,'S',JLEV,CNU,ZREAL,.FALSE.)
        CALL FACILE(IREP,IUNTIN,'S',JLEV,CNV,ZREA2,.FALSE.)
        DO JGL=IDEB1,IFIN1
          DO JLON=1,NLOEN(JGL)
            ZREEL(JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
            ZV   (JLON+NSTAGP(JGL)) = ZREA2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        IF (.NOT.LELAM) THEN
          CALL UVSPESM(ZSPPSI,ZSPKHI,ZREEL,ZV,1,1,2)
!*********** bug : CNPSI/CNKHI are reverse everywhere ***********
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPPSI(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNKHI,ZSPECI,.TRUE.)
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPKHI(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNPSI,ZSPECI,.TRUE.)
        ELSE
          CALL EREESPESM(1,1,ZSPEC,ZREEL)
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNU,ZSPECI,.TRUE.)
          CALL EREESPESM(1,1,ZSPEC,ZV)
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNV,ZSPECI,.TRUE.)
        ENDIF

        INDEX=IINDEX
        CALL FACILE(IREP,IUNTIN,'S',JLEV,CNT,ZREAL,.FALSE.)
        DO JGL=IDEB1,IFIN1
          DO JLON=1,NLOEN(JGL)
            ZREEL(JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        IF (.NOT.LELAM) THEN
          CALL REESPESM(1,1,ZSPEC,ZREEL)
        ELSE
          CALL EREESPESM(1,1,ZSPEC,ZREEL)
        ENDIF
        DO JSP=1,NSEFRE
          ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
        ENDDO
        CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNT,ZSPECI,.TRUE.)

        IF (LSPQ) THEN
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,'S',JLEV,CNQ,ZREAL,.FALSE.)
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREEL(JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          IF (.NOT.LELAM) THEN 
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPESM(1,1,ZSPEC,ZREEL)
          ENDIF
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNQ,ZSPECI,.TRUE.)
        ENDIF


!*     1.6   PASSIVE SCALARS

        DO JVAR=1,NFPASS
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,'S',JLEV,CNSCVA(JVAR),ZREAL,.FALSE.)
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREEL(JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          IF (.NOT.LELAM) THEN
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPESM(1,1,ZSPEC,ZREEL)
          ENDIF
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNSCVA(JVAR),ZSPECI,.TRUE.)
        ENDDO


!*       1.7   LIQUID WATER

        IF (LSPL) THEN
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,'S',JLEV,CNW,ZREAL,.FALSE.)
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREEL(JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          IF (.NOT.LELAM) THEN
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPESM(1,1,ZSPEC,ZREEL)
          ENDIF
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNW,ZSPECI,.TRUE.)
        ENDIF

!*       1.8   ICE

        IF (LSPI) THEN
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,'S',JLEV,CNS,ZREAL,.FALSE.)
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREEL(JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          IF (.NOT.LELAM) THEN
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPESM(1,1,ZSPEC,ZREEL)
          ENDIF
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNS,ZSPECI,.TRUE.)
        ENDIF

*       1.8  NON-HYDROSTATIC PRESSURE DEPARTURE

        IF (LNHDYN) THEN
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,'S',JLEV,CNPD,ZREAL,.FALSE.)
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREEL(JLON+NSTAGP(JGL)) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          IF (.NOT.LELAM) THEN
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPESM(1,1,ZSPEC,ZREEL)
          ENDIF
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNPD,ZSPECI,.TRUE.)
        ENDIF

      ENDDO

!*       1.8  NON-HYDROSTATIC VERTICAL VELOCITY >> VERTICAL DIVERGENCE

      IF (LNHDYN) THEN
        CALL FACILE(IREP,IUNTIN,CNWWS(1:4),1,CNWWS(5:),ZREA2,.FALSE.)
        DO JLEV=NFLEVG,1,-1
          INDEX=IINDEX
          CALL FACILE(IREP,IUNTIN,'S',JLEV,CNVW,ZREAL,.FALSE.)
          DO JGL=IDEB1,IFIN1
            DO JLON=1,NLOEN(JGL)
              ZREEL(JLON+NSTAGP(JGL)) = -RG*
     &                      (ZREA2(INDEX+JLON)-ZREAL(INDEX+JLON))
              ZREA2(INDEX+JLON)=ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          IF (.NOT.LELAM) THEN
            CALL REESPESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL EREESPESM(1,1,ZSPEC,ZREEL)
          ENDIF
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
          ENDDO
          CALL FAIENC(IREP,IUNTIN,'S',JLEV,CNVD,ZSPECI,.TRUE.)

        ENDDO
      ENDIF

!*       1.9   CLOSE FILE

      IF (LRFILAF) THEN
        CALL LFILAF(IREP,IUNTIN,.FALSE.)
      ENDIF
      CALL FAIRME(IREP,IUNTIN,'UNKNOWN')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPECFITASM
