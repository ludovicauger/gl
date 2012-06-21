      SUBROUTINE CPREP1


      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,
     &            NDLON    ,NDLSM    ,NFLEVG   ,NSMAX    ,NSEFRE   ,
     &            NSPEC    ,NSPEC2   ,NS3D     ,NS2D     ,NDGLG
      USE YOMDPHY  , ONLY : NVOC     ,NVSO     ,NVEG     ,NVSC     ,
     &            NVSG     ,NVRS     ,NVWV     ,NVXP     ,NVXP2    ,
     &            NCOC     ,NCSS     ,NCSV     ,NCSN     ,NCWV     ,
     &            NCXP     ,NVSF     ,NVCLIP
      USE YOMCT0   , ONLY : CNMEXP   ,NCONF
      USE YOMCST   , ONLY : RG       ,R
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NPOSSH   ,NINISH
      USE YOMGEM   , ONLY : NLOEN    ,NHTYP    ,NBDYSZ   ,NSTAGP   ,
     &            NLOENG
      USE YOMLAP   , ONLY : NVALUE   ,NSPINDX  ,RLAPIN
      USE YOMPHYDS , ONLY : COCEAN   ,CSOILB   ,CVEGET   ,CSNOWC   ,
     &            CSNOWG   ,CRESVR   ,CWAVES   ,CEXTRP   ,CXTRP2   ,
     &            CVARSF   ,CVCLIP   ,NOCEANGB ,NSOILBGB ,NVEGETGB ,
     &            NSNOWCGB ,NSNOWGGB ,NRESVRGB ,NWAVESGB ,NEXTRPGB ,
     &            NXTRP2GB ,NVARSFGB ,NVCLIPGB
      USE YOMGRB   , ONLY : NGRBSWL1 ,NGRBSD   ,NGRBSDOR ,NGRBSWL2 ,
     &            NGRBSR   ,NGRBSWL3 ,NGRBSRC  ,NGRBSWL4
      USE YOMOP    , ONLY : CNMCA
      USE YOMMARS  , ONLY : JPFILN   ,CLFILN   ,IYY      ,IMM      ,
     &            IDD      ,IHH      ,INN      ,ITUI     ,IP1      ,
     &            IP2      ,ITRI
      USE YOMMSC   , ONLY : NINTLEN

#ifdef DOC

! **** *CPREP1*  - Transform GRIB file to FA file (NCONF=901, 902)

! Purpose.
! --------
! 901 : GRIB file format
! 902 : GRIB file format modified for transmission to Paris

! **   Interface.
! ----------
! *CALL* *CPREP1

! Explicit arguments :
! --------------------

! Implicit arguments :
! --------------------
! None

! Method.
! -------
! See documentation

! Externals.
! ----------

! Reference.
! ----------
! ECMWF Research Department documentation of the IFS
! Note de travail ARPEGE NR 17 et  xx

! Author.
! -------
! Mats Hamrud and Philippe Courtier  *ECMWF*

! Modifications.
! --------------
! Original : 87-10-15
! Modification : 90-07-20 (Yves Bouteloup *EERM/CRMD*)
! ALL ACTIVES LINES
! Modification : 91-10-08 (Erik Andersson *ECMWF*)
! Modification : 91-10-27 (Mats Hamrud *ECMWF*)
! Modification : 91-10-27 (J.-J. Morcrette *ECMWF*)
! Modification : 92-04-15 (Y.Bouteloup *DMN*) Addition of
! poles in FA file
! Modification : 92-04-29 (J.-J. Morcrette *ECMWF*)
! Modification : 92-08-01 (Mats Hamrud *ECMWF*)
! Surface fields IO-scheme
! Modification : 94-02-02 (J.M. Piriou *CNRM/GMAP*)
! Initial date of FA output file read on GRIB input file.
! Orography anisotropy and direction
! read from climatological file.
! Modification : 95-06-21 (J.M. Piriou *CNRM/GMAP*)
! Grib file directed reading
! instead of namelist directed reading.
! Modification : 95-12-20 (J.M. Piriou *CNRM/GMAP*)
! Use PBOPEN instaed of BUFFER IN.
! -----------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      IMPLICIT CHARACTER*80 (C)

#include "nammars.h"

      CHARACTER CLCLIC*16
      CHARACTER CLFISH*16,CLFIGG*16
      CHARACTER CLPREF*4,CLSUFF*16
      INTEGER IDATEF(11)
      INTEGER IGRIB(MAX(2*NSPEC,NDLON*(NDGL+2)))
      INTEGER ISEC0(2),ISEC1(60),ISEC2(22+(NDGEN-NDGSA+1))
      INTEGER ISEC3(2),ISEC4(42)
      REAL ZGRBDAT(MAX(2*NSPEC,NDLON*(NDGL+2)))
      REAL ZSEC2(10+2*(NFLEVG+1)),ZSEC3(2)
      REAL ZSINLA(NDGSA:NDGEN)
      REAL ZFASP(NSPEC2) ! Spectral data to write on FA file.
      REAL ZFASPS(NSPEC2) ! Spectral data to send/receive to reespe/speree.
      REAL ZFPDAT(NSEFRE) ! Spectral working array.
      REAL ZFAGG(NDLON*(NDGL+2)) ! Grid-point data to write on FA file.
      PARAMETER(JPSTOIA=4) ! maximum number of intermediate grid-point arrays to be stored.
      REAL ZFAGGA(NDLON*(NDGL+2),JPSTOIA) ! Grid-point data to store.
      INTEGER IGRBS(JPSTOIA) ! grib codes of the stored fields.
      REAL ZFAGGS(NBDYSZ) ! Grid-point data to send/receive to reespe/speree.


! ** Initialization.

      LLFIRAR=.TRUE. ! .true. if first grib article read.
      LLGRB190=.FALSE. ! .true. if this GRIB code filed has been read from file.
      LLGRB191=.FALSE.
      LLGRB192=.FALSE.
      LLGRB193=.FALSE.
      IGRBSN=0 ! number of intermediate grid-point arrays stored.

! ** Read namelist.

      DO JFILN=1,JPFILN
        CLFILN(JFILN)=' '
      ENDDO
      CALL POSNAM(NULNAM,'NAMMARS')
      READ(NULNAM,NAMMARS)

      DO JFILN=1,JPFILN
        IF(CLFILN(JFILN).NE.' ') THEN

! ** Open grib file.

          WRITE(NULOUT,FMT='(2a)')
     &     'INITIAL GRIB DATA TO BE READ FROM FILE ',CLFILN(JFILN)
          CALL PBOPEN(NINISH,CLFILN(JFILN),'r',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'(A,I2)')
     &       'CPREP1: PROBLEM IN PBOPEN, IRET=',IRET
            CALL ABOR1('CPREP1: PROBLEM IN PBOPEN')
          ENDIF
          ILENWOR=MAX(2*NSPEC,NDLON*(NDGL+2)) ! array dimension in words.
          ILENBYT=ILENWOR*NINTLEN ! array dimension in bytes.

! Control dimensioning.

          WRITE(NULOUT,*) 'ILENWOR=',ILENWOR
          WRITE(NULOUT,*) 'ILENBYT=',ILENBYT
          WRITE(NULOUT,*) 'NSPEC=',NSPEC
          WRITE(NULOUT,*) 'NSPEC2=',NSPEC2
          WRITE(NULOUT,*) 'NSEFRE=',NSEFRE
          WRITE(NULOUT,*) 'NDLSM=',NDLSM
          WRITE(NULOUT,*) 'NDLON=',NDLON
          WRITE(NULOUT,*) 'NDGL=',NDGL
          WRITE(NULOUT,*) 'NDGEN=',NDGEN
          WRITE(NULOUT,*) 'NDGSA=',NDGSA
          WRITE(NULOUT,*) 'NFLEVG=',NFLEVG
          WRITE(NULOUT,*) 'NLOEN=',NLOEN

  100     CONTINUE

! ** Read grib article.

          WRITE(NULOUT,*)
     &     '---------------------------------------------'
          IF(NCONF.EQ.902)THEN
            READ(NINISH,END=200) ILONS,(IGRIB(JI),JI=1,ILONS)
          ELSEIF(NCONF.EQ.901)THEN
            IRET=0
            CALL PBGRIB(NINISH,IGRIB,ILENBYT,ILONS,IRET)
            IF(IRET.EQ.0) THEN
            ELSEIF(IRET.EQ.-1) THEN

! End of file.

              GOTO 200
            ELSE
              WRITE(NULOUT,'(A,I2)')
     &         'CPREP1: PROBLEM IN PBGRIB, IRET=',IRET
              CALL ABOR1('CPREP1: PROBLEM IN PBGRIB')
            ENDIF
          ELSE
            CALL ABOR1('ERROR CPREP1 NCONF!')
          ENDIF

! ** Decode grib article.

          ZGOL=8.888888E20
          DO JB=1,ILENWOR
            ZGRBDAT(JB)=ZGOL
          ENDDO
          CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &     ZGRBDAT,ILENWOR,IGRIB,ILENWOR,IWORD,'D',IERR)
          IF(IERR.NE.0) THEN
            WRITE(NULOUT,*) 'IERR=',IERR
            CALL ABOR1('ERROR CPREP1 GRIBEX!')
          ENDIF

! Check extrema of decoded field.

          ZMIN=ZGRBDAT(1)
          ZMAX=ZGRBDAT(1)
          ZMEA=0.
          IDONR=0
          IDONRN=ILENWOR
          IDONRX=1
          DO JB=1,ILENWOR
            IF(ZGRBDAT(JB).NE.ZGOL) THEN
              IDONR=IDONR+1
              IDONRN=MIN(IDONRN,JB)
              IDONRX=MAX(IDONRX,JB)
              ZMIN=MIN(ZMIN,ZGRBDAT(JB))
              ZMAX=MAX(ZMAX,ZGRBDAT(JB))
              ZMEA=ZMEA+ZGRBDAT(JB)
            ENDIF
          ENDDO
          ZMEA=ZMEA/IDONR
          WRITE(NULOUT,'(a,i4,a,i8,3(a,e16.7))')
     &     ' Parameter ',ISEC1(6),' read: size '
     &     ,IDONR,' min ',ZMIN,' max ',ZMAX,' mea ',ZMEA

          IPARAM=ISEC1(6) ! grib code of the field.
          ILEVTY=ISEC1(7) ! type of level.
          ILEVEL=ISEC1(8) ! level.
          IDATRT=ISEC2(1) ! data representation type.
          IREPRM=ISEC2(6) ! resolution flag.

! ** Open FA file.

          IF(LLFIRAR) THEN

! First grib article read.
! The FA file has not yet been opened.
! It is necessary to open FA file here
! in order to get date and time from grib file.

            LLFIRAR=.FALSE.

! Initialize date.

            IDATEF(1)=ISEC1(10)+1900
            IDATEF(2)=ISEC1(11)
            IDATEF(3)=ISEC1(12)
            IDATEF(4)=ISEC1(13)
            IDATEF(5)=ISEC1(14)
            IDATEF(6)=1
            IDATEF(7)=0
            IDATEF(8)=0
            IDATEF(9)=10
            IDATEF(10)=0
            IDATEF(11)=0

! Write out date.

            WRITE(NULOUT,*) 'Grib file date =',IDATEF

! Initialize FA parameters.

            INTIMES=1
            INBARP=NS3D*NFLEVG + NS2D

! Open file.

            CLFAFILN='CN90x'//CNMEXP(1:4)//'INIT' ! ARPEGE file name.
            WRITE(NULOUT,*) 'OPEN ARPEGE FILE ',CLFAFILN
            CALL FAITOU(IREP,NPOSSH,.TRUE.,CLFAFILN,'UNKNOWN'
     &       ,.TRUE.,.TRUE.,INTIMES,INBARP,INBARI,CNMCA)
            CALL LFIMST(IREP,NPOSSH,.FALSE.)
            CALL FANDAR(IREP,NPOSSH,IDATEF)
          ELSE

! This grib article is not the first read.
! We check now if its date is compatible
! with previous ones.

            IF(ISEC1(10)+1900.NE.IDATEF(1)
     &       .OR.ISEC1(11).NE.IDATEF(2)
     &       .OR.ISEC1(12).NE.IDATEF(3)
     &       .OR.ISEC1(13).NE.IDATEF(4)
     &       .OR.ISEC1(14).NE.IDATEF(5)) THEN
              WRITE(NULOUT,*) 'CPREP1: DATE INCONSISTENCY!...'
              WRITE(NULOUT,*) 'isec1=',ISEC1
              WRITE(NULOUT,*) 'idatef=',IDATEF
            ENDIF
          ENDIF

! ** Reorder arrays.

! Grib coding conventions values.

          IDATRTG=4 ! data representation type: grid-point fields.
          IDATRTS=50 ! data representation type: spectral fields.

          IF(IDATRT.EQ.IDATRTS) THEN

! The field is spectral type.

            WRITE(NULOUT,*) 'Spectral field read.'
            LLINPFS=.TRUE. ! .true. if the input field is spectral.

! Initialize to zero.

            DO JINDEX=1,NSPEC2
              ZFASP(JINDEX)=0.
            ENDDO

! Initialize from grib file.

            WRITE(NULOUT,*) 'ireprm=',IREPRM
            INDEX=0
            DO JM=0,NSMAX
              DO JN=JM,NSMAX
                INDEX=INDEX+1
                ZFASP(INDEX)=ZGRBDAT(INDEX)
                INDEX=INDEX+1
                IF(JM.NE.0) THEN
                  ZFASP(INDEX)=ZGRBDAT(INDEX)
                ELSE
                  ZFASP(INDEX)=0.
                ENDIF
              ENDDO
            ENDDO
          ELSEIF(IDATRT.EQ.IDATRTG) THEN

! The field is grid-point type.

            WRITE(NULOUT,*) 'Grid-point field read.'
            LLINPFS=.FALSE.

! Initialize to zero.

            DO JINDEX=1,NDLON*(NDGL+2)
              ZFAGG(JINDEX)=0.
            ENDDO

! Initialize from grib file.

            ILENG=0
            INDEX=NLOEN(1)
            DO JGL=1,NDGL
              DO JLON=1,NLOEN(JGL)
                ILENG=ILENG+1
                ZFAGG(INDEX+JLON)=ZGRBDAT(INDEX+JLON-NLOEN(1))
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            WRITE(NULOUT,*)
     &       'model information size in words ILENG = ',ILENG
            IF(ILENG.NE.IDONR) THEN
              WRITE(NULOUT,*) 'ERROR in size: ',ILENG,IDONR
              STOP
            ENDIF
          ELSE
            WRITE(NULOUT,*)
     &       'CPREP1 parameter',IPARAM,': idatrt wrong 1!...'
            WRITE(NULOUT,*) 'ISEC2=',ISEC2
            CALL ABOR1('CPREP1: ABOR1 CALLED')
          ENDIF

! Check consistency between grib file grid and ARPEGE grid.

          IF(ILEVTY.NE.1.AND.ILEVTY.NE.109.AND.ILEVTY.NE.112) THEN
            WRITE(NULOUT,*) 'LEVEL TYPE ' ,ILEVTY,'!'
            CALL ABOR1('ERROR CPREP1 LEVEL!')
          ENDIF
          IF(.NOT.LLINPFS.AND.ISEC2(10).NE.NDGNH) THEN
            WRITE(NULOUT,*) 'RESOLUTION OF MODEL ',NDGNH
     &       ,' ,OF INITIAL DATA ',ISEC2(10),'!'
            CALL ABOR1('ERROR CPREP1 NDGNH')
          ENDIF
          IF(.NOT.LLINPFS.AND.NHTYP.NE.0) THEN
            DO JGL=1,NDGL
              IF(NLOEN(JGL).NE.ISEC2(22+JGL)) THEN
                WRITE(NULOUT,*) 'INCONSISTENT REDUCED GRID'
                WRITE(NULOUT,*) 'IN MODEL ',(NLOEN(JB),JB=1,NDGL)
                WRITE(NULOUT,*) 'IN FILE  ',
     &           (ISEC2(22+JB),JB=1,NDGL),'!'
                CALL ABOR1('ERROR CPREP1 NLOEN!')
              ENDIF
            ENDDO
          ENDIF

! ** Determine what to do on current parameter.

! Actions to do:

          LLSCAL=.FALSE. ! .true. if the current parameter has to be scaled.
          LLOUTFS=.TRUE. ! .true. if the output field has to be spectral.
          LL3DMOD=.FALSE. ! .true. if the spectral field has to be scaled by rlapin.
          LLWRIF=.TRUE. ! .true. if the field has simply to be rewritten on the FA file.

          IF(IPARAM.EQ.138) THEN

! Vorticity.

            CLPREF='S'
            INIVEAU=ILEVEL
            CLSUFF='FONC.COURANT'
            LL3DMOD=.TRUE.
          ELSEIF(IPARAM.EQ.155) THEN

! Divergence.

            CLPREF='S'
            INIVEAU=ILEVEL
            CLSUFF='POT.VITESSE '
            LL3DMOD=.TRUE.
          ELSEIF(IPARAM.EQ.130) THEN

! Temperature.

            CLPREF='S'
            INIVEAU=ILEVEL
            CLSUFF='TEMPERATURE '
          ELSEIF(IPARAM.EQ.133) THEN

! Specific humidity.

            CLPREF='S'
            INIVEAU=ILEVEL
            CLSUFF='HUMI.SPECIFI'
          ELSEIF(IPARAM.EQ.152) THEN

! Log(surface pressure).

            CLPREF='SURF'
            INIVEAU=0
            CLSUFF='PRESSION    '
          ELSEIF(IPARAM.EQ.129) THEN

! Orography.

            CLPREF='SPEC'
            INIVEAU=0
            CLSUFF='SURFGEOPOTENTI'
          ELSEIF(IPARAM.EQ.190) THEN

! Orography: EW component of sub-grid scale orographic variance.

            LLOUTFS=.FALSE.
            LLWRIF=.FALSE.
            LLGRB190=.TRUE.
            CLPREF=' '
            INIVEAU=0
            CLSUFF=' '
          ELSEIF(IPARAM.EQ.191) THEN

! Orography: NS component of sub-grid scale orographic variance.

            LLOUTFS=.FALSE.
            LLWRIF=.FALSE.
            LLGRB191=.TRUE.
            CLPREF=' '
            INIVEAU=0
            CLSUFF=' '
          ELSEIF(IPARAM.EQ.192) THEN

! Orography: NWSE component of sub-grid scale orographic variance.

            LLOUTFS=.FALSE.
            LLWRIF=.FALSE.
            LLGRB192=.TRUE.
            CLPREF=' '
            INIVEAU=0
            CLSUFF=' '
          ELSEIF(IPARAM.EQ.193) THEN

! Orography: NESW component of sub-grid scale orographic variance.

            LLOUTFS=.FALSE.
            LLWRIF=.FALSE.
            LLGRB193=.TRUE.
            CLPREF=' '
            INIVEAU=0
            CLSUFF=' '
          ELSEIF(IPARAM.EQ.160) THEN

! Orography: sigma.

            LLOUTFS=.FALSE.
            CLPREF='SURF'
            INIVEAU=0
            CLSUFF='ET.GEOPOTENT'

            LL160=.TRUE.
          ELSEIF(IPARAM.EQ.161) THEN

! Orography: anisotropy.

            LLOUTFS=.FALSE.
            CLPREF='SURF'
            INIVEAU=0
            CLSUFF='VAR.GEOP.ANI'
            LL161=.TRUE.
          ELSEIF(IPARAM.EQ.162) THEN

! Orography: angle of principal axis.

            LLOUTFS=.FALSE.
            CLPREF='SURF'
            INIVEAU=0
            CLSUFF='VAR.GEOP.DIR'
            LL162=.TRUE.
          ELSEIF(IPARAM.EQ.200) THEN

! Orography: variance (old).

            INDEX=NLOEN(1)
            DO JGL=1,NDGL
              DO JLON=1,NLOEN(JGL)
                ZFAGG(INDEX+JLON)=RG*SQRT(ZFAGG(INDEX+JLON))
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            LLOUTFS=.FALSE.
            CLPREF='SURF'
            INIVEAU=0
            CLSUFF='ET.GEOPOTENT'
          ELSE

! Look for surface fields.

            IOK=0

! ocean.

            DO JC=1,NCOC
              DO JV=1,NVOC
                IF(COCEAN(JC,JV).NE.' '.AND.
     &           NOCEANGB(JC,JV).EQ.IPARAM) THEN
                  IOK=1
                  LLOUTFS=.FALSE.
                  CLPREF=COCEAN(JC,JV)(1:4)
                  INIVEAU=0
                  CLSUFF=COCEAN(JC,JV)(5:)
                ENDIF
              ENDDO
            ENDDO

! soilb.

            DO JC=1,NCSS
              DO JV=1,NVSO
                IF(CSOILB(JC,JV).NE.' '.AND.
     &           NSOILBGB(JC,JV).EQ.IPARAM) THEN
                  IOK=1
                  LLOUTFS=.FALSE.
                  CLPREF=CSOILB(JC,JV)(1:4)
                  INIVEAU=0
                  CLSUFF=CSOILB(JC,JV)(5:)
                ENDIF
              ENDDO
            ENDDO

! veget.

            DO JC=1,NCSV
              DO JV=1,NVEG
                IF(CVEGET(JC,JV).NE.' '.AND.
     &           NVEGETGB(JC,JV).EQ.IPARAM) THEN
                  IOK=1
                  LLOUTFS=.FALSE.
                  CLPREF=CVEGET(JC,JV)(1:4)
                  INIVEAU=0
                  CLSUFF=CVEGET(JC,JV)(5:)
                ENDIF
              ENDDO
            ENDDO

! snowc.

            DO JC=1,NCSN
              DO JV=1,NVSC
                IF(CSNOWC(JC,JV).NE.' '.AND.
     &           NSNOWCGB(JC,JV).EQ.IPARAM) THEN
                  IOK=1
                  LLOUTFS=.FALSE.
                  CLPREF=CSNOWC(JC,JV)(1:4)
                  INIVEAU=0
                  CLSUFF=CSNOWC(JC,JV)(5:)
                ENDIF
              ENDDO
            ENDDO

! snowg.

            DO JV=1,NVSG
              IF(CSNOWG(JV).NE.' '.AND.
     &         NSNOWGGB(JV).EQ.IPARAM) THEN
                IOK=1
                LLOUTFS=.FALSE.
                CLPREF=CSNOWG(JV)(1:4)
                INIVEAU=0
                CLSUFF=CSNOWG(JV)(5:)
              ENDIF
            ENDDO

! resvr.

            DO JV=1,NVRS
              IF(CRESVR(JV).NE.' '.AND.
     &         NRESVRGB(JV).EQ.IPARAM) THEN
                IOK=1
                LLOUTFS=.FALSE.
                CLPREF=CRESVR(JV)(1:4)
                INIVEAU=0
                CLSUFF=CRESVR(JV)(5:)
              ENDIF
            ENDDO

! waves.

            DO JC=1,NCWV
              DO JV=1,NVWV
                IF(CWAVES(JC,JV).NE.' '.AND.
     &           NWAVESGB(JC,JV).EQ.IPARAM) THEN
                  IOK=1
                  LLOUTFS=.FALSE.
                  CLPREF=CWAVES(JC,JV)(1:4)
                  INIVEAU=0
                  CLSUFF=CWAVES(JC,JV)(5:)
                ENDIF
              ENDDO
            ENDDO

! extrp.

            DO JC=1,NCXP
              DO JV=1,NVXP
                IF(CEXTRP(JC,JV).NE.' '.AND.
     &           NEXTRPGB(JC,JV).EQ.IPARAM) THEN
                  IOK=1
                  LLOUTFS=.FALSE.
                  CLPREF=CEXTRP(JC,JV)(1:4)
                  INIVEAU=0
                  CLSUFF=CEXTRP(JC,JV)(5:)
                ENDIF
              ENDDO
            ENDDO

! xtrp2.

            DO JV=1,NVXP2
              IF(CXTRP2(JV).NE.' '.AND.
     &         NXTRP2GB(JV).EQ.IPARAM) THEN
                IOK=1
                LLOUTFS=.FALSE.
                CLPREF=CXTRP2(JV)(1:4)
                INIVEAU=0
                CLSUFF=CXTRP2(JV)(5:)
              ENDIF
            ENDDO

! varsf.

            DO JV=1,NVSF
              IF(CVARSF(JV).NE.' '.AND.
     &         NVARSFGB(JV).EQ.IPARAM) THEN
                IOK=1
                LLOUTFS=.FALSE.
                CLPREF=CVARSF(JV)(1:4)
                INIVEAU=0
                CLSUFF=CVARSF(JV)(5:)
              ENDIF
            ENDDO

! vclip.

            DO JV=1,NVCLIP
              IF(CVCLIP(JV).NE.' '.AND.
     &         NVCLIPGB(JV).EQ.IPARAM) THEN
                IOK=1
                LLOUTFS=.FALSE.
                CLPREF=CVCLIP(JV)(1:4)
                INIVEAU=0
                CLSUFF=CVCLIP(JV)(5:)
              ENDIF
            ENDDO
            IF(IOK.EQ.0) THEN

! Unattended parameter.

              WRITE(NULOUT,*)
     &         'Parameter ',IPARAM,' unattended!...'
              GOTO 100
            ENDIF
          ENDIF
          IF(LL3DMOD.AND.LLINPFS) THEN

! Modify 3D spectral fields spectrum.

            WRITE(NULOUT,*) 'Modify 3D spectral fields spectrum.'
            DO JNM=1,NSPEC2
              ZFASP(JNM)=ZFASP(JNM)*RLAPIN(NVALUE(JNM))
            ENDDO
          ENDIF

! ** Spectral direct/inverse transform.

          IF(LLINPFS.AND..NOT.LLOUTFS) THEN

! The input field is spectral and the output one
! has to be grid-point.

            WRITE(NULOUT,*) 'Call speree.'
            CALL SPEREESM(1,1,ZFASP,ZFAGGS,.FALSE.)
            INDEX=NLOEN(1)
            DO JGL=1,NDGLG
              DO JLON=1,NLOENG(JGL)
                ZFAGG(INDEX+JLON)=ZFAGGS(JLON+NSTAGP(JGL))
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
          ELSEIF(.NOT.LLINPFS.AND.LLOUTFS) THEN

! The input field is grid-point and the output one
! has to be spectral.

            INDEX=NLOEN(1)
            DO JGL=1,NDGLG
              DO JLON=1,NLOENG(JGL)
                ZFAGGS(JLON+NSTAGP(JGL))=ZFAGG(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,*) 'Call reespe.'
            CALL REESPESM(1,1,ZFASP,ZFAGGS)
          ENDIF

! ** Odd scalings.

          ZD1=0.07
          ZD2=0.21
          ZD3=0.72
          ZD4=1.89
          IF(IPARAM.EQ.NGRBSWL1) THEN
            LLSCAL=.TRUE.
            ZSCALE=1000.0
          ELSEIF(IPARAM.EQ.NGRBSD  ) THEN
            LLSCAL=.TRUE.
            ZSCALE=1000.0
          ELSEIF(IPARAM.EQ.NGRBSWL2) THEN
            LLSCAL=.TRUE.
            ZSCALE=1000.0*ZD2/ZD1
          ELSEIF(IPARAM.EQ.NGRBSR  ) THEN
            LLSCAL=.TRUE.
            ZSCALE=RG
          ELSEIF(IPARAM.EQ.NGRBSWL3) THEN
            LLSCAL=.TRUE.
            ZSCALE=1000.0*ZD3/ZD1
          ELSEIF(IPARAM.EQ.NGRBSRC ) THEN
            LLSCAL=.TRUE.
            ZSCALE=1000.0
          ELSEIF(IPARAM.EQ.NGRBSWL4) THEN
            LLSCAL=.TRUE.
            ZSCALE=1000.0*ZD4/ZD1
          ELSEIF(IPARAM.EQ.NGRBSDOR) THEN
            LLSCAL=.TRUE.
            ZSCALE=RG
          ENDIF
          IF(LLSCAL.AND..NOT.LLOUTFS) THEN

! A scaling is required and the output field
! is grid-point type.

            WRITE(NULOUT,*) 'Scaling: ',ZSCALE
            INDEX=NLOEN(1)
            DO JGL=1,NDGL
              DO JLON=1,NLOEN(JGL)
                ZFAGG(INDEX+JLON)=ZFAGG(INDEX+JLON)*ZSCALE
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
          ELSEIF(LLSCAL) THEN

! A scaling is required and the output field
! is spectral type.

            CALL ABOR1('CPREP1 scaling on spectral!...')
          ENDIF
          IF(.NOT.LLOUTFS) THEN

! ** Compute pole points as mean of nearest row.

! Compute index of last non pole row.
            INDLNPR=NLOEN(1)
            DO JGL=1,NDGL-1
              INDLNPR=INDLNPR+NLOEN(JGL)
            ENDDO
! Compute mean value of first non pole row.
            ZNP=0.
            ZSP=0.
            DO JLON=1,NLOEN(1)
              ZNP=ZNP+ZFAGG(NLOEN(1)+JLON)/REAL(NLOEN(1))
              ZSP=ZSP+ZFAGG(INDLNPR+JLON)/REAL(NLOEN(1))
            ENDDO
            WRITE(NULOUT,*)
     &       'Compute pole points: np=',ZNP,' sp=',ZSP
! Affect this value to pole row.
            DO JLON=1,NLOEN(1)
              ZFAGG(JLON)=ZNP
              ZFAGG(INDLNPR+NLOEN(1)+JLON)=ZSP
            ENDDO
          ENDIF
          IF(LLWRIF) THEN

! ** Write field on FA file.

            IF(LLOUTFS) THEN

! The output field has to be spectral.
! One computes and prints
! its minima/maxima in grid-point space.

! One copies zfasp on zfasps because
! the input spectral data will be corrupted
! by speree.

              WRITE(NULOUT,*) 'Write spectral field'
              DO JFRE=1,NSPEC2
                ZFASPS(JFRE)=ZFASP(JFRE)
              ENDDO
              CALL SPEREESM(1,1,ZFASPS,ZFAGGS,.FALSE.)
              ZMIN=ZFAGGS(1+NSTAGP(1))
              ZMAX=ZFAGGS(1+NSTAGP(1))
              DO JGL=1,NDGLG
                DO JLON=1,NLOENG(JGL)
                  ZMIN=MIN(ZMIN,ZFAGGS(JLON+NSTAGP(JGL)))
                  ZMAX=MAX(ZMAX,ZFAGGS(JLON+NSTAGP(JGL)))
                ENDDO
              ENDDO
              WRITE(NULOUT,*) 'Extrema in grid-point space:'
              WRITE(NULOUT,*) 'Min=',ZMIN,' Max=',ZMAX

! Write spectral field.

              DO JSP=1,NSEFRE
                ZFPDAT(JSP)=ZFASP(NSPINDX(JSP))
              ENDDO
              CALL FAIENC(IREP,NPOSSH,CLPREF,INIVEAU,CLSUFF,ZFPDAT,
     &         LLOUTFS)
              WRITE(NULOUT,*) 'Write spectral field param=',
     &         IPARAM,' ',CLPREF(1:4),INIVEAU,CLSUFF(1:16)
            ELSE

! Write grid-point field.

              WRITE(NULOUT,*) 'Write grid-point field param=',
     &         IPARAM,' ',CLPREF(1:4),INIVEAU,CLSUFF(1:16)
              CALL FAIENC(IREP,NPOSSH,CLPREF,INIVEAU,CLSUFF,ZFAGG,
     &         LLOUTFS)
            ENDIF
          ELSE

! The field has not to be written on FA file.
! It has to be stored in an intermediate array.

            IGRBSN=IGRBSN+1
            IGRBS(IGRBSN)=IPARAM
            WRITE(NULOUT,*) 'Field ',IGRBSN
     &       ,' stored in an intermediate array.'
            INDEX=0
            ZMIN=ZFAGG(INDEX+1)
            ZMAX=ZFAGG(INDEX+1)
            DO JGL=0,NDGL+1
              DO JLON=1,NLOEN(MIN(MAX(JGL,1),NDGL))
                ZFAGGA(INDEX+JLON,IGRBSN)=ZFAGG(INDEX+JLON)
                ZMIN=MIN(ZMIN,ZFAGG(INDEX+JLON))
                ZMAX=MAX(ZMAX,ZFAGG(INDEX+JLON))
              ENDDO
              INDEX=INDEX+NLOEN(MIN(MAX(JGL,1),NDGL))
            ENDDO
            WRITE(NULOUT,*) 'Min=',ZMIN,' Max=',ZMAX
          ENDIF

! Go to next article in the GRIB file.

          GOTO 100
  200     CONTINUE

! Close grib file.

          CALL PBCLOSE(NINISH,IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'(A,I2)')
     &       'CPREP1: PROBLEM IN PBCLOSE, IRET=',IRET
            CALL ABOR1('CPREP1: PROBLEM IN PBCLOSE')
          ENDIF
        ENDIF
      ENDDO

! ** Set surface emissivity.

      WRITE(NULOUT,*) 'Surface emissivity field'
      ZVAL=0.995
      DO JINDEX=1,NDLON*(NDGL+2)
        ZFAGG(JINDEX)=ZVAL
      ENDDO
      WRITE(NULOUT,*) 'Min=',ZVAL,' Max=',ZVAL
      LLOUTFS=.FALSE.
      CLPREF='SURF'
      INIVEAU=0
      CLSUFF='EMISSIVITE'
      CALL FAIENC(IREP,NPOSSH,CLPREF,INIVEAU,CLSUFF,ZFAGG,LLOUTFS)
      WRITE(NULOUT,*) 'Write grid-point field '
     &,CLPREF(1:4),INIVEAU,CLSUFF(1:16)

      IF(LLGRB190.AND.LLGRB191.AND.LLGRB192.AND.LLGRB193) THEN

! ** Set orography variance.

! One first sets zfagg to zero.
! Then one cumulates in zfagg the 190, 191, 192, 193
! grib code fields.
! The result is put on FA file.

        WRITE(NULOUT,*) 'Orography variance'
        INDEX=0
        DO JGL=0,NDGL+1
          DO JLON=1,NLOEN(MIN(MAX(JGL,1),NDGL))
            ZFAGG(INDEX+JLON)=0.
          ENDDO
          INDEX=INDEX+NLOEN(MIN(MAX(JGL,1),NDGL))
        ENDDO
        DO JSTOIA=1,IGRBSN
          IF(IGRBS(JSTOIA).EQ.190
     &     .OR.IGRBS(JSTOIA).EQ.191
     &     .OR.IGRBS(JSTOIA).EQ.192
     &     .OR.IGRBS(JSTOIA).EQ.193) THEN

! The stored field has to be cumulated in the total
! variance.

            INDEX=0
            DO JGL=0,NDGL+1
              DO JLON=1,NLOEN(MIN(MAX(JGL,1),NDGL))
                ZFAGG(INDEX+JLON)=ZFAGG(INDEX+JLON)
     &           +ZFAGGA(INDEX+JLON,JSTOIA)
              ENDDO
              INDEX=INDEX+NLOEN(MIN(MAX(JGL,1),NDGL))
            ENDDO
          ENDIF
        ENDDO
        INDEX=0
        LLINIM=.TRUE.
        DO JGL=0,NDGL+1
          DO JLON=1,NLOEN(MIN(MAX(JGL,1),NDGL))
            ZFAGG(INDEX+JLON)=RG*SQRT(ZFAGG(INDEX+JLON))
            IF(LLINIM) THEN
              ZMIN=ZFAGG(INDEX+JLON)
              ZMAX=ZFAGG(INDEX+JLON)
              LLINIM=.FALSE.
            ELSE
              ZMIN=MIN(ZMIN,ZFAGG(INDEX+JLON))
              ZMAX=MAX(ZMAX,ZFAGG(INDEX+JLON))
            ENDIF
          ENDDO
          INDEX=INDEX+NLOEN(MIN(MAX(JGL,1),NDGL))
        ENDDO
        WRITE(NULOUT,*) 'Min=',ZMIN,' Max=',ZMAX
        LLOUTFS=.FALSE.
        CLPREF='SURF'
        INIVEAU=0
        CLSUFF='ET.GEOPOTENT'
        CALL FAIENC(IREP,NPOSSH,CLPREF,INIVEAU,CLSUFF,ZFAGG,LLOUTFS)
        WRITE(NULOUT,*) 'Write grid-point field '
     &   ,CLPREF(1:4),INIVEAU,CLSUFF(1:16)
      ENDIF

! ** Close FA file.

      CALL LFILAF(IREP,NPOSSH,.FALSE.)
      CALL FAIRME(IREP,NPOSSH,'UNKNOWN')
      RETURN
      END SUBROUTINE CPREP1
