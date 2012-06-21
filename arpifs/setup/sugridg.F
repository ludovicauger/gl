      SUBROUTINE SUGRIDG(KFILE,KDEB2,KFIN,KGP,PFIELD,
     &                   PSPOR,LDINOR,LDSPOR)


      USE YOEWCOU  , ONLY : LWCOU    ,LWCOU2W
      USE YOMMSC   , ONLY : NINTLEN
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,
     &            NDLON    ,NFLEVG   ,NSPEC2
      USE YOMDPHY  , ONLY : NGPP     ,NVOC     ,NVSO     ,NVEG     ,
     &            NVSC     ,NVSG     ,NVRS     ,NVWV     ,NVXP     ,
     &            NVXP2    ,NCOC     ,NCSS     ,NCSV     ,NCSN     ,
     &            NCWV     ,NCXP     ,NVSF     ,NVCLIP
      USE YOMCT0   , ONLY : LFPART2  ,NPROC    ,NPROCA   ,NPROCB   ,
     &            LMESSP   ,LGPOROG
      USE YOMCST   , ONLY : R
      USE YOMLUN   , ONLY : NULOUT   ,NINIGG
      USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NSTAGP   ,NHTYP    ,
     &            NGPTOTG  ,NGPTOTMX ,NBDYSZ
      USE YOMPHYDS , ONLY : NOCEANGB ,NSOILBGB ,NVEGETGB ,NSNOWCGB ,
     &            NSNOWGGB ,NRESVRGB ,NWAVESGB ,NEXTRPGB ,NXTRP2GB ,
     &            NVARSFGB ,NVCLIPGB ,NFLDPTP
      USE YOMGRB   , ONLY : NGRBZ    ,NGRBSTL1
      USE YOMOP    , ONLY : CFNIGG   ,CFNPL    ,CFNGGG
      USE YOMMP    , ONLY : NPRCIDS  ,LSPLITIN ,MYPROC   ,NSTRIN   ,
     &            NFLDIN   ,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MINTET

#ifdef DOC

!**** *SUGRIDG*  - Initialize the gridpoint fields from GRIB

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model from GRIB file.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDG(....*

!        Explicit arguments : 
!        ------------------
!               KFILE   - indicator for which file is to be read
!                         KFILE = 0 the CFNISH file is read
!                         KFILE = 1 the CFNGSH file is read
!                         KFILE = 2 the CFNRF  file is read
!                         KFILE = 5 the CFNPL file is read
!               KDEB2   - first latitude to be read from file
!               KFIN    - last latitude to be read from file
!               KGP     - dimension for PFIELD
!               PFIELD  - array for fields
!               PSPOR   - spectral orography
!               LDINOR  - switch for initializing the orography
!               LDSPOR  - switch indicating whether spectral orography
!                         field has been read
!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-05-15  (from SUGRIDP and CPREP1)
!        R. El Khatib : 95-01-31 new option KFILE=5
!        Modified : 95-01-25 M.Hamrud (use PBGRIB instead of BUFFER IN)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PFIELD(:,:)
      REAL PSPOR(:)
! === END OF INTERFACE BLOCK ===

      PARAMETER(JPEDIM=12)
      REAL ZFPDGG(NBDYSZ,NGPP+NVSF+NVCLIP+JPEDIM)
      REAL ZSPOR(1,NSPEC2) , ZREEL(NBDYSZ)
      REAL ZBUF(NDLON*(NDGL+2))
      REAL ZFLD(NGPTOTMX)
      INTEGER IGRIBIO(3,NGPP+NVSF+NVCLIP+JPEDIM)
      INTEGER IGRIG(NDLON*NDGL*2),
     &        IPAR(NGPP+NVSF+NVCLIP+JPEDIM)
      INTEGER   ISEC0(2),ISEC1(125),ISEC2(22+(NDGEN-NDGSA+1)),
     &          ISEC3(2),ISEC4(42)
      REAL      ZSEC2(10+2*(NFLEVG+1)),ZSEC3(2)
      CHARACTER*16 CLFN
      CHARACTER*80 CLFNAME
      CHARACTER*80 CLFNDIR
      CHARACTER*1  CLMODE

!     ------------------------------------------------------------------

!*       1.    READ IN GRID-POINT FIELDS FROM GRIB DATA.
!              -----------------------------------------


      IMAXFI=NGPP+NVSF+NVCLIP+JPEDIM
      DO JFLD=1,IMAXFI
        DO JROF=1,NBDYSZ
          ZFPDGG(JROF,JFLD)=0.
        ENDDO
      ENDDO

      I=0

! Initialise igribio data structure
!   1 - grib code
!   2 - processor directed to perform grib input
!   3 - indicator to show field has been read

      IF( (LDINOR.AND.LGPOROG).OR.LFPART2 ) THEN
        LDSPOR=.TRUE.
        I=I+1
        IGRIBIO(1,I)=129
      ENDIF
      I=I+1
      IGRIBIO(1,I)=139
      I=I+1
      IGRIBIO(1,I)=140
      I=I+1
      IGRIBIO(1,I)=141
      I=I+1
      IGRIBIO(1,I)=160
      I=I+1
      IGRIBIO(1,I)=161
      I=I+1
      IGRIBIO(1,I)=162
      I=I+1
      IGRIBIO(1,I)=163
      I=I+1
      IGRIBIO(1,I)=170
      I=I+1
      IGRIBIO(1,I)=171
      I=I+1
      IGRIBIO(1,I)=172
      I=I+1
      IGRIBIO(1,I)=173
      I=I+1
      IGRIBIO(1,I)=174
      I=I+1
      IGRIBIO(1,I)=183
      I=I+1
      IGRIBIO(1,I)=184
      I=I+1
      IGRIBIO(1,I)=198
      I=I+1
      IGRIBIO(1,I)=199
      I=I+1
      IF(LWCOU.AND.LWCOU2W) THEN
        IGRIBIO(1,I)=148
        I=I+1
      ENDIF
      IGRIBIO(1,I)=233
      I=I+1
      IGRIBIO(1,I)=234
      I=I+1
      IGRIBIO(1,I)=235
      I=I+1
      IGRIBIO(1,I)=236
      I=I+1
      IGRIBIO(1,I)=237
      IGGMAX=I

      IF( LSPLITIN )THEN
        ISTRIN=NSTRIN
        ISTRIN=MIN(NSTRIN,NPROC)
        IF( ISTRIN.EQ.0 )THEN
          ISTRIN=NPROC
        ENDIF
        IF( NFLDIN.EQ.0 )THEN
          IFLDIN=IGGMAX
        ELSE
          IFLDIN=MIN(NFLDIN,IGGMAX)
        ENDIF
        IFLDIN=MAX(1,MIN(IFLDIN,(NCOMBFLEN*NPROC)/NGPTOTG))
        IF( NPROC.EQ.1.OR..NOT.LMESSP )THEN
          ISTRIN=1
          IFLDIN=1
        ENDIF
      ELSE
        ISTRIN=1
        IFLDIN=1
      ENDIF


! Now determine which nodes will be responsible for performing data input
! using a simple modulo function

      DO J=1,IGGMAX
        IGRIBIO(2,J)=MOD(J-1,ISTRIN)+1
        IGRIBIO(3,J)=0
      ENDDO

      IUNITGG=NINIGG

      WRITE(UNIT=NULOUT,FMT='(A)') ' READ SURFACE FIELDS FROM GRIB '
      IF (KFILE.EQ.0) THEN
        CLFN=CFNIGG
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &   ' INITIAL DATA TO BE READ FROM FILE ',CLFN
      ELSEIF (KFILE.EQ.1) THEN
        CLFN=CFNGGG
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &   ' STARTING POINT FOR MINIMIZATION TO BE READ FROM FILE ',CLFN
      ELSEIF (KFILE.EQ.5) THEN
        ILEN=INDEX(CFNPL,' ')-1 
        CFNIGG='PH'//CFNPL(3:ILEN)
        CLFN=CFNIGG
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &   ' PRE-PROCESSED GRIDPOINT DATA TO BE READ FROM FILE ',CLFN
      ELSE
        WRITE(*,'('' INVALID ARGUMENT TO SUGRIDG, KFILE='',
     &    I3)') KFILE
        CALL ABOR1(' INVALID ARGUMENT TO SUGRIDG')
      ENDIF
      IF( LSPLITIN )THEN
        CLFNDIR='d_'//CLFN
        ILENDIR=INDEX(CLFNDIR,' ')-1
      ELSE
        IF( MYPROC.EQ.1 .AND. IGGMAX.GT.0 )THEN
          CALL PBOPEN(IUNITGG,CLFN,'r',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'("SUGRIDG: PROBLEM IN PBOPEN, IRET=",I3,
     &        " FILE=",A)')IRET,CLFN
            CALL ABOR1('SUGRIDG: PROBLEM IN PBOPEN')
          ENDIF
        ENDIF
      ENDIF

      ILENGG=NDLON*(NDGL+2)
      ILENBYT=NINTLEN*ILENGG


      DO JFLOOP=1,IGGMAX,IFLDIN

        DO JFLD=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDIN-1)

  990     CONTINUE

          IF( LSPLITIN )THEN
            LLREAD=IGRIBIO(2,JFLD).EQ.MYPROC
          ELSE
            LLREAD=MYPROC.EQ.1
          ENDIF
 
          IF( LLREAD )THEN

            IF( LSPLITIN )THEN
              WRITE(CLFNAME,'(A,A,I3.3,A)')
     &          CLFNDIR(1:ILENDIR),'/',IGRIBIO(1,JFLD),'.00'
              CLMODE='r'
              CALL PBOPEN(IUNITGG,CLFNAME,CLMODE,IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULOUT,'(" SUGRIDG: RETURN CODE FROM PBOPEN =",
     &            I6,1X,A)')IRET,CLFNAME
                CALL ABOR1 (' SUGRIDG : ERROR ON PBOPEN')
              ENDIF
            ENDIF

            CALL PBGRIB( IUNITGG, IGRIG, ILENBYT, ILONG, IRET)

            IF( LSPLITIN )THEN
              IF( IRET .NE. 0) THEN
                WRITE(NULOUT,'(" SUGRIDG : RETURN CODE FROM PBGRIB = ",
     &            I6,1X,A)') IRET,CLFNAME
                CALL ABOR1(' SUGRIDG : ERROR ON PBGRIB')
              ENDIF
            ELSE
              IF( IRET.EQ.-1 )THEN
                GOTO 152
              ENDIF
            ENDIF

            CLMODE='D'
            ILONG=ILONG/NINTLEN
            IF( LMESSP )THEN
              CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &                    ZBUF,ILENGG,IGRIG,ILONG,IWORD,CLMODE,IERR)
            ELSE
              CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &          ZFPDGG(1,JFLD),ILENGG,IGRIG,ILONG,IWORD,CLMODE,IERR)
            ENDIF

            IF( IERR.NE.0 )THEN
              IF( LSPLITIN )THEN
                WRITE(NULOUT,'(" SUGRIDG : RETURN CODE FROM GRIBEX = ",
     &            I6,1X,A)') IERR,CLFNAME
              ELSE
                WRITE(NULOUT,'(" SUGRIDG : RETURN CODE FROM GRIBEX = ",
     &            I6)')IERR
              ENDIF
              CALL ABOR1(' SUGRIDG : ERROR ON GRIBEX')
            ENDIF

            IF( LSPLITIN )THEN
              CALL  PBCLOSE(IUNITGG,IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULOUT,'(" SUGRIDG : RETURN CODE FROM PBCLOSE = ",
     &            I6,1X,A)') IRET,CLFNAME
                CALL ABOR1(' SUGRIDG : ERROR ON PBCLOSE')
              ENDIF
            ENDIF

            IPARAM=ISEC1(6)
            ILEVTY=ISEC1(7)
            ILEVEL=0
            IREPRT=ISEC2(1)

!      check some parameters

            IF(IREPRT.NE.4) THEN
              WRITE(NULOUT,'(" SUGRIDG :UNEXPECTED DATA ",
     &          "REPRESENTATION TYPE",I6)') IREPRT
              CALL ABOR1(' SUGRIDG:INVALID DATA REPRESENTATION TYPE')
            ENDIF
            IF(ISEC2(10).NE.NDGNH) THEN
              WRITE(NULOUT,'(" SUGRIDG : RESOLUTION OF MODEL ",I6,
     &          " ,OF INITIAL DATA ",I6)') NDGNH,ISEC2(10)
              CALL ABOR1(' SUGRIDG : INVALID DATA RESOLUTION')
            ENDIF
            IF(ILEVTY.NE.1.AND.ILEVTY.NE.112) THEN
              WRITE(NULOUT,'(" SUGRIDG :  UNEXPECTED LEVEL TYPE ",
     &          I6)') ILEVTY
              CALL ABOR1(' SUGRIDG : INVALID LEVEL TYPE')
            ENDIF

            IF( NHTYP.NE.0 )THEN
              DO JGL=1,NDGL
                IF( NLOENG(JGL).NE.ISEC2(22+JGL) )THEN
                  WRITE(NULOUT,*) ' SUGRIDG :'
                  WRITE(NULOUT,*) ' INCONSISTENT REDUCED GRID'
                  WRITE(NULOUT,*) ' IN MODEL ',(NLOENG(J),J=1,NDGL)
                  WRITE(NULOUT,*) ' IN FILE  ',(ISEC2(22+J),J=1,NDGL)
                  CALL ABOR1(' SUGRIDG : INCONSISTENT REDUCED GRID')
                ENDIF
              ENDDO
            ENDIF

!      record/communicate field index

            IF( LSPLITIN )THEN
              IGRIBIO(3,JFLD)=1
            ELSE
              LLFOUND=.FALSE.
              DO J=1,IGGMAX
                IF( IGRIBIO(1,J).EQ.IPARAM )THEN
                  IFLD=J
                  IGRIBIO(3,IFLD)=1
                  LLFOUND=.TRUE.
                ENDIF
              ENDDO
              IF( .NOT.LLFOUND )THEN
                WRITE(NULOUT,'("SUGRIDG: SKIPPING OVER FIELD,",
     &            "GRIB CODE=",I3)') IPARAM
                GOTO 990
              ENDIF
              IF( LMESSP )THEN
                DO JB=1,NPROCB
                  DO JA=1,NPROCA
                    ISND =(JB-1)*NPROCA + JA
                    ITAG=MTAGDISTGP+JFLD
                    IF( NPROC.GT.1 )THEN
                      CALL MPE_SEND(IFLD,1,MINTET,NPRCIDS(ISND),
     &                        ITAG,0,0,0,IERR)
                      IF( IERR.LT.0 )THEN
                        CALL ABOR1(' SUGRIDG:ERROR IN MPE_SEND')
                      ENDIF
                    ENDIF
                  ENDDO
                ENDDO
              ENDIF
            ENDIF

            IF( LMESSP )THEN
              CALL ISNDGPF(ZBUF,ZFLD,IPARAM,ILEVEL)
            ENDIF

          ENDIF

        ENDDO


        DO JFLD=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDIN-1)

          IF( LSPLITIN )THEN
            IFLD=JFLD
          ELSE
            IF( LMESSP )THEN
              IF( NPROC.GT.1 )THEN
                ILEN=1
                IRCV=1
                ITAG=MTAGDISTGP+JFLD
                CALL MPE_RECV(IFLD,ILEN,MINTET,NPRCIDS(IRCV),
     &                        ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
                IF (IERR.LT.0 .OR. ILRECV.NE.ILEN ) THEN
                  CALL ABOR1(' SUGRIDG:ERROR IN MPE_RECV')
                ENDIF
              ENDIF
            ENDIF
          ENDIF
          IPARAM=IGRIBIO(1,IFLD)
          IRCV  =IGRIBIO(2,IFLD)
          IPAR(JFLD)=IPARAM

          IF( LMESSP )THEN
            CALL IRCVGPF(ZFPDGG(1,JFLD),ZFLD,IPARAM,0,IRCV)
          ENDIF

          IF( (IPARAM.EQ.NGRBZ).AND..NOT.LFPART2 )THEN
            IF( LMESSP )THEN
              CALL REESPESM(1,1,PSPOR,ZFPDGG(1,JFLD))
            ELSE
              IND=0
              DO JGL=1,NDGL
                DO JL=1,NLOEN(JGL)
                  ZREEL(JL+NSTAGP(JGL))=ZFPDGG(IND+JL,JFLD)
                ENDDO
                IND=IND+NLOEN(JGL)
              ENDDO
              CALL REESPESM(1,1,ZSPOR,ZREEL)
              DO JM=1,NSPEC2
                PSPOR(JM) = ZSPOR(1,JM)
              ENDDO
            ENDIF
            WRITE(NULOUT,'(" OROGRAPHY INITIALISED FROM GRID-POINT",
     &        " INPUT")')
            CALL SUOROG(PSPOR,.FALSE.)
          ENDIF

        ENDDO


! Before going around again and sending more fields lets wait till
! all the processors are ready, in particular those that had to do
! input

        IF( LMESSP )THEN
          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' SUGRIDG: ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF
        ENDIF

      ENDDO

152   CONTINUE
      IF( .NOT.LSPLITIN .AND. MYPROC.EQ.1 .AND. IGGMAX.GT.0 )THEN
        CALL PBCLOSE(IUNITGG,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULOUT,'(A,I2)')
     &      'SUGRIDG: PROBLEM IN PBCLOSE, IRET=',IRET
          CALL ABOR1('SUGRIDG: PROBLEM IN PBCLOSE')
        ENDIF
        LLALLREAD=.TRUE.
        DO J=1,IGGMAX
          IF( IGRIBIO(2,J).EQ.MYPROC )THEN
            IF( IGRIBIO(3,J).NE.1 )THEN
              WRITE(NULOUT,'("SUGRIDG: MISSING FIELD, GRIB CODE=",
     &          I3)') IGRIBIO(1,J)
              LLALLREAD=.FALSE.
            ENDIF
          ENDIF
        ENDDO
        IF( .NOT.LLALLREAD )THEN
          CALL ABOR1('SUGRIDG: MISSING FIELDS')
        ENDIF
      ENDIF

     

!     ------------------------------------------------------------------

!        2.    MODIFICATIONS TO FIELDS.
!              ------------------------

      IFIELDS=IGGMAX
      CALL MODGRIN(IFIELDS,IMAXFI,IPAR,0,.FALSE.,ZFPDGG)

!     ------------------------------------------------------------------

!        3.    COPY PROGNOSTIC FIELDS.
!              -----------------------

      KDEB2=1
      KFIN=NDGL

!*       3.1   OCEAN
      IFIELD=0
      DO JC=1,NCOC
        DO JV=1,NVOC
          IFIELD=IFIELD+1
          IF(NOCEANGB(JC,JV).NE.-999) THEN
            IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NOCEANGB(JC,JV))
            IF(IFLDP.LE.IFIELDS) THEN
              IF( LMESSP )THEN
                DO JROF=1,NBDYSZ
                  PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
                ENDDO
              ELSE
                IINDEX=0
                DO JGL=KDEB2,KFIN
                  DO JLON=1,NLOEN(JGL)
                    PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &                ZFPDGG(IINDEX+JLON,IFLDP)
                  ENDDO
                  IINDEX=IINDEX+NLOEN(JGL)
                ENDDO
              ENDIF
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' READ FROM GRIB FILE INTO OCEAN '',
     &          I2.2,1X,I2.2,1X,I3.3)')
     &          NOCEANGB(JC,JV),JC,JV,NFLDPTP(IFIELD)
            ELSE
              WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' NOT FOUND BY SUGRIDG '')')NOCEANGB(JC,JV)
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.2   SOILB
      DO JC=1,NCSS
        DO JV=1,NVSO
          IFIELD=IFIELD+1
          IF(NSOILBGB(JC,JV).NE.-999) THEN
            IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NSOILBGB(JC,JV))
            IF(IFLDP.LE.IFIELDS) THEN
              IF(LFPART2.AND.(JC.EQ.1).AND.(JV.EQ.1)) THEN
                ITPOINT=IFLDP
              ENDIF
              IF( LMESSP )THEN
                DO JROF=1,NBDYSZ
                  PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
                ENDDO
              ELSE
                IINDEX=0
                DO JGL=KDEB2,KFIN
                  DO JLON=1,NLOEN(JGL)
                    PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &                ZFPDGG(IINDEX+JLON,IFLDP)
                  ENDDO
                  IINDEX=IINDEX+NLOEN(JGL)
                ENDDO
              ENDIF
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' READ FROM GRIB FILE INTO SOILB '',
     &          I2.2,1X,I2.2,1X,I3.3)')
     &          NSOILBGB(JC,JV),JC,JV,NFLDPTP(IFIELD)
            ELSE
              WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' NOT FOUND BY SUGRIDG '')')NSOILBGB(JC,JV)
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.3   VEGET
      DO JC=1,NCSV
        DO JV=1,NVEG
          IFIELD=IFIELD+1
          IF(NVEGETGB(JC,JV).NE.-999) THEN
            IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NVEGETGB(JC,JV))
            IF(IFLDP.LE.IFIELDS) THEN
              IF( LMESSP )THEN
                DO JROF=1,NBDYSZ
                  PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
                ENDDO
              ELSE
                IINDEX=0
                DO JGL=KDEB2,KFIN
                  DO JLON=1,NLOEN(JGL)
                    PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &                ZFPDGG(IINDEX+JLON,IFLDP)
                  ENDDO
                  IINDEX=IINDEX+NLOEN(JGL)
                ENDDO
              ENDIF
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' READ FROM GRIB FILE INTO VEGET '',
     &          I2.2,1X,I2.2,1X,I3.3)')
     &          NVEGETGB(JC,JV),JC,JV,NFLDPTP(IFIELD)
            ELSE
              WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' NOT FOUND BY SUGRIDG '')')NVEGETGB(JC,JV)
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.4   SNOWC
      DO JC=1,NCSN
        DO JV=1,NVSC
          IFIELD=IFIELD+1
          IF(NSNOWCGB(JC,JV).NE.-999) THEN
            IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NSNOWCGB(JC,JV))
            IF(IFLDP.LE.IFIELDS) THEN
              IF( LMESSP )THEN
                DO JROF=1,NBDYSZ
                  PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
                ENDDO
              ELSE
                IINDEX=0
                DO JGL=KDEB2,KFIN
                  DO JLON=1,NLOEN(JGL)
                    PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &                ZFPDGG(IINDEX+JLON,IFLDP)
                  ENDDO
                  IINDEX=IINDEX+NLOEN(JGL)
                ENDDO
              ENDIF
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' READ FROM GRIB FILE INTO SNOWC '',
     &          I2.2,1X,I2.2,1X,I3.3)')
     &          NSNOWCGB(JC,JV),JC,JV,NFLDPTP(IFIELD)
            ELSE
              WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' NOT FOUND BY SUGRIDG '')')NSNOWCGB(JC,JV)
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.5   SNOWG
      DO JV=1,NVSG
        IFIELD=IFIELD+1
        IF(NSNOWGGB(JV).NE.-999) THEN
          IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NSNOWGGB(JV))
          IF(IFLDP.LE.IFIELDS) THEN
            IF( LMESSP )THEN
              DO JROF=1,NBDYSZ
                PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
              ENDDO
            ELSE
              IINDEX=0
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOEN(JGL)
                  PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &              ZFPDGG(IINDEX+JLON,IFLDP)
                ENDDO
                IINDEX=IINDEX+NLOEN(JGL)
              ENDDO
            ENDIF
            WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &        '' READ FROM GRIB FILE INTO SNOWG '',
     &        I2.2,1X,I3.3)')
     &        NSNOWGGB(JV),JV,NFLDPTP(IFIELD)
          ELSE
            WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
            WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &        '' NOT FOUND BY SUGRIDG '')')NSNOWGGB(JV)
          ENDIF
        ENDIF
      ENDDO
      IND=0

!*       3.6   RESVR
      DO JV=1,NVRS
        IFIELD=IFIELD+1
        IF(NRESVRGB(JV).NE.-999) THEN
! get the interpolated surface temperature for Full_pos vertical int.
          IF ( LFPART2.AND.(NRESVRGB(JV).EQ.NGRBSTL1).AND.
     &         (JV.EQ.NVRS) ) THEN
            IFLDP=ITPOINT
          ELSE  
            IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NRESVRGB(JV))
          ENDIF
          IF(IFLDP.LE.IFIELDS) THEN
            IF( LMESSP )THEN
              DO JROF=1,NBDYSZ
                PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
              ENDDO
            ELSE
              IINDEX=0
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOEN(JGL)
                  PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &             ZFPDGG(IINDEX+JLON,IFLDP)
                ENDDO
                IINDEX=IINDEX+NLOEN(JGL)
              ENDDO
            ENDIF
            WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &        '' READ FROM GRIB FILE INTO RESVR '',
     &        I2.2,1X,I3.3)')
     &        NRESVRGB(JV),JV,NFLDPTP(IFIELD)
          ELSE
            WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
            WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &        '' NOT FOUND BY SUGRIDG '')')NRESVRGB(JV)
          ENDIF
        ENDIF
      ENDDO

!*       3.7   WAVES
      DO JC=1,NCWV
        DO JV=1,NVWV
          IFIELD=IFIELD+1
          IF(NWAVESGB(JC,JV).NE.-999) THEN
            IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NWAVESGB(JC,JV))
            IF(IFLDP.LE.IFIELDS) THEN
              IF( LMESSP )THEN
                DO JROF=1,NBDYSZ
                  PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
                ENDDO
              ELSE
                IINDEX=0
                DO JGL=KDEB2,KFIN
                  DO JLON=1,NLOEN(JGL)
                    PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &                ZFPDGG(IINDEX+JLON,IFLDP)
                  ENDDO
                  IINDEX=IINDEX+NLOEN(JGL)
                ENDDO
              ENDIF
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' READ FROM GRIB FILE INTO WAVES '',
     &          I2.2,1X,I2.2,1X,I3.3)')
     &          NWAVESGB(JC,JV),JC,JV,NFLDPTP(IFIELD)
            ELSE
              WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' NOT FOUND BY SUGRIDG '')')NWAVESGB(JC,JV)
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.8   EXTRP
      DO JC=1,NCXP
        DO JV=1,NVXP
          IFIELD=IFIELD+1
          IF(NEXTRPGB(JC,JV).NE.-999) THEN
            IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NEXTRPGB(JC,JV))
            IF(IFLDP.LE.IFIELDS) THEN
              IF( LMESSP )THEN
                DO JROF=1,NBDYSZ
                  PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
                ENDDO
              ELSE
                IINDEX=0
                DO JGL=KDEB2,KFIN
                  DO JLON=1,NLOEN(JGL)
                    PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &                ZFPDGG(IINDEX+JLON,IFLDP)
                  ENDDO
                  IINDEX=IINDEX+NLOEN(JGL)
                ENDDO
              ENDIF
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' READ FROM GRIB FILE INTO EXTRP '',
     &          I2.2,1X,I2.2,1X,I3.3)')
     &          NEXTRPGB(JC,JV),JC,JV,NFLDPTP(IFIELD)
            ELSE
              WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
              WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &          '' NOT FOUND BY SUGRIDG '')')NEXTRPGB(JC,JV)
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!*       3.9   XTRP2
      DO JV=1,NVXP2
        IFIELD=IFIELD+1
        IF(NXTRP2GB(JV).NE.-999) THEN
          IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NXTRP2GB(JV))
          IF(IFLDP.LE.IFIELDS) THEN
            IF( LMESSP )THEN
              DO JROF=1,NBDYSZ
                PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
              ENDDO
            ELSE
              IINDEX=0
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOEN(JGL)
                  PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &              ZFPDGG(IINDEX+JLON,IFLDP)
                ENDDO
                IINDEX=IINDEX+NLOEN(JGL)
              ENDDO
            ENDIF
            WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &        '' READ FROM GRIB FILE INTO XTRP2 '',
     &        I2.2,1X,I3.3)')
     &        NXTRP2GB(JV),JV,NFLDPTP(IFIELD)
          ELSE
            WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
            WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &        '' NOT FOUND BY SUGRIDG '')')NXTRP2GB(JV)
          ENDIF
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!        4.    COPY CLIMATOLOGICAL FIELDS.
!              ---------------------------

!*       4.1   VARSF
      DO JV=1,NVSF
        IFIELD=IFIELD+1
        IF(NVARSFGB(JV).NE.-999) THEN
          IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NVARSFGB(JV))
          IF(IFLDP.LE.IFIELDS) THEN
            IF( LMESSP )THEN
              DO JROF=1,NBDYSZ
                PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
              ENDDO
            ELSE
              IINDEX=0
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOEN(JGL)
                  PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &              ZFPDGG(IINDEX+JLON,IFLDP)
                ENDDO
                IINDEX=IINDEX+NLOEN(JGL)
              ENDDO
            ENDIF
            WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &        '' READ FROM GRIB FILE INTO VARSF '',I2.2,1X,I3.3)')
     &        NVARSFGB(JV),JV,NFLDPTP(IFIELD)
          ELSE
            WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
            WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &        '' NOT FOUND BY SUGRIDG '')')NVARSFGB(JV)
          ENDIF
        ENDIF
      ENDDO

!*       4.2   VCLIP
      DO JV=1,NVCLIP
        IFIELD=IFIELD+1
        IF(NVCLIPGB(JV).NE.-999) THEN
          IFLDP=ISRCHEQ(IFIELDS,IPAR,1,NVCLIPGB(JV))
          IF(IFLDP.LE.IFIELDS) THEN
            IF( LMESSP )THEN
              DO JROF=1,NBDYSZ
                PFIELD(JROF,IFIELD) = ZFPDGG(JROF,IFLDP)
              ENDDO
            ELSE
              IINDEX=0
              DO JGL=KDEB2,KFIN
                DO JLON=1,NLOEN(JGL)
                  PFIELD(NSTAGP(JGL)+JLON,IFIELD)=
     &              ZFPDGG(IINDEX+JLON,IFLDP)
                ENDDO
                IINDEX=IINDEX+NLOEN(JGL)
              ENDDO
            ENDIF
            WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &        '' READ FROM GRIB FILE INTO VCLIP '',
     &        I2.2,1X,I3.3)')
     &        NVCLIPGB(JV),JV,NFLDPTP(IFIELD)
          ELSE
            WRITE(NULOUT,'(2X,'' WARNING! WARNING! WARNING! '')')
            WRITE(NULOUT,'(2X,''GRIB CODE '',I3.3,
     &        '' NOT FOUND BY SUGRIDG '')')NVCLIPGB(JV)
          ENDIF
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRIDG

