      SUBROUTINE SUGRIDUG(KFILE)

!**** *SUGRIDUG*  - Initialize the upper air grid-point fields from GRIB

!     Purpose.
!     --------
!           Initialize the upper air gridpoint fields of the model
!           from GRIB file.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDUG

!        Explicit arguments :
!        ------------------
!        KFILE : an indicator for which  file is to be read
!               KFILE = 6 the CFNFGIG-UA file is read
!               KFILE = 7 the CFNANIG-UA file is read
!             else        the CFNIGG-UA  file is read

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
!        Original : 94-06-30
!        Modified : 95-01-25 M.Hamrud (use PBGRIB instead of BUFFER IN)
!        Modified : 96-04    A.Untch  (grid-point prognostic ozone)
!        E. Andersson 960425 : Read AN and FG grid-point q
!        E. Andersson 960726 : Bug reading ANIUA and FGIUA, LMESSP=t
!     ------------------------------------------------------------------

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,
     &            NDLON    ,NFLEVG   ,NPROMA   ,NFGPUA   ,LGPUA    ,
     &            LGPQ     ,LGPL     ,LGPI     ,LGPA     ,LGPO3    ,
     &            LGPQIN   ,LCLDPIN
      USE YOMLUN   , ONLY : NULOUT   ,NINIGG   ,NULERR
      USE YOMCT0   , ONLY : LFPART2  ,NPROC    ,NPROCA   ,NPROCB   ,
     &            NPRINTLEV,LIOGPUA  ,LRPOLE   ,LMESSP
      USE YOMCT3   , ONLY : LGPQINSP
      USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NSTAGP   ,NHTYP    ,
     &            NGPTOT   ,NGPTOTG  ,NGPTOTMX ,NBDYSZ
      USE YOMGRB   , ONLY : NGRBQ    ,NGRBO3   ,NGRBCLWC ,NGRBCIWC ,
     &            NGRBCC
      USE YOMOP    , ONLY : CFNIGG   ,CFNPL    ,CFNFGIG  ,CFNANIG
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMMP    , ONLY : NPRCIDS  ,LSPLITIN ,MYPROC   ,NSTRIN   ,
     &            NFLDIN   ,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MINTET

      IMPLICIT LOGICAL (L)



      REAL ZREAL(NBDYSZ)
      REAL ZBUF(NDLON*(NDGL+2))
      REAL ZFLD(NGPTOTMX)
      INTEGER IGRIBIO(4,NFGPUA)
      INTEGER IGRIG(NDLON*NDGL*2)
      INTEGER   ISEC0(2),ISEC1(125),ISEC2(22+(NDGEN-NDGSA+1)),
     &          ISEC3(2),ISEC4(42)
      REAL      ZSEC2(10+2*(NFLEVG+1)),ZSEC3(2)
      CHARACTER CLFN*16
      CHARACTER*80 CLFNAME
      CHARACTER*80 CLFNDIR
      CHARACTER*1  CLMODE
      CHARACTER*1  CLDMODE
      REAL,TARGET  :: ZGPUA(NPROMA,NFGPUA)
      REAL,POINTER :: ZQT0 (:,:)
      REAL,POINTER :: ZLT0 (:,:)
      REAL,POINTER :: ZIT0 (:,:)
      REAL,POINTER :: ZAT0 (:,:)
      REAL,POINTER :: ZO3T0 (:,:)
      REAL,ALLOCATABLE :: ZZQT0(:,:)
      REAL,ALLOCATABLE :: ZZLT0(:,:)
      REAL,ALLOCATABLE :: ZZIT0(:,:)
      REAL,ALLOCATABLE :: ZZAT0(:,:)
      REAL,ALLOCATABLE :: ZZO3T0(:,:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "gpnorm2.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    READ IN GRID-POINT FIELDS FROM GRIB DATA.
!              -----------------------------------------


      I=0

! Initialise igribio data structure
!   1 - grib code
!   2 - level
!   3 - processor directed to perform grib input
!   4 - indicator to show field has been read

      IPT=0
      IF( LGPQ )THEN
        ALLOCATE (ZZQT0(NBDYSZ,NFLEVG))
        ZZQT0(:,:)=0.0
        IF( LGPQIN )THEN
          DO JLEV=1,NFLEVG
            I=I+1
            IGRIBIO(1,I)=NGRBQ
            IGRIBIO(2,I)=JLEV
          ENDDO
        ENDIF
        ZQT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LGPL )THEN
        ALLOCATE  (ZZLT0(NBDYSZ,NFLEVG))
        ZZLT0(:,:)=0.0
        IF( LCLDPIN )THEN
          DO JLEV=1,NFLEVG
            I=I+1
            IGRIBIO(1,I)=NGRBCLWC
            IGRIBIO(2,I)=JLEV
          ENDDO
        ENDIF
        ZLT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LGPI )THEN
        ALLOCATE (ZZIT0(NBDYSZ,NFLEVG))
        ZZIT0(:,:)=0.0
        IF( LCLDPIN )THEN
          DO JLEV=1,NFLEVG
            I=I+1
            IGRIBIO(1,I)=NGRBCIWC
            IGRIBIO(2,I)=JLEV
          ENDDO
        ENDIF
        ZIT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LGPA )THEN
        ALLOCATE (ZZAT0(NBDYSZ,NFLEVG))
        ZZAT0(:,:)=0.0
        IF( LCLDPIN )THEN
          DO JLEV=1,NFLEVG
            I=I+1
            IGRIBIO(1,I)=NGRBCC
            IGRIBIO(2,I)=JLEV
          ENDDO
        ENDIF
        ZAT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LGPO3 )THEN
        ALLOCATE (ZZO3T0(NBDYSZ,NFLEVG))
        ZZO3T0(:,:)=0.0
        DO JLEV=1,NFLEVG
          I=I+1
          IGRIBIO(1,I)=NGRBO3
          IGRIBIO(2,I)=JLEV
        ENDDO
        ZO3T0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
        IPT  = IPT +NFLEVG
      ENDIF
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
        IGRIBIO(3,J)=MOD(J-1,ISTRIN)+1
        IGRIBIO(4,J)=0
      ENDDO

      LLQ=.FALSE.
      LLL=.FALSE.
      LLI=.FALSE.
      LLA=.FALSE.
      LLO3=.FALSE.

      IUNITGG=NINIGG

      WRITE(UNIT=NULOUT,FMT='(A)')
     &  ' READ UPPER AIR GRIDPOINT FIELDS FROM GRIB '
      LLINIT0 = .TRUE.
      IF (KFILE.EQ.6) THEN
        CLFN=CFNFGIG(1:12)//'UA'
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &    ' LOW RES GP UA FG TO BE READ FROM FILE ',CLFN
        LLINIT0 = .FALSE.
      ELSEIF (KFILE.EQ.7) THEN
        CLFN=CFNANIG(1:12)//'UA'
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &    ' LOW RES GP UA AN TO BE READ FROM FILE ',CLFN
        LLINIT0 = .FALSE.
      ELSE
        IF(.NOT.LFPART2) THEN
          CLFN=CFNIGG(1:12)//'UA'
          WRITE(UNIT=NULOUT,FMT='(A,A)')
     &         ' READ UPPER AIR GRIDPOINT FIELDS FROM GRIB ',CLFN
        ELSE
          ILEN=INDEX(CFNPL,' ')-1
          CLFN='UA'//CFNPL(3:ILEN)
          WRITE(UNIT=NULOUT,FMT='(A,A)')
     &     ' PRE-PROCESSED UA GRIDPOINT DATA TO BE READ FROM FILE '
     &     ,CLFN
        ENDIF
      ENDIF

      IF( LSPLITIN )THEN
        CLFNDIR='d_'//CLFN
        ILENDIR=INDEX(CLFNDIR,' ')-1
      ELSE
        IF( MYPROC.EQ.1 .AND. IGGMAX.GT.0 )THEN
          CALL PBOPEN(IUNITGG,CLFN,'r',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULERR,'("SUGRIDUG: PROBLEM IN PBOPEN, IRET=",I3,
     &        " FILE=",A)')IRET,CLFN
            CALL ABOR1('SUGRIDUG: PROBLEM IN PBOPEN')
          ENDIF
        ENDIF
      ENDIF


      ILENGG=NDLON*(NDGL+2)
      ILENBYT=NINTLEN*ILENGG

      DO JFLOOP=1,IGGMAX,IFLDIN

        DO JFLD=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDIN-1)

  990     CONTINUE

          IF( LSPLITIN )THEN
            LLREAD=IGRIBIO(3,JFLD).EQ.MYPROC
          ELSE
            LLREAD=MYPROC.EQ.1
          ENDIF

          IF( LLREAD )THEN

            IF( LSPLITIN )THEN
              WRITE(CLFNAME,'(A,A,I3.3,A,I2.2)')
     &          CLFNDIR(1:ILENDIR),'/',
     &          IGRIBIO(1,JFLD),'.',IGRIBIO(2,JFLD)
              CLMODE='r'
              CALL PBOPEN(IUNITGG,CLFNAME,CLMODE,IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULERR,'(" SUGRIDUG: RETURN CODE FROM PBOPEN =",
     &            I6,1X,A)')IRET,CLFNAME
                CALL ABOR1 (' SUGRIDUG : ERROR ON PBOPEN')
              ENDIF
            ENDIF

            CALL PBGRIB( IUNITGG, IGRIG, ILENBYT, ILONG, IRET)

            IF( LSPLITIN )THEN
              IF( IRET .NE. 0) THEN
                WRITE(NULERR,'(" SUGRIDUG : RETURN CODE FROM PBGRIB = ",
     &            I6,1X,A)') IRET,CLFNAME
                CALL ABOR1(' SUGRIDUG : ERROR ON PBGRIB')
              ENDIF
            ELSE
              IF( IRET.EQ.-1 )THEN
                GOTO 152
              ENDIF
            ENDIF

            CLMODE='D'
            ILONG=ILONG/NINTLEN
            CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &                   ZBUF,ILENGG,IGRIG,ILONG,IWORD,CLMODE,IERR)

            IF( IERR.NE.0 )THEN
              IF( LSPLITIN )THEN
                WRITE(NULERR,'(" SUGRIDUG : RETURN CODE FROM GRIBEX = ",
     &            I6,1X,A)') IERR,CLFNAME
              ELSE
                WRITE(NULERR,'(" SUGRIDUG : RETURN CODE FROM GRIBEX = ",
     &            I6)')IERR
              ENDIF
              CALL ABOR1(' SUGRIDUG : ERROR ON GRIBEX')
            ENDIF

            IF( LSPLITIN )THEN
              CALL  PBCLOSE(IUNITGG,IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULERR,'(" SUGRIDUG : RETURN CODE FROM PBCLOSE = "
     &            ,I6,1X,A)') IRET,CLFNAME
                CALL ABOR1(' SUGRIDUG : ERROR ON PBCLOSE')
              ENDIF
            ENDIF

            IPARAM=ISEC1(6)
            ILEVEL=ISEC1(8)
            IREPRT=ISEC2(1)
            IF (NPRINTLEV.GE.1) THEN
              WRITE(NULOUT,'(" GRIB CODE ",I3," LEVEL ",I2,
     &         " READ FROM UA DATA FILE")') IPARAM,ILEVEL
            ENDIF

!      check some parameters

            IF(IREPRT.NE.4) THEN
              WRITE(NULERR,'(" SUGRIDUG :UNEXPECTED DATA ",
     &          "REPRESENTATION TYPE",I6)') IREPRT
              CALL ABOR1(' SUGRIDUG:INVALID DATA REPRESENTATION TYPE')
            ENDIF
            IF(ILEVEL.LT.1.OR.ILEVEL.GT.NFLEVG) THEN
              WRITE(NULERR,'(" SUGRIDUG :INVALID LEVEL ",I3)')ILEVEL
              CALL ABOR1('SUGRIDUG: PROBLEM LEVEL')
            ENDIF
            IF(ISEC2(10).NE.NDGNH) THEN
              WRITE(NULERR,'(" SUGRIDUG : RESOLUTION OF MODEL ",I6,
     &          " ,OF INITIAL DATA ",I6)') NDGNH,ISEC2(10)
              CALL ABOR1(' SUGRIDUG : INVALID DATA RESOLUTION')
            ENDIF

            IF( NHTYP.NE.0 )THEN
              DO JGL=1,NDGL
                IF( NLOENG(JGL).NE.ISEC2(22+JGL) )THEN
                  WRITE(NULERR,*) ' SUGRIDUG :'
                  WRITE(NULERR,*) ' INCONSISTENT REDUCED GRID'
                  WRITE(NULERR,*) ' IN MODEL ',(NLOENG(J),J=1,NDGL)
                  WRITE(NULERR,*) ' IN FILE  ',(ISEC2(22+J),J=1,NDGL)
                  CALL ABOR1(' SUGRIDUG : INCONSISTENT REDUCED GRID')
                ENDIF
              ENDDO
            ENDIF

!      record/communicate field index

            IF( LSPLITIN )THEN
              IGRIBIO(4,JFLD)=1
            ELSE
              LLFOUND=.FALSE.
              DO J=1,IGGMAX
                IF( IGRIBIO(1,J).EQ.IPARAM .AND.
     &              IGRIBIO(2,J).EQ.ILEVEL )THEN
                  IFLD=J
                  IGRIBIO(4,IFLD)=1
                  LLFOUND=.TRUE.
                ENDIF
              ENDDO
              IF( .NOT.LLFOUND )THEN
                WRITE(NULOUT,'("SUGRIDUG: SKIPPING OVER FIELD,",
     &            "GRIB CODE=",I3," LEVEL=",I3)') IPARAM,ILEVEL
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
                        CALL ABOR1(' SUGRIDUG:ERROR IN MPE_SEND')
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
                  CALL ABOR1(' SUGRIDUG:ERROR IN MPE_RECV')
                ENDIF
              ENDIF
            ENDIF
          ENDIF
          IPARAM=IGRIBIO(1,IFLD)
          ILEVEL=IGRIBIO(2,IFLD)
          IRCV  =IGRIBIO(3,IFLD)

          IF( LMESSP )THEN
            CALL IRCVGPF(ZBUF,ZFLD,IPARAM,ILEVEL,IRCV)
            ILEN=NGPTOT
            ZREAL(1:ILEN)=ZBUF(1:ILEN)
          ELSE
            ILEN=NBDYSZ
            ZREAL(:)=0.
            IND=0
            DO JGL=1,NDGL
              DO JL=1,NLOEN(JGL)
                ZREAL(JL+NSTAGP(JGL))=ZBUF(IND+JL)
              ENDDO
              IND=IND+NLOEN(JGL)
            ENDDO
            DO JGL=1,NDGL
              ZREAL(0+NSTAGP(JGL)) = ZREAL(NLOEN(JGL)+NSTAGP(JGL))
              ZREAL(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREAL(1+NSTAGP(JGL))
              ZREAL(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREAL(2+NSTAGP(JGL))
            ENDDO
          ENDIF
          IF( ILEN.GT.0 )THEN
            IF(     IPARAM.EQ.NGRBQ    )THEN
              DO J=1,ILEN
                ZZQT0(J,ILEVEL)=ZREAL(J)
              ENDDO
              LLQ=.TRUE.
            ELSEIF( IPARAM.EQ.NGRBCLWC )THEN
              DO J=1,ILEN
                ZZLT0(J,ILEVEL)=ZREAL(J)
              ENDDO
              LLL=.TRUE.
            ELSEIF( IPARAM.EQ.NGRBCIWC )THEN
              DO J=1,ILEN
                ZZIT0(J,ILEVEL)=ZREAL(J)
              ENDDO
              LLI=.TRUE.
            ELSEIF( IPARAM.EQ.NGRBCC   )THEN
              DO J=1,ILEN
                ZZAT0(J,ILEVEL)=ZREAL(J)
              ENDDO
              LLA=.TRUE.
            ELSEIF( IPARAM.EQ.NGRBO3   )THEN
              DO J=1,ILEN
                ZZO3T0(J,ILEVEL)=ZREAL(J)
              ENDDO
              LLO3=.TRUE.
            ELSE
              WRITE(NULERR,'("SUGRIDUG: INVALID GRIB CODE")')
              CALL ABOR1(' SUGRIDUG: INVALID GRIB CODE ')
            ENDIF
          ENDIF

        ENDDO


! Before going around again and sending more fields lets wait till
! all the processors are ready, in particular those that had to do
! input

        IF( LMESSP )THEN
          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' SUGRIDUG: ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF
        ENDIF

      ENDDO

152   CONTINUE
      IF( .NOT.LSPLITIN .AND. MYPROC.EQ.1 .AND. IGGMAX.GT.0 )THEN
        CALL PBCLOSE(IUNITGG,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULERR,'(A,I2)')
     &      'SUGRIDUG: PROBLEM IN PBCLOSE, IRET=',IRET
          CALL ABOR1('SUGRIDUG: PROBLEM IN PBCLOSE')
        ENDIF
        LLALLREAD=.TRUE.
        DO J=1,IGGMAX
          IF( IGRIBIO(3,J).EQ.MYPROC )THEN
            IF( IGRIBIO(4,J).NE.1 )THEN
              WRITE(NULERR,'("SUGRIDUG: MISSING FIELD, GRIB CODE=",
     &          I3)') IGRIBIO(1,J)
              LLALLREAD=.FALSE.
            ENDIF
          ENDIF
        ENDDO
        IF( .NOT.LLALLREAD )THEN
          CALL ABOR1('SUGRIDUG: MISSING FIELDS')
        ENDIF
      ENDIF



!     ------------------------------------------------------------------

!*       ADD TO UPPER AIR GRIDPOINT WORKFILE.
!        ------------------------------------



      IF( LGPUA )THEN

!**************************
        IF( .NOT.LMESSP )THEN
!**************************

          IF(LIOGPUA) THEN
            IMAXRECS=NDGEN-NDGSA+1
            IREADS=0
            IDUM=1
            CALL MIOBUFR(NIOGPUA,IDUM,ZDUM,ZDUM,IDUM)
            CALL MIOSREC(NIOGPUA,IREADS,0,IMAXRECS,0,0)
          ENDIF

!*       READ WORK FILE
          CALL TSKVAL(ITASK,IGPTSK)
          DO JJPCT=NDGSA,NSLBR
            IF (NSLBCT(3,JJPCT) .EQ. 1 ) THEN
              IF (LRPOLE) THEN
                ISTROW  = MAX(0,NSLBCT(1,JJPCT))
                IENDROW = MIN(NDGL+1,NSLBCT(2,JJPCT))
              ELSE
                ISTROW  = MAX(1,NSLBCT(1,JJPCT))
                IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
              ENDIF
              IST    = NCIST(ISTROW)
              IEND   = NCIEND(IENDROW)
              IPCT   = JJPCT
              CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &          GPUABUF,NLENGUB,NSTAGUB(IPCT),LIOGPUA,
     &          IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
              IF (LLINIT0) THEN
                DO JLEV=1,NFLEVG
                  DO JROF=IST,IEND
                    IF(LGPQ.AND..NOT.LGPQINSP ) THEN
                      ZQT0(JROF,JLEV) = 0.0
                    ENDIF   
                    IF(LGPL ) THEN
                      ZLT0(JROF,JLEV) = 0.0
                    ENDIF   
                    IF(LGPI ) THEN
                      ZIT0(JROF,JLEV) = 0.0
                    ENDIF   
                    IF(LGPA) THEN
                      ZAT0(JROF,JLEV) = 0.0
                    ENDIF
                    IF(LGPO3) THEN
                      ZO3T0(JROF,JLEV) = 0.0
                    ENDIF
                  ENDDO
                ENDDO
              ENDIF

!*       COPY DATA INTO WORKFILE
              DO JLEV=1,NFLEVG
                IROF = NSTABUF(ISTROW)-1
                DO JGL =ISTROW,IENDROW
!OCL NOALIAS
                  DO JLON=0,NLOEN(JGL)+2
                    IROF = IROF+1
                    IF    (LLQ.AND.LGPQ) THEN
                      ZQT0(IROF,JLEV) = ZZQT0(JLON+NSTAGP(JGL),JLEV)
                    ENDIF
                    IF(LLL.AND.LGPL) THEN   
                      ZLT0(IROF,JLEV) = ZZLT0(JLON+NSTAGP(JGL),JLEV)
                    ENDIF
                    IF(LLI.AND.LGPI) THEN   
                      ZIT0(IROF,JLEV) = ZZIT0(JLON+NSTAGP(JGL),JLEV)
                    ENDIF
                    IF(LLA.AND.LGPA) THEN   
                      ZAT0(IROF,JLEV) = ZZAT0(JLON+NSTAGP(JGL),JLEV)
                    ENDIF
                    IF(LLO3) THEN   
                      ZO3T0(IROF,JLEV)= ZZO3T0(JLON+NSTAGP(JGL),JLEV)
                    ENDIF   
                  ENDDO
                ENDDO
              ENDDO

              CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &          GPUABUF,NLENGUB,NSTAGUB(IPCT),LIOGPUA,
     &          IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)

            ENDIF

          ENDDO

!**************************
        ELSE
!**************************

          DO JSTGLO=1,NGPTOT,NPROMA
            ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            IPCT=1
            ISTC=1
            IENDC=ICEND
            CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &        GPUABUF,NLENGUB,NSTAGUB(IPCT)+(JSTGLO-1)*NFGPUA,
     &        LIOGPUA,ISTC,IENDC,NPCKFGU,NEXPBGU,ZGPUA)
            DO JLEV=1,NFLEVG
!OCL NOALIAS
              DO J=ISTC,IENDC
                IF (LLINIT0) THEN
                  IF( LGPQ.AND..NOT.LGPQINSP )THEN
                    ZQT0(J,JLEV)=0.0
                  ENDIF
                  IF( LGPL )THEN
                    ZLT0(J,JLEV)=0.0
                  ENDIF
                  IF( LGPI )THEN
                    ZIT0(J,JLEV)=0.0
                  ENDIF
                  IF( LGPA )THEN
                    ZAT0(J,JLEV)=0.0
                  ENDIF
                  IF( LGPO3 )THEN
                    ZO3T0(J,JLEV)=0.0
                  ENDIF
                ENDIF
                IF( LLQ.AND.LGPQ )THEN
                  ZQT0(J,JLEV)=ZZQT0(JSTGLO+J-1,JLEV)
                ENDIF
                IF( LLL.AND.LGPL )THEN
                  ZLT0(J,JLEV)=ZZLT0(JSTGLO+J-1,JLEV)
                ENDIF
                IF( LLI.AND.LGPI )THEN
                  ZIT0(J,JLEV)=ZZIT0(JSTGLO+J-1,JLEV)
                ENDIF
                IF( LLA.AND.LGPA )THEN
                  ZAT0(J,JLEV)=ZZAT0(JSTGLO+J-1,JLEV)
                ENDIF
                IF( LLO3 )THEN
                  ZO3T0(J,JLEV)=ZZO3T0(JSTGLO+J-1,JLEV)
                ENDIF
              ENDDO
            ENDDO
            CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &        GPUABUF,NLENGUB,NSTAGUB(IPCT)+(JSTGLO-1)*NFGPUA,
     &        LIOGPUA,ISTC,IENDC,NPCKFGU,NEXPBGU,ZGPUA)
          ENDDO

!**************************
        ENDIF
!**************************

        IF (ALLOCATED(ZZQT0)) DEALLOCATE (ZZQT0)
        IF (ALLOCATED(ZZLT0)) DEALLOCATE (ZZLT0)
        IF (ALLOCATED(ZZIT0)) DEALLOCATE (ZZIT0)
        IF (ALLOCATED(ZZAT0)) DEALLOCATE (ZZAT0)
        IF (ALLOCATED(ZZO3T0)) DEALLOCATE (ZZO3T0)
  
        WRITE(NULOUT,'(A,A)') ' SUGRIDUG : STATISTICS FOR ALL ',
     &      'GPUABUF FIELDS'
        IPT=1
        IF( LGPQ )THEN
          WRITE(NULOUT,'(A)') ' SPECIFIC HUMIDITY '
          CALL GPNORM2(NFLEVG,IPT,NFGPUA,NIOGPUA,GPUABUF,
     &     NLENGUB,NSTAGUB,LIOGPUA,NPCKFGU,NEXPBGU)
          IPT  = IPT +NFLEVG
        ENDIF
        IF( LGPL )THEN
          WRITE(NULOUT,'(A)') ' LIQUID WATER '
          CALL GPNORM2(NFLEVG,IPT,NFGPUA,NIOGPUA,GPUABUF,
     &     NLENGUB,NSTAGUB,LIOGPUA,NPCKFGU,NEXPBGU)
          IPT  = IPT +NFLEVG
        ENDIF
        IF( LGPI )THEN
          WRITE(NULOUT,'(A)') ' ICE WATER '
          CALL GPNORM2(NFLEVG,IPT,NFGPUA,NIOGPUA,GPUABUF,
     &     NLENGUB,NSTAGUB,LIOGPUA,NPCKFGU,NEXPBGU)
          IPT  = IPT +NFLEVG
        ENDIF
        IF( LGPA )THEN
          WRITE(NULOUT,'(A)') ' CLOUD FRACTION '
          CALL GPNORM2(NFLEVG,IPT,NFGPUA,NIOGPUA,GPUABUF,
     &     NLENGUB,NSTAGUB,LIOGPUA,NPCKFGU,NEXPBGU)
          IPT  = IPT +NFLEVG
        ENDIF
        IF( LGPO3 )THEN
          WRITE(NULOUT,'(A)') ' OZONE '
          CALL GPNORM2(NFLEVG,IPT,NFGPUA,NIOGPUA,GPUABUF,
     &     NLENGUB,NSTAGUB,LIOGPUA,NPCKFGU,NEXPBGU)
          IPT  = IPT +NFLEVG
        ENDIF
        
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRIDUG
