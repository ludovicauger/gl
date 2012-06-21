      SUBROUTINE SPECFITGSM


      USE PARFPOS  , ONLY : JPOS3DF  ,JPOS2DF  ,JPOSPHY
      USE YOMMSC   , ONLY : NINTLEN
      USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,
     &            NSEC4    ,RSEC3    ,NSEC2GG  ,RSEC2    ,NGRBZ    ,
     &            NGRBT    ,NGRBU    ,NGRBV    ,NGRBQ    ,NGRBSP   ,
     &            NGRBVO   ,NGRBSTL1 ,NGRBSWL1 ,NGRBSD   ,NGRBCHAR ,
     &            NGRBLNSP ,NGRBD    ,NGRBSDOR ,NGRBISOR ,NGRBANOR ,
     &            NGRBSLOR ,NGRBSTL2 ,NGRBSWL2 ,NGRBLSM  ,NGRBSR   ,
     &            NGRBAL   ,NGRBSTL3 ,NGRBSWL3 ,NGRBSRC  ,NGRBVEG  ,
     &            NGRBVSO  ,NGRBO3   ,NGRBASQ  ,NGRBLSRH ,NGRBSKT  ,
     &            NGRBSTL4 ,NGRBSWL4 ,NGRBCLWC ,NGRBCIWC ,NGRBCC
      USE YOMARG   , ONLY : JPDGSA   ,JPDGEN
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGNH    ,NDLON    ,
     &            NFLEVG   ,NPROMA   ,NSMAX    ,NSPEC2G  ,NSPEC2   ,
     &            LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,
     &            LSPQ     ,LSPL     ,LSPI     ,LSPA
      USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NSTAGP   ,VBH      ,
     &            VAH      ,NHTYP    ,NGPTOT   ,NGPTOTMX ,NBDYSZ
      USE YOMCST   , ONLY : RDAY     ,RG       ,R        ,RETV     ,
     &            RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRINTLEV,
     &            LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMOP    , ONLY : CFNGG    ,CFNPL    ,LINC
      USE YOMDYN   , ONLY : NLOSP    ,TSTEP
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMFPC   , ONLY : RFPCORR  ,LASQ
      USE YOEWCOU  , ONLY : LWCOU    ,LWCOU2W
      USE YOMTAG   , ONLY : MTAGDISTSP,MTAGDISTGP
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETB   ,NPROCM   ,
     &            NBSETLEV ,NBSETSP
      USE YOMMPI   , ONLY : MINTET   ,MREALT
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G

#ifdef DOC

!**** *SPECFITGSM*  - spectral fit of dynamic fields from FP-file.
!     and altitude correction on surface fields

!     Purpose.
!     --------
!     To spectrally fit the grid-point pre-processed dynamic data
!     and write them as spectral coefficients in a wrkfile, so that
!     SUSPEC can be used after.
!     Altitude correction is done on surface fields which need it.
!     A correction is applied to apparent surface humidity (ASQ).
!     Corrections are applied on upper air gridpoint fields 

!**   Interface.
!     ----------
!     *CALL* *SPECFITGSM*

!     Explicit arguments :
!     --------------------
!     None

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     See documentation

!     Externals.
!     ----------

!     ABOR1
!     REESPESM
!     SPEREESM

!     Reference.
!     ----------
!     ECMWF Research Department documentation of the IFS
!     Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!     Nils Wedi

!     Modifications.
!     --------------
!     ORIGINAL : 95-11-20 based on SUSPECG,WRMLPPG
!     Modified 98-08-10 by K. YESSAD: 
!      - removal of LRPOLE option: removal of .FALSE. in 'CALL SPEREEDM'.
!      - correction of some false comments and false prints.

!     ---------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     ------------------------------------------------------------------

#include "fcttre.h"


!     ------------------------------------------------------------------

      REAL ZREAL(NBDYSZ), ZSPEC(NSPEC2)
      REAL ZFISI(NBDYSZ), ZFISO(NBDYSZ)
      REAL ZDIFINT(NBDYSZ), ZDIFOUT(NBDYSZ)

      REAL ZSPOR(NSPEC2), ZSPORI(NSPEC2)
      REAL ZSHT(NSPEC2,NFLEVG), ZDIV(NSPEC2), ZVOR(NSPEC2)
      REAL ZSHSP(NSPEC2)
      REAL ZSPECG(NSPEC2G)
      REAL ZFLD(NSPEC2G)
      REAL ZGFLD(NGPTOTMX)
      REAL ZFPDAT(NSPEC2G)
      
      REAL ZSHBUF(NSPEC2G)
      REAL ZBUF(NDLON*(NDGL+2))

      INTEGER IGRIG(NDLON*(NDGL+2)),IGRIB(NSPEC2G)
      INTEGER ISEC0(2),ISEC1(125),ISEC2(22+(JPDGEN-JPDGSA+1)),
     &        ISEC3(2),ISEC4(42)
      REAL    ZSEC2(10+2*(NFLEVG+1)),ZSEC3(2)
      CHARACTER*16 CLFNIGG, CLFNIGC
      CHARACTER*16 CLFPFN1, CLFPFN2
      CHARACTER CLR1*5,CLR2*4,CLR3*5
      CHARACTER*80 CLCOMMAND
      CHARACTER*1  CLMODE

      REAL,ALLOCATABLE     :: ZU(:,:), ZV(:,:)
      REAL,ALLOCATABLE     :: ZT(:,:), ZQ(:,:), ZO3(:,:), ZQL(:,:)
      REAL,ALLOCATABLE     :: ZQI(:,:), ZA(:,:), ZSP(:), ZCH(:), ZSRC(:)
      REAL,ALLOCATABLE     :: ZOROI(:), ZST(:,:), ZSKT(:), ZLSM(:)
      REAL,ALLOCATABLE     :: ZAL(:), ZVEG(:), ZSR(:), ZLSRH(:)
      REAL,ALLOCATABLE     :: ZSDOR(:), ZANOR(:), ZISOR(:), ZSLOR(:)
      REAL,ALLOCATABLE     :: ZASQ(:), ZSW(:,:), ZSNOW(:)
      REAL,ALLOCATABLE     :: ZSHQ(:,:), ZSHQI(:,:), ZSHQL(:,:)
      REAL,ALLOCATABLE     :: ZSHQA(:,:), ZREEL(:)
!      REAL,ALLOCATABLE     :: ZVSO(:)
      INTEGER,ALLOCATABLE  :: IGRIBIO(:,:)

      REAL,ALLOCATABLE     :: ZP(:,:), ZPRESH(:,:), ZQS(:), ZPRESF(:,:)

!     different orographies used:

!     ZOROI   : interpolated unfitted orog
!     ZFISI   : fitted interpolated and back transformed orog
!     ZFISO   : fitted (climate) output and transformed orog
!     ZSPOR   : spectrally fitted (climate) output orog
!     ZSPORI  : spectrally fitted interpolated orog
!     ZDIFINT : fitted interpolated orog - unfitted interpolated orog
!     ZDIFOUT : fitted output       orog - unfitted interpolated orog

#include "fcttim.h"
!     -------------------------------------------------------------
 
      IF( MYPROC.EQ.1 ) THEN

!     *   0.  OPEN SH OUTPUT FILE FOR SPECTRAL FIELDS
!     -----------------------------------------------

        WRITE(UNIT=NULOUT,FMT='(A,A16)')
     &   ' SPECTRAL DATA WRITTEN OUT TO FILE,FILE= ',CFNPL

        CALL PBOPEN(IOUTSH,CFNPL,'w',IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULERR,'(A,I2)')
     &     'SPECFITGSM: PROBLEM IN PBOPEN, IRET=',IRET
          CALL ABOR1('SPECFITGSM:')
        ENDIF
      
!     *   0.1  OPEN SFC OUTPUT FILE FOR CORRECTED SFC FIELDS 
!     ------------------------------------------------------

        ILEN=INDEX(CFNPL,' ')-1
        CLFPFN1='PH'//CFNPL(3:ILEN)
        INQUIRE(FILE=CLFPFN1,EXIST=LLEXIST)
        CALL PBOPEN(IOUTGG,CLFPFN1,'w',IRET)
        
        IF(IRET.NE.0) THEN
          WRITE(NULERR,'(A,I2)')
     &     'SPECFITGSM: PROBLEM IN PBOPEN, IRET=',IRET
          CALL ABOR1('SPECFITGSM:')
        ENDIF
        WRITE(UNIT=NULOUT,FMT='(A,A16)')
     &   ' SFC DATA WRITTEN OUT TO FILE ',CLFPFN1

!     *   0.2  OPEN UA OUTPUT FILE FOR CORRECTED UPPER AIR FIELDS 
!     -----------------------------------------------------------

        CLFPFN2='UA'//CFNPL(3:ILEN)
        CALL PBOPEN(IOUTUA,CLFPFN2,'w',IRET)

        IF(IRET.NE.0) THEN
          WRITE(NULERR,'(A,I2)')
     &     'SPECFITGSM: PROBLEM IN PBOPEN, IRET=',IRET
          CALL ABOR1('SPECFITGSM:')
        ENDIF

        WRITE(UNIT=NULOUT,FMT='(A,A16)')
     &   ' UPPER AIR GRIDPOINT DATA WRITTEN OUT TO FILE ',
     &     CLFPFN2
        
      ENDIF

      IINDEX=0
      IND=IINDEX

      ILENF  = NSPEC2G
      ILENG  = NDLON*(NDGLG+2)
      ILENG2 = NDLON*NDGLG
      ILENBYT= ILENG*NINTLEN
      ISPBYT = ILENF*NINTLEN

      ALLOCATE(IGRIBIO(5,JPOS3DF*NFLEVG+JPOS2DF+JPOSPHY))
      DO J=1,JPOS3DF*NFLEVG+JPOS2DF+JPOSPHY
        IGRIBIO(1,J)=-999
        IGRIBIO(2,J)=-999
        IGRIBIO(5,J)=0
      ENDDO

      IF( LMESSP ) THEN
        ALLOCATE(ZREEL(NGPTOTMX))
      ELSE
        ALLOCATE(ZREEL(NBDYSZ))
      ENDIF

!     USED FOR TEMPERATURE CORRECTION
      ZDTSGDZ=RDTDZ1/RG


!     2.           INPUT GRIDPOINT FILES

!     open horizontally pre-post-processed file for upper air fields

      CLMODE = 'r'
      CLFNIGG = ' '
      CLR1 = 'ICMFP'
      CLR2 = CFNGG(6:9)
      CLR3 = 'ICMGC'
      IF (LINC) THEN
        IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
      ELSE
        IINC = NSTEP
      ENDIF
      IF (NSTEP.LT.0) THEN
        WRITE(CLFNIGG,'(A5,A4,I5.4)')
     &   CLR1,CLR2,NSTEP
        WRITE(CLFNIGC,'(A5,A4,I5.4)')
     &   CLR3,CLR2,NSTEP 
      ELSE
        WRITE(CLFNIGG,'(A5,A4,''+'',I6.6)')
     &   CLR1,CLR2,IINC
        WRITE(CLFNIGC,'(A5,A4,''+'',I6.6)')
     &   CLR3,CLR2,IINC
      ENDIF
      IF( MYPROC.EQ.1 )THEN
        CALL PBOPEN(IUGG,CLFNIGG,CLMODE,IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1(' SPECFITGSM : GG ERROR ON PBOPEN')
        ENDIF
        CALL PBOPEN(IUGC,CLFNIGC,CLMODE,IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1(' SPECFITGSM : GC ERROR ON PBOPEN')
        ENDIF  
      ENDIF

      WRITE(UNIT=NULOUT,FMT='(A,A16)')
     &     ' GRIDPOINT UA PRE-PROCESSED DATA TO BE READ FROM FILE  ',
     &     CLFNIGG
      WRITE(UNIT=NULOUT,FMT='(A,A16)')
     &     ' GRIDPOINT SFC - CLIMATE    DATA TO BE READ FROM FILE  ',
     &     CLFNIGC  

!     *       2.1  Define scalings for grib reading and writing  

      ZD1=0.07
      ZD2=0.21
      ZD3=0.72
      ZD4=1.89

!     *       2.2  READ IN GRID-POINT FIELDS FROM GRIB DATA


! Initialise igribio data structure
!   1 - grib code
!   2 - level
!   3 - processor directed to perform grib input
!   4 - indicator to show field has been read

!    u wind component

      IPT=0
      I=0
      ALLOCATE (ZU(NBDYSZ,NFLEVG))
      ZU(:,:)=0.0
      DO JLEV=1,NFLEVG
        I=I+1
        IGRIBIO(1,I)=NGRBU
        IGRIBIO(2,I)=JLEV
      ENDDO
      IPT  = IPT +NFLEVG

!    v wind component

      ALLOCATE (ZV(NBDYSZ,NFLEVG))
      ZV(:,:)=0.0
      DO JLEV=1,NFLEVG
        I=I+1
        IGRIBIO(1,I)=NGRBV
        IGRIBIO(2,I)=JLEV
      ENDDO
      IPT  = IPT +NFLEVG

!  vorticity and divergence (are derived from u/v)

!  Temperature

      ALLOCATE (ZT(NBDYSZ,NFLEVG))
      ZT(:,:)=0.0
      DO JLEV=1,NFLEVG
        I=I+1
        IGRIBIO(1,I)=NGRBT
        IGRIBIO(2,I)=JLEV
      ENDDO
      IPT  = IPT +NFLEVG

!  surface pressure

      ALLOCATE (ZSP(NBDYSZ))
      ZSP(:)=1.0
      I=I+1
      IGRIBIO(1,I)=NGRBSP
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

!  humidity

      IF( LGPQ.OR.LSPQ ) THEN
        ALLOCATE (ZQ(NBDYSZ,NFLEVG))
        ZQ(:,:)=0.0
        DO JLEV=1,NFLEVG
          I=I+1
          IGRIBIO(1,I)=NGRBQ
          IGRIBIO(2,I)=JLEV
        ENDDO
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LSPQ ) THEN
        ALLOCATE (ZSHQ(NSPEC2,NFLEVG))
      ENDIF

!  ozon

      IF( LGPO3 ) THEN
        ALLOCATE (ZO3(NBDYSZ,NFLEVG))
        ZO3(:,:)=0.0
        DO JLEV=1,NFLEVG
          I=I+1
          IGRIBIO(1,I)=NGRBO3
          IGRIBIO(2,I)=JLEV
        ENDDO
        IPT  = IPT +NFLEVG
      ENDIF

! cloud liquid water

      IF( LGPL.OR.LSPL ) THEN
        ALLOCATE (ZQL(NBDYSZ,NFLEVG))
        ZQL(:,:)=0.0
        DO JLEV=1,NFLEVG
          I=I+1
          IGRIBIO(1,I)=NGRBCLWC
          IGRIBIO(2,I)=JLEV
        ENDDO
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LSPL ) THEN
        ALLOCATE (ZSHQL(NSPEC2,NFLEVG))
      ENDIF

!  cloud Ice contents

      IF( LGPI.OR.LSPI ) THEN
        ALLOCATE (ZQI(NBDYSZ,NFLEVG))
        ZQI(:,:)=0.0
        DO JLEV=1,NFLEVG
          I=I+1
          IGRIBIO(1,I)=NGRBCIWC
          IGRIBIO(2,I)=JLEV
        ENDDO
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LSPI ) THEN
        ALLOCATE (ZSHQI(NSPEC2,NFLEVG))
      ENDIF

! cloud cover

      IF( LSPA.OR.LGPA ) THEN  
        ALLOCATE (ZA(NBDYSZ,NFLEVG))
        ZA(:,:)=0.0
        DO JLEV=1,NFLEVG
          I=I+1
          IGRIBIO(1,I)=NGRBCC
          IGRIBIO(2,I)=JLEV
        ENDDO
        IPT  = IPT +NFLEVG
      ENDIF
      IF( LSPA ) THEN
        ALLOCATE (ZSHQA(NSPEC2,NFLEVG))
      ENDIF

!  Charnock parameter
  
      IF(LWCOU.AND.LWCOU2W) THEN
        ALLOCATE (ZCH(NBDYSZ))
        ZCH(:)=0.0
        I=I+1
        IGRIBIO(1,I)=NGRBCHAR
        IGRIBIO(2,I)=0
        IPT  = IPT + 1
      ENDIF

!  interpolated gridpoint orography

      ALLOCATE (ZOROI(NBDYSZ))
      ZOROI(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBZ
      IGRIBIO(2,I)=0
      IPT  = IPT + 1
      
!  surface temperature lev 1/2/3/4

      ALLOCATE (ZST(NBDYSZ,4))
      ZST(:,:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBSTL1
      IGRIBIO(2,I)=0
      I=I+1
      IGRIBIO(1,I)=NGRBSTL2
      IGRIBIO(2,I)=7
      I=I+1
      IGRIBIO(1,I)=NGRBSTL3
      IGRIBIO(2,I)=28
      I=I+1
      IGRIBIO(1,I)=NGRBSTL4
      IGRIBIO(2,I)=100
      IPT  = IPT + 1

!  soil wetness lev 1/2/3/4

      ALLOCATE (ZSW(NBDYSZ,4))
      ZSW(:,:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBSWL1
      IGRIBIO(2,I)=0
      I=I+1
      IGRIBIO(1,I)=NGRBSWL2
      IGRIBIO(2,I)=7
      I=I+1
      IGRIBIO(1,I)=NGRBSWL3
      IGRIBIO(2,I)=28
      I=I+1
      IGRIBIO(1,I)=NGRBSWL4
      IGRIBIO(2,I)=100
      IPT  = IPT + 1

! snow depth

      ALLOCATE (ZSNOW(NBDYSZ))
      ZSNOW(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBSD
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

! skin reservoir contents

      ALLOCATE (ZSRC(NBDYSZ))
      ZSRC(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBSRC
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

!  skin temperature

      ALLOCATE (ZSKT(NBDYSZ))
      ZSKT(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBSKT
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

! apparent surface humidity

      ALLOCATE (ZASQ(NBDYSZ))
      ZASQ(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBASQ
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

! climate fields

      ICLIM=I

      ALLOCATE (ZLSM(NBDYSZ))
      ZLSM(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBLSM
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

      ALLOCATE (ZAL(NBDYSZ))
      ZAL(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBAL
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

      ALLOCATE (ZVEG(NBDYSZ))
      ZVEG(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBVEG
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

      ALLOCATE (ZSR(NBDYSZ))
      ZSR(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBSR
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

      ALLOCATE (ZLSRH(NBDYSZ))
      ZLSRH(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBLSRH
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

      ALLOCATE (ZSDOR(NBDYSZ))
      ZSDOR(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBSDOR
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

      ALLOCATE (ZANOR(NBDYSZ))
      ZANOR(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBANOR
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

      ALLOCATE (ZISOR(NBDYSZ))
      ZISOR(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBISOR
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

      ALLOCATE (ZSLOR(NBDYSZ))
      ZSLOR(:)=0.0
      I=I+1
      IGRIBIO(1,I)=NGRBSLOR
      IGRIBIO(2,I)=0
      IPT  = IPT + 1

!      ALLOCATE (ZVSO(NBDYSZ))
!      ZVSO(:)=0.0
!      I=I+1
!      IGRIBIO(1,I)=NGRBVSO
!      IGRIBIO(2,I)=0
!      IPT  = IPT + 1

      IGGMAX=I

      ISTRIN=1
      IFLDIN=1


! Now determine which nodes will be responsible for performing data 
! input using a simple modulo function (always 1 here)

      DO J=1,IGGMAX
        IGRIBIO(3,J)=MOD(J-1,ISTRIN)+1
        IGRIBIO(4,J)=0
      ENDDO

      INGRIB:DO JFLOOP=1,IGGMAX

        LLREAD=MYPROC.EQ.1
        LLCLIM=JFLOOP.GT.ICLIM

        IF( LLREAD )THEN

          IF( LLCLIM ) THEN
            CALL PBGRIB( IUGC, IGRIG, ILENBYT, ILONG, IRET)
          ELSE
            CALL PBGRIB( IUGG, IGRIG, ILENBYT, ILONG, IRET)
          ENDIF

          IF( IRET.EQ.-1 )THEN              
            IF( LLCLIM ) THEN
              EXIT INGRIB
            ELSE
              CYCLE INGRIB
            ENDIF
          ENDIF

          CLMODE='D'
          ILONG=ILONG/NINTLEN
          CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &     ZBUF,ILENG,IGRIG,ILONG,IWORD,CLMODE,IERR)

          IF( IERR.NE.0 )THEN
            WRITE(NULERR,'(" SPECFITGSM : RETURN CODE FROM GRIBEX = ",
     &       I6)')IERR
            CALL ABOR1(' SPECFITGSM : ERROR ON GRIBEX')
          ENDIF

          IPARAM=ISEC1(6)
          ILEVEL=ISEC1(8)
          IREPRT=ISEC2(1)

          IF (NPRINTLEV.GE.1) THEN
            WRITE(NULOUT,'(" GRIB CODE ",I3," LEVEL ",I2,
     &       " READ FROM FPOS DATA FILE")') IPARAM,ILEVEL
          ENDIF

!     *       CHECK PARAMETER.

          IF(IREPRT.NE.4) THEN
            WRITE(NULERR,*) ' DATA REPRESENTATION TYPE ' ,IREPRT
            CALL ABOR1('SPECFITGSM:')
          ENDIF
          IF(ISEC2(10).NE.NDGNH) THEN
            WRITE(NULERR,*) ' RESOLUTION OF MODEL ',NDGNH
     &       ,' ,OF INITIAL DATA ',ISEC2(10)
            CALL ABOR1('SPECFITGSM:')
          ENDIF

          IF(NHTYP.NE.0) THEN
            DO JGL=1,NDGLG
              IF(NLOENG(JGL).NE.ISEC2(22+JGL)) THEN
                WRITE(NULERR,*) ' INCONSISTENT REDUCED GRID'
                WRITE(NULERR,*) ' IN MODEL ',(NLOENG(J),J=1,NDGLG)
                WRITE(NULERR,*) ' IN FILE  ',(ISEC2(22+J),J=1,NDGLG)
                CALL ABOR1('SPECFITGSM:')
              ENDIF
            ENDDO
          ENDIF

!      record/communicate field index

          LLFOUND=.FALSE.
          DO J=1,IGGMAX
            IF( IGRIBIO(1,J).EQ.IPARAM .AND.
     &       IGRIBIO(2,J).EQ.ILEVEL )THEN
              IFLD=J
              IGRIBIO(4,IFLD)=1
              LLFOUND=.TRUE.
            ENDIF
          ENDDO
          IF( .NOT.LLFOUND )THEN
            WRITE(NULOUT,'("SPECFITGSM: SKIPPING OVER FIELD,",
     &       "GRIB CODE=",I3," LEVEL=",I3)') IPARAM,ILEVEL
            CYCLE INGRIB
          ENDIF

          IF( LMESSP )THEN
            DO JB=1,NPRGPEW
              DO JA=1,NPRGPNS
                CALL SET2PE(ISND,JA,JB,0,0)
                ITAG=MTAGDISTGP+JFLOOP
                IF( NPROC.GT.1 )THEN
                  CALL MPE_SEND(IFLD,1,MINTET,NPRCIDS(ISND),
     &             ITAG,0,0,0,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' SPECFITGSM:ERROR IN MPE_SEND')
                  ENDIF
                ENDIF
              ENDDO
            ENDDO
          ENDIF

          IF( LMESSP )THEN
            CALL ISNDGPF(ZBUF,ZGFLD,IPARAM,ILEVEL)
          ENDIF

        ENDIF

        IF( LMESSP )THEN
          IF( NPROC.GT.1 )THEN
            ILEN=1
            IRCV=1
            ITAG=MTAGDISTGP+JFLOOP
            CALL MPE_RECV(IFLD,ILEN,MINTET,NPRCIDS(IRCV),
     &       ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
            IF (IERR.LT.0 .OR. ILRECV.NE.ILEN ) THEN
              CALL ABOR1(' SPECFITGSM:ERROR IN MPE_RECV')
            ENDIF
          ENDIF
        ENDIF
             
        IPARAM=IGRIBIO(1,IFLD)
        ILEVEL=IGRIBIO(2,IFLD)
        IRCV  =IGRIBIO(3,IFLD)
          
        IF( LMESSP )THEN
          CALL IRCVGPF(ZBUF,ZGFLD,IPARAM,ILEVEL,IRCV)
          ILENGG=NGPTOT
          ZREAL(1:ILENGG)=ZBUF(1:ILENGG)
        ELSE
          ILENGG=NBDYSZ
          IF( IPARAM.EQ.NGRBSP.AND.NLOSP.EQ.0 ) THEN
            ZREAL(:)=1.0
          ELSE
            ZREAL(:)=0.
          ENDIF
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

        IF( LMESSP )THEN
          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' SPECFITGSM: ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF
        ENDIF

! apply scaling

        IF    (IPARAM.EQ.NGRBSWL1) THEN
          ZSCALE=1000.0
        ELSEIF(IPARAM.EQ.NGRBSD  ) THEN
          ZSCALE=1000.0
        ELSEIF(IPARAM.EQ.NGRBSWL2) THEN
          ZSCALE=1000.0*ZD2/ZD1
        ELSEIF(IPARAM.EQ.NGRBSR  ) THEN
          ZSCALE=RG
        ELSEIF(IPARAM.EQ.NGRBSWL3) THEN
          ZSCALE=1000.0*ZD3/ZD1
        ELSEIF(IPARAM.EQ.NGRBSRC ) THEN
          ZSCALE=1000.0
        ELSEIF(IPARAM.EQ.NGRBSWL4) THEN
          ZSCALE=1000.0*ZD4/ZD1
        ELSEIF(IPARAM.EQ.NGRBSDOR) THEN
          ZSCALE=RG
        ELSE
          ZSCALE=1.0
        ENDIF

        DO J=1,ILENGG
          ZREAL(J)=ZREAL(J)*ZSCALE
        ENDDO

! Now fill local arrays

        IF( ILEN.GT.0 )THEN
          IF( IPARAM.EQ.NGRBU )THEN
            DO J=1,ILENGG
              ZU(J,ILEVEL)=ZREAL(J)
            ENDDO
            IGRIBIO(5,IFLD)=1
            LLU=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBV )THEN
            DO J=1,ILENGG
              ZV(J,ILEVEL)=ZREAL(J)
            ENDDO
            IGRIBIO(5,IFLD)=1
            LLV=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBT )THEN
            DO J=1,ILENGG
              ZT(J,ILEVEL)=ZREAL(J)
            ENDDO
            CALL REESPESM(1,1,ZSPEC,ZREAL)
            DO J=1,NSPEC2
              ZSHT(J,ILEVEL)=ZSPEC(J)
            ENDDO
            IGRIBIO(5,IFLD)=1
            LLT=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSP )THEN
            DO J=1,ILENGG
              IF (NLOSP.EQ.0) THEN
                ZREEL(J)=LOG(ZREAL(J))
              ELSE
                ZREEL(J)=ZREAL(J)
              ENDIF
              ZSP(J)=ZREAL(J)                
            ENDDO
            CALL REESPESM(1,1,ZSPEC,ZREEL)
            I=0
            DO J=1,NSPEC2
              ZSHSP(J)=ZSPEC(J)
            ENDDO
            IGRIBIO(2,IFLD)=1
            IGRIBIO(5,IFLD)=1
            LLSP=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBQ )THEN
            DO J=1,ILENGG
              ZQ(J,ILEVEL)=ZREAL(J)
            ENDDO
            IF( LSPQ ) THEN
              CALL REESPESM(1,1,ZSPEC,ZREAL)
              DO J=1,NSPEC2
                ZSHQ(J,ILEVEL)=ZSPEC(J)
              ENDDO
              IGRIBIO(5,IFLD)=1
            ENDIF
            LLQ=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBCLWC )THEN
            DO J=1,ILENGG
              ZQL(J,ILEVEL)=ZREAL(J)
            ENDDO
            IF( LSPL ) THEN
              CALL REESPESM(1,1,ZSPEC,ZREAL)
              DO J=1,NSPEC2
                ZSHQL(J,ILEVEL)=ZSPEC(J)
              ENDDO
              IGRIBIO(5,IFLD)=1
            ENDIF
            LLL=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBCIWC )THEN
            DO J=1,ILENGG
              ZQI(J,ILEVEL)=ZREAL(J)
            ENDDO
            IF( LSPI ) THEN
              CALL REESPESM(1,1,ZSPEC,ZREAL)
              DO J=1,NSPEC2
                ZSHQI(J,ILEVEL)=ZSPEC(J)
              ENDDO
              IGRIBIO(5,IFLD)=1
            ENDIF
            LLI=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBCC   )THEN
            DO J=1,ILENGG
              ZA(J,ILEVEL)=ZREAL(J)
            ENDDO
            IF( LSPA ) THEN
              CALL REESPESM(1,1,ZSPEC,ZREAL)
              DO J=1,NSPEC2
                ZSHQA(J,ILEVEL)=ZSPEC(J)
              ENDDO
              IGRIBIO(5,IFLD)=1
            ENDIF
            LLA=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBO3   )THEN
            DO J=1,ILENGG
              ZO3(J,ILEVEL)=ZREAL(J)
            ENDDO
            LLO3=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBCHAR   )THEN
            DO J=1,ILENGG
              ZCH(J)=ZREAL(J)
            ENDDO
            LLCH=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBZ   )THEN
            DO J=1,ILENGG
              ZOROI(J)=ZREAL(J)                
            ENDDO
            CALL REESPESM(1,1,ZSPORI,ZREAL)
            ZFISI(:)=0.0
            CALL SPEREESM(1,1,ZSPORI,ZFISI)
            IF( .NOT.LMESSP )THEN
              DO JGL=1,NDGL
                ZFISI(0+NSTAGP(JGL)) = ZFISI(NLOEN(JGL)+NSTAGP(JGL))
                ZFISI(NLOEN(JGL)+1+NSTAGP(JGL)) = ZFISI(1+NSTAGP(JGL))
                ZFISI(NLOEN(JGL)+2+NSTAGP(JGL)) = ZFISI(2+NSTAGP(JGL))
              ENDDO
            ENDIF
            LLORO=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSTL1 )THEN
            DO J=1,ILENGG
              ZST(J,1)=ZREAL(J)
            ENDDO
            LLSTL1=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSTL2 )THEN
            DO J=1,ILENGG
              ZST(J,2)=ZREAL(J)
            ENDDO
            LLSTL2=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSTL3 )THEN
            DO J=1,ILENGG
              ZST(J,3)=ZREAL(J)
            ENDDO
            LLSTL3=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSTL4 )THEN
            DO J=1,ILENGG
              ZST(J,4)=ZREAL(J)
            ENDDO
            LLSTL4=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSWL1 )THEN
            DO J=1,ILENGG
              ZSW(J,1)=ZREAL(J)
            ENDDO
            LLSWL1=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSWL2 )THEN
            DO J=1,ILENGG
              ZSW(J,2)=ZREAL(J)
            ENDDO
            LLSWL2=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSWL3 )THEN
            DO J=1,ILENGG
              ZSW(J,3)=ZREAL(J)
            ENDDO
            LLSWL3=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSWL4 )THEN
            DO J=1,ILENGG
              ZSW(J,4)=ZREAL(J)
            ENDDO
            LLSWL4=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSD )THEN
            DO J=1,ILENGG
              ZSNOW(J)=ZREAL(J)
            ENDDO
            LLSNOW=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBSRC )THEN
            DO J=1,ILENGG
              ZSRC(J)=ZREAL(J)
            ENDDO
            LLSRC=.TRUE.              
          ELSEIF( IPARAM.EQ.NGRBSKT )THEN
            DO J=1,ILENGG
              ZSKT(J)=ZREAL(J)
            ENDDO
            LLSKT=.TRUE.
          ELSEIF( IPARAM.EQ.NGRBASQ )THEN
            DO J=1,ILENGG
              ZASQ(J)=ZREAL(J)
            ENDDO
            LLASQ=.TRUE.
! climate fields
          ELSEIF( IPARAM.EQ.NGRBLSM )THEN
            DO J=1,ILENGG
              ZLSM(J)=ZREAL(J)
            ENDDO
          ELSEIF( IPARAM.EQ.NGRBAL )THEN
            DO J=1,ILENGG            
              ZAL(J)=ZREAL(J)
            ENDDO
          ELSEIF( IPARAM.EQ.NGRBVEG )THEN
            DO J=1,ILENGG            
              ZVEG(J)=ZREAL(J)
            ENDDO
          ELSEIF( IPARAM.EQ.NGRBSR )THEN
            DO J=1,ILENGG            
              ZSR(J)=ZREAL(J)
            ENDDO
          ELSEIF( IPARAM.EQ.NGRBLSRH )THEN
            DO J=1,ILENGG           
              ZLSRH(J)=ZREAL(J)
            ENDDO
          ELSEIF( IPARAM.EQ.NGRBSDOR )THEN
            DO J=1,ILENGG            
              ZSDOR(J)=ZREAL(J)
            ENDDO
          ELSEIF( IPARAM.EQ.NGRBISOR )THEN
            DO J=1,ILENGG            
              ZISOR(J)=ZREAL(J)
            ENDDO
          ELSEIF( IPARAM.EQ.NGRBANOR )THEN
            DO J=1,ILENGG           
              ZANOR(J)=ZREAL(J)
            ENDDO
          ELSEIF( IPARAM.EQ.NGRBSLOR )THEN
            DO J=1,ILENGG            
              ZSLOR(J)=ZREAL(J)
            ENDDO
!          ELSEIF( IPARAM.EQ.NGRBVSO )THEN
!            DO J=1,ILENGG            
!              ZVSO(J)=ZREAL(J) 
!            ENDDO             
          ELSE
            WRITE(NULERR,'("SPECFITGSM: INVALID GRIB CODE")')
            CALL ABOR1(' SPECFITGSM: INVALID GRIB CODE ')
          ENDIF
        ENDIF
          
      ENDDO INGRIB

      IF( LMESSP )THEN
        IF( NPROC.GT.1 )THEN
          CALL MPE_BARRIER(IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' SPECFITGSM: ERROR IN MPE_BARRIER')
          ENDIF
        ENDIF
      ENDIF

      IF( MYPROC.EQ.1 .AND. IGGMAX.GT.0 )THEN
        DO J=1,IGGMAX
          IF( IGRIBIO(4,J).NE.1 )THEN
            WRITE(NULERR,'("SPECFITGSM: MISSING FIELD ==",I3)') 
     &            IGRIBIO(1,J)
            CALL ABOR1(' SPECFITGSM: LESS INPUT FIELDS THAN EXPECTED ')
          ENDIF
        ENDDO

        CALL PBCLOSE(IUGG,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULERR,'(A,I2)')
     &      'SPECFITGSM: PROBLEM IN PBCLOSE GG, IRET=',IRET
          CALL ABOR1('SPECFITGSM: PROBLEM IN PBCLOSE')
        ENDIF

        CALL PBCLOSE(IUGC,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULERR,'(A,I2)')
     &      'SPECFITGSM: PROBLEM IN PBCLOSE GC, IRET=',IRET
          CALL ABOR1('SPECFITGSM: PROBLEM IN PBCLOSE')
        ENDIF        
      ENDIF


!     NOW READ FILE WITH SPECTRAL CLIMATE OROGRAPHY 

      IGGMAX=IGGMAX+1
      IFLD=IGGMAX
      
      IGRIBIO(1,IFLD)=NGRBZ
      IGRIBIO(2,IFLD)=1
      IGRIBIO(3,IFLD)=1
      IGRIBIO(4,IFLD)=1
      IGRIBIO(5,IFLD)=1

      LLEXIST=.FALSE.
      LLSPOR=.FALSE.
      INQUIRE(FILE='sporog',EXIST=LLEXIST)
      IF( LLEXIST ) THEN      
        LLSPOR=.TRUE.
      ENDIF

      IF( LLSPOR ) THEN
      
        IF( MYPROC.EQ.1 ) THEN

          WRITE(NULOUT,*)
     &     ' SPECTRAL OROGRAPHY IN OUTPUT RESOLUTION FILE = sporog'
          CALL PBOPEN(INSPOROG,'sporog','r',IRET) 
          IF(IRET.NE.0) THEN
            WRITE(NULERR,'(A,I2)')
     &       'SPECFITGSM: PROBLEM IN PBOPEN, IRET=',IRET
            CALL ABOR1('SPECFITGSM:')
          ENDIF


!  read/distribute spectral orography

          CALL PBGRIB(INSPOROG,IGRIB,ISPBYT,ILONS,IRET)
        
          IF( IRET .NE. 0) THEN
            WRITE(NULERR,'(" SPECFITGSM : RETURN CODE FROM PBGRIB = ",
     &       I6,1X,A)') IRET,'sporog'
            CALL ABOR1(' SPECFITGSM : ERROR ON PBGRIB')
          ENDIF
          IGRIBLEN=(ILONS+(NINTLEN-1))/NINTLEN
          CLMODE='D'
          CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &     ZSHBUF,ILENF,IGRIB,IGRIBLEN,IWORD,CLMODE,IERR)
          
          IF( IERR.NE.0 )THEN
            WRITE(NULERR,'(" SPECFITGSM : RETURN CODE FROM GRIBEX = ",
     &       I6)')IERR
            CALL ABOR1(' SPECFITGSM : ERROR ON GRIBEX')
          ENDIF
          
          IPARAM=ISEC1(6)
          ILEVEL=1
          
          IF (NPRINTLEV.GE.1) THEN
            WRITE(NULOUT,'(" GRIB CODE ",I3," LEVEL ",I2,
     &       " READ FROM sporog DATA FILE")') IPARAM,ILEVEL
          ENDIF

!     check some parameters

          IF( ISEC2(2).NE.NSMAX )THEN
            WRITE(NULERR,*) ' RESOLUTION OF MODEL ',NSMAX
     &       ,' ,OF INITIAL DATA ',ISEC2(2)
            CALL ABOR1(' SPECFITGSM : DATA HAS INCORRECT RESOLUTION')
          ENDIF
          
          IF( LMESSP )THEN
            DO JB=1,NPRGPEW
              DO JA=1,NPRGPNS
                CALL SET2PE(ISND,JA,JB,0,0)
                ITAG=MTAGDISTSP+1
                IF( NPROC.GT.1 )THEN
                  CALL MPE_SEND(1,1,MINTET,NPRCIDS(ISND),
     &             ITAG,0,0,0,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' SPECFITGSM: ERROR IN MPE_SEND')
                  ENDIF
                ENDIF
              ENDDO
            ENDDO
          ENDIF

!     copy field (and reorder)

          II=0
          DO JM=0,NSMAX
            IPROCA = NPROCM(JM)
            DO JN=JM,NSMAX
              IDIST=NDIM0G(JM)+(JN-JM)*2
              II=II+1
              ZFLD(IDIST)=ZSHBUF(II)
              IDIST=IDIST+1
              II=II+1
              IF(JM.NE.0) THEN
                ZFLD(IDIST)=ZSHBUF(II)
              ELSE
                ZFLD(IDIST)=0.0
              ENDIF
            ENDDO
          ENDDO

!     send spectral field to processors

          IBSET=NBSETSP
          DO JA=1,NPRGPNS
            ILENSH = NPOSSP(JA+1)-NPOSSP(JA)
            IF( ILENSH.GT.0 )THEN
              CALL SET2PE(ISND,JA,IBSET,0,0)
              ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+ISND
              IF( NPROC.GT.1 )THEN
                CALL MPE_SEND(ZFLD(NPOSSP(JA)),ILENSH,MREALT,
     &           NPRCIDS(ISND),ITAG,0,0,0,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' SUSPECG : ERROR IN MPE_SEND (ZFLD)')
                ENDIF
              ENDIF
            ENDIF 
          ENDDO        
          
        ENDIF
        
        IF( LMESSP )THEN
          IF( NPROC.GT.1 )THEN
            ILENSH=1
            IRCV=1
            ITAG=MTAGDISTSP+1
            CALL MPE_RECV(1,ILENSH,MINTET,NPRCIDS(IRCV),
     &       ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
            IF (IERR.LT.0 .OR. ILRECV.NE.ILENSH ) THEN
              CALL ABOR1(' SPECFITGSM: ERROR IN MPE_RECV (IFLD)')
            ENDIF
          ENDIF
        ENDIF
        
        IPARAM=NGRBZ
        ILEVEL=1
        IBSET =NBSETSP
        ILOCLV=1
        
        IF( IBSET.EQ.MYSETB )THEN
          
          IF( NSPEC2.GT.0 )THEN
            IRCV=1
            ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
            IF( NPROC.GT.1 )THEN
              CALL MPE_RECV(ZFLD,NSPEC2,MREALT,NPRCIDS(IRCV),ITAG,0,
     &         0,0,ILENSH,ISENDER,ITAGR,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' SPECFITGSM : ERROR IN MPE_RECV (ZFLD)')
              ENDIF
              IF( ILENSH.NE.NSPEC2 )THEN
                CALL ABOR1('SPECFITGSM: INVALID RECEIVE MESSAGE LENGTH')
              ENDIF
            ENDIF
          ENDIF
          
          IF( IPARAM.EQ.NGRBZ )THEN
            DO J=1,NSPEC2
              ZSPOR(J)=ZFLD(J)
            ENDDO

            ZFISO(:)=0.0
            CALL SPEREESM(1,1,ZFLD,ZFISO)

            IF( .NOT.LMESSP )THEN
              DO JGL=1,NDGL
                ZFISO(0+NSTAGP(JGL)) = ZFISO(NLOEN(JGL)+NSTAGP(JGL))
                ZFISO(NLOEN(JGL)+1+NSTAGP(JGL)) = ZFISO(1+NSTAGP(JGL))
                ZFISO(NLOEN(JGL)+2+NSTAGP(JGL)) = ZFISO(2+NSTAGP(JGL))
              ENDDO
            ENDIF
          ENDIF
          
          IF( LMESSP )THEN
            IF( NPROC.GT.1 )THEN
              CALL MPE_BARRIER(IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1(' SPECFITGSM: ERROR IN MPE_BARRIER')
              ENDIF
            ENDIF
          ENDIF
          
        ENDIF
      
        IF( MYPROC.EQ.1 ) THEN
          CALL PBCLOSE(INSPOROG,IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULERR,'(A,I2)')
     &       'SPECFITGSM: PROBLEM IN PBCLOSE sporog, IRET=',IRET
            CALL ABOR1('SPECFITGSM: PROBLEM IN PBCLOSE')
          ENDIF
        ENDIF

      ELSE
        ZSPOR(:)=ZSPORI(:)
      ENDIF

! Now determine which nodes will be responsible for performing output
! using a simple modulo function (always one)

      ISTROUT=1

      DO J=1,IGGMAX
        IGRIBIO(3,J) = MOD(J-1,ISTROUT)+1  
      ENDDO

! create global arrays, spectrally fit (and/or) adjust and write them out 

! Send my part of each of the grid point fields to the respective
! output processor


! first compute orog. differences
      
      IF( .NOT. LLSPOR ) THEN
        ZFISO(:)=ZFISI(:)
      ENDIF


      ZDIFOUT(:)=0.0
      ZDIFINT(:)=0.0
      DO J=1,ILENGG
        ZDIFOUT(J)=ZFISO(J)-ZOROI(J)
        ZDIFINT(J)=ZFISI(J)-ZOROI(J)
      ENDDO

      IF (NPRINTLEV.GE.1) THEN

        ZDIFMAX=0.
        DO J=1,ILENGG
          ZDIFMAX=MAX(ZDIFMAX,ABS(ZFISO(J)-ZFISI(J)))
        ENDDO
        
        WRITE (NULOUT,FMT='(
     &   '' MAX. DIFFERENCE BETWEEN FITTED OUTPUT'',
     &   '' AND FITTED INTERPOLATED OROGRAPHIES :  '',
     &   F9.2, '' J/kg '')') ZDIFMAX
        WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     &   F9.2,'' J/kg '')') RFPCORR
        IF (ZDIFMAX.GT.RFPCORR) THEN
          WRITE (NULOUT,FMT='(
     &   '' TOO MUH DIFFERENCE >> '',
     &     ''INCREASE RFPCORR IN NAMELIST NAMFPC '')')
          CALL ABOR1('SPECFITGSM:')
        ENDIF
        
        ZDIFMAX=0.
        DO J=1,ILENGG
          ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIFOUT(J)))
        ENDDO
        WRITE (NULOUT,FMT='(
     &   '' MAX. DIFFERENCE BETWEEN FITTED OUTPUT'',
     &   '' AND UNFITTED INTERPOLATED OROGRAPHIES :  '',
     &   F9.2, '' J/kg '')') ZDIFMAX
        WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     &   F9.2,'' J/kg '')') RFPCORR
        IF (ZDIFMAX.GT.RFPCORR) THEN
          WRITE (NULOUT,FMT='(
     &     '' TOO MUCH DIFFERENCE >> '',
     &   ''INCREASE RFPCORR IN NAMELIST NAMFPC '')')
          CALL ABOR1('SPECFITGSM:')
        ENDIF
        
        ZDIFMAX=0.
        DO J=1,ILENGG
          ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIFINT(J)))
        ENDDO
        WRITE (NULOUT,FMT='(
     &   '' MAX. DIFFERENCE BETWEEN FITTED'',
     &   '' AND UNFITTED INTERPOLATED OROGRAPHIES :  '',
     &   F9.2, '' J/kg '')') ZDIFMAX
        WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     &   F9.2,'' J/kg '')') RFPCORR
        
        IF (ZDIFMAX.GT.RFPCORR) THEN
          WRITE (NULOUT,FMT='(
     &     '' TOO MUCH DIFFERENCE >> '',
     &     ''INCREASE RFPCORR IN NAMELIST NAMFPC '')')
          CALL ABOR1('SPECFITGSM:')
        ENDIF

      ENDIF

      ALLOCATE(ZP(NBDYSZ,NFLEVG))
      ALLOCATE(ZQS(NBDYSZ))
      ZQS(:)=0.0
      ZP(:,:)=1.0

      IF( .NOT.LMESSP ) THEN
        IND=0
        ALLOCATE(ZPRESH(NDLON,0:NFLEVG))
        ALLOCATE(ZPRESF(NDLON,NFLEVG))
        ZPRESH(:,:)=0.0
        ZPRESF(:,:)=0.0
        DO JGL=1,NDGL
          DO JL=1,NLOEN(JGL)
            ZPRESH(JL,NFLEVG)=ZSP(JL+NSTAGP(JGL))
          ENDDO
          CALL GPPRE(NDLON,1,NLOEN(JGL),NFLEVG,VAH,VBH,ZPRESH,ZPRESF)
          DO JLEV=1,NFLEVG
            DO JLON=1,NLOEN(JGL)
              ZP(JLON+NSTAGP(JGL),JLEV)=ZPRESF(JLON,JLEV)
            ENDDO
            ZP(0+NSTAGP(JGL),JLEV) = ZP(NLOEN(JGL)+NSTAGP(JGL),JLEV)
            ZP(NLOEN(JGL)+1+NSTAGP(JGL),JLEV) = ZP(1+NSTAGP(JGL),JLEV)
            ZP(NLOEN(JGL)+2+NSTAGP(JGL),JLEV) = ZP(2+NSTAGP(JGL),JLEV)
          ENDDO    
        ENDDO
      ELSE
        ALLOCATE(ZPRESH(NPROMA,0:NFLEVG))
        ALLOCATE(ZPRESF(NPROMA,NFLEVG))
        ZPRESH(:,:)=0.0
        ZPRESF(:,:)=0.0
        DO JSTGLO=1,ILENGG,NPROMA
          IST = 1
          IEND=MIN(NPROMA,ILENGG-JSTGLO+1)
          DO J=IST,IEND
            ZPRESH(J,NFLEVG)=ZSP(JSTGLO+J-1)
          ENDDO
          
          CALL GPPRE(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRESH,ZPRESF)
          DO JLEV=1,NFLEVG
            DO J=IST,IEND
              ZP(JSTGLO+J-1,JLEV)=ZPRESF(J,JLEV)
            ENDDO
          ENDDO
        ENDDO
      ENDIF

      DEALLOCATE(ZPRESF)
      DEALLOCATE(ZPRESH)

      DO JF=1,IGGMAX
        
        IGRIBCD = IGRIBIO(1,JF)
        ILEVEL  = IGRIBIO(2,JF)

        IF( IGRIBIO(5,JF).NE.1 ) THEN

          LLSFC=.TRUE.
          IF( IGRIBCD.EQ.NGRBQ ) THEN
            DO J=1,ILENGG
!     Compute saturation humidity at level ILEVEL
              ZQS(J)=FOEEWMCU(ZT(J,ILEVEL))/ZP(J,ILEVEL)
              ZQS(J)=MIN(0.5,ZQS(J))
              ZCOR=1./(1.-RETV  *ZQS(J))
              ZQS(J)=ZQS(J)*ZCOR
              
              ZREEL(J)=MIN(ZQS(J),ZQ(J,ILEVEL))
              ZREEL(J)=MAX(0.,ZREEL(J))
            ENDDO
            LLSFC=.FALSE.
          ELSEIF( IGRIBCD.EQ.NGRBCLWC )THEN
! make sure CLWC is a above 0.
            DO J=1,ILENGG
              ZREEL(J)=MAX(0.,ZQL(J,ILEVEL))
            ENDDO
            LLSFC=.FALSE.
          ELSEIF( IGRIBCD.EQ.NGRBCIWC )THEN
! make sure CIWC is a above 0.
            DO J=1,ILENGG
              ZREEL(J)=MAX(0.,ZQI(J,ILEVEL))
            ENDDO
            LLSFC=.FALSE.
          ELSEIF( IGRIBCD.EQ.NGRBCC   )THEN
! make sure CC is a above 0. and below 1.
            DO J=1,ILENGG
              ZREEL(J)=MAX(0.,ZA(J,ILEVEL))
              ZREEL(J)=MIN(1.,ZREEL(J))
            ENDDO
            LLSFC=.FALSE.
          ELSEIF( IGRIBCD.EQ.NGRBO3   )THEN
            DO J=1,ILENGG   
              ZREEL(J)=ZO3(J,ILEVEL)
            ENDDO
            LLSFC=.FALSE.
          ELSEIF( IGRIBCD.EQ.NGRBCHAR   )THEN
            DO J=1,ILENGG   
              ZREEL(J)=ZCH(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBZ )THEN
            DO J=1,ILENGG     
              ZREEL(J)=ZOROI(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSTL1 )THEN
            DO J=1,ILENGG              
              ZREEL(J)=ZST(J,1)+ZDTSGDZ*ZDIFOUT(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSTL2 )THEN
            DO J=1,ILENGG              
              ZREEL(J)=ZST(J,2)+ZDTSGDZ*ZDIFOUT(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSTL3 )THEN
            DO J=1,ILENGG              
              ZREEL(J)=ZST(J,3)+ZDTSGDZ*ZDIFOUT(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSTL4 )THEN
            DO J=1,ILENGG              
              ZREEL(J)=ZST(J,4)+ZDTSGDZ*ZDIFOUT(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSWL1 )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZSW(J,1)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSWL2 )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZSW(J,2)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSWL3 )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZSW(J,3)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSWL4 )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZSW(J,4)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSD )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZSNOW(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSRC )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZSRC(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSKT )THEN
            DO J=1,ILENGG         
              ZREEL(J)=ZSKT(J)+ZDTSGDZ*ZDIFOUT(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBASQ )THEN
!     Correct 0 < apparent surface humidity < saturation humidity

            DO J=1,ILENGG     
!     Compute saturation humidity ZQS at the surface
              ZQS(J)=FOEEWMCU(ZSKT(J))/ZSP(J)
              ZQS(J)=MIN(0.5,ZQS(J))
              ZCOR=1./(1.-RETV  *ZQS(J))
              ZQS(J)=ZQS(J)*ZCOR

              IF( LASQ ) THEN
                ZASQ(J)=ZQS(J)*0.8
              ENDIF

              ZREEL(J)=MIN(ZQS(J),ZASQ(J))
              ZREEL(J)=MAX(0.,ZREEL(J))
            ENDDO
! climate fields
          ELSEIF( IGRIBCD.EQ.NGRBLSM )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZLSM(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBAL )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZAL(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBVEG )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZVEG(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSR )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZSR(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBLSRH )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZLSRH(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSDOR )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZSDOR(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBISOR )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZISOR(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBANOR )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZANOR(J)
            ENDDO
          ELSEIF( IGRIBCD.EQ.NGRBSLOR )THEN
            DO J=1,ILENGG
              ZREEL(J)=ZSLOR(J)
            ENDDO
!          ELSEIF( IGRIBCD.EQ.NGRBVSO )THEN
!            DO J=1,ILENGG
!              ZREEL(J)=ZVSO(J)
!            ENDDO
          ENDIF
!   reorder into field format 

          IF( .NOT.LMESSP ) THEN
            ZREAL(:)=0.0
            IND = NLOEN(1)
            DO JGL=1,NDGL
              DO JL=1,NLOEN(JGL)
                ZREAL(IND+JL)=ZREEL(JL+NSTAGP(JGL))
              ENDDO
              IND=IND+NLOEN(JGL)
            ENDDO
            ZREEL(:)=ZREAL(:)
          ENDIF

! apply scaling

          IF    (IGRIBCD.EQ.NGRBSWL1) THEN
            ZSCALE= 1.0E-3
          ELSEIF(IGRIBCD.EQ.NGRBSD  ) THEN
            ZSCALE= 1.0E-3
          ELSEIF(IGRIBCD.EQ.NGRBSWL2) THEN
            ZSCALE= 1.0E-3*ZD1/ZD2
          ELSEIF(IGRIBCD.EQ.NGRBSR  ) THEN
            ZSCALE= 1./RG
          ELSEIF(IGRIBCD.EQ.NGRBSWL3) THEN
            ZSCALE= 1.0E-3*ZD1/ZD3
          ELSEIF(IGRIBCD.EQ.NGRBSRC ) THEN
            ZSCALE= 1.0E-3
          ELSEIF(IGRIBCD.EQ.NGRBSWL4) THEN
            ZSCALE= 1.0E-3*ZD1/ZD4
          ELSEIF(IGRIBCD.EQ.NGRBSDOR) THEN
            ZSCALE= 1./RG
          ELSE
            ZSCALE=1.0
          ENDIF

          DO J=1,ILENGG
            ZREEL(J)=ZREEL(J)*ZSCALE
          ENDDO
          
          CALL OSNDGPF(ZREEL,IGRIBCD,ILEVEL,IGRIBIO(3,JF))

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

          IF( IGRIBIO(3,JF).EQ.MYPROC ) THEN

            CALL ORCVGPF(ZBUF,ZREEL,IGRIBCD,ILEVEL)

!*       5.3   WRITE FIELDS

            IF( LLSFC ) THEN
              CALL MODNSEC(IGRIBCD,0,'GG','SFC',ZBUF)
            ELSE
              CALL MODNSEC(IGRIBCD,ILEVEL,'GG','ML',ZBUF)
            ENDIF
            CALL GRIBEX(NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,
     &                  ZBUF,ILENG2,IGRIG,ILENG2,IWORD,'C',IERR)
        
            IF (IERR.GT.0) THEN
              WRITE(NULERR,'(A,I3)')
     &         ' RETURN CODE FOR GRIBEX ',IERR
              CALL ABOR1('SPECFITGSM: error coding grib')
            ENDIF
        
            IF( LLSFC ) THEN
              CALL PBWRITE(IOUTGG,IGRIG,IWORD*NINTLEN,IRET)
            ELSE
              CALL PBWRITE(IOUTUA,IGRIG,IWORD*NINTLEN,IRET)
            ENDIF
          ENDIF
          
        ELSE

!     deal with spectral arrays

          IF( IGRIBCD.EQ.NGRBU )THEN
! sufficient as u and v on each processor 
! for simplicity unnecessary second call of uvspe
            ZVOR(:)=0.0
            ZDIV(:)=0.0
            CALL UVSPESM(ZVOR,ZDIV,ZU(1,ILEVEL),ZV(1,ILEVEL),1,1,1)
            ZSPECG(1:NSPEC2)=ZVOR(:)
            IGRIBCD=NGRBVO
          ELSEIF( IGRIBCD.EQ.NGRBV )THEN
            ZVOR(:)=0.0
            ZDIV(:)=0.0
            CALL UVSPESM(ZVOR,ZDIV,ZU(1,ILEVEL),ZV(1,ILEVEL),1,1,1)
            ZSPECG(1:NSPEC2)=ZDIV(:)
            IGRIBCD=NGRBD
          ELSEIF( IGRIBCD.EQ.NGRBT )THEN
            ZSPECG(1:NSPEC2)=ZSHT(:,ILEVEL)
          ELSEIF( IGRIBCD.EQ.NGRBSP )THEN
            IF( NLOSP.EQ.0 ) THEN
              IGRIBCD=NGRBLNSP
            ENDIF
            ZSPECG(1:NSPEC2)=ZSHSP(:)
          ELSEIF( IGRIBCD.EQ.NGRBZ )THEN
            ZSPECG(1:NSPEC2)=ZSPOR(:)
          ELSEIF( IGRIBCD.EQ.NGRBQ )THEN
            ZSPECG(1:NSPEC2)=ZSHQ(:,ILEVEL)
          ELSEIF( IGRIBCD.EQ.NGRBCLWC )THEN
            ZSPECG(1:NSPEC2)=ZSHQL(J,ILEVEL)
          ELSEIF( IGRIBCD.EQ.NGRBCIWC )THEN
            ZSPECG(1:NSPEC2)=ZSHQI(J,ILEVEL)
          ELSEIF( IGRIBCD.EQ.NGRBCC   )THEN
            ZSPECG(1:NSPEC2)=ZSHQA(J,ILEVEL)
          ENDIF

!     Send data 

          IF( NSPEC2.GT.0 .AND. NPROC.GT.1 )THEN
            ISND = IGRIBIO(3,JF)
            ITAG = MTAGDISTSP+(IGRIBCD*NFLEVG+ILEVEL)*NPROC+MYPROC
            CALL MPE_SEND(ZSPECG,NSPEC2,MREALT,NPRCIDS(ISND),
     &                    ITAG,0,0,0,IERR)
            IF( IERR.LT.0 )THEN
              CALL ABOR1(' SPECFITGSM : SH ERROR IN MPE_SEND')
            ENDIF
          ENDIF

! For those spectral fields my processor is assigned to output,
! gather the field from the required processors, and then output.

          IF( IGRIBIO(3,JF).EQ.MYPROC )THEN
            IBSET   = NBSETLEV(ILEVEL)

!      receive spectral field

            DO JA=1,NPRGPNS
              ILENSH = NPOSSP(JA+1)-NPOSSP(JA)
              IF( ILENSH.GT.0 .AND. NPROC.GT.1 )THEN
                CALL SET2PE(IRCV,JA,IBSET,0,0)
                ITAG = MTAGDISTSP+(IGRIBCD*NFLEVG+ILEVEL)*NPROC+IRCV
                CALL MPE_RECV(ZSPECG(NPOSSP(JA)),ILENSH,MREALT,
     &                        NPRCIDS(IRCV),ITAG,0,0,
     &                        0,ILENR,ISENDER,ITAGR,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' SPECFITGSM : SH ERROR IN MPE_RECV')
                ENDIF
              ENDIF
            ENDDO
!     reorder spectral field into required grib format
   
            DO J=1,NSPEC2G
              ZFPDAT(J) = 0.
            ENDDO
            II = 0
            DO JM=0,NSMAX
              IPROCA = NPROCM(JM)
              DO JN=JM,NSMAX
                ISP = NDIM0G(JM)+(JN-JM)*2
                II = II+1
                ZFPDAT(II) = ZSPECG(ISP)
                ISP = ISP+1
                II = II+1
                IF(JM.GT.0) THEN
                  ZFPDAT(II) = ZSPECG(ISP)
                ELSE
                  ZFPDAT(II) = 0.
                ENDIF
              ENDDO
            ENDDO
!     write output grib

            CALL MODNSEC(IGRIBCD,ILEVEL,'SH','ML',ZFPDAT)
            CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,
     &         ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)
            IF (IERR.GT.0) THEN
              WRITE(NULERR,'(A,I3)')
     &         ' RETURN CODE FOR GRIBEX ',IERR
              CALL ABOR1('SPECFITGSM: error coding sh grib')
            ENDIF
          
            CALL PBWRITE(IOUTSH,IGRIB,IWORD*NINTLEN,IRET)

          ENDIF
        ENDIF

! Before going around again and sending more fields lets wait till
! all the processors are ready, in particular those that had to do
! output

        IF( NPROC.GT.1 )THEN
          CALL MPE_BARRIER(IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' SPECFITGSM: GGU ERROR IN MPE_BARRIER')
          ENDIF
        ENDIF

!     End Loop over all fields
        
      ENDDO
      
      DEALLOCATE(IGRIBIO)
      DEALLOCATE(ZU)
      DEALLOCATE(ZV)
      DEALLOCATE(ZT)
      DEALLOCATE(ZSP)
      IF( LGPQ.OR.LSPQ ) THEN
        DEALLOCATE(ZQ)
        IF( LSPQ ) DEALLOCATE(ZSHQ)
      ENDIF
      IF( LGPO3 ) THEN     
        DEALLOCATE(ZO3)
      ENDIF
      IF( LGPI.OR.LSPI ) THEN     
        DEALLOCATE(ZQI)
        IF( LSPI ) DEALLOCATE(ZSHQI)
      ENDIF
      IF( LGPL.OR.LSPL ) THEN     
        DEALLOCATE(ZQL)
        IF( LSPL ) DEALLOCATE(ZSHQL)
      ENDIF
      IF( LGPA.OR.LSPA ) THEN     
        DEALLOCATE(ZA)
        IF( LSPA ) DEALLOCATE(ZSHQA)
      ENDIF
      IF(LWCOU.AND.LWCOU2W) THEN
        DEALLOCATE(ZCH)
      ENDIF
      DEALLOCATE(ZOROI)
      DEALLOCATE(ZST)
      DEALLOCATE(ZSW)
      DEALLOCATE(ZSNOW)
      DEALLOCATE(ZSRC)
      DEALLOCATE(ZSKT)
      DEALLOCATE(ZASQ)
      DEALLOCATE(ZLSM)
      DEALLOCATE(ZAL)
      DEALLOCATE(ZVEG)
      DEALLOCATE(ZSR)
      DEALLOCATE(ZLSRH)
      DEALLOCATE(ZSDOR)
      DEALLOCATE(ZANOR)
      DEALLOCATE(ZISOR)
      DEALLOCATE(ZSLOR)
      DEALLOCATE(ZREEL)
!      DEALLOCATE(ZVSO)
      DEALLOCATE(ZP)
      DEALLOCATE(ZQS)

      IF( MYPROC.EQ.1 ) THEN

!     spectral fields output

        CALL PBCLOSE(IOUTSH,IRET)
        IF(IRET.LT.0) THEN
          WRITE(NULERR,'(A,I2)')
     &     'SPECFITGSM: PROBLEM IN PBCLOSE SH, IRET=',IRET
          CALL ABOR1('SPECFITGSM:')
        ENDIF 
!     surface fields output
        CALL PBCLOSE(IOUTGG,IRET)
        IF(IRET.LT.0) THEN
          WRITE(NULERR,'(A,I2)')
     &     'SPECFITGSM: PROBLEM IN PBCLOSE GG, IRET=',IRET
          CALL ABOR1('SPECFITGSM:')
        ENDIF 
!     upper gridpoint fields output
        CALL PBCLOSE(IOUTUA,IRET)
        IF(IRET.LT.0) THEN
          WRITE(NULERR,'(A,I2)')
     &     'SPECFITGSM: PROBLEM IN PBCLOSE UA, IRET=',IRET
          CALL ABOR1('SPECFITGSM:')
        ENDIF

! CLEAN UP OF CURRENT DIRECTORY .....

        WRITE(CLCOMMAND,' (''/bin/rm '',A16,'' &'') ') CLFNIGG
        IRET=ISHELL(CLCOMMAND)
        WRITE(NULOUT,' ('' removed '',A16) ') CLFNIGG
        
      ENDIF

!     ---------------------------------------------------------------

      RETURN
      END SUBROUTINE SPECFITGSM
