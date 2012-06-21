SUBROUTINE WRMLFPL(CDCONF)

!**** *WRMLFPL*  - writes out the model level and sfc fields in GRIB
!                  lagged mode
!     Purpose.
!     --------
!     Write out the model level and sfc fields in GRIB

!**   Interface.
!     ----------
!        *CALL* *WRMLFP(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation
!        - spectral part would only work if input-resol = output resol
!          for vertical and horizontal resolution
!        - surface fields pp. without any fluxes ...

!     Externals.   MODMSEC - modify GRIB headers, output resolution
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Nils Wedi *ECMWF*

!     Modifications.
!     --------------
!       Original : 97-02-20 adapted from WRMLPPG,WRHFPG
!       R. El Khatib 98-10-05 calling sequence to extfpf
!        R. El Khatib : 99-03-09 Simplify fullpos control
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN
USE YOMMP    , ONLY : LSPLITOUT,MYPROC   ,NSTROUT  ,NFLDOUT
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NPROC    ,&
            &LFDBOP   ,LOBSC1   ,LMESSP
USE YOMCT3   , ONLY : NSTEP
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMDIM   , ONLY : NSPEC2   ,NFPAUXB  ,NFPPHYB  ,NFPDYNB
USE YOMDYN   , ONLY : TSTEP
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMOP    , ONLY : CFNGG    ,LINC     ,NFDBREF
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMVAR   , ONLY : LTWBGV   ,LTWCGL
USE YOMGRB   , ONLY : MSEC0    ,MSEC1    ,MSEC3    ,MSEC4    ,&
            &SSEC3    ,MSEC2GG  ,SSEC2    ,NLOCGRB  ,NTOTENS  ,&
            &NENSFNB  ,NJDIAG   ,NJITER   ,NGRBBV   ,NGRBZ    ,&
            &NGRBTCW  ,NGRBTCWV ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,&
            &NGRBCP   ,NGRBSF   ,NGRBMSL  ,NGRBSDOR ,NGRBTCC  ,&
            &NGRB10U  ,NGRB10V  ,NGRB2T   ,NGRB2D   ,NGRBSWL2 ,&
            &NGRBSR   ,NGRBE    ,NGRBSWL3 ,NGRBCCC  ,NGRBLCC  ,&
            &NGRBMCC  ,NGRBHCC  ,NGRBSRC  ,NGRBRO   ,NGRBTCO3 ,&
            &NGRBIEWS ,NGRBINSS ,NGRBISHF ,NGRBIE   ,NGRBSWL4 ,&
            &NGRBCSF  ,NGRBLSF  ,NGRBFAL  ,NGRBFSR  ,NGRBFLSR ,&
            &NGRB149  ,NGRB150  ,NGRB153  ,NGRB154  ,NGRB159  ,&
            &NGRB189  ,NGRB241  ,NGRB242  ,NGRB249
USE YOMCST   , ONLY : RDAY     ,RG
USE YOMAFN   , ONLY : MNAMPDS
USE YOMFPC   , ONLY : CFPFMT   ,MFPPHY   ,NFPPHY
USE YOMFPD   , ONLY : NLAT     ,NLON
USE YOMFPG   , ONLY : NFPMAX   ,NFPRGPL  ,NFPRGPG
USE YOMFPIOS , ONLY : NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NPCKFFPP ,&
            &NEXPBFPP ,NFPXFLD  ,LIOFPP
USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF  ,NSTAPFPB
USE YOMFP4   , ONLY : NPHYFPB
USE YOMFP4L  , ONLY : NDYNFPL  ,NAUXFPL  ,NGT0FPL  ,NGT03FPL
USE PTRFP4   , ONLY : NFLDFPP
USE YOMFPSC2 , ONLY : NFPROMAL


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISETVALFDB
INTEGER_M, EXTERNAL :: ISRCHEQ
INTEGER_M, EXTERNAL :: IWRITEFDB



!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPMAXFL

PARAMETER(JPMAXFL=10)

! full-pos namelists


CHARACTER*1 CDCONF
CHARACTER CLFNSH*210,CLFNRF*30,CLFANA*30,CLHER*30,CLR1*5,CLR2*4
CHARACTER CLR3*5
CHARACTER CLFBGV*30
CHARACTER CLFCGL*30
CHARACTER CLFNGG*30, CLFPFN2*30
CHARACTER CLASS*16,CLFLNAM*30
CHARACTER CLFGRA*30
CHARACTER CLFINC*30
CHARACTER CLFDEP*20
CHARACTER CLINC*4
CHARACTER CLBL0*8,CLDATA*1,CLSTEP*6,CLPAR*3,CLEVEL*4
CHARACTER CLDATE*8,CLTIME*2,CLENSFNB*3
CHARACTER CLSENSJ*1,CLSENSI*2
CHARACTER*1 CLMODE,CLP
CHARACTER*7 CLSHXTRA
CHARACTER*4 CLGGXTRA
CHARACTER*7 CLGGUXTRA
REAL_B :: ZREAL(NLON(1)*(NLAT(1)+2))
REAL_B :: ZBUF (NLON(1)*(NLAT(1)+2))
INTEGER_M :: IGRIG(NLAT(1)*NLON(1))
INTEGER_M :: ILMO(12)
INTEGER_M :: IBLO1(18),IDDR(30)

INTEGER_M,ALLOCATABLE  :: IFLDGB(:),IFLDPT(:)
INTEGER_M,ALLOCATABLE  :: IGRIBIOSH(:,:)
INTEGER_M,ALLOCATABLE  :: IGRIBIOGG(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBF, ICHUNKS, ICODE, ID1, IDAY, IDD, IEF,&
             &IEND, IERR, IF, IFIELDST, IFLD, IFLDOFF, &
             &IFLDOUT, IFLDSCH, IFNLEN, IGGMAX, IGRIBCD, &
             &IHOUR, IHOUR1, II, IINC, IJUMP, ILENF, ILENG, &
             &ILVMX, IM1, IMAXDYFLD, IMAXFLD, IMIN, IMM, &
             &INF, IPOS, IPT, ISEC, ISKIP, ISPA2L, ISPEC2, &
             &ISPEC2G, ISPECG, IST, ISTAT, ISTROUT, IUGG, &
             &IUNITGG, IWORD, IYYMMD, IYYYY, IYYYY1, J, &
             &JF, JFLD, JFLOOP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDYN, LLPAR, LLPHY, LLBV

!     LOCAL REAL SCALARS
REAL_B :: ZD1, ZD2, ZD3, ZD4, ZFPDAT, ZSCALE


#include "fcttim.h"

INTERFACE
#include "extgpf.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1.    PREPARATIONS.
!              --------------

IF( NFPCT0 <= 0 ) LSPLITOUT=.FALSE.

IF( LSPLITOUT )THEN
  ISTROUT = NSTROUT
  ISTROUT = MIN(NSTROUT,NPROC)
  IF( ISTROUT == 0 )THEN
    ISTROUT = NPROC
  ENDIF
ELSE
  ISTROUT=1
ENDIF
CLMODE = 'a'

ISEC  = NSTEP*TSTEP
IHOUR = ISEC/3600
IMIN  = (ISEC-IHOUR*3600)/60
IDAY  = IHOUR/24

ILVMX=0
IF (CDCONF == 'E') THEN
  CLP='P'
  ILVMX=100000
ELSEIF (CDCONF == 'U') THEN
  CLP='H'
  ILVMX=100000
ELSEIF (CDCONF == 'Y') THEN
  CLP='V'
  ILVMX=1000
ELSEIF (CDCONF == 'M') THEN
  CLP='T'
  ILVMX=1000
ELSEIF (CDCONF == 'Z') THEN
  CLP='S'
  ILVMX=1000
ENDIF

ISPECG=(NFPMAX(1)+1)*(NFPMAX(1)+2)/2
ISPEC2G = ISPECG*2
ISPEC2  = NSPEC2

ILENF =ISPECG*2
ILENG = NLON(1)*NLAT(1)

!     *  COMPUTE FIELD POINTERS

LLDYN=CDCONF == 'E'.OR.CDCONF == 'U'.OR.CDCONF == 'Y'.OR.&
      &CDCONF == 'M'.OR.CDCONF == 'Z'
LLPHY=CDCONF == 'I'

IMAXFLD=0
IF( CFPFMT == 'GAUSS' ) THEN
  IMAXFLD=NDYNFPL
ENDIF
IF( CFPFMT == 'MODEL' ) THEN
  IMAXFLD=NAUXFPL
ENDIF

ISPA2L=NGT0FPL-NGT03FPL

IF( CFPFMT == 'GAUSS' ) THEN
  IMAXDYFLD = NFPDYNB
ELSE
  IMAXDYFLD = NFPAUXB
ENDIF

IF (LLPHY.AND.(NFPPHY) > 0) THEN
  ALLOCATE(IFLDGB(NFPPHYB))
  ALLOCATE(IFLDPT(NFPPHYB))
  ALLOCATE(IGRIBIOGG(3,NFPPHYB))
ENDIF

!*       1.1   PREPARE FDB

IF(LFDBOP) THEN
  IF(NTOTENS > 0) THEN
    ISTAT = ISETVALFDB(NFDBREF,'stream','enfo')
    WRITE(CLENSFNB,'(I3.3)') NENSFNB
    ISTAT = ISETVALFDB(NFDBREF,'ensemble',CLENSFNB)
  ENDIF
  IF(NLOCGRB == 7) THEN
    ISTAT = ISETVALFDB(NFDBREF,'stream','sens')
    WRITE(CLSENSJ,'(I1.1)') NJDIAG
    WRITE(CLSENSI,'(I2.2)') NJITER
    ISTAT = ISETVALFDB(NFDBREF,'diagnostic',CLSENSJ)
    ISTAT = ISETVALFDB(NFDBREF,'iteration',CLSENSI)
  ENDIF
  IF(CTYPE == 'fg') THEN
    IDD    = NDD(NINDAT)
    IMM    = NMM(NINDAT)
    IYYYY  = NCCAA(NINDAT)
    IHOUR1 = MOD(IHOUR+NCTH(NSSSSS),24)
    IF(IHOUR+NCTH(NSSSSS) >= 24) THEN
      CALL UPDCAL(IDD,IMM,IYYYY,1,ID1,IM1,IYYYY1,ILMO,NULOUT)
    ELSE
      ID1    = IDD
      IM1    = IMM
      IYYYY1 = IYYYY
    ENDIF
    IYYMMD = ID1+100*IM1+10000*IYYYY1
    WRITE(CLDATE,'(I8.8)') IYYMMD
    ISTAT = ISETVALFDB(NFDBREF,'date',CLDATE)
    WRITE(CLTIME,'(I2.2)') IHOUR1
    ISTAT = ISETVALFDB(NFDBREF,'time',CLTIME)
  ENDIF
  WRITE(CLSTEP,'(I6.6)') IHOUR
  ISTAT = ISETVALFDB(NFDBREF,'step',CLSTEP)
ENDIF

!      -----------------------------------------------------------

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------


IF ( LLPHY.AND..NOT.(LTWBGV.OR.LTWCGL).AND.&
    &(LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.&
      &NCONF == 151.OR.NCONF == 131.OR.NCONF == 101 ) THEN

  IF(LFDBOP) THEN
    ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
    ISTAT = ISETVALFDB(NFDBREF,'levt','s')
  ENDIF


!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT


  IPT     = 0
  IGGMAX=0
  IMAXFLD=NPHYFPB
  LLBV=.FALSE.
! extra case needed for fluxes here , assumed IMAXFLD=NPHYFPB
  DO JFLD=1,IMAXFLD

    IFLD=NFLDFPP(JFLD)

    LLPAR=NPHYFPB > 0.AND.JFLD > 0.AND.JFLD <= NPHYFPB

    IF( LLPAR ) THEN
      ICODE = MNAMPDS(IFLD)
      IPOS  = ISRCHEQ(NFPPHY,MFPPHY,1,ICODE)
      IF( IPOS <= NFPPHY ) THEN
        IGGMAX = IGGMAX+1
        IGRIBIOGG(1,IGGMAX) = ICODE
        IGRIBIOGG(3,IGGMAX) = 1
! writing out only if one of the following
        IF((ICODE == NGRBTCC ).OR.(ICODE == NGRB10U ).OR.&
         &(ICODE == NGRB10V ).OR.(ICODE == NGRB2T  ).OR.&
         &(ICODE == NGRB2D  ).OR.(ICODE == NGRBCCC ).OR.&
         &(ICODE == NGRBLCC ).OR.(ICODE == NGRBMCC ).OR.&
         &(ICODE == NGRBHCC ).OR.&
         &(ICODE == NGRBIEWS).OR.(ICODE == NGRBINSS).OR.&
         &(ICODE == NGRBISHF).OR.(ICODE == NGRBIE  ).OR.&
         &(ICODE == NGRBFAL ).OR.&
         &(ICODE == NGRBMSL ).OR.(ICODE == NGRBFSR ).OR.&
         &(ICODE == NGRBFLSR).OR.(ICODE == NGRBTCW ).OR.&
         &(ICODE == NGRBTCWV).OR.(ICODE == NGRBTCO3).OR.&
         &(ICODE == NGRB149).OR.(ICODE == NGRB150).OR.&
         &(ICODE == NGRB153).OR.(ICODE == NGRB154).OR.&
         &(ICODE == NGRB159).OR.(ICODE == 194).OR.&
         &(ICODE == NGRB241).OR.(ICODE == NGRB242).OR.&
         &(ICODE == NGRB249).OR.(ICODE == NGRB189).OR.&
         &(ICODE <= 119)) THEN
          IGRIBIOGG(3,IGGMAX) = 0
        ENDIF
        IF(ICODE == NGRBBV ) LLBV=.TRUE.

        IFLDPT(IGGMAX) = JFLD
        IFLDGB(IGGMAX) = ICODE
      ELSE
        WRITE(NULOUT,'(A,I3.3)')&
         &' FIELD IN BUFFER BUT PP NOT REQUESTED ...',ICODE           
      ENDIF
    ENDIF

  ENDDO

! Now determine which nodes will be responsible for performing output
! using a simple modulo function

  DO J=1,IGGMAX
    IGRIBIOGG(2,J) = MOD(J-1,ISTROUT)+1
  ENDDO

  IJUMP = MIN(NFPRGPL,NFPROMAL)

  IF(.NOT.LFDBOP .AND. IGGMAX > 0 ) THEN
    CLFNGG = ' '
    CLR1 = CFNGG(1:5)
    CLR2 = CFNGG(6:9)
    CLR3 = 'ICMFP'
    IF (LINC) THEN
      IINC = NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
    ELSE
      IINC = NSTEP
    ENDIF
    IF (NSTEP < 0) THEN
      IF( NFPCT0 <= 0 ) THEN
        WRITE(CLFNGG,'(A5,A4,I5.4)') CLR3,CLR2,NSTEP
      ELSE
        WRITE(CLFNGG,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
      ENDIF
    ELSE
      IF( NFPCT0 <= 0 ) THEN
        WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR3,CLR2,IINC
      ELSE
        WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
      ENDIF
    ENDIF
    IF( .NOT.LSPLITOUT .AND. MYPROC == 1 )THEN
      IF( NFPCT0 <= 0 ) THEN
        CALL PBOPEN(IUNITGG,CLFNGG,CLMODE,IERR)
        IF( IERR /= 0 )THEN
          WRITE(NULERR,'(2A,I6)')&
           &' WRMLFP: GG ERROR ON PBOPEN.1 CALL ',CLFNGG,IERR
          CALL ABOR1(' WRMLFP: GG ERROR ON PBOPEN.1 CALL')
        ENDIF
      ELSE
        CALL PBOPEN(IUGG,CLFNGG,CLMODE,IERR)
        IF( IERR /= 0 )THEN
          WRITE(NULERR,'(2A,I6)')&
           &' WRMLFP: GG ERROR ON PBOPEN.1 CALL ',CLFNGG,IERR
          CALL ABOR1(' WRMLFP: GG ERROR ON PBOPEN.1 CALL')
        ENDIF
      ENDIF
    ENDIF
  ENDIF

  IF( LSPLITOUT )THEN
    IF( NFLDOUT == 0 )THEN
      IFLDOUT = IGGMAX
    ELSE
      IFLDOUT = MIN(NFLDOUT,IGGMAX)
    ENDIF
    IF( NPROC == 1 )THEN
      IFLDOUT = 1
    ENDIF
  ELSE
    IFLDOUT = 1
  ENDIF
  IFLDOUT=MAX(IFLDOUT,1)

  IFIELDST = IPT
  IFLDSCH  = NFPXFLD
  ICHUNKS  = (IFIELDST-1)/IFLDSCH+1

  DO JFLOOP=1,IGGMAX,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

    DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)
      IGRIBCD = IGRIBIOGG(1,JF)
      IF( IGRIBIOGG(3,JF) /= 1 ) THEN
        IF(LMESSP) THEN
          II=0
          DO IST=1,NFPRGPL,IJUMP
            IEND  = MIN(IST+IJUMP-1,NFPRGPL)
            ISKIP = IEND-IST+1
            DO J=IST,IEND
              ZREAL(J) = GPFPBUF(II*IJUMP+(IFLDPT(JF)-1)*ISKIP+J-IST+1)
            ENDDO
            II = II+NFPPHYB
          ENDDO
        ELSE
          IBF = JF
          IEF = JF
          INF = 1
          IST = 0

          IFLDOFF=0
          CALL EXTFPF(INF,INF,NFPPHYB,NIOFPP,NIOBFFPP,NBLIOFPP,&
           &LIOFPP,GPFPBUF,NLENPFPBL,NSTAPFPB,IBF,&
           &NPCKFFPP,NEXPBFPP,ZREAL,NFPRGPG,INF,IFLDOFF)
        ENDIF

!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

        ZD1 = 0.07_JPRB
        ZD2 = 0.21_JPRB
        ZD3 = 0.72_JPRB
        ZD4 = 1.89_JPRB
        IF = JF
        IF    (IFLDGB(IF) == NGRBSWL1 ) THEN
          ZSCALE = 1.0E-3_JPRB
        ELSEIF(IFLDGB(IF) == NGRBSD  ) THEN
          ZSCALE = 1.0E-3_JPRB
        ELSEIF(IFLDGB(IF) == NGRBLSP ) THEN
          ZSCALE = 1.0E-3_JPRB
        ELSEIF(IFLDGB(IF) == NGRBCP  ) THEN
          ZSCALE = 1.0E-3_JPRB
        ELSEIF(IFLDGB(IF) == NGRBSF  ) THEN
          ZSCALE = 1.0E-3_JPRB
        ELSEIF(IFLDGB(IF) == NGRBSWL2) THEN
          ZSCALE = 1.0E-3_JPRB*ZD1/ZD2
        ELSEIF(IFLDGB(IF) == NGRBSR  ) THEN
          ZSCALE = _ONE_/RG
        ELSEIF(IFLDGB(IF) == NGRBE   ) THEN
          ZSCALE = 1.0E-3_JPRB
        ELSEIF(IFLDGB(IF) == NGRBSWL3) THEN
          ZSCALE = 1.0E-3_JPRB*ZD1/ZD3
        ELSEIF(IFLDGB(IF) == NGRBSRC ) THEN
          ZSCALE = 1.0E-3_JPRB
        ELSEIF(IFLDGB(IF) == NGRBRO  ) THEN
          ZSCALE = 1.0E-3_JPRB
        ELSEIF(IFLDGB(IF) == NGRBSWL4) THEN
          ZSCALE = 1.0E-3_JPRB*ZD1/ZD4
        ELSEIF(IFLDGB(IF) == NGRBCSF ) THEN
          ZSCALE = 1.0E-3_JPRB
        ELSEIF(IFLDGB(IF) == NGRBLSF ) THEN
          ZSCALE = 1.0E-3_JPRB
        ELSEIF(IFLDGB(IF) == NGRBFSR ) THEN
          ZSCALE = _ONE_/RG
        ELSEIF(IFLDGB(IF) == NGRBSDOR) THEN
          ZSCALE = _ONE_/RG
        ELSE
          ZSCALE = _ONE_
        ENDIF
        IF(ZSCALE /= _ONE_) THEN
          DO J=1,NFPRGPL
            ZREAL(J) = ZREAL(J)*ZSCALE
          ENDDO
        ENDIF

        CALL OSNDGPFFP(ZREAL,IGRIBCD,0,IGRIBIOGG(2,JF))

      ENDIF

    ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

    DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)

      IF( IGRIBIOGG(2,JF) == MYPROC )THEN

        IGRIBCD = IGRIBIOGG(1,JF)
        IF( IGRIBIOGG(3,JF) /= 1 ) THEN

          IF(.NOT.LFDBOP) THEN
            IF( LSPLITOUT )THEN
              IFNLEN=INDEX(CLFNGG,' ')-1
              WRITE(CLGGXTRA,'(A,I3.3)') '.',IGRIBCD
              CLFLNAM=CLFNGG(1:IFNLEN)//CLGGXTRA
              CALL PBOPEN(IUGG,CLFLNAM,CLMODE,IERR)
              IF( IERR /= 0 )THEN
                WRITE(NULERR,'(2A,I6)')&
                 &' WRMLFP: GG ERROR ON PBOPEN.2 CALL ',CLFNGG,IERR
                CALL ABOR1(' WRMLFP: GG ERROR ON PBOPEN.2 CALL')
              ENDIF
            ENDIF
          ENDIF

          CALL ORCVGPFFP(ZBUF,ZREAL,IGRIBCD,0)

!*       4.3   WRITE SURFACE FIELDS

          CALL MODMSEC(IGRIBCD,0,'GG','SFC',ZFPDAT)
          CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,MSEC4,&
           &ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

          IF (IERR > 0) THEN
            WRITE(NULERR,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
            CALL ABOR1(' PB IN WRMLFP (GRIBEX) ')
          ENDIF

          IF(LFDBOP) THEN
            WRITE(CLPAR,'(I3.3)') MSEC1(6)
            ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
            WRITE(CLEVEL,'(I4.4)') 0
            ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
            ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
            IF(ISTAT /= 0) THEN
              WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
              CALL ABOR1('WRMLFP 4.3')
            ENDIF
          ELSE
            IF( NFPCT0 <= 0 ) THEN
!     skip writing of orography here
              IF( IGRIBCD /= NGRBZ ) THEN
                CALL PBWRITE(IUNITGG,IGRIG,IWORD*NINTLEN,IERR)
              ENDIF
            ELSE
              CALL PBWRITE(IUGG,IGRIG,IWORD*NINTLEN,IERR)
            ENDIF
            IF( IERR < 0 )THEN
              CALL ABOR1(' WRMLFP: GG ERROR ON PBWRITE CALL')
            ENDIF
            IF( LSPLITOUT )THEN
              CALL PBCLOSE(IUGG,IERR)
              IF( IERR /= 0 )THEN
                CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE.1 CALL')
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

    IF( NPROC > 1 )THEN
      CALL MPE_BARRIER(IERR)
      IF( IERR /= 0 )THEN
        CALL ABOR1(' WRMLFP: GG ERROR IN MPE_BARRIER')
      ENDIF
    ENDIF

  ENDDO

  IF(LLBV) CALL WRBUDG

  IF( .NOT. LFDBOP ) THEN
    IF( .NOT.LSPLITOUT .AND. MYPROC == 1.AND. IGGMAX > 0 )THEN
      IF( NFPCT0 <= 0 ) THEN
        CALL PBCLOSE(IUNITGG,IERR)
        IF( IERR /= 0 )THEN
          CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE.2 CALL')
        ENDIF
      ELSE
        CALL PBCLOSE(IUGG,IERR)
        IF( IERR /= 0 )THEN
          CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE.2 CALL')
        ENDIF
      ENDIF
    ENDIF
  ENDIF

ENDIF

!     ---------------------------------------------------------------

IF (LLPHY.AND.(NFPPHY) > 0) THEN
  DEALLOCATE(IFLDGB)
  DEALLOCATE(IFLDPT)
  DEALLOCATE(IGRIBIOGG)
ENDIF

RETURN
END SUBROUTINE WRMLFPL


