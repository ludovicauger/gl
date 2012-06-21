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
!        M.Hamrud  : 98-08-10 Internal int. from low to high resolution
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!        E.Holm    : 98-11-06 Ozone included in internal interpolation
!    R. El Khatib : 99-12-28 remove poles rows
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN
USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,&
            &NDLON    ,NFLEVG   ,NPROMA   ,NFGPUA   ,LGPUA    ,&
            &LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
            &LGPQIN   ,LCLDPIN
USE YOMLUN   , ONLY : NULOUT   ,NINIGG   ,NULERR
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRINTLEV,&
            &LFPART2  ,LMESSP
USE YOMCT3   , ONLY : LGPQINSP
USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NSTAGP   ,NHTYP    ,&
            &NGPTOT   ,NGPTOTG  ,NGPTOTMX ,NBDYSZ
USE YOMGRB   , ONLY : NGRBQ    ,NGRBO3   ,NGRBCLWC ,NGRBCIWC ,NGRBCC
USE YOMOP    , ONLY : CFNIGG   ,CFNPL    ,CFNFGIG  ,CFNANIG
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,NSLBR
USE YOMGPUAB , ONLY : GPUABUF
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTRIN   ,NFLDIN   ,&
            &NINTYPE  ,NCOMBFLEN
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMMPI   , ONLY : MINTET
USE YOMVFP   , ONLY : LSPINT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFILE





REAL_B :: ZREAL(NBDYSZ)
REAL_B :: ZBUF(NGPTOTG)
REAL_B :: ZFLD(NGPTOTMX)
INTEGER_M :: IGRIBIO(4,NFGPUA)
INTEGER_M :: IGRIG(NDLON*NDGL*2)
INTEGER_M ::   ISEC0(2),ISEC1(125),ISEC2(22+(NDGEN-NDGSA+1)),&
          &ISEC3(2),ISEC4(42)
REAL_B ::      ZSEC2(10+2*(NFLEVG+1)),ZSEC3(2)
CHARACTER CLFN*16
CHARACTER*1  CLMODE
REAL_B,TARGET  :: ZGPUA(NPROMA,NFGPUA)
REAL_B,POINTER :: ZQT0 (:,:)
REAL_B,POINTER :: ZO3T0 (:,:)
REAL_B,POINTER :: ZLT0 (:,:)
REAL_B,POINTER :: ZIT0 (:,:)
REAL_B,POINTER :: ZAT0 (:,:)
REAL_B,ALLOCATABLE :: ZZQT0(:,:)
REAL_B,ALLOCATABLE :: ZZO3T0(:,:)
REAL_B,ALLOCATABLE :: ZZLT0(:,:)
REAL_B,ALLOCATABLE :: ZZIT0(:,:)
REAL_B,ALLOCATABLE :: ZZAT0(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, ICEND, IDUM, IEND, IENDC, IENDROW, IERR,&
             &IFLD, IFLDIN, IGGMAX, IGPTSK, ILEN, ILENBYT, &
             &ILENGG, ILEVEL, ILONG, ILRECV, IMAXRECS, &
             &IND, IPARAM, IPCT, IPT, IRCV, IRCVID, IRCVTG, &
             &IREADS, IREPRT, IRET, IROF, ISND, IST, ISTC, &
             &ISTRIN, ISTROW, ITAG, ITASK, IUNITGG, IWORD, &
             &J, JA, JB, JFLD, JFLOOP, JGL, JJPCT, JL, &
             &JLEV, JLON, JROF, JSTGLO

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLA, LLALLREAD, LLFOUND, LLI, LLINIT0, LLL,&
           &LLO3, LLQ, LLREAD, LLSPINT,LLFILLED

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "gpnorm2.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    READ IN GRID-POINT FIELDS FROM GRIB DATA.
!              -----------------------------------------


LLSPINT=LSPINT.AND.(KFILE == 6.OR.KFILE == 7)
I=0

! Initialise igribio data structure
!   1 - grib code
!   2 - level
!   3 - processor directed to perform grib input
!   4 - indicator to show field has been read

IPT=0
IF( LGPQ )THEN
  ALLOCATE (ZZQT0(NBDYSZ,NFLEVG))
!$OMP PARALLEL DO PRIVATE(JLEV,J)
  DO J=1,NBDYSZ
    DO JLEV=1,NFLEVG
      ZZQT0(J,JLEV)=_ZERO_
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF( LGPQIN.AND..NOT.LLSPINT )THEN
    DO JLEV=1,NFLEVG
      I=I+1
      IGRIBIO(1,I)=NGRBQ
      IGRIBIO(2,I)=JLEV
    ENDDO
  ENDIF
  ZQT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
  IPT  = IPT +NFLEVG
ENDIF
IF( LGPO3 )THEN
  ALLOCATE (ZZO3T0(NBDYSZ,NFLEVG))
!$OMP PARALLEL DO PRIVATE(JLEV,J)
  DO J=1,NBDYSZ
    DO JLEV=1,NFLEVG
      ZZO3T0(J,JLEV)=_ZERO_
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF( .NOT.LLSPINT )THEN
    DO JLEV=1,NFLEVG
      I=I+1
      IGRIBIO(1,I)=NGRBO3
      IGRIBIO(2,I)=JLEV
    ENDDO
  ENDIF
  ZO3T0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
  IPT  = IPT +NFLEVG
ENDIF
IF( LGPL )THEN
  ALLOCATE  (ZZLT0(NBDYSZ,NFLEVG))
!$OMP PARALLEL DO PRIVATE(JLEV,J)
  DO J=1,NBDYSZ
    DO JLEV=1,NFLEVG
      ZZLT0(J,JLEV)=_ZERO_
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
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
!$OMP PARALLEL DO PRIVATE(JLEV,J)
  DO J=1,NBDYSZ
    DO JLEV=1,NFLEVG
      ZZIT0(J,JLEV)=_ZERO_
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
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
!$OMP PARALLEL DO PRIVATE(JLEV,J)
  DO J=1,NBDYSZ
    DO JLEV=1,NFLEVG
      ZZAT0(J,JLEV)=_ZERO_
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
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
IGGMAX=I

IF( NINTYPE == 1 )THEN
  ISTRIN=1
  IFLDIN=1
ELSEIF( NINTYPE == 2 )THEN
  ISTRIN=NSTRIN
  ISTRIN=MIN(NSTRIN,NPROC)
  IF( ISTRIN == 0 )THEN
    ISTRIN=NPROC
  ENDIF
  IF( NFLDIN == 0 )THEN
    IFLDIN=IGGMAX
  ELSE
    IFLDIN=MIN(NFLDIN,IGGMAX)
  ENDIF
  IFLDIN=MAX(1,MIN(IFLDIN,(NCOMBFLEN*NPROC)/NGPTOTG))
  IF( NPROC == 1.OR..NOT.LMESSP )THEN
    ISTRIN=1
    IFLDIN=1
  ENDIF
ELSE
  CALL ABOR1('SUGRIDUG: INVALID VALUE OF NINTYPE')
ENDIF


! Now determine which nodes will be responsible for performing data input
! using a simple modulo function

DO J=1,IGGMAX
  IGRIBIO(3,J)=MOD(J-1,ISTRIN)+1
  IGRIBIO(4,J)=0
ENDDO

LLQ=.FALSE.
LLO3=.FALSE.
LLL=.FALSE.
LLI=.FALSE.
LLA=.FALSE.

IUNITGG=NINIGG

WRITE(UNIT=NULOUT,FMT='(A)')' READ UPPER AIR GRIDPOINT FIELDS FROM GRIB '
LLINIT0 = .TRUE.
IF (KFILE == 6) THEN
  CLFN=CFNFGIG(1:12)//'UA'
  WRITE(UNIT=NULOUT,FMT='(A,A)')&
   &' LOW RES GP UA FG TO BE READ FROM FILE ',CLFN
  LLINIT0 = .FALSE.
ELSEIF (KFILE == 7) THEN
  CLFN=CFNANIG(1:12)//'UA'
  WRITE(UNIT=NULOUT,FMT='(A,A)')&
   &' LOW RES GP UA AN TO BE READ FROM FILE ',CLFN
  LLINIT0 = .FALSE.
ELSE
  IF(.NOT.LFPART2) THEN
    CLFN=CFNIGG(1:12)//'UA'
    WRITE(UNIT=NULOUT,FMT='(A,A)')&
     &' READ UPPER AIR GRIDPOINT FIELDS FROM GRIB ',CLFN
  ELSE
    ILEN=INDEX(CFNPL,' ')-1
    CLFN='UA'//CFNPL(3:ILEN)
    WRITE(UNIT=NULOUT,FMT='(A,A)')&
     &' PRE-PROCESSED UA GRIDPOINT DATA TO BE READ FROM FILE '&
     &,CLFN
  ENDIF
ENDIF

IF( MYPROC == 1.AND. IGGMAX > 0 )THEN
  CALL PBOPEN(IUNITGG,CLFN,'r',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULERR,'("SUGRIDUG: PROBLEM IN PBOPEN, IRET=",I3,&
     &" FILE=",A)')IRET,CLFN
    CALL ABOR1('SUGRIDUG: PROBLEM IN PBOPEN')
  ENDIF
ENDIF


ILENGG=NGPTOTG
ILENBYT=NINTLEN*ILENGG
DO JFLOOP=1,IGGMAX,IFLDIN

  DO JFLD=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDIN-1)

    990 CONTINUE

    IF( NINTYPE == 1 )THEN
      LLREAD=IGRIBIO(3,JFLD) == MYPROC
    ELSEIF( NINTYPE == 2 )THEN
      LLREAD=MYPROC == 1
    ENDIF

    IF( LLREAD )THEN

      CALL PBGRIB( IUNITGG, IGRIG, ILENBYT, ILONG, IRET)

      IF( IRET == -1 )THEN
        GOTO 152
      ENDIF

      CLMODE='D'
      ILONG=ILONG/NINTLEN
      CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
       &ZBUF,ILENGG,IGRIG,ILONG,IWORD,CLMODE,IERR)

      IF( IERR > 0 )THEN
        WRITE(NULERR,'(" SUGRIDUG : RETURN CODE FROM GRIBEX = ",I6)')IERR
        CALL ABOR1(' SUGRIDUG : ERROR ON GRIBEX')
      ENDIF

      IPARAM=ISEC1(6)
      ILEVEL=ISEC1(8)
      IREPRT=ISEC2(1)
      IF (NPRINTLEV >= 1) THEN
        WRITE(NULOUT,'(" GRIB CODE ",I3," LEVEL ",I2,&
         &" READ FROM UA DATA FILE")') IPARAM,ILEVEL
      ENDIF

!      check some parameters

      IF(IREPRT /= 4) THEN
        WRITE(NULERR,'(" SUGRIDUG :UNEXPECTED DATA ",&
         &"REPRESENTATION TYPE",I6)') IREPRT
        CALL ABOR1(' SUGRIDUG:INVALID DATA REPRESENTATION TYPE')
      ENDIF
      IF(ILEVEL < 1.OR.ILEVEL > NFLEVG) THEN
        WRITE(NULERR,'(" SUGRIDUG :INVALID LEVEL ",I3)')ILEVEL
        CALL ABOR1('SUGRIDUG: PROBLEM LEVEL')
      ENDIF
      IF(ISEC2(10) /= NDGNH) THEN
        WRITE(NULERR,'(" SUGRIDUG : RESOLUTION OF MODEL ",I6,&
         &" ,OF INITIAL DATA ",I6)') NDGNH,ISEC2(10)
        CALL ABOR1(' SUGRIDUG : INVALID DATA RESOLUTION')
      ENDIF

      IF( NHTYP /= 0 )THEN
        DO JGL=1,NDGL
          IF( NLOENG(JGL) /= ISEC2(22+JGL) )THEN
            WRITE(NULERR,*) ' SUGRIDUG :'
            WRITE(NULERR,*) ' INCONSISTENT REDUCED GRID'
            WRITE(NULERR,*) ' IN MODEL ',(NLOENG(J),J=1,NDGL)
            WRITE(NULERR,*) ' IN FILE  ',(ISEC2(22+J),J=1,NDGL)
            CALL ABOR1(' SUGRIDUG : INCONSISTENT REDUCED GRID')
          ENDIF
        ENDDO
      ENDIF

!      record/communicate field index

      LLFOUND=.FALSE.
      DO J=1,IGGMAX
        IF( IGRIBIO(1,J) == IPARAM .AND.IGRIBIO(2,J) == ILEVEL )THEN
          IFLD=J
          LLFOUND=.TRUE.
        ENDIF
      ENDDO
      IF( .NOT.LLFOUND )THEN
        WRITE(NULOUT,'("SUGRIDUG: SKIPPING OVER FIELD,",&
         &"GRIB CODE=",I3," LEVEL=",I3)') IPARAM,ILEVEL
        GOTO 990
      ENDIF
      IF( LMESSP )THEN
        DO JB=1,NPRGPEW
          DO JA=1,NPRGPNS
            CALL SET2PE(ISND,JA,JB,0,0)
            ITAG=MTAGDISTGP+JFLD
            IF( NPROC > 1 )THEN
              CALL MPE_SEND(IFLD,1,MINTET,NPRCIDS(ISND),ITAG,0,0,0,IERR)
              IF( IERR < 0 )THEN
                CALL ABOR1(' SUGRIDUG:ERROR IN MPE_SEND')
              ENDIF
            ENDIF
          ENDDO
        ENDDO
      ENDIF

      IF( LMESSP )THEN
        CALL ISNDGPF(ZBUF,ZFLD,IPARAM,ILEVEL)
      ENDIF

    ENDIF

  ENDDO


  DO JFLD=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDIN-1)

    IF( LMESSP )THEN
      IF( NPROC > 1 )THEN
        ILEN=1
        IRCV=1
        ITAG=MTAGDISTGP+JFLD
        CALL MPE_RECV(IFLD,ILEN,MINTET,NPRCIDS(IRCV),&
         &ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
        IF (IERR < 0.OR. ILRECV /= ILEN ) THEN
          CALL ABOR1(' SUGRIDUG:ERROR IN MPE_RECV')
        ENDIF
      ENDIF
    ENDIF
    IGRIBIO(4,IFLD)=1
    IPARAM=IGRIBIO(1,IFLD)
    ILEVEL=IGRIBIO(2,IFLD)
    IRCV  =IGRIBIO(3,IFLD)

    IF( LMESSP )THEN
      CALL IRCVGPF(ZBUF,ZFLD,IPARAM,ILEVEL,IRCV)
      ILEN=NGPTOT
      ZREAL(1:ILEN)=ZBUF(1:ILEN)
    ELSE
      ILEN=NBDYSZ
      ZREAL(:)=_ZERO_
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
    IF( ILEN > 0 )THEN
      IF(     IPARAM == NGRBQ    )THEN
        DO J=1,ILEN
          ZZQT0(J,ILEVEL)=ZREAL(J)
        ENDDO
        LLQ=.TRUE.
      ELSEIF( IPARAM == NGRBO3   )THEN
        DO J=1,ILEN
          ZZO3T0(J,ILEVEL)=ZREAL(J)
        ENDDO
        LLO3=.TRUE.
      ELSEIF( IPARAM == NGRBCLWC )THEN
        DO J=1,ILEN
          ZZLT0(J,ILEVEL)=ZREAL(J)
        ENDDO
        LLL=.TRUE.
      ELSEIF( IPARAM == NGRBCIWC )THEN
        DO J=1,ILEN
          ZZIT0(J,ILEVEL)=ZREAL(J)
        ENDDO
        LLI=.TRUE.
      ELSEIF( IPARAM == NGRBCC   )THEN
        DO J=1,ILEN
          ZZAT0(J,ILEVEL)=ZREAL(J)
        ENDDO
        LLA=.TRUE.
      ELSE
        WRITE(NULERR,'("INVALID GRIB CODE ",I4)')IPARAM
        CALL ABOR1(' SUGRIDUG: INVALID GRIB CODE ')
      ENDIF
    ENDIF

  ENDDO


! Before going around again and sending more fields lets wait till
! all the processors are ready, in particular those that had to do
! input

  IF( LMESSP )THEN
    IF( NPROC > 1 )THEN
      CALL MPE_BARRIER(IERR)
      IF( IERR /= 0 )THEN
        CALL ABOR1(' SUGRIDUG: ERROR IN MPE_BARRIER')
      ENDIF
    ENDIF
  ENDIF

ENDDO

152 CONTINUE
IF( MYPROC == 1.AND. IGGMAX > 0 )THEN
  CALL PBCLOSE(IUNITGG,IRET)
  IF(IRET /= 0) THEN
    WRITE(NULERR,'(A,I2)')'SUGRIDUG: PROBLEM IN PBCLOSE, IRET=',IRET
    CALL ABOR1('SUGRIDUG: PROBLEM IN PBCLOSE')
  ENDIF
  LLALLREAD=.TRUE.
  DO J=1,IGGMAX
    IF( IGRIBIO(3,J) == MYPROC )THEN
      IF( IGRIBIO(4,J) /= 1 )THEN
        WRITE(NULERR,'("SUGRIDUG: MISSING FIELD, GRIB CODE=",&
         &I3)') IGRIBIO(1,J)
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


!*       READ WORK FILE
    CALL TSKVAL(ITASK,IGPTSK)
    DO JJPCT=NDGSA,NSLBR
      IF (NSLBCT(3,JJPCT)  ==  1 ) THEN
        ISTROW  = MAX(1,NSLBCT(1,JJPCT))
        IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
        IST    = NCIST(ISTROW)
        IEND   = NCIEND(IENDROW)
        IPCT   = JJPCT
        CALL SC2RDG(GPUABUF,IPCT,1,IST,IEND,ZGPUA)
        IF (LLINIT0) THEN
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              IF(LGPQ.AND..NOT.LGPQINSP ) THEN
                ZQT0(JROF,JLEV) = _ZERO_
              ENDIF
              IF(LGPO3) THEN
                ZO3T0(JROF,JLEV) = _ZERO_
              ENDIF
              IF(LGPL ) THEN
                ZLT0(JROF,JLEV) = _ZERO_
              ENDIF
              IF(LGPI ) THEN
                ZIT0(JROF,JLEV) = _ZERO_
              ENDIF
              IF(LGPA) THEN
                ZAT0(JROF,JLEV) = _ZERO_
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
              IF(LLO3) THEN
                ZO3T0(IROF,JLEV)= ZZO3T0(JLON+NSTAGP(JGL),JLEV)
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
            ENDDO
          ENDDO
        ENDDO

        CALL SC2WRG(GPUABUF,IPCT,1,IST,IEND,ZGPUA)

      ENDIF

    ENDDO

!**************************
  ELSE
!**************************

!$OMP PARALLEL PRIVATE(JSTGLO,ICEND,IPCT,ISTC,IENDC,JLEV,J,&
!$OMP& ZGPUA,IPT,ZQT0,ZO3T0,ZLT0,ZIT0,ZAT0,LLFILLED)
    IPT=0
    IF( LGPQ )THEN
      ZQT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
      IPT  = IPT +NFLEVG
    ENDIF
    IF( LGPO3 )THEN
      ZO3T0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
      IPT  = IPT +NFLEVG
    ENDIF
    IF( LGPL )THEN
      ZLT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
      IPT  = IPT +NFLEVG
    ENDIF
    IF( LGPI )THEN
      ZIT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
      IPT  = IPT +NFLEVG
    ENDIF
    IF( LGPA )THEN
      ZAT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
      IPT  = IPT +NFLEVG
    ENDIF
    LLFILLED = GPUABUF%LFILLED
!$OMP DO
    DO JSTGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
      IPCT=1
      ISTC=1
      IENDC=ICEND
      IF(LLFILLED) THEN
        CALL SC2RDG(GPUABUF,IPCT,JSTGLO,ISTC,IENDC,ZGPUA)
      ENDIF
      DO JLEV=1,NFLEVG
!OCL NOALIAS
        DO J=ISTC,IENDC
          IF (LLINIT0) THEN
            IF( LGPQ.AND..NOT.LGPQINSP )THEN
              ZQT0(J,JLEV)=_ZERO_
            ENDIF
            IF( LGPO3 )THEN
              ZO3T0(J,JLEV)=_ZERO_
            ENDIF
            IF( LGPL )THEN
              ZLT0(J,JLEV)=_ZERO_
            ENDIF
            IF( LGPI )THEN
              ZIT0(J,JLEV)=_ZERO_
            ENDIF
            IF( LGPA )THEN
              ZAT0(J,JLEV)=_ZERO_
            ENDIF
          ENDIF
          IF( LLQ.AND.LGPQ )THEN
            ZQT0(J,JLEV)=ZZQT0(JSTGLO+J-1,JLEV)
          ENDIF
          IF( LLO3 )THEN
            ZO3T0(J,JLEV)=ZZO3T0(JSTGLO+J-1,JLEV)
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
        ENDDO
      ENDDO
      CALL SC2WRG(GPUABUF,IPCT,JSTGLO,ISTC,IENDC,ZGPUA)
    ENDDO
!$OMP END DO
!$OMP END PARALLEL

!**************************
  ENDIF
!**************************

  IF (ALLOCATED(ZZQT0)) DEALLOCATE (ZZQT0)
  IF (ALLOCATED(ZZO3T0)) DEALLOCATE (ZZO3T0)
  IF (ALLOCATED(ZZLT0)) DEALLOCATE (ZZLT0)
  IF (ALLOCATED(ZZIT0)) DEALLOCATE (ZZIT0)
  IF (ALLOCATED(ZZAT0)) DEALLOCATE (ZZAT0)

  WRITE(NULOUT,'(A,A)') ' SUGRIDUG : STATISTICS FOR ALL ','GPUABUF FIELDS'
  IPT=1
  IF( LGPQ )THEN
    WRITE(NULOUT,'(A)') ' SPECIFIC HUMIDITY '
    CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
    IPT  = IPT +NFLEVG
  ENDIF
  IF( LGPO3 )THEN
    WRITE(NULOUT,'(A)') ' OZONE '
    CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
    IPT  = IPT +NFLEVG
  ENDIF
  IF( LGPL )THEN
    WRITE(NULOUT,'(A)') ' LIQUID WATER '
    CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
    IPT  = IPT +NFLEVG
  ENDIF
  IF( LGPI )THEN
    WRITE(NULOUT,'(A)') ' ICE WATER '
    CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
    IPT  = IPT +NFLEVG
  ENDIF
  IF( LGPA )THEN
    WRITE(NULOUT,'(A)') ' CLOUD FRACTION '
    CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
    IPT  = IPT +NFLEVG
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUGRIDUG
