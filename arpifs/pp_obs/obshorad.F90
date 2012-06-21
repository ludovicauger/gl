SUBROUTINE OBSHORAD(&
 &KIBUFP1,KSTOSQN,KENOSQN,KASLB1,KPROMB,KPROMBMP,&
 &POBB1)

!     *OBSHORAD* - Horizontal interpolation of the model variables
!                  from grid points to observation points (adjoint part)

!     Purpose.
!     -------
!        To prepare use of semi-lagrangian interpolation routines.

!     Interface.
!     ---------
!        CALL OBSHORAD(...)

!     Explicit arguments :
!     --------------------
!            KIBUFP1  = S/L BUFFERS TABLE
!            POBB1    = S/L BUFFER

!     Externals
!     ---------
!        SLINTAD - S/L INTERPOLATOR

!     Author
!     ------
!        Drasko Vasiljevic *ECMWF*

!     Modifications
!     -------------
!     90-05-19 Original by D. Vasiljevic
!     92-12-01 JN.Thepaut  : change of name conventions.
!     92-11-03 F.Bouttier  : Process just one obs for the E.K.F.
!     94-09-18 M.Hamrud    : Multi-tasking change
!     95-09-20 H.Jarvinen  : New CMA- file format
!     95-12-07 F.Bouttier  : Add LDMVO5 option, clean Canari
!     96-12-01 M.Hamrud    : Message passing including 4D-var
!     97-05-27 F.Taillefer : Add DL and DM for the wind orientation
!     97-11-17 E.Andersson : Introduce CIW and O3
!     99-07-02 A. Horanyi  : Bug corrections for ALADIN 3DVAR in order to 
!              avoid inconsistency between direct and adjoint code
!     02-03-27 C. Fischer  : Modified correction of compas (adapted from P Moll)
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NFLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LELAM    ,LRPLANE
USE YOMGEM   , ONLY : NSTTYP
USE YOMLEG   , ONLY : RLATI
USE YOMOBA   , ONLY : MAPOMM
USE YOMCMHDR , ONLY : NCMOTP   ,NCMOCH   ,NCMTLA   ,NCMTLO   ,&
            &NCDTBP   ,NCDTOC
USE YOMANCS  , ONLY : RMDI
USE YOMSC2   , ONLY : NOBB1    ,NFLDOBB1
USE YOMECTAB , ONLY : NTSLTOBOFF,NTSLOTNO
USE YOMMP    , ONLY : MYPROC
USE YOMGLOBS , ONLY : NSTAGLOBS,NTYPEOBS ,NSTARECVAD,RLATRECVAD,&
            &RLONRECVAD,NGLOBKEYAD


IMPLICIT NONE


! * DUMMY:
INTEGER_M :: KASLB1
INTEGER_M :: KENOSQN
INTEGER_M :: KPROMB
INTEGER_M :: KPROMBMP
INTEGER_M :: KSTOSQN
REAL_B :: POBB1 (KASLB1,NFLDOBB1)
INTEGER_M,INTENT(IN) :: KIBUFP1(NDGSAG:NDGENG)

! * LOCAL REAL ARRAYS:
REAL_B,TARGET  :: ZSL(KPROMB,8*NFLEVG+6)
REAL_B,POINTER :: ZSLU    (:,:)
REAL_B,POINTER :: ZSLV    (:,:)
REAL_B,POINTER :: ZSLT    (:,:)
REAL_B,POINTER :: ZSLQ    (:,:)
REAL_B,POINTER :: ZSLO3   (:,:)
REAL_B,POINTER :: ZSLSP   (:)
REAL_B,POINTER :: ZSLTS   (:)
REAL_B,POINTER :: ZSLWS   (:)
REAL_B,POINTER :: ZSLSN   (:)
REAL_B,POINTER :: ZSLZ0   (:)
REAL_B,POINTER :: ZSLWL   (:)
REAL_B,POINTER :: ZSLCLW  (:,:)
REAL_B,POINTER :: ZSLCIW  (:,:)
REAL_B,POINTER :: ZSLCC   (:,:)
REAL_B :: ZSLDL   (KPROMB)
REAL_B :: ZSLDM   (KPROMB)
REAL_B :: ZSLUMP  (KPROMBMP,NFLEVG)
REAL_B :: ZSLVMP  (KPROMBMP,NFLEVG)
REAL_B :: ZSLTMP  (KPROMBMP,NFLEVG)
REAL_B :: ZSLQMP  (KPROMBMP,NFLEVG)
REAL_B :: ZSLO3MP (KPROMBMP,NFLEVG)
REAL_B :: ZSLCLWMP(KPROMBMP,NFLEVG)
REAL_B :: ZSLCIWMP(KPROMBMP,NFLEVG)
REAL_B :: ZSLCCMP (KPROMBMP,NFLEVG)
REAL_B :: ZSLSPMP (KPROMBMP)
REAL_B :: ZSLTSMP (KPROMBMP)
REAL_B :: ZSLWSMP (KPROMBMP)
REAL_B :: ZSLSNMP (KPROMBMP)
REAL_B :: ZSLZ0MP (KPROMBMP)
REAL_B :: ZSLWLMP (KPROMBMP)
REAL_B :: ZSLDLMP (KPROMBMP)
REAL_B :: ZSLDMMP (KPROMBMP)
REAL_B :: ZLON(KPROMB,NFLEVG),ZLAT(KPROMB,NFLEVG)
REAL_B :: Z1(KPROMB),Z2(KPROMB)

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IOBTYP(KPROMBMP)
INTEGER_M :: IOBNUM(KPROMBMP),IOBNUMA(KPROMBMP)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IOBS, IOFF, IOFFTOT, IOFFTS,&
             &IPT, ITS, JLEV, JOBS

!     LOCAL REAL SCALARS
REAL_B :: ZDL2, ZDM2, ZEPS, ZRAY


#include "fcobs.h"
!    --------------------------------------------------------------------
!*       1. PRESET
!           ------

CALL GSTATS(44,0)

ITS = NTSLOTNO

IPT = 0
ZSLU => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLV => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLT => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLQ => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLSP => ZSL(:,IPT+1)
IPT = IPT+1
ZSLO3=> ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLTS => ZSL(:,IPT+1)
IPT = IPT+1
ZSLWS => ZSL(:,IPT+1)
IPT = IPT+1
ZSLSN => ZSL(:,IPT+1)
IPT = IPT+1
ZSLZ0 => ZSL(:,IPT+1)
IPT = IPT+1
ZSLWL => ZSL(:,IPT+1)
IPT = IPT+1
ZSLCLW => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLCIW => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLCC => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG


!*       1.1   EXTRACT LAT., LON., OBS. TYPE AND OBS. NUMBERS

IOBS = 0
IOFFTS = NSTARECVAD(1,ITS)
DO JOBS=1,KPROMB
  IOBS = NGLOBKEYAD(IOFFTS+JOBS)
  ZLAT(IOBS,1) = RLATRECVAD(IOFFTS+JOBS)
  ZLON(IOBS,1) = RLONRECVAD(IOFFTS+JOBS)
ENDDO
DO JOBS=1,KPROMB
  IF ( .NOT. LELAM) THEN
    IF (ZLON(JOBS,1) < _ZERO_) THEN
      ZLON(JOBS,1) = ZLON(JOBS,1) + _TWO_*RPI
    ENDIF
    IF (ZLON(JOBS,1) >= _TWO_*RPI) THEN
      ZLON(JOBS,1) = ZLON(JOBS,1) - _TWO_*RPI
    ENDIF
  ENDIF
ENDDO
DO JLEV=2,NFLEVG
  DO JOBS=1,KPROMB
    ZLAT(JOBS,JLEV) = ZLAT(JOBS,1)
    ZLON(JOBS,JLEV) = ZLON(JOBS,1)
  ENDDO
ENDDO
IOFF = NSTAGLOBS(MYPROC,ITS)
IOFFTOT = NTSLTOBOFF(ITS)
DO JOBS=1,KPROMBMP
  IOBS = IOFFTOT + JOBS
  IOBTYP(JOBS) = NTYPEOBS(IOFF+JOBS)
  IOBNUM(JOBS) = MAPOMM(IOBS)
  IOBNUMA(JOBS)= IOBS
ENDDO

!    -------------------------------------------------------------------
!*       2. TAKE INTERPOLATED VARIABLES FROM GOMU ETC.
!           ------------------------------------------

CALL INSOBSEQAD(KPROMBMP,IOBNUM,IOBTYP,IOBNUMA,&
                &ZSLUMP  ,ZSLVMP  ,ZSLTMP  ,ZSLQMP  ,ZSLO3MP,&
                &ZSLCLWMP,ZSLCIWMP,ZSLCCMP ,&
                &ZSLSPMP ,&
                &ZSLDLMP ,ZSLDMMP ,&
                &ZSLTSMP ,ZSLWSMP ,ZSLSNMP ,ZSLZ0MP ,ZSLWLMP)

!*      2.2  EXCHANGE OBS.EQ.

CALL GSTATS(44,2)
CALL GSTATS(94,0)
CALL MPOBSEQAD(KPROMB  ,KPROMBMP,&
 &ZSLU    ,ZSLV    ,ZSLT    ,ZSLQ    ,ZSLO3  ,&
 &ZSLCLW  ,ZSLCIW  ,ZSLCC   ,&
 &ZSLSP   ,&
 &ZSLDL   ,ZSLDM   ,&
 &ZSLTS   ,ZSLWS   ,ZSLSN   ,ZSLZ0   ,ZSLWL  ,&
 &ZSLUMP  ,ZSLVMP  ,ZSLTMP  ,ZSLQMP  ,ZSLO3MP,&
 &ZSLCLWMP,ZSLCIWMP,ZSLCCMP ,&
 &ZSLSPMP ,&
 &ZSLDLMP ,ZSLDMMP ,&
 &ZSLTSMP ,ZSLWSMP ,ZSLSNMP ,ZSLZ0MP ,ZSLWLMP)

CALL GSTATS(94,1)
CALL GSTATS(44,3)

!    -------------------------------------------------------------------
!*       3.  S/L INTERPOLATOR
!            ----------------

!*      3.1   Convert u and v from geographical to model grid

IF (NSTTYP == 2.OR.LELAM) THEN
  ZEPS=1.E-8_JPRB
  DO JOBS = 1 , KPROMB
    ZRAY=SQRT(ZSLDL(JOBS)*ZSLDL(JOBS)+ZSLDM(JOBS)*ZSLDM(JOBS))
    IF (ZRAY < ZEPS*SQRT(_TWO_)) THEN
      ZSLDL(JOBS)=SIGN(ZEPS,ZSLDL(JOBS))
      ZSLDM(JOBS)=SIGN(ZEPS,ZSLDM(JOBS))
    ENDIF
    ZRAY=MAX(ZRAY,ZEPS*SQRT(_TWO_))
    ZSLDL(JOBS)=ZSLDL(JOBS)/ZRAY
    ZSLDM(JOBS)=ZSLDM(JOBS)/ZRAY
  ENDDO

  DO JLEV = 1 , NFLEVG
    DO JOBS = 1 , KPROMB
      ZDL2=ZSLU(JOBS,JLEV)*ZSLDM(JOBS)+ZSLV(JOBS,JLEV)*ZSLDL(JOBS)
      ZDM2=-ZSLU(JOBS,JLEV)*ZSLDL(JOBS)+ZSLV(JOBS,JLEV)*ZSLDM(JOBS)
      ZSLU(JOBS,JLEV)=ZDL2
      ZSLV(JOBS,JLEV)=ZDM2
    ENDDO
  ENDDO
ENDIF

!*      3.2   Interpolation

CALL SLINTAD(KSTOSQN,KENOSQN,KPROMB,KIBUFP1,KASLB1,&
 &ZLAT    ,ZLON    ,POBB1   ,ZSL)

CALL GSTATS(44,1)

!    -------------------------------------------------------------------

RETURN
END SUBROUTINE OBSHORAD
